#pragma once

#include "resident_matrix.cuh"
#include "device_aca_partial.cuh"

#include <deque>

namespace radia_device_aca {

static __global__ void compact_coefficients(const Block* source,const Block* target,
        const int* match,const double* temporary,double* stored) {
    const int destination=blockIdx.x;
    const Block a=source[match[destination]], b=target[destination];
    const double* u=temporary+a.offset;
    double* out=stored+b.offset;
    if (!a.rank_cap) {
        const auto count=std::size_t(a.rows)*a.cols;
        for (std::size_t i=threadIdx.x;i<count;i+=blockDim.x) out[i]=u[i];
    } else if (b.rank_cap) {
        const auto rows=std::size_t(b.rank_cap)*b.rows;
        const auto columns=std::size_t(b.rank_cap)*b.cols;
        const auto* v=u+std::size_t(a.rank_cap)*a.rows;
        for (std::size_t i=threadIdx.x;i<rows;i+=blockDim.x) out[i]=u[i];
        for (std::size_t i=threadIdx.x;i<columns;i+=blockDim.x) out[rows+i]=v[i];
    }
}

// Compress in bounded device batches. Successful leaves keep only the
// computed factors. Only failed leaves are split or rebuilt as exact dense.
class ResidentBatchedMatrix {
    struct Batch {
        Batch(const std::vector<Block>& structure,const std::vector<int>& rank,std::size_t slots)
            : leaves(structure),ranks(rank),values(std::max<std::size_t>(slots,1)),count(rank.size()) {}
        Buffer<Block> leaves;
        Buffer<int> ranks;
        Buffer<double> values;
        std::size_t count;
    };
public:
    template<class Entry>
    ResidentBatchedMatrix(const Partition& partition,Entry evaluator,double epsilon,
                          bool symmetric_storage=false)
        : n(partition.order.size()),permutation(partition.order),symmetric(symmetric_storage) {
        if (n==0 || partition.blocks.empty() || !std::isfinite(epsilon) || epsilon<=0.)
            throw std::invalid_argument("invalid batched H-matrix");
        transfers.structure_host_to_device=n*sizeof(int);
        std::deque<Block> pending;
        for (const auto& leaf : partition.blocks) {
            if (!symmetric) {
                pending.push_back(leaf);
                continue;
            }
            // A cluster partition uses disjoint blocks or square diagonal leaves.
            const bool upper = leaf.row+leaf.rows <= leaf.col;
            const bool lower = leaf.col+leaf.cols <= leaf.row;
            const bool diagonal = leaf.row==leaf.col && leaf.rows==leaf.cols && !leaf.rank_cap;
            if (!(upper || lower || diagonal))
                throw std::invalid_argument("symmetric H-matrix plan crosses its diagonal");
            if (upper || diagonal) pending.push_back(leaf);
        }
        while (!pending.empty()) {
            std::size_t available,total;
            checked(cudaMemGetInfo(&available,&total));
            const std::size_t limit=std::min<std::size_t>(128*1024*1024,available/(5*sizeof(double)));
            std::vector<Block> current;
            std::size_t slots=0;
            while (!pending.empty()) {
                Block leaf=pending.front();
                const auto required=coefficient_count(leaf);
                if (!current.empty() && (required>limit || slots>limit-required)) break;
                if (required>limit)
                    throw std::runtime_error("insufficient free GPU memory for the next ACA leaf");
                pending.pop_front();
                leaf.offset=slots;
                current.push_back(leaf);
                slots+=required;
            }
            Buffer<Block> temporary_structure(current);
            Buffer<int> temporary_ranks(current.size());
            Buffer<double> temporary_values(std::max<std::size_t>(slots,1));
            transfers.structure_host_to_device+=current.size()*sizeof(Block);
            build_partial<<<current.size(),128>>>(evaluator,permutation.data(),temporary_structure.data(),
                temporary_values.data(),temporary_ranks.data(),epsilon);
            checked(cudaGetLastError());
            std::vector<int> observed(current.size());
            checked(cudaMemcpy(observed.data(),temporary_ranks.data(),observed.size()*sizeof(int),cudaMemcpyDeviceToHost));
            transfers.ranks_device_to_host+=observed.size()*sizeof(int);
            std::vector<Block> accepted;
            std::vector<int> ranks,source_index;
            std::size_t final_slots=0;
            for (std::size_t i=0;i<observed.size();++i) {
                auto leaf=current[i];
                const int rank=observed[i];
                if (rank==-2) throw std::runtime_error("nonfinite device H-matrix coefficient");
                if (rank==-1) {
                    retry_leaf(leaf,pending);
                    continue;
                }
                if (rank>0) {
                    leaf.rank_cap=rank-1;
                    ++transfers.compressed_leaves;
                }
                leaf.offset=final_slots;
                final_slots+=rank==1 ? 0 : coefficient_count(leaf);
                accepted.push_back(leaf);
                ranks.push_back(rank);
                source_index.push_back(static_cast<int>(i));
            }
            if (!accepted.empty()) {
                Buffer<int> positions(source_index);
                auto batch=std::make_unique<Batch>(accepted,ranks,final_slots);
                compact_coefficients<<<accepted.size(),128>>>(temporary_structure.data(),batch->leaves.data(),
                    positions.data(),temporary_values.data(),batch->values.data());
                checked(cudaGetLastError());
                checked(cudaDeviceSynchronize());
                transfers.coefficient_slots+=final_slots;
                transfers.structure_host_to_device+=accepted.size()*(sizeof(Block)+2*sizeof(int));
                batches.push_back(std::move(batch));
            }
        }
    }

    template<bool Transpose=false,class Scalar>
    void mult(const Scalar* x,Scalar* y,cudaStream_t stream=nullptr) const {
        if (!x || !y || x==y) throw std::invalid_argument("batched H-matrix needs distinct vector buffers");
        checked(cudaMemsetAsync(y,0,n*sizeof(Scalar),stream));
        for (const auto& batch:batches) {
            apply_resident<Scalar,Transpose><<<batch->count,128,0,stream>>>(permutation.data(),batch->leaves.data(),
                batch->ranks.data(),batch->values.data(),x,y);
            if (symmetric)
                apply_resident<Scalar,!Transpose,true><<<batch->count,128,0,stream>>>(
                    permutation.data(),batch->leaves.data(),batch->ranks.data(),batch->values.data(),x,y);
            checked(cudaGetLastError());
        }
    }
    const Ledger& stats() const { return transfers; }
    std::size_t batch_count() const { return batches.size(); }

private:
    static std::size_t coefficient_count(const Block& leaf) {
        return leaf.rank_cap ? std::size_t(leaf.rank_cap)*(leaf.rows+leaf.cols)
                             : std::size_t(leaf.rows)*leaf.cols;
    }

    void retry_leaf(Block leaf,std::deque<Block>& pending) {
        if (!leaf.rank_cap) throw std::runtime_error("invalid dense H-matrix leaf");
        const auto entries=std::size_t(leaf.rows)*leaf.cols;
        if (entries<=4096) {
            leaf.rank_cap=0;
            ++transfers.dense_promotions;
            pending.push_back(leaf);
            return;
        }
        Block other=leaf;
        if (leaf.rows>=leaf.cols) {
            leaf.rows/=2;
            other.rows-=leaf.rows;
            other.row+=leaf.rows;
        } else {
            leaf.cols/=2;
            other.cols-=leaf.cols;
            other.col+=leaf.cols;
        }
        const auto limit=[](Block& block) {
            const auto entries=std::size_t(block.rows)*block.cols;
            block.rank_cap=std::min(block.rank_cap,int((entries-1)/(block.rows+block.cols)));
        };
        limit(leaf);
        limit(other);
        pending.push_back(leaf);
        pending.push_back(other);
    }

    std::size_t n;
    Buffer<int> permutation;
    bool symmetric;
    std::vector<std::unique_ptr<Batch>> batches;
    Ledger transfers;
};

} // namespace radia_device_aca
