#pragma once

#include "device_aca.cuh"
#include <cuComplex.h>
#include <memory>
#include <stdexcept>

namespace radia_device_aca {

inline void checked(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

template<class T> class Buffer {
public:
    explicit Buffer(std::size_t count) : capacity(count) {
        if (count > std::numeric_limits<std::size_t>::max()/sizeof(T))
            throw std::length_error("resident H-matrix buffer size overflows");
        if (count) checked(cudaMalloc(&address, count*sizeof(T)));
    }

    explicit Buffer(const std::vector<T>& host) : Buffer(host.size()) { upload(host); }
    ~Buffer() { if (address) cudaFree(address); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;

    T* data() const { return address; }

    void upload(const std::vector<T>& host) {
        if (host.size() != capacity) throw std::invalid_argument("resident buffer size mismatch");
        if (capacity) checked(cudaMemcpy(address, host.data(), capacity*sizeof(T), cudaMemcpyHostToDevice));
    }

private:
    std::size_t capacity;
    T* address = nullptr;
};

struct Ledger {
    std::size_t structure_host_to_device = 0;
    std::size_t ranks_device_to_host = 0;
    std::size_t coefficient_slots = 0;
    std::size_t dense_promotions = 0;
    std::size_t compressed_leaves = 0;
};

template<class Scalar> __device__ Scalar add(Scalar a, Scalar b) { return a+b; }
template<> __device__ inline cuDoubleComplex add(cuDoubleComplex a, cuDoubleComplex b) { return cuCadd(a,b); }
template<class Scalar> __device__ Scalar product(double factor, Scalar vector) { return factor*vector; }
template<> __device__ inline cuDoubleComplex product(double factor, cuDoubleComplex vector) {
    return make_cuDoubleComplex(factor*cuCreal(vector),factor*cuCimag(vector));
}
__device__ inline void scatter(double* output, double value) { atomicAdd(output,value); }
__device__ inline void scatter(cuDoubleComplex* output, cuDoubleComplex value) {
    atomicAdd(&output->x,value.x);
    atomicAdd(&output->y,value.y);
}

template<class Scalar, bool Transpose, bool OffDiagonalOnly=false>
__global__ void apply_resident(const int* permutation, const Block* leaves, const int* ranks,
                               const double* coefficients, const Scalar* x, Scalar* y) {
    const Block leaf = leaves[blockIdx.x];
    if constexpr (OffDiagonalOnly) {
        if (leaf.row == leaf.col) return;
    }
    const int rank = ranks[blockIdx.x];
    const double* u = coefficients+leaf.offset;
    const double* v = u+leaf.rank_cap*leaf.rows;
    const int rows = Transpose ? leaf.cols : leaf.rows;
    const int columns = Transpose ? leaf.rows : leaf.cols;
    const int row_begin = Transpose ? leaf.col : leaf.row;
    const int column_begin = Transpose ? leaf.row : leaf.col;
    const double* const row_factors = Transpose ? v : u;
    const double* const column_factors = Transpose ? u : v;
    __shared__ Scalar dots[24];
    if (rank > 0) {
        for (int k = threadIdx.x; k < rank-1; k += blockDim.x) {
            Scalar result{};
            for (int j = 0; j < columns; ++j)
                result=add(result,product(column_factors[k*columns+j],x[permutation[column_begin+j]]));
            dots[k]=result;
        }
    }
    __syncthreads();
    for (int i = threadIdx.x; i < rows; i += blockDim.x) {
        Scalar result{};
        if (rank == 0) {
            for (int j = 0; j < columns; ++j) {
                const double value = Transpose ? u[j*leaf.cols+i] : u[i*leaf.cols+j];
                result=add(result,product(value,x[permutation[column_begin+j]]));
            }
        } else {
            for (int k = 0; k < rank-1; ++k)
                result=add(result,product(row_factors[k*rows+i],dots[k]));
        }
        scatter(y+permutation[row_begin+i],result);
    }
}

class ResidentMatrix {
public:
    template<class Entry>
    ResidentMatrix(const Partition& partition, Entry source, double tolerance)
        : size(partition.order.size()), count(partition.blocks.size()),
          permutation(partition.order), ranks(count) {
        if (size == 0 || count == 0 || !std::isfinite(tolerance) || tolerance <= 0.0)
            throw std::invalid_argument("invalid resident H-matrix construction");
        transfers.structure_host_to_device = size*sizeof(int);
        auto plan = partition.blocks;
        auto slots = partition.slots;
        for (bool retry = true; retry;) {
            leaves = std::make_unique<Buffer<Block>>(plan);
            values = std::make_unique<Buffer<double>>(slots);
            transfers.structure_host_to_device += count*sizeof(Block);
            build<<<count,128>>>(source,permutation.data(),leaves->data(),values->data(),
                                 ranks.data(),tolerance);
            checked(cudaGetLastError());
            std::vector<int> ranks_host(count);
            checked(cudaMemcpy(ranks_host.data(),ranks.data(),count*sizeof(int),cudaMemcpyDeviceToHost));
            transfers.ranks_device_to_host += count*sizeof(int);
            retry = false;
            for (std::size_t i = 0; i < count; ++i) {
                if (ranks_host[i] == -2) throw std::runtime_error("nonfinite device H-matrix entry");
                if (ranks_host[i] == -1) {
                    if (!plan[i].rank_cap) throw std::runtime_error("device dense leaf failed");
                    plan[i].rank_cap = 0;
                    ++transfers.dense_promotions;
                    retry = true;
                }
            }
            if (retry) {
                leaves.reset();
                values.reset();
                slots = 0;
                for (auto& leaf : plan) {
                    leaf.offset = slots;
                    slots += leaf.rank_cap ? std::size_t(leaf.rank_cap)*(leaf.rows+leaf.cols)
                                           : std::size_t(leaf.rows)*leaf.cols;
                }
            } else {
                transfers.coefficient_slots = slots;
                transfers.compressed_leaves = std::count_if(ranks_host.begin(),ranks_host.end(),
                                                              [](int rank) {return rank > 0;});
            }
        }
    }

    template<bool Transpose=false,class Scalar>
    void mult(const Scalar* x, Scalar* y, cudaStream_t stream = nullptr) const {
        if (!x || !y || x==y) throw std::invalid_argument("resident action needs distinct buffers");
        checked(cudaMemsetAsync(y,0,size*sizeof(Scalar),stream));
        apply_resident<Scalar,Transpose><<<count,128,0,stream>>>(permutation.data(),leaves->data(),ranks.data(),
                                              values->data(),x,y);
        checked(cudaGetLastError());
    }

    const Ledger& stats() const { return transfers; }

private:
    std::size_t size, count;
    Buffer<int> permutation, ranks;
    std::unique_ptr<Buffer<Block>> leaves;
    std::unique_ptr<Buffer<double>> values;
    Ledger transfers;
};

} // namespace radia_device_aca
