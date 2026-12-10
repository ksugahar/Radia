#pragma once

#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace radia_device_aca {

struct Cluster {
    int begin, end, first_child = -1, second_child = -1;
    std::array<double, 3> lo, hi;
    int size() const { return end - begin; }
};

struct Block {
    int row, col, rows, cols, rank_cap;
    std::size_t offset;
};

struct Partition {
    struct Point {
        double coordinate[3];
        double radius;
    };
    const std::vector<Point>& points;
    int leaf_size;
    std::vector<int> order;
    std::vector<Cluster> clusters;
    std::vector<Block> blocks;
    std::size_t slots = 0;

    Partition(const std::vector<Point>& geometry, int leaf)
        : points(geometry), leaf_size(leaf), order(geometry.size()) {
        if (geometry.empty() || leaf_size < 1) throw std::invalid_argument("invalid device cluster geometry");
        std::iota(order.begin(), order.end(), 0);
        cluster(0, static_cast<int>(points.size()));
        blocks_for(0, 0);
    }

    double center(int id, int axis) const {
        return points[id].coordinate[axis];
    }

    int cluster(int begin, int end) {
        Cluster group{begin, end};
        group.lo.fill(std::numeric_limits<double>::infinity());
        group.hi.fill(-std::numeric_limits<double>::infinity());
        for (int p = begin; p < end; ++p) {
            const int i = order[p];
            const double radius = points[i].radius;
            for (int dim = 0; dim < 3; ++dim) {
                group.lo[dim] = std::min(group.lo[dim], center(i, dim) - radius);
                group.hi[dim] = std::max(group.hi[dim], center(i, dim) + radius);
            }
        }
        const int id = static_cast<int>(clusters.size());
        clusters.push_back(group);
        if (group.size() > leaf_size) {
            int axis = 0;
            for (int dim = 1; dim < 3; ++dim) {
                if (group.hi[dim]-group.lo[dim] > group.hi[axis]-group.lo[axis]) axis = dim;
            }
            const int middle = (begin + end) / 2;
            std::nth_element(order.begin()+begin, order.begin()+middle, order.begin()+end,
                [&](int a, int b) {
                    return center(a, axis) == center(b, axis) ? a < b : center(a, axis) < center(b, axis);
                });
            const int left = cluster(begin, middle);
            const int right = cluster(middle, end);
            clusters[id].first_child = left;
            clusters[id].second_child = right;
        }
        return id;
    }

    bool admissible(const Cluster& a, const Cluster& b) const {
        double gap_squared = 0.0, span = 0.0;
        for (int dim = 0; dim < 3; ++dim) {
            const double gap = std::max({0.0, a.lo[dim]-b.hi[dim], b.lo[dim]-a.hi[dim]});
            gap_squared += gap * gap;
            span = std::max({span, a.hi[dim]-a.lo[dim], b.hi[dim]-b.lo[dim]});
        }
        return gap_squared > 0.0 && span <= 2.5 * std::sqrt(gap_squared);
    }

    void blocks_for(int i, int j) {
        const Cluster& a = clusters[i];
        const Cluster& b = clusters[j];
        const int m = a.size(), n = b.size();
        const auto dense = static_cast<std::size_t>(m) * n;
        const int cap = static_cast<int>(std::min<std::size_t>(24, (dense-1)/(m+n)));
        if (cap > 0 && admissible(a, b)) {
            blocks.push_back({a.begin, b.begin, m, n, cap, slots});
            slots += cap * static_cast<std::size_t>(m+n);
        } else if (a.first_child != -1 && (b.first_child == -1 || m >= n)) {
            blocks_for(a.first_child, j);
            blocks_for(a.second_child, j);
        } else if (b.first_child != -1) {
            blocks_for(i, b.first_child);
            blocks_for(i, b.second_child);
        } else {
            blocks.push_back({a.begin, b.begin, m, n, 0, slots});
            slots += dense;
        }
    }
};

template<class Entry>
__device__ double entry(Entry source, const int* order, Block block, int i, int j) {
    return source(order[block.row+i], order[block.col+j]);
}

template<class Entry>
__device__ double residual(Entry source, const int* order, Block block,
                           const double* u, const double* v, int rank, int i, int j) {
    double value = entry(source, order, block, i, j);
    for (int k = 0; k < rank; ++k)
        value -= u[k*block.rows+i] * v[k*block.cols+j];
    return value;
}

template<class Entry>
__global__ void build(Entry source, const int* order, const Block* blocks,
                      double* values, int* ranks, double eps) {
    const Block block = blocks[blockIdx.x];
    double* u = values + block.offset;
    if (!block.rank_cap) {
        __shared__ int invalid_dense;
        if (threadIdx.x == 0) invalid_dense = 0;
        __syncthreads();
        const auto count = std::size_t(block.rows)*block.cols;
        for (std::size_t p = threadIdx.x; p < count; p += blockDim.x) {
            const double value = entry(source, order, block, p/block.cols, p%block.cols);
            if (!isfinite(value)) atomicExch(&invalid_dense,1);
            u[p] = value;
        }
        __syncthreads();
        if (threadIdx.x == 0) ranks[blockIdx.x] = invalid_dense ? -2 : 0;
        return;
    }
    // Complete-pivot ACA with one CUDA block per admissible leaf.
    // The row/column search checks the residual of the compressed leaf.
    // Only coefficient factors, rather than dense far entries, persist.
    constexpr int lanes = 128;
    __shared__ double best[lanes];
    __shared__ std::size_t index[lanes];
    __shared__ int invalid;
    double* v = u + block.rank_cap * block.rows;
    double reference = 0.0;
    const auto pair_count = std::size_t(block.rows)*block.cols;
    for (int rank = 0; rank <= block.rank_cap; ++rank) {
        if (threadIdx.x==0) invalid=0;
        __syncthreads();
        double candidate=0.0;
        std::size_t candidate_index = pair_count;
        for (std::size_t p=threadIdx.x;p<pair_count;p+=blockDim.x) {
            const double value = residual(source,order,block,u,v,rank,p/block.cols,p%block.cols);
            if (!isfinite(value)) atomicExch(&invalid,1);
            if (fabs(value)>fabs(candidate)) {
                candidate=value;
                candidate_index=p;
            }
        }
        best[threadIdx.x]=candidate;
        index[threadIdx.x]=candidate_index;
        __syncthreads();
        for (int stride=lanes/2;stride>0;stride/=2) {
            if (threadIdx.x<stride) {
                const int other=threadIdx.x+stride;
                if (fabs(best[other])>fabs(best[threadIdx.x]) ||
                    (fabs(best[other])==fabs(best[threadIdx.x]) && index[other]<index[threadIdx.x])) {
                    best[threadIdx.x]=best[other];
                    index[threadIdx.x]=index[other];
                }
            }
            __syncthreads();
        }
        if (invalid) {
            if (threadIdx.x==0) ranks[blockIdx.x]=-2;
            return;
        }
        const double pivot=best[0];
        if (rank==0) reference=fabs(pivot);
        if (fabs(pivot)<=eps*reference) {
            if (threadIdx.x==0) ranks[blockIdx.x]=rank+1;
            return;
        }
        if (rank==block.rank_cap) {
            if (threadIdx.x==0) ranks[blockIdx.x]=-1;
            return;
        }
        const int row=index[0]/block.cols, col=index[0]%block.cols;
        for (int i=threadIdx.x;i<block.rows;i+=blockDim.x)
            u[rank*block.rows+i]=residual(source,order,block,u,v,rank,i,col);
        for (int j=threadIdx.x;j<block.cols;j+=blockDim.x)
            v[rank*block.cols+j]=residual(source,order,block,u,v,rank,row,j)/pivot;
        __syncthreads();
    }
}

__global__ void apply(const int* order, const Block* blocks, const int* ranks,
                      const double* values, const double* x, double* y) {
    const Block block = blocks[blockIdx.x];
    const double* u = values + block.offset;
    const double* v = u + block.rank_cap * block.rows;
    const int rank = ranks[blockIdx.x];
    if (rank < 0) return;
    for (int i = threadIdx.x; i < block.rows; i += blockDim.x) {
        double result = 0.0;
        if (rank == 0) {
            for (int j = 0; j < block.cols; ++j)
                result += u[i*block.cols+j] * x[order[block.col+j]];
        } else {
            for (int k = 0; k < rank - 1; ++k) {
                double dot = 0.0;
                for (int j = 0; j < block.cols; ++j)
                    dot += v[k*block.cols+j] * x[order[block.col+j]];
                result += u[k*block.rows+i] * dot;
            }
        }
        atomicAdd(y + order[block.row+i], result);
    }
}

} // namespace radia_device_aca
