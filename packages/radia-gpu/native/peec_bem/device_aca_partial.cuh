#pragma once

#include "device_aca.cuh"

namespace radia_device_aca {

struct Pivot {
    double value;
    int index;
};

__device__ inline Pivot better_pivot(Pivot a,Pivot b) {
    const double av=fabs(a.value), bv=fabs(b.value);
    return bv>av || (bv==av && b.index<a.index) ? b : a;
}

template<int Lanes>
__device__ Pivot reduce_pivot(Pivot local,Pivot* workspace) {
    const int lane=threadIdx.x;
    workspace[lane]=local;
    __syncthreads();
    for (int stride=Lanes/2;stride;stride/=2) {
        if (lane<stride) workspace[lane]=better_pivot(workspace[lane],workspace[lane+stride]);
        __syncthreads();
    }
    const auto result=workspace[0];
    __syncthreads();
    return result;
}

__device__ inline int sample_index(int i,int count,int population) {
    return int(static_cast<long long>(i)*(population-1)/(count-1));
}

// Row/column ACA for larger admissible leaves. Separate witness sampling
// queries the original evaluator. Near leaves remain exact.
template<class Entry>
__global__ void build_partial(Entry source,const int* order,const Block* plan,double* values,
                              int* ranks,double eps) {
    constexpr int lanes=128;
    constexpr int witness_side=12;
    const int leaf_id=blockIdx.x,lane=threadIdx.x;
    const Block block=plan[leaf_id];
    double* u=values+block.offset;
    double* v=u+std::size_t(block.rank_cap)*block.rows;
    __shared__ Pivot workspace[lanes];
    __shared__ int selected_rows[24];
    bool invalid=false;

    if (!block.rank_cap) {
        const auto count=std::size_t(block.rows)*block.cols;
        for (std::size_t k=lane;k<count;k+=lanes) {
            const auto a=entry(source,order,block,k/block.cols,k%block.cols);
            if (!isfinite(a)) invalid=true;
            u[k]=a;
        }
        const bool block_invalid=__syncthreads_or(invalid);
        if (lane==0) ranks[leaf_id]=block_invalid ? -2 : 0;
        return;
    }

    int row=block.rows/2;
    double scale=0.;
    for (int rank=0;rank<=block.rank_cap;++rank) {
        Pivot pivot{0.,block.cols};
        if (rank<block.rank_cap) {
            for (int col=lane;col<block.cols;col+=lanes) {
                const double a=residual(source,order,block,u,v,rank,row,col);
                if (!isfinite(a)) invalid=true;
                v[std::size_t(rank)*block.cols+col]=a;
                pivot=better_pivot(pivot,{a,col});
            }
            pivot=reduce_pivot<lanes>(pivot,workspace);
            scale=fmax(scale,fabs(pivot.value));
        }
        if (rank==block.rank_cap || fabs(pivot.value)<=eps*scale) {
            Pivot witness{0.,block.rows};
            const bool exact=std::size_t(block.rows)*block.cols<=4096;
            const int rows=exact ? block.rows : witness_side;
            const int cols=exact ? block.cols : witness_side;
            for (int pair=lane;pair<rows*cols;pair+=lanes) {
                const int i=exact ? pair/cols : sample_index(pair/cols,rows,block.rows);
                const int j=exact ? pair%cols : sample_index(pair%cols,cols,block.cols);
                const double a=residual(source,order,block,u,v,rank,i,j);
                if (!isfinite(a)) invalid=true;
                witness=better_pivot(witness,{a,i});
            }
            witness=reduce_pivot<lanes>(witness,workspace);
            const bool block_invalid=__syncthreads_or(invalid);
            if (block_invalid || fabs(witness.value)<=eps*scale || rank==block.rank_cap) {
                if (lane==0)
                    ranks[leaf_id]=block_invalid ? -2 : fabs(witness.value)<=eps*scale ? rank+1 : -1;
                return;
            }
            row=witness.index;
            pivot={0.,block.cols};
            for (int col=lane;col<block.cols;col+=lanes) {
                const double a=residual(source,order,block,u,v,rank,row,col);
                if (!isfinite(a)) invalid=true;
                v[std::size_t(rank)*block.cols+col]=a;
                pivot=better_pivot(pivot,{a,col});
            }
            pivot=reduce_pivot<lanes>(pivot,workspace);
            scale=fmax(scale,fabs(pivot.value));
        }
        const bool block_invalid=__syncthreads_or(invalid);
        if (block_invalid || pivot.index>=block.cols || !(fabs(pivot.value)>0.)) {
            if (lane==0) ranks[leaf_id]=block_invalid ? -2 : -1;
            return;
        }
        if (lane==0) selected_rows[rank]=row;
        __syncthreads();
        Pivot next{0.,block.rows};
        for (int i=lane;i<block.rows;i+=lanes) {
            const double a=residual(source,order,block,u,v,rank,i,pivot.index);
            if (!isfinite(a)) invalid=true;
            u[std::size_t(rank)*block.rows+i]=a;
            bool used=false;
            for (int k=0;k<=rank;++k) used=used || selected_rows[k]==i;
            if (!used) next=better_pivot(next,{a,i});
        }
        for (int j=lane;j<block.cols;j+=lanes)
            v[std::size_t(rank)*block.cols+j]/=pivot.value;
        next=reduce_pivot<lanes>(next,workspace);
        if (__syncthreads_or(invalid)) {
            if (lane==0) ranks[leaf_id]=-2;
            return;
        }
        row=next.index<block.rows ? next.index : 0;
    }
}

} // namespace radia_device_aca
