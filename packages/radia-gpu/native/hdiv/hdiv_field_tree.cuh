// Device side of rad_hdiv_field_tree.h. The host sorts the balls of the sources into a tree; the device fills the moments of the
// leaves, adds them up level by level, and walks the tree once per (probe, image). The far part of a row is ready then, and the
// hosts left over are listed per row for the exact kernels.
#pragma once
#include <algorithm>
#include <climits>
#include <stdexcept>
#include <vector>
#include <cub/device/device_scan.cuh>
#include "hdiv_flat_gram.cuh"
#include "rad_hdiv_field_tree.h"
namespace radia_hmatrix_cuda {
// Hosts of one row for the exact kernels: all of them, or the list the tree left. row counts from the first row of the pass.
struct FieldNear {
    const int* first=nullptr;const int* host=nullptr;const double* expansion=nullptr;
    __device__ int size(std::size_t row,std::size_t hosts)const{return first?first[row+1]-first[row]:int(hosts);}
    __device__ int at(std::size_t row,int k)const{return host?host[first[row]+k]:k;}
    template<int N> __device__ void addFar(std::size_t row,double (&value)[N])const{if(expansion)for(int k=0;k<N;++k)value[k]+=expansion[N*row+k];}
};
struct FieldTreeProbes {const HexImage* images;int terms;const double* probes;std::size_t firstRow;
    __device__ void at(std::size_t local,double* target)const{
        const std::size_t row=firstRow+local,probe=row/terms;const int image=int(row%terms);
        if(image)hexImagePoint(images[image-1],probes+3*probe,target);else for(int k=0;k<3;++k)target[k]=probes[3*probe+k];}
};
// leaf[g] is the node of host g. Its moments are integrated in place.
__device__ inline rad_hdiv::FieldMultipole& fieldTreeLeaf(rad_hdiv::FieldTreeNode* nodes,const int* leaf,std::size_t g){return nodes[leaf[g]].expansion;}
__global__ void fieldTreeSum(rad_hdiv::FieldTreeNode* nodes,const int* level,int count,int* invalid){
    const int i=int(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=count)return;
    rad_hdiv::FieldTreeNode& node=nodes[level[i]];
    rad_hdiv::AddShiftedFieldMoments(nodes[node.left].expansion,node.expansion);
    rad_hdiv::AddShiftedFieldMoments(nodes[node.right].expansion,node.expansion);
    for(double value:node.expansion.moments)if(!isfinite(value))atomicExch(invalid,1);
}
// N = 3 sums the field and N = 6 its gradient (xx, yy, zz, xy, xz, yz), both as seen by the image.
template<int N> __global__ void fieldTreeFar(const rad_hdiv::FieldTreeNode* nodes,FieldTreeProbes probes,int rows,bool mixed,double* expansion,int* count){
    const int row=int(blockIdx.x)*blockDim.x+threadIdx.x;if(row>rows)return;
    int exact=0;
    if(row<rows){double target[3],value[N]={};probes.at(row,target);
        rad_hdiv::WalkFieldTree(nodes,target,[&](const rad_hdiv::FieldTreeNode& node){
            if(mixed)rad_hdiv::AddFarHost<N,float>(node.expansion,target,value);else rad_hdiv::AddFarHost<N>(node.expansion,target,value);},[&](int){++exact;});
        for(int k=0;k<N;++k)expansion[N*std::size_t(row)+k]=value[k];}
    count[row]=exact;   // the entry past the last row is zero for the scan
}
__global__ void fieldTreeNear(const rad_hdiv::FieldTreeNode* nodes,const int* order,FieldTreeProbes probes,int rows,const int* first,int* host){
    const int row=int(blockIdx.x)*blockDim.x+threadIdx.x;if(row>=rows)return;
    double target[3];probes.at(row,target);int at=first[row];
    rad_hdiv::WalkFieldTree(nodes,target,[](const rad_hdiv::FieldTreeNode&){},[&](int position){host[at++]=order[position];});
}
static_assert(sizeof(rad_hdiv::FieldTreeNode)==3696,"hdiv_gpu.py checks the bytes of a tree node");
struct FieldTreeStage {
    static constexpr std::size_t passRows=std::size_t(1)<<14;
    std::size_t hosts=0,nearPairs=0,farPairs=0,workspace=0;
    Buffer<rad_hdiv::FieldTreeNode> nodes;Buffer<int> order,leaf,level,count,first,host;Buffer<double> expansion;Buffer<char> scratch;
    std::vector<int> levels;   // bounds of the levels in `level`, deepest first
    std::size_t exact=0;        // exact pairs of the current pass
    template<class Record> void prepare(const std::vector<rad_hdiv::FieldMultipole>& balls,Record& record){
        if(balls.size()>std::size_t(INT_MAX)/2)throw std::invalid_argument("Device field: too many hosts for the tree");
        const auto tree=rad_hdiv::BuildFieldTree(balls);hosts=balls.size();
        std::vector<int> position(hosts),depth(tree.nodes.size(),0),listed;int deepest=0;
        for(std::size_t i=0;i<tree.nodes.size();++i){const auto& node=tree.nodes[i];
            if(node.left<0){position[std::size_t(tree.order[node.begin])]=int(i);continue;}
            depth[node.left]=depth[node.right]=depth[i]+1;deepest=std::max(deepest,depth[i]);}
        levels.assign(1,0);
        for(int d=deepest;d>=0;--d){for(std::size_t i=0;i<tree.nodes.size();++i)if(depth[i]==d&&tree.nodes[i].left>=0)listed.push_back(int(i));
            levels.push_back(int(listed.size()));}
        nodes.upload(tree.nodes);record("field_tree_nodes","H2D",tree.nodes.size()*sizeof(rad_hdiv::FieldTreeNode));
        order.upload(tree.order);leaf.upload(position);level.upload(listed);
        record("field_tree_order","H2D",(2*hosts+listed.size())*sizeof(int));
    }
    // Rows of a pass: the exact pairs are counted in 32 bits even when no host is far.
    static std::size_t passFor(std::size_t hosts){return std::max<std::size_t>(1,std::min(passRows,std::size_t(INT_MAX)/std::max<std::size_t>(hosts,1)));}
    void sum(int* invalid,cudaStream_t stream,std::size_t& launches){
        for(std::size_t l=1;l<levels.size();++l){const int here=levels[l]-levels[l-1];if(!here)continue;
            fieldTreeSum<<<unsigned((here+63)/64),64,0,stream>>>(nodes.data,level.data+levels[l-1],here,invalid);check(cudaGetLastError());++launches;}
    }
    template<int N,class Record> FieldNear walk(const HexImage* images,int terms,const double* probes,std::size_t firstRow,std::size_t rows,bool mixed,
            cudaStream_t stream,Record& record,std::size_t& launches){
        if(!count.data){count.allocate(passRows+1);first.allocate(passRows+1);expansion.allocate(N*passRows);
            std::size_t bytes=0;check(cub::DeviceScan::ExclusiveSum(nullptr,bytes,count.data,first.data,int(passRows+1),stream));
            scratch.allocate(std::max<std::size_t>(1,bytes));}
        if(rows>passRows)throw std::logic_error("Field tree pass is too long");
        const FieldTreeProbes at{images,terms,probes,firstRow};
        fieldTreeFar<N><<<unsigned((rows+64)/64),64,0,stream>>>(nodes.data,at,int(rows),mixed,expansion.data,count.data);check(cudaGetLastError());++launches;
        std::size_t bytes=scratch.size;check(cub::DeviceScan::ExclusiveSum(scratch.data,bytes,count.data,first.data,int(rows+1),stream));++launches;
        int total=0;check(cudaMemcpyAsync(&total,first.data+rows,sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
        counted+=sizeof(int);exact=std::size_t(total);
        if(host.size<exact||!host.data){host.release();flatReserve(checkedProduct(exact,sizeof(int)),"The list of near hosts would exceed the GPU reserve");host.allocate(std::max<std::size_t>(exact,1));}
        if(exact){fieldTreeNear<<<unsigned((rows+63)/64),64,0,stream>>>(nodes.data,order.data,at,int(rows),first.data,host.data);check(cudaGetLastError());++launches;}
        nearPairs+=exact;farPairs+=checkedProduct(rows,hosts)-exact;
        workspace=std::max(workspace,host.size*sizeof(int));
        return {first.data,host.data,expansion.data};
    }
    template<class Record> void close(Record& record){record("field_tree_pairs","D2H",counted);}
    std::size_t ownedBytes()const{return nodes.size*sizeof(rad_hdiv::FieldTreeNode)+(order.size+leaf.size+level.size+count.size+first.size)*sizeof(int)
        +expansion.size*sizeof(double)+scratch.size+workspace;}
private:
    std::size_t counted=0;
};
} // namespace radia_hmatrix_cuda
