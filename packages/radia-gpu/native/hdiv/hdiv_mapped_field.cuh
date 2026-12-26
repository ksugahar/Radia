// Device field and field gradient of HEX, QUAD, pyramid, TET and TRI hosts by the shared integration of rad_hdiv_mapped_field.h.
// Far hosts are summed in one block per probe and image. The pairs left over (near hosts, or a first rule that missed the
// tolerance) are selected on the device, and each takes a block of its own, whose threads share the quadrature lines.
// The host uploads geometry only; charges stay on the device.
#pragma once
#include <cub/device/device_select.cuh>
#include "hdiv_field_tree.cuh"
#include "rad_hdiv_mapped_field.h"
namespace radia_hmatrix_cuda {
constexpr int mappedFieldThreads=64;
constexpr std::size_t mappedFieldPairs=std::size_t(1)<<21;   // (probe, image, host) triples of one pass
enum MappedHostState:int {mappedSilent=0,mappedCharged=1,mappedUncharged=2};   // an uncharged cell matters to a gradient inside it
// Tree reduction of one value per thread; every thread receives the sum. T::Merge or MergeMappedLanes adds two of them.
template<class T,class Merge>__device__ inline void mappedReduce(T& mine,double* raw,Merge merge){
    T* shared=reinterpret_cast<T*>(raw);
    shared[threadIdx.x]=mine;__syncthreads();
    for(int s=mappedFieldThreads/2;s>0;s>>=1){if(int(threadIdx.x)<s)merge(shared[threadIdx.x],shared[threadIdx.x+s]);__syncthreads();}
    mine=shared[0];__syncthreads();
}
__host__ __device__ inline rad_hdiv::MappedImage mappedImage(const HexImage& image){
    rad_hdiv::MappedImage out;
    for(int k=0;k<3;++k)if(image.flip[k]<0.0)out.mask|=1<<k;
    out.sign=image.sign;
    if(image.rotated!=0.0){out.cosine=image.c;out.sine=image.s;}
    return out;
}
__device__ inline rad_hdiv::MappedImage mappedImage(const HexDevice& d,int img){return img?mappedImage(d.images[img-1]):rad_hdiv::MappedImage();}
template<int D> __global__ void mappedFillHosts(HexDevice d,const double* charges,rad_hdiv::MappedHost<D>* hosts,int* state,int* invalid){
    const int g=int(blockIdx.x)*blockDim.x+threadIdx.x;if(g>=d.hosts||state[g]==mappedSilent)return;
    const int shape=d.type?d.type[g]:hexCell(d,g)?rad_hdiv::mappedHex:rad_hdiv::mappedQuad;
    for(int l=0;l<d.count[g];++l)if(!rad_hdiv::AddMappedHostCharge(hosts[g],shape,hexExponent(d,g,l),charges[d.first[g]+l]))atomicOr(invalid,2);
    if(!rad_hdiv::MappedHostCharged(hosts[g]))state[g]=hexCell(d,g)?mappedUncharged:mappedSilent;
}
// Leaf moments of the charged hosts, from the samples of the CPU route.
template<int D> __global__ void mappedMoments(HexDevice d,const rad_hdiv::MappedHost<D>* hosts,const int* state,const rad_hdiv::MappedRules* rules,
        rad_hdiv::FieldTreeNode* tree,const int* leaf,int* invalid){
    const int g=int(blockIdx.x)*blockDim.x+threadIdx.x;if(g>=d.hosts||state[g]!=mappedCharged)return;
    auto& expansion=fieldTreeLeaf(tree,leaf,g);const double unit=1.0/sqrt(expansion.radius2);
    rad_hdiv::SampleMappedHost(hosts[g],*rules,[&](const double* x,double charge){rad_hdiv::AddFieldMoment(expansion,x,unit,charge);});
    for(double value:expansion.moments)if(!isfinite(value))atomicOr(invalid,1);
}
// Rows are (probe, image) in that order; `left` marks the hosts of a row that need a block of their own.
template<int N,int D> __global__ void mappedFarRows(HexDevice d,const rad_hdiv::MappedHost<D>* hosts,const int* state,const rad_hdiv::MappedRules* rules,
        const double* probes,FieldNear exact,int* pairs,rad_hdiv::MappedTotal<N>* rows,unsigned char* left){
    __shared__ double raw[mappedFieldThreads*sizeof(rad_hdiv::MappedTotal<N>)/sizeof(double)];
    const std::size_t row=blockIdx.x;const int terms=1+d.imageCount,img=int(row%terms);
    double target[3];hexImagePoint(d,img,probes+3*(row/terms),target);
    const auto image=mappedImage(d,img);rad_hdiv::MappedTotal<N> total;
    for(int k=int(threadIdx.x),count=exact.size(row,d.hosts);k<count;k+=mappedFieldThreads){
        const int g=exact.at(row,k);const std::size_t entry=exact.first?std::size_t(exact.first[row]+k):row*d.hosts+k;
        pairs[entry]=int(row*d.hosts+g);
        const bool distant=rad_hdiv::MappedHostFar(hosts[g],target);bool remains=!distant&&N==6&&state[g]==mappedUncharged;
        if(state[g]==mappedCharged){
            rad_hdiv::MappedPart<N> part;remains=!rad_hdiv::MappedWholeLadder(hosts[g],*rules,target,part);
            if(!remains)total.Add(part,image,false);
        }
        left[entry]=remains;
    }
    mappedReduce(total,raw,[](auto& a,const auto& b){a.Merge(b);});
    if(threadIdx.x==0){
        if(exact.expansion){double turned[N];rad_hdiv::MappedImageValue(image,exact.expansion+N*row,turned,static_cast<rad_hdiv::MappedSum<N>*>(nullptr));for(int k=0;k<N;++k)total.value[k]+=turned[k];}
        rows[row]=total;}
}
template<int N,int D> __global__ void mappedNearPairs(HexDevice d,const rad_hdiv::MappedHost<D>* hosts,const int* state,const rad_hdiv::MappedRules* rules,
        const double* probes,const int* pairs,int first,rad_hdiv::MappedTotal<N>* out){
    __shared__ double raw[mappedFieldThreads*sizeof(rad_hdiv::MappedPart<N>)/sizeof(double)];
    const int pair=first+int(blockIdx.x),row=pairs[pair]/d.hosts,g=pairs[pair]%d.hosts,terms=1+d.imageCount,img=row%terms;
    double target[3],reference[3];hexImagePoint(d,img,probes+3*std::size_t(row/terms),target);
    const bool held=rad_hdiv::MappedHostHolds(hosts[g],target,reference);
    rad_hdiv::MappedPart<N> part;
    if(held||state[g]==mappedCharged)for(int rung=rad_hdiv::MappedFirstRung(hosts[g],target,held);rung<rad_hdiv::mappedRungs;++rung){
        part=rad_hdiv::MappedPart<N>();
        rad_hdiv::IntegrateMappedHost(hosts[g],*rules,rung,target,held?reference:nullptr,part,int(threadIdx.x),mappedFieldThreads);
        mappedReduce(part,raw,[](auto& a,const auto& b){rad_hdiv::MergeMappedLanes(a,b);});
        if(part.failed||rad_hdiv::MappedConverged(part))break;
    }
    if(threadIdx.x==0){rad_hdiv::MappedTotal<N> total;total.Add(part,mappedImage(d,img),held);out[pair]=total;}
}
// Sums the rows and pairs of a probe in index order and scales by 1/(4 pi) like the CPU.
template<int N> __global__ void mappedCollect(int probes,int terms,int hosts,const rad_hdiv::MappedTotal<N>* rows,const int* pairs,int pairCount,
        const rad_hdiv::MappedTotal<N>* nearRows,double* values,int* invalid){
    const int p=int(blockIdx.x)*blockDim.x+threadIdx.x;if(p>=probes)return;
    rad_hdiv::MappedTotal<N> total;
    for(int t=0;t<terms;++t)total.Merge(rows[p*terms+t]);
    int low=0,high=pairCount;
    while(low<high){const int middle=low+(high-low)/2;if(pairs[middle]<p*terms*hosts)low=middle+1;else high=middle;}
    for(;low<pairCount&&pairs[low]<(p+1)*terms*hosts;++low)total.Merge(nearRows[low]);
    if(!total.Finish())atomicOr(invalid,1);
    const double scale=1.0/(4.0*rad_hdiv::mappedPi);
    if(N==3){for(int k=0;k<3;++k)values[3*p+k]=scale*total.value[k];return;}
    const int entry[9]={0,3,4,3,1,5,4,5,2};
    for(int k=0;k<9;++k)values[9*p+k]=scale*total.value[entry[k]%N];
}
struct MappedFieldValues {HostVector<double> values;std::size_t ownedBytes=0,farPairs=0;};
template<int N,int D,class Block,class Record>
inline MappedFieldValues mappedDeviceHosts(const Block& block,const HexDevice& d,const double* charges,const double* probe,std::size_t probes,
        bool expand,bool mixed,cudaStream_t stream,Record& record,std::size_t& launches){
    using Total=rad_hdiv::MappedTotal<N>;
    const std::size_t cells=block.cellCount(),hosts=cells+block.faceCount(),terms=1+block.images.size(),width=N==3?3:9;
    std::vector<rad_hdiv::MappedImage> images(1);for(const auto& image:block.images)images.push_back(mappedImage(image));
    HostVector<rad_hdiv::MappedHost<D>> geometry(hosts);HostVector<int> states(hosts,mappedCharged);
    for(std::size_t g=0;g<hosts;++g){const bool cell=g<cells;
        const double* nodes=cell?block.cells.data()+81*g:block.faces.data()+27*(g-cells);
        rad_hdiv::SetMappedHostGeometry(geometry[g],nodes,cell?3:2);
        if(!cell&&rad_hdiv::MappedFaceCancels(nodes,images.data(),int(images.size())))states[g]=mappedSilent;}
    const HostVector<rad_hdiv::MappedRules> table(1,rad_hdiv::MakeMappedRules());
    Buffer<rad_hdiv::MappedHost<D>> host;Buffer<int> state,invalid,selected,pairs;Buffer<rad_hdiv::MappedRules> rules;
    host.upload(geometry);record("field_host_geometry","H2D",hosts*sizeof(geometry[0]));
    state.upload(states);record("field_host_state","H2D",hosts*sizeof(int));
    rules.upload(table);record("field_rules","H2D",sizeof(rad_hdiv::MappedRules));
    invalid.allocate(1);selected.allocate(1);check(cudaMemsetAsync(invalid.data,0,sizeof(int),stream));
    mappedFillHosts<D><<<unsigned((hosts+127)/128),128,0,stream>>>(d,charges,host.data,state.data,invalid.data);check(cudaGetLastError());++launches;
    FieldTreeStage tree;
    if(expand){
        std::vector<rad_hdiv::FieldMultipole> balls(hosts);
        for(std::size_t g=0;g<hosts;++g){std::copy_n(geometry[g].centre,3,balls[g].center);balls[g].radius2=geometry[g].radius*geometry[g].radius;}
        tree.prepare(balls,record);
        mappedMoments<D><<<unsigned((hosts+63)/64),64,0,stream>>>(d,host.data,state.data,rules.data,tree.nodes.data,tree.leaf.data,invalid.data);
        check(cudaGetLastError());++launches;tree.sum(invalid.data,stream,launches);
    }
    // Whole probes per pass. A device with a display watchdog takes the near pairs in short launches.
    const std::size_t perProbe=checkedProduct(terms,hosts);
    if(perProbe>std::size_t(INT_MAX))throw std::invalid_argument("Device field: too many hosts and images");
    const std::size_t pass=std::min(probes,std::max<std::size_t>(1,expand?std::min(FieldTreeStage::passRows/terms,std::size_t(INT_MAX)/perProbe):mappedFieldPairs/perProbe));
    std::size_t triples=0;   // entries of the pair buffers
    int device=0,watchdog=0;check(cudaGetDevice(&device));check(cudaDeviceGetAttribute(&watchdog,cudaDevAttrKernelExecTimeout,device));
    const std::size_t nearLaunch=watchdog?4096:std::size_t(1)<<20;
    Buffer<Total> rows;Buffer<unsigned char> left;Buffer<double> values;Buffer<char> scratch;
    rows.allocate(pass*terms);values.allocate(checkedProduct(probes,width));Buffer<int> listed;std::size_t scratchBytes=0;
    std::size_t nearBytes=0,counted=0;int flag=0;
    for(std::size_t first=0;first<probes;first+=pass){
        const std::size_t here=std::min(pass,probes-first);const double* target=probe+3*first;
        FieldNear exact;std::size_t listedPairs=here*perProbe;
        if(expand){exact=tree.walk<N>(d.images,int(terms),target,0,here*terms,mixed,stream,record,launches);listedPairs=tree.exact;}
        if(!left.data||triples<listedPairs){triples=std::max<std::size_t>(listedPairs,1);
            left.release();pairs.release();listed.release();scratch.release();left.allocate(triples);pairs.allocate(triples);listed.allocate(triples);
            check(cub::DeviceSelect::Flagged(nullptr,scratchBytes,listed.data,left.data,pairs.data,selected.data,int(triples),stream));
            scratch.allocate(std::max<std::size_t>(1,scratchBytes));}
        mappedFarRows<N,D><<<unsigned(here*terms),mappedFieldThreads,0,stream>>>(d,host.data,state.data,rules.data,target,exact,listed.data,rows.data,left.data);
        check(cudaGetLastError());++launches;
        std::size_t bytes=scratchBytes;int count=0;
        if(listedPairs){check(cub::DeviceSelect::Flagged(scratch.data,bytes,listed.data,left.data,pairs.data,selected.data,int(listedPairs),stream));++launches;
        check(cudaMemcpyAsync(&count,selected.data,sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));counted+=sizeof(int);}
        Buffer<Total> nearRows;nearRows.allocate(std::size_t(std::max(count,1)));nearBytes=std::max(nearBytes,nearRows.size*sizeof(Total));
        for(std::size_t begin=0;begin<std::size_t(count);begin+=nearLaunch){
            mappedNearPairs<N,D><<<unsigned(std::min(nearLaunch,std::size_t(count)-begin)),mappedFieldThreads,0,stream>>>(
                d,host.data,state.data,rules.data,target,pairs.data,int(begin),nearRows.data);
            check(cudaGetLastError());++launches;
            if(watchdog)check(cudaStreamSynchronize(stream));}
        mappedCollect<N><<<unsigned((here+63)/64),64,0,stream>>>(int(here),int(terms),int(hosts),rows.data,pairs.data,count,nearRows.data,
            values.data+width*first,invalid.data);
        check(cudaGetLastError());++launches;check(cudaStreamSynchronize(stream));
    }
    record("field_near_pairs","D2H",counted);if(expand)tree.close(record);
    check(cudaMemcpyAsync(&flag,invalid.data,sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));record("field_flag","D2H",sizeof(int));
    if(flag&2)throw std::invalid_argument("Device field: the degree of a reference charge is too high for its host");
    if(flag)throw std::runtime_error(N==3?"Device field evaluation: mapped field quadrature failed to converge: a probe lies on the surface of a source host, or nearer to it than about 1e-12 of its size"
        :"Device field gradient: no gradient at a probe: it lies on the surface of the iron, on a face where the charge density jumps, or too near to an edge");
    MappedFieldValues out;out.values.resize(values.size);
    check(cudaMemcpyAsync(out.values.data(),values.data,values.size*sizeof(double),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
    record("field_values","D2H",values.size*sizeof(double));
    out.ownedBytes=hosts*(sizeof(geometry[0])+sizeof(int))+sizeof(rad_hdiv::MappedRules)+rows.size*sizeof(Total)+triples*(1+2*sizeof(int))+scratchBytes
        +nearBytes+values.size*sizeof(double)+(expand?tree.ownedBytes():0);
    out.farPairs=tree.farPairs;
    return out;
}
template<int N,class Block,class Record>
inline MappedFieldValues mappedDeviceField(const Block& block,const HexDevice& d,const double* charges,const double* probe,std::size_t probes,
        bool expand,bool mixed,cudaStream_t stream,Record& record,std::size_t& launches){
    return block.hostTypes.empty()?mappedDeviceHosts<N,3>(block,d,charges,probe,probes,expand,mixed,stream,record,launches)
                                  :mappedDeviceHosts<N,4>(block,d,charges,probe,probes,expand,mixed,stream,record,launches);
}
} // namespace radia_hmatrix_cuda
