#pragma once

#include "rad_classic_current_block_kernel.h"
#include "rad_classic_hexahedron_kernel.h"
#include <type_traits>
#include "hmatrix_resident.cuh"

namespace radia_hdiv_python {
namespace classic_gpu {

using rad_classic_field::Vec3;

__device__ inline double dot(Vec3 a,Vec3 b) {
    return a.x*b.x+a.y*b.y+a.z*b.z;
}
__device__ inline Vec3 load(const double* p) {
    return {p[0],p[1],p[2]};
}
__device__ inline Vec3 mult(const double* matrix,Vec3 v) {
    return {dot(load(matrix),v),dot(load(matrix+3),v),dot(load(matrix+6),v)};
}

// Four points per axis, stored as a normalized volume average.
template<class Real> __device__ inline Real quadratureNode(int i) {
    return i==0 ? -.86113631159405257522 : i==1 ? -.33998104358485626480 : i==2 ? .33998104358485626480 : .86113631159405257522;
}
template<class Real> __device__ inline Real quadratureWeight(int i) {
    return i==0 || i==3 ? .17392742256872692869 : .32607257743127307131;
}
template<class Real> __device__ inline Vec3 farField(const double* box,Vec3 offset,Vec3 density,bool magnetic) {
    struct V {Real x,y,z;};
    const V delta{Real(offset.x),Real(offset.y),Real(offset.z)};
    const V d{Real(density.x),Real(density.y),Real(density.z)};
    V sum{};
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) for(int k=0;k<4;++k) {
        const Real a=quadratureNode<Real>(i),b=quadratureNode<Real>(j),c=quadratureNode<Real>(k);
        const V r{delta.x-a*Real(box[0])-b*Real(box[3])-c*Real(box[6]),
                  delta.y-a*Real(box[1])-b*Real(box[4])-c*Real(box[7]),
                  delta.z-a*Real(box[2])-b*Real(box[5])-c*Real(box[8])};
        const Real d2=r.x*r.x+r.y*r.y+r.z*r.z;
        const Real scale=quadratureWeight<Real>(i)*quadratureWeight<Real>(j)*quadratureWeight<Real>(k)/(d2*std::sqrt(d2));
        if(magnetic) {
            const Real p=Real(3)*(d.x*r.x+d.y*r.y+d.z*r.z)/d2;
            sum.x+=(p*r.x-d.x)*scale; sum.y+=(p*r.y-d.y)*scale; sum.z+=(p*r.z-d.z)*scale;
        } else {
            sum.x+=(d.y*r.z-d.z*r.y)*scale; sum.y+=(d.z*r.x-d.x*r.z)*scale; sum.z+=(d.x*r.y-d.y*r.x)*scale;
        }
    }
    const double scale=box[9]*RadConst::INV_FOUR_PI;
    return {scale*sum.x,scale*sum.y,scale*sum.z};
}

template<class V> __device__ inline V convert(Vec3 v) {
    using Real=decltype(V::x);
    return {static_cast<Real>(v.x),static_cast<Real>(v.y),static_cast<Real>(v.z)};
}

// Compute face traces in double precision where narrowing the coordinates
// can change the trace or lose accuracy in the nearby edge logarithms.
__device__ inline bool nearMagnetFace(const double* box, Vec3 offset) {
    constexpr double rounding_band = 0.02;
    for(int i=0;i<3;++i) {
        const auto axis=load(box+3*i);
        const double half_size_squared=dot(axis,axis);
        if(std::fabs(std::fabs(dot(axis,offset))-half_size_squared)
           <=rounding_band*half_size_squared) return true;
    }
    return false;
}

template<bool fp32> __device__ inline Vec3 nearMagnet(const double* source,Vec3 center,Vec3 point,Vec3 offset) {
    if constexpr(fp32) {
        using namespace rad_classic_field_float;
        using V=rad_classic_field_float::Vec3;
        V faces[6][4];
        float charge[6];
        for(int i=0;i<6;++i) {
            charge[i]=float(source[6+i]);
            for(int j=0;j<4;++j) faces[i][j]=convert<V>(load(source+12+12*i+3*j)-center);
        }
        const V origin{},probe=convert<V>(offset);
        const auto h=HexahedronH(faces,origin,convert<V>(load(source+3)),charge,6,probe,MagnetizedFace,
            [&](int i,float sigma) {
                const auto& f=faces[i];
                return QuadChargeField(probe,f[0],f[1],f[2],f[3],origin,sigma,ChargedFace);
            });
        return {h.x,h.y,h.z};
    } else {
        using namespace rad_classic_field;
        Vec3 faces[6][4];
        for(int i=0;i<6;++i)
            for(int j=0;j<4;++j) faces[i][j]=load(source+12+12*i+3*j);
        return HexahedronH(faces,center,load(source+3),source+6,6,point,MagnetizedFace,
            [&](int i,double sigma) {
                const auto& f=faces[i];
                return QuadChargeField(point,f[0],f[1],f[2],f[3],center,sigma,ChargedFace);
            });
    }
}

template<bool fp32> __device__ inline Vec3 nearCurrent(const double* source,Vec3 offset,const double* floor) {
    using namespace rad_classic_field;
    const auto corners=CurrentBlockCorners(offset,{},load(source+3),{floor[0],floor[1],floor[2],floor[3]!=0.});
    if constexpr(fp32) {
        using V=rad_classic_field_float::Vec3;
        const rad_classic_field_float::BlockCorners narrow{float(corners.x0),float(corners.x1),
            float(corners.y0),float(corners.y1),float(corners.z0),float(corners.z1)};
        const auto h=rad_classic_field_float::CurrentBlockField(convert<V>(load(source+6)),
            rad_classic_field_float::CurrentBlockMoments(narrow).integral);
        return {h.x,h.y,h.z};
    }
    return CurrentBlockField(load(source+6),CurrentBlockMoments(corners).integral);
}

template<int precision> __global__ void evaluate(std::size_t probes,std::size_t sources,const double* geometry,
    const double* transforms,const double* points,const double* repair,double* output) {
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i>=probes)return;
    const Vec3 point=load(points+3*i);
    Vec3 sum{}, magnetization{};
    for(std::size_t j=0;j<sources;++j) {
        const double* row=geometry+96*j;
        const double* transform=transforms+23*j;
        const bool magnetic=row[95]!=0.;
        const auto local_point=mult(transform+9,point-load(transform+18));
        const auto offset=local_point-load(row);
        const double* box=row+84;
        const double radius2=box[10];
        Vec3 h;
        if(dot(offset,offset)>=64.*radius2) {
            using Real=typename std::conditional<precision==0,double,float>::type;
            h=farField<Real>(box,offset,load(row+(magnetic ? 3 : 6)),magnetic);
        } else {
            if(magnetic) {
                if constexpr(precision==2) {
                    h=nearMagnetFace(box,offset) ? nearMagnet<false>(row,load(row),local_point,offset)
                                                 : nearMagnet<true>(row,load(row),local_point,offset);
                } else {
                    h=nearMagnet<false>(row,load(row),local_point,offset);
                }
            } else {
                h=nearCurrent<precision==2>(row,offset,repair);
            }
        }
        // The far-field cutoff has ample clearance from the magnet. The
        // circumsphere itself can round inward at a vertex.
        if(magnetic && dot(offset,offset)<64.*radius2) {
            Vec3 faces[6][4];
            for(int f=0;f<6;++f)
                for(int k=0;k<4;++k) faces[f][k]=load(row+12+12*f+3*k);
            const double fraction = rad_classic_field::MagnetizationFraction(faces,6,local_point,4);
            const auto local=mult(transform,load(row+3));
            const double scale = fraction*transform[21];
            magnetization+={scale*local.x,scale*local.y,scale*local.z};
        }
        const auto rotated=mult(transform,h);
        sum+={transform[21]*rotated.x,transform[21]*rotated.y,transform[21]*rotated.z};
    }
    constexpr double mu0=4.*3.1415926535897932*1.e-7;
    output[6*i]=sum.x;
    output[6*i+1]=sum.y;
    output[6*i+2]=sum.z;
    output[6*i+3]=mu0*(sum.x+magnetization.x);
    output[6*i+4]=mu0*(sum.y+magnetization.y);
    output[6*i+5]=mu0*(sum.z+magnetization.z);
}
} // namespace classic_gpu

radia_hmatrix_cuda::HostVector<double> classicField(
    const radia_hmatrix_cuda::HostVector<double>& geometry,
    const radia_hmatrix_cuda::HostVector<double>& transforms,
    const radia_hmatrix_cuda::HostVector<double>& repair,
    const radia_hmatrix_cuda::HostVector<double>& points,int precision)
{
    using namespace radia_hmatrix_cuda;
    const std::size_t n=points.size()/3, m=geometry.size()/96;
    HostVector<double> result(checkedProduct(n,6),0.);
    if (!n || !m) return result;
    Buffer<double> dGeometry,dTransforms,dRepair,dPoints,dResult;
    dGeometry.upload(geometry);
    dTransforms.upload(transforms);
    dRepair.upload(repair);
    dPoints.upload(points);
    dResult.allocate(result.size());
    constexpr unsigned threads=64;
    const auto blocks=unsigned((n+threads-1)/threads);
    switch(precision) {
    case 0: classic_gpu::evaluate<0><<<blocks,threads>>>(n,m,dGeometry.data,dTransforms.data,dPoints.data,dRepair.data,dResult.data); break;
    case 1: classic_gpu::evaluate<1><<<blocks,threads>>>(n,m,dGeometry.data,dTransforms.data,dPoints.data,dRepair.data,dResult.data); break;
    case 2: classic_gpu::evaluate<2><<<blocks,threads>>>(n,m,dGeometry.data,dTransforms.data,dPoints.data,dRepair.data,dResult.data); break;
    default: throw std::invalid_argument("Unknown Classic field precision");
    }
    check(cudaGetLastError());
    check(cudaMemcpy(result.data(),dResult.data,result.size()*sizeof(double),cudaMemcpyDeviceToHost));
    if (!std::all_of(result.begin(),result.end(),[](double value){return std::isfinite(value);}))
        throw std::runtime_error("Classic GPU field returned a nonfinite value");
    return result;
}
} // namespace radia_hdiv_python
