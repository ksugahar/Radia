// Device instantiation of the production scalar RadFld formulas.
#pragma once
#include <array>
#include <cmath>
#include <limits>
#include "rad_field_cloud_kernel.h"
#include "rad_hdiv_vim.h"
#define RAD_FIELD_NAMESPACE rad_hdiv_cuda
#define RAD_FIELD_KERNEL __device__
#define RAD_FIELD_DEVICE_KERNELS
#define RAD_FIELD_POLY_CAP 6
#include "rad_hdiv_field_math.inc"
#include "rad_field_source_kernel.inc"
#undef RAD_FIELD_POLY_CAP
#undef RAD_FIELD_DEVICE_KERNELS
#undef RAD_FIELD_KERNEL
#undef RAD_FIELD_NAMESPACE

#define RAD_FIELD_NAMESPACE rad_hdiv_cuda_float
#define RAD_FIELD_KERNEL __device__
#define RAD_FIELD_DEVICE_KERNELS
#define RAD_FIELD_DEVICE_FP32
#define RAD_FIELD_POLY_CAP 6
#include "rad_hdiv_field_math.inc"
#undef RAD_FIELD_POLY_CAP
#undef RAD_FIELD_DEVICE_FP32
#undef RAD_FIELD_DEVICE_KERNELS
#undef RAD_FIELD_KERNEL
#undef RAD_FIELD_NAMESPACE

inline cudaError_t UploadFieldFarGauss() {
    rad_hdiv_cuda::GaussLegendreTable table{};
    rad_hdiv::CopyFieldFarGauss(&table.x[0][0],&table.w[0][0]);
    return cudaMemcpyToSymbol(rad_hdiv_cuda::DeviceFarGauss,&table,sizeof(table));
}

namespace rad_hdiv {
// Same admissibility and expansion as the CPU kernel, with an FP32 recurrence.
__device__ inline bool AddFarHostFieldMixed(const FieldMultipole& host, const double* probe, double* output) {
    const double distance2 = FieldSquaredDistance(probe, host.center);
    if (!FieldHostAdmissible(host,distance2))
        return false;
    const double inv_distance = 1.0 / sqrt(distance2);
    const float q2 = float(host.radius2/distance2);
    const float q = sqrtf(q2);
    const float e[3] = {float((probe[0] - host.center[0]) * inv_distance),
                         float((probe[1] - host.center[1]) * inv_distance),
                         float((probe[2] - host.center[2]) * inv_distance)};
    // Normalize moments before narrowing to preserve their dynamic range.
    double scale = 0.0;
    for (double moment : host.moments) scale = fmax(scale, fabs(moment));
    if (scale == 0.0) return true;
    float c[field_multipole_terms];
    c[0] = 1;
    float total = float(host.moments[0] / scale);
    float correction[3] = {};
    for (int n = 1; n <= field_multipole_order; ++n) {
        const float a = (2*n+1.0f)*q/n, b = (n+1.0f)*q2/n;
        const int degree_start = FieldMomentIndex(n, 0, 0);
        for (int x = 0; x <= n; ++x) {
            for (int y = 0; y <= n-x; ++y) {
                const int index = degree_start+x*(n+1)-x*(x-1)/2+y;
                const int exponent[3] = {x,y,n-x-y};
                float linear = 0, quadratic = 0;
                for (int axis = 0; axis < 3; ++axis) {
                    if (exponent[axis] > 0) {
                        const float lower = c[FieldMomentIndex(n-1,x-(axis==0),y-(axis==1))];
                        linear += e[axis]*lower;
                        correction[axis] += float(host.moments[index] / scale)*lower;
                    }
                    if (exponent[axis] > 1)
                        quadratic += c[FieldMomentIndex(n-2,x-2*(axis==0),y-2*(axis==1))];
                }
                c[index] = a*linear-b*quadratic;
                total += float(host.moments[index] / scale)*c[index];
            }
        }
    }
    for (int axis = 0; axis < 3; ++axis)
        output[axis] += double(e[axis]*total-q*correction[axis]) * (scale / distance2);
    return true;
}
}

namespace rad_hdiv_cuda {
// Match the CPU closed-form source test before evaluating its finite part.
__device__ inline unsigned TriangleBoundaryEdges(const double V[3][3], const double r[3], double normal[3])
{
    double side[3][3];
    for (int edge=0;edge<3;++edge)
        for (int k=0;k<3;++k) side[edge][k]=V[(edge+1)%3][k]-V[edge][k];
    double edge02[3];
    for (int k=0;k<3;++k) edge02[k]=V[2][k]-V[0][k];
    v3cross(side[0],edge02,normal);
    const double normal_length=v3nrm(normal);
    if (normal_length<1e-300) return 0;
    double scale=0.0;
    for (const auto& edge:side) scale=FieldMax(scale,v3nrm(edge));
    constexpr double relative_tolerance=0x1p-47;
    const double tolerance=relative_tolerance*scale;
    for (int k=0;k<3;++k) normal[k]/=normal_length;
    if (std::fabs(TrianglePlaneHeight(V,r,normal))>tolerance) return 0;

    unsigned boundary_edges=0;
    for (int edge=0;edge<3;++edge) {
        const double length_squared=v3dot(side[edge],side[edge]);
        if (length_squared==0.0) continue;
        double offset[3];
        for (int k=0;k<3;++k) offset[k]=r[k]-V[edge][k];
        const double fraction=FieldMin(1.0, FieldMax(0.0, v3dot(offset,side[edge])/length_squared));
        for (int k=0;k<3;++k) offset[k]-=fraction*side[edge][k];
        if (v3nrm(offset)<=tolerance) boundary_edges|=1u<<edge;
    }
    return boundary_edges;
}
}
