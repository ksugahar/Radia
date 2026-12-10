#pragma once

#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cstdint>

namespace radia_device_surface {

struct FaceSupport {
    int triangle;
    int local_vertex;
};

struct Vector {
    double x, y, z;
};

struct TriangleP1 {
    double mass_off_diagonal;
    double stiffness[9];
    Vector gradients[3];
};

__device__ inline Vector subtract(Vector a, Vector b) {
    return {a.x-b.x, a.y-b.y, a.z-b.z};
}

__device__ inline Vector cross(Vector a, Vector b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}

__device__ inline double dot(Vector a, Vector b) {
    return a.x*b.x+a.y*b.y+a.z*b.z;
}

__device__ inline Vector multiply(Vector a, double s) {
    return {a.x*s,a.y*s,a.z*s};
}

// Local FE contributions are built from geometry on the device. This
// path has the same consistent mass as the flat P1 CPU BIE route.
__global__ void assemble_p1(const Vector* vertices, const int64_t* indices, int count,
                            TriangleP1* coefficients, int* invalid) {
    const int t = blockIdx.x*blockDim.x + threadIdx.x;
    if (t >= count) return;
    const auto* corners = indices+3*t;
    const Vector p[3] = {vertices[corners[0]], vertices[corners[1]], vertices[corners[2]]};
    const Vector n = cross(subtract(p[1],p[0]), subtract(p[2],p[0]));
    const double squared_norm = dot(n,n);
    if (!(squared_norm > 0.0) || !isfinite(squared_norm)) {
        atomicExch(invalid, 1);
        return;
    }
    const double area = 0.5*sqrt(squared_norm);
    TriangleP1& local = coefficients[t];
    local.mass_off_diagonal = area/12.0;
    for (int j = 0; j < 3; ++j)
        local.gradients[j] = multiply(cross(n, subtract(p[(j+2)%3],p[(j+1)%3])), 1.0/squared_norm);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            local.stiffness[3*i+j] = area*dot(local.gradients[i],local.gradients[j]);
}

struct P1Geometry {
    const int64_t* triangles;
    const int* support_offsets;
    const FaceSupport* supports;
    const TriangleP1* coefficients;
    int vertices;
};

__global__ void apply_p1(P1Geometry geometry, const cuDoubleComplex* z_per_face,
                         cuDoubleComplex uniform_z, const cuDoubleComplex* x,
                         cuDoubleComplex* mass, cuDoubleComplex* impedance_stiffness) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= geometry.vertices) return;
    cuDoubleComplex mass_value = make_cuDoubleComplex(0.,0.);
    cuDoubleComplex impedance_value = mass_value;
    for (int s = geometry.support_offsets[i]; s < geometry.support_offsets[i+1]; ++s) {
        const FaceSupport incident = geometry.supports[s];
        const TriangleP1& local = geometry.coefficients[incident.triangle];
        const cuDoubleComplex z = z_per_face ? z_per_face[incident.triangle] : uniform_z;
        for (int j = 0; j < 3; ++j) {
            const double m = (j == incident.local_vertex ? 2.0 : 1.0)*local.mass_off_diagonal;
            const double k = local.stiffness[3*incident.local_vertex+j];
            const cuDoubleComplex value = x[geometry.triangles[3*incident.triangle+j]];
            mass_value = cuCadd(mass_value,cuCmul(make_cuDoubleComplex(m,0.),value));
            impedance_value = cuCadd(impedance_value,cuCmul(z,cuCmul(make_cuDoubleComplex(k,0.),value)));
        }
    }
    mass[i] = mass_value;
    impedance_stiffness[i] = impedance_value;
}

__global__ void gauge_weights(P1Geometry geometry, double* weights) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= geometry.vertices) return;
    double value = 0.0;
    for (int s = geometry.support_offsets[i]; s < geometry.support_offsets[i+1]; ++s)
        value += 4.0*geometry.coefficients[geometry.supports[s].triangle].mass_off_diagonal;
    weights[i] = value;
}

} // namespace radia_device_surface
