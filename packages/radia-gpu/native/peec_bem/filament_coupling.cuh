#pragma once

#include "surface_p1.cuh"

namespace radia_device_surface {

struct FilamentSegment {
    Vector start, end;
    int coil_current_index;
};

struct ComplexVector {
    cuDoubleComplex x, y, z;
};

__device__ inline ComplexVector add(ComplexVector a, ComplexVector b) {
    return {cuCadd(a.x,b.x), cuCadd(a.y,b.y), cuCadd(a.z,b.z)};
}

__device__ inline ComplexVector multiply(Vector v, cuDoubleComplex factor) {
    return {cuCmul(make_cuDoubleComplex(v.x,0.),factor),
            cuCmul(make_cuDoubleComplex(v.y,0.),factor),
            cuCmul(make_cuDoubleComplex(v.z,0.),factor)};
}

__device__ inline cuDoubleComplex dot(Vector a, ComplexVector b) {
    return cuCadd(cuCadd(cuCmul(make_cuDoubleComplex(a.x,0.), b.x),
                        cuCmul(make_cuDoubleComplex(a.y,0.), b.y)),
                        cuCmul(make_cuDoubleComplex(a.z,0.), b.z));
}

__device__ inline Vector finite_segment_kernel(FilamentSegment segment, Vector target) {
    constexpr double inverse_four_pi = 0.07957747154594766788;
    constexpr double degeneracy = 1e-30;
    const Vector line = subtract(segment.end, segment.start);
    const double length = sqrt(dot(line,line));
    if (length < degeneracy) return {};
    const Vector direction = multiply(line,1.0/length);
    const Vector from_start = subtract(target,segment.start);
    const Vector from_end = subtract(target,segment.end);
    const Vector perpendicular = cross(direction,from_start);
    const double distance_squared = dot(perpendicular,perpendicular);
    const double first = sqrt(dot(from_start,from_start));
    const double second = sqrt(dot(from_end,from_end));
    if (distance_squared < degeneracy || first < degeneracy || second < degeneracy) return {};
    const double angle_difference = dot(from_start,direction)/first - dot(from_end,direction)/second;
    return multiply(perpendicular,inverse_four_pi*angle_difference/distance_squared);
}

__global__ void incident_h(const FilamentSegment* segments, int segment_count,
                            const cuDoubleComplex* currents, const Vector* targets,
                            int target_count, ComplexVector* field) {
    const int index = blockIdx.x*blockDim.x + threadIdx.x;
    if (index >= target_count) return;
    ComplexVector result{};
    for (int s = 0; s < segment_count; ++s)
        result = add(result, multiply(finite_segment_kernel(segments[s],targets[index]),
                                     currents[segments[s].coil_current_index]));
    field[index] = result;
}

// P1 weak projection RHS with the same vertex-mean quadrature as
// SurfacePoissonPhiInc. The tangential gradient annihilates normal H.
__global__ void poisson_rhs(P1Geometry geometry, const ComplexVector* incident,
                             cuDoubleComplex* rhs) {
    const int v = blockIdx.x*blockDim.x+threadIdx.x;
    if (v >= geometry.vertices) return;
    cuDoubleComplex value{};
    for (int s = geometry.support_offsets[v]; s < geometry.support_offsets[v+1]; ++s) {
        const FaceSupport support = geometry.supports[s];
        const int64_t* vertex = geometry.triangles+3*support.triangle;
        const TriangleP1& data = geometry.coefficients[support.triangle];
        const ComplexVector sum = add(add(incident[vertex[0]],incident[vertex[1]]),incident[vertex[2]]);
        const double negative_area_over_three = -4.0*data.mass_off_diagonal;
        const Vector weighted_gradient = multiply(data.gradients[support.local_vertex],negative_area_over_three);
        value = cuCadd(value,dot(weighted_gradient,sum));
    }
    rhs[v] = value;
}

} // namespace radia_device_surface
