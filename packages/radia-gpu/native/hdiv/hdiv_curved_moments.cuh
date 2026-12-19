// Grouping moment components keeps the mapped quadrature points resident.
#pragma once
struct MomentSourceGroup {
    std::size_t member[6];
    std::size_t count = 0;
};

template<int SourceKind>
__device__ void curvedMomentPotentials(
    const CurvedCharge* charges, const MomentSourceGroup& group, const double* p,
    const double* gl, const double* gw, int nq, double* acc)
{
    const auto* nodes = reinterpret_cast<const double(*)[3]>(charges[group.member[0]].nodes);
    const auto exponent = [&](int moment, int axis) { return charges[group.member[moment]].expo[axis]; };
    if constexpr (SourceKind == 1)
        rad_hdiv_cuda::CurvedTriPotentialMoments(nodes, p, gl, gw, nq, true, int(group.count), exponent, acc);
    else
        rad_hdiv_cuda::CurvedTetPotentialMoments(nodes, p, gl, gw, nq, true, int(group.count), exponent, acc);
}
