/* rad_hacapk_hdiv_entry.cpp -- element-specific ChargeGram entry strategies. */

#include "rad_hacapk_hdiv.h"

#include "hdiv_p1_diagonal_input.hpp"
#define RADIA_P1_KERNEL
#define RADIA_P1_FIELD rad_hdiv
#include "hdiv_p1_diagonal_math.inc"
#undef RADIA_P1_FIELD
#undef RADIA_P1_KERNEL

#include <cmath>
#include <memory>
#include <stdexcept>
#include <tuple>

namespace {

constexpr double kInvFourPi = 0.07957747154594766788;

// Same relaxed, flag-gated counter as HexStatAdd (file-local in rad_hacapk_hdiv.cpp).
inline void EntryStatAdd(bool enabled, std::atomic<long long>& value)
{
    if (enabled) value.fetch_add(1, std::memory_order_relaxed);
}

}  // namespace

struct RadHACApKChargeGram::SampledLaplaceEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override;
};

struct RadHACApKChargeGram::SampledPlanarEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override;
};

struct RadHACApKChargeGram::PlanarEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override
    { return EvaluateHostBlock(owner, row, col); }
};

struct RadHACApKChargeGram::HexEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override
    { return EvaluateHostBlock(owner, row, col); }
};

struct RadHACApKChargeGram::WedgeEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override
    { return EvaluateHostBlock(owner, row, col); }
};

struct RadHACApKChargeGram::HighOrderTetEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override;
};

struct RadHACApKChargeGram::AnalyticEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override;
};

struct RadHACApKChargeGram::MonopoleEntryStrategy final : EntryStrategy {
    double Evaluate(const RadHACApKChargeGram& owner, int row, int col) const override;
};

const RadHACApKChargeGram::EntryStrategy& RadHACApKChargeGram::GetEntryStrategy() const
{
    std::call_once(m_entryStrategyOnce, [this] {
        if (m_sampledLaplace)
            m_entryStrategy = std::make_unique<SampledLaplaceEntryStrategy>();
        else if (m_sampledPlanarLog)
            m_entryStrategy = std::make_unique<SampledPlanarEntryStrategy>();
        else if (m_d2)
            m_entryStrategy = std::make_unique<PlanarEntryStrategy>();
        else if (m_hexmode)
            m_entryStrategy = std::make_unique<HexEntryStrategy>();
        else if (m_wedgemode)
            m_entryStrategy = std::make_unique<WedgeEntryStrategy>();
        else if (m_highorder)
            m_entryStrategy = std::make_unique<HighOrderTetEntryStrategy>();
        else if (m_analytic)
            m_entryStrategy = std::make_unique<AnalyticEntryStrategy>();
        else
            m_entryStrategy = std::make_unique<MonopoleEntryStrategy>();
    });
    return *m_entryStrategy;
}

double RadHACApKChargeGram::SampledLaplaceEntryStrategy::Evaluate(
    const RadHACApKChargeGram& owner, int a, int b) const
{
    const double dx = owner.m_cent[3 * a] - owner.m_cent[3 * b];
    const double dy = owner.m_cent[3 * a + 1] - owner.m_cent[3 * b + 1];
    const double dz = owner.m_cent[3 * a + 2] - owner.m_cent[3 * b + 2];
    const double eps2 = owner.m_sampledKernelEpsilon * owner.m_sampledKernelEpsilon;
    return owner.m_meas[a] * owner.m_meas[b] * kInvFourPi /
           std::sqrt(dx * dx + dy * dy + dz * dz + eps2);
}

double RadHACApKChargeGram::SampledPlanarEntryStrategy::Evaluate(
    const RadHACApKChargeGram& owner, int a, int b) const
{
    const double dx = owner.m_cent[3 * a] - owner.m_cent[3 * b];
    const double dy = owner.m_cent[3 * a + 1] - owner.m_cent[3 * b + 1];
    const double eps2 = owner.m_sampledKernelEpsilon * owner.m_sampledKernelEpsilon;
    const double distance = std::sqrt(dx * dx + dy * dy + eps2);
    return -2.0 * kInvFourPi * owner.m_meas[a] * owner.m_meas[b] *
           std::log(distance / owner.m_sampledReferenceLength);
}

double RadHACApKChargeGram::EntryStrategy::EvaluateHostBlock(
    const RadHACApKChargeGram& owner, int a, int b)
{
    const int kind_a = owner.m_kind[a], host_a = owner.m_host[a];
    const int kind_b = owner.m_kind[b], host_b = owner.m_host[b];
    const int local_a = owner.m_hexLocalOf[a], local_b = owner.m_hexLocalOf[b];
    const int count_b = kind_b == 0 ? (int)owner.m_cellCharges[host_b].size()
                                    : (int)owner.m_faceCharges[host_b].size();
    double value = owner.GetHexSymBlock(kind_a, host_a, kind_b, host_b)
        [(size_t)local_a * count_b + local_b];
    for (size_t image = 0; image < owner.m_image_masks.size(); ++image)
        value += owner.m_image_signs[image] *
            owner.GetHexSymBlock(kind_a, host_a, kind_b, host_b, (int)image + 1)
                [(size_t)local_a * count_b + local_b];
    return value;
}

double RadHACApKChargeGram::HighOrderTetEntryStrategy::Evaluate(
    const RadHACApKChargeGram& owner, int a, int b) const
{
    // A single odd mirror projects any charge supported on its fixed plane to zero.
    if (owner.m_image_masks.size() == 1 && owner.m_image_signs[0] == -1.0 &&
        owner.IsMirrorImage(1)) {
        const int nodes = owner.m_curved ? 6 : 3;
        const auto& faces = owner.m_curved ? owner.m_faceNodes : owner.m_faceV;
        const auto fixed = [&](int charge) {
            return owner.m_kind[charge] == 1 &&
                radia_hdiv_p1_diagonal::NodesFixedByReflection(
                    owner.m_image_masks[0], &faces[3 * (size_t)nodes * owner.m_host[charge]], nodes);
        };
        if (fixed(a) || fixed(b))
            return 0.0;
    }
    // Cell hosts precede face hosts in the combined host ordering.
    if (std::make_tuple(owner.m_kind[b], owner.m_host[b], b) <
        std::make_tuple(owner.m_kind[a], owner.m_host[a], a))
        std::swap(a, b);

    const bool far_pair = a != b && owner.m_ho_far_factor < 1e29 && [&] {
        const double dx = owner.m_cent[3*a] - owner.m_cent[3*b];
        const double dy = owner.m_cent[3*a+1] - owner.m_cent[3*b+1];
        const double dz = owner.m_cent[3*a+2] - owner.m_cent[3*b+2];
        return std::sqrt(dx*dx + dy*dy + dz*dz) >
               owner.m_ho_far_factor * (owner.m_size[a] + owner.m_size[b]);
    }();
    double value;
    const bool use_host_block = owner.m_polyCombo || owner.m_curved ||
        (owner.m_hoAnalyticBlock && HOAnalyticBlockEnabled());
    if (use_host_block && !far_pair) {
        const int kind_a = owner.m_kind[a], host_a = owner.m_host[a];
        const int kind_b = owner.m_kind[b], host_b = owner.m_host[b];
        const int local_a = owner.m_hoLocalOf[a], local_b = owner.m_hoLocalOf[b];
        const int count_b = kind_b == 0 ? (int)owner.m_hoCellCharges[host_b].size()
                                        : (int)owner.m_hoFaceCharges[host_b].size();
        if (!owner.m_curved ||
            !owner.CurvedTouchBlockValue(kind_a, host_a, local_a, kind_b, host_b, local_b, value))
            value = owner.GetHOTetSymBlock(kind_a, host_a, kind_b, host_b)
                [(size_t)local_a * count_b + local_b];
    }
    else if (a == b)
        value = owner.QuadDot(a, a);
    else if (far_pair)
        value = HOFarOneSidedEnabled()
            ? owner.QuadDotFar(a, b)
            : 0.5 * (owner.QuadDotFar(a, b) + owner.QuadDotFar(b, a));
    else if (owner.P1TouchHosts(owner.m_kind[a], owner.m_host[a],
                                owner.m_kind[b], owner.m_host[b], 0))
        value = owner.QuadDot(a, b);
    else
        value = 0.5 * (owner.QuadDot(a, b) + owner.QuadDot(b, a));

    // IMAGE terms (mirror and cyclic alike) follow the direct dispatch: a FAR image pair takes the cheap
    // low-quad rule on the image geometry, a near pair the host-block rule (curved: product rule or
    // vectorized Duffy chosen by ImageHostsTouch; flat: the analytic host block), and only the
    // configurations without a host block (flat BDM1, polynomial-combination charges) keep the per-entry
    // scalar fold.  Before this dispatch every MIRROR image on a curved mesh was a per-entry scalar curved
    // Duffy -- thousands of curved-map evaluations per (outer point, source charge), no far rule, no reuse
    // across the co-located charges of a host -- which made an IMA build 10-100x slower than the direct
    // build of a mesh twice its size.
    const bool image_block =
        HOTetImageBlockEnabled() && !owner.m_polyCombo && !owner.m_hexmode && !owner.m_wedgemode &&
        (owner.m_curved || (owner.m_hoAnalyticBlock && HOAnalyticBlockEnabled()));
    for (size_t image = 0; image < owner.m_image_masks.size(); ++image) {
        const int image_id = (int)image + 1;
        const double sign = owner.m_image_signs[image];
        if (owner.ImageFarPair(a, b, image_id)) {
            EntryStatAdd(owner.m_hexCacheStatsEnabled, owner.m_hoImageFarEntries);
            value += sign * (HOFarOneSidedEnabled()
                ? owner.QuadDotFarImage(a, b, image_id)
                : 0.5 * (owner.QuadDotFarImage(a, b, image_id) +
                         owner.QuadDotFarImage(b, a, image_id)));
        }
        else if (image_block) {
            EntryStatAdd(owner.m_hexCacheStatsEnabled, owner.m_hoImageBlockEntries);
            const int kind_a = owner.m_kind[a], host_a = owner.m_host[a];
            const int kind_b = owner.m_kind[b], host_b = owner.m_host[b];
            const int local_a = owner.m_hoLocalOf[a], local_b = owner.m_hoLocalOf[b];
            const int count_b = kind_b == 0 ? (int)owner.m_hoCellCharges[host_b].size()
                                            : (int)owner.m_hoFaceCharges[host_b].size();
            value += sign *
                owner.GetHOTetSymBlock(kind_a, host_a, kind_b, host_b, image_id)
                    [(size_t)local_a * count_b + local_b];
        }
        else {
            EntryStatAdd(owner.m_hexCacheStatsEnabled, owner.m_hoImageScalarEntries);
            const auto directed = [&](int target, int source) {
                return !owner.IsMirrorImage(image_id) && owner.ImageFarDirection(target, source, image_id)
                    ? owner.QuadDotFarImage(target, source, image_id)
                    : owner.QuadDotRefl(target, source, image_id);
            };
            value += sign * 0.5 * (directed(a, b) + directed(b, a));
        }
    }
    return value;
}

double RadHACApKChargeGram::AnalyticEntryStrategy::Evaluate(
    const RadHACApKChargeGram& owner, int a, int b) const
{
    double value;
    if (a == b)
        value = owner.QuadDot(a, a);
    else {
        const double dx = owner.m_cent[3*a] - owner.m_cent[3*b];
        const double dy = owner.m_cent[3*a+1] - owner.m_cent[3*b+1];
        const double dz = owner.m_cent[3*a+2] - owner.m_cent[3*b+2];
        const double distance = std::sqrt(dx*dx + dy*dy + dz*dz);
        if (distance <= owner.m_near_factor * (owner.m_size[a] + owner.m_size[b]))
            value = 0.5 * (owner.QuadDot(a, b) + owner.QuadDot(b, a));
        else if (owner.m_far_quad > 0)
            value = owner.QuadDotFarLow(a, b);
        else
            value = owner.m_meas[a] * owner.m_meas[b] * kInvFourPi / distance;
    }
    for (size_t image = 0; image < owner.m_image_masks.size(); ++image)
        value += owner.m_image_signs[image] * 0.5 *
            (owner.QuadDotRefl(a, b, (int)image + 1) +
             owner.QuadDotRefl(b, a, (int)image + 1));
    return value;
}

double RadHACApKChargeGram::MonopoleEntryStrategy::Evaluate(
    const RadHACApKChargeGram& owner, int a, int b) const
{
    if (a == b) return owner.m_self[a];
    const double dx = owner.m_cent[3*a] - owner.m_cent[3*b];
    const double dy = owner.m_cent[3*a+1] - owner.m_cent[3*b+1];
    const double dz = owner.m_cent[3*a+2] - owner.m_cent[3*b+2];
    return owner.m_meas[a] * owner.m_meas[b] * kInvFourPi /
           std::sqrt(dx*dx + dy*dy + dz*dz);
}

double RadHACApKChargeGram::EvaluateDirectSelfEntry(int a) const
{
    if (m_sampledLaplace || m_sampledPlanarLog)
        return GetEntryStrategy().Evaluate(*this, a, a);
    if (m_d2 || m_hexmode || m_wedgemode) {
        const int kind = m_kind[a], host = m_host[a];
        const int local = m_hexLocalOf[a];
        const int count = kind == 0 ? (int)m_cellCharges[host].size()
                                    : (int)m_faceCharges[host].size();
        return GetHexSymBlock(kind, host, kind, host)
            [(size_t)local * count + local];
    }
    if (m_highorder) {
        const bool use_host_block = m_polyCombo || m_curved ||
            (m_hoAnalyticBlock && HOAnalyticBlockEnabled());
        if (!use_host_block)
            return QuadDot(a, a);

        const int kind = m_kind[a], host = m_host[a];
        const int local = m_hoLocalOf[a];
        const int count = kind == 0 ? (int)m_hoCellCharges[host].size()
                                    : (int)m_hoFaceCharges[host].size();
        double value;
        if (!m_curved ||
            !CurvedTouchBlockValue(kind, host, local, kind, host, local, value))
            value = GetHOTetSymBlock(kind, host, kind, host)
                [(size_t)local * count + local];
        return value;
    }
    if (m_analytic)
        return QuadDot(a, a);
    return m_self[a];
}
