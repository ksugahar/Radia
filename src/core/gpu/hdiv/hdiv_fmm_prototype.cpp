// Standalone FP64 masked point schedule, using only r22 consumer headers.
#include <mptools.hpp>
#include <cuda_core.hpp>
#include "hdiv_fmm_plan.hpp"
#include <gpuwrapper.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <climits>
#include <cstdio>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using namespace ngsfmm;
using Point = ngbla::Vec<3>;
using Z = ngcore::Complex;
using Clock = std::chrono::steady_clock;
constexpr double kappa = 1e-16;

struct Node {
    Point center;
    double radius, extent;
    int depth, slot, first, end;
    std::vector<int> children;
};

struct Lane {
    int source, target;
};

using LevelPair = std::pair<int, int>;
using Shape = std::tuple<int, int, int>;
using Interval = std::pair<int, int>;
using Runs = std::vector<Interval>;

Runs merge(Runs ranges) {
    std::sort(ranges.begin(), ranges.end());
    Runs out;
    for (const auto& r : ranges) {
        if (!out.empty() && r.first <= out.back().second)
            out.back().second = std::max(out.back().second, r.second);
        else out.push_back(r);
    }
    return out;
}

Runs intersect(const Runs& a, const Runs& b) {
    Runs out;
    for (std::size_t i = 0, j = 0; i < a.size() && j < b.size();) {
        const int first = std::max(a[i].first, b[j].first);
        const int end = std::min(a[i].second, b[j].second);
        if (first < end) out.emplace_back(first, end);
        if (a[i].second < b[j].second) ++i;
        else ++j;
    }
    return out;
}

bool overlaps(const Runs& a, const Runs& b) {
    for (std::size_t i = 0, j = 0; i < a.size() && j < b.size();) {
        if (a[i].second <= b[j].first) ++i;
        else if (b[j].second <= a[i].first) ++j;
        else return true;
    }
    return false;
}

bool covers(const Runs& outer, const Runs& inner) {
    std::size_t i = 0;
    for (const auto& [first, end] : inner) {
        while (i < outer.size() && outer[i].second <= first) ++i;
        if (i == outer.size() || outer[i].first > first || outer[i].second < end) return false;
    }
    return true;
}

struct Mask {
    Runs hosts, anyNear, allNear;
};

class PointReplay final : public radia_hdiv_python::PointFmmPlan {
    std::shared_ptr<ngs_gpu::Queue> queue;
    std::shared_ptr<ngs_gpu::Buffer> charge, out, polar, xyz;
    std::shared_ptr<FMMDeviceProgram> program;
    std::vector<int> points;
public:
    PointReplay(std::shared_ptr<ngs_gpu::Queue> q, std::shared_ptr<ngs_gpu::Buffer> c,
                std::shared_ptr<ngs_gpu::Buffer> o, std::shared_ptr<ngs_gpu::Buffer> p,
                std::shared_ptr<ngs_gpu::Buffer> x, std::shared_ptr<FMMDeviceProgram> plan,
                std::vector<int> order)
        : queue(std::move(q)), charge(std::move(c)), out(std::move(o)),
          polar(std::move(p)), xyz(std::move(x)), program(std::move(plan)), points(std::move(order)) {}
    std::size_t size() const override {return points.size();}
    const int* leafOrder() const override {return points.data();}
    std::uintptr_t sourcePointer() const override {return charge->DevicePtr();}
    std::uintptr_t targetPointer() const override {return out->DevicePtr();}
    void* streamToken() const override {return ngs_cuda::ngs_cuda_stream;}
    void enqueue() override {program->Enqueue();}
    std::size_t exposedBufferBytes() const override {
        return charge->Size()+out->Size()+polar->Size()+xyz->Size();
    }
};

class Schedule {
    int maxDepth;
    std::vector<Point> positions;
    std::vector<int> permutation;
    std::vector<Node> nodes;
    std::vector<int> slots;
    std::vector<int> leafIds;
    std::vector<FMMExcludedPair> near;
    std::vector<int> hostOfPoint;
    std::vector<Point> hostCenters;
    std::vector<Runs> hostNear;
    std::vector<Mask> masks;
    std::map<LevelPair, std::map<Shape, std::vector<Lane>>> far;
    std::vector<std::vector<FMMIndexRange>> direct;
    std::size_t translatedPairs = 0;
    std::size_t directPairs = 0;

    int build(int first, int end, int depth, const Point& center, double radius) {
        const int id = int(nodes.size());
        double extent=0;
        for(int j=first;j<end;++j){
            const auto& point=positions[permutation[j]];
            for(int k=0;k<3;++k)extent=std::max(extent,std::abs(point(k)-center(k)));
        }
        nodes.push_back({center, radius, extent, depth, slots[depth]++, first, end, {}});
        if (depth == maxDepth) {
            leafIds.push_back(id);
            return id;
        }
        const auto octant = [&](int point) {
            const Point& centerOfHost=hostCenters.empty()?positions[point]:hostCenters[hostOfPoint[point]];
            int oct = 0;
            for (int axis = 0; axis < 3; ++axis)
                if (centerOfHost(axis) >= center(axis)) oct |= 1 << axis;
            return oct;
        };
        auto begin = permutation.begin();
        std::stable_sort(begin + first, begin + end,
                         [&](int a, int b) { return octant(a) < octant(b); });
        const double childRadius = radius * .5;
        for (int pos = first; pos < end;) {
            const int oct = octant(permutation[pos]);
            int stop = pos + 1;
            while (stop < end && octant(permutation[stop]) == oct) ++stop;
            Point childCenter = center;
            for (int axis = 0; axis < 3; ++axis)
                childCenter(axis) += oct & (1 << axis) ? childRadius : -childRadius;
            const int child = build(pos, stop, depth + 1, childCenter, childRadius);
            nodes[id].children.push_back(child);
            pos = stop;
        }
        return id;
    }

    static FMMIndexRange interval(const Node& n) { return {n.first, n.end}; }

    Shape displacement(const Node& s, const Node& t) const {
        const double step = nodes.front().radius / double(1 << maxDepth);
        const int dx=int(std::llround((t.center(0)-s.center(0))/step));
        const int dy=int(std::llround((t.center(1)-s.center(1))/step));
        const int dz=int(std::llround((t.center(2)-s.center(2))/step));
        return {dx*dx+dy*dy,std::abs(dz),0};
    }

    void walk(int source, int target, const FMMInteractionExclusions& exclusion) {
        const auto& s = nodes[source];
        const auto& t = nodes[target];
        const auto disposition = exclusion.Classify(interval(s), interval(t));
        if (disposition == FMMInteraction::Excluded) return;
        if (disposition == FMMInteraction::Admitted &&
            ngbla::L2Norm(t.center - s.center) > 2 * std::max(t.radius, s.radius)) {
            far[{s.depth, t.depth}][displacement(s, t)].push_back({source, target});
            translatedPairs += std::size_t(s.end - s.first) * (t.end - t.first);
        } else if (!s.children.empty() && (t.children.empty() || s.depth <= t.depth)) {
            for (int child : s.children) walk(child, target, exclusion);
        } else if (!t.children.empty()) {
            for (int child : t.children) walk(source, child, exclusion);
        } else {
            for (int row = t.first; row < t.end; ++row) {
                ngcore::Array<int> ranges;
                exclusion.AppendAdmittedSources(row, interval(s), ranges);
                for (std::size_t i = 0; i < ranges.Size(); i += 2) {
                    direct[row].push_back({ranges[i], ranges[i] + ranges[i + 1]});
                    directPairs += ranges[i + 1];
                }
            }
        }
    }

    void buildMask(int id) {
        const auto& node = nodes[id];
        auto& mask = masks[id];
        bool first = true;
        const auto combine = [&](const Runs& hosts, const Runs& anyNear, const Runs& allNear) {
            mask.hosts.insert(mask.hosts.end(), hosts.begin(), hosts.end());
            mask.anyNear.insert(mask.anyNear.end(), anyNear.begin(), anyNear.end());
            mask.allNear = first ? allNear : intersect(mask.allNear, allNear);
            first = false;
        };
        if (node.children.empty()) {
            std::vector<int> hosts;
            for (int j = node.first; j < node.end; ++j) hosts.push_back(hostOfPoint[permutation[j]]);
            std::sort(hosts.begin(), hosts.end());
            hosts.erase(std::unique(hosts.begin(), hosts.end()), hosts.end());
            for (int host : hosts)
                combine({{host, host + 1}}, hostNear[host], hostNear[host]);
        } else {
            for (int child : node.children) {
                buildMask(child);
                const auto& m = masks[child];
                combine(m.hosts, m.anyNear, m.allNear);
            }
        }
        mask.hosts = merge(std::move(mask.hosts));
        mask.anyNear = merge(std::move(mask.anyNear));
    }

    void walkHDiv(int source, int target) {
        const auto& s = nodes[source];
        const auto& t = nodes[target];
        const auto& sm = masks[source];
        const auto& tm = masks[target];
        if (covers(tm.allNear, sm.hosts)) return;
        const bool mixed = overlaps(sm.hosts, tm.anyNear);
        if (!mixed && ngbla::L2Norm(t.center - s.center) > 4 * std::max(t.extent, s.extent)) {
            far[{s.depth, t.depth}][displacement(s, t)].push_back({source, target});
            translatedPairs += std::size_t(s.end - s.first) * (t.end - t.first);
        } else if (s.depth==t.depth&&!s.children.empty()&&!t.children.empty()) {
            for (int childSource : s.children)
                for (int childTarget : t.children)
                    walkHDiv(childSource,childTarget);
        } else if (!s.children.empty() && (t.children.empty() || s.depth < t.depth)) {
            for (int child : s.children) walkHDiv(child, target);
        } else if (!t.children.empty()) {
            for (int child : t.children) walkHDiv(source, child);
        } else {
            for (int row = t.first; row < t.end; ++row) {
                int first = s.first;
                if (mixed) {
                    const auto& excluded = hostNear[hostOfPoint[permutation[row]]];
                    for (int col = s.first; col < s.end; ++col) {
                        const int host = hostOfPoint[permutation[col]];
                        const auto found = std::upper_bound(excluded.begin(), excluded.end(),
                                                            Interval(host, INT_MAX));
                        if (found != excluded.begin() && std::prev(found)->second > host) {
                            if (first < col) direct[row].push_back({first, col});
                            directPairs += col - first;
                            first = col + 1;
                        }
                    }
                }
                if (first < s.end) direct[row].push_back({first, s.end});
                directPairs += s.end - first;
            }
        }
    }

    void groups(FMMDevicePlan& plan, FMMTranslation variant,
                const FMMDeviceTree& src, const FMMDeviceTree& dst,
                const std::vector<int>& srcPools, const std::vector<int>& dstPools,
                int order, LevelPair levels,
                const std::map<Shape, std::vector<Lane>>& byShape,
                const FMMInteractionExclusions* exclusion = nullptr) const {
        for (const auto& [shape, lanes] : byShape) {
            const auto& s0 = nodes[lanes.front().source];
            const auto& t0 = nodes[lanes.front().target];
            const Point dist = t0.center - s0.center;
            auto [len, theta, ignoredPhi] = SphericalCoordinates(dist);
            const double pi = std::acos(-1.);
            const bool flip = theta > pi / 2;
            if (flip) theta = pi - theta;
            ngcore::Array<double> phi(lanes.size());
            ngcore::Array<int> flips(lanes.size()), si(lanes.size()), ti(lanes.size());
            ngcore::Array<FMMExcludedPair> intervals;
            for (std::size_t i = 0; i < lanes.size(); ++i) {
                const auto& s = nodes[lanes[i].source];
                const auto& t = nodes[lanes[i].target];
                const auto [laneLength,laneTheta,lanePhi]=SphericalCoordinates(t.center-s.center);
                phi[i]=lanePhi;
                flips[i]=laneTheta>pi/2;
                si[i] = s.slot;
                ti[i] = t.slot;
                if (exclusion) intervals.Append({interval(s), interval(t)});
            }
            const auto [sl, tl] = levels;
            if (exclusion) {
                plan.AddGroup(variant, kappa, s0.radius, t0.radius, order, order,
                    len, theta, src, srcPools[sl], dst, dstPools[tl], phi, flips, si, ti,
                    intervals, *exclusion);
            } else {
                plan.AddGroup(variant, kappa, s0.radius, t0.radius, order, order,
                    len, theta, src, srcPools[sl], dst, dstPools[tl], phi, flips, si, ti);
            }
        }
    }

public:
    Schedule(std::vector<Point> points, int depth)
        : maxDepth(depth), positions(std::move(points)), permutation(positions.size()),
          slots(depth + 1), direct(positions.size()) {
        std::iota(permutation.begin(), permutation.end(), 0);
        build(0, int(positions.size()), 0, Point(.5, .5, .5), .5);
        // Tiny witness: explicit work owns every same-leaf rectangle and its
        // immediate neighbor in the source/target leaf order. Real fixtures
        // must supply the pre-compression HDiv ownership rectangles instead.
        for (std::size_t i = 0; i < leafIds.size(); ++i) {
            const auto rng = interval(nodes[leafIds[i]]);
            near.push_back({rng, rng});
            if (i) {
                const auto prev = interval(nodes[leafIds[i - 1]]);
                near.push_back({rng, prev});
                near.push_back({prev, rng});
            }
        }
        FMMInteractionExclusions exclusion({near.size(), near.data()});
        walk(0, 0, exclusion);
        if (!translatedPairs || !directPairs)
            throw std::runtime_error("Witness must exercise both translation and direct paths");
    }

    Schedule(std::vector<Point> points, int depth, std::vector<int> hosts,
             const int* rectangles, int rectangleCount, int hostCount)
        : maxDepth(depth), positions(std::move(points)), permutation(positions.size()),
          slots(depth + 1), hostOfPoint(std::move(hosts)), hostNear(hostCount),
          direct(positions.size()) {
        if (positions.empty() || depth < 1 || depth > 12 || hostCount < 1)
            throw std::invalid_argument("Invalid point schedule dimensions");
        for (int host : hostOfPoint)
            if (host < 0 || host >= hostCount) throw std::invalid_argument("Invalid host rank");
        for (int i = 0; i < rectangleCount; ++i) {
            const int* r = rectangles + 4 * i;
            if (r[0] < 0 || r[1] > hostCount || r[2] < 0 || r[3] > hostCount ||
                r[0] >= r[1] || r[2] >= r[3])
                throw std::invalid_argument("Invalid HDiv ownership rectangle");
            for (int h = r[2]; h < r[3]; ++h) hostNear[h].emplace_back(r[0], r[1]);
        }
        for (int h = 0; h < hostCount; ++h) {
            hostNear[h] = merge(std::move(hostNear[h]));
            if (!covers(hostNear[h], {{h, h + 1}}))
                throw std::invalid_argument("Missing host diagonal");
        }
        hostCenters.assign(hostCount,Point(0.,0.,0.));
        std::vector<int> hostPointCounts(hostCount,0);
        for(std::size_t j=0;j<positions.size();++j){
            const int host=hostOfPoint[j];
            hostCenters[host]+=positions[j];
            ++hostPointCounts[host];
        }
        for(int h=0;h<hostCount;++h){
            if(!hostPointCounts[h])throw std::invalid_argument("Missing quadrature sites for a charge host");
            hostCenters[h]*=1./hostPointCounts[h];
        }
        std::iota(permutation.begin(), permutation.end(), 0);
        Point lower = positions.front(), upper = lower;
        for (const auto& point : positions)
            for (int a = 0; a < 3; ++a) {
                if (!std::isfinite(point(a))) throw std::invalid_argument("Nonfinite site");
                lower(a) = std::min(lower(a), point(a));
                upper(a) = std::max(upper(a), point(a));
            }
        const double radius = 0.5 * std::max({upper(0)-lower(0), upper(1)-lower(1), upper(2)-lower(2)});
        if (!(radius > 0)) throw std::invalid_argument("Degenerate bounding cube");
        build(0, int(positions.size()), 0, 0.5 * (lower + upper), radius);
        masks.resize(nodes.size());
        buildMask(0);
        walkHDiv(0, 0);

        std::vector<std::size_t> sizes(hostCount), prefix(hostCount + 1);
        for (int host : hostOfPoint) ++sizes[host];
        std::partial_sum(sizes.begin(), sizes.end(), prefix.begin() + 1);
        std::size_t excluded = 0;
        for (int h = 0; h < hostCount; ++h)
            for (const auto& [first, end] : hostNear[h])
                excluded += sizes[h] * (prefix[end] - prefix[first]);
        if (excluded + translatedPairs + directPairs != positions.size() * positions.size())
            throw std::runtime_error("HDiv site ownership does not cover the directed product");
    }

    void counts(std::size_t* translated, std::size_t* directCount) const {
        *translated = translatedPairs;
        *directCount = directPairs;
    }

    std::shared_ptr<radia_hdiv_python::PointFmmPlan> prepare(int order) const {
        const auto kind=FMM_Device::Gpu;
        const auto device=ngs_gpu::GetDevice();
        if(!device)throw std::runtime_error("Missing registered CUDA queue");
        const auto queue = device->DefaultQueue();
        const auto n = positions.size();
        auto charge = device->NewBuffer<Z>(n);
        auto out = device->NewBuffer<Z>(n);
        auto polar = device->NewBuffer<double>(5 * n);
        auto xyz = device->NewBuffer<double>(6 * n);
        std::vector<double> hp(5 * n), hx(6 * n);
        ngcore::Array<int> first, count, leafSlot;

        for (int id : leafIds) {
            const auto& leaf = nodes[id];
            first.Append(leaf.first);
            count.Append(leaf.end - leaf.first);
            leafSlot.Append(leaf.slot);
            for (int j = leaf.first; j < leaf.end; ++j) {
                const auto& point = positions[permutation[j]];
                fmm_device_detail::PolarGeometry(point - leaf.center, kappa, hp.data() + 5 * j);
                for (int a = 0; a < 3; ++a) hx[6 * j + a] = point(a);
            }
        }
        polar.H2D(hp.data(), hp.size());
        xyz.H2D(hx.data(), hx.size());
        FMMDeviceLeafGeometry geometry{n, polar.Raw(), xyz.Raw(), {}};

        FMMDevicePlan plan;
        FMMDeviceTree src(kind, true), dst(kind, true);
        std::vector<int> sp, tp;
        for (int size : slots) {
            sp.push_back(src.AddPool(order, size));
            tp.push_back(dst.AddPool(order, size));
        }
        const double r = nodes[leafIds.front()].radius;
        SphericalExpansion<Singular, Z> singular(order, kappa, r);
        SphericalExpansion<Regular, Z> regular(order, kappa, r);
        auto p2m = std::make_shared<FMMDeviceP2M>(src, 1, 1, kappa, geometry, charge.Raw(), nullptr, nullptr);
        p2m->AddLevel(src, sp.back(), singular.Scale(), first, count, leafSlot);
        plan.SetP2M(p2m);
        auto l2p = std::make_shared<FMMDeviceL2P>(dst, 1, 1, kappa, geometry, out.Raw());
        l2p->AddLevel(dst, tp.back(), 1 / regular.Scale(), first, count, leafSlot);
        plan.SetL2P(l2p);

        ngcore::Array<int> targets, starts, counts, ranges;
        for (std::size_t row = 0; row < n; ++row) {
            if (direct[row].empty()) continue;
            targets.Append(int(row));
            starts.Append(int(ranges.Size() / 2));
            counts.Append(int(direct[row].size()));
            for (const auto range : direct[row]) {
                ranges.Append(range.begin);
                ranges.Append(range.end - range.begin);
            }
        }
        l2p->AddP2P(*p2m, targets, starts, counts, ranges);
        const auto coeffs = std::size_t(order + 1) * (order + 1);
        for (int level = maxDepth - 1; level >= 0; --level) {
            std::map<Shape, std::vector<Lane>> up;
            for (std::size_t i = 0; i < nodes.size(); ++i)
                if (nodes[i].depth == level)
                    for (int child : nodes[i].children)
                        up[displacement(nodes[child], nodes[i])].push_back({child, int(i)});
            plan.AddZero(src, sp[level], 0, coeffs * slots[level]);
            groups(plan, FMMTranslation::SS, src, src, sp, sp, order, {level + 1, level}, up);
            plan.BeginPass();
        }

        for (int level = 0; level <= maxDepth; ++level)
            plan.AddZero(dst, tp[level], 0, coeffs * slots[level]);
        FMMInteractionExclusions exclusion({near.size(), const_cast<FMMExcludedPair*>(near.data())});
        for (const auto& [levels, shapes] : far)
            groups(plan, FMMTranslation::SR, src, dst, sp, tp, order, levels, shapes,
                   hostOfPoint.empty() ? &exclusion : nullptr);

        for (int level = 0; level < maxDepth; ++level) {
            plan.BeginPass();
            std::map<Shape, std::vector<Lane>> down;
            for (std::size_t i = 0; i < nodes.size(); ++i)
                if (nodes[i].depth == level)
                    for (int child : nodes[i].children)
                        down[displacement(nodes[i], nodes[child])].push_back({int(i), child});
            groups(plan, FMMTranslation::RR, dst, dst, tp, tp, order, {level, level + 1}, down);
        }

        const auto replay = plan.Record(queue);
        return std::make_shared<PointReplay>(queue,charge.Raw(),out.Raw(),polar.Raw(),xyz.Raw(),replay,permutation);
    }
};
}
extern "C" void* CreateHDivPointPlan(int sites,const double* xyz,const int* hosts,
    int hostCount,int rectangleCount,const int* rectangles,int depth,int order) {
    try {
        if(sites<=0||hostCount<=0||depth<1||depth>10||order<1||order>16)
            throw std::invalid_argument("Invalid FMM geometry settings");
        std::vector<Point> points;
        points.reserve(sites);
        for(int i=0;i<sites;++i)points.emplace_back(xyz[3*i],xyz[3*i+1],xyz[3*i+2]);
        Schedule schedule(std::move(points),depth,{hosts,hosts+sites},rectangles,rectangleCount,hostCount);
        return new std::shared_ptr<radia_hdiv_python::PointFmmPlan>(schedule.prepare(order));
    } catch(const std::exception& ex) {
        std::fprintf(stderr,"%s\n",ex.what());
        return nullptr;
    }
}

extern "C" void DropHDivPointPlan(void* handle) {
    delete static_cast<std::shared_ptr<radia_hdiv_python::PointFmmPlan>*>(handle);
}
