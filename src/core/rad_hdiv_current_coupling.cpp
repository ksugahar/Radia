#include "rad_hdiv_current_coupling.h"
#include "rad_hdiv_vim.h"
#include "rad_parallel.h"

extern "C" {
#include "../ext/HACApK/cHACApK_cpp.h"
#include "../ext/HACApK/cHACApK_calc_entry_ij.h"
}

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iterator>
#include <utility>
#include <limits>
#include <new>
#include <stdexcept>

namespace {
using Vec = RadHDivCurrentCoupling::Vec;
std::atomic<std::uint64_t> next_generation{1};

struct SourceMoments {
    std::uint64_t generation = 0;
    int tet = -1;
    Vec point{};
    Vec normal_potential{};
    Vec crossed_moment{};
};

struct Frame {
    st_cHACApK_leafmtxp matrix = static_cast<st_cHACApK_leafmtxp>(HACApK_alloc_leafmtxp());
    st_cHACApK_lcontrol control = static_cast<st_cHACApK_lcontrol>(HACApK_alloc_lcontrol());

    Frame() = default;
    Frame(const Frame&) = delete;
    Frame& operator=(const Frame&) = delete;

    ~Frame() {
        HACApK_free_hmatrix_wrapper(matrix, control);
        HACApK_free_leafmtxp(matrix);
        HACApK_free_lcontrol(control);
    }

    void Prepare(double* points, const double* radii, int count, const RadHACApKParams& p) {
        cHACApK_set_point_radius(radii);
        if (!matrix || !control ||
            HACApK_build_geometry_wrapper(matrix, control, points, count, p.leaf_size, p.eta) != 0 ||
            !matrix->st_clt_root)
            throw std::runtime_error("tetrahedral coupling cluster build failed");
    }
};

struct CallbackReset {
    ~CallbackReset() {
        cHACApK_set_point_radius(nullptr);
        cHACApK_set_sym_fill(0);
        cHACApK_set_index_set_entries(nullptr, nullptr);
        RadHACApKCallback::ClearGlobalState();
    }
};

SourceMoments& CachedMoments(int tet, const Vec& point) {
    // The same tetrahedron and target integration point occur for multiple
    // local RT0 and BDM shapes during leaf fill. Cache only geometry moments.
    thread_local std::array<SourceMoments, 512> slots;
    std::size_t index = static_cast<std::size_t>(tet);
    for (double x : point)
        index = (index ^ std::hash<double>{}(x)) * std::size_t{16777619};
    return slots[index % slots.size()];
}


Vec Add(const Vec& a, const Vec& b) {
    return {a[0]+b[0], a[1]+b[1], a[2]+b[2]};
}
Vec Sub(const Vec& a, const Vec& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
Vec Scale(const Vec& a, double s) {
    return {s*a[0], s*a[1], s*a[2]};
}
Vec Cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double Dot(const Vec& a, const Vec& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Vec Read(const std::vector<double>& values, int i) {
    const auto k = 3*static_cast<std::size_t>(i);
    return {values[k], values[k+1], values[k+2]};
}
bool Finite(const std::vector<double>& data) {
    return std::all_of(data.begin(), data.end(), [](double x) { return std::isfinite(x); });
}
}

RadHDivCurrentCoupling::RadHDivCurrentCoupling(
    const std::vector<int>& offsets, const std::vector<double>& targets,
    const std::vector<double>& weighted_shapes, const std::vector<double>& vertices,
    const std::vector<int>& tets, const std::vector<double>& coefficients,
    const std::vector<int>& dofs, int current_count)
    : generation_(next_generation.fetch_add(1, std::memory_order_relaxed)), offsets_(offsets)
{
    if (offsets.size() < 2 || offsets.front() != 0 || offsets.back() < 1 ||
        !std::is_sorted(offsets.begin(), offsets.end()) ||
        targets.size() != 3*static_cast<std::size_t>(offsets.back()) ||
        weighted_shapes.size() != targets.size() || vertices.size()%3 ||
        tets.empty() || tets.size()%4 || tets.size() != coefficients.size() ||
        tets.size() != dofs.size() || current_count < 1 ||
        offsets.size()+static_cast<std::size_t>(current_count) > std::numeric_limits<int>::max() ||
        !Finite(targets) || !Finite(weighted_shapes) || !Finite(vertices) || !Finite(coefficients))
        throw std::invalid_argument("invalid tetrahedral coupling arrays");

    for (int q = 0; q < offsets.back(); ++q) {
        targets_.push_back(Read(targets, q));
        shapes_.push_back(Read(weighted_shapes, q));
    }
    supports_.resize(current_count);
    tetrahedra_.resize(tets.size()/4);
    for (std::size_t e = 0; e < tetrahedra_.size(); ++e) {
        Tet& tet = tetrahedra_[e];
        tet.center = {};
        for (int k = 0; k < 4; ++k) {
            const int vertex = tets[4*e+k];
            const int dof = dofs[4*e+k];
            if (vertex < 0 || static_cast<std::size_t>(vertex) >= vertices.size()/3 ||
                dof < -1 || dof >= current_count)
                throw std::invalid_argument("tetrahedral coupling index outside its space");
            Vec point = Read(vertices, vertex);
            tet.vertices[k] = point;
            tet.center = Add(tet.center, Scale(point, 0.25));
            if (dof >= 0)
                supports_[dof].push_back({static_cast<int>(e), k, coefficients[4*e+k]});
        }
        for (Vec& vertex : tet.vertices)
            vertex = Sub(vertex, tet.center);
        for (int k = 0; k < 4; ++k) {
            Face& face = tet.faces[k];
            Vec points[3];
            int f = 0;
            for (int i = 0; i < 4; ++i)
                if (i != k)
                    points[f++] = tet.vertices[i];
            Vec normal = Cross(Sub(points[1], points[0]), Sub(points[2], points[0]));
            const double area = std::sqrt(Dot(normal, normal));
            const double orientation = Dot(normal, Sub(tet.vertices[k], points[0]));
            if (!(area > 0) || !std::isfinite(area) || orientation == 0)
                throw std::invalid_argument("degenerate tetrahedron in coupling");
            face.normal = Scale(normal, (orientation > 0 ? -1.0 : 1.0)/area);
            for (int i = 0; i < 3; ++i)
                std::copy(points[i].begin(), points[i].end(), face.vertices[i]);
        }
    }
    for (const auto& support : supports_)
        if (support.empty())
            throw std::invalid_argument("current DOF has no tetrahedral support");
}

int RadHDivCurrentCoupling::MagnetizationCount() const { return static_cast<int>(offsets_.size()-1); }
int RadHDivCurrentCoupling::CurrentCount() const { return static_cast<int>(supports_.size()); }

void RadHDivCurrentCoupling::IntegrateFaces(const Vec& point, int element,
                                           Vec& normal_potential, Vec& crossed_moment) const {
    SourceMoments& cached = CachedMoments(element, point);
    if (cached.generation != generation_ || cached.tet != element || cached.point != point) {
        const Tet& tet = tetrahedra_[element];
        const Vec observation = Sub(point, tet.center);
        SourceMoments moments{generation_, element, point};
        for (const Face& face : tet.faces) {
            const double potential = rad_hdiv::TriPotential(face.vertices, observation.data());
            Vec moment;
            rad_hdiv::TriMoment1(face.vertices, observation.data(), moment.data());
            moments.normal_potential = Add(moments.normal_potential, Scale(face.normal, potential));
            moments.crossed_moment = Add(moments.crossed_moment, Cross(moment, face.normal));
        }
        cached = moments;
    }
    normal_potential = cached.normal_potential;
    crossed_moment = cached.crossed_moment;
}

RadHDivCurrentCoupling::Vec RadHDivCurrentCoupling::Field(
    const Vec& point, const std::vector<Support>& support) const
{
    // curl_x of the vector potential equals the sum of face potentials with
    // density J x n. The volume curl of each scalar multiple of y-v is zero.
    // Analytic source integration is finite even inside the tetrahedron.
    Vec field{};
    for (const Support& local : support) {
        Vec normal_potential, crossed_moment;
        IntegrateFaces(point, local.tet, normal_potential, crossed_moment);
        const Vec contribution = Sub(crossed_moment,
                                     Cross(tetrahedra_[local.tet].vertices[local.opposite],
                                           normal_potential));
        field = Add(field, Scale(contribution, local.coefficient));
    }
    // C maps to H, since the energy formulation carries mu0 explicitly.
    return Scale(field, 0.079577471545947667884);
}

double RadHDivCurrentCoupling::Entry(int magnetic, int current) const {
    if (magnetic < 0 || magnetic >= MagnetizationCount() ||
        current < 0 || current >= CurrentCount())
        throw std::out_of_range("tetrahedral coupling entry outside its space");
    double value = 0.0;
    for (int q = offsets_[magnetic]; q < offsets_[magnetic+1]; ++q)
        value += Dot(shapes_[q], Field(targets_[q], supports_[current]));
    if (!std::isfinite(value))
        throw std::runtime_error("nonfinite tetrahedral coupling entry");
    return value;
}

void RadHDivCurrentCoupling::EntryBlock(
    int nr, int nc, const int* rows, const int* columns, double* out) const {
    struct Target {
        int row;
        int sample;
    };
    struct Source {
        int column;
        Support support;
    };
    std::vector<Target> target;
    std::vector<Source> source;
    for (int r = 0; r < nr; ++r) {
        const int magnetic = rows[r]-1;
        if (magnetic < 0 || magnetic >= MagnetizationCount())
            throw std::out_of_range("tetrahedral coupling block row outside its space");
        for (int q = offsets_[magnetic]; q < offsets_[magnetic+1]; ++q)
            target.push_back({r, q});
    }
    for (int c = 0; c < nc; ++c) {
        const int current = columns[c]-1-MagnetizationCount();
        if (current < 0 || current >= CurrentCount())
            throw std::out_of_range("tetrahedral coupling block column outside its space");
        for (const auto& support : supports_[current])
            source.push_back({c, support});
    }
    std::sort(target.begin(), target.end(), [&](const Target& a, const Target& b) {
        return targets_[a.sample] < targets_[b.sample];
    });
    std::sort(source.begin(), source.end(), [](const Source& a, const Source& b) {
        return a.support.tet < b.support.tet;
    });

    // Each physical target point and source tetrahedron occurs in multiple
    // local shape functions. Share the analytic integral across the full ACA
    // entry set or dense leaf before pairing it with those local shapes.
    const std::size_t entries = static_cast<std::size_t>(nr)*nc;
    std::fill_n(out, entries, 0.0);
    for (auto t = target.begin(); t != target.end();) {
        const Vec& point = targets_[t->sample];
        const auto t_end = std::find_if(t+1, target.end(), [&](const Target& next) {
            return targets_[next.sample] != point;
        });
        for (auto s = source.begin(); s != source.end();) {
            const int element = s->support.tet;
            const auto s_end = std::find_if(s+1, source.end(), [element](const Source& next) {
                return next.support.tet != element;
            });
            Vec normal_potential, crossed_moment;
            IntegrateFaces(point, element, normal_potential, crossed_moment);
            for (; s != s_end; ++s) {
                const Vec& vertex = tetrahedra_[element].vertices[s->support.opposite];
                const Vec field = Scale(Sub(crossed_moment, Cross(vertex, normal_potential)),
                                        0.079577471545947667884*s->support.coefficient);
                for (auto sample = t; sample != t_end; ++sample)
                    out[static_cast<std::size_t>(sample->row)*nc+s->column] +=
                        Dot(shapes_[sample->sample], field);
            }
        }
        t = t_end;
    }
    if (!std::all_of(out, out+entries, [](double value) { return std::isfinite(value); }))
        throw std::runtime_error("nonfinite tetrahedral coupling block entry");
}

double RadHDivCurrentCoupling::GetInteractionMatrixElement(int row, int column) const {
    const int split = MagnetizationCount();
    if (row < split && column >= split) return Entry(row, column-split);
    if (column < split && row >= split) return Entry(column, row-split);
    return 0.0;
}

void RadHDivCurrentCoupling::ExtractCoordinates() {
    m_ndof = m_n_elem = MagnetizationCount()+CurrentCount();
    m_coordinates.resize(3*static_cast<std::size_t>(m_ndof));
    m_pointRadius.resize(m_ndof);
    m_dof_offset.resize(static_cast<std::size_t>(m_ndof)+1);
    std::vector<Vec> points;
    for (int i = 0; i < m_ndof; ++i) {
        points.clear();
        if (i < MagnetizationCount()) {
            points.insert(points.end(), targets_.begin()+offsets_[i], targets_.begin()+offsets_[i+1]);
        } else {
            for (const Support& support : supports_[i-MagnetizationCount()]) {
                const Tet& tet = tetrahedra_[support.tet];
                for (const Vec& vertex : tet.vertices) points.push_back(Add(vertex, tet.center));
            }
        }
        if (points.empty())
            throw std::invalid_argument("magnetization DOF has no quadrature samples");
        Vec center{};
        for (const Vec& point : points) center = Add(center, point);
        center = Scale(center, 1.0/points.size());
        std::copy(center.begin(), center.end(), m_coordinates.begin()+3*static_cast<std::size_t>(i));
        double radius = 0.0;
        for (const Vec& point : points) {
            const Vec distance = Sub(point, center);
            radius = std::max(radius, std::sqrt(Dot(distance, distance)));
        }
        m_pointRadius[i] = radius;
        m_dof_offset[i] = i;
    }
    m_dof_offset[m_ndof] = m_ndof;
}

void RadHDivCurrentCoupling::InitializeInvChi() {
    m_inv_chi.assign(m_ndof, 0.0);
}

void RadHDivCurrentCoupling::BuildCoupling(const RadHACApKParams& parameters) {
    const auto start = std::chrono::steady_clock::now();
    std::lock_guard<std::mutex> lock(RadHACApKCallback::OperationMutex());
    ngcore::RegionTaskManager task_manager(radia::GetMaxThreads());
    FreeResources();
    CallbackReset reset;
    RadHACApKCallback::DiagnosticClusterStrategy diagnostic_strategy;
    ExtractCoordinates();
    InitializeInvChi();

    const int nm = MagnetizationCount(), nj = CurrentCount();
    Frame magnetic, current, cross;
    magnetic.Prepare(m_coordinates.data(), m_pointRadius.data(), nm, parameters);
    current.Prepare(m_coordinates.data()+3*static_cast<std::size_t>(nm),
                    m_pointRadius.data()+nm, nj, parameters);
    cHACApK_set_point_radius(nullptr);
    if (!cross.matrix)
        throw std::bad_alloc();

    auto* control = magnetic.control;
    control->param[62] = control->param[63] = parameters.max_rank;
    control->param[71] = parameters.aca_eps;
    int leaves[5]{}, depth = 0;
    const int count = std::max(nm, nj);
    const auto left = magnetic.matrix->st_clt_root, right = current.matrix->st_clt_root;
    cHACApK_count_lntmx(left, right, control->param, control->lpmd, leaves, count, 1, &depth);
    cross.matrix->nd = m_ndof;
    cross.matrix->nlf = leaves[1]+leaves[2];
    if (cross.matrix->nlf <= 0)
        throw std::runtime_error("tetrahedral coupling block partition is empty");
    cross.matrix->st_lf = static_cast<st_cHACApK_leafmtx*>(
        std::calloc(static_cast<std::size_t>(cross.matrix->nlf)+1, sizeof(st_cHACApK_leafmtx)));
    if (!cross.matrix->st_lf)
        throw std::bad_alloc();
    for (int i = 1; i <= cross.matrix->nlf; ++i) {
        cross.matrix->st_lf[i] = static_cast<st_cHACApK_leafmtx>(
            std::calloc(1, sizeof(st_cHACApK_leafmtx_t)));
        if (!cross.matrix->st_lf[i])
            throw std::bad_alloc();
    }
    std::fill(std::begin(leaves), std::end(leaves), 0);
    int found = 0;
    depth = 0;
    cHACApK_generate_leafmtx(cross.matrix->st_lf, left, right, control->param, control->lpmd,
                            leaves, count, 1, &found, &depth);
    if (found != cross.matrix->nlf)
        throw std::runtime_error("tetrahedral coupling block partition count changed");
    cHACApK_sort_leafmtx(cross.matrix->st_lf, found);

    // ACA+ looks up both axes through one permutation. Embed rectangular
    // column offsets before fill so dense and compressed leaves use the same IDs.
    auto* ordering = static_cast<int*>(std::realloc(control->lod,
                                         (static_cast<std::size_t>(m_ndof)+1)*sizeof(int)));
    if (!ordering)
        throw std::bad_alloc();
    control->lod = ordering;
    for (int j = 1; j <= nj; ++j) ordering[nm+j] = current.control->lod[j]+nm;
    for (int i = 1; i <= found; ++i) cross.matrix->st_lf[i]->nstrtt += nm;
    if (RadHACApKCallback::PartitionOnly()) {
        RadHACApKCallback::TraceGeometry(cross.matrix, left, right, nm);
        throw std::runtime_error("HACApK partition diagnostic completed without fill");
    }
    RadHACApKCallback::ClearCallbackException();
    RadHACApKCallback::SetCurrentManager(this);
    cHACApK_set_sym_fill(0);
    cHACApK_set_index_set_entries(
        [](int nr, int nc, const int* rows, const int* columns, double* out, void* context) {
            const auto& self = *static_cast<RadHDivCurrentCoupling*>(context);
            try {
                self.EntryBlock(nr, nc, rows, columns, out);
            } catch (...) {
                RadHACApKCallback::CaptureCallbackException();
                std::fill_n(out, static_cast<std::size_t>(nr)*nc,
                            std::numeric_limits<double>::quiet_NaN());
            }
        }, this);
    int row_min = nm+1, row_end = 0;
    cHACApK_fill_leafmtx_hyp(cross.matrix->st_lf, 0, control->param, 1.0,
                            control->lpmd, leaves, ordering, ordering,
                            m_ndof, found, &row_min, &row_end, control->lthr);
    RadHACApKCallback::RethrowCallbackException();
    RadHACApKCallback::TraceGeometry(cross.matrix, left, right, nm);

    // The library's symmetric product accepts the populated upper block and
    // applies its exact transpose. Offsets embed only the rectangular leaves;
    // the two structural zero sectors and the transposed leaves need no storage.
    RadHACApKStats stats;
    stats.n_leaves = found;
    stats.n_dof = m_ndof;
    std::size_t words = 0;
    for (int i = 1; i <= found; ++i) {
        auto* leaf = cross.matrix->st_lf[i];
        if (!leaf->a1 || (leaf->ltmtx == 1 && !leaf->a2))
            throw std::runtime_error("tetrahedral coupling leaf fill failed");
        if (leaf->ltmtx == 1) {
            ++stats.n_lowrank;
            stats.max_rank = std::max(stats.max_rank, leaf->kt);
            words += (static_cast<std::size_t>(leaf->ndl)+leaf->ndt)*leaf->kt;
        } else {
            ++stats.n_dense;
            words += static_cast<std::size_t>(leaf->ndl)*leaf->ndt;
        }
    }
    cross.matrix->ktmax = stats.max_rank;
    cross.matrix->nlfkt = stats.n_lowrank;
    stats.memory_mb = static_cast<double>(words)*sizeof(double)/(1024.0*1024.0);
    stats.dense_memory_mb = static_cast<double>(nm)*nj*sizeof(double)/(1024.0*1024.0);
    stats.compression = stats.memory_mb/stats.dense_memory_mb;
    stats.build_time = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();

    m_control = std::exchange(magnetic.control, nullptr);
    m_leafmtxp = std::exchange(cross.matrix, nullptr);
    m_stats = stats;
    m_valid = true;
}

std::vector<double> RadHDivCurrentCoupling::Apply(const std::vector<double>& input, bool transpose) {
    const int nm = MagnetizationCount();
    const int nj = CurrentCount();
    if (!IsValid() || input.size() != static_cast<std::size_t>(transpose ? nm : nj) || !Finite(input))
        throw std::invalid_argument("invalid compressed coupling input");
    std::vector<double> x(static_cast<std::size_t>(nm)+nj), y;
    std::copy(input.begin(), input.end(), x.begin()+(transpose ? 0 : nm));
    MatVecSymMany(x, 1, y);
    return transpose ? std::vector<double>(y.begin()+nm, y.end())
                     : std::vector<double>(y.begin(), y.begin()+nm);
}
