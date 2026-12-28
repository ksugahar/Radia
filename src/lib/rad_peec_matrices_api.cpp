/*
 * rad_peec_matrices_api.cpp
 *
 * nanobind Python bindings for PEEC matrix construction
 *
 * Style follows radia_ngsolve.cpp pattern for consistency.
 *
 * Part of Radia project
 */

#include "rad_nanobind_array.h"
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <limits>

#include "rad_peec_matrices.h"
#include "rad_peec_axisym.h"
#include "rad_peec_tet.h"
#include "rad_peec_prima.h"
#include "rad_parallel.h"

namespace nb = nanobind;

using namespace radia;


//=========================================================================
// PRIMA reduction helpers (rad_peec_prima.h)
//=========================================================================
namespace {


peec_prima::PortModelInput PrimaInput(std::vector<double> L, std::vector<double> R,
                                      ConstNumpyArray<int> branch_nodes, std::size_t n_nodes,
                                      const std::vector<int>& port_plus,
                                      const std::vector<int>& port_minus) {
    if (branch_nodes.ndim() != 2 || branch_nodes.shape(1) != 2)
        throw std::invalid_argument("branch_nodes must have shape (n_branch, 2)");
    peec_prima::PortModelInput in;
    in.n_branch = R.size();
    if (static_cast<std::size_t>(branch_nodes.shape(0)) != in.n_branch)
        throw std::invalid_argument("branch_nodes rows must equal the branch count");
    in.L = std::move(L);
    in.R = std::move(R);
    in.branch_nodes.assign(branch_nodes.data(), branch_nodes.data() + branch_nodes.size());
    in.n_nodes = n_nodes;
    in.port_plus = port_plus;
    in.port_minus = port_minus;
    return in;
}

nb::dict PrimaReduceToDict(const peec_prima::PortModelInput& in, std::size_t order, double s0) {
    peec_prima::ReducedModel r;
    {
        nb::gil_scoped_release release;
        SuspendTaskManager suspended_workers;   // LAPACK owns the threads of the dense solve
#if defined(HAVE_LAPACK) && defined(RADIA_BLAS_MKL)
        // The caller's TaskManager budget also applies while its workers are suspended.
        struct LocalBlasThreads {
            int previous;
            explicit LocalBlasThreads(int threads)
                : previous(radia_blas_set_num_threads_local(threads)) {}
            ~LocalBlasThreads() { radia_blas_set_num_threads_local(previous); }
        } blas_threads(in.n_branch >= 1024 ? GetMaxThreads() : 1);
#endif
        r = peec_prima::Reduce(in, order, s0);
    }
    const auto q = static_cast<std::ptrdiff_t>(r.q), p = static_cast<std::ptrdiff_t>(r.n_ports);
    const auto nf = static_cast<std::ptrdiff_t>(r.n_full);
    auto V = NumpyOutput<double>({nf, q});
    auto E = NumpyOutput<double>({q, q});
    auto G = NumpyOutput<double>({q, q});
    auto B = NumpyOutput<double>({q, p});
    std::copy(r.V.begin(), r.V.end(), V.data());
    std::copy(r.E.begin(), r.E.end(), E.data());
    std::copy(r.G.begin(), r.G.end(), G.data());
    std::copy(r.B.begin(), r.B.end(), B.data());
    nb::dict d;
    d["V"] = V; d["E"] = E; d["G"] = G; d["B"] = B;
    d["q"] = r.q; d["n_full"] = r.n_full; d["s0"] = s0;
    d["deflated"] = r.deflated;
    d["max_solve_residual"] = r.max_solve_residual;
    d["min_E_eig_over_max"] = r.min_E_eig_over_max;
    return d;
}

}  // namespace

//=========================================================================
// Python Wrapper Classes
//=========================================================================

/**
 * Python-friendly PEEC Matrix Builder
 *
 * Wraps PEECMatrixBuilder with numpy array returns.
 */
class PyPEECBuilder {
public:
    explicit PyPEECBuilder(int volume_order=0, int oriented_box_order=0)
        : builder_(std::make_unique<PEECMatrixBuilder>()), matrices_built_(false) {
        if(volume_order) builder_->EnableVolumeKernel(volume_order);
        if(oriented_box_order) builder_->EnableOrientedBoxKernel(oriented_box_order);
    }
    void set_last_width_dir(double x, double y, double z) { builder_->SetLastSegmentWidthDir(x, y, z); }
    double inductance_entry(int i,int j) const { return builder_->InductanceEntry(i,j); }
    nb::dict oriented_box_trace(int i, int j) const {
        const auto t = builder_->TraceOrientedBoxEntry(i, j);
        nb::dict d;
        d["composite"] = t.composite; d["splits"] = t.splits; d["leaves"] = t.leaves;
        d["straddling_leaves"] = t.straddling_leaves; d["contained_top"] = t.contained_top;
        d["contained_descendants"] = t.contained_descendants;
        d["cross_axes_skipped"] = t.cross_axes_skipped; d["cross_axes_evaluated"] = t.cross_axes_evaluated;
        return d;
    }

    /**
     * Add a conductor segment
     *
     * Args:
     *   center: Segment center [x, y, z] in meters
     *   direction: Unit direction vector [dx, dy, dz]
     *   length: Segment length [m]
     *   width: Cross-section width [m]
     *   height: Cross-section height [m]
     *   sigma: Conductivity [S/m] (default: 5.8e7 for copper)
     *   cross_section_type: 0 = rectangular (default), 1 = circular
     */
    void add_segment(nb::handle center_input,
                     nb::handle direction_input,
                     double length,
                     double width,
                     double height,
                     double sigma = 5.8e7,
                     int cross_section_type = 0) {
        auto center = ContiguousNumpyInput<double>(center_input);
        auto direction = ContiguousNumpyInput<double>(direction_input);
        auto c = CheckedNumpyView<1>(center);
        auto d = CheckedNumpyView<1>(direction);

        CrossSectionType type = (cross_section_type == 1)
                                    ? CrossSectionType::CIRCULAR
                                    : CrossSectionType::RECTANGULAR;

        PEECSegment seg;
        seg.center = TVector3d(c(0), c(1), c(2));
        seg.direction = TVector3d(d(0), d(1), d(2));
        seg.length = length;
        seg.width = width;
        seg.height = height;
        seg.sigma = sigma;
        seg.cross_section_type = type;

        builder_->AddSegment(seg);
        matrices_built_ = false;
    }

    /**
     * Add a charge node
     */
    void add_node(nb::handle position_input, double area) {
        auto position = ContiguousNumpyInput<double>(position_input);
        auto p = CheckedNumpyView<1>(position);

        PEECNode node;
        node.position = TVector3d(p(0), p(1), p(2));
        node.area = area;

        builder_->AddNode(node);
        matrices_built_ = false;
    }

    /**
     * Add a 2D surface panel (triangle or quadrilateral)
     *
     * Args:
     *   vertices: List of 3 or 4 vertices [[x,y,z], ...] in meters
     */
    void add_panel(nb::list vertices) {
        std::vector<TVector3d> verts;
        for (auto item : vertices) {
            const auto coordinates = ContiguousNumpyInput<double>(item);
            auto v = CheckedNumpyView<1>(coordinates);
            verts.push_back(TVector3d(v(0), v(1), v(2)));
        }

        if (verts.size() != 3 && verts.size() != 4) {
            throw std::invalid_argument("Panel must have 3 or 4 vertices");
        }

        for (const auto& vertex : verts) {
            if (!std::isfinite(vertex.x) || !std::isfinite(vertex.y) || !std::isfinite(vertex.z))
                throw std::invalid_argument("PEEC panel vertices must be finite");
        }
        PEECPanel panel(verts);
        if (!std::isfinite(panel.area) || panel.area <= 0.0)
            throw std::invalid_argument("PEEC panel area must be finite and positive");
        builder_->AddPanel(panel);
        matrices_built_ = false;
    }

    /**
     * Generate face panels from segment box surfaces
     *
     * Automatically creates quad panels from each segment's rectangular
     * cross-section extruded along its length.
     *
     * Args:
     *   mode: Panel generation mode
     *     0 = 6 faces (all box surfaces)
     *     1 = 2 faces (top + bottom) — inter-layer capacitance
     *     2 = 4 faces (top + bottom + left + right) — inter-turn + inter-layer
     *   eps_r: Relative permittivity for P matrix scaling (e.g., 4.4 for FR4)
     *
     * Returns number of panels generated.
     */
    int generate_face_panels(int mode = 2, double eps_r = 1.0) {
        builder_->GenerateFacePanels(mode, eps_r);
        matrices_built_ = false;
        return builder_->NumPanels();
    }

    /**
     * Create wire segments along a straight path
     *
     * Returns number of segments created.
     */
    int create_wire(nb::handle start_input,
                    nb::handle end_input,
                    double width,
                    double height,
                    int n_segments,
                    double sigma = 5.8e7) {
        auto start = ContiguousNumpyInput<double>(start_input);
        auto end = ContiguousNumpyInput<double>(end_input);
        auto s = CheckedNumpyView<1>(start);
        auto e = CheckedNumpyView<1>(end);

        TVector3d p1(s(0), s(1), s(2));
        TVector3d p2(e(0), e(1), e(2));

        auto segments = CreateWireSegments(p1, p2, width, height, n_segments, sigma);
        builder_->AddSegments(segments);
        matrices_built_ = false;

        return static_cast<int>(segments.size());
    }

    /**
     * Create circular loop segments
     *
     * Returns number of segments created.
     */
    int create_loop(nb::handle center_input,
                    double radius,
                    nb::handle normal_input,
                    double width,
                    double height,
                    int n_segments,
                    double sigma = 5.8e7) {
        auto center = ContiguousNumpyInput<double>(center_input);
        auto normal = ContiguousNumpyInput<double>(normal_input);
        auto c = CheckedNumpyView<1>(center);
        auto n = CheckedNumpyView<1>(normal);

        TVector3d ctr(c(0), c(1), c(2));
        TVector3d nrm(n(0), n(1), n(2));

        auto segments = CreateLoopSegments(ctr, radius, nrm, width, height, n_segments, sigma);
        builder_->AddSegments(segments);
        matrices_built_ = false;

        return static_cast<int>(segments.size());
    }

    // ========== Topology-aware methods ==========

    /**
     * Add a node at a given position
     *
     * Returns node ID (auto-incrementing).
     */
    int add_node_at(double x, double y, double z, double area = 0.0) {
        TVector3d pos(x, y, z);
        int id = builder_->AddNodeAt(pos, area);
        matrices_built_ = false;
        return id;
    }

    /**
     * Add a segment connecting two nodes
     */
    void add_connected_segment(int node_from, int node_to,
                               double width, double height,
                               double sigma = 5.8e7,
                               int cross_section_type = 0,
                               int nwinc = 1, int nhinc = 1) {
        CrossSectionType type = (cross_section_type == 1)
                                    ? CrossSectionType::CIRCULAR
                                    : CrossSectionType::RECTANGULAR;
        builder_->AddConnectedSegment(node_from, node_to, width, height, sigma, type, nwinc, nhinc);
        matrices_built_ = false;
    }

    /**
     * Add a port between two nodes
     *
     * Returns port ID.
     */
    int add_port(int node_positive, int node_negative) {
        int id = builder_->AddPort(node_positive, node_negative);
        matrices_built_ = false;
        return id;
    }

    void fill_segment_geometry(nb::dict& result) const {
        const auto& segs = builder_->GetSegments();
        int n_seg = static_cast<int>(segs.size());

        // Connectivity (node_from, node_to)
        auto seg_nodes = NumpyOutput<int>({n_seg, 2});
        auto sn_buf = seg_nodes.view<nb::ndim<2>>();

        // Geometry arrays
        auto seg_centers = NumpyOutput<double>({n_seg, 3});
        auto seg_directions = NumpyOutput<double>({n_seg, 3});
        auto seg_lengths = NumpyOutput<double>({n_seg});
        auto seg_widths = NumpyOutput<double>({n_seg});
        auto seg_heights = NumpyOutput<double>({n_seg});
        auto seg_sigmas = NumpyOutput<double>({n_seg});

        auto sc_buf = seg_centers.view<nb::ndim<2>>();
        auto sd_buf = seg_directions.view<nb::ndim<2>>();
        auto sl_buf = seg_lengths.view<nb::ndim<1>>();
        auto sw_buf = seg_widths.view<nb::ndim<1>>();
        auto sh_buf = seg_heights.view<nb::ndim<1>>();
        auto ss_buf = seg_sigmas.view<nb::ndim<1>>();

        for (int i = 0; i < n_seg; ++i) {
            sn_buf(i, 0) = segs[i].node_from;
            sn_buf(i, 1) = segs[i].node_to;

            sc_buf(i, 0) = segs[i].center.x;
            sc_buf(i, 1) = segs[i].center.y;
            sc_buf(i, 2) = segs[i].center.z;

            sd_buf(i, 0) = segs[i].direction.x;
            sd_buf(i, 1) = segs[i].direction.y;
            sd_buf(i, 2) = segs[i].direction.z;

            sl_buf(i) = segs[i].length;
            sw_buf(i) = segs[i].width;
            sh_buf(i) = segs[i].height;
            ss_buf(i) = segs[i].sigma;
        }

        result["segment_nodes"] = seg_nodes;
        result["segment_centers"] = seg_centers;
        result["segment_directions"] = seg_directions;
        result["segment_lengths"] = seg_lengths;
        result["segment_widths"] = seg_widths;
        result["segment_heights"] = seg_heights;
        result["segment_sigmas"] = seg_sigmas;
    }

    nb::dict segment_geometry() const {
        nb::dict result;
        fill_segment_geometry(result);
        const auto& segments = builder_->GetSegments();
        auto parents = NumpyOutput<int>({static_cast<std::ptrdiff_t>(segments.size())});
        auto cross_sections = NumpyOutput<int>({static_cast<std::ptrdiff_t>(segments.size())});
        auto parent = parents.view<nb::ndim<1>>();
        auto cross_section = cross_sections.view<nb::ndim<1>>();
        for (std::ptrdiff_t i = 0; i < parent.shape(0); ++i) {
            parent(i) = segments[i].parent_segment;
            cross_section(i) = static_cast<int>(segments[i].cross_section_type);
        }
        result["segment_parent"] = parents;
        result["segment_cross_section"] = cross_sections;
        return result;
    }

    /**
     * Build PEEC matrices with topology information
     *
     * Returns dict with L, R, P (optional), incidence matrix (CSR), ports.
     */
    nb::dict build_topology(bool include_star = false, double eps_eff = 1.0) {
        matrices_ = builder_->Build(include_star, eps_eff);
        matrices_built_ = true;

        int n_loop = matrices_.n_loop;
        int n_star = matrices_.n_star;

        nb::dict result;

        // L matrix
        auto L = NumpyOutput<double>({n_loop, n_loop});
        auto L_buf = L.view<nb::ndim<2>>();
        for (int i = 0; i < n_loop; ++i) {
            for (int j = 0; j < n_loop; ++j) {
                L_buf(i, j) = matrices_.L[i * n_loop + j];
            }
        }
        result["L"] = L;

        // R vector (diagonal)
        auto R = NumpyOutput<double>({n_loop});
        auto R_buf = R.view<nb::ndim<1>>();
        for (int i = 0; i < n_loop; ++i) {
            R_buf(i) = matrices_.R[i];
        }
        result["R"] = R;

        // P matrix (optional)
        if (include_star && n_star > 0) {
            auto P = NumpyOutput<double>({n_star, n_star});
            auto P_buf = P.view<nb::ndim<2>>();
            for (int i = 0; i < n_star; ++i) {
                for (int j = 0; j < n_star; ++j) {
                    P_buf(i, j) = matrices_.P[i * n_star + j];
                }
            }
            result["P"] = P;

            // M_LS matrix (Loop-Star coupling)
            auto M_LS = NumpyOutput<double>({n_loop, n_star});
            auto MLS_buf = M_LS.view<nb::ndim<2>>();
            for (int i = 0; i < n_loop; ++i) {
                for (int j = 0; j < n_star; ++j) {
                    MLS_buf(i, j) = matrices_.M_LS[i * n_star + j];
                }
            }
            result["M_LS"] = M_LS;
        } else {
            result["P"] = nb::none();
            result["M_LS"] = nb::none();
        }

        // Incidence matrix (CSR format)
        int n_junction = matrices_.n_junction;
        result["n_junction"] = n_junction;

        {
            int indptr_size = static_cast<int>(matrices_.incidence_indptr.size());
            auto indptr = NumpyOutput<int>({indptr_size});
            auto ip_buf = indptr.view<nb::ndim<1>>();
            for (int i = 0; i < indptr_size; ++i) {
                ip_buf(i) = matrices_.incidence_indptr[i];
            }
            result["incidence_indptr"] = indptr;
        }

        {
            int indices_size = static_cast<int>(matrices_.incidence_indices.size());
            auto indices = NumpyOutput<int>({indices_size});
            auto idx_buf = indices.view<nb::ndim<1>>();
            for (int i = 0; i < indices_size; ++i) {
                idx_buf(i) = matrices_.incidence_indices[i];
            }
            result["incidence_indices"] = indices;
        }

        {
            int data_size = static_cast<int>(matrices_.incidence_data.size());
            auto data = NumpyOutput<double>({data_size});
            auto d_buf = data.view<nb::ndim<1>>();
            for (int i = 0; i < data_size; ++i) {
                d_buf(i) = matrices_.incidence_data[i];
            }
            result["incidence_data"] = data;
        }

        // Port definitions
        nb::list port_list;
        for (const auto& port : matrices_.ports) {
            port_list.append(nb::make_tuple(port.node_positive, port.node_negative, port.port_id));
        }
        result["ports"] = port_list;

        result["n_loop"] = n_loop;
        result["n_star"] = n_star;

        fill_segment_geometry(result);

        // Total number of nodes
        result["n_nodes"] = static_cast<int>(builder_->GetNodes().size());

        // Gathered capacitance C_eff = G × (P/eps_eff)⁻¹ × G^T
        if (!matrices_.C_gathered.empty() && matrices_.n_nodes_gathered > 0) {
            int ng = matrices_.n_nodes_gathered;
            auto C_np = NumpyOutput<double>({ng, ng});
            auto C_buf = C_np.view<nb::ndim<2>>();
            for (int i = 0; i < ng; ++i) {
                for (int j = 0; j < ng; ++j) {
                    C_buf(i, j) = matrices_.C_gathered[i * ng + j];
                }
            }
            result["C_gathered"] = C_np;
            // Override n_nodes from C_gathered if it provides a better count
            if (ng > static_cast<int>(builder_->GetNodes().size())) {
                result["n_nodes"] = ng;
            }
        } else {
            result["C_gathered"] = nb::none();
        }

        return result;
    }

    /**
     * Build PEEC matrices (frequency-independent: L, R_dc, P, M_LS)
     *
     * Returns tuple: (L, R, P, M_LS)
     *   L: Inductance matrix [H] (n_loop x n_loop)
     *   R: Resistance vector [Ohm] (n_loop,) diagonal only
     *   P: Potential coefficient [1/F] (n_star x n_star) or None
     *   M_LS: Loop-Star coupling (n_loop x n_star) or None
     */
    nb::tuple build(bool include_star = true) {
        // Auto-generate nodes if not provided
        if (builder_->NumNodes() == 0) {
            builder_->AutoGenerateNodes();
        }

        matrices_ = builder_->Build(include_star);
        matrices_built_ = true;

        int n_loop = matrices_.n_loop;
        int n_star = matrices_.n_star;

        // L matrix
        auto L = NumpyOutput<double>({n_loop, n_loop});
        auto L_buf = L.view<nb::ndim<2>>();
        for (int i = 0; i < n_loop; ++i) {
            for (int j = 0; j < n_loop; ++j) {
                L_buf(i, j) = matrices_.L[i * n_loop + j];
            }
        }

        // R vector (diagonal)
        auto R = NumpyOutput<double>({n_loop});
        auto R_buf = R.view<nb::ndim<1>>();
        for (int i = 0; i < n_loop; ++i) {
            R_buf(i) = matrices_.R[i];
        }

        if (include_star && n_star > 0) {
            // P matrix
            auto P = NumpyOutput<double>({n_star, n_star});
            auto P_buf = P.view<nb::ndim<2>>();
            for (int i = 0; i < n_star; ++i) {
                for (int j = 0; j < n_star; ++j) {
                    P_buf(i, j) = matrices_.P[i * n_star + j];
                }
            }

            // M_LS matrix
            auto M_LS = NumpyOutput<double>({n_loop, n_star});
            auto MLS_buf = M_LS.view<nb::ndim<2>>();
            for (int i = 0; i < n_loop; ++i) {
                for (int j = 0; j < n_star; ++j) {
                    MLS_buf(i, j) = matrices_.M_LS[i * n_star + j];
                }
            }

            return nb::make_tuple(L, R, P, M_LS);
        } else {
            return nb::make_tuple(L, R, nb::none(), nb::none());
        }
    }

    /**
     * Compute port impedance at given frequency
     *
     * Args:
     *   freq_hz: Frequency in Hz
     *   port_vector: Excitation vector (n_loop,)
     *
     * Returns:
     *   Complex impedance [Ohm]
     */
    std::complex<double> compute_impedance(double freq_hz,
                                            nb::handle port_vector_input) {
        auto port_vector = ContiguousNumpyInput<double>(port_vector_input);
        if (!matrices_built_) {
            build(true);
        }

        PEECSolver solver;
        solver.SetMatrices(matrices_);
        solver.SetFrequency(freq_hz);

        auto pv = CheckedNumpyView<1>(port_vector);
        std::vector<double> pv_vec(pv.shape(0));
        for (std::ptrdiff_t i = 0; i < pv.shape(0); ++i) {
            pv_vec[i] = pv(i);
        }

        return solver.ComputePortImpedance(pv_vec);
    }

    // Properties
    int n_loop() const { return builder_->NumSegments(); }
    int n_star() const { return builder_->NumNodes(); }
    int num_segments() const { return builder_->NumSegments(); }
    int num_nodes() const { return builder_->NumNodes(); }
    int num_panels() const { return builder_->NumPanels(); }

    /**
     * Clear all geometry
     */
    void clear() {
        builder_->Clear();
        matrices_built_ = false;
    }

    // ========== MNA Multi-Port Solver (C++ LAPACK) ==========

    /**
     * Compute multi-port Z-parameter matrix at a single frequency.
     *
     * Uses LAPACK zgetrf_/zgetrs_.
     *
     * Args:
     *   freq: Frequency in Hz
     *   Zs: Optional surface impedance array (n_loop,) complex.
     *        If None, only DC resistance is used.
     *
     * Returns:
     *   Z_matrix: (n_ports, n_ports) complex numpy array
     */
    MutableNumpyArray<std::complex<double>> solve_z_matrix(double freq,
                                                      nb::object Zs_obj = nb::none()) {
        ensure_solver_ready();

        int n_ports = solver_->NumPorts();
        if (n_ports == 0) {
            return NumpyOutput<std::complex<double>>({0, 0});
        }

        // Extract Zs from numpy or None
        const std::complex<double>* Zs_ptr = nullptr;
        int n_Zs = 0;
        ConstNumpyArray<std::complex<double>> Zs_arr;
        if (!Zs_obj.is_none()) {
            Zs_arr = ContiguousNumpyInput<std::complex<double>>(Zs_obj);
            auto Zs_buf = CheckedNumpyView<1>(Zs_arr);
            Zs_ptr = Zs_buf.data();
            n_Zs = static_cast<int>(Zs_buf.shape(0));
        }

        // Allocate output
        auto Z_out = NumpyOutput<std::complex<double>>({n_ports, n_ports});
        auto Z_buf = Z_out.view<nb::ndim<2>>();

        // Solve
        std::vector<std::complex<double>> Z_result(n_ports * n_ports);
        solver_->ComputeZMatrix(freq, Zs_ptr, n_Zs, Z_result.data(), n_ports);

        // Copy to numpy
        for (int i = 0; i < n_ports; ++i) {
            for (int j = 0; j < n_ports; ++j) {
                Z_buf(i, j) = Z_result[i * n_ports + j];
            }
        }

        return Z_out;
    }

    /**
     * Compute coupling coefficient from Z-parameters.
     *
     * Args:
     *   freq: Frequency in Hz
     *   Zs: Optional surface impedance array (n_loop,) complex
     *
     * Returns:
     *   dict with: Z_matrix, L_matrix, k_matrix, k, L1, L2, M
     */
    nb::dict solve_coupling(double freq, nb::object Zs_obj = nb::none()) {
        ensure_solver_ready();

        int n_ports = solver_->NumPorts();
        nb::dict result;

        if (n_ports < 2) {
            result["Z_matrix"] = NumpyOutput<std::complex<double>>({n_ports, n_ports});
            result["L_matrix"] = NumpyOutput<double>({n_ports, n_ports});
            result["k_matrix"] = NumpyOutput<double>({n_ports, n_ports});
            result["k"] = 0.0;
            result["L1"] = 0.0;
            result["L2"] = 0.0;
            result["M"] = 0.0;
            return result;
        }

        // Extract Zs
        const std::complex<double>* Zs_ptr = nullptr;
        int n_Zs = 0;
        ConstNumpyArray<std::complex<double>> Zs_arr;
        if (!Zs_obj.is_none()) {
            Zs_arr = ContiguousNumpyInput<std::complex<double>>(Zs_obj);
            auto Zs_buf = CheckedNumpyView<1>(Zs_arr);
            Zs_ptr = Zs_buf.data();
            n_Zs = static_cast<int>(Zs_buf.shape(0));
        }

        // Compute Z matrix
        std::vector<std::complex<double>> Z_result(n_ports * n_ports);
        solver_->ComputeZMatrix(freq, Zs_ptr, n_Zs, Z_result.data(), n_ports);

        // Compute L and k
        std::vector<double> L_result(n_ports * n_ports, 0.0);
        std::vector<double> k_result(n_ports * n_ports, 0.0);
        double omega = 2.0 * 3.14159265358979323846 * freq;

        if (omega > 1e-10) {
            for (int i = 0; i < n_ports; ++i) {
                for (int j = 0; j < n_ports; ++j) {
                    L_result[i * n_ports + j] = Z_result[i * n_ports + j].imag() / omega;
                }
            }
            for (int i = 0; i < n_ports; ++i) {
                for (int j = 0; j < n_ports; ++j) {
                    double Li = L_result[i * n_ports + i];
                    double Lj = L_result[j * n_ports + j];
                    if (Li > 0 && Lj > 0) {
                        k_result[i * n_ports + j] = L_result[i * n_ports + j] / std::sqrt(Li * Lj);
                    }
                }
            }
        }

        // Build numpy arrays
        auto Z_np = NumpyOutput<std::complex<double>>({n_ports, n_ports});
        auto L_np = NumpyOutput<double>({n_ports, n_ports});
        auto k_np = NumpyOutput<double>({n_ports, n_ports});

        auto Zb = Z_np.view<nb::ndim<2>>();
        auto Lb = L_np.view<nb::ndim<2>>();
        auto kb = k_np.view<nb::ndim<2>>();

        for (int i = 0; i < n_ports; ++i) {
            for (int j = 0; j < n_ports; ++j) {
                Zb(i, j) = Z_result[i * n_ports + j];
                Lb(i, j) = L_result[i * n_ports + j];
                kb(i, j) = k_result[i * n_ports + j];
            }
        }

        result["Z_matrix"] = Z_np;
        result["L_matrix"] = L_np;
        result["k_matrix"] = k_np;
        result["k"] = (n_ports >= 2) ? k_result[0 * n_ports + 1] : 0.0;
        result["L1"] = L_result[0 * n_ports + 0];
        result["L2"] = (n_ports >= 2) ? L_result[1 * n_ports + 1] : 0.0;
        result["M"] = (n_ports >= 2) ? L_result[0 * n_ports + 1] : 0.0;

        return result;
    }

    /**
     * Batch frequency sweep for multi-port Z-parameters.
     *
     * Args:
     *   freqs: Frequency array [Hz]
     *   Zs_all: Optional (n_freq, n_loop) complex array of per-frequency
     *           surface impedance. If None, only DC resistance is used.
     *
     * Returns:
     *   dict with: freqs, Z_matrix, L_matrix, k, L1, L2, M arrays
     */
    nb::dict solve_multiport_sweep(nb::handle freqs_input,
                                    nb::object Zs_all_obj = nb::none()) {
        auto freqs = ContiguousNumpyInput<double>(freqs_input);
        ensure_solver_ready();

        auto f_buf = CheckedNumpyView<1>(freqs);
        int n_freq = static_cast<int>(f_buf.shape(0));
        int n_ports = solver_->NumPorts();
        int n_loop = matrices_.n_loop;

        // Extract Zs_all (optional)
        const std::complex<double>* Zs_all_ptr = nullptr;
        ConstNumpyArray<std::complex<double>> Zs_all_arr;
        if (!Zs_all_obj.is_none()) {
            Zs_all_arr = ContiguousNumpyInput<std::complex<double>>(Zs_all_obj);
            Zs_all_ptr = Zs_all_arr.data();
        }

        // Allocate results
        std::vector<std::complex<double>> Z_all(n_freq * n_ports * n_ports);
        solver_->FrequencySweep(f_buf.data(), n_freq, Zs_all_ptr,
                                Z_all.data(), n_ports);

        // Build output arrays
        auto Z_np = NumpyOutput<std::complex<double>>({n_freq, n_ports, n_ports});
        auto L_np = NumpyOutput<double>({n_freq, n_ports, n_ports});
        auto k_arr = NumpyOutput<double>({n_freq});
        auto L1_arr = NumpyOutput<double>({n_freq});
        auto L2_arr = NumpyOutput<double>({n_freq});
        auto M_arr = NumpyOutput<double>({n_freq});

        auto Zb = Z_np.view<nb::ndim<3>>();
        auto Lb = L_np.view<nb::ndim<3>>();
        auto kb = k_arr.view<nb::ndim<1>>();
        auto L1b = L1_arr.view<nb::ndim<1>>();
        auto L2b = L2_arr.view<nb::ndim<1>>();
        auto Mb = M_arr.view<nb::ndim<1>>();

        for (int f = 0; f < n_freq; ++f) {
            double omega = 2.0 * 3.14159265358979323846 * f_buf(f);
            for (int i = 0; i < n_ports; ++i) {
                for (int j = 0; j < n_ports; ++j) {
                    int idx = f * n_ports * n_ports + i * n_ports + j;
                    Zb(f, i, j) = Z_all[idx];
                    Lb(f, i, j) = (omega > 1e-10) ? Z_all[idx].imag() / omega : 0.0;
                }
            }

            double L1_val = Lb(f, 0, 0);
            double L2_val = (n_ports >= 2) ? Lb(f, 1, 1) : 0.0;
            double M_val = (n_ports >= 2) ? Lb(f, 0, 1) : 0.0;

            L1b(f) = L1_val;
            L2b(f) = L2_val;
            Mb(f) = M_val;
            kb(f) = (L1_val > 0 && L2_val > 0) ? M_val / std::sqrt(L1_val * L2_val) : 0.0;
        }

        nb::dict result;
        result["freqs"] = freqs;
        result["Z_matrix"] = Z_np;
        result["L_matrix"] = L_np;
        result["k"] = k_arr;
        result["L1"] = L1_arr;
        result["L2"] = L2_arr;
        result["M"] = M_arr;

        return result;
    }

private:
    std::unique_ptr<PEECMatrixBuilder> builder_;
    PEECMatrices matrices_;
    bool matrices_built_;
    std::unique_ptr<PEECSolver> solver_;

    /**
     * Ensure solver is initialized from current matrices and topology.
     */
    void ensure_solver_ready() {
        if (!matrices_built_) {
            matrices_ = builder_->Build(true);
            matrices_built_ = true;
        }

        if (!solver_) {
            solver_ = std::make_unique<PEECSolver>();
        }

        solver_->SetMatrices(matrices_);

        // Set topology (segment_nodes, n_nodes, ports)
        const auto& segs = builder_->GetSegments();
        int n_seg = static_cast<int>(segs.size());
        std::vector<std::pair<int,int>> seg_nodes(n_seg);
        for (int i = 0; i < n_seg; ++i) {
            seg_nodes[i] = {segs[i].node_from, segs[i].node_to};
        }
        solver_->SetSegmentNodes(seg_nodes, builder_->NumNodes());
        solver_->SetPorts(matrices_.ports);
    }
};

/**
 * Standalone MNA Solver (accepts raw numpy arrays, no PEECBuilder dependency)
 *
 * This class enables C++ LAPACK MNA solve for ALL callers:
 * - PEECBuilder topology path
 * - ngbem bridge (ngbem_interface.py)
 * - Shielded and reduced PEEC workflows
 * - Shielded PEEC (peec_shielded.py)
 *
 * Uses LAPACK zgesv_/zgetrf_/zgetrs_ + MKL cblas_zgemm
 * (shared MKL/LAPACK infrastructure).
 */
class PyMNASolver {
public:
    /**
     * Initialize from raw numpy arrays (topology_dict fields).
     *
     * Args:
     *   L: Inductance matrix (n_loop x n_loop) float64
     *   R: DC resistance vector (n_loop,) float64
     *   segment_nodes: Connectivity (n_seg x 2) int32, [node_from, node_to]
     *   n_nodes: Total number of nodes
     *   ports: List of (node_positive, node_negative, port_id) tuples
     *   P: Optional potential coefficient matrix (n_star x n_star) float64
     *   M_LS: Optional Loop-Star coupling (n_loop x n_star) float64
     */
    PyMNASolver(nb::handle L_input,
                nb::handle R_input,
                nb::handle segment_nodes_input,
                int n_nodes,
                nb::list ports,
                nb::object P_obj = nb::none(),
                nb::object M_LS_obj = nb::none(),
                nb::object C_gathered_obj = nb::none()) {
        auto L = ContiguousNumpyInput<double>(L_input);
        auto R = ContiguousNumpyInput<double>(R_input);
        auto segment_nodes = ContiguousNumpyInput<int>(segment_nodes_input);

        auto L_buf = CheckedNumpyView<2>(L);
        auto R_buf = CheckedNumpyView<1>(R);
        auto sn_buf = CheckedNumpyView<2>(segment_nodes);

        int n_loop = static_cast<int>(L_buf.shape(0));
        int n_seg = static_cast<int>(sn_buf.shape(0));

        // Build PEECMatrices
        matrices_.n_loop = n_loop;
        matrices_.L.resize(n_loop * n_loop);
        for (int i = 0; i < n_loop; ++i) {
            for (int j = 0; j < n_loop; ++j) {
                matrices_.L[i * n_loop + j] = L_buf(i, j);
            }
        }

        matrices_.R.resize(n_loop);
        for (int i = 0; i < n_loop; ++i) {
            matrices_.R[i] = R_buf(i);
        }

        // Optional P matrix
        if (!P_obj.is_none()) {
            auto P_arr = ContiguousNumpyInput<double>(P_obj);
            auto P_buf = CheckedNumpyView<2>(P_arr);
            int n_star = static_cast<int>(P_buf.shape(0));
            matrices_.n_star = n_star;
            matrices_.P.resize(n_star * n_star);
            for (int i = 0; i < n_star; ++i) {
                for (int j = 0; j < n_star; ++j) {
                    matrices_.P[i * n_star + j] = P_buf(i, j);
                }
            }

            // Optional M_LS matrix
            if (!M_LS_obj.is_none()) {
                auto MLS_arr = ContiguousNumpyInput<double>(M_LS_obj);
                auto MLS_buf = CheckedNumpyView<2>(MLS_arr);
                matrices_.M_LS.resize(n_loop * n_star);
                for (int i = 0; i < n_loop; ++i) {
                    for (int j = 0; j < n_star; ++j) {
                        matrices_.M_LS[i * n_star + j] = MLS_buf(i, j);
                    }
                }
            }
        } else {
            matrices_.n_star = 0;
        }

        // Segment connectivity
        std::vector<std::pair<int,int>> seg_nodes_vec(n_seg);
        for (int i = 0; i < n_seg; ++i) {
            seg_nodes_vec[i] = {sn_buf(i, 0), sn_buf(i, 1)};
        }

        // Ports
        std::vector<PEECPort> port_vec;
        for (auto item : ports) {
            auto tup = nb::cast<nb::tuple>(item);
            int pos = nb::cast<int>(tup[0]);
            int neg = nb::cast<int>(tup[1]);
            int pid = nb::cast<int>(tup[2]);
            port_vec.push_back(PEECPort(pos, neg, pid));
        }
        matrices_.ports = port_vec;

        // Initialize solver
        solver_ = std::make_unique<PEECSolver>();
        solver_->SetMatrices(matrices_);
        solver_->SetSegmentNodes(seg_nodes_vec, n_nodes);
        solver_->SetPorts(port_vec);

        // Set gathered capacitance (enables proper MNA with resonance)
        if (!C_gathered_obj.is_none()) {
            auto C_arr = ContiguousNumpyInput<double>(C_gathered_obj);
            auto C_buf = CheckedNumpyView<2>(C_arr);
            int ng = static_cast<int>(C_buf.shape(0));
            std::vector<double> C_vec(ng * ng);
            for (int i = 0; i < ng; ++i) {
                for (int j = 0; j < ng; ++j) {
                    C_vec[i * ng + j] = C_buf(i, j);
                }
            }
            solver_->SetGatheredCapacitance(C_vec, ng);
        }

        n_ports_ = static_cast<int>(port_vec.size());
    }

    /**
     * Compute multi-port Z-parameter matrix at a single frequency.
     */
    MutableNumpyArray<std::complex<double>> solve_z_matrix(double freq,
                                                      nb::object Zs_obj = nb::none()) {
        if (n_ports_ == 0) {
            return NumpyOutput<std::complex<double>>({0, 0});
        }

        const std::complex<double>* Zs_ptr = nullptr;
        int n_Zs = 0;
        ConstNumpyArray<std::complex<double>> Zs_arr;
        if (!Zs_obj.is_none()) {
            Zs_arr = ContiguousNumpyInput<std::complex<double>>(Zs_obj);
            auto Zs_buf = CheckedNumpyView<1>(Zs_arr);
            Zs_ptr = Zs_buf.data();
            n_Zs = static_cast<int>(Zs_buf.shape(0));
        }

        auto Z_out = NumpyOutput<std::complex<double>>({n_ports_, n_ports_});
        auto Z_buf = Z_out.view<nb::ndim<2>>();

        std::vector<std::complex<double>> Z_result(n_ports_ * n_ports_);
        solver_->ComputeZMatrix(freq, Zs_ptr, n_Zs, Z_result.data(), n_ports_);

        for (int i = 0; i < n_ports_; ++i) {
            for (int j = 0; j < n_ports_; ++j) {
                Z_buf(i, j) = Z_result[i * n_ports_ + j];
            }
        }

        return Z_out;
    }

    /**
     * Batch frequency sweep for multi-port Z-parameters.
     */
    nb::dict frequency_sweep(nb::handle freqs_input,
                              nb::object Zs_all_obj = nb::none()) {
        auto freqs = ContiguousNumpyInput<double>(freqs_input);
        auto f_buf = CheckedNumpyView<1>(freqs);
        int n_freq = static_cast<int>(f_buf.shape(0));

        const std::complex<double>* Zs_all_ptr = nullptr;
        ConstNumpyArray<std::complex<double>> Zs_all_arr;
        if (!Zs_all_obj.is_none()) {
            Zs_all_arr = ContiguousNumpyInput<std::complex<double>>(Zs_all_obj);
            Zs_all_ptr = Zs_all_arr.data();
        }

        std::vector<std::complex<double>> Z_all(n_freq * n_ports_ * n_ports_);
        solver_->FrequencySweep(f_buf.data(), n_freq, Zs_all_ptr,
                                Z_all.data(), n_ports_);

        // Build output
        auto Z_np = NumpyOutput<std::complex<double>>({n_freq, n_ports_, n_ports_});
        auto Zb = Z_np.view<nb::ndim<3>>();

        for (int f = 0; f < n_freq; ++f) {
            for (int i = 0; i < n_ports_; ++i) {
                for (int j = 0; j < n_ports_; ++j) {
                    Zb(f, i, j) = Z_all[f * n_ports_ * n_ports_ + i * n_ports_ + j];
                }
            }
        }

        nb::dict result;
        result["freqs"] = freqs;
        result["Z_matrix"] = Z_np;
        return result;
    }

    /**
     * Solve for per-filament complex branch currents at a given frequency,
     * given user-specified port current injection.
     *
     * I_branch[f] = current flowing from node_from[f] to node_to[f] (complex).
     * Useful for the "N parallel filaments between two ports, I_total injected"
     * workflow: pass port_currents=[I_total] and read off the AC current
     * distribution including skin + proximity coupling.
     */
    MutableNumpyArray<std::complex<double>> solve_branch_currents(
        double freq,
        nb::handle port_currents_input,
        nb::object Zs_obj = nb::none()) {
        auto port_currents = ContiguousNumpyInput<std::complex<double>>(port_currents_input);

        auto pc_buf = CheckedNumpyView<1>(port_currents);
        int n_pc = static_cast<int>(pc_buf.shape(0));

        const std::complex<double>* Zs_ptr = nullptr;
        int n_Zs = 0;
        ConstNumpyArray<std::complex<double>> Zs_arr;
        if (!Zs_obj.is_none()) {
            Zs_arr = ContiguousNumpyInput<std::complex<double>>(Zs_obj);
            auto Zs_buf = CheckedNumpyView<1>(Zs_arr);
            Zs_ptr = Zs_buf.data();
            n_Zs = static_cast<int>(Zs_buf.shape(0));
        }

        int n_loop = matrices_.n_loop;
        auto I_out = NumpyOutput<std::complex<double>>({n_loop});
        auto I_buf = I_out.view<nb::ndim<1>>();

        std::vector<std::complex<double>> I_branch(n_loop);
        solver_->ComputeBranchCurrents(freq,
                                        pc_buf.data(), n_pc,
                                        Zs_ptr, n_Zs,
                                        I_branch.data(), n_loop);

        for (int i = 0; i < n_loop; ++i) I_buf(i) = I_branch[i];
        return I_out;
    }

    int num_ports() const { return n_ports_; }

    void set_solver_method(int method) { solver_->SetSolverMethod(method); }
    int get_solver_method() const { return solver_->GetSolverMethod(); }
    void set_bicgstab_params(double tol, int max_iter) {
        solver_->SetBiCGSTABParams(tol, max_iter);
    }

    /**
     * Set gathered capacitance for proper MNA (enables resonance).
     * C_gathered = G × (P/eps_eff)⁻¹ × G^T
     */
    void set_gathered_capacitance(nb::handle C_gathered_input) {
        auto C_gathered = ContiguousNumpyInput<double>(C_gathered_input);
        auto C_buf = CheckedNumpyView<2>(C_gathered);
        int ng = static_cast<int>(C_buf.shape(0));
        std::vector<double> C_vec(ng * ng);
        for (int i = 0; i < ng; ++i) {
            for (int j = 0; j < ng; ++j) {
                C_vec[i * ng + j] = C_buf(i, j);
            }
        }
        solver_->SetGatheredCapacitance(C_vec, ng);
    }

    bool has_gathered_capacitance() const { return solver_->HasGatheredCapacitance(); }

private:
    PEECMatrices matrices_;
    std::unique_ptr<PEECSolver> solver_;
    int n_ports_;
};

//=========================================================================
// Nanobind Module Definition
//=========================================================================

NB_MODULE(peec_matrices, m) {
    m.doc() = R"doc(
PEEC Matrix Construction Module

Loop-Star decomposition for quasi-static electromagnetic analysis.
Uses Darwin approximation: G(r) = 1/(4*pi*r)

Matrix Types:
  L: Inductance matrix (Loop-Loop) - Neumann formula [H]
  P: Potential coefficient matrix (Star-Star) [1/F], C = P^{-1}
  R: Resistance matrix (diagonal) [Ohm]
  M_LS: Loop-Star coupling matrix

PEEC System Equation:
  [Z_LL   Z_LS] [I_L]   [V_L]
  [Z_SL   Z_SS] [I_S] = [V_S]

  Z_LL = R_dc + jw*L + Z_s  (Z_s computed in Python: Bessel/Dowell/ESIM)
  Z_SS = P / jw
  Z_LS = jw*M_LS
  Z_SL = Z_LS^T (reciprocity)

Note: build() returns frequency-independent matrices (L, R_dc, P, M_LS).
      Frequency-dependent surface impedance Z_s is computed in Python
      using scipy.special.jv (circular) or Dowell formula (rectangular).

Valid Frequency Range: DC to ~100 MHz (Darwin approximation)

Example:
    from peec_matrices import PEECBuilder
    import numpy as np
    from scipy.special import jv

    builder = PEECBuilder()
    builder.create_wire([0,0,0], [0.1,0,0], 1e-3, 1e-3, 10, 5.8e7)
    L, R_dc, P, M_LS = builder.build()

    # AC impedance with Bessel SIBC (Python-side)
    freq = 1e6
    omega = 2 * np.pi * freq
    Z = np.sum(R_dc) + 1j * omega * np.sum(L)  # + Z_s from Bessel
)doc";

    nb::class_<PyPEECBuilder>(m, "PEECBuilder",
        R"doc(
        PEEC Matrix Builder

        Constructs L, P, R, M_LS matrices from conductor segments.
        )doc")
        .def(nb::init<int, int>(), nb::arg("volume_order")=0, nb::arg("oriented_box_order")=0,
             "volume_order: explicit volume order 8..256; zero selects the original filament model.  "
             "oriented_box_order: opt-in 1..32 makes every entry, self included, the Galerkin integral of "
             "uniform currents over oriented rectangular boxes (closed-form prism potential, Gauss outer "
             "quadrature up to this order per axis); zero keeps the original filament model.")
        .def("set_last_width_dir", &PyPEECBuilder::set_last_width_dir, nb::arg("x"), nb::arg("y"), nb::arg("z"),
             "Cross-section width axis of the most recently added segment (oriented-box kernel only).")
        .def("inductance_entry", &PyPEECBuilder::inductance_entry, nb::arg("i"), nb::arg("j"))
        .def("oriented_box_trace", &PyPEECBuilder::oriented_box_trace, nb::arg("i"), nb::arg("j"),
             "Diagnostic branch counts of oriented-box entry (i, j): composite, splits, leaves, "
             "straddling_leaves, contained_top, contained_descendants, cross_axes_skipped, "
             "cross_axes_evaluated.  Recomputes this one entry on each call; values are unaffected.  "
             "Counts are visits, not unique cells: the composite root is tested twice (dispatch and "
             "traversal) and SAT stops at the first separating axis.  Self and exactly orthogonal "
             "entries return all-zero counts.  Diagnostic only, not a stable quadrature contract.")

        .def("add_segment", &PyPEECBuilder::add_segment,
             nb::arg("center"),
             nb::arg("direction"),
             nb::arg("length"),
             nb::arg("width"),
             nb::arg("height"),
             nb::arg("sigma") = 5.8e7,
             nb::arg("cross_section_type") = 0,
             R"doc(
             Add a conductor segment.

             Args:
                 center: Segment center [x, y, z] in meters
                 direction: Unit direction vector [dx, dy, dz]
                 length: Segment length [m]
                 width: Cross-section width [m]
                 height: Cross-section height [m]
                 sigma: Conductivity [S/m] (default: copper 5.8e7)
                 cross_section_type: 0 = rectangular (default), 1 = circular
             )doc")

        .def("add_node", &PyPEECBuilder::add_node,
             nb::arg("position"),
             nb::arg("area"),
             R"doc(
             Add a charge node for capacitive effects.

             Args:
                 position: Node position [x, y, z] in meters
                 area: Associated area [m^2] for self-potential
             )doc")

        .def("add_panel", &PyPEECBuilder::add_panel,
             nb::arg("vertices"),
             R"doc(
             Add a 2D surface panel (triangle or quadrilateral).

             Args:
                 vertices: List of 3 or 4 vertices [[x,y,z], ...] in meters
                           3 vertices: Triangle
                           4 vertices: Quadrilateral

             Example:
                 # Triangle panel
                 builder.add_panel([[0,0,0], [0.01,0,0], [0,0.01,0]])

                 # Quadrilateral panel
                 builder.add_panel([[0,0,0], [0.01,0,0], [0.01,0.01,0], [0,0.01,0]])
             )doc")

        .def("generate_face_panels", &PyPEECBuilder::generate_face_panels,
             nb::arg("mode") = 2,
             nb::arg("eps_r") = 1.0,
             R"doc(
             Generate face panels from segment box surfaces.

             Automatically creates quad panels from each segment's rectangular
             cross-section extruded along its length. Must be called after
             adding all segments and before build/build_topology.

             Args:
                 mode: Panel generation mode
                     0 = 6 faces (all box surfaces)
                     1 = 2 faces (top + bottom) — inter-layer capacitance
                     2 = 4 faces (top + bottom + left + right) — inter-turn + inter-layer
                     3 = 2 faces (left + right) — inter-turn only (single-layer PCB)
                     4 = 1 face (top only) — simplified single-side
                 eps_r: Relative permittivity for P matrix scaling (e.g., 4.4 for FR4)

             Returns:
                 Number of panels generated.

             Example:
                 builder.generate_face_panels(mode=1, eps_r=4.4)  # FR4 PCB
             )doc")

        .def("create_wire", &PyPEECBuilder::create_wire,
             nb::arg("start"),
             nb::arg("end"),
             nb::arg("width"),
             nb::arg("height"),
             nb::arg("n_segments"),
             nb::arg("sigma") = 5.8e7,
             R"doc(
             Create wire segments along a straight path.

             Args:
                 start: Start point [x, y, z] in meters
                 end: End point [x, y, z] in meters
                 width: Cross-section width [m]
                 height: Cross-section height [m]
                 n_segments: Number of segments
                 sigma: Conductivity [S/m]

             Returns:
                 Number of segments created
             )doc")

        .def("create_loop", &PyPEECBuilder::create_loop,
             nb::arg("center"),
             nb::arg("radius"),
             nb::arg("normal"),
             nb::arg("width"),
             nb::arg("height"),
             nb::arg("n_segments"),
             nb::arg("sigma") = 5.8e7,
             R"doc(
             Create circular loop segments.

             Args:
                 center: Loop center [x, y, z] in meters
                 radius: Loop radius [m]
                 normal: Normal vector [nx, ny, nz]
                 width: Wire cross-section width [m]
                 height: Wire cross-section height [m]
                 n_segments: Number of segments
                 sigma: Conductivity [S/m]

             Returns:
                 Number of segments created
             )doc")

        .def("build", &PyPEECBuilder::build,
             nb::arg("include_star") = true,
             R"doc(
             Build PEEC matrices.

             Args:
                 include_star: If True, compute P and M_LS matrices

             Returns:
                 Tuple (L, R_dc, P, M_LS):
                   L: Inductance matrix [H] (n_loop x n_loop)
                   R_dc: DC resistance vector [Ohm] (n_loop,)
                   P: Potential coefficient [1/F] (n_star x n_star) or None
                   M_LS: Loop-Star coupling (n_loop x n_star) or None

             Note:
                 All matrices are frequency-independent.
                 For AC analysis, compute Z_s in Python (scipy Bessel/Dowell/ESIM)
                 and add to R_dc.
             )doc")

        .def("compute_impedance", &PyPEECBuilder::compute_impedance,
             nb::arg("freq_hz"),
             nb::arg("port_vector"),
             R"doc(
             Compute port impedance at given frequency.

             Args:
                 freq_hz: Frequency in Hz
                 port_vector: Excitation vector (n_loop,)

             Returns:
                 Complex port impedance [Ohm]
             )doc")

        .def("clear", &PyPEECBuilder::clear, "Clear all geometry")

        // Topology-aware methods
        .def("add_node_at", &PyPEECBuilder::add_node_at,
             nb::arg("x"), nb::arg("y"), nb::arg("z"),
             nb::arg("area") = 0.0,
             R"doc(
             Add a node at a given position.

             Args:
                 x, y, z: Node position in meters
                 area: Associated area [m^2] (for capacitive effects)

             Returns:
                 Node ID (auto-incrementing, starting from 0)
             )doc")

        .def("add_connected_segment", &PyPEECBuilder::add_connected_segment,
             nb::arg("node_from"), nb::arg("node_to"),
             nb::arg("width"), nb::arg("height"),
             nb::arg("sigma") = 5.8e7,
             nb::arg("cross_section_type") = 0,
             nb::arg("nwinc") = 1, nb::arg("nhinc") = 1,
             R"doc(
             Add a segment connecting two nodes.

             Computes center, direction, and length from node positions.
             Parallel segments share the same pair of nodes.

             If nwinc*nhinc > 1, the cross-section is subdivided into
             nwinc*nhinc parallel sub-filaments during build(). Each
             sub-filament has width/nwinc x height/nhinc cross-section
             and shares the same node_from/node_to (parallel connection).
             The mutual inductance between sub-filaments naturally
             captures skin and proximity effects.

             Args:
                 node_from: Source node ID
                 node_to: Destination node ID
                 width: Cross-section width [m]
                 height: Cross-section height [m]
                 sigma: Conductivity [S/m] (default: copper 5.8e7)
                 cross_section_type: 0 = rectangular, 1 = circular
                 nwinc: Width subdivisions (default: 1, no subdivision)
                 nhinc: Height subdivisions (default: 1, no subdivision)

             Example:
                 n1 = builder.add_node_at(0, 0, 0)
                 n2 = builder.add_node_at(0.1, 0, 0)
                 # Single filament
                 builder.add_connected_segment(n1, n2, 1e-3, 1e-3)
                 # 3x3 = 9 sub-filaments (solid conductor)
                 builder.add_connected_segment(n1, n2, 3e-3, 3e-3, nwinc=3, nhinc=3)
             )doc")

        .def("add_port", &PyPEECBuilder::add_port,
             nb::arg("node_positive"), nb::arg("node_negative"),
             R"doc(
             Add a port between two nodes.

             Args:
                 node_positive: Positive terminal node ID
                 node_negative: Negative terminal node ID

             Returns:
                 Port ID (auto-incrementing, starting from 0)
             )doc")

        .def("segment_geometry", &PyPEECBuilder::segment_geometry,
             "Return connectivity and segment geometry without building matrices.")

        .def("build_topology", &PyPEECBuilder::build_topology,
             nb::arg("include_star") = false,
             nb::arg("eps_eff") = 1.0,
             R"doc(
             Build PEEC matrices with topology information.

             Args:
                 include_star: If True, compute P and M_LS matrices
                 eps_eff: Effective permittivity for gathered capacitance.
                     For PCB half-space model: eps_eff = (1 + eps_r) / 2.
                     If > 0 and panels present, also computes C_gathered.

             Returns a dict containing:
                 L: Inductance matrix [H] (n_loop x n_loop)
                 R: DC resistance vector [Ohm] (n_loop,)
                 P: Potential coefficient [1/F] or None
                 C_gathered: Gathered capacitance (n_nodes x n_nodes) or None
                 incidence_indptr: CSR row pointers for incidence matrix
                 incidence_indices: CSR column indices
                 incidence_data: CSR values (+1 or -1)
                 n_junction: Number of internal junction nodes
                 ports: List of (node_positive, node_negative, port_id)
                 n_loop: Number of filaments
                 n_star: Number of star elements
             )doc")

        .def_prop_ro("n_loop", &PyPEECBuilder::n_loop,
            "Number of Loop elements (segments)")
        .def_prop_ro("n_star", &PyPEECBuilder::n_star,
            "Number of Star elements (nodes)")
        .def_prop_ro("num_segments", &PyPEECBuilder::num_segments,
            "Number of segments")
        .def_prop_ro("num_nodes", &PyPEECBuilder::num_nodes,
            "Number of nodes")
        .def_prop_ro("num_panels", &PyPEECBuilder::num_panels,
            "Number of panels")

        // MNA Multi-Port Solver (C++ LAPACK zgesv_/zgetrf_/zgetrs_)
        .def("solve_z_matrix", &PyPEECBuilder::solve_z_matrix,
             nb::arg("freq"),
             nb::arg("Zs").none() = nb::none(),
             R"doc(
             Compute multi-port Z-parameter matrix at a single frequency.

             Uses LAPACK zgetrf_/zgetrs_.

             Args:
                 freq: Frequency in Hz
                 Zs: Optional surface impedance array (n_loop,) complex.
                      If None, only DC resistance is used.

             Returns:
                 Z_matrix: (n_ports, n_ports) complex numpy array

             Example:
                 builder = PEECBuilder()
                 n1 = builder.add_node_at(0, 0, 0)
                 n2 = builder.add_node_at(0.1, 0, 0)
                 builder.add_connected_segment(n1, n2, 1e-3, 1e-3)
                 builder.add_port(n1, n2)
                 Z = builder.solve_z_matrix(1e6)  # (1, 1) complex array
             )doc")

        .def("solve_coupling", &PyPEECBuilder::solve_coupling,
             nb::arg("freq"),
             nb::arg("Zs").none() = nb::none(),
             R"doc(
             Compute coupling coefficient from Z-parameters.

             Convenience method that extracts L, M, and k from the Z-matrix.

             Args:
                 freq: Frequency in Hz
                 Zs: Optional surface impedance array (n_loop,) complex

             Returns:
                 dict with keys:
                   Z_matrix: (n_ports, n_ports) complex numpy array
                   L_matrix: (n_ports, n_ports) inductance [H]
                   k_matrix: (n_ports, n_ports) coupling coefficients
                   k: Scalar coupling coefficient k12
                   L1: Self-inductance of port 1 [H]
                   L2: Self-inductance of port 2 [H]
                   M: Mutual inductance M12 [H]
             )doc")

        .def("solve_multiport_sweep", &PyPEECBuilder::solve_multiport_sweep,
             nb::arg("freqs"),
             nb::arg("Zs_all").none() = nb::none(),
             R"doc(
             Batch frequency sweep for multi-port Z-parameters.

             Computes Z-matrix at each frequency in the sweep array.

             Args:
                 freqs: Frequency array [Hz], shape (n_freq,)
                 Zs_all: Optional (n_freq, n_loop) complex array of per-frequency
                          surface impedance. If None, only DC resistance is used.

             Returns:
                 dict with keys:
                   freqs: Input frequency array
                   Z_matrix: (n_freq, n_ports, n_ports) complex array
                   L_matrix: (n_freq, n_ports, n_ports) inductance [H]
                   k: (n_freq,) coupling coefficient k12
                   L1: (n_freq,) self-inductance of port 1 [H]
                   L2: (n_freq,) self-inductance of port 2 [H]
                   M: (n_freq,) mutual inductance M12 [H]
             )doc");

    // ========== Standalone MNA Solver (no PEECBuilder dependency) ==========

    nb::class_<PyMNASolver>(m, "MNASolver",
        R"doc(
        Standalone MNA (Modified Nodal Analysis) Solver.

        Accepts raw L, R, segment_nodes, ports arrays directly (no PEECBuilder).
        Uses LAPACK zgesv_/zgetrf_/zgetrs_.

        Used internally by PEECCircuitSolver for all MNA linear algebra.
        Also usable directly by ngbem bridge and other callers.
        )doc")
        .def(nb::init<nb::handle, nb::handle,
                       nb::handle, int, nb::list,
                       nb::object, nb::object, nb::object>(),
             nb::arg("L"),
             nb::arg("R"),
             nb::arg("segment_nodes"),
             nb::arg("n_nodes"),
             nb::arg("ports"),
             nb::arg("P").none() = nb::none(),
             nb::arg("M_LS").none() = nb::none(),
             nb::arg("C_gathered").none() = nb::none(),
             R"doc(
             Create MNA solver from raw matrices.

             Args:
                 L: Inductance matrix (n_loop x n_loop) float64
                 R: DC resistance vector (n_loop,) float64
                 segment_nodes: Connectivity (n_seg x 2) int32
                 n_nodes: Total number of nodes
                 ports: List of (node_positive, node_negative, port_id)
                 P: Optional potential coefficient (n_star x n_star)
                 M_LS: Optional Loop-Star coupling (n_loop x n_star)
                 C_gathered: Optional gathered capacitance (n_nodes x n_nodes).
                     Enables proper MNA with resonance.
             )doc")

        .def("solve_z_matrix", &PyMNASolver::solve_z_matrix,
             nb::arg("freq"),
             nb::arg("Zs").none() = nb::none(),
             R"doc(
             Compute multi-port Z-parameter matrix at a single frequency.

             Args:
                 freq: Frequency in Hz
                 Zs: Optional surface impedance (n_loop,) complex

             Returns:
                 Z_matrix: (n_ports, n_ports) complex numpy array
             )doc")

        .def("frequency_sweep", &PyMNASolver::frequency_sweep,
             nb::arg("freqs"),
             nb::arg("Zs_all").none() = nb::none(),
             R"doc(
             Batch frequency sweep for multi-port Z-parameters.

             Args:
                 freqs: Frequency array [Hz]
                 Zs_all: Optional (n_freq, n_loop) complex array

             Returns:
                 dict with 'freqs' and 'Z_matrix' (n_freq, n_ports, n_ports)
             )doc")

        .def("solve_branch_currents", &PyMNASolver::solve_branch_currents,
             nb::arg("freq"),
             nb::arg("port_currents"),
             nb::arg("Zs").none() = nb::none(),
             R"doc(
             Solve for per-filament complex branch currents under user-specified
             port current injection.

             Args:
                 freq: Frequency in Hz
                 port_currents: Complex currents injected at each port (n_ports,)
                 Zs: Optional per-filament surface impedance (n_loop,) complex

             Returns:
                 I_branch: (n_loop,) complex numpy array. I_branch[f] > 0 means
                     current flows from node_from[f] to node_to[f]. For a bundle
                     of parallel filaments between port+ and port-, sum(I_branch)
                     equals port_currents[0].
             )doc")

        .def_prop_ro("num_ports", &PyMNASolver::num_ports,
            "Number of ports")

        .def("set_solver_method", &PyMNASolver::set_solver_method,
             nb::arg("method"),
             R"doc(
             Set solver method for Z_branch inversion.

             Args:
                 method: 0 = LU (default, LAPACK zgesv_), 1 = BiCGSTAB
             )doc")

        .def("get_solver_method", &PyMNASolver::get_solver_method,
             "Get current solver method (0=LU, 1=BiCGSTAB)")

        .def("set_bicgstab_params", &PyMNASolver::set_bicgstab_params,
             nb::arg("tol") = 1e-10,
             nb::arg("max_iter") = 1000,
             R"doc(
             Set BiCGSTAB solver parameters.

             Args:
                 tol: Convergence tolerance (default 1e-10)
                 max_iter: Maximum iterations (default 1000)
             )doc")

        .def("set_gathered_capacitance", &PyMNASolver::set_gathered_capacitance,
             nb::arg("C_gathered"),
             R"doc(
             Set gathered capacitance for proper MNA.

             When set, MNA uses: Y_node = A * Y_branch^{-1} * A^T + jw * C_gathered
             instead of the Schur complement, enabling resonance (SRF) prediction.

             Args:
                 C_gathered: Gathered capacitance matrix (n_nodes x n_nodes) float64.
                     C_gathered = G * inv(P / eps_eff) * G^T
             )doc")

        .def_prop_ro("has_gathered_capacitance",
             &PyMNASolver::has_gathered_capacitance,
             "Whether gathered capacitance is set (proper MNA mode)");

    // Convenience function for wire PEEC
    m.def("CreateWirePEEC",
          [](nb::handle start_input,
             nb::handle end_input,
             double width,
             double height,
             int n_segments,
             double sigma,
             bool include_star) {
              PyPEECBuilder builder;
              builder.create_wire(start_input, end_input, width, height, n_segments, sigma);
              return builder.build(include_star);
          },
          nb::arg("start"),
          nb::arg("end"),
          nb::arg("width"),
          nb::arg("height"),
          nb::arg("n_segments"),
          nb::arg("sigma") = 5.8e7,
          nb::arg("include_star") = true,
          R"doc(
          Create PEEC matrices for a straight wire.

          Convenience function that creates a builder, adds wire segments,
          and returns the matrices.

          Args:
              start: Start point [x, y, z] in meters
              end: End point [x, y, z] in meters
              width: Cross-section width [m]
              height: Cross-section height [m]
              n_segments: Number of segments
              sigma: Conductivity [S/m]
              include_star: Include P and M_LS matrices

          Returns:
              Tuple (L, R, P, M_LS)
          )doc");

    // Convenience function for loop PEEC
    m.def("CreateLoopPEEC",
          [](nb::handle center_input,
             double radius,
             nb::handle normal_input,
             double width,
             double height,
             int n_segments,
             double sigma,
             bool include_star) {
              PyPEECBuilder builder;
              builder.create_loop(center_input, radius, normal_input, width, height, n_segments, sigma);
              return builder.build(include_star);
          },
          nb::arg("center"),
          nb::arg("radius"),
          nb::arg("normal"),
          nb::arg("width"),
          nb::arg("height"),
          nb::arg("n_segments"),
          nb::arg("sigma") = 5.8e7,
          nb::arg("include_star") = true,
          R"doc(
          Create PEEC matrices for a circular loop.

          Convenience function that creates a builder, adds loop segments,
          and returns the matrices.

          Args:
              center: Loop center [x, y, z] in meters
              radius: Loop radius [m]
              normal: Normal vector [nx, ny, nz]
              width: Wire cross-section width [m]
              height: Wire cross-section height [m]
              n_segments: Number of segments
              sigma: Conductivity [S/m]
              include_star: Include P and M_LS matrices

          Returns:
              Tuple (L, R, P, M_LS)
          )doc");

    // ------------------------------------------------------------------
    // Axisymmetric volume PEEC of a revolved section (rad_peec_axisym.h)
    // ------------------------------------------------------------------
    m.def("axisym_ring_inductance",
          [](nb::handle points_input,
             nb::handle triangles_input,
             double near_factor, double moderate_factor) {
              auto points = ContiguousNumpyInput<double>(points_input);
              auto triangles = ContiguousNumpyInput<int>(triangles_input);
              if (points.ndim() != 2 || points.shape(1) != 2)
                  throw std::invalid_argument("points must have shape (n, 2)");
              if (triangles.ndim() != 2 || triangles.shape(1) != 3)
                  throw std::invalid_argument("triangles must have shape (m, 3)");
              peec_axisym::RingSection sec;
              sec.points = points.data();
              sec.n_points = static_cast<std::size_t>(points.shape(0));
              sec.triangles = triangles.data();
              sec.n_tri = static_cast<std::size_t>(triangles.shape(0));
              peec_axisym::RingInductance L;
              {
                  nb::gil_scoped_release release;
                  L = peec_axisym::AssembleRingInductance(sec, near_factor, moderate_factor);
              }
              const auto n = static_cast<std::ptrdiff_t>(L.n);
              auto M = NumpyOutput<double>({n, n});
              std::copy(L.M.begin(), L.M.end(), M.data());
              auto area = NumpyOutput<double>({n});
              std::copy(L.area.begin(), L.area.end(), area.data());
              auto centroid = NumpyOutput<double>({n, static_cast<std::ptrdiff_t>(2)});
              std::copy(L.centroid.begin(), L.centroid.end(), centroid.data());
              return nb::make_tuple(M, area, centroid);
          },
          nb::arg("points"), nb::arg("triangles"), nb::arg("near_factor") = 3.0,
          nb::arg("moderate_factor") = 10.0,
          R"doc(
          Galerkin P0 ring partial inductance of meridian triangles.

          Args:
              points: (n, 2) meridian points (r, z) [m], r > 0
              triangles: (m, 3) zero-based point indices
              near_factor, moderate_factor: pair classes by centroid distance
                  relative to the sum of sizes sqrt(2 A)

          Returns:
              (M, area, centroid): M (m, m) symmetric [H], area (m,) [m^2],
              centroid (m, 2) [m].  Rows run in parallel under a caller-owned
              ngsolve.TaskManager.
          )doc");

    m.def("axisym_ring_loop_solve",
          [](nb::handle M_input,
             nb::handle area_input,
             nb::handle centroid_input,
             double frequency_hz, double sigma) {
              auto M = ContiguousNumpyInput<double>(M_input);
              auto area = ContiguousNumpyInput<double>(area_input);
              auto centroid = ContiguousNumpyInput<double>(centroid_input);
              if (M.ndim() != 2 || M.shape(0) != M.shape(1))
                  throw std::invalid_argument("M must be square");
              const auto n = static_cast<std::size_t>(M.shape(0));
              if (area.ndim() != 1 || static_cast<std::size_t>(area.shape(0)) != n
                  || centroid.ndim() != 2 || static_cast<std::size_t>(centroid.shape(0)) != n
                  || centroid.shape(1) != 2)
                  throw std::invalid_argument("area (m,) and centroid (m, 2) must match M");
              peec_axisym::RingInductance L;
              L.n = n;
              L.M.assign(M.data(), M.data() + n * n);
              L.area.assign(area.data(), area.data() + n);
              L.centroid.assign(centroid.data(), centroid.data() + 2 * n);
              peec_axisym::RingSolution sol;
              {
                  nb::gil_scoped_release release;
                  SuspendTaskManager suspended_workers;   // LAPACK owns the threads of the dense solve
                  sol = peec_axisym::SolveLoopVoltage(L, frequency_hz, sigma);
              }
              const auto sn = static_cast<std::ptrdiff_t>(n);
              auto current = NumpyOutput<std::complex<double>>({sn});
              std::copy(sol.current.begin(), sol.current.end(), current.data());
              auto resistance = NumpyOutput<double>({sn});
              auto loss = NumpyOutput<double>({sn});
              std::copy(sol.resistance.begin(), sol.resistance.end(), resistance.data());
              std::copy(sol.cell_loss.begin(), sol.cell_loss.end(), loss.data());
              nb::dict out;
              out["impedance"] = sol.impedance;
              out["current"] = current;
              out["resistance"] = resistance;
              out["cell_loss"] = loss;
              out["true_relative_residual"] = sol.true_relative_residual;
              return out;
          },
          nb::arg("M"), nb::arg("area"), nb::arg("centroid"), nb::arg("frequency_hz"), nb::arg("sigma"),
          R"doc(
          Loop-voltage solve (R + j omega M) I = 1 of the ring circuit.

          Returns a dict: impedance (V/I_total), current (ring currents at
          V = 1), resistance R_k = 2 pi r_k / (sigma A_k), cell_loss (time-average
          loss per 1 A peak terminal current) and true_relative_residual
          (raises above 1e-6).
          )doc");

    // ------------------------------------------------------------------
    // Tetrahedral volume PEEC (rad_peec_tet.h)
    // ------------------------------------------------------------------

    m.def("prima_reduce",
          [](nb::handle L_input, nb::handle R_input, nb::handle branch_nodes_input, std::size_t n_nodes, const std::vector<int>& port_plus,
             const std::vector<int>& port_minus, std::size_t order, double s0) {
              auto L = ContiguousNumpyInput<double>(L_input);
              auto R = ContiguousNumpyInput<double>(R_input);
              auto branch_nodes = ContiguousNumpyInput<int>(branch_nodes_input);
              if (L.ndim() != 2 || L.shape(0) != L.shape(1) || R.ndim() != 1 || R.shape(0) != L.shape(0))
                  throw std::invalid_argument("L must be (n, n) and R (n,)");
              return PrimaReduceToDict(
                  PrimaInput(std::vector<double>(L.data(), L.data() + L.size()),
                             std::vector<double>(R.data(), R.data() + R.size()),
                             branch_nodes, n_nodes, port_plus, port_minus), order, s0);
          },
          nb::arg("L"), nb::arg("R"), nb::arg("branch_nodes"), nb::arg("n_nodes"),
          nb::arg("port_plus"), nb::arg("port_minus"), nb::arg("order"), nb::arg("s0") = 0.0,
          R"doc(
          PRIMA reduction of a dense branch port model.

          L, R and the incidence (branch_nodes, n_nodes, ports) are passed
          together so the energy and the incidence come from one model.
          Block Arnoldi on (G + s0 E)^-1 E from (G + s0 E)^-1 B and the
          congruence E_q = V^T E V, G_q = V^T G V, B_q = V^T B of the MNA
          port model E = [[L,0],[0,0]], G = [[R,A^T],[-A,0]], B = [0;P]
          (port current in, port voltage out).  Ground is port_minus[0].
          Raises on malformed input, L not positive definite, an order
          below the independent port start-block rank, a failed Cholesky
          factor, a shifted solve with true residual above 1e-6, or
          negative reduced magnetic energy.

          Returns dict: V, E, G, B, q, n_full, s0, deflated,
          max_solve_residual, min_E_eig_over_max.
          )doc");
    m.def("bem_prima_reduce",
          [](nb::handle L_input, nb::handle M_input, nb::handle D_input, nb::handle g_input, int order, double s0, double z0) {
              auto L = ContiguousNumpyInput<double>(L_input);
              auto M = ContiguousNumpyInput<double>(M_input);
              auto D = ContiguousNumpyInput<double>(D_input);
              auto g = ContiguousNumpyInput<double>(g_input);
              if (L.ndim() != 2 || L.shape(0) != L.shape(1)
                  || M.ndim() != 2 || M.shape(0) != L.shape(0) || M.shape(1) != L.shape(1)
                  || D.ndim() != 2 || D.shape(1) != L.shape(0)
                  || g.ndim() != 1 || g.shape(0) != D.shape(0)
                  || L.shape(0) > std::numeric_limits<int>::max()
                  || D.shape(0) > std::numeric_limits<int>::max())
                  throw std::invalid_argument("BEM PRIMA expects square L and M, D of shape (m, n) and g of shape (m,)");
              const int n = static_cast<int>(L.shape(0));
              const int m = static_cast<int>(D.shape(0));
              const int threads = GetMaxThreads();
              peec_prima::SurfaceModel model;
              {
                  nb::gil_scoped_release release;
                  SuspendTaskManager suspended_workers;
                  model = peec_prima::ReduceSurface(L.data(), M.data(), D.data(), g.data(),
                                                    n, m, order, s0, z0, threads);
              }
              const auto q = static_cast<std::ptrdiff_t>(model.q);
              auto V = NumpyOutput<double>({static_cast<std::ptrdiff_t>(n), q});
              auto Lq = NumpyOutput<double>({q, q});
              auto Mq = NumpyOutput<double>({q, q});
              auto Cq = NumpyOutput<double>({q});
              std::copy(model.V.begin(), model.V.end(), V.data());
              std::copy(model.L.begin(), model.L.end(), Lq.data());
              std::copy(model.M.begin(), model.M.end(), Mq.data());
              std::copy(model.C.begin(), model.C.end(), Cq.data());
              nb::dict result;
              result["V"] = V; result["L"] = Lq; result["M"] = Mq;
              result["C"] = Cq;
              result["basis_orders"] = model.basis_orders;
              result["factor_s"] = model.factor_s;
              result["moments_s"] = model.moments_s;
              result["projection_s"] = model.projection_s;
              result["q"] = q; result["max_solve_residual"] = model.max_solve_residual;
              return result;
          }, nb::arg("L"), nb::arg("M"), nb::arg("D"), nb::arg("g"),
          nb::arg("order"), nb::arg("s0"), nb::arg("z0"),
          "Project the terminal EFIE saddle in the square-root frequency coordinate.");
    m.def("tet_potential",
          [](nb::handle x_input, nb::handle verts_input) {
              auto x = ContiguousNumpyInput<double>(x_input);
              auto verts = ContiguousNumpyInput<double>(verts_input);
              if (x.size() != 3 || verts.ndim() != 2 || verts.shape(0) != 4 || verts.shape(1) != 3)
                  throw std::invalid_argument("x must have 3 entries and verts shape (4, 3)");
              double v[4][3];
              for (int k = 0; k < 4; ++k)
                  for (int j = 0; j < 3; ++j)
                      v[k][j] = verts.data()[3 * k + j];
              double p0, p1[3];
              peec_tet::TetPotential(x.data(), v, p0, p1);
              return nb::make_tuple(p0, nb::make_tuple(p1[0], p1[1], p1[2]));
          },
          nb::arg("x").none(), nb::arg("verts"),
          "Closed-form int 1/|x-y| dy and int y/|x-y| dy over one tetrahedron.");

    m.def("tet_inductance",
          [](nb::handle points_input, nb::handle tets_input, nb::handle face_coef_input, nb::handle face_dof_input, std::size_t n_dof,
             double near_factor, double moderate_factor, int near_order) {
              auto points = ContiguousNumpyInput<double>(points_input);
              auto tets = ContiguousNumpyInput<int>(tets_input);
              auto face_coef = ContiguousNumpyInput<double>(face_coef_input);
              auto face_dof = ContiguousNumpyInput<int>(face_dof_input);
              if (points.ndim() != 2 || points.shape(1) != 3)
                  throw std::invalid_argument("points must have shape (n, 3)");
              if (tets.ndim() != 2 || tets.shape(1) != 4)
                  throw std::invalid_argument("tets must have shape (m, 4)");
              if (face_coef.ndim() != 2 || face_coef.shape(0) != tets.shape(0) || face_coef.shape(1) != 4
                  || face_dof.ndim() != 2 || face_dof.shape(0) != tets.shape(0) || face_dof.shape(1) != 4)
                  throw std::invalid_argument("face_coef and face_dof must have shape (m, 4)");
              peec_tet::TetMesh mesh;
              mesh.points = points.data();
              mesh.n_points = static_cast<std::size_t>(points.shape(0));
              mesh.tets = tets.data();
              mesh.n_tet = static_cast<std::size_t>(tets.shape(0));
              mesh.face_coef = face_coef.data();
              mesh.face_dof = face_dof.data();
              mesh.n_dof = n_dof;
              std::vector<double> L;
              {
                  nb::gil_scoped_release release;
                  L = peec_tet::AssembleInductance(mesh, near_factor, moderate_factor, near_order);
              }
              const auto n = static_cast<std::ptrdiff_t>(n_dof);
              auto out = NumpyOutput<double>({n, n});
              std::copy(L.begin(), L.end(), out.data());
              return out;
          },
          nb::arg("points"), nb::arg("tets"), nb::arg("face_coef"), nb::arg("face_dof"), nb::arg("n_dof"),
          nb::arg("near_factor") = 3.0, nb::arg("moderate_factor") = 10.0, nb::arg("near_order") = 3,
          R"doc(
          Galerkin partial inductance [H] of lowest-order face currents on flat
          tetrahedra, w = c (x - v_opp) for the face opposite local vertex k.
          face_coef and face_dof come from the finite-element space (-1: not an
          unknown).  Rows run in parallel under a caller-owned ngsolve.TaskManager.
          )doc");

    m.def("tet_kkt_solve",
          [](nb::handle L_input, nb::handle r_row_input, nb::handle r_col_input, nb::handle r_val_input, std::size_t n_con, nb::handle d_row_input, nb::handle d_col_input,
             nb::handle d_val_input, nb::handle b_input,
             double omega, double max_gib) {
              auto L = ContiguousNumpyInput<double>(L_input);
              auto r_row = ContiguousNumpyInput<int>(r_row_input);
              auto r_col = ContiguousNumpyInput<int>(r_col_input);
              auto r_val = ContiguousNumpyInput<double>(r_val_input);
              auto d_row = ContiguousNumpyInput<int>(d_row_input);
              auto d_col = ContiguousNumpyInput<int>(d_col_input);
              auto d_val = ContiguousNumpyInput<double>(d_val_input);
              auto b = ContiguousNumpyInput<std::complex<double>>(b_input);
              if (L.ndim() != 2 || L.shape(0) != L.shape(1))
                  throw std::invalid_argument("L must be square");
              const auto nd = static_cast<std::size_t>(L.shape(0));
              std::vector<double> Lv(L.data(), L.data() + nd * nd);
              peec_tet::Triplets R, D;
              R.row.assign(r_row.data(), r_row.data() + r_row.size());
              R.col.assign(r_col.data(), r_col.data() + r_col.size());
              R.value.assign(r_val.data(), r_val.data() + r_val.size());
              D.row.assign(d_row.data(), d_row.data() + d_row.size());
              D.col.assign(d_col.data(), d_col.data() + d_col.size());
              D.value.assign(d_val.data(), d_val.data() + d_val.size());
              std::vector<std::complex<double>> bv(b.data(), b.data() + b.size());
              peec_tet::KKTSolution sol;
              {
                  nb::gil_scoped_release release;
                  SuspendTaskManager suspended_workers;   // LAPACK owns the threads of the dense solve
                  sol = peec_tet::SolveKKT(nd, Lv, R, n_con, D, bv, omega, max_gib * 1073741824.0);
              }
              auto current = NumpyOutput<std::complex<double>>({static_cast<std::ptrdiff_t>(sol.current.size())});
              std::copy(sol.current.begin(), sol.current.end(), current.data());
              auto potential = NumpyOutput<std::complex<double>>({static_cast<std::ptrdiff_t>(sol.potential.size())});
              std::copy(sol.potential.begin(), sol.potential.end(), potential.data());
              nb::dict out;
              out["current"] = current;
              out["potential"] = potential;
              out["true_relative_residual"] = sol.true_relative_residual;
              return out;
          },
          nb::arg("L"), nb::arg("r_row"), nb::arg("r_col"), nb::arg("r_val"), nb::arg("n_con"),
          nb::arg("d_row"), nb::arg("d_col"), nb::arg("d_val"), nb::arg("b"), nb::arg("omega"), nb::arg("max_gib"),
          R"doc(
          Dense solve of [R + j omega L, D^T; D, 0] [I; phi] = [b; 0] (R and D as
          triplets); raises when the true relative residual exceeds 1e-6.
          )doc");
}
