/**
 * @file radia_pybind.cpp
 * @brief Radia Python bindings using pybind11 (NGSolve-style)
 *
 * This file provides pybind11 bindings for all Radia C API functions.
 * It is the sole Python binding implementation (legacy radpy_pyapi.cpp removed 2026-01).
 *
 * The module is named _radia_pybind and is imported by src/radia/__init__.py.
 *
 * @author Claude Opus 4.5
 * @date 2026-01-25
 */

// NGSolve headers MUST be included FIRST, before Radia headers.
// Radia's radentry.h defines EXP as __declspec(dllexport) which conflicts
// with the EXP enum value in NGSolve's evalfunc.hpp.
#include "../core/envelope_stop.hpp"
#include <fem.hpp>
#include <comp.hpp>
#include <meshing.hpp>
#include <python_ngstd.hpp>
#include "rad_blas.h"
#include "rad_periodic_h1.hpp" // Preserves the base space's boundary flags.

// Temporarily undefine EXP if NGSolve headers left it undefined
// (radentry.h will redefine it)
#ifdef EXP
#undef EXP
#endif

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <pybind11/functional.h>
#include <pybind11/complex.h>
#include "rad_hdiv_lattice_fft.h"

#include <algorithm>
#include <vector>
#include <array>
#include <atomic>
#include <complex>
#include <cmath>
#include <string>
#include <stdexcept>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <optional>
#include <utility>
#include <cstring>
#include <cctype>
#include <climits>
#include <limits>

// Radia core headers (after NGSolve to avoid EXP macro conflict)
#include "radentry.h"
#include "rad_constants.h"
#include "rad_highorder_nodes.h"
#include "rad_classic_field_snapshot.h"
#include "rad_hacapk_peec.h"  // HACApK PEEC adapter (manager + sanity check)
#include "rad_hacapk_peec_tet.h"  // HACApK tetrahedral volume PEEC inductance

// HACApK PCA cluster strategy setter/getter (C symbols).
// Forward-declared at file scope so the lambdas in PYBIND11_MODULE can call them.
extern "C" {
    void cHACApK_set_cluster_strategy(int strategy);
    int  cHACApK_get_cluster_strategy(void);

}
#include "rad_hacapk_bem.h"   // HACApK scalar BEM adapter (Laplace SL/DL Galerkin)
#include "rad_bem_galerkin.h" // Fast Galerkin SL/DL assembler
#include "rad_biot_savart_filaments.h" // Fast Biot-Savart H/A from finite-segment filaments
#include "rad_biot_savart_surface.h"   // Fast Biot-Savart B/A from triangulated surface
#include "rad_equivalence_source.h"    // Stratton-Chu equivalence-theorem reconstruction
#include "rad_average_field.h" // Closed-form cuboid average B (Wakao Part 6 §7)
#include "rad_stream_function.h" // (ACA+)+TSVD stream-function coil solver
#include "rad_evrs_tmethod.h" // EVRS/T-method algebra kernel (T --curl--> J)
#include "rad_hybrid_vim_schur.h" // Complex Schur/SIBC helper kernels for hybrid VIM
#include "rad_peec_matrices.h"  // PEECMatrixBuilder for filament input
#include "rad_hdiv_vim.h"        // Symmetric HDiv-type VIM demag operator (N = B^T G B)
#include "rad_hdiv_hysteresis.h" // Energy-based B-input vector Stop material
#include "rad_hdiv_field_evaluator.h" // Persistent BDM1 field source + target tree
#include "rad_lie_map_batch.h"        // Batched Dragt-Finn Lie-map ensemble tracking
#include "rad_lie_map_kernel.h"       // Fourth-order Lie-map construction kernel
#include "rad_orbit_tracker.h"        // Native 3D reference-orbit tracker
#include "rad_hacapk_hdiv.h"     // HACApK H-matrix for the HDiv-type VIM demag operator
#include "rad_ngsolve_field_coefficients.h" // Shared evaluator CoefficientFunctions
#include "rad_ngsolve_operators.h" // Shared native matrices for pybind11 and MATLAB MEX
#include "rad_ngsolve_radia_field.h" // Shared Radia-backed CoefficientFunction
#include "rad_planar_charges.h"  // Shared 2D planar exterior field + Maxwell torque
#include "rad_planar_energy.h"
#include "rad_planar_current_quadrature.h"
#include "rad_parallel.h"        // NGSolve TaskManager thread policy
#include "rad_beam_transfer_pybind.h" // Distributed R/T/U transfer attribution
#include "rad_beam_dynamics_pybind.h" // Native fields, Lorentz RHS, RK4/Boris tracking
#include <core/taskmanager.hpp>  // ngcore::ParallelFor / TaskManager (HDiv-VIM batched field, obs-parallel)

extern radTApplication rad;
void RadiaReleasePythonElement(int key) noexcept;
extern "C" int RadObjCntCanAdd(int key, const int* members, int count);

namespace py = pybind11;

#include "rad_near_trace_bindings.h"
using namespace pybind11::literals;

// ============================================================================
// Helper Functions
// ============================================================================

namespace {

void check_error(int errCode);

// Each Python owner is responsible for one registry entry.
class OwnedElement {
public:
    explicit OwnedElement(int key) noexcept : key_(key) {}
    OwnedElement(OwnedElement&& other) noexcept : key_(std::exchange(other.key_, 0)) {}
    ~OwnedElement() {
        if (key_ != 0) RadiaReleasePythonElement(key_);
    }

    int Key() const noexcept { return key_; }

private:
    int key_;
};

class Material : public OwnedElement {
public:
    explicit Material(int key) : OwnedElement(key) {
        if (key <= 0) throw std::runtime_error("Material creation did not produce a native entry");
    }
    Material(Material&&) noexcept = default;
    virtual ~Material() = default;
};

class Object : public OwnedElement {
protected:
    explicit Object(int key) noexcept : OwnedElement(key) {}
    explicit Object(OwnedElement&& element) noexcept : OwnedElement(std::move(element)) {}

public:
    Object(Object&&) noexcept = default;
    static Object Adopt(int key) { return Object(key); }
    virtual ~Object() = default;

    const py::object& GetMaterial() const noexcept { return material_; }
    void SetMaterial(py::object material);

    py::object Copy() const {
        int key = 0;
        char options[] = "";
        check_error(RadObjDpl(&key, Key(), options));
        return AdoptCopy(OwnedElement(key));
    }

    virtual py::object AdoptCopy(OwnedElement&& element) const {
        Object copy(std::move(element));
        CopyMaterialTo(copy);
        return py::cast(std::move(copy));
    }

protected:
    void CopyMaterialTo(Object& copy) const { copy.material_ = material_; }

private:
    py::object material_ = py::none();
};

int SourceKey(py::handle object) {
    if (py::isinstance<Object>(object)) {
        return object.cast<const Object&>().Key();
    }
    return object.cast<int>();
}

int MaterialKey(py::handle material) {
    return py::isinstance<Material>(material)
        ? material.cast<const Material&>().Key()
        : material.cast<int>();
}

/**
 * @brief Convert Python list/array to std::vector<double>
 */
std::vector<double> to_vector(const py::object& obj) {
    if (py::isinstance<py::array>(obj)) {
        auto arr = obj.cast<py::array_t<double>>();
        auto buf = arr.request();
        double* ptr = static_cast<double*>(buf.ptr);
        return std::vector<double>(ptr, ptr + buf.size);
    } else if (py::isinstance<py::list>(obj)) {
        return obj.cast<std::vector<double>>();
    } else if (py::isinstance<py::tuple>(obj)) {
        py::tuple tup = obj.cast<py::tuple>();
        std::vector<double> result;
        result.reserve(tup.size());
        for (size_t i = 0; i < tup.size(); i++) {
            result.push_back(tup[i].cast<double>());
        }
        return result;
    }
    throw std::runtime_error("Expected list, tuple, or numpy array");
}

using F64Array = py::array_t<double, py::array::c_style | py::array::forcecast>;
using I32Array = py::array_t<int, py::array::c_style | py::array::forcecast>;

template <typename T>
struct Array1DView {
    const T* data = nullptr;
    std::size_t size = 0;
};

template <typename T>
Array1DView<T> array_1d_view(
        py::array_t<T, py::array::c_style | py::array::forcecast> arr,
        const char* name) {
    auto buf = arr.request();
    if (buf.ndim != 1)
        throw std::runtime_error(std::string(name) + " must be a 1D contiguous array");
    return {static_cast<const T*>(buf.ptr), static_cast<std::size_t>(buf.size)};
}

template <typename T>
std::vector<T> to_1d_vector(
        py::array_t<T, py::array::c_style | py::array::forcecast> arr,
        const char* name) {
    auto buf = arr.request();
    if (buf.ndim != 1)
        throw std::runtime_error(std::string(name) + " must be a 1D contiguous array");
    const T* ptr = static_cast<const T*>(buf.ptr);
    return std::vector<T>(ptr, ptr + buf.size);
}

template <typename T>
py::array_t<T> to_numpy_1d(const std::vector<T>& values) {
    py::array_t<T> out(values.size());
    if (!values.empty())
        std::memcpy(out.mutable_data(), values.data(), values.size() * sizeof(T));
    return out;
}

struct Matrix2D {
    std::vector<double> values;
    int rows = 0;
    int cols = 0;
};

struct ComplexMatrix2D {
    std::vector<std::complex<double>> values;
    int rows = 0;
    int cols = 0;
};

Matrix2D to_matrix_2d(F64Array arr, const char* name) {
    auto buf = arr.request();
    if (buf.ndim != 2)
        throw std::runtime_error(std::string(name) + " must be a 2D contiguous array");
    Matrix2D out;
    out.rows = static_cast<int>(buf.shape[0]);
    out.cols = static_cast<int>(buf.shape[1]);
    const double* ptr = static_cast<const double*>(buf.ptr);
    out.values.assign(ptr, ptr + buf.size);
    return out;
}

ComplexMatrix2D to_complex_matrix_2d(
        py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> arr,
        const char* name) {
    auto buf = arr.request();
    if (buf.ndim != 2)
        throw std::runtime_error(std::string(name) + " must be a 2D contiguous array");
    ComplexMatrix2D out;
    out.rows = static_cast<int>(buf.shape[0]);
    out.cols = static_cast<int>(buf.shape[1]);
    const auto* ptr = static_cast<const std::complex<double>*>(buf.ptr);
    out.values.assign(ptr, ptr + buf.size);
    return out;
}

py::array_t<double> to_numpy_2d(const std::vector<double>& values, int rows, int cols) {
    py::array_t<double> out({rows, cols});
    if (!values.empty())
        std::memcpy(out.mutable_data(), values.data(), values.size() * sizeof(double));
    return out;
}

py::array_t<std::complex<double>> to_numpy_complex_2d(
        const std::vector<std::complex<double>>& values, int rows, int cols) {
    py::array_t<std::complex<double>> out({rows, cols});
    if (!values.empty())
        std::memcpy(out.mutable_data(), values.data(), values.size() * sizeof(std::complex<double>));
    return out;
}

template <typename Factory>
std::shared_ptr<RadHACApKChargeGram> build_charge_gram_released(
        Factory&& factory, double eps, int leaf, double eta, bool build,
        const char* failure_message) {
    std::shared_ptr<RadHACApKChargeGram> manager;
    {
        py::gil_scoped_release release;
        manager = factory();
        if (build) {
            RadHACApKParams params;
            params.aca_eps = eps;
            params.leaf_size = leaf;
            params.eta = eta;
            params.print_level = 0;
            if (!manager->BuildHMatrix(params))
                throw std::runtime_error(failure_message);
        } else manager->PrepareGeometryOnly();
    }
    return manager;
}

py::dict solve_timings_dict(const RadHACApKChargeGram& s) {
    py::dict timings;
    for (const auto& kv : s.LastSolveTimings()) timings[py::str(kv.first)] = kv.second;
    return timings;
}

struct ScalarSparseCOO {
    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<double> values;
    int size = 0;
};

ScalarSparseCOO extract_ngsolve_scalar_sparse(
        const std::shared_ptr<ngla::BaseMatrix>& matrix, const char* caller) {
    if (!matrix)
        throw std::runtime_error(std::string(caller) + ": null NGSolve matrix");
    if (matrix->VHeight() != matrix->VWidth())
        throw std::runtime_error(std::string(caller) + ": matrix must be square");
    const auto* sparse = dynamic_cast<const ngla::SparseMatrix<double>*>(matrix.get());
    if (!sparse)
        throw std::runtime_error(
            std::string(caller) +
            ": expected an assembled scalar ngla::SparseMatrix<double>; "
            "assemble the NGSolve BilinearForm before configuring HDiv-VIM");

    ScalarSparseCOO result;
    result.size = matrix->VHeight();
    result.rows.reserve(sparse->NZE());
    result.cols.reserve(sparse->NZE());
    result.values.reserve(sparse->NZE());
    for (int row = 0; row < result.size; ++row) {
        const auto indices = sparse->GetRowIndices(row);
        const auto values = sparse->GetRowValues(row);
        if (indices.Size() != values.Size())
            throw std::runtime_error(std::string(caller) + ": inconsistent sparse row");
        for (int local = 0; local < indices.Size(); ++local) {
            result.rows.push_back(row);
            result.cols.push_back(indices[local]);
            result.values.push_back(values[local]);
        }
    }
    return result;
}

// Native NGSolve matrix facades are shared with the MATLAB MEX gateway.

/**
 * @brief Convert 2D Python list to flat array with vertex data
 * Returns vertex data and count
 */
std::pair<std::vector<double>, int> to_vertex_array(const py::list& vertices) {
    int nv = static_cast<int>(vertices.size());
    std::vector<double> flat;
    flat.reserve(nv * 3);

    for (const auto& v : vertices) {
        auto coord = to_vector(v.cast<py::object>());
        if (coord.size() != 3) {
            throw std::runtime_error("Each vertex must have 3 coordinates");
        }
        flat.insert(flat.end(), coord.begin(), coord.end());
    }

    return {flat, nv};
}

/**
 * @brief Convert C++ error code to Python exception if needed
 */
void check_error(int errCode) {
    if (errCode != 0) {
        char errText[2048] = {0};
        RadErrGetText(errText, errCode);
        throw std::runtime_error(std::string("Radia error: ") + errText);
    }
}

// The legacy result buffer is shared. Keep the GIL from query through readback.
struct NativeDoubleResult {
    NativeDoubleResult() { RadDoubleResultClear(); }
    ~NativeDoubleResult() { RadDoubleResultClear(); }
};

int CenterFieldRows(const int* shape)
{
    if (shape[0] == 0) return 0;
    if (shape[0] != 3 || shape[1] != 3 || shape[2] != 2 || shape[3] < 0)
        throw std::runtime_error("Unexpected center and field result shape");
    return shape[3];
}

const double* CenterFieldData(int rows)
{
    static constexpr double empty[6] = {};
    if (rows == 0) return empty;
    const double* data = RadObjMResultView(rows);
    if (!data) throw std::runtime_error("Unexpected center and field result size");
    return data;
}

} // anonymous namespace


// ============================================================================
// Object Creation Functions
// ============================================================================

namespace radia_objects {

// Python fixed-magnet boxes use the surface-charge hexahedron route.
// The surface-current rectangular block kernel and its C entry serve native callers.

/**
 * @brief Compute cross product of two 3D vectors
 */
static void cross3(const double* a, const double* b, double* result) {
    result[0] = a[1] * b[2] - a[2] * b[1];
    result[1] = a[2] * b[0] - a[0] * b[2];
    result[2] = a[0] * b[1] - a[1] * b[0];
}

/**
 * @brief Compute dot product of two 3D vectors
 */
static double dot3(const double* a, const double* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/**
 * @brief Normalize a 3D vector in place, return magnitude
 */
static double normalize3(double* v) {
    double mag = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    if (mag > 1e-15) {
        v[0] /= mag;
        v[1] /= mag;
        v[2] /= mag;
    }
    return mag;
}

/**
 * @brief Create hexahedral element from 8 vertices
 *
 * Face ordering: indices 0 through 5
 *
 * Faces are assigned by vertex connectivity.
 * Each face is defined by the 4 vertices specified in the kkh array.
 *
 * @param vertices 8 vertices in CHEXA ordering
 * @param magnetization Magnetization vector [Mx, My, Mz] in A/m
 * @return Object handle
 */
int CreateHexahedron(py::list vertices, py::array_t<double> magnetization) {
    if (py::len(vertices) != 8) {
        throw py::value_error("Hexahedron requires exactly 8 vertices");
    }

    auto [flat_verts, nv] = to_vertex_array(vertices);
    auto m = magnetization.unchecked<1>();

    if (m.size() != 3) {
        throw std::runtime_error("magnetization must have 3 elements");
    }

    double M[3] = {m(0), m(1), m(2)};

    // Extract vertex coordinates (0-indexed)
    double v[8][3];
    for (int i = 0; i < 8; i++) {
        v[i][0] = flat_verts[i * 3 + 0];
        v[i][1] = flat_verts[i * 3 + 1];
        v[i][2] = flat_verts[i * 3 + 2];
    }

    // Netgen hexahedron vertex convention (1-indexed):
    //      5----8      Vertices 1-4: z- (bottom)
    //     /|   /|      Vertices 5-8: z+ (top)
    //    6----7 |
    //    | 1--|-4      Face vertex order: CCW when viewed from outside
    //    |/   |/       -> outward normal by right-hand rule
    //    2----3
    //
    // Face definitions (1-indexed):
    //   Face 1 (index 0): z- = 1-2-3-4  (bottom)
    //   Face 2 (index 1): x+ = 2-6-7-3  (right)
    //   Face 3 (index 2): y- = 1-5-6-2  (front)
    //   Face 4 (index 3): x- = 1-4-8-5  (left)
    //   Face 5 (index 4): y+ = 3-7-8-4  (back)
    //   Face 6 (index 5): z+ = 5-8-7-6  (top)
    // NOTE: 1-indexed vertex references (Radia C++ core convention).
    // v[] array above is 0-indexed for coordinate access.
    // These indices are passed directly to PolyhedronDLL which expects 1-indexed.
    static const int NETGEN_FACES[6][4] = {
        {1, 2, 3, 4},  // Face 0: z- (bottom)
        {2, 6, 7, 3},  // Face 1: x+ (right)
        {1, 5, 6, 2},  // Face 2: y- (front)
        {1, 4, 8, 5},  // Face 3: x- (left)
        {3, 7, 8, 4},  // Face 4: y+ (back)
        {5, 8, 7, 6}   // Face 5: z+ (top)
    };

    // Build flat face array in Netgen order
    std::vector<int> flatFaces;
    int faceLengths[6] = {4, 4, 4, 4, 4, 4};

    for (int face_idx = 0; face_idx < 6; face_idx++) {
        for (int v_idx = 0; v_idx < 4; v_idx++) {
            flatFaces.push_back(NETGEN_FACES[face_idx][v_idx]);
        }
    }

    int handle = 0;
    double M_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double J[3] = {0, 0, 0};
    double J_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

    int err = RadObjPolyhdr(&handle, flat_verts.data(), nv,
                           flatFaces.data(), faceLengths, 6,
                           M, M_LinCoef, J, J_LinCoef);
    check_error(err);

    return handle;
}

/**
 * @brief Create tetrahedral element from 4 vertices
 *
 * @param vertices 4 vertices
 * @param magnetization Magnetization vector [Mx, My, Mz] in A/m
 * @return Object handle
 */
int CreateTetrahedron(py::list vertices, py::array_t<double> magnetization) {
    if (py::len(vertices) != 4) {
        throw std::runtime_error("Tetrahedron requires exactly 4 vertices");
    }

    auto [flat_verts, nv] = to_vertex_array(vertices);
    auto m = magnetization.unchecked<1>();

    if (m.size() != 3) {
        throw std::runtime_error("magnetization must have 3 elements");
    }

    double M[3] = {m(0), m(1), m(2)};

    // Tetrahedron face definitions (1-indexed vertices for each triangular face)
    // Following right-hand rule for outward normals
    static const int TET_FACES[4][3] = {
        {1, 3, 2},  // Base (opposite vertex 4)
        {1, 2, 4},  // Face opposite vertex 3
        {2, 3, 4},  // Face opposite vertex 1
        {3, 1, 4}   // Face opposite vertex 2
    };

    // Build flat face array and face length array
    std::vector<int> flatFaces;
    int faceLengths[4] = {3, 3, 3, 3};

    for (int f = 0; f < 4; f++) {
        for (int v = 0; v < 3; v++) {
            flatFaces.push_back(TET_FACES[f][v]);
        }
    }

    int handle = 0;
    double M_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double J[3] = {0, 0, 0};
    double J_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

    int err = RadObjPolyhdr(&handle, flat_verts.data(), nv,
                           flatFaces.data(), faceLengths, 4,
                           M, M_LinCoef, J, J_LinCoef);
    check_error(err);

    return handle;
}

/**
 * @brief Create a tetrahedral constant-current-density source.
 *
 * This is intentionally separate from Tetrahedron: a Radia polyhedron may
 * carry either magnetization or current density, never both. It is used for
 * imported winding packs whose physical source is a meshed current volume.
 *
 * @param vertices 4 vertices in the Tetrahedron convention
 * @param current_density Current density vector [Jx, Jy, Jz] in A/m^2
 * @return Object handle
 */
int CreateTetrahedronCurrent(py::list vertices, py::array_t<double> current_density) {
    if (py::len(vertices) != 4) {
        throw std::runtime_error("Tetrahedron current source requires exactly 4 vertices");
    }

    auto [flat_verts, nv] = to_vertex_array(vertices);
    auto j = current_density.unchecked<1>();
    if (j.size() != 3) {
        throw std::runtime_error("current_density must have 3 elements");
    }

    static const int TET_FACES[4][3] = {
        {1, 3, 2},
        {1, 2, 4},
        {2, 3, 4},
        {3, 1, 4},
    };
    std::vector<int> flatFaces;
    flatFaces.reserve(12);
    int faceLengths[4] = {3, 3, 3, 3};
    for (int face = 0; face < 4; ++face) {
        for (int vertex = 0; vertex < 3; ++vertex) {
            flatFaces.push_back(TET_FACES[face][vertex]);
        }
    }

    int handle = 0;
    double M[3] = {0, 0, 0};
    double M_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double J[3] = {j(0), j(1), j(2)};
    double J_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    int err = RadObjPolyhdr(&handle, flat_verts.data(), nv,
                           flatFaces.data(), faceLengths, 4,
                           M, M_LinCoef, J, J_LinCoef);
    check_error(err);
    return handle;
}

/**
 * @brief Create wedge/prism element from 6 vertices
 *
 * Wedge element with triangular top and bottom faces.
 * 5 faces total: 2 triangular (top/bottom) + 3 quadrilateral (sides)
 * 5 surface-face coefficients for fixed-magnetization field evaluation.
 *
 * Vertex convention:
 *      3-----5
 *     /|    /|
 *    / |   / |
 *   4-----+  |      Vertices 0-2: z- (bottom triangle)
 *   |  0--|--2      Vertices 3-5: z+ (top triangle)
 *   | /   | /       Bottom: v0, v1, v2 (CCW when viewed from below)
 *   |/    |/        Top: v3, v4, v5 (CCW when viewed from above)
 *   1-----+
 *
 * @param vertices 6 vertices in wedge order
 * @param magnetization Magnetization vector [Mx, My, Mz] in A/m
 * @return Object handle
 */
int CreatePrism(py::list vertices, py::array_t<double> magnetization) {
    if (py::len(vertices) != 6) {
        throw std::runtime_error("Wedge requires exactly 6 vertices");
    }

    auto [flat_verts, nv] = to_vertex_array(vertices);
    auto m = magnetization.unchecked<1>();

    if (m.size() != 3) {
        throw std::runtime_error("magnetization must have 3 elements");
    }

    double M[3] = {m(0), m(1), m(2)};

    // Wedge face definitions (1-indexed vertices)
    // Face 0: bottom triangle (v0, v2, v1) - outward normal points -z
    // Face 1: top triangle (v3, v4, v5) - outward normal points +z
    // Face 2: quad side (v0, v1, v4, v3)
    // Face 3: quad side (v1, v2, v5, v4)
    // Face 4: quad side (v2, v0, v3, v5)

    // Build flat face array (1-indexed for RadObjPolyhdr)
    std::vector<int> flatFaces;
    int faceLengths[5] = {3, 3, 4, 4, 4};

    // Face 0: bottom triangle (CCW from below = CW from above)
    flatFaces.push_back(1);  // v0
    flatFaces.push_back(3);  // v2
    flatFaces.push_back(2);  // v1

    // Face 1: top triangle (CCW from above)
    flatFaces.push_back(4);  // v3
    flatFaces.push_back(5);  // v4
    flatFaces.push_back(6);  // v5

    // Face 2: front quad (v0, v1, v4, v3)
    flatFaces.push_back(1);  // v0
    flatFaces.push_back(2);  // v1
    flatFaces.push_back(5);  // v4
    flatFaces.push_back(4);  // v3

    // Face 3: right quad (v1, v2, v5, v4)
    flatFaces.push_back(2);  // v1
    flatFaces.push_back(3);  // v2
    flatFaces.push_back(6);  // v5
    flatFaces.push_back(5);  // v4

    // Face 4: left quad (v2, v0, v3, v5)
    flatFaces.push_back(3);  // v2
    flatFaces.push_back(1);  // v0
    flatFaces.push_back(4);  // v3
    flatFaces.push_back(6);  // v5

    int handle = 0;
    double M_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double J[3] = {0, 0, 0};
    double J_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

    int err = RadObjPolyhdr(&handle, flat_verts.data(), nv,
                           flatFaces.data(), faceLengths, 5,
                           M, M_LinCoef, J, J_LinCoef);
    check_error(err);

    return handle;
}

/**
 * @brief Create pyramid element from 5 vertices
 *
 * Square-base pyramid: 1 quadrilateral base + 4 triangular sides.
 * 5 faces total.  The object constructor is retained for fixed magnetization
 * field evaluation; mesh-backed magnetic-material solves route through HDiv-VIM.
 *
 * Vertex convention (matches netgen_mesh_import.PYRAMID_FACES):
 *   v0..v3 = base quad, v4 = apex.
 *   Base   : (v0, v3, v2, v1)  -- outward normal points away from the apex
 *   Sides  : (v0,v1,v4) (v1,v2,v4) (v2,v3,v4) (v3,v0,v4)
 *
 * @param vertices 5 vertices: base v0..v3 then apex v4
 * @param magnetization Magnetization vector [Mx, My, Mz] in A/m
 * @return Object handle
 */
int CreatePyramid(py::list vertices, py::array_t<double> magnetization) {
    if (py::len(vertices) != 5) {
        throw std::runtime_error("Pyramid requires exactly 5 vertices");
    }

    auto [flat_verts, nv] = to_vertex_array(vertices);
    auto m = magnetization.unchecked<1>();

    if (m.size() != 3) {
        throw std::runtime_error("magnetization must have 3 elements");
    }

    double M[3] = {m(0), m(1), m(2)};

    // Pyramid face definitions (1-indexed vertices; matches netgen_mesh_import.PYRAMID_FACES).
    // Face 0: base quad (v0, v3, v2, v1) - outward normal points away from the apex.
    // Faces 1-4: triangular sides (each base edge + apex v4).
    std::vector<int> flatFaces;
    int faceLengths[5] = {4, 3, 3, 3, 3};

    // base quad
    flatFaces.push_back(1); flatFaces.push_back(4); flatFaces.push_back(3); flatFaces.push_back(2);
    // side triangles
    flatFaces.push_back(1); flatFaces.push_back(2); flatFaces.push_back(5);
    flatFaces.push_back(2); flatFaces.push_back(3); flatFaces.push_back(5);
    flatFaces.push_back(3); flatFaces.push_back(4); flatFaces.push_back(5);
    flatFaces.push_back(4); flatFaces.push_back(1); flatFaces.push_back(5);

    int handle = 0;
    double M_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double J[3] = {0, 0, 0};
    double J_LinCoef[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

    int err = RadObjPolyhdr(&handle, flat_verts.data(), nv,
                           flatFaces.data(), faceLengths, 5,
                           M, M_LinCoef, J, J_LinCoef);
    check_error(err);

    return handle;
}

/**
 * @brief Create container for objects
 *
 * @param objects List of object handles
 * @return Container handle
 */
class Compound : public Object {
public:
    explicit Compound(const py::iterable& members)
        : Compound(UniqueMembers(members)) {}

    const py::tuple& Members() const noexcept { return members_; }

    void Add(py::object member) {
        int key = member.cast<const Object&>().Key();
        for (auto existing : members_) {
            if (existing.cast<const Object&>().Key() == key) return;
        }
        if (!RadObjCntCanAdd(Key(), &key, 1)) {
            throw py::value_error("Cannot add this member to the compound");
        }
        py::tuple next(members_.size() + 1);
        for (py::ssize_t i = 0; i < members_.size(); ++i) next[i] = members_[i];
        next[members_.size()] = member;
        check_error(RadObjAddToCnt(Key(), &key, 1));
        members_ = std::move(next);
    }

    py::object AdoptCopy(OwnedElement&& element) const override {
        const int count = RadObjCntBorrowMembers(element.Key(), nullptr, 0);
        if (count < 0 || static_cast<py::ssize_t>(count) != members_.size()) {
            throw std::runtime_error("Copied compound has an unexpected member count");
        }
        std::vector<int> aliases(count);
        std::vector<OwnedElement> owners;
        owners.reserve(count);
        if (count > 0 && RadObjCntBorrowMembers(element.Key(), aliases.data(), count) != count) {
            throw std::runtime_error("Could not acquire copied compound members");
        }
        for (const int alias : aliases) owners.emplace_back(alias);

        // Use the original native member order to pair the copied members,
        // then arrange them in the original Python insertion order.
        std::vector<int> original_order(count);
        if (count > 0) check_error(RadObjCntStuf(original_order.data(), Key()));
        std::unordered_map<int, py::ssize_t> positions;
        for (py::ssize_t i = 0; i < members_.size(); ++i) {
            positions.emplace(members_[i].cast<const Object&>().Key(), i);
        }
        py::tuple members(count);
        for (int i = 0; i < count; ++i) {
            const py::ssize_t index = positions.at(original_order[i]);
            members[index] = members_[index].cast<const Object&>().AdoptCopy(std::move(owners[i]));
        }
        Compound copy(std::move(element), std::move(members));
        CopyMaterialTo(copy);
        return py::cast(std::move(copy));
    }

private:
    explicit Compound(py::tuple members)
        : Object(Create(members)), members_(std::move(members)) {}

    Compound(OwnedElement&& element, py::tuple members)
        : Object(std::move(element)), members_(std::move(members)) {}

    static py::tuple UniqueMembers(const py::iterable& members) {
        py::list unique;
        std::unordered_set<int> keys;
        for (auto member : members) {
            if (keys.insert(member.cast<const Object&>().Key()).second) unique.append(member);
        }
        return py::tuple(unique);
    }

    static int Create(const py::tuple& members) {
        if (members.size() > INT_MAX) {
            throw py::value_error("Too many compound members");
        }
        std::vector<int> keys;
        keys.reserve(members.size());
        for (auto member : members) keys.push_back(member.cast<const Object&>().Key());
        int key = 0;
        check_error(RadObjCnt(&key, keys.data(), static_cast<int>(keys.size())));
        return key;
    }

    py::tuple members_;
};

class Hexahedron : public Object {
public:
    Hexahedron(py::list vertices, py::array_t<double> magnetization)
        : Object(CreateHexahedron(std::move(vertices), std::move(magnetization))) {}
};

class Tetrahedron : public Object {
public:
    Tetrahedron(py::list vertices, py::array_t<double> magnetization)
        : Object(CreateTetrahedron(std::move(vertices), std::move(magnetization))) {}
};

class Prism : public Object {
public:
    Prism(py::list vertices, py::array_t<double> magnetization)
        : Object(CreatePrism(std::move(vertices), std::move(magnetization))) {}
};

class Pyramid : public Object {
public:
    Pyramid(py::list vertices, py::array_t<double> magnetization)
        : Object(CreatePyramid(std::move(vertices), std::move(magnetization))) {}
};

class TetrahedronCurrent : public Object {
public:
    TetrahedronCurrent(py::list vertices, py::array_t<double> current_density)
        : Object(CreateTetrahedronCurrent(std::move(vertices), std::move(current_density))) {}
};

int CreateCompound(py::list objects) {
    std::vector<int> handles;
    for (const auto& obj : objects) {
        handles.push_back(SourceKey(obj));
    }

    int handle = 0;
    int err = RadObjCnt(&handle, handles.data(), static_cast<int>(handles.size()));
    check_error(err);

    return handle;
}

/**
 * @brief Create background field source with callback
 *
 * @param callback Python function that takes [x,y,z] and returns [Bx,By,Bz] in Tesla
 * @return Object handle
 */
int CreateBackgroundField(py::function callback) {
    int handle = 0;
    int err = RadObjBckgCF(&handle, callback.ptr());
    check_error(err);

    return handle;
}

class BackgroundField : public Object {
public:
    explicit BackgroundField(py::function callback)
        : Object(CreateBackgroundField(std::move(callback))) {}

    BackgroundField Copy() const {
        int key = 0;
        char options[] = "";
        check_error(RadObjDpl(&key, Key(), options));
        return BackgroundField(key);
    }

private:
    explicit BackgroundField(int key) : Object(key) {}
};

} // namespace radia_objects


// ============================================================================
// Field Computation Functions
// ============================================================================

namespace radia_field {

static std::size_t FieldWidth(const std::string& selector) {
    if (selector.empty()) return 15;
    std::size_t width = 0;
    for (std::size_t i = 0; i < selector.size(); ++i) {
        const int field = std::tolower(static_cast<unsigned char>(selector[i]));
        const int next = i + 1 == selector.size()
            ? 0 : std::tolower(static_cast<unsigned char>(selector[i + 1]));
        switch (field) {
        case 'b': case 'h': case 'a': case 'm': case 'j':
            width += (next == 'x' || next == 'y' || next == 'z') ? 1 : 3;
            break;
        case 'p':
            ++width;
            break;
        case 'q':
            width += 9;
            break;
        }
    }
    if (!width) throw py::value_error("Invalid field selector");
    return width;
}

py::object Field(int obj, std::string field_type,
                 py::array_t<double, py::array::c_style | py::array::forcecast> points) {
    const bool single = points.ndim() == 1;
    if ((single && points.shape(0) != 3) ||
        (!single && (points.ndim() != 2 || points.shape(1) != 3)))
        throw py::value_error("points must be shape (3,) or (N,3)");
    if (field_type.find('\0') != std::string::npos)
        throw py::value_error("Field selector must not contain null bytes");
    if (field_type == "phi") field_type = "p";

    const py::ssize_t count = single ? 1 : points.shape(0);
    const auto width = FieldWidth(field_type);
    if (width > static_cast<std::size_t>(INT_MAX) ||
        count > INT_MAX / static_cast<py::ssize_t>(width))
        throw py::value_error("Field result exceeds the supported size");
    const auto columns = static_cast<py::ssize_t>(width);
    if (single && columns == 1) {
        double result = 0;
        int written = 0;
        check_error(RadFld(&result, &written, obj, field_type.data(),
                           const_cast<double*>(points.data()), 1));
        return py::float_(result);
    }

    py::array_t<double> result(single ? std::vector<py::ssize_t>{columns}
        : columns == 1 ? std::vector<py::ssize_t>{count}
        : std::vector<py::ssize_t>{count, columns});
    if (count == 0) return result;

    // Keep the GIL around the legacy shared serialization buffer. Point
    // evaluation can use an existing caller-owned NGSolve task region.
    int written = 0;
    check_error(RadFld(result.mutable_data(), &written, obj, field_type.data(),
                       const_cast<double*>(points.data()), static_cast<int>(count)));
    if (written != count * columns)
        throw std::runtime_error("Unexpected field result size");
    return result;
}

} // namespace radia_field


// ============================================================================
// Material Functions
// ============================================================================

void Object::SetMaterial(py::object material) {
    int applied = 0;
    check_error(RadMatApl(&applied, Key(), material.cast<const Material&>().Key()));
    material_ = std::move(material);
}

namespace radia_material {

/**
 * @brief Create linear magnetic material
 *
 * @param mu_r Relative permeability (isotropic) or [mu_par, mu_perp]
 * @param easy_axis Optional easy axis for anisotropic materials
 * @return Material handle
 */
int LinearMaterial(py::object mu_r, py::object easy_axis = py::none()) {
    int handle = 0;

    if (py::isinstance<py::float_>(mu_r) || py::isinstance<py::int_>(mu_r)) {
        // Isotropic material: convert mu_r to chi (susceptibility)
        double mu_r_val = mu_r.cast<double>();
        if (mu_r_val < 1.0) {
            throw std::runtime_error("mu_r must be >= 1.0 (relative permeability)");
        }
        double ksi = mu_r_val - 1.0;  // chi = mu_r - 1
        int err = RadMatLinIso(&handle, ksi);
        check_error(err);
    } else {
        // Anisotropic material: convert [mu_par, mu_perp] to [chi_par, chi_perp]
        auto mu = to_vector(mu_r);
        if (mu.size() != 2) {
            throw std::runtime_error("For anisotropic material, mu_r must be [mu_par, mu_perp]");
        }
        if (mu[0] < 1.0 || mu[1] < 1.0) {
            throw std::runtime_error("mu_r values must be >= 1.0 (relative permeability)");
        }

        if (easy_axis.is_none()) {
            throw std::runtime_error("Anisotropic material requires easy_axis");
        }

        auto axis = to_vector(easy_axis);
        if (axis.size() != 3) {
            throw std::runtime_error("easy_axis must have 3 components");
        }

        double Ksi[2] = {mu[0] - 1.0, mu[1] - 1.0};  // chi = mu_r - 1
        int err = RadMatLinAniso(&handle, Ksi, axis.data());
        check_error(err);
    }

    return handle;
}

/**
 * @brief Create nonlinear isotropic material from B-H curve
 *
 * @param bh_data List of [H, B] pairs
 * @return Material handle
 */
int NonlinearMaterialFromTable(py::list bh_data) {
    int np = static_cast<int>(py::len(bh_data));
    std::vector<double> flat_data;
    flat_data.reserve(np * 2);

    for (const auto& pair : bh_data) {
        auto p = to_vector(pair.cast<py::object>());
        if (p.size() != 2) {
            throw std::runtime_error("Each B-H pair must have 2 elements [H, B]");
        }
        flat_data.push_back(p[0]);  // H
        flat_data.push_back(p[1]);  // B
    }

    int handle = 0;
    int err = RadMatSatIsoTab(&handle, flat_data.data(), np);
    check_error(err);

    return handle;
}

/**
 * @brief Apply material to object
 *
 * @param obj Object handle
 * @param mat Material handle
 * @return Result object handle
 */
int ApplyMaterial(int obj, int mat) {
    int result = 0;
    int err = RadMatApl(&result, obj, mat);
    check_error(err);
    return result;
}

// NOTE: MatSIBC removed (2026-02-13). Use Python SIBC (scipy Bessel) instead.

} // namespace radia_material


// ============================================================================
// Solver Functions
// ============================================================================

namespace radia_solver {

/**
 * @brief Solve magnetostatic problem
 *
 * @param obj Object or container handle
 * @param prec Convergence precision
 * @param max_iter Maximum iterations
 * @param method Legacy C++ relaxation method; only 0=LU is supported
 * @param image Image symmetry string (e.g., "+x", "-z", "+x-z") or empty
 * @return Result tuple [residual, ?, ?, iterations]
 */
py::tuple Solve(int obj, double prec, int max_iter, int method, const std::string& image = "") {
    double D[4] = {0};
    int n = 0;

    // Note: GIL release disabled because OpenMP threads in the solver
    // don't have proper Python thread state, causing crashes.
    const char* img = image.empty() ? nullptr : image.c_str();
    int err = RadSolve(D, &n, obj, prec, max_iter, method, img);
    check_error(err);

    return py::make_tuple(D[0], D[1], D[2], D[3]);
}

/**
 * @brief Build interaction matrix without solving
 *
 * @param obj Object or container handle
 * @param image Image symmetry string (e.g., "+x", "-z", "+x-z") or empty
 * @return Interaction matrix handle (for ReadDenseInteractionMatrix)
 */
int CreateInteractionMatrix(int obj, const std::string& image = "") {
    int handle = 0;
    const char* img = image.empty() ? nullptr : image.c_str();
    int err = RadBuildMatrix(&handle, obj, img);
    check_error(err);
    return handle;
}

/**
 * @brief Get solve statistics
 * @return Dictionary with timing and iteration counts
 */
py::dict GetSolveStats() {
    double stats[20] = {0};
    int n = 0;

    int err = RadGetSolveStats(stats, &n);
    if (err != 0 || n == 0) {
        return py::dict();
    }

    py::dict result;
    if (n >= 4) {
        result["t_matrix_build"] = stats[0];
        result["t_linear_solve"] = stats[1];
        result["linear_iterations"] = static_cast<int>(stats[2]);
        result["nonl_iterations"] = static_cast<int>(stats[3]);
    }
    if (n >= 6) {
        result["taskmanager_enabled"] = (stats[4] > 0.5);
        result["num_threads"] = static_cast<int>(stats[5]);
    }
    if (n >= 7) {
        result["t_lu_decomp"] = stats[6];
    }
    if (n >= 8) {
        result["t_hmatrix_build"] = stats[7];
    }
    // stats[8]/stats[9] were the moment loop-deflation cycles/alpha; surface-charge no longer connects to HACApK,
    // so they are always 0 and no longer surfaced.
    if (n >= 11) {
        result["t_moment_fieldgrad"] = stats[10];
    }
    if (n >= 12) {
        result["t_moment_system_build"] = stats[11];
    }

    return result;
}

// PreRelax REMOVED (2026-01-31) - Use InteractionMatrix() instead
// The new API is: radia.InteractionMatrix(obj, image='+x-z')
// or simply: radia.Solve(obj, prec, maxiter, method, image='+x-z')

/**
 * @brief Get the row-major interaction matrix as a NumPy array
 *
 * @param intrc_handle Interaction handle from CreateInteractionMatrix
 * @return Tuple (row-major matrix, dof), indexed by target row and source column
 */
int InteractionMatrixDof(int intrc_handle) {
    // First call to get DOF only
    int dof = 0;
    int err = RadGetInteractMatrix(nullptr, &dof, intrc_handle);
    check_error(err);

    if (dof <= 0) {
        throw std::runtime_error("No interaction matrix built");
    }

    return dof;
}

py::array_t<double> ReadDenseInteractionMatrix(int intrc_handle) {
    int dof = InteractionMatrixDof(intrc_handle);
    // Allocate and get matrix
    std::vector<double> matrix_data(static_cast<size_t>(dof) * dof);
    int err = RadGetInteractMatrix(matrix_data.data(), &dof, intrc_handle);
    check_error(err);

    // Create numpy array from row-major FlatInteract data
    py::array_t<double> result({dof, dof});
    auto r = result.mutable_unchecked<2>();

    // FlatInteract is stored ROW-MAJOR: A[i][j] at index [i * dof + j]
    // This matches C/NumPy convention, so direct copy
    for (int i = 0; i < dof; i++) {
        for (int j = 0; j < dof; j++) {
            r(i, j) = matrix_data[i * dof + j];  // Row-major: A[target][source]
        }
    }

    return result;
}

/**
 * @brief Get per-DOF hex face geometry as a numpy array
 * @param intrc_handle Interaction handle from CreateInteractionMatrix
 * @return numpy array (dof x 11): [elem_local, area, cx,cy,cz, nx,ny,nz(outward), ecx,ecy,ecz] per DOF
 */
py::array_t<double> ReadInteractionFaceGeometry(int intrc_handle) {
    int dof = 0;
    int err = RadGetFaceGeom(nullptr, &dof, intrc_handle);
    check_error(err);
    if (dof <= 0) {
        throw std::runtime_error("No interaction matrix built");
    }
    py::array_t<double> result({dof, 11});
    std::vector<double> data((size_t)dof * 11);
    err = RadGetFaceGeom(data.data(), &dof, intrc_handle);
    check_error(err);
    auto r = result.mutable_unchecked<2>();
    // G is ROW-MAJOR: G[d * 11 + j]
    for (int i = 0; i < dof; i++)
        for (int j = 0; j < 11; j++)
            r(i, j) = data[(size_t)i * 11 + (size_t)j];
    return result;
}

class InteractionMatrix : public OwnedElement {
public:
    InteractionMatrix(py::object source, const std::string& image)
        : OwnedElement(CreateInteractionMatrix(SourceKey(source), image)),
          source_(std::move(source)) {}

    int Dof() const { return InteractionMatrixDof(Key()); }
    py::array_t<double> ToDense() const { return ReadDenseInteractionMatrix(Key()); }
    py::array_t<double> FaceGeometry() const { return ReadInteractionFaceGeometry(Key()); }

private:
    py::object source_;
};

} // namespace radia_solver


// ============================================================================
// Utility Functions
// ============================================================================

namespace radia_utility {

/**
 * @brief Delete object
 * @param obj Object handle
 */
void DeleteElement(int obj) {
    int n = 0;
    int err = RadUtiDel(&n, obj);
    check_error(err);
}

/**
 * @brief Delete all objects
 */
void DeleteAllElements() {
    int n = 0;
    int err = RadUtiDelAll(&n);
    check_error(err);
}

} // namespace radia_utility


// ============================================================================
// Additional Object Creation Functions
// ============================================================================

namespace radia_objects_ext {

/**
 * @brief Create extruded polygon block
 */
Object AnalyticExtrusion(double xc, double lx, py::list polygon, const std::string& axis, py::array_t<double> magnetization) {
    std::vector<double> flat_verts;
    for (const auto& pt : polygon) {
        auto coord = to_vector(pt.cast<py::object>());
        if (coord.size() != 2) {
            throw std::runtime_error("Each polygon point must have 2 coordinates");
        }
        flat_verts.insert(flat_verts.end(), coord.begin(), coord.end());
    }
    int nv = static_cast<int>(polygon.size());

    auto m = magnetization.unchecked<1>();
    double M[3] = {m(0), m(1), m(2)};

    char a = axis[0];

    int handle = 0;
    int err = RadObjThckPgn(&handle, xc, lx, flat_verts.data(), nv, a, M);
    check_error(err);
    return Object::Adopt(handle);
}

/**
 * @brief Create cylindrical magnet
 */
Object AnalyticCylinder(py::array_t<double> center, double r, double h, int nseg,
              const std::string& axis, py::array_t<double> magnetization) {
    auto c = center.unchecked<1>();
    auto m = magnetization.unchecked<1>();
    double P[3] = {c(0), c(1), c(2)};
    double M[3] = {m(0), m(1), m(2)};
    char a = axis[0];

    int handle = 0;
    int err = RadObjCylMag(&handle, P, r, h, nseg, a, M);
    check_error(err);
    return Object::Adopt(handle);
}

/**
 * @brief Create rectangular current block
 */
int CreateBoxCurrent(py::array_t<double> center, py::array_t<double> dimensions, py::array_t<double> current_density) {
    auto c = center.unchecked<1>();
    auto d = dimensions.unchecked<1>();
    auto j = current_density.unchecked<1>();
    double P[3] = {c(0), c(1), c(2)};
    double L[3] = {d(0), d(1), d(2)};
    double J[3] = {j(0), j(1), j(2)};

    int handle = 0;
    int err = RadObjRecCur(&handle, P, L, J);
    check_error(err);
    return handle;
}

/**
 * @brief Create arc current coil
 */
int CreateArcCurrent(py::array_t<double> center, py::array_t<double> radii, py::array_t<double> phi,
              double h, int nseg, const std::string& man_auto, const std::string& axis, double j, bool perturb) {
    auto c = center.unchecked<1>();
    auto r = radii.unchecked<1>();
    auto p = phi.unchecked<1>();
    double P[3] = {c(0), c(1), c(2)};
    double R[2] = {r(0), r(1)};
    double Phi[2] = {p(0), p(1)};
    char ma = man_auto[0];
    char a = axis[0];

    int handle = 0;
    int err = RadObjArcCurWithPerturbation(&handle, P, R, Phi, h, nseg, ma, a, j, perturb);
    check_error(err);
    return handle;
}

/**
 * @brief Create racetrack coil
 */
class BoxCurrent : public Object {
public:
    BoxCurrent(py::array_t<double> center, py::array_t<double> size,
               py::array_t<double> current_density)
        : Object(CreateBoxCurrent(std::move(center), std::move(size),
                                  std::move(current_density))) {}
};

class ArcCurrent : public Object {
public:
    ArcCurrent(py::array_t<double> center, py::array_t<double> radii,
               py::array_t<double> phi, double height, int nseg,
               const std::string& segmentation, const std::string& axis, double current_density, bool perturb)
        : Object(CreateArcCurrent(std::move(center), std::move(radii), std::move(phi),
                                  height, nseg, segmentation, axis, current_density, perturb)) {}
};

int CreateRacetrackCoil(py::array_t<double> center, py::array_t<double> radii, py::array_t<double> lengths,
               double h, int nseg, const std::string& man_auto, const std::string& axis, double j, bool perturb) {
    auto c = center.unchecked<1>();
    auto r = radii.unchecked<1>();
    auto l = lengths.unchecked<1>();
    double P[3] = {c(0), c(1), c(2)};
    double R[2] = {r(0), r(1)};
    double L[2] = {l(0), l(1)};
    char ma = man_auto[0];
    char a = axis[0];

    int handle = 0;
    int err = RadObjRaceTrkWithPerturbation(&handle, P, R, L, h, nseg, ma, a, j, perturb);
    check_error(err);
    return handle;
}

class RacetrackCoil : public Object {
public:
    RacetrackCoil(py::array_t<double> center, py::array_t<double> radii,
                  py::array_t<double> lengths, double height, int nseg,
                  const std::string& segmentation, const std::string& axis, double current_density, bool perturb)
        : Object(CreateRacetrackCoil(std::move(center), std::move(radii), std::move(lengths),
                                     height, nseg, segmentation, axis, current_density, perturb)) {}
};

/**
 * @brief Create filament current
 */
int CreateFilamentCurrent(py::list points, double current) {
    auto [flat_pts, np] = to_vertex_array(points);

    int handle = 0;
    int err = RadObjFlmCur(&handle, flat_pts.data(), np, current);
    check_error(err);
    return handle;
}

/**
 * @brief Add objects to container
 */
class FilamentCurrent : public Object {
public:
    FilamentCurrent(py::list points, double current)
        : Object(CreateFilamentCurrent(std::move(points), current)) {}
};

void AddToCompound(int cnt, py::list objects) {
    std::vector<int> handles;
    for (const auto& obj : objects) {
        handles.push_back(SourceKey(obj));
    }
    int err = RadObjAddToCnt(cnt, handles.data(), static_cast<int>(handles.size()));
    check_error(err);
}

/**
 * @brief Get container contents
 */
py::list CompoundMembers(int cnt) {
    int n = 0;
    check_error(RadObjCntSize(&n, cnt));

    std::vector<int> objs(n);
    int err = RadObjCntStuf(objs.data(), cnt);
    check_error(err);

    py::list result;
    for (int i = 0; i < n; i++) {
        result.append(objs[i]);
    }
    return result;
}

/**
 * @brief Get object magnetization
 * For a single object: returns dict with 'center' and 'magnetization' tuples.
 * For a container: returns list of (center_tuple, magnetization_tuple) tuples.
 */
py::object ObjectMagnetization(int obj) {
    NativeDoubleResult pending;
    int shape[21] = {};
    check_error(RadObjM(nullptr, shape, obj));
    const int numPoints = CenterFieldRows(shape);
    const double* M = CenterFieldData(numPoints);

    if(numPoints <= 1) {
        // Single object
        py::dict result;
        result["center"] = py::make_tuple(M[0], M[1], M[2]);
        result["magnetization"] = py::make_tuple(M[3], M[4], M[5]);
        return result;
    } else {
        // Container: return list of (center, magnetization) tuples
        py::list result;
        for(int i = 0; i < numPoints; i++) {
            py::tuple center = py::make_tuple(M[i*6], M[i*6+1], M[i*6+2]);
            py::tuple magn = py::make_tuple(M[i*6+3], M[i*6+4], M[i*6+5]);
            result.append(py::make_tuple(center, magn));
        }
        return result;
    }
}

/**
 * @brief Set object magnetization
 */
void SetObjectMagnetization(int obj, py::array_t<double> magnetization) {
    auto m = magnetization.unchecked<1>();
    double M[3] = {m(0), m(1), m(2)};
    int err = RadObjSetM(obj, M);
    check_error(err);
}


} // namespace radia_objects_ext


// ============================================================================
// Transformation Functions
// ============================================================================

namespace radia_transform {

int CreateTranslation(py::array_t<double> vector) {
    auto v = vector.unchecked<1>();
    double V[3] = {v(0), v(1), v(2)};

    int handle = 0;
    int err = RadTrfTrsl(&handle, V);
    check_error(err);
    return handle;
}

int CreateRotation(py::array_t<double> point, py::array_t<double> vector, double phi) {
    auto p = point.unchecked<1>();
    auto v = vector.unchecked<1>();
    double P[3] = {p(0), p(1), p(2)};
    double V[3] = {v(0), v(1), v(2)};

    int handle = 0;
    int err = RadTrfRot(&handle, P, V, phi);
    check_error(err);
    return handle;
}

int CreateInversion() {
    int handle = 0;
    int err = RadTrfInv(&handle);
    check_error(err);
    return handle;
}

int ComposeTransformationLeft(int orig_trf, int trf) {
    int handle = 0;
    int err = RadTrfCmbL(&handle, orig_trf, trf);
    check_error(err);
    return handle;
}

int ComposeTransformationRight(int orig_trf, int trf) {
    int handle = 0;
    int err = RadTrfCmbR(&handle, orig_trf, trf);
    check_error(err);
    return handle;
}

int TransformObject(int obj, int trf) {
    int handle = 0;
    int err = RadTrfOrnt(&handle, obj, trf);
    check_error(err);
    return handle;
}

class Transformation : public OwnedElement {
public:
    explicit Transformation(int key) noexcept : OwnedElement(key) {}

    Transformation Multiply(const Transformation& right) const {
        py::array_t<double> zero(3);
        auto values = zero.mutable_unchecked<1>();
        for (py::ssize_t i = 0; i < 3; ++i) values(i) = 0.0;
        Transformation result = Translation(std::move(zero));
        ComposeTransformationRight(result.Key(), Key());
        ComposeTransformationRight(result.Key(), right.Key());
        return result;
    }

    static Transformation Translation(py::array_t<double> vector) {
        ValidateVector(vector, "translation");
        return Transformation(CreateTranslation(std::move(vector)));
    }

    static Transformation Rotation(py::array_t<double> point,
                                   py::array_t<double> axis, double angle) {
        ValidateVector(point, "point");
        ValidateVector(axis, "axis");
        return Transformation(CreateRotation(std::move(point), std::move(axis), angle));
    }

    static Transformation Mirror(const py::array_t<double>& point) {
        ValidateVector(point, "point");
        Transformation inversion(CreateInversion());
        py::array_t<double> shift(3);
        auto values = shift.mutable_unchecked<1>();
        auto position = point.unchecked<1>();
        for (py::ssize_t i = 0; i < 3; ++i) values(i) = 2.0 * position(i);
        Transformation displacement = Translation(std::move(shift));
        ComposeTransformationLeft(inversion.Key(), displacement.Key());
        return inversion;
    }

private:
    static void ValidateVector(const py::array_t<double>& vector, const char* name) {
        if (vector.ndim() != 1 || vector.size() != 3) {
            throw py::value_error(std::string(name) + " requires three coordinates");
        }
    }
};

} // namespace radia_transform


// ============================================================================
// Additional Material Functions
// ============================================================================

namespace radia_material_ext {

int PermanentMagnet(double Br, double Hc, py::array_t<double> easy_axis) {
    auto ea = easy_axis.unchecked<1>();
    double EA[3] = {ea(0), ea(1), ea(2)};

    int handle = 0;
    int err = RadMatPM(&handle, Br, Hc, EA);
    check_error(err);
    return handle;
}

int NonlinearMaterialFromFormula(py::list params) {
    double KsiMs1[2] = {0, 0};
    double KsiMs2[2] = {0, 0};
    double KsiMs3[2] = {0, 0};

    int n = static_cast<int>(params.size());
    if (n >= 1) {
        auto p1 = params[0].cast<py::list>();
        KsiMs1[0] = p1[0].cast<double>();
        KsiMs1[1] = p1[1].cast<double>();
    }
    if (n >= 2) {
        auto p2 = params[1].cast<py::list>();
        KsiMs2[0] = p2[0].cast<double>();
        KsiMs2[1] = p2[1].cast<double>();
    }
    if (n >= 3) {
        auto p3 = params[2].cast<py::list>();
        KsiMs3[0] = p3[0].cast<double>();
        KsiMs3[1] = p3[1].cast<double>();
    }

    int handle = 0;
    int err = RadMatSatIsoFrm(&handle, KsiMs1, KsiMs2, KsiMs3);
    check_error(err);
    return handle;
}

int AnisotropicMaterial(py::list data_par, py::list data_per) {
    std::vector<double> flat_par, flat_per;
    for (const auto& pair : data_par) {
        auto p = pair.cast<py::list>();
        flat_par.push_back(p[0].cast<double>());
        flat_par.push_back(p[1].cast<double>());
    }
    for (const auto& pair : data_per) {
        auto p = pair.cast<py::list>();
        flat_per.push_back(p[0].cast<double>());
        flat_per.push_back(p[1].cast<double>());
    }

    int handle = 0;
    int err = RadMatSatAniso(&handle, flat_par.data(), static_cast<int>(data_par.size()),
                             flat_per.data(), static_cast<int>(data_per.size()));
    check_error(err);
    return handle;
}

int LaminatedMaterialFromTable(py::list mh_data, double packing_factor, py::array_t<double> normal) {
    std::vector<double> flat_data;
    for (const auto& pair : mh_data) {
        auto p = pair.cast<py::list>();
        flat_data.push_back(p[0].cast<double>());
        flat_data.push_back(p[1].cast<double>());
    }
    int np = static_cast<int>(mh_data.size());

    auto n = normal.unchecked<1>();
    double N[3] = {n(0), n(1), n(2)};

    int handle = 0;
    int err = RadMatSatLamTab(&handle, flat_data.data(), np, packing_factor, N);
    check_error(err);
    return handle;
}

py::array_t<double> EvaluateMaterialMagnetization(int obj, const std::string& component, py::array_t<double> h_field) {
    auto h = h_field.unchecked<1>();
    double H[3] = {h(0), h(1), h(2)};

    NativeDoubleResult pending;
    int count = 0;
    std::string selector = component;
    check_error(RadMatMvsH(nullptr, &count, obj, selector.data(), H));
    py::array_t<double> result(count);
    if (count > 0)
        check_error(RadUtiDataGet(reinterpret_cast<char*>(result.mutable_data()), "mad", 0));
    return result;
}

/**
 * @brief Create energy-based vector hysteresis material with table-based shape functions
 *
 * @param K Number of partial polarizations (play operators)
 * @param chi Pinning strengths chi_k [A/m], array of K values
 * @param f_k_tables List of K tuples (r_array, f_array), shape function tables
 * @param eps Regularization parameter for smoothed norm (default 1e-8)
 * @return Material handle
 */
int EnergyHysteresisMaterial(int K, py::array_t<double> chi,
                         py::list f_k_tables, double eps) {
    auto a_chi = chi.unchecked<1>();

    if (a_chi.shape(0) != K) {
        throw std::runtime_error("chi array must have length K");
    }
    if ((int)f_k_tables.size() != K) {
        throw std::runtime_error("f_k_tables must have length K");
    }

    // Copy chi
    std::vector<double> v_chi(K);
    for (int k = 0; k < K; k++) {
        v_chi[k] = a_chi(k);
    }

    // Extract table data and flatten for C interface
    std::vector<int> table_sizes(K);
    std::vector<double> r_flat, f_flat;

    for (int k = 0; k < K; k++) {
        py::tuple tab = f_k_tables[k].cast<py::tuple>();
        if (tab.size() != 2) {
            throw std::runtime_error("Each f_k_tables entry must be a (r, f) tuple");
        }
        py::array_t<double> r_arr = tab[0].cast<py::array_t<double>>();
        py::array_t<double> f_arr = tab[1].cast<py::array_t<double>>();
        auto r = r_arr.unchecked<1>();
        auto f = f_arr.unchecked<1>();

        if (r.shape(0) != f.shape(0)) {
            throw std::runtime_error("r and f arrays must have same length");
        }

        int n = (int)r.shape(0);
        table_sizes[k] = n;
        for (int i = 0; i < n; i++) {
            r_flat.push_back(r(i));
            f_flat.push_back(f(i));
        }
    }

    int handle = 0;
    int err = RadMatEnergyHysteresis(&handle, K, v_chi.data(),
                                      r_flat.data(), f_flat.data(),
                                      table_sizes.data(), eps);
    check_error(err);
    return handle;
}

/**
 * @brief Create a direct B-input play hysteresis material.
 *
 * Unlike energy-based hysteresis, the play model evaluates B->H directly
 * in O(K) without Newton iteration. Shape functions f_k can be negative.
 * Inverse (H->B) uses Newton with analytical Jacobian.
 *
 * @param K Number of play operators
 * @param eta Play thresholds [Tesla], array of K values
 * @param f_k_tables List of K tuples (r_array, f_array), shape function tables
 * @return Material handle
 */
int CreatePlayHysteresisMaterial(int K, py::array_t<double> eta,
                       py::list f_k_tables) {
    auto a_eta = eta.unchecked<1>();

    if (a_eta.shape(0) != K) {
        throw std::runtime_error("eta array must have length K");
    }
    if ((int)f_k_tables.size() != K) {
        throw std::runtime_error("f_k_tables must have length K");
    }

    // Copy eta
    std::vector<double> v_eta(K);
    for (int k = 0; k < K; k++) {
        v_eta[k] = a_eta(k);
    }

    // Extract table data and flatten for C interface
    std::vector<int> table_sizes(K);
    std::vector<double> r_flat, f_flat;

    for (int k = 0; k < K; k++) {
        py::tuple tab = f_k_tables[k].cast<py::tuple>();
        if (tab.size() != 2) {
            throw std::runtime_error("Each f_k_tables entry must be a (r, f) tuple");
        }
        py::array_t<double> r_arr = tab[0].cast<py::array_t<double>>();
        py::array_t<double> f_arr = tab[1].cast<py::array_t<double>>();
        auto r = r_arr.unchecked<1>();
        auto f = f_arr.unchecked<1>();

        if (r.shape(0) != f.shape(0)) {
            throw std::runtime_error("r and f arrays must have same length");
        }

        int n = (int)r.shape(0);
        table_sizes[k] = n;
        for (int i = 0; i < n; i++) {
            r_flat.push_back(r(i));
            f_flat.push_back(f(i));
        }
    }

    int handle = 0;
    int err = RadMatPlayHysteresis(&handle, K, v_eta.data(),
                                    r_flat.data(), f_flat.data(),
                                    table_sizes.data());
    check_error(err);
    return handle;
}

/**
 * @brief Save the internal state of an energy hysteresis material.
 *
 * Returns the state as a flat numpy array. Use with RestoreHysteresisState()
 * to save/restore state during Picard iteration for FEM hysteresis solves.
 */
py::array_t<double> SaveHysteresisState(int mat) {
    // First query the size
    int len = 0;
    int err = RadMatHysSaveState(mat, nullptr, &len);
    if (err < 0) throw std::runtime_error("SaveHysteresisState: invalid material handle");

    // Allocate and fill
    py::array_t<double> state(len);
    auto s = state.mutable_unchecked<1>();
    err = RadMatHysSaveState(mat, s.mutable_data(0), &len);
    if (err < 0) throw std::runtime_error("SaveHysteresisState: save failed");
    return state;
}

/**
 * @brief Restore the internal state of an energy hysteresis material.
 */
void RestoreHysteresisState(int mat, py::array_t<double> state) {
    auto s = state.unchecked<1>();
    int err = RadMatHysRestoreState(mat, s.data(0), (int)s.shape(0));
    if (err < 0) throw std::runtime_error("RestoreHysteresisState: restore failed");
}

/**
 * @brief Commit the current state for the next time step.
 *
 * After Picard iteration converges, call this to commit the converged
 * state as the reference for the next quasi-static step.
 */
void CommitHysteresisState(int mat) {
    int err = RadMatHysCommitState(mat);
    if (err < 0) throw std::runtime_error("CommitHysteresisState: commit failed");
}

/**
 * Get the reversible reluctivity nu_rev for energy-based decomposition.
 * H = nu_rev * B + H_irr(B)
 */
double HysteresisReversibleReluctivity(int mat) {
    double nu_rev = 0;
    int err = RadMatHysGetNuRev(mat, &nu_rev);
    if (err < 0) throw std::runtime_error("HysteresisReversibleReluctivity: not a Play hysteresis material");
    return nu_rev;
}

/**
 * Compute irreversible field H_irr = H(B) - nu_rev * B.
 * For Hantila solver: constant matrix uses nu_rev, residual uses H_irr.
 */
py::array_t<double> HysteresisIrreversibleResponse(int mat, py::array_t<double> B) {
    auto b = B.unchecked<1>();
    if (b.shape(0) != 3) throw std::runtime_error("B must have 3 components");
    double pB[3] = {b(0), b(1), b(2)};
    double pHirr[3] = {0, 0, 0};
    int err = RadMatHysIrreversible(mat, pB, pHirr);
    if (err < 0) throw std::runtime_error("HysteresisIrreversibleResponse: not a Play hysteresis material");
    auto result = py::array_t<double>(3);
    auto r = result.mutable_unchecked<1>();
    r(0) = pHirr[0]; r(1) = pHirr[1]; r(2) = pHirr[2];
    return result;
}

/**
 * @brief Batched Forward evaluation for the HDiv hysteresis stepping:
 *        H[i] = nu_rev * B[i] + H_irr(B[i]; states[i]) for every row.
 *
 * Each row restores its COMMITTED state into the (single) material handle and
 * evaluates from it, so the call is PURE w.r.t. the states (Irreversible plays
 * committed -> scratch only; nothing commits).  The loop is a SERIAL C++ loop
 * with the GIL released: the handle's internal buffers are shared, so rows
 * must not run concurrently -- the win is removing the n x 2 Python<->C++
 * crossings of the per-row Python loop, which dominates large-n_el stepping.
 */
py::array_t<double> EvaluateHysteresisBatch(
        int mat,
        py::array_t<double, py::array::c_style | py::array::forcecast> B,
        py::array_t<double, py::array::c_style | py::array::forcecast> states) {
    auto b = B.unchecked<2>();
    auto s = states.unchecked<2>();
    if (b.shape(1) != 3) throw std::runtime_error("EvaluateHysteresisBatch: B must be (n, 3)");
    if (s.shape(0) != b.shape(0))
        throw std::runtime_error("EvaluateHysteresisBatch: states rows must match B rows");
    const py::ssize_t n = b.shape(0);
    const int slen = (int)s.shape(1);
    double nu_rev = 0;
    if (RadMatHysGetNuRev(mat, &nu_rev) < 0)
        throw std::runtime_error("EvaluateHysteresisBatch: not a Play hysteresis material");
    py::array_t<double> H({n, (py::ssize_t)3});
    auto h = H.mutable_unchecked<2>();
    {
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < n; ++i) {
            if (RadMatHysRestoreState(mat, s.data(i, 0), slen) < 0)
                throw std::runtime_error("EvaluateHysteresisBatch: state restore failed (row length mismatch?)");
            double pB[3] = {b(i, 0), b(i, 1), b(i, 2)};
            double pHirr[3] = {0, 0, 0};
            if (RadMatHysIrreversible(mat, pB, pHirr) < 0)
                throw std::runtime_error("EvaluateHysteresisBatch: irreversible evaluation failed");
            h(i, 0) = nu_rev * pB[0] + pHirr[0];
            h(i, 1) = nu_rev * pB[1] + pHirr[1];
            h(i, 2) = nu_rev * pB[2] + pHirr[2];
        }
    }
    return H;
}

/**
 * @brief Batched state commit for the HDiv hysteresis stepping: for every row,
 *        restore states[i], play to B[i] (committed -> scratch), commit
 *        (scratch -> committed), and return the new committed state row.
 */
py::array_t<double> CommitHysteresisBatch(
        int mat,
        py::array_t<double, py::array::c_style | py::array::forcecast> B,
        py::array_t<double, py::array::c_style | py::array::forcecast> states) {
    auto b = B.unchecked<2>();
    auto s = states.unchecked<2>();
    if (b.shape(1) != 3) throw std::runtime_error("CommitHysteresisBatch: B must be (n, 3)");
    if (s.shape(0) != b.shape(0))
        throw std::runtime_error("CommitHysteresisBatch: states rows must match B rows");
    const py::ssize_t n = b.shape(0);
    const int slen = (int)s.shape(1);
    int lenq = 0;
    if (RadMatHysSaveState(mat, nullptr, &lenq) < 0)
        throw std::runtime_error("CommitHysteresisBatch: invalid material handle");
    if (lenq != slen)
        throw std::runtime_error("CommitHysteresisBatch: states row length does not match the material state size");
    py::array_t<double> out({n, (py::ssize_t)slen});
    auto o = out.mutable_unchecked<2>();
    {
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < n; ++i) {
            if (RadMatHysRestoreState(mat, s.data(i, 0), slen) < 0)
                throw std::runtime_error("CommitHysteresisBatch: state restore failed");
            double pB[3] = {b(i, 0), b(i, 1), b(i, 2)};
            double pHirr[3] = {0, 0, 0};
            if (RadMatHysIrreversible(mat, pB, pHirr) < 0)
                throw std::runtime_error("CommitHysteresisBatch: play evaluation failed");
            if (RadMatHysCommitState(mat) < 0)
                throw std::runtime_error("CommitHysteresisBatch: commit failed");
            int len = slen;
            if (RadMatHysSaveState(mat, o.mutable_data(i, 0), &len) < 0)
                throw std::runtime_error("CommitHysteresisBatch: state save failed");
        }
    }
    return out;
}

class PlayHysteresisMaterial : public Material {
public:
    PlayHysteresisMaterial(int K, py::array_t<double> eta, const py::list& tables)
        : Material(CreatePlayHysteresisMaterial(K, std::move(eta), tables)),
          nu_rev_(HysteresisReversibleReluctivity(Key())), virgin_(SaveHysteresisState(Key())) {
        r_max_ = std::numeric_limits<double>::infinity();
        for (const auto& item : tables) {
            auto coordinates = item.cast<py::tuple>()[0].cast<py::array_t<double>>();
            auto range = coordinates.unchecked<1>();
            double extent = range(0);
            for (py::ssize_t i = 1; i < range.shape(0); ++i) extent = std::max(extent, range(i));
            r_max_ = std::min(r_max_, extent);
        }
    }

    double NuBound() const noexcept { return nu_rev_; }
    double BMax() const noexcept { return r_max_; }
    py::array_t<double> Virgin() const {
        auto input = virgin_.unchecked<1>();
        py::array_t<double> output(input.shape(0));
        std::copy_n(input.data(0), input.shape(0), output.mutable_data());
        return output;
    }

private:
    double nu_rev_;
    py::array_t<double> virgin_;
    double r_max_;
};

} // namespace radia_material_ext


// ============================================================================
// Additional Solver Functions
// ============================================================================

namespace radia_solver_ext {

py::tuple SolveWithNonlinearIteration(int obj, double prec, int max_iter, int method, int nonl_method, const std::string& image = "") {
    double D[4] = {0};
    int n = 4;

    // Note: GIL release disabled because OpenMP threads in the solver
    // don't have proper Python thread state, causing crashes.
    const char* img = image.empty() ? nullptr : image.c_str();
    int err = RadSolveNonl(D, &n, obj, prec, max_iter, method, nonl_method, img);
    check_error(err);

    return py::make_tuple(D[0], D[1], D[2], D[3]);
}

void SetRelaxParam(double relax) {
    int n = 0;
    int err = RadSetRelaxParam(&n, relax);
    check_error(err);
}

double GetRelaxParam() {
    double relax = 0;
    int err = RadGetRelaxParam(&relax);
    check_error(err);
    return relax;
}

void SetKeepMagnetization(bool keep) {
    int n = 0;
    int err = RadSetKeepMagnetization(&n, keep ? 1 : 0);
    check_error(err);
}

bool GetKeepMagnetization() {
    int keep = 0;
    int err = RadGetKeepMagnetization(&keep);
    check_error(err);
    return keep != 0;
}

void SetNewtonMethod(bool use_newton) {
    int n = 0;
    int err = RadSetNewtonMethod(&n, use_newton ? 1 : 0);
    check_error(err);
}

bool GetNewtonMethod() {
    int use_newton = 0;
    int err = RadGetNewtonMethod(&use_newton);
    check_error(err);
    return use_newton != 0;
}

void SetNewtonDamping(bool enabled = true, int max_iter = 5, double min_omega = 0.01) {
    int n = 0;
    int err = RadSetNewtonDamping(&n, enabled ? 1 : 0, max_iter, min_omega);
    check_error(err);
}

py::dict GetNewtonDampingStats() {
    int enabled = 0;
    int max_iter = 0;
    double min_omega = 0.0;
    int err = RadGetNewtonDampingStats(&enabled, &max_iter, &min_omega);
    check_error(err);

    py::dict stats;
    stats["enabled"] = (enabled != 0);
    stats["max_iter"] = max_iter;
    stats["min_omega"] = min_omega;
    return stats;
}

void SetBInputNewton(bool enabled) {
    int n = 0;
    int err = RadSetBInputNewton(&n, enabled ? 1 : 0);
    check_error(err);
}

bool GetBInputNewton() {
    int enabled = 0;
    int err = RadGetBInputNewton(&enabled);
    check_error(err);
    return enabled != 0;
}

void SetBInputHantila(bool enabled) {
    int n = 0;
    int err = RadSetBInputHantila(&n, enabled ? 1 : 0);
    check_error(err);
}

bool GetBInputHantila() {
    int enabled = 0;
    int err = RadGetBInputHantila(&enabled);
    check_error(err);
    return enabled != 0;
}

void SetHantilaAlpha(double alpha) {
    int n = 0;
    int err = RadSetHantilaAlpha(&n, alpha);
    check_error(err);
}

double GetHantilaAlpha() {
    double alpha = 0.0;
    int err = RadGetHantilaAlpha(&alpha);
    check_error(err);
    return alpha;
}

void SetHantilaRelax(double relax) {
    int n = 0;
    int err = RadSetHantilaRelax(&n, relax);
    check_error(err);
}

double GetHantilaRelax() {
    double relax = 0.0;
    int err = RadGetHantilaRelax(&relax);
    check_error(err);
    return relax;
}

// SetIMASymmetry, BuildIMAMatrix REMOVED (2026-01-31)
// Use CreateInteractionMatrix(obj, image="+x-z") or Solve(obj, ..., image="+x-z") instead

// ---- Unified SolverConfig / GetSolverConfig ----

void SolverConfig(py::kwargs kwargs) {
    static const std::unordered_set<std::string> allowed = {
        "relax_param", "newton_method",
        "newton_damping", "newton_damping_max_iter", "newton_damping_min_omega",
        "b_input_newton", "b_input_hantila", "hantila_alpha", "hantila_relax",
        "keep_magnetization",
    };
    for (auto item : kwargs) {
        std::string key = py::cast<std::string>(item.first);
        if (allowed.find(key) == allowed.end()) {
            throw std::invalid_argument("unknown SolverConfig option: " + key);
        }
    }

    if (kwargs.contains("relax_param")) {
        SetRelaxParam(kwargs["relax_param"].cast<double>());
    }

    if (kwargs.contains("newton_method")) {
        SetNewtonMethod(kwargs["newton_method"].cast<bool>());
    }

    if (kwargs.contains("newton_damping") || kwargs.contains("newton_damping_max_iter") || kwargs.contains("newton_damping_min_omega")) {
        bool enabled = kwargs.contains("newton_damping") ? kwargs["newton_damping"].cast<bool>() : true;
        int max_iter = kwargs.contains("newton_damping_max_iter") ? kwargs["newton_damping_max_iter"].cast<int>() : 5;
        double min_omega = kwargs.contains("newton_damping_min_omega") ? kwargs["newton_damping_min_omega"].cast<double>() : 0.01;
        SetNewtonDamping(enabled, max_iter, min_omega);
    }

    if (kwargs.contains("b_input_newton")) {
        SetBInputNewton(kwargs["b_input_newton"].cast<bool>());
    }

    if (kwargs.contains("b_input_hantila")) {
        SetBInputHantila(kwargs["b_input_hantila"].cast<bool>());
    }

    if (kwargs.contains("hantila_alpha")) {
        SetHantilaAlpha(kwargs["hantila_alpha"].cast<double>());
    }

    if (kwargs.contains("hantila_relax")) {
        SetHantilaRelax(kwargs["hantila_relax"].cast<double>());
    }

    if (kwargs.contains("keep_magnetization")) {
        SetKeepMagnetization(kwargs["keep_magnetization"].cast<bool>());
    }
}

py::dict GetSolverConfig() {
    py::dict config;

    // Relaxation parameter
    { double relax = 0.0;
      RadGetRelaxParam(&relax);
      config["relax_param"] = relax; }

    // Keep magnetization
    config["keep_magnetization"] = GetKeepMagnetization();

    // Newton method
    { int use_newton = 0;
      RadGetNewtonMethod(&use_newton);
      config["newton_method"] = (use_newton != 0); }

    // Newton damping
    { int enabled = 0; int max_iter = 5; double min_omega = 0.01;
      RadGetNewtonDampingStats(&enabled, &max_iter, &min_omega);
      config["newton_damping"] = (enabled != 0);
      config["newton_damping_max_iter"] = max_iter;
      config["newton_damping_min_omega"] = min_omega; }

    // B-input Newton for hysteresis
    { int b_input = 0;
      RadGetBInputNewton(&b_input);
      config["b_input_newton"] = (b_input != 0); }

    // B-input Hantila for hysteresis
    { int b_hantila = 0;
      RadGetBInputHantila(&b_hantila);
      config["b_input_hantila"] = (b_hantila != 0); }

    { double alpha = 0.0;
      RadGetHantilaAlpha(&alpha);
      config["hantila_alpha"] = alpha; }

    { double relax = 0.0;
      RadGetHantilaRelax(&relax);
      config["hantila_relax"] = relax; }

    return config;
}

} // namespace radia_solver_ext


// ============================================================================
// Additional Field Functions
// ============================================================================

namespace radia_field_ext {

// FldEnr (energy-based) REMOVED (Phase C, 2026-04-16)

class ForceSurface : public OwnedElement {
public:
    ForceSurface(const py::array_t<double>& center, const py::array_t<double>& size)
        : OwnedElement(Create(center, size)) {}

private:
    static int Create(const py::array_t<double>& center, const py::array_t<double>& size) {
        auto c = center.unchecked<1>();
        auto d = size.unchecked<1>();
        if (c.shape(0) != 3 || d.shape(0) != 2) {
            throw py::value_error("ForceSurface requires three center coordinates and two dimensions");
        }
        double p[3] = {c(0), c(1), c(2)};
        double width[2] = {d(0), d(1)};
        int key = 0;
        check_error(RadFldFrcShpRtg(&key, p, width));
        return key;
    }
};

py::array_t<double> Force(py::handle obj, const ForceSurface& surface) {
    double f[6] = {0};
    int nf = 6;

    int err = RadFldFrc(f, &nf, SourceKey(obj), surface.Key());
    check_error(err);

    py::array_t<double> result(nf);
    auto r = result.mutable_unchecked<1>();
    for (int i = 0; i < nf; i++) {
        r(i) = f[i];
    }
    return result;
}

void SetFieldPrecision(double prcB, double prcA, double prcBInt, double prcFrc, double prcTrjCrd, double prcTrjAng) {
    int n = 0;
    int err = RadFldCmpCrt(&n, prcB, prcA, prcBInt, prcFrc, prcTrjCrd, prcTrjAng);
    check_error(err);
}

void SetLengthRandomization(bool on) {
    int n = 0;
    char opt[4] = {};
    std::strcpy(opt, on ? "on" : "off");
    int err = RadFldLenRndSw(&n, opt);
    check_error(err);
}

} // namespace radia_field_ext


// Replaced by Python-based PEEC topology solver (peec_topology.py)


// FieldCoefficient is implemented in rad_ngsolve_radia_field.h and shared with MEX.


// ============================================================================
// Shared 2D planar exterior field + Maxwell torque -- rad_planar_charges
// (method-agnostic: planar solvers feed a charge cloud)
// ============================================================================
namespace radia_planar_charges {

using PlanarArray = py::array_t<double, py::array::c_style | py::array::forcecast>;

py::array_t<double> PlanarCurrentQuadrature(
    PlanarArray targets, PlanarArray points, PlanarArray weights, PlanarArray shapes,
    PlanarArray vertices, PlanarArray inverse,
    py::array_t<int, py::array::c_style | py::array::forcecast> degrees,
    PlanarArray transform, PlanarArray duffy, double diameter, double jacobian)
{
    if (targets.ndim() != 2 || targets.shape(1) != 2 || points.ndim() != 2 ||
        points.shape(1) != 2 || weights.size() != points.shape(0) ||
        shapes.ndim() != 2 || shapes.shape(0) != points.shape(0) ||
        vertices.size() != 6 || inverse.size() != 4 ||
        degrees.size() != 2 * shapes.shape(1) ||
        transform.size() != shapes.shape(1) * shapes.shape(1) ||
        duffy.ndim() != 2 || duffy.shape(1) != 3 || !(diameter > 0. && jacobian > 0.))
        throw py::value_error("Invalid planar current quadrature arrays");
    py::array_t<double> out({targets.shape(0), py::ssize_t(3), shapes.shape(1)});
    double* result = out.mutable_data();
    std::fill_n(result, out.size(), 0.);
    {
        py::gil_scoped_release release;
        radia_planar_current::Integrate(
            targets.data(), targets.shape(0), points.data(), weights.data(), shapes.data(),
            points.shape(0), vertices.data(), inverse.data(), degrees.data(), transform.data(),
            shapes.shape(1), duffy.data(), duffy.shape(0), diameter, jacobian, result);
    }
    return out;
}

py::tuple PlanarInverseMaterial(PlanarArray values, PlanarArray knots, PlanarArray magnetization_knots,
                                PlanarArray polynomial, PlanarArray integral, double cap)
{
    const auto count = values.shape(0);
    const auto intervals = knots.shape(0) - 1;
    if (values.ndim() != 2 || values.shape(1) != 2 || knots.ndim() != 1 ||
        intervals < 1 || (magnetization_knots.size() != 0 && magnetization_knots.size() != knots.size()) ||
        polynomial.size() != 4 * intervals ||
        integral.size() != 5 * intervals || !(cap > 0.))
        throw py::value_error("Invalid planar inverse material arrays");
    py::array_t<double> force({count, py::ssize_t(2)});
    py::array_t<double> tangent({count, py::ssize_t(2), py::ssize_t(2)});
    py::array_t<double> density(count);
    {
        const double* field = values.data();
        double* gradient = force.mutable_data();
        double* tensor = tangent.mutable_data();
        double* energy = density.mutable_data();
        const double* magnetic = magnetization_knots.size() ? magnetization_knots.data() : nullptr;
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < count; ++i)
            radia_planar_energy::InverseMaterial(
                knots.data(), magnetic, static_cast<int>(intervals), polynomial.data(), integral.data(),
                cap, field[2*i], field[2*i+1], gradient + 2*i, tensor + 4*i, energy[i]);
    }
    return py::make_tuple(force, tangent, density);
}

py::tuple HDivCone(PlanarArray values, PlanarArray caps, PlanarArray slack, double barrier)
{
    if (values.ndim() != 2 || values.shape(1) != 3 ||
        caps.ndim() != 1 || slack.ndim() != 1 ||
        caps.size() != values.shape(0) || slack.size() != values.shape(0))
        throw py::value_error("Invalid HDiv cone site arrays");

    const auto count = values.shape(0);
    py::array_t<double> factors(count), logSlack(count);
    py::array_t<double> tensors({count, py::ssize_t(3), py::ssize_t(3)});
    const double* points = values.data();
    const double* capacity = caps.data();
    const double* carried = slack.data();
    double* factor = factors.mutable_data();
    double* tensor = tensors.mutable_data();
    double* logValue = logSlack.mutable_data();
    {
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < count; ++i) {
            factor[i] = radia_planar_energy::HDivConePoint(
                points + 3*i, capacity[i], carried[i], barrier, tensor + 9*i, logValue[i]);
        }
    }
    return py::make_tuple(factors, tensors, logSlack);
}

py::object PlanarCone(PlanarArray values, PlanarArray caps, double barrier)
{
    const auto count = values.shape(0);
    if (values.ndim() != 2 || values.shape(1) != 2 || caps.ndim() != 1 || caps.size() != count)
        throw py::value_error("Invalid planar cone site arrays");
    py::array_t<double> force({count, py::ssize_t(2)});
    py::array_t<double> tangent({count, py::ssize_t(2), py::ssize_t(2)});
    py::array_t<double> density(count);
    bool feasible = true;
    {
        const double* field = values.data();
        const double* cap = caps.data();
        double* gradient = force.mutable_data();
        double* tensor = tangent.mutable_data();
        double* energy = density.mutable_data();
        py::gil_scoped_release release;
        for (py::ssize_t i = 0; i < count; ++i) {
            const double x = field[2*i], y = field[2*i+1];
            const double slack = radia_planar_energy::ConeSlack(x, y, cap[i]);
            if (!(slack > 0.)) {
                feasible = false;
                break;
            }
            radia_planar_energy::Cone(x, y, cap[i], slack, barrier,
                                     gradient + 2*i, tensor + 4*i, energy[i]);
        }
    }
    if (!feasible) return py::none();
    return py::make_tuple(force, tangent, density);
}
// H at observation points from a 2D point-charge cloud.  Xq (nq,2), Q (nq,), P (nP,2) -> H (nP,2)
py::array_t<double> PlanarChargeField(
        py::array_t<double, py::array::c_style | py::array::forcecast> Xq,
        py::array_t<double, py::array::c_style | py::array::forcecast> Q,
        py::array_t<double, py::array::c_style | py::array::forcecast> P) {
    auto xb = Xq.request(); auto qb = Q.request(); auto pb = P.request();
    if (xb.ndim != 2 || xb.shape[1] != 2) throw std::runtime_error("PlanarChargeField: Xq must be (nq,2)");
    if (qb.ndim != 1 || qb.shape[0] != xb.shape[0]) throw std::runtime_error("PlanarChargeField: Q must be (nq,)");
    if (pb.ndim != 2 || pb.shape[1] != 2) throw std::runtime_error("PlanarChargeField: P must be (nP,2)");
    int nq = static_cast<int>(xb.shape[0]);
    int nP = static_cast<int>(pb.shape[0]);
    py::array_t<double> H({nP, 2});
    double* hp = static_cast<double*>(H.request().ptr);
    { py::gil_scoped_release rel;
      rad_planar_charges::Field(nq, static_cast<double*>(xb.ptr), static_cast<double*>(qb.ptr),
                                nP, static_cast<double*>(pb.ptr), hp); }
    return H;
}

// Out-of-plane vector potential A_z from a 2D point-charge cloud.  Xq (nq,2), Q (nq,), P (nP,2) -> Az (nP,)
py::array_t<double> PlanarChargeAz(
        py::array_t<double, py::array::c_style | py::array::forcecast> Xq,
        py::array_t<double, py::array::c_style | py::array::forcecast> Q,
        py::array_t<double, py::array::c_style | py::array::forcecast> P) {
    auto xb = Xq.request(); auto qb = Q.request(); auto pb = P.request();
    if (xb.ndim != 2 || xb.shape[1] != 2) throw std::runtime_error("PlanarChargeAz: Xq must be (nq,2)");
    if (qb.ndim != 1 || qb.shape[0] != xb.shape[0]) throw std::runtime_error("PlanarChargeAz: Q must be (nq,)");
    if (pb.ndim != 2 || pb.shape[1] != 2) throw std::runtime_error("PlanarChargeAz: P must be (nP,2)");
    int nq = static_cast<int>(xb.shape[0]);
    int nP = static_cast<int>(pb.shape[0]);
    py::array_t<double> Az(nP);
    double* ap = static_cast<double*>(Az.request().ptr);
    { py::gil_scoped_release rel;
      rad_planar_charges::FieldAz(nq, static_cast<double*>(xb.ptr), static_cast<double*>(qb.ptr),
                                  nP, static_cast<double*>(pb.ptr), ap); }
    return Az;
}

// Maxwell-stress torque per unit length on a circle in air (body cloud + uniform applied Hext).
double PlanarMaxwellTorqueCircle(
        py::array_t<double, py::array::c_style | py::array::forcecast> Xq,
        py::array_t<double, py::array::c_style | py::array::forcecast> Q,
        double Rc, double cx, double cy, int n, double hextx, double hexty) {
    auto xb = Xq.request(); auto qb = Q.request();
    if (xb.ndim != 2 || xb.shape[1] != 2) throw std::runtime_error("PlanarMaxwellTorqueCircle: Xq must be (nq,2)");
    if (qb.ndim != 1 || qb.shape[0] != xb.shape[0]) throw std::runtime_error("PlanarMaxwellTorqueCircle: Q must be (nq,)");
    int nq = static_cast<int>(xb.shape[0]);
    double T;
    { py::gil_scoped_release rel;
      T = rad_planar_charges::MaxwellTorqueCircle(nq, static_cast<double*>(xb.ptr),
                                                  static_cast<double*>(qb.ptr), Rc, cx, cy, n, hextx, hexty); }
    return T;
}

// Maxwell-stress FORCE per unit length on a circle in air (body cloud + uniform applied Hext) -> (Fx,Fy).
py::array_t<double> PlanarMaxwellForceCircle(
        py::array_t<double, py::array::c_style | py::array::forcecast> Xq,
        py::array_t<double, py::array::c_style | py::array::forcecast> Q,
        double Rc, double cx, double cy, int n, double hextx, double hexty) {
    auto xb = Xq.request(); auto qb = Q.request();
    if (xb.ndim != 2 || xb.shape[1] != 2) throw std::runtime_error("PlanarMaxwellForceCircle: Xq must be (nq,2)");
    if (qb.ndim != 1 || qb.shape[0] != xb.shape[0]) throw std::runtime_error("PlanarMaxwellForceCircle: Q must be (nq,)");
    int nq = static_cast<int>(xb.shape[0]);
    py::array_t<double> F(2);
    double* fp = static_cast<double*>(F.request().ptr);
    { py::gil_scoped_release rel;
      rad_planar_charges::MaxwellForceCircle(nq, static_cast<double*>(xb.ptr), static_cast<double*>(qb.ptr),
                                             Rc, cx, cy, n, hextx, hexty, fp); }
    return F;
}
} // namespace radia_planar_charges

// ============================================================================
// Module Definition
// ============================================================================

std::size_t RadiaRegistrySizeForTests();
void RadiaRecoverApplicationForTests();
bool RadiaRegistryReadExcludesWriterForTests(int key);

void BindHDivReducedMaterial(py::module_& module);

PYBIND11_MODULE(_radia_pybind, m) {
    m.def("_static_trace_near_blocks", &radia_near_trace::Blocks);
    BindHDivReducedMaterial(m);
    m.def("_cubit_mesh_identity", [](const std::shared_ptr<netgen::Mesh>& mesh) {
        const auto address = reinterpret_cast<std::size_t>(mesh.get());
        auto alive = [owner = std::weak_ptr<netgen::Mesh>(mesh)] { return !owner.expired(); };
        return pybind11::make_tuple(address, pybind11::cpp_function(alive));
    });

    m.def("_test_registry_size", &RadiaRegistrySizeForTests);
    m.def("_test_registry_key", &SourceKey, py::arg("obj"));
    m.def("_test_recover_application", &RadiaRecoverApplicationForTests);
    m.def("_test_registry_read_excludes_writer", [](py::handle source) {
        return RadiaRegistryReadExcludesWriterForTests(SourceKey(source));
    });

    m.def("_blas_provider_identity", []() {
        pybind11::dict result;
        result["provider"] = RADIA_BLAS_NAME;
        result["integer_abi"] = "lp64";
        result["thread_policy"] = RADIA_BLAS_THREAD_POLICY;
        return result;
    });
    m.def("_periodic_h1_single_interface", [](std::shared_ptr<ngcomp::FESpace> base) {
        auto result = std::make_shared<radia::FaceConsistentPeriodicH1>(base);
        result->Update();
        result->FinalizeUpdate();
        return std::static_pointer_cast<ngcomp::PeriodicFESpace>(result);
    }, "Build H1 periodic face DOFs from complete corner correspondence.");
    m.doc() = R"pbdoc(
        Radia - 3D Magnetostatics Library (pybind11 bindings)

        This module provides Python bindings for Radia using pybind11.
        It follows NGSolve design patterns for clean, efficient bindings.

        Example:
            import radia

            # Create rectangular magnet (all coordinates in meters)
            magnet = radia.MagnetBox([0,0,0], [0.04, 0.04, 0.02], [0, 0, 954930])

            # Compute field
            B = radia.Field(magnet, 'b', [0.05, 0, 0])
    )pbdoc";

    // Register NGSolve's pybind base types before exporting native BaseMatrix
    // and CoefficientFunction subclasses from this extension.
    py::module_::import("ngsolve.la");
    py::module_::import("ngsolve.comp");

    ExportBeamDynamics(m);
    ExportBeamTransfer(m);

    // Version info
    m.attr("__version__") = "1.4.0";

    m.def("_EVRSTMethodAlgebra", [](
            F64Array curl_map_a,
            F64Array div_map_a,
            F64Array grad_map_a,
            F64Array evrs_map_a,
            F64Array resistance_current_a,
            F64Array inductance_current_a,
            F64Array port_current_a) {
        auto C = to_matrix_2d(curl_map_a, "curl_map");
        auto D = to_matrix_2d(div_map_a, "div_map");
        auto G = to_matrix_2d(grad_map_a, "grad_map");
        auto Q = to_matrix_2d(evrs_map_a, "evrs_map");
        auto MR = to_matrix_2d(resistance_current_a, "resistance_current");
        auto ML = to_matrix_2d(inductance_current_a, "inductance_current");
        auto P = to_matrix_2d(port_current_a, "port_current");

        radia::evrs::TMethodAlgebraResult r;
        {
            py::gil_scoped_release release;
            r = radia::evrs::BuildTMethodAlgebra(
                C.values, C.rows, C.cols,
                D.values, D.rows, D.cols,
                G.values, G.rows, G.cols,
                Q.values, Q.rows, Q.cols,
                MR.values, MR.rows, MR.cols,
                ML.values, ML.rows, ML.cols,
                P.values, P.rows, P.cols);
        }

        py::dict diagnostics;
        diagnostics["n_current"] = r.n_current;
        diagnostics["n_t"] = r.n_t;
        diagnostics["n_phi"] = r.n_phi;
        diagnostics["n_evrs"] = r.n_evrs;
        diagnostics["n_ports"] = r.n_ports;
        diagnostics["n_rho"] = r.n_rho;
        diagnostics["div_curl_norm"] = r.div_curl_norm;
        diagnostics["div_evrs_norm"] = r.div_evrs_norm;
        diagnostics["resistance_gauge_norm"] = r.resistance_gauge_norm;
        diagnostics["inductance_gauge_norm"] = r.inductance_gauge_norm;
        diagnostics["port_gauge_norm"] = r.port_gauge_norm;
        diagnostics["resistance_symmetry_norm"] = r.resistance_symmetry_norm;
        diagnostics["inductance_symmetry_norm"] = r.inductance_symmetry_norm;
        diagnostics["evrs_resistance_symmetry_norm"] = r.evrs_resistance_symmetry_norm;
        diagnostics["evrs_inductance_symmetry_norm"] = r.evrs_inductance_symmetry_norm;
        diagnostics["evrs_resistance_galerkin_residual"] = r.evrs_resistance_galerkin_residual;
        diagnostics["evrs_inductance_galerkin_residual"] = r.evrs_inductance_galerkin_residual;

        py::dict out;
        out["current_evrs"] = to_numpy_2d(r.current_evrs, r.n_current, r.n_evrs);
        out["resistance_t"] = to_numpy_2d(r.resistance_t, r.n_t, r.n_t);
        out["inductance_t"] = to_numpy_2d(r.inductance_t, r.n_t, r.n_t);
        out["resistance_evrs"] = to_numpy_2d(r.resistance_evrs, r.n_evrs, r.n_evrs);
        out["inductance_evrs"] = to_numpy_2d(r.inductance_evrs, r.n_evrs, r.n_evrs);
        out["port_t"] = to_numpy_2d(r.port_t, r.n_t, r.n_ports);
        out["port_evrs"] = to_numpy_2d(r.port_evrs, r.n_evrs, r.n_ports);
        out["diagnostics"] = diagnostics;
        return out;
    }, py::arg("curl_map"), py::arg("div_map"), py::arg("grad_map"),
       py::arg("evrs_map"), py::arg("resistance_current"),
       py::arg("inductance_current"), py::arg("port_current"),
       R"pbdoc(
        EVRS/T-method algebra kernel.

        Given the discrete maps phi --G--> T --C--> J --D--> rho, an EVRS map Q,
        current-space symmetric matrices M_R/M_L, and current-space port matrix P,
        returns C Q, C^T M C matrices, EVRS-projected matrices, port reductions,
        and residual diagnostics for the de Rham/gauge identities.
       )pbdoc");

    m.def("_HybridVIMSchurComplement", [](
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> keep_keep_a,
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> keep_eliminate_a,
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> eliminate_keep_a,
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> eliminate_eliminate_a) {
        auto kk = to_complex_matrix_2d(keep_keep_a, "keep_keep");
        auto ke = to_complex_matrix_2d(keep_eliminate_a, "keep_eliminate");
        auto ek = to_complex_matrix_2d(eliminate_keep_a, "eliminate_keep");
        auto ee = to_complex_matrix_2d(eliminate_eliminate_a, "eliminate_eliminate");
        std::vector<std::complex<double>> schur;
        {
            py::gil_scoped_release release;
            schur = radia::hybrid_vim::DenseSchurComplement(
                kk.values, kk.rows, kk.cols,
                ke.values, ke.rows, ke.cols,
                ek.values, ek.rows, ek.cols,
                ee.values, ee.rows, ee.cols);
        }
        return to_numpy_complex_2d(schur, kk.rows, kk.cols);
    }, py::arg("keep_keep"), py::arg("keep_eliminate"),
       py::arg("eliminate_keep"), py::arg("eliminate_eliminate"),
       R"pbdoc(
        Dense complex Schur complement for hybrid VIM / mixed Galerkin blocks.

       Returns K_kk - K_ke K_ee^{-1} K_ek for row-major dense matrices.
       )pbdoc");

    m.def("_HybridVIMSolve", [](
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> matrix_a,
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> rhs_a) {
        auto matrix = to_complex_matrix_2d(matrix_a, "matrix");
        auto rhs = to_complex_matrix_2d(rhs_a, "rhs");
        std::vector<std::complex<double>> solution;
        {
            py::gil_scoped_release release;
            solution = radia::hybrid_vim::DenseSolve(
                matrix.values, matrix.rows, matrix.cols,
                rhs.values, rhs.rows, rhs.cols);
        }
        return to_numpy_complex_2d(solution, matrix.rows, rhs.cols);
    }, py::arg("matrix"), py::arg("rhs"),
       R"pbdoc(
        Dense row-major complex solve for reduced hybrid VIM systems.

        The right-hand side is a two-dimensional matrix, so all excitation
        ports are factored and solved in one native call.
       )pbdoc");

    m.def("_SkinImpedance", [](std::complex<double> s, double sigma, double mu) {
        return radia::hybrid_vim::SkinImpedance(s, sigma, mu);
    }, py::arg("s"), py::arg("sigma"), py::arg("mu"),
       R"pbdoc(Half-space SIBC impedance sqrt(mu*s/sigma).)pbdoc");

    m.def("_SIBCAdmittanceTail", [](std::complex<double> s, double surface_measure, double sigma, double mu) {
        return radia::hybrid_vim::SIBCAdmittanceTail(s, surface_measure, sigma, mu);
    }, py::arg("s"), py::arg("surface_measure"), py::arg("sigma"), py::arg("mu"),
       R"pbdoc(Leading SIBC admittance tail S*sqrt(sigma/(mu*s)).)pbdoc");

    m.def("_SIBCSchurTerminationImpedance", [](std::complex<double> s, double k_sibc, double d) {
        return radia::hybrid_vim::SIBCSchurTerminationImpedance(s, k_sibc, d);
    }, py::arg("s"), py::arg("k_sibc"), py::arg("d") = 0.0,
       R"pbdoc(Schur/Warburg scalar impedance (s+d)/(K_SIBC*sqrt(s)).)pbdoc");

    m.def("_SIBCSchurTerminationAdmittance", [](std::complex<double> s, double k_sibc, double d) {
        return radia::hybrid_vim::SIBCSchurTerminationAdmittance(s, k_sibc, d);
    }, py::arg("s"), py::arg("k_sibc"), py::arg("d") = 0.0,
       R"pbdoc(Inverse of _SIBCSchurTerminationImpedance.)pbdoc");

    m.def("_envelope_stop_batch", [](
        py::array_t<double, py::array::c_style> b,
        py::array_t<double, py::array::c_style> states,
        py::array_t<double, py::array::c_style> radii,
        py::array_t<double, py::array::c_style> weights,
        py::array_t<double, py::array::c_style> beta, double bs,
        std::array<py::array_t<double, py::array::c_style>, 6> tables,
        py::array_t<double, py::array::c_style> grid,
        py::array_t<double, py::array::c_style> primitive,
        int operation, double r_tol, double q_tol) {
        if (b.ndim() != 2 || b.shape(1) <= 0 || radii.ndim() != 1
            || beta.ndim() != 1 || grid.ndim() != 1 || grid.size() < 2
            || operation < 0 || operation > 3)
            throw py::value_error("invalid EnvelopeStop batch arguments");
        const int dim = int(b.shape(1)), branches = int(radii.size());
        const py::ssize_t rows = b.shape(0), state_size = (branches + 1) * dim;
        if (states.ndim() != 2 || states.shape(0) != rows || states.shape(1) != state_size
            || primitive.size() != grid.size() * beta.size())
            throw py::value_error("invalid EnvelopeStop state or primitive shape");
        const auto polynomial = [&](int index) {
            const auto& knots = tables[index];
            const auto& coeff = tables[index + 1];
            if (knots.ndim() != 1 || coeff.ndim() != 3 || coeff.shape(0) <= 0
                || coeff.shape(1) <= 0 || coeff.shape(2) <= 0
                || knots.size() != coeff.shape(0) + 1)
                throw py::value_error("invalid EnvelopeStop polynomial table");
            return rad_hdiv::EnvelopePolynomial{knots.data(), coeff.data(),
                int(coeff.shape(0)), int(coeff.shape(1)), int(coeff.shape(2))};
        };
        const auto envelope = polynomial(0), spline = polynomial(2), integral = polynomial(4);
        if (spline.width != beta.size() || integral.width != beta.size()
            || weights.size() != radii.size() * beta.size() * envelope.width)
            throw py::value_error("invalid EnvelopeStop coefficient shape");
        std::vector<py::ssize_t> shape{rows};
        if (operation == 0 || operation == 2) shape.push_back(dim);
        if (operation == 2) shape.push_back(dim);
        if (operation == 3) shape.push_back(state_size);
        py::array_t<double> output(shape);
        const auto stride = operation == 0 ? dim : operation == 2 ? dim * dim
                                                    : operation == 3 ? state_size : 1;
        auto* result = output.mutable_data();
        const auto* inputs = b.data();
        const auto* history = states.data();
        {
            py::gil_scoped_release release;
            for (py::ssize_t row = 0; row < rows; ++row) {
                const auto* flux = inputs + row * dim;
                const auto* committed = history + row * state_size;
                if (!std::all_of(flux, flux + dim, [](double x) { return std::isfinite(x); })
                    || !std::all_of(committed, committed + state_size,
                                    [](double x) { return std::isfinite(x); }))
                    throw std::invalid_argument("EnvelopeStopVector3D: B and states must be finite");
                double* out = result + row * stride;
                rad_hdiv::EvaluateEnvelopeStop(dim, branches, radii.data(), weights.data(),
                    beta.data(), bs, envelope, spline, integral, int(grid.size()),
                    grid.data(), primitive.data(), flux, committed, r_tol, q_tol,
                    operation == 0 ? out : nullptr, operation == 1 ? out : nullptr,
                    operation == 2 ? out : nullptr, operation == 3 ? out : nullptr);
            }
        }
        return output;
    });

    using EnergyStopMaterial = rad_hdiv::EnergyStopMaterial;
    py::class_<EnergyStopMaterial, std::shared_ptr<EnergyStopMaterial>>(
        m, "_EnergyStopMaterial")
        .def(py::init([](F64Array eta_a, F64Array table_r_a,
                         F64Array table_g_a, I32Array table_offsets_a,
                         F64Array gamma_a, double alpha, double b_max) {
            auto eta = to_1d_vector<double>(eta_a, "eta");
            auto table_r = to_1d_vector<double>(table_r_a, "table_r");
            auto table_g = to_1d_vector<double>(table_g_a, "table_g");
            auto table_offsets = to_1d_vector<int>(table_offsets_a, "table_offsets");
            auto gamma = to_1d_vector<double>(gamma_a, "gamma");
            std::shared_ptr<EnergyStopMaterial> material;
            {
                py::gil_scoped_release release;
                material = std::make_shared<EnergyStopMaterial>(
                    std::move(eta), std::move(table_r), std::move(table_g),
                    std::move(table_offsets), std::move(gamma), alpha, b_max);
            }
            return material;
        }), py::arg("eta"), py::arg("table_r"), py::arg("table_g"),
            py::arg("table_offsets"), py::arg("gamma"),
            py::arg("alpha") = 5.0, py::arg("b_max") = 0.0,
            "C++ isotropic vector B-input energy Stop material.")
        .def("InitialState", [](const EnergyStopMaterial& material) {
            py::array_t<double> output(material.StateSize());
            material.State0(output.mutable_data());
            return output;
        })
        .def("forward_batch", [](const EnergyStopMaterial& material,
                F64Array B_a, F64Array states_a) {
            auto B = B_a.request();
            auto states = states_a.request();
            if (B.ndim != 2 || B.shape[1] != 3)
                throw std::runtime_error("_EnergyStopMaterial.forward_batch: B must have shape (n,3)");
            if (states.ndim != 2 || states.shape[0] != B.shape[0] ||
                states.shape[1] != static_cast<py::ssize_t>(material.StateSize()))
                throw std::runtime_error("_EnergyStopMaterial.forward_batch: states must have shape (n,state_size)");
            if (B.shape[0] > std::numeric_limits<int>::max())
                throw std::runtime_error("_EnergyStopMaterial.forward_batch: too many rows");
            py::array_t<double> output({B.shape[0], py::ssize_t(3)});
            {
                py::gil_scoped_release release;
                material.ForwardBatch(static_cast<const double*>(B.ptr),
                    static_cast<const double*>(states.ptr), static_cast<int>(B.shape[0]),
                    output.mutable_data());
            }
            return output;
        }, py::arg("B"), py::arg("states"))
        .def("commit_batch", [](const EnergyStopMaterial& material,
                F64Array B_a, F64Array states_a) {
            auto B = B_a.request();
            auto states = states_a.request();
            if (B.ndim != 2 || B.shape[1] != 3)
                throw std::runtime_error("_EnergyStopMaterial.commit_batch: B must have shape (n,3)");
            if (states.ndim != 2 || states.shape[0] != B.shape[0] ||
                states.shape[1] != static_cast<py::ssize_t>(material.StateSize()))
                throw std::runtime_error("_EnergyStopMaterial.commit_batch: states must have shape (n,state_size)");
            if (B.shape[0] > std::numeric_limits<int>::max())
                throw std::runtime_error("_EnergyStopMaterial.commit_batch: too many rows");
            py::array_t<double> output({B.shape[0], states.shape[1]});
            {
                py::gil_scoped_release release;
                material.CommitBatch(static_cast<const double*>(B.ptr),
                    static_cast<const double*>(states.ptr), static_cast<int>(B.shape[0]),
                    output.mutable_data());
            }
            return output;
        }, py::arg("B"), py::arg("states"))
        .def("stored_energy_batch", [](const EnergyStopMaterial& material,
                F64Array B_a, F64Array states_a) {
            auto B = B_a.request();
            auto states = states_a.request();
            if (B.ndim != 2 || B.shape[1] != 3)
                throw std::runtime_error("_EnergyStopMaterial.stored_energy_batch: B must have shape (n,3)");
            if (states.ndim != 2 || states.shape[0] != B.shape[0] ||
                states.shape[1] != static_cast<py::ssize_t>(material.StateSize()))
                throw std::runtime_error("_EnergyStopMaterial.stored_energy_batch: states must have shape (n,state_size)");
            if (B.shape[0] > std::numeric_limits<int>::max())
                throw std::runtime_error("_EnergyStopMaterial.stored_energy_batch: too many rows");
            py::array_t<double> output(B.shape[0]);
            {
                py::gil_scoped_release release;
                material.StoredEnergyBatch(static_cast<const double*>(B.ptr),
                    static_cast<const double*>(states.ptr), static_cast<int>(B.shape[0]),
                    output.mutable_data());
            }
            return output;
        }, py::arg("B"), py::arg("states"))
        .def_property_readonly("branch_count", &EnergyStopMaterial::BranchCount)
        .def_property_readonly("state_size", &EnergyStopMaterial::StateSize)
        .def_property_readonly("alpha", &EnergyStopMaterial::Alpha)
        .def_property_readonly("b_max", &EnergyStopMaterial::BMax)
        .def_property_readonly("nu_bound", &EnergyStopMaterial::NuBound)
        .def_property_readonly("eta", [](const EnergyStopMaterial& material) {
            return to_numpy_1d(material.Eta());
        })
        .def_property_readonly("gamma", [](const EnergyStopMaterial& material) {
            return to_numpy_1d(material.Gamma());
        });

    m.def("_ApplyDragtFinnMapBatch", [](
            py::array_t<double, py::array::c_style | py::array::forcecast> R,
            py::array_t<double, py::array::c_style | py::array::forcecast> f3,
            py::array_t<double, py::array::c_style | py::array::forcecast> f4,
            py::array_t<double, py::array::c_style | py::array::forcecast> poisson,
            py::array_t<double, py::array::c_style | py::array::forcecast> states,
            py::object f5,
            int substeps, double newton_tolerance, int maximum_newton_iterations) {
        auto expect = [](const py::buffer_info& info, int rank, const char* name) {
            if (info.ndim != rank)
                throw std::runtime_error(std::string("_ApplyDragtFinnMapBatch: ")
                    + name + " has the wrong rank");
            for (py::ssize_t axis = 0; axis < info.ndim; ++axis)
                if (info.shape[axis] != 6)
                    throw std::runtime_error(std::string("_ApplyDragtFinnMapBatch: ")
                        + name + " axes must all have extent 6");
        };
        auto R_info = R.request();          expect(R_info, 2, "R");
        auto f3_info = f3.request();        expect(f3_info, 3, "f3");
        auto f4_info = f4.request();        expect(f4_info, 4, "f4");
        auto poisson_info = poisson.request();  expect(poisson_info, 2, "poisson");
        const double* f5_data = nullptr;
        py::array_t<double, py::array::c_style | py::array::forcecast> f5_array;
        if (!f5.is_none()) {
            f5_array = py::cast<py::array_t<double,
                py::array::c_style | py::array::forcecast>>(f5);
            auto f5_info = f5_array.request();  expect(f5_info, 5, "f5");
            f5_data = static_cast<const double*>(f5_info.ptr);
        }
        auto states_info = states.request();
        if (states_info.ndim != 2 || states_info.shape[1] != 6)
            throw std::runtime_error(
                "_ApplyDragtFinnMapBatch: states must have shape (n,6)");
        const std::size_t count = static_cast<std::size_t>(states_info.shape[0]);
        py::array_t<double> output({static_cast<py::ssize_t>(count), py::ssize_t(6)});
        auto output_info = output.request();
        {
            py::gil_scoped_release release;
            rad_lie::ApplyDragtFinnMapBatch(
                static_cast<const double*>(R_info.ptr),
                static_cast<const double*>(f3_info.ptr),
                static_cast<const double*>(f4_info.ptr),
                f5_data,
                static_cast<const double*>(poisson_info.ptr),
                static_cast<const double*>(states_info.ptr),
                static_cast<double*>(output_info.ptr),
                count, substeps, newton_tolerance, maximum_newton_iterations);
        }
        return output;
    }, py::arg("R"), py::arg("f3"), py::arg("f4"), py::arg("poisson"),
       py::arg("states"), py::arg("f5") = py::none(),
       py::arg("substeps") = 1, py::arg("newton_tolerance") = 1.0e-13,
       py::arg("maximum_newton_iterations") = 20,
       "Advance a (n,6) ensemble through Dragt-Finn factors exp(:f5:)exp(:f4:)"
       "exp(:f3:) then R with particle-parallel implicit-midpoint flows; "
       "mirrors apply_dragt_finn_map to roundoff.");

    m.def("_LieMapTensorsSPolynomial", [](
            py::array_t<double, py::array::c_style | py::array::forcecast> Ay,
            py::array_t<double, py::array::c_style | py::array::forcecast> As,
            py::array_t<double, py::array::c_style | py::array::forcecast> lengths,
            py::array_t<double, py::array::c_style | py::array::forcecast> curvature,
            py::array_t<double, py::array::c_style | py::array::forcecast> poisson,
            double magnetic_rigidity, double curvature_sign,
            double reference_beta, bool longitudinal_covariant,
            double maximum_step_m, long long maximum_steps,
            double reference_orbit_tolerance) {
        auto Ay_info = Ay.request();
        auto As_info = As.request();
        if (Ay_info.ndim != 4 || As_info.ndim != 4)
            throw std::runtime_error(
                "_LieMapTensorsSPolynomial: Ay/As must have shape (n,k+1,d+1,d+1)");
        for (int axis = 0; axis < 4; ++axis)
            if (Ay_info.shape[axis] != As_info.shape[axis])
                throw std::runtime_error(
                    "_LieMapTensorsSPolynomial: Ay/As shapes must match");
        if (Ay_info.shape[2] != Ay_info.shape[3])
            throw std::runtime_error(
                "_LieMapTensorsSPolynomial: transverse blocks must be square");
        const std::size_t n_segments = static_cast<std::size_t>(Ay_info.shape[0]);
        auto lengths_info = lengths.request();
        if (lengths_info.ndim != 1
                || static_cast<std::size_t>(lengths_info.shape[0]) != n_segments)
            throw std::runtime_error(
                "_LieMapTensorsSPolynomial: lengths must have shape (n,)");
        auto curvature_info = curvature.request();
        if (curvature_info.ndim != 2
                || static_cast<std::size_t>(curvature_info.shape[0]) != n_segments)
            throw std::runtime_error(
                "_LieMapTensorsSPolynomial: curvature must have shape (n,k_c+1)");
        auto poisson_info = poisson.request();
        if (poisson_info.ndim != 2 || poisson_info.shape[0] != 6
                || poisson_info.shape[1] != 6)
            throw std::runtime_error(
                "_LieMapTensorsSPolynomial: poisson must have shape (6,6)");
        py::array_t<double> R_out({py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> T_out({py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> U_out(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> V_out(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6),
             py::ssize_t(6)});
        py::array_t<double> linear_out(
            {static_cast<py::ssize_t>(n_segments), py::ssize_t(6)});
        double worst_linear = 0.0;
        // Buffer handles must be taken while the GIL is still held.
        double* R_ptr = static_cast<double*>(R_out.request().ptr);
        double* T_ptr = static_cast<double*>(T_out.request().ptr);
        double* U_ptr = static_cast<double*>(U_out.request().ptr);
        double* V_ptr = static_cast<double*>(V_out.request().ptr);
        double* linear_ptr = static_cast<double*>(linear_out.request().ptr);
        {
            py::gil_scoped_release release;
            rad_lie::LieMapTensorsFromSpolyArrays(
                static_cast<const double*>(Ay_info.ptr),
                static_cast<const double*>(As_info.ptr),
                n_segments,
                static_cast<std::size_t>(Ay_info.shape[1]),
                static_cast<std::size_t>(Ay_info.shape[2]),
                static_cast<const double*>(lengths_info.ptr),
                static_cast<const double*>(curvature_info.ptr),
                static_cast<std::size_t>(curvature_info.shape[1]),
                magnetic_rigidity, curvature_sign, reference_beta,
                longitudinal_covariant ? 1 : 0,
                static_cast<const double*>(poisson_info.ptr),
                maximum_step_m, maximum_steps, reference_orbit_tolerance,
                R_ptr, T_ptr, U_ptr, V_ptr, linear_ptr,
                &worst_linear);
        }
        return py::make_tuple(R_out, T_out, U_out, V_out, linear_out,
                              worst_linear);
    }, py::arg("Ay"), py::arg("As"), py::arg("lengths"), py::arg("curvature"),
       py::arg("poisson"), py::arg("magnetic_rigidity"),
       py::arg("curvature_sign"), py::arg("reference_beta"),
       py::arg("longitudinal_covariant"), py::arg("maximum_step_m"),
       py::arg("maximum_steps"), py::arg("reference_orbit_tolerance"),
       "Integrate the factorial fourth-order R/T/U/V map tensors of a "
       "segmented s-polynomial vector-potential Hamiltonian (per-segment "
       "degree-5 jets, nonautonomous stage RK4, sequential composition); "
       "returns (R, T, U, V, per-segment worst-stage H1, max |H1|).");

    m.def("_DragtFinnFactorize", [](
            py::array_t<double, py::array::c_style | py::array::forcecast> R,
            py::array_t<double, py::array::c_style | py::array::forcecast> T,
            py::array_t<double, py::array::c_style | py::array::forcecast> U,
            py::array_t<double, py::array::c_style | py::array::forcecast> V,
            py::array_t<double, py::array::c_style | py::array::forcecast> poisson) {
        auto expect_rank = [](const py::buffer_info& info, int rank,
                              const char* name) {
            if (info.ndim != rank)
                throw std::runtime_error(
                    std::string("_DragtFinnFactorize: ") + name
                    + " has the wrong rank");
            for (py::ssize_t axis = 0; axis < info.ndim; ++axis)
                if (info.shape[axis] != 6)
                    throw std::runtime_error(
                        std::string("_DragtFinnFactorize: ") + name
                        + " axes must all have extent 6");
        };
        auto R_info = R.request();        expect_rank(R_info, 2, "R");
        auto T_info = T.request();        expect_rank(T_info, 3, "T");
        auto U_info = U.request();        expect_rank(U_info, 4, "U");
        auto V_info = V.request();        expect_rank(V_info, 5, "V");
        auto poisson_info = poisson.request();
        expect_rank(poisson_info, 2, "poisson");
        py::array_t<double> f3({py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> f4(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> f5(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6),
             py::ssize_t(6)});
        py::array_t<double> T_recon(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> U_recon(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6)});
        py::array_t<double> V_recon(
            {py::ssize_t(6), py::ssize_t(6), py::ssize_t(6), py::ssize_t(6),
             py::ssize_t(6)});
        double* f3_ptr = static_cast<double*>(f3.request().ptr);
        double* f4_ptr = static_cast<double*>(f4.request().ptr);
        double* f5_ptr = static_cast<double*>(f5.request().ptr);
        double* T_ptr = static_cast<double*>(T_recon.request().ptr);
        double* U_ptr = static_cast<double*>(U_recon.request().ptr);
        double* V_ptr = static_cast<double*>(V_recon.request().ptr);
        rad_lie::DragtFinnDiagnostics diagnostics;
        {
            py::gil_scoped_release release;
            rad_lie::DragtFinnFactorizeFourthOrder(
                static_cast<const double*>(R_info.ptr),
                static_cast<const double*>(T_info.ptr),
                static_cast<const double*>(U_info.ptr),
                static_cast<const double*>(V_info.ptr),
                static_cast<const double*>(poisson_info.ptr),
                f3_ptr, f4_ptr, f5_ptr, T_ptr, U_ptr, V_ptr, &diagnostics);
        }
        py::dict result;
        result["f3"] = f3;
        result["f4"] = f4;
        result["f5"] = f5;
        result["T"] = T_recon;
        result["U"] = U_recon;
        result["V"] = V_recon;
        result["f3_symmetry_defect"] = diagnostics.f3_symmetry_defect;
        result["f4_symmetry_defect"] = diagnostics.f4_symmetry_defect;
        result["f5_symmetry_defect"] = diagnostics.f5_symmetry_defect;
        result["relative_reconstruction_error"] =
            diagnostics.relative_reconstruction_error;
        result["raw_residual"] = py::make_tuple(
            diagnostics.raw_residual[0], diagnostics.raw_residual[1],
            diagnostics.raw_residual[2], diagnostics.raw_residual[3]);
        result["reconstructed_residual"] = py::make_tuple(
            diagnostics.reconstructed_residual[0],
            diagnostics.reconstructed_residual[1],
            diagnostics.reconstructed_residual[2],
            diagnostics.reconstructed_residual[3]);
        return result;
    }, py::arg("R"), py::arg("T"), py::arg("U"), py::arg("V"),
       py::arg("poisson"),
       "Value path of the fourth-order Dragt-Finn factorization: f3/f4/f5 "
       "generators, symplectically reconstructed T/U/V, generator symmetry "
       "defects, relative reconstruction error, and the formal symplectic "
       "residual coefficients of the raw and reconstructed maps.");

    m.def("_TrackReferenceOrbit", [](
            py::object iron_evaluator,
            double iron_scale,
            py::object radia_object,
            bool mirror_z,
            double magnetic_rigidity,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                entrance_point,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                entrance_direction,
            double exit_x_m,
            double step_m,
            double maximum_path_m,
            double planarity_tolerance_m,
            std::size_t station_count) {
        std::shared_ptr<rad_hdiv::HDivFieldEvaluator> iron;
        if (!iron_evaluator.is_none())
            iron = py::cast<std::shared_ptr<rad_hdiv::HDivFieldEvaluator>>(
                iron_evaluator);
        auto point_info = entrance_point.request();
        auto direction_info = entrance_direction.request();
        if (point_info.ndim != 1 || point_info.shape[0] != 3
                || direction_info.ndim != 1 || direction_info.shape[0] != 3)
            throw std::runtime_error(
                "_TrackReferenceOrbit: entrance point/direction must "
                "have shape (3,)");
        if (station_count < 2)
            throw std::runtime_error(
                "_TrackReferenceOrbit: station_count must be >= 2");
        py::array_t<double> positions(
            {static_cast<py::ssize_t>(station_count), py::ssize_t(3)});
        py::array_t<double> tangents(
            {static_cast<py::ssize_t>(station_count), py::ssize_t(3)});
        py::array_t<double> stations(
            {static_cast<py::ssize_t>(station_count)});
        py::array_t<double> curvature(
            {static_cast<py::ssize_t>(station_count - 1)});
        double* positions_ptr = static_cast<double*>(positions.request().ptr);
        double* tangents_ptr = static_cast<double*>(tangents.request().ptr);
        double* stations_ptr = static_cast<double*>(stations.request().ptr);
        double* curvature_ptr = static_cast<double*>(curvature.request().ptr);
        const double* point_ptr = static_cast<const double*>(point_info.ptr);
        const double* direction_ptr =
            static_cast<const double*>(direction_info.ptr);
        const int radia_key = radia_object.is_none() ? -1 : SourceKey(radia_object);
        rad_orbit::OrbitTrackResult tracked;
        {
            py::gil_scoped_release release;
            tracked = rad_orbit::TrackReferenceOrbit3D(
                iron.get(), iron_scale, radia_key, mirror_z ? 1 : 0,
                magnetic_rigidity, point_ptr, direction_ptr, exit_x_m,
                step_m, maximum_path_m, planarity_tolerance_m,
                station_count, positions_ptr, tangents_ptr, stations_ptr,
                curvature_ptr);
        }
        return py::make_tuple(positions, tangents, stations, curvature,
                              tracked.length_m, tracked.out_of_plane_m,
                              tracked.out_of_plane_slope);
    }, py::arg("iron_evaluator") = py::none(), py::arg("iron_scale") = 1.0,
       py::arg("radia_object") = -1, py::arg("mirror_z") = false,
       py::arg("magnetic_rigidity") = 1.0,
       py::arg("entrance_point") = py::none(),
       py::arg("entrance_direction") = py::none(),
       py::arg("exit_x_m") = 0.0, py::arg("step_m") = 1.0e-3,
       py::arg("maximum_path_m") = 0.14,
       py::arg("planarity_tolerance_m") = 1.0e-6,
       py::arg("station_count") = 65,
       "Fixed-step RK4 3D reference-orbit tracker on the composite field "
       "(optional iron HDiv evaluator * iron_scale + optional Radia object, "
       "optional z-mirror symmetrization); Hermite exit-plane crossing, "
       "measured planarity gate, batched midpoint curvature.  Returns "
       "(positions, tangents, stations, curvature, length, out_of_plane_m, "
       "out_of_plane_slope).");

    m.def("_TrackReferenceOrbitToPlane", [](
            py::object iron_evaluator,
            double iron_scale,
            py::object radia_object,
            bool mirror_z,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                constant_field_t,
            double magnetic_rigidity,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                entrance_point,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                entrance_direction,
            py::array_t<double, py::array::c_style | py::array::forcecast>
                exit_plane_normal,
            double exit_plane_offset_m,
            double step_m,
            double maximum_path_m,
            double planarity_tolerance_m,
            std::size_t station_count,
            const std::string& iron_algorithm) {
        std::shared_ptr<rad_hdiv::HDivFieldEvaluator> iron;
        if (!iron_evaluator.is_none())
            iron = py::cast<std::shared_ptr<rad_hdiv::HDivFieldEvaluator>>(
                iron_evaluator);
        auto field_info = constant_field_t.request();
        auto point_info = entrance_point.request();
        auto direction_info = entrance_direction.request();
        auto normal_info = exit_plane_normal.request();
        if (field_info.ndim != 1 || field_info.shape[0] != 3
                || point_info.ndim != 1 || point_info.shape[0] != 3
                || direction_info.ndim != 1 || direction_info.shape[0] != 3
                || normal_info.ndim != 1 || normal_info.shape[0] != 3)
            throw std::runtime_error(
                "_TrackReferenceOrbitToPlane: field, entrance, "
                "direction, and plane normal must have shape (3,)");
        if (station_count < 2)
            throw std::runtime_error(
                "_TrackReferenceOrbitToPlane: station_count must "
                "be >= 2");
        py::array_t<double> positions(
            {static_cast<py::ssize_t>(station_count), py::ssize_t(3)});
        py::array_t<double> tangents(
            {static_cast<py::ssize_t>(station_count), py::ssize_t(3)});
        py::array_t<double> stations(
            {static_cast<py::ssize_t>(station_count)});
        py::array_t<double> curvature(
            {static_cast<py::ssize_t>(station_count - 1)});
        double* positions_ptr = static_cast<double*>(positions.request().ptr);
        double* tangents_ptr = static_cast<double*>(tangents.request().ptr);
        double* stations_ptr = static_cast<double*>(stations.request().ptr);
        double* curvature_ptr = static_cast<double*>(curvature.request().ptr);
        const double* field_ptr = static_cast<const double*>(field_info.ptr);
        const double* point_ptr = static_cast<const double*>(point_info.ptr);
        const double* direction_ptr =
            static_cast<const double*>(direction_info.ptr);
        const double* normal_ptr = static_cast<const double*>(normal_info.ptr);
        const int radia_key = radia_object.is_none() ? -1 : SourceKey(radia_object);
        rad_orbit::OrbitTrackResult tracked;
        const auto selected_algorithm =
            rad_hdiv::HDivFieldEvaluator::ParseAlgorithm(iron_algorithm);
        const int algorithm_code =
            selected_algorithm == rad_hdiv::HDivFieldEvaluator::Algorithm::Auto
            ? -1
            : (selected_algorithm
                == rad_hdiv::HDivFieldEvaluator::Algorithm::Direct ? 0 : 1);
        {
            py::gil_scoped_release release;
            tracked = rad_orbit::TrackReferenceOrbit3DToPlane(
                iron.get(), iron_scale, algorithm_code, radia_key,
                mirror_z ? 1 : 0, field_ptr, magnetic_rigidity, point_ptr,
                direction_ptr, normal_ptr, exit_plane_offset_m, step_m,
                maximum_path_m, planarity_tolerance_m, station_count,
                positions_ptr, tangents_ptr, stations_ptr, curvature_ptr);
        }
        return py::make_tuple(positions, tangents, stations, curvature,
                              tracked.length_m, tracked.out_of_plane_m,
                              tracked.out_of_plane_slope);
    }, py::arg("iron_evaluator") = py::none(), py::arg("iron_scale") = 1.0,
       py::arg("radia_object") = -1, py::arg("mirror_z") = false,
       py::arg("constant_field_t") = py::none(),
       py::arg("magnetic_rigidity") = 1.0,
       py::arg("entrance_point") = py::none(),
       py::arg("entrance_direction") = py::none(),
       py::arg("exit_plane_normal") = py::none(),
       py::arg("exit_plane_offset_m") = 0.0,
       py::arg("step_m") = 1.0e-3, py::arg("maximum_path_m") = 0.14,
       py::arg("planarity_tolerance_m") = 1.0e-6,
       py::arg("station_count") = 65,
       py::arg("iron_algorithm") = "auto",
       "Fixed-step RK4 3D reference-orbit tracker with an optional HDiv "
       "evaluator, Radia object, constant B term, and arbitrary positive "
       "exit-plane crossing. Returns positions, tangents, stations, signed "
       "curvature, length, and measured planarity diagnostics.");

    using FieldEvaluator = rad_hdiv::HDivFieldEvaluator;
    py::class_<FieldEvaluator, std::shared_ptr<FieldEvaluator>>(m, "_HDivFieldEvaluator")
        .def_static("from_tet", [](
                py::array_t<double, py::array::c_style | py::array::forcecast> volume,
                py::array_t<double, py::array::c_style | py::array::forcecast> surface,
                py::array_t<int, py::array::c_style | py::array::forcecast> image_masks,
                py::array_t<double, py::array::c_style | py::array::forcecast> image_signs,
                int leaf_size, double theta, std::size_t tree_min_sources,
                std::size_t auto_min_work, double tree_relative_tolerance,
                int probe_count) {
            auto v = volume.request(), s = surface.request();
            if (v.ndim != 2 || v.shape[1] != 16)
                throw std::runtime_error("_HDivFieldEvaluator.from_tet: volume must have shape (n,16)");
            if (s.ndim != 2 || s.shape[1] != 22)
                throw std::runtime_error("_HDivFieldEvaluator.from_tet: surface must have shape (n,22)");
            const double* vp = static_cast<const double*>(v.ptr);
            const double* sp = static_cast<const double*>(s.ptr);
            rad_hdiv::FieldEvaluatorOptions options;
            options.leaf_size = leaf_size; options.theta = theta;
            options.tree_min_sources = tree_min_sources; options.auto_min_work = auto_min_work;
            options.tree_relative_tolerance = tree_relative_tolerance; options.probe_count = probe_count;
            std::vector<double> volume_data(vp, vp+v.size);
            std::vector<double> surface_data(sp, sp+s.size);
            auto masks = to_1d_vector<int>(image_masks, "image_masks");
            auto signs = to_1d_vector<double>(image_signs, "image_signs");
            std::shared_ptr<FieldEvaluator> evaluator;
            {
                py::gil_scoped_release release;
                evaluator = FieldEvaluator::FromTet(
                    std::move(volume_data), std::move(surface_data),
                    std::move(masks), std::move(signs), options);
            }
            return evaluator;
        }, py::arg("volume"), py::arg("surface"),
           py::arg("image_masks") = py::array_t<int>(0),
           py::arg("image_signs") = py::array_t<double>(0),
           py::arg("leaf_size") = 32, py::arg("theta") = 0.05,
           py::arg("tree_min_sources") = 256, py::arg("auto_min_work") = 500000000,
           py::arg("tree_relative_tolerance") = 1.0e-5, py::arg("probe_count") = 16,
           "Materialize an immutable BDM1 tet/triangle source evaluator. Source arrays are copied once.")
        .def_static("from_cloud", [](
                py::array_t<double, py::array::c_style | py::array::forcecast> xyz,
                py::array_t<double, py::array::c_style | py::array::forcecast> strength,
                py::array_t<int, py::array::c_style | py::array::forcecast> image_masks,
                py::array_t<double, py::array::c_style | py::array::forcecast> image_signs,
                int leaf_size, double theta, std::size_t tree_min_sources,
                std::size_t auto_min_work, double tree_relative_tolerance,
                int probe_count) {
            auto x = xyz.request(), q = strength.request();
            if (x.ndim != 2 || x.shape[1] != 3)
                throw std::runtime_error("_HDivFieldEvaluator.from_cloud: xyz must have shape (n,3)");
            if (q.ndim != 1 || q.shape[0] != x.shape[0])
                throw std::runtime_error("_HDivFieldEvaluator.from_cloud: strength must have shape (n,)");
            const double* xp = static_cast<const double*>(x.ptr);
            const double* qp = static_cast<const double*>(q.ptr);
            rad_hdiv::FieldEvaluatorOptions options;
            options.leaf_size = leaf_size; options.theta = theta;
            options.tree_min_sources = tree_min_sources; options.auto_min_work = auto_min_work;
            options.tree_relative_tolerance = tree_relative_tolerance; options.probe_count = probe_count;
            std::vector<double> positions(xp, xp+x.size);
            std::vector<double> strengths(qp, qp+q.size);
            auto masks = to_1d_vector<int>(image_masks, "image_masks");
            auto signs = to_1d_vector<double>(image_signs, "image_signs");
            std::shared_ptr<FieldEvaluator> evaluator;
            {
                py::gil_scoped_release release;
                evaluator = FieldEvaluator::FromCloud(
                    std::move(positions), std::move(strengths),
                    std::move(masks), std::move(signs), options);
            }
            return evaluator;
        }, py::arg("xyz"), py::arg("strength"),
           py::arg("image_masks") = py::array_t<int>(0),
           py::arg("image_signs") = py::array_t<double>(0),
           py::arg("leaf_size") = 32, py::arg("theta") = 0.05,
           py::arg("tree_min_sources") = 256, py::arg("auto_min_work") = 500000000,
           py::arg("tree_relative_tolerance") = 1.0e-5, py::arg("probe_count") = 16,
           "Materialize an immutable BDM1 quadrature-cloud evaluator. Source arrays are copied once.")
        .def("field", [](const FieldEvaluator& evaluator,
                py::array_t<double, py::array::c_style | py::array::forcecast> observations,
                const std::string& algorithm) {
            auto input = observations.request();
            if (input.ndim != 2 || input.shape[1] != 3)
                throw std::runtime_error("_HDivFieldEvaluator.field: observations must have shape (n,3)");
            const std::size_t count = static_cast<std::size_t>(input.shape[0]);
            py::array_t<double> output({static_cast<py::ssize_t>(count), py::ssize_t(3)});
            auto output_buffer = output.request();
            const double* in = static_cast<const double*>(input.ptr);
            double* out = static_cast<double*>(output_buffer.ptr);
            const auto selected = FieldEvaluator::ParseAlgorithm(algorithm);
            {
                py::gil_scoped_release release;
                evaluator.Evaluate(in, count, out, selected);
            }
            return output;
        }, py::arg("observations"), py::arg("algorithm") = "auto",
           "Evaluate all physical and IMA sources in one TaskManager-parallel call; returns NO 1/(4pi).")
        .def("field_gradient", [](const FieldEvaluator& evaluator,
                py::array_t<double, py::array::c_style | py::array::forcecast> observations) {
            auto input = observations.request();
            if (input.ndim != 2 || input.shape[1] != 3)
                throw std::runtime_error(
                    "_HDivFieldEvaluator.field_gradient: observations must have shape (n,3)");
            const std::size_t count = static_cast<std::size_t>(input.shape[0]);
            py::array_t<double> output({
                static_cast<py::ssize_t>(count), py::ssize_t(3),
                py::ssize_t(3)});
            {
                py::gil_scoped_release release;
                evaluator.EvaluateGradient(
                    static_cast<const double*>(input.ptr), count,
                    output.mutable_data());
            }
            return output;
        }, py::arg("observations"),
           "Exact flat-TET/TRI spatial Jacobian dH_i/dx_j; returns NO 1/(4pi).")
        .def("field_pair_counts", [](const FieldEvaluator& evaluator,
                py::array_t<double, py::array::c_style | py::array::forcecast> observations,
                const std::string& algorithm) {
            if (observations.ndim()!=2 || observations.shape(1)!=3)
                throw std::invalid_argument("Field probes must have shape (n,3)");
            const auto selected=FieldEvaluator::ParseAlgorithm(algorithm);
            if (selected!=FieldEvaluator::Algorithm::Direct && selected!=FieldEvaluator::Algorithm::Multipole)
                throw std::invalid_argument("Field pair counts require 'direct' or 'multipole'");
            const auto count=static_cast<std::size_t>(observations.shape(0));
            const auto total=count*evaluator.FieldHostCount();
            std::size_t far=0;
            if (selected==FieldEvaluator::Algorithm::Multipole) {
                py::gil_scoped_release release;
                far=evaluator.FarFieldPairCount(observations.data(),count);
            }
            return py::dict("field_rule"_a=algorithm,"far_pairs"_a=far,"exact_pairs"_a=total-far);
        }, py::arg("observations"), py::arg("algorithm")="multipole")
        .def("candidate_algorithm_for", [](const FieldEvaluator& evaluator, std::size_t n_observations) {
            return std::string(FieldEvaluator::AlgorithmName(evaluator.AlgorithmFor(n_observations)));
        }, "Return the work-threshold candidate; auto still probes accuracy and measured cost.")
        .def("last_algorithm", [](const FieldEvaluator& evaluator) {
            return std::string(FieldEvaluator::AlgorithmName(evaluator.LastAlgorithm()));
        }, "Return the algorithm selected by the most recent field call.")
        .def("stats", [](const FieldEvaluator& evaluator) {
            double lower[3], upper[3]; evaluator.Bounds(lower, upper);
            py::dict result;
            result["source_count"] = evaluator.SourceCount();
            result["image_count"] = evaluator.ImageCount();
            result["tree_nodes"] = evaluator.TreeNodeCount();
            result["leaf_size"] = evaluator.LeafSize();
            result["theta"] = evaluator.Theta();
            result["tree_min_sources"] = evaluator.TreeMinSources();
            result["auto_min_work"] = evaluator.AutoMinWork();
            result["tree_relative_tolerance"] = evaluator.TreeRelativeTolerance();
            result["probe_count"] = evaluator.ProbeCount();
            result["source_representation"] = evaluator.SourceRepresentation();
            result["bounds_min"] = py::make_tuple(lower[0], lower[1], lower[2]);
            result["bounds_max"] = py::make_tuple(upper[0], upper[1], upper[2]);
            return result;
        });

    using PlanarFieldEvaluator = rad_planar_charges::PlanarFieldEvaluator;
    py::class_<PlanarFieldEvaluator, std::shared_ptr<PlanarFieldEvaluator>>(
        m, "_PlanarHDivFieldEvaluator")
        .def("field", [](const PlanarFieldEvaluator& evaluator,
                py::array_t<double, py::array::c_style | py::array::forcecast> points) {
            auto input = points.request();
            if (input.ndim != 2 || input.shape[1] != 2)
                throw std::runtime_error("_PlanarHDivFieldEvaluator.field: points must have shape (n,2)");
            const std::size_t count = static_cast<std::size_t>(input.shape[0]);
            py::array_t<double> output({static_cast<py::ssize_t>(count), py::ssize_t(2)});
            auto output_buffer = output.request();
            {
                py::gil_scoped_release release;
                evaluator.EvaluateField(static_cast<const double*>(input.ptr), count,
                                        static_cast<double*>(output_buffer.ptr));
            }
            return output;
        }, py::arg("points"))
        .def("az", [](const PlanarFieldEvaluator& evaluator,
                py::array_t<double, py::array::c_style | py::array::forcecast> points) {
            auto input = points.request();
            if (input.ndim != 2 || input.shape[1] != 2)
                throw std::runtime_error("_PlanarHDivFieldEvaluator.az: points must have shape (n,2)");
            const std::size_t count = static_cast<std::size_t>(input.shape[0]);
            py::array_t<double> output(static_cast<py::ssize_t>(count));
            auto output_buffer = output.request();
            {
                py::gil_scoped_release release;
                evaluator.EvaluateAz(static_cast<const double*>(input.ptr), count,
                                     static_cast<double*>(output_buffer.ptr));
            }
            return output;
        }, py::arg("points"))
        .def("stats", [](const PlanarFieldEvaluator& evaluator) {
            py::dict result;
            result["base_source_count"] = evaluator.BaseSourceCount();
            result["source_count"] = evaluator.SourceCount();
            result["image_count"] = evaluator.ImageCount();
            return result;
        });

    py::class_<radia::ngsolve_bridge::HDivFieldCoefficient,
               std::shared_ptr<radia::ngsolve_bridge::HDivFieldCoefficient>,
               ngfem::CoefficientFunction>(m, "_HDivFieldCoefficient")
        .def(py::init<std::shared_ptr<FieldEvaluator>, const std::string&,
                      const std::vector<double>&>(),
             py::arg("evaluator"), py::arg("algorithm") = "direct",
             py::arg("reflection_normal") = std::vector<double>{},
             "Native NGSolve H-field CoefficientFunction backed by an immutable HDiv charge source.")
        .def_property_readonly("algorithm", [](
                const radia::ngsolve_bridge::HDivFieldCoefficient& field) {
            return std::string(field.AlgorithmName());
        })
        .def_property_readonly(
            "reflection_symmetrized",
            &radia::ngsolve_bridge::HDivFieldCoefficient::ReflectionSymmetrized)
        .def_property_readonly(
            "reflection_normal",
            &radia::ngsolve_bridge::HDivFieldCoefficient::ReflectionNormal);

    py::class_<radia::ngsolve_bridge::HDivVectorPotentialCoefficient,
               std::shared_ptr<
                   radia::ngsolve_bridge::HDivVectorPotentialCoefficient>,
               ngfem::CoefficientFunction>(
                   m, "_HDivVectorPotentialCoefficient")
        .def(py::init([](F64Array source_points,
                         F64Array integrated_magnetization) {
                 auto points = source_points.request();
                 auto moments = integrated_magnetization.request();
                 if (points.ndim != 2 || points.shape[1] != 3
                     || moments.ndim != 2 || moments.shape[1] != 3
                     || points.shape[0] != moments.shape[0])
                     throw std::invalid_argument(
                         "source_points and integrated_magnetization must "
                         "have matching shape (n,3)");
                 return std::make_shared<
                     radia::ngsolve_bridge::HDivVectorPotentialCoefficient>(
                         std::vector<double>(
                             static_cast<const double*>(points.ptr),
                             static_cast<const double*>(points.ptr)
                                 + points.size),
                         std::vector<double>(
                             static_cast<const double*>(moments.ptr),
                             static_cast<const double*>(moments.ptr)
                                 + moments.size));
             }),
             py::arg("source_points"),
             py::arg("integrated_magnetization"),
             "Native exterior vector-potential CoefficientFunction from "
             "NGSolve-mapped HDiv magnetization quadrature.")
        .def_property_readonly(
            "source_count",
            &radia::ngsolve_bridge::HDivVectorPotentialCoefficient::SourceCount);

    py::class_<radia::ngsolve_bridge::HDivExactVectorPotentialCoefficient,
               std::shared_ptr<
                   radia::ngsolve_bridge::HDivExactVectorPotentialCoefficient>,
               ngfem::CoefficientFunction>(
                   m, "_HDivExactVectorPotentialCoefficient")
        .def(py::init([](F64Array tetrahedron_vertices,
                         F64Array tetrahedron_current,
                         F64Array triangle_vertices,
                         F64Array triangle_current,
                         F64Array triangle_current_gradient) {
                 return std::make_shared<
                     radia::ngsolve_bridge::HDivExactVectorPotentialCoefficient>(
                         to_1d_vector<double>(tetrahedron_vertices,
                                              "tetrahedron_vertices"),
                         to_1d_vector<double>(tetrahedron_current,
                                              "tetrahedron_current"),
                         to_1d_vector<double>(triangle_vertices,
                                              "triangle_vertices"),
                         to_1d_vector<double>(triangle_current,
                                              "triangle_current"),
                         to_1d_vector<double>(triangle_current_gradient,
                                              "triangle_current_gradient"));
             }),
             py::arg("tetrahedron_vertices"), py::arg("tetrahedron_current"),
             py::arg("triangle_vertices"), py::arg("triangle_current"),
             py::arg("triangle_current_gradient"),
             "Native exact vector-potential CoefficientFunction from analytic "
             "equivalent-current tetrahedron/triangle Newtonian potentials.")
        .def_property_readonly(
            "tetrahedron_count",
            &radia::ngsolve_bridge::HDivExactVectorPotentialCoefficient::
                TetrahedronCount)
        .def_property_readonly(
            "triangle_count",
            &radia::ngsolve_bridge::HDivExactVectorPotentialCoefficient::
                TriangleCount);

    py::class_<radia::ngsolve_bridge::PlanarHDivFieldCoefficient,
               std::shared_ptr<radia::ngsolve_bridge::PlanarHDivFieldCoefficient>,
               ngfem::CoefficientFunction>(m, "_PlanarHDivFieldCoefficient")
        .def(py::init<std::shared_ptr<PlanarFieldEvaluator>, double, double, double, double>(),
             py::arg("evaluator"), py::arg("source_angle") = 0.0,
             py::arg("target_angle") = 0.0, py::arg("center_x") = 0.0,
             py::arg("center_y") = 0.0,
             "Native planar H-field CoefficientFunction with rigid source/target rotation.")
        .def_property_readonly(
            "source_angle",
            &radia::ngsolve_bridge::PlanarHDivFieldCoefficient::SourceAngle)
        .def_property_readonly(
            "target_angle",
            &radia::ngsolve_bridge::PlanarHDivFieldCoefficient::TargetAngle);


    m.def("_TetHCurlReducedGram",
          [](F64Array cell_verts_a, I32Array exponents_a,
             F64Array coefficients_a, int n_modes,
             F64Array ref_points_a, F64Array ref_weights_a) {
              auto cell_verts = to_1d_vector<double>(cell_verts_a, "cell_verts");
              auto exponents_flat = to_1d_vector<int>(exponents_a, "exponents");
              auto coefficients = to_1d_vector<double>(coefficients_a, "coefficients");
              auto ref_points = to_1d_vector<double>(ref_points_a, "ref_points");
              auto ref_weights = to_1d_vector<double>(ref_weights_a, "ref_weights");
              if (exponents_flat.empty() || exponents_flat.size() % 3 != 0)
                  throw std::invalid_argument("exponents must have shape (n_monomial,3)");
              std::vector<std::array<int,3>> exponents(exponents_flat.size()/3);
              for (size_t i = 0; i < exponents.size(); ++i)
                  for (int k = 0; k < 3; ++k)
                      exponents[i][k] = exponents_flat[3*i + static_cast<size_t>(k)];
              std::vector<double> gram;
              {
                  py::gil_scoped_release release;
                  gram = rad_hdiv::TetHCurlReducedGram(
                      cell_verts, exponents, coefficients, n_modes,
                      ref_points, ref_weights);
              }
              return to_numpy_2d(gram, n_modes, n_modes);
          },
          py::arg("cell_verts"), py::arg("exponents"), py::arg("coefficients"),
          py::arg("n_modes"), py::arg("ref_points"), py::arg("ref_weights"),
          "Reduced vector-potential Gram for real HCurl current modes on affine tetrahedra "
          "with analytic source moments through total degree 18. "
          "the returned matrix includes 1/(4*pi) but not permeability.");

    m.def("_AffineCellSelfEnergyShapeDerivative",
          [](const std::string& cell_type, F64Array nodes_a,
             F64Array velocities_a) {
              const int kind = cell_type == "tet" ? 0 :
                               cell_type == "hex" ? 1 :
                               cell_type == "wedge" ? 2 : -1;
              if (kind < 0) throw std::invalid_argument(
                  "cell_type must be 'tet', 'hex', or 'wedge'");
              const int nn = kind == 0 ? 4 : (kind == 1 ? 8 : 6);
              auto nb = nodes_a.request(), vb = velocities_a.request();
              if (nb.ndim != 2 || nb.shape[0] != nn || nb.shape[1] != 3)
                  throw std::invalid_argument("nodes must have shape (element_nodes,3)");
              if (vb.ndim != 3 || vb.shape[1] != nn || vb.shape[2] != 3)
                  throw std::invalid_argument("velocities must have shape (modes,element_nodes,3)");
              const auto* nptr = static_cast<const double*>(nb.ptr);
              const auto* vptr = static_cast<const double*>(vb.ptr);
              std::vector<double> nodes(nptr, nptr + nn*3);
              std::vector<double> velocities(vptr, vptr + vb.shape[0]*nn*3);
              std::vector<double> result;
              { py::gil_scoped_release release;
                result = rad_hdiv::AffineCellSelfEnergyShapeDerivative(
                    kind, nodes, velocities, static_cast<int>(vb.shape[0])); }
              py::dict out;
              out["value"] = result[0];
              py::array_t<double> derivative(result.size()-1);
              if (result.size()>1) std::memcpy(derivative.mutable_data(), result.data()+1,
                                               (result.size()-1)*sizeof(double));
              out["derivative"] = std::move(derivative);
              return out;
          }, py::arg("cell_type"), py::arg("nodes"), py::arg("velocities"),
          "Analytic affine TET/HEX/WEDGE constant-volume-charge self-energy shape derivative.");


    // Charge-charge Coulomb Gram G as a HACApK H-matrix -- the UNSTRUCTURED / general-mesh path.
    // Charges (cell rho + boundary-face sigma) extracted from an HDiv mesh; pass charge
    // centroids/measures + the caller-computed diagonal self-energies.  The
    // demag operator N = B^T G B is applied as B^T (matvec(B m)) with B the sparse charge map.
    py::class_<radia::ngsolve_bridge::HDivDemagMatrix,
               std::shared_ptr<radia::ngsolve_bridge::HDivDemagMatrix>,
               ngla::BaseMatrix>(
        m, "_HDivDemagMatrix");

    py::class_<radia::ngsolve_bridge::ComplexDiagonalInverseMatrix,
               std::shared_ptr<radia::ngsolve_bridge::ComplexDiagonalInverseMatrix>,
               ngla::BaseMatrix>(
        m, "_ComplexDiagonalInverseMatrix");
    py::class_<radia::ngsolve_bridge::ProjectedBaseMatrix,
               std::shared_ptr<radia::ngsolve_bridge::ProjectedBaseMatrix>,
               ngla::BaseMatrix>(
        m, "_ProjectedBaseMatrix")
        .def(py::init([](
                std::shared_ptr<ngla::BaseMatrix> parent,
                py::array_t<std::complex<double>,
                            py::array::c_style | py::array::forcecast> projection_a) {
            auto projection = to_complex_matrix_2d(projection_a, "projection");
            return std::make_shared<radia::ngsolve_bridge::ProjectedBaseMatrix>(
                std::move(parent), std::move(projection.values),
                projection.rows, projection.cols);
        }), py::arg("parent"), py::arg("projection"));
    py::class_<radia::ngsolve_bridge::ReducedBlockMatrix,
               std::shared_ptr<radia::ngsolve_bridge::ReducedBlockMatrix>,
               ngla::BaseMatrix>(
        m, "_ReducedBlockMatrix")
        .def(py::init([](
                py::array_t<std::complex<double>,
                            py::array::c_style | py::array::forcecast> dense_a,
                py::list matrices_a, I32Array starts_a, I32Array stops_a,
                py::array_t<std::complex<double>,
                            py::array::c_style | py::array::forcecast> scales_a) {
            auto dense = to_complex_matrix_2d(dense_a, "dense");
            if (dense.rows != dense.cols)
                throw std::invalid_argument("dense must be square");
            auto starts = to_1d_vector<int>(starts_a, "starts");
            auto stops = to_1d_vector<int>(stops_a, "stops");
            auto scales = to_1d_vector<std::complex<double>>(scales_a, "scales");
            if (matrices_a.size() != starts.size() || starts.size() != stops.size() ||
                stops.size() != scales.size())
                throw std::invalid_argument(
                    "matrices, starts, stops, and scales must have equal length");
            std::vector<radia::ngsolve_bridge::ReducedBlockMatrix::Term> terms;
            terms.reserve(starts.size());
            for (size_t i = 0; i < starts.size(); ++i) {
                terms.push_back({
                    matrices_a[i].cast<std::shared_ptr<ngla::BaseMatrix>>(),
                    starts[i], stops[i], scales[i]});
            }
            return std::make_shared<radia::ngsolve_bridge::ReducedBlockMatrix>(
                std::move(dense.values), dense.rows, std::move(terms));
        }), py::arg("dense"), py::arg("matrices"), py::arg("starts"),
            py::arg("stops"), py::arg("scales"))
        .def("diagonal_preconditioner",
             &radia::ngsolve_bridge::ReducedBlockMatrix::DiagonalPreconditioner,
             py::arg("relative_floor") = 1.0e-14,
             "Return a native complex Jacobi/block-diagonal preconditioner.")
        .def_property_readonly(
            "term_count", &radia::ngsolve_bridge::ReducedBlockMatrix::TermCount);

    py::class_<RadHACApKChargeGramDerivative>(m, "HACApKChargeGramDerivative")
        .def_property_readonly("ndof", &RadHACApKChargeGramDerivative::GetNDOF)
        .def("GetEntry", &RadHACApKChargeGramDerivative::GetInteractionMatrixElement,
             py::arg("i"), py::arg("j"))
        .def("ApplySymmetric", [](RadHACApKChargeGramDerivative& s,F64Array a){auto x=to_1d_vector<double>(a,"x");std::vector<double>y((size_t)s.GetNDOF());{py::gil_scoped_release release;s.MatVecSym(x,y);}return to_numpy_1d(y);},py::arg("x"))
        .def_property_readonly("stats", [](const RadHACApKChargeGramDerivative& s){const auto&v=s.GetStats();py::dict d;d["n_lowrank"]=v.n_lowrank;d["n_dense"]=v.n_dense;d["max_rank"]=v.max_rank;d["n_leaves"]=v.n_leaves;d["n_dof"]=v.n_dof;d["compression"]=v.compression;d["build_time"]=v.build_time;d["memory_mb"]=v.memory_mb;return d;});

#ifdef RADIA_BLAS_MKL
    using LatticeFft = radia_hdiv::LatticeFft;
    py::class_<LatticeFft, std::shared_ptr<LatticeFft>>(m, "_LatticeChargeGram")
        .def(py::init([](std::array<std::size_t, 3> logical, std::size_t charges,
                         const std::vector<std::array<std::size_t, 5>>& indices,
                         F64Array values, std::size_t byteLimit, py::function generator) {
            const auto coefficients = to_1d_vector<double>(values, "scatter coefficients");
            if (indices.size() != coefficients.size())
                throw std::invalid_argument("Scatter index and coefficient counts differ");
            std::vector<LatticeFft::ChargeWeight> weights;
            weights.reserve(indices.size());
            for (std::size_t i = 0; i < indices.size(); ++i) {
                const auto& index = indices[i];
                weights.push_back({index[0], index[1], {index[2], index[3], index[4]}, coefficients[i]});
            }
            return std::make_shared<LatticeFft>(logical, charges, weights, byteLimit,
                [&](std::size_t a, std::size_t b, const auto& shape, auto& kernel) {
                    auto values = to_1d_vector<double>(
                        generator(a, b, shape).template cast<F64Array>(), "lattice generator");
                    if (values.size() != kernel.size())
                        throw std::invalid_argument("Lattice generator size differs from padded grid");
                    std::copy(values.begin(), values.end(), kernel.begin());
                });
        }))
        .def("matvec_sym", [](LatticeFft& self, F64Array input) {
            const auto charge = to_1d_vector<double>(input, "charge");
            std::vector<double> result(charge.size());
            {
                py::gil_scoped_release release;
                self.Apply(charge, result.data(), result.size());
            }
            py::array_t<double> output(result.size());
            std::copy(result.begin(), result.end(), output.mutable_data());
            return output;
        })
        .def("_profile_matvec_sym", [](LatticeFft& self, F64Array input) {
            const auto charge = to_1d_vector<double>(input, "charge");
            py::array_t<double> output(charge.size());
            LatticeFft::ApplyTiming timing;
            auto* const result = output.mutable_data();
            {
                py::gil_scoped_release release;
                timing = self.ProfileApply(charge, result, charge.size());
            }
            py::dict phases;
            phases["scatter_s"] = timing.scatter;
            phases["forward_s"] = timing.forward;
            phases["product_s"] = timing.product;
            phases["inverse_s"] = timing.inverse;
            phases["gather_s"] = timing.gather;
            return py::make_tuple(output, phases);
        });
#endif
    py::class_<RadHACApKChargeGram, std::shared_ptr<RadHACApKChargeGram>>(m, "_ChargeGramHMatrix")
#ifdef RADIA_BLAS_MKL
        .def("_configure_lattice_fft", &RadHACApKChargeGram::ConfigureLatticeFft)
#endif
        .def("set_image_rotations",
             [](RadHACApKChargeGram& self, F64Array angles_a) {
                 self.SetImageRotations(to_1d_vector<double>(angles_a, "image_rot_angle"));
             },
             py::arg("image_rot_angle"),
             "Attach a rotation angle about +z (radians) to each image mask, turning the mirror image method "
             "into a CYCLIC (N-fold) reduction: one machine sector reproduces the whole ring.  Empty clears "
             "them.  Must be called before the H-matrix build.  The list must be closed under inversion with "
             "matching signs (pass the complete cyclic group, theta_k = 2*pi*k/N for k = 1..N-1); alternating "
             "N/S poles ride image_signs as (-1)^k.")
        .def("build_hmatrix",
             [](RadHACApKChargeGram& self, double eps, int leaf, double eta,
                int max_rank) {
                 if (max_rank <= 0)
                     throw std::invalid_argument("max_rank must be positive");
                 py::gil_scoped_release release;
                 RadHACApKParams params;
                 params.aca_eps = eps;
                 params.leaf_size = leaf;
                 params.eta = eta;
                 params.max_rank = max_rank;
                 params.print_level = 0;
                 if (!self.BuildHMatrix(params))
                     throw std::runtime_error("charge Gram H-matrix build failed");
             },
             py::arg("eps") = 1e-12, py::arg("leaf") = 64,
             py::arg("eta") = 2.0, py::arg("max_rank") = 200,
             "Build the H-matrix of a gram constructed with build=False.  Used when the image rotations "
             "must be attached between construction and fill, or when RT2 needs a higher ACA rank cap.")
        .def(py::init([](F64Array centroids_a, F64Array measures_a,
                         F64Array self_energy_a, double eps, int leaf, double eta) {
                 auto centroids = to_1d_vector<double>(centroids_a, "centroids");
                 auto measures = to_1d_vector<double>(measures_a, "measures");
                 auto self_energy = to_1d_vector<double>(self_energy_a, "self_energy");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(centroids), std::move(measures), std::move(self_energy)); },
                     eps, leaf, eta, true, "charge Gram H-matrix build failed");
             }),
             py::arg("centroids"), py::arg("measures"), py::arg("self_energy"),
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0,
             "Build the n_charge x n_charge Coulomb Gram G as a HACApK H-matrix over the charge "
             "centroids (G[a!=b] = meas_a meas_b/(4pi r), G[a][a] = self_energy[a]).")
        .def_static("from_sampled_laplace",
             [](F64Array points_a, F64Array weights_a, double kernel_epsilon,
                double eps, int leaf, double eta, bool build) {
                 auto points = to_1d_vector<double>(points_a, "points");
                 auto weights = to_1d_vector<double>(weights_a, "weights");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(points), std::move(weights), kernel_epsilon); },
                     eps, leaf, eta, build,
                     "sampled Laplace Gram H-matrix build failed");
             },
             py::arg("points"), py::arg("weights"), py::arg("kernel_epsilon"),
             py::arg("eps") = 1e-11, py::arg("leaf") = 64,
             py::arg("eta") = 2.0, py::arg("build") = true,
             "Build a stable regularized sampled Laplace HACApK Gram.  Hybrid cross-only "
             "composition is implemented by reduced diagonal correction, not by placing "
             "partition zeros inside ACA.  Component CSR maps are configured separately.")
        .def_static("from_sampled_planar_log",
             [](F64Array points_a, F64Array weights_a, double kernel_epsilon,
                double reference_length, double eps, int leaf, double eta, bool build) {
                 auto points = to_1d_vector<double>(points_a, "points");
                 auto weights = to_1d_vector<double>(weights_a, "weights");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(points), std::move(weights), kernel_epsilon,
                         reference_length); },
                     eps, leaf, eta, build,
                     "sampled planar-log Gram H-matrix build failed");
             },
             py::arg("points"), py::arg("weights"), py::arg("kernel_epsilon"),
             py::arg("reference_length") = 1.0,
             py::arg("eps") = 1e-11, py::arg("leaf") = 64,
             py::arg("eta") = 2.0, py::arg("build") = true,
             "Build a regularized sampled planar -log(r/L)/(2*pi) HACApK Gram.  "
             "The exact planar volume diagonal is supplied by reduced correction.")
        .def(py::init([](F64Array cell_verts_a, F64Array face_verts_a,
                         int n_el, double eps, int leaf, double eta, double near_factor,
                         I32Array image_masks_a, F64Array image_signs_a, bool build,
                         int far_quad) {
                 auto cell_verts = to_1d_vector<double>(cell_verts_a, "cell_verts");
                 auto face_verts = to_1d_vector<double>(face_verts_a, "face_verts");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 // build=False leaves the H-matrix UNBUILT: only the geometry (outer quadrature, centroids,
                 // sizes) is set up in the ctor, so .entry() works as a cheap analytic ENTRY ORACLE while
                 // .matvec() is unavailable (would raise).  The Gauss near-correction uses this to sample
                 // exact analytic near entries WITHOUT paying the full O(N log N) analytic H-matrix build.
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_verts), std::move(face_verts), n_el, near_factor,
                         std::move(image_masks), std::move(image_signs), far_quad); },
                     eps, leaf, eta, build, "analytic charge Gram H-matrix build failed");
             }),
             py::arg("cell_verts"), py::arg("face_verts"), py::arg("n_el"),
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0, py::arg("near_factor") = 1e30,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("build") = true, py::arg("far_quad") = 0,
             "ANALYTIC mode (M2b): build the EXACT charge Gram as a HACApK H-matrix from per-charge "
             "geometry (cell_verts [n_el*12] tets, face_verts [n_bf*9] triangles). Entry = analytic "
             "PhiTet/TriPotential inner x outer quadrature (matches the independent analytic reference). "
             "near_factor (default 1e30 = all-analytic) gives the NEAR/FAR build speedup. far_quad selects the "
             "FAR evaluation: 0 = centroid-monopole (O((size/r)^2), slightly breaks symmetry); >0 = a low-order "
             "double-quadrature of 1/r (degree-2 4-pt tet / 3-pt tri, O((size/r)^4)) that reproduces the "
             "all-analytic Gram at ~monopole cost -- the precision-preserving build speedup (use near_factor~2 "
             "+ far_quad=4). build=False skips BuildHMatrix -> a geometry-only ENTRY ORACLE (.entry() only).")
        .def(py::init([](F64Array cell_tris_a, I32Array cell_troff_a,
                         F64Array cell_cent_a, F64Array cell_meas_a,
                         F64Array face_tris_a, I32Array face_troff_a,
                         F64Array face_cent_a, F64Array face_meas_a,
                         int n_el, double eps, int leaf, double eta, double near_factor,
                         I32Array image_masks_a, F64Array image_signs_a, int far_quad) {
                 auto cell_tris = to_1d_vector<double>(cell_tris_a, "cell_tris");
                 auto cell_troff = to_1d_vector<int>(cell_troff_a, "cell_troff");
                 auto cell_cent = to_1d_vector<double>(cell_cent_a, "cell_cent");
                 auto cell_meas = to_1d_vector<double>(cell_meas_a, "cell_meas");
                 auto face_tris = to_1d_vector<double>(face_tris_a, "face_tris");
                 auto face_troff = to_1d_vector<int>(face_troff_a, "face_troff");
                 auto face_cent = to_1d_vector<double>(face_cent_a, "face_cent");
                 auto face_meas = to_1d_vector<double>(face_meas_a, "face_meas");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_tris), std::move(cell_troff),
                         std::move(cell_cent), std::move(cell_meas),
                         std::move(face_tris), std::move(face_troff),
                         std::move(face_cent), std::move(face_meas), n_el, near_factor,
                         std::move(image_masks), std::move(image_signs), far_quad); },
                     eps, leaf, eta, true, "polytope charge Gram H-matrix build failed");
             }),
             py::arg("cell_tris"), py::arg("cell_troff"), py::arg("cell_cent"), py::arg("cell_meas"),
             py::arg("face_tris"), py::arg("face_troff"), py::arg("face_cent"), py::arg("face_meas"),
             py::arg("n_el"), py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0,
             py::arg("near_factor") = 1e30,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("far_quad") = 0,
             "POLYTOPE mode (hex/wedge cells + quad faces): the EXACT analytic charge Gram for any "
             "flat-faced convex cell, the triangulation supplied from Python.  cell_tris is a flat "
             "triangle soup (9 doubles/tri) of all cells' convex-hull triangles, cell_troff [n_el+1] the "
             "CSR offsets (in triangles), cell_cent [n_el*3] the vertex-mean centroid (fan apex + outward "
             "normal ref), cell_meas [n_el] the cell volume; face_tris/face_troff/face_cent/face_meas the "
             "boundary faces' sub-triangles (quad->2).  Entry = divergence-theorem polytope potential x "
             "centroid-fan / Dunavant outer quadrature (matches the independent analytic polytope reference). "
             "near_factor (default 1e30 = all-analytic); pass ~2 for the NEAR/FAR build speedup. far_quad>0 "
             "uses the precision-preserving low-order double-quad far (degree-2 on the sub-tets/sub-tris).")
        .def(py::init([](F64Array cell_curved_nodes_a, I32Array cell_subtet_off_a,
                         F64Array cell_cent_a, F64Array cell_meas_a,
                         F64Array face_curved_nodes_a, I32Array face_subtri_off_a,
                         F64Array face_cent_a, F64Array face_meas_a,
                         F64Array ref_tet_pts_a, F64Array ref_tet_w_a,
                         F64Array ref_tri_pts_a, F64Array ref_tri_w_a,
                         F64Array curve_gl_a, F64Array curve_gw_a, int n_el,
                         double eps, int leaf, double eta) {
                 auto cell_curved_nodes = to_1d_vector<double>(cell_curved_nodes_a, "cell_curved_nodes");
                 auto cell_subtet_off = to_1d_vector<int>(cell_subtet_off_a, "cell_subtet_off");
                 auto cell_cent = to_1d_vector<double>(cell_cent_a, "cell_cent");
                 auto cell_meas = to_1d_vector<double>(cell_meas_a, "cell_meas");
                 auto face_curved_nodes = to_1d_vector<double>(face_curved_nodes_a, "face_curved_nodes");
                 auto face_subtri_off = to_1d_vector<int>(face_subtri_off_a, "face_subtri_off");
                 auto face_cent = to_1d_vector<double>(face_cent_a, "face_cent");
                 auto face_meas = to_1d_vector<double>(face_meas_a, "face_meas");
                 auto ref_tet_pts = to_1d_vector<double>(ref_tet_pts_a, "ref_tet_pts");
                 auto ref_tet_w = to_1d_vector<double>(ref_tet_w_a, "ref_tet_w");
                 auto ref_tri_pts = to_1d_vector<double>(ref_tri_pts_a, "ref_tri_pts");
                 auto ref_tri_w = to_1d_vector<double>(ref_tri_w_a, "ref_tri_w");
                 auto curve_gl = to_1d_vector<double>(curve_gl_a, "curve_gl");
                 auto curve_gw = to_1d_vector<double>(curve_gw_a, "curve_gw");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_curved_nodes), std::move(cell_subtet_off),
                         std::move(cell_cent), std::move(cell_meas),
                         std::move(face_curved_nodes), std::move(face_subtri_off),
                         std::move(face_cent), std::move(face_meas),
                         std::move(ref_tet_pts), std::move(ref_tet_w),
                         std::move(ref_tri_pts), std::move(ref_tri_w),
                         std::move(curve_gl), std::move(curve_gw), n_el); },
                     eps, leaf, eta, true, "curved polytope charge Gram H-matrix build failed");
             }),
             py::arg("cell_curved_nodes"), py::arg("cell_subtet_off"), py::arg("cell_cent"), py::arg("cell_meas"),
             py::arg("face_curved_nodes"), py::arg("face_subtri_off"), py::arg("face_cent"), py::arg("face_meas"),
             py::arg("ref_tet_pts"), py::arg("ref_tet_w"), py::arg("ref_tri_pts"), py::arg("ref_tri_w"),
             py::arg("curve_gl"), py::arg("curve_gw"), py::arg("n_el"),
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0,
             "CURVED POLYTOPE mode (curved hex/wedge): FULLY curved -- curved CELL volume charge (sub-tets, "
             "CurvedTetPotential) + curved FACE surface charge (sub-tris, CurvedTriPotential). The cell volume "
             "charge is DOMINANT for the demag (the lowest-order curved charge cannot represent uniform M exactly -> div M != 0). "
             "cell_curved_nodes [n_cell_subtet*30] + cell_subtet_off [n_cell+1]; face_curved_nodes "
             "[n_bf_subtri*18] + face_subtri_off [n_bf+1]; ref_tet_pts/w + ref_tri_pts/w the outer quads; "
             "curve_gl/gw the inner Duffy rule. Both reuse the golden curved-tet/tri kernels.")
        .def(py::init([](F64Array cell_verts_a, F64Array face_verts_a, int n_el,
                         I32Array charge_host_a, I32Array charge_kind_a, I32Array charge_expo_a,
                         F64Array ref_tet_pts_a, F64Array ref_tet_w_a,
                         F64Array ref_tri_pts_a, F64Array ref_tri_w_a,
                         F64Array ref_tet_pts_lo_a, F64Array ref_tet_w_lo_a,
                         F64Array ref_tri_pts_lo_a, F64Array ref_tri_w_lo_a,
                         double ho_far_factor,
                         F64Array ref_tet_pts_in_a, F64Array ref_tet_w_in_a,
                         F64Array ref_tri_pts_in_a, F64Array ref_tri_w_in_a,
                         I32Array image_masks_a, F64Array image_signs_a,
                         double eps, int leaf, double eta, bool build) {
                 auto cell_verts = to_1d_vector<double>(cell_verts_a, "cell_verts");
                 auto face_verts = to_1d_vector<double>(face_verts_a, "face_verts");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto charge_kind = to_1d_vector<int>(charge_kind_a, "charge_kind");
                 auto charge_expo = to_1d_vector<int>(charge_expo_a, "charge_expo");
                 auto ref_tet_pts = to_1d_vector<double>(ref_tet_pts_a, "ref_tet_pts");
                 auto ref_tet_w = to_1d_vector<double>(ref_tet_w_a, "ref_tet_w");
                 auto ref_tri_pts = to_1d_vector<double>(ref_tri_pts_a, "ref_tri_pts");
                 auto ref_tri_w = to_1d_vector<double>(ref_tri_w_a, "ref_tri_w");
                 auto ref_tet_pts_lo = to_1d_vector<double>(ref_tet_pts_lo_a, "ref_tet_pts_lo");
                 auto ref_tet_w_lo = to_1d_vector<double>(ref_tet_w_lo_a, "ref_tet_w_lo");
                 auto ref_tri_pts_lo = to_1d_vector<double>(ref_tri_pts_lo_a, "ref_tri_pts_lo");
                 auto ref_tri_w_lo = to_1d_vector<double>(ref_tri_w_lo_a, "ref_tri_w_lo");
                 auto ref_tet_pts_in = to_1d_vector<double>(ref_tet_pts_in_a, "ref_tet_pts_in");
                 auto ref_tet_w_in = to_1d_vector<double>(ref_tet_w_in_a, "ref_tet_w_in");
                 auto ref_tri_pts_in = to_1d_vector<double>(ref_tri_pts_in_a, "ref_tri_pts_in");
                 auto ref_tri_w_in = to_1d_vector<double>(ref_tri_w_in_a, "ref_tri_w_in");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 // build=False -> geometry-only ENTRY ORACLE (.entry() only): the high-order Gauss near
                 // correction samples exact analytic high-order entries WITHOUT the full H-matrix build.
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_verts), std::move(face_verts), n_el,
                         std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
                         std::move(ref_tet_pts), std::move(ref_tet_w),
                         std::move(ref_tri_pts), std::move(ref_tri_w),
                         std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
                         std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
                         std::move(ref_tet_pts_in), std::move(ref_tet_w_in),
                         std::move(ref_tri_pts_in), std::move(ref_tri_w_in),
                         std::move(image_masks), std::move(image_signs)); },
                     eps, leaf, eta, build, "high-order charge Gram H-matrix build failed");
             }),
             py::arg("cell_verts"), py::arg("face_verts"), py::arg("n_el"),
             py::arg("charge_host"), py::arg("charge_kind"), py::arg("charge_expo"),
             py::arg("ref_tet_pts"), py::arg("ref_tet_w"), py::arg("ref_tri_pts"), py::arg("ref_tri_w"),
             py::arg("ref_tet_pts_lo") = F64Array(0), py::arg("ref_tet_w_lo") = F64Array(0),
             py::arg("ref_tri_pts_lo") = F64Array(0), py::arg("ref_tri_w_lo") = F64Array(0),
             py::arg("ho_far_factor") = 1e30,
             py::arg("ref_tet_pts_in") = F64Array(0), py::arg("ref_tet_w_in") = F64Array(0),
             py::arg("ref_tri_pts_in") = F64Array(0), py::arg("ref_tri_w_in") = F64Array(0),
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0, py::arg("build") = true,
             "HIGH-ORDER (order-p) mode: POLYNOMIAL charges (monomial basis per host). charge_host[c]/"
             "charge_kind[c] (0=cell,1=face)/charge_expo[3c] define each charge; ref_tet_pts[nqt*3]/ref_tet_w "
             "(sum 1/6) + ref_tri_pts[nqr*2]/ref_tri_w (sum 1/2) are the reference Gauss-Duffy rules. Entry = "
             "monomial-weighted outer quad x the subtraction inner potential (matches the independent high-order analytic reference). "
             "ref_*_lo + ho_far_factor (<inf) enable the accuracy-preserving NEAR/FAR adaptive quadrature: far "
             "pairs (|c_a-c_b| > ho_far_factor*(size_a+size_b)) use the cheap LOW-quad plain double-Gauss.")
        .def_static("from_local_polynomials",
             [](F64Array cell_verts_a, int n_el,
                I32Array charge_host_a,
                F64Array polynomial_coefficients_a,
                I32Array polynomial_exponents_a,
                F64Array ref_tet_pts_a, F64Array ref_tet_w_a,
                double eps, int leaf, double eta, bool build) {
                 auto cell_verts = to_1d_vector<double>(cell_verts_a, "cell_verts");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto polynomial_coefficients = to_1d_vector<double>(
                     polynomial_coefficients_a, "polynomial_coefficients");
                 auto polynomial_exponents = to_1d_vector<int>(
                     polynomial_exponents_a, "polynomial_exponents");
                 auto ref_tet_pts = to_1d_vector<double>(ref_tet_pts_a, "ref_tet_pts");
                 auto ref_tet_w = to_1d_vector<double>(ref_tet_w_a, "ref_tet_w");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_verts), n_el, std::move(charge_host),
                         std::move(polynomial_coefficients),
                         std::move(polynomial_exponents),
                         std::move(ref_tet_pts), std::move(ref_tet_w)); },
                     eps, leaf, eta, build,
                     "HCurl local-polynomial Gram H-matrix build failed");
             },
             py::arg("cell_verts"), py::arg("n_el"), py::arg("charge_host"),
             py::arg("polynomial_coefficients"), py::arg("polynomial_exponents"),
             py::arg("ref_tet_pts"), py::arg("ref_tet_w"),
             py::arg("eps") = 1e-6, py::arg("leaf") = 32,
             py::arg("eta") = 2.0, py::arg("build") = true,
             "Create an HCurl local-polynomial Gram: each HACApK scalar charge is an arbitrary "
             "reference-polynomial combination through degree 18.  The intended caller "
             "rank-reveals the three retained-current blocks per sub-tet while preserving "
             "stable original component polynomials, "
             "then applies the final vector Gram as sum_c B_c^T G B_c without materializing it.")
        .def(py::init([](F64Array cell_nodes_a, F64Array face_nodes_a,
                         I32Array cell_vertices_a, I32Array face_vertices_a,
                         int n_el, int curve_order,
                         I32Array charge_host_a, I32Array charge_kind_a, I32Array charge_expo_a,
                         F64Array ref_tet_pts_a, F64Array ref_tet_w_a,
                         F64Array ref_tri_pts_a, F64Array ref_tri_w_a,
                         F64Array curve_gl_a, F64Array curve_gw_a,
                         F64Array ref_tet_pts_lo_a, F64Array ref_tet_w_lo_a,
                         F64Array ref_tri_pts_lo_a, F64Array ref_tri_w_lo_a,
                         double ho_far_factor,
                         I32Array image_masks_a, F64Array image_signs_a,
                         bool reference_density,
                         double eps, int leaf, double eta, bool build) {
                 auto cell_nodes = to_1d_vector<double>(cell_nodes_a, "cell_nodes");
                 auto face_nodes = to_1d_vector<double>(face_nodes_a, "face_nodes");
                 auto cell_vertices = to_1d_vector<int>(cell_vertices_a, "cell_vertices");
                 auto face_vertices = to_1d_vector<int>(face_vertices_a, "face_vertices");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto charge_kind = to_1d_vector<int>(charge_kind_a, "charge_kind");
                 auto charge_expo = to_1d_vector<int>(charge_expo_a, "charge_expo");
                 auto ref_tet_pts = to_1d_vector<double>(ref_tet_pts_a, "ref_tet_pts");
                 auto ref_tet_w = to_1d_vector<double>(ref_tet_w_a, "ref_tet_w");
                 auto ref_tri_pts = to_1d_vector<double>(ref_tri_pts_a, "ref_tri_pts");
                 auto ref_tri_w = to_1d_vector<double>(ref_tri_w_a, "ref_tri_w");
                 auto curve_gl = to_1d_vector<double>(curve_gl_a, "curve_gl");
                 auto curve_gw = to_1d_vector<double>(curve_gw_a, "curve_gw");
                 auto ref_tet_pts_lo = to_1d_vector<double>(ref_tet_pts_lo_a, "ref_tet_pts_lo");
                 auto ref_tet_w_lo = to_1d_vector<double>(ref_tet_w_lo_a, "ref_tet_w_lo");
                 auto ref_tri_pts_lo = to_1d_vector<double>(ref_tri_pts_lo_a, "ref_tri_pts_lo");
                 auto ref_tri_w_lo = to_1d_vector<double>(ref_tri_w_lo_a, "ref_tri_w_lo");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(cell_nodes), std::move(face_nodes),
                         std::move(cell_vertices), std::move(face_vertices), n_el, curve_order,
                         std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
                         std::move(ref_tet_pts), std::move(ref_tet_w),
                         std::move(ref_tri_pts), std::move(ref_tri_w),
                         std::move(curve_gl), std::move(curve_gw),
                         std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
                         std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
                         std::move(image_masks), std::move(image_signs), reference_density); },
                     eps, leaf, eta, build, "curved charge Gram H-matrix build failed");
             }),
             py::arg("cell_nodes"), py::arg("face_nodes"),
             py::arg("cell_vertices"), py::arg("face_vertices"),
             py::arg("n_el"), py::arg("curve_order"),
             py::arg("charge_host"), py::arg("charge_kind"), py::arg("charge_expo"),
             py::arg("ref_tet_pts"), py::arg("ref_tet_w"), py::arg("ref_tri_pts"), py::arg("ref_tri_w"),
             py::arg("curve_gl"), py::arg("curve_gw"),
             py::arg("ref_tet_pts_lo") = F64Array(0), py::arg("ref_tet_w_lo") = F64Array(0),
             py::arg("ref_tri_pts_lo") = F64Array(0), py::arg("ref_tri_w_lo") = F64Array(0),
             py::arg("ho_far_factor") = 1e30,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("reference_density") = false,
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0, py::arg("build") = true,
             "CURVED HIGH-ORDER (isoparametric P2) mode: monomial charges on a mesh.Curve(2) geometry. "
             "cell_nodes [n_el*30] (10 P2 nodes/tet), face_nodes [n_bf*18] (6 P2 nodes/tri); "
             "cell_vertices/face_vertices identify touching hosts for singular Duffy quadrature. "
             "Outer quad = curved P2 map + curved measure; near inner = curved Duffy (curve_gl/gw = nq-pt "
             "Gauss-Legendre on [0,1]); ref_*_lo + ho_far_factor enable curved low-order far pairs. "
             "reference_density=True omits curved area/volume measures from both integrals for quantities "
             "such as K=J*|det(dX/dxi)| whose physical measure is already folded into the coefficients.")
        .def(py::init([](F64Array hex_cell_nodes_a, F64Array quad_face_nodes_a,
                         int n_el, int n_bf,
                         I32Array charge_host_a, I32Array charge_kind_a, I32Array charge_expo_a,
                         F64Array sym_tet_pts_a, F64Array sym_tet_w_a,
                         F64Array sym_tri_pts_a, F64Array sym_tri_w_a,
                         F64Array gl_out_a, F64Array gw_out_a,
                         F64Array gl_in_a, F64Array gw_in_a,
                         F64Array far_tet_pts_a, F64Array far_tet_w_a,
                         F64Array far_tri_pts_a, F64Array far_tri_w_a,
                         double near_grade, double far_inner_factor,
                         I32Array image_masks_a, F64Array image_signs_a,
                         double eps, int leaf, double eta, bool build,
                         F64Array gl_near_a, F64Array gw_near_a, bool near_inner_exact,
                         F64Array gl_in_self_a, F64Array gw_in_self_a,
                         F64Array gl_pair_a, F64Array gw_pair_a,
                         F64Array gl_pair_affine_a, F64Array gw_pair_affine_a, I32Array host_types_a,
                         F64Array gl_near_cell_a, F64Array gw_near_cell_a, double inner_switch,
                         F64Array far_level_rows_a, F64Array far_level_ratios_a,
                         F64Array gl_tangent_a, F64Array gw_tangent_a) {
                 auto hex_cell_nodes = to_1d_vector<double>(hex_cell_nodes_a, "hex_cell_nodes");
                 auto quad_face_nodes = to_1d_vector<double>(quad_face_nodes_a, "quad_face_nodes");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto charge_kind = to_1d_vector<int>(charge_kind_a, "charge_kind");
                 auto charge_expo = to_1d_vector<int>(charge_expo_a, "charge_expo");
                 auto sym_tet_pts = to_1d_vector<double>(sym_tet_pts_a, "sym_tet_pts");
                 auto sym_tet_w = to_1d_vector<double>(sym_tet_w_a, "sym_tet_w");
                 auto sym_tri_pts = to_1d_vector<double>(sym_tri_pts_a, "sym_tri_pts");
                 auto sym_tri_w = to_1d_vector<double>(sym_tri_w_a, "sym_tri_w");
                 auto gl_out = to_1d_vector<double>(gl_out_a, "gl_out");
                 auto gw_out = to_1d_vector<double>(gw_out_a, "gw_out");
                 auto gl_in = to_1d_vector<double>(gl_in_a, "gl_in");
                 auto gw_in = to_1d_vector<double>(gw_in_a, "gw_in");
                 auto far_tet_pts = to_1d_vector<double>(far_tet_pts_a, "far_tet_pts");
                 auto far_tet_w = to_1d_vector<double>(far_tet_w_a, "far_tet_w");
                 auto far_tri_pts = to_1d_vector<double>(far_tri_pts_a, "far_tri_pts");
                 auto far_tri_w = to_1d_vector<double>(far_tri_w_a, "far_tri_w");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 auto gl_near = to_1d_vector<double>(gl_near_a, "gl_near");
                 auto gw_near = to_1d_vector<double>(gw_near_a, "gw_near");
                 auto gl_in_self = to_1d_vector<double>(gl_in_self_a, "gl_in_self");
                 auto gw_in_self = to_1d_vector<double>(gw_in_self_a, "gw_in_self");
                 auto gl_pair = to_1d_vector<double>(gl_pair_a, "gl_pair");
                 auto gw_pair = to_1d_vector<double>(gw_pair_a, "gw_pair");
                 auto gl_pair_affine = to_1d_vector<double>(gl_pair_affine_a, "gl_pair_affine");
                 auto gw_pair_affine = to_1d_vector<double>(gw_pair_affine_a, "gw_pair_affine");
                 auto host_types = to_1d_vector<int>(host_types_a, "host_types");
                 auto gl_near_cell = to_1d_vector<double>(gl_near_cell_a, "gl_near_cell");
                 auto gw_near_cell = to_1d_vector<double>(gw_near_cell_a, "gw_near_cell");
                 auto far_level_rows = to_1d_vector<double>(far_level_rows_a, "far_level_rows");
                 auto far_level_ratios = to_1d_vector<double>(far_level_ratios_a, "far_level_ratios");
                 auto gl_tangent = to_1d_vector<double>(gl_tangent_a, "gl_tangent");
                 auto gw_tangent = to_1d_vector<double>(gw_tangent_a, "gw_tangent");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(hex_cell_nodes), std::move(quad_face_nodes), n_el, n_bf,
                         std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
                         std::move(sym_tet_pts), std::move(sym_tet_w),
                         std::move(sym_tri_pts), std::move(sym_tri_w),
                         std::move(gl_out), std::move(gw_out),
                         std::move(gl_in), std::move(gw_in),
                         std::move(far_tet_pts), std::move(far_tet_w),
                         std::move(far_tri_pts), std::move(far_tri_w),
                         near_grade, far_inner_factor,
                         std::move(image_masks), std::move(image_signs),
                         std::move(gl_near), std::move(gw_near), near_inner_exact,
                         std::move(gl_in_self), std::move(gw_in_self),
                         std::move(gl_pair), std::move(gw_pair),
                         std::move(gl_pair_affine), std::move(gw_pair_affine), std::move(host_types),
                         std::move(gl_near_cell), std::move(gw_near_cell), inner_switch,
                         std::move(far_level_rows), std::move(far_level_ratios),
                         std::move(gl_tangent), std::move(gw_tangent)); },
                     eps, leaf, eta, build, "hex BDM1/BDM2 charge Gram H-matrix build failed");
             }),
             py::arg("hex_cell_nodes"), py::arg("quad_face_nodes"), py::arg("n_el"), py::arg("n_bf"),
             py::arg("charge_host"), py::arg("charge_kind"), py::arg("charge_expo"),
             py::arg("sym_tet_pts"), py::arg("sym_tet_w"), py::arg("sym_tri_pts"), py::arg("sym_tri_w"),
             py::arg("gl_out"), py::arg("gw_out"), py::arg("gl_in"), py::arg("gw_in"),
             py::arg("far_tet_pts"), py::arg("far_tet_w"), py::arg("far_tri_pts"), py::arg("far_tri_w"),
             py::arg("near_grade") = 1.5, py::arg("far_inner_factor") = 1.5,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("eps") = 1e-4, py::arg("leaf") = 32, py::arg("eta") = 2.0, py::arg("build") = true,
             py::arg("gl_near") = F64Array(0), py::arg("gw_near") = F64Array(0),
             py::arg("near_inner_exact") = true,
             py::arg("gl_in_self") = F64Array(0), py::arg("gw_in_self") = F64Array(0),
             py::arg("gl_pair") = F64Array(0), py::arg("gw_pair") = F64Array(0),
             py::arg("gl_pair_affine") = F64Array(0), py::arg("gw_pair_affine") = F64Array(0),
             py::arg("host_types") = I32Array(0),
             py::arg("gl_near_cell") = F64Array(0), py::arg("gw_near_cell") = F64Array(0), py::arg("inner_switch") = 0.0,
             py::arg("far_level_rows") = F64Array(0), py::arg("far_level_ratios") = F64Array(0),
             py::arg("gl_tangent") = F64Array(0), py::arg("gw_tangent") = F64Array(0),
             "HEX BDM1/BDM2 mode: Q1/Q2 monomial charges (8/27 per hex volume + 4/9 per quad-face) on the DIRECT Q2 "
             "isoparametric geometry -- hex_cell_nodes [n_el*81] = 27-node lattice, quad_face_nodes "
             "[n_bf*27] = 9-node lattice, both from GetTrafo at the reference lattice, so ONE path covers "
             "flat AND curved (mesh.Curve(2)) hexes.  Quadrature = the numpy-validated eig<=1 scheme: "
             "flat affine self/near host pairs use exact analytic source moments; smooth far host pairs use "
             "a reflection-invariant whole-cube/quad tensor product that avoids degree-six moment recurrences; "
             "near sub pairs -> both-domains-graded Duffy (gl_out/gl_in 1D rules); far -> the regular "
             "symmetric rules (sym_* = Keast-15/Dunavant-7) + cheap far inner (far_*); the radial "
             "near/self inner fires only within far_inner_factor*size of a source sub (per outer point).  "
             "The H-matrix build is SYMMETRIC-FILL: strictly-lower leaves are skipped (all applies route "
             "through ApplySymmetric; plain matvec/matvec_transpose are routed to it).")
        .def(py::init([](F64Array wedge_cell_nodes_a, F64Array face_nodes_a,
                         I32Array face_type_a, int n_el, int n_bf,
                         I32Array charge_host_a, I32Array charge_kind_a, I32Array charge_expo_a,
                         F64Array sym_tet_pts_a, F64Array sym_tet_w_a,
                         F64Array sym_tri_pts_a, F64Array sym_tri_w_a,
                         F64Array field_tri_pts_a, F64Array field_tri_w_a,
                         F64Array gl_out_a, F64Array gw_out_a,
                         F64Array gl_in_a, F64Array gw_in_a,
                         F64Array far_tet_pts_a, F64Array far_tet_w_a,
                         F64Array far_tri_pts_a, F64Array far_tri_w_a,
                         double near_grade, double far_inner_factor,
                         I32Array image_masks_a, F64Array image_signs_a,
                         double eps, int leaf, double eta, bool build) {
                 auto wedge_cell_nodes = to_1d_vector<double>(wedge_cell_nodes_a, "wedge_cell_nodes");
                 auto face_nodes = to_1d_vector<double>(face_nodes_a, "face_nodes");
                 auto face_type = to_1d_vector<int>(face_type_a, "face_type");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto charge_kind = to_1d_vector<int>(charge_kind_a, "charge_kind");
                 auto charge_expo = to_1d_vector<int>(charge_expo_a, "charge_expo");
                 auto sym_tet_pts = to_1d_vector<double>(sym_tet_pts_a, "sym_tet_pts");
                 auto sym_tet_w = to_1d_vector<double>(sym_tet_w_a, "sym_tet_w");
                 auto sym_tri_pts = to_1d_vector<double>(sym_tri_pts_a, "sym_tri_pts");
                 auto sym_tri_w = to_1d_vector<double>(sym_tri_w_a, "sym_tri_w");
                 auto field_tri_pts = to_1d_vector<double>(field_tri_pts_a, "field_tri_pts");
                 auto field_tri_w = to_1d_vector<double>(field_tri_w_a, "field_tri_w");
                 auto gl_out = to_1d_vector<double>(gl_out_a, "gl_out");
                 auto gw_out = to_1d_vector<double>(gw_out_a, "gw_out");
                 auto gl_in = to_1d_vector<double>(gl_in_a, "gl_in");
                 auto gw_in = to_1d_vector<double>(gw_in_a, "gw_in");
                 auto far_tet_pts = to_1d_vector<double>(far_tet_pts_a, "far_tet_pts");
                 auto far_tet_w = to_1d_vector<double>(far_tet_w_a, "far_tet_w");
                 auto far_tri_pts = to_1d_vector<double>(far_tri_pts_a, "far_tri_pts");
                 auto far_tri_w = to_1d_vector<double>(far_tri_w_a, "far_tri_w");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         std::move(wedge_cell_nodes), std::move(face_nodes), std::move(face_type), n_el, n_bf,
                         std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
                         std::move(sym_tet_pts), std::move(sym_tet_w),
                         std::move(sym_tri_pts), std::move(sym_tri_w),
                         std::move(field_tri_pts), std::move(field_tri_w),
                         std::move(gl_out), std::move(gw_out),
                         std::move(gl_in), std::move(gw_in),
                         std::move(far_tet_pts), std::move(far_tet_w),
                         std::move(far_tri_pts), std::move(far_tri_w),
                         near_grade, far_inner_factor,
                         std::move(image_masks), std::move(image_signs)); },
                     eps, leaf, eta, build, "wedge BDM1/BDM2 charge Gram H-matrix build failed");
             }),
             py::arg("wedge_cell_nodes"), py::arg("face_nodes"), py::arg("face_type"),
             py::arg("n_el"), py::arg("n_bf"),
             py::arg("charge_host"), py::arg("charge_kind"), py::arg("charge_expo"),
             py::arg("sym_tet_pts"), py::arg("sym_tet_w"), py::arg("sym_tri_pts"), py::arg("sym_tri_w"),
             py::arg("field_tri_pts"), py::arg("field_tri_w"),
             py::arg("gl_out"), py::arg("gw_out"), py::arg("gl_in"), py::arg("gw_in"),
             py::arg("far_tet_pts"), py::arg("far_tet_w"), py::arg("far_tri_pts"), py::arg("far_tri_w"),
             py::arg("near_grade") = 0.6, py::arg("far_inner_factor") = 1.5,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("eps") = 1e-12, py::arg("leaf") = 64, py::arg("eta") = 2.0, py::arg("build") = true,
             "WEDGE (PRISM) BDM1/BDM2 mode: tri-Pp by z-Pp volume charges (6/18 per prism) + SurfaceL2 "
             "face charges (tri P1/P2 3/6, quad Q1/Q2 4/9) on the direct 18-node tri-P2(x)z-P2 "
             "(wedge_cell_nodes [n_el*54]) + mixed-face "
             "(face_nodes [n_bf*27] 9-node slots, a tri fills the first 6; face_type [n_bf] 0=tri/1=quad) "
             "isoparametric geometry via GetTrafo -> ONE path flat + curved.  Quadrature = the hex-mode "
             "both-domains-graded Duffy scheme on the 3-sub-tet / mixed 1-2 sub-tri decomposition "
             "(numpy de-risk eig(M^-1 N) in [0,1]: 0.989 @ n=2, 0.997 @ n=3; demag_z ~ 1/3).  Shares the "
             "hex block memo / symmetric-fill build; the golden hex path is byte-for-byte untouched.")
        .def(py::init([](int dim2, int geometry_order, F64Array cell_map_a, I32Array cell_type_a,
                         F64Array edge_map_a, int n_el, int n_be,
                         I32Array charge_host_a, I32Array charge_kind_a,
                         I32Array charge_expo_a,
                         F64Array sym_tri_pts_a, F64Array sym_tri_w_a,
                         F64Array gl_quad_a, F64Array gw_quad_a,
                         F64Array gl_edge_a, F64Array gw_edge_a,
                         F64Array gl_in_a, F64Array gw_in_a,
                         F64Array far_tri_pts_a, F64Array far_tri_w_a,
                         double near_grade, double far_inner_factor,
                         I32Array image_masks_a, F64Array image_signs_a,
                         double eps, int leaf, double eta, bool build) {
                 auto cell_map = to_1d_vector<double>(cell_map_a, "cell_map");
                 auto cell_type = to_1d_vector<int>(cell_type_a, "cell_type");
                 auto edge_map = to_1d_vector<double>(edge_map_a, "edge_map");
                 auto charge_host = to_1d_vector<int>(charge_host_a, "charge_host");
                 auto charge_kind = to_1d_vector<int>(charge_kind_a, "charge_kind");
                 auto charge_expo = to_1d_vector<int>(charge_expo_a, "charge_expo");
                 auto sym_tri_pts = to_1d_vector<double>(sym_tri_pts_a, "sym_tri_pts");
                 auto sym_tri_w = to_1d_vector<double>(sym_tri_w_a, "sym_tri_w");
                 auto gl_quad = to_1d_vector<double>(gl_quad_a, "gl_quad");
                 auto gw_quad = to_1d_vector<double>(gw_quad_a, "gw_quad");
                 auto gl_edge = to_1d_vector<double>(gl_edge_a, "gl_edge");
                 auto gw_edge = to_1d_vector<double>(gw_edge_a, "gw_edge");
                 auto gl_in = to_1d_vector<double>(gl_in_a, "gl_in");
                 auto gw_in = to_1d_vector<double>(gw_in_a, "gw_in");
                 auto far_tri_pts = to_1d_vector<double>(far_tri_pts_a, "far_tri_pts");
                 auto far_tri_w = to_1d_vector<double>(far_tri_w_a, "far_tri_w");
                 auto image_masks = to_1d_vector<int>(image_masks_a, "image_masks");
                 auto image_signs = to_1d_vector<double>(image_signs_a, "image_signs");
                 return build_charge_gram_released(
                     [&]() { return std::make_shared<RadHACApKChargeGram>(
                         dim2, geometry_order, std::move(cell_map), std::move(cell_type), std::move(edge_map),
                         n_el, n_be, std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
                         std::move(sym_tri_pts), std::move(sym_tri_w),
                         std::move(gl_quad), std::move(gw_quad),
                         std::move(gl_edge), std::move(gw_edge), std::move(gl_in), std::move(gw_in),
                         std::move(far_tri_pts), std::move(far_tri_w),
                         near_grade, far_inner_factor,
                         std::move(image_masks), std::move(image_signs)); },
                     eps, leaf, eta, build, "2D charge Gram H-matrix build failed");
             }),
             py::arg("dim2"), py::arg("geometry_order"), py::arg("cell_map"),
             py::arg("cell_type"), py::arg("edge_map"),
             py::arg("n_el"), py::arg("n_be"),
             py::arg("charge_host"), py::arg("charge_kind"), py::arg("charge_expo"),
             py::arg("sym_tri_pts"), py::arg("sym_tri_w"),
             py::arg("gl_quad"), py::arg("gw_quad"),
             py::arg("gl_edge"), py::arg("gw_edge"), py::arg("gl_in"), py::arg("gw_in"),
             py::arg("far_tri_pts"), py::arg("far_tri_w"),
             py::arg("near_grade") = 0.6, py::arg("far_inner_factor") = 1.5,
             py::arg("image_masks") = I32Array(0), py::arg("image_signs") = F64Array(0),
             py::arg("eps") = 1e-12, py::arg("leaf") = 64, py::arg("eta") = 2.0, py::arg("build") = true,
             "2D PLANAR mode (motor cross-sections; memory hdiv-vim-tri-quad-motor): charges rho = -div M "
             "on tri/quad cells (BDM1: tri P0/quad Q1; BDM2: tri P1/quad Q2) + sigma = M.n on boundary "
             "EDGES (P1/P2), Piola-exact REF measures, kernel -ln(r)/(2pi) (the ln-scale shift is killed by "
             "the zero-total-charge dof columns).  Geometry = polynomial maps of order 1..3 fitted from "
             "GetTrafo (cell_type 0=tri 1=quad) -> flat + curved one path.  "
             "Regular symmetric outer everywhere (the log kernel needs NO graded outer -- numpy-validated); "
             "radial-cone inner for near/self, cheap far cloud otherwise.  Gates: eig(M^-1 N) in [0,1]; "
             "disk demag == 1/2 exact; ellipse a:b -> b/(a+b); 2D Clausius-Mossotti chi/(1+chi/2).")
        .def("ndof", [](RadHACApKChargeGram& s) { return s.GetNDOF(); })
        .def("matvec", [](RadHACApKChargeGram& s, F64Array x_a) {
                 auto x = to_1d_vector<double>(x_a, "x");
                 std::vector<double> y((size_t)s.GetNDOF(), 0.0);
                 {
                     py::gil_scoped_release release;
                     s.MatVec(x, y);
                 }
                 return to_numpy_1d(y);
             }, py::arg("x"), "G q (the O(N log N) Gram H-matvec).")
        .def("matvec_transpose", [](RadHACApKChargeGram& s, F64Array x_a) {
                 auto x = to_1d_vector<double>(x_a, "x");
                 std::vector<double> y((size_t)s.GetNDOF(), 0.0);
                 {
                     py::gil_scoped_release release;
                     s.MatVecTranspose(x, y);
                 }
                 return to_numpy_1d(y);
             }, py::arg("x"), "G^T q (transpose H-matvec; for symmetry probes / 0.5*(G+G^T) apply).")
        .def("ApplySymmetric", [](RadHACApKChargeGram& s, F64Array x_a) {
                 auto x = to_1d_vector<double>(x_a, "x");
                 std::vector<double> y((size_t)s.GetNDOF(), 0.0);
                 {
                     py::gil_scoped_release release;
                     s.MatVecSym(x, y);
                 }
                 return to_numpy_1d(y);
             }, py::arg("x"),
             "G_sym q -- machine-symmetric H-matvec (upper-triangular leaves define both triangles). "
             "Symmetry removes ACA transpose mismatch; positive-semidefinite certification remains a separate contract.")
#ifdef RADIA_BLAS_MKL
        .def("_FillLatticeKernels", [](const RadHACApKChargeGram& self,
                                       const std::array<int, 3>& shape, F64Array output) {
            if (output.ndim() != 2 || output.shape(0) != 210 ||
                output.shape(1) > std::numeric_limits<int>::max())
                throw std::invalid_argument("Invalid lattice generator shape");
            const int width = static_cast<int>(output.shape(1));
            auto* values = output.mutable_data();
            py::gil_scoped_release release;
            if (shape[0] == shape[1] && shape[1] == shape[2])
                self.FillSymmetricLatticeKernels(shape, width, values);
            else
                self.FillLatticeKernels(width, values);
        })
#endif
        .def("entry", &RadHACApKChargeGram::GetInteractionMatrixElement, py::arg("i"), py::arg("j"),
             "Charge-Gram entry G[i,j] from the analytic / polytope / high-order kernel.")
        .def("raw_symmetric_quadratic_form", [](const RadHACApKChargeGram& s, F64Array x_a) {
                 const auto x = to_1d_vector<double>(x_a, "x");
                 py::gil_scoped_release release;
                 return s.RawSymmetricQuadraticForm(x);
             }, py::arg("x"),
             "Diagnostic-only exact-entry Rayleigh form x^T G_raw x; O(n^2), no H-matrix compression.")
        .def("symmetric_leaf_quadratics", [](const RadHACApKChargeGram& s,
                                               F64Array x_a, int raw_check_count) {
                 const auto x = to_1d_vector<double>(x_a, "x");
                 RadHACApKSymmetricLeafQuadraticReport report;
                 {
                     py::gil_scoped_release release;
                     report = s.DiagnoseSymmetricLeafQuadratics(x, raw_check_count);
                 }
                 py::dict result;
                 result["hmatrix_quadratic"] = report.hmatrix_quadratic;
                 result["upper_leaf_count"] = report.upper_leaf_count;
                 result["upper_low_rank_count"] = report.upper_low_rank_count;
                 result["upper_dense_count"] = report.upper_dense_count;
                 result["diagonal_low_rank_count"] = report.diagonal_low_rank_count;
                 py::list leaves;
                 for (const auto& leaf : report.dominant_leaves) {
                     py::dict item;
                     item["leaf_index"] = leaf.leaf_index;
                     item["kind"] = leaf.low_rank ? "low_rank" : "dense";
                     item["row_start"] = leaf.row_start;
                     item["row_size"] = leaf.row_size;
                     item["column_start"] = leaf.column_start;
                     item["column_size"] = leaf.column_size;
                     item["rank"] = leaf.rank;
                     item["hmatrix_quadratic"] = leaf.hmatrix_quadratic;
                     item["raw_quadratic"] = leaf.raw_quadratic;
                     leaves.append(std::move(item));
                 }
                 result["dominant_leaves"] = std::move(leaves);
                 return result;
             }, py::arg("x"), py::arg("raw_check_count") = 32,
             "Diagnostic-only symmetric H-matrix leaf Rayleigh contributions; dominant leaves are compared to raw entries.")
        .def("build_exact_dense_normalized_gram", [](RadHACApKChargeGram& s,
                                                        std::size_t maximum_memory_mb) {
                 if (maximum_memory_mb >
                     std::numeric_limits<std::size_t>::max() / (1024ULL * 1024ULL))
                     throw std::overflow_error(
                         "maximum_memory_mb is too large to convert to bytes");
                 const std::size_t bytes = maximum_memory_mb * 1024ULL * 1024ULL;
                 double build_s = 0.0;
                 {
                     py::gil_scoped_release release;
                     build_s = s.BuildExactDenseNormalizedGram(bytes);
                 }
                 py::dict result;
                 result["build_s"] = build_s;
                 result["memory_mb"] = s.ExactDenseNormalizedGramMemoryMB();
                 result["n_dof"] = s.GetNDOF();
                 return result;
             }, py::arg("maximum_memory_mb") = 1024,
             "Materialize a bounded exact normalized Gram for medium-mesh validation.")
        .def_property_readonly("uses_exact_dense_normalized_gram",
             &RadHACApKChargeGram::UsesExactDenseNormalizedGram)
        .def("_effective_aca_tolerance", &RadHACApKChargeGram::EffectiveAcaTolerance, py::arg("requested"))
        .def("_aca_geometry", [](RadHACApKChargeGram& s, int leaf_size, double eta) {
                 auto plan = s.AcaGeometry(leaf_size, eta);
                 return py::make_tuple(to_numpy_1d(plan.first), to_numpy_1d(plan.second));
             }, py::arg("leaf_size"), py::arg("eta"))
        .def("_resident_leaf_snapshot", [](const RadHACApKChargeGram& s,py::object memory_budget) {
                 if(py::isinstance<py::bool_>(memory_budget))throw py::value_error("Resident leaf snapshot budget must not be bool");
                 const auto maximum_memory_mb=py::cast<std::size_t>(memory_budget);
                 if (!maximum_memory_mb || maximum_memory_mb>512)
                     throw std::invalid_argument("Resident leaf snapshot budget must be 1..512 MiB");
                 // Retain the GIL: this copies an exclusively owned immutable tree.
                 // The caller must not rebuild/mutate it from another native call.
                 const auto snapshot=s.ResidentLeafSnapshot(maximum_memory_mb*(1024ULL*1024ULL));
                 py::dict result;result["schema"]="radia.normalized-hacapk-leaves.v1";
                 result["dimension"]=snapshot.dimension;result["normalization_active"]=snapshot.normalization_active;
                 result["owned_cpp_payload_upper_bound_bytes"]=snapshot.owned_bytes;
                 result["permutation"]=to_numpy_1d(snapshot.permutation);
                 result["scale"]=to_numpy_1d(snapshot.scale);
                 py::list leaves;
                 for (const auto& leaf:snapshot.leaves) {
                     py::dict value;value["row"]=leaf.row;value["column"]=leaf.column;
                     value["rows"]=leaf.rows;value["columns"]=leaf.columns;value["rank"]=leaf.rank;
                     value["admissible"]=leaf.admissible;
                     value["a1"]=to_numpy_1d(leaf.a1);value["a2"]=to_numpy_1d(leaf.a2);
                     leaves.append(std::move(value));
                 }
                 result["leaves"]=std::move(leaves);return result;
             },py::arg("maximum_memory_mb")=256,
             "Private bounded deep copy of normalized upper HACApK factors. Caller-exclusive; no pointer or dense reconstruction.")
        .def("charge_sigma",
             [](const RadHACApKChargeGram& s) {
                 return to_numpy_1d(s.ChargeSigma());
             },
             "sigma_p = sqrt(raw G_pp) of the charge-basis normalization the "
             "H-matrix stores internally (Ghat = S^-1 G S^-1; every public "
             "apply wraps S back, so semantics stay the physical Gram).  "
             "Empty before BuildHMatrix; diagnostic for the "
             "roundoff-amplification regression tests.")
        .def("hex_volume_self_block_directional_derivative",
             [](RadHACApKChargeGram& s, int host, F64Array velocity_a) {
                 auto b=velocity_a.request();
                 if(b.ndim!=2 || b.shape[0]!=27 || b.shape[1]!=3)
                     throw std::invalid_argument("node_velocity must have shape (27,3)");
                 const double* p=static_cast<const double*>(b.ptr);
                 std::vector<double> velocity(p,p+81), d;
                 { py::gil_scoped_release release;
                   d=s.HexVolumeSelfBlockDirectionalDerivative(host,velocity); }
                 const int n=(int)std::sqrt((double)d.size());
                 return to_numpy_2d(d,n,n);
             }, py::arg("host"), py::arg("node_velocity"),
             "Analytic derivative of a production HEX polynomial volume-charge self block.")
        .def("hex_face_self_block_directional_derivative",
             [](RadHACApKChargeGram& s, int host, F64Array velocity_a) {
                 auto b=velocity_a.request();
                 if(b.ndim!=2 || b.shape[0]!=9 || b.shape[1]!=3)
                     throw std::invalid_argument("node_velocity must have shape (9,3)");
                 const double* p=static_cast<const double*>(b.ptr);
                 std::vector<double> velocity(p,p+27),d;
                 { py::gil_scoped_release release; d=s.HexFaceSelfBlockDirectionalDerivative(host,velocity); }
                 const int n=(int)std::sqrt((double)d.size()); return to_numpy_2d(d,n,n);
             }, py::arg("host"), py::arg("node_velocity"),
             "Analytic derivative of a production HEX polynomial quad-face self block.")
        .def("hex_charge_gram_directional_derivative",
             [](RadHACApKChargeGram& s,F64Array ca,F64Array fa){auto c=ca.request(),f=fa.request();if(c.ndim!=3||c.shape[1]!=27||c.shape[2]!=3)throw std::invalid_argument("cell_node_velocity must have shape (ncell,27,3)");if(f.ndim!=3||f.shape[1]!=9||f.shape[2]!=3)throw std::invalid_argument("face_node_velocity must have shape (nface,9,3)");const double* cp=static_cast<const double*>(c.ptr),*fp=static_cast<const double*>(f.ptr);std::vector<double>cv(cp,cp+c.size),fv(fp,fp+f.size),d;{py::gil_scoped_release release;d=s.HexChargeGramDirectionalDerivative(cv,fv);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("cell_node_velocity"),py::arg("face_node_velocity"),
             "Analytic dense row-major derivative of the complete production HEX ChargeGram.")
        .def("directional_derivative_operator",
             [](RadHACApKChargeGram& s,const std::string& family,F64Array ca,F64Array fa,double eps,int leaf,double eta){
                 ChargeDerivativeFamily f;
                 if(family=="hex")f=ChargeDerivativeFamily::Hex;else if(family=="tet")f=ChargeDerivativeFamily::Tet;else if(family=="wedge")f=ChargeDerivativeFamily::Wedge;else throw std::invalid_argument("family must be 'hex', 'tet', or 'wedge'");
                 auto c=ca.request(),q=fa.request();if(c.ndim!=3||c.shape[2]!=3||q.ndim!=3||q.shape[2]!=3)throw std::invalid_argument("velocity arrays must have shape (nhost,nnode,3)");
                 const double* cp=static_cast<const double*>(c.ptr),*qp=static_cast<const double*>(q.ptr);std::vector<double>cv(cp,cp+c.size),fv(qp,qp+q.size);RadHACApKParams p;p.aca_eps=eps;p.leaf_size=leaf;p.eta=eta;py::gil_scoped_release release;return s.BuildDirectionalDerivativeOperator(f,std::move(cv),std::move(fv),p);
             },py::arg("family"),py::arg("cell_velocity"),py::arg("face_velocity"),py::arg("eps")=1e-8,py::arg("leaf")=32,py::arg("eta")=2.0,py::keep_alive<0,1>(),
             "Build an analytic HACApK directional-derivative operator without materialising dense dG.")
        .def("directional_derivative_contractions",
             [](RadHACApKChargeGram& s,const std::string& family,F64Array ca,F64Array fa,F64Array left_a,F64Array right_a){
                 ChargeDerivativeFamily f;if(family=="hex")f=ChargeDerivativeFamily::Hex;else if(family=="tet")f=ChargeDerivativeFamily::Tet;else if(family=="wedge")f=ChargeDerivativeFamily::Wedge;else throw std::invalid_argument("family must be 'hex', 'tet', or 'wedge'");
                 auto c=ca.request(),q=fa.request();if(c.ndim!=4||c.shape[3]!=3||q.ndim!=4||q.shape[3]!=3||c.shape[0]!=q.shape[0])throw std::invalid_argument("batched velocity arrays must have shape (nmode,nhost,nnode,3)");
                 const double*cp=static_cast<const double*>(c.ptr),*qp=static_cast<const double*>(q.ptr);std::vector<double>cv(cp,cp+c.size),fv(qp,qp+q.size);auto left=to_1d_vector<double>(left_a,"left"),right=to_1d_vector<double>(right_a,"right");std::vector<double>out;{py::gil_scoped_release release;out=s.DirectionalDerivativeContractions(f,(int)c.shape[0],cv,fv,left,right);}return to_numpy_1d(out);
             },py::arg("family"),py::arg("cell_velocity"),py::arg("face_velocity"),py::arg("left"),py::arg("right"),
             "Analytic support-pruned batched left.T*dG[k]*right contractions without dense dG or derivative H-matrices.")
        .def("directional_derivative_contractions_many",
             [](RadHACApKChargeGram& s,const std::string& family,F64Array ca,F64Array fa,F64Array left_a,F64Array right_a){
                 ChargeDerivativeFamily f;if(family=="hex")f=ChargeDerivativeFamily::Hex;else if(family=="tet")f=ChargeDerivativeFamily::Tet;else if(family=="wedge")f=ChargeDerivativeFamily::Wedge;else throw std::invalid_argument("family must be 'hex', 'tet', or 'wedge'");
                 auto c=ca.request(),q=fa.request(),l=left_a.request();if(c.ndim!=4||c.shape[3]!=3||q.ndim!=4||q.shape[3]!=3||c.shape[0]!=q.shape[0])throw std::invalid_argument("batched velocity arrays must have shape (nmode,nhost,nnode,3)");if(l.ndim!=2)throw std::invalid_argument("left must have shape (nleft,ndof)");
                 const double*cp=static_cast<const double*>(c.ptr),*qp=static_cast<const double*>(q.ptr),*lp=static_cast<const double*>(l.ptr);std::vector<double>cv(cp,cp+c.size),fv(qp,qp+q.size),left(lp,lp+l.size);auto right=to_1d_vector<double>(right_a,"right");std::vector<double>out;{py::gil_scoped_release release;out=s.DirectionalDerivativeContractionsMany(f,(int)c.shape[0],(int)l.shape[0],cv,fv,left,right);}return to_numpy_2d(out,(int)l.shape[0],(int)c.shape[0]);
             },py::arg("family"),py::arg("cell_velocity"),py::arg("face_velocity"),py::arg("left"),py::arg("right"),
             "Analytic row-major [left,direction] contractions sharing derivative leaf ACA across all left vectors.")
        .def("tet_volume_self_block_directional_derivative",
             [](RadHACApKChargeGram& s,int host,F64Array a){auto b=a.request();if(b.ndim!=2||b.shape[0]!=4||b.shape[1]!=3)throw std::invalid_argument("vertex_velocity must have shape (4,3)");const double*p=static_cast<const double*>(b.ptr);std::vector<double>v(p,p+12),d;{py::gil_scoped_release release;d=s.TetVolumeSelfBlockDirectionalDerivative(host,v);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("host"),py::arg("vertex_velocity"),
             "Analytic derivative of a production affine TET polynomial volume-charge self block.")
        .def("tet_face_self_block_directional_derivative",
             [](RadHACApKChargeGram& s,int host,F64Array a){auto b=a.request();if(b.ndim!=2||b.shape[0]!=3||b.shape[1]!=3)throw std::invalid_argument("vertex_velocity must have shape (3,3)");const double*p=static_cast<const double*>(b.ptr);std::vector<double>v(p,p+9),d;{py::gil_scoped_release release;d=s.TetFaceSelfBlockDirectionalDerivative(host,v);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("host"),py::arg("vertex_velocity"),
             "Analytic derivative of a production affine TET polynomial triangular-face self block.")
        .def("tet_charge_gram_directional_derivative",
             [](RadHACApKChargeGram& s,F64Array ca,F64Array fa){auto c=ca.request(),f=fa.request();if(c.ndim!=3||c.shape[1]!=4||c.shape[2]!=3)throw std::invalid_argument("cell_vertex_velocity must have shape (ncell,4,3)");if(f.ndim!=3||f.shape[1]!=3||f.shape[2]!=3)throw std::invalid_argument("face_vertex_velocity must have shape (nface,3,3)");const double*cp=static_cast<const double*>(c.ptr),*fp=static_cast<const double*>(f.ptr);std::vector<double>cv(cp,cp+c.size),fv(fp,fp+f.size),d;{py::gil_scoped_release release;d=s.TetChargeGramDirectionalDerivative(cv,fv);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("cell_vertex_velocity"),py::arg("face_vertex_velocity"),
             "Analytic dense row-major derivative of the complete flat affine TET ChargeGram.")
        .def("tet_charge_map_row_directional_rates",
             [](RadHACApKChargeGram& s,F64Array ca,F64Array fa){auto c=ca.request(),f=fa.request();if(c.ndim!=3||c.shape[1]!=4||c.shape[2]!=3)throw std::invalid_argument("cell_vertex_velocity must have shape (ncell,4,3)");if(f.ndim!=3||f.shape[1]!=3||f.shape[2]!=3)throw std::invalid_argument("face_vertex_velocity must have shape (nface,3,3)");const double*cp=static_cast<const double*>(c.ptr),*fp=static_cast<const double*>(f.ptr);std::vector<double>cv(cp,cp+c.size),fv(fp,fp+f.size),d;{py::gil_scoped_release release;d=s.TetChargeMapRowDirectionalRates(cv,fv);}return to_numpy_1d(d);},
             py::arg("cell_vertex_velocity"),py::arg("face_vertex_velocity"),
             "Per-charge-row analytic rate such that dB = rates[:,None] * B for flat TET Piola charges.")
        .def("wedge_volume_self_block_directional_derivative",
             [](RadHACApKChargeGram& s,int host,F64Array a){auto b=a.request();if(b.ndim!=2||b.shape[0]!=18||b.shape[1]!=3)throw std::invalid_argument("node_velocity must have shape (18,3)");const double*p=static_cast<const double*>(b.ptr);std::vector<double>v(p,p+54),d;{py::gil_scoped_release release;d=s.WedgeVolumeSelfBlockDirectionalDerivative(host,v);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("host"),py::arg("node_velocity"),
             "Analytic derivative of a production WEDGE polynomial volume-charge self block.")
        .def("wedge_face_self_block_directional_derivative",
             [](RadHACApKChargeGram& s,int host,F64Array a){auto b=a.request();if(b.ndim!=2||(b.shape[0]!=6&&b.shape[0]!=9)||b.shape[1]!=3)throw std::invalid_argument("node_velocity must have shape (6,3) or (9,3)");const double*p=static_cast<const double*>(b.ptr);std::vector<double>v(p,p+3*b.shape[0]),d;{py::gil_scoped_release release;d=s.WedgeFaceSelfBlockDirectionalDerivative(host,v);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("host"),py::arg("node_velocity"),
             "Analytic derivative of a production WEDGE triangular/quad face self block.")
        .def("wedge_charge_gram_directional_derivative",
             [](RadHACApKChargeGram&s,F64Array ca,F64Array fa){auto c=ca.request(),f=fa.request();if(c.ndim!=3||c.shape[1]!=18||c.shape[2]!=3)throw std::invalid_argument("cell_node_velocity must have shape (ncell,18,3)");if(f.ndim!=3||f.shape[1]!=9||f.shape[2]!=3)throw std::invalid_argument("face_node_velocity must have shape (nface,9,3), with triangular faces padded to nine nodes");const double*cp=static_cast<const double*>(c.ptr),*fp=static_cast<const double*>(f.ptr);std::vector<double>cv(cp,cp+c.size),fv(fp,fp+f.size),d;{py::gil_scoped_release release;d=s.WedgeChargeGramDirectionalDerivative(cv,fv);}const int n=(int)std::sqrt((double)d.size());return to_numpy_2d(d,n,n);},
             py::arg("cell_node_velocity"),py::arg("face_node_velocity"),
             "Analytic dense row-major derivative of the complete production WEDGE ChargeGram.")
        .def("hex_state_check", [](RadHACApKChargeGram& s) {
                 py::dict d;
                 d["ctor"] = s.HexStateCtorChecksum();
                 d["now"] = s.HexStateChecksum();
                 return d;
             },
             "Heap-stomp canary (hex mode): ctor-time vs recomputed checksum of every member array the "
             "block computation reads.  ctor != now proves the instance data was overwritten after "
             "construction (0xc0000374-class corruption), not computed wrong.")
        .def("hex_stored_nodes", [](RadHACApKChargeGram& s) {
                 py::dict d;
                 d["cell_nodes"] = s.HexStoredCellNodes();
                 d["face_nodes"] = s.HexStoredFaceNodes();
                 return d;
             },
             "The Q2 lattice node arrays THIS instance was constructed from (flake forensics: compare "
             "two instances' inputs directly).")
        .def("hex_state_breakdown", [](RadHACApKChargeGram& s) {
                 py::dict d;
                 for (const auto& kv : s.HexStateBreakdown()) d[kv.first.c_str()] = kv.second;
                 return d;
             },
             "Per-array checksum breakdown (flake forensics: WHICH array differs between instances).")
        .def("configure_charge_map",
             [](RadHACApKChargeGram& s, I32Array B_indptr_a, I32Array B_indices_a,
                F64Array B_data_a, int n_face) {
                 const auto indptr = array_1d_view<int>(B_indptr_a, "B_indptr");
                 const auto indices = array_1d_view<int>(B_indices_a, "B_indices");
                 const auto data = array_1d_view<double>(B_data_a, "B_data");
                 py::gil_scoped_release release;
                 std::vector<int> B_indptr(indptr.data, indptr.data + indptr.size);
                 std::vector<int> B_indices(indices.data, indices.data + indices.size);
                 std::vector<double> B_data(data.data, data.data + data.size);
                 s.ConfigureChargeMap(std::move(B_indptr), std::move(B_indices),
                                      std::move(B_data), n_face);
             },
             py::arg("B_indptr"), py::arg("B_indices"), py::arg("B_data"), py::arg("n_face"),
             "Register the geometry/FESpace charge map once on the persistent C++ operator.")
        .def("_configure_field_charge_map",
             [](RadHACApKChargeGram& s, I32Array row, I32Array col, F64Array values) {
                 const auto indptr = array_1d_view<int>(row, "indptr");
                 const auto indices = array_1d_view<int>(col, "indices");
                 const auto data = array_1d_view<double>(values, "data");
                 s.ConfigureFieldChargeMap({indptr.data, indptr.data+indptr.size},
                                           {indices.data, indices.data+indices.size},
                                           {data.data, data.data+data.size});
             })
        .def("configure_vector_charge_map",
             [](RadHACApKChargeGram& s, I32Array B_indptr_a, I32Array B_indices_a,
                F64Array B_data_a, int n_face, int n_components) {
                 const auto indptr = array_1d_view<int>(B_indptr_a, "B_indptr");
                 const auto indices = array_1d_view<int>(B_indices_a, "B_indices");
                 const auto data = array_1d_view<double>(B_data_a, "B_data");
                 py::gil_scoped_release release;
                 s.ConfigureVectorChargeMap(
                     std::vector<int>(indptr.data, indptr.data + indptr.size),
                     std::vector<int>(indices.data, indices.data + indices.size),
                     std::vector<double>(data.data, data.data + data.size),
                     n_face, n_components);
             },
             py::arg("B_indptr"), py::arg("B_indices"), py::arg("B_data"),
             py::arg("n_face"), py::arg("n_components") = 3,
             "Register component charge maps for a persistent sum_c B_c^T G B_c operator.")
        .def("configure_mass_matrix",
             [](RadHACApKChargeGram& s, I32Array mI_a, I32Array mJ_a,
                F64Array mV_a, int n_face) {
                 const auto rows = array_1d_view<int>(mI_a, "mI");
                 const auto cols = array_1d_view<int>(mJ_a, "mJ");
                 const auto values = array_1d_view<double>(mV_a, "mV");
                 py::gil_scoped_release release;
                 std::vector<int> mI(rows.data, rows.data + rows.size);
                 std::vector<int> mJ(cols.data, cols.data + cols.size);
                 std::vector<double> mV(values.data, values.data + values.size);
                 s.ConfigureMassMatrix(std::move(mI), std::move(mJ), std::move(mV), n_face);
             },
             py::arg("mI"), py::arg("mJ"), py::arg("mV"), py::arg("n_face"),
             "Register or replace the material mass matrix on the persistent C++ operator.")
        .def("configure_mass_matrix_ngsolve",
             [](RadHACApKChargeGram& s, std::shared_ptr<ngla::BaseMatrix> matrix) {
                 py::gil_scoped_release release;
                 auto mass = extract_ngsolve_scalar_sparse(matrix, "configure_mass_matrix_ngsolve");
                 s.ConfigureMassMatrix(std::move(mass.rows), std::move(mass.cols),
                                       std::move(mass.values), mass.size);
             }, py::arg("matrix"),
             "Register an assembled NGSolve scalar sparse mass matrix directly in C++.")
        .def("configure_geometry_mass_matrix",
             [](RadHACApKChargeGram& s, I32Array mI_a, I32Array mJ_a,
                F64Array mV_a, int n_face) {
                 const auto rows = array_1d_view<int>(mI_a, "mI");
                 const auto cols = array_1d_view<int>(mJ_a, "mJ");
                 const auto values = array_1d_view<double>(mV_a, "mV");
                 py::gil_scoped_release release;
                 std::vector<int> mI(rows.data, rows.data + rows.size);
                 std::vector<int> mJ(cols.data, cols.data + cols.size);
                 std::vector<double> mV(values.data, values.data + values.size);
                 s.ConfigureGeometryMassMatrix(
                     std::move(mI), std::move(mJ), std::move(mV), n_face);
             },
             py::arg("mI"), py::arg("mJ"), py::arg("mV"), py::arg("n_face"),
             "Register the immutable geometric HDiv mass used for local-field Riesz recovery.")
        .def("configure_geometry_mass_matrix_ngsolve",
             [](RadHACApKChargeGram& s, std::shared_ptr<ngla::BaseMatrix> matrix) {
                 py::gil_scoped_release release;
                 auto mass = extract_ngsolve_scalar_sparse(
                     matrix, "configure_geometry_mass_matrix_ngsolve");
                 s.ConfigureGeometryMassMatrix(std::move(mass.rows), std::move(mass.cols),
                                               std::move(mass.values), mass.size);
             }, py::arg("matrix"),
             "Register the immutable geometric mass directly from an assembled NGSolve matrix.")
        .def("restore_geometry_mass_matrix",
             [](RadHACApKChargeGram& s) {
                 py::gil_scoped_release release;
                 return s.RestoreGeometryMassMatrix();
             },
             "Restore the material mass to the immutable geometry mass; return whether it changed.")
        .def_property_readonly("operator_configured", [](const RadHACApKChargeGram& s) {
                 return s.HasConfiguredChargeMap() && s.HasConfiguredMassMatrix() &&
                        s.HasConfiguredGeometryMassMatrix();
             })
        .def_property_readonly("constraint_count", &RadHACApKChargeGram::ConfiguredConstraintCount)
        .def("set_configured_constraints",
             [](RadHACApKChargeGram& s, I32Array dofs_a, bool preserve_existing) {
                 const auto dofs = array_1d_view<int>(dofs_a, "dofs");
                 py::gil_scoped_release release;
                 s.SetConfiguredConstraints(
                     std::vector<int>(dofs.data, dofs.data + dofs.size),
                     preserve_existing);
             },
             py::arg("dofs"), py::arg("preserve_existing") = false,
             "Replace or extend the constrained HDiv DOF set used by active-material solves.")
        .def("configured_active_hmatrix_stats",
             [](const RadHACApKChargeGram& s, int component) {
                 const auto values = s.ConfiguredActiveHMatrixStats(component);
                 py::dict result;
                 result["active_charges"] = values[0];
                 result["total_charges"] = values[1];
                 result["active_upper_leaves"] = values[2];
                 result["total_upper_leaves"] = values[3];
                 return result;
             }, py::arg("component") = 0,
             "Active-charge and exact symmetric H-matrix leaf-pruning diagnostics.")
        .def("demag_matrix",
             [](std::shared_ptr<RadHACApKChargeGram> s) {
                 return std::make_shared<radia::ngsolve_bridge::HDivDemagMatrix>(
                     std::move(s));
             },
             "Return the persistent C++ N=B^T G B operator as an NGSolve BaseMatrix.")
        .def("_apply_configured_demag_compensated",
             [](const RadHACApKChargeGram& s, F64Array x, py::object memory_budget) {
                 if(py::isinstance<py::bool_>(memory_budget))throw py::value_error("Compensated demag budget must not be bool");
                 const auto maximum_memory_mb=py::cast<std::size_t>(memory_budget);
                 const auto input=x.request();
                 if (input.ndim!=1 || input.shape[0]!=s.ConfiguredNFace())
                     throw std::invalid_argument("Compensated demag input size mismatch");
                 if (!maximum_memory_mb || maximum_memory_mb>512)
                     throw std::invalid_argument("Compensated demag budget must be 1..512 MiB");
                 const auto budget=maximum_memory_mb<<20;
                 if (static_cast<std::size_t>(input.shape[0])>budget/(16*sizeof(double)))
                     throw std::runtime_error("Compensated demag adapter copy exceeds budget");
                 const auto* data=static_cast<const double*>(input.ptr);
                 std::vector<double> values(data,data+input.shape[0]);
                 return to_numpy_1d(s.ApplyConfiguredDemagCompensated(values,budget));
             },py::arg("x"),py::arg("maximum_memory_mb")=32,
             "Explicit bounded independent CPU compensated-factor oracle, not an automatic solver fallback.")
        .def("apply_configured_demag",
             [](RadHACApKChargeGram& s, F64Array x_a, bool symmetric) {
                 auto input = x_a.request();
                 if (input.ndim != 1 || input.shape[0] != s.ConfiguredNFace())
                     throw std::runtime_error("x must be a 1D array of configured operator size");
                 py::array_t<double> output(input.shape[0]);
                 auto result = output.request();
                 {
                     py::gil_scoped_release release;
                     s.ApplyConfiguredDemag(static_cast<const double*>(input.ptr),
                                            static_cast<double*>(result.ptr), symmetric);
                 }
                 return output;
             },
              py::arg("x"), py::arg("symmetric") = true,
              "Apply the configured B^T G B operator in C++ without resending sparse topology.")
        .def("apply_configured_demag_block",
             [](RadHACApKChargeGram& s, F64Array x) {
                 if (x.ndim() != 2 || x.shape(0) != s.ConfiguredNFace())
                     throw std::invalid_argument("Expected a (state DOF, column) array");
                 py::array_t<double> result({x.shape(0), x.shape(1)});
                 const auto* input = x.data();
                 auto* output = result.mutable_data();
                 const auto dofs = x.shape(0), columns = x.shape(1);
                 std::vector<double> source(dofs), target(dofs);
                 {
                     py::gil_scoped_release release;
                     for (py::ssize_t column = 0; column < columns; ++column) {
                         for (py::ssize_t row = 0; row < dofs; ++row)
                             source[row] = input[row * columns + column];
                         s.ApplyConfiguredDemag(source.data(), target.data(), true);
                         for (py::ssize_t row = 0; row < dofs; ++row)
                             output[row * columns + column] = target[row];
                     }
                 }
                 return result;
             }, py::arg("x"), "Apply B^T G B to a block of state columns.")
        .def("apply_configured_geometry_mass",
             [](RadHACApKChargeGram& s, F64Array x_a) {
                 auto input = x_a.request();
                 if (input.ndim != 1 || input.shape[0] != s.ConfiguredNFace())
                     throw std::runtime_error("x must be a 1D array of configured operator size");
                 py::array_t<double> output(input.shape[0]);
                 auto result = output.request();
                 {
                     py::gil_scoped_release release;
                     s.ApplyConfiguredGeometryMass(static_cast<const double*>(input.ptr),
                                                   static_cast<double*>(result.ptr));
                 }
                 return output;
             }, py::arg("x"),
             "Apply the immutable NGSolve HDiv geometry mass in C++ without a SciPy round-trip.")
        .def("apply_configured_linear_material_operator",
             [](RadHACApKChargeGram& s, double inv_chi, F64Array x_a,
                bool respect_constraints) {
                 const auto input = array_1d_view<double>(x_a, "x");
                 std::vector<double> y;
                 {
                     py::gil_scoped_release release;
                     y = s.ApplyConfiguredLinearMaterialOperator(
                         inv_chi,
                         std::vector<double>(input.data, input.data + input.size),
                         respect_constraints);
                 }
                 return to_numpy_1d(y);
             }, py::arg("inv_chi"), py::arg("x"),
             py::arg("respect_constraints") = true,
             "Apply inv_chi*M+B.T*G*B; ignore active-set constraints when extracting finite insertion columns.")
        .def("apply_configured_linear_material_operator_many",
             [](RadHACApKChargeGram& s, double inv_chi, F64Array x_a,
                bool respect_constraints) {
                 const auto input = x_a.request();
                 if (input.ndim != 2 || input.shape[0] < 1 ||
                     input.shape[1] != s.ConfiguredNFace())
                     throw std::invalid_argument(
                         "x must have shape (nrhs, configured_n_face)");
                 const int nrhs = static_cast<int>(input.shape[0]);
                 const int nface = static_cast<int>(input.shape[1]);
                 std::vector<double> y;
                 {
                     py::gil_scoped_release release;
                     const auto* data = static_cast<const double*>(input.ptr);
                     y = s.ApplyConfiguredLinearMaterialOperatorMany(
                         inv_chi,
                         std::vector<double>(data, data+input.size), nrhs,
                         respect_constraints);
                 }
                 return to_numpy_2d(y, nrhs, nface);
             }, py::arg("inv_chi"), py::arg("x"),
             py::arg("respect_constraints") = true,
             "Apply row-major batches of inv_chi*M+B.T*G*B with the native symmetric H-matrix multi-RHS kernel.")
        .def("configured_linear_material_element_blocks",
             [](RadHACApKChargeGram& s, double inv_chi,
                I32Array candidate_a, I32Array offsets_a) {
                 auto candidates = to_1d_vector<int>(
                     candidate_a, "candidate_dofs");
                 auto offsets = to_1d_vector<int>(
                     offsets_a, "block_offsets");
                 std::vector<double> values;
                 {
                     py::gil_scoped_release release;
                     values = s.ConfiguredLinearMaterialElementBlocks(
                         inv_chi, candidates, offsets);
                 }
                 return to_numpy_1d(values);
             }, py::arg("inv_chi"), py::arg("candidate_dofs"),
             py::arg("block_offsets"),
             "Return packed exact row-major element blocks of inv_chi*M+B.T*G*B from local charge supports.")
        .def("configured_linear_material_candidate_clusters",
             [](RadHACApKChargeGram& s, I32Array candidate_a,
                I32Array offsets_a, int requested_clusters) {
                 auto candidates = to_1d_vector<int>(
                     candidate_a, "candidate_dofs");
                 auto offsets = to_1d_vector<int>(
                     offsets_a, "block_offsets");
                 std::vector<int> labels;
                 int n_cluster = 0;
                 {
                     py::gil_scoped_release release;
                     labels = s.ConfiguredLinearMaterialCandidateClusters(
                         candidates, offsets, requested_clusters, n_cluster);
                 }
                 py::dict out;
                 out["labels"] = to_numpy_1d(labels);
                 out["n_cluster"] = n_cluster;
                 return out;
             }, py::arg("candidate_dofs"), py::arg("block_offsets"),
             py::arg("requested_clusters"),
             "Assign packed HDiv element blocks to dominant nodes of the native charge H-matrix cluster tree.")
        .def("reduce_configured_candidate_schur",
             [](RadHACApKChargeGram& s, double inv_chi,
                I32Array candidate_a, F64Array rhs_a, F64Array state_a,
                F64Array response_a, F64Array adjoints_a,
                double tol, int maxit, int solve_batch_size,
                bool mass_riesz) {
                 auto candidates = to_1d_vector<int>(
                     candidate_a, "candidate_dofs");
                 auto rhs = to_1d_vector<double>(rhs_a, "rhs");
                 auto state = to_1d_vector<double>(state_a, "state");
                 const auto response_view = response_a.request();
                 const auto adjoint_view = adjoints_a.request();
                 if (response_view.ndim != 2 || response_view.shape[0] < 1 ||
                     response_view.shape[1] != s.ConfiguredNFace() ||
                     adjoint_view.ndim != 2 ||
                     adjoint_view.shape[0] != response_view.shape[0] ||
                     adjoint_view.shape[1] != response_view.shape[1])
                     throw std::invalid_argument(
                         "response_matrix and adjoints must share shape (n_response, configured_n_face)");
                 const auto* response_data =
                     static_cast<const double*>(response_view.ptr);
                 const auto* adjoint_data =
                     static_cast<const double*>(adjoint_view.ptr);
                 std::vector<double> response(
                     response_data, response_data+response_view.size);
                 std::vector<double> adjoints(
                     adjoint_data, adjoint_data+adjoint_view.size);
                 RadHACApKChargeGram::CandidateSchurReduction reduced;
                 {
                     py::gil_scoped_release release;
                     reduced = s.ReduceConfiguredCandidateSchur(
                         inv_chi, candidates, rhs, state, response, adjoints,
                         static_cast<int>(response_view.shape[0]),
                         tol, maxit, solve_batch_size, mass_riesz);
                 }
                 py::dict out;
                 out["schur"] = to_numpy_2d(
                     reduced.schur,reduced.n_candidate,reduced.n_candidate);
                 out["rhs"] = to_numpy_1d(reduced.rhs);
                 out["response"] = to_numpy_2d(
                     reduced.response,reduced.n_response,reduced.n_candidate);
                 out["iters"] = py::cast(reduced.iterations);
                 out["coupling_mode_iters"] =
                     py::cast(reduced.coupling_mode_iterations);
                 out["coupling_rank"] = reduced.coupling_rank;
                 out["coupling_relative_truncation_error"] =
                     reduced.coupling_relative_truncation_error;
                 out["operator_s"] = reduced.operator_s;
                 out["solve_s"] = reduced.solve_s;
                 out["contraction_s"] = reduced.contraction_s;
                 return out;
             }, py::arg("inv_chi"), py::arg("candidate_dofs"),
             py::arg("rhs"), py::arg("state"),
             py::arg("response_matrix"), py::arg("adjoints"),
             py::arg("tol") = 1e-9, py::arg("maxit") = 5000,
             py::arg("solve_batch_size") = 64,
             py::arg("mass_riesz") = true,
             "Fuse candidate A*e columns, native coupling-row TSVD, constrained active solves, and reduced Schur/response contractions.")
        .def("_reduce_configured_candidate_directional_schur",
             [](RadHACApKChargeGram& s, double inv_chi,
                I32Array candidate_a, I32Array offsets_a,
                F64Array directions_a, F64Array rhs_a, F64Array state_a,
                F64Array response_a, F64Array adjoints_a,
                double tol, int maxit, int solve_batch_size,
                bool mass_riesz) {
                 auto candidates = to_1d_vector<int>(
                     candidate_a, "candidate_dofs");
                 auto offsets = to_1d_vector<int>(offsets_a, "block_offsets");
                 auto directions = to_1d_vector<double>(
                     directions_a, "directions");
                 auto rhs = to_1d_vector<double>(rhs_a, "rhs");
                 auto state = to_1d_vector<double>(state_a, "state");
                 const auto response_view = response_a.request();
                 const auto adjoint_view = adjoints_a.request();
                 if (response_view.ndim != 2 || response_view.shape[0] < 1 ||
                     response_view.shape[1] != s.ConfiguredNFace() ||
                     adjoint_view.ndim != 2 ||
                     adjoint_view.shape[0] != response_view.shape[0] ||
                     adjoint_view.shape[1] != response_view.shape[1])
                     throw std::invalid_argument(
                         "response_matrix and adjoints must share shape (n_response, configured_n_face)");
                 const auto* response_data =
                     static_cast<const double*>(response_view.ptr);
                 const auto* adjoint_data =
                     static_cast<const double*>(adjoint_view.ptr);
                 std::vector<double> response(
                     response_data, response_data+response_view.size);
                 std::vector<double> adjoints(
                     adjoint_data, adjoint_data+adjoint_view.size);
                 RadHACApKChargeGram::CandidateSchurReduction reduced;
                 {
                     py::gil_scoped_release release;
                     reduced = s.ReduceConfiguredCandidateDirectionalSchur(
                         inv_chi, candidates, offsets, directions, rhs, state,
                         response, adjoints,
                         static_cast<int>(response_view.shape[0]),
                         tol, maxit, solve_batch_size, mass_riesz);
                 }
                 py::dict out;
                 out["schur"] = to_numpy_2d(
                     reduced.schur,reduced.n_candidate,reduced.n_candidate);
                 out["rhs"] = to_numpy_1d(reduced.rhs);
                 out["response"] = to_numpy_2d(
                     reduced.response,reduced.n_response,reduced.n_candidate);
                 out["iters"] = py::cast(reduced.iterations);
                 out["coupling_mode_iters"] =
                     py::cast(reduced.coupling_mode_iterations);
                 out["coupling_rank"] = reduced.coupling_rank;
                 out["coupling_relative_truncation_error"] =
                     reduced.coupling_relative_truncation_error;
                 out["operator_s"] = reduced.operator_s;
                 out["solve_s"] = reduced.solve_s;
                 out["contraction_s"] = reduced.contraction_s;
                 return out;
             }, py::arg("inv_chi"), py::arg("candidate_dofs"),
             py::arg("block_offsets"), py::arg("directions"),
             py::arg("rhs"), py::arg("state"),
             py::arg("response_matrix"), py::arg("adjoints"),
             py::arg("tol") = 1e-5, py::arg("maxit") = 5000,
             py::arg("solve_batch_size") = 64,
             py::arg("mass_riesz") = true,
             "Internal proposal-only one-Ritz-direction-per-element Schur reduction.")
        .def("apply_configured_mass_riesz",
             [](RadHACApKChargeGram& s, F64Array rhs_a) {
                 const auto input = array_1d_view<double>(rhs_a, "rhs");
                 std::vector<double> y;
                 {
                     py::gil_scoped_release release;
                     std::vector<double> rhs(input.data, input.data + input.size);
                     y = s.ApplyConfiguredMassRiesz(rhs);
                 }
                 return to_numpy_1d(y);
             }, py::arg("rhs"),
             "Apply the configured persistent mass-Riesz map in C++.")
        .def("solve_configured_linear_material_mass_riesz",
             [](RadHACApKChargeGram& s, double inv_chi, F64Array rhs_a,
                double tol, int maxit, bool symmetric, py::object x0_obj, py::object memory_budget) {
                 if(py::isinstance<py::bool_>(memory_budget))throw py::value_error("Compensated memory budget must not be bool");
                 const auto compensated_memory_mb=py::cast<std::size_t>(memory_budget);
                 if(compensated_memory_mb>512)throw py::value_error("Compensated memory budget exceeds 512 MiB");
                 const auto rhs_view = array_1d_view<double>(rhs_a, "rhs");
                 Array1DView<double> x0_view;
                 std::optional<F64Array> x0_array;
                 if (!x0_obj.is_none()) {
                     x0_array.emplace(py::cast<F64Array>(x0_obj));
                     x0_view = array_1d_view<double>(*x0_array, "x0");
                 }
                 int iters = 0;
                 std::vector<double> m;
                 {
                     py::gil_scoped_release release;
                     std::vector<double> rhs(rhs_view.data, rhs_view.data + rhs_view.size);
                     std::vector<double> x0;
                     const std::vector<double>* x0_ptr = nullptr;
                     if (x0_view.data) {
                         x0.assign(x0_view.data, x0_view.data + x0_view.size);
                         x0_ptr = &x0;
                     }
                     m = s.SolveConfiguredLinearMaterial(inv_chi, rhs, tol, maxit, iters,
                                                         /*mass_riesz=*/true, symmetric, x0_ptr, compensated_memory_mb*(std::size_t(1)<<20));
                 }
                 py::dict d;
                 d["m"] = to_numpy_1d(m);
                 d["iters"] = iters;
                 d["timings"] = solve_timings_dict(s);
                 return d;
             },
             py::arg("inv_chi"), py::arg("rhs"), py::arg("tol") = 1e-8,
             py::arg("maxit") = 5000, py::arg("symmetric") = true, py::arg("x0") = py::none(), py::arg("compensated_memory_mb") = 0,
             "Solve with the configured charge map and mass matrix; only vectors cross Python.")
        .def("solve_configured_linear_material_auto_prec",
             [](RadHACApKChargeGram& s, double inv_chi, F64Array rhs_a,
                double tol, int maxit, py::object x0_obj) {
                 const auto rhs_view = array_1d_view<double>(rhs_a, "rhs");
                 Array1DView<double> x0_view;
                 std::optional<F64Array> x0_array;
                 if (!x0_obj.is_none()) {
                     x0_array.emplace(py::cast<F64Array>(x0_obj));
                     x0_view = array_1d_view<double>(*x0_array, "x0");
                 }
                 int iters = 0;
                 double pmin = 0.0, pmax = 0.0;
                 std::vector<double> m;
                 {
                     py::gil_scoped_release release;
                     std::vector<double> rhs(rhs_view.data, rhs_view.data + rhs_view.size);
                     std::vector<double> x0;
                     const std::vector<double>* x0_ptr = nullptr;
                     if (x0_view.data) {
                         x0.assign(x0_view.data, x0_view.data + x0_view.size);
                         x0_ptr = &x0;
                     }
                     m = s.SolveConfiguredLinearMaterialAutoPrec(
                         inv_chi, rhs, tol, maxit, iters, pmin, pmax, x0_ptr);
                 }
                 py::dict d;
                 d["m"] = to_numpy_1d(m);
                 d["iters"] = iters;
                 d["prec_min"] = pmin;
                 d["prec_max"] = pmax;
                 d["timings"] = solve_timings_dict(s);
                 return d;
             },
             py::arg("inv_chi"), py::arg("rhs"), py::arg("tol") = 1e-9,
             py::arg("maxit") = 5000, py::arg("x0") = py::none(),
             "Build the configured Jacobi preconditioner and solve in C++; only vectors cross Python.")
        .def("solve_configured_linear_material_auto_prec_many",
             [](RadHACApKChargeGram& s, double inv_chi, F64Array rhs_a,
                double tol, int maxit, int cluster_coarse_size,
                int cluster_deflation_size, int recycle_size,
                bool mass_riesz,
                py::object x0_obj) {
                 const auto rhs_view = rhs_a.request();
                 if (rhs_view.ndim != 2 || rhs_view.shape[0] < 1 ||
                     rhs_view.shape[1] != s.ConfiguredNFace())
                     throw std::invalid_argument(
                         "rhs must have shape (nrhs, configured_n_face)");
                 std::optional<F64Array> x0_array;
                 std::vector<double> x0;
                 if (!x0_obj.is_none()) {
                     x0_array.emplace(py::cast<F64Array>(x0_obj));
                     const auto x0_view = x0_array->request();
                     if (x0_view.ndim != 2 ||
                         x0_view.shape[0] != rhs_view.shape[0] ||
                         x0_view.shape[1] != rhs_view.shape[1])
                         throw std::invalid_argument(
                             "x0 must have the same shape as rhs");
                     const auto* x0_data = static_cast<const double*>(x0_view.ptr);
                     x0.assign(x0_data, x0_data + x0_view.size);
                 }
                 const int nrhs = static_cast<int>(rhs_view.shape[0]);
                 const int nface = static_cast<int>(rhs_view.shape[1]);
                 std::vector<int> iters;
                 double pmin = 0.0, pmax = 0.0;
                 double coarse_setup_s = 0.0, projection_s = 0.0;
                 int coarse_dim = 0, recycle_dim = 0;
                 std::vector<double> m;
                 {
                     py::gil_scoped_release release;
                     const auto* rhs_ptr = static_cast<const double*>(rhs_view.ptr);
                     std::vector<double> rhs(rhs_ptr, rhs_ptr + rhs_view.size);
                     const std::vector<double>* x0_ptr = nullptr;
                     if (x0_array) x0_ptr = &x0;
                     m = s.SolveConfiguredLinearMaterialAutoPrecMany(
                         inv_chi, rhs, nrhs, tol, maxit,
                         cluster_coarse_size, cluster_deflation_size,
                         recycle_size, iters,
                         pmin, pmax, coarse_dim, recycle_dim,
                         coarse_setup_s, projection_s, mass_riesz, x0_ptr);
                 }
                 py::dict d;
                 d["m"] = to_numpy_2d(m, nrhs, nface);
                 d["iters"] = py::cast(iters);
                 d["prec_min"] = pmin;
                 d["prec_max"] = pmax;
                 d["coarse_dim"] = coarse_dim;
                 d["recycle_dim"] = recycle_dim;
                 d["coarse_setup_s"] = coarse_setup_s;
                 d["projection_s"] = projection_s;
                 d["last_rhs_timings"] = solve_timings_dict(s);
                 return d;
             },
             py::arg("inv_chi"), py::arg("rhs"), py::arg("tol") = 1e-9,
             py::arg("maxit") = 5000, py::arg("cluster_coarse_size") = 0,
             py::arg("cluster_deflation_size") = 0,
             py::arg("recycle_size") = 0,
             py::arg("mass_riesz") = false, py::arg("x0") = py::none(),
             "Solve row-major shared-operator right-hand sides in one native call, "
             "with optional batched mass-Riesz preconditioning, a bounded shared "
             "independent-CG traversal, and true-residual convergence. A single "
             "mass-Riesz RHS uses the lower-overhead scalar kernel. Cluster "
             "deflation is opt-in because it is not a CPU "
             "speedup on the measured study system.")
        .def("configured_field_functional_rows",
             [](const RadHACApKChargeGram& s, F64Array observations_a,
                F64Array weights_a) {
                 const auto observations = observations_a.request();
                 const auto weights = weights_a.request();
                 if (observations.ndim != 2 || observations.shape[0] < 1 ||
                     observations.shape[1] != 3)
                     throw std::invalid_argument(
                         "observations must have shape (n_observations,3)");
                 if (weights.ndim != 3 || weights.shape[0] < 1 ||
                     weights.shape[1] != observations.shape[0] ||
                     weights.shape[2] != 3)
                     throw std::invalid_argument(
                         "weights must have shape (n_rows,n_observations,3)");
                 const auto* observation_data =
                     static_cast<const double*>(observations.ptr);
                 const auto* weight_data =
                     static_cast<const double*>(weights.ptr);
                 std::vector<double> rows;
                 {
                     py::gil_scoped_release release;
                     rows = s.ConfiguredFieldFunctionalRows(
                         std::vector<double>(
                             observation_data,
                             observation_data+observations.size),
                         std::vector<double>(weight_data,
                                             weight_data+weights.size),
                         static_cast<int>(weights.shape[0]));
                 }
                 return to_numpy_2d(
                     rows,static_cast<int>(weights.shape[0]),
                     s.ConfiguredNFace());
             }, py::arg("observations"), py::arg("weights"),
             "Build exact row-major flat-TET H-field functionals directly "
             "from the sparse configured charge map and analytic TET/TRI kernel.")
        .def("configured_field_functional_rows_directional_derivative",
             [](const RadHACApKChargeGram& s, F64Array observations_a,
                F64Array weights_a, F64Array cell_velocity_a,
                F64Array face_velocity_a) {
                 const auto observations=observations_a.request();
                 const auto weights=weights_a.request();
                 const auto cells=cell_velocity_a.request();
                 const auto faces=face_velocity_a.request();
                 if(observations.ndim!=2||observations.shape[0]<1||observations.shape[1]!=3)
                     throw std::invalid_argument(
                         "observations must have shape (n_observations,3)");
                 if(weights.ndim!=3||weights.shape[0]<1
                    ||weights.shape[1]!=observations.shape[0]||weights.shape[2]!=3)
                     throw std::invalid_argument(
                         "weights must have shape (n_rows,n_observations,3)");
                 if(cells.ndim!=4||cells.shape[0]<1||cells.shape[2]!=4
                    ||cells.shape[3]!=3)
                     throw std::invalid_argument(
                         "cell_vertex_velocity must have shape (n_modes,ncell,4,3)");
                 if(faces.ndim!=4||faces.shape[0]!=cells.shape[0]
                    ||faces.shape[2]!=3||faces.shape[3]!=3)
                     throw std::invalid_argument(
                         "face_vertex_velocity must have shape (n_modes,nface,3,3)");
                 const auto* observation_data=static_cast<const double*>(observations.ptr);
                 const auto* weight_data=static_cast<const double*>(weights.ptr);
                 const auto* cell_data=static_cast<const double*>(cells.ptr);
                 const auto* face_data=static_cast<const double*>(faces.ptr);
                 std::vector<double> derivative;
                 {
                     py::gil_scoped_release release;
                     derivative=s.ConfiguredFieldFunctionalRowsDirectionalDerivative(
                         std::vector<double>(observation_data,
                                             observation_data+observations.size),
                         std::vector<double>(weight_data,weight_data+weights.size),
                         static_cast<int>(weights.shape[0]),
                         static_cast<int>(cells.shape[0]),
                         std::vector<double>(cell_data,cell_data+cells.size),
                         std::vector<double>(face_data,face_data+faces.size));
                 }
                 py::array_t<double> output({cells.shape[0],weights.shape[0],
                                             static_cast<py::ssize_t>(s.ConfiguredNFace())});
                 std::memcpy(output.mutable_data(),derivative.data(),
                             derivative.size()*sizeof(double));
                 return output;
             },py::arg("observations"),py::arg("weights"),
             py::arg("cell_vertex_velocity"),py::arg("face_vertex_velocity"),
             "Differentiate configured flat-TET H-field rows for a batch of "
             "GetTrafo velocity modes in the analytic C++ Laplace kernel.")
        .def("configured_field_values_shape_derivative",
             [](const RadHACApKChargeGram& s, F64Array observations_a,
                F64Array magnetization_a,
                F64Array magnetization_jacobian_a,
                F64Array cell_velocity_a, F64Array face_velocity_a) {
                 const auto observations = observations_a.request();
                 const auto magnetization = magnetization_a.request();
                 const auto jacobian = magnetization_jacobian_a.request();
                 const auto cells = cell_velocity_a.request();
                 const auto faces = face_velocity_a.request();
                 if (observations.ndim != 2 || observations.shape[0] < 1
                     || observations.shape[1] != 3)
                     throw std::invalid_argument(
                         "observations must have shape (n_observations,3)");
                 if (magnetization.ndim != 1
                     || jacobian.ndim != 2
                     || jacobian.shape[1] != magnetization.shape[0])
                     throw std::invalid_argument(
                         "state arrays must have shape (n_face) and (n_modes,n_face)");
                 if (cells.ndim != 4 || cells.shape[0] != jacobian.shape[0]
                     || cells.shape[2] != 4 || cells.shape[3] != 3
                     || faces.ndim != 4 || faces.shape[0] != cells.shape[0]
                     || faces.shape[2] != 3 || faces.shape[3] != 3)
                     throw std::invalid_argument(
                         "velocity arrays must have flat-TET batched shapes");
                 const auto* observation_data =
                     static_cast<const double*>(observations.ptr);
                 const auto* state_data =
                     static_cast<const double*>(magnetization.ptr);
                 const auto* jacobian_data =
                     static_cast<const double*>(jacobian.ptr);
                 const auto* cell_data = static_cast<const double*>(cells.ptr);
                 const auto* face_data = static_cast<const double*>(faces.ptr);
                 std::vector<double> derivative;
                 {
                     py::gil_scoped_release release;
                     derivative = s.ConfiguredFieldValuesShapeDerivative(
                         std::vector<double>(
                             observation_data,
                             observation_data+observations.size),
                         std::vector<double>(
                             state_data, state_data+magnetization.size),
                         std::vector<double>(
                             jacobian_data, jacobian_data+jacobian.size),
                         static_cast<int>(jacobian.shape[0]),
                         std::vector<double>(cell_data, cell_data+cells.size),
                         std::vector<double>(face_data, face_data+faces.size));
                 }
                 py::array_t<double> output({
                     jacobian.shape[0], observations.shape[0],
                     py::ssize_t(3)});
                 std::memcpy(output.mutable_data(), derivative.data(),
                             derivative.size()*sizeof(double));
                 return output;
             }, py::arg("observations"), py::arg("magnetization"),
             py::arg("magnetization_jacobian"),
             py::arg("cell_vertex_velocity"),
             py::arg("face_vertex_velocity"),
             "Evaluate total fixed-point field tangents C*dm+dC*m for "
             "flat-TET GetTrafo modes with exact analytic source kernels.")
        .def("create_field_evaluator",
             [](const RadHACApKChargeGram& s, F64Array magnetization_a,
                int leaf_size, double theta, std::size_t tree_min_sources,
                std::size_t auto_min_work, double tree_relative_tolerance,
                int probe_count) {
                 const auto input = array_1d_view<double>(magnetization_a, "magnetization");
                 rad_hdiv::FieldEvaluatorOptions options;
                 options.leaf_size = leaf_size;
                 options.theta = theta;
                 options.tree_min_sources = tree_min_sources;
                 options.auto_min_work = auto_min_work;
                 options.tree_relative_tolerance = tree_relative_tolerance;
                 options.probe_count = probe_count;
                 std::shared_ptr<rad_hdiv::HDivFieldEvaluator> evaluator;
                 {
                     py::gil_scoped_release release;
                     std::vector<double> magnetization(input.data, input.data + input.size);
                     evaluator = s.CreateConfiguredFieldEvaluator(magnetization, options);
                 }
                 return evaluator;
             },
             py::arg("magnetization"), py::arg("leaf_size") = 32,
             py::arg("theta") = 0.05, py::arg("tree_min_sources") = 256,
             py::arg("auto_min_work") = 500000000,
             py::arg("tree_relative_tolerance") = 1.0e-5, py::arg("probe_count") = 16,
             "Materialize the persistent BDM1/BDM2 field source from the configured C++ operator.")
        .def("create_planar_field_evaluator",
             [](const RadHACApKChargeGram& s, F64Array magnetization_a) {
                 const auto input = array_1d_view<double>(magnetization_a, "magnetization");
                 std::shared_ptr<rad_planar_charges::PlanarFieldEvaluator> evaluator;
                 {
                     py::gil_scoped_release release;
                     std::vector<double> magnetization(input.data, input.data + input.size);
                     evaluator = s.CreateConfiguredPlanarFieldEvaluator(magnetization);
                 }
                 return evaluator;
             }, py::arg("magnetization"),
             "Materialize the persistent planar HDiv field/Az source in C++.")
        .def("stats", [](RadHACApKChargeGram& s) {
                 const RadHACApKStats& st = s.GetStats();
                 py::dict d;
                 d["n_dof"] = st.n_dof; d["n_leaves"] = st.n_leaves; d["n_lowrank"] = st.n_lowrank;
                 d["n_dense"] = st.n_dense; d["max_rank"] = st.max_rank;
                 d["compression"] = st.compression; d["build_time"] = st.build_time;
                 d["memory_mb"] = st.memory_mb; d["dense_memory_mb"] = st.dense_memory_mb;
                 d["build_prep_s"] = st.t_prep; d["build_cluster_s"] = st.t_cluster;
                 d["build_leafgen_s"] = st.t_leafgen; d["build_fill_s"] = st.t_fill; d["build_diag_s"] = st.t_diag;
                 for (const auto& kv : s.HexCacheStats()) d[kv.first.c_str()] = kv.second;
                 return d;
             }, "H-matrix stats dict.");

    // ========================================================================
    // Object Creation
    // ========================================================================






    using MaterialArray = py::array_t<double>;
    using MaterialBatch = py::array_t<double, py::array::c_style | py::array::forcecast>;
    py::class_<Material>(m, "Material")
        .def("Magnetization", [](const Material& material, MaterialArray H, const std::string& component) {
            return radia_material_ext::EvaluateMaterialMagnetization(material.Key(), component, std::move(H));
        }, py::arg("H"), py::arg("component") = "m")
        .def("SaveState", [](const Material& material) {
            return radia_material_ext::SaveHysteresisState(material.Key());
        })
        .def("RestoreState", [](const Material& material, MaterialArray state) {
            radia_material_ext::RestoreHysteresisState(material.Key(), std::move(state));
        }, py::arg("state"))
        .def("CommitState", [](const Material& material) {
            radia_material_ext::CommitHysteresisState(material.Key());
        })
        .def("ReversibleReluctivity", [](const Material& material) {
            return radia_material_ext::HysteresisReversibleReluctivity(material.Key());
        })
        .def("Irreversible", [](const Material& material, MaterialArray B) {
            return radia_material_ext::HysteresisIrreversibleResponse(material.Key(), std::move(B));
        }, py::arg("B"))
        .def("ForwardBatch", [](const Material& material, MaterialBatch B, MaterialBatch states) {
            return radia_material_ext::EvaluateHysteresisBatch(material.Key(), std::move(B), std::move(states));
        }, py::arg("B"), py::arg("states"))
        .def("CommitBatch", [](const Material& material, MaterialBatch B, MaterialBatch states) {
            return radia_material_ext::CommitHysteresisBatch(material.Key(), std::move(B), std::move(states));
        }, py::arg("B"), py::arg("states"));

    using NativeTransformation = radia_transform::Transformation;
    py::class_<NativeTransformation>(m, "Transformation")
        .def("__mul__", &NativeTransformation::Multiply, py::is_operator());
    m.def("Translation", &NativeTransformation::Translation, py::arg("vector"));
    m.def("Rotation", &NativeTransformation::Rotation,
          py::arg("point"), py::arg("axis"), py::arg("angle"));
    m.def("Mirror", &NativeTransformation::Mirror, py::arg("point"));

    py::class_<Object>(m, "Object", "Base class for native Radia objects.")
        .def("Copy", &Object::Copy)
        .def_property("mat", &Object::GetMaterial, &Object::SetMaterial)
        .def_property_readonly("center", [](const Object& object) -> py::object {
            auto value = radia_objects_ext::ObjectMagnetization(object.Key());
            if (!py::isinstance<py::dict>(value)) {
                throw py::value_error("center requires a single geometry element");
            }
            return value.cast<py::dict>()["center"];
        })
        .def_property("magnetization", [](const Object& object) -> py::object {
            auto value = radia_objects_ext::ObjectMagnetization(object.Key());
            if (py::isinstance<py::dict>(value)) {
                auto vector = value.cast<py::dict>()["magnetization"];
                if (dynamic_cast<const radia_objects::Compound*>(&object) == nullptr) {
                    return vector;
                }
                py::list vectors;
                vectors.append(vector);
                return vectors;
            }
            py::list vectors;
            for (auto row : value.cast<py::list>()) vectors.append(row.cast<py::tuple>()[1]);
            return vectors;
        }, [](const Object& object, py::array_t<double> value) {
            if (value.ndim() != 1 || value.size() != 3) {
                throw py::value_error("magnetization requires three components");
            }
            radia_objects_ext::SetObjectMagnetization(object.Key(), std::move(value));
        })
        .def_property_readonly("volume", [](const Object& object) {
            double volume = 0.0;
            check_error(RadObjGeoVol(&volume, object.Key()));
            return volume;
        })
        .def_property_readonly("ndof", [](const Object& object) {
            int ndof = 0;
            check_error(RadObjDegFre(&ndof, object.Key()));
            return ndof;
        })
        .def("Transform", [](const Object& object, const NativeTransformation& transform) {
            radia_transform::TransformObject(object.Key(), transform.Key());
        }, py::arg("transform"))
        .def("Move", [](const Object& object, py::array_t<double> vector) {
            auto transform = NativeTransformation::Translation(std::move(vector));
            radia_transform::TransformObject(object.Key(), transform.Key());
        }, py::arg("vector"))
        .def("Rotate", [](const Object& object, py::array_t<double> point,
                          py::array_t<double> axis, double angle) {
            auto transform = NativeTransformation::Rotation(std::move(point), std::move(axis), angle);
            radia_transform::TransformObject(object.Key(), transform.Key());
        }, py::arg("point"), py::arg("axis"), py::arg("angle"))
        .def("Mirror", [](const Object& object, const py::array_t<double>& point) {
            auto transform = NativeTransformation::Mirror(point);
            radia_transform::TransformObject(object.Key(), transform.Key());
        }, py::arg("point"))
        .def("ScaleCurrent", [](const Object& object, double factor) {
            check_error(RadObjScaleCur(object.Key(), factor));
        }, py::arg("factor"));

    py::class_<radia_objects::Compound, Object>(m, "Compound")
        .def(py::init<const py::iterable&>(), py::arg("members"))
        .def_static("FromMesh", [](py::object mesh, py::object material, py::object magnetization,
                                  py::object material_filter) {
            return py::module_::import("radia.netgen_mesh_import").attr("_compound_from_mesh")(
                std::move(mesh), std::move(material), std::move(magnetization), std::move(material_filter));
        }, py::arg("mesh"), py::kw_only(), py::arg("material") = py::none(),
           py::arg("magnetization") = py::make_tuple(0., 0., 0.),
           py::arg("material_filter") = py::none(),
           "Build owning elements in Netgen order. Magnetization may be a vector or a callable of the element index.")
        .def("Add", &radia_objects::Compound::Add, py::arg("member"))
        .def_property_readonly("members", &radia_objects::Compound::Members)
        .def("__len__", [](const radia_objects::Compound& compound) {
            return compound.Members().size();
        })
        .def("__iter__", [](const radia_objects::Compound& compound) {
            return py::iter(compound.Members());
        });

    py::class_<radia_objects::Hexahedron, Object>(
        m, "Hexahedron", "Eight-vertex hexahedron with magnetization in A/m.")
        .def(py::init<py::list, py::array_t<double>>(),
             py::arg("vertices"), py::arg("magnetization") = py::make_tuple(0., 0., 0.));

    py::class_<radia_objects::Tetrahedron, Object>(m, "Tetrahedron", "Four-vertex tetrahedron with magnetization in A/m.")
        .def(py::init<py::list, py::array_t<double>>(),
             py::arg("vertices"), py::arg("magnetization") = py::make_tuple(0., 0., 0.));

    py::class_<radia_objects::TetrahedronCurrent, Object>(
        m, "TetrahedronCurrent", "Tetrahedron with a constant current density in A/m^2.")
        .def(py::init<py::list, py::array_t<double>>(),
             py::arg("vertices"), py::arg("current_density"));

    py::class_<radia_objects::Prism, Object>(m, "Prism", "Six-vertex triangular prism with magnetization in A/m.")
        .def(py::init<py::list, py::array_t<double>>(),
             py::arg("vertices"), py::arg("magnetization") = py::make_tuple(0., 0., 0.));

    py::class_<radia_objects::Pyramid, Object>(
        m, "Pyramid", "Five-vertex pyramid with fixed magnetization in A/m.")
        .def(py::init<py::list, py::array_t<double>>(),
             py::arg("vertices"), py::arg("magnetization"));

    py::class_<radia_objects::BackgroundField, Object>(
        m, "BackgroundField", "Applied field from a callable returning B in tesla.")
        .def(py::init<py::function>(), py::arg("callback"))
        .def("Copy", &radia_objects::BackgroundField::Copy);

    // ========================================================================
    // Field Computation
    // ========================================================================


    // Exercise legacy reflection and multiplicity records without restoring the public legacy API.
    m.def("_test_field_source_reflection", [](py::handle object, int multiplicity, int sign) {
        if(multiplicity<1 || (sign!=1 && sign!=-1))
            throw py::value_error("Invalid reflection multiplicity or field sign");
        double point[] = {0.,0.,0.};
        double normal[] = {1.,0.,0.};
        radia_transform::Transformation transform(rad.SetPlaneSym(point,3,normal,3,sign));
        if(transform.Key()<=0 || !rad.ApplySymmetry(SourceKey(object),transform.Key(),multiplicity))
            throw std::runtime_error("Could not apply test reflection");
    });

    using rad_classic_field::FieldSourceSnapshot;
    py::class_<FieldSourceSnapshot>(m, "FieldSourceSnapshot")
        .def_property_readonly("SchemaVersion", [](const FieldSourceSnapshot&) {
            return FieldSourceSnapshot::SchemaVersion;
        })
        .def_property_readonly("Buffers", [](const FieldSourceSnapshot& snapshot) {
            const auto frombuffer = py::module_::import("numpy").attr("frombuffer");
            py::dict result;
            snapshot.Buffers([&](const char* name, const auto& rows) {
                using Row = typename std::decay_t<decltype(rows)>::value_type;
                using Value = typename Row::value_type;
                constexpr auto width = std::tuple_size_v<Row>;
                const auto bytes = py::bytes(rows.empty() ? "" : reinterpret_cast<const char*>(rows.data()),
                                             rows.size()*sizeof(Row));
                result[py::str(name)] = frombuffer(bytes, py::dtype::of<Value>())
                    .attr("reshape")(py::make_tuple(rows.size(),width));
            });
            return result;
        })
        .def("Evaluate", [](const FieldSourceSnapshot& snapshot, std::string selector,
                            py::array_t<double, py::array::c_style | py::array::forcecast> points) {
            if(selector.empty()) throw py::value_error("Select B or H");
            bool b = false, h = false;
            std::vector<int> components;
            for(std::size_t index=0; index<selector.size(); ++index) {
                const char field = char(std::tolower(static_cast<unsigned char>(selector[index])));
                if(field!='b' && field!='h') throw py::value_error("Select B or H");
                b |= field=='b';
                h |= field=='h';
                const int base = field=='b' ? 0 : 3;
                if(index+1<selector.size()) {
                    const char axis = char(std::tolower(static_cast<unsigned char>(selector[index+1])));
                    if(axis>='x' && axis<='z') {
                        components.push_back(base+axis-'x');
                        ++index;
                        continue;
                    }
                }
                for(int axis=0;axis<3;++axis) components.push_back(base+axis);
            }
            const bool single = points.ndim()==1 && points.shape(0)==3;
            if(!single && (points.ndim()!=2 || points.shape(1)!=3))
                throw py::value_error("Points must have shape (3,) or (N, 3)");
            const py::ssize_t count = single ? 1 : points.shape(0);
            const auto width = py::ssize_t(components.size());
            if(single && width==1)
                return py::object(py::float_(snapshot.Evaluate(points.data(),b,h)[components[0]]));
            std::vector<py::ssize_t> shape;
            if(single) shape.push_back(width);
            else {
                shape.push_back(count);
                if(width!=1) shape.push_back(width);
            }
            py::array_t<double> output(shape);
            auto* target = output.mutable_data();
            for(py::ssize_t i=0;i<count;++i) {
                const auto field = snapshot.Evaluate(points.data()+3*i,b,h);
                for(int component : components) *target++ = field[component];
            }
            return py::object(std::move(output));
        }, py::arg("selector"), py::arg("points"),
           "Evaluate B in tesla and H in A/m at points in metres using the captured source tree.");
    m.def("ExportFieldSources", [](py::handle object) {
        return std::make_unique<FieldSourceSnapshot>(rad, SourceKey(object));
    }, py::arg("obj"), "Capture an immutable classic B/H source snapshot.");

    m.def("Field", [](py::handle obj, std::string field_type,
                       py::array_t<double, py::array::c_style | py::array::forcecast> points) {
        return radia_field::Field(SourceKey(obj), std::move(field_type), std::move(points));
    },
          py::arg("obj"), py::arg("field_type"), py::arg("points"),
          R"pbdoc(
              Compute field at single point or multiple points.

              Auto-detects single vs batch from input shape:
              - Shape (3,): single point evaluation
              - Shape (N, 3): batch evaluation (TaskManager-parallelized)

              Distant B/H pairs for uniformly magnetized polyhedra use fixed
              Gauss equivalent sources. Rectangular current blocks use the
              equivalent-source rule where the point count is economical.
              The per-source truncation target is 1e-10 times the leading-order
              field scale without its angular factor, |M| V/(4*pi*r^3) for a
              magnet and |J| V/(4*pi*r^2) for a current block. Near a source's field null,
              error relative to the local field magnitude can exceed 1e-10.

              Args:
                  obj: Object handle
                  field_type: "b", "h", "a", "phi", "m", "bx", "by", "bz", etc.
                  points: [x,y,z] for single point, or array of shape (N,3) for batch

              Returns:
                  Single point: scalar or array [Fx, Fy, Fz]
                  Batch: array of shape (N, 3) for vector fields, (N,) for scalar fields

              Examples:
                  B = radia.Field(obj, "b", [0, 0, 0.1])        # Single point -> [Bx, By, Bz]
                  # Wrap large batches in ngsolve.TaskManager() for parallel evaluation.
                  with ngsolve.TaskManager():
                      B = radia.Field(obj, "b", points_Nx3)      # Batch -> (N, 3) array
                  phi = radia.Field(obj, "phi", points_Nx3)      # Batch scalar -> (N,) array
          )pbdoc");


    // ========================================================================
    // Materials
    // ========================================================================

    m.def("LinearMaterial", [](py::object mu_r, py::object easy_axis) {
        return Material(radia_material::LinearMaterial(std::move(mu_r), std::move(easy_axis)));
    },
          py::arg("mu_r"), py::arg("easy_axis") = py::none(),
          R"pbdoc(
              Create linear magnetic material.

              Args:
                  mu_r: Relative permeability (scalar for isotropic,
                        [mu_par, mu_perp] for anisotropic)
                  easy_axis: [ex, ey, ez] for anisotropic materials

              Returns:
                  Material handle

              Example:
                  mat = radia.LinearMaterial(1000)  # Isotropic mu_r=1000
                  mat = radia.LinearMaterial([5000, 100], [0, 0, 1])  # Anisotropic
          )pbdoc");

    m.def("NonlinearMaterial", [](const py::object& table, const py::object& formula) {
        if (table.is_none() == formula.is_none()) {
            throw py::value_error("Provide exactly one of table or formula");
        }
        if (!table.is_none()) {
            return Material(radia_material::NonlinearMaterialFromTable(table.cast<py::list>()));
        }
        return Material(radia_material_ext::NonlinearMaterialFromFormula(formula.cast<py::list>()));
    }, py::kw_only(), py::arg("table") = py::none(), py::arg("formula") = py::none(),
    R"pbdoc(
        Create an isotropic nonlinear material from [H, B] samples in A/m and T
        or from the three [susceptibility, saturation magnetization] formula pairs.
    )pbdoc");

    m.def("_test_native_apply_material", [](py::handle object, const Material& material) {
        radia_material::ApplyMaterial(SourceKey(object), material.Key());
    }, py::arg("object"), py::arg("material"));

    // NOTE: MatSIBC binding removed (2026-02-13). Use Python SIBC instead.

    // ========================================================================
    // Solver
    // ========================================================================

    m.def("Solve", [](py::handle obj, double prec, int max_iter, int method, const std::string& image) {
        return radia_solver::Solve(SourceKey(obj), prec, max_iter, method, image);
    },
          py::arg("obj"), py::arg("prec"), py::arg("max_iter"), py::arg("method") = 0,
          py::arg("image") = "",
          R"pbdoc(
              Solve magnetostatic problem.

              Args:
                  obj: Object or container handle
                  prec: Convergence precision (e.g., 0.001 = 0.1%)
                  max_iter: Maximum iterations
                  method: Legacy C++ relaxation method; only 0=LU is supported
                  image: Image symmetry string (e.g., "+x", "-z", "+x-z")
                         +x: X-axis symmetric mirror (default)
                         -z: Z-axis antisymmetric mirror
                         +x-z: X symmetric + Z antisymmetric

              Returns:
                  Tuple (residual, ?, ?, iterations)

              Mesh-backed soft iron is routed before this function to the
              HDiv-VIM solver, which owns its separate symmetric CG policy.
          )pbdoc");

    m.def("_hex_narrow_gap_pairs", [](const F64Array& targets, const F64Array& sources, bool same, double ratio) {
        if (targets.size()%81 || sources.size()%81 || !(ratio >= 1.0)) throw std::invalid_argument("Q2 HEX lattices of 27 nodes and a ratio of at least 1 are required");
        py::gil_scoped_release release;
        return HexNarrowGapPairs(targets.data(), (size_t)targets.size()/81, sources.data(), (size_t)sources.size()/81, same, ratio);
    }, py::arg("targets"), py::arg("sources"), py::arg("same"), py::arg("ratio"));
    m.def("_planar_inverse_material", &radia_planar_charges::PlanarInverseMaterial);
    m.def("_planar_cone", &radia_planar_charges::PlanarCone);
    m.def("_hdiv_cone", &radia_planar_charges::HDivCone);
    m.def("_planar_current_quadrature", &radia_planar_charges::PlanarCurrentQuadrature);
    m.def("_planar_charge_field", &radia_planar_charges::PlanarChargeField,
          py::arg("Xq"), py::arg("Q"), py::arg("P"),
          R"pbdoc(
              2D planar exterior field H at points P from a point-charge cloud
              (kernel -ln(r)/(2 pi)).  Shared by planar HDiv-VIM and dense planar helpers.
              Args:  Xq (nq,2), Q (nq,), P (nP,2) float64 -> H (nP,2) float64
          )pbdoc");

    m.def("_planar_charge_az", &radia_planar_charges::PlanarChargeAz,
          py::arg("Xq"), py::arg("Q"), py::arg("P"),
          R"pbdoc(
              2D planar out-of-plane vector potential A_z at points P from a
              point-charge cloud: A_z = mu0/(2 pi) sum_a Q_a atan2(dy, dx).
              Args:  Xq (nq,2), Q (nq,), P (nP,2) float64 -> Az (nP,) float64
          )pbdoc");

    m.def("_planar_maxwell_torque", &radia_planar_charges::PlanarMaxwellTorqueCircle,
          py::arg("Xq"), py::arg("Q"), py::arg("Rc"),
          py::arg("cx") = 0.0, py::arg("cy") = 0.0, py::arg("n") = 1440,
          py::arg("hextx") = 0.0, py::arg("hexty") = 0.0,
          R"pbdoc(
              Maxwell-stress torque per unit length about (cx,cy) on a circle of
              radius Rc in air, from a 2D point-charge cloud + uniform applied
              field (hextx,hexty): T = mu0 Rc^2 oint H_r H_phi dphi (n points).
          )pbdoc");

    m.def("_planar_maxwell_force", &radia_planar_charges::PlanarMaxwellForceCircle,
          py::arg("Xq"), py::arg("Q"), py::arg("Rc"),
          py::arg("cx") = 0.0, py::arg("cy") = 0.0, py::arg("n") = 1440,
          py::arg("hextx") = 0.0, py::arg("hexty") = 0.0,
          R"pbdoc(
              Maxwell-stress FORCE per unit length on a circle of radius Rc in air,
              from a 2D point-charge cloud + uniform applied field: Fout (2,) =
              mu0 Rc oint [H_r H - 1/2 |H|^2 n] dphi.  A uniform field gives ~0 net
              force; concatenate multiple bodies' clouds for the maglev inter-body force.
          )pbdoc");

    py::class_<radia_solver::InteractionMatrix>(m, "InteractionMatrix")
        .def(py::init<py::object, const std::string&>(),
             py::arg("obj"), py::arg("image") = "")
        .def_property_readonly("ndof", &radia_solver::InteractionMatrix::Dof)
        .def("ToDense", &radia_solver::InteractionMatrix::ToDense)
        .def("FaceGeometry", &radia_solver::InteractionMatrix::FaceGeometry);
    m.def("_test_interaction_matrix_to_dense", &radia_solver::ReadDenseInteractionMatrix);

    m.def("GetSolveStats", &radia_solver::GetSolveStats,
          R"pbdoc(
              Get solve statistics from last Solve() call.

              Returns:
                  Dictionary with:
                    - t_matrix_build: Matrix construction time [s]
                    - t_linear_solve: Linear solver time [s]
                    - linear_iterations: BiCGSTAB iterations
                    - nonl_iterations: Nonlinear iterations
          )pbdoc");

    // PreRelax REMOVED (2026-01-31) - Use InteractionMatrix() instead



    m.def("HACApKMaxThreads", []() { return std::max(1, ngcore::TaskManager::GetMaxThreads()); },
          "Maximum thread count configured for the NGSolve TaskManager.");

    m.def("GetClusterStrategy", []() -> int {
        return cHACApK_get_cluster_strategy();
    },
    "Return the current HACApK cluster strategy (0=BBOX, 1=PCA).");

    // ========================================================================
    // Utility
    // ========================================================================

    m.def("_test_delete_registry_object", [](py::handle obj) {
        return radia_utility::DeleteElement(
            py::isinstance<Material>(obj) ? MaterialKey(obj) : SourceKey(obj));
    }, py::arg("obj"));
    m.def("_test_reset_registry", &radia_utility::DeleteAllElements);

    // ========================================================================
    // Extended Object Creation
    // ========================================================================

    m.def("_analytic_extrusion", &radia_objects_ext::AnalyticExtrusion,
          py::arg("xc"), py::arg("lx"), py::arg("polygon"), py::arg("axis"),
          py::arg("magnetization"));
    m.def("_test_analytic_cylinder", &radia_objects_ext::AnalyticCylinder,
          py::arg("center"), py::arg("r"), py::arg("h"), py::arg("nseg"),
          py::arg("axis"), py::arg("magnetization"));

    using Array = py::array_t<double>;
    py::class_<radia_objects_ext::BoxCurrent, Object>(
        m, "BoxCurrent", "Rectangular current source with current density in A/m^2.")
        .def(py::init<Array, Array, Array>(),
             py::arg("center"), py::arg("size"), py::arg("current_density"));

    py::class_<radia_objects_ext::ArcCurrent, Object>(
        m, "ArcCurrent", "Circular arc current source with current density in A/m^2. Set Perturb=False to preserve exact arc geometry.")
        .def(py::init<Array, Array, Array, double, int, const std::string&, const std::string&, double, bool>(),
             py::arg("center"), py::arg("radii"), py::arg("phi"), py::arg("h"),
             py::arg("nseg"), py::arg("man_auto"), py::arg("axis"), py::arg("j"),
             py::kw_only(), py::arg("Perturb") = true);

    py::class_<radia_objects_ext::RacetrackCoil, Object>(
        m, "RacetrackCoil", "Racetrack volume-current source with current density in A/m^2. Set Perturb=False to preserve exact arc geometry.")
        .def(py::init<Array, Array, Array, double, int, const std::string&, const std::string&, double, bool>(),
             py::arg("center"), py::arg("radii"), py::arg("lengths"), py::arg("h"),
             py::arg("nseg"), py::arg("man_auto"), py::arg("axis"), py::arg("j"),
             py::kw_only(), py::arg("Perturb") = true);

    py::class_<radia_objects_ext::FilamentCurrent, Object>(
        m, "FilamentCurrent", "Polysegment filament carrying a current in amperes.")
        .def(py::init<py::list, double>(), py::arg("points"), py::arg("current"));

    m.def("_test_native_add_to_container", &radia_objects_ext::AddToCompound,
          py::arg("container"), py::arg("objects"));

    m.def("_test_native_compound", &radia_objects::CreateCompound, py::arg("members"));

    m.def("_test_native_container_members", [](py::handle object) {
        return radia_objects_ext::CompoundMembers(SourceKey(object));
    }, py::arg("object"));

    m.def("_test_native_object_magnetization", [](py::handle object) {
        return radia_objects_ext::ObjectMagnetization(SourceKey(object));
    }, py::arg("object"));

    // ========================================================================
    // Extended Materials
    // ========================================================================

    m.def("PermanentMagnet", [](double Br, double Hc, MaterialArray axis) {
        return Material(radia_material_ext::PermanentMagnet(Br, Hc, std::move(axis)));
    },
          py::arg("Br"), py::arg("Hc"), py::arg("easy_axis"),
          R"pbdoc(
              Create permanent magnet material.

              Args:
                  Br: Remanent field [T]
                  Hc: Coercive force [A/m]
                  easy_axis: Easy axis direction [ex, ey, ez]

              Returns:
                  Material handle
          )pbdoc");


    m.def("AnisotropicMaterial", [](py::list parallel, py::list perpendicular) {
        return Material(radia_material_ext::AnisotropicMaterial(std::move(parallel), std::move(perpendicular)));
    },
          py::arg("data_par"), py::arg("data_per"),
          R"pbdoc(
              Create nonlinear anisotropic material.

              Args:
                  data_par: M-H curve parallel to easy axis [[H, M], ...]
                  data_per: M-H curve perpendicular to easy axis [[H, M], ...]

              Returns:
                  Material handle
          )pbdoc");

    m.def("EnergyHysteresisMaterial", [](int K, MaterialArray chi, py::list tables, double eps) {
        return Material(radia_material_ext::EnergyHysteresisMaterial(K, std::move(chi), std::move(tables), eps));
    },
          py::arg("K"), py::arg("chi"), py::arg("f_k_tables"),
          py::arg("eps") = 1e-8,
          R"pbdoc(
              Create energy-based vector hysteresis material (Type 5).

              Refactor 2026-05-XX: Type 5 is now a thin subclass of Type 6
              (radTPlayHysteresisMaterial). The original Schur-complement
              Newton implementation (Henrotte-Egger formulation with
              per-hysteron J_k as variables) is structurally incompatible
              with Potter B-input shape functions (sign-indefinite per-k
              Hessian). The current implementation uses Type 6's 3D Newton
              with analytical Jacobian on F(B)=H(B)-H_target=0 in O(K) per
              element, while preserving the energy formulation
              W(B) = (1/2) nu_rev |B|^2 + sum_k G_k(|p_k|) as a property.

              Args:
                  K: Number of partial polarizations (play operators)
                  chi: Play thresholds chi_k = eta_k [Tesla], array of K
                      values. The "chi" naming is retained for API
                      compatibility; numerically these are the Play
                      thresholds eta_k from Hane-Sugahara identification.
                  f_k_tables: List of K tuples (r_array, f_array), shape
                      function tables.
                      r_array: |p| grid points [0, r_max], monotonically increasing.
                      f_array: f_k(|p|) shape function values (can be
                          negative for k >= 1 by Potter loop closure).
                  eps: Retained for ABI compatibility, unused. The
                      Bergqvist regularization |x|_eps had no role in the
                      rev/irrev separated formulation.

              Returns:
                  Material handle
          )pbdoc");

    using NativePlay = radia_material_ext::PlayHysteresisMaterial;
    auto native_play = py::class_<NativePlay, Material>(m, "PlayHysteresisMaterial")
        .def(py::init<int, MaterialArray, const py::list&>(),
             py::arg("K"), py::arg("eta"), py::arg("f_k_tables"))
        .def_property_readonly("nu_rev", &NativePlay::NuBound)
        .def("ReluctivityBound", &NativePlay::NuBound)
        .def("InitialState", &NativePlay::Virgin)
        .def("MaximumFluxDensity", &NativePlay::BMax)
        .def("Forward", [](const NativePlay& material, MaterialBatch B, MaterialBatch states) {
            return radia_material_ext::EvaluateHysteresisBatch(material.Key(), std::move(B), std::move(states));
        })
        .def("Commit", [](const NativePlay& material, MaterialBatch B, MaterialBatch states) {
            return radia_material_ext::CommitHysteresisBatch(material.Key(), std::move(B), std::move(states));
        });
    native_play.attr("permanent_magnet_model") = "simplified-play";
    native_play.attr("permanent_magnet_level") = 3;

    // ========================================================================
    // Extended Solver Functions
    // ========================================================================

    m.def("Solve", [](py::handle obj, double prec, int max_iter, int method,
                      int nonlinear_method, const std::string& image) {
        return radia_solver_ext::SolveWithNonlinearIteration(
            SourceKey(obj), prec, max_iter, method, nonlinear_method, image);
    },
          py::arg("obj"), py::arg("prec"), py::arg("max_iter"),
          py::arg("method") = 0, py::kw_only(),
          py::arg("nonlinear_method"), py::arg("image") = "",
          R"pbdoc(
              Solve with specific nonlinear iteration method.

              Args:
                  obj: Object handle
                  prec: Convergence precision
                  max_iter: Maximum iterations
                  method: Legacy C++ relaxation method; only 0=LU is supported
                  nonlinear_method: Nonlinear iteration method
                  image: Image symmetry string (e.g., "+x", "-z", "+x-z")

              Returns:
                  Tuple (residual, max_M, avg_M, iterations)
          )pbdoc");

    m.def("SolverConfig", &radia_solver_ext::SolverConfig,
          R"pbdoc(
              Configure solver parameters (unified API).

              All parameters are optional keyword arguments. Only specified
              parameters are changed; others retain their current values.

              Keyword Args:
                  relax_param (float): Under-relaxation (0=full step, <1=damped)
                  keep_magnetization (bool): Reuse the previous magnetization state
                  newton_method (bool): True=Newton-Raphson, False=Picard (default)
                  newton_damping (bool): Enable Newton line search damping
                  newton_damping_max_iter (int): Max line search iterations (default: 5)
                  newton_damping_min_omega (float): Minimum omega (default: 0.01)
                  b_input_newton (bool): Enable B-input hysteresis stepping
                      for supported 3-DOF dipole relaxation (default: False)
                  b_input_hantila (bool): Enable Hantila B-input stepping
                      for supported 3-DOF dipole relaxation (default: False)
                  hantila_alpha (float): Hantila polarization parameter (0=auto, default: 0)
                  hantila_relax (float): Hantila under-relaxation (0=full step, default: 0)

              Example:
                  radia.SolverConfig(relax_param=0.3)
                  radia.SolverConfig(newton_method=True, newton_damping=True,
                                   keep_magnetization=True)
                  radia.SolverConfig(b_input_newton=True)  # B-input hysteresis stepping

              HDiv, PEEC, and BEM H-matrix controls belong to their respective
              solver constructors or solve calls, not this legacy LU-state API.
          )pbdoc");

    m.def("GetSolverConfig", &radia_solver_ext::GetSolverConfig,
          R"pbdoc(
              Get current solver configuration.

              Returns:
                  Dictionary with all solver parameters:
                  - relax_param, keep_magnetization, newton_method
                  - b_input_newton, b_input_hantila, hantila_alpha, hantila_relax
                  - newton_damping, newton_damping_max_iter, newton_damping_min_omega
          )pbdoc");

    // Image symmetry functions REMOVED (2026-01-31)
    // SetIMASymmetry, BuildIMAMatrix, etc. are replaced by the unified API:
    //   radia.Solve(obj, prec, maxiter, method, image='+x-z')
    //   radia.InteractionMatrix(obj, image='+x-z')
    // The 'image' parameter specifies mirror symmetry: "+x", "-z", "+x-z", etc.

    // ========================================================================
    // Extended Field Functions
    // ========================================================================

    // FldEnr binding REMOVED (Phase C, 2026-04-16)

    py::class_<radia_field_ext::ForceSurface>(m, "ForceSurface",
        "Rectangular integration surface in the xy plane with normal +z.")
        .def(py::init<const py::array_t<double>&, const py::array_t<double>&>(),
             py::arg("center"), py::arg("size"));

    m.def("Force", &radia_field_ext::Force,
          py::arg("obj"), py::arg("surface"),
          R"pbdoc(
              Integrate the magnetic Maxwell stress over an integration shape.

              F = oint_S (1/mu0) [ (B.n) B - 0.5 |B|^2 n ] dS  [N]

              The shape carries its own normal n (ForceSurface puts the
              rectangle in the plane z = center[2] with n = +z), so the result
              is the force on the material on the -n side of the surface.

              Args:
                  obj: Object handle (the field source)
                  surface: Integration surface created with ForceSurface

              Returns:
                  Array [Fx, Fy, Fz] in newtons.  Force only -- this API does
                  not compute torque.
          )pbdoc");

    m.def("SetFieldPrecision", &radia_field_ext::SetFieldPrecision,
          py::arg("prcB"), py::arg("prcA"), py::arg("prcBInt"),
          py::arg("prcFrc"), py::arg("prcTrjCrd"), py::arg("prcTrjAng"),
          "Set field computation precision criteria.");

    m.def("SetLengthRandomization", &radia_field_ext::SetLengthRandomization,
          py::arg("on").noconvert(),
          "Enable or disable length perturbation in geometry calculations.");

    // ========================================================================
    // Extended Field Functions
    // ========================================================================

    m.def("IntegrateField", [](py::handle obj, std::string field,
                               const py::list& p1, const py::list& p2) -> py::object {
        auto v1 = to_vector(p1.cast<py::object>());
        auto v2 = to_vector(p2.cast<py::object>());
        if (v1.size() != 3 || v2.size() != 3) {
            throw std::runtime_error("Points must have 3 coordinates");
        }

        NativeDoubleResult pending;
        int nf = 0;

        if (field.empty())
            throw py::value_error("Integral field selector must include b or h");
        for (std::size_t i = 0; i < field.size(); ++i) {
            if (field[i] != 'b' && field[i] != 'h')
                throw py::value_error("Integral field selector supports b and h with optional x, y or z");
            if (i + 1 < field.size() &&
                (field[i + 1] == 'x' || field[i + 1] == 'y' || field[i + 1] == 'z'))
                ++i;
        }
        char finite_segment[] = "fin";
        check_error(RadFldInt(nullptr, &nf, SourceKey(obj), finite_segment, field.data(),
                              v1.data(), v2.data()));
        int columns = 0, rows = 0;
        const double* result = RadDoubleResultView(nf, &columns, &rows);
        if (nf > 0 && !result)
            throw std::runtime_error("Unexpected field integral result shape");

        if (nf == 1) {
            return py::cast(result[0]);
        } else {
            py::list out;
            for (int i = 0; i < nf; ++i) {
                out.append(result[i]);
            }
            return out;
        }
    },
    py::arg("obj"), py::arg("field"),
    py::arg("p1"), py::arg("p2"),
    R"pbdoc(
        Integrate the requested B or H components over a finite segment.

        Args:
            obj: Object handle
            field: "b", "h", or components such as "bz" and "hx".
                   Concatenate selectors to integrate multiple components.
            p1: Start point [x, y, z]
            p2: End point [x, y, z]

        Returns:
            Integrated B (T m) or H (A).
    )pbdoc");

    // Private coverage of the native multi-row center-field result.
    m.def("_test_native_center_field", [](py::handle obj, const std::string& field_type) -> py::dict {
        NativeDoubleResult pending;
        int shape[21] = {};
        const char type = field_type.empty() ? 'B' : toupper(field_type[0]);
        check_error(RadObjCenFld(nullptr, shape, SourceKey(obj), type));
        const double* B = CenterFieldData(CenterFieldRows(shape));

        py::dict result;
        result["center"] = py::make_tuple(B[0], B[1], B[2]);
        result["field"] = py::make_tuple(B[3], B[4], B[5]);
        return result;
    },
    py::arg("obj"), py::arg("field_type") = "B",
    R"pbdoc(
        Get object center point and field at that point.

        Args:
            obj: Object handle
            field_type: "A", "B", "H", "J", or "M"

        Returns:
            Dictionary with 'center' and 'field' tuples
    )pbdoc");

    // Use CERN Xsuite/Xtrack for GPU-accelerated beam tracking.

    // FldEnrFrc / FldEnrTrq (energy-based force/torque) REMOVED (Phase C, 2026-04-16)

    // SetFieldPrecision - Set computation precision (string options version)
    m.def("SetFieldPrecision", [](const std::string& opt) {
        char opt_cstr[256];
        strncpy(opt_cstr, opt.c_str(), 255);
        opt_cstr[255] = '\0';

        int n = 0;
        int err = RadFldCmpPrc(&n, opt_cstr);
        check_error(err);
    },
    py::arg("opt"),
    R"pbdoc(
        Set computation precision using options string.

        Args:
            opt: Options string like "PrcB->1e-6,PrcA->1e-5,..."

        Arc-current B and H (radia.ArcCurrent, CoilBuilder arcs) use a fixed
        round-off-level angular quadrature that is not adjustable here.
    )pbdoc");

    // SetLengthTolerance - Length tolerance
    m.def("SetLengthTolerance", [](double abs_val, double rel_val, double zero_val = 0.0) {
        int n = 0;
        int err = RadFldLenTol(&n, abs_val, rel_val, zero_val);
        check_error(err);
    },
    py::arg("abs_val"), py::arg("rel_val"), py::arg("zero_val") = 0.0,
    R"pbdoc(
        Set length tolerance for randomization.

        Args:
            abs_val: Absolute tolerance
            rel_val: Relative tolerance
            zero_val: Zero threshold (default 0)
    )pbdoc");

    // ========================================================================
    // Extended Material Functions
    // ========================================================================

    m.def("LaminatedMaterial", [](
        double packing_factor, const py::array_t<double>& normal,
        const py::object& table, const py::object& formula) {
        if (table.is_none() == formula.is_none()) {
            throw py::value_error("Provide exactly one of table or formula");
        }
        auto axis = normal.unchecked<1>();
        if (axis.shape(0) != 3) {
            throw py::value_error("Normal must have three components");
        }
        if (!table.is_none()) {
            return Material(radia_material_ext::LaminatedMaterialFromTable(
                table.cast<py::list>(), packing_factor, normal));
        }
        auto pairs = formula.cast<py::list>();
        if (pairs.size() != 3) {
            throw py::value_error("Formula requires three coefficient pairs");
        }
        std::array<std::vector<double>, 3> coefficients;
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
            coefficients[i] = to_vector(pairs[i].cast<py::object>());
            coefficients[i].resize(2, 0.0);
        }
        double direction[3] = {axis(0), axis(1), axis(2)};
        int mat = 0;
        check_error(RadMatSatLamFrm(&mat, coefficients[0].data(), coefficients[1].data(),
                                   coefficients[2].data(), packing_factor, direction));
        return Material(mat);
    }, py::arg("packing_factor"), py::arg("normal"), py::kw_only(),
       py::arg("table") = py::none(), py::arg("formula") = py::none(),
       "Create laminated material from [H, M] samples or three formula pairs.");

    // NOTE: Extended Conductor (CndHexahedron, CndWire, CndSpiral, CndDefinePort,
    // CndImpedanceSweep) and Coupled Solver (CplMagSetConductor, CplMagSweep)

    // ========================================================================
    // Extended Utility Functions
    // ========================================================================

    // UtiDmp / UtiDmpPrs REMOVED (Phase B1, 2026-04-15) -
    // .rad save/load is no longer supported. Reconstruct objects from
    // user scripts instead.

    // ========================================================================
    // NGSolve CoefficientFunction: FieldCoefficient
    // ========================================================================

    using SharedRadiaField = radia::ngsolve_bridge::RadiaFieldCoefficient;
    py::class_<SharedRadiaField,
               std::shared_ptr<SharedRadiaField>,
               ngfem::CoefficientFunction>(m, "FieldCoefficient")
        .def(py::init([](py::handle object, const std::string& field_type,
                         std::optional<std::vector<double>> origin,
                         std::optional<std::vector<double>> u_axis,
                         std::optional<std::vector<double>> v_axis,
                         std::optional<std::vector<double>> w_axis,
                         std::optional<double> precision, const std::string& units) {
                 return std::make_shared<SharedRadiaField>(
                     radia::ngsolve_bridge::CoefficientSource::Retain(SourceKey(object)), field_type,
                     std::move(origin), std::move(u_axis), std::move(v_axis), std::move(w_axis),
                     precision, units);
             }),
             py::arg("radia_obj"),
             py::arg("field_type") = "b",
             py::arg("origin") = py::none(),
             py::arg("u_axis") = py::none(),
             py::arg("v_axis") = py::none(),
             py::arg("w_axis") = py::none(),
             py::arg("precision") = py::none(),
             py::arg("units") = "m",
             py::keep_alive<1, 2>(),
             R"pbdoc(
                 NGSolve CoefficientFunction for Radia field evaluation.

                 Creates a CoefficientFunction that can be used directly with
                 GridFunction.Set() for field projection onto FE spaces.

                 Args:
                     radia_obj: Radia object handle
                     field_type: 'b', 'h', 'a', 'm', or 'phi'
                     origin: Translation [x,y,z] in meters
                     u_axis, v_axis, w_axis: Local coordinate axes (auto-normalized)
                     precision: Computation precision in Tesla
                     units: Must be 'm' (meters)

                 Example:
                     B_cf = radia.FieldCoefficient(magnet, 'b')
                     gf = GridFunction(HDiv(mesh, order=2))
                     gf.Set(B_cf)

                     # VoxelCoefficient for trajectory:
                     B_voxel = B_cf.AsVoxelCoefficientFunction(mesh, resolution=61)
             )pbdoc")
        .def_property_readonly("radia_obj", &SharedRadiaField::Object)
        .def_property_readonly("field_type", &SharedRadiaField::FieldType)
        .def_property_readonly("use_transform", &SharedRadiaField::UsesTransform)
        .def_property_readonly("precision", &SharedRadiaField::Precision)
        .def("PrepareCache", [](SharedRadiaField& field, py::list points) {
                 std::vector<double> coordinates;
                 coordinates.reserve(points.size() * 3);
                 for (const auto& item : points) {
                     const auto point = item.cast<std::vector<double>>();
                     if (point.size() != 3)
                         throw std::invalid_argument(
                             "cache points must contain coordinate triples");
                     coordinates.insert(
                         coordinates.end(), point.begin(), point.end());
                 }
                 field.PrepareCache(coordinates);
             },
             py::arg("points"),
             "Pre-cache field values at given points for fast gf.Set().")
        .def("ClearCache", &SharedRadiaField::ClearCache,
             "Clear cached field values")
        .def("SetMemoize", &SharedRadiaField::SetMemoize, py::arg("enabled"),
             "Keep every evaluated point in the cache so repeated evaluations at the "
             "same coordinates reuse the value (identical to direct evaluation). "
             "Entries accumulate until ClearCache(). Not applied to field_type 'phi'.")
        .def_property_readonly("memoize", &SharedRadiaField::Memoizes)
        .def("GetCacheStats", [](const SharedRadiaField& field) {
                 const auto stats = field.CacheStats();
                 py::dict result;
                 result["enabled"] = stats.enabled;
                 result["size"] = stats.size;
                 result["hits"] = stats.hits;
                 result["misses"] = stats.misses;
                 result["hit_rate"] = stats.hit_rate;
                 return result;
             },
             "Get cache statistics: enabled, size, hits, misses, hit_rate")
        .def("AsVoxelCoefficientFunction", [](const SharedRadiaField& field,
                                py::object mesh, int resolution) {
                 py::tuple bbox = mesh.attr("ngmesh").attr("bounding_box")
                     .cast<py::tuple>();
                 std::array<double, 3> lower{}, upper{};
                 double maximum_extent = 0.0;
                 for (int component = 0; component < 3; ++component) {
                     lower[component] =
                         bbox[0][py::int_(component)].cast<double>();
                     upper[component] =
                         bbox[1][py::int_(component)].cast<double>();
                     maximum_extent = std::max(
                         maximum_extent, upper[component] - lower[component]);
                 }
                 const double margin = 0.01 * maximum_extent;
                 for (int component = 0; component < 3; ++component) {
                     lower[component] -= margin;
                     upper[component] += margin;
                 }
                 return field.AsVoxelCoefficient(lower, upper, resolution);
             },
             py::arg("mesh"), py::arg("resolution") = 41,
             R"pbdoc(
                 Create VoxelCoefficient for fast repeated evaluation.

                 Pre-computes field on a regular grid with trilinear interpolation.
                 Ideal for trajectory calculations where evaluation speed matters.

                 Args:
                     mesh: NGSolve mesh (for bounding box)
                     resolution: Grid points per dimension (default: 41)

                 Returns:
                     NGSolve CoefficientFunction (VoxelCoefficient-based)
             )pbdoc");

    const auto retain_kelvin_source = [](
        py::handle object, const std::array<double, 3>& kelvin_center,
        const std::array<double, 3>& physical_center, const char* binding_name) {
        const auto is_finite = [](double coordinate) { return std::isfinite(coordinate); };
        if (!std::all_of(kelvin_center.begin(), kelvin_center.end(), is_finite)) {
            throw std::invalid_argument(std::string(binding_name) +
                                        " kelvin_center must be finite");
        }
        if (!std::all_of(physical_center.begin(), physical_center.end(), is_finite)) {
            throw std::invalid_argument(std::string(binding_name) +
                                        " physical_center must be finite");
        }
        return radia::ngsolve_bridge::CoefficientSource::Retain(SourceKey(object));
    };

    using KelvinRadiaVectorPotential =
        radia::ngsolve_bridge::KelvinRadiaVectorPotentialCoefficient;
    py::class_<KelvinRadiaVectorPotential,
               std::shared_ptr<KelvinRadiaVectorPotential>,
               ngfem::CoefficientFunction>(m, "KelvinRadiaVectorPotential")
        .def(py::init([retain_kelvin_source](
                         py::handle object, std::array<double, 3> kelvin_center,
                         double radius, std::array<double, 3> physical_center) {
                 return std::make_shared<KelvinRadiaVectorPotential>(
                     retain_kelvin_source(object, kelvin_center, physical_center,
                                          "KelvinRadiaVectorPotential"),
                     kelvin_center, radius, physical_center);
             }),
             py::arg("radia_obj"), py::arg("kelvin_center"),
             py::arg("radius"),
             py::arg("physical_center") = std::array<double, 3>{0.0, 0.0, 0.0},
             py::keep_alive<1, 2>(),
             R"pbdoc(
                 Kelvin-pulled-back vector potential of a compact Radia source.

                 This is the exterior half of a two-sphere Kelvin geometry.
                 It evaluates the physical Radia vector potential at the
                 inverted point around ``physical_center`` and applies the
                 exact 1-form Householder pullback around ``kelvin_center``.
                 Combine it with ``FieldCoefficient(obj, "a")`` through
                 ``mesh.MaterialCF``; do not use it outside the Kelvin material.

                 Args:
                     radia_obj: compact current-source Radia object handle
                     kelvin_center: centre of the translated computational sphere
                     radius: Kelvin sphere radius in meters
                     physical_center: centre of the physical inversion sphere
             )pbdoc");

    using KelvinRadiaFluxDensity =
        radia::ngsolve_bridge::KelvinRadiaFluxDensityCoefficient;
    py::class_<KelvinRadiaFluxDensity,
               std::shared_ptr<KelvinRadiaFluxDensity>,
               ngfem::CoefficientFunction>(m, "KelvinRadiaFluxDensity")
        .def(py::init([retain_kelvin_source](
                         py::handle object, std::array<double, 3> kelvin_center,
                         double radius, std::array<double, 3> physical_center) {
                 return std::make_shared<KelvinRadiaFluxDensity>(
                     retain_kelvin_source(object, kelvin_center, physical_center,
                                          "KelvinRadiaFluxDensity"),
                     kelvin_center, radius, physical_center);
             }),
             py::arg("radia_obj"), py::arg("kelvin_center"),
             py::arg("radius"),
             py::arg("physical_center") = std::array<double, 3>{0.0, 0.0, 0.0},
             py::keep_alive<1, 2>(),
             R"pbdoc(
                 Kelvin-pulled-back magnetic flux density of a compact Radia source.

                 This applies the exact covariant 2-form Kelvin transform and
                 is intended for a divergence-conforming HDiv source projection.
                 Combine it with ``FieldCoefficient(obj, "b")`` through ``mesh.MaterialCF``;
                 do not use it outside the Kelvin material.
             )pbdoc");

    using KelvinRadiaFieldStrength =
        radia::ngsolve_bridge::KelvinRadiaFieldStrengthCoefficient;
    py::class_<KelvinRadiaFieldStrength,
               std::shared_ptr<KelvinRadiaFieldStrength>,
               ngfem::CoefficientFunction>(m, "KelvinRadiaFieldStrength")
        .def(py::init([retain_kelvin_source](
                         py::handle object, std::array<double, 3> kelvin_center,
                         double radius, std::array<double, 3> physical_center) {
                 return std::make_shared<KelvinRadiaFieldStrength>(
                     retain_kelvin_source(object, kelvin_center, physical_center,
                                          "KelvinRadiaFieldStrength"),
                     kelvin_center, radius, physical_center);
             }),
             py::arg("radia_obj"), py::arg("kelvin_center"),
             py::arg("radius"),
             py::arg("physical_center") = std::array<double, 3>{0.0, 0.0, 0.0},
             py::keep_alive<1, 2>(),
             R"pbdoc(
                 Kelvin-pulled-back magnetic field strength of a compact Radia source.

                 This applies the orientation-aware twisted 1-form Kelvin
                 transform.  Combine it with ``FieldCoefficient(obj, "h")`` through
                 ``mesh.MaterialCF`` and use the result as the H source of a
                 reduced-Omega weak form.  Do not use it outside the Kelvin
                  material.
              )pbdoc");

    using KelvinRadiaScalarPotential =
        radia::ngsolve_bridge::KelvinRadiaScalarPotentialCoefficient;
    py::class_<KelvinRadiaScalarPotential,
               std::shared_ptr<KelvinRadiaScalarPotential>,
               ngfem::CoefficientFunction>(m, "KelvinRadiaScalarPotential")
        .def(py::init([retain_kelvin_source](
                         py::handle object, std::array<double, 3> kelvin_center,
                         double radius, std::array<double, 3> physical_center) {
                 return std::make_shared<KelvinRadiaScalarPotential>(
                     retain_kelvin_source(object, kelvin_center, physical_center,
                                          "KelvinRadiaScalarPotential"),
                     kelvin_center, radius, physical_center);
             }),
             py::arg("radia_obj"), py::arg("kelvin_center"),
             py::arg("radius"),
             py::arg("physical_center") = std::array<double, 3>{0.0, 0.0, 0.0},
             py::keep_alive<1, 2>(),
             R"pbdoc(
                 Kelvin-pulled-back scalar magnetic potential of a Radia source.

                 This is the orientation-aware twisted-0-form counterpart of
                 ``KelvinRadiaFieldStrength``. Combine it with
                 ``FieldCoefficient(obj, "phi")`` through ``mesh.MaterialCF`` only
                 after verifying that the physical source obeys
                 ``H = -grad(phi)`` on the source/total interface. It supplies
                 the potential jump for a mixed total/reduced Omega solve.
             )pbdoc");

    // ================================================================
    // High-order BND node computation for GMSH export (C++ accelerated)
    // ================================================================
    m.def("_compute_ho_bnd_nodes", [](std::shared_ptr<ngcomp::MeshAccess> ma, int curve_order) {
        auto result = radia::ComputeHighOrderBndNodes(ma, curve_order);

        // Convert nodes to numpy array (N, 3)
        size_t nn = result.nodes.size();
        py::array_t<double> nodes_arr({(py::ssize_t)nn, (py::ssize_t)3});
        auto na = nodes_arr.mutable_unchecked<2>();
        for (size_t i = 0; i < nn; i++) {
            na(i, 0) = result.nodes[i][0];
            na(i, 1) = result.nodes[i][1];
            na(i, 2) = result.nodes[i][2];
        }

        py::dict out;
        out["nodes"] = nodes_arr;
        out["elem_conn"] = py::cast(result.elem_conn);
        out["elem_materials"] = py::cast(result.elem_materials);
        out["elem_gmsh_types"] = py::cast(result.elem_gmsh_types);
        out["elem_orig_idx"] = py::cast(result.elem_orig_idx);
        out["n_vertices"] = result.n_vertices;
        return out;
    }, py::arg("mesh"), py::arg("curve_order"),
    R"pbdoc(
        Compute high-order BND node positions for GMSH export (C++ accelerated).

        Evaluates mesh.GetTrafo() at GMSH Lagrange reference points for all
        BND elements. Edge nodes are cached across shared edges.

        Replaces the Python loop in gmsh_post_export.py (~1000x faster).

        Args:
            mesh: NGSolve Mesh (must have Curve(p) applied)
            curve_order: polynomial order (1..5)

        Returns:
            dict with keys: nodes (N,3 array), elem_conn (list of lists),
            elem_materials (list of str), elem_gmsh_types (list of int),
            elem_orig_idx (list of int), n_vertices (int)
    )pbdoc");

    m.def("_volume_element_vertex_counts", [](std::shared_ptr<ngcomp::MeshAccess> ma) {
        std::vector<int> counts;
        {
            py::gil_scoped_release release;
            const std::size_t ne = ma->GetNE(ngcomp::VOL);
            for (std::size_t i = 0; i < ne; ++i) {
                const int count = static_cast<int>(
                    ma->GetElement(ngcomp::ElementId(ngcomp::VOL, i)).Vertices().Size());
                if (std::find(counts.begin(), counts.end(), count) == counts.end())
                    counts.push_back(count);
            }
            std::sort(counts.begin(), counts.end());
        }
        return counts;
    }, py::arg("mesh"),
       "Return unique volume-element vertex counts via the native NGSolve MeshAccess.");

    m.def(
        "_evaluate_ngsolve_coefficient_at_point",
        [](const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
           const std::shared_ptr<ngcomp::MeshAccess>& mesh,
           py::array_t<double, py::array::c_style | py::array::forcecast> point,
           std::size_t heap_bytes) {
            if (!coefficient)
                throw std::invalid_argument(
                    "coefficient must be an NGSolve CoefficientFunction");
            if (!mesh || mesh->GetDimension() != 3)
                throw std::invalid_argument(
                    "mesh must be a three-dimensional NGSolve mesh");
            if (coefficient->IsComplex())
                throw std::invalid_argument(
                    "coefficient point evaluation requires a real field");
            if (point.ndim() != 1 || point.shape(0) != 3)
                throw std::invalid_argument("point must have shape (3,)");
            if (heap_bytes < (1u << 16))
                throw std::invalid_argument(
                    "heap_bytes must be at least 65536");

            const auto input = point.unchecked<1>();
            std::array<double, 3> physical_storage{
                input(0), input(1), input(2)};
            if (!std::all_of(
                    physical_storage.begin(), physical_storage.end(),
                    [](double value) { return std::isfinite(value); }))
                throw std::invalid_argument("point must be finite");

            ngstd::LocalHeap local_heap(
                heap_bytes, "radia_ngsolve_coefficient_point");
            ngbla::FlatVector<double> physical_point(
                3, physical_storage.data());
            ngfem::IntegrationPoint integration_point;
            const ngfem::ElementId element = mesh->FindElementOfPoint(
                physical_point, integration_point, true);
            if (element.IsInvalid() || !element.IsVolume())
                throw std::runtime_error(
                    "NGSolve coefficient point is outside the volume mesh");
            auto& transformation = mesh->GetTrafo(element, local_heap);
            ngfem::MappedIntegrationPoint<3, 3> mapped_point(
                integration_point, transformation);
            const std::size_t dimension = static_cast<std::size_t>(
                coefficient->Dimension());
            py::array_t<double> output(
                static_cast<py::ssize_t>(dimension));
            auto output_buffer = output.request();
            ngbla::FlatVector<double> value(
                dimension, static_cast<double*>(output_buffer.ptr));
            coefficient->Evaluate(mapped_point, value);
            for (std::size_t index = 0; index < dimension; ++index) {
                if (!std::isfinite(value[index]))
                    throw std::runtime_error(
                        "NGSolve coefficient point evaluation returned a "
                        "non-finite value");
            }
            return output;
        },
        py::arg("coefficient"), py::arg("mesh"), py::arg("point"),
        py::arg("heap_bytes") = std::size_t{1u << 22},
        "Evaluate a real NGSolve CoefficientFunction with a caller-sized "
        "native LocalHeap.");

    // ========================================================================
    // HACApK PEEC adapter sanity check (Step 3 of HACApK-PEEC integration)
    // ========================================================================
    m.def("_TestPEECHACApKSanity", &RadHACApKPEECSanityCheck, py::arg("n_filaments"),
          R"pbdoc(
              Internal sanity check for RadHACApKPEECManager.

              Builds N parallel filaments along +z spaced 1 cm apart, forms
              the dense Ruehli L matrix and the HACApK L matrix, runs MatVec
              with a deterministic test vector in both, and returns the max
              relative error (HACApK vs dense). Used during development of
              the HACApK-PEEC adapter; should return a value below aca_eps
              (internally set to 1e-8).

              Args:
                  n_filaments: number of filaments (>= 2)

              Returns:
                  float: max relative error of HACApK MatVec vs dense L @ x.
                  Negative values indicate failure (-1 bad arg, -2 build
                  failed, -3 ndof mismatch).
          )pbdoc");

    // ========================================================================
    // HACApK PEEC manager (Step 4 stage 1: pybind class exposure)
    // ========================================================================
    //
    // Self-contained wrapper that owns its own PEECMatrixBuilder and
    // RadHACApKPEECManager. Inputs are numpy arrays of filament geometry
    // (no dependency on PyPEECBuilder which lives in a separate pybind
    // module). The Python-side complex BiCGSTAB combines two real MatVec
    // calls per complex iteration to handle (R + jωL + Zs) systems —
    // see hacapk_peec_prima_plan.md "Option A".
    //
    py::class_<radia::PEECMatrixBuilder>(m, "_PEECBuilderInternal");
    py::class_<RadHACApKPEECManager>(m, "_HACApKPEECManagerInternal");

    class PyHACApKPEECManager {
    public:
        PyHACApKPEECManager(py::array_t<double, py::array::c_style | py::array::forcecast> centers,
                            py::array_t<double, py::array::c_style | py::array::forcecast> directions,
                            py::array_t<double, py::array::c_style | py::array::forcecast> lengths,
                            py::array_t<double, py::array::c_style | py::array::forcecast> widths,
                            py::array_t<double, py::array::c_style | py::array::forcecast> heights,
                            py::array_t<double, py::array::c_style | py::array::forcecast> sigmas,
                            int volume_order=0)
        {
            if(volume_order) builder_.EnableVolumeKernel(volume_order);
            auto c = centers.unchecked<2>();
            auto d = directions.unchecked<2>();
            auto l = lengths.unchecked<1>();
            auto w = widths.unchecked<1>();
            auto h = heights.unchecked<1>();
            auto s = sigmas.unchecked<1>();
            const int64_t n = static_cast<int64_t>(c.shape(0));
            if (c.shape(1) != 3) throw std::invalid_argument("centers must have shape (N, 3)");
            if (d.shape(0) != n || d.shape(1) != 3) throw std::invalid_argument("directions must have shape (N, 3)");
            if (l.shape(0) != n) throw std::invalid_argument("lengths must have shape (N,)");
            if (w.shape(0) != n) throw std::invalid_argument("widths must have shape (N,)");
            if (h.shape(0) != n) throw std::invalid_argument("heights must have shape (N,)");
            if (s.shape(0) != n) throw std::invalid_argument("sigmas must have shape (N,)");

            for (int64_t i = 0; i < n; ++i) {
                radia::PEECSegment seg;
                seg.center = TVector3d(c(i, 0), c(i, 1), c(i, 2));
                seg.direction = TVector3d(d(i, 0), d(i, 1), d(i, 2));
                seg.length = l(i);
                seg.width = w(i);
                seg.height = h(i);
                seg.sigma = s(i);
                builder_.AddSegment(seg);
            }
            manager_ = std::make_unique<RadHACApKPEECManager>(builder_);
        }

        bool BuildHMatrix(double aca_eps, int leaf_size, double eta, int max_rank, int print_level) {
            RadHACApKParams p = RadHACApKPEECDefaultParams();
            if (aca_eps > 0)   p.aca_eps   = aca_eps;
            if (leaf_size > 0) p.leaf_size = leaf_size;
            if (eta > 0)       p.eta       = eta;
            if (max_rank > 0)  p.max_rank  = max_rank;
            p.print_level = print_level;
            return manager_->BuildHMatrix(p);
        }

        py::array_t<double> MatVec(py::array_t<double, py::array::c_style | py::array::forcecast> x) {
            const int n = manager_->GetNDOF();
            auto xb = x.unchecked<1>();
            if ((int)xb.shape(0) != n) {
                throw std::invalid_argument("x size must equal NDOF (= number of filaments)");
            }
            std::vector<double> xv(n), yv(n);
            for (int i = 0; i < n; ++i) xv[i] = xb(i);
            manager_->MatVec(xv, yv);
            py::array_t<double> y(n);
            auto yb = y.mutable_unchecked<1>();
            for (int i = 0; i < n; ++i) yb(i) = yv[i];
            return y;
        }

        int GetNDOF() const { return manager_->GetNDOF(); }
        bool IsValid() const { return manager_->IsValid(); }

        py::dict GetStats() const {
            const auto& s = manager_->GetStats();
            py::dict d;
            d["n_dof"] = s.n_dof;
            d["n_leaves"] = s.n_leaves;
            d["n_lowrank"] = s.n_lowrank;
            d["n_dense"] = s.n_dense;
            d["max_rank"] = s.max_rank;
            d["compression"] = s.compression;
            d["build_time"] = s.build_time;
            d["memory_mb"] = s.memory_mb;
            d["dense_memory_mb"] = s.dense_memory_mb;
            return d;
        }

    private:
        radia::PEECMatrixBuilder builder_;
        std::unique_ptr<RadHACApKPEECManager> manager_;
    };

    py::class_<PyHACApKPEECManager>(m, "HACApKPEECManager",
        R"pbdoc(
            HACApK adapter for PEEC filament inductance.

            Builds the H-matrix for the real symmetric L (Ruehli mutual
            inductance) of a set of straight filaments. The frequency-
            dependent system (R + jωL + Zs) is assembled in Python by
            combining real MatVec(L) calls with diagonal R/Zs terms
            (Option A pattern; see docs).

            Args:
                centers: (N, 3) filament center coordinates [m]
                directions: (N, 3) filament unit direction vectors
                lengths: (N,) filament lengths [m]
                widths: (N,) filament widths [m]
                heights: (N,) filament heights [m]
                sigmas: (N,) filament conductivities [S/m]
        )pbdoc")
        .def(py::init<py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>, int>(),
             py::arg("centers"), py::arg("directions"), py::arg("lengths"),
             py::arg("widths"), py::arg("heights"), py::arg("sigmas"),
             py::arg("volume_order") = 0)
        .def("BuildHMatrix", &PyHACApKPEECManager::BuildHMatrix,
             py::arg("aca_eps") = -1.0, py::arg("leaf_size") = -1,
             py::arg("eta") = -1.0, py::arg("max_rank") = -1,
             py::arg("print_level") = 0,
             R"pbdoc(
                 Build the H-matrix for L. Negative arguments use the
                 PEEC-tuned defaults (aca_eps=1e-4, leaf_size=128, eta=3.0,
                 max_rank=400). Returns True on success.
             )pbdoc")
        .def("MatVec", &PyHACApKPEECManager::MatVec, py::arg("x"),
             R"pbdoc(
                 Real matvec y = L * x. Both x and y are length-NDOF
                 (= n_filaments) double arrays.
             )pbdoc")
        .def("GetNDOF", &PyHACApKPEECManager::GetNDOF)
        .def("IsValid", &PyHACApKPEECManager::IsValid)
        .def("GetStats", &PyHACApKPEECManager::GetStats,
             "Return dict with n_dof, n_leaves, n_lowrank, n_dense, "
             "max_rank, compression, build_time [s], memory_mb, dense_memory_mb.");

    // ========================================================================
    // HACApK tetrahedral volume PEEC inductance (rad_hacapk_peec_tet)
    // ========================================================================
    class PyTetPEECHMatrix {
    public:
        using ArrD = py::array_t<double, py::array::c_style | py::array::forcecast>;
        using ArrI = py::array_t<int, py::array::c_style | py::array::forcecast>;

        PyTetPEECHMatrix(ArrD points, ArrI tets, ArrD face_coef, ArrI face_dof, std::size_t n_dof,
                         double near_factor, double moderate_factor, int near_order, double aca_eps,
                         int leaf_size, double eta, int max_rank)
        {
            if (points.ndim() != 2 || points.shape(1) != 3)
                throw std::invalid_argument("points must have shape (n, 3)");
            if (tets.ndim() != 2 || tets.shape(1) != 4)
                throw std::invalid_argument("tets must have shape (m, 4)");
            if (face_coef.ndim() != 2 || face_coef.shape(0) != tets.shape(0) || face_coef.shape(1) != 4
                || face_dof.ndim() != 2 || face_dof.shape(0) != tets.shape(0) || face_dof.shape(1) != 4)
                throw std::invalid_argument("face_coef and face_dof must have the shape of tets");
            radia::peec_tet::TetMesh mesh;
            mesh.points = points.data();
            mesh.n_points = static_cast<std::size_t>(points.shape(0));
            mesh.tets = tets.data();
            mesh.n_tet = static_cast<std::size_t>(tets.shape(0));
            mesh.face_coef = face_coef.data();
            mesh.face_dof = face_dof.data();
            mesh.n_dof = n_dof;
            RadHACApKParams p = RadHACApKTetPEECDefaultParams();
            p.aca_eps = aca_eps;
            p.leaf_size = leaf_size;
            p.eta = eta;
            p.max_rank = max_rank;
            bool ok = false;
            {
                py::gil_scoped_release release;
                auto kernel = std::make_unique<radia::peec_tet::InductanceKernel>(
                    mesh, near_factor, moderate_factor, near_order);
                manager_ = std::make_unique<RadHACApKTetPEEC>(std::move(kernel));
                ok = manager_->BuildHMatrix(p);
            }
            if (!ok)
                throw std::runtime_error("TetPEECHMatrix: HACApK build failed");
        }

        // y = L x for a complex (or real) vector of length n_dof.
        py::array_t<std::complex<double>> MatVec(
            py::array_t<std::complex<double>, py::array::c_style | py::array::forcecast> x) {
            const int n = manager_->GetNDOF();
            if (x.ndim() != 1 || x.shape(0) != n)
                throw std::invalid_argument("x must have length n_dof");
            const std::complex<double>* xp = x.data();
            std::vector<double> xs(2 * static_cast<std::size_t>(n)), ys;
            for (int i = 0; i < n; ++i) {
                xs[i] = xp[i].real();
                xs[n + i] = xp[i].imag();
            }
            {
                py::gil_scoped_release release;
                manager_->Apply(xs, 2, ys);
            }
            py::array_t<std::complex<double>> y(n);
            std::complex<double>* yp = y.mutable_data();
            for (int i = 0; i < n; ++i)
                yp[i] = std::complex<double>(ys[i], ys[n + i]);
            return y;
        }

        double Entry(int i, int j) const { return manager_->Kernel().Entry(i, j); }

        py::array_t<double> Diagonal() const {
            const int n = manager_->GetNDOF();
            py::array_t<double> d(n);
            double* dp = d.mutable_data();
            for (int i = 0; i < n; ++i)
                dp[i] = manager_->Kernel().Entry(i, i);
            return d;
        }

        int NDOF() const { return manager_->GetNDOF(); }

        py::dict Stats() const {
            const auto& s = manager_->GetStats();
            py::dict d;
            d["n_dof"] = s.n_dof;
            d["n_leaves"] = s.n_leaves;
            d["n_lowrank"] = s.n_lowrank;
            d["n_dense"] = s.n_dense;
            d["max_rank"] = s.max_rank;
            d["compression"] = s.compression;
            d["build_time"] = s.build_time;
            d["memory_mb"] = s.memory_mb;
            d["dense_memory_mb"] = s.dense_memory_mb;
            d["t_fill"] = s.t_fill;
            return d;
        }

    private:
        std::unique_ptr<RadHACApKTetPEEC> manager_;
    };

    py::class_<PyTetPEECHMatrix>(m, "TetPEECHMatrix",
        R"pbdoc(
            HACApK H-matrix of the tetrahedral volume PEEC partial inductance.

            Same kernel and pair classes as peec_matrices.tet_inductance (lowest-order face
            currents w = c (x - v_opp)); entries are compressed with ACA+ and applied with the
            exactly symmetric H-matrix product.  Used by radia.peec_tet.
        )pbdoc")
        .def(py::init<PyTetPEECHMatrix::ArrD, PyTetPEECHMatrix::ArrI, PyTetPEECHMatrix::ArrD,
                      PyTetPEECHMatrix::ArrI, std::size_t, double, double, int, double, int, double, int>(),
             py::arg("points"), py::arg("tets"), py::arg("face_coef"), py::arg("face_dof"), py::arg("n_dof"),
             py::arg("near_factor") = 3.0, py::arg("moderate_factor") = 10.0, py::arg("near_order") = 3,
             py::arg("aca_eps") = 1e-8, py::arg("leaf_size") = 64, py::arg("eta") = 2.0,
             py::arg("max_rank") = 400)
        .def("Apply", &PyTetPEECHMatrix::MatVec, py::arg("x"), "Complex y = L x [H A].")
        .def("GetEntry", &PyTetPEECHMatrix::Entry, py::arg("i"), py::arg("j"), "Exact kernel entry L_ij [H].")
        .def("GetDiagonal", &PyTetPEECHMatrix::Diagonal, "Exact diagonal of L [H].")
        .def_property_readonly("n_dof", &PyTetPEECHMatrix::NDOF)
        .def("GetStatistics", &PyTetPEECHMatrix::Stats, "H-matrix statistics (ranks, leaves, memory, build time).");

    // ========================================================================
    // HACApK scalar BEM adapter (Phase 1.4 of in-tree SIBC HACApK pipeline)
    // ========================================================================
    //
    // Wraps RadHACApKBEMManager: takes a pre-computed dense Galerkin matrix
    // (built in Python via radia.bem.sibc_hacapk.assemble_SL_dense or
    // assemble_DL_dense) and wraps it as a HACApK H-matrix for ACA
    // compression and fast O(N log N) MatVec.
    //
    py::class_<RadHACApKBEMManager>(m, "_HACApKBEMManagerInternal");

    class PyHACApKBEMManager {
    public:
        PyHACApKBEMManager(py::array_t<double, py::array::c_style | py::array::forcecast> coords,
                            py::array_t<double, py::array::c_style | py::array::forcecast> entries)
            : coords_(coords)   // hold a Python ref so the buffer outlives manager_
            , entries_(entries)
        {
            auto c = coords_.unchecked<2>();
            auto e = entries_.unchecked<2>();
            const int64_t n = static_cast<int64_t>(c.shape(0));
            if (c.shape(1) != 3)
                throw std::invalid_argument("coords must have shape (N, 3)");
            if (e.shape(0) != n || e.shape(1) != n)
                throw std::invalid_argument("entries must have shape (N, N) matching coords");

            const double* c_ptr = static_cast<const double*>(coords_.data());
            const double* e_ptr = static_cast<const double*>(entries_.data());
            manager_ = std::make_unique<RadHACApKBEMManager>(c_ptr, e_ptr,
                                                              static_cast<int>(n));
        }

        PyHACApKBEMManager(std::shared_ptr<radia::bem::P1EntryProvider> provider, bool double_layer)
            : provider_(std::move(provider)) {
            manager_=std::make_unique<RadHACApKBEMManager>(provider_,double_layer);
        }

        // Static RT0 trace: degree-two panel rule on far pairs only.
        // Analytic near blocks and the half jump are added by the caller.
        static std::unique_ptr<PyHACApKBEMManager> FromStaticTraceFar(
                py::array_t<double, py::array::c_style | py::array::forcecast> coords,
                py::array_t<double, py::array::c_style | py::array::forcecast> panels,
                py::array_t<int, py::array::c_style | py::array::forcecast> support) {
            struct Panel {
                std::array<TVector3d, 3> vertex, point;
                TVector3d center, normal_area;
                double area2, radius;
            };
            if (coords.ndim()!=2 || coords.shape(1)!=3 || coords.shape(0)<=0 ||
                coords.shape(0)>std::numeric_limits<int>::max() ||
                panels.ndim()!=2 || panels.shape(1)!=9 || panels.shape(0)<=0 ||
                panels.shape(0)>std::numeric_limits<int>::max() ||
                support.ndim()!=2 || support.shape(0)!=coords.shape(0) || support.shape(1)!=4)
                throw std::invalid_argument("invalid static RT0 trace array dimensions");
            const auto dot = [](const TVector3d& a, const TVector3d& b) {
                return a.x*b.x+a.y*b.y+a.z*b.z;
            };
            const auto cross = [](const TVector3d& a, const TVector3d& b) {
                return TVector3d(a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x);
            };
            std::vector<Panel> geometry(static_cast<size_t>(panels.shape(0)));
            auto vertices = panels.unchecked<2>();
            for (size_t i=0; i<geometry.size(); ++i) {
                auto& p = geometry[i];
                for (int j=0;j<3;++j)
                    p.vertex[j] = TVector3d(vertices(i,3*j),vertices(i,3*j+1),vertices(i,3*j+2));
                p.center = (p.vertex[0]+p.vertex[1]+p.vertex[2])*(1.0/3.0);
                p.normal_area = cross(p.vertex[1]-p.vertex[0],p.vertex[2]-p.vertex[0]);
                p.area2 = std::sqrt(dot(p.normal_area,p.normal_area));
                if (!(p.area2>0) || !std::isfinite(p.area2))
                    throw std::invalid_argument("degenerate static RT0 trace panel");
                p.radius = 0;
                for (int j=0;j<3;++j) {
                    const auto offset = p.vertex[j]-p.center;
                    p.point[j] = p.center+offset*0.5;
                    p.radius = std::max(p.radius,std::sqrt(dot(offset,offset)));
                }
            }
            struct Local { int panel, opposite, sign; };
            std::vector<std::array<Local,2>> incidence(static_cast<size_t>(coords.shape(0)));
            auto map = support.unchecked<2>();
            for (size_t i=0;i<incidence.size();++i) for (int j=0;j<2;++j) {
                const int panel=map(i,2*j), code=map(i,2*j+1);
                if (panel<0 || static_cast<size_t>(panel)>=geometry.size() ||
                    code==0 || code < -3 || code > 3)
                    throw std::invalid_argument("invalid static RT0 trace support");
                incidence[i][j] = {panel,std::abs(code)-1,code>0 ? 1 : -1};
            }
            auto entries = [geometry=std::move(geometry), incidence=std::move(incidence),dot,cross]
                    (int nr,int nc,const int* rows,const int* cols,double* out) {
                constexpr double weight=1.0/(144.0*3.14159265358979323846);
                for(int i=0;i<nr;++i) for(int j=0;j<nc;++j) {
                    double sum=0;
                    for(const auto& a:incidence[rows[i]]) for(const auto& b:incidence[cols[j]]) {
                        const auto& t=geometry[a.panel];
                        const auto& s=geometry[b.panel];
                        const auto centers=t.center-s.center;
                        const double cutoff=4*(t.radius+s.radius);
                        if(dot(centers,centers)<=cutoff*cutoff) continue;
                        for(const auto& x:t.point) for(const auto& y:s.point) {
                            const auto delta=x-y;
                            const double r2=dot(delta,delta);
                            const auto source=y-s.vertex[b.opposite];
                            const auto test=x-t.vertex[a.opposite];
                            sum += a.sign*b.sign*weight/t.area2 *
                                dot(test,cross(t.normal_area,cross(source,delta)))/
                                (r2*std::sqrt(r2));
                        }
                    }
                    out[static_cast<size_t>(i)*nc+j]=sum;
                }
            };
            return std::unique_ptr<PyHACApKBEMManager>(
                new PyHACApKBEMManager(std::move(coords),std::move(entries),StaticTraceFarTag{}));
        }
        static std::unique_ptr<PyHACApKBEMManager> FromRealGalerkin(
                py::array_t<double, py::array::c_style | py::array::forcecast> coords,
                py::capsule capsule) {
            return std::unique_ptr<PyHACApKBEMManager>(
                new PyHACApKBEMManager(std::move(coords), std::move(capsule)));
        }

        bool BuildHMatrix(double aca_eps, int leaf_size, double eta,
                          int max_rank, int print_level) {
            if (entries_released_) throw std::runtime_error("HACApK BEM entries released; rebuild requires a new manager");
            RadHACApKParams p = RadHACApKBEMDefaultParams();
            if (aca_eps > 0)   p.aca_eps   = aca_eps;
            if (leaf_size > 0) p.leaf_size = leaf_size;
            if (eta > 0)       p.eta       = eta;
            if (max_rank > 0)  p.max_rank  = max_rank;
            p.print_level = print_level;
            py::gil_scoped_release release;
            return manager_->BuildHMatrix(p);
        }

        py::array_t<double> MatVec(py::array_t<double,
                                                py::array::c_style |
                                                py::array::forcecast> x, bool transpose = false) {
            if (!manager_->IsValid()) throw std::runtime_error("HACApK BEM matrix has not been built");
            const int n = manager_->GetNDOF();
            auto xb = x.unchecked<1>();
            if ((int)xb.shape(0) != n) {
                throw std::invalid_argument(
                    "x size must equal NDOF (= number of vertices)");
            }
            std::vector<double> xv(n), yv(n);
            for (int i = 0; i < n; ++i) xv[i] = xb(i);
            if (transpose) manager_->MatVecTranspose(xv, yv);
            else manager_->MatVec(xv, yv);
            py::array_t<double> y(n);
            auto yb = y.mutable_unchecked<1>();
            for (int i = 0; i < n; ++i) yb(i) = yv[i];
            return y;
        }

        void ReleaseDenseEntries() {
            if (!manager_->IsValid()) throw std::runtime_error("Build HACApK BEM matrix before releasing entries");
            if (provider_ || galerkin_) throw std::runtime_error("On-demand geometry owns no dense entry table");
            entries_ = py::array_t<double>();
            entries_released_ = true;
        }

        int GetNDOF() const { return manager_->GetNDOF(); }
        bool IsValid() const { return manager_->IsValid(); }

        py::dict GetStats() const {
            const auto& s = manager_->GetStats();
            py::dict d;
            d["n_dof"] = s.n_dof;
            d["n_leaves"] = s.n_leaves;
            d["n_lowrank"] = s.n_lowrank;
            d["n_dense"] = s.n_dense;
            d["max_rank"] = s.max_rank;
            d["compression"] = s.compression;
            d["build_time"] = s.build_time;
            d["memory_mb"] = s.memory_mb;
            d["dense_memory_mb"] = s.dense_memory_mb;
            d["construction_route"] = galerkin_ ? "hdiv-entry-on-demand"
                : (provider_ ? "p1-entry-on-demand" : "dense-entry");
            if (galerkin_) d["source_dense_bytes"] = 0;
            if(provider_) {
                auto p=provider_->Stats();
                d["provider_entry_requests"]=p.entries;
                d["provider_pair_requests"]=p.pair_requests;
                d["provider_pair_evaluations"]=p.pair_evaluations;
                d["provider_cache_hits"]=p.cache_hits;
                d["provider_cache_bytes"]=p.cache_bytes;
                d["provider_geometry_bytes"]=p.geometry_bytes;
                d["source_dense_bytes"]=0;
            }
            return d;
        }

    private:
        struct StaticTraceFarTag {};
        PyHACApKBEMManager(py::array_t<double, py::array::c_style | py::array::forcecast> coords,
                           std::function<void(int,int,const int*,const int*,double*)> entries,
                           StaticTraceFarTag)
            : coords_(std::move(coords)) {
            manager_=std::make_unique<RadHACApKBEMManager>(
                coords_.data(),static_cast<int>(coords_.shape(0)),std::move(entries));
        }
        // NGSolve IntegralOperator.CalcSubMatrixCapsule on its "backend" ABI.
        struct GalerkinBackend {
            void (*apply)(int, int, const int*, const int*, double*, void*);
            void* context;
        };

        PyHACApKBEMManager(py::array_t<double, py::array::c_style | py::array::forcecast> coords,
                           py::capsule capsule)
            : coords_(std::move(coords)), galerkin_(std::move(capsule)) {
            auto c = coords_.unchecked<2>();
            if (c.shape(1) != 3 || c.shape(0) <= 0
                || c.shape(0) > std::numeric_limits<int>::max())
                throw std::invalid_argument("coordinates must have shape (N, 3)");
            const auto* backend = static_cast<const GalerkinBackend*>(
                PyCapsule_GetPointer(galerkin_.ptr(), "backend"));
            if (!backend) throw py::error_already_set();
            if (!backend->apply || !backend->context)
                throw std::invalid_argument("missing Galerkin submatrix callback");
            auto entry_block = [backend](int nr, int nc, const int* rows,
                                         const int* cols, double* out) {
                const auto count = static_cast<std::size_t>(nr) * nc;
                // The capsule uses column-major storage and writes twice as
                // many doubles for complex operators.
                const double unwritten = std::numeric_limits<double>::quiet_NaN();
                std::vector<double> data(2 * count, unwritten);
                backend->apply(nr, nc, rows, cols, data.data(), backend->context);
                if (!std::all_of(data.begin(), data.begin() + count,
                                 [](double value) { return std::isfinite(value); })
                    || !std::all_of(data.begin() + count, data.end(),
                                    [](double value) { return std::isnan(value); }))
                    throw std::runtime_error("HACApK expects real finite Galerkin entries");
                for (int row = 0; row < nr; ++row)
                    for (int col = 0; col < nc; ++col)
                        out[static_cast<std::size_t>(row) * nc + col] =
                            data[static_cast<std::size_t>(col) * nr + row];
            };
            // Initialize the operator's lazy sparse near-field and DOF tables
            // once before HACApK enters TaskManager worker threads.
            const int first = 0;
            double first_entry;
            entry_block(1, 1, &first, &first, &first_entry);
            manager_ = std::make_unique<RadHACApKBEMManager>(
                coords_.data(), static_cast<int>(c.shape(0)), std::move(entry_block));
        }

        py::array_t<double, py::array::c_style | py::array::forcecast> coords_;
        py::array_t<double, py::array::c_style | py::array::forcecast> entries_;
        py::capsule galerkin_;
        std::unique_ptr<RadHACApKBEMManager> manager_;
        std::shared_ptr<radia::bem::P1EntryProvider> provider_;
        bool entries_released_ = false;
    };

    py::class_<PyHACApKBEMManager>(m, "HACApKBEMManager",
        R"pbdoc(
            HACApK adapter for a scalar Galerkin BEM matrix (Laplace SL/DL).

            Stores a Galerkin operator as an ACA-compressed H-matrix.
            The constructor accepts a dense entry table. The on-demand
            Galerkin path fetches blocks directly from the NGSolve operator.

            After BuildHMatrix() succeeds, ReleaseDenseEntries() drops the
            internal source-table reference. MatVec uses only the H-matrix;
            rebuilding that released manager is prohibited.

            Args:
                coords: (N, 3) DOF coordinates [m] (= vertex coordinates
                        for P1 Galerkin)
                entries: (N, N) dense matrix, row-major.
        )pbdoc")
        .def(py::init<py::array_t<double, py::array::c_style | py::array::forcecast>,
                       py::array_t<double, py::array::c_style | py::array::forcecast>>(),
             py::arg("coords"), py::arg("entries"))
        .def_static("_from_static_trace_far", &PyHACApKBEMManager::FromStaticTraceFar,
                    py::arg("coords"), py::arg("panels"), py::arg("support"))
        .def_static("_from_real_galerkin", &PyHACApKBEMManager::FromRealGalerkin,
                    py::arg("coords"), py::arg("capsule"))
        .def("BuildHMatrix", &PyHACApKBEMManager::BuildHMatrix,
             py::arg("aca_eps") = -1.0, py::arg("leaf_size") = -1,
             py::arg("eta") = -1.0, py::arg("max_rank") = -1,
             py::arg("print_level") = 0,
             R"pbdoc(
                 Build the H-matrix.  Negative arguments use the BEM-tuned
                 defaults (aca_eps=1e-6, leaf_size=64, eta=2.0, max_rank=400).
                 Returns True on success.
             )pbdoc")
        .def("MatVec", &PyHACApKBEMManager::MatVec, py::arg("x"), py::arg("transpose") = false,
             R"pbdoc(
                 Real matvec y = M * x.  Both x and y are length-N double
                 arrays where N = number of vertices = NDOF.
             )pbdoc")
        .def("ReleaseDenseEntries", &PyHACApKBEMManager::ReleaseDenseEntries,
             "Release the build entry table; matvecs remain valid, rebuilding is prohibited.")
        .def("GetNDOF", &PyHACApKBEMManager::GetNDOF)
        .def("IsValid", &PyHACApKBEMManager::IsValid)
        .def("GetStats", &PyHACApKBEMManager::GetStats,
             "Return dict with n_dof, n_leaves, n_lowrank, n_dense, "
             "max_rank, compression, build_time [s], memory_mb, dense_memory_mb.");

    py::class_<radia::bem::P1EntryProvider,std::shared_ptr<radia::bem::P1EntryProvider>>(m,"_P1EntryProvider")
        .def("Entry",[](const radia::bem::P1EntryProvider& p,int i,int j) {
            auto e=p.Entry(i,j);
            return py::make_tuple(e.sl,e.dl,e.abs_sl,e.abs_dl,e.contributions);
        })
        .def("GetStats",[](const radia::bem::P1EntryProvider& p) {
            auto s=p.Stats(); py::dict d;
            d["entry_requests"]=s.entries; d["pair_requests"]=s.pair_requests;
            d["pair_evaluations"]=s.pair_evaluations; d["cache_hits"]=s.cache_hits;
            d["cache_bytes"]=s.cache_bytes; d["geometry_bytes"]=s.geometry_bytes;
            return d;
        });
    m.def("_CreateP1HACApKGeometry",[](py::array_t<double,py::array::c_style|py::array::forcecast> coords,
        py::array_t<int64_t,py::array::c_style|py::array::forcecast> triangles,
        py::array_t<double,py::array::c_style|py::array::forcecast> nodes,
        int regular_degree,int singular_order,size_t cache_bytes) {
        if(coords.ndim()!=2 || coords.shape(1)!=3 || coords.shape(0)>std::numeric_limits<int>::max() ||
           triangles.ndim()!=2 || triangles.shape(1)!=3 || triangles.shape(0)>std::numeric_limits<int>::max() ||
           nodes.ndim()!=3 || nodes.shape(0)!=triangles.shape(0) || nodes.shape(1)!=6 || nodes.shape(2)!=3)
            throw std::invalid_argument("P1 geometry requires coordinates (N,3), triangles (T,3), nodes (T,6,3)");
        std::shared_ptr<radia::bem::P1EntryProvider> provider;
        { py::gil_scoped_release release;
          provider=std::make_shared<radia::bem::P1EntryProvider>(coords.data(),int(coords.shape(0)),
              triangles.data(),int(triangles.shape(0)),nodes.data(),regular_degree,singular_order,cache_bytes); }
        return py::make_tuple(std::make_unique<PyHACApKBEMManager>(provider,false),
            std::make_unique<PyHACApKBEMManager>(provider,true),provider);
    },py::arg("coords"),py::arg("triangles"),py::arg("nodes"),py::arg("regular_degree"),
      py::arg("singular_order"),py::arg("cache_bytes")=8*1024*1024,
      "Owned P1 geometry and two on-demand HACApK managers; no dense entries. Caller owns TaskManager.");

    // ========================================================================
    // Fast C++ Galerkin SL/DL assembler -- Phase 1.9
    // ========================================================================
    m.def("_AssembleSLDL_Galerkin",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> verts,
           py::array_t<int64_t, py::array::c_style | py::array::forcecast> tris,
           py::array_t<double, py::array::c_style | py::array::forcecast> p2_nodes,
           int regular_quad_degree,
           int singular_n_q,
           int n_threads)
        {
            auto vb = verts.unchecked<2>();
            auto tb = tris.unchecked<2>();
            auto pb = p2_nodes.unchecked<3>();
            const int n_v = static_cast<int>(vb.shape(0));
            const int n_t = static_cast<int>(tb.shape(0));
            if (vb.shape(1) != 3) throw std::invalid_argument("verts must be (N, 3)");
            if (tb.shape(1) != 3) throw std::invalid_argument("tris must be (N_t, 3)");
            if (pb.shape(0) != n_t || pb.shape(1) != 6 || pb.shape(2) != 3)
                throw std::invalid_argument("p2_nodes must be (N_t, 6, 3)");

            py::array_t<double> SL({n_v, n_v});
            py::array_t<double> DL({n_v, n_v});
            // Direct pointers into numpy buffers
            const double* verts_ptr = static_cast<const double*>(verts.data());
            const int64_t* tris_ptr = static_cast<const int64_t*>(tris.data());
            const double* p2_ptr = static_cast<const double*>(p2_nodes.data());
            double* SL_ptr = static_cast<double*>(SL.mutable_data());
            double* DL_ptr = static_cast<double*>(DL.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bem::AssembleSLDL(
                    verts_ptr, n_v,
                    tris_ptr, n_t,
                    p2_ptr,
                    regular_quad_degree,
                    singular_n_q,
                    n_threads,
                    SL_ptr,
                    DL_ptr);
            }
            return py::make_tuple(SL, DL);
        },
        py::arg("verts"), py::arg("tris"), py::arg("p2_nodes"),
        py::arg("regular_quad_degree") = 11,
        py::arg("singular_n_q") = 8,
        py::arg("n_threads") = 0,
        R"pbdoc(
            Build dense SL and DL Galerkin matrices on a P1 H1 surface
            mesh with optional P2-curved geometry.  Uses Sauter-Schwab
            Duffy 4D quadrature for singular pairs and tensor-product
            Gauss for regular pairs.  Internally OpenMP-parallel.

            Args:
                verts: (n_v, 3) vertex coords [m]
                tris:  (n_t, 3) int64 triangle vertex indices into verts
                p2_nodes: (n_t, 6, 3) per-tri P2 Lagrange node coords in
                          order [v0, v1, v2, mid01, mid12, mid20].
                          For flat tris: pass corner mid-points (0.5*(v0+v1)
                          etc.).  For curved geometry: pass nodes
                          extracted via mesh.GetTrafo at the 6 P2 ref pts.
                regular_quad_degree: triangle Gauss degree for non-singular
                          pairs (default 11; uses Stroud 7-pt for <=5,
                          13-pt for <=7, Duffy n*n GL for higher).
                singular_n_q: 1D Gauss-Legendre order for SS Duffy sub-cubes.
                          n_q^4 nodes per sub-cube; 2/5/6 sub-cubes for
                          vertex/edge/identical (default 8 -> ~25k pts/pair).
                n_threads: 0 = OpenMP default (typically all cores).

            Returns:
                (SL, DL): tuple of (n_v, n_v) float64 ndarrays.
                          Convention matches NGSolve.bem LaplaceSL/LaplaceDL
                          (verified bit-exact to 1e-10).
        )pbdoc");

    // ========================================================================
    // Lagrange-P2 H1 variant of the C++ Galerkin SL/DL assembler.
    // 6 basis functions per triangle: 3 vertex + 3 edge mid-point hats.
    // ========================================================================
    m.def("_AssembleSLDL_Galerkin_P2",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> verts,
           py::array_t<int64_t, py::array::c_style | py::array::forcecast> tris,
           py::array_t<double, py::array::c_style | py::array::forcecast> p2_nodes,
           py::array_t<int64_t, py::array::c_style | py::array::forcecast> dofs_per_tri,
           int n_dof,
           int regular_quad_degree,
           int singular_n_q,
           int n_threads)
        {
            auto vb = verts.unchecked<2>();
            auto tb = tris.unchecked<2>();
            auto pb = p2_nodes.unchecked<3>();
            auto db = dofs_per_tri.unchecked<2>();
            const int n_v = static_cast<int>(vb.shape(0));
            const int n_t = static_cast<int>(tb.shape(0));
            if (vb.shape(1) != 3) throw std::invalid_argument("verts must be (N, 3)");
            if (tb.shape(1) != 3) throw std::invalid_argument("tris must be (N_t, 3)");
            if (pb.shape(0) != n_t || pb.shape(1) != 6 || pb.shape(2) != 3)
                throw std::invalid_argument("p2_nodes must be (N_t, 6, 3)");
            if (db.shape(0) != n_t || db.shape(1) != 6)
                throw std::invalid_argument("dofs_per_tri must be (N_t, 6)");
            if (n_dof <= 0)
                throw std::invalid_argument("n_dof must be positive");

            py::array_t<double> SL({n_dof, n_dof});
            py::array_t<double> DL({n_dof, n_dof});
            const double* verts_ptr = static_cast<const double*>(verts.data());
            const int64_t* tris_ptr = static_cast<const int64_t*>(tris.data());
            const double* p2_ptr = static_cast<const double*>(p2_nodes.data());
            const int64_t* dofs_ptr = static_cast<const int64_t*>(dofs_per_tri.data());
            double* SL_ptr = static_cast<double*>(SL.mutable_data());
            double* DL_ptr = static_cast<double*>(DL.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bem::AssembleSLDL_P2(
                    verts_ptr, n_v,
                    tris_ptr, n_t,
                    p2_ptr,
                    dofs_ptr,
                    n_dof,
                    regular_quad_degree,
                    singular_n_q,
                    n_threads,
                    SL_ptr,
                    DL_ptr);
            }
            return py::make_tuple(SL, DL);
        },
        py::arg("verts"), py::arg("tris"), py::arg("p2_nodes"),
        py::arg("dofs_per_tri"), py::arg("n_dof"),
        py::arg("regular_quad_degree") = 11,
        py::arg("singular_n_q") = 8,
        py::arg("n_threads") = 0,
        R"pbdoc(
            Build dense SL and DL Galerkin matrices on a P2 H1 LAGRANGE
            surface basis (6 hats per triangle: 3 vertices + 3 edge
            mid-points), with optional P2-curved geometry.  Output is
            (n_dof, n_dof) where n_dof = n_v + n_unique_edges.

            Args:
                verts: (n_v, 3) corner vertex coords [m]
                tris:  (n_t, 3) int64 corner-vertex indices
                p2_nodes: (n_t, 6, 3) per-tri Lagrange node coords in
                          order [v0, v1, v2, mid01, mid12, mid20]
                dofs_per_tri: (n_t, 6) int64 global Lagrange DOF indices
                          per local basis function, same node ordering
                          as p2_nodes.
                n_dof:    output matrix size.
                regular_quad_degree, singular_n_q: same semantics as
                          _AssembleSLDL_Galerkin (P1 entry).
                n_threads: 0 = OpenMP default.

            Returns:
                (SL, DL) of shape (n_dof, n_dof) float64.
        )pbdoc");

    // ========================================================================
    // Fast finite-segment Biot-Savart H (complex per-segment currents).
    // Replaces the pure-numpy compute_phi_inc_from_filaments inner kernel.
    // ========================================================================
    m.def("_HFromSegmentsComplex",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> segs,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           py::array_t<double, py::array::c_style | py::array::forcecast> I_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> I_im,
           int n_threads)
        {
            auto sb = segs.unchecked<3>();
            auto ob = obs.unchecked<2>();
            auto rb = I_re.unchecked<1>();
            auto ib = I_im.unchecked<1>();
            const int n_seg = static_cast<int>(sb.shape(0));
            const int n_obs = static_cast<int>(ob.shape(0));
            if (sb.shape(1) != 2 || sb.shape(2) != 3)
                throw std::invalid_argument("segs must be (N_seg, 2, 3)");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");
            if ((int)rb.shape(0) != n_seg || (int)ib.shape(0) != n_seg)
                throw std::invalid_argument("I_re/I_im must have length N_seg");

            py::array_t<double> H_re({n_obs, 3});
            py::array_t<double> H_im({n_obs, 3});

            const double* segs_ptr = static_cast<const double*>(segs.data());
            const double* obs_ptr  = static_cast<const double*>(obs.data());
            const double* re_ptr   = static_cast<const double*>(I_re.data());
            const double* im_ptr   = static_cast<const double*>(I_im.data());
            double* hre_ptr        = static_cast<double*>(H_re.mutable_data());
            double* him_ptr        = static_cast<double*>(H_im.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bs::HFromSegmentsComplex(
                    segs_ptr, n_seg, obs_ptr, n_obs,
                    re_ptr, im_ptr,
                    hre_ptr, him_ptr,
                    n_threads);
            }
            return py::make_tuple(H_re, H_im);
        },
        py::arg("segs"), py::arg("obs"),
        py::arg("I_re"), py::arg("I_im"),
        py::arg("n_threads") = 0,
        R"pbdoc(
            Finite-segment Biot-Savart H at obs points with complex per-segment
            currents.  Drop-in replacement for the pure-numpy
            _h_segments_complex helper used by compute_phi_inc_from_filaments.

            Args:
                segs:  (N_seg, 2, 3) endpoints (p1, p2) for each segment [m]
                obs:   (N_obs, 3) observation points [m]
                I_re:  (N_seg,) real part of complex per-segment current [A]
                I_im:  (N_seg,) imag part
                n_threads: 0 = TaskManager default; > 0 = request that many.

            Returns:
                (H_re, H_im): tuple of (N_obs, 3) float64 arrays such that
                             H = H_re + 1j*H_im is the complex H [A/m].
        )pbdoc");

    // ========================================================================
    // Fast finite-segment vector potential A (complex per-segment currents).
    // Companion to _HFromSegmentsComplex.  Used by FilamentBundleAC.fld('a')
    // and by Telegen-reciprocity DeltaL = (1/I^2) * int_S J_s . A_inc dS.
    // ========================================================================
    m.def("_AFromSegmentsComplex",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> segs,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           py::array_t<double, py::array::c_style | py::array::forcecast> I_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> I_im,
           int n_threads)
        {
            auto sb = segs.unchecked<3>();
            auto ob = obs.unchecked<2>();
            auto rb = I_re.unchecked<1>();
            auto ib = I_im.unchecked<1>();
            const int n_seg = static_cast<int>(sb.shape(0));
            const int n_obs = static_cast<int>(ob.shape(0));
            if (sb.shape(1) != 2 || sb.shape(2) != 3)
                throw std::invalid_argument("segs must be (N_seg, 2, 3)");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");
            if ((int)rb.shape(0) != n_seg || (int)ib.shape(0) != n_seg)
                throw std::invalid_argument("I_re/I_im must have length N_seg");

            py::array_t<double> A_re({n_obs, 3});
            py::array_t<double> A_im({n_obs, 3});

            const double* segs_ptr = static_cast<const double*>(segs.data());
            const double* obs_ptr  = static_cast<const double*>(obs.data());
            const double* re_ptr   = static_cast<const double*>(I_re.data());
            const double* im_ptr   = static_cast<const double*>(I_im.data());
            double* are_ptr        = static_cast<double*>(A_re.mutable_data());
            double* aim_ptr        = static_cast<double*>(A_im.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bs::AFromSegmentsComplex(
                    segs_ptr, n_seg, obs_ptr, n_obs,
                    re_ptr, im_ptr,
                    are_ptr, aim_ptr,
                    n_threads);
            }
            return py::make_tuple(A_re, A_im);
        },
        py::arg("segs"), py::arg("obs"),
        py::arg("I_re"), py::arg("I_im"),
        py::arg("n_threads") = 0,
        R"pbdoc(
            Finite-segment vector potential A at obs points with complex
            per-segment currents.  Companion to _HFromSegmentsComplex.

            For each segment of length L from p1 to p2 with unit direction e_l,
            and obs P, with t = (P-p1) . e_l, r1 = |P-p1|, r2 = |P-p2|:

                A = (mu_0/(4*pi)) * I * log( ((L-t) + r2) / (-t + r1) ) * e_l

            Output is in T*m (SI).  Sums contributions from all segments.

            Args:
                segs:  (N_seg, 2, 3) endpoints (p1, p2) for each segment [m]
                obs:   (N_obs, 3) observation points [m]
                I_re:  (N_seg,) real part of complex per-segment current [A]
                I_im:  (N_seg,) imag part
                n_threads: 0 = TaskManager default; > 0 = request that many.

            Returns:
                (A_re, A_im): tuple of (N_obs, 3) float64 arrays such that
                             A = A_re + 1j*A_im is the complex A [T*m].
        )pbdoc");

    // ========================================================================
    // Fast surface-current Biot-Savart on triangulated surface
    // (piecewise-constant complex J_s per triangle).  Used to evaluate the
    // workpiece's induced B and A from the SIBC stream function.
    // ========================================================================
    m.def("_AFromTrianglesComplex",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> verts,
           py::array_t<double, py::array::c_style | py::array::forcecast> J_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> J_im,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           int n_threads)
        {
            auto vb = verts.unchecked<3>();
            auto jr = J_re.unchecked<2>();
            auto ji = J_im.unchecked<2>();
            auto ob = obs.unchecked<2>();
            const int n_t   = static_cast<int>(vb.shape(0));
            const int n_obs = static_cast<int>(ob.shape(0));
            if (vb.shape(1) != 3 || vb.shape(2) != 3)
                throw std::invalid_argument("verts must be (N_t, 3, 3)");
            if ((int)jr.shape(0) != n_t || (int)ji.shape(0) != n_t
                || jr.shape(1) != 3 || ji.shape(1) != 3)
                throw std::invalid_argument("J_re/J_im must be (N_t, 3)");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");

            py::array_t<double> A_re({n_obs, 3});
            py::array_t<double> A_im({n_obs, 3});

            const double* v_ptr = static_cast<const double*>(verts.data());
            const double* jr_ptr = static_cast<const double*>(J_re.data());
            const double* ji_ptr = static_cast<const double*>(J_im.data());
            const double* o_ptr  = static_cast<const double*>(obs.data());
            double* are = static_cast<double*>(A_re.mutable_data());
            double* aim = static_cast<double*>(A_im.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bs::AFromTrianglesComplex(
                    v_ptr, n_t, jr_ptr, ji_ptr,
                    o_ptr, n_obs, are, aim, n_threads);
            }
            return py::make_tuple(A_re, A_im);
        },
        py::arg("verts"), py::arg("J_re"), py::arg("J_im"),
        py::arg("obs"), py::arg("n_threads") = 0,
        R"pbdoc(
            Vector potential A at obs points from a triangulated surface
            with piecewise-constant complex J_s per triangle.

            Args:
                verts: (N_t, 3, 3) triangle vertices [m]
                J_re:  (N_t, 3) real part of per-triangle J_s [A/m]
                J_im:  (N_t, 3) imag part
                obs:   (N_obs, 3) observation points [m]
                n_threads: 0 = TaskManager default; > 0 = request that many.

            Returns:
                (A_re, A_im): tuple of (N_obs, 3) float64 arrays such that
                             A = A_re + 1j*A_im is the complex A [T*m].

            3-point Gauss quadrature; non-singular evaluation only.
        )pbdoc");

    m.def("_BFromTrianglesComplex",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> verts,
           py::array_t<double, py::array::c_style | py::array::forcecast> J_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> J_im,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           int n_threads)
        {
            auto vb = verts.unchecked<3>();
            auto jr = J_re.unchecked<2>();
            auto ji = J_im.unchecked<2>();
            auto ob = obs.unchecked<2>();
            const int n_t   = static_cast<int>(vb.shape(0));
            const int n_obs = static_cast<int>(ob.shape(0));
            if (vb.shape(1) != 3 || vb.shape(2) != 3)
                throw std::invalid_argument("verts must be (N_t, 3, 3)");
            if ((int)jr.shape(0) != n_t || (int)ji.shape(0) != n_t
                || jr.shape(1) != 3 || ji.shape(1) != 3)
                throw std::invalid_argument("J_re/J_im must be (N_t, 3)");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");

            py::array_t<double> B_re({n_obs, 3});
            py::array_t<double> B_im({n_obs, 3});

            const double* v_ptr = static_cast<const double*>(verts.data());
            const double* jr_ptr = static_cast<const double*>(J_re.data());
            const double* ji_ptr = static_cast<const double*>(J_im.data());
            const double* o_ptr  = static_cast<const double*>(obs.data());
            double* bre = static_cast<double*>(B_re.mutable_data());
            double* bim = static_cast<double*>(B_im.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::bs::BFromTrianglesComplex(
                    v_ptr, n_t, jr_ptr, ji_ptr,
                    o_ptr, n_obs, bre, bim, n_threads);
            }
            return py::make_tuple(B_re, B_im);
        },
        py::arg("verts"), py::arg("J_re"), py::arg("J_im"),
        py::arg("obs"), py::arg("n_threads") = 0,
        R"pbdoc(
            Magnetic flux density B at obs points from a triangulated
            surface with piecewise-constant complex J_s per triangle.

            Args:
                verts: (N_t, 3, 3) triangle vertices [m]
                J_re:  (N_t, 3) real part of per-triangle J_s [A/m]
                J_im:  (N_t, 3) imag part
                obs:   (N_obs, 3) observation points [m]
                n_threads: 0 = TaskManager default; > 0 = request that many.

            Returns:
                (B_re, B_im): tuple of (N_obs, 3) float64 arrays such that
                             B = B_re + 1j*B_im is the complex B [T].

            3-point Gauss quadrature; non-singular evaluation only.
        )pbdoc");

    // ========================================================================
    // Equivalence-theorem near-field source -- Phase A static H reconstruction
    // (Schelkunoff/Love).  See docs/equivalence_source/CPP_DESIGN.md.
    // Replaces the Python Stratton-Chu inner loop in
    // src/radia/equivalence_source.py:evaluate_static_H().
    // ========================================================================
    m.def("_EquivalenceSourceStaticH",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> centroids,
           py::array_t<double, py::array::c_style | py::array::forcecast> normals,
           py::array_t<double, py::array::c_style | py::array::forcecast> areas,
           py::array_t<double, py::array::c_style | py::array::forcecast> H_surf,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           int n_threads)
        {
            auto cb = centroids.unchecked<2>();
            auto nb = normals.unchecked<2>();
            auto ab = areas.unchecked<1>();
            auto hb = H_surf.unchecked<2>();
            auto ob = obs.unchecked<2>();
            const int n_faces = static_cast<int>(cb.shape(0));
            const int n_obs   = static_cast<int>(ob.shape(0));
            if (cb.shape(1) != 3 || nb.shape(1) != 3 || hb.shape(1) != 3)
                throw std::invalid_argument("centroids/normals/H_surf must be (N, 3)");
            if ((int)nb.shape(0) != n_faces || (int)ab.shape(0) != n_faces
                || (int)hb.shape(0) != n_faces)
                throw std::invalid_argument(
                    "centroids/normals/areas/H_surf must have matching N_faces");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");

            py::array_t<double> H_out({n_obs, 3});

            const double* c_ptr = static_cast<const double*>(centroids.data());
            const double* n_ptr = static_cast<const double*>(normals.data());
            const double* a_ptr = static_cast<const double*>(areas.data());
            const double* h_ptr = static_cast<const double*>(H_surf.data());
            const double* o_ptr = static_cast<const double*>(obs.data());
            double* out_ptr = static_cast<double*>(H_out.mutable_data());

            {
                py::gil_scoped_release rel;
                radia::eqsrc::EvaluateStaticH(
                    c_ptr, n_ptr, a_ptr, h_ptr, n_faces,
                    o_ptr, n_obs, out_ptr, n_threads);
            }
            return H_out;
        },
        py::arg("centroids"), py::arg("normals"), py::arg("areas"),
        py::arg("H_surf"), py::arg("obs"), py::arg("n_threads") = 0,
        R"pbdoc(
            Equivalence-theorem magnetostatic H reconstruction at obs
            points from per-face surface sources on a closed
            triangulated surface.

            Stratton-Chu static reduction:
                H(r) = (1/(4 pi)) * sum_faces
                        { grad(1/R) x J_s  -  (n . H_s) grad(1/R) } * dS
            with J_s = n x H_s, R = |r - centroid|,
                 grad(1/R) = -R_vec / R^3.

            Args:
                centroids: (N_faces, 3) face centroids [m]
                normals:   (N_faces, 3) OUTWARD unit normals
                areas:     (N_faces,)   face areas [m^2]
                H_surf:    (N_faces, 3) H phasor REAL part at centroid
                                         [A/m].  Static reduction; the
                                         imaginary part is zero by
                                         definition for omega = 0.
                obs:       (N_obs, 3)   observation points [m].  MUST be
                                         outside the closed surface.
                n_threads: 0 = NGSolve TaskManager default;
                           > 0 = request that many.

            Returns:
                H_out: (N_obs, 3) float64 reconstructed H [A/m].

            Phase A (omega = 0 only); Phase B will add
            _EquivalenceSourceHarmonic for full dyadic GF.
        )pbdoc");

    // ========================================================================
    // Phase B: time-harmonic dyadic Stratton-Chu reconstruction.
    // Resolves the former Phase 2 66% near-field undershoot from
    // missing (1/k^2) grad-grad psi term).
    // ========================================================================
    m.def("_EquivalenceSourceHarmonic",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> centroids,
           py::array_t<double, py::array::c_style | py::array::forcecast> normals,
           py::array_t<double, py::array::c_style | py::array::forcecast> areas,
           py::array_t<double, py::array::c_style | py::array::forcecast> E_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> E_im,
           py::array_t<double, py::array::c_style | py::array::forcecast> H_re,
           py::array_t<double, py::array::c_style | py::array::forcecast> H_im,
           py::array_t<double, py::array::c_style | py::array::forcecast> obs,
           double omega,
           int n_threads)
        {
            auto cb = centroids.unchecked<2>();
            auto nb = normals.unchecked<2>();
            auto ab = areas.unchecked<1>();
            auto er = E_re.unchecked<2>();
            auto ei = E_im.unchecked<2>();
            auto hr = H_re.unchecked<2>();
            auto hi = H_im.unchecked<2>();
            auto ob = obs.unchecked<2>();
            const int n_faces = static_cast<int>(cb.shape(0));
            const int n_obs   = static_cast<int>(ob.shape(0));
            if (cb.shape(1) != 3 || nb.shape(1) != 3
                || er.shape(1) != 3 || ei.shape(1) != 3
                || hr.shape(1) != 3 || hi.shape(1) != 3)
                throw std::invalid_argument("centroids/normals/E_re/E_im/H_re/H_im must be (N, 3)");
            if ((int)nb.shape(0) != n_faces || (int)ab.shape(0) != n_faces
                || (int)er.shape(0) != n_faces || (int)ei.shape(0) != n_faces
                || (int)hr.shape(0) != n_faces || (int)hi.shape(0) != n_faces)
                throw std::invalid_argument("all face arrays must share N_faces");
            if (ob.shape(1) != 3)
                throw std::invalid_argument("obs must be (N_obs, 3)");
            if (omega <= 0.0)
                throw std::invalid_argument("omega must be > 0 for harmonic; use _EquivalenceSourceStaticH for omega = 0");

            py::array_t<double> Eo_re({n_obs, 3});
            py::array_t<double> Eo_im({n_obs, 3});
            py::array_t<double> Ho_re({n_obs, 3});
            py::array_t<double> Ho_im({n_obs, 3});

            {
                py::gil_scoped_release rel;
                radia::eqsrc::EvaluateHarmonic(
                    static_cast<const double*>(centroids.data()),
                    static_cast<const double*>(normals.data()),
                    static_cast<const double*>(areas.data()),
                    static_cast<const double*>(E_re.data()),
                    static_cast<const double*>(E_im.data()),
                    static_cast<const double*>(H_re.data()),
                    static_cast<const double*>(H_im.data()),
                    n_faces,
                    static_cast<const double*>(obs.data()),
                    n_obs, omega,
                    static_cast<double*>(Eo_re.mutable_data()),
                    static_cast<double*>(Eo_im.mutable_data()),
                    static_cast<double*>(Ho_re.mutable_data()),
                    static_cast<double*>(Ho_im.mutable_data()),
                    n_threads);
            }
            return py::make_tuple(Eo_re, Eo_im, Ho_re, Ho_im);
        },
        py::arg("centroids"), py::arg("normals"), py::arg("areas"),
        py::arg("E_re"), py::arg("E_im"),
        py::arg("H_re"), py::arg("H_im"),
        py::arg("obs"), py::arg("omega"),
        py::arg("n_threads") = 0,
        R"pbdoc(
            Equivalence-theorem time-harmonic (E, H) reconstruction at
            obs points with FULL dyadic Green's function.

            Full Stratton-Chu: includes the (1/k^2) grad-grad-psi term
            that the scalar form omits.  Resolves the deep-near-field
            undershoot seen before the dyadic-kernel fix.

            Args:
                centroids: (N_faces, 3) face centroids [m]
                normals:   (N_faces, 3) OUTWARD unit normals
                areas:     (N_faces,)   face areas [m^2]
                E_re,E_im: (N_faces, 3) E phasor at centroid [V/m]
                H_re,H_im: (N_faces, 3) H phasor at centroid [A/m]
                obs:       (N_obs, 3)   observation points [m]
                omega:     angular frequency [rad/s] (> 0; use
                           _EquivalenceSourceStaticH for omega = 0)
                n_threads: 0 = TaskManager default

            Returns:
                (E_re, E_im, H_re, H_im) tuple of (N_obs, 3) arrays.

            Per docs/equivalence_source/CPP_DESIGN.md sec 3.2.
        )pbdoc");

    // ========================================================================
    // Closed-form cuboid average B (Wakao Part 6 §7) -- Phase beta v4.22.0
    // ========================================================================
    m.def("_average_B_in_box",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> M,
           py::array_t<double, py::array::c_style | py::array::forcecast> src_min,
           py::array_t<double, py::array::c_style | py::array::forcecast> src_max,
           py::array_t<double, py::array::c_style | py::array::forcecast> tgt_min,
           py::array_t<double, py::array::c_style | py::array::forcecast> tgt_max)
        {
            if (M.size() != 3 || src_min.size() != 3 || src_max.size() != 3
                || tgt_min.size() != 3 || tgt_max.size() != 3)
                throw std::invalid_argument("M, src_min, src_max, tgt_min, tgt_max must each have length 3");
            py::array_t<double> B(3);
            radia::average_field::AverageBInBox(
                static_cast<const double*>(M.data()),
                static_cast<const double*>(src_min.data()),
                static_cast<const double*>(src_max.data()),
                static_cast<const double*>(tgt_min.data()),
                static_cast<const double*>(tgt_max.data()),
                static_cast<double*>(B.mutable_data()));
            return B;
        },
        py::arg("M"), py::arg("src_min"), py::arg("src_max"),
        py::arg("tgt_min"), py::arg("tgt_max"),
        R"pbdoc(
            Spatial average of B over a target rectangular box from
            uniform magnetisation in a source rectangular box.

            Closed form: 64-corner sum of 3-fold antiderivatives G1, G2
            (Phase alpha derivation, sympy-verified). Both source and
            target must be axis-aligned cuboids. Overlapping cuboids are
            handled via a mu_0 * M * V_overlap / V_T correction term.

            Args:
                M:        (3,) magnetisation [A/m]
                src_min:  (3,) lower corner of source cuboid [m]
                src_max:  (3,) upper corner of source cuboid [m]
                tgt_min:  (3,) lower corner of target cuboid [m]
                tgt_max:  (3,) upper corner of target cuboid [m]

            Returns:
                B: (3,) average <B_x>, <B_y>, <B_z> over target box [T]

            Caveat: the 64-corner sum suffers ULP cancellation when V_T
            is much smaller than the source box; in that regime use the
            Gauss-Legendre numerical fallback in
            radia.analytical_formulas.cuboid_average_field.
        )pbdoc");

    m.def("_average_demag_tensor",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> src_min,
           py::array_t<double, py::array::c_style | py::array::forcecast> src_max,
           py::array_t<double, py::array::c_style | py::array::forcecast> tgt_min,
           py::array_t<double, py::array::c_style | py::array::forcecast> tgt_max)
        {
            if (src_min.size() != 3 || src_max.size() != 3
                || tgt_min.size() != 3 || tgt_max.size() != 3)
                throw std::invalid_argument("src_min, src_max, tgt_min, tgt_max must each have length 3");
            py::array_t<double> A({3, 3});
            radia::average_field::AverageDemagTensor(
                static_cast<const double*>(src_min.data()),
                static_cast<const double*>(src_max.data()),
                static_cast<const double*>(tgt_min.data()),
                static_cast<const double*>(tgt_max.data()),
                static_cast<double*>(A.mutable_data()));
            return A;
        },
        py::arg("src_min"), py::arg("src_max"),
        py::arg("tgt_min"), py::arg("tgt_max"),
        R"pbdoc(
            3x3 average demag tensor A_T such that
                <B>_T = mu_0 * (A_T @ M + M * V_overlap / V_T)
            for source/target axis-aligned cuboids.
        )pbdoc");

    // ========================================================================
    // (ACA+)+TSVD generic least-norm solver (kernel-agnostic).
    // The matrix entry A(i,j) is supplied by a Python callable entry(i,j),
    // so the same machinery serves any Radia source family (coil Biot-Savart,
    // fixed-magnetization field kernels, ...).  ACA+ is HACApK's cHACApK_acaplus.
    // ========================================================================
    m.def("_stream_metric_tsvd",
        [](py::array_t<double, py::array::f_style | py::array::forcecast> C,
           py::array_t<double, py::array::f_style | py::array::forcecast> D,
           const py::function& solve_metric)
        {
            if (C.ndim() != 2 || D.ndim() != 2 || C.shape(1) != D.shape(1))
                throw std::invalid_argument("C and D must be matrices with the same column count");
            auto r = radia::stream_function::MetricTSVD(
                static_cast<int>(C.shape(0)), static_cast<int>(D.shape(0)),
                static_cast<int>(C.shape(1)), C.data(), D.data(),
                [&](double* rhs, int rows, int cols) {
                    py::array_t<double> input({cols, rows});
                    std::copy_n(rhs, input.size(), input.mutable_data());
                    auto solved = py::array_t<double, py::array::c_style | py::array::forcecast>(
                        solve_metric(input));
                    if (solved.ndim() != 2 || solved.shape(0) != cols || solved.shape(1) != rows)
                        throw std::invalid_argument("invalid metric solve result shape");
                    std::copy_n(solved.data(), solved.size(), rhs);
                });
            py::array_t<double> U({r.M, r.modes});
            py::array_t<double> sigma(r.modes);
            py::array_t<double> V({r.N, r.modes});
            std::copy(r.U.begin(), r.U.end(), U.mutable_data());
            std::copy(r.S.begin(), r.S.end(), sigma.mutable_data());
            std::copy(r.V.begin(), r.V.end(), V.mutable_data());
            return py::make_tuple(U, sigma, V);
        }, py::arg("C"), py::arg("D"), py::arg("solve_metric"));

    m.def("_stream_aca_tsvd",
        [](int M, int N, std::function<double(int, int)> entry,
           int modes, int kmax, double aca_eps)
        {
            if (M <= 0 || N <= 0)
                throw std::invalid_argument("M and N must be positive");
            if (!entry)
                throw std::invalid_argument("entry callback must be callable");
            radia::stream_function::TSVDResult r =
                radia::stream_function::ACATSVD(
                    M, N, entry, modes, kmax, aca_eps);

            py::array_t<double> U({r.M, r.modes});
            py::array_t<double> S(r.modes);
            py::array_t<double> V({r.N, r.modes});
            double* pU = static_cast<double*>(U.mutable_data());
            double* pS = static_cast<double*>(S.mutable_data());
            double* pV = static_cast<double*>(V.mutable_data());
            for (size_t i = 0; i < r.U.size(); ++i) pU[i] = r.U[i];
            for (size_t i = 0; i < r.S.size(); ++i) pS[i] = r.S[i];
            for (size_t i = 0; i < r.V.size(); ++i) pV[i] = r.V[i];
            return py::make_tuple(U, S, V, r.k_aca);
        },
        py::arg("M"), py::arg("N"), py::arg("entry"),
        py::arg("modes"), py::arg("kmax"),
        py::arg("aca_eps") = 1.0e-4,
        R"pbdoc(
            (ACA+)+TSVD recompressed truncated SVD of an M x N matrix A whose
            entries are supplied on demand by the callback entry(i, j) ->
            A(i,j) (0-based row i in [0,M), col j in [0,N)).  Kernel-agnostic:
            the callback may use any Radia field computation (coil Biot-Savart,
            fixed-magnetization field kernels, ...).  ACA+ is delegated to HACApK
            (cHACApK_acaplus).  Returns (U, S, V, k_aca):
              U:     (M, modes) row-major
              S:     (modes,)
              V:     (N, modes) row-major
              k_aca: ACA+ rank found before truncation
            Recompression is the standard "SVD of a low-rank product": QR each
            tall-skinny ACA factor (C, D), then ONE small kt x kt SVD (peer
            review JIAM-2026-36).  The legacy manuscript Method 2/3 were removed.
        )pbdoc");
}
