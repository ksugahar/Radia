#include "mex.h"
#include "matrix_layout.hpp"
#include "../state_space.hpp"
#include "beam_adapter.hpp"

#include "rad_hdiv_field_evaluator.h"
#include "rad_hdiv_vim.h"
#include "rad_hdiv_hysteresis.h"
#include "rad_stream_function.h"
#include "rad_evrs_tmethod.h"
#include "rad_equivalence_source.h"
#include "rad_biot_savart_surface.h"
#include "rad_biot_savart_filaments.h"
#include "rad_hybrid_vim_schur.h"
#include "rad_hacapk_bem.h"
#include "rad_hacapk_peec.h"
#include "rad_bem_galerkin.h"
#include "rad_ngsolve_field_coefficients.h"
#include "rad_planar_charges.h"
#include "rad_ngsolve_operators.h"
#include "rad_ngsolve_radia_field.h"
#include <core/taskmanager.hpp>
#include <bdbequations.hpp>
#include <bilinearform.hpp>
#include <cg.hpp>
#include <coefficient.hpp>
#include <core/flags.hpp>
#include <h1hofespace.hpp>
#include <hcurl_equations.hpp>
#include <hcurlhofespace.hpp>
#include <hdiv_equations.hpp>
#include <hdivhofespace.hpp>
#include <gridfunction.hpp>
#include <linearform.hpp>
#include <meshaccess.hpp>
#include <postproc.hpp>
#include <sparsematrix.hpp>
#include <sparsecholesky.hpp>
#include "radia_mex_sparse_symmetry.h"
#include <symbolicintegrator.hpp>
// Shared SparseSolv types must preserve BaseMatrix scalar-type metadata.
#include <sparsesolv/preconditioners/complex_compact_ams.hpp>
#include <sparsesolv/ngsolve/sparsesolv_solvers.hpp>
#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <climits>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
#include <optional>
#include <filesystem>
#include <iterator>

// MEX owns the typed handles. NGSolve and SparseSolv own the native objects
// and numerical operations behind those handles.
int shared_cpu_threads();
extern "C" {
std::uint64_t RadObjectRegistryEpoch();
int RadObjRecCur(int* result, double* center, double* lengths, double* current);
int RadObjThckPgn(int* result, double center, double length, double* polygon,
                  int vertex_count, char axis, double* magnetization);
int RadObjCylMag(int* result, double* center, double radius, double height,
                 int segments, char axis, double* magnetization);
int RadObjArcPgnMag(int* result, double* center, char axis, double* polygon, int vertices,
                    double* angles, int segments, char symmetry, double* magnetization);
int RadObjArcCur(int* result, double* center, double* radii, double* angles, double height,
                 int segments, char segmentation, char axis, double current);
int RadObjRaceTrk(int* result, double* center, double* radii, double* lengths, double height,
                  int segments, char segmentation, char axis, double current);
int RadObjPolyhdr(int* result, double* vertices, int vertex_count, int* faces,
                 int* lengths, int face_count, double* magnetization, double* magnetization_gradient,
                 double* current, double* current_gradient);
int RadUtiDel(int* result, int key);
int RadObjCnt(int* result, int* keys, int count);
int RadObjAddToCnt(int key, int* keys, int count);
int RadObjDpl(int* result, int key, char* option);
int RadObjFlmCur(int* result, double* points, int count, double current);
int RadObjSetM(int key, double* magnetization);
int RadObjM(double* data, int* shape, int key);
const double* RadObjMResultView(int count);
void RadDoubleResultClear();
const double* RadDoubleResultView(std::uint64_t count, int* columns, int* rows);
int RadFldLst(double* data, int* count, int source, char* field, double* first,
              double* last, int points, char* argument, double start);
int RadFldInt(double* data, int* count, int source, char* mode, char* field,
              double* first, double* last);
int RadObjGeoVol(double* result, int key);
int RadObjDegFre(int* result, int key);
int RadObjScaleCur(int key, double scale);
int RadFldFrcShpRtg(int* result, double* center, double* dimensions);
int RadFldFrc(double* force, int* count, int source, int shape);
int RadTrfTrsl(int* result, double* displacement);
int RadTrfRot(int* result, double* point, double* axis, double angle);
int RadTrfInv(int* result);
int RadTrfCmbL(int* result, int original, int transform);
int RadTrfCmbR(int* result, int original, int transform);
int RadTrfOrnt(int* result, int object, int transform);
int RadMatLinIso(int* result, double susceptibility);
int RadMatLinAniso(int* result, double* susceptibility, double* easy_axis);
int RadMatPM(int* result, double remanence, double coercivity, double* easy_axis);
int RadMatSatIsoFrm(int* result, double* first, double* second, double* third);
int RadMatSatIsoTab(int* result, double* table, int rows);
int RadMatSatLamFrm(int* result, double* first, double* second, double* third,
                   double packing, double* normal);
int RadMatSatLamTab(int* result, double* table, int rows, double packing, double* normal);
int RadMatSatAniso(int* result, double* parallel, int parallel_size, double* perpendicular, int perpendicular_size);
int RadMatMvsH(double* result, int* count, int material, char* component, double* field);
int RadMatApl(int* result, int object, int material);
int RadGetSolveStats(double* values, int* count);
int RadSetRelaxParam(int* result, double value);
int RadGetRelaxParam(double* value);
int RadSetKeepMagnetization(int* result, int value);
int RadGetKeepMagnetization(int* value);
int RadSetNewtonMethod(int* result, int value);
int RadGetNewtonMethod(int* value);
int RadSetNewtonDamping(int* result, int enabled, int max_iterations, double minimum_omega);
int RadGetNewtonDampingStats(int* enabled, int* max_iterations, double* minimum_omega);
int RadSetBInputNewton(int* result, int value);
int RadGetBInputNewton(int* value);
int RadSetBInputHantila(int* result, int value);
int RadGetBInputHantila(int* value);
int RadSetHantilaAlpha(int* result, double value);
int RadGetHantilaAlpha(double* value);
int RadSetHantilaRelax(int* result, double value);
int RadGetHantilaRelax(double* value);
int RadObjCntBorrowMembers(int key, int* aliases, int capacity);
int RadObjCntCanAdd(int key, const int* members, int count);
}

namespace {

using Complex = std::complex<double>;
struct RadiaObjectDependency {
    int key;
    std::uint64_t epoch;
    std::uint64_t token = 0;
    std::uint64_t borrowed_from = 0;
};

struct NGSolveCoefficientHandle {
    std::vector<RadiaObjectDependency> radia_dependencies;
    std::shared_ptr<ngfem::CoefficientFunction> coefficient;
};

struct NGSolveGridFunctionHandle {
    std::shared_ptr<ngcomp::MeshAccess> mesh;
    std::shared_ptr<ngcomp::FESpace> fespace;
    std::shared_ptr<ngcomp::GridFunction> gridfunction;
    std::string space;
    int order = 0;
    bool nograds = true;
};

struct NGSolveLinearFormHandle {
    std::vector<RadiaObjectDependency> radia_dependencies;
    std::shared_ptr<ngcomp::MeshAccess> mesh;
    std::shared_ptr<ngcomp::FESpace> fespace;
    std::shared_ptr<ngcomp::LinearForm> form;
    std::shared_ptr<ngla::BaseVector> vector;
    std::shared_ptr<ngfem::CoefficientFunction> coefficient;
    std::string space;
    std::string source_name;
    std::string label;
    Complex source_value = Complex(1.0, 0.0);
};

struct NGSolveVectorHandle {
    std::shared_ptr<ngla::BaseVector> vector;
    // A GridFunction view must retain its owner while MATLAB holds the vector.
    std::shared_ptr<ngcomp::GridFunction> parent_gridfunction;
    // A LinearForm vector must retain its assembled form while MATLAB holds it.
    std::shared_ptr<ngcomp::LinearForm> parent_linear_form;
    // Vectors created from a native matrix retain that matrix for the same
    // lifetime guarantee when MATLAB keeps only the vector handle.
    std::shared_ptr<ngla::BaseMatrix> parent_matrix;
    // A solver result retains the solver and its matrix/preconditioner graph.
    std::shared_ptr<ngla::KrylovSpaceSolver> parent_solver;
    int component = 0;
    bool is_view = false;
};

struct NGSolveMeshHandle {
    std::shared_ptr<ngcomp::MeshAccess> mesh;
    std::string path;
};

struct NGSolveFESpaceHandle {
    std::shared_ptr<ngcomp::MeshAccess> mesh;
    std::shared_ptr<ngcomp::FESpace> fespace;
    std::string space;
    std::string dirichlet;
    int order = 0;
    bool nograds = true;
    bool is_complex = false;
};

struct NGSolveBilinearFormHandle {
    std::vector<RadiaObjectDependency> radia_dependencies;
    std::shared_ptr<ngcomp::MeshAccess> mesh;
    std::shared_ptr<ngcomp::FESpace> fespace;
    std::shared_ptr<ngcomp::BilinearForm> form;
    std::shared_ptr<ngla::BaseMatrix> matrix;
    std::shared_ptr<ngfem::CoefficientFunction> coefficient;
    std::string space;
    std::string form_name;
    std::string label;
};

struct NGSolveMatrixHandle {
    std::shared_ptr<ngla::BaseMatrix> matrix;
    std::shared_ptr<ngcomp::FESpace> fespace;
    std::string kind;
};

struct NGSolveSolverHandle {
    std::shared_ptr<ngla::KrylovSpaceSolver> solver;
    std::shared_ptr<ngla::BaseMatrix> matrix;
    std::shared_ptr<ngla::BaseMatrix> preconditioner;
    std::string method;
    double tolerance = 1e-8;
    int max_steps = 1000;
};

std::mutex registry_mutex;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveCoefficientHandle>>
    coefficient_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveGridFunctionHandle>>
    gridfunction_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveLinearFormHandle>>
    linear_form_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveVectorHandle>>
    vector_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveMeshHandle>>
    mesh_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveFESpaceHandle>>
    fespace_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveBilinearFormHandle>>
    bilinear_form_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveMatrixHandle>>
    matrix_registry;
std::unordered_map<std::uint64_t, std::unique_ptr<NGSolveSolverHandle>>
    solver_registry;
struct ChargeGramHandle {
    std::shared_ptr<RadHACApKChargeGram> manager;
    int n_dof;
};

std::unordered_map<std::uint64_t, std::unique_ptr<ChargeGramHandle>> charge_gram_registry;
struct HACApKBoundaryHandle {
    bool peec = false;
    std::vector<double> coordinates;
    std::vector<double> entries;
    std::unique_ptr<radia::PEECMatrixBuilder> builder;
    std::unique_ptr<RadHACApKBase> manager;
};
std::unordered_map<std::uint64_t, std::unique_ptr<HACApKBoundaryHandle>> hacapk_boundary_registry;
struct ChargeGramDerivativeHandle {
    std::shared_ptr<RadHACApKChargeGram> parent;
    std::unique_ptr<RadHACApKChargeGramDerivative> manager;
    int n_dof;
};

std::unordered_map<std::uint64_t, std::unique_ptr<ChargeGramDerivativeHandle>> charge_gram_derivative_registry;
using rad_hdiv::EnergyStopMaterial;
std::unordered_map<std::uint64_t, std::unique_ptr<EnergyStopMaterial>> energy_registry;
using rad_hdiv::HDivFieldEvaluator;
using rad_planar_charges::PlanarFieldEvaluator;
std::unordered_map<std::uint64_t, std::shared_ptr<HDivFieldEvaluator>> field_registry;
std::unordered_map<std::uint64_t, std::shared_ptr<PlanarFieldEvaluator>> planar_registry;
using radia::simulink::NativeStateSpaceHandle;
using radia::simulink::StateSpaceEvaluation;
std::unordered_map<std::uint64_t, std::unique_ptr<NativeStateSpaceHandle>> state_space_registry;
std::unordered_map<std::uint64_t, RadiaObjectDependency> radia_object_registry;
std::uint64_t next_handle = 1;

[[noreturn]] void BadArgument(const std::string& message) {
    throw std::invalid_argument(message);
}

void CheckArity(int nrhs, int expected_rhs, int nlhs, int expected_lhs,
                const char* usage) {
    if (nrhs != expected_rhs || nlhs != expected_lhs)
        BadArgument(std::string("usage: ") + usage);
}

std::string Text(const mxArray* value, const char* name) {
    if (!mxIsChar(value))
        BadArgument(std::string(name) + " must be a character vector");
    char* raw = mxArrayToString(value);
    if (raw == nullptr)
        throw std::runtime_error(std::string("could not decode ") + name);
    std::string result(raw);
    mxFree(raw);
    return result;
}

double Scalar(const mxArray* value, const char* name) {
    if (!mxIsDouble(value) || mxIsComplex(value) ||
        mxGetNumberOfElements(value) != 1)
        BadArgument(std::string(name) + " must be a real double scalar");
    const double result = mxGetScalar(value);
    if (!std::isfinite(result))
        BadArgument(std::string(name) + " must be finite");
    return result;
}

int PositiveInteger(const mxArray* value, const char* name) {
    const double raw = Scalar(value, name);
    if (raw < 1.0 || raw != std::floor(raw) ||
        raw > static_cast<double>(std::numeric_limits<int>::max()))
        BadArgument(std::string(name) + " must be a positive integer");
    return static_cast<int>(raw);
}

int IntegerScalar(const mxArray* value, const char* name) {
    const double raw = Scalar(value, name);
    if (raw != std::floor(raw) ||
        raw < static_cast<double>(std::numeric_limits<int>::min()) ||
        raw > static_cast<double>(std::numeric_limits<int>::max()))
        BadArgument(std::string(name) + " must be an integer scalar");
    return static_cast<int>(raw);
}

long NonnegativeLong(const mxArray* value, const char* name) {
    const double raw = Scalar(value, name);
    if (raw < 0.0 || raw != std::floor(raw) ||
        raw > static_cast<double>(std::numeric_limits<long>::max()))
        BadArgument(std::string(name) + " must be a nonnegative integer scalar");
    return static_cast<long>(raw);
}

int NonnegativeInteger(const mxArray* value, const char* name) {
    const long raw = NonnegativeLong(value, name);
    if (raw > static_cast<long>(std::numeric_limits<int>::max()))
        BadArgument(std::string(name) + " is too large for the native integer contract");
    return static_cast<int>(raw);
}

bool Boolean(const mxArray* value, const char* name) {
    if (mxIsLogicalScalar(value))
        return mxIsLogicalScalarTrue(value);
    const double raw = Scalar(value, name);
    if (raw != 0.0 && raw != 1.0)
        BadArgument(std::string(name) + " must be logical or 0/1");
    return raw != 0.0;
}

std::vector<double> RealVector(const mxArray* value, const char* name) {
    if (!mxIsDouble(value) || mxIsComplex(value) || mxIsSparse(value))
        BadArgument(std::string(name) + " must be a real double array");
    const std::size_t count = mxGetNumberOfElements(value);
    const double* data = mxGetDoubles(value);
    return std::vector<double>(data, data + count);
}

std::vector<int> IntegerVector(const mxArray* value, const char* name) {
    const std::size_t count = mxGetNumberOfElements(value);
    std::vector<int> result(count);
    if (mxIsInt32(value) && !mxIsComplex(value)) {
        const auto* data = static_cast<const std::int32_t*>(mxGetData(value));
        std::copy(data, data + count, result.begin());
        return result;
    }
    if (!mxIsDouble(value) || mxIsComplex(value) || mxIsSparse(value))
        BadArgument(std::string(name) + " must be int32 or real double");
    const double* data = mxGetDoubles(value);
    for (std::size_t i = 0; i < count; ++i) {
        if (!std::isfinite(data[i]) || data[i] != std::floor(data[i]) ||
            data[i] < static_cast<double>(std::numeric_limits<int>::min()) ||
            data[i] > static_cast<double>(std::numeric_limits<int>::max()))
            BadArgument(std::string(name) + " must contain integer values");
        result[i] = static_cast<int>(data[i]);
    }
    return result;
}

std::vector<double> FixedRealVector(const mxArray* value, std::size_t size,
                                    const char* name) {
    auto result = RealVector(value, name);
    if (result.size() != size)
        BadArgument(std::string(name) + " must have " + std::to_string(size) + " entries");
    return result;
}


Complex ComplexScalar(const mxArray* value, const char* name) {
    if (!mxIsDouble(value) || mxGetNumberOfElements(value) != 1)
        BadArgument(std::string(name) + " must be a double scalar");
    if (!mxIsComplex(value))
        return Complex(mxGetScalar(value), 0.0);
    const mxComplexDouble* data = mxGetComplexDoubles(value);
    return Complex(data[0].real, data[0].imag);
}


#include "ngsolve_matrix_layout.inc"

mxArray* RealRow(const std::vector<double>& values) {
    mxArray* result = mxCreateDoubleMatrix(1, values.size(), mxREAL);
    std::copy(values.begin(), values.end(), mxGetDoubles(result));
    return result;
}

mxArray* ComplexMatrixOutput(const std::vector<Complex>& values,
                             std::size_t rows, std::size_t cols);

mxArray* ComplexRow(const std::vector<Complex>& values) {
    return ComplexMatrixOutput(values, 1, values.size());
}

mxArray* RealColumn(const std::vector<double>& values) {
    mxArray* result = mxCreateDoubleMatrix(values.size(), 1, mxREAL);
    std::copy(values.begin(), values.end(), mxGetDoubles(result));
    return result;
}

mxArray* Int32Column(const std::vector<int>& values) {
    static_assert(sizeof(int) == sizeof(std::int32_t));
    mxArray* result = mxCreateNumericMatrix(
        values.size(), 1, mxINT32_CLASS, mxREAL);
    auto* data = static_cast<std::int32_t*>(mxGetData(result));
    std::transform(values.begin(), values.end(), data,
                   [](int value) { return static_cast<std::int32_t>(value); });
    return result;
}


mxArray* RealTensor3Output(const std::vector<double>& values,
                           std::size_t dim0, std::size_t dim1,
                           std::size_t dim2) {
    const mwSize dims[] = {static_cast<mwSize>(dim0),
                           static_cast<mwSize>(dim1),
                           static_cast<mwSize>(dim2)};
    mxArray* result = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    double* data = mxGetDoubles(result);
    for (std::size_t i = 0; i < dim0; ++i)
        for (std::size_t j = 0; j < dim1; ++j)
            for (std::size_t k = 0; k < dim2; ++k)
                data[i + dim0 * (j + dim1 * k)] =
                    values[(i * dim1 + j) * dim2 + k];
    return result;
}

mxArray* RealTensor4Output(const std::vector<double>& values,
                           std::size_t dim0, std::size_t dim1,
                           std::size_t dim2, std::size_t dim3) {
    const mwSize dims[] = {static_cast<mwSize>(dim0),
                           static_cast<mwSize>(dim1),
                           static_cast<mwSize>(dim2),
                           static_cast<mwSize>(dim3)};
    mxArray* result = mxCreateNumericArray(4, dims, mxDOUBLE_CLASS, mxREAL);
    double* data = mxGetDoubles(result);
    for (std::size_t i = 0; i < dim0; ++i)
        for (std::size_t j = 0; j < dim1; ++j)
            for (std::size_t k = 0; k < dim2; ++k)
                for (std::size_t l = 0; l < dim3; ++l)
                    data[i + dim0 * (j + dim1 * (k + dim2 * l))] =
                        values[((i * dim1 + j) * dim2 + k) * dim3 + l];
    return result;
}

mxArray* TextOutput(const char* value) {
    return mxCreateString(value ? value : "");
}
mxArray* ComplexScalarOutput(Complex value) {
    mxArray* result = mxCreateDoubleMatrix(1, 1, mxCOMPLEX);
    mxComplexDouble* data = mxGetComplexDoubles(result);
    data[0].real = value.real();
    data[0].imag = value.imag();
    return result;
}


mxArray* Uint64Output(std::uint64_t value) {
    mxArray* result = mxCreateNumericMatrix(1, 1, mxUINT64_CLASS, mxREAL);
    *static_cast<std::uint64_t*>(mxGetData(result)) = value;
    return result;
}

int MatrixDimension(std::size_t value, const char* name) {
    if (value > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument(std::string(name) + " is too large");
    return static_cast<int>(value);
}

std::uint64_t Handle(const mxArray* value) {
    if (!mxIsUint64(value) || mxIsComplex(value) || mxGetNumberOfElements(value) != 1)
        BadArgument("handle must be a uint64 scalar");
    return *static_cast<const std::uint64_t*>(mxGetData(value));
}

std::vector<std::uint64_t> HandleVector(const mxArray* value,
                                        const char* name) {
    if (!mxIsUint64(value) || mxIsComplex(value) || mxIsSparse(value))
        BadArgument(std::string(name) + " must be a uint64 array");
    const std::size_t count = mxGetNumberOfElements(value);
    if (count == 0)
        return {};
    const auto* data = static_cast<const std::uint64_t*>(mxGetData(value));
    return std::vector<std::uint64_t>(data, data + count);
}


template <class Registry>
void DestroyRegistered(Registry& registry, std::uint64_t handle,
                       const char* stale_handle_message) {
    bool erased = false;
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        erased = registry.erase(handle) != 0;
    }
    if (!erased)
        BadArgument(stale_handle_message);

    // Keep MATLAB API calls outside the registry critical section; cleanup
    // timing must not be part of this mutex's locking contract.
    mexUnlock();
}
std::uint64_t RegisterCoefficient(
    std::shared_ptr<ngfem::CoefficientFunction> coefficient,
    std::vector<RadiaObjectDependency> dependencies = {}) {
    if (!coefficient)
        BadArgument("NGSolve CoefficientFunction construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    auto holder = std::make_unique<NGSolveCoefficientHandle>();
    holder->coefficient = std::move(coefficient);
    holder->radia_dependencies = std::move(dependencies);
    coefficient_registry.emplace(handle, std::move(holder));
    mexLock();
    return handle;
}

void RequireCurrentRadiaDependencies(const std::vector<RadiaObjectDependency>& dependencies,
                                    std::uint64_t handle, const char* type) {
    if (dependencies.empty())
        return;
    const auto epoch = RadObjectRegistryEpoch();
    for (const auto& dependency : dependencies)
        if (dependency.epoch != epoch)
            BadArgument(std::string("stale ") + type + " handle " + std::to_string(handle)
                        + " for Radia object handle " + std::to_string(dependency.token));
}

const NGSolveCoefficientHandle& CheckedCoefficient(std::uint64_t handle) {
    const auto found = coefficient_registry.find(handle);
    if (found == coefficient_registry.end())
        BadArgument("invalid or stale NGSolve CoefficientFunction handle");
    RequireCurrentRadiaDependencies(found->second->radia_dependencies, handle, "NGSolve CoefficientFunction");
    return *found->second;
}

std::shared_ptr<ngfem::CoefficientFunction> Coefficient(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    return CheckedCoefficient(handle).coefficient;
}

std::vector<RadiaObjectDependency> CoefficientDependencies(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    return CheckedCoefficient(handle).radia_dependencies;
}

void DestroyCoefficient(std::uint64_t handle) {
    DestroyRegistered(coefficient_registry, handle,
                      "invalid or stale NGSolve CoefficientFunction handle");
}

std::uint64_t RegisterGridFunction(
    std::unique_ptr<NGSolveGridFunctionHandle> gridfunction) {
    if (!gridfunction || !gridfunction->gridfunction)
        BadArgument("NGSolve GridFunction construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    gridfunction_registry.emplace(handle, std::move(gridfunction));
    mexLock();
    return handle;
}

NGSolveGridFunctionHandle& GridFunction(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = gridfunction_registry.find(handle);
    if (found == gridfunction_registry.end())
        BadArgument("invalid or stale NGSolve GridFunction handle");
    return *found->second;
}

void DestroyGridFunction(std::uint64_t handle) {
    DestroyRegistered(gridfunction_registry, handle,
                      "invalid or stale NGSolve GridFunction handle");
}

std::uint64_t RegisterLinearForm(
    std::unique_ptr<NGSolveLinearFormHandle> linear_form) {
    if (!linear_form || !linear_form->form || !linear_form->vector)
        BadArgument("NGSolve LinearForm construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    linear_form_registry.emplace(handle, std::move(linear_form));
    mexLock();
    return handle;
}

NGSolveLinearFormHandle& LinearForm(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = linear_form_registry.find(handle);
    if (found == linear_form_registry.end())
        BadArgument("invalid or stale NGSolve LinearForm handle");
    RequireCurrentRadiaDependencies(found->second->radia_dependencies, handle, "NGSolve LinearForm");
    return *found->second;
}

void DestroyLinearForm(std::uint64_t handle) {
    DestroyRegistered(linear_form_registry, handle,
                      "invalid or stale NGSolve LinearForm handle");
}

std::uint64_t RegisterVector(std::unique_ptr<NGSolveVectorHandle> vector) {
    if (!vector || !vector->vector)
        BadArgument("NGSolve vector construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    vector_registry.emplace(handle, std::move(vector));
    mexLock();
    return handle;
}

NGSolveVectorHandle& Vector(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = vector_registry.find(handle);
    if (found == vector_registry.end())
        BadArgument("invalid or stale NGSolve vector handle");
    return *found->second;
}

void DestroyVector(std::uint64_t handle) {
    DestroyRegistered(vector_registry, handle,
                      "invalid or stale NGSolve vector handle");
}

std::uint64_t RegisterMesh(std::unique_ptr<NGSolveMeshHandle> mesh) {
    if (!mesh || !mesh->mesh)
        BadArgument("NGSolve MeshAccess construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    mesh_registry.emplace(handle, std::move(mesh));
    mexLock();
    return handle;
}

NGSolveMeshHandle& Mesh(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = mesh_registry.find(handle);
    if (found == mesh_registry.end())
        BadArgument("invalid or stale NGSolve MeshAccess handle");
    return *found->second;
}

void DestroyMesh(std::uint64_t handle) {
    DestroyRegistered(mesh_registry, handle,
                      "invalid or stale NGSolve MeshAccess handle");
}

std::uint64_t RegisterFESpace(std::unique_ptr<NGSolveFESpaceHandle> fespace) {
    if (!fespace || !fespace->fespace)
        BadArgument("NGSolve FESpace construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    fespace_registry.emplace(handle, std::move(fespace));
    mexLock();
    return handle;
}

NGSolveFESpaceHandle& FESpace(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = fespace_registry.find(handle);
    if (found == fespace_registry.end())
        BadArgument("invalid or stale NGSolve FESpace handle");
    return *found->second;
}

void DestroyFESpace(std::uint64_t handle) {
    DestroyRegistered(fespace_registry, handle,
                      "invalid or stale NGSolve FESpace handle");
}

std::uint64_t RegisterBilinearForm(
    std::unique_ptr<NGSolveBilinearFormHandle> form) {
    if (!form || !form->form || !form->matrix)
        BadArgument("NGSolve BilinearForm construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    bilinear_form_registry.emplace(handle, std::move(form));
    mexLock();
    return handle;
}

NGSolveBilinearFormHandle& BilinearForm(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = bilinear_form_registry.find(handle);
    if (found == bilinear_form_registry.end())
        BadArgument("invalid or stale NGSolve BilinearForm handle");
    RequireCurrentRadiaDependencies(found->second->radia_dependencies, handle, "NGSolve BilinearForm");
    return *found->second;
}

void DestroyBilinearForm(std::uint64_t handle) {
    DestroyRegistered(bilinear_form_registry, handle,
                      "invalid or stale NGSolve BilinearForm handle");
}

std::uint64_t RegisterMatrix(std::unique_ptr<NGSolveMatrixHandle> matrix) {
    if (!matrix || !matrix->matrix)
        BadArgument("NGSolve BaseMatrix construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    matrix_registry.emplace(handle, std::move(matrix));
    mexLock();
    return handle;
}

NGSolveMatrixHandle& Matrix(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = matrix_registry.find(handle);
    if (found == matrix_registry.end())
        BadArgument("invalid or stale NGSolve BaseMatrix handle");
    return *found->second;
}

void DestroyMatrix(std::uint64_t handle) {
    DestroyRegistered(matrix_registry, handle,
                      "invalid or stale NGSolve BaseMatrix handle");
}

std::uint64_t RegisterSolver(std::unique_ptr<NGSolveSolverHandle> solver) {
    if (!solver || !solver->solver || !solver->matrix)
        BadArgument("NGSolve Krylov solver construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("NGSolve handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    solver_registry.emplace(handle, std::move(solver));
    mexLock();
    return handle;
}

NGSolveSolverHandle& Solver(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = solver_registry.find(handle);
    if (found == solver_registry.end())
        BadArgument("invalid or stale NGSolve Solver handle");
    return *found->second;
}

void DestroySolver(std::uint64_t handle) {
    DestroyRegistered(solver_registry, handle,
                      "invalid or stale NGSolve Solver handle");
}


std::string VolPath(const mxArray* value)
{
    const auto path = Text(value, "vol_path");
    if (std::filesystem::path(path).extension() != ".vol") {
        BadArgument("Expected a checked .vol mesh file");
    }
    return path;
}

// Keep the family implementations in one translation unit so they share
// the existing typed registries and compile the SDK headers once.
#include "ngsolve_assembly.inc"
#include "sparsesolv_commands.inc"
#include "ngsolve_coefficients.inc"
#include "radia_object_commands.inc"
#include "ngsolve_fields.inc"
#include "hacapk_commands.inc"
#include "hdiv_evaluator_setup.inc"
#include "bem_commands.inc"
#include "hybrid_vim_commands.inc"
#include "biot_savart_commands.inc"
#include "equivalence_commands.inc"
#include "evrs_commands.inc"
#include "stream_commands.inc"
#include "energy_stop_commands.inc"
#include "beam_orbit_commands.inc"
#include "hdiv_evaluator_commands.inc"
#include "state_space_commands.inc"
#include "radia_planar_commands.inc"
#include "ngsolve_route_tables.inc"

}

mxArray* ngsolve_gateway_commands()
{
    const auto& routes = RouteLookup();
    mxArray* result = mxCreateCellMatrix(1, routes.size());
    for (std::size_t i = 0; i < routes.size(); ++i)
        mxSetCell(result, i, mxCreateString(routes[i].command));
    return result;
}

mxArray* ngsolve_gateway_info(int shared_cpu_threads)
{
    std::lock_guard<std::mutex> lock(registry_mutex);
    const char* fields[] = {"handle_count", "shared_cpu_threads"};
    mxArray* result = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(result, 0, "shared_cpu_threads", mxCreateDoubleScalar(shared_cpu_threads));
    const auto count = coefficient_registry.size() + gridfunction_registry.size()
        + linear_form_registry.size() + vector_registry.size() + mesh_registry.size()
        + fespace_registry.size() + bilinear_form_registry.size() + matrix_registry.size()
        + solver_registry.size() + charge_gram_registry.size() + hacapk_boundary_registry.size()
        + charge_gram_derivative_registry.size() + field_registry.size() + planar_registry.size() + state_space_registry.size() + energy_registry.size() + radia_object_registry.size();
    mxSetField(result, 0, "handle_count", mxCreateDoubleScalar(count));
    return result;
}

bool dispatch_ngsolve(const std::string& command, int nl, mxArray** out, int nr, const mxArray** in)
{
    const auto& routes = RouteLookup();
    const std::string_view name(command);
    const auto route = std::lower_bound(
        routes.begin(), routes.end(), name,
        [](const Route& candidate, std::string_view value) {
            return std::string_view(candidate.command) < value;
        });
    if (route == routes.end() || name != std::string_view(route->command))
        return false;

    route->entry(nl, out, nr, in);
    return true;
}
