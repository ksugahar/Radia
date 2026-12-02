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

void SpaceInfo(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument("usage: info = radia_mex('ngsolve.space_info', vol_path, order [, nograds])");
    const std::string path = VolPath(prhs[1]);
    const int order = PositiveInteger(prhs[2], "order");
    const bool nograds = nrhs == 4 ? Boolean(prhs[3], "nograds") : true;

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    ngcore::Flags hcurl_flags;
    hcurl_flags.SetFlag("order", order);
    hcurl_flags.SetFlag("nograds", nograds);
    auto hcurl = std::make_shared<ngcomp::HCurlHighOrderFESpace>(mesh, hcurl_flags);
    hcurl->Update();
    hcurl->FinalizeUpdate();
    ngcore::Flags hdiv_flags;
    hdiv_flags.SetFlag("order", order);
    auto hdiv = std::make_shared<ngcomp::HDivHighOrderFESpace>(mesh, hdiv_flags);
    hdiv->Update();
    hdiv->FinalizeUpdate();

    const char* fields[] = {"dimension", "vertices", "elements", "order",
        "hcurl_nograds", "hcurl_ndof", "hdiv_ndof", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "dimension", mxCreateDoubleScalar(mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices", mxCreateDoubleScalar(mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements", mxCreateDoubleScalar(mesh->GetNE()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(order));
    mxSetField(plhs[0], 0, "hcurl_nograds", mxCreateLogicalScalar(nograds));
    mxSetField(plhs[0], 0, "hcurl_ndof", mxCreateDoubleScalar(hcurl->GetNDof()));
    mxSetField(plhs[0], 0, "hdiv_ndof", mxCreateDoubleScalar(hdiv->GetNDof()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

std::string Lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

std::shared_ptr<ngcomp::FESpace> MakeNGSolveSpace(
    const std::shared_ptr<ngcomp::MeshAccess>& mesh,
    const std::string& space_name, int order, bool nograds,
    bool complex_space = false, const std::string& dirichlet = "") {
    ngcore::Flags flags;
    flags.SetFlag("order", order);
    if (complex_space)
        flags.SetFlag("complex", true);
    if (!dirichlet.empty())
        flags.SetFlag("dirichlet", dirichlet);
    if (space_name == "h1")
        return std::make_shared<ngcomp::H1HighOrderFESpace>(mesh, flags);
    if (space_name == "vectorh1") {
        auto scalar = std::make_shared<ngcomp::H1HighOrderFESpace>(mesh, flags);
        return std::make_shared<ngcomp::CompoundFESpaceAllSame>(
            scalar, mesh->GetDimension(), flags);
    }
    if (space_name == "hcurl") {
        flags.SetFlag("nograds", nograds);
        return std::make_shared<ngcomp::HCurlHighOrderFESpace>(mesh, flags);
    }
    if (space_name == "hdiv")
        return std::make_shared<ngcomp::HDivHighOrderFESpace>(mesh, flags);
    BadArgument("space must be 'h1', 'vectorh1', 'hcurl', or 'hdiv'");
}

std::shared_ptr<ngfem::BilinearFormIntegrator> MakeNGSolveIntegrator(
    const std::string& space_name, const std::string& form_name, int dimension,
    std::shared_ptr<ngfem::CoefficientFunction> coefficient = nullptr,
    bool allow_complex = false) {
    if (dimension != 2 && dimension != 3)
        BadArgument("ngsolve.matrix_dump supports only 2D and 3D volume meshes");

    if (!coefficient)
        coefficient = ngfem::ConstantCF(1.0);
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("real NGSolve BilinearForms do not accept a complex CoefficientFunction");
    if (coefficient->Dimension() != 1)
        BadArgument("bilinear-form coefficients must be scalar CoefficientFunctions");
    if (space_name == "h1") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness") {
            if (dimension == 2)
                return std::make_shared<ngfem::LaplaceIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::LaplaceIntegrator<3>>(coefficient);
        }
    } else if (space_name == "hcurl") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassEdgeIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassEdgeIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness" || form_name == "curlcurl") {
            if (dimension == 2)
                return std::make_shared<ngfem::CurlCurlEdgeIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::CurlCurlEdgeIntegrator<3>>(coefficient);
        }
    } else if (space_name == "hdiv") {
        if (form_name == "mass") {
            if (dimension == 2)
                return std::make_shared<ngfem::MassHDivIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::MassHDivIntegrator<3>>(coefficient);
        }
        if (form_name == "stiffness" || form_name == "divdiv") {
            if (dimension == 2)
                return std::make_shared<ngfem::DivDivHDivIntegrator<2>>(coefficient);
            return std::make_shared<ngfem::DivDivHDivIntegrator<3>>(coefficient);
        }
    }
    BadArgument("form is incompatible with the selected NGSolve space");
}

std::shared_ptr<ngfem::LinearFormIntegrator> MakeNGSolveLinearIntegrator(
    const std::string& space_name, const std::string& source_name,
    int dimension, Complex source_value, bool allow_complex = false) {
    if (space_name != "h1")
        BadArgument("native persistent LinearForm currently supports the h1 space only");
    if (source_name != "constant")
        BadArgument("source must be 'constant' for the native persistent LinearForm");
    if (source_value.imag() != 0.0 && !allow_complex)
        BadArgument("real NGSolve LinearForms do not accept a complex source value");
    const auto coefficient = allow_complex
        ? ngfem::MakeConstantCoefficientFunction(source_value)
        : ngfem::ConstantCF(source_value.real());
    if (dimension == 2)
        return std::make_shared<ngfem::SourceIntegrator<2>>(
            coefficient);
    if (dimension == 3)
        return std::make_shared<ngfem::SourceIntegrator<3>>(
            coefficient);
    BadArgument("native persistent LinearForm supports only 2D and 3D meshes");
}

std::shared_ptr<ngfem::LinearFormIntegrator>
MakeNGSolveCoefficientLinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    int dimension, bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve coefficient LinearForm requires a valid space and coefficient");
    if (dimension != 2 && dimension != 3)
        BadArgument("native persistent LinearForm supports only 2D and 3D meshes");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("native persistent real LinearForm does not accept a complex CoefficientFunction");

    // Keep the test-function expression inside NGSolve.  This preserves the
    // element-specific Piola maps and local orientation transforms for HCurl
    // and HDiv spaces instead of reconstructing them at the MATLAB boundary.
    const auto test_function = fespace->GetTestFunction();
    const auto integrand = ngfem::InnerProduct(coefficient, *test_function);
    return std::make_shared<ngfem::SymbolicLinearFormIntegrator>(
        integrand, ngfem::VOL, ngfem::VOL);
}

std::shared_ptr<ngfem::LinearFormIntegrator>
MakeNGSolveBoundaryCoefficientLinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve boundary LinearForm requires a valid space and coefficient");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("native persistent real boundary LinearForm does not accept a complex CoefficientFunction");

    // Trace() is deliberately evaluated by NGSolve.  Its meaning is
    // element-family specific (scalar, tangential, or normal trace), so the
    // MEX boundary must not manufacture a surface basis in MATLAB.
    const auto test_function = fespace->GetTestFunction();
    const auto test_trace = (*test_function)->Trace();
    const auto integrand = ngfem::InnerProduct(coefficient, test_trace);
    return std::make_shared<ngfem::SymbolicFacetLinearFormIntegrator>(
        integrand, ngfem::BND);
}

std::shared_ptr<ngfem::BilinearFormIntegrator>
MakeNGSolveBoundaryCoefficientBilinearIntegrator(
    const std::shared_ptr<ngcomp::FESpace>& fespace,
    const std::shared_ptr<ngfem::CoefficientFunction>& coefficient,
    bool allow_complex = false) {
    if (!fespace || !coefficient)
        BadArgument("NGSolve boundary BilinearForm requires a valid space and coefficient");
    if (coefficient->IsComplex() && !allow_complex)
        BadArgument("real NGSolve boundary BilinearForms do not accept a complex CoefficientFunction");
    if (coefficient->Dimension() != 1)
        BadArgument("boundary bilinear-form coefficients must be scalar CoefficientFunctions");

    const auto trial_function = fespace->GetTrialFunction();
    const auto test_function = fespace->GetTestFunction();
    const auto trial_trace = (*trial_function)->Trace();
    const auto test_trace = (*test_function)->Trace();
    const auto integrand = ngfem::InnerProduct(
        ngfem::operator*(coefficient, trial_trace), test_trace);
    return std::make_shared<ngfem::SymbolicFacetBilinearFormIntegrator>(
        integrand, ngfem::BND, false);
}

std::size_t NGSolveAssemblyHeapBytes(std::size_t minimum_total_bytes) {
    // Assemble partitions the outer LocalHeap across TaskManager workers.
    // High-order HEX coefficient forms need substantially more than the old
    // 4 MiB worker slice even when the requested total is already 64 MiB.
    constexpr std::size_t per_thread_bytes = 1u << 24;
    const auto thread_count = static_cast<std::size_t>(
        std::max(1, ngcore::TaskManager::GetNumThreads()));
    if (thread_count >
        std::numeric_limits<std::size_t>::max() / per_thread_bytes)
        BadArgument("NGSolve assembly thread count is too large");
    return std::max(minimum_total_bytes, thread_count * per_thread_bytes);
}

void NGSolveMatrixDump(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 1)
        BadArgument("usage: out = radia_mex('ngsolve.matrix_dump', "
                    "vol_path, space, order, form [, nograds])");

    const std::string path = VolPath(prhs[1]);
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const std::string requested_form = Lowercase(Text(prhs[4], "form"));
    const bool nograds = nrhs == 6 ? Boolean(prhs[5], "nograds") : true;
    if (space_name != "h1" && space_name != "hcurl" && space_name != "hdiv")
        BadArgument("space must be 'h1', 'hcurl', or 'hdiv'");

    std::string form_name = requested_form;
    if (space_name == "hcurl" && form_name == "curl_curl")
        form_name = "curlcurl";
    if (space_name == "hdiv" && form_name == "div_div")
        form_name = "divdiv";

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    auto fespace = MakeNGSolveSpace(mesh, space_name, order, nograds);
    fespace->Update();
    fespace->FinalizeUpdate();

    ngcore::Flags biform_flags;
    auto biform = std::make_shared<ngcomp::T_BilinearForm<double>>(
        fespace, "radia_matlab_dump", biform_flags);
    biform->AddIntegrator(
        MakeNGSolveIntegrator(space_name, form_name, mesh->GetDimension()));
    // High-order HCurl/HDiv spaces (for example p=6 on a tetrahedron) need
    // more local scratch space during mapped element integration than the
    // old p<=2 default.  Keep this aligned with the native HCurl reduction
    // path so matrix_dump remains a valid independent verification route.
    ngstd::LocalHeap local_heap(
        NGSolveAssemblyHeapBytes(1 << 26), "radia_matlab_matrix_dump");
    biform->Assemble(local_heap);

    auto matrix = biform->GetMatrixPtr();
    auto sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(matrix);
    if (!sparse)
        BadArgument("NGSolve returned a non-real sparse matrix");

    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<double> values;
    rows.reserve(sparse->NZE());
    cols.reserve(sparse->NZE());
    values.reserve(sparse->NZE());
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const double value = row_values[entry];
            if (value == 0.0)
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }

    const char* fields[] = {
        "row", "col", "values", "shape", "space", "form", "dimension",
        "order", "dof_count", "structural_nze", "nonzero_nze", "nograds",
        "symmetric", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 14, fields);
    mxArray* row_array = mxCreateDoubleMatrix(1, rows.size(), mxREAL);
    mxArray* col_array = mxCreateDoubleMatrix(1, cols.size(), mxREAL);
    mxArray* value_array = mxCreateDoubleMatrix(1, values.size(), mxREAL);
    std::copy(rows.begin(), rows.end(), mxGetDoubles(row_array));
    std::copy(cols.begin(), cols.end(), mxGetDoubles(col_array));
    std::copy(values.begin(), values.end(), mxGetDoubles(value_array));
    mxSetField(plhs[0], 0, "row", row_array);
    mxSetField(plhs[0], 0, "col", col_array);
    mxSetField(plhs[0], 0, "values", value_array);
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(plhs[0], 0, "shape", shape);
    mxSetField(plhs[0], 0, "space", mxCreateString(space_name.c_str()));
    mxSetField(plhs[0], 0, "form", mxCreateString(form_name.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(mesh->GetDimension()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(order));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(fespace->GetNDof()));
    mxSetField(plhs[0], 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(plhs[0], 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(nograds));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}
void NGSolveMeshCreate(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.mesh.create', vol_path)");
    auto holder = std::make_unique<NGSolveMeshHandle>();
    holder->path = VolPath(prhs[1]);
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        holder->mesh = std::make_shared<ngcomp::MeshAccess>(holder->path);
    }
    plhs[0] = Uint64Output(RegisterMesh(std::move(holder)));
}

void NGSolveMeshInfo(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.mesh.info', handle)");
    const auto& holder = Mesh(Handle(prhs[1]));
    const char* fields[] = {"path", "dimension", "vertices", "elements",
                            "has_deformation", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "path", TextOutput(holder.path.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "has_deformation",
               mxCreateLogicalScalar(holder.mesh->GetDeformation() != nullptr));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

template <int D>
double JacobianCondition2(const ngbla::Mat<D, D>& jacobian) {
    double gram[D][D]{};
    for (int row = 0; row < D; ++row)
        for (int col = 0; col < D; ++col)
            for (int component = 0; component < D; ++component)
                gram[row][col] += jacobian(component, row) *
                                  jacobian(component, col);

    // Symmetric Jacobi rotations give the singular-value extrema without
    // introducing a second dense-linear-algebra dependency into the gateway.
    for (int sweep = 0; sweep < 16; ++sweep) {
        int p = 0;
        int q = 1;
        double maximum = std::abs(gram[p][q]);
        for (int row = 0; row < D; ++row)
            for (int col = row + 1; col < D; ++col)
                if (std::abs(gram[row][col]) > maximum) {
                    p = row;
                    q = col;
                    maximum = std::abs(gram[row][col]);
                }
        if (maximum <= 1e-15)
            break;
        const double tau = (gram[q][q] - gram[p][p]) /
                           (2.0 * gram[p][q]);
        const double tangent = (tau >= 0.0 ? 1.0 : -1.0) /
            (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double cosine = 1.0 / std::sqrt(1.0 + tangent * tangent);
        const double sine = tangent * cosine;
        const double app = gram[p][p];
        const double aqq = gram[q][q];
        const double apq = gram[p][q];
        gram[p][p] = app - tangent * apq;
        gram[q][q] = aqq + tangent * apq;
        gram[p][q] = 0.0;
        gram[q][p] = 0.0;
        for (int index = 0; index < D; ++index) {
            if (index == p || index == q)
                continue;
            const double aip = gram[index][p];
            const double aiq = gram[index][q];
            gram[index][p] = cosine * aip - sine * aiq;
            gram[p][index] = gram[index][p];
            gram[index][q] = sine * aip + cosine * aiq;
            gram[q][index] = gram[index][q];
        }
    }
    double minimum = gram[0][0];
    double maximum = gram[0][0];
    for (int index = 1; index < D; ++index) {
        minimum = std::min(minimum, gram[index][index]);
        maximum = std::max(maximum, gram[index][index]);
    }
    if (!(minimum > std::numeric_limits<double>::epsilon()) || maximum < 0.0)
        return std::numeric_limits<double>::infinity();
    return std::sqrt(maximum / minimum);
}

template <int D>
void SampleElementTrafoQuality(ngfem::ElementTransformation& transformation,
                               ngfem::ELEMENT_TYPE element_type,
                               int integration_order, double& minimum_determinant,
                               double& maximum_condition) {
    const auto& rule = ngfem::SelectIntegrationRule(element_type, integration_order);
    minimum_determinant = std::numeric_limits<double>::infinity();
    maximum_condition = 0.0;
    for (int index = 0; index < rule.Size(); ++index) {
        ngfem::MappedIntegrationPoint<D, D> mapped(rule[index], transformation);
        const auto& jacobian = mapped.GetJacobian();
        minimum_determinant = std::min(
            minimum_determinant, static_cast<double>(ngbla::Det(jacobian)));
        maximum_condition = std::max(
            maximum_condition, JacobianCondition2<D>(jacobian));
    }
}

void NGSolveMeshSetDeformation(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.mesh.set_deformation', mesh, gridfunction)");
    auto& mesh = Mesh(Handle(prhs[1]));
    const auto& deformation = GridFunction(Handle(prhs[2]));
    if (mesh.mesh != deformation.mesh)
        BadArgument("deformation GridFunction must share the target Mesh handle");
    if (deformation.space != "vectorh1")
        BadArgument("mesh deformation requires a real VectorH1 GridFunction");
    if (deformation.gridfunction->GetVectorPtr(0)->IsComplex())
        BadArgument("mesh deformation requires a real VectorH1 GridFunction");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    mesh.mesh->SetDeformation(deformation.gridfunction);
}

void NGSolveMeshUnsetDeformation(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('ngsolve.mesh.unset_deformation', mesh)");
    auto& mesh = Mesh(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    mesh.mesh->SetDeformation(nullptr);
}

void NGSolveMeshTrafoQuality(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument(
            "usage: q = radia_mex('ngsolve.mesh.trafo_quality', mesh, order "
            "[, reference_determinants])");
    const auto& holder = Mesh(Handle(prhs[1]));
    const int integration_order = PositiveInteger(prhs[2], "integration_order");
    const int element_count = holder.mesh->GetNE();
    if (element_count <= 0)
        BadArgument("Trafo quality requires at least one volume element");
    std::vector<double> reference;
    if (nrhs == 4) {
        reference = RealVector(prhs[3], "reference_determinants");
        if (reference.size() != static_cast<std::size_t>(element_count))
            BadArgument("reference_determinants must match the volume element count");
        for (double value : reference)
            if (value == 0.0 || !std::isfinite(value))
                BadArgument("reference_determinants must be finite and nonzero");
    }

    std::vector<double> raw(static_cast<std::size_t>(element_count));
    std::vector<double> determinants(static_cast<std::size_t>(element_count));
    std::vector<double> conditions(static_cast<std::size_t>(element_count));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_mesh_trafo_quality");
    const int dimension = holder.mesh->GetDimension();
    for (int element = 0; element < element_count; ++element) {
        local_heap.CleanUp();
        const ngfem::ElementId element_id(ngfem::VOL, element);
        const auto element_type = holder.mesh->GetElement(element_id).GetType();
        auto& transformation = holder.mesh->GetTrafo(element_id, local_heap);
        if (dimension == 2)
            SampleElementTrafoQuality<2>(transformation, element_type,
                                         integration_order, raw[element],
                                         conditions[element]);
        else if (dimension == 3)
            SampleElementTrafoQuality<3>(transformation, element_type,
                                         integration_order, raw[element],
                                         conditions[element]);
        else
            BadArgument("Trafo quality supports only 2D and 3D volume meshes");
        determinants[element] = reference.empty()
            ? raw[element]
            : raw[element] / reference[static_cast<std::size_t>(element)];
    }
    const double minimum = *std::min_element(determinants.begin(), determinants.end());
    const double maximum = *std::max_element(conditions.begin(), conditions.end());
    const char* fields[] = {"schema", "jacobian_determinants",
                            "raw_jacobian_determinants", "jacobian_conditions",
                            "minimum_jacobian", "maximum_condition",
                            "integration_order", "element_count",
                            "reference_applied", "has_deformation"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "schema",
               TextOutput("radia.ngsolve.trafo-quality/v1"));
    mxSetField(plhs[0], 0, "jacobian_determinants", RealColumn(determinants));
    mxSetField(plhs[0], 0, "raw_jacobian_determinants", RealColumn(raw));
    mxSetField(plhs[0], 0, "jacobian_conditions", RealColumn(conditions));
    mxSetField(plhs[0], 0, "minimum_jacobian", mxCreateDoubleScalar(minimum));
    mxSetField(plhs[0], 0, "maximum_condition", mxCreateDoubleScalar(maximum));
    mxSetField(plhs[0], 0, "integration_order",
               mxCreateDoubleScalar(integration_order));
    mxSetField(plhs[0], 0, "element_count", mxCreateDoubleScalar(element_count));
    mxSetField(plhs[0], 0, "reference_applied",
               mxCreateLogicalScalar(!reference.empty()));
    mxSetField(plhs[0], 0, "has_deformation",
               mxCreateLogicalScalar(holder.mesh->GetDeformation() != nullptr));
}

void NGSolveFESpaceCreate(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    if ((nrhs < 5 || nrhs > 7) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.fespace.create', "
            "mesh_handle, space, order [, nograds [, complex [, dirichlet]]])");
    const auto& mesh_holder = Mesh(Handle(prhs[1]));
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const bool nograds = nrhs >= 5 ? Boolean(prhs[4], "nograds") : true;
    const bool complex_space = nrhs >= 6 ? Boolean(prhs[5], "complex") : false;
    const std::string dirichlet =
        nrhs >= 7 ? Text(prhs[6], "dirichlet") : "";
    auto holder = std::make_unique<NGSolveFESpaceHandle>();
    holder->mesh = mesh_holder.mesh;
    holder->space = space_name;
    holder->order = order;
    holder->nograds = nograds;
    holder->is_complex = complex_space;
    holder->dirichlet = dirichlet;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        holder->fespace = MakeNGSolveSpace(
            holder->mesh, space_name, order, nograds, complex_space,
            dirichlet);
        holder->fespace->Update();
        holder->fespace->FinalizeUpdate();
    }
    plhs[0] = Uint64Output(RegisterFESpace(std::move(holder)));
}

void NGSolveFESpaceInfo(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.fespace.info', handle)");
    const auto& holder = FESpace(Handle(prhs[1]));
    auto free_dofs = holder.fespace->GetFreeDofs(false);
    std::size_t free_count = 0;
    for (int i = 0; i < holder.fespace->GetNDof(); ++i)
        if (free_dofs->Test(i))
            ++free_count;
    const char* fields[] = {"space", "order", "nograds", "is_complex",
                            "dirichlet", "dimension", "vertices", "elements", "dof_count",
                            "free_dof_count", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 11, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(holder.order));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(holder.nograds));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.is_complex));
    mxSetField(plhs[0], 0, "dirichlet",
               TextOutput(holder.dirichlet.c_str()));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(holder.fespace->GetNDof()));
    mxSetField(plhs[0], 0, "free_dof_count",
               mxCreateDoubleScalar(free_count));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveFESpaceFreeDofs(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "free = radia_mex('ngsolve.fespace.free_dofs', handle)");
    const auto& holder = FESpace(Handle(prhs[1]));
    const int ndof = holder.fespace->GetNDof();
    auto free_dofs = holder.fespace->GetFreeDofs(false);
    mxArray* result = mxCreateLogicalMatrix(static_cast<std::size_t>(ndof), 1);
    auto* values = mxGetLogicals(result);
    for (int dof = 0; dof < ndof; ++dof)
        values[dof] = free_dofs->Test(dof);
    plhs[0] = result;
}

void NGSolveBilinearFormCreate(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create', "
            "fespace_handle, form [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string form_name = Lowercase(Text(prhs[2], "form"));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = form_name;
    holder->label = label;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), nullptr, true));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_complex_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension()));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormCreateFromCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                              const mxArray* prhs[]) {
    if ((nrhs < 4 || nrhs > 5) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create_from_coefficient', "
            "fespace_handle, form, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string form_name = Lowercase(Text(prhs[2], "form"));
    const auto coefficient = Coefficient(Handle(prhs[3]));
    const std::string label = nrhs == 5
        ? Text(prhs[4], "label")
        : "radia_matlab_coefficient_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = form_name;
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[3]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (!space_holder.is_complex && coefficient->IsComplex())
            BadArgument("real NGSolve BilinearForms do not accept a complex CoefficientFunction");
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_complex_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveIntegrator(
                holder->space, form_name, holder->mesh->GetDimension(), coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormCreateBoundaryFromCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.bilinear_form.create_boundary_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_boundary_coefficient_bilinear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveBilinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->form_name = "boundary_coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (!space_holder.is_complex && coefficient->IsComplex())
            BadArgument("real NGSolve boundary BilinearForms do not accept a complex CoefficientFunction");
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_BilinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientBilinearIntegrator(
                holder->fespace, coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_complex_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_BilinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientBilinearIntegrator(
                holder->fespace, coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_bilinear_form");
            form->Assemble(local_heap);
            holder->matrix = form->GetMatrixPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->matrix)
        BadArgument("NGSolve boundary BilinearForm did not produce a matrix");
    plhs[0] = Uint64Output(RegisterBilinearForm(std::move(holder)));
}

void NGSolveBilinearFormInfo(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.bilinear_form.info', handle)");
    const auto& holder = BilinearForm(Handle(prhs[1]));
    const char* fields[] = {"space", "form", "label", "rows", "cols",
                            "is_complex", "symmetric", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "form", TextOutput(holder.form_name.c_str()));
    mxSetField(plhs[0], 0, "label", TextOutput(holder.label.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(holder.matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

std::unique_ptr<NGSolveMatrixHandle> MakeNGSolveMatrixHandle(
    std::shared_ptr<ngla::BaseMatrix> matrix,
    std::shared_ptr<ngcomp::FESpace> fespace,
    const std::string& kind) {
    auto holder = std::make_unique<NGSolveMatrixHandle>();
    holder->matrix = std::move(matrix);
    holder->fespace = std::move(fespace);
    holder->kind = kind;
    return holder;
}

void NGSolveBilinearFormMatrix(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.bilinear_form.matrix', handle)");
    const auto& form = BilinearForm(Handle(prhs[1]));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        form.matrix, form.fespace, "bilinear_form:" + form.form_name)));
}

void NGSolveMatrixInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.matrix.info', handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const char* fields[] = {"kind", "rows", "cols", "is_complex",
                            "symmetric", "is_sparse", "nonzero_count",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    const auto real_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
        holder.matrix);
    const auto complex_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
        holder.matrix);
    mxSetField(plhs[0], 0, "kind", TextOutput(holder.kind.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "symmetric",
               mxCreateLogicalScalar(holder.matrix->IsSymmetric().IsTrue()));
    mxSetField(plhs[0], 0, "is_sparse",
               mxCreateLogicalScalar(real_sparse != nullptr || complex_sparse != nullptr));
    mxSetField(plhs[0], 0, "nonzero_count", mxCreateDoubleScalar(
        real_sparse ? real_sparse->NZE() :
        (complex_sparse ? complex_sparse->NZE() : 0)));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveProjectedMatrixCreate(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "handle = radia_mex('ngsolve.matrix.projected_create', "
        "parent_handle, projection)");
    const auto& parent = Matrix(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto projection = ComplexMatrix(prhs[2], rows, cols, "projection");
    if (rows != static_cast<std::size_t>(parent.matrix->VHeight()) ||
        parent.matrix->VHeight() != parent.matrix->VWidth() || cols == 0)
        BadArgument(
            "projection must have one row per square parent-matrix row");
    auto matrix = std::make_shared<radia::ngsolve_bridge::ProjectedBaseMatrix>(
        parent.matrix, std::move(projection), MatrixDimension(rows, "parent rows"),
        MatrixDimension(cols, "reduced columns"));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "projected_base_matrix")));
}

void NGSolveReducedBlockMatrixCreate(int nlhs, mxArray* plhs[], int nrhs,
                                     const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "handle = radia_mex('ngsolve.matrix.reduced_block_create', "
        "dense, matrix_handles, starts, stops, scales)");
    std::size_t dense_rows = 0, dense_cols = 0;
    auto dense = ComplexMatrix(prhs[1], dense_rows, dense_cols, "dense");
    if (dense_rows == 0 || dense_rows != dense_cols)
        BadArgument("dense must be a nonempty square matrix");
    const auto handles = HandleVector(prhs[2], "matrix_handles");
    const auto starts = IntegerVector(prhs[3], "starts");
    const auto stops = IntegerVector(prhs[4], "stops");
    std::size_t scale_rows = 0, scale_cols = 0;
    const auto scales = ComplexMatrix(
        prhs[5], scale_rows, scale_cols, "scales");
    if (handles.size() != starts.size() || starts.size() != stops.size() ||
        stops.size() != scales.size())
        BadArgument(
            "matrix_handles, starts, stops, and scales must have equal lengths");
    std::vector<radia::ngsolve_bridge::ReducedBlockMatrix::Term> terms;
    terms.reserve(handles.size());
    for (std::size_t i = 0; i < handles.size(); ++i) {
        const auto& matrix = Matrix(handles[i]);
        terms.push_back({matrix.matrix, starts[i], stops[i], scales[i]});
    }
    auto matrix = std::make_shared<radia::ngsolve_bridge::ReducedBlockMatrix>(
        std::move(dense), MatrixDimension(dense_rows, "dense rows"),
        std::move(terms));
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "reduced_block_matrix")));
}

void NGSolveMatrixDiagonalPreconditioner(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument(
            "handle = radia_mex('ngsolve.matrix.diagonal_preconditioner', "
            "matrix_handle [, relative_floor])");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto reduced = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::ReducedBlockMatrix>(holder.matrix);
    if (!reduced)
        BadArgument(
            "diagonal_preconditioner requires a reduced block matrix");
    const double relative_floor =
        nrhs == 3 ? Scalar(prhs[2], "relative_floor") : 1.0e-14;
    auto matrix = reduced->DiagonalPreconditioner(relative_floor);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "complex_diagonal_inverse")));
}

void NGSolveMatrixTermCount(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "count = radia_mex('ngsolve.matrix.term_count', matrix_handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto reduced = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::ReducedBlockMatrix>(holder.matrix);
    if (!reduced)
        BadArgument("term_count requires a reduced block matrix");
    plhs[0] = mxCreateDoubleScalar(reduced->TermCount());
}

mxArray* NGSolveSparseOutput(
    const std::shared_ptr<ngla::SparseMatrix<double>>& sparse) {
    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<double> values;
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const double value = row_values[entry];
            if (value == 0.0)
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }
    const char* fields[] = {"row", "col", "values", "shape",
                            "structural_nze", "nonzero_nze", "symmetric"};
    mxArray* result = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(result, 0, "row", RealRow(rows));
    mxSetField(result, 0, "col", RealRow(cols));
    mxSetField(result, 0, "values", RealRow(values));
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(result, 0, "shape", shape);
    mxSetField(result, 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(result, 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(result, 0, "symmetric",
               mxCreateLogicalScalar(sparse->IsSymmetric().IsTrue()));
    return result;
}

struct ScalarSparseCOO {
    std::vector<int> rows;
    std::vector<int> cols;
    std::vector<double> values;
    int size = 0;
};

ScalarSparseCOO ExtractNGSolveScalarSparse(
    const std::shared_ptr<ngla::BaseMatrix>& matrix, const char* caller) {
    if (!matrix)
        BadArgument(std::string(caller) + ": null NGSolve matrix");
    if (matrix->VHeight() != matrix->VWidth())
        BadArgument(std::string(caller) + ": matrix must be square");
    const auto sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(matrix);
    if (!sparse)
        BadArgument(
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
            BadArgument(std::string(caller) + ": inconsistent sparse row");
        for (int local = 0; local < indices.Size(); ++local) {
            result.rows.push_back(row);
            result.cols.push_back(indices[local]);
            result.values.push_back(values[local]);
        }
    }
    return result;
}

mxArray* NGSolveSparseOutput(
    const std::shared_ptr<ngla::SparseMatrix<Complex>>& sparse) {
    std::vector<double> rows;
    std::vector<double> cols;
    std::vector<Complex> values;
    std::size_t structural_nze = 0;
    for (int row = 0; row < sparse->VHeight(); ++row) {
        auto column_indices = sparse->GetRowIndices(row);
        auto row_values = sparse->GetRowValues(row);
        structural_nze += static_cast<std::size_t>(column_indices.Size());
        for (int entry = 0; entry < column_indices.Size(); ++entry) {
            const Complex value = row_values[entry];
            if (value == Complex(0.0, 0.0))
                continue;
            rows.push_back(static_cast<double>(row + 1));
            cols.push_back(static_cast<double>(column_indices[entry] + 1));
            values.push_back(value);
        }
    }
    const char* fields[] = {"row", "col", "values", "shape",
                            "structural_nze", "nonzero_nze", "symmetric"};
    mxArray* result = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(result, 0, "row", RealRow(rows));
    mxSetField(result, 0, "col", RealRow(cols));
    mxSetField(result, 0, "values", ComplexRow(values));
    mxArray* shape = mxCreateDoubleMatrix(1, 2, mxREAL);
    mxGetDoubles(shape)[0] = static_cast<double>(sparse->VHeight());
    mxGetDoubles(shape)[1] = static_cast<double>(sparse->VWidth());
    mxSetField(result, 0, "shape", shape);
    mxSetField(result, 0, "structural_nze",
               mxCreateDoubleScalar(structural_nze));
    mxSetField(result, 0, "nonzero_nze",
               mxCreateDoubleScalar(values.size()));
    mxSetField(result, 0, "symmetric",
               mxCreateLogicalScalar(sparse->IsSymmetric().IsTrue()));
    return result;
}

void NGSolveMatrixValues(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "out = radia_mex('ngsolve.matrix.values', handle)");
    const auto& holder = Matrix(Handle(prhs[1]));
    const auto real_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
        holder.matrix);
    if (real_sparse) {
        plhs[0] = NGSolveSparseOutput(real_sparse);
        return;
    }
    const auto complex_sparse = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
        holder.matrix);
    if (complex_sparse) {
        plhs[0] = NGSolveSparseOutput(complex_sparse);
        return;
    }
    BadArgument("ngsolve.matrix.values requires an assembled sparse matrix");
}

void NGSolveMatrixVector(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.matrix.vector', handle)");
    const auto& matrix = Matrix(Handle(prhs[1]));
    if (matrix.matrix->VHeight() != matrix.matrix->VWidth())
        BadArgument("ngsolve.matrix.vector currently requires a square matrix");
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = matrix.matrix->CreateColVector();
    holder->parent_matrix = matrix.matrix;
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveMatrixMatVec(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument(
            "out = radia_mex('ngsolve.matrix.matvec', matrix, vector "
            "[, transpose])");
    const auto& matrix = Matrix(Handle(prhs[1]));
    const auto& input = Vector(Handle(prhs[2]));
    const bool transpose = nrhs == 4 ? Boolean(prhs[3], "transpose") : false;
    const int expected = transpose ? matrix.matrix->VHeight()
                                   : matrix.matrix->VWidth();
    if (input.vector->Size() != expected)
        BadArgument("vector size does not match the NGSolve matrix dimension");
    if (input.vector->IsComplex() != matrix.matrix->IsComplex())
        BadArgument("NGSolve matrix and vector scalar types must match for matvec");
    auto output = transpose ? matrix.matrix->CreateRowVector()
                            : matrix.matrix->CreateColVector();
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (transpose)
        matrix.matrix->MultTrans(*input.vector, *output);
    else
        matrix.matrix->Mult(*input.vector, *output);
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = std::move(output);
    holder->parent_matrix = matrix.matrix;
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveMatrixMatVecInto(int nlhs, mxArray*[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs != 4 && nrhs != 5) || nlhs != 0)
        BadArgument(
            "radia_mex('ngsolve.matrix.matvec_into', matrix, input, output "
            "[, transpose])");
    const auto& matrix = Matrix(Handle(prhs[1]));
    const auto& input = Vector(Handle(prhs[2]));
    auto& output = Vector(Handle(prhs[3]));
    const bool transpose = nrhs == 5 ? Boolean(prhs[4], "transpose") : false;
    const int input_size = transpose ? matrix.matrix->VHeight()
                                     : matrix.matrix->VWidth();
    const int output_size = transpose ? matrix.matrix->VWidth()
                                      : matrix.matrix->VHeight();
    if (input.vector->Size() != input_size ||
        output.vector->Size() != output_size)
        BadArgument("input or output vector size does not match the NGSolve matrix");
    if (input.vector->IsComplex() != matrix.matrix->IsComplex() ||
        output.vector->IsComplex() != matrix.matrix->IsComplex())
        BadArgument("NGSolve matrix and vector scalar types must match for matvec_into");
    if (input.vector.get() == output.vector.get())
        BadArgument("matvec_into requires distinct input and output vectors");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (transpose)
        matrix.matrix->MultTrans(*input.vector, *output.vector);
    else
        matrix.matrix->Mult(*input.vector, *output.vector);
}

std::shared_ptr<ngla::KrylovSpaceSolver> MakeNGSolveSolver(
    const std::string& method,
    const std::shared_ptr<ngla::BaseMatrix>& matrix,
    const std::shared_ptr<ngla::BaseMatrix>& preconditioner) {
    if (matrix->IsComplex()) {
        if (method != "gmres")
            BadArgument("complex native NGSolve Solver currently supports 'gmres'");
        if (preconditioner)
            return std::make_shared<ngla::GMRESSolver<ngla::ComplexConjugate>>(
                matrix, preconditioner);
        return std::make_shared<ngla::GMRESSolver<ngla::ComplexConjugate>>(matrix);
    }
    if (method == "cg") {
        if (preconditioner)
            return std::make_shared<ngla::CGSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::CGSolver<double>>(matrix);
    }
    if (method == "gmres") {
        if (preconditioner)
            return std::make_shared<ngla::GMRESSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::GMRESSolver<double>>(matrix);
    }
    if (method == "bicgstab") {
        if (preconditioner)
            return std::make_shared<ngla::BiCGStabSolver<double>>(
                matrix, preconditioner);
        return std::make_shared<ngla::BiCGStabSolver<double>>(matrix);
    }
    BadArgument("method must be 'cg', 'gmres', or 'bicgstab'");
}

void NGSolveSolverCreate(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    if ((nrhs < 5 || nrhs > 6) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.solver.create', matrix_handle, "
            "method, tolerance, max_steps [, preconditioner_handle])");
    const auto& matrix_holder = Matrix(Handle(prhs[1]));
    const std::string method = Lowercase(Text(prhs[2], "method"));
    const double tolerance = Scalar(prhs[3], "tolerance");
    const int max_steps = PositiveInteger(prhs[4], "max_steps");
    if (!(tolerance > 0.0) || !std::isfinite(tolerance))
        BadArgument("tolerance must be finite and positive");
    if (matrix_holder.matrix->VHeight() != matrix_holder.matrix->VWidth())
        BadArgument("ngsolve.solver.create requires a square matrix");

    std::shared_ptr<ngla::BaseMatrix> preconditioner;
    if (nrhs == 6) {
        const auto& preconditioner_holder = Matrix(Handle(prhs[5]));
        if (preconditioner_holder.matrix->VHeight() != matrix_holder.matrix->VHeight() ||
            preconditioner_holder.matrix->VWidth() != matrix_holder.matrix->VWidth())
            BadArgument("preconditioner dimensions must match the solver matrix");
        if (preconditioner_holder.matrix->IsComplex() != matrix_holder.matrix->IsComplex())
            BadArgument("preconditioner scalar type must match the solver matrix");
        preconditioner = preconditioner_holder.matrix;
    }

    auto holder = std::make_unique<NGSolveSolverHandle>();
    holder->matrix = matrix_holder.matrix;
    holder->preconditioner = preconditioner;
    holder->method = method;
    holder->tolerance = tolerance;
    holder->max_steps = max_steps;
    holder->solver = MakeNGSolveSolver(method, holder->matrix, preconditioner);
    holder->solver->SetPrecision(tolerance);
    holder->solver->SetMaxSteps(max_steps);
    plhs[0] = Uint64Output(RegisterSolver(std::move(holder)));
}

void NGSolveSolverInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.solver.info', handle)");
    const auto& holder = Solver(Handle(prhs[1]));
    const char* fields[] = {"method", "rows", "cols", "is_complex",
                            "tolerance", "max_steps", "steps",
                            "has_preconditioner", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "method", TextOutput(holder.method.c_str()));
    mxSetField(plhs[0], 0, "rows",
               mxCreateDoubleScalar(holder.matrix->VHeight()));
    mxSetField(plhs[0], 0, "cols",
               mxCreateDoubleScalar(holder.matrix->VWidth()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.matrix->IsComplex()));
    mxSetField(plhs[0], 0, "tolerance",
               mxCreateDoubleScalar(holder.tolerance));
    mxSetField(plhs[0], 0, "max_steps",
               mxCreateDoubleScalar(holder.max_steps));
    mxSetField(plhs[0], 0, "steps",
               mxCreateDoubleScalar(holder.solver->GetSteps()));
    mxSetField(plhs[0], 0, "has_preconditioner",
               mxCreateLogicalScalar(holder.preconditioner != nullptr));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveSolverSolve(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "x = radia_mex('ngsolve.solver.solve', solver_handle, rhs_handle)");
    const auto& holder = Solver(Handle(prhs[1]));
    const auto& rhs = Vector(Handle(prhs[2]));
    if (rhs.vector->Size() != holder.matrix->VHeight())
        BadArgument("right-hand-side size does not match the solver matrix");
    if (rhs.vector->IsComplex() != holder.matrix->IsComplex())
        BadArgument("right-hand-side scalar type must match the solver matrix");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto solution = holder.solver->CreateColVector();
    holder.solver->Mult(*rhs.vector, *solution);
    auto result = std::make_unique<NGSolveVectorHandle>();
    result->vector = std::move(solution);
    result->parent_solver = holder.solver;
    result->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(result)));
}

void SparseSolvAMS(int nlhs, mxArray* plhs[], int nrhs,
                   const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "h = radia_mex('sparsesolv.ams', matrix, space, complex, cycle, smooth)");
    const auto& a = Matrix(Handle(prhs[1]));
    const auto& space = FESpace(Handle(prhs[2]));
    const bool complex = Boolean(prhs[3], "complex");
    const int cycle = PositiveInteger(prhs[4], "cycle");
    const int smooth = PositiveInteger(prhs[5], "smooth");
    if (cycle != 1 && cycle != 7) BadArgument("AMS cycle must be 1 or 7");
    auto hc = std::dynamic_pointer_cast<ngcomp::HCurlHighOrderFESpace>(space.fespace);
    auto mat = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(a.matrix);
    if (!hc || space.order != 1 || !space.nograds || space.mesh->GetDimension() != 3)
        BadArgument("AMS requires 3D HCurl order 1 with NoGrads=true");
    if (!mat || a.fespace != space.fespace || mat->VHeight() != mat->VWidth())
        BadArgument("AMS requires a real sparse matrix assembled on the supplied space");
    // Do not activate TaskManager during AMS hierarchy construction (Windows
    // upstream/setup crash). Mult is parallelized by the normal matrix gateway.
    auto grad = hc->CreateGradient();
    const int nv = space.mesh->GetNV();
    if (grad->VWidth() != nv || grad->VHeight() != mat->VHeight())
        BadArgument("AMS gradient and vertex-coordinate layout mismatch");
    std::vector<double> x(nv), y(nv), z(nv);
    for (int i = 0; i < nv; ++i) {
        const auto p = space.mesh->GetPoint<3>(i);
        x[i] = p(0); y[i] = p(1); z[i] = p(2);
    }
    auto free = space.fespace->GetFreeDofs(false);
    std::shared_ptr<ngla::BaseMatrix> result;
    if (complex)
        result = std::make_shared<ngla::ComplexHypreBasedAMS>(
            mat, grad, free, x, y, z, mat->VHeight(), cycle, 0, 1.0, 0, smooth);
    else
        result = std::make_shared<ngla::HypreBasedAMS>(
            mat, grad, free, x, y, z, cycle, smooth);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        result, space.fespace, complex ? "sparsesolv.complex_ams" : "sparsesolv.ams")));
}

void SparseSolvIC(int nlhs, mxArray* plhs[], int nrhs,
                  const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "h = radia_mex('sparsesolv.ic', matrix, shift)");
    const auto& a = Matrix(Handle(prhs[1]));
    const double shift = Scalar(prhs[2], "shift");
    if (!std::isfinite(shift) || shift <= 0 ||
        a.matrix->VHeight() != a.matrix->VWidth())
        BadArgument("IC requires a square matrix and finite positive shift");
    auto free = a.fespace ? a.fespace->GetFreeDofs(false) : nullptr;
    std::shared_ptr<ngla::BaseMatrix> result;
    if (a.matrix->IsComplex()) {
        auto mat = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(a.matrix);
        if (!mat) BadArgument("IC requires a sparse matrix");
        auto ic = std::make_shared<ngla::SparseSolvICPreconditioner<Complex>>(mat, free, shift);
        ic->Update(); result = ic;
    } else {
        auto mat = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(a.matrix);
        if (!mat) BadArgument("IC requires a sparse matrix");
        auto ic = std::make_shared<ngla::SparseSolvICPreconditioner<double>>(mat, free, shift);
        ic->Update(); result = ic;
    }
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(result, a.fespace, "sparsesolv.ic")));
}

void SparseSolvCOCR(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "h = radia_mex('sparsesolv.cocr', matrix, preconditioner, tolerance, maxsteps)");
    const auto& a = Matrix(Handle(prhs[1]));
    const auto& p = Matrix(Handle(prhs[2]));
    const double tol = Scalar(prhs[3], "tolerance");
    const int steps = PositiveInteger(prhs[4], "maxsteps");
    if (!std::isfinite(tol) || tol <= 0 || a.matrix->VHeight() != a.matrix->VWidth() ||
        p.matrix->VHeight() != a.matrix->VHeight() || p.matrix->VWidth() != a.matrix->VWidth() ||
        p.matrix->IsComplex() != a.matrix->IsComplex())
        BadArgument("COCR requires matching square matrix/preconditioner and positive tolerance");
    auto free = a.fespace ? a.fespace->GetFreeDofs(false) : nullptr;
    std::shared_ptr<ngla::BaseMatrix> result;
    if (a.matrix->IsComplex())
        result = std::make_shared<ngla::COCRSolverNGS<Complex>>(a.matrix, p.matrix, free, steps, tol, false);
    else
        result = std::make_shared<ngla::COCRSolverNGS<double>>(a.matrix, p.matrix, free, steps, tol, false);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(result, a.fespace, "sparsesolv.cocr")));
}

const mxArray* SparseSolvOption(const mxArray* options, const char* name) {
    const mxArray* value = mxGetField(options, 0, name);
    if (value == nullptr)
        BadArgument(std::string("ICCG options are missing field '") + name + "'");
    return value;
}

template<typename SCAL>
void SparseSolvICCGSolve(const std::shared_ptr<ngla::SparseMatrix<SCAL>>& mat,
                         const std::shared_ptr<ngcore::BitArray>& free,
                         const mxArray* options, const ngla::BaseVector& rhs,
                         ngla::BaseVector& solution, ngla::SparseSolvResult& result) {
    ngla::SparseSolvSolver<SCAL> solver(
        mat, "ICCG", free,
        Scalar(SparseSolvOption(options, "tolerance"), "tolerance"),
        NonnegativeInteger(SparseSolvOption(options, "max_iterations"), "max_iterations"),
        Scalar(SparseSolvOption(options, "shift"), "shift"),
        Boolean(SparseSolvOption(options, "save_best_result"), "save_best_result"),
        Boolean(SparseSolvOption(options, "save_residual_history"), "save_residual_history"),
        false);
    // Older native callers omit this newly optional field.
    const mxArray* conjugate = mxGetField(options, 0, "conjugate");
    solver.SetConjugate(conjugate ? Boolean(conjugate, "conjugate") : false);
    solver.SetAutoShift(Boolean(SparseSolvOption(options, "auto_shift"), "auto_shift"));
    solver.SetDiagonalScaling(
        Boolean(SparseSolvOption(options, "diagonal_scaling"), "diagonal_scaling"));
    solver.SetDivergenceCheck(
        Boolean(SparseSolvOption(options, "divergence_check"), "divergence_check"));
    solver.SetDivergenceThreshold(
        Scalar(SparseSolvOption(options, "divergence_threshold"), "divergence_threshold"));
    solver.SetDivergenceCount(
        NonnegativeInteger(SparseSolvOption(options, "divergence_count"), "divergence_count"));
    solver.SetUseABMC(Boolean(SparseSolvOption(options, "use_abmc"), "use_abmc"));
    solver.SetABMCBlockSize(
        PositiveInteger(SparseSolvOption(options, "abmc_block_size"), "abmc_block_size"));
    solver.SetABMCNumColors(
        PositiveInteger(SparseSolvOption(options, "abmc_num_colors"), "abmc_num_colors"));
    solver.SetABMCReorderSpMV(
        Boolean(SparseSolvOption(options, "abmc_reorder_spmv"), "abmc_reorder_spmv"));
    solver.SetABMCUseRCM(Boolean(SparseSolvOption(options, "abmc_use_rcm"), "abmc_use_rcm"));
    result = solver.Solve(rhs, solution);
}

void SparseSolvICCG(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    if (nrhs != 5 || nlhs != 2)
        BadArgument("Usage: [x, info] = radia_mex('sparsesolv.iccg', matrix, rhs, "
                    "initial_guess_or_0, options)");
    const auto& a = Matrix(Handle(prhs[1]));
    const auto& rhs = Vector(Handle(prhs[2]));
    if (!mxIsStruct(prhs[4]) || mxGetNumberOfElements(prhs[4]) != 1)
        BadArgument("ICCG options must be a scalar struct");
    static const char* known[] = {
        "tolerance", "max_iterations", "shift", "auto_shift", "diagonal_scaling",
        "save_best_result", "save_residual_history", "divergence_check",
        "divergence_threshold", "divergence_count", "use_abmc", "abmc_block_size",
        "abmc_num_colors", "abmc_reorder_spmv", "abmc_use_rcm", "conjugate"};
    for (int f = 0; f < mxGetNumberOfFields(prhs[4]); ++f) {
        const std::string field = mxGetFieldNameByNumber(prhs[4], f);
        if (std::find(std::begin(known), std::end(known), field) == std::end(known))
            BadArgument("unknown ICCG option: " + field);
    }
    if (a.matrix->VHeight() != a.matrix->VWidth())
        BadArgument("ICCG requires a square matrix");
    if (rhs.vector->Size() != static_cast<size_t>(a.matrix->VHeight()))
        BadArgument("right-hand-side size does not match the matrix");
    if (rhs.vector->IsComplex() != a.matrix->IsComplex())
        BadArgument("right-hand-side scalar type must match the matrix");
    auto solution = a.matrix->CreateColVector();
    const std::uint64_t guess_handle = Handle(prhs[3]);
    if (guess_handle == 0) {
        *solution = 0.0;
    } else {
        const auto& guess = Vector(guess_handle);
        if (guess.vector->Size() != rhs.vector->Size() ||
            guess.vector->IsComplex() != rhs.vector->IsComplex())
            BadArgument("initial guess must match the right-hand side in size and scalar type");
        *solution = *guess.vector;
    }
    auto free = a.fespace ? a.fespace->GetFreeDofs(false) : nullptr;
    ngla::SparseSolvResult result;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        if (a.matrix->IsComplex()) {
            auto mat = std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(a.matrix);
            if (!mat) BadArgument("ICCG requires a sparse matrix");
            SparseSolvICCGSolve<Complex>(mat, free, prhs[4], *rhs.vector, *solution, result);
        } else {
            auto mat = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(a.matrix);
            if (!mat) BadArgument("ICCG requires a sparse matrix");
            SparseSolvICCGSolve<double>(mat, free, prhs[4], *rhs.vector, *solution, result);
        }
    }
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = std::move(solution);
    holder->parent_matrix = a.matrix;
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
    static const char* fields[] = {"converged", "iterations", "best_iteration",
                                   "final_residual", "true_residual", "actual_shift",
                                   "residual_history"};
    plhs[1] = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(plhs[1], 0, "converged", mxCreateLogicalScalar(result.converged));
    mxSetField(plhs[1], 0, "iterations", mxCreateDoubleScalar(result.iterations));
    mxSetField(plhs[1], 0, "best_iteration", mxCreateDoubleScalar(result.best_iteration));
    mxSetField(plhs[1], 0, "final_residual", mxCreateDoubleScalar(result.final_residual));
    mxSetField(plhs[1], 0, "true_residual", mxCreateDoubleScalar(result.true_residual));
    mxSetField(plhs[1], 0, "actual_shift", mxCreateDoubleScalar(result.actual_shift));
    mxArray* history = mxCreateDoubleMatrix(result.residual_history.size(), 1, mxREAL);
    std::copy(result.residual_history.begin(), result.residual_history.end(),
              mxGetDoubles(history));
    mxSetField(plhs[1], 0, "residual_history", history);
}

void NGSolveMatrixInverse(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.matrix.inverse', handle)");
    const auto& matrix = Matrix(Handle(prhs[1]));
    if (matrix.matrix->VHeight() != matrix.matrix->VWidth())
        BadArgument("ngsolve.matrix.inverse requires a square matrix");
    if (!matrix.fespace)
        BadArgument("NGSolve matrix has no FESpace for free-DoF inversion");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto free_dofs = matrix.fespace->GetFreeDofs(false);
    // Select the factorization without mutating the shared matrix's inverse
    // preference (also on failure). Never inherit a process-wide default.
    auto sparse = std::dynamic_pointer_cast<ngla::BaseSparseMatrix>(matrix.matrix);
    if (!sparse)
        BadArgument("ngsolve.matrix.inverse requires a native sparse matrix");
    radia::matlab::SparseSymmetryCheck symmetry;
    if (const auto typed = std::dynamic_pointer_cast<ngla::SparseMatrix<double>>(
            matrix.matrix)) {
        symmetry = radia::matlab::CheckSparseTransposeSymmetry<double>(
            typed->VHeight(),
            [&](int row) { return typed->GetRowIndices(row).Size(); },
            [&](int row, int entry) { return typed->GetRowIndices(row)[entry]; },
            [&](int row, int entry) { return typed->GetRowValues(row)[entry]; });
    } else if (const auto typed =
                   std::dynamic_pointer_cast<ngla::SparseMatrix<Complex>>(
                       matrix.matrix)) {
        symmetry = radia::matlab::CheckSparseTransposeSymmetry<Complex>(
            typed->VHeight(),
            [&](int row) { return typed->GetRowIndices(row).Size(); },
            [&](int row, int entry) { return typed->GetRowIndices(row)[entry]; },
            [&](int row, int entry) { return typed->GetRowValues(row)[entry]; });
    } else {
        BadArgument(
            "ngsolve.matrix.inverse symmetry check requires a scalar real or complex sparse matrix");
    }
    if (!symmetry.symmetric) {
        std::ostringstream message;
        message << "ngsolve.matrix.inverse requires a transpose-symmetric matrix before "
                   "SparseCholesky; |A(" << (symmetry.row + 1) << ","
                << (symmetry.column + 1) << ")-A(" << (symmetry.column + 1)
                << "," << (symmetry.row + 1) << ")|=" << symmetry.difference
                << " exceeds " << symmetry.tolerance;
        BadArgument(message.str());
    }
    auto inverse = ngla::BaseSparseCholesky::Create(sparse, free_dofs);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(inverse), matrix.fespace, "sparsecholesky(" + matrix.kind + ")")));
}
std::shared_ptr<ngfem::CoefficientFunction> MakeNGSolveConstantCoefficient(
    const mxArray* value, std::size_t& rows, std::size_t& cols) {
    const auto values = ComplexMatrix(value, rows, cols, "values");
    if (values.empty())
        BadArgument("values must be non-empty");

    const bool is_complex = mxIsComplex(value);
    auto make_scalar = [is_complex](Complex scalar) {
        if (is_complex)
            return ngfem::MakeConstantCoefficientFunction(scalar);
        return ngfem::ConstantCF(scalar.real());
    };
    if (values.size() == 1)
        return make_scalar(values.front());

    const int component_count = MatrixDimension(values.size(), "values");
    ngcore::Array<std::shared_ptr<ngfem::CoefficientFunction>> components(
        component_count);
    for (int i = 0; i < component_count; ++i)
        components[i] = make_scalar(values[static_cast<std::size_t>(i)]);
    auto coefficient = ngfem::MakeVectorialCoefficientFunction(std::move(components));
    if (rows == 1 || cols == 1) {
        coefficient->SetDimensions(ngcore::Array<int>{component_count});
    } else {
        coefficient->SetDimensions(ngcore::Array<int>{
            MatrixDimension(rows, "values rows"),
            MatrixDimension(cols, "values columns")});
    }
    return coefficient;
}

std::vector<double> NGSolveCoefficientDimensions(
    const ngfem::CoefficientFunction& coefficient) {
    std::vector<double> dimensions;
    const auto shape = coefficient.Dimensions();
    dimensions.reserve(shape.Size());
    for (int value : shape)
        dimensions.push_back(static_cast<double>(value));
    return dimensions;
}

void NGSolveCoefficientConstantCreate(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.constant_create', values)");
    std::size_t rows = 0;
    std::size_t cols = 0;
    auto coefficient = MakeNGSolveConstantCoefficient(
        prhs[1], rows, cols);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveCoefficientCoordinatesCreate(int nlhs, mxArray* plhs[], int nrhs,
                                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "h = radia_mex('ngsolve.coefficient_function.coordinates_create', dimension)");
    const int dimension = PositiveInteger(prhs[1], "dimension");
    if (dimension != 2 && dimension != 3)
        BadArgument("coordinate dimension must be 2 or 3");
    ngcore::Array<std::shared_ptr<ngfem::CoefficientFunction>> components(dimension);
    for (int component = 0; component < dimension; ++component)
        components[component] = ngfem::MakeCoordinateCoefficientFunction(component);
    auto coefficient = ngfem::MakeVectorialCoefficientFunction(std::move(components));
    coefficient->SetDimensions(ngcore::Array<int>{dimension});
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveCoefficientComponent(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "h = radia_mex('ngsolve.coefficient_function.component', handle, component)");
    const auto coefficient = Coefficient(Handle(prhs[1]));
    const int component = PositiveInteger(prhs[2], "component") - 1;
    if (component >= coefficient->Dimension())
        BadArgument("component exceeds the CoefficientFunction dimension");
    plhs[0] = Uint64Output(RegisterCoefficient(
        ngfem::MakeComponentCoefficientFunction(coefficient, component),
        CoefficientDependencies(Handle(prhs[1]))));
}

void NGSolveCoefficientBinary(const std::string& command, int nlhs,
                              mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.<op>', left, right)");
    const auto left = Coefficient(Handle(prhs[1]));
    const auto right = Coefficient(Handle(prhs[2]));
    std::shared_ptr<ngfem::CoefficientFunction> result;
    if (command == "ngsolve.coefficient_function.add")
        result = ngfem::operator+(left, right);
    else if (command == "ngsolve.coefficient_function.subtract")
        result = ngfem::operator-(left, right);
    else if (command == "ngsolve.coefficient_function.multiply")
        result = ngfem::operator*(left, right);
    else
        BadArgument("unknown NGSolve CoefficientFunction binary operation");
    auto dependencies = CoefficientDependencies(Handle(prhs[1]));
    const auto other_dependencies = CoefficientDependencies(Handle(prhs[2]));
    for (const auto& dependency : other_dependencies)
        if (std::none_of(dependencies.begin(), dependencies.end(), [&](const auto& existing) {
                return existing.token == dependency.token;
            }))
            dependencies.push_back(dependency);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(result), std::move(dependencies)));
}

void NGSolveCoefficientScale(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "h = radia_mex('ngsolve.coefficient_function.scale', scalar, coefficient)");
    const auto coefficient = Coefficient(Handle(prhs[2]));
    if (mxIsComplex(prhs[1])) {
        const Complex scalar = ComplexScalar(prhs[1], "scalar");
        plhs[0] = Uint64Output(RegisterCoefficient(
            ngfem::operator*(scalar, coefficient), CoefficientDependencies(Handle(prhs[2]))));
    } else {
        const double scalar = Scalar(prhs[1], "scalar");
        plhs[0] = Uint64Output(RegisterCoefficient(
            ngfem::operator*(scalar, coefficient), CoefficientDependencies(Handle(prhs[2]))));
    }
}

void NGSolveCoefficientInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.coefficient_function.info', handle)");
    const auto coefficient = Coefficient(Handle(prhs[1]));
    const auto hdiv = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::HDivFieldCoefficient>(coefficient);
    const auto planar = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::PlanarHDivFieldCoefficient>(coefficient);
    const char* fields[] = {"dimension", "dimensions", "is_complex",
                            "description", "equivalence_key", "kind",
                            "algorithm", "source_angle", "target_angle"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(static_cast<double>(coefficient->Dimension())));
    mxSetField(plhs[0], 0, "dimensions",
               RealRow(NGSolveCoefficientDimensions(*coefficient)));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(coefficient->IsComplex()));
    mxSetField(plhs[0], 0, "description",
               TextOutput(coefficient->GetDescription().c_str()));
    mxSetField(plhs[0], 0, "equivalence_key",
               TextOutput(coefficient->EquivalenceKey().c_str()));
    mxSetField(plhs[0], 0, "kind", TextOutput(
        hdiv ? "hdiv_field" : (planar ? "planar_hdiv_field" : "generic")));
    mxSetField(plhs[0], 0, "algorithm",
               TextOutput(hdiv ? hdiv->AlgorithmName() : ""));
    mxSetField(plhs[0], 0, "source_angle", mxCreateDoubleScalar(
        planar ? planar->SourceAngle() : std::numeric_limits<double>::quiet_NaN()));
    mxSetField(plhs[0], 0, "target_angle", mxCreateDoubleScalar(
        planar ? planar->TargetAngle() : std::numeric_limits<double>::quiet_NaN()));
}

void NGSolveCoefficientEvaluate(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    if (nrhs != 4 || nlhs != 1)
        BadArgument(
            "values = radia_mex('ngsolve.coefficient_function.evaluate', "
            "vol_path, handle, points)");
    const std::string path = VolPath(prhs[1]);
    const auto coefficient = Coefficient(Handle(prhs[2]));
    std::size_t point_count = 0;
    std::size_t point_dimension = 0;
    const auto points = RealMatrix(prhs[3], point_count, point_dimension, "points");
    if (point_count == 0)
        BadArgument("points must be non-empty");
    if (point_dimension != 2 && point_dimension != 3)
        BadArgument("points must have two or three columns");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    if (mesh->GetDimension() != static_cast<int>(point_dimension))
        BadArgument("points dimension must match the volume mesh dimension");
    const std::size_t value_dimension = coefficient->Dimension();
    if (value_dimension == 0)
        BadArgument("CoefficientFunction has an invalid zero dimension");
    std::vector<Complex> values(point_count * value_dimension, Complex(0.0, 0.0));
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_coefficient_evaluate");

    for (std::size_t point = 0; point < point_count; ++point) {
        local_heap.CleanUp();
        double* point_data = const_cast<double*>(
            points.data() + point * point_dimension);
        ngbla::FlatVector<double> physical_point(
            point_dimension, point_data);
        ngfem::IntegrationPoint integration_point;
        const ngfem::ElementId element = mesh->FindElementOfPoint(
            physical_point, integration_point, true);
        if (element.IsInvalid() || !element.IsVolume())
            BadArgument("a requested evaluation point is outside the volume mesh");
        auto& transformation = mesh->GetTrafo(element, local_heap);

        auto store_real = [&](auto& mapped_point) {
            ngbla::FlatVector<double> result(value_dimension, local_heap);
            coefficient->Evaluate(mapped_point, result);
            for (std::size_t component = 0; component < value_dimension; ++component)
                values[point * value_dimension + component] =
                    Complex(result[component], 0.0);
        };
        auto store_complex = [&](auto& mapped_point) {
            ngbla::FlatVector<Complex> result(value_dimension, local_heap);
            coefficient->Evaluate(mapped_point, result);
            for (std::size_t component = 0; component < value_dimension; ++component)
                values[point * value_dimension + component] = result[component];
        };
        if (point_dimension == 2) {
            ngfem::MappedIntegrationPoint<2, 2> mapped_point(
                integration_point, transformation);
            if (coefficient->IsComplex())
                store_complex(mapped_point);
            else
                store_real(mapped_point);
        } else {
            ngfem::MappedIntegrationPoint<3, 3> mapped_point(
                integration_point, transformation);
            if (coefficient->IsComplex())
                store_complex(mapped_point);
            else
                store_real(mapped_point);
        }
    }
    if (coefficient->IsComplex()) {
        plhs[0] = ComplexMatrixOutput(values, point_count, value_dimension);
    } else {
        std::vector<double> real_values(values.size());
        for (std::size_t i = 0; i < values.size(); ++i)
            real_values[i] = values[i].real();
        plhs[0] = RealMatrixOutput(real_values, point_count, value_dimension);
    }
}

std::optional<std::vector<double>> OptionalVector3(
    const mxArray* value, const char* name) {
    if (mxIsEmpty(value)) return std::nullopt;
    return FixedRealVector(value, 3, name);
}

std::shared_ptr<radia::ngsolve_bridge::RadiaFieldCoefficient>
NGSolveRadiaField(std::uint64_t handle) {
    auto field = std::dynamic_pointer_cast<
        radia::ngsolve_bridge::RadiaFieldCoefficient>(Coefficient(handle));
    if (!field)
        BadArgument("handle does not refer to an NGSolve RadiaField");
    return field;
}

RadiaObjectDependency CheckedRadiaObject(std::uint64_t handle) {
    const auto found = radia_object_registry.find(handle);
    if (found == radia_object_registry.end() || found->second.epoch != RadObjectRegistryEpoch())
        BadArgument("invalid or stale Radia object handle " + std::to_string(handle));
    return found->second;
}

template <class Create>
mxArray* RegisterRadiaObject(Create create, const char* error) {
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    auto node = radia_object_registry.emplace(handle, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    try {
        if (create(&key) > 0 || key <= 0)
            BadArgument(error);
    } catch (...) {
        radia_object_registry.erase(node);
        throw;
    }
    node->second = {key, RadObjectRegistryEpoch(), handle};
    *mxGetUint64s(result.get()) = handle;
    mexLock();
    return result.release();
}

void RadiaObjectRecCur(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "ObjRecCur requires center, dimensions and current density");
    auto center = FixedRealVector(in[1], 3, "center");
    auto lengths = FixedRealVector(in[2], 3, "dimensions");
    auto current = FixedRealVector(in[3], 3, "current_density");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(center.begin(), center.end(), finite)
        || !std::all_of(current.begin(), current.end(), finite)
        || !std::all_of(lengths.begin(), lengths.end(), [&](double value) {
               return finite(value) && value > 0;
           }))
        BadArgument("ObjRecCur needs finite coordinates and positive dimensions");

    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjRecCur(key, center.data(), lengths.data(), current.data()) != 0;
    }, "Radia could not construct the rectangular current source");
}

char RadiaGeometryAxis(const mxArray* input) {
    const auto axis = Text(input, "axis");
    if (axis.size() != 1 || axis.find_first_not_of("xyzXYZ") != std::string::npos)
        BadArgument("axis must be x, y, or z");
    return axis.front();
}

bool AllFinite(const std::vector<double>& values);

std::vector<double> RadiaPolygonCoordinates(const mxArray* polygon) {
    if (!mxIsDouble(polygon) || mxIsSparse(polygon) || mxIsComplex(polygon)
        || mxGetNumberOfDimensions(polygon) != 2 || mxGetM(polygon) < 3 || mxGetN(polygon) != 2)
        BadArgument("polygon must be a real N-by-2 matrix with at least three rows");
    if (mxGetM(polygon) > INT_MAX / 2)
        BadArgument("too many polygon coordinates");
    auto coordinates = radia::matlab::read_row_major(polygon);
    if (!AllFinite(coordinates))
        BadArgument("polygon coordinates must be finite");
    return coordinates;
}

void RadiaExtrudedPolygon(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 6, nlhs, 1, "ObjThckPgn requires center, length, polygon, axis and magnetization");
    const double center = Scalar(in[1], "center");
    const double length = Scalar(in[2], "length");
    auto coordinates = RadiaPolygonCoordinates(in[3]);
    const int vertices = static_cast<int>(coordinates.size() / 2);
    const char axis = RadiaGeometryAxis(in[4]);
    auto magnetization = FixedRealVector(in[5], 3, "magnetization");
    if (length <= 0 || !AllFinite(magnetization))
        BadArgument("ObjThckPgn requires positive length and finite magnetization");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjThckPgn(key, center, length, coordinates.data(), vertices, axis, magnetization.data());
    }, "Radia could not construct the extruded polygon");
}

void RadiaArcPolygon(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 8, nlhs, 1, "ObjArcPgnMag requires center, axis, profile, angles, segments, symmetry and magnetization");
    auto center = FixedRealVector(in[1], 2, "center");
    const char axis = RadiaGeometryAxis(in[2]);
    auto profile = RadiaPolygonCoordinates(in[3]);
    const int vertices = static_cast<int>(profile.size() / 2);
    auto angles = FixedRealVector(in[4], 2, "angles");
    const int segments = PositiveInteger(in[5], "segments");
    const auto symmetry = Text(in[6], "symmetry");
    auto magnetization = FixedRealVector(in[7], 3, "magnetization");
    if (!AllFinite(center) || !AllFinite(angles) || !AllFinite(magnetization))
        BadArgument("ObjArcPgnMag requires finite center, angles and magnetization");
    if (symmetry != "sym" && symmetry != "SYM" && symmetry != "nosym" && symmetry != "NOSYM")
        BadArgument("ObjArcPgnMag symmetry must be sym or nosym");

    for (int row = 0; row < vertices; ++row) {
        const int next = (row + 1) % vertices;
        if (profile[2 * row] == 0.0 && profile[2 * next] == 0.0)
            BadArgument("ObjArcPgnMag profile edge " + std::to_string(row + 1) + "-"
                + std::to_string(next + 1)
                + " lies on the rotation axis and is rejected due to the shared SetArcPolygon defect");
    }
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjArcPgnMag(key, center.data(), axis, profile.data(), vertices, angles.data(),
                               segments, symmetry.front(), magnetization.data());
    }, "Radia could not construct the arc polygon magnet");
}

template <auto Create>
void RadiaCurvedCurrent(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 9, nlhs, 1, "curved current requires center, radii, angles or lengths, height, segments, mode, axis and current density");
    auto center = FixedRealVector(in[1], 3, "center");
    auto radii = FixedRealVector(in[2], 2, "radii");
    auto geometry = FixedRealVector(in[3], 2, "angles or lengths");
    const double height = Scalar(in[4], "height");
    const int segments = PositiveInteger(in[5], "segments");
    const auto mode = Text(in[6], "segmentation");
    const char axis = RadiaGeometryAxis(in[7]);
    const double current = Scalar(in[8], "current density");
    if (!AllFinite(center) || !AllFinite(radii) || !AllFinite(geometry) || height <= 0)
        BadArgument("curved current requires finite geometry and positive height");
    if (mode.empty() || std::string_view("mMaA").find(mode.front()) == std::string_view::npos)
        BadArgument("segmentation must be manual or automatic");

    out[0] = RegisterRadiaObject([&](int* key) {
        return Create(key, center.data(), radii.data(), geometry.data(), height,
                      segments, mode.front(), axis, current);
    }, "Radia could not construct the curved current source");
}

void RadiaCylinder(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 7, nlhs, 1, "ObjCylMag requires center, radius, height, segments, axis and magnetization");
    auto center = FixedRealVector(in[1], 3, "center");
    const double radius = Scalar(in[2], "radius");
    const double height = Scalar(in[3], "height");
    const int segments = PositiveInteger(in[4], "segments");
    const char axis = RadiaGeometryAxis(in[5]);
    auto magnetization = FixedRealVector(in[6], 3, "magnetization");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (radius <= 0 || height <= 0 || segments < 3
        || !std::all_of(center.begin(), center.end(), finite)
        || !std::all_of(magnetization.begin(), magnetization.end(), finite))
        BadArgument("ObjCylMag requires positive dimensions, at least three segments and finite vectors");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjCylMag(key, center.data(), radius, height, segments, axis, magnetization.data());
    }, "Radia could not construct the cylindrical magnet");
}

void RadiaObjectFilament(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "ObjFlmCur requires points and current");
    const auto* points = in[1];
    if (!mxIsDouble(points) || mxIsSparse(points) || mxIsComplex(points)
        || mxGetNumberOfDimensions(points) != 2 || mxGetN(points) != 3 || mxGetM(points) < 2)
        BadArgument("points must be a real N-by-3 matrix with at least two rows");
    const auto rows = mxGetM(points);
    const int count = MatrixDimension(rows, "point count");
    if (count > INT_MAX / 3)
        BadArgument("too many filament coordinates");
    const double current = Scalar(in[2], "current");
    const auto* coordinates = mxGetDoubles(points);
    std::vector<double> interleaved(3 * rows);
    for (std::size_t row = 0; row < rows; ++row) {
        for (std::size_t col = 0; col < 3; ++col) {
            const double coordinate = coordinates[row + col * rows];
            if (!std::isfinite(coordinate))
                BadArgument("filament coordinates must be finite");
            interleaved[3 * row + col] = coordinate;
        }
    }
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjFlmCur(key, interleaved.data(), count, current);
    }, "Radia could not construct the filament current");
}

template <bool IsCurrent, std::size_t FaceCount>
mxArray* RadiaPolyhedralObject(int nlhs, int nrhs, const mxArray** in, int vertex_count,
                              int* faces, int (&lengths)[FaceCount]) {
    CheckArity(nrhs, 3, nlhs, 1, "polyhedron requires vertices and a source vector");
    const auto* vertices = in[1];
    if (!mxIsDouble(vertices) || mxIsSparse(vertices) || mxIsComplex(vertices)
        || mxGetNumberOfDimensions(vertices) != 2
        || mxGetM(vertices) != static_cast<mwSize>(vertex_count) || mxGetN(vertices) != 3)
        BadArgument("vertices must be a real " + std::to_string(vertex_count) + "-by-3 matrix");
    auto coordinates = radia::matlab::read_row_major(vertices);
    auto source = FixedRealVector(in[2], 3, "source");
    if (!AllFinite(coordinates) || !AllFinite(source))
        BadArgument("polyhedron coordinates and source must be finite");

    double zero[3] = {};
    double magnetization_gradient[9] = {};
    double current_gradient[9] = {};
    return RegisterRadiaObject([&](int* key) {
        return RadObjPolyhdr(key, coordinates.data(), vertex_count, faces, lengths, static_cast<int>(FaceCount),
                            IsCurrent ? zero : source.data(), magnetization_gradient,
                            IsCurrent ? source.data() : zero, current_gradient);
    }, "Radia could not construct the polyhedron");
}

template <bool IsCurrent>
void RadiaTetrahedralObject(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 3, 2, 1, 2, 4, 2, 3, 4, 3, 1, 4};
    int lengths[] = {3, 3, 3, 3};
    out[0] = RadiaPolyhedralObject<IsCurrent>(nlhs, nrhs, in, 4, faces, lengths);
}

void RadiaHexahedron(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 2, 3, 4, 2, 6, 7, 3, 1, 5, 6, 2,
                   1, 4, 8, 5, 3, 7, 8, 4, 5, 8, 7, 6};
    int lengths[] = {4, 4, 4, 4, 4, 4};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 8, faces, lengths);
}

void RadiaWedge(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 3, 2, 4, 5, 6, 1, 2, 5, 4, 2, 3, 6, 5, 3, 1, 4, 6};
    int lengths[] = {3, 3, 4, 4, 4};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 6, faces, lengths);
}

void RadiaPyramid(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 4, 3, 2, 1, 2, 5, 2, 3, 5, 3, 4, 5, 4, 1, 5};
    int lengths[] = {4, 3, 3, 3, 3};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 5, faces, lengths);
}

void RadiaObjectSetMagnetization(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjSetM requires an object handle and magnetization");
    auto magnetization = FixedRealVector(in[2], 3, "magnetization");
    if (!std::all_of(magnetization.begin(), magnetization.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("magnetization must be finite");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    if (RadObjSetM(object.key, magnetization.data()) > 0)
        BadArgument("Radia could not set object magnetization");
}

void RadiaObjectMagnetization(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjM requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    RadDoubleResultClear();
    struct ClearResult {
        ~ClearResult() { RadDoubleResultClear(); }
    } clear_result;
    int shape[21] = {};
    if (RadObjM(nullptr, shape, object.key) > 0 || object.epoch != RadObjectRegistryEpoch()
        || shape[0] != 3 || shape[1] != 3 || shape[2] != 2 || shape[3] < 0)
        BadArgument("Radia returned an invalid magnetization result shape");
    const int count = shape[3];
    const auto* pairs = RadObjMResultView(count);
    if (count > 0 && !pairs)
        BadArgument("Radia magnetization result does not match its reported size");

    const char* fields[] = {"center", "magnetization"};
    const auto destroy = &mxDestroyArray;
    std::unique_ptr<mxArray, decltype(destroy)> result(mxCreateStructMatrix(1, 1, 2, fields), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> centers(mxCreateDoubleMatrix(count, 3, mxREAL), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> magnetizations(mxCreateDoubleMatrix(count, 3, mxREAL), destroy);
    radia::matlab::write_interleaved_vector_pairs(pairs, centers.get(), magnetizations.get());
    mxSetField(result.get(), 0, "center", centers.release());
    mxSetField(result.get(), 0, "magnetization", magnetizations.release());
    out[0] = result.release();
}

void RadiaForceRectangle(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "FldFrcShpRtg requires center and dimensions");
    auto center = FixedRealVector(in[1], 3, "center");
    auto dimensions = FixedRealVector(in[2], 2, "dimensions");
    if (!std::all_of(center.begin(), center.end(),
                     [](double value) { return std::isfinite(value); })
        || !std::all_of(dimensions.begin(), dimensions.end(),
                       [](double value) { return std::isfinite(value) && value > 0; }))
        BadArgument("FldFrcShpRtg requires a finite center and positive finite dimensions");

    out[0] = RegisterRadiaObject([&](int* key) {
        return RadFldFrcShpRtg(key, center.data(), dimensions.data());
    }, "Radia could not construct the rectangular force surface");
}

void RadiaFieldForce(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "FldFrc requires source and shape handles");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(1, 3, mxREAL), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto source = CheckedRadiaObject(Handle(in[1]));
    const auto shape = CheckedRadiaObject(Handle(in[2]));
    int count = 0;
    auto* force = mxGetDoubles(result.get());
    if (RadFldFrc(force, &count, source.key, shape.key) > 0
        || source.epoch != RadObjectRegistryEpoch() || count != 3
        || !std::all_of(force, force + 3, [](double value) { return std::isfinite(value); }))
        BadArgument("Radia could not compute a finite three-component force");
    out[0] = result.release();
}

template <bool IsList>
void RadiaFieldOnLine(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, IsList ? 8 : 6, nlhs, 1, "field-on-line arguments do not match the command");
    auto field = Text(in[IsList ? 2 : 3], "field");
    auto first = FixedRealVector(in[IsList ? 3 : 4], 3, "first point");
    auto last = FixedRealVector(in[IsList ? 4 : 5], 3, "last point");
    if (!AllFinite(first) || !AllFinite(last))
        BadArgument("line endpoints must be finite");

    int points = 1;
    double start = 0.0;
    std::string mode;
    if constexpr (IsList) {
        points = PositiveInteger(in[5], "point count");
        mode = Text(in[6], "argument mode");
        std::transform(mode.begin(), mode.end(), mode.begin(),
                       [](unsigned char value) { return static_cast<char>(std::tolower(value)); });
        start = Scalar(in[7], "start");
        if (mode != "arg" && mode != "noarg")
            BadArgument("argument mode must be arg or noarg");
        if (points > INT_MAX / 46 || field.size() > 15)
            BadArgument("field-on-line request exceeds the native output index range");
    } else {
        mode = Text(in[2], "integration mode");
        std::transform(mode.begin(), mode.end(), mode.begin(),
                       [](unsigned char value) { return static_cast<char>(std::tolower(value)); });
        if (mode != "fin" && mode != "inf")
            BadArgument("integration mode must be fin or inf");
        if (first == last)
            BadArgument("field integral requires distinct endpoints");
        if (field.size() > 15 || (!field.empty()
            && std::string_view("xXyYzZ").find(field.front()) != std::string_view::npos))
            BadArgument("field integral selector must use a field prefix before the first component");
    }

    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    RadDoubleResultClear();
    struct ClearResult {
        ~ClearResult() { RadDoubleResultClear(); }
    } clear_result;
    int count = 0;
    int status = 0;
    if constexpr (IsList) {
        status = RadFldLst(nullptr, &count, object.key, field.data(), first.data(),
                           last.data(), points, mode.data(), start);
    } else {
        status = RadFldInt(nullptr, &count, object.key, mode.data(), field.data(),
                           first.data(), last.data());
    }
    if (status > 0 || object.epoch != RadObjectRegistryEpoch() || count <= 0)
        BadArgument("Radia returned an invalid field-on-line result");
    int columns = 0, rows = 0;
    const auto* data = RadDoubleResultView(static_cast<std::uint64_t>(count), &columns, &rows);
    if (!data || columns <= 0 || rows <= 0 || count % rows != 0 || count / rows != columns)
        BadArgument("Radia field-on-line result does not match the reported size");
    out[0] = mxCreateDoubleMatrix(rows, columns, mxREAL);
    radia::matlab::write_row_major(data, out[0]);
}

void RadiaObjectDuplicate(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "ObjDpl requires a Radia object handle and an option");
    auto option = Text(in[2], "option");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto source = CheckedRadiaObject(Handle(in[1]));
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    auto node = radia_object_registry.emplace(token, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    if (RadObjDpl(&key, source.key, option.data()) > 0 || key <= 0) {
        radia_object_registry.erase(node);
        BadArgument("Radia could not duplicate the object");
    }
    node->second = {key, RadObjectRegistryEpoch(), token};
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

void RadiaTranslation(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "TrfTrsl requires a displacement");
    auto displacement = FixedRealVector(in[1], 3, "displacement");
    if (!AllFinite(displacement))
        BadArgument("displacement must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadTrfTrsl(key, displacement.data());
    }, "Radia could not construct the translation");
}

void RadiaRotation(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "TrfRot requires a point, axis, and angle");
    auto point = FixedRealVector(in[1], 3, "point");
    auto axis = FixedRealVector(in[2], 3, "axis");
    const double angle = Scalar(in[3], "angle");
    if (!AllFinite(point) || !AllFinite(axis)
        || std::none_of(axis.begin(), axis.end(), [](double value) { return value != 0; }))
        BadArgument("TrfRot requires a finite point and a finite nonzero axis");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadTrfRot(key, point.data(), axis.data(), angle);
    }, "Radia could not construct the rotation");
}

void RadiaInversion(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "TrfInv requires no arguments");
    out[0] = RegisterRadiaObject(RadTrfInv, "Radia could not construct the field inversion");
}

template <auto Transform>
void RadiaTransformInPlace(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "operation requires two Radia handles");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto original = CheckedRadiaObject(Handle(in[1]));
    const auto transform = CheckedRadiaObject(Handle(in[2]));
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        Uint64Output(original.token), &mxDestroyArray);
    int result_key = 0;
    if (Transform(&result_key, original.key, transform.key) > 0
        || original.epoch != RadObjectRegistryEpoch() || result_key != original.key)
        BadArgument("Radia could not update the original handle in place");
    out[0] = result.release();
}

void RadiaLinearMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument("MatLin requires permeability and an optional easy axis");
    const auto permeability = RealVector(in[1], "permeability");
    if (!AllFinite(permeability)
        || std::any_of(permeability.begin(), permeability.end(), [](double value) { return value < 1; }))
        BadArgument("relative permeability must be finite and at least one");
    if (permeability.size() == 1) {
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatLinIso(key, permeability[0] - 1.0);
        }, "Radia could not construct the isotropic material");
        return;
    }
    if (permeability.size() != 2 || nrhs != 3)
        BadArgument("anisotropic permeability requires two entries and an easy axis");
    auto axis = FixedRealVector(in[2], 3, "easy axis");
    if (!AllFinite(axis))
        BadArgument("easy axis must be finite");
    double susceptibility[] = {permeability[0] - 1.0, permeability[1] - 1.0};
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatLinAniso(key, susceptibility, axis.data());
    }, "Radia could not construct the anisotropic material");
}

void RadiaPermanentMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "MatPM requires remanence, coercivity and an easy axis");
    const double remanence = Scalar(in[1], "remanence");
    const double coercivity = Scalar(in[2], "coercivity");
    auto axis = FixedRealVector(in[3], 3, "easy axis");
    if (!AllFinite(axis))
        BadArgument("easy axis must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatPM(key, remanence, coercivity, axis.data());
    }, "Radia could not construct the permanent magnet material");
}

void RadiaIsotropicFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "MatSatIsoFrm requires a matrix of formula terms");
    std::size_t rows = 0, cols = 0;
    auto coefficients = RealMatrix(in[1], rows, cols, "formula terms");
    if (cols != 2 || rows > 3 || !AllFinite(coefficients))
        BadArgument("formula terms must be finite, with at most three rows and two columns");
    coefficients.resize(6, 0.0);
    auto* values = coefficients.data();
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatIsoFrm(key, values, values + 2, values + 4);
    }, "Radia could not construct the isotropic saturation formula");
}

template <bool Laminated>
void RadiaMaterialTable(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, Laminated ? 4 : 2, nlhs, 1, "material table requires samples and laminated tables also require packing and normal");
    std::size_t sample_count = 0, columns = 0;
    auto table = RealMatrix(in[1], sample_count, columns, "material samples");
    if (columns != 2 || sample_count == 0 || !AllFinite(table))
        BadArgument("material samples must be a nonempty finite N-by-2 matrix");
    const int rows = MatrixDimension(sample_count, "material sample count");
    if constexpr (Laminated) {
        const double packing = Scalar(in[2], "packing");
        auto normal = FixedRealVector(in[3], 3, "normal");
        if (rows < 4 || !AllFinite(normal))
            BadArgument("laminated material requires at least four samples and a finite normal");
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatSatLamTab(key, table.data(), rows, packing, normal.data());
        }, "Radia could not construct the laminated material table");
    } else {
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatSatIsoTab(key, table.data(), rows);
        }, "Radia could not construct the isotropic material table");
    }
}

void RadiaLaminatedFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 6, nlhs, 1, "MatSatLamFrm requires three terms, packing and a normal");
    auto first = FixedRealVector(in[1], 2, "first term");
    auto second = FixedRealVector(in[2], 2, "second term");
    auto third = FixedRealVector(in[3], 2, "third term");
    const double packing = Scalar(in[4], "packing");
    auto normal = FixedRealVector(in[5], 3, "normal");
    if (!AllFinite(first) || !AllFinite(second) || !AllFinite(third) || !AllFinite(normal))
        BadArgument("formula terms and normal must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatLamFrm(key, first.data(), second.data(), third.data(), packing, normal.data());
    }, "Radia could not construct the laminated saturation formula");
}

void RadiaAnisotropicFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "MatSatAniso requires parallel and perpendicular coefficients");
    auto parallel = RealVector(in[1], "parallel coefficients");
    auto perpendicular = RealVector(in[2], "perpendicular coefficients");
    const int npar = MatrixDimension(parallel.size(), "parallel coefficient count");
    const int nper = MatrixDimension(perpendicular.size(), "perpendicular coefficient count");
    if (!AllFinite(parallel) || !AllFinite(perpendicular)
        || (nper != 1 && nper != 7) || (npar != 8 && npar != 11 && !(npar == 1 && nper == 7)))
        BadArgument("unsupported anisotropic material coefficient lengths or nonfinite coefficients");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatAniso(key, parallel.data(), npar, perpendicular.data(), nper);
    }, "Radia could not construct the anisotropic saturation formula");
}

void RadiaEvaluateMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "MatMvsH requires a material or object, a component selector, and a field");
    auto selector = Text(in[2], "component");
    auto field = FixedRealVector(in[3], 3, "field");
    if (!AllFinite(field))
        BadArgument("field must be finite");
    std::size_t components = selector.empty() ? 3 : 0;
    const std::string_view axes("xXyYzZ");
    for (std::size_t pos = 0; pos < selector.size(); ++pos) {
        if (axes.find(selector[pos]) != std::string_view::npos)
            ++components;
        else if ((selector[pos] == 'm' || selector[pos] == 'M')
            && (pos + 1 == selector.size() || axes.find(selector[pos + 1]) == std::string_view::npos))
            components += 3;
    }
    if (components == 0 || components > 3)
        BadArgument("MatMvsH selector must request one to three components (native buffer limit)");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(1, components, mxREAL), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    int count = 0;
    if (RadMatMvsH(mxGetDoubles(result.get()), &count, object.key, selector.data(), field.data()) > 0
        || object.epoch != RadObjectRegistryEpoch() || count != static_cast<int>(components))
        BadArgument("Radia returned an invalid magnetization response");
    out[0] = result.release();
}

template <typename Value>
struct RadiaSolverOption {
    const char* name;
    int (*set)(int*, Value);
    int (*get)(Value*);
};

constexpr RadiaSolverOption<double> solver_scalar_options[] = {
    {"relax_param", RadSetRelaxParam, RadGetRelaxParam},
    {"hantila_alpha", RadSetHantilaAlpha, RadGetHantilaAlpha},
    {"hantila_relax", RadSetHantilaRelax, RadGetHantilaRelax},
};
constexpr RadiaSolverOption<int> solver_flag_options[] = {
    {"keep_magnetization", RadSetKeepMagnetization, RadGetKeepMagnetization},
    {"newton_method", RadSetNewtonMethod, RadGetNewtonMethod},
    {"b_input_newton", RadSetBInputNewton, RadGetBInputNewton},
    {"b_input_hantila", RadSetBInputHantila, RadGetBInputHantila},
};
constexpr const char* damping_flag_name = "newton_damping";
constexpr const char* damping_iterations_name = "newton_damping_max_iter";
constexpr const char* damping_omega_name = "newton_damping_min_omega";

void RadiaSetSolverConfig(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "SolverConfig requires a scalar options struct");
    const auto* options = in[1];
    if (!mxIsStruct(options) || mxGetNumberOfElements(options) != 1)
        BadArgument("solver options must be a scalar struct");

    std::array<std::optional<double>, std::size(solver_scalar_options)> scalars;
    std::array<std::optional<int>, std::size(solver_flag_options)> flags;
    int damping = 1;
    int damping_iterations = 5;
    double damping_omega = 0.01;
    bool set_damping = false;
    for (int index = 0; index < mxGetNumberOfFields(options); ++index) {
        const std::string_view name(mxGetFieldNameByNumber(options, index));
        const auto* value = mxGetFieldByNumber(options, 0, index);
        if (!value)
            BadArgument("missing SolverConfig value for " + std::string(name));
        const auto scalar = std::find_if(std::begin(solver_scalar_options), std::end(solver_scalar_options),
            [&](const auto& option) { return name == option.name; });
        const auto flag = std::find_if(std::begin(solver_flag_options), std::end(solver_flag_options),
            [&](const auto& option) { return name == option.name; });
        if (scalar != std::end(solver_scalar_options)) {
            const double setting = Scalar(value, scalar->name);
            if (name == "relax_param" && (setting < 0 || setting > 1))
                BadArgument("relax_param must be between zero and one");
            scalars[scalar - std::begin(solver_scalar_options)] = setting;
        } else if (flag != std::end(solver_flag_options)) {
            flags[flag - std::begin(solver_flag_options)] = Boolean(value, flag->name);
        } else if (name == damping_flag_name) {
            damping = Boolean(value, damping_flag_name);
            set_damping = true;
        } else if (name == damping_iterations_name) {
            damping_iterations = PositiveInteger(value, damping_iterations_name);
            set_damping = true;
        } else if (name == damping_omega_name) {
            damping_omega = Scalar(value, damping_omega_name);
            if (damping_omega <= 0 || damping_omega >= 1)
                BadArgument("newton_damping_min_omega must be strictly between zero and one");
            set_damping = true;
        } else {
            BadArgument("unknown SolverConfig option: " + std::string(name));
        }
    }

    std::lock_guard<std::mutex> guard(registry_mutex);
    int result = 0;
    for (std::size_t index = 0; index < scalars.size(); ++index)
        if (scalars[index] && solver_scalar_options[index].set(&result, *scalars[index]) > 0)
            BadArgument("could not set " + std::string(solver_scalar_options[index].name));
    for (std::size_t index = 0; index < flags.size(); ++index)
        if (flags[index] && solver_flag_options[index].set(&result, *flags[index]) > 0)
            BadArgument("could not set " + std::string(solver_flag_options[index].name));
    if (set_damping && RadSetNewtonDamping(&result, damping, damping_iterations, damping_omega) > 0)
        BadArgument("could not set Newton damping");
}

void RadiaGetSolverConfig(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "GetSolverConfig requires no arguments");
    const char* names[] = {
        "relax_param", "hantila_alpha", "hantila_relax", "keep_magnetization",
        "newton_method", "b_input_newton", "b_input_hantila",
        damping_flag_name, damping_iterations_name, damping_omega_name
    };
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateStructMatrix(1, 1, static_cast<int>(std::size(names)), names), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto& option : solver_scalar_options) {
        double value = 0;
        if (option.get(&value) > 0)
            BadArgument("could not read " + std::string(option.name));
        mxSetField(result.get(), 0, option.name, mxCreateDoubleScalar(value));
    }
    for (const auto& option : solver_flag_options) {
        int value = 0;
        if (option.get(&value) > 0)
            BadArgument("could not read " + std::string(option.name));
        mxSetField(result.get(), 0, option.name, mxCreateLogicalScalar(value != 0));
    }
    int damping = 0;
    int iterations = 0;
    double omega = 0;
    if (RadGetNewtonDampingStats(&damping, &iterations, &omega) > 0)
        BadArgument("could not read Newton damping");
    mxSetField(result.get(), 0, damping_flag_name, mxCreateLogicalScalar(damping != 0));
    mxSetField(result.get(), 0, damping_iterations_name, mxCreateDoubleScalar(iterations));
    mxSetField(result.get(), 0, damping_omega_name, mxCreateDoubleScalar(omega));
    out[0] = result.release();
}

void RadiaSolveStatistics(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "GetSolveStats requires no arguments");
    double values[20] = {};
    int count = 0;
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        if (RadGetSolveStats(values, &count) > 0 || count < 0 || count > 20)
            BadArgument("Radia returned invalid solve statistics");
    }
    const char* names[] = {
        "t_matrix_build", "t_linear_solve", "linear_iterations", "nonl_iterations",
        "taskmanager_enabled", "num_threads", "t_lu_decomp", "t_hmatrix_build",
        "t_moment_fieldgrad", "t_moment_system_build"
    };
    constexpr int indices[] = {0, 1, 2, 3, 4, 5, 6, 7, 10, 11};
    out[0] = mxCreateStructMatrix(1, 1, static_cast<int>(std::size(names)), names);
    for (int field = 0; field < static_cast<int>(std::size(indices)); ++field) {
        const int index = indices[field];
        auto* value = index < count
            ? (index == 4 ? mxCreateLogicalScalar(values[index] > 0.5) : mxCreateDoubleScalar(values[index]))
            : mxCreateDoubleMatrix(0, 0, mxREAL);
        mxSetFieldByNumber(out[0], 0, field, value);
    }
}

void RadiaObjectVolume(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjGeoVol requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    double volume = 0.;
    if (RadObjGeoVol(&volume, object.key) > 0)
        BadArgument("Radia could not compute the object volume");
    out[0] = mxCreateDoubleScalar(volume);
}

void RadiaObjectDegreesOfFreedom(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjDegFre requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    int count = 0;
    if (RadObjDegFre(&count, object.key) > 0)
        BadArgument("Radia could not compute the degree-of-freedom count");
    out[0] = mxCreateDoubleScalar(count);
}

void RadiaObjectScaleCurrent(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjScaleCur requires an object handle and a scale");
    const double scale = Scalar(in[2], "scale");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    if (RadObjScaleCur(object.key, scale) > 0)
        BadArgument("Radia could not scale the object current");
}

void RadiaObjectContainer(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCnt requires a uint64 array of object handles");
    const auto handles = HandleVector(in[1], "objects");
    std::vector<int> keys;
    keys.reserve(handles.size());
    const int count = MatrixDimension(handles.size(), "objects");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto handle : handles)
        keys.push_back(CheckedRadiaObject(handle).key);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    auto node = radia_object_registry.emplace(token, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    if (RadObjCnt(&key, keys.data(), count) > 0 || key <= 0) {
        radia_object_registry.erase(node);
        BadArgument("Radia could not construct the container");
    }
    node->second = {key, RadObjectRegistryEpoch(), token};
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

void RadiaObjectContainerAdd(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjAddToCnt requires a container handle and a uint64 array of object handles");
    const auto handles = HandleVector(in[2], "objects");
    const int count = MatrixDimension(handles.size(), "objects");
    std::vector<int> keys;
    keys.reserve(handles.size());
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    for (const auto handle : handles)
        keys.push_back(CheckedRadiaObject(handle).key);
    if (!RadObjCntCanAdd(container.key, keys.data(), count))
        BadArgument("ObjAddToCnt requires a Radia container and cannot create a membership cycle");
    if (RadObjAddToCnt(container.key, keys.data(), count) > 0)
        BadArgument("Radia could not add objects to the container");
}

void RadiaObjectContainerSize(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCntSize requires one container handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    const int size = RadObjCntBorrowMembers(container.key, nullptr, 0);
    if (size < 0)
        BadArgument("Radia could not inspect the container");
    out[0] = mxCreateDoubleScalar(size);
}

void RadiaObjectContainerMembers(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCntStuf requires one container handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    const int size = RadObjCntBorrowMembers(container.key, nullptr, 0);
    if (size < 0)
        BadArgument("Radia could not inspect the container");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateNumericMatrix(1, size, mxUINT64_CLASS, mxREAL), &mxDestroyArray);
    auto* tokens = mxGetUint64s(result.get());
    std::vector<int> aliases(static_cast<std::size_t>(size));
    int registered = 0;
    try {
        for (; registered < size; ++registered) {
            if (next_handle == 0)
                throw std::overflow_error("Native handle namespace exhausted");
            const auto token = next_handle++;
            radia_object_registry.emplace(token, RadiaObjectDependency{0, 0});
            tokens[registered] = token;
        }
        if (size != 0 && RadObjCntBorrowMembers(container.key, aliases.data(), size) != size)
            BadArgument("Radia could not borrow the container members");
    } catch (...) {
        for (int i = 0; i < registered; ++i)
            radia_object_registry.erase(tokens[i]);
        throw;
    }
    for (int i = 0; i < size; ++i) {
        radia_object_registry.at(tokens[i]) = {aliases[i], container.epoch, tokens[i], container.token};
        mexLock();
    }
    out[0] = result.release();
}

void RequireUnreferencedRadiaObject(RadiaObjectDependency object) {
    const auto check = [&](const auto& registry, const char* type) {
        for (const auto& entry : registry)
            for (const auto& dependency : entry.second->radia_dependencies)
                if (dependency.token == object.token)
                    BadArgument(std::string("Radia object is retained by ") + type + " handle "
                                + std::to_string(entry.first));
    };
    check(coefficient_registry, "NGSolve coefficient");
    check(linear_form_registry, "NGSolve linear form");
    check(bilinear_form_registry, "NGSolve bilinear form");
}

void DeleteRadiaObject(RadiaObjectDependency object) {
    int result = 0;
    if (RadUtiDel(&result, object.key) != 0)
        BadArgument("Radia could not delete object key " + std::to_string(object.key));
}

void RadiaObjectDelete(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "UtiDel requires one Radia object handle");
    const auto handle = Handle(in[1]);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(handle);
    RequireUnreferencedRadiaObject(object);
    for (const auto& entry : radia_object_registry)
        if (entry.second.borrowed_from == handle)
            BadArgument("Radia object is retained by borrowed handle " + std::to_string(entry.first));
    DeleteRadiaObject(object);
    radia_object_registry.erase(handle);
    mexUnlock();
}

void RadiaObjectDeleteAll(int nlhs, mxArray**, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 0, "UtiDelAll takes no arguments");
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto& entry : radia_object_registry)
        if (entry.second.epoch == RadObjectRegistryEpoch())
            RequireUnreferencedRadiaObject(entry.second);
    for (auto it = radia_object_registry.begin(); it != radia_object_registry.end();) {
        if (it->second.epoch == RadObjectRegistryEpoch())
            DeleteRadiaObject(it->second);
        it = radia_object_registry.erase(it);
        mexUnlock();
    }
}

void NGSolveRadiaFieldCreate(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 9, nlhs, 1,
        "handle = radia_mex('ngsolve.radia_field.create', object, field_type, "
        "origin, u_axis, v_axis, w_axis, precision, units)");
    std::optional<double> precision;
    if (!mxIsEmpty(prhs[7])) precision = Scalar(prhs[7], "precision");
    const auto token = Handle(prhs[1]);
    RadiaObjectDependency object;
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        object = CheckedRadiaObject(token);
    }
    auto field = std::make_shared<
        radia::ngsolve_bridge::RadiaFieldCoefficient>(
            object.key, Text(prhs[2], "field_type"),
            OptionalVector3(prhs[3], "origin"),
            OptionalVector3(prhs[4], "u_axis"),
            OptionalVector3(prhs[5], "v_axis"),
            OptionalVector3(prhs[6], "w_axis"), precision,
            Text(prhs[8], "units"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(field), {object}));
}

void NGSolveRadiaFieldInfo(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "info = radia_mex('ngsolve.radia_field.info', handle)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    const char* fields[] = {"radia_obj", "field_type", "use_transform",
                            "has_precision", "precision", "memoize"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "radia_obj",
               Uint64Output(CoefficientDependencies(Handle(prhs[1])).front().token));
    mxSetField(plhs[0], 0, "field_type",
               TextOutput(field->FieldType().c_str()));
    mxSetField(plhs[0], 0, "use_transform",
               mxCreateLogicalScalar(field->UsesTransform()));
    mxSetField(plhs[0], 0, "has_precision",
               mxCreateLogicalScalar(field->Precision().has_value()));
    mxSetField(plhs[0], 0, "precision", mxCreateDoubleScalar(
        field->Precision().value_or(std::numeric_limits<double>::quiet_NaN())));
    mxSetField(plhs[0], 0, "memoize", mxCreateLogicalScalar(field->Memoizes()));
}

void NGSolveRadiaFieldSetMemoize(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('ngsolve.radia_field.set_memoize', handle, enabled)");
    NGSolveRadiaField(Handle(prhs[1]))->SetMemoize(Boolean(prhs[2], "enabled"));
}

void NGSolveRadiaFieldPrepareCache(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('ngsolve.radia_field.prepare_cache', handle, points)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[2], rows, cols, "points");
    if (cols != 3)
        BadArgument("RadiaField cache points must have shape N-by-3");
    field->PrepareCache(points);
}

void NGSolveRadiaFieldClearCache(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
        "radia_mex('ngsolve.radia_field.clear_cache', handle)");
    NGSolveRadiaField(Handle(prhs[1]))->ClearCache();
}

void NGSolveRadiaFieldCacheStats(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "stats = radia_mex('ngsolve.radia_field.cache_stats', handle)");
    const auto stats = NGSolveRadiaField(Handle(prhs[1]))->CacheStats();
    const char* fields[] = {"enabled", "size", "hits", "misses", "hit_rate"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "enabled", mxCreateLogicalScalar(stats.enabled));
    mxSetField(plhs[0], 0, "size", mxCreateDoubleScalar(stats.size));
    mxSetField(plhs[0], 0, "hits", mxCreateDoubleScalar(stats.hits));
    mxSetField(plhs[0], 0, "misses", mxCreateDoubleScalar(stats.misses));
    mxSetField(plhs[0], 0, "hit_rate", mxCreateDoubleScalar(stats.hit_rate));
}

void NGSolveRadiaFieldAsVoxelCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "coefficient = radia_mex('ngsolve.radia_field.as_voxel_coefficient', "
        "field_handle, mesh_handle, resolution)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    const auto& mesh = Mesh(Handle(prhs[2]));
    if (mesh.mesh->GetDimension() != 3 || mesh.mesh->GetNV() == 0)
        BadArgument("RadiaField voxelization requires a nonempty 3D mesh");
    std::array<double, 3> lower{
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity()};
    std::array<double, 3> upper{
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity()};
    for (std::size_t vertex = 0; vertex < mesh.mesh->GetNV(); ++vertex) {
        const auto point = mesh.mesh->GetPoint<3>(vertex);
        for (int component = 0; component < 3; ++component) {
            lower[component] = std::min(lower[component], point[component]);
            upper[component] = std::max(upper[component], point[component]);
        }
    }
    double maximum_extent = 0.0;
    for (int component = 0; component < 3; ++component)
        maximum_extent = std::max(
            maximum_extent, upper[component] - lower[component]);
    if (!(maximum_extent > 0.0))
        BadArgument("RadiaField voxel mesh has a degenerate bounding box");
    const double margin = 0.01 * maximum_extent;
    for (int component = 0; component < 3; ++component) {
        lower[component] -= margin;
        upper[component] += margin;
    }
    auto voxel = field->AsVoxelCoefficient(
        lower, upper, PositiveInteger(prhs[3], "resolution"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(voxel)));
}

void NGSolveGridFunctionVector(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "values = radia_mex('ngsolve.grid_function.vector', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    const int multidim = std::max(1, holder.gridfunction->GetMultiDim());
    const auto prototype = holder.gridfunction->GetVectorPtr(0);
    const std::size_t rows = prototype->Size();
    if (prototype->IsComplex()) {
        std::vector<Complex> values(rows * static_cast<std::size_t>(multidim));
        for (int component = 0; component < multidim; ++component) {
            const auto vector = holder.gridfunction->GetVectorPtr(component);
            const auto data = vector->FVComplex();
            if (data.Size() != rows)
                BadArgument("NGSolve GridFunction component sizes differ");
            for (std::size_t row = 0; row < rows; ++row)
                values[row * static_cast<std::size_t>(multidim) +
                       static_cast<std::size_t>(component)] = data[row];
        }
        plhs[0] = ComplexMatrixOutput(values, rows,
                                      static_cast<std::size_t>(multidim));
    } else {
        std::vector<double> values(rows * static_cast<std::size_t>(multidim));
        for (int component = 0; component < multidim; ++component) {
            const auto vector = holder.gridfunction->GetVectorPtr(component);
            const auto data = vector->FVDouble();
            if (data.Size() != rows)
                BadArgument("NGSolve GridFunction component sizes differ");
            for (std::size_t row = 0; row < rows; ++row)
                values[row * static_cast<std::size_t>(multidim) +
                       static_cast<std::size_t>(component)] = data[row];
        }
        plhs[0] = RealMatrixOutput(values, rows,
                                   static_cast<std::size_t>(multidim));
    }
}

void SetNGSolveGridFunctionVector(NGSolveGridFunctionHandle& holder,
                                  const mxArray* value) {
    std::size_t rows = 0;
    std::size_t cols = 0;
    const auto values = ComplexMatrix(value, rows, cols, "values");
    const int multidim = std::max(1, holder.gridfunction->GetMultiDim());
    const auto prototype = holder.gridfunction->GetVectorPtr(0);
    const std::size_t dof_count = prototype->Size();
    if (multidim == 1) {
        if (values.size() != dof_count)
            BadArgument("values must contain exactly the GridFunction DoF count");
    } else if (rows != dof_count || cols != static_cast<std::size_t>(multidim)) {
        BadArgument("values must have shape [dof_count, multidim]");
    }
    if (!prototype->IsComplex()) {
        for (const auto& value_item : values)
            if (value_item.imag() != 0.0)
                BadArgument("complex values cannot be assigned to a real GridFunction");
        for (int component = 0; component < multidim; ++component) {
            auto target = holder.gridfunction->GetVectorPtr(component)->FVDouble();
            for (std::size_t row = 0; row < dof_count; ++row) {
                const std::size_t index = multidim == 1
                    ? row
                    : row * static_cast<std::size_t>(multidim) +
                      static_cast<std::size_t>(component);
                target[row] = values[index].real();
            }
        }
    } else {
        for (int component = 0; component < multidim; ++component) {
            auto target = holder.gridfunction->GetVectorPtr(component)->FVComplex();
            for (std::size_t row = 0; row < dof_count; ++row) {
                const std::size_t index = multidim == 1
                    ? row
                    : row * static_cast<std::size_t>(multidim) +
                      static_cast<std::size_t>(component);
                target[row] = values[index];
            }
        }
    }
}

void NGSolveGridFunctionCreate(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    if ((nrhs < 4 || nrhs > 7) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.create', "
            "vol_path, space, order [, nograds [, name [, complex]]])");
    const std::string path = VolPath(prhs[1]);
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const bool nograds = nrhs >= 5 ? Boolean(prhs[4], "nograds") : true;
    const std::string name = nrhs >= 6 ? Text(prhs[5], "name") : "gfu";
    const bool complex_space = nrhs >= 7 ? Boolean(prhs[6], "complex") : false;
    if (name.empty())
        BadArgument("name must not be empty");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    auto fespace = MakeNGSolveSpace(
        mesh, space_name, order, nograds, complex_space);
    fespace->Update();
    fespace->FinalizeUpdate();
    auto gridfunction = ngcomp::CreateGridFunction(
        fespace, name, ngcore::Flags());
    if (!gridfunction)
        BadArgument("NGSolve could not create the GridFunction");
    gridfunction->Update();
    auto holder = std::make_unique<NGSolveGridFunctionHandle>();
    holder->mesh = std::move(mesh);
    holder->fespace = std::move(fespace);
    holder->gridfunction = std::move(gridfunction);
    holder->space = space_name;
    holder->order = order;
    holder->nograds = nograds;
    plhs[0] = Uint64Output(RegisterGridFunction(std::move(holder)));
}

void NGSolveGridFunctionFromFESpace(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.from_fespace', "
            "fespace_handle [, name])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string name = nrhs == 3 ? Text(prhs[2], "name") : "gfu";
    if (name.empty())
        BadArgument("name must not be empty");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto gridfunction = ngcomp::CreateGridFunction(
        space_holder.fespace, name, ngcore::Flags());
    if (!gridfunction)
        BadArgument("NGSolve could not create the GridFunction");
    gridfunction->Update();
    auto holder = std::make_unique<NGSolveGridFunctionHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->gridfunction = std::move(gridfunction);
    holder->space = space_holder.space;
    holder->order = space_holder.order;
    holder->nograds = space_holder.nograds;
    plhs[0] = Uint64Output(RegisterGridFunction(std::move(holder)));
}

void NGSolveLinearFormCreate(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 5) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create', "
            "fespace_handle, source [, value [, label]])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string source_name = Lowercase(Text(prhs[2], "source"));
    const Complex source_value = nrhs >= 4
        ? ComplexScalar(prhs[3], "value")
        : Complex(1.0, 0.0);
    if (!space_holder.is_complex && source_value.imag() != 0.0)
        BadArgument("real NGSolve LinearForms do not accept a complex source value");
    const std::string label = nrhs == 5
        ? Text(prhs[4], "label")
        : "radia_matlab_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = source_name;
    holder->source_value = source_value;
    holder->label = label;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveLinearIntegrator(
                holder->space, source_name, holder->mesh->GetDimension(),
                source_value, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_persistent_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveLinearIntegrator(
                holder->space, source_name, holder->mesh->GetDimension(),
                source_value));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormCreateFromCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                            const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_coefficient_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = "coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveCoefficientLinearIntegrator(
                holder->fespace, coefficient, holder->mesh->GetDimension(), true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveCoefficientLinearIntegrator(
                holder->fespace, coefficient, holder->mesh->GetDimension()));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormCreateBoundaryFromCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create_boundary_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_boundary_coefficient_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = "boundary_coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientLinearIntegrator(
                holder->fespace, coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientLinearIntegrator(
                holder->fespace, coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve boundary LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormInfo(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.linear_form.info', handle)");
    const auto& holder = LinearForm(Handle(prhs[1]));
    const char* fields[] = {"space", "source", "label", "size",
                            "is_complex", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "source", TextOutput(holder.source_name.c_str()));
    mxSetField(plhs[0], 0, "label", TextOutput(holder.label.c_str()));
    mxSetField(plhs[0], 0, "size",
               mxCreateDoubleScalar(holder.vector->Size()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.vector->IsComplex()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveLinearFormVector(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.linear_form.vector', handle)");
    const auto& linear_form = LinearForm(Handle(prhs[1]));
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = linear_form.vector;
    holder->parent_linear_form = linear_form.form;
    holder->is_view = true;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveGridFunctionInfo(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.grid_function.info', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    const auto vector = holder.gridfunction->GetVectorPtr(0);
    const char* fields[] = {"name", "space", "order", "nograds",
                            "dimension", "vertices", "elements",
                            "dof_count", "multidim", "is_complex",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 11, fields);
    mxSetField(plhs[0], 0, "name",
               TextOutput(holder.gridfunction->GetName().c_str()));
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(holder.order));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(holder.nograds));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(static_cast<double>(vector->Size())));
    mxSetField(plhs[0], 0, "multidim",
               mxCreateDoubleScalar(std::max(1, holder.gridfunction->GetMultiDim())));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(vector->IsComplex()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveGridFunctionSetVector(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.grid_function.set_vector', handle, values)");
    auto& holder = GridFunction(Handle(prhs[1]));
    SetNGSolveGridFunctionVector(holder, prhs[2]);
}

void NGSolveGridFunctionInterpolate(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.grid_function.interpolate', gridfunction, coefficient)");
    auto& holder = GridFunction(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_gridfunction_interpolate");
    ngcomp::SetValues(coefficient, *holder.gridfunction, ngfem::VOL, nullptr,
                      local_heap);
}

void NGSolveGridFunctionAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.grid_function.as_coefficient', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    auto coefficient = std::make_shared<ngcomp::GridFunctionCoefficientFunction>(
        holder.gridfunction);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveGridFunctionVectorHandle(int nlhs, mxArray* plhs[], int nrhs,
                                     const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.vector_handle', "
            "gridfunction [, component])");
    const auto& gridfunction = GridFunction(Handle(prhs[1]));
    const int multidim = std::max(1, gridfunction.gridfunction->GetMultiDim());
    const int component = nrhs == 3
        ? PositiveInteger(prhs[2], "component") - 1
        : 0;
    if (component >= multidim)
        BadArgument("component must be between 1 and the GridFunction multidim count");
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = gridfunction.gridfunction->GetVectorPtr(component);
    holder->parent_gridfunction = gridfunction.gridfunction;
    holder->component = component;
    holder->is_view = true;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveVectorInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.vector.info', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    const char* fields[] = {"size", "is_complex", "is_view", "component",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "size",
               mxCreateDoubleScalar(static_cast<double>(holder.vector->Size())));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.vector->IsComplex()));
    mxSetField(plhs[0], 0, "is_view",
               mxCreateLogicalScalar(holder.is_view));
    mxSetField(plhs[0], 0, "component",
               mxCreateDoubleScalar(holder.is_view
                   ? static_cast<double>(holder.component + 1)
                   : 0.0));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveVectorCopy(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.vector.copy', handle)");
    const auto& source = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto copy = source.vector->CreateVector();
    std::shared_ptr<ngla::BaseVector> copied = std::move(copy);
    copied->Set(1.0, *source.vector);
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = std::move(copied);
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveVectorSetZero(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('ngsolve.vector.set_zero', handle)");
    auto& holder = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    holder.vector->SetZero();
}

void NGSolveVectorScale(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.vector.scale', scalar, handle)");
    const Complex scalar = ComplexScalar(prhs[1], "scalar");
    auto& holder = Vector(Handle(prhs[2]));
    if (!holder.vector->IsComplex() && scalar.imag() != 0.0)
        BadArgument("a real NGSolve vector cannot be scaled by a complex scalar");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (holder.vector->IsComplex())
        holder.vector->Scale(scalar);
    else
        holder.vector->Scale(scalar.real());
}

void NGSolveVectorAxpy(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 0,
               "radia_mex('ngsolve.vector.axpy', alpha, y, x)");
    const Complex alpha = ComplexScalar(prhs[1], "alpha");
    auto& y = Vector(Handle(prhs[2]));
    const auto& x = Vector(Handle(prhs[3]));
    if (y.vector->Size() != x.vector->Size())
        BadArgument("NGSolve vector sizes must match for axpy");
    if (y.vector->IsComplex() != x.vector->IsComplex())
        BadArgument("NGSolve vector scalar types must match for axpy");
    if (!y.vector->IsComplex() && alpha.imag() != 0.0)
        BadArgument("a real NGSolve vector cannot use a complex axpy scalar");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (y.vector->IsComplex())
        y.vector->Add(alpha, *x.vector);
    else
        y.vector->Add(alpha.real(), *x.vector);
}

void NGSolveVectorDot(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: value = radia_mex('ngsolve.vector.dot', left, right "
            "[, conjugate])");
    const auto& left = Vector(Handle(prhs[1]));
    const auto& right = Vector(Handle(prhs[2]));
    if (left.vector->Size() != right.vector->Size())
        BadArgument("NGSolve vector sizes must match for dot");
    if (left.vector->IsComplex() != right.vector->IsComplex())
        BadArgument("NGSolve vector scalar types must match for dot");
    const bool conjugate = nrhs == 4 ? Boolean(prhs[3], "conjugate") : false;
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (left.vector->IsComplex())
        plhs[0] = ComplexScalarOutput(
            left.vector->InnerProductC(*right.vector, conjugate));
    else
        plhs[0] = mxCreateDoubleScalar(
            left.vector->InnerProductD(*right.vector));
}

void NGSolveVectorNorm(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "value = radia_mex('ngsolve.vector.norm', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    plhs[0] = mxCreateDoubleScalar(holder.vector->L2Norm());
}

void NGSolveVectorValues(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "values = radia_mex('ngsolve.vector.values', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    const std::size_t size = holder.vector->Size();
    if (holder.vector->IsComplex()) {
        const auto data = holder.vector->FVComplex();
        std::vector<Complex> values(size);
        for (std::size_t i = 0; i < size; ++i)
            values[i] = data[i];
        plhs[0] = ComplexMatrixOutput(values, size, 1);
    } else {
        const auto data = holder.vector->FVDouble();
        std::vector<double> values(size);
        for (std::size_t i = 0; i < size; ++i)
            values[i] = data[i];
        plhs[0] = RealColumn(values);
    }
}

void NGSolveVectorSetValues(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.vector.set_values', handle, values)");
    auto& holder = Vector(Handle(prhs[1]));
    std::size_t rows = 0;
    std::size_t cols = 0;
    const auto values = ComplexMatrix(prhs[2], rows, cols, "values");
    if (values.size() != holder.vector->Size())
        BadArgument("values must contain exactly the NGSolve vector size");
    if (!holder.vector->IsComplex()) {
        for (const auto& value : values)
            if (value.imag() != 0.0)
                BadArgument("complex values cannot be assigned to a real NGSolve vector");
        auto data = holder.vector->FVDouble();
        for (std::size_t i = 0; i < values.size(); ++i)
            data[i] = values[i].real();
    } else {
        auto data = holder.vector->FVComplex();
        for (std::size_t i = 0; i < values.size(); ++i)
            data[i] = values[i];
    }
}

std::uint64_t RegisterChargeGram(std::unique_ptr<ChargeGramHandle> gram) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    charge_gram_registry.emplace(handle, std::move(gram));
    mexLock();
    return handle;
}

ChargeGramHandle& ChargeGram(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = charge_gram_registry.find(handle);
    if (found == charge_gram_registry.end())
        BadArgument("invalid or stale HACApK charge-Gram handle");
    return *found->second;
}

void ChargeGramDestroy(int nlhs, mxArray**, int nrhs, const mxArray** prhs) {
    CheckArity(nrhs, 2, nlhs, 0, "hacapk.charge_gram.destroy requires one handle");
    DestroyRegistered(charge_gram_registry, Handle(prhs[1]),
                      "invalid or stale HACApK charge-Gram handle");
}

HACApKBoundaryHandle& HACApKBoundary(std::uint64_t token, bool peec) {
    const auto found = hacapk_boundary_registry.find(token);
    if (found == hacapk_boundary_registry.end() || found->second->peec != peec)
        BadArgument("invalid, stale or wrong-family HACApK handle");
    return *found->second;
}

template <bool PEEC>
void HACApKBoundaryCreate(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, PEEC ? 7 : 3, nlhs, 1, "invalid HACApK constructor arguments");
    std::size_t rows = 0, columns = 0, other_rows = 0, other_columns = 0;
    auto coordinates = RealMatrix(in[1], rows, columns, "coordinates");
    auto entries = RealMatrix(in[2], other_rows, other_columns,
                              PEEC ? "directions" : "entries");
    if (rows == 0 || rows > INT_MAX || columns != 3 || other_rows != rows
        || other_columns != (PEEC ? 3 : rows) || !AllFinite(coordinates) || !AllFinite(entries))
        BadArgument("HACApK geometry and entries must have finite values and matching dimensions");
    auto holder = std::make_unique<HACApKBoundaryHandle>();
    holder->peec = PEEC;
    if constexpr (PEEC) {
        const auto lengths = FixedRealVector(in[3], rows, "lengths");
        const auto widths = FixedRealVector(in[4], rows, "widths");
        const auto heights = FixedRealVector(in[5], rows, "heights");
        const auto sigmas = FixedRealVector(in[6], rows, "conductivities");
        if (!AllFinite(lengths) || !AllFinite(widths) || !AllFinite(heights) || !AllFinite(sigmas))
            BadArgument("PEEC dimensions and conductivities must be finite");
        holder->builder = std::make_unique<radia::PEECMatrixBuilder>();
        for (std::size_t row = 0; row < rows; ++row) {
            const auto offset = 3 * row;
            const double direction_norm = std::hypot(entries[offset], entries[offset + 1], entries[offset + 2]);
            const TVector3d direction(entries[offset], entries[offset + 1], entries[offset + 2]);
            if (lengths[row] <= 0 || widths[row] <= 0 || heights[row] <= 0 || sigmas[row] <= 0
                || !std::isfinite(direction_norm) || direction_norm == 0)
                BadArgument("PEEC requires positive dimensions and conductivity and nonzero directions");
            holder->builder->AddSegment(radia::PEECSegment(
                TVector3d(coordinates[offset], coordinates[offset + 1], coordinates[offset + 2]),
                direction, lengths[row], widths[row], heights[row], sigmas[row]));
        }
        holder->manager = std::make_unique<RadHACApKPEECManager>(*holder->builder);
    } else {
        holder->coordinates = std::move(coordinates);
        holder->entries = std::move(entries);
        holder->manager = std::make_unique<RadHACApKBEMManager>(
            holder->coordinates.data(), holder->entries.data(), static_cast<int>(rows));
    }
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    hacapk_boundary_registry.emplace(token, std::move(holder));
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

template <bool PEEC>
void HACApKBoundaryDestroy(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "HACApK destroy requires a handle");
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        const auto token = Handle(in[1]);
        HACApKBoundary(token, PEEC);
        hacapk_boundary_registry.erase(token);
    }
    mexUnlock();
}

template <bool PEEC>
void HACApKBoundaryBuild(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 7, nlhs, 1, "HACApK build requires a handle and five build options");
    auto params = PEEC ? RadHACApKPEECDefaultParams() : RadHACApKBEMDefaultParams();
    const double eps = Scalar(in[2], "aca_eps");
    const int leaf = IntegerScalar(in[3], "leaf_size");
    const double eta = Scalar(in[4], "eta");
    const int rank = IntegerScalar(in[5], "max_rank");
    params.print_level = IntegerScalar(in[6], "print_level");
    if (eps > 0) params.aca_eps = eps;
    if (leaf > 0) params.leaf_size = leaf;
    if (eta > 0) params.eta = eta;
    if (rank > 0) params.max_rank = rank;
    std::lock_guard<std::mutex> guard(registry_mutex);
    out[0] = mxCreateLogicalScalar(HACApKBoundary(Handle(in[1]), PEEC).manager->BuildHMatrix(params));
}

template <bool PEEC>
void HACApKBoundaryMatVec(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "HACApK matvec requires a handle and vector");
    const auto x = RealVector(in[2], "x");
    std::lock_guard<std::mutex> guard(registry_mutex);
    auto& manager = *HACApKBoundary(Handle(in[1]), PEEC).manager;
    if (!manager.IsValid() || manager.GetNDOF() <= 0
        || x.size() != static_cast<std::size_t>(manager.GetNDOF()) || !AllFinite(x))
        BadArgument("HACApK matvec requires a built operator and one finite value per DOF");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(x.size(), 1, mxREAL), &mxDestroyArray);
    manager.MatVecInto(x, mxGetDoubles(result.get()), x.size());
    out[0] = result.release();
}

void ChargeGramCreateMonopole(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_monopole', "
        "centroids, measures, self_energy)");
    std::size_t rows = 0, cols = 0;
    auto centroids = RealMatrix(prhs[1], rows, cols, "centroids");
    auto measures = RealVector(prhs[2], "measures");
    auto self_energy = RealVector(prhs[3], "self_energy");
    if (rows == 0 || rows > INT_MAX || cols != 3 || measures.size() != rows ||
        self_energy.size() != rows)
        BadArgument("centroids must be N-by-3 and measures/self_energy must have N entries");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(rows);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(centroids), std::move(measures), std::move(self_energy));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramBuild(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "ok = radia_mex('hacapk.charge_gram.build', handle, aca_eps, "
        "leaf_size, eta, max_rank, print_level)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    RadHACApKParams params;
    const double aca_eps = Scalar(prhs[2], "aca_eps");
    const int leaf_size = IntegerScalar(prhs[3], "leaf_size");
    const double eta = Scalar(prhs[4], "eta");
    const int max_rank = IntegerScalar(prhs[5], "max_rank");
    params.print_level = IntegerScalar(prhs[6], "print_level");
    if (aca_eps > 0.0) params.aca_eps = aca_eps;
    if (leaf_size > 0) params.leaf_size = leaf_size;
    if (eta > 0.0) params.eta = eta;
    if (max_rank > 0) params.max_rank = max_rank;
    plhs[0] = mxCreateLogicalScalar(holder.manager->BuildHMatrix(params));
}

void ChargeGramMatVec(int nlhs, mxArray* plhs[],
                      int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram.<matvec>', handle, x)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto x = RealVector(prhs[2], "x");
    const int n = holder.n_dof;
    if (!holder.manager->IsValid())
        BadArgument("charge-Gram matvec requires build() first");
    if (n <= 0 || x.size() != static_cast<std::size_t>(n))
        BadArgument("x must have one entry per charge degree of freedom after build");
    const auto size = static_cast<std::size_t>(n);
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> y(
        mxCreateDoubleMatrix(size, 1, mxREAL), &mxDestroyArray);
    // All three charge-Gram applies share this symmetric kernel.
    holder.manager->MatVecSym(x, mxGetDoubles(y.get()), size);
    plhs[0] = y.release();
}

void ChargeGramEntry(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "value = radia_mex('hacapk.charge_gram.entry', handle, i, j)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int n = holder.n_dof;
    const int i = PositiveInteger(prhs[2], "i");
    const int j = PositiveInteger(prhs[3], "j");
    if (i > n || j > n)
        BadArgument("charge entry indices are out of range");
    plhs[0] = mxCreateDoubleScalar(
        holder.manager->GetInteractionMatrixElement(i - 1, j - 1));
}

mxArray* HACApKInfo(const RadHACApKBase& manager, int n_dof) {
    const auto& stats = manager.GetStats();
    const char* fields[] = {
        "n_dof", "valid", "n_lowrank", "n_dense", "max_rank", "n_leaves",
        "compression", "build_time", "memory_mb", "dense_memory_mb"};
    mxArray* result = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(result, 0, "n_dof", mxCreateDoubleScalar(n_dof));
    mxSetField(result, 0, "valid", mxCreateLogicalScalar(manager.IsValid()));
    mxSetField(result, 0, "n_lowrank", mxCreateDoubleScalar(stats.n_lowrank));
    mxSetField(result, 0, "n_dense", mxCreateDoubleScalar(stats.n_dense));
    mxSetField(result, 0, "max_rank", mxCreateDoubleScalar(stats.max_rank));
    mxSetField(result, 0, "n_leaves", mxCreateDoubleScalar(stats.n_leaves));
    mxSetField(result, 0, "compression", mxCreateDoubleScalar(stats.compression));
    mxSetField(result, 0, "build_time", mxCreateDoubleScalar(stats.build_time));
    mxSetField(result, 0, "memory_mb", mxCreateDoubleScalar(stats.memory_mb));
    mxSetField(result, 0, "dense_memory_mb",
               mxCreateDoubleScalar(stats.dense_memory_mb));
    return result;
}

void ChargeGramInfo(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "HACApK charge-Gram info requires a handle");
    const auto& holder = ChargeGram(Handle(in[1]));
    out[0] = HACApKInfo(*holder.manager, holder.n_dof);
}

template <bool PEEC>
void HACApKBoundaryInfo(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "HACApK info requires a handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto& manager = *HACApKBoundary(Handle(in[1]), PEEC).manager;
    out[0] = HACApKInfo(manager, manager.GetNDOF());
}

void ChargeGramCreateSampled(const std::string& command, int nlhs,
                             mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    const bool planar = command == "hacapk.charge_gram.create_sampled_planar_log";
    CheckArity(nrhs, planar ? 5 : 4, nlhs, 1,
        planar
            ? "handle = radia_mex('hacapk.charge_gram.create_sampled_planar_log', points, weights, kernel_epsilon, reference_length)"
            : "handle = radia_mex('hacapk.charge_gram.create_sampled_laplace', points, weights, kernel_epsilon)");
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[1], rows, cols, "points");
    auto weights = RealVector(prhs[2], "weights");
    if (rows == 0 || rows > INT_MAX || cols != 3 || weights.size() != rows)
        BadArgument("points must be N-by-3 and weights must have N entries");
    const double kernel_epsilon = Scalar(prhs[3], "kernel_epsilon");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(rows);
    if (planar) {
        holder->manager = std::make_shared<RadHACApKChargeGram>(
            std::move(points), std::move(weights), kernel_epsilon,
            Scalar(prhs[4], "reference_length"));
    } else {
        holder->manager = std::make_shared<RadHACApKChargeGram>(
            std::move(points), std::move(weights), kernel_epsilon);
    }
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramSetImageRotations(int nlhs, mxArray*[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('hacapk.charge_gram.set_image_rotations', handle, angles_rad)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->SetImageRotations(
        RealVector(prhs[2], "image_rot_angle"));
}

mxArray* PairStructOutput(const std::vector<std::pair<std::string, double>>& values) {
    std::vector<const char*> fields;
    fields.reserve(values.size());
    for (const auto& item : values) fields.push_back(item.first.c_str());
    mxArray* result = mxCreateStructMatrix(1, 1, fields.size(), fields.data());
    for (const auto& item : values)
        mxSetField(result, 0, item.first.c_str(), mxCreateDoubleScalar(item.second));
    return result;
}

void ChargeGramStats(int nlhs, mxArray* plhs[], int nrhs,
                     const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hacapk.charge_gram.stats', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto& stats = holder.manager->GetStats();
    std::vector<std::pair<std::string, double>> values = {
        {"n_dof", static_cast<double>(stats.n_dof)},
        {"n_leaves", static_cast<double>(stats.n_leaves)},
        {"n_lowrank", static_cast<double>(stats.n_lowrank)},
        {"n_dense", static_cast<double>(stats.n_dense)},
        {"max_rank", static_cast<double>(stats.max_rank)},
        {"compression", stats.compression}, {"build_time", stats.build_time},
        {"memory_mb", stats.memory_mb}, {"dense_memory_mb", stats.dense_memory_mb}};
    const auto cache = holder.manager->HexCacheStats();
    values.insert(values.end(), cache.begin(), cache.end());
    plhs[0] = PairStructOutput(values);
}

void ChargeGramConfigureChargeMap(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_charge_map', handle, B_indptr, B_indices, B_data, n_face)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->ConfigureChargeMap(
        IntegerVector(prhs[2], "B_indptr"), IntegerVector(prhs[3], "B_indices"),
        RealVector(prhs[4], "B_data"), NonnegativeInteger(prhs[5], "n_face"));
}

void ChargeGramConfigureVectorChargeMap(int nlhs, mxArray* plhs[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_vector_charge_map', handle, B_indptr, B_indices, B_data, n_face, n_components)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->ConfigureVectorChargeMap(
        IntegerVector(prhs[2], "B_indptr"), IntegerVector(prhs[3], "B_indices"),
        RealVector(prhs[4], "B_data"), NonnegativeInteger(prhs[5], "n_face"),
        PositiveInteger(prhs[6], "n_components"));
}

void ChargeGramConfigureMass(const std::string& command, int nlhs,
                             mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_<mass>', handle, rows, cols, values, n_face)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto rows = IntegerVector(prhs[2], "mI");
    auto cols = IntegerVector(prhs[3], "mJ");
    auto values = RealVector(prhs[4], "mV");
    if (rows.size() != cols.size() || rows.size() != values.size())
        BadArgument("COO rows, cols, and values must have the same length");
    const int n_face = NonnegativeInteger(prhs[5], "n_face");
    if (command == "hacapk.charge_gram.configure_mass_matrix")
        holder.manager->ConfigureMassMatrix(std::move(rows), std::move(cols),
                                            std::move(values), n_face);
    else
        holder.manager->ConfigureGeometryMassMatrix(std::move(rows), std::move(cols),
                                                    std::move(values), n_face);
}

void ChargeGramConfigureMassNGSolve(const std::string& command, int nlhs,
                                    mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('hacapk.charge_gram.configure_<mass>_ngsolve', charge_handle, matrix_handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const auto& matrix = Matrix(Handle(prhs[2]));
    auto mass = ExtractNGSolveScalarSparse(matrix.matrix, command.c_str());
    if (command == "hacapk.charge_gram.configure_mass_matrix_ngsolve")
        holder.manager->ConfigureMassMatrix(
            std::move(mass.rows), std::move(mass.cols),
            std::move(mass.values), mass.size);
    else
        holder.manager->ConfigureGeometryMassMatrix(
            std::move(mass.rows), std::move(mass.cols),
            std::move(mass.values), mass.size);
}

void ChargeGramRestoreGeometryMassMatrix(int nlhs, mxArray* plhs[], int nrhs,
                                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "changed = radia_mex('hacapk.charge_gram.restore_geometry_mass_matrix', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    plhs[0] = mxCreateLogicalScalar(holder.manager->RestoreGeometryMassMatrix());
}

void ChargeGramSetConfiguredConstraints(int nlhs, mxArray*[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 0,
        "radia_mex('hacapk.charge_gram.set_configured_constraints', "
        "handle, dofs, preserve_existing)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    holder.manager->SetConfiguredConstraints(
        IntegerVector(prhs[2], "dofs"),
        Boolean(prhs[3], "preserve_existing"));
}

void ChargeGramOperatorInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('hacapk.charge_gram.operator_info', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"operator_configured", "charge_map_configured",
                            "mass_matrix_configured", "geometry_mass_configured",
                            "n_face", "constraint_count"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "operator_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredChargeMap() &&
                                     holder.manager->HasConfiguredMassMatrix() &&
                                     holder.manager->HasConfiguredGeometryMassMatrix()));
    mxSetField(plhs[0], 0, "charge_map_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredChargeMap()));
    mxSetField(plhs[0], 0, "mass_matrix_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredMassMatrix()));
    mxSetField(plhs[0], 0, "geometry_mass_configured",
               mxCreateLogicalScalar(holder.manager->HasConfiguredGeometryMassMatrix()));
    mxSetField(plhs[0], 0, "n_face",
               mxCreateDoubleScalar(holder.manager->ConfiguredNFace()));
    mxSetField(plhs[0], 0, "constraint_count",
               mxCreateDoubleScalar(holder.manager->ConfiguredConstraintCount()));
}

void ChargeGramConfiguredActiveHMatrixStats(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: stats = radia_mex('hacapk.charge_gram."
            "configured_active_hmatrix_stats', handle [, component])");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int component = nrhs == 3
        ? PositiveInteger(prhs[2], "component") - 1
        : 0;
    const auto values = holder.manager->ConfiguredActiveHMatrixStats(component);
    plhs[0] = PairStructOutput({
        {"active_charges", static_cast<double>(values[0])},
        {"total_charges", static_cast<double>(values[1])},
        {"active_upper_leaves", static_cast<double>(values[2])},
        {"total_upper_leaves", static_cast<double>(values[3])},
    });
}

void ChargeGramDemagMatrix(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.demag_matrix', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto matrix = std::make_shared<radia::ngsolve_bridge::HDivDemagMatrix>(
        holder.manager);
    plhs[0] = Uint64Output(RegisterMatrix(MakeNGSolveMatrixHandle(
        std::move(matrix), nullptr, "hdiv_demag_matrix")));
}

void ChargeGramConfiguredApply(const std::string& command, int nlhs,
                               mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (command == "hacapk.charge_gram.demag_apply") {
        if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
            BadArgument("usage: y = radia_mex('hacapk.charge_gram.demag_apply', handle, x, symmetric)");
    } else {
        CheckArity(nrhs, 3, nlhs, 1,
                   "y = radia_mex('hacapk.charge_gram.<configured_apply>', handle, x)");
    }
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int n = holder.manager->ConfiguredNFace();
    auto x = RealVector(prhs[2], "x");
    if (n < 0 || x.size() != static_cast<std::size_t>(n))
        BadArgument("x must have one entry per configured face degree of freedom");
    std::vector<double> y(static_cast<std::size_t>(n), 0.0);
    if (command == "hacapk.charge_gram.demag_apply") {
        const bool symmetric = nrhs == 4 ? Boolean(prhs[3], "symmetric") : true;
        holder.manager->ApplyConfiguredDemag(x.data(), y.data(), symmetric);
    } else if (command == "hacapk.charge_gram.geometry_mass_apply") {
        holder.manager->ApplyConfiguredGeometryMass(x.data(), y.data());
    } else {
        y = holder.manager->ApplyConfiguredMassRiesz(x);
    }
    plhs[0] = RealColumn(y);
}

void ChargeGramLinearMaterialApply(const std::string& command, int nlhs,
                                   mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram."
        "apply_configured_linear_material_operator[_many]', handle, "
        "inv_chi, x, respect_constraints)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    const bool respect_constraints = Boolean(prhs[4], "respect_constraints");
    if (command ==
        "hacapk.charge_gram.apply_configured_linear_material_operator") {
        auto x = RealVector(prhs[3], "x");
        auto y = holder.manager->ApplyConfiguredLinearMaterialOperator(
            inv_chi, x, respect_constraints);
        plhs[0] = RealColumn(y);
        return;
    }
    std::size_t nrhs_value = 0, n_face = 0;
    auto x = RealMatrix(prhs[3], nrhs_value, n_face, "x");
    if (nrhs_value == 0 ||
        n_face != static_cast<std::size_t>(holder.manager->ConfiguredNFace()))
        BadArgument("x must have shape n_rhs-by-configured_n_face");
    if (nrhs_value >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the right-hand-side count exceeds the native integer range");
    auto y = holder.manager->ApplyConfiguredLinearMaterialOperatorMany(
        inv_chi, x, static_cast<int>(nrhs_value), respect_constraints);
    plhs[0] = RealMatrixOutput(y, nrhs_value, n_face);
}

void ChargeGramConfiguredLinearMaterialElementBlocks(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "configured_linear_material_element_blocks', handle, inv_chi, "
        "candidate_dofs, block_offsets)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[4], "block_offsets");
    plhs[0] = RealColumn(
        holder.manager->ConfiguredLinearMaterialElementBlocks(
            inv_chi, candidate_dofs, block_offsets));
}

void ChargeGramConfiguredLinearMaterialCandidateClusters(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "configured_linear_material_candidate_clusters', handle, "
        "candidate_dofs, block_offsets, requested_clusters)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto candidate_dofs = IntegerVector(prhs[2], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[3], "block_offsets");
    const int requested_clusters =
        PositiveInteger(prhs[4], "requested_clusters");
    int n_cluster = 0;
    auto labels = holder.manager->ConfiguredLinearMaterialCandidateClusters(
        candidate_dofs, block_offsets, requested_clusters, n_cluster);
    const char* fields[] = {"labels", "n_cluster"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "labels", Int32Column(labels));
    mxSetField(plhs[0], 0, "n_cluster", mxCreateDoubleScalar(n_cluster));
}

void ChargeGramReduceConfiguredCandidateSchur(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 12, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "reduce_configured_candidate_schur', handle, inv_chi, "
        "candidate_dofs, rhs, state, response_matrix, adjoints, tol, "
        "maxit, solve_batch_size, mass_riesz)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto rhs = RealVector(prhs[4], "rhs");
    auto state = RealVector(prhs[5], "state");
    std::size_t n_response = 0, response_cols = 0;
    auto response = RealMatrix(
        prhs[6], n_response, response_cols, "response_matrix");
    std::size_t adjoint_rows = 0, adjoint_cols = 0;
    auto adjoints = RealMatrix(
        prhs[7], adjoint_rows, adjoint_cols, "adjoints");
    const int n_face = holder.manager->ConfiguredNFace();
    if (n_response == 0 || response_cols != static_cast<std::size_t>(n_face) ||
        adjoint_rows != n_response || adjoint_cols != response_cols)
        BadArgument(
            "response_matrix and adjoints must share shape n_response-by-configured_n_face");
    if (n_response >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the response count exceeds the native integer range");
    const double tol = Scalar(prhs[8], "tol");
    const int maxit = PositiveInteger(prhs[9], "maxit");
    const int solve_batch_size = PositiveInteger(prhs[10], "solve_batch_size");
    const bool mass_riesz = Boolean(prhs[11], "mass_riesz");
    auto reduced = holder.manager->ReduceConfiguredCandidateSchur(
        inv_chi, candidate_dofs, rhs, state, response, adjoints,
        static_cast<int>(n_response), tol, maxit, solve_batch_size,
        mass_riesz);
    const char* fields[] = {"schur", "rhs", "response", "iters",
                            "operator_s", "solve_s", "contraction_s"};
    plhs[0] = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(plhs[0], 0, "schur",
        RealMatrixOutput(reduced.schur, reduced.n_candidate,
                         reduced.n_candidate));
    mxSetField(plhs[0], 0, "rhs", RealColumn(reduced.rhs));
    mxSetField(plhs[0], 0, "response",
        RealMatrixOutput(reduced.response, reduced.n_response,
                         reduced.n_candidate));
    const std::vector<double> iterations(
        reduced.iterations.begin(), reduced.iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iterations));
    mxSetField(plhs[0], 0, "operator_s",
               mxCreateDoubleScalar(reduced.operator_s));
    mxSetField(plhs[0], 0, "solve_s",
               mxCreateDoubleScalar(reduced.solve_s));
    mxSetField(plhs[0], 0, "contraction_s",
               mxCreateDoubleScalar(reduced.contraction_s));
}

void ChargeGramReduceConfiguredCandidateDirectionalSchur(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 14, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "reduce_configured_candidate_directional_schur', handle, inv_chi, "
        "candidate_dofs, block_offsets, directions, rhs, state, "
        "response_matrix, adjoints, tol, maxit, solve_batch_size, mass_riesz)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto candidate_dofs = IntegerVector(prhs[3], "candidate_dofs");
    auto block_offsets = IntegerVector(prhs[4], "block_offsets");
    auto directions = RealVector(prhs[5], "directions");
    auto rhs = RealVector(prhs[6], "rhs");
    auto state = RealVector(prhs[7], "state");
    std::size_t n_response = 0, response_cols = 0;
    auto response = RealMatrix(
        prhs[8], n_response, response_cols, "response_matrix");
    std::size_t adjoint_rows = 0, adjoint_cols = 0;
    auto adjoints = RealMatrix(
        prhs[9], adjoint_rows, adjoint_cols, "adjoints");
    const int n_face = holder.manager->ConfiguredNFace();
    if (n_response == 0 || response_cols != static_cast<std::size_t>(n_face) ||
        adjoint_rows != n_response || adjoint_cols != response_cols)
        BadArgument(
            "response_matrix and adjoints must share shape n_response-by-configured_n_face");
    if (n_response >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the response count exceeds the native integer range");
    const double tol = Scalar(prhs[10], "tol");
    const int maxit = PositiveInteger(prhs[11], "maxit");
    const int solve_batch_size = PositiveInteger(prhs[12], "solve_batch_size");
    const bool mass_riesz = Boolean(prhs[13], "mass_riesz");
    auto reduced = holder.manager->ReduceConfiguredCandidateDirectionalSchur(
        inv_chi, candidate_dofs, block_offsets, directions, rhs, state,
        response, adjoints, static_cast<int>(n_response), tol, maxit,
        solve_batch_size, mass_riesz);
    const char* fields[] = {
        "schur", "rhs", "response", "iters", "coupling_mode_iters",
        "coupling_rank", "coupling_relative_truncation_error", "operator_s",
        "solve_s", "contraction_s"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "schur",
        RealMatrixOutput(reduced.schur, reduced.n_candidate,
                         reduced.n_candidate));
    mxSetField(plhs[0], 0, "rhs", RealColumn(reduced.rhs));
    mxSetField(plhs[0], 0, "response",
        RealMatrixOutput(reduced.response, reduced.n_response,
                         reduced.n_candidate));
    const std::vector<double> iterations(
        reduced.iterations.begin(), reduced.iterations.end());
    const std::vector<double> coupling_iterations(
        reduced.coupling_mode_iterations.begin(),
        reduced.coupling_mode_iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iterations));
    mxSetField(plhs[0], 0, "coupling_mode_iters",
               RealColumn(coupling_iterations));
    mxSetField(plhs[0], 0, "coupling_rank",
               mxCreateDoubleScalar(reduced.coupling_rank));
    mxSetField(plhs[0], 0, "coupling_relative_truncation_error",
               mxCreateDoubleScalar(
                   reduced.coupling_relative_truncation_error));
    mxSetField(plhs[0], 0, "operator_s",
               mxCreateDoubleScalar(reduced.operator_s));
    mxSetField(plhs[0], 0, "solve_s",
               mxCreateDoubleScalar(reduced.solve_s));
    mxSetField(plhs[0], 0, "contraction_s",
               mxCreateDoubleScalar(reduced.contraction_s));
}

void ChargeGramSolveConfigured(const std::string& command, int nlhs,
                               mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nlhs != 1 || nrhs < 4 || nrhs > 8)
        BadArgument("usage: result = radia_mex('hacapk.charge_gram.solve_configured_linear_material[_auto_prec]', handle, inv_chi, rhs, tol, maxit, symmetric, x0)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    auto rhs = RealVector(prhs[3], "rhs");
    const double tol = nrhs >= 5 ? Scalar(prhs[4], "tol") : 1.0e-8;
    const int maxit = nrhs >= 6 ? PositiveInteger(prhs[5], "maxit") : 5000;
    const bool symmetric = nrhs >= 7 ? Boolean(prhs[6], "symmetric") : true;
    std::vector<double> x0;
    const std::vector<double>* x0_ptr = nullptr;
    if (nrhs >= 8 && mxGetNumberOfElements(prhs[7]) != 0) {
        x0 = RealVector(prhs[7], "x0");
        x0_ptr = &x0;
    }
    int iters = 0;
    double prec_min = 0.0, prec_max = 0.0;
    std::vector<double> result;
    if (command == "hacapk.charge_gram.solve_configured_linear_material")
        result = holder.manager->SolveConfiguredLinearMaterial(
            inv_chi, rhs, tol, maxit, iters, true, symmetric, x0_ptr);
    else
        result = holder.manager->SolveConfiguredLinearMaterialAutoPrec(
            inv_chi, rhs, tol, maxit, iters, prec_min, prec_max, x0_ptr);
    const char* fields[] = {"m", "iters", "prec_min", "prec_max", "timings"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "m", RealColumn(result));
    mxSetField(plhs[0], 0, "iters", mxCreateDoubleScalar(iters));
    mxSetField(plhs[0], 0, "prec_min", mxCreateDoubleScalar(prec_min));
    mxSetField(plhs[0], 0, "prec_max", mxCreateDoubleScalar(prec_max));
    mxSetField(plhs[0], 0, "timings", PairStructOutput(holder.manager->LastSolveTimings()));
}

void ChargeGramSolveConfiguredMany(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 11, nlhs, 1,
        "result = radia_mex('hacapk.charge_gram."
        "solve_configured_linear_material_auto_prec_many', handle, "
        "inv_chi, rhs, tol, maxit, cluster_coarse_size, "
        "cluster_deflation_size, recycle_size, mass_riesz, x0)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const double inv_chi = Scalar(prhs[2], "inv_chi");
    std::size_t nrhs_value = 0, n_face = 0;
    auto rhs = RealMatrix(prhs[3], nrhs_value, n_face, "rhs");
    if (nrhs_value == 0 ||
        n_face != static_cast<std::size_t>(holder.manager->ConfiguredNFace()))
        BadArgument("rhs must have shape n_rhs-by-configured_n_face");
    if (nrhs_value >
        static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the right-hand-side count exceeds the native integer range");
    const double tol = Scalar(prhs[4], "tol");
    const int maxit = PositiveInteger(prhs[5], "maxit");
    const int cluster_coarse_size =
        NonnegativeInteger(prhs[6], "cluster_coarse_size");
    const int cluster_deflation_size =
        NonnegativeInteger(prhs[7], "cluster_deflation_size");
    const int recycle_size = NonnegativeInteger(prhs[8], "recycle_size");
    const bool mass_riesz = Boolean(prhs[9], "mass_riesz");
    std::vector<double> x0;
    const std::vector<double>* x0_ptr = nullptr;
    if (mxGetNumberOfElements(prhs[10]) != 0) {
        std::size_t x0_rows = 0, x0_cols = 0;
        x0 = RealMatrix(prhs[10], x0_rows, x0_cols, "x0");
        if (x0_rows != nrhs_value || x0_cols != n_face)
            BadArgument("x0 must have the same shape as rhs");
        x0_ptr = &x0;
    }
    std::vector<int> iterations;
    double prec_min = 0.0, prec_max = 0.0;
    double coarse_setup_s = 0.0, projection_s = 0.0;
    int coarse_dim = 0, recycle_dim = 0;
    auto result = holder.manager->SolveConfiguredLinearMaterialAutoPrecMany(
        inv_chi, rhs, static_cast<int>(nrhs_value), tol, maxit,
        cluster_coarse_size, cluster_deflation_size, recycle_size,
        iterations, prec_min, prec_max, coarse_dim, recycle_dim,
        coarse_setup_s, projection_s, mass_riesz, x0_ptr);
    const char* fields[] = {
        "m", "iters", "prec_min", "prec_max", "coarse_dim",
        "recycle_dim", "coarse_setup_s", "projection_s",
        "last_rhs_timings"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(plhs[0], 0, "m",
               RealMatrixOutput(result, nrhs_value, n_face));
    const std::vector<double> iteration_values(
        iterations.begin(), iterations.end());
    mxSetField(plhs[0], 0, "iters", RealColumn(iteration_values));
    mxSetField(plhs[0], 0, "prec_min", mxCreateDoubleScalar(prec_min));
    mxSetField(plhs[0], 0, "prec_max", mxCreateDoubleScalar(prec_max));
    mxSetField(plhs[0], 0, "coarse_dim", mxCreateDoubleScalar(coarse_dim));
    mxSetField(plhs[0], 0, "recycle_dim", mxCreateDoubleScalar(recycle_dim));
    mxSetField(plhs[0], 0, "coarse_setup_s",
               mxCreateDoubleScalar(coarse_setup_s));
    mxSetField(plhs[0], 0, "projection_s",
               mxCreateDoubleScalar(projection_s));
    mxSetField(plhs[0], 0, "last_rhs_timings",
               PairStructOutput(holder.manager->LastSolveTimings()));
}

void ChargeGramHexStateCheck(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "check = radia_mex('hacapk.charge_gram.hex_state_check', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"ctor", "now"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "ctor", mxCreateDoubleScalar(holder.manager->HexStateCtorChecksum()));
    mxSetField(plhs[0], 0, "now", mxCreateDoubleScalar(holder.manager->HexStateChecksum()));
}

void ChargeGramHexStoredNodes(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "nodes = radia_mex('hacapk.charge_gram.hex_stored_nodes', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const char* fields[] = {"cell_nodes", "face_nodes"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "cell_nodes", RealColumn(holder.manager->HexStoredCellNodes()));
    mxSetField(plhs[0], 0, "face_nodes", RealColumn(holder.manager->HexStoredFaceNodes()));
}

void ChargeGramHexStateBreakdown(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "breakdown = radia_mex('hacapk.charge_gram.hex_state_breakdown', handle)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    plhs[0] = PairStructOutput(holder.manager->HexStateBreakdown());
}

void ReadQuadrature(const mxArray* point_value, const mxArray* weight_value,
                    std::size_t dimension, bool required,
                    const char* point_name, const char* weight_name,
                    std::vector<double>& points,
                    std::vector<double>& weights) {
    std::size_t rows = 0, cols = 0;
    points = RealMatrix(point_value, rows, cols, point_name);
    weights = RealVector(weight_value, weight_name);
    if (points.empty() && weights.empty()) {
        if (required)
            BadArgument(std::string(point_name) + " and " + weight_name + " may not be empty");
        return;
    }
    if (rows == 0 || cols != dimension || weights.size() != rows)
        BadArgument(std::string(point_name) + " must have one row per " + weight_name + " entry");
    for (double point : points)
        if (!std::isfinite(point))
            BadArgument(std::string(point_name) + " must contain finite values");
    for (double weight : weights)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument(std::string(weight_name) + " must contain positive finite values");
}

void ReadRule1D(const mxArray* point_value, const mxArray* weight_value,
                const char* point_name, const char* weight_name,
                std::vector<double>& points, std::vector<double>& weights) {
    points = RealVector(point_value, point_name);
    weights = RealVector(weight_value, weight_name);
    if (points.empty() || points.size() != weights.size())
        BadArgument(std::string(point_name) + " and " + weight_name +
                    " must be nonempty vectors of equal length");
    for (double point : points)
        if (!std::isfinite(point) || point < 0.0 || point > 1.0)
            BadArgument(std::string(point_name) + " points must be finite and lie in [0,1]");
    for (double weight : weights)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument(std::string(weight_name) + " weights must be positive and finite");
}

void ValidateChargeDescriptors(const std::vector<int>& charge_host,
                               const std::vector<int>& charge_kind,
                               const std::vector<int>& charge_expo,
                               std::size_t exponent_rows,
                               std::size_t exponent_cols,
                               int n_cell, int n_face) {
    const std::size_t n_charge = charge_host.size();
    if (n_charge == 0 || charge_kind.size() != n_charge ||
        exponent_rows != n_charge || exponent_cols != 3)
        BadArgument("charge_host/kind must have n_charge entries and charge_expo must be n_charge-by-3");
    if (n_charge > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("n_charge exceeds the native integer range");
    for (std::size_t charge = 0; charge < n_charge; ++charge) {
        const int kind = charge_kind[charge];
        const int host = charge_host[charge];
        if (kind != 0 && kind != 1)
            BadArgument("charge_kind entries must be 0 (cell) or 1 (face)");
        const int host_count = kind == 0 ? n_cell : n_face;
        if (host < 0 || host >= host_count)
            BadArgument("charge_host contains an index outside its cell/face host range");
        const int ex = charge_expo[3 * charge];
        const int ey = charge_expo[3 * charge + 1];
        const int ez = charge_expo[3 * charge + 2];
        const long long total_degree = static_cast<long long>(ex) + ey + ez;
        if (ex < 0 || ey < 0 || ez < 0 || total_degree > 18)
            BadArgument("charge_expo degrees must be nonnegative with total degree at most 18");
        if (kind == 1 && ez != 0)
            BadArgument("face charge_expo must have a zero third exponent");
    }
}

void ChargeGramCreateAnalyticPolytope(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 14, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_analytic_polytope', "
        "cell_tris, cell_troff, cell_cent, cell_meas, face_tris, "
        "face_troff, face_cent, face_meas, n_el, near_factor, "
        "image_masks, image_signs, far_quad)");
    const int n_el = PositiveInteger(prhs[9], "n_el");
    std::size_t cell_tri_rows = 0, cell_tri_cols = 0;
    auto cell_tris = RealMatrix(prhs[1], cell_tri_rows, cell_tri_cols, "cell_tris");
    if (cell_tri_rows == 0 || cell_tri_cols != 3 || cell_tri_rows % 3 != 0)
        BadArgument("cell_tris must have shape (3*n_triangle)-by-3");
    auto cell_troff = IntegerVector(prhs[2], "cell_troff");
    std::size_t cell_cent_rows = 0, cell_cent_cols = 0;
    auto cell_cent = RealMatrix(prhs[3], cell_cent_rows, cell_cent_cols, "cell_cent");
    auto cell_meas = RealVector(prhs[4], "cell_meas");
    if (cell_cent_rows != static_cast<std::size_t>(n_el) || cell_cent_cols != 3 ||
        cell_meas.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_cent must be n_el-by-3 with n_el cell_meas entries");

    std::size_t face_tri_rows = 0, face_tri_cols = 0;
    auto face_tris = RealMatrix(prhs[5], face_tri_rows, face_tri_cols, "face_tris");
    if (face_tri_rows != 0 && (face_tri_cols != 3 || face_tri_rows % 3 != 0))
        BadArgument("face_tris must have shape (3*n_triangle)-by-3");
    auto face_troff = IntegerVector(prhs[6], "face_troff");
    if (face_troff.empty())
        BadArgument("face_troff must contain at least the initial zero");
    const std::size_t n_face = face_troff.size() - 1;
    std::size_t face_cent_rows = 0, face_cent_cols = 0;
    auto face_cent = RealMatrix(prhs[7], face_cent_rows, face_cent_cols, "face_cent");
    auto face_meas = RealVector(prhs[8], "face_meas");
    if (face_cent_rows != n_face || (n_face != 0 && face_cent_cols != 3) ||
        face_meas.size() != n_face)
        BadArgument("face_cent must be n_face-by-3 with n_face face_meas entries");

    auto validate_offsets = [](const std::vector<int>& offsets,
                               std::size_t entities, std::size_t triangles,
                               const char* name) {
        if (offsets.size() != entities + 1 || offsets.front() != 0 ||
            offsets.back() != static_cast<int>(triangles))
            BadArgument(std::string(name) +
                        " must be a zero-based CSR offset vector ending at n_triangle");
        for (std::size_t i = 1; i < offsets.size(); ++i)
            if (offsets[i] < offsets[i - 1])
                BadArgument(std::string(name) + " must be nondecreasing");
    };
    validate_offsets(cell_troff, static_cast<std::size_t>(n_el),
                     cell_tri_rows / 3, "cell_troff");
    validate_offsets(face_troff, n_face, face_tri_rows / 3, "face_troff");

    auto image_masks = IntegerVector(prhs[11], "image_masks");
    auto image_signs = RealVector(prhs[12], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    const int far_quad = IntegerScalar(prhs[13], "far_quad");
    if (far_quad < 0)
        BadArgument("far_quad must be nonnegative");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + static_cast<int>(n_face);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_tris), std::move(cell_troff), std::move(cell_cent),
        std::move(cell_meas), std::move(face_tris), std::move(face_troff),
        std::move(face_cent), std::move(face_meas), n_el,
        Scalar(prhs[10], "near_factor"), std::move(image_masks),
        std::move(image_signs), far_quad);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateAnalyticTet(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_analytic_tet', "
        "cell_verts, face_verts, n_el, near_factor, image_masks, "
        "image_signs, far_quad)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_verts = RealMatrix(prhs[2], face_rows, face_cols, "face_verts");
    if (face_rows != 0 && (face_cols != 3 || face_rows % 3 != 0))
        BadArgument("face_verts must have shape (3*n_face)-by-3");
    auto image_masks = IntegerVector(prhs[5], "image_masks");
    auto image_signs = RealVector(prhs[6], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    const int far_quad = IntegerScalar(prhs[7], "far_quad");
    if (far_quad < 0)
        BadArgument("far_quad must be nonnegative");
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + static_cast<int>(face_rows / 3);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), std::move(face_verts), n_el,
        Scalar(prhs[4], "near_factor"), std::move(image_masks),
        std::move(image_signs), far_quad);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateCurvedHighOrderTet(int nlhs, mxArray* plhs[], int nrhs,
                                        const mxArray* prhs[]) {
    CheckArity(nrhs, 24, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_curved_high_order_tet', "
        "cell_nodes, face_nodes, cell_vertices, face_vertices, n_el, curve_order, "
        "charge_host, charge_kind, charge_expo, ref_tet_pts, ref_tet_w, "
        "ref_tri_pts, ref_tri_w, curve_gl, curve_gw, ref_tet_pts_lo, "
        "ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo, ho_far_factor, "
        "image_masks, image_signs, reference_density)");
    const int n_el = PositiveInteger(prhs[5], "n_el");
    const int curve_order = PositiveInteger(prhs[6], "curve_order");
    if (curve_order != 2)
        BadArgument("curve_order must be 2 for the P2 curved tetrahedron contract");
    std::size_t cell_node_rows = 0, cell_node_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_node_rows, cell_node_cols, "cell_nodes");
    if (cell_node_rows != 10u * static_cast<std::size_t>(n_el) || cell_node_cols != 3)
        BadArgument("cell_nodes must have shape (10*n_el)-by-3");
    std::size_t face_node_rows = 0, face_node_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_node_rows, face_node_cols, "face_nodes");
    if (face_node_rows != 0 && (face_node_cols != 3 || face_node_rows % 6 != 0))
        BadArgument("face_nodes must have shape (6*n_face)-by-3");
    const int n_face = static_cast<int>(face_node_rows / 6);

    std::size_t cell_vertex_rows = 0, cell_vertex_cols = 0;
    auto cell_vertices = IntegerMatrix(
        prhs[3], cell_vertex_rows, cell_vertex_cols, "cell_vertices");
    if (cell_vertex_rows != static_cast<std::size_t>(n_el) || cell_vertex_cols != 4)
        BadArgument("cell_vertices must have shape n_el-by-4");
    std::size_t face_vertex_rows = 0, face_vertex_cols = 0;
    auto face_vertices = IntegerMatrix(
        prhs[4], face_vertex_rows, face_vertex_cols, "face_vertices");
    if (face_vertex_rows != static_cast<std::size_t>(n_face) ||
        (n_face != 0 && face_vertex_cols != 3))
        BadArgument("face_vertices must have shape n_face-by-3");
    for (int vertex : cell_vertices)
        if (vertex < 0)
            BadArgument("cell_vertices must use nonnegative zero-based vertex IDs");
    for (int vertex : face_vertices)
        if (vertex < 0)
            BadArgument("face_vertices must use nonnegative zero-based vertex IDs");

    auto charge_host = IntegerVector(prhs[7], "charge_host");
    auto charge_kind = IntegerVector(prhs[8], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[9], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_face);

    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> ref_tet_pts_lo, ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo;
    ReadQuadrature(prhs[10], prhs[11], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[12], prhs[13], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    auto curve_gl = RealVector(prhs[14], "curve_gl");
    auto curve_gw = RealVector(prhs[15], "curve_gw");
    if (curve_gl.empty() || curve_gl.size() != curve_gw.size())
        BadArgument("curve_gl and curve_gw must be nonempty vectors of equal length");
    for (double point : curve_gl)
        if (!std::isfinite(point) || point < 0.0 || point > 1.0)
            BadArgument("curve_gl points must be finite and lie in [0,1]");
    for (double weight : curve_gw)
        if (!std::isfinite(weight) || weight <= 0.0)
            BadArgument("curve_gw weights must be positive and finite");
    ReadQuadrature(prhs[16], prhs[17], 3, false, "ref_tet_pts_lo", "ref_tet_w_lo",
                   ref_tet_pts_lo, ref_tet_w_lo);
    ReadQuadrature(prhs[18], prhs[19], 2, false, "ref_tri_pts_lo", "ref_tri_w_lo",
                   ref_tri_pts_lo, ref_tri_w_lo);
    if (ref_tet_w_lo.empty() != ref_tri_w_lo.empty())
        BadArgument("low tet and triangle quadrature rules must be supplied together");
    const double ho_far_factor = Scalar(prhs[20], "ho_far_factor");
    if (ho_far_factor <= 0.0)
        BadArgument("ho_far_factor must be positive");
    auto image_masks = IntegerVector(prhs[21], "image_masks");
    auto image_signs = RealVector(prhs[22], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");
    const bool reference_density = Boolean(prhs[23], "reference_density");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes),
        std::move(cell_vertices), std::move(face_vertices), n_el, curve_order,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(ref_tet_pts), std::move(ref_tet_w),
        std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(curve_gl), std::move(curve_gw),
        std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
        std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
        std::move(image_masks), std::move(image_signs), reference_density);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateCurvedPolytope(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 16, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_curved_polytope', "
        "cell_curved_nodes, cell_subtet_off, cell_cent, cell_meas, "
        "face_curved_nodes, face_subtri_off, face_cent, face_meas, "
        "ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w, curve_gl, "
        "curve_gw, n_el)");
    const int n_el = PositiveInteger(prhs[15], "n_el");
    std::size_t cell_node_rows = 0, cell_node_cols = 0;
    auto cell_nodes = RealMatrix(
        prhs[1], cell_node_rows, cell_node_cols, "cell_curved_nodes");
    if (cell_node_rows == 0 || cell_node_cols != 3 || cell_node_rows % 10 != 0)
        BadArgument("cell_curved_nodes must have shape (10*n_subtet)-by-3");
    const int n_subtet = static_cast<int>(cell_node_rows / 10);
    auto cell_offsets = IntegerVector(prhs[2], "cell_subtet_off");
    if (cell_offsets.size() != static_cast<std::size_t>(n_el + 1) ||
        cell_offsets.front() != 0 || cell_offsets.back() != n_subtet)
        BadArgument("cell_subtet_off must be a zero-based n_el+1 CSR vector ending at n_subtet");
    for (std::size_t i = 1; i < cell_offsets.size(); ++i)
        if (cell_offsets[i] <= cell_offsets[i - 1])
            BadArgument("every curved polytope cell must contain at least one subtet");

    std::size_t cell_cent_rows = 0, cell_cent_cols = 0;
    auto cell_cent = RealMatrix(prhs[3], cell_cent_rows, cell_cent_cols, "cell_cent");
    auto cell_meas = RealVector(prhs[4], "cell_meas");
    if (cell_cent_rows != static_cast<std::size_t>(n_el) || cell_cent_cols != 3 ||
        cell_meas.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_cent must be n_el-by-3 with n_el cell_meas entries");

    std::size_t face_node_rows = 0, face_node_cols = 0;
    auto face_nodes = RealMatrix(
        prhs[5], face_node_rows, face_node_cols, "face_curved_nodes");
    if (face_node_rows != 0 && (face_node_cols != 3 || face_node_rows % 6 != 0))
        BadArgument("face_curved_nodes must have shape (6*n_subtri)-by-3");
    const int n_subtri = static_cast<int>(face_node_rows / 6);
    auto face_offsets = IntegerVector(prhs[6], "face_subtri_off");
    if (face_offsets.empty())
        BadArgument("face_subtri_off must contain at least the initial zero");
    const int n_bf = static_cast<int>(face_offsets.size() - 1);
    if (face_offsets.front() != 0 || face_offsets.back() != n_subtri)
        BadArgument("face_subtri_off must be a zero-based CSR vector ending at n_subtri");
    for (std::size_t i = 1; i < face_offsets.size(); ++i)
        if (face_offsets[i] <= face_offsets[i - 1])
            BadArgument("every curved polytope face must contain at least one subtriangle");

    std::size_t face_cent_rows = 0, face_cent_cols = 0;
    auto face_cent = RealMatrix(prhs[7], face_cent_rows, face_cent_cols, "face_cent");
    auto face_meas = RealVector(prhs[8], "face_meas");
    if (face_cent_rows != static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cent_cols != 3) ||
        face_meas.size() != static_cast<std::size_t>(n_bf))
        BadArgument("face_cent must be n_face-by-3 with n_face face_meas entries");

    auto finite_geometry = [](const std::vector<double>& values) {
        return std::all_of(values.begin(), values.end(),
                           [](double value) { return std::isfinite(value); });
    };
    if (!finite_geometry(cell_nodes) || !finite_geometry(cell_cent) ||
        !finite_geometry(face_nodes) || !finite_geometry(face_cent))
        BadArgument("curved polytope nodes and centroids must contain finite values");
    for (double measure : cell_meas)
        if (!std::isfinite(measure) || measure <= 0.0)
            BadArgument("cell_meas entries must be positive and finite");
    for (double measure : face_meas)
        if (!std::isfinite(measure) || measure <= 0.0)
            BadArgument("face_meas entries must be positive and finite");

    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> curve_gl, curve_gw;
    ReadQuadrature(prhs[9], prhs[10], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[11], prhs[12], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    ReadRule1D(prhs[13], prhs[14], "curve_gl", "curve_gw", curve_gl, curve_gw);

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = n_el + n_bf;
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(cell_offsets), std::move(cell_cent),
        std::move(cell_meas), std::move(face_nodes), std::move(face_offsets),
        std::move(face_cent), std::move(face_meas), std::move(ref_tet_pts),
        std::move(ref_tet_w), std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(curve_gl), std::move(curve_gw), n_el);
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateHex(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 24, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_hex', hex_cell_nodes, "
        "quad_face_nodes, n_el, n_bf, charge_host, charge_kind, charge_expo, "
        "sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w, gl_out, gw_out, "
        "gl_in, gw_in, far_tet_pts, far_tet_w, far_tri_pts, far_tri_w, "
        "near_grade, far_inner_factor, image_masks, image_signs)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    const int n_bf = NonnegativeInteger(prhs[4], "n_bf");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_rows, cell_cols, "hex_cell_nodes");
    if (cell_rows != 27u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("hex_cell_nodes must have shape (27*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_rows, face_cols, "quad_face_nodes");
    if (face_rows != 9u * static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cols != 3))
        BadArgument("quad_face_nodes must have shape (9*n_bf)-by-3");

    auto charge_host = IntegerVector(prhs[5], "charge_host");
    auto charge_kind = IntegerVector(prhs[6], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[7], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_bf);

    std::vector<double> sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w;
    std::vector<double> far_tet_pts, far_tet_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_out, gw_out, gl_in, gw_in;
    ReadQuadrature(prhs[8], prhs[9], 3, true, "sym_tet_pts", "sym_tet_w",
                   sym_tet_pts, sym_tet_w);
    ReadQuadrature(prhs[10], prhs[11], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadRule1D(prhs[12], prhs[13], "gl_out", "gw_out", gl_out, gw_out);
    ReadRule1D(prhs[14], prhs[15], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[16], prhs[17], 3, true, "far_tet_pts", "far_tet_w",
                   far_tet_pts, far_tet_w);
    ReadQuadrature(prhs[18], prhs[19], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[20], "near_grade");
    const double far_inner_factor = Scalar(prhs[21], "far_inner_factor");
    if (near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive");
    auto image_masks = IntegerVector(prhs[22], "image_masks");
    auto image_signs = RealVector(prhs[23], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes), n_el, n_bf,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(sym_tet_pts), std::move(sym_tet_w),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(gl_out), std::move(gw_out), std::move(gl_in), std::move(gw_in),
        std::move(far_tet_pts), std::move(far_tet_w),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateHighOrderTet(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 22, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_high_order_tet', "
        "cell_verts, face_verts, n_el, charge_host, charge_kind, charge_expo, "
        "ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w, ref_tet_pts_lo, "
        "ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo, ho_far_factor, "
        "ref_tet_pts_in, ref_tet_w_in, ref_tri_pts_in, ref_tri_w_in, "
        "image_masks, image_signs)");
    const int n_el = PositiveInteger(prhs[3], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_verts = RealMatrix(prhs[2], face_rows, face_cols, "face_verts");
    if (face_rows != 0 && (face_cols != 3 || face_rows % 3 != 0))
        BadArgument("face_verts must have shape (3*n_face)-by-3");
    const int n_face = static_cast<int>(face_rows / 3);

    auto charge_host = IntegerVector(prhs[4], "charge_host");
    auto charge_kind = IntegerVector(prhs[5], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[6], exponent_rows, exponent_cols, "charge_expo");
    const std::size_t n_charge = charge_host.size();
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_face);
    std::vector<double> ref_tet_pts, ref_tet_w, ref_tri_pts, ref_tri_w;
    std::vector<double> ref_tet_pts_lo, ref_tet_w_lo, ref_tri_pts_lo, ref_tri_w_lo;
    std::vector<double> ref_tet_pts_in, ref_tet_w_in, ref_tri_pts_in, ref_tri_w_in;
    ReadQuadrature(prhs[7], prhs[8], 3, true, "ref_tet_pts", "ref_tet_w",
                   ref_tet_pts, ref_tet_w);
    ReadQuadrature(prhs[9], prhs[10], 2, true, "ref_tri_pts", "ref_tri_w",
                   ref_tri_pts, ref_tri_w);
    ReadQuadrature(prhs[11], prhs[12], 3, false, "ref_tet_pts_lo", "ref_tet_w_lo",
                   ref_tet_pts_lo, ref_tet_w_lo);
    ReadQuadrature(prhs[13], prhs[14], 2, false, "ref_tri_pts_lo", "ref_tri_w_lo",
                   ref_tri_pts_lo, ref_tri_w_lo);
    if (ref_tet_w_lo.empty() != ref_tri_w_lo.empty())
        BadArgument("low tet and triangle quadrature rules must be supplied together");
    const double ho_far_factor = Scalar(prhs[15], "ho_far_factor");
    if (ho_far_factor <= 0.0)
        BadArgument("ho_far_factor must be positive");
    ReadQuadrature(prhs[16], prhs[17], 3, false, "ref_tet_pts_in", "ref_tet_w_in",
                   ref_tet_pts_in, ref_tet_w_in);
    ReadQuadrature(prhs[18], prhs[19], 2, false, "ref_tri_pts_in", "ref_tri_w_in",
                   ref_tri_pts_in, ref_tri_w_in);
    if (ref_tet_w_in.empty() != ref_tri_w_in.empty())
        BadArgument("inner tet and triangle quadrature rules must be supplied together");
    auto image_masks = IntegerVector(prhs[20], "image_masks");
    auto image_signs = RealVector(prhs[21], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(n_charge);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), std::move(face_verts), n_el,
        std::move(charge_host), std::move(charge_kind), std::move(charge_expo),
        std::move(ref_tet_pts), std::move(ref_tet_w),
        std::move(ref_tri_pts), std::move(ref_tri_w),
        std::move(ref_tet_pts_lo), std::move(ref_tet_w_lo),
        std::move(ref_tri_pts_lo), std::move(ref_tri_w_lo), ho_far_factor,
        std::move(ref_tet_pts_in), std::move(ref_tet_w_in),
        std::move(ref_tri_pts_in), std::move(ref_tri_w_in),
        std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateLocalPolynomials(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_local_polynomials', "
        "cell_verts, n_el, charge_host, polynomial_coefficients, "
        "polynomial_exponents, ref_tet_pts, ref_tet_w)");
    const int n_el = PositiveInteger(prhs[2], "n_el");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_verts = RealMatrix(prhs[1], cell_rows, cell_cols, "cell_verts");
    if (cell_rows != 4u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("cell_verts must have shape (4*n_el)-by-3");
    auto charge_host = IntegerVector(prhs[3], "charge_host");
    std::size_t coefficient_rows = 0, coefficient_cols = 0;
    auto coefficients = RealMatrix(
        prhs[4], coefficient_rows, coefficient_cols, "polynomial_coefficients");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto exponent_values = RealMatrix(
        prhs[5], exponent_rows, exponent_cols, "polynomial_exponents");
    std::size_t ref_rows = 0, ref_cols = 0;
    auto ref_points = RealMatrix(prhs[6], ref_rows, ref_cols, "ref_tet_pts");
    auto ref_weights = RealVector(prhs[7], "ref_tet_w");
    if (charge_host.size() != coefficient_rows)
        BadArgument("charge_host and polynomial_coefficients must have equal row counts");
    if (exponent_cols != 3 || exponent_rows != coefficient_cols)
        BadArgument("polynomial_exponents must have shape (n_monomial,3)");
    if (ref_cols != 3 || ref_rows != ref_weights.size() || ref_rows == 0)
        BadArgument("ref_tet_pts must be N-by-3 with one ref_tet_w per row");
    for (int host : charge_host)
        if (host < 0 || host >= n_el)
            BadArgument("charge_host uses zero-based indices in [0,n_el)");
    std::vector<int> exponents(exponent_values.size());
    for (std::size_t i = 0; i < exponent_values.size(); ++i) {
        const double value = exponent_values[i];
        if (value < 0.0 || value != std::floor(value) ||
            value > static_cast<double>(std::numeric_limits<int>::max()))
            BadArgument("polynomial_exponents must contain nonnegative integers");
        exponents[i] = static_cast<int>(value);
    }
    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(coefficient_rows);
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_verts), n_el, std::move(charge_host),
        std::move(coefficients), std::move(exponents),
        std::move(ref_points), std::move(ref_weights));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreatePlanar2D(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 25, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_planar_2d', dim2, "
        "geometry_order, cell_map, cell_type, edge_map, n_el, n_be, "
        "charge_host, charge_kind, charge_expo, sym_tri_pts, sym_tri_w, "
        "gl_quad, gw_quad, gl_edge, gw_edge, gl_in, gw_in, far_tri_pts, "
        "far_tri_w, near_grade, far_inner_factor, image_masks, image_signs)");
    const int dim2 = PositiveInteger(prhs[1], "dim2");
    if (dim2 != 2)
        BadArgument("dim2 must equal 2 for the planar logarithmic kernel");
    const int geometry_order = PositiveInteger(prhs[2], "geometry_order");
    if (geometry_order > 3)
        BadArgument("geometry_order must lie in {1,2,3}");
    const int n_el = PositiveInteger(prhs[6], "n_el");
    const int n_be = NonnegativeInteger(prhs[7], "n_be");

    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_map = RealMatrix(prhs[3], cell_rows, cell_cols, "cell_map");
    const std::size_t cell_coefficients =
        static_cast<std::size_t>(geometry_order + 1) *
        static_cast<std::size_t>(geometry_order + 1);
    if (cell_rows != static_cast<std::size_t>(n_el) * cell_coefficients ||
        cell_cols != 2)
        BadArgument("cell_map must have shape (n_el*(geometry_order+1)^2)-by-2");
    auto cell_type = IntegerVector(prhs[4], "cell_type");
    if (cell_type.size() != static_cast<std::size_t>(n_el))
        BadArgument("cell_type must have n_el entries");
    for (int type : cell_type)
        if (type != 0 && type != 1)
            BadArgument("cell_type entries must be 0 (triangle) or 1 (quadrilateral)");

    std::size_t edge_rows = 0, edge_cols = 0;
    auto edge_map = RealMatrix(prhs[5], edge_rows, edge_cols, "edge_map");
    if (edge_rows != static_cast<std::size_t>(n_be) *
                         static_cast<std::size_t>(geometry_order + 1) ||
        (n_be != 0 && edge_cols != 2))
        BadArgument("edge_map must have shape (n_be*(geometry_order+1))-by-2");
    if (!std::all_of(cell_map.begin(), cell_map.end(),
                     [](double value) { return std::isfinite(value); }) ||
        !std::all_of(edge_map.begin(), edge_map.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("cell_map and edge_map must contain finite values");

    auto charge_host = IntegerVector(prhs[8], "charge_host");
    auto charge_kind = IntegerVector(prhs[9], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[10], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_be);
    for (std::size_t charge = 0; charge < charge_host.size(); ++charge) {
        const int ex = charge_expo[3 * charge];
        const int ey = charge_expo[3 * charge + 1];
        const int ez = charge_expo[3 * charge + 2];
        if (ex > 3 || ey > 3 || ez != 0)
            BadArgument("planar charge exponents must satisfy ex,ey <= 3 and ez = 0");
        if (charge_kind[charge] == 1 && ey != 0)
            BadArgument("planar edge charges support only the first reference exponent");
    }

    std::vector<double> sym_tri_pts, sym_tri_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_quad, gw_quad, gl_edge, gw_edge, gl_in, gw_in;
    ReadQuadrature(prhs[11], prhs[12], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadRule1D(prhs[13], prhs[14], "gl_quad", "gw_quad", gl_quad, gw_quad);
    ReadRule1D(prhs[15], prhs[16], "gl_edge", "gw_edge", gl_edge, gw_edge);
    ReadRule1D(prhs[17], prhs[18], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[19], prhs[20], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[21], "near_grade");
    const double far_inner_factor = Scalar(prhs[22], "far_inner_factor");
    if (!std::isfinite(near_grade) || !std::isfinite(far_inner_factor) ||
        near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive and finite");
    auto image_masks = IntegerVector(prhs[23], "image_masks");
    auto image_signs = RealVector(prhs[24], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (int mask : image_masks)
        if (mask < 1 || mask > 3)
            BadArgument("planar image_masks entries must use x/y bits 1..3");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        dim2, geometry_order, std::move(cell_map), std::move(cell_type),
        std::move(edge_map), n_el, n_be, std::move(charge_host),
        std::move(charge_kind), std::move(charge_expo),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(gl_quad), std::move(gw_quad),
        std::move(gl_edge), std::move(gw_edge),
        std::move(gl_in), std::move(gw_in),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramCreateWedge(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 27, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.create_wedge', wedge_cell_nodes, "
        "face_nodes, face_type, n_el, n_bf, charge_host, charge_kind, charge_expo, "
        "sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w, field_tri_pts, "
        "field_tri_w, gl_out, gw_out, gl_in, gw_in, far_tet_pts, far_tet_w, "
        "far_tri_pts, far_tri_w, near_grade, far_inner_factor, image_masks, "
        "image_signs)");
    const int n_el = PositiveInteger(prhs[4], "n_el");
    const int n_bf = NonnegativeInteger(prhs[5], "n_bf");
    std::size_t cell_rows = 0, cell_cols = 0;
    auto cell_nodes = RealMatrix(prhs[1], cell_rows, cell_cols, "wedge_cell_nodes");
    if (cell_rows != 18u * static_cast<std::size_t>(n_el) || cell_cols != 3)
        BadArgument("wedge_cell_nodes must have shape (18*n_el)-by-3");
    std::size_t face_rows = 0, face_cols = 0;
    auto face_nodes = RealMatrix(prhs[2], face_rows, face_cols, "face_nodes");
    if (face_rows != 9u * static_cast<std::size_t>(n_bf) ||
        (n_bf != 0 && face_cols != 3))
        BadArgument("face_nodes must have shape (9*n_bf)-by-3");
    auto face_type = IntegerVector(prhs[3], "face_type");
    if (face_type.size() != static_cast<std::size_t>(n_bf))
        BadArgument("face_type must have n_bf entries");
    for (int type : face_type)
        if (type != 0 && type != 1)
            BadArgument("face_type entries must be 0 (triangle) or 1 (quadrilateral)");

    auto charge_host = IntegerVector(prhs[6], "charge_host");
    auto charge_kind = IntegerVector(prhs[7], "charge_kind");
    std::size_t exponent_rows = 0, exponent_cols = 0;
    auto charge_expo = IntegerMatrix(
        prhs[8], exponent_rows, exponent_cols, "charge_expo");
    ValidateChargeDescriptors(charge_host, charge_kind, charge_expo,
                              exponent_rows, exponent_cols, n_el, n_bf);
    for (int exponent : charge_expo)
        if (exponent > 2)
            BadArgument("wedge charge_expo entries must lie in {0,1,2}");

    std::vector<double> sym_tet_pts, sym_tet_w, sym_tri_pts, sym_tri_w;
    std::vector<double> field_tri_pts, field_tri_w;
    std::vector<double> far_tet_pts, far_tet_w, far_tri_pts, far_tri_w;
    std::vector<double> gl_out, gw_out, gl_in, gw_in;
    ReadQuadrature(prhs[9], prhs[10], 3, true, "sym_tet_pts", "sym_tet_w",
                   sym_tet_pts, sym_tet_w);
    ReadQuadrature(prhs[11], prhs[12], 2, true, "sym_tri_pts", "sym_tri_w",
                   sym_tri_pts, sym_tri_w);
    ReadQuadrature(prhs[13], prhs[14], 2, true, "field_tri_pts", "field_tri_w",
                   field_tri_pts, field_tri_w);
    ReadRule1D(prhs[15], prhs[16], "gl_out", "gw_out", gl_out, gw_out);
    ReadRule1D(prhs[17], prhs[18], "gl_in", "gw_in", gl_in, gw_in);
    ReadQuadrature(prhs[19], prhs[20], 3, true, "far_tet_pts", "far_tet_w",
                   far_tet_pts, far_tet_w);
    ReadQuadrature(prhs[21], prhs[22], 2, true, "far_tri_pts", "far_tri_w",
                   far_tri_pts, far_tri_w);
    const double near_grade = Scalar(prhs[23], "near_grade");
    const double far_inner_factor = Scalar(prhs[24], "far_inner_factor");
    if (near_grade <= 0.0 || far_inner_factor <= 0.0)
        BadArgument("near_grade and far_inner_factor must be positive");
    auto image_masks = IntegerVector(prhs[25], "image_masks");
    auto image_signs = RealVector(prhs[26], "image_signs");
    if (image_masks.size() != image_signs.size())
        BadArgument("image_masks and image_signs must have equal lengths");
    for (double sign : image_signs)
        if (!std::isfinite(sign))
            BadArgument("image_signs must contain finite values");

    auto holder = std::make_unique<ChargeGramHandle>();
    holder->n_dof = static_cast<int>(charge_host.size());
    holder->manager = std::make_shared<RadHACApKChargeGram>(
        std::move(cell_nodes), std::move(face_nodes), std::move(face_type),
        n_el, n_bf, std::move(charge_host), std::move(charge_kind),
        std::move(charge_expo), std::move(sym_tet_pts), std::move(sym_tet_w),
        std::move(sym_tri_pts), std::move(sym_tri_w),
        std::move(field_tri_pts), std::move(field_tri_w),
        std::move(gl_out), std::move(gw_out), std::move(gl_in), std::move(gw_in),
        std::move(far_tet_pts), std::move(far_tet_w),
        std::move(far_tri_pts), std::move(far_tri_w), near_grade,
        far_inner_factor, std::move(image_masks), std::move(image_signs));
    plhs[0] = Uint64Output(RegisterChargeGram(std::move(holder)));
}

void ChargeGramHexDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.hex_directional_derivative', "
        "handle, cell_node_velocity, face_node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_node_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_node_velocity");
    if (cell_nodes != 27 || cell_components != 3)
        BadArgument("cell_node_velocity must have shape ncell-by-27-by-3");
    if (face_nodes != 9 || face_components != 3)
        BadArgument("face_node_velocity must have shape nface-by-9-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->HexChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "HEX charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramHexFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "hex_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 9 || cols != 3)
        BadArgument("node_velocity must have shape 9-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->HexFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "HEX face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramHexVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "hex_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 27 || cols != 3)
        BadArgument("node_velocity must have shape 27-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->HexVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error("HEX self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramTetChargeMapRowDirectionalRates(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "rates = radia_mex('hacapk.charge_gram."
        "tet_charge_map_row_directional_rates', handle, "
        "cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_vertex_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_vertex_velocity");
    if (cell_nodes != 4 || cell_components != 3)
        BadArgument("cell_vertex_velocity must have shape ncell-by-4-by-3");
    if (face_nodes != 3 || face_components != 3)
        BadArgument("face_vertex_velocity must have shape nface-by-3-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-map velocities must contain finite values");
    auto rates = holder.manager->TetChargeMapRowDirectionalRates(
        cell_velocity, face_velocity);
    if (!std::all_of(rates.begin(), rates.end(), finite))
        throw std::runtime_error("TET charge-map derivative returned invalid rates");
    plhs[0] = RealColumn(rates);
}

void ChargeGramTetDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.tet_directional_derivative', "
        "handle, cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_vertex_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_vertex_velocity");
    if (cell_nodes != 4 || cell_components != 3)
        BadArgument("cell_vertex_velocity must have shape ncell-by-4-by-3");
    if (face_nodes != 3 || face_components != 3)
        BadArgument("face_vertex_velocity must have shape nface-by-3-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->TetChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "TET charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramTetFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "tet_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 3 || cols != 3)
        BadArgument("node_velocity must have shape 3-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->TetFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "TET face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramTetVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "tet_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 4 || cols != 3)
        BadArgument("node_velocity must have shape 4-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->TetVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "TET volume self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramWedgeDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "matrix = radia_mex('hacapk.charge_gram.wedge_directional_derivative', "
        "handle, cell_node_velocity, face_node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[2], cell_count, cell_nodes, cell_components, "cell_node_velocity");
    auto face_velocity = RealTensor3(
        prhs[3], face_count, face_nodes, face_components, "face_node_velocity");
    if (cell_nodes != 18 || cell_components != 3)
        BadArgument("cell_node_velocity must have shape ncell-by-18-by-3");
    if (face_nodes != 9 || face_components != 3)
        BadArgument("face_node_velocity must have shape nface-by-9-by-3");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    auto derivative = holder.manager->WedgeChargeGramDirectionalDerivative(
        cell_velocity, face_velocity);
    const std::size_t n = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (n * n != derivative.size() ||
        !std::all_of(derivative.begin(), derivative.end(), finite))
        throw std::runtime_error(
            "WEDGE charge-Gram derivative returned an invalid matrix");
    plhs[0] = RealMatrixOutput(derivative, n, n);
}

void ChargeGramWedgeFaceSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "wedge_face_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if ((rows != 6 && rows != 9) || cols != 3)
        BadArgument("node_velocity must have shape 6-by-3 or 9-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->WedgeFaceSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "WEDGE face self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramWedgeVolumeSelfBlockDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "block = radia_mex('hacapk.charge_gram."
        "wedge_volume_self_block_directional_derivative', handle, host, node_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    const int host = PositiveInteger(prhs[2], "host");
    std::size_t rows = 0, cols = 0;
    auto velocity = RealMatrix(prhs[3], rows, cols, "node_velocity");
    if (rows != 18 || cols != 3)
        BadArgument("node_velocity must have shape 18-by-3");
    if (!std::all_of(velocity.begin(), velocity.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("node_velocity must contain finite values");
    auto derivative = holder.manager->WedgeVolumeSelfBlockDirectionalDerivative(
        host - 1, velocity);
    const std::size_t block_size = static_cast<std::size_t>(
        std::llround(std::sqrt(static_cast<double>(derivative.size()))));
    if (block_size * block_size != derivative.size())
        throw std::runtime_error(
            "WEDGE volume self-block derivative returned a nonsquare block");
    plhs[0] = RealMatrixOutput(derivative, block_size, block_size);
}

void ChargeGramConfiguredFieldFunctionalRows(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "rows = radia_mex('hacapk.charge_gram."
        "configured_field_functional_rows', handle, observations, weights)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    std::size_t n_rows = 0, weight_observations = 0;
    std::size_t weight_components = 0;
    auto weights = RealTensor3(prhs[3], n_rows, weight_observations,
                               weight_components, "weights");
    if (n_observations == 0 || observation_components != 3 || n_rows == 0 ||
        weight_observations != n_observations || weight_components != 3)
        BadArgument(
            "observations must be n-by-3 and weights must be n_rows-by-n-by-3");
    if (n_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the functional-row count exceeds the native integer range");
    auto rows = holder.manager->ConfiguredFieldFunctionalRows(
        observations, weights, static_cast<int>(n_rows));
    plhs[0] = RealMatrixOutput(
        rows, n_rows,
        static_cast<std::size_t>(holder.manager->ConfiguredNFace()));
}

void ChargeGramConfiguredFieldFunctionalRowsDirectionalDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "rows = radia_mex('hacapk.charge_gram."
        "configured_field_functional_rows_directional_derivative', handle, "
        "observations, weights, cell_vertex_velocity, face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    std::size_t n_rows = 0, weight_observations = 0;
    std::size_t weight_components = 0;
    auto weights = RealTensor3(prhs[3], n_rows, weight_observations,
                               weight_components, "weights");
    std::size_t n_modes = 0, n_cells = 0, cell_nodes = 0;
    std::size_t cell_components = 0;
    auto cell_velocity = RealTensor4(
        prhs[4], n_modes, n_cells, cell_nodes, cell_components,
        "cell_vertex_velocity");
    std::size_t face_modes = 0, n_faces = 0, face_nodes = 0;
    std::size_t face_components = 0;
    auto face_velocity = RealTensor4(
        prhs[5], face_modes, n_faces, face_nodes, face_components,
        "face_vertex_velocity");
    if (n_observations == 0 || observation_components != 3 || n_rows == 0 ||
        weight_observations != n_observations || weight_components != 3)
        BadArgument(
            "observations must be n-by-3 and weights must be n_rows-by-n-by-3");
    if (n_modes == 0 || face_modes != n_modes || cell_nodes != 4 ||
        face_nodes != 3 || cell_components != 3 || face_components != 3)
        BadArgument(
            "velocity arrays must be n_modes-by-n_host-by-n_node-by-3 for flat TET geometry");
    if (n_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        n_modes > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the row or mode count exceeds the native integer range");
    auto derivative =
        holder.manager->ConfiguredFieldFunctionalRowsDirectionalDerivative(
            observations, weights, static_cast<int>(n_rows),
            static_cast<int>(n_modes), cell_velocity, face_velocity);
    plhs[0] = RealTensor3Output(
        derivative, n_modes, n_rows,
        static_cast<std::size_t>(holder.manager->ConfiguredNFace()));
}

void ChargeGramConfiguredFieldValuesShapeDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "configured_field_values_shape_derivative', handle, observations, "
        "magnetization, magnetization_jacobian, cell_vertex_velocity, "
        "face_vertex_velocity)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    std::size_t n_observations = 0, observation_components = 0;
    auto observations = RealMatrix(
        prhs[2], n_observations, observation_components, "observations");
    auto magnetization = RealVector(prhs[3], "magnetization");
    std::size_t n_modes = 0, state_dofs = 0;
    auto magnetization_jacobian = RealMatrix(
        prhs[4], n_modes, state_dofs, "magnetization_jacobian");
    std::size_t cell_modes = 0, n_cells = 0, cell_nodes = 0;
    std::size_t cell_components = 0;
    auto cell_velocity = RealTensor4(
        prhs[5], cell_modes, n_cells, cell_nodes, cell_components,
        "cell_vertex_velocity");
    std::size_t face_modes = 0, n_faces = 0, face_nodes = 0;
    std::size_t face_components = 0;
    auto face_velocity = RealTensor4(
        prhs[6], face_modes, n_faces, face_nodes, face_components,
        "face_vertex_velocity");
    const std::size_t n_face =
        static_cast<std::size_t>(holder.manager->ConfiguredNFace());
    if (n_observations == 0 || observation_components != 3)
        BadArgument("observations must have shape n_observations-by-3");
    if (n_modes == 0 || state_dofs != n_face ||
        magnetization.size() != n_face)
        BadArgument(
            "state arrays must have shape n_face and n_modes-by-n_face");
    if (cell_modes != n_modes || face_modes != n_modes || cell_nodes != 4 ||
        face_nodes != 3 || cell_components != 3 || face_components != 3)
        BadArgument(
            "velocity arrays must be n_modes-by-n_host-by-n_node-by-3 for flat TET geometry");
    if (n_modes > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the mode count exceeds the native integer range");
    auto values = holder.manager->ConfiguredFieldValuesShapeDerivative(
        observations, magnetization, magnetization_jacobian,
        static_cast<int>(n_modes), cell_velocity, face_velocity);
    plhs[0] = RealTensor3Output(
        values, n_modes, n_observations, static_cast<std::size_t>(3));
}

void ChargeGramDirectionalDerivativeContractions(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "directional_derivative_contractions', parent, family, cell_velocity, "
        "face_velocity, left, right)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }

    std::size_t n_mode = 0, cell_count = 0, cell_nodes = 0;
    std::size_t cell_components = 0, face_modes = 0, face_count = 0;
    std::size_t face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor4(prhs[3], n_mode, cell_count, cell_nodes,
                                     cell_components, "cell_velocity");
    auto face_velocity = RealTensor4(prhs[4], face_modes, face_count, face_nodes,
                                     face_components, "face_velocity");
    if (n_mode == 0 || n_mode != face_modes)
        BadArgument("cell_velocity and face_velocity must have the same positive mode count");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    if (n_mode > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the derivative mode count exceeds the native integer range");
    auto left = RealVector(prhs[5], "left");
    auto right = RealVector(prhs[6], "right");
    if (left.size() != static_cast<std::size_t>(parent.n_dof) ||
        right.size() != static_cast<std::size_t>(parent.n_dof))
        BadArgument("left and right must contain one entry per charge degree of freedom");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite) ||
        !std::all_of(left.begin(), left.end(), finite) ||
        !std::all_of(right.begin(), right.end(), finite))
        BadArgument("derivative velocities and contraction vectors must be finite");
    auto values = parent.manager->DirectionalDerivativeContractions(
        family, static_cast<int>(n_mode), cell_velocity, face_velocity,
        left, right);
    if (!std::all_of(values.begin(), values.end(), finite))
        throw std::runtime_error("charge-Gram derivative contractions returned invalid values");
    plhs[0] = RealColumn(values);
}

void ChargeGramDirectionalDerivativeContractionsMany(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 7, nlhs, 1,
        "values = radia_mex('hacapk.charge_gram."
        "directional_derivative_contractions_many', parent, family, "
        "cell_velocity, face_velocity, left, right)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }

    std::size_t n_mode = 0, cell_count = 0, cell_nodes = 0;
    std::size_t cell_components = 0, face_modes = 0, face_count = 0;
    std::size_t face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor4(prhs[3], n_mode, cell_count, cell_nodes,
                                     cell_components, "cell_velocity");
    auto face_velocity = RealTensor4(prhs[4], face_modes, face_count, face_nodes,
                                     face_components, "face_velocity");
    if (n_mode == 0 || n_mode != face_modes)
        BadArgument("cell_velocity and face_velocity must have the same positive mode count");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    if (n_mode > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the derivative mode count exceeds the native integer range");

    std::size_t n_left = 0, left_size = 0;
    auto left = RealMatrix(prhs[5], n_left, left_size, "left");
    auto right = RealVector(prhs[6], "right");
    if (n_left == 0 || left_size != static_cast<std::size_t>(parent.n_dof) ||
        right.size() != static_cast<std::size_t>(parent.n_dof))
        BadArgument("left must be n_left-by-n_dof and right must contain n_dof entries");
    if (n_left > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("the left-vector count exceeds the native integer range");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite) ||
        !std::all_of(left.begin(), left.end(), finite) ||
        !std::all_of(right.begin(), right.end(), finite))
        BadArgument("derivative velocities and contraction vectors must be finite");
    auto values = parent.manager->DirectionalDerivativeContractionsMany(
        family, static_cast<int>(n_mode), static_cast<int>(n_left),
        cell_velocity, face_velocity, left, right);
    if (!std::all_of(values.begin(), values.end(), finite))
        throw std::runtime_error(
            "charge-Gram derivative contractions returned invalid values");
    plhs[0] = RealMatrixOutput(values, n_left, n_mode);
}

std::uint64_t RegisterChargeGramDerivative(
    std::unique_ptr<ChargeGramDerivativeHandle> derivative) {
    if (!derivative->manager)
        BadArgument("charge-Gram derivative construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    charge_gram_derivative_registry.emplace(handle, std::move(derivative));
    mexLock();
    return handle;
}

ChargeGramDerivativeHandle& ChargeGramDerivative(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = charge_gram_derivative_registry.find(handle);
    if (found == charge_gram_derivative_registry.end())
        BadArgument("invalid or stale HACApK charge-Gram derivative handle");
    return *found->second;
}

void ChargeGramDerivativeDestroy(int nl, mxArray**, int nr, const mxArray** in) {
    CheckArity(nr, 2, nl, 0, "hacapk.charge_gram_derivative.destroy requires one handle");
    DestroyRegistered(charge_gram_derivative_registry, Handle(in[1]),
                      "invalid or stale HACApK charge-Gram derivative handle");
}

void ChargeGramDirectionalDerivativeOperatorCreate(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "handle = radia_mex('hacapk.charge_gram.directional_derivative_operator', "
        "parent, family, cell_velocity, face_velocity, aca_eps, leaf_size, eta)");
    ChargeGramHandle& parent = ChargeGram(Handle(prhs[1]));
    const std::string family_name = Text(prhs[2], "family");
    ChargeDerivativeFamily family;
    std::size_t expected_cell_nodes = 0;
    std::size_t expected_face_nodes = 0;
    if (family_name == "hex") {
        family = ChargeDerivativeFamily::Hex;
        expected_cell_nodes = 27;
        expected_face_nodes = 9;
    } else if (family_name == "tet") {
        family = ChargeDerivativeFamily::Tet;
        expected_cell_nodes = 4;
        expected_face_nodes = 3;
    } else if (family_name == "wedge") {
        family = ChargeDerivativeFamily::Wedge;
        expected_cell_nodes = 18;
        expected_face_nodes = 9;
    } else {
        BadArgument("family must be 'hex', 'tet', or 'wedge'");
    }
    std::size_t cell_count = 0, cell_nodes = 0, cell_components = 0;
    std::size_t face_count = 0, face_nodes = 0, face_components = 0;
    auto cell_velocity = RealTensor3(
        prhs[3], cell_count, cell_nodes, cell_components, "cell_velocity");
    auto face_velocity = RealTensor3(
        prhs[4], face_count, face_nodes, face_components, "face_velocity");
    if (cell_nodes != expected_cell_nodes || cell_components != 3)
        BadArgument("cell_velocity has the wrong node count for the selected family");
    if (face_nodes != expected_face_nodes || face_components != 3)
        BadArgument("face_velocity has the wrong node count for the selected family");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(cell_velocity.begin(), cell_velocity.end(), finite) ||
        !std::all_of(face_velocity.begin(), face_velocity.end(), finite))
        BadArgument("charge-Gram velocities must contain finite values");
    RadHACApKParams params;
    const double aca_eps = Scalar(prhs[5], "aca_eps");
    const int leaf_size = IntegerScalar(prhs[6], "leaf_size");
    const double eta = Scalar(prhs[7], "eta");
    if (!(aca_eps > 0.0) || leaf_size <= 0 || !(eta > 0.0))
        BadArgument("aca_eps, leaf_size, and eta must be positive");
    params.aca_eps = aca_eps;
    params.leaf_size = leaf_size;
    params.eta = eta;
    auto holder = std::make_unique<ChargeGramDerivativeHandle>();
    holder->parent = parent.manager;
    holder->manager = parent.manager->BuildDirectionalDerivativeOperator(
        family, cell_velocity, face_velocity, params);
    if (!holder->manager)
        BadArgument("charge-Gram derivative construction returned null");
    holder->n_dof = holder->manager->GetNDOF();
    plhs[0] = Uint64Output(RegisterChargeGramDerivative(std::move(holder)));
}

void ChargeGramDerivativeEntry(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "value = radia_mex('hacapk.charge_gram_derivative.entry', handle, i, j)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const int i = PositiveInteger(prhs[2], "i");
    const int j = PositiveInteger(prhs[3], "j");
    if (i > holder.n_dof || j > holder.n_dof)
        BadArgument("charge-Gram derivative entry indices are out of range");
    plhs[0] = mxCreateDoubleScalar(
        holder.manager->GetInteractionMatrixElement(i - 1, j - 1));
}

void ChargeGramDerivativeInfo(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "info = radia_mex('hacapk.charge_gram_derivative.info', handle)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const auto& stats = holder.manager->GetStats();
    const char* fields[] = {
        "n_dof", "valid", "n_lowrank", "n_dense", "max_rank", "n_leaves",
        "compression", "build_time", "memory_mb", "dense_memory_mb"};
    plhs[0] = mxCreateStructMatrix(1, 1, 10, fields);
    mxSetField(plhs[0], 0, "n_dof", mxCreateDoubleScalar(holder.n_dof));
    mxSetField(plhs[0], 0, "valid",
               mxCreateLogicalScalar(holder.manager->IsValid()));
    mxSetField(plhs[0], 0, "n_lowrank", mxCreateDoubleScalar(stats.n_lowrank));
    mxSetField(plhs[0], 0, "n_dense", mxCreateDoubleScalar(stats.n_dense));
    mxSetField(plhs[0], 0, "max_rank", mxCreateDoubleScalar(stats.max_rank));
    mxSetField(plhs[0], 0, "n_leaves", mxCreateDoubleScalar(stats.n_leaves));
    mxSetField(plhs[0], 0, "compression", mxCreateDoubleScalar(stats.compression));
    mxSetField(plhs[0], 0, "build_time", mxCreateDoubleScalar(stats.build_time));
    mxSetField(plhs[0], 0, "memory_mb", mxCreateDoubleScalar(stats.memory_mb));
    mxSetField(plhs[0], 0, "dense_memory_mb",
               mxCreateDoubleScalar(stats.dense_memory_mb));
}

void ChargeGramDerivativeMatVecSym(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "y = radia_mex('hacapk.charge_gram_derivative.matvec_sym', handle, x)");
    ChargeGramDerivativeHandle& holder = ChargeGramDerivative(Handle(prhs[1]));
    const auto x = RealVector(prhs[2], "x");
    if (x.size() != static_cast<std::size_t>(holder.n_dof))
        BadArgument("x must have one entry per charge degree of freedom");
    std::vector<double> y(static_cast<std::size_t>(holder.n_dof));
    holder.manager->MatVecSym(x, y);
    plhs[0] = RealColumn(y);
}

rad_hdiv::FieldEvaluatorOptions FieldOptions(int nrhs, const mxArray* prhs[],
                                             int first_option, const char* usage) {
    const int count = nrhs - first_option;
    if (count != 0 && count != 6) BadArgument(std::string("usage: ") + usage);
    rad_hdiv::FieldEvaluatorOptions options;
    if (count == 6) {
        options.leaf_size = PositiveInteger(prhs[first_option], "leaf_size");
        options.theta = Scalar(prhs[first_option + 1], "theta");
        options.tree_min_sources = static_cast<std::size_t>(
            NonnegativeLong(prhs[first_option + 2], "tree_min_sources"));
        options.auto_min_work = static_cast<std::size_t>(
            NonnegativeLong(prhs[first_option + 3], "auto_min_work"));
        options.tree_relative_tolerance = Scalar(
            prhs[first_option + 4], "tree_relative_tolerance");
        options.probe_count = NonnegativeInteger(prhs[first_option + 5], "probe_count");
    }
    return options;
}

std::uint64_t RegisterField(std::shared_ptr<HDivFieldEvaluator> evaluator) {
    if (!evaluator) BadArgument("field evaluator construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    field_registry.emplace(handle, std::move(evaluator));
    mexLock();
    return handle;
}

std::shared_ptr<HDivFieldEvaluator> Field(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = field_registry.find(handle);
    if (found == field_registry.end())
        BadArgument("invalid or stale HDiv field evaluator handle");
    return found->second;
}

void DestroyField(std::uint64_t handle) {
    DestroyRegistered(field_registry, handle,
                      "invalid or stale HDiv field evaluator handle");
}

std::uint64_t RegisterPlanar(std::shared_ptr<PlanarFieldEvaluator> evaluator) {
    if (!evaluator) BadArgument("planar field evaluator construction returned null");
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const std::uint64_t handle = next_handle++;
    planar_registry.emplace(handle, std::move(evaluator));
    mexLock();
    return handle;
}

std::shared_ptr<PlanarFieldEvaluator> Planar(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = planar_registry.find(handle);
    if (found == planar_registry.end())
        BadArgument("invalid or stale planar field evaluator handle");
    return found->second;
}

void DestroyPlanar(std::uint64_t handle) {
    DestroyRegistered(planar_registry, handle,
                      "invalid or stale planar field evaluator handle");
}

void ChargeGramCreateFieldEvaluator(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 9))
        BadArgument("usage: handle = radia_mex('hacapk.charge_gram.create_field_evaluator', handle, magnetization [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto magnetization = RealVector(prhs[2], "magnetization");
    const auto options = FieldOptions(nrhs, prhs, 3,
        "handle = radia_mex('hacapk.charge_gram.create_field_evaluator', handle, magnetization [, options])");
    plhs[0] = Uint64Output(RegisterField(
        holder.manager->CreateConfiguredFieldEvaluator(magnetization, options)));
}

void HDivFieldFromTet(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    if (nlhs != 1 && nlhs != 2)
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, options])");
    if (nrhs != 5 && nrhs != 11)
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    std::size_t volume_rows = 0, volume_cols = 0;
    std::size_t surface_rows = 0, surface_cols = 0;
    auto volume = RealMatrix(prhs[1], volume_rows, volume_cols, "volume");
    auto surface = RealMatrix(prhs[2], surface_rows, surface_cols, "surface");
    if (volume_cols != 16 || surface_cols != 22 || !AllFinite(volume) || !AllFinite(surface))
        BadArgument("volume must be N-by-16 and surface must be M-by-22");
    auto image_masks = IntegerVector(prhs[3], "image_masks");
    auto image_signs = RealVector(prhs[4], "image_signs");
    const auto options = FieldOptions(nrhs, prhs, 5,
        "handle = radia_mex('hdiv.field_evaluator.from_tet', volume, surface, image_masks, image_signs [, options])");
    auto evaluator = HDivFieldEvaluator::FromTet(
        std::move(volume), std::move(surface), std::move(image_masks),
        std::move(image_signs), options);
    plhs[0] = Uint64Output(RegisterField(std::move(evaluator)));
    if (nlhs == 2) {
        const char* fields[] = {"volume_count", "surface_count"};
        plhs[1] = mxCreateStructMatrix(1, 1, 2, fields);
        mxSetField(plhs[1], 0, "volume_count", mxCreateDoubleScalar(volume_rows));
        mxSetField(plhs[1], 0, "surface_count", mxCreateDoubleScalar(surface_rows));
    }
}

void HDivFieldFromCurvedTet(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 7 && nrhs != 13))
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_curved_tet', volume, surface, gauss_points, gauss_weights, image_masks, image_signs [, options])");
    std::size_t volume_rows = 0, volume_cols = 0;
    std::size_t surface_rows = 0, surface_cols = 0;
    auto volume = RealMatrix(prhs[1], volume_rows, volume_cols, "volume");
    auto surface = RealMatrix(prhs[2], surface_rows, surface_cols, "surface");
    if (volume_cols != 34 || surface_cols != 24 || !AllFinite(volume) || !AllFinite(surface))
        BadArgument("curved volume must be N-by-34 and curved surface must be M-by-24");
    auto gauss_points = RealVector(prhs[3], "gauss_points");
    auto gauss_weights = RealVector(prhs[4], "gauss_weights");
    if (gauss_points.empty() || gauss_points.size() != gauss_weights.size() || !AllFinite(gauss_points) || !AllFinite(gauss_weights))
        BadArgument("gauss_points and gauss_weights must be nonempty and have equal lengths");
    auto options = FieldOptions(nrhs, prhs, 7,
        "handle = radia_mex('hdiv.field_evaluator.from_curved_tet', volume, surface, gauss_points, gauss_weights, image_masks, image_signs [, options])");
    plhs[0] = Uint64Output(RegisterField(HDivFieldEvaluator::FromCurvedTet(
        std::move(volume), std::move(surface), std::move(gauss_points),
        std::move(gauss_weights), IntegerVector(prhs[5], "image_masks"),
        RealVector(prhs[6], "image_signs"), options)));
}

void PlanarFieldCreate(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
               "handle = radia_mex('hdiv.planar_evaluator.create', positions, strengths, image_masks, image_signs)");
    std::size_t rows = 0, cols = 0;
    auto positions = RealMatrix(prhs[1], rows, cols, "positions");
    auto strengths = RealVector(prhs[2], "strengths");
    if (cols != 2 || strengths.size() != rows || !AllFinite(positions) || !AllFinite(strengths))
        BadArgument("positions must be N-by-2 with one strength per row");
    auto image_masks = IntegerVector(prhs[3], "image_masks");
    auto image_signs = RealVector(prhs[4], "image_signs");
    if (image_masks.size() != image_signs.size() || !AllFinite(image_signs))
        BadArgument("image_masks and image_signs must have equal lengths");
    plhs[0] = Uint64Output(RegisterPlanar(std::make_shared<PlanarFieldEvaluator>(
        std::move(positions), std::move(strengths), std::move(image_masks),
        std::move(image_signs))));
}

template <bool p2>
void BemGalerkin(int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    const int required = p2 ? 6 : 4;
    const int maximum = required + 3;
    if (nlhs != 2 || nrhs < required || nrhs > maximum)
        BadArgument(p2
            ? "usage: [SL,DL] = radia_mex('bem.assemble_sldl_p2', verts, tris, "
              "p2_nodes, dofs_per_tri, n_dof [, regular_degree, singular_n_q, n_threads])"
            : "usage: [SL,DL] = radia_mex('bem.assemble_sldl', verts, tris, "
              "p2_nodes [, regular_degree, singular_n_q, n_threads])");

    std::size_t vertex_rows = 0, vertex_cols = 0;
    const auto vertices = RealMatrix(prhs[1], vertex_rows, vertex_cols, "verts");
    if (vertex_rows == 0 || vertex_cols != 3)
        BadArgument("verts must have shape (n_vertices,3)");
    std::size_t triangle_rows = 0, triangle_cols = 0;
    const auto triangles = IntegerMatrix<std::int64_t>(
        prhs[2], triangle_rows, triangle_cols, "tris");
    if (triangle_rows == 0 || triangle_cols != 3)
        BadArgument("tris must have shape (n_triangles,3)");
    std::size_t p2_rows = 0, p2_cols = 0;
    const auto p2_nodes = RealMatrix(prhs[3], p2_rows, p2_cols, "p2_nodes");
    if (p2_rows != triangle_rows || p2_cols != 18)
        BadArgument("p2_nodes must have shape (n_triangles,18)");
    if (vertex_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        triangle_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("too many vertices or triangles");

    if (!AllFinite(vertices) || !AllFinite(p2_nodes)
        || std::any_of(triangles.begin(), triangles.end(), [vertex_rows](std::int64_t index) {
               return index < 0 || static_cast<std::size_t>(index) >= vertex_rows;
           }))
        BadArgument("BEM requires finite coordinates and valid zero-based triangle indices");
    int n_dof = static_cast<int>(vertex_rows);
    std::vector<std::int64_t> dofs;
    if constexpr (p2) {
        std::size_t dof_rows = 0, dof_cols = 0;
        dofs = IntegerMatrix<std::int64_t>(prhs[4], dof_rows, dof_cols, "dofs_per_tri");
        if (dof_rows != triangle_rows || dof_cols != 6)
            BadArgument("dofs_per_tri must have shape (n_triangles,6)");
        n_dof = PositiveInteger(prhs[5], "n_dof");
        if (std::any_of(dofs.begin(), dofs.end(), [n_dof](std::int64_t index) {
                return index < 0 || index >= n_dof;
            }))
            BadArgument("BEM requires valid zero-based DOF indices");
    }
    const int regular_degree = nrhs > required ? PositiveInteger(prhs[required], "regular_quad_degree") : 11;
    const int singular_order = nrhs > required + 1 ? PositiveInteger(prhs[required + 1], "singular_n_q") : 8;
    const int requested = nrhs > required + 2 ? NonnegativeInteger(prhs[required + 2], "n_threads") : 0;
    const int n_threads = requested == 0 ? shared_cpu_threads() : requested;

    const auto destroy = &mxDestroyArray;
    std::unique_ptr<mxArray, decltype(destroy)> sl(mxCreateDoubleMatrix(n_dof, n_dof, mxREAL), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> dl(mxCreateDoubleMatrix(n_dof, n_dof, mxREAL), destroy);
    if constexpr (p2) {
        radia::bem::AssembleSLDL_P2(
            vertices.data(), static_cast<int>(vertex_rows), triangles.data(),
            static_cast<int>(triangle_rows), p2_nodes.data(), dofs.data(), n_dof,
            regular_degree, singular_order, n_threads, mxGetDoubles(sl.get()), mxGetDoubles(dl.get()));
    } else {
        radia::bem::AssembleSLDL(
            vertices.data(), static_cast<int>(vertex_rows), triangles.data(),
            static_cast<int>(triangle_rows), p2_nodes.data(), regular_degree,
            singular_order, n_threads, mxGetDoubles(sl.get()), mxGetDoubles(dl.get()));
    }
    radia::matlab::transpose_square_in_place(sl.get());
    radia::matlab::transpose_square_in_place(dl.get());
    plhs[0] = sl.release();
    plhs[1] = dl.release();
}

void HybridSolve(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1, "x = radia_mex('hybrid_vim.solve', A, b)");
    std::size_t ar = 0, ac = 0, br = 0, bc = 0;
    const auto a = ComplexMatrix(prhs[1], ar, ac, "A");
    const auto b = ComplexMatrix(prhs[2], br, bc, "b");
    const auto result = radia::hybrid_vim::DenseSolve(
        a, MatrixDimension(ar, "matrix dimension"), MatrixDimension(ac, "matrix dimension"),
        b, MatrixDimension(br, "matrix dimension"), MatrixDimension(bc, "matrix dimension"));
    plhs[0] = ComplexMatrixOutput(result, ar, bc);
}

void HybridSchur(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 1,
        "S = radia_mex('hybrid_vim.schur', Kkk, Kke, Kek, Kee)");
    std::size_t kkr = 0, kkc = 0, ker = 0, kec = 0;
    std::size_t ekr = 0, ekc = 0, eer = 0, eec = 0;
    const auto kk = ComplexMatrix(prhs[1], kkr, kkc, "Kkk");
    const auto ke = ComplexMatrix(prhs[2], ker, kec, "Kke");
    const auto ek = ComplexMatrix(prhs[3], ekr, ekc, "Kek");
    const auto ee = ComplexMatrix(prhs[4], eer, eec, "Kee");
    const auto result = radia::hybrid_vim::DenseSchurComplement(
        kk, MatrixDimension(kkr, "matrix dimension"), MatrixDimension(kkc, "matrix dimension"),
        ke, MatrixDimension(ker, "matrix dimension"), MatrixDimension(kec, "matrix dimension"),
        ek, MatrixDimension(ekr, "matrix dimension"), MatrixDimension(ekc, "matrix dimension"),
        ee, MatrixDimension(eer, "matrix dimension"), MatrixDimension(eec, "matrix dimension"));
    plhs[0] = ComplexMatrixOutput(result, kkr, kkc);
}

void HybridScalar(std::string_view command, int nlhs, mxArray* plhs[],
                  int nrhs, const mxArray* prhs[]) {
    Complex result;
    if (command == "hybrid_vim.skin_impedance") {
        CheckArity(nrhs, 4, nlhs, 1,
            "z = radia_mex('hybrid_vim.skin_impedance', s, sigma, mu)");
        result = radia::hybrid_vim::SkinImpedance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "sigma"),
            Scalar(prhs[3], "mu"));
    } else if (command == "hybrid_vim.sibc_admittance_tail") {
        CheckArity(nrhs, 5, nlhs, 1,
            "y = radia_mex('hybrid_vim.sibc_admittance_tail', s, measure, sigma, mu)");
        result = radia::hybrid_vim::SIBCAdmittanceTail(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "surface_measure"),
            Scalar(prhs[3], "sigma"), Scalar(prhs[4], "mu"));
    } else if (command == "hybrid_vim.sibc_termination_impedance") {
        CheckArity(nrhs, 4, nlhs, 1,
            "z = radia_mex('hybrid_vim.sibc_termination_impedance', s, k_sibc, d)");
        result = radia::hybrid_vim::SIBCSchurTerminationImpedance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "k_sibc"),
            Scalar(prhs[3], "d"));
    } else {
        CheckArity(nrhs, 4, nlhs, 1,
            "y = radia_mex('hybrid_vim.sibc_termination_admittance', s, k_sibc, d)");
        result = radia::hybrid_vim::SIBCSchurTerminationAdmittance(
            ComplexScalar(prhs[1], "s"), Scalar(prhs[2], "k_sibc"),
            Scalar(prhs[3], "d"));
    }
    plhs[0] = ComplexScalarOutput(result);
}

void BiotSavartSegments(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 2)
        BadArgument("usage: [real, imaginary] = radia_mex('biot_savart.a_segments_complex', segments, obs, I_re, I_im [, n_threads])");
    std::size_t segment_count = 0, endpoints = 0, axes = 0;
    const auto segments = RealTensor3(prhs[1], segment_count, endpoints, axes, "segments");
    std::size_t obs_count = 0, columns = 0;
    const auto obs = RealMatrix(prhs[2], obs_count, columns, "obs");
    const auto current_re = RealVector(prhs[3], "I_re");
    const auto current_im = RealVector(prhs[4], "I_im");
    if (segment_count == 0 || endpoints != 2 || axes != 3 || obs_count == 0 || columns != 3
        || current_re.size() != segment_count || current_im.size() != segment_count)
        BadArgument("expected N-by-2-by-3 segments, M-by-3 observations and N currents");
    const int ns = MatrixDimension(segment_count, "segment count");
    const int np = MatrixDimension(obs_count, "observation count");
    const int requested = nrhs == 6 ? NonnegativeInteger(prhs[5], "n_threads") : 0;
    const int threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> out_re(obs.size()), out_im(obs.size());
    radia::bs::AFromSegmentsComplex(
        segments.data(), ns, obs.data(), np, current_re.data(), current_im.data(),
        out_re.data(), out_im.data(), threads);
    plhs[0] = RealMatrixOutput(out_re, obs_count, 3);
    plhs[1] = RealMatrixOutput(out_im, obs_count, 3);
}

template <bool potential>
void BiotSavartTriangles(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs != 5 && nrhs != 6) || nlhs != 2)
        BadArgument("usage: [real, imaginary] = radia_mex('biot_savart.<a|b>_triangles_complex', vertices, J_re, J_im, obs [, n_threads])");
    std::size_t triangle_count = 0, corners = 0, axes = 0;
    const auto vertices = RealTensor3(prhs[1], triangle_count, corners, axes, "vertices");
    std::size_t re_rows = 0, re_cols = 0, im_rows = 0, im_cols = 0;
    const auto current_re = RealMatrix(prhs[2], re_rows, re_cols, "J_re");
    const auto current_im = RealMatrix(prhs[3], im_rows, im_cols, "J_im");
    std::size_t obs_count = 0, columns = 0;
    const auto obs = RealMatrix(prhs[4], obs_count, columns, "obs");
    if (triangle_count == 0 || corners != 3 || axes != 3 || obs_count == 0 || columns != 3
        || re_rows != triangle_count || im_rows != triangle_count || re_cols != 3 || im_cols != 3)
        BadArgument("expected N-by-3-by-3 vertices, N-by-3 currents and M-by-3 observations");
    const int nt = MatrixDimension(triangle_count, "triangle count");
    const int np = MatrixDimension(obs_count, "observation count");
    const int requested = nrhs == 6 ? NonnegativeInteger(prhs[5], "n_threads") : 0;
    const int threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> out_re(obs.size()), out_im(obs.size());
    constexpr auto evaluate = potential ? radia::bs::AFromTrianglesComplex : radia::bs::BFromTrianglesComplex;
    evaluate(vertices.data(), nt, current_re.data(), current_im.data(), obs.data(), np,
             out_re.data(), out_im.data(), threads);
    plhs[0] = RealMatrixOutput(out_re, obs_count, 3);
    plhs[1] = RealMatrixOutput(out_im, obs_count, 3);
}

void RadiaEquivalenceSource(std::string_view command, int nlhs, mxArray* plhs[],
                            int nrhs, const mxArray* prhs[]) {
    if (command == "equivalence.static_h") {
        if ((nrhs != 6 && nrhs != 7) || nlhs != 1)
            BadArgument("usage: H = radia_mex('equivalence.static_h', centroids, normals, areas, H_surf, obs [, n_threads])");
        std::size_t face_rows = 0, face_cols = 0, normal_rows = 0, normal_cols = 0;
        std::size_t field_rows = 0, field_cols = 0, obs_rows = 0, obs_cols = 0;
        auto centroids = RealMatrix(prhs[1], face_rows, face_cols, "centroids");
        auto normals = RealMatrix(prhs[2], normal_rows, normal_cols, "normals");
        auto areas = RealVector(prhs[3], "areas");
        auto H_surf = RealMatrix(prhs[4], field_rows, field_cols, "H_surf");
        auto obs = RealMatrix(prhs[5], obs_rows, obs_cols, "obs");
        if (face_cols != 3 || normal_cols != 3 || field_cols != 3 || obs_cols != 3 ||
            normal_rows != face_rows || areas.size() != face_rows || field_rows != face_rows)
            BadArgument("centroids, normals, H_surf, and obs must be count-by-3; face arrays must match");
        const int requested = nrhs == 7 ? NonnegativeInteger(prhs[6], "n_threads") : 0;
        const int n_threads = requested == 0 ? shared_cpu_threads() : requested;
        std::vector<double> output(obs_rows * 3, 0.0);
        radia::eqsrc::EvaluateStaticH(
            centroids.data(), normals.data(), areas.data(), H_surf.data(),
            MatrixDimension(face_rows, "centroids"), obs.data(),
            MatrixDimension(obs_rows, "obs"), output.data(), n_threads);
        plhs[0] = RealMatrixOutput(output, obs_rows, 3);
        return;
    }

    if ((nrhs != 10 && nrhs != 11) || nlhs != 4)
        BadArgument("usage: [Ere,Eim,Hre,Him] = radia_mex('equivalence.harmonic', centroids, normals, areas, Ere, Eim, Hre, Him, obs, omega [, n_threads])");
    std::size_t face_rows = 0, face_cols = 0, normal_rows = 0, normal_cols = 0;
    std::size_t er_rows = 0, er_cols = 0, ei_rows = 0, ei_cols = 0;
    std::size_t hr_rows = 0, hr_cols = 0, hi_rows = 0, hi_cols = 0;
    std::size_t obs_rows = 0, obs_cols = 0;
    auto centroids = RealMatrix(prhs[1], face_rows, face_cols, "centroids");
    auto normals = RealMatrix(prhs[2], normal_rows, normal_cols, "normals");
    auto areas = RealVector(prhs[3], "areas");
    auto E_re = RealMatrix(prhs[4], er_rows, er_cols, "E_re");
    auto E_im = RealMatrix(prhs[5], ei_rows, ei_cols, "E_im");
    auto H_re = RealMatrix(prhs[6], hr_rows, hr_cols, "H_re");
    auto H_im = RealMatrix(prhs[7], hi_rows, hi_cols, "H_im");
    auto obs = RealMatrix(prhs[8], obs_rows, obs_cols, "obs");
    const double omega = Scalar(prhs[9], "omega");
    if (omega <= 0.0)
        BadArgument("omega must be positive for equivalence.harmonic");
    if (face_cols != 3 || normal_cols != 3 || er_cols != 3 || ei_cols != 3 ||
        hr_cols != 3 || hi_cols != 3 || obs_cols != 3 ||
        normal_rows != face_rows || areas.size() != face_rows ||
        er_rows != face_rows || ei_rows != face_rows ||
        hr_rows != face_rows || hi_rows != face_rows)
        BadArgument("all equivalence face arrays must have matching count-by-3 shapes");
    const int requested = nrhs == 11 ? NonnegativeInteger(prhs[10], "n_threads") : 0;
    const int n_threads = requested == 0 ? shared_cpu_threads() : requested;
    std::vector<double> E_re_out(obs_rows * 3, 0.0), E_im_out(obs_rows * 3, 0.0);
    std::vector<double> H_re_out(obs_rows * 3, 0.0), H_im_out(obs_rows * 3, 0.0);
    radia::eqsrc::EvaluateHarmonic(
        centroids.data(), normals.data(), areas.data(), E_re.data(), E_im.data(),
        H_re.data(), H_im.data(), MatrixDimension(face_rows, "centroids"),
        obs.data(), MatrixDimension(obs_rows, "obs"), omega,
        E_re_out.data(), E_im_out.data(), H_re_out.data(), H_im_out.data(), n_threads);
    plhs[0] = RealMatrixOutput(E_re_out, obs_rows, 3);
    plhs[1] = RealMatrixOutput(E_im_out, obs_rows, 3);
    plhs[2] = RealMatrixOutput(H_re_out, obs_rows, 3);
    plhs[3] = RealMatrixOutput(H_im_out, obs_rows, 3);
}

void EVRSTMethodAlgebra(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "out = radia_mex('evrs.tmethod', curl_map, div_map, grad_map, "
        "evrs_map, resistance_current, inductance_current, port_current)");

    std::size_t curl_rows = 0, curl_cols = 0;
    std::size_t div_rows = 0, div_cols = 0;
    std::size_t grad_rows = 0, grad_cols = 0;
    std::size_t evrs_rows = 0, evrs_cols = 0;
    std::size_t resistance_rows = 0, resistance_cols = 0;
    std::size_t inductance_rows = 0, inductance_cols = 0;
    std::size_t port_rows = 0, port_cols = 0;

    const auto curl = RealMatrix(prhs[1], curl_rows, curl_cols, "curl_map");
    const auto div = RealMatrix(prhs[2], div_rows, div_cols, "div_map");
    const auto grad = RealMatrix(prhs[3], grad_rows, grad_cols, "grad_map");
    const auto evrs = RealMatrix(prhs[4], evrs_rows, evrs_cols, "evrs_map");
    const auto resistance = RealMatrix(prhs[5], resistance_rows, resistance_cols,
                                        "resistance_current");
    const auto inductance = RealMatrix(prhs[6], inductance_rows, inductance_cols,
                                       "inductance_current");
    const auto port = RealMatrix(prhs[7], port_rows, port_cols, "port_current");

    const auto r = radia::evrs::BuildTMethodAlgebra(
        curl, MatrixDimension(curl_rows, "curl_map rows"),
        MatrixDimension(curl_cols, "curl_map columns"),
        div, MatrixDimension(div_rows, "div_map rows"),
        MatrixDimension(div_cols, "div_map columns"),
        grad, MatrixDimension(grad_rows, "grad_map rows"),
        MatrixDimension(grad_cols, "grad_map columns"),
        evrs, MatrixDimension(evrs_rows, "evrs_map rows"),
        MatrixDimension(evrs_cols, "evrs_map columns"),
        resistance, MatrixDimension(resistance_rows, "resistance rows"),
        MatrixDimension(resistance_cols, "resistance columns"),
        inductance, MatrixDimension(inductance_rows, "inductance rows"),
        MatrixDimension(inductance_cols, "inductance columns"),
        port, MatrixDimension(port_rows, "port rows"),
        MatrixDimension(port_cols, "port columns"));

    const char* fields[] = {
        "current_evrs", "resistance_t", "inductance_t", "resistance_evrs",
        "inductance_evrs", "port_t", "port_evrs", "diagnostics"};
    plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(plhs[0], 0, "current_evrs",
               RealMatrixOutput(r.current_evrs, r.n_current, r.n_evrs));
    mxSetField(plhs[0], 0, "resistance_t",
               RealMatrixOutput(r.resistance_t, r.n_t, r.n_t));
    mxSetField(plhs[0], 0, "inductance_t",
               RealMatrixOutput(r.inductance_t, r.n_t, r.n_t));
    mxSetField(plhs[0], 0, "resistance_evrs",
               RealMatrixOutput(r.resistance_evrs, r.n_evrs, r.n_evrs));
    mxSetField(plhs[0], 0, "inductance_evrs",
               RealMatrixOutput(r.inductance_evrs, r.n_evrs, r.n_evrs));
    mxSetField(plhs[0], 0, "port_t",
               RealMatrixOutput(r.port_t, r.n_t, r.n_ports));
    mxSetField(plhs[0], 0, "port_evrs",
               RealMatrixOutput(r.port_evrs, r.n_evrs, r.n_ports));

    const char* diagnostic_fields[] = {
        "n_current", "n_t", "n_phi", "n_evrs", "n_ports", "n_rho",
        "div_curl_norm", "div_evrs_norm", "resistance_gauge_norm",
        "inductance_gauge_norm", "port_gauge_norm", "resistance_symmetry_norm",
        "inductance_symmetry_norm", "evrs_resistance_symmetry_norm",
        "evrs_inductance_symmetry_norm", "evrs_resistance_galerkin_residual",
        "evrs_inductance_galerkin_residual"};
    mxArray* diagnostics = mxCreateStructMatrix(1, 1, 17, diagnostic_fields);
    mxSetField(diagnostics, 0, "n_current", mxCreateDoubleScalar(r.n_current));
    mxSetField(diagnostics, 0, "n_t", mxCreateDoubleScalar(r.n_t));
    mxSetField(diagnostics, 0, "n_phi", mxCreateDoubleScalar(r.n_phi));
    mxSetField(diagnostics, 0, "n_evrs", mxCreateDoubleScalar(r.n_evrs));
    mxSetField(diagnostics, 0, "n_ports", mxCreateDoubleScalar(r.n_ports));
    mxSetField(diagnostics, 0, "n_rho", mxCreateDoubleScalar(r.n_rho));
    mxSetField(diagnostics, 0, "div_curl_norm",
               mxCreateDoubleScalar(r.div_curl_norm));
    mxSetField(diagnostics, 0, "div_evrs_norm",
               mxCreateDoubleScalar(r.div_evrs_norm));
    mxSetField(diagnostics, 0, "resistance_gauge_norm",
               mxCreateDoubleScalar(r.resistance_gauge_norm));
    mxSetField(diagnostics, 0, "inductance_gauge_norm",
               mxCreateDoubleScalar(r.inductance_gauge_norm));
    mxSetField(diagnostics, 0, "port_gauge_norm",
               mxCreateDoubleScalar(r.port_gauge_norm));
    mxSetField(diagnostics, 0, "resistance_symmetry_norm",
               mxCreateDoubleScalar(r.resistance_symmetry_norm));
    mxSetField(diagnostics, 0, "inductance_symmetry_norm",
               mxCreateDoubleScalar(r.inductance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_resistance_symmetry_norm",
               mxCreateDoubleScalar(r.evrs_resistance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_inductance_symmetry_norm",
               mxCreateDoubleScalar(r.evrs_inductance_symmetry_norm));
    mxSetField(diagnostics, 0, "evrs_resistance_galerkin_residual",
               mxCreateDoubleScalar(r.evrs_resistance_galerkin_residual));
    mxSetField(diagnostics, 0, "evrs_inductance_galerkin_residual",
               mxCreateDoubleScalar(r.evrs_inductance_galerkin_residual));
    mxSetField(plhs[0], 0, "diagnostics", diagnostics);
}

void StreamACATSVD(int nlhs, mxArray* plhs[], int nrhs,
                   const mxArray* prhs[]) {
    CheckArity(nrhs, 5, nlhs, 4,
        "[U,S,V,k_aca] = radia_mex('stream.aca_tsvd', A, modes, kmax, aca_eps)");
    std::size_t rows = 0, cols = 0;
    const auto matrix = RealMatrix(prhs[1], rows, cols, "A");
    if (rows == 0 || cols == 0 ||
        rows > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        cols > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("A must be a nonempty matrix with native integer dimensions");
    const int modes = PositiveInteger(prhs[2], "modes");
    const int kmax = NonnegativeInteger(prhs[3], "kmax");
    const double aca_eps = Scalar(prhs[4], "aca_eps");
    if (aca_eps <= 0.0)
        BadArgument("aca_eps must be positive");
    if (!std::all_of(matrix.begin(), matrix.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("A must contain finite values");

    const int row_count = static_cast<int>(rows);
    const int col_count = static_cast<int>(cols);
    const auto result = radia::stream_function::ACATSVD(
        row_count, col_count,
        [&matrix, col_count](int row, int col) {
            return matrix[static_cast<std::size_t>(row) * col_count + col];
        }, modes, kmax, aca_eps);
    plhs[0] = RealMatrixOutput(result.U, result.M, result.modes);
    plhs[1] = RealColumn(result.S);
    plhs[2] = RealMatrixOutput(result.V, result.N, result.modes);
    plhs[3] = mxCreateDoubleScalar(result.k_aca);
}

enum class EnergyOperation { Forward, Commit, StoredEnergy };

std::uint64_t RegisterEnergy(std::unique_ptr<EnergyStopMaterial> material) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    energy_registry.emplace(handle, std::move(material));
    mexLock();
    return handle;
}

const EnergyStopMaterial& Energy(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = energy_registry.find(handle);
    if (found == energy_registry.end())
        BadArgument("invalid or stale energy-stop material handle");
    return *found->second;
}

void EnergyDestroy(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "radia_mex('energy_stop.destroy', handle)");
    DestroyRegistered(energy_registry, Handle(in[1]), "invalid or stale energy-stop material handle");
}

void EnergyCreate(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 8, nlhs, 1,
        "h = radia_mex('energy_stop.create', eta, table_r, table_g, offsets, gamma, alpha, b_max)");
    auto material = std::make_unique<EnergyStopMaterial>(
        RealVector(prhs[1], "eta"), RealVector(prhs[2], "table_r"),
        RealVector(prhs[3], "table_g"), IntegerVector(prhs[4], "offsets"),
        RealVector(prhs[5], "gamma"), Scalar(prhs[6], "alpha"),
        Scalar(prhs[7], "b_max"));
    plhs[0] = Uint64Output(RegisterEnergy(std::move(material)));
}

void EnergyInfo(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1, "info = radia_mex('energy_stop.info', handle)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    const char* fields[] = {"alpha", "b_max", "nu_bound", "branch_count",
                            "state_size", "eta", "gamma"};
    plhs[0] = mxCreateStructMatrix(1, 1, 7, fields);
    mxSetField(plhs[0], 0, "alpha", mxCreateDoubleScalar(material.Alpha()));
    mxSetField(plhs[0], 0, "b_max", mxCreateDoubleScalar(material.BMax()));
    mxSetField(plhs[0], 0, "nu_bound", mxCreateDoubleScalar(material.NuBound()));
    mxSetField(plhs[0], 0, "branch_count",
               mxCreateDoubleScalar(static_cast<double>(material.BranchCount())));
    mxSetField(plhs[0], 0, "state_size",
               mxCreateDoubleScalar(static_cast<double>(material.StateSize())));
    mxSetField(plhs[0], 0, "eta", RealRow(material.Eta()));
    mxSetField(plhs[0], 0, "gamma", RealRow(material.Gamma()));
}

void EnergyState0(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1, "state = radia_mex('energy_stop.state0', handle)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    plhs[0] = mxCreateDoubleMatrix(1, material.StateSize(), mxREAL);
    material.State0(mxGetDoubles(plhs[0]));
}

void EnergyBatch(EnergyOperation operation, int nlhs, mxArray* plhs[], int nrhs,
                 const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "out = radia_mex('energy_stop.<forward|commit|stored_energy>', handle, B, states)");
    const EnergyStopMaterial& material = Energy(Handle(prhs[1]));
    std::size_t b_rows = 0, b_cols = 0, s_rows = 0, s_cols = 0;
    const auto b = RealMatrix(prhs[2], b_rows, b_cols, "B");
    const auto states = RealMatrix(prhs[3], s_rows, s_cols, "states");
    if (b_cols != 3)
        BadArgument("B must have shape count-by-3");
    if (s_rows != b_rows || s_cols != material.StateSize())
        BadArgument("states must have shape count-by-state_size");
    if (b_rows > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        BadArgument("batch is too large");
    const int count = static_cast<int>(b_rows);
    if (operation == EnergyOperation::Forward) {
        std::vector<double> result(b_rows * 3);
        material.ForwardBatch(b.data(), states.data(), count, result.data());
        plhs[0] = RealMatrixOutput(result, b_rows, 3);
    } else if (operation == EnergyOperation::Commit) {
        std::vector<double> result(b_rows * material.StateSize());
        material.CommitBatch(b.data(), states.data(), count, result.data());
        plhs[0] = RealMatrixOutput(result, b_rows, material.StateSize());
    } else {
        plhs[0] = mxCreateDoubleMatrix(b_rows, 1, mxREAL);
        material.StoredEnergyBatch(b.data(), states.data(), count, mxGetDoubles(plhs[0]));
    }
}

void BeamOrbit3D(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "radia_mex('beam.orbit.track_reference_3d', config)");
    if (!mxIsStruct(in[1]) || mxGetNumberOfElements(in[1]) != 1)
        BadArgument("orbit config must be a scalar struct");
    const auto* token = mxGetField(in[1], 0, "radia_object");
    if (!token)
        BadArgument("orbit config requires a checked Radia object handle");
    const std::lock_guard<std::mutex> guard(registry_mutex);
    const int key = CheckedRadiaObject(Handle(token)).key;
    radia::matlab::beam::TrackReferenceOrbit3DCommand(key, nlhs, out, nrhs, in);
}

void BeamOrbitToPlane(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "radia_mex('beam.orbit.track_reference_to_plane', field, config)");
    if (!mxIsStruct(in[2]) || mxGetNumberOfElements(in[2]) != 1)
        BadArgument("orbit config must be a scalar struct");
    const auto field = Field(Handle(in[1]));
    const auto* object = mxGetField(in[2], 0, "radia_object");
    const std::lock_guard<std::mutex> guard(registry_mutex);
    const int key = object && !mxIsEmpty(object) ? CheckedRadiaObject(Handle(object)).key : -1;
    radia::matlab::beam::BeamTrackReferenceOrbitToPlane(field, key, nlhs, out, nrhs, in);
}

void HDivFieldFromCloud(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 5 && nrhs != 11))
        BadArgument("usage: handle = radia_mex('hdiv.field_evaluator.from_cloud', xyz, strength, image_masks, image_signs [, leaf_size, theta, tree_min_sources, auto_min_work, tree_relative_tolerance, probe_count])");
    std::size_t rows = 0, cols = 0;
    auto xyz = RealMatrix(prhs[1], rows, cols, "xyz");
    if (cols != 3)
        BadArgument("xyz must be N-by-3");
    auto strength = RealVector(prhs[2], "strength");
    if (strength.size() != rows || !AllFinite(xyz) || !AllFinite(strength))
        BadArgument("strength must have one entry per xyz row");
    const auto options = FieldOptions(nrhs, prhs, 5,
        "handle = radia_mex('hdiv.field_evaluator.from_cloud', xyz, strength, image_masks, image_signs [, options])");
    plhs[0] = Uint64Output(RegisterField(HDivFieldEvaluator::FromCloud(
        std::move(xyz), std::move(strength), IntegerVector(prhs[3], "image_masks"),
        RealVector(prhs[4], "image_signs"), options)));
}

void AffineCellSelfEnergyShapeDerivative(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "result = radia_mex('hdiv.affine_cell_self_energy_shape_derivative', "
        "cell_type, nodes, velocities)");
    const std::string cell_type = Text(prhs[1], "cell_type");
    const int kind = cell_type == "tet" ? 0 :
                     cell_type == "hex" ? 1 :
                     cell_type == "wedge" ? 2 : -1;
    if (kind < 0)
        BadArgument("cell_type must be 'tet', 'hex', or 'wedge'");
    const std::size_t node_count = kind == 0 ? 4u : (kind == 1 ? 8u : 6u);

    std::size_t node_rows = 0, node_cols = 0;
    auto nodes = RealMatrix(prhs[2], node_rows, node_cols, "nodes");
    if (node_rows != node_count || node_cols != 3)
        BadArgument("nodes must have shape element_nodes-by-3");

    std::size_t mode_count = 0, velocity_nodes = 0, components = 0;
    const auto velocities = RealTensor3(prhs[3], mode_count, velocity_nodes, components, "velocities");
    if (mode_count == 0 || mode_count > INT_MAX || velocity_nodes != node_count || components != 3
        || !AllFinite(nodes) || !AllFinite(velocities))
        BadArgument("nodes and velocities must be finite, with velocities shaped modes-by-nodes-by-3");

    const auto result = rad_hdiv::AffineCellSelfEnergyShapeDerivative(
        kind, nodes, velocities, static_cast<int>(mode_count));
    if (result.size() != mode_count + 1)
        throw std::runtime_error(
            "affine self-energy derivative returned an invalid result size");
    const char* fields[] = {"value", "derivative"};
    plhs[0] = mxCreateStructMatrix(1, 1, 2, fields);
    mxSetField(plhs[0], 0, "value", mxCreateDoubleScalar(result[0]));
    auto* derivative = mxCreateDoubleMatrix(mode_count, 1, mxREAL);
    std::copy(result.begin() + 1, result.end(), mxGetDoubles(derivative));
    mxSetField(plhs[0], 0, "derivative", derivative);
}

void ChargeGramCreatePlanarFieldEvaluator(int nlhs, mxArray* plhs[], int nrhs,
                                          const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "handle = radia_mex('hacapk.charge_gram.create_planar_field_evaluator', handle, magnetization)");
    ChargeGramHandle& holder = ChargeGram(Handle(prhs[1]));
    auto magnetization = RealVector(prhs[2], "magnetization");
    plhs[0] = Uint64Output(RegisterPlanar(
        holder.manager->CreateConfiguredPlanarFieldEvaluator(magnetization)));
}

void HDivFieldAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument(
            "handle = radia_mex('hdiv.field_evaluator.as_coefficient', "
            "evaluator_handle [, algorithm])");
    const auto evaluator = Field(Handle(prhs[1]));
    const std::string algorithm =
        nrhs == 3 ? Text(prhs[2], "algorithm") : "direct";
    auto coefficient =
        std::make_shared<radia::ngsolve_bridge::HDivFieldCoefficient>(
            evaluator, algorithm);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void HDivFieldCandidateAlgorithm(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "algorithm = radia_mex('hdiv.field_evaluator.candidate_algorithm', handle, n_observations)");
    const auto evaluator = Field(Handle(prhs[1]));
    plhs[0] = TextOutput(HDivFieldEvaluator::AlgorithmName(
        evaluator->AlgorithmFor(static_cast<std::size_t>(NonnegativeLong(
            prhs[2], "n_observations")))));
}

void HDivFieldDestroy(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('hdiv.field_evaluator.destroy', handle)");
    DestroyField(Handle(prhs[1]));
}

void HDivFieldField(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    if ((nrhs != 3 && nrhs != 4) || nlhs != 1)
        BadArgument("usage: value = radia_mex('hdiv.field_evaluator.field', handle, observations [, algorithm])");
    const auto evaluator = Field(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto observations = RealMatrix(prhs[2], rows, cols, "observations");
    if (cols != 3) BadArgument("observations must be N-by-3");
    const auto algorithm = nrhs == 4
        ? HDivFieldEvaluator::ParseAlgorithm(Text(prhs[3], "algorithm"))
        : HDivFieldEvaluator::Algorithm::Auto;
    std::vector<double> output(rows * 3, 0.0);
    evaluator->Evaluate(observations.data(), rows, output.data(), algorithm);
    plhs[0] = RealMatrixOutput(output, rows, 3);
}

void HDivFieldGradient(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
        "gradient = radia_mex('hdiv.field_evaluator.field_gradient', "
        "handle, observations)");
    const auto evaluator = Field(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto observations = RealMatrix(prhs[2], rows, cols, "observations");
    if (cols != 3) BadArgument("observations must be N-by-3");
    std::vector<double> gradient(rows * 9, 0.0);
    evaluator->EvaluateGradient(observations.data(), rows, gradient.data());
    plhs[0] = RealTensor3Output(gradient, rows, 3, 3);
}

void HDivFieldLastAlgorithm(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "algorithm = radia_mex('hdiv.field_evaluator.last_algorithm', handle)");
    const auto evaluator = Field(Handle(prhs[1]));
    plhs[0] = TextOutput(HDivFieldEvaluator::AlgorithmName(evaluator->LastAlgorithm()));
}

void HDivFieldStats(int nlhs, mxArray* plhs[], int nrhs,
                    const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hdiv.field_evaluator.stats', handle)");
    const auto evaluator = Field(Handle(prhs[1]));
    double lower[3] = {0.0, 0.0, 0.0}, upper[3] = {0.0, 0.0, 0.0};
    evaluator->Bounds(lower, upper);
    const char* fields[] = {"source_count", "image_count", "tree_nodes", "leaf_size",
                            "theta", "tree_min_sources", "auto_min_work",
                            "tree_relative_tolerance", "probe_count",
                            "source_representation", "last_algorithm", "bounds_min", "bounds_max"};
    plhs[0] = mxCreateStructMatrix(1, 1, 13, fields);
    mxSetField(plhs[0], 0, "source_count", mxCreateDoubleScalar(evaluator->SourceCount()));
    mxSetField(plhs[0], 0, "image_count", mxCreateDoubleScalar(evaluator->ImageCount()));
    mxSetField(plhs[0], 0, "tree_nodes", mxCreateDoubleScalar(evaluator->TreeNodeCount()));
    mxSetField(plhs[0], 0, "leaf_size", mxCreateDoubleScalar(evaluator->LeafSize()));
    mxSetField(plhs[0], 0, "theta", mxCreateDoubleScalar(evaluator->Theta()));
    mxSetField(plhs[0], 0, "tree_min_sources", mxCreateDoubleScalar(evaluator->TreeMinSources()));
    mxSetField(plhs[0], 0, "auto_min_work", mxCreateDoubleScalar(evaluator->AutoMinWork()));
    mxSetField(plhs[0], 0, "tree_relative_tolerance",
               mxCreateDoubleScalar(evaluator->TreeRelativeTolerance()));
    mxSetField(plhs[0], 0, "probe_count", mxCreateDoubleScalar(evaluator->ProbeCount()));
    mxSetField(plhs[0], 0, "source_representation", TextOutput(evaluator->SourceRepresentation()));
    mxSetField(plhs[0], 0, "last_algorithm",
               TextOutput(HDivFieldEvaluator::AlgorithmName(evaluator->LastAlgorithm())));
    mxSetField(plhs[0], 0, "bounds_min", RealRow({lower[0], lower[1], lower[2]}));
    mxSetField(plhs[0], 0, "bounds_max", RealRow({upper[0], upper[1], upper[2]}));
}

void PlanarFieldAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    CheckArity(nrhs, 6, nlhs, 1,
        "handle = radia_mex('hdiv.planar_evaluator.as_coefficient', "
        "evaluator_handle, source_angle, target_angle, center_x, center_y)");
    const auto evaluator = Planar(Handle(prhs[1]));
    auto coefficient =
        std::make_shared<radia::ngsolve_bridge::PlanarHDivFieldCoefficient>(
            evaluator, Scalar(prhs[2], "source_angle"),
            Scalar(prhs[3], "target_angle"),
            Scalar(prhs[4], "center_x"), Scalar(prhs[5], "center_y"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void PlanarFieldEvaluate(const std::string& command, int nlhs, mxArray* plhs[],
                         int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 1,
               "value = radia_mex('hdiv.planar_evaluator.<field|az>', handle, points)");
    const auto evaluator = Planar(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[2], rows, cols, "points");
    if (cols != 2) BadArgument("points must be N-by-2");
    if (command == "hdiv.planar_evaluator.field") {
        std::vector<double> output(rows * 2, 0.0);
        evaluator->EvaluateField(points.data(), rows, output.data());
        plhs[0] = RealMatrixOutput(output, rows, 2);
    } else {
        std::vector<double> output(rows, 0.0);
        evaluator->EvaluateAz(points.data(), rows, output.data());
        plhs[0] = RealColumn(output);
    }
}

void PlanarFieldDestroy(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('hdiv.planar_evaluator.destroy', handle)");
    DestroyPlanar(Handle(prhs[1]));
}

void PlanarFieldStats(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "stats = radia_mex('hdiv.planar_evaluator.stats', handle)");
    const auto evaluator = Planar(Handle(prhs[1]));
    const char* fields[] = {"base_source_count", "source_count", "image_count"};
    plhs[0] = mxCreateStructMatrix(1, 1, 3, fields);
    mxSetField(plhs[0], 0, "base_source_count", mxCreateDoubleScalar(evaluator->BaseSourceCount()));
    mxSetField(plhs[0], 0, "source_count", mxCreateDoubleScalar(evaluator->SourceCount()));
    mxSetField(plhs[0], 0, "image_count", mxCreateDoubleScalar(evaluator->ImageCount()));
}

std::uint64_t RegisterStateSpace(std::unique_ptr<NativeStateSpaceHandle> state_space) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    state_space_registry.emplace(handle, std::move(state_space));
    mexLock();
    return handle;
}

NativeStateSpaceHandle& StateSpace(std::uint64_t handle) {
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto found = state_space_registry.find(handle);
    if (found == state_space_registry.end())
        BadArgument("invalid or stale Simulink state-space handle");
    return *found->second;
}

void SimulinkStateSpaceDestroy(int nl, mxArray**, int nr, const mxArray** in) {
    CheckArity(nr, 2, nl, 0, "simulink.state_space.destroy requires one handle");
    DestroyRegistered(state_space_registry, Handle(in[1]),
                      "invalid or stale Simulink state-space handle");
}

bool AllFinite(const std::vector<double>& values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
}

StateSpaceEvaluation ReadStateSpaceEvaluation(
    const NativeStateSpaceHandle& holder, int nrhs, const mxArray* prhs[]) {
    const bool family =
        holder.kind == NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
    if ((family && nrhs != 4) || (!family && nrhs != 3))
        BadArgument(family
                        ? "periodic angle-family evaluation requires coordinate and u"
                        : "static state-space evaluation requires only u");
    const double coordinate = family ? Scalar(prhs[2], "coordinate") : 0.0;
    auto input = RealVector(prhs[family ? 3 : 2], "u");
    if (input.size() != holder.input_size)
        BadArgument("u must contain exactly the state-space input dimension");
    if (!AllFinite(input))
        BadArgument("u must contain finite values");
    StateSpaceEvaluation evaluation;
    evaluation.input = std::move(input);
    if (family)
        evaluation.interpolation =
            StateSpaceFamilyInterpolation(holder, coordinate);
    return evaluation;
}

void SimulinkStateSpaceCreate(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 6 && nrhs != 11))
        BadArgument(
            "usage: h = radia_mex('simulink.state_space.create', A, B, C, D, x0) "
            "or h = radia_mex('simulink.state_space.create', grid, period, "
            "A_family, B_family, C_family, D_family, Q_family, R_family, "
            "S_family, x0)");

    if (nrhs == 11) {
        const auto grid = RealVector(prhs[1], "grid");
        const double period = Scalar(prhs[2], "period");
        std::size_t a_rows = 0, a_cols = 0, a_snapshots = 0;
        std::size_t b_rows = 0, b_cols = 0, b_snapshots = 0;
        std::size_t c_rows = 0, c_cols = 0, c_snapshots = 0;
        std::size_t d_rows = 0, d_cols = 0, d_snapshots = 0;
        std::size_t q_rows = 0, q_cols = 0, q_snapshots = 0;
        std::size_t r_rows = 0, r_cols = 0, r_snapshots = 0;
        std::size_t s_rows = 0, s_cols = 0, s_snapshots = 0;
        auto A = RealTensor3(prhs[3], a_rows, a_cols, a_snapshots, "A_family");
        auto B = RealTensor3(prhs[4], b_rows, b_cols, b_snapshots, "B_family");
        auto C = RealTensor3(prhs[5], c_rows, c_cols, c_snapshots, "C_family");
        auto D = RealTensor3(prhs[6], d_rows, d_cols, d_snapshots, "D_family");
        auto Q = RealTensor3(prhs[7], q_rows, q_cols, q_snapshots, "Q_family");
        auto R = RealTensor3(prhs[8], r_rows, r_cols, r_snapshots, "R_family");
        auto S = RealTensor3(prhs[9], s_rows, s_cols, s_snapshots, "S_family");
        auto initial = RealVector(prhs[10], "x0");
        const std::size_t snapshots = grid.size();
        if (snapshots < 2)
            BadArgument("grid must contain at least two periodic snapshots");
        if (!std::isfinite(period) || period <= 0.0)
            BadArgument("period must be finite and positive");
        if (!AllFinite(grid) ||
            !std::is_sorted(grid.begin(), grid.end(), std::less<double>()) ||
            std::adjacent_find(grid.begin(), grid.end()) != grid.end())
            BadArgument("grid must be finite and strictly increasing");
        if (grid.back() - grid.front() >= period)
            BadArgument("period must exceed the span of the non-repeated grid");
        if (a_rows == 0 || a_rows != a_cols)
            BadArgument("A_family must contain non-empty square matrices");
        if (b_rows != a_rows || c_cols != a_rows ||
            d_rows != c_rows || d_cols != b_cols)
            BadArgument("A/B/C/D family dimensions are inconsistent");
        if (q_rows != a_rows || q_cols != a_rows ||
            r_rows != a_rows || r_cols != b_cols ||
            s_rows != b_cols || s_cols != b_cols)
            BadArgument("Q/R/S torque-family dimensions are inconsistent");
        if (a_snapshots != snapshots || b_snapshots != snapshots ||
            c_snapshots != snapshots || d_snapshots != snapshots ||
            q_snapshots != snapshots || r_snapshots != snapshots ||
            s_snapshots != snapshots)
            BadArgument("every family tensor must have one page per grid snapshot");
        if (initial.size() != a_rows)
            BadArgument("x0 must contain exactly the family state dimension");
        if (!AllFinite(A) || !AllFinite(B) || !AllFinite(C) || !AllFinite(D) ||
            !AllFinite(Q) || !AllFinite(R) || !AllFinite(S) || !AllFinite(initial))
            BadArgument("angle-family tensors and x0 must contain finite values");

        const auto tensor_value = [snapshots](const std::vector<double>& values,
                                               std::size_t cols,
                                               std::size_t row,
                                               std::size_t col,
                                               std::size_t snapshot) {
            return values[(row * cols + col) * snapshots + snapshot];
        };
        for (std::size_t snapshot = 0; snapshot < snapshots; ++snapshot) {
            for (std::size_t row = 0; row < q_rows; ++row)
                for (std::size_t col = row + 1; col < q_cols; ++col) {
                    const double left = tensor_value(Q, q_cols, row, col, snapshot);
                    const double right = tensor_value(Q, q_cols, col, row, snapshot);
                    if (std::abs(left - right) >
                        1e-12 * std::max({1.0, std::abs(left), std::abs(right)}))
                        BadArgument("each Q_family page must be symmetric");
                }
            for (std::size_t row = 0; row < s_rows; ++row)
                for (std::size_t col = row + 1; col < s_cols; ++col) {
                    const double left = tensor_value(S, s_cols, row, col, snapshot);
                    const double right = tensor_value(S, s_cols, col, row, snapshot);
                    if (std::abs(left - right) >
                        1e-12 * std::max({1.0, std::abs(left), std::abs(right)}))
                        BadArgument("each S_family page must be symmetric");
                }
        }

        auto holder = std::make_unique<NativeStateSpaceHandle>();
        holder->kind = NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
        holder->state_size = a_rows;
        holder->input_size = b_cols;
        holder->linear_output_size = c_rows;
        holder->output_size = c_rows + 1;
        holder->snapshot_count = snapshots;
        holder->period = period;
        holder->grid = grid;
        holder->A = std::move(A);
        holder->B = std::move(B);
        holder->C = std::move(C);
        holder->D = std::move(D);
        holder->Q = std::move(Q);
        holder->R = std::move(R);
        holder->S = std::move(S);
        holder->initial_state = std::move(initial);
        holder->state = holder->initial_state;
        plhs[0] = Uint64Output(RegisterStateSpace(std::move(holder)));
        return;
    }

    std::size_t a_rows = 0;
    std::size_t a_cols = 0;
    std::size_t b_rows = 0;
    std::size_t b_cols = 0;
    std::size_t c_rows = 0;
    std::size_t c_cols = 0;
    std::size_t d_rows = 0;
    std::size_t d_cols = 0;
    auto A = RealMatrix(prhs[1], a_rows, a_cols, "A");
    auto B = RealMatrix(prhs[2], b_rows, b_cols, "B");
    auto C = RealMatrix(prhs[3], c_rows, c_cols, "C");
    auto D = RealMatrix(prhs[4], d_rows, d_cols, "D");
    auto initial = RealVector(prhs[5], "x0");
    if (a_rows == 0 || a_rows != a_cols)
        BadArgument("A must be a non-empty square matrix");
    if (b_rows != a_rows)
        BadArgument("B row count must equal the A state dimension");
    if (c_cols != a_rows)
        BadArgument("C column count must equal the A state dimension");
    if (d_rows != c_rows || d_cols != b_cols)
        BadArgument("D must have shape [size(C,1), size(B,2)]");
    if (initial.size() != a_rows)
        BadArgument("x0 must contain exactly the A state dimension");
    if (!AllFinite(A) || !AllFinite(B) || !AllFinite(C) || !AllFinite(D) ||
        !AllFinite(initial))
        BadArgument("state-space matrices and x0 must contain finite values");

    auto holder = std::make_unique<NativeStateSpaceHandle>();
    holder->state_size = a_rows;
    holder->input_size = b_cols;
    holder->output_size = c_rows;
    holder->linear_output_size = c_rows;
    holder->A = std::move(A);
    holder->B = std::move(B);
    holder->C = std::move(C);
    holder->D = std::move(D);
    holder->initial_state = std::move(initial);
    holder->state = holder->initial_state;
    plhs[0] = Uint64Output(RegisterStateSpace(std::move(holder)));
}

void SimulinkStateSpaceInfo(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('simulink.state_space.info', handle)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const char* fields[] = {"model_kind", "state_size", "input_size",
                            "output_size", "linear_output_size",
                            "snapshot_count", "period", "step_count",
                            "last_coordinate"};
    plhs[0] = mxCreateStructMatrix(1, 1, 9, fields);
    mxSetField(
        plhs[0], 0, "model_kind",
        mxCreateString(holder.kind == NativeStateSpaceHandle::Kind::Static
                           ? "static"
                           : "periodic_angle_family"));
    mxSetField(plhs[0], 0, "state_size",
               mxCreateDoubleScalar(static_cast<double>(holder.state_size)));
    mxSetField(plhs[0], 0, "input_size",
               mxCreateDoubleScalar(static_cast<double>(holder.input_size)));
    mxSetField(plhs[0], 0, "output_size",
               mxCreateDoubleScalar(static_cast<double>(holder.output_size)));
    mxSetField(plhs[0], 0, "linear_output_size",
               mxCreateDoubleScalar(static_cast<double>(holder.linear_output_size)));
    mxSetField(plhs[0], 0, "snapshot_count",
               mxCreateDoubleScalar(static_cast<double>(holder.snapshot_count)));
    mxSetField(plhs[0], 0, "period", mxCreateDoubleScalar(holder.period));
    mxSetField(plhs[0], 0, "step_count",
               mxCreateDoubleScalar(static_cast<double>(holder.step_count)));
    mxSetField(plhs[0], 0, "last_coordinate",
               mxCreateDoubleScalar(holder.last_coordinate));
}

void SimulinkStateSpaceOutput(int nlhs, mxArray* plhs[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: y = radia_mex('simulink.state_space.output', handle, u) "
            "or y_tau = radia_mex('simulink.state_space.output', handle, "
            "coordinate, u)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    plhs[0] = RealColumn(StateSpaceOutput(holder, evaluation));
}

void SimulinkStateSpaceUpdate(int nlhs, mxArray*[], int nrhs,
                              const mxArray* prhs[]) {
    if (nlhs != 0 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: radia_mex('simulink.state_space.update', handle, u) "
            "or radia_mex('simulink.state_space.update', handle, coordinate, u)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    StateSpaceUpdate(holder, evaluation);
}

void SimulinkStateSpaceStep(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    if (nlhs != 1 || (nrhs != 3 && nrhs != 4))
        BadArgument(
            "usage: y = radia_mex('simulink.state_space.step', handle, u) "
            "or y_tau = radia_mex('simulink.state_space.step', handle, "
            "coordinate, u)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const auto evaluation = ReadStateSpaceEvaluation(holder, nrhs, prhs);
    auto output = StateSpaceOutput(holder, evaluation);
    StateSpaceUpdate(holder, evaluation);
    plhs[0] = RealColumn(output);
}

void SimulinkStateSpaceSnapshot(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "snapshot = radia_mex('simulink.state_space.snapshot', handle)");
    const auto& holder = StateSpace(Handle(prhs[1]));
    const char* fields[] = {
        "schema", "model_kind", "state", "step_count", "last_coordinate"
    };
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "schema",
               mxCreateString("radia.simulink.native-state-space-snapshot.v1"));
    mxSetField(
        plhs[0], 0, "model_kind",
        mxCreateString(holder.kind == NativeStateSpaceHandle::Kind::Static
                           ? "static"
                           : "periodic_angle_family"));
    mxSetField(plhs[0], 0, "state", RealColumn(holder.state));
    mxSetField(plhs[0], 0, "step_count",
               mxCreateDoubleScalar(static_cast<double>(holder.step_count)));
    mxSetField(plhs[0], 0, "last_coordinate",
               mxCreateDoubleScalar(holder.last_coordinate));
}

void SimulinkStateSpaceRestore(int nlhs, mxArray*[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('simulink.state_space.restore', handle, snapshot)");
    auto& holder = StateSpace(Handle(prhs[1]));
    const mxArray* snapshot = prhs[2];
    if (!mxIsStruct(snapshot) || mxGetNumberOfElements(snapshot) != 1)
        BadArgument("snapshot must be a scalar struct returned by snapshot");
    const auto field = [&](const char* name) {
        const mxArray* value = mxGetField(snapshot, 0, name);
        if (value == nullptr)
            BadArgument(std::string("snapshot is missing ") + name);
        return value;
    };
    if (Text(field("schema"), "snapshot.schema") !=
        "radia.simulink.native-state-space-snapshot.v1")
        BadArgument("snapshot schema is not supported");
    const std::string expected_kind =
        holder.kind == NativeStateSpaceHandle::Kind::Static
            ? "static"
            : "periodic_angle_family";
    if (Text(field("model_kind"), "snapshot.model_kind") != expected_kind)
        BadArgument("snapshot model kind does not match the native handle");
    auto state = RealVector(field("state"), "snapshot.state");
    if (state.size() != holder.state_size || !AllFinite(state))
        BadArgument("snapshot.state has invalid dimensions or values");
    const double raw_step = Scalar(field("step_count"), "snapshot.step_count");
    constexpr double max_exact_integer = 9007199254740991.0;
    if (raw_step < 0.0 || raw_step != std::floor(raw_step) ||
        raw_step > max_exact_integer)
        BadArgument("snapshot.step_count must be a nonnegative exact integer");
    const mxArray* coordinate_value = field("last_coordinate");
    if (!mxIsDouble(coordinate_value) || mxIsComplex(coordinate_value) ||
        mxGetNumberOfElements(coordinate_value) != 1)
        BadArgument("snapshot.last_coordinate must be a real double scalar");
    const double last_coordinate = mxGetScalar(coordinate_value);
    if (!std::isfinite(last_coordinate) && !std::isnan(last_coordinate))
        BadArgument("snapshot.last_coordinate must be finite or NaN");
    if (holder.kind == NativeStateSpaceHandle::Kind::Static &&
        !std::isnan(last_coordinate))
        BadArgument("a static state-space snapshot must use NaN last_coordinate");
    holder.state = std::move(state);
    holder.step_count = static_cast<std::size_t>(raw_step);
    holder.last_coordinate = last_coordinate;
}

void SimulinkStateSpaceReset(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('simulink.state_space.reset', handle)");
    auto& holder = StateSpace(Handle(prhs[1]));
    holder.state = holder.initial_state;
    holder.step_count = 0;
    holder.last_coordinate = std::numeric_limits<double>::quiet_NaN();
}

void RadiaPlanar(const std::string& command, int nlhs, mxArray* plhs[],
                 int nrhs, const mxArray* prhs[]) {
    if (command == "radia.PlanarChargeField" || command == "radia.PlanarChargeAz") {
        CheckArity(nrhs, 4, nlhs, 1,
            "value = radia_mex('radia.PlanarChargeField|radia.PlanarChargeAz', Xq, Q, P)");
        std::size_t nq_rows = 0, nq_cols = 0, np_rows = 0, np_cols = 0;
        auto xq = RealMatrix(prhs[1], nq_rows, nq_cols, "Xq");
        auto q = RealVector(prhs[2], "Q");
        auto p = RealMatrix(prhs[3], np_rows, np_cols, "P");
        if (nq_cols != 2)
            BadArgument("Xq must have shape count-by-2");
        if (q.size() != nq_rows)
            BadArgument("Q must have one entry per Xq row");
        if (np_cols != 2)
            BadArgument("P must have shape count-by-2");
        const int nq = MatrixDimension(nq_rows, "Xq");
        const int np = MatrixDimension(np_rows, "P");
        if (command == "radia.PlanarChargeField") {
            std::vector<double> result(np_rows * 2, 0.0);
            rad_planar_charges::Field(nq, xq.data(), q.data(), np, p.data(), result.data());
            plhs[0] = RealMatrixOutput(result, np_rows, 2);
        } else {
            std::vector<double> result(np_rows, 0.0);
            rad_planar_charges::FieldAz(nq, xq.data(), q.data(), np, p.data(), result.data());
            plhs[0] = RealColumn(result);
        }
        return;
    }

    if (command == "radia.PlanarMaxwellTorqueCircle") {
        CheckArity(nrhs, 9, nlhs, 1,
            "torque = radia_mex('radia.PlanarMaxwellTorqueCircle', Xq, Q, Rc, cx, cy, n, hextx, hexty)");
        std::size_t rows = 0, cols = 0;
        auto xq = RealMatrix(prhs[1], rows, cols, "Xq");
        auto q = RealVector(prhs[2], "Q");
        if (cols != 2 || q.size() != rows)
            BadArgument("Xq must be count-by-2 and Q must match its row count");
        const double rc = Scalar(prhs[3], "Rc");
        if (rc <= 0.0)
            BadArgument("Rc must be positive");
        const int n = PositiveInteger(prhs[6], "n");
        plhs[0] = mxCreateDoubleScalar(rad_planar_charges::MaxwellTorqueCircle(
            MatrixDimension(rows, "Xq"), xq.data(), q.data(), rc,
            Scalar(prhs[4], "cx"), Scalar(prhs[5], "cy"), n,
            Scalar(prhs[7], "hextx"), Scalar(prhs[8], "hexty")));
        return;
    }

    CheckArity(nrhs, 9, nlhs, 1,
        "force = radia_mex('radia.PlanarMaxwellForceCircle', Xq, Q, Rc, cx, cy, n, hextx, hexty)");
    std::size_t rows = 0, cols = 0;
    auto xq = RealMatrix(prhs[1], rows, cols, "Xq");
    auto q = RealVector(prhs[2], "Q");
    if (cols != 2 || q.size() != rows)
        BadArgument("Xq must be count-by-2 and Q must match its row count");
    const double rc = Scalar(prhs[3], "Rc");
    if (rc <= 0.0)
        BadArgument("Rc must be positive");
    const int n = PositiveInteger(prhs[6], "n");
    std::vector<double> force(2, 0.0);
    rad_planar_charges::MaxwellForceCircle(
        MatrixDimension(rows, "Xq"), xq.data(), q.data(), rc,
        Scalar(prhs[4], "cx"), Scalar(prhs[5], "cy"), n,
        Scalar(prhs[7], "hextx"), Scalar(prhs[8], "hexty"), force.data());
    plhs[0] = RealRow(force);
}

using Entry = void (*)(int, mxArray**, int, const mxArray**);
struct Route { const char* command; Entry entry; };
static constexpr Route routes[] = {
    {"radia.ObjCnt", RadiaObjectContainer},
    {"radia.ObjAddToCnt", RadiaObjectContainerAdd},
    {"radia.ObjCntSize", RadiaObjectContainerSize},
    {"radia.ObjCntStuf", RadiaObjectContainerMembers},
    {"radia.ObjDpl", RadiaObjectDuplicate},
    {"radia.ObjFlmCur", RadiaObjectFilament},
    {"radia.ObjSetM", RadiaObjectSetMagnetization},
    {"radia.ObjM", RadiaObjectMagnetization},
    {"radia.TrfTrsl", RadiaTranslation},
    {"radia.TrfRot", RadiaRotation},
    {"radia.TrfInv", RadiaInversion},
    {"radia.TrfCmbL", RadiaTransformInPlace<RadTrfCmbL>},
    {"radia.TrfCmbR", RadiaTransformInPlace<RadTrfCmbR>},
    {"radia.TrfOrnt", RadiaTransformInPlace<RadTrfOrnt>},
    {"radia.MatLin", RadiaLinearMaterial},
    {"radia.MatPM", RadiaPermanentMaterial},
    {"radia.MatSatIsoFrm", RadiaIsotropicFormula},
    {"radia.MatSatIsoTab", RadiaMaterialTable<false>},
    {"radia.MatSatLamFrm", RadiaLaminatedFormula},
    {"radia.MatSatLamTab", RadiaMaterialTable<true>},
    {"radia.MatSatAniso", RadiaAnisotropicFormula},
    {"radia.MatMvsH", RadiaEvaluateMaterial},
    {"radia.MatApl", RadiaTransformInPlace<RadMatApl>},
    {"radia.SolverConfig", RadiaSetSolverConfig},
    {"radia.GetSolverConfig", RadiaGetSolverConfig},
    {"radia.GetSolveStats", RadiaSolveStatistics},
    {"radia.ObjThckPgn", RadiaExtrudedPolygon},
    {"radia.ObjArcPgnMag", RadiaArcPolygon},
    {"radia.ObjArcCur", RadiaCurvedCurrent<RadObjArcCur>},
    {"radia.ObjRaceTrk", RadiaCurvedCurrent<RadObjRaceTrk>},
    {"radia.ObjCylMag", RadiaCylinder},
    {"radia.ObjTetrahedron", RadiaTetrahedralObject<false>},
    {"radia.ObjTetrahedronCurrent", RadiaTetrahedralObject<true>},
    {"radia.ObjHexahedron", RadiaHexahedron},
    {"radia.ObjWedge", RadiaWedge},
    {"radia.ObjPyramid", RadiaPyramid},
    {"radia.FldFrcShpRtg", RadiaForceRectangle},
    {"radia.FldFrc", RadiaFieldForce},
    {"radia.FldLst", RadiaFieldOnLine<true>},
    {"radia.FldInt", RadiaFieldOnLine<false>},
    {"radia.ObjGeoVol", RadiaObjectVolume},
    {"radia.ObjDegFre", RadiaObjectDegreesOfFreedom},
    {"radia.ObjScaleCur", RadiaObjectScaleCurrent},
    {"radia.ObjRecCur", RadiaObjectRecCur},
    {"radia.UtiDel", RadiaObjectDelete},
    {"radia.UtiDelAll", RadiaObjectDeleteAll},
    {"radia.PlanarChargeAz", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarChargeAz", nl, out, nr, in);
    }},
    {"radia.PlanarChargeField", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarChargeField", nl, out, nr, in);
    }},
    {"radia.PlanarMaxwellForceCircle", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarMaxwellForceCircle", nl, out, nr, in);
    }},
    {"radia.PlanarMaxwellTorqueCircle", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarMaxwellTorqueCircle", nl, out, nr, in);
    }},
    {"simulink.state_space.create", SimulinkStateSpaceCreate},
    {"simulink.state_space.info", SimulinkStateSpaceInfo},
    {"simulink.state_space.output", SimulinkStateSpaceOutput},
    {"simulink.state_space.update", SimulinkStateSpaceUpdate},
    {"simulink.state_space.step", SimulinkStateSpaceStep},
    {"simulink.state_space.snapshot", SimulinkStateSpaceSnapshot},
    {"simulink.state_space.restore", SimulinkStateSpaceRestore},
    {"simulink.state_space.reset", SimulinkStateSpaceReset},
    {"simulink.state_space.destroy", SimulinkStateSpaceDestroy},
    {"hacapk.charge_gram.create_field_evaluator", ChargeGramCreateFieldEvaluator},
    {"hacapk.charge_gram.create_planar_field_evaluator", ChargeGramCreatePlanarFieldEvaluator},
    {"hdiv.field_evaluator.as_coefficient", HDivFieldAsCoefficient},
    {"hdiv.field_evaluator.candidate_algorithm", HDivFieldCandidateAlgorithm},
    {"hdiv.field_evaluator.destroy", HDivFieldDestroy},
    {"hdiv.field_evaluator.field", HDivFieldField},
    {"hdiv.field_evaluator.field_gradient", HDivFieldGradient},
    {"hdiv.field_evaluator.last_algorithm", HDivFieldLastAlgorithm},
    {"hdiv.field_evaluator.stats", HDivFieldStats},
    {"hdiv.planar_evaluator.as_coefficient", PlanarFieldAsCoefficient},
    {"hdiv.planar_evaluator.az", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        PlanarFieldEvaluate("hdiv.planar_evaluator.az", nl, out, nr, in);
    }},
    {"hdiv.planar_evaluator.destroy", PlanarFieldDestroy},
    {"hdiv.planar_evaluator.field", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        PlanarFieldEvaluate("hdiv.planar_evaluator.field", nl, out, nr, in);
    }},
    {"hdiv.planar_evaluator.stats", PlanarFieldStats},
    {"hacapk.charge_gram.directional_derivative_operator", ChargeGramDirectionalDerivativeOperatorCreate},
    {"hacapk.charge_gram_derivative.destroy", ChargeGramDerivativeDestroy},
    {"hacapk.charge_gram_derivative.entry", ChargeGramDerivativeEntry},
    {"hacapk.charge_gram_derivative.info", ChargeGramDerivativeInfo},
    {"hacapk.charge_gram_derivative.matvec_sym", ChargeGramDerivativeMatVecSym},
    {"hacapk.charge_gram.configured_field_functional_rows", ChargeGramConfiguredFieldFunctionalRows},
    {"hacapk.charge_gram.configured_field_functional_rows_directional_derivative", ChargeGramConfiguredFieldFunctionalRowsDirectionalDerivative},
    {"hacapk.charge_gram.configured_field_values_shape_derivative", ChargeGramConfiguredFieldValuesShapeDerivative},
    {"hacapk.charge_gram.create_analytic_polytope", ChargeGramCreateAnalyticPolytope},
    {"hacapk.charge_gram.create_analytic_tet", ChargeGramCreateAnalyticTet},
    {"hacapk.charge_gram.create_curved_high_order_tet", ChargeGramCreateCurvedHighOrderTet},
    {"hacapk.charge_gram.create_curved_polytope", ChargeGramCreateCurvedPolytope},
    {"hacapk.charge_gram.create_hex", ChargeGramCreateHex},
    {"hacapk.charge_gram.create_high_order_tet", ChargeGramCreateHighOrderTet},
    {"hacapk.charge_gram.create_local_polynomials", ChargeGramCreateLocalPolynomials},
    {"hacapk.charge_gram.create_planar_2d", ChargeGramCreatePlanar2D},
    {"hacapk.charge_gram.create_wedge", ChargeGramCreateWedge},
    {"hacapk.charge_gram.directional_derivative_contractions", ChargeGramDirectionalDerivativeContractions},
    {"hacapk.charge_gram.directional_derivative_contractions_many", ChargeGramDirectionalDerivativeContractionsMany},
    {"hacapk.charge_gram.hex_directional_derivative", ChargeGramHexDirectionalDerivative},
    {"hacapk.charge_gram.hex_face_self_block_directional_derivative", ChargeGramHexFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.hex_volume_self_block_directional_derivative", ChargeGramHexVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.tet_charge_map_row_directional_rates", ChargeGramTetChargeMapRowDirectionalRates},
    {"hacapk.charge_gram.tet_directional_derivative", ChargeGramTetDirectionalDerivative},
    {"hacapk.charge_gram.tet_face_self_block_directional_derivative", ChargeGramTetFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.tet_volume_self_block_directional_derivative", ChargeGramTetVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.wedge_directional_derivative", ChargeGramWedgeDirectionalDerivative},
    {"hacapk.charge_gram.wedge_face_self_block_directional_derivative", ChargeGramWedgeFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.wedge_volume_self_block_directional_derivative", ChargeGramWedgeVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.apply_configured_linear_material_operator", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramLinearMaterialApply("hacapk.charge_gram.apply_configured_linear_material_operator", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.apply_configured_linear_material_operator_many", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramLinearMaterialApply("hacapk.charge_gram.apply_configured_linear_material_operator_many", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_charge_map", ChargeGramConfigureChargeMap},
    {"hacapk.charge_gram.configure_geometry_mass_matrix", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMass("hacapk.charge_gram.configure_geometry_mass_matrix", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMassNGSolve("hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_mass_matrix", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMass("hacapk.charge_gram.configure_mass_matrix", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_mass_matrix_ngsolve", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMassNGSolve("hacapk.charge_gram.configure_mass_matrix_ngsolve", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_vector_charge_map", ChargeGramConfigureVectorChargeMap},
    {"hacapk.charge_gram.configured_active_hmatrix_stats", ChargeGramConfiguredActiveHMatrixStats},
    {"hacapk.charge_gram.configured_linear_material_candidate_clusters", ChargeGramConfiguredLinearMaterialCandidateClusters},
    {"hacapk.charge_gram.configured_linear_material_element_blocks", ChargeGramConfiguredLinearMaterialElementBlocks},
    {"hacapk.charge_gram.demag_apply", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.demag_apply", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.demag_matrix", ChargeGramDemagMatrix},
    {"hacapk.charge_gram.geometry_mass_apply", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.geometry_mass_apply", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.hex_state_breakdown", ChargeGramHexStateBreakdown},
    {"hacapk.charge_gram.hex_state_check", ChargeGramHexStateCheck},
    {"hacapk.charge_gram.hex_stored_nodes", ChargeGramHexStoredNodes},
    {"hacapk.charge_gram.mass_riesz", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.mass_riesz", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.operator_info", ChargeGramOperatorInfo},
    {"hacapk.charge_gram.reduce_configured_candidate_directional_schur", ChargeGramReduceConfiguredCandidateDirectionalSchur},
    {"hacapk.charge_gram.reduce_configured_candidate_schur", ChargeGramReduceConfiguredCandidateSchur},
    {"hacapk.charge_gram.restore_geometry_mass_matrix", ChargeGramRestoreGeometryMassMatrix},
    {"hacapk.charge_gram.set_configured_constraints", ChargeGramSetConfiguredConstraints},
    {"hacapk.charge_gram.solve_configured_linear_material", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramSolveConfigured("hacapk.charge_gram.solve_configured_linear_material", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.solve_configured_linear_material_auto_prec", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramSolveConfigured("hacapk.charge_gram.solve_configured_linear_material_auto_prec", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.solve_configured_linear_material_auto_prec_many", ChargeGramSolveConfiguredMany},
    {"hacapk.charge_gram.set_image_rotations", ChargeGramSetImageRotations},
    {"hacapk.charge_gram.stats", ChargeGramStats},
    {"hacapk.charge_gram.create_sampled_laplace", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramCreateSampled("hacapk.charge_gram.create_sampled_laplace", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.create_sampled_planar_log", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramCreateSampled("hacapk.charge_gram.create_sampled_planar_log", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.build", ChargeGramBuild},
    {"hdiv.field_evaluator.from_tet", HDivFieldFromTet},
    {"hdiv.field_evaluator.from_curved_tet", HDivFieldFromCurvedTet},
    {"hdiv.planar_evaluator.create", PlanarFieldCreate},
    {"bem.assemble_sldl", BemGalerkin<false>},
    {"bem.assemble_sldl_p2", BemGalerkin<true>},
    {"hybrid_vim.solve", HybridSolve},
    {"hybrid_vim.schur", HybridSchur},
    {"hybrid_vim.skin_impedance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.skin_impedance", nl, out, nr, in); }},
    {"hybrid_vim.sibc_admittance_tail", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_admittance_tail", nl, out, nr, in); }},
    {"hybrid_vim.sibc_termination_impedance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_termination_impedance", nl, out, nr, in); }},
    {"hybrid_vim.sibc_termination_admittance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_termination_admittance", nl, out, nr, in); }},
    {"biot_savart.a_segments_complex", BiotSavartSegments},
    {"biot_savart.a_triangles_complex", BiotSavartTriangles<true>},
    {"biot_savart.b_triangles_complex", BiotSavartTriangles<false>},
    {"equivalence.static_h", +[](int nl, mxArray** out, int nr, const mxArray** in) { RadiaEquivalenceSource("equivalence.static_h", nl, out, nr, in); }},
    {"equivalence.harmonic", +[](int nl, mxArray** out, int nr, const mxArray** in) { RadiaEquivalenceSource("equivalence.harmonic", nl, out, nr, in); }},
    {"evrs.tmethod", EVRSTMethodAlgebra},
    {"stream.aca_tsvd", StreamACATSVD},
    {"energy_stop.create", EnergyCreate},
    {"energy_stop.destroy", EnergyDestroy},
    {"energy_stop.info", EnergyInfo},
    {"energy_stop.state0", EnergyState0},
    {"energy_stop.forward", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::Forward, nl, out, nr, in); }},
    {"energy_stop.commit", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::Commit, nl, out, nr, in); }},
    {"energy_stop.stored_energy", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::StoredEnergy, nl, out, nr, in); }},
    {"beam.step", radia::matlab::beam::BeamStep},
    {"beam.track", radia::matlab::beam::BeamTrack},
    {"beam.transfer.propagate_variational", radia::matlab::beam::Propagate},
    {"beam.hamiltonian.canonical_body_jet", radia::matlab::beam::CanonicalHamiltonianJet},
    {"beam.lie.map_tensors_spoly", radia::matlab::beam::LieMapTensorsSpoly},
    {"beam.lie.dragt_finn_factorize", radia::matlab::beam::LieDragtFinnFactorize},
    {"beam.lie.apply_dragt_finn_batch", radia::matlab::beam::LieApplyDragtFinnBatch},
    {"beam.orbit.track_reference_3d", BeamOrbit3D},
    {"beam.orbit.track_reference_to_plane", BeamOrbitToPlane},
    {"hdiv.field_evaluator.from_cloud", HDivFieldFromCloud},
    {"hdiv.affine_cell_self_energy_shape_derivative", AffineCellSelfEnergyShapeDerivative},
    {"hacapk.bem.create", HACApKBoundaryCreate<false>},
    {"hacapk.bem.build", HACApKBoundaryBuild<false>},
    {"hacapk.bem.matvec", HACApKBoundaryMatVec<false>},
    {"hacapk.bem.info", HACApKBoundaryInfo<false>},
    {"hacapk.bem.destroy", HACApKBoundaryDestroy<false>},
    {"hacapk.peec.create", HACApKBoundaryCreate<true>},
    {"hacapk.peec.build", HACApKBoundaryBuild<true>},
    {"hacapk.peec.matvec", HACApKBoundaryMatVec<true>},
    {"hacapk.peec.info", HACApKBoundaryInfo<true>},
    {"hacapk.peec.destroy", HACApKBoundaryDestroy<true>},
    {"hacapk.charge_gram.create_monopole", ChargeGramCreateMonopole},
    {"hacapk.charge_gram.destroy", ChargeGramDestroy},
    {"hacapk.charge_gram.entry", ChargeGramEntry},
    {"hacapk.charge_gram.info", ChargeGramInfo},
    {"hacapk.charge_gram.matvec", ChargeGramMatVec},
    {"hacapk.charge_gram.matvec_transpose", ChargeGramMatVec},
    {"hacapk.charge_gram.matvec_sym", ChargeGramMatVec},
    {"ngsolve.bilinear_form.create", NGSolveBilinearFormCreate},
    {"ngsolve.bilinear_form.create_boundary_from_coefficient", NGSolveBilinearFormCreateBoundaryFromCoefficient},
    {"ngsolve.bilinear_form.create_from_coefficient", NGSolveBilinearFormCreateFromCoefficient},
    {"ngsolve.bilinear_form.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.bilinear_form.destroy requires one handle"); DestroyBilinearForm(Handle(in[1])); }},
    {"ngsolve.bilinear_form.info", NGSolveBilinearFormInfo},
    {"ngsolve.bilinear_form.matrix", NGSolveBilinearFormMatrix},
    {"ngsolve.coefficient_function.add", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.add", nl, out, nr, in); }},
    {"ngsolve.coefficient_function.component", NGSolveCoefficientComponent},
    {"ngsolve.coefficient_function.constant_create", NGSolveCoefficientConstantCreate},
    {"ngsolve.coefficient_function.coordinates_create", NGSolveCoefficientCoordinatesCreate},
    {"ngsolve.coefficient_function.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.coefficient_function.destroy requires one handle"); DestroyCoefficient(Handle(in[1])); }},
    {"ngsolve.coefficient_function.evaluate", NGSolveCoefficientEvaluate},
    {"ngsolve.coefficient_function.info", NGSolveCoefficientInfo},
    {"ngsolve.coefficient_function.multiply", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.multiply", nl, out, nr, in); }},
    {"ngsolve.coefficient_function.scale", NGSolveCoefficientScale},
    {"ngsolve.coefficient_function.subtract", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.subtract", nl, out, nr, in); }},
    {"ngsolve.fespace.create", NGSolveFESpaceCreate},
    {"ngsolve.fespace.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.fespace.destroy requires one handle"); DestroyFESpace(Handle(in[1])); }},
    {"ngsolve.fespace.free_dofs", NGSolveFESpaceFreeDofs},
    {"ngsolve.fespace.info", NGSolveFESpaceInfo},
    {"ngsolve.grid_function.as_coefficient", NGSolveGridFunctionAsCoefficient},
    {"ngsolve.grid_function.create", NGSolveGridFunctionCreate},
    {"ngsolve.grid_function.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.grid_function.destroy requires one handle"); DestroyGridFunction(Handle(in[1])); }},
    {"ngsolve.grid_function.from_fespace", NGSolveGridFunctionFromFESpace},
    {"ngsolve.grid_function.info", NGSolveGridFunctionInfo},
    {"ngsolve.grid_function.interpolate", NGSolveGridFunctionInterpolate},
    {"ngsolve.grid_function.set_vector", NGSolveGridFunctionSetVector},
    {"ngsolve.grid_function.vector", NGSolveGridFunctionVector},
    {"ngsolve.grid_function.vector_handle", NGSolveGridFunctionVectorHandle},
    {"ngsolve.linear_form.create", NGSolveLinearFormCreate},
    {"ngsolve.linear_form.create_boundary_from_coefficient", NGSolveLinearFormCreateBoundaryFromCoefficient},
    {"ngsolve.linear_form.create_from_coefficient", NGSolveLinearFormCreateFromCoefficient},
    {"ngsolve.linear_form.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.linear_form.destroy requires one handle"); DestroyLinearForm(Handle(in[1])); }},
    {"ngsolve.linear_form.info", NGSolveLinearFormInfo},
    {"ngsolve.linear_form.vector", NGSolveLinearFormVector},
    {"ngsolve.matrix.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.matrix.destroy requires one handle"); DestroyMatrix(Handle(in[1])); }},
    {"ngsolve.matrix.diagonal_preconditioner", NGSolveMatrixDiagonalPreconditioner},
    {"ngsolve.matrix.info", NGSolveMatrixInfo},
    {"ngsolve.matrix.inverse", NGSolveMatrixInverse},
    {"ngsolve.matrix.matvec", NGSolveMatrixMatVec},
    {"ngsolve.matrix.matvec_into", NGSolveMatrixMatVecInto},
    {"ngsolve.matrix.projected_create", NGSolveProjectedMatrixCreate},
    {"ngsolve.matrix.reduced_block_create", NGSolveReducedBlockMatrixCreate},
    {"ngsolve.matrix.term_count", NGSolveMatrixTermCount},
    {"ngsolve.matrix.values", NGSolveMatrixValues},
    {"ngsolve.matrix.vector", NGSolveMatrixVector},
    {"ngsolve.matrix_dump", NGSolveMatrixDump},
    {"ngsolve.mesh.create", NGSolveMeshCreate},
    {"ngsolve.mesh.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.mesh.destroy requires one handle"); DestroyMesh(Handle(in[1])); }},
    {"ngsolve.mesh.info", NGSolveMeshInfo},
    {"ngsolve.mesh.set_deformation", NGSolveMeshSetDeformation},
    {"ngsolve.mesh.trafo_quality", NGSolveMeshTrafoQuality},
    {"ngsolve.mesh.unset_deformation", NGSolveMeshUnsetDeformation},
    {"ngsolve.radia_field.as_voxel_coefficient", NGSolveRadiaFieldAsVoxelCoefficient},
    {"ngsolve.radia_field.cache_stats", NGSolveRadiaFieldCacheStats},
    {"ngsolve.radia_field.clear_cache", NGSolveRadiaFieldClearCache},
    {"ngsolve.radia_field.create", NGSolveRadiaFieldCreate},
    {"ngsolve.radia_field.info", NGSolveRadiaFieldInfo},
    {"ngsolve.radia_field.prepare_cache", NGSolveRadiaFieldPrepareCache},
    {"ngsolve.radia_field.set_memoize", NGSolveRadiaFieldSetMemoize},
    {"ngsolve.solver.create", NGSolveSolverCreate},
    {"ngsolve.solver.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.solver.destroy requires one handle"); DestroySolver(Handle(in[1])); }},
    {"ngsolve.solver.info", NGSolveSolverInfo},
    {"ngsolve.solver.solve", NGSolveSolverSolve},
    {"ngsolve.space_info", SpaceInfo},
    {"ngsolve.vector.axpy", NGSolveVectorAxpy},
    {"ngsolve.vector.copy", NGSolveVectorCopy},
    {"ngsolve.vector.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.vector.destroy requires one handle"); DestroyVector(Handle(in[1])); }},
    {"ngsolve.vector.dot", NGSolveVectorDot},
    {"ngsolve.vector.info", NGSolveVectorInfo},
    {"ngsolve.vector.norm", NGSolveVectorNorm},
    {"ngsolve.vector.scale", NGSolveVectorScale},
    {"ngsolve.vector.set_values", NGSolveVectorSetValues},
    {"ngsolve.vector.set_zero", NGSolveVectorSetZero},
    {"ngsolve.vector.values", NGSolveVectorValues},
    {"sparsesolv.ams", SparseSolvAMS},
    {"sparsesolv.cocr", SparseSolvCOCR},
    {"sparsesolv.ic", SparseSolvIC},
    {"sparsesolv.iccg", SparseSolvICCG},
};
}

mxArray* ngsolve_gateway_commands()
{
    mxArray* result = mxCreateCellMatrix(1, std::size(routes));
    for (std::size_t i = 0; i < std::size(routes); ++i)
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
    for (const auto& route : routes) {
        if (command == route.command) {
            route.entry(nl, out, nr, in);
            return true;
        }
    }
    return false;
}
