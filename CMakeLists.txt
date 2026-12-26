cmake_minimum_required(VERSION 3.21)
project(radia C CXX)

option(RADIA_BUILD_MATLAB_MEX "Build the shared Radia MATLAB gateway" OFF)
option(RADIA_MATLAB_CUDA "Include CUDA dispatch in the MATLAB gateway" OFF)

# C++17 required for structured bindings and inline variables
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# FFT adapters are selected by the build provider: x86 MKL DFTI or aarch64 NVPL FFT.

# Parallelization: NGSolve TaskManager (replaces OpenMP)
# NGSolve is a hard prerequisite for this fork.
# TaskManager provides work-stealing parallel loops via ngstd library.
message(STATUS "Parallelization: NGSolve TaskManager (OpenMP removed)")

# Find Python3 first to get the installation path
find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
message("Python3_EXECUTABLE: ${Python3_EXECUTABLE}")

# Get Python's site-packages directory
execute_process(
	COMMAND ${Python3_EXECUTABLE} -c "import sysconfig; print(sysconfig.get_path('purelib'))"
	OUTPUT_VARIABLE PYTHON_SITE_PACKAGES
	OUTPUT_STRIP_TRAILING_WHITESPACE
)
message("Python site-packages: ${PYTHON_SITE_PACKAGES}")

# Resolve pybind11 from the selected Python interpreter. A venv created with
# --system-site-packages may import pybind11 from its base installation even
# though sysconfig's purelib points at the venv itself.
if(NOT pybind11_DIR)
	execute_process(
		COMMAND ${Python3_EXECUTABLE} -c "import pybind11; print(pybind11.get_cmake_dir())"
		OUTPUT_VARIABLE pybind11_DIR
		OUTPUT_STRIP_TRAILING_WHITESPACE
		RESULT_VARIABLE _PYBIND11_DIR_RESULT
	)
	if(NOT _PYBIND11_DIR_RESULT EQUAL 0 OR NOT EXISTS "${pybind11_DIR}/pybind11Config.cmake")
		message(FATAL_ERROR "pybind11 CMake package is unavailable to ${Python3_EXECUTABLE}")
	endif()
endif()

message("Finding pybind11...")
find_package(pybind11 REQUIRED)

if(RADIA_BUILD_MATLAB_MEX)
    include("${PROJECT_SOURCE_DIR}/packages/radia-simulink/native/cpu_mex/wheel_configs.cmake")
endif()

# NGSolve is always required (provides TaskManager for parallelization)
# Auto-detect via Python import, override with -DNGSolve_DIR=... -DNetgen_DIR=...
if(NOT RADIA_BUILD_MATLAB_MEX AND NOT NGSolve_DIR)
	# Try to find NGSolve cmake config via Python import
	execute_process(
		COMMAND ${Python3_EXECUTABLE} -c "import ngsolve, os; print(os.path.dirname(ngsolve.__file__))"
		OUTPUT_VARIABLE _NGSOLVE_PY_PATH
		OUTPUT_STRIP_TRAILING_WHITESPACE
		RESULT_VARIABLE _NGSOLVE_PY_RESULT
		ERROR_QUIET
	)
	if(_NGSOLVE_PY_RESULT EQUAL 0)
		# pip-installed: site-packages/ngsolve/cmake/
		if(NOT WIN32 AND EXISTS "${PYTHON_SITE_PACKAGES}/lib/cmake/ngsolve/NGSolveConfig.cmake")
			set(NGSolve_DIR "${PYTHON_SITE_PACKAGES}/lib/cmake/ngsolve")
		elseif(EXISTS "${_NGSOLVE_PY_PATH}/cmake/NGSolveConfig.cmake")
			set(NGSolve_DIR "${_NGSOLVE_PY_PATH}/cmake")
		else()
			# Source-installed: go up from .../Lib/site-packages/ngsolve to install root
			cmake_path(GET _NGSOLVE_PY_PATH PARENT_PATH _SP_DIR)
			cmake_path(GET _SP_DIR PARENT_PATH _LIB_DIR)
			cmake_path(GET _LIB_DIR PARENT_PATH _INSTALL_ROOT)
			if(EXISTS "${_INSTALL_ROOT}/cmake/NGSolveConfig.cmake")
				set(NGSolve_DIR "${_INSTALL_ROOT}/cmake")
			else()
				set(NGSolve_DIR ${PYTHON_SITE_PACKAGES}/ngsolve/cmake)
			endif()
		endif()
	else()
		set(NGSolve_DIR ${PYTHON_SITE_PACKAGES}/ngsolve/cmake)
	endif()
endif()
if(NOT RADIA_BUILD_MATLAB_MEX AND NOT Netgen_DIR)
	# Netgen config is typically in the same directory as NGSolve config
	if(NOT WIN32 AND EXISTS "${PYTHON_SITE_PACKAGES}/lib/cmake/netgen/NetgenConfig.cmake")
		set(Netgen_DIR "${PYTHON_SITE_PACKAGES}/lib/cmake/netgen")
	elseif(EXISTS "${NGSolve_DIR}/NetgenConfig.cmake")
		set(Netgen_DIR "${NGSolve_DIR}")
	else()
		execute_process(
			COMMAND ${Python3_EXECUTABLE} -c "import netgen, os; print(os.path.dirname(netgen.__file__))"
			OUTPUT_VARIABLE _NETGEN_PY_PATH
			OUTPUT_STRIP_TRAILING_WHITESPACE
			RESULT_VARIABLE _NETGEN_PY_RESULT
			ERROR_QUIET
		)
		if(_NETGEN_PY_RESULT EQUAL 0)
			if(EXISTS "${_NETGEN_PY_PATH}/cmake/NetgenConfig.cmake")
				set(Netgen_DIR "${_NETGEN_PY_PATH}/cmake")
			else()
				cmake_path(GET _NETGEN_PY_PATH PARENT_PATH _SP_DIR2)
				cmake_path(GET _SP_DIR2 PARENT_PATH _LIB_DIR2)
				cmake_path(GET _LIB_DIR2 PARENT_PATH _INSTALL_ROOT2)
				if(EXISTS "${_INSTALL_ROOT2}/cmake/NetgenConfig.cmake")
					set(Netgen_DIR "${_INSTALL_ROOT2}/cmake")
				else()
					set(Netgen_DIR ${PYTHON_SITE_PACKAGES}/netgen/cmake)
				endif()
			endif()
		else()
			set(Netgen_DIR ${PYTHON_SITE_PACKAGES}/netgen/cmake)
		endif()
	endif()
endif()
message(STATUS "NGSolve_DIR: ${NGSolve_DIR}")
message(STATUS "Netgen_DIR: ${Netgen_DIR}")

# The CUDA SDK resolves CUDAToolkit as a transitive dependency.
if(RADIA_BUILD_MATLAB_MEX AND RADIA_MATLAB_CUDA)
  find_package(Matlab REQUIRED)
  set(matlab_cuda "${Matlab_ROOT_DIR}/sys/cuda/win64/cuda")
  set(CUDAToolkit_ROOT "${matlab_cuda}")
  find_package(CUDAToolkit REQUIRED)
  file(REAL_PATH "${CUDAToolkit_NVCC_EXECUTABLE}" toolkit_nvcc)
  file(REAL_PATH "${matlab_cuda}/bin/nvcc.exe" matlab_nvcc)
  if(NOT toolkit_nvcc STREQUAL matlab_nvcc OR NOT CUDAToolkit_VERSION MATCHES "^12[.]8([.]|$)")
    message(FATAL_ERROR "The MATLAB gateway requires MATLAB-bundled CUDA 12.8")
  endif()
  set(CMAKE_CUDA_COMPILER "${matlab_nvcc}")
  # MATLAB does not ship cudadevrt.lib. These kernels use no device linking.
  string(APPEND CMAKE_CUDA_FLAGS_INIT " -cudadevrt none -cudart shared")
  set(CMAKE_CUDA_ARCHITECTURES 80)
  set(CMAKE_CUDA_RUNTIME_LIBRARY Shared)
  set(CMAKE_USER_MAKE_RULES_OVERRIDE_CUDA
      "${PROJECT_SOURCE_DIR}/packages/radia-simulink/native/cpu_mex/matlab_cuda_rules.cmake")
  enable_language(CUDA)
endif()

# Find NGSolve (required for TaskManager parallelization in all targets)
find_package(NGSolve CONFIG REQUIRED)
if(RADIA_BUILD_MATLAB_MEX AND RADIA_MATLAB_CUDA)
  # SDK exports use raw MSVC switches. Keep them off nvcc device compilations.
  foreach(sdk_target IN ITEMS ngcore ngstd ngbla)
    get_target_property(sdk_options ${sdk_target} INTERFACE_COMPILE_OPTIONS)
    if(sdk_options)
      set_property(TARGET ${sdk_target} PROPERTY INTERFACE_COMPILE_OPTIONS
        "$<$<COMPILE_LANGUAGE:CXX>:${sdk_options}>")
    endif()
  endforeach()
endif()

# Compute the netgen include dir explicitly.  ngsolve 2606 ships a
# bundled pybind11 (e.g. 3.1.0a0 alpha) under
# `<site-packages>/netgen/include/pybind11/`; the system pybind11 from
# PyPI is 3.0.2 stable — their internals layouts differ.  Building
# `_radia_pybind.pyd` against system pybind11 then loading under
# ngsolve 2606 produces `unknown base type "ngfem::CoefficientFunction"`
# because the type registries are not shared across pybind11 versions.
# We need to put the netgen include dir AHEAD of pybind11's system
# include so `#include <pybind11/pybind11.h>` resolves to ngsolve's
# bundled headers.
if(RADIA_BUILD_MATLAB_MEX)
    set(NGSOLVE_BUNDLED_INC "${PYTHON_SITE_PACKAGES}/netgen/include")
    set(NGSOLVE_COMPAT_INC "${NGSOLVE_BUNDLED_INC}/include")
else()
    execute_process(
        COMMAND ${Python3_EXECUTABLE} -c "import netgen, os; print(os.path.dirname(netgen.__file__))"
        OUTPUT_VARIABLE _NETGEN_PKG_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    set(NGSOLVE_BUNDLED_INC "${_NETGEN_PKG_DIR}/include")
    set(NGSOLVE_COMPAT_INC "${NGSOLVE_BUNDLED_INC}/include")
    # Linux wheel layout: the bundled headers (and pybind11) live in
    # <site-packages>/include/netgen instead of <site-packages>/netgen/include.
    if(NOT WIN32 AND NOT EXISTS "${NGSOLVE_BUNDLED_INC}/pybind11/pybind11.h"
            AND EXISTS "${PYTHON_SITE_PACKAGES}/include/netgen/pybind11/pybind11.h")
        set(NGSOLVE_BUNDLED_INC "${PYTHON_SITE_PACKAGES}/include/netgen")
        set(NGSOLVE_COMPAT_INC "${NGSOLVE_BUNDLED_INC}/include")
    endif()
    if(EXISTS "${NGSOLVE_BUNDLED_INC}/pybind11/pybind11.h")
        message(STATUS "ngsolve bundled pybind11: ${NGSOLVE_BUNDLED_INC}/pybind11")
    else()
        message(WARNING "ngsolve bundled pybind11 NOT FOUND at ${NGSOLVE_BUNDLED_INC}/pybind11 -- ABI mismatch with system pybind11 likely")
    endif()
endif()

# Radia source directories
set(CORE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/core")
set(LIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/lib")
set(EXT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/ext")
set(PYTHON_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/radia")
# FFT adapters live in src/ext/genmath and follow the explicit provider selection.

# File name suffix of the extension modules copied into src/radia after the build
if(WIN32)
	set(RADIA_PYMOD_SUFFIX ".pyd")
else()
	set(RADIA_PYMOD_SUFFIX ".so")
endif()


# Provider choice is resolved at build time, never by runtime probing.
string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _RADIA_ARCH)
if((WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux") AND _RADIA_ARCH MATCHES "^(amd64|x86_64)$")
    set(_RADIA_REQUIRED_PROVIDER "mkl")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND _RADIA_ARCH MATCHES "^(aarch64|arm64)$")
    set(_RADIA_REQUIRED_PROVIDER "nvpl")
else()
    message(FATAL_ERROR "Unsupported Radia provider architecture: ${CMAKE_SYSTEM_NAME}/${CMAKE_SYSTEM_PROCESSOR}")
endif()
set(RADIA_BLAS_PROVIDER "${_RADIA_REQUIRED_PROVIDER}" CACHE STRING "Explicit LP64 provider (mkl or nvpl)")
if(NOT RADIA_BLAS_PROVIDER STREQUAL _RADIA_REQUIRED_PROVIDER)
    message(FATAL_ERROR "Provider mismatch: ${RADIA_BLAS_PROVIDER}; this architecture requires ${_RADIA_REQUIRED_PROVIDER}")
endif()
string(TOUPPER "${RADIA_BLAS_PROVIDER}" _RADIA_PROVIDER_DEFINE)
add_compile_definitions(RADIA_BLAS_${_RADIA_PROVIDER_DEFINE}=1)
include_directories("${CORE_DIR}")
# BLAS/LAPACK: preserve x86 oneMKL from the selected Python environment;
# an explicit MKLROOT may select a controlled external x86 installation.
# Linux aarch64 requires the separate NVPL development prefix.

if(WIN32)
	# Intel MKL (required). Prefer the pip mkl-devel layout belonging to the
	# exact Python interpreter used for this build.
	set(_MKL_CANDIDATES)
	execute_process(
		COMMAND ${Python3_EXECUTABLE} -c "import pathlib, sys; print(pathlib.Path(sys.prefix) / 'Library')"
		OUTPUT_VARIABLE _PYTHON_MKL_ROOT
		OUTPUT_STRIP_TRAILING_WHITESPACE
		ERROR_QUIET
	)
	if(_PYTHON_MKL_ROOT)
		list(APPEND _MKL_CANDIDATES "${_PYTHON_MKL_ROOT}")
	endif()
	if(DEFINED ENV{MKLROOT})
		list(APPEND _MKL_CANDIDATES "$ENV{MKLROOT}")
	endif()
	set(_MKL_REQUIRED_RUNTIME_NAMES
		mkl_rt
		mkl_core
		mkl_intel_thread
		mkl_avx2
		mkl_def
	)
	set(MKL_DIR "")
	foreach(_MKL_CANDIDATE IN LISTS _MKL_CANDIDATES)
		file(TO_CMAKE_PATH "${_MKL_CANDIDATE}" _MKL_CANDIDATE_NORM)
		set(_MKL_CANDIDATE_COMPLETE TRUE)
		if(NOT EXISTS "${_MKL_CANDIDATE_NORM}/lib/mkl_rt.lib")
			set(_MKL_CANDIDATE_COMPLETE FALSE)
		endif()
		foreach(_MKL_RUNTIME_NAME IN LISTS _MKL_REQUIRED_RUNTIME_NAMES)
			if(NOT EXISTS "${_MKL_CANDIDATE_NORM}/bin/${_MKL_RUNTIME_NAME}.3.dll")
				set(_MKL_CANDIDATE_COMPLETE FALSE)
			endif()
		endforeach()
		if(_MKL_CANDIDATE_COMPLETE)
			set(MKL_DIR "${_MKL_CANDIDATE_NORM}")
			break()
		endif()
	endforeach()
	set(MKL_INCLUDE_DIR "${MKL_DIR}/include")
	set(MKL_LIB_DIR "${MKL_DIR}/lib")
	set(MKL_BIN_DIR "${MKL_DIR}/bin")
	set(MKL_RUNTIME_ABI "3")
	set(MKL_RT_DLL "${MKL_BIN_DIR}/mkl_rt.${MKL_RUNTIME_ABI}.dll")
	# CPU Python extensions use their supported oneMKL runtime closure.
	set(MKL_RUNTIME_DLLS)
	foreach(_MKL_RUNTIME_NAME IN ITEMS
		mkl_rt
		mkl_core
		mkl_intel_thread
		mkl_avx2
		mkl_def
	)
		set(_MKL_RUNTIME_DLL
			"${MKL_BIN_DIR}/${_MKL_RUNTIME_NAME}.${MKL_RUNTIME_ABI}.dll")
		if(NOT EXISTS "${_MKL_RUNTIME_DLL}")
			message(FATAL_ERROR
				"Intel MKL 2026 runtime not found: ${_MKL_RUNTIME_DLL}. "
				"Install pip package mkl-devel>=2026,<2027.")
		endif()
		list(APPEND MKL_RUNTIME_DLLS "${_MKL_RUNTIME_DLL}")
	endforeach()

	# Use mkl_rt.lib (dynamic linking) - works with both Intel and MSVC compilers
	set(MKL_LIB "${MKL_LIB_DIR}/mkl_rt.lib")
	if(EXISTS ${MKL_LIB})
		message(STATUS "Intel MKL 2026 found: ${MKL_LIB}")
		message(STATUS "Intel MKL runtime: ${MKL_RT_DLL}")
		set(BLAS_LIB ${MKL_LIB})
		set(BLAS_INCLUDE_DIR ${MKL_INCLUDE_DIR})
		set(USE_MKL_FOUND TRUE)
	else()
		message(FATAL_ERROR "Intel MKL not found. Install pip package mkl-devel>=2026,<2027.")
	endif()
elseif(RADIA_BLAS_PROVIDER STREQUAL "nvpl")
    if(NOT DEFINED ENV{NVPL_ROOT})
        message(FATAL_ERROR "Linux aarch64 requires explicit NVPL_ROOT (25.11, LP64 sequential)")
    endif()
    file(TO_CMAKE_PATH "$ENV{NVPL_ROOT}" NVPL_DIR)
    set(BLAS_INCLUDE_DIR "${NVPL_DIR}/include")
    foreach(_header nvpl_blas_cblas.h nvpl_lapacke.h nvpl_fftw/fftw3.h)
        if(NOT EXISTS "${BLAS_INCLUDE_DIR}/${_header}")
            message(FATAL_ERROR "Missing NVPL development header: ${_header}")
        endif()
    endforeach()
    set(BLAS_LIB)
    foreach(_lib nvpl_lapack_lp64_seq nvpl_blas_lp64_seq nvpl_fftw)
        set(_file "${NVPL_DIR}/lib/lib${_lib}.so")
        if(NOT EXISTS "${_file}")
            message(FATAL_ERROR "Missing NVPL provider library: ${_file}")
        endif()
        list(APPEND BLAS_LIB "${_file}")
    endforeach()
else()
	# Linux: oneMKL from MKLROOT (e.g. an oneAPI environment module), single
	# dynamic runtime libmkl_rt.  The threading layer is selected at run time
	# (MKL_THREADING_LAYER).
	if(NOT DEFINED ENV{MKLROOT})
		message(FATAL_ERROR "Linux build: MKLROOT is not set (load the oneAPI MKL environment first)")
	endif()
	file(TO_CMAKE_PATH "$ENV{MKLROOT}" MKL_DIR)
	set(MKL_INCLUDE_DIR "${MKL_DIR}/include")
	set(MKL_LIB "${MKL_DIR}/lib/libmkl_rt.so")
	if(NOT EXISTS "${MKL_LIB}" OR NOT EXISTS "${MKL_INCLUDE_DIR}/mkl.h")
		message(FATAL_ERROR "Intel MKL not found under ${MKL_DIR} (need lib/libmkl_rt.so and include/mkl.h)")
	endif()
	message(STATUS "Intel MKL (Linux): ${MKL_LIB}")
	set(BLAS_LIB ${MKL_LIB})
	set(BLAS_INCLUDE_DIR ${MKL_INCLUDE_DIR})
	set(USE_MKL_FOUND TRUE)
endif()
set(RADIA_BLAS_FOUND TRUE)
file(WRITE "${CMAKE_BINARY_DIR}/radia-provider.json"
    "{\"provider\":\"${RADIA_BLAS_PROVIDER}\",\"integer_abi\":\"lp64\",\"architecture\":\"${CMAKE_SYSTEM_PROCESSOR}\"}\n")

# Radia core sources (organized by API functionality)
set(RADIA_CORE_SOURCES
	# API-organized files (new naming convention)
	${CORE_DIR}/rad_obj_creation.cpp          # Object creation (ObjRecMag, ObjCylMag, etc.)
	${CORE_DIR}/rad_material_impl.cpp         # Materials (MatLin, MatSatIsoFrm, MatApl, etc.)
	${CORE_DIR}/rad_transform_impl.cpp        # Transformations (TrfTrsl, TrfRot, etc.)
	${CORE_DIR}/rad_field_compute.cpp         # Field computation (Fld, FldLst, FldEnr, etc.)
	${CORE_DIR}/rad_obj_subdivision.cpp       # Legacy Triangle subdivision stubs
	${CORE_DIR}/rad_point_classify.cpp        # Point classification (inside/outside)
	${CORE_DIR}/rad_field_unified.cpp         # Unified field computation (inside/outside + batch)

	# Geometry files (descriptive names)
	${CORE_DIR}/rad_arc_current.cpp           # Arc with azimuthal current
	${CORE_DIR}/rad_elliptic_integral.cpp     # Elliptic integrals for coil field
	${CORE_DIR}/rad_type_cast.cpp             # Dynamic type casting
	${CORE_DIR}/rad_highorder_nodes.cpp       # High-order BND nodes for GMSH export
	${CORE_DIR}/rad_extruded_polygon.cpp      # Extruded polygon (prism)
	${CORE_DIR}/rad_filament.cpp              # Filament conductor
	${CORE_DIR}/rad_geometry_3d.cpp           # 3D geometry base class
	${CORE_DIR}/rad_group.cpp                 # Container/group of field sources
	${CORE_DIR}/rad_c_interface.cpp           # C-style interface functions
	${CORE_DIR}/rad_interaction.cpp           # Magnetic interaction between objects
	${CORE_DIR}/rad_planar_charges.cpp        # Shared 2D planar exterior field + Maxwell torque
	${CORE_DIR}/rad_io_buffer.cpp             # I/O buffer (errors and warnings)
	${CORE_DIR}/rad_math_methods.cpp          # Mathematical/numerical methods
	${CORE_DIR}/rad_material_def.cpp          # Material relaxation auxiliary
	${CORE_DIR}/rad_planar_2d_part1.cpp       # 2D planar objects (part 1)
	${CORE_DIR}/rad_planar_2d_part2.cpp       # 2D planar objects (part 2)
	${CORE_DIR}/rad_poly_analytical.cpp       # Analytical polygon field formulas
	${CORE_DIR}/rad_rectangular_block.cpp     # Rectangular parallelepiped
	${CORE_DIR}/rad_relaxation_methods.cpp    # Relaxation methods
	# rad_subdivided_*.cpp REMOVED (Phase C, 2026-04-16) - Subdivide API gone, use Cubit/Netgen meshing
	${CORE_DIR}/rad_serialization.cpp         # Interface functions
	${CORE_DIR}/rad_polyhedron.cpp            # Polyhedron with magnetization
	${CORE_DIR}/rad_hacapk.cpp                # Kernel-agnostic HACApK H-matrix lifecycle

	# PEEC Loop-Star matrix construction (Laplace kernel only)
	${CORE_DIR}/rad_peec_matrices.cpp         # PEEC Loop-Star matrix construction
	${CORE_DIR}/rad_peec_volume.cpp           # Finite-volume Green integral
	${CORE_DIR}/rad_hacapk_peec.cpp           # HACApK PEEC adapter (Ruehli filament kernel)
	${CORE_DIR}/rad_peec_tet.cpp               # Tetrahedral volume PEEC kernel (face currents)
	${CORE_DIR}/rad_peec_prima.cpp             # PRIMA reduction of dense branch port models
	${CORE_DIR}/rad_hacapk_peec_tet.cpp       # HACApK tetrahedral volume PEEC inductance
	${CORE_DIR}/rad_hacapk_bem.cpp            # HACApK scalar BEM adapter (Laplace SL/DL Galerkin)
	${CORE_DIR}/rad_hdiv_vim.cpp              # Symmetric HDiv-type VIM demag operator (N = B^T G B)
	${CORE_DIR}/rad_hdiv_hysteresis.cpp       # Energy-based B-input vector Stop material
	${CORE_DIR}/rad_hdiv_field_evaluator.cpp  # Persistent direct/tree BDM1 exterior-field evaluator
	${CORE_DIR}/rad_lie_map_batch.cpp         # Batched Dragt-Finn Lie-map ensemble tracking
	${CORE_DIR}/rad_lie_map_kernel.cpp        # Fourth-order Lie-map construction (jets + stage RK4 + composition)
	${CORE_DIR}/rad_truncated_lie_map.cpp     # Static Lie maps through order six
	${CORE_DIR}/rad_orbit_tracker.cpp         # Native 3D reference-orbit RK4 with measured planarity gate
	${CORE_DIR}/rad_hacapk_hdiv.cpp           # HACApK H-matrix for the HDiv-type VIM demag operator
	${CORE_DIR}/rad_hacapk_hdiv_entry.cpp     # Element-specific ChargeGram entry strategies
	${CORE_DIR}/rad_bem_galerkin.cpp          # Fast Galerkin SL/DL assembler (Sauter-Schwab + OpenMP)
	${CORE_DIR}/rad_biot_savart_filaments.cpp # Fast Biot-Savart H/A from finite-segment filaments (complex I)
	${CORE_DIR}/rad_biot_savart_surface.cpp   # Fast Biot-Savart B/A from triangulated surface (complex J_s)
	${CORE_DIR}/rad_equivalence_source.cpp    # Equivalence-theorem near-field source (Schelkunoff/Love static H, Phase A)
	${CORE_DIR}/rad_average_field.cpp         # Closed-form average B over a target box (Wakao Part 6 §7)
	${CORE_DIR}/rad_stream_function.cpp       # (ACA+)+TSVD stream-function solver (HACApK ACA+ + TSVD recompression)
	${CORE_DIR}/rad_evrs_tmethod.cpp          # EVRS/T-method algebra kernel (T --curl--> J, reduced VIM projection)
	${CORE_DIR}/rad_hybrid_vim_schur.cpp      # Complex Schur/SIBC helper kernels for hybrid VIM / mixed Galerkin reduction
	${CORE_DIR}/rad_motor_rom_c.cpp           # Angle-periodic motor ROM C ABI
	${CORE_DIR}/rad_beam_transfer.cpp         # Distributed canonical R/T/U transfer attribution
	${CORE_DIR}/rad_beam_dynamics.cpp         # Native EarlyTimes migration: fields, Lorentz RHS, RK4/Boris tracking
)

# Fast analytic regression for the dependency-free beam-transfer kernel.
# Solver-heavy accelerator validation remains under validation_test/.
include(CTest)
if(BUILD_TESTING)
    add_executable(test_hdiv_p1_charge_source tests/cpp/test_hdiv_p1_charge_source.cpp src/core/rad_hdiv_vim.cpp)
    target_include_directories(test_hdiv_p1_charge_source PRIVATE packages/radia-gpu/native/hdiv src/core)
    target_compile_definitions(test_hdiv_p1_charge_source PRIVATE RADIA_FIELD_SERIAL_ONLY)
    target_compile_features(test_hdiv_p1_charge_source PRIVATE cxx_std_17)
    add_test(NAME radia.hdiv_p1_charge_source.cpp COMMAND test_hdiv_p1_charge_source)
    add_executable(test_hdiv_p1_touching_rule tests/cpp/test_hdiv_p1_touching_rule.cpp src/core/rad_hdiv_vim.cpp)
    target_include_directories(test_hdiv_p1_touching_rule PRIVATE packages/radia-gpu/native/hdiv src/core)
    target_compile_definitions(test_hdiv_p1_touching_rule PRIVATE RADIA_FIELD_SERIAL_ONLY)
    target_compile_features(test_hdiv_p1_touching_rule PRIVATE cxx_std_17)
    add_test(NAME radia.hdiv_p1_touching_rule.cpp COMMAND test_hdiv_p1_touching_rule)
    add_executable(test_tri_field_hessian tests/cpp/test_tri_field_hessian.cpp src/core/rad_hdiv_vim.cpp)
    target_include_directories(test_tri_field_hessian PRIVATE packages/radia-gpu/native/hdiv src/core)
    target_compile_definitions(test_tri_field_hessian PRIVATE RADIA_FIELD_SERIAL_ONLY)
    target_compile_features(test_tri_field_hessian PRIVATE cxx_std_17)
    add_test(NAME radia.tri_field_hessian.cpp COMMAND test_tri_field_hessian)

    add_executable(test_ih_rotation_runtime
        tests/ih_rotation_runtime.cpp
        src/runtime/ih/radia_ih_runtime.cpp
        src/runtime/ih/radia_ih_thermal.cpp
        src/runtime/ih/radia_ih_transport.cpp)
    target_include_directories(test_ih_rotation_runtime PRIVATE src/runtime/ih)
    add_test(NAME radia.ih_rotation.cpp COMMAND test_ih_rotation_runtime)

	add_executable(test_rad_beam_transfer
		${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_rad_beam_transfer.cpp
		${CORE_DIR}/rad_beam_transfer.cpp
	)
	target_include_directories(test_rad_beam_transfer PRIVATE ${CORE_DIR})
	if(MSVC)
		target_compile_options(test_rad_beam_transfer PRIVATE /W4 /permissive-)
	else()
		target_compile_options(test_rad_beam_transfer PRIVATE -Wall -Wextra -Wpedantic)
	endif()
	add_test(NAME radia.beam_transfer.cpp COMMAND test_rad_beam_transfer)

	add_executable(test_rad_truncated_lie_map
		tests/cpp/test_rad_truncated_lie_map.cpp
		${CORE_DIR}/rad_truncated_lie_map.cpp
		${CORE_DIR}/rad_lie_map_kernel.cpp)
	target_include_directories(test_rad_truncated_lie_map PRIVATE ${CORE_DIR})
	target_compile_features(test_rad_truncated_lie_map PRIVATE cxx_std_17)
	add_test(NAME radia.truncated_lie_map.cpp COMMAND test_rad_truncated_lie_map)

	add_executable(validate_rad_truncated_lie_map EXCLUDE_FROM_ALL
		validation_test/lie_map_order/validate.cpp
		${CORE_DIR}/rad_truncated_lie_map.cpp)
	target_include_directories(validate_rad_truncated_lie_map PRIVATE ${CORE_DIR})
	target_compile_features(validate_rad_truncated_lie_map PRIVATE cxx_std_17)

	add_executable(test_rad_beam_dynamics
		${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_rad_beam_dynamics.cpp
		${CORE_DIR}/rad_beam_dynamics.cpp
	)
	target_include_directories(test_rad_beam_dynamics PRIVATE ${CORE_DIR})
	if(MSVC)
		target_compile_options(test_rad_beam_dynamics PRIVATE /W4 /permissive-)
	else()
		target_compile_options(test_rad_beam_dynamics PRIVATE -Wall -Wextra -Wpedantic)
	endif()
	add_test(NAME radia.beam_dynamics.cpp COMMAND test_rad_beam_dynamics)

	# Header-only arc kernel: an axial closed form, four independent volume
	# integration references with a convergence check, five boundary partition
	# identities and ten two-sided boundary limits. The partition and continuity
	# checks are consistency checks, not independent field references. It does
	# not certify the Python extension, CoilBuilder placement or vector-potential
	# accuracy; the integration tests do.
	add_executable(test_rad_arc_section
		${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_rad_arc_section.cpp
	)
	target_include_directories(test_rad_arc_section PRIVATE ${CORE_DIR})
	target_compile_features(test_rad_arc_section PRIVATE cxx_std_17)
	if(MSVC)
		target_compile_options(test_rad_arc_section PRIVATE /W4 /permissive-)
	else()
		target_compile_options(test_rad_arc_section PRIVATE -Wall -Wextra -Wpedantic)
	endif()
	add_test(NAME radia.arc_section.cpp COMMAND test_rad_arc_section)
	set_tests_properties(radia.arc_section.cpp PROPERTIES TIMEOUT 120)

	# Header-only GPU reserve rule: buffers live together are checked together.
	add_executable(test_hdiv_device_reserve
		${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_hdiv_device_reserve.cpp
	)
	target_include_directories(test_hdiv_device_reserve PRIVATE "${PROJECT_SOURCE_DIR}/packages/radia-gpu/native/hdiv")
	target_compile_features(test_hdiv_device_reserve PRIVATE cxx_std_17)
	if(MSVC)
		target_compile_options(test_hdiv_device_reserve PRIVATE /W4 /permissive-)
	else()
		target_compile_options(test_hdiv_device_reserve PRIVATE -Wall -Wextra -Wpedantic)
	endif()
	add_test(NAME radia.hdiv_device_reserve.cpp COMMAND test_hdiv_device_reserve)


endif()

# Platform-neutral C ABI for Simulink S-functions, Modelica, and FMI wrappers.
# The same source is also compiled into _radia_pybind above so the ABI cannot
# silently drift away from the Python package build.
add_library(radia_motor_rom SHARED
	${CORE_DIR}/rad_motor_rom_c.cpp
)
if(MSVC)
	# This source is also compiled into _radia_pybind and owns the C ABI's
	# exception-to-status translation boundary.
	set_source_files_properties(${CORE_DIR}/rad_motor_rom_c.cpp PROPERTIES
		COMPILE_OPTIONS /EHsc
	)
endif()
target_include_directories(radia_motor_rom PUBLIC ${CORE_DIR})
set_target_properties(radia_motor_rom PROPERTIES
	PREFIX ""
	OUTPUT_NAME "radia_motor_rom"
)
if(MSVC)
	target_compile_options(radia_motor_rom PRIVATE /O2 /W4)
else()
	target_compile_options(radia_motor_rom PRIVATE -O3 -Wall -Wextra)
endif()
add_custom_command(TARGET radia_motor_rom POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E copy_if_different
		"$<TARGET_FILE:radia_motor_rom>"
		"${CMAKE_SOURCE_DIR}/src/radia/$<TARGET_FILE_NAME:radia_motor_rom>"
	COMMENT "Copying motor ROM C ABI library to src/radia"
)

# Radia ext sources
set(RADIA_EXT_SOURCES
	${EXT_DIR}/auxparse/auxparse.cpp
	${EXT_DIR}/genmath/gmfft.cpp
	${EXT_DIR}/genmath/gmtrans.cpp
)

# HACApK sources (H-matrix with ACA+ compression)
# Note: C files compiled as C (not C++) to avoid typedef struct * compatibility issues
# Using standard HACApK 1.0.0 with ACA+
# MPI replaced with stub (single-process), TaskManager parallelization, unified logging
set(HACAPK_SOURCES
	${EXT_DIR}/HACApK/cHACApK_base.c
	${EXT_DIR}/HACApK/cHACApK_lib.c
	${EXT_DIR}/HACApK/cHACApK_cpp_impl.c
	${EXT_DIR}/HACApK/cHACApK_pca_cluster.c  # PCA cluster split for flat meshes (Phase 0.5 of H-LU project)
	${CORE_DIR}/rad_hacapk_parallel.cpp  # C++ TaskManager wrappers for HACApK C code
)

# Radia lib sources (main radia module)
set(RADIA_LIB_SOURCES
	${LIB_DIR}/radentry.cpp
)

# PEEC matrices nanobind module sources (separate module)
set(PEEC_MATRICES_API_SOURCE
	${LIB_DIR}/rad_peec_matrices_api.cpp  # nanobind PEEC matrix construction API
)

# ========================================
# Legacy modules (REMOVED)
# ========================================
# radia_ngsolve: Merged into _radia_pybind (RadiaFieldCF integrated, 2026-03)
# _radia (radpy_pyapi.cpp): Removed 2026-01, replaced by pybind11
#
# For the new pybind11 module, see: _radia_pybind target
# The Python package (__init__.py) imports from _radia_pybind.

# ========================================
# Test Programs
# ========================================

# Test for radTHMatrixFieldSource (Phase 2 validation)
# NOTE: Temporarily disabled - test_radhmat.cpp renamed to test_geometry_extraction.cpp
# add_executable(test_radhmat test_radhmat.cpp)
#
# # Link with Radia core libraries
# target_link_libraries(test_radhmat PRIVATE
# 	hacapk
# )
#
# # Link with FFTW and system libraries
# if(WIN32)
# 	if(EXISTS ${FFTW_LIB})
# 		target_link_libraries(test_radhmat PRIVATE ${FFTW_LIB})
# 	endif()
# 	target_link_libraries(test_radhmat PRIVATE version.lib)
# endif()
#
# # Add Radia core source files directly to test (since radia is a Python module)
# target_sources(test_radhmat PRIVATE
# 	${RADIA_CORE_SOURCES}
# 	${EXT_DIR}/auxparse/auxparse.cpp
# 	${EXT_DIR}/genmath/gmfft.cpp
# 	${EXT_DIR}/genmath/gmtrans.cpp
# 	${RADIA_LIB_SOURCES}
# )
#
# # Add include directories
# target_include_directories(test_radhmat PRIVATE
# 	${CORE_DIR}
# 	${LIB_DIR}
# 	${EXT_DIR}/auxparse
# 	${EXT_DIR}/genmath
# 	${EXT_DIR}/HACApK
# 	${FFTW_DIR}
# )
#
# # Add compile definitions
# target_compile_definitions(test_radhmat PRIVATE
# 	ALPHA__LIB__
# 	FFTW_ENABLE_FLOAT
# 	NO_TIMER
# 	ANSI_DECLARATORS
# 	_GM_WITHOUT_BASE
# 	_CRT_SECURE_NO_WARNINGS
# 	$<$<CONFIG:Debug>:_DEBUG>
# 	$<$<CONFIG:Release>:NDEBUG>
# 	$<$<PLATFORM_ID:Windows>:WIN32>
# 	$<$<PLATFORM_ID:Windows>:_WINDOWS>
# )
#
# # Compiler-specific flags
# if(MSVC)
# 	target_compile_options(test_radhmat PRIVATE
# 		/wd4244  # Disable conversion warnings
# 		/wd4267  # Disable size_t conversion warnings
# 	)
# elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
# 	target_compile_options(test_radhmat PRIVATE
# 		-Wno-conversion
# 		-Wno-sign-conversion
# 		-Wno-unused-variable
# 	)
# elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
# 	target_compile_options(test_radhmat PRIVATE
# 		-Wno-conversion
# 		-Wno-sign-conversion
# 		-Wno-unused-variable
# 	)
# endif()
#
# message(STATUS "test_radhmat executable configured")

# test_polygon_field removed (no longer needed)

# ========================================
# PEEC Matrices Python Module (peec_matrices.pyd)
# ========================================
# Independent nanobind module for PEEC matrix construction
# Style follows radia_ngsolve.cpp for consistency

set(Python_EXECUTABLE "${Python3_EXECUTABLE}")
find_package(Python 3.12 REQUIRED COMPONENTS Interpreter Development.Module)
if(NOT nanobind_DIR)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_VARIABLE nanobind_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
        COMMAND_ERROR_IS_FATAL ANY
    )
endif()
find_package(nanobind 3.1.0 EXACT CONFIG REQUIRED)

# Match the existing PEEC target's speed optimization and link-time optimization.
nanobind_add_module(peec_matrices NB_STATIC NOMINSIZE LTO
	${PEEC_MATRICES_API_SOURCE}
	${CORE_DIR}/rad_peec_matrices.cpp
	${CORE_DIR}/rad_peec_volume.cpp
	${CORE_DIR}/rad_peec_axisym.cpp
	${CORE_DIR}/rad_peec_tet.cpp
	${CORE_DIR}/rad_peec_prima.cpp
)

# Add include directories
target_include_directories(peec_matrices PRIVATE
	${CORE_DIR}
	${EXT_DIR}/genmath
)

# Add compile definitions
target_compile_definitions(peec_matrices PRIVATE
	_CRT_SECURE_NO_WARNINGS
	$<$<CONFIG:Debug>:_DEBUG>
	$<$<CONFIG:Release>:NDEBUG>
	$<$<PLATFORM_ID:Windows>:WIN32>
)

# Intel MKL for BLAS operations (if available)
if(RADIA_BLAS_FOUND)
	target_link_libraries(peec_matrices PRIVATE ${BLAS_LIB})
	target_include_directories(peec_matrices PRIVATE ${BLAS_INCLUDE_DIR})
	target_compile_definitions(peec_matrices PRIVATE HAVE_LAPACK)
	message(STATUS "Using Intel MKL for peec_matrices: ${BLAS_LIB}")
endif()

# Link Windows system libraries
if(WIN32)
	target_link_libraries(peec_matrices PRIVATE version.lib)
	if(MSVC)
		target_link_options(peec_matrices PRIVATE /NODEFAULTLIB:LIBCMT)
	endif()
endif()

# Parallelization: NGSolve TaskManager (via ngstd)
target_link_libraries(peec_matrices PRIVATE ngstd)
target_include_directories(peec_matrices BEFORE PRIVATE ${NGSOLVE_BUNDLED_INC} ${NGSOLVE_COMPAT_INC} ${Netgen_INCLUDE_DIRS} ${NGSolve_INCLUDE_DIRS})

# Compiler-specific flags
if(MSVC)
	target_compile_options(peec_matrices PRIVATE
		/O2
		/fp:fast
		/W0
		/wd4244
		/wd4267
	)
	message(STATUS "Using MSVC compiler for peec_matrices")
elseif(CMAKE_CXX_COMPILER_ID MATCHES "IntelLLVM")
	if(WIN32)
		target_compile_options(peec_matrices PRIVATE /O3 /fp:fast /W0)
	else()
		# Linux icx/icpx spelling of /O3 /fp:fast /W0
		target_compile_options(peec_matrices PRIVATE -O3 -fp-model=fast -w)
	endif()
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
	target_compile_options(peec_matrices PRIVATE
		-Wno-conversion
		-Wno-sign-conversion
	)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
	target_compile_options(peec_matrices PRIVATE
		-Wno-conversion
		-Wno-sign-conversion
	)
endif()

# Keep direct single-target builds usable.  Build.ps1 also performs a final
# package sync, but developers commonly rebuild this target directly after an
# NGSolve upgrade.  Without this target-owned copy, src/radia can silently keep
# an ABI-incompatible peec_matrices.pyd from an older NGSolve release.
add_custom_command(TARGET peec_matrices POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E copy_if_different
		"$<TARGET_FILE:peec_matrices>"
		"${CMAKE_SOURCE_DIR}/src/radia/peec_matrices${RADIA_PYMOD_SUFFIX}"
	COMMENT "Copying peec_matrices${RADIA_PYMOD_SUFFIX} to src/radia"
)

# Post-build: Copy required DLLs
if(WIN32 AND USE_MKL_FOUND)
	add_custom_command(TARGET peec_matrices POST_BUILD
		COMMAND ${CMAKE_COMMAND} -E copy_if_different
			"${MKL_RT_DLL}"
			"$<TARGET_FILE_DIR:peec_matrices>"
		COMMENT "Copying mkl_rt.3.dll for peec_matrices"
	)
endif()

message(STATUS "peec_matrices module configured")

# ========================================
# Radia pybind11 Module (_radia_pybind.pyd)
# ========================================
# pybind11 bindings following NGSolve patterns
# This is the sole Python binding (radpy_pyapi.cpp removed 2026-01)

set(RADIA_PYBIND_SOURCES
	${CORE_DIR}/rad_coefficient_field.cpp
	${CMAKE_CURRENT_SOURCE_DIR}/src/lib/radia_pybind.cpp
	${CMAKE_CURRENT_SOURCE_DIR}/src/lib/rad_hdiv_reduced_material_pybind.cpp
	${CORE_DIR}/rad_hdiv_reduced_material.cpp
	${CMAKE_CURRENT_SOURCE_DIR}/src/lib/rad_beam_transfer_pybind.cpp
	${CMAKE_CURRENT_SOURCE_DIR}/src/lib/rad_beam_dynamics_pybind.cpp
	${CMAKE_CURRENT_SOURCE_DIR}/src/lib/rad_beam_ngsolve.cpp
)

# Reuse the same native objects across frontends. Python callbacks and bindings
# are compiled separately so the core has no Python compile or link dependency.
add_library(radia_core OBJECT
	${RADIA_CORE_SOURCES}
	${RADIA_EXT_SOURCES}
	${HACAPK_SOURCES}
	${RADIA_LIB_SOURCES}
)
set_target_properties(radia_core PROPERTIES
	POSITION_INDEPENDENT_CODE ON
	C_VISIBILITY_PRESET hidden
	CXX_VISIBILITY_PRESET hidden
)
pybind11_add_module(_radia_pybind ${RADIA_PYBIND_SOURCES})
if(RADIA_BUILD_MATLAB_MEX AND NOT NGSOLVE_USE_PYTHON)
    set(RADIA_MATLAB_PYBIND_HEADERS "" CACHE PATH "Isolated pybind11 headers matching the oracle wheel")
    if(NOT EXISTS "${RADIA_MATLAB_PYBIND_HEADERS}/pybind11/pybind11.h"
       OR EXISTS "${RADIA_MATLAB_PYBIND_HEADERS}/core"
       OR EXISTS "${RADIA_MATLAB_PYBIND_HEADERS}/comp.hpp")
        message(FATAL_ERROR "Use a pybind11-only include directory from the matching wheel")
    endif()
    target_include_directories(_radia_pybind BEFORE PRIVATE "${RADIA_MATLAB_PYBIND_HEADERS}")
    set(RADIA_MATLAB_ORACLE_LIB_DIR "" CACHE PATH "Matching wheel import libraries")
    target_sources(_radia_pybind PRIVATE $<TARGET_OBJECTS:radia_core>)
    target_compile_definitions(_radia_pybind PRIVATE $<TARGET_PROPERTY:ngstd,INTERFACE_COMPILE_DEFINITIONS>)
    target_compile_options(_radia_pybind PRIVATE $<TARGET_PROPERTY:ngstd,INTERFACE_COMPILE_OPTIONS>)
    foreach(component IN ITEMS libngsolve nglib ngcore)
        if(NOT EXISTS "${RADIA_MATLAB_ORACLE_LIB_DIR}/${component}.lib")
            message(FATAL_ERROR "Missing oracle import library: ${component}")
        endif()
        target_link_libraries(_radia_pybind PRIVATE "${RADIA_MATLAB_ORACLE_LIB_DIR}/${component}.lib")
    endforeach()
    if(RADIA_BLAS_FOUND)
        target_link_libraries(_radia_pybind PRIVATE ${BLAS_LIB})
    endif()
    target_compile_options(_radia_pybind PRIVATE /arch:AVX2)
    target_compile_options(radia_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/arch:AVX2>)
else()
    target_link_libraries(_radia_pybind PRIVATE radia_core)
endif()

foreach(target IN ITEMS radia_core _radia_pybind)
	target_include_directories(${target} PRIVATE
		${CORE_DIR}
		${LIB_DIR}
		${EXT_DIR}/auxparse
		${EXT_DIR}/genmath
		${EXT_DIR}/HACApK
	)
	target_compile_definitions(${target} PRIVATE
		_CRT_SECURE_NO_WARNINGS
		_GM_WITHOUT_BASE
		ALPHA__DLL__
		ANSI_DECLARATORS
		HACAPK_RADIA_LOGGING
	)
	if(RADIA_BLAS_FOUND)
		target_include_directories(${target} PRIVATE ${BLAS_INCLUDE_DIR})
		target_compile_definitions(${target} PRIVATE HAVE_LAPACK)
	endif()
endforeach()
if(RADIA_BLAS_FOUND)
	target_link_libraries(radia_core PUBLIC ${BLAS_LIB})
endif()

# Link Windows system libraries
if(WIN32)
	target_link_libraries(_radia_pybind PRIVATE version.lib)
	if(MSVC)
		target_link_options(_radia_pybind PRIVATE /NODEFAULTLIB:LIBCMT)
		# Increase stack size to 16MB for deep HACApK cluster tree recursion
		# Default is 1MB which causes stack overflow at ~30,000+ elements
		target_link_options(_radia_pybind PRIVATE /STACK:16777216)
	endif()
endif()

# NGSolve integration: TaskManager (ngstd) + CoefficientFunction (ngfem, ngcomp)
target_link_libraries(radia_core PUBLIC ngstd ngfem ngcomp ngbla)
# Use BEFORE so the bundled pybind11 (in netgen/include/pybind11/) is
# found ahead of the system pybind11.  ngsolve 2606 ships pybind11
# 3.1.0a0 (not on PyPI; only 3.0.x is) and pybind11's `internals` type
# registry has a different layout between 3.0.x and 3.1.0a0 — building
# `_radia_pybind` against system pybind11 3.0.2 then loading under
# ngsolve 2606 fails with `generic_type: type "RadiaField" referenced
# unknown base type "ngfem::CoefficientFunction"`.  Putting the netgen
# include dir BEFORE the system pybind11 path makes
# `#include <pybind11/pybind11.h>` resolve to ngsolve's bundled
# 3.1.0a0 headers, which matches ngsolve's compiled-in pybind11.
target_include_directories(_radia_pybind BEFORE PRIVATE
    ${NGSOLVE_BUNDLED_INC}
    ${NGSOLVE_COMPAT_INC}
    ${Netgen_INCLUDE_DIRS}
    ${NGSolve_INCLUDE_DIRS}
)
target_include_directories(radia_core BEFORE PRIVATE
    ${NGSOLVE_BUNDLED_INC}
    ${NGSOLVE_COMPAT_INC}
    ${Netgen_INCLUDE_DIRS}
    ${NGSolve_INCLUDE_DIRS}
)

foreach(target IN ITEMS radia_core _radia_pybind)

	# Compiler-specific flags
	if(MSVC)
		target_compile_options(${target} PRIVATE
			/O2
			/fp:fast
			/W0
			/wd4244
			/wd4267
			# Python's installation can contain stale core/*.hpp files. Force the
			# headers from the selected Netgen package before any Python include path.
			"$<$<COMPILE_LANGUAGE:CXX>:/FI${NGSOLVE_BUNDLED_INC}/core/taskmanager.hpp>"
			"$<$<COMPILE_LANGUAGE:CXX>:/FI${NGSOLVE_BUNDLED_INC}/core/localheap.hpp>"
		)
	elseif(CMAKE_CXX_COMPILER_ID MATCHES "IntelLLVM")
		if(WIN32)
			target_compile_options(${target} PRIVATE /O3 /fp:fast /W0)
		else()
			# Linux icx/icpx spelling of /O3 /fp:fast /W0
			target_compile_options(${target} PRIVATE -O3 -fp-model=fast -w)
		endif()
	elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
		target_compile_options(${target} PRIVATE
			-Wno-conversion
			-Wno-sign-conversion
		)
	elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
		target_compile_options(${target} PRIVATE
			-Wno-conversion
			-Wno-sign-conversion
		)
	endif()

endforeach()

# Post-build: Copy to src/radia
add_custom_command(TARGET _radia_pybind POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E copy_if_different
		"$<TARGET_FILE:_radia_pybind>"
		"${CMAKE_SOURCE_DIR}/src/radia/_radia_pybind${RADIA_PYMOD_SUFFIX}"
	COMMENT "Copying _radia_pybind${RADIA_PYMOD_SUFFIX} to src/radia"
)

message(STATUS "_radia_pybind module configured (pybind11 bindings)")

# ========================================
# ams module (NGSolve preconditioners + Krylov solvers)
# ========================================
# Compact AMS and COCR for HCurl eddy-current systems.
# Source: src/ext/ams/ (formerly the standalone ngsolve-sparsesolv
# PyPI package; absorbed into the Radia wheel 2026-05-08 to fix the
# 100号機 ImportError that was blocking calc_fem_kelvin and
# vector_potential_solver).
#
# Imported as `radia.ams` (the .pyd lives at
# src/radia/ams.pyd alongside _radia_pybind.pyd).

if(NOT RADIA_BUILD_MATLAB_MEX OR NGSOLVE_USE_PYTHON)
set(RADIA_AMS_DIR "${EXT_DIR}/ams")

add_ngsolve_python_module(ams
	${RADIA_AMS_DIR}/ngsolve/python_module.cpp
)

target_include_directories(ams PRIVATE
	${RADIA_AMS_DIR}/include
)

# pybind11 ABI fix (same rationale as _radia_pybind line ~575): force
# ngsolve's bundled pybind11 headers ahead of system pybind11.
target_include_directories(ams BEFORE PRIVATE ${NGSOLVE_BUNDLED_INC} ${NGSOLVE_COMPAT_INC})

target_compile_definitions(ams PRIVATE
	RADIA_AMS_USE_NGSOLVE_TASKMANAGER
	RADIA_AMS_USE_BLAS
	_CRT_SECURE_NO_WARNINGS
	$<$<CONFIG:Debug>:_DEBUG>
	$<$<CONFIG:Release>:NDEBUG>
)

if(MSVC)
	target_compile_options(ams PRIVATE
		/arch:AVX2
		/O2
		/fp:fast
		/W0
		/wd4244
		/wd4267
	)
elseif(_RADIA_ARCH MATCHES "^(amd64|x86_64)$")
	target_compile_options(ams PRIVATE -mavx2 -mfma)
endif()

# Intel MKL for BLAS/LAPACK (ams uses dense ops in AMG coarse solve)
if(RADIA_BLAS_FOUND)
	target_link_libraries(ams PRIVATE ${BLAS_LIB})
	target_include_directories(ams PRIVATE ${BLAS_INCLUDE_DIR})
endif()

# Post-build: Copy to src/radia
add_custom_command(TARGET ams POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E copy_if_different
		"$<TARGET_FILE:ams>"
		"${CMAKE_SOURCE_DIR}/src/radia/ams${RADIA_PYMOD_SUFFIX}"
	COMMENT "Copying ams${RADIA_PYMOD_SUFFIX} to src/radia"
)

message(STATUS "ams module configured (NGSolve preconditioners)")

# ========================================
# axifem module (Henrotte/Meeker axisymmetric FE for NGSolve)
# ========================================
# FEMM-style axisymmetric finite elements: shape functions linear in
# {1, r^2, z}, giving B_z constant per element and B_r ~ 1/r per element
# without the standard P1 axis singularity.  P1 triangles + Q1/Q2 axis-
# aligned quads + bilinear form integrators (Stiffness, SigmaMass).
#
# Source: src/ext/axifem/ (formerly a standalone axifem add-on; absorbed
# into the radia-core wheel 2026-05-10 to fix the
# 100号機 / historical_cpu_worker ImportError that was blocking IH axisymmetric work).
#
# Imported as `radia.axifem` (the .pyd lives at
# src/radia/axifem.pyd alongside _radia_pybind.pyd).
#
# Reference: F. Henrotte et al., IEEE TMag 9(2):1352-1355, 1993.
#            D. Meeker, FEMM 4.2 axisymmetric formulation notes.

set(AXIFEM_DIR "${EXT_DIR}/axifem")

add_ngsolve_python_module(axifem
	${AXIFEM_DIR}/axifem.cpp
	${AXIFEM_DIR}/axi_henrotte_fe.cpp
	${AXIFEM_DIR}/axi_henrotte_fespace.cpp
	${AXIFEM_DIR}/axi_henrotte_integrators.cpp
	${AXIFEM_DIR}/axi_henrotte_numeric.cpp
)

target_include_directories(axifem PRIVATE
	${AXIFEM_DIR}
)

# pybind11 ABI fix (same rationale as _radia_pybind line ~575): force
# ngsolve's bundled pybind11 headers ahead of system pybind11.  Without
# this, axifem.pyd is built against system pybind11 3.0.2 and
# fails at import with `ImportError: generic_type: ... referenced unknown
# base type "ngfem::FiniteElement"` when ngsolve 2606 uses bundled
# 3.1.0a0 at runtime.  (Caught by v4.80.2 CI 2026-05-28 by the axifem
# import tests.)
target_include_directories(axifem BEFORE PRIVATE ${NGSOLVE_BUNDLED_INC} ${NGSOLVE_COMPAT_INC})

target_compile_definitions(axifem PRIVATE
	RADIA_AXIFEM_PHASE_2B
	_CRT_SECURE_NO_WARNINGS
	$<$<CONFIG:Debug>:_DEBUG>
	$<$<CONFIG:Release>:NDEBUG>
)

if(MSVC)
	target_compile_options(axifem PRIVATE
		/O2
		/fp:fast
		/W0
		/wd4244
		/wd4267
	)
endif()

# Post-build: Copy to src/radia
add_custom_command(TARGET axifem POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E copy_if_different
		"$<TARGET_FILE:axifem>"
		"${CMAKE_SOURCE_DIR}/src/radia/axifem${RADIA_PYMOD_SUFFIX}"
	COMMENT "Copying axifem${RADIA_PYMOD_SUFFIX} to src/radia"
)

message(STATUS "axifem module configured (Henrotte axisymmetric FE)")

endif()

# Equation editing and document output belong to the independent EqnEdit64 product.

# Preserve finite-volume Gaussian tail and axisymmetric near-field subtraction cancellation under optimized builds.
set_source_files_properties(${CORE_DIR}/rad_peec_volume.cpp ${CORE_DIR}/rad_peec_axisym.cpp ${CORE_DIR}/rad_peec_tet.cpp ${CORE_DIR}/rad_peec_prima.cpp PROPERTIES
    COMPILE_OPTIONS "$<$<CXX_COMPILER_ID:MSVC>:/fp:precise>;$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-fno-fast-math>")

if(RADIA_BUILD_MATLAB_MEX)
    add_subdirectory(packages/radia-simulink/native/cpu_mex)
endif()
