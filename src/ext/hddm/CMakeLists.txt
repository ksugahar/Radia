cmake_minimum_required(VERSION 3.26)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(RadiaHDDM LANGUAGES CXX)
endif()

find_package(Python 3.12 REQUIRED COMPONENTS Interpreter Development.SABIModule)
if(NOT TARGET ngsolve)
    find_package(NGSolve CONFIG REQUIRED)
endif()
if(NOT TARGET nanobind)
    message(FATAL_ERROR "HDDM requires the NGSolve SDK with shared nanobind")
endif()

set(HDDM_METIS_ROOT "" CACHE PATH "Static METIS 5.1.0 installation")
set(HDDM_MKL_ROOT "" CACHE PATH "oneMKL installation for standalone HDDM")
find_path(HDDM_METIS_INCLUDE metis.h PATHS "${HDDM_METIS_ROOT}/include"
    NO_DEFAULT_PATH REQUIRED)
if(WIN32)
    set(metis_archive metis.lib)
else()
    set(metis_archive libmetis.a)
endif()
find_file(HDDM_METIS_ARCHIVE "${metis_archive}" PATHS "${HDDM_METIS_ROOT}/lib"
    "${HDDM_METIS_ROOT}/lib64" NO_DEFAULT_PATH REQUIRED)
if(NOT BLAS_LIB OR NOT BLAS_INCLUDE_DIR)
    find_path(BLAS_INCLUDE_DIR mkl.h HINTS "${HDDM_MKL_ROOT}/include" "$ENV{MKLROOT}/include" REQUIRED)
    find_library(BLAS_LIB mkl_rt HINTS "${HDDM_MKL_ROOT}/lib" "$ENV{MKLROOT}/lib" REQUIRED)
endif()

include(CheckCXXSourceCompiles)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_INCLUDES "${BLAS_INCLUDE_DIR}")
check_cxx_source_compiles("
#include <mkl.h>
int main() {
    return sizeof(&cblas_zgemmtr) == sizeof(&cblas_dgemmtr) ? 0 : 1;
}" HDDM_MKL_HAS_GEMMTR)
cmake_pop_check_state()

Python_add_library(hddm MODULE USE_SABI 3.12 WITH_SOABI
    module.cpp
    metis/graph.cpp
    src/dense_factor.cpp src/face_factor.cpp src/fgmres.cpp src/gauge.cpp
    src/input.cpp src/interior_factor.cpp src/partition.cpp src/partition_refine.cpp
    src/primal_repair.cpp src/serial_executor.cpp src/solver.cpp src/spatial_partition.cpp
    src/subdomain.cpp src/topology.cpp src/verification.cpp)
# The SDK's nanobind target supplies the same stable ABI definition.
get_target_property(hddm_definitions hddm COMPILE_DEFINITIONS)
list(FILTER hddm_definitions EXCLUDE REGEX "^Py_LIMITED_API=")
set_property(TARGET hddm PROPERTY COMPILE_DEFINITIONS "${hddm_definitions}")
target_compile_features(hddm PRIVATE cxx_std_20)
target_include_directories(hddm PRIVATE include src "${BLAS_INCLUDE_DIR}" "${HDDM_METIS_INCLUDE}")
target_compile_definitions(hddm PRIVATE NB_SHARED
    $<$<BOOL:${HDDM_MKL_HAS_GEMMTR}>:HDDM_MKL_HAS_GEMMTR>)
target_link_libraries(hddm PRIVATE ngsolve nanobind "${BLAS_LIB}" "${HDDM_METIS_ARCHIVE}")
set_target_properties(hddm PROPERTIES CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN YES WINDOWS_EXPORT_ALL_SYMBOLS OFF)
if(MSVC)
    target_compile_options(hddm PRIVATE /bigobj /utf-8)
    target_compile_definitions(hddm PRIVATE NOMINMAX)
    target_link_libraries(hddm PRIVATE psapi)
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(exports "${CMAKE_CURRENT_SOURCE_DIR}/exports.map")
    target_link_options(hddm PRIVATE "LINKER:--version-script=${exports}")
    set_property(TARGET hddm APPEND PROPERTY LINK_DEPENDS "${exports}")
endif()

install(TARGETS hddm LIBRARY DESTINATION radia)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/../../../LICENSE-APACHE-2.0" DESTINATION radia)
endif()
