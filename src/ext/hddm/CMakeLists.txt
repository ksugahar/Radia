cmake_minimum_required(VERSION 3.26)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(RadiaHDDM LANGUAGES C CXX)
endif()

find_package(Python3 3.12 REQUIRED COMPONENTS Interpreter Development.SABIModule)
if(NOT TARGET ngsolve)
    find_package(NGSolve CONFIG REQUIRED)
endif()
if(NOT TARGET nanobind)
    message(FATAL_ERROR "HDDM requires the NGSolve SDK with shared nanobind")
endif()

include(ExternalProject)
set(HDDM_METIS_ARCHIVE "$ENV{HDDM_METIS_ARCHIVE}" CACHE FILEPATH "Offline copy of the pinned HDDM METIS archive")
set(metis_url "https://bitbucket.org/petsc/pkg-metis/get/v5.1.0-p12.tar.gz")
if(HDDM_METIS_ARCHIVE)
    set(metis_url "${HDDM_METIS_ARCHIVE}")
endif()
set(metis_prefix "${CMAKE_CURRENT_BINARY_DIR}/metis")
set(metis_library "${metis_prefix}/install/lib/${CMAKE_STATIC_LIBRARY_PREFIX}metis${CMAKE_STATIC_LIBRARY_SUFFIX}")
set(metis_args
    "-DCMAKE_C_COMPILER:FILEPATH=${CMAKE_C_COMPILER}"
    "-DCMAKE_BUILD_TYPE:STRING=${CMAKE_BUILD_TYPE}"
    "-DCMAKE_POLICY_VERSION_MINIMUM:STRING=3.15"
    "-DCMAKE_POLICY_DEFAULT_CMP0063:STRING=NEW"
    "-DCMAKE_POLICY_DEFAULT_CMP0091:STRING=NEW"
    "-DCMAKE_INSTALL_PREFIX:PATH=<INSTALL_DIR>"
    "-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON"
    "-DCMAKE_C_VISIBILITY_PRESET:STRING=hidden"
    "-DGKLIB_PATH:PATH=<SOURCE_DIR>/GKlib"
    "-DSHARED:BOOL=OFF"
    "-DOPENMP:BOOL=OFF")
if(DEFINED CMAKE_MSVC_RUNTIME_LIBRARY)
    list(APPEND metis_args "-DCMAKE_MSVC_RUNTIME_LIBRARY:STRING=${CMAKE_MSVC_RUNTIME_LIBRARY}")
endif()
ExternalProject_Add(hddm_metis_project
    PREFIX "${metis_prefix}"
    INSTALL_DIR "${metis_prefix}/install"
    URL "${metis_url}"
    URL_HASH SHA256=2f16abe87394d4fd1430d66a8995076c352af40f7a4d1c5300b3b1cc9d545663
    DOWNLOAD_EXTRACT_TIMESTAMP FALSE
    CMAKE_ARGS ${metis_args}
    INSTALL_BYPRODUCTS "${metis_library}")
file(MAKE_DIRECTORY "${metis_prefix}/install/include")
add_library(hddm_metis STATIC IMPORTED)
set_target_properties(hddm_metis PROPERTIES
    IMPORTED_LOCATION "${metis_library}"
    INTERFACE_INCLUDE_DIRECTORIES "${metis_prefix}/install/include")
add_dependencies(hddm_metis hddm_metis_project)

set(HDDM_MKL_ROOT "" CACHE PATH "oneMKL installation for standalone HDDM")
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

add_library(hddm MODULE
    module.cpp
    metis/graph.cpp
    src/dense_factor.cpp src/face_factor.cpp src/fgmres.cpp src/gauge.cpp
    src/input.cpp src/interior_factor.cpp src/partition.cpp src/partition_refine.cpp
    src/primal_repair.cpp src/serial_executor.cpp src/solver.cpp src/spatial_partition.cpp
    src/subdomain.cpp src/topology.cpp src/verification.cpp)
target_compile_features(hddm PRIVATE cxx_std_20)
target_include_directories(hddm PRIVATE include src "${BLAS_INCLUDE_DIR}")
target_compile_definitions(hddm PRIVATE NB_SHARED
    $<$<BOOL:${HDDM_MKL_HAS_GEMMTR}>:HDDM_MKL_HAS_GEMMTR>)
target_link_libraries(hddm PRIVATE ngsolve nanobind Python3::SABIModule "${BLAS_LIB}" hddm_metis)
set_target_properties(hddm PROPERTIES CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN YES WINDOWS_EXPORT_ALL_SYMBOLS OFF)
if(WIN32)
    set(hddm_suffix ".pyd")
else()
    set(hddm_suffix ".so")
endif()
if(DEFINED RADIA_PYMOD_SUFFIX)
    set(hddm_suffix "${RADIA_PYMOD_SUFFIX}")
endif()
set_target_properties(hddm PROPERTIES PREFIX "" SUFFIX "${hddm_suffix}")
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM" AND NOT MSVC)
    # The Intel default assumes finite values and may drop the input checks.
    target_compile_options(hddm PRIVATE -fp-model=precise)
endif()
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
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/../../../LICENSE-APACHE-2.0"
        "${CMAKE_CURRENT_SOURCE_DIR}/../../../THIRD_PARTY_NOTICES.md" DESTINATION radia)
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/../../cubit_to_netgen/LICENSE"
        DESTINATION radia RENAME LICENSE-LGPL-2.1)
else()
    set_target_properties(hddm PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
    add_custom_command(TARGET hddm POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "$<TARGET_FILE:hddm>"
            "${CMAKE_SOURCE_DIR}/src/radia/hddm${RADIA_PYMOD_SUFFIX}")
endif()
