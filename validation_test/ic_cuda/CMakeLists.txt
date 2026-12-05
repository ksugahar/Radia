cmake_minimum_required(VERSION 3.24)
project(radia_ic_lifecycle LANGUAGES CXX)

string(APPEND CMAKE_CUDA_FLAGS_INIT " -cudadevrt none -cudart shared")
set(CMAKE_CUDA_ARCHITECTURES 80)
set(CMAKE_CUDA_RUNTIME_LIBRARY Shared)
set(CMAKE_USER_MAKE_RULES_OVERRIDE_CUDA
  "${CMAKE_CURRENT_SOURCE_DIR}/../../packages/radia-simulink/native/cpu_mex/matlab_cuda_rules.cmake")
enable_language(CUDA)

if(NOT WIN32 OR NOT MSVC OR NOT MSVC_VERSION EQUAL 1944
   OR NOT CMAKE_CUDA_COMPILER_VERSION MATCHES "^12[.]8[.]")
  message(FATAL_ERROR "The IC lifecycle gateway requires MSVC 14.44 and CUDA 12.8")
endif()

find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY)
find_package(CUDAToolkit REQUIRED)
matlab_add_mex(NAME radia_cuda_ic
  SRC ../../packages/radia-simulink/native/radia_cuda_ic.cu
  LINK_TO CUDA::cudart CUDA::cublas CUDA::cusparse
    "${Matlab_ROOT_DIR}/extern/lib/win64/microsoft/gpumexbinder.lib"
  R2018a)
target_include_directories(radia_cuda_ic PRIVATE
  "${Matlab_ROOT_DIR}/toolbox/parallel/gpu/extern/include")
target_compile_definitions(radia_cuda_ic PRIVATE RADIA_IC_LIFECYCLE_TEST NOMINMAX)
set_target_properties(radia_cuda_ic PROPERTIES
  CUDA_ARCHITECTURES 80
  CUDA_STANDARD 17
  CUDA_STANDARD_REQUIRED ON
  CUDA_RUNTIME_LIBRARY Shared
  RUNTIME_OUTPUT_DIRECTORY "${RADIA_OUTPUT}")
