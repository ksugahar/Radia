# Included by the Radia build after radia_core and _radia_pybind exist.
if(NOT TARGET radia_core OR NOT TARGET _radia_pybind)
  message(FATAL_ERROR "The MEX and pybind11 must share the root radia_core target")
endif()
if(NOT WIN32 OR NOT MSVC OR NOT MSVC_VERSION EQUAL 1944)
  message(FATAL_ERROR "The Radia MATLAB gateway requires Windows MSVC 14.44")
endif()
if(NOT NGSOLVE_USE_PYTHON)
  message(FATAL_ERROR "The MATLAB gateway requires the verified Python-enabled NGSolve wheel")
endif()
if(NOT RADIA_MATLAB_CUDA)
  find_package(Matlab REQUIRED)
endif()
option(RADIA_MATLAB_MINIMAL_CPU "Build only the CPU Fld and complex filament routes" OFF)
if(RADIA_MATLAB_MINIMAL_CPU AND RADIA_MATLAB_CUDA)
  message(FATAL_ERROR "The minimal MATLAB payload is CPU only")
endif()

set(mex_libraries radia_core version.lib)
if(RADIA_MATLAB_CUDA)
  list(APPEND mex_libraries CUDA::cudart CUDA::cublas CUDA::cusparse CUDA::cusolver
    "${Matlab_ROOT_DIR}/extern/lib/win64/microsoft/gpumexbinder.lib")
endif()
matlab_add_mex(NAME radia_mex SRC gateway.cpp field_mex.cpp LINK_TO ${mex_libraries} R2018a)
if(RADIA_MATLAB_MINIMAL_CPU)
  target_compile_definitions(radia_mex PRIVATE RADIA_MEX_MINIMAL_CPU)
else()
  target_sources(radia_mex PRIVATE ngsolve_adapter.cpp beam_adapter.cpp ../state_space.cpp motion_adapter.cpp)
endif()
target_include_directories(radia_mex BEFORE PRIVATE "${NGSOLVE_BUNDLED_INC}" "${NGSOLVE_COMPAT_INC}")
target_include_directories(radia_mex PRIVATE "${PROJECT_SOURCE_DIR}/src/core" "${PROJECT_SOURCE_DIR}/src/lib"
  "${PROJECT_SOURCE_DIR}/src/ext/genmath"
  "${PROJECT_SOURCE_DIR}/src/ext/sparsesolv/include"
  "${NETGEN_INCLUDE_DIR}" "${NETGEN_INCLUDE_DIR}/include" "${BLAS_INCLUDE_DIR}")
target_compile_options(radia_mex PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:/EHsc;/utf-8>")
target_link_options(radia_mex PRIVATE /NODEFAULTLIB:LIBCMT /STACK:16777216)

# Trim compiler-originated source names. The scan target checks actual bytes.
foreach(root IN ITEMS "${PROJECT_SOURCE_DIR}" "${PROJECT_BINARY_DIR}" "${NGSOLVE_BUNDLED_INC}")
  if(root)
    cmake_path(NATIVE_PATH root native_root)
    foreach(prefix IN ITEMS "${root}/" "${native_root}\\")
      target_compile_options(radia_core PRIVATE "$<$<COMPILE_LANGUAGE:C,CXX>:/d1trimfile:${prefix}>")
      target_compile_options(radia_mex PRIVATE
        "$<$<COMPILE_LANGUAGE:C,CXX>:/d1trimfile:${prefix}>"
        "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/d1trimfile:${prefix}>")
    endforeach()
  endif()
endforeach()

if(RADIA_MATLAB_CUDA)
  target_sources(radia_mex PRIVATE
    ../radia_cuda_csr_pcg.cu
    ../radia_cuda_ams.cu
    ../radia_cuda_field.cu
    ../radia_cuda_fmm.cu
    ../radia_cuda_ic.cu
    ../radia_cuda_ih.cu
    ../radia_cuda_projection.cu
    ../ams_fem_host.cpp
    ../fmm_boundary_host.cpp
    ../radia_projection_host.cpp
  )
  target_compile_options(radia_mex PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
  target_include_directories(radia_mex PRIVATE "${NETGEN_INCLUDE_DIR}" "${NETGEN_INCLUDE_DIR}/include")
  set_target_properties(radia_mex PROPERTIES
    CUDA_ARCHITECTURES 80
    CUDA_STANDARD 17
    CUDA_RUNTIME_LIBRARY Shared)
  target_compile_definitions(radia_mex PRIVATE RADIA_MEX_SHARED_GATEWAY)
  target_include_directories(radia_mex PRIVATE "${Matlab_ROOT_DIR}/toolbox/parallel/gpu/extern/include")
endif()

# Bind the receipts to the actual object paths supplied by the shared target.
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/shared-core-$<CONFIG>.txt"
     CONTENT "$<JOIN:$<TARGET_OBJECTS:radia_core>,\n>\n")
add_custom_target(radia_mex_shared_core_receipt
  COMMAND "${CMAKE_COMMAND}"
    "-DOBJECT_LIST=${CMAKE_CURRENT_BINARY_DIR}/shared-core-$<CONFIG>.txt"
    "-DPYBIND=$<TARGET_FILE:_radia_pybind>"
    "-DMEX=$<TARGET_FILE:radia_mex>"
    "-DOUT=$<TARGET_FILE_DIR:radia_mex>/shared-core-$<CONFIG>.sha256"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/write_core_receipt.cmake"
  DEPENDS radia_mex _radia_pybind
  VERBATIM)

add_custom_target(radia_mex_release_path_scan
  COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../tools/scan_private_paths.py"
    --object-list "${CMAKE_CURRENT_BINARY_DIR}/shared-core-$<CONFIG>.txt" "$<TARGET_FILE:radia_mex>"
  DEPENDS radia_mex_shared_core_receipt
  VERBATIM)
