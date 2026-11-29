# Included by the Radia build after radia_core and _radia_pybind exist.
if(NOT TARGET radia_core OR NOT TARGET _radia_pybind)
  message(FATAL_ERROR "The MEX and pybind11 must share the root radia_core target")
endif()
if(NOT WIN32 OR NOT MSVC OR NOT MSVC_VERSION EQUAL 1944)
  message(FATAL_ERROR "The Radia MATLAB gateway requires Windows MSVC 14.44")
endif()
if(NGSOLVE_USE_PYTHON OR NOT DEFINED NGSOLVE_USE_PYTHON)
  message(FATAL_ERROR "Select the hash-verified Python-free NGSolve SDK through NGSolve_DIR")
endif()
find_package(Matlab REQUIRED)
matlab_add_mex(NAME radia_mex SRC gateway.cpp field_mex.cpp LINK_TO radia_core version.lib R2018a)
target_include_directories(radia_mex PRIVATE "${PROJECT_SOURCE_DIR}/src/core")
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
  set(matlab_cuda "${Matlab_ROOT_DIR}/sys/cuda/win64/cuda")
  set(CUDAToolkit_ROOT "${matlab_cuda}")
  find_package(CUDAToolkit REQUIRED)
  file(REAL_PATH "${CUDAToolkit_NVCC_EXECUTABLE}" toolkit_nvcc)
  file(REAL_PATH "${matlab_cuda}/bin/nvcc.exe" matlab_nvcc)
  if(NOT toolkit_nvcc STREQUAL matlab_nvcc OR NOT CUDAToolkit_VERSION MATCHES "^12[.]8([.]|$)")
    message(FATAL_ERROR "The MATLAB gateway requires MATLAB-bundled CUDA 12.8")
  endif()
  set(CMAKE_CUDA_COMPILER "${matlab_nvcc}")
  enable_language(CUDA)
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
  set_target_properties(radia_mex PROPERTIES CUDA_ARCHITECTURES 80 CUDA_STANDARD 17
                        CUDA_RUNTIME_LIBRARY Shared)
  target_compile_definitions(radia_mex PRIVATE RADIA_MEX_SHARED_GATEWAY)
  target_include_directories(radia_mex PRIVATE "${Matlab_ROOT_DIR}/toolbox/parallel/gpu/extern/include")
  target_link_libraries(radia_mex PRIVATE CUDA::cudart CUDA::cublas CUDA::cusparse CUDA::cusolver
    "${Matlab_ROOT_DIR}/extern/lib/win64/microsoft/gpumexbinder.lib")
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
