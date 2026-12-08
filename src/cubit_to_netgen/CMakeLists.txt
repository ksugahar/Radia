cmake_minimum_required(VERSION 3.20)
project(cubit_evaluator LANGUAGES CXX)

find_package(Python3 3.12 EXACT REQUIRED COMPONENTS Interpreter Development.Module)
set(CUBIT_SDK_ROOT "" CACHE PATH "Extracted Cubit SDK headers and import libraries")
set(NETGEN_INCLUDE_ROOT "" CACHE PATH "Released Netgen headers")
set(PYBIND_INCLUDE_ROOT "" CACHE PATH "pybind11 include directory")
foreach(component cubit util cgmcore)
  if(NOT IS_DIRECTORY "${CUBIT_SDK_ROOT}/include/${component}")
    message(FATAL_ERROR "Missing Cubit SDK include/${component}")
  endif()
endforeach()
foreach(name cubiti19 cubit_util cubit_cgmcore)
  find_library(CUBIT_${name}_LIBRARY NAMES ${name}
    PATHS "${CUBIT_SDK_ROOT}/lib" NO_DEFAULT_PATH REQUIRED)
endforeach()
Python3_add_library(_cubit_evaluator MODULE WITH_SOABI cubit_evaluator.cpp)
target_compile_features(_cubit_evaluator PRIVATE cxx_std_17)
target_include_directories(_cubit_evaluator PRIVATE
  "${CUBIT_SDK_ROOT}/include/cubit" "${CUBIT_SDK_ROOT}/include/util"
  "${CUBIT_SDK_ROOT}/include/cgmcore" "${NETGEN_INCLUDE_ROOT}" "${PYBIND_INCLUDE_ROOT}")
target_link_libraries(_cubit_evaluator PRIVATE
  "${CUBIT_cubiti19_LIBRARY}" "${CUBIT_cubit_util_LIBRARY}" "${CUBIT_cubit_cgmcore_LIBRARY}")
if(MSVC)
  target_compile_options(_cubit_evaluator PRIVATE /utf-8)
endif()
install(TARGETS _cubit_evaluator LIBRARY DESTINATION . RUNTIME DESTINATION .)
