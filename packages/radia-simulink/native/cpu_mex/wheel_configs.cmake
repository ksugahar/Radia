# Bind both package configs to the selected interpreter before loading either.
foreach(package IN ITEMS NGSolve Netgen)
  string(TOLOWER "${package}" module)
  set(expected_dir "${PYTHON_SITE_PACKAGES}/${module}/cmake")
  if(${package}_DIR)
    file(REAL_PATH "${${package}_DIR}" supplied_dir)
    file(REAL_PATH "${expected_dir}" installed_dir)
    if(NOT supplied_dir STREQUAL installed_dir)
      message(FATAL_ERROR "${package}_DIR must resolve to the selected wheel installation")
    endif()
  endif()
  set(${package}_DIR "${expected_dir}")
endforeach()

set(expected_ngsolve_hash "a89cd2381af16adeda03dec2b28b9e63e1440d039960424017ef25cda1d3618b")
set(expected_netgen_hash "f00dd06037559c4665619a766bf551b3ce00d8ca3a4e9d528d65df1e973bae91")
if(NOT RADIA_MATLAB_NGSOLVE_WHEEL_SHA256 STREQUAL expected_ngsolve_hash OR
   NOT RADIA_MATLAB_NETGEN_WHEEL_SHA256 STREQUAL expected_netgen_hash)
  message(FATAL_ERROR "MATLAB wheel hashes must match the qualified post2000 pair")
endif()
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_CURRENT_LIST_DIR}/verify_wheel_configs.py"
    "${RADIA_MATLAB_NGSOLVE_WHEEL_SHA256}" "${RADIA_MATLAB_NETGEN_WHEEL_SHA256}"
  RESULT_VARIABLE wheel_check
  ERROR_VARIABLE wheel_error
)
if(NOT wheel_check STREQUAL "0")
  message(FATAL_ERROR "MATLAB wheel identity check failed: ${wheel_error}")
endif()
