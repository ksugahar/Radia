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

set(expected_ngsolve_hash "831a239cdb7629716464fc738f7caabb6c5388583649361cd39c019914aa7147")
set(expected_netgen_hash "69f34367690d9913cd4277133af13819e67776e5a1a8f3bc3cb9613ffb20f388")
if(NOT RADIA_MATLAB_NGSOLVE_WHEEL_SHA256 STREQUAL expected_ngsolve_hash OR
   NOT RADIA_MATLAB_NETGEN_WHEEL_SHA256 STREQUAL expected_netgen_hash)
  message(FATAL_ERROR "MATLAB wheel hashes must match the qualified post2003 pair")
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
