# A packed coefficient function can cross the shared-library boundary via
# virtual dispatch without the linker noticing unequal SIMD widths.
function(radia_check_ngsolve_simd)
    if(WIN32)
        find_program(symbol_tool NAMES dumpbin REQUIRED)
        set(library ngsolve)
    elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
        set(symbol_tool "${CMAKE_NM}")
        set(library ngfem)
    else()
        return()
    endif()
    set(probe "${CMAKE_CURRENT_BINARY_DIR}/radia_simd_check.cpp")
    add_custom_command(OUTPUT "${probe}"
        COMMAND "${CMAKE_COMMAND}" "-DTOOL=${symbol_tool}"
            "-DLIB=$<TARGET_FILE:${library}>" "-DOUTPUT=${probe}"
            -P "${CMAKE_CURRENT_FUNCTION_LIST_FILE}"
        DEPENDS "$<TARGET_FILE:${library}>" "${CMAKE_CURRENT_FUNCTION_LIST_FILE}"
        VERBATIM)
    add_custom_target(radia_simd_probe DEPENDS "${probe}")
    foreach(module IN LISTS ARGN)
        if(TARGET ${module})
            add_dependencies(${module} radia_simd_probe)
            target_sources(${module} PRIVATE "${probe}")
        endif()
    endforeach()
endfunction()

if(CMAKE_SCRIPT_MODE_FILE)
    # A library can also hold explicit widths. Read the default width from the
    # virtual interface that the modules implement.
    if(WIN32)
        set(options /exports)
        set(interface "[?]Evaluate@CoefficientFunction@ngfem@@[^\n]*SIMD@N[^\n]*")
        set(pattern "SIMD@N[$]0([137])@ngcore")
    else()
        set(options -D -C --defined-only)
        set(interface "ngfem::CoefficientFunction::Evaluate[(][^\n]*SIMD<double[^\n]*")
        set(pattern "ngcore::SIMD<double, ([248])>")
    endif()
    execute_process(COMMAND "${TOOL}" ${options} "${LIB}"
        OUTPUT_VARIABLE exports COMMAND_ERROR_IS_FATAL ANY)
    string(REGEX MATCHALL "${interface}" functions "${exports}")
    string(REGEX MATCHALL "${pattern}" symbols "${functions}")
    list(REMOVE_DUPLICATES symbols)
    list(LENGTH symbols count)
    if(NOT count EQUAL 1)
        message(FATAL_ERROR "Cannot determine a unique SIMD<double> width in ${LIB}: ${symbols}")
    endif()
    string(REGEX MATCH "${pattern}" match "${symbols}")
    set(width "${CMAKE_MATCH_1}")
    if(WIN32)
        math(EXPR width "${width} + 1")
    endif()
    message(STATUS "NGSolve SIMD<double> width: ${width}")
    file(WRITE "${OUTPUT}" "#include <core/simd.hpp>\n"
        "static_assert(ngcore::SIMD<double>::Size() == ${width}, \"NGSolve SIMD ABI mismatch\");\n")
endif()
