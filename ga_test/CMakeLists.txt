# incrementally add test files needed

set(EXEC_NAME1 ga_ega_test)
set(EXEC_NAME2 ga_pga_test)
set(EXEC_NAME3 ga_appl2dp_test)
set(EXEC_NAME4 ga_appl3dp_test)
set(EXEC_NAME5 ga_sta_test)
set(EXEC_NAME6 ga_integrator_test)
set(EXEC_NAME7 ga_stencil_test)
set(EXEC_NAME8 ga_cga_test)
# Application-specific bundles (formerly EXEC_NAME9/10) are not part of this
# repository; an enclosing build can declare its own through the GA_PRIVATE_DIR
# overlay hook at the end of this file.
# ga_export_python_cases now lives in python_utilities/ (localized EXPORT_NAME)
# set(EXEC_NAME5 ga_sta_test)  # Commented out - STA not yet implemented

set(EGA_FILES
    src/ga_ega_test.cpp)

set(PGA_FILES
    src/ga_pga_test.cpp)

set(APPL2DP_FILES
    src/ga_appl2dp_test.cpp)

set(APPL3DP_FILES
    src/ga_appl3dp_test.cpp)

set(STA_FILES
    src/ga_sta_test.cpp)

set(INTEGRATOR_FILES
    src/ga_integrator_test.cpp)

set(STENCIL_FILES
    src/ga_stencil_test.cpp)

set(CGA_FILES
    src/ga_cga_test.cpp)

add_executable(${EXEC_NAME1} ${EGA_FILES})        #dep: doctest, fmt, ga
add_executable(${EXEC_NAME2} ${PGA_FILES})        #dep: doctest, fmt, ga
add_executable(${EXEC_NAME3} ${APPL2DP_FILES})    #dep: doctest, fmt, ga
add_executable(${EXEC_NAME4} ${APPL3DP_FILES})    #dep: doctest, fmt, ga
add_executable(${EXEC_NAME5} ${STA_FILES})        #dep: doctest, fmt, ga
add_executable(${EXEC_NAME6} ${INTEGRATOR_FILES}) #dep: doctest, fmt, ga
add_executable(${EXEC_NAME7} ${STENCIL_FILES})    #dep: doctest, fmt, ga
add_executable(${EXEC_NAME8} ${CGA_FILES})        #dep: doctest, fmt, ga

target_include_directories(${EXEC_NAME1} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME2} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME3} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME4} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME5} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME6} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME7} PRIVATE ${GA_ROOT})
target_include_directories(${EXEC_NAME8} PRIVATE ${GA_ROOT})

# Dependencies are handled by the main CMakeLists.txt dependency system
# Just link against the targets that should be available

target_link_libraries(${EXEC_NAME1} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME2} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME3} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME4} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME5} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME6} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME7} PRIVATE doctest::doctest ga)
target_link_libraries(${EXEC_NAME8} PRIVATE doctest::doctest ga)

# doctest anonymous-symbol counter + its c2y warning.
#
# DOCTEST_COUNTER=__COUNTER__: on clang >= 22 doctest disables __COUNTER__ and falls back
# to __LINE__ for the names it generates per TEST_SUITE/TEST_CASE. With several test
# headers #included into one TU that collides whenever two registrations land on the same
# line in different headers (e.g. ga_appl3dp_*: a TEST_SUITE at line 29 in both the
# 3d_cmp and physics headers -> "redefinition of getCurrentTestSuite"). The GA library is
# header-only and the tests use textual includes, so __COUNTER__ is monotonic within each
# TU -- restoring it gives every registration a unique name regardless of line layout.
#
# -Wno-c2y-extensions: silences the c2y-extension warning __COUNTER__ raises on clang.
foreach(target ${EXEC_NAME1} ${EXEC_NAME2} ${EXEC_NAME3} ${EXEC_NAME4} ${EXEC_NAME5}
               ${EXEC_NAME6} ${EXEC_NAME7} ${EXEC_NAME8})
    target_compile_definitions(${target} PRIVATE DOCTEST_COUNTER=__COUNTER__)
    target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:Clang,AppleClang>:-Wno-c2y-extensions>)
endforeach()
# target_link_libraries(${EXEC_NAME5} PRIVATE doctest::doctest ga)  # Commented out - STA not yet implemented

# Helper function to link fmt to a target
function(link_fmt_to_target target_name)
    if(TARGET fmt::fmt-header-only)
        target_link_libraries(${target_name} PRIVATE fmt::fmt-header-only)
    elseif(TARGET fmt::fmt)
        target_link_libraries(${target_name} PRIVATE fmt::fmt)
        # On MSVC, fmt needs to be compiled - define FMT_HEADER_ONLY=0 to use compiled version
        if(MSVC)
            target_compile_definitions(${target_name} PRIVATE FMT_HEADER_ONLY=0)
        endif()
    else()
        message(FATAL_ERROR "fmt library not found - dependency system may not be working correctly")
    endif()
endfunction()

# Link fmt to all executables
link_fmt_to_target(${EXEC_NAME1})
link_fmt_to_target(${EXEC_NAME2})
link_fmt_to_target(${EXEC_NAME3})
link_fmt_to_target(${EXEC_NAME4})
link_fmt_to_target(${EXEC_NAME5})
link_fmt_to_target(${EXEC_NAME6})
link_fmt_to_target(${EXEC_NAME7})
link_fmt_to_target(${EXEC_NAME8})

# ----------------------------------------------------------------------------
# The tutorial's program (ga_docu/ga_tutorial.cpp). ga_docu/ga_tutorial.pdf prints it
# together with its output, so both are kept true by the build: the program is compiled
# with the library's warnings, run once after each link, and its output compared with
# ga_docu/ga_tutorial_output.txt. A difference fails the build.
# ----------------------------------------------------------------------------
add_executable(ga_tutorial ${GA_ROOT}/ga_docu/ga_tutorial.cpp) #dep: fmt, ga
target_link_libraries(ga_tutorial PRIVATE ga)
link_fmt_to_target(ga_tutorial)
if(NOT CMAKE_CROSSCOMPILING)
    add_custom_command(TARGET ga_tutorial POST_BUILD
        COMMAND ${CMAKE_COMMAND} -DPROGRAM=$<TARGET_FILE:ga_tutorial>
                -DEXPECTED=${GA_ROOT}/ga_docu/ga_tutorial_output.txt
                -P ${CMAKE_CURRENT_SOURCE_DIR}/utilities/check_program_output.cmake
        VERBATIM)
endif()

# ----------------------------------------------------------------------------
# Example files for ParaView (ga/ga_usr_grid_vtk.hpp): the field of two bar magnets as a
# vector field and as a bivector field. The program needs the library alone and is built
# and checked everywhere. The pictures need ParaView, which the library does not: the
# target ga_vtk_pictures exists where its Python is found (on the PATH, in the usual
# places, or as -DGA_PVPYTHON=<path of pvpython>). It writes files and pictures to
# GA_VTK_EXAMPLES_DIR:
#
#     cmake --build build --target ga_vtk_pictures
# ----------------------------------------------------------------------------
add_executable(ga_vtk_examples utilities/vtk_examples.cpp) #dep: fmt, ga
target_link_libraries(ga_vtk_examples PRIVATE ga)
link_fmt_to_target(ga_vtk_examples)

set(GA_VTK_EXAMPLES_DIR "${CMAKE_CURRENT_BINARY_DIR}/vtk_examples" CACHE INTERNAL
    "where the example files and pictures go")
set(GA_VTK_PICTURES_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/utilities/vtk_examples.py"
    CACHE INTERNAL "the ParaView script that draws the example files")
file(TO_CMAKE_PATH "$ENV{ProgramFiles}" _ga_program_files) # no backslashes in a pattern
file(GLOB _ga_paraview_dirs
    "/Applications/ParaView*.app/Contents/bin"
    "${_ga_program_files}/ParaView*/bin"
    "/opt/ParaView*/bin" "/opt/paraview*/bin")
find_program(GA_PVPYTHON pvpython HINTS ${_ga_paraview_dirs}
    DOC "ParaView's Python, for the pictures of the example files (optional)")
if(GA_PVPYTHON)
    add_custom_target(ga_vtk_pictures
        COMMAND ga_vtk_examples "${GA_VTK_EXAMPLES_DIR}"
        COMMAND "${GA_PVPYTHON}" --force-offscreen-rendering
                "${GA_VTK_PICTURES_SCRIPT}" "${GA_VTK_EXAMPLES_DIR}"
        COMMENT "Example pictures in ${GA_VTK_EXAMPLES_DIR}"
        VERBATIM)
endif()

# ----------------------------------------------------------------------------
# Every header on its own. A generated source file per header of the library includes that
# header and nothing else, so one that relies on what another includes does not compile;
# and all of these files are linked into one program, so a function in a header that is
# neither inline nor a template is defined twice and does not link. The build is the test;
# the program only prints how many headers it holds. The list is the one of ga/CMakeLists.txt:
# a header entered there is checked from then on.
# ----------------------------------------------------------------------------
get_target_property(_ga_headers ga SOURCES)
set(_ga_header_sources "")
set(_ga_header_dir "${CMAKE_CURRENT_BINARY_DIR}/header_test")
foreach(_ga_header ${_ga_headers})
    string(MAKE_C_IDENTIFIER "${_ga_header}" _ga_header_name)
    set(_ga_header_source "${_ga_header_dir}/${_ga_header_name}.cpp")
    file(CONFIGURE OUTPUT "${_ga_header_source}"
         CONTENT "// generated by ga_test/CMakeLists.txt: this header alone\n#include \"ga/@_ga_header@\"\n"
         @ONLY)
    list(APPEND _ga_header_sources "${_ga_header_source}")
endforeach()
list(LENGTH _ga_headers _ga_header_count)
file(CONFIGURE OUTPUT "${_ga_header_dir}/main.cpp"
     CONTENT "#include <cstdio>\nint main() { std::puts(\"@_ga_header_count@ headers, each compiled alone, linked into one program\"); }\n"
     @ONLY)
add_executable(ga_header_test ${_ga_header_sources} "${_ga_header_dir}/main.cpp") #dep: fmt, ga
target_link_libraries(ga_header_test PRIVATE ga)
link_fmt_to_target(ga_header_test)
if(MSVC)
    target_compile_options(ga_header_test PRIVATE /MP) # several files at a time
endif()

# ----------------------------------------------------------------------------
# value_t = float (_HD_GA_VALUE_T_FLOAT, see ga/ga_value_t.hpp).
#
# The four base suites a second time with the library's scalar type switched to float,
# plus a compile-only translation unit that includes every public header under float.
# Built by default, so the float configuration is checked on every build instead of
# rotting until somebody tries it. The definition is set per target and must never
# reach a translation unit linked with the double ones (an ODR violation).
#
# MSVC: under float the library and the tests convert double literals and results to
# value_t implicitly, which /W4 reports as C4244 / C4305 and /WX makes fatal. Those two
# are silenced for the float targets only; every other warning stays an error.
# ----------------------------------------------------------------------------
set(GA_FLOAT_SUITES ega pga sta cga)
foreach(suite ${GA_FLOAT_SUITES})
    string(TOUPPER ${suite} SUITE)
    set(target ga_${suite}_test_float)
    add_executable(${target} ${${SUITE}_FILES}) #dep: doctest, fmt, ga
    target_include_directories(${target} PRIVATE ${GA_ROOT})
    target_link_libraries(${target} PRIVATE doctest::doctest ga)
    target_compile_definitions(${target} PRIVATE _HD_GA_VALUE_T_FLOAT
                                                 DOCTEST_COUNTER=__COUNTER__)
    target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:Clang,AppleClang>:-Wno-c2y-extensions>)
    if(MSVC)
        target_compile_options(${target} PRIVATE /wd4244 /wd4305)
    endif()
    link_fmt_to_target(${target})
endforeach()

add_library(ga_float_headers_check OBJECT src/ga_float_headers_check.cpp)
target_include_directories(ga_float_headers_check PRIVATE ${GA_ROOT})
target_link_libraries(ga_float_headers_check PRIVATE ga)
target_compile_definitions(ga_float_headers_check PRIVATE _HD_GA_VALUE_T_FLOAT)
if(MSVC)
    target_compile_options(ga_float_headers_check PRIVATE /wd4244 /wd4305)
endif()
link_fmt_to_target(ga_float_headers_check)

# ----------------------------------------------------------------------------
# The base suites and the stencil suite without floating-point contraction
# (-ffp-contract=off): ga_<suite>_test_no_fma.
#
# Where the processor has a fused multiply-add (arm64), clang and GCC contract a * b + c
# into one rounding by default; an x86-64 build without a -march flag has no such
# instruction and rounds twice. These twins check, on a machine with FMA, the arithmetic
# of one without. Two differences matter here:
#
#  - the size of the rounding: a gate whose tolerance is set within a few hundred ulps,
#    or a decision taken at that level (is a rotor simple, is a versor in a logarithm's
#    image), can pass with contraction and fail without. Measured: an STA gate's
#    rounding-only pseudoscalar part 2.4e-12 without contraction, below 1e-12 with it;
#    a CGA sweep refused 7 product-built versors without and 1 with;
#  - exact cancellation: contraction evaluates a.x * b.y - a.y * b.x as one exact and one
#    rounded product, so terms that cancel exactly without it leave a residue --
#    wdg(v, v) is exactly zero in 100000 of 100000 random vectors without contraction
#    and in none with it (up to 5.6e-17).
#
# And the dense solvers' active-set paths in the stencil suite: one case takes 3344
# iterations with contraction and 230 without. Built by default (one more compile of each
# suite). Not on MSVC, which already computes the uncontracted path (measured on x64 for
# the stencil suite: the same iterations and objective to the last printed digit).
# ----------------------------------------------------------------------------
if(NOT MSVC)
    foreach(suite ega pga sta cga stencil)
        string(TOUPPER ${suite} SUITE)
        set(target ga_${suite}_test_no_fma)
        add_executable(${target} ${${SUITE}_FILES}) #dep: doctest, fmt, ga
        target_include_directories(${target} PRIVATE ${GA_ROOT})
        target_link_libraries(${target} PRIVATE doctest::doctest ga)
        target_compile_definitions(${target} PRIVATE DOCTEST_COUNTER=__COUNTER__)
        target_compile_options(${target} PRIVATE -ffp-contract=off
            $<$<CXX_COMPILER_ID:Clang,AppleClang>:-Wno-c2y-extensions>)
        link_fmt_to_target(${target})
    endforeach()
endif()

# ----------------------------------------------------------------------------
# Standalone benchmarks (utilities/).
#
# These force optimization (MSVC: /O2; others: -O3) regardless of the build
# config, which conflicts with the /RTC1 runtime checks the Debug config injects
# on MSVC (cl error D8016). They therefore live in their own subdirectory so the
# /RTC1 strip needed to make /O2 legal is scoped to the benchmarks alone and does
# not weaken the Debug runtime checks on the test executables above.
# ----------------------------------------------------------------------------
add_subdirectory(utilities)

# ----------------------------------------------------------------------------
# Application overlay (opt-in extension point).
#
# An enclosing build may set GA_PRIVATE_DIR and supply a
# ${GA_PRIVATE_DIR}/ga_test/private_targets.cmake, which is included here and can
# declare additional test/bench targets of its own. Standalone builds leave
# GA_PRIVATE_DIR unset -> nothing extra is added. Placed after
# link_fmt_to_target() (defined above) so the overlay can use it.
# ----------------------------------------------------------------------------
if(GA_PRIVATE_DIR AND EXISTS "${GA_PRIVATE_DIR}/ga_test/private_targets.cmake")
    include("${GA_PRIVATE_DIR}/ga_test/private_targets.cmake")
endif()

# ----------------------------------------------------------------------------
# Cross-check JSON exporter for the Python wrapper (python_utilities/).
#
# Standalone tool (ga + fmt, no doctest), only built with -D_GA_BUILD_PYTHON=ON.
# Lives in its own subdirectory, out of the doctest test targets. Depends on
# link_fmt_to_target (defined above), so this add_subdirectory stays after it.
# ----------------------------------------------------------------------------
add_subdirectory(python_utilities)