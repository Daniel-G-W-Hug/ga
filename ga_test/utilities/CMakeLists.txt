# Standalone GA benchmarks.
#
# These are NOT part of any test run --- they are built and run on demand only.
# Each is a plain executable (ga + fmt, no doctest). Build a single one with e.g.
#     cmake --build . --target ga_sta_bench_transform
# then run it directly, or use the convenience `run_<target>` custom target which
# builds AND runs it.
#
# Benchmarks are forced to -O3/NDEBUG (MSVC: /O2) regardless of CMAKE_BUILD_TYPE,
# because the relative cost of the measured variants depends strongly on the
# optimization level and a Debug build would be meaningless.
#
# MSVC gotcha: the Debug config injects /RTC1 (runtime checks), and /O2 + /RTC1
# is a hard cl error (D8016). /RTC1 cannot be removed per target, only per scope,
# so this CMakeLists lives in its own subdirectory and strips /RTC1 from the
# directory-local Debug flags below. The strip applies only to targets defined
# here --- the test executables in the parent directory keep their /RTC1.
if(MSVC)
    string(REGEX REPLACE "/RTC[1csu]+" "" CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}")
endif()

# Keep benchmark binaries next to the other ga_test artifacts (build/ga_test/)
# rather than build/ga_test/utilities/, so existing run/launch paths are unchanged.
set(_BENCH_OUTPUT_DIR "${CMAKE_CURRENT_BINARY_DIR}/..")

# closed-form inverse kinematics by three routes (coordinates, CGA meets, PGA motors)
set(BENCH_IK ga_bench_ik_routes)
add_executable(${BENCH_IK} bench_ik_routes.cpp)
target_link_libraries(${BENCH_IK} PRIVATE ga)
link_fmt_to_target(${BENCH_IK})
set_target_properties(${BENCH_IK} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_IK} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_IK} PRIVATE /O2)
else()
    target_compile_options(${BENCH_IK} PRIVATE -O3)
endif()

# Maxwell's equations on a 3D grid: the GA forms against a hand-written classical Yee
set(BENCH_MAXWELL ga_bench_maxwell_grid)
add_executable(${BENCH_MAXWELL} bench_maxwell_grid.cpp)
target_link_libraries(${BENCH_MAXWELL} PRIVATE ga)
link_fmt_to_target(${BENCH_MAXWELL})
set_target_properties(${BENCH_MAXWELL} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_MAXWELL} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_MAXWELL} PRIVATE /O2)
else()
    target_compile_options(${BENCH_MAXWELL} PRIVATE -O3)
endif()

# the differential operators on a field given as a function, against the classical
# expressions written out by hand
set(BENCH_FIELDOPS ga_bench_field_operators)
add_executable(${BENCH_FIELDOPS} bench_field_operators.cpp)
target_link_libraries(${BENCH_FIELDOPS} PRIVATE ga)
link_fmt_to_target(${BENCH_FIELDOPS})
set_target_properties(${BENCH_FIELDOPS} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_FIELDOPS} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_FIELDOPS} PRIVATE /O2)
else()
    target_compile_options(${BENCH_FIELDOPS} PRIVATE -O3)
endif()

# linear maps carried to every grade and the camera, against hand-written matrix code
set(BENCH_LINMAPS ga_bench_linear_maps)
add_executable(${BENCH_LINMAPS} bench_linear_maps.cpp)
target_link_libraries(${BENCH_LINMAPS} PRIVATE ga)
link_fmt_to_target(${BENCH_LINMAPS})
set_target_properties(${BENCH_LINMAPS} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_LINMAPS} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_LINMAPS} PRIVATE /O2)
else()
    target_compile_options(${BENCH_LINMAPS} PRIVATE -O3)
endif()

# moving an object by a versor in EGA and PGA, against the classical code written by hand
set(BENCH_TRAFO ga_bench_transformations)
add_executable(${BENCH_TRAFO} bench_transformations.cpp)
target_link_libraries(${BENCH_TRAFO} PRIVATE ga)
link_fmt_to_target(${BENCH_TRAFO})
set_target_properties(${BENCH_TRAFO} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_TRAFO} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_TRAFO} PRIVATE /O2)
else()
    target_compile_options(${BENCH_TRAFO} PRIVATE -O3)
endif()

# the mass properties of a closed triangle mesh against Eberly's classical formula
set(BENCH_MESHMP ga_bench_mesh_mass_properties)
add_executable(${BENCH_MESHMP} bench_mesh_mass_properties.cpp)
target_link_libraries(${BENCH_MESHMP} PRIVATE ga)
link_fmt_to_target(${BENCH_MESHMP})
set_target_properties(${BENCH_MESHMP} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_MESHMP} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_MESHMP} PRIVATE /O2)
else()
    target_compile_options(${BENCH_MESHMP} PRIVATE -O3)
endif()

# Poisson's equation on a grid: the library's solver against a hand-written classical CG
set(BENCH_POISSON ga_bench_poisson_grid)
add_executable(${BENCH_POISSON} bench_poisson_grid.cpp)
target_link_libraries(${BENCH_POISSON} PRIVATE ga)
link_fmt_to_target(${BENCH_POISSON})
set_target_properties(${BENCH_POISSON} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_POISSON} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_POISSON} PRIVATE /O2)
else()
    target_compile_options(${BENCH_POISSON} PRIVATE -O3)
endif()

set(BENCH_TRANSFORM ga_sta_bench_transform)
add_executable(${BENCH_TRANSFORM} bench_sta4ds_transform.cpp)
target_include_directories(${BENCH_TRANSFORM} PRIVATE ${GA_ROOT})
target_link_libraries(${BENCH_TRANSFORM} PRIVATE ga)
link_fmt_to_target(${BENCH_TRANSFORM})
# exclude from the default "build all" so a normal build/test cycle never builds it
set_target_properties(${BENCH_TRANSFORM} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_TRANSFORM} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_TRANSFORM} PRIVATE /O2)
else()
    target_compile_options(${BENCH_TRANSFORM} PRIVATE -O3)
endif()

# Convenience: build AND run the benchmark in one step.
add_custom_target(run_${BENCH_TRANSFORM}
    COMMAND ${BENCH_TRANSFORM}
    DEPENDS ${BENCH_TRANSFORM}
    WORKING_DIRECTORY "${_BENCH_OUTPUT_DIR}"
    COMMENT "Running sta4ds transform benchmark"
    VERBATIM
)

# a sliding and a rolling contact per step, against a pinned one (both contact layers)
set(BENCH_CONTACT ga_bench_contact_friction)
add_executable(${BENCH_CONTACT} bench_contact_friction.cpp)
target_link_libraries(${BENCH_CONTACT} PRIVATE ga)
link_fmt_to_target(${BENCH_CONTACT})
set_target_properties(${BENCH_CONTACT} PROPERTIES
    EXCLUDE_FROM_ALL TRUE
    RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
target_compile_definitions(${BENCH_CONTACT} PRIVATE NDEBUG)
if(MSVC)
    target_compile_options(${BENCH_CONTACT} PRIVATE /O2)
else()
    target_compile_options(${BENCH_CONTACT} PRIVATE -O3)
endif()

# The division-guard bench PAIR: one source, two binaries, the second through
# ga_division_guard(... OFF). What the guard costs on this compiler, as a ratio of two
# ns/op figures -- see the comment block at the guard's definition in ga/CMakeLists.txt.
foreach(_arm "" "_off")
    set(_t ga_bench_division_guard${_arm})
    add_executable(${_t} bench_division_guard.cpp)
    target_include_directories(${_t} PRIVATE ${GA_ROOT})
    target_link_libraries(${_t} PRIVATE ga)
    link_fmt_to_target(${_t})
    set_target_properties(${_t} PROPERTIES
        EXCLUDE_FROM_ALL TRUE
        RUNTIME_OUTPUT_DIRECTORY "${_BENCH_OUTPUT_DIR}")
    target_compile_definitions(${_t} PRIVATE NDEBUG)
    if(MSVC)
        target_compile_options(${_t} PRIVATE /O2)
    else()
        target_compile_options(${_t} PRIVATE -O3)
    endif()
endforeach()
ga_division_guard(ga_bench_division_guard_off OFF)
