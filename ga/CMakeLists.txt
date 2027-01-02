# incrementally add test files needed

set(LIB_NAME ga)

set(HEADERS
    #
    detail/fmt/ga_fmt_core.hpp
    detail/fmt/ga_fmt_cga.hpp
    detail/fmt/ga_fmt_ega.hpp
    detail/fmt/ga_fmt_fd.hpp
    detail/fmt/ga_fmt_pga.hpp
    detail/fmt/ga_fmt_sta.hpp
    detail/fmt/ga_fmt_geodesics.hpp
    detail/fmt/ga_fmt_magnetostatics.hpp
    detail/fmt/ga_fmt_mechanics.hpp
    detail/fmt/ga_fmt_linear_maps.hpp
    detail/fmt/ga_fmt_orbits.hpp
    detail/ga_fmt_support.hpp
    #
    detail/ga_dop853_tableau.hpp
    detail/ga_error_handling.hpp
    detail/ga_foundation.hpp
    detail/ga_friction_solve.hpp
    detail/ga_impact.hpp
    detail/ga_join.hpp
    detail/ga_matrix_view.hpp
    detail/ga_moebius_matrices.hpp
    detail/ga_quadrature.hpp
    detail/ga_segment_distance.hpp
    detail/ga_solver.hpp
    detail/ga_stencil.hpp
    detail/ga_versor_matrices.hpp
    #
    detail/type_t/ga_scalar_t.hpp
    detail/type_t/ga_vec2_t.hpp
    detail/type_t/ga_vec3_t.hpp
    detail/type_t/ga_vec4_t.hpp
    detail/type_t/ga_vec5_t.hpp
    detail/type_t/ga_bvec6_t.hpp
    detail/type_t/ga_bvec10_t.hpp
    detail/type_t/ga_mvec2_t.hpp
    detail/type_t/ga_mvec4_t.hpp
    detail/type_t/ga_mvec8_t.hpp
    detail/type_t/ga_mvec16_t.hpp
    detail/type_t/ga_mvec32_t.hpp
    detail/type_t/ga_type_tags.hpp
    detail/type_t/ga_type2d.hpp
    detail/type_t/ga_type2dc.hpp
    detail/type_t/ga_type2dp.hpp
    detail/type_t/ga_type3d.hpp
    detail/type_t/ga_type3dc.hpp
    detail/type_t/ga_type3dp.hpp
    detail/type_t/ga_type4ds.hpp
    #
    detail/type_t/ga_mvec2d.hpp
    detail/type_t/ga_mvec2d_e.hpp
    #
    detail/type_t/ga_mvec3d.hpp
    detail/type_t/ga_mvec3d_e.hpp
    detail/type_t/ga_mvec3d_u.hpp
    #
    detail/type_t/ga_mvec2dp.hpp
    detail/type_t/ga_mvec2dp_e.hpp
    detail/type_t/ga_mvec2dp_u.hpp
    detail/type_t/ga_dualnum2dp.hpp
    #
    detail/type_t/ga_mvec3dp.hpp
    detail/type_t/ga_mvec3dp_e.hpp
    detail/type_t/ga_mvec3dp_u.hpp
    detail/type_t/ga_dualnum3dp.hpp
    #
    detail/type_t/ga_mvec4ds.hpp
    detail/type_t/ga_mvec4ds_e.hpp
    detail/type_t/ga_mvec4ds_u.hpp
    #
    detail/type_t/ga_mvec2dc.hpp
    detail/type_t/ga_mvec2dc_e.hpp
    detail/type_t/ga_mvec2dc_u.hpp
    #
    detail/type_t/ga_mvec3dc.hpp
    detail/type_t/ga_mvec3dc_e.hpp
    detail/type_t/ga_mvec3dc_u.hpp
    #
    # user facing includes
    #
    ga_ega.hpp
    ga_pga.hpp
    ga_sta.hpp
    ga_cga.hpp
    #
    ga_usr_consts.hpp
    ga_usr_electrodynamics.hpp
    ga_usr_fd.hpp
    ga_usr_frames.hpp
    ga_usr_geodesics.hpp
    ga_usr_grid.hpp
    ga_usr_grid_vtk.hpp
    ga_usr_linear_maps.hpp
    ga_usr_magnetostatics.hpp
    ga_usr_maxwell.hpp
    ga_usr_motion_curves.hpp
    ga_usr_motion_laws.hpp
    ga_usr_orbits.hpp
    ga_usr_poisson.hpp
    ga_usr_types.hpp
    ga_usr_types_mechanics.hpp
    ga_usr_utilities.hpp
    ga_algebra.hpp
    ga_value_t.hpp
    #
    ega/ga_ega2d_ops_basics.hpp
    ega/ga_ega2d_ops_products.hpp
    ega/ga_ega2d_ops.hpp
    ega/ga_ega2d_ops_calculus.hpp
    ega/ga_ega3d_ops_basics.hpp
    ega/ga_ega3d_ops_products.hpp
    ega/ga_ega3d_ops.hpp
    ega/ga_ega3d_ops_calculus.hpp
    #
    pga/ga_pga2dp_ops_basics.hpp
    pga/ga_pga2dp_ops_products.hpp
    pga/ga_pga2dp_ops.hpp
    pga/ga_pga2dp_ops_mechanics.hpp
    pga/ga_pga2dp_ops_constraints.hpp
    pga/ga_pga2dp_ops_contact.hpp
    #
    pga/ga_pga3dp_ops_basics.hpp
    pga/ga_pga3dp_ops_products.hpp
    pga/ga_pga3dp_ops.hpp
    pga/ga_pga3dp_ops_mechanics.hpp
    pga/ga_pga3dp_ops_constraints.hpp
    pga/ga_pga3dp_ops_contact.hpp
    #
    sta/ga_sta4ds_ops_basics.hpp
    sta/ga_sta4ds_ops_products.hpp
    sta/ga_sta4ds_ops.hpp
    sta/ga_sta4ds_ops_calculus.hpp
    #
    cga/ga_cga2dc_ops_basics.hpp
    cga/ga_cga2dc_ops_products.hpp
    cga/ga_cga2dc_ops.hpp
    #
    cga/ga_cga3dc_ops_basics.hpp
    cga/ga_cga3dc_ops_products.hpp
    cga/ga_cga3dc_ops.hpp
    )

add_library(${LIB_NAME} INTERFACE ${HEADERS})   #dep: fmt (must be provided by user!)

# Root-relative includes ("ga/ga_ega.hpp") resolve against the PARENT of this dir (the
# repo root). Export it as an INTERFACE include so every target that links `ga` gets it
# automatically -- crucially cross-scope, e.g. a target added by an enclosing build, where
# a GA_ROOT set inside this repository is not visible.
target_include_directories(${LIB_NAME} INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/..)

# THE DIVISION GUARD: ON BY DEFAULT, OFF PER TARGET WHERE SPEED IS THE GOAL.
#
# With _HD_GA_EXTENDED_TEST_DIV_BY_ZERO defined, every library division, normalization
# and unitization checks its divisor against a safe epsilon and THROWS on a near-zero
# (ga/detail/ga_error_handling.hpp), so a degenerate element fails where it happens
# instead of surfacing as a NaN three functions later. That is a development safety
# gate, and it is the default for every consumer: the definition is an INTERFACE usage
# requirement of `ga`, so linking the library is enough to get it -- in this tree and in
# any enclosing build that adds it via add_subdirectory.
#
# It is not free. The check is a compare-and-branch, but a throw inside an innermost
# loop can stop the compiler inlining and vectorizing the loop around it. With the
# throw INLINE that was measured at 1.63x on a pair-summation control loop (byte-
# identical output); since the throw has been outlined into a cold, non-returning helper
# the remaining cost is what the two benches below report -- build and run them:
#
#     cmake --build . --target ga_bench_division_guard ga_bench_division_guard_off
#     ./ga_test/ga_bench_division_guard && ./ga_test/ga_bench_division_guard_off
#
# The same kernel (a pairwise inverse-cube vector sum, the shape of any N-body-like
# inner loop), built once with the guard and once without through the function below.
# The ratio between the two ns/op figures is the cost on THIS compiler; the number
# recorded in BUILD_USAGE.md ("Build Options") is the last measurement.
#
# TO GO FOR SPEED: call ga_division_guard(<your target> OFF) on the targets that need
# it -- and only on those. The choice is per TRANSLATION UNIT (the library is header-
# only, so the check is instantiated in the consumer), hence per target, never per
# call site; a target that keeps the guard while linking the same library is exactly
# what "guarded application over a fast library" looks like. Two binaries are needed to
# compare, which is why the bench is a pair: the same inline templates with two
# different bodies in ONE binary would be an ODR violation.
#
# Mechanism: the generator expression reads the CONSUMING target's own
# GA_DIVISION_GUARD_OFF property (a TARGET_PROPERTY expression without a target name
# evaluates on the target being compiled), so the default needs nothing from the
# consumer and the opt-out is a property set on the consumer alone.
define_property(TARGET PROPERTY GA_DIVISION_GUARD_OFF
    BRIEF_DOCS "TRUE removes the ga division guard from this target's translation units"
    FULL_DOCS "Set through ga_division_guard(<target> OFF); see ga/CMakeLists.txt.")
target_compile_definitions(${LIB_NAME} INTERFACE
    $<$<NOT:$<BOOL:$<TARGET_PROPERTY:GA_DIVISION_GUARD_OFF>>>:_HD_GA_EXTENDED_TEST_DIV_BY_ZERO>)

# THE PROJECTION NORMALIZATION: ON BY DEFAULT, OFF PER TARGET WHERE TARGETS ARE UNIT.
#
# The projective projection, reflection, antiprojection and inversion expressions are
# QUADRATIC in the object projected onto (or reflected/inverted on): the weight dual is
# linear in it and the meet brings it in a second time. The library divides that scale
# back out, so scaling a plane by 3 leaves the projection onto it unchanged and the
# projection plus the rejection add back up to what went in. Without it, a caller who
# passes a plane straight out of a wedge gets an answer scaled by its weight squared --
# silently, and correctly only when the target happens to be unitized.
#
# The cost is one weight_nrm_sq, a compare and a division. Where a consumer knows its
# targets are already unitized, the whole step can be dropped for that consumer's
# targets:
#
#     target_compile_definitions(<your target> PRIVATE _HD_GA_FAST_PROJECTION_ON_UNITIZED)
#
# It is DELIBERATELY not a cache option and not on by default: correct is the default,
# fast is a decision. And like the division guard, the choice is per TRANSLATION UNIT
# (the library is header-only), hence per target and never per file -- two translation
# units compiled with different settings would define the same inline function
# differently, an ODR violation the linker resolves silently in favour of whichever it
# sees first.

# THE BLADE-TARGET GUARD: ON BY DEFAULT, OFF PER TARGET WHERE SPEED IS THE GOAL.
#
# A projection or a reflection needs its target to be a BLADE -- an object that represents
# a subspace. Only 4d and up can violate that, and only at grade 2: a general bivector
# there is a sum of two blades with B ^ B != 0, spans no plane, and the expressions then
# return something that is no projection (it is not even idempotent). In 3d, and for a
# vector or a hyperplane target in any dimension, simplicity is automatic and nothing is
# checked.
#
# With _HD_GA_EXTENDED_TEST_BLADE_TARGET defined, the affected overloads test the target
# with is_simple() and THROW on a non-blade, so the mistake fails where it is made instead
# of returning a plausible wrong answer. Like the division guard this is a development
# safety gate and the default for every consumer, and like it the choice is per
# TRANSLATION UNIT, hence per target.
#
# It has its own switch because it costs more than the division guard: a wedge square per
# call, on the handful of overloads that can be given a bivector target in a 4d algebra.
#
# TO DROP IT: ga_blade_guard(<your target> OFF)
define_property(TARGET PROPERTY GA_BLADE_GUARD_OFF
    BRIEF_DOCS "TRUE removes the ga blade-target check from this target's TUs"
    FULL_DOCS "Set through ga_blade_guard(<target> OFF); see ga/CMakeLists.txt.")
target_compile_definitions(${LIB_NAME} INTERFACE
    $<$<NOT:$<BOOL:$<TARGET_PROPERTY:GA_BLADE_GUARD_OFF>>>:
        _HD_GA_EXTENDED_TEST_BLADE_TARGET>)

# ga_blade_guard(<target> ON|OFF): keep (default) or drop the blade-target check.
function(ga_blade_guard target state)
    if(state)
        set_property(TARGET ${target} PROPERTY GA_BLADE_GUARD_OFF FALSE)
    else()
        set_property(TARGET ${target} PROPERTY GA_BLADE_GUARD_OFF TRUE)
    endif()
endfunction()

# ga_division_guard(<target> ON|OFF): keep (default) or drop the guard for one target.
function(ga_division_guard target state)
    if(state)
        set_property(TARGET ${target} PROPERTY GA_DIVISION_GUARD_OFF FALSE)
    else()
        set_property(TARGET ${target} PROPERTY GA_DIVISION_GUARD_OFF TRUE)
    endif()
endfunction()
