# Changes

- 2024/02: add first routines for geometric algebra (GA)
- 2024/04: complete geometric products for 2d and 3d EGA incl. ga_test
- 2024/05: add ga_lua for scripting capabilities
- 2024/07: add ga_view as qt-based viewer for 2d applications with interactive point
           movements and consistent graphicsview system for active/passive items
- 2024/08: moved EGA (Euclidean GA) in own namespace and created PGA (Projective GA);
           implemented comprehensive type system redesign with strong typing (scalar_t);
           added support for up to 4D EGA algebras; added Windows/MSVC compatibility;
           optimized sandwich product rotations; implemented full duality support
           (Macdonald default, Hestenes optional)
- 2024/12: reworked structure of ega2d and ega3d:
                - common base types established
                - missing products added: dot, wdg, rwdg, inner, fat_dot,
                  left- and right complements
                - duality and complements added
                - unified nrm functions for all types
- 2025/01: added ga_prdxpr to automatically generate product expressions for all products;
           implemented comprehensive PGA operations including contractions, bulk/weight
           functionality, and projective transformations; added inverse operations
           (gr_inv, rev, conj) for PGA; enhanced robustness of active elements in ga_view
- 2025/02: started to implement parser for string manipulation with ga_prdxpr to
           manipulate and simplify expressions resulting from sandwich products in order
           to optimize performance (still needs completion for automatic simplification)
           Reworked pga2dp and implemented pga3dp based on expressions generated using
           ga_prdxpr
- 2025/03: implemented pga2dp and pga3dp including tests; reworked everything into  
           definitions as proposed by Lengyel consistently for ega2d, ega3d, pga2dp,
           pga3dp; added regressive geometric products (rgpr) and motors for PGA;
           implemented bulk/weight dual operations; enhanced expression parsing and
           tree visualization in ga_prdxpr; started to implement latex documentation
- 2025/05: implemented operations and visualization of rotors in ega and motors in pga;
           added commutator products (asymmetric part of geometric product); enhanced
           reflections and projective transformations; corrected half-angle formulas
           for PGA cases; improved active reflection documentation and visualization
- 2025/06: implemented unified error handling for division by zero; optimized split
           between files in ga library for improved modularity; reworked ga_prdxpr for
           more modularized math expression generation and preparation for automated
           transformation of sandwich product expressions to show they are fully
           equivalent to matrix * vector expression; improved modularization of ga_lua and
           ga_test with own files for each respective algebra
- 2025/07: enhanced ga_lua with interactive shell mode and readline support for better
           user experience; added comprehensive PGA (Projective Geometric Algebra) support
           to ga_lua including 2dp and 3dp operations; improved file structure with
           separate test files for each algebra; significant refactoring of ga_prdxpr
           with new generator-based implementation and automated transformation system
           for sandwich products
- 2025/08: implemented automatic generation of algebra rules system enabling easier
           extension with new algebras; added comprehensive congruence tests for all
           supported algebras (ega2d, ega3d, pga2dp, pga3dp); enhanced ga_view with
           open kinematic chain visualization and improved active reflections; unified
           color schemes for rotations; extensive code quality improvements including
           removal of compiler warnings, consistent zero checking, and improved type
           safety with disallowed implicit scalar conversions; added force visualization
           in 2D ga_view; implemented cross-platform modular dependency management system
           supporting flexible use of system packages vs FetchContent for better
           developer experience across macOS, Windows, and Linux
- 2025/09: enhanced documentation with metric signatures, bulk/weight concepts, and norms;
           added reverse commutator product (rcmt) consistently across EGA and PGA
           algebras in ga_prdxpr; implemented transwedge products for all algebras with
           application tests; introduced an application-specific overlap example;
           improved ga_lua with readline support, command-line option handling, and copy
           semantics for user-defined types; enhanced ga_view visualization with
           bivector/vector labels and force vector display; improved story-telling flow
           through reordered examples in ga_view; refined Windows/vcpkg integration;
           optimized fmt library integration using nested_formatter for proper GA type
           formatting; automatically generate algebra rules in ga_prdxpr
- 2025/10: restructured multivector type system eliminating cross-tag comparison
           requirements on GCC within the algebra-specific headers (mvec2d, mvec3d,
           mvec2dp, mvec3dp, mvec4d); reorganized test suite converting implementation
           files to header-only structure for better modularity; revised projection
           operations in pga2dp and pga3dp; enhanced documentation covering user-defined
           types, projective vs plane-based geometric algebra distinctions, and expanded
           literature database; added comprehensive demo scripts to ga_lua (contraction,
           reflection, rotation, inversion, expansion examples); further developed
           an application-specific example with improved overlap calculations and
           enhanced utility functions; test case added to show how to recover the perpendicular
           distance from a bivector created with the wedge product by applying the
           geometric product
- 2025/11: added dynamic systems support with spring-mass system implementation in
           pga2dp; extended motor operations for robotics applications with kinematic
           chains; enhanced physics modelling documentation including forces as lines
           (forque); improved ga_prdxpr with automatic dual calculation via extended
           metric and STA4D product tables; unified function naming (support(),
           is_congruent()); added DualNum2dp/3dp infrastructure with tests and lua
           integration; reworked transformations in pga2dp/pga3dp including screw motion;
           improved ga_view with connecting arrows for reflections and updated angle
           calculation; added bulk_normalize to lua; added metrics and regressive metrics
           to user constants; MSVC compatibility improvements
- 2025/12: added regressive wedge and geometric products for PGA multivectors in ga lib
           and ga_lua; implemented multivector normalization; added motion modelling
           chapter for EGA and PGA with tests in ega3d and pga3dp; extended commutator
           products for trivector-vector combinations; added conditional rotor/motor
           normalization; implemented product table output from ga_prdxpr for easy
           reference; enhanced documentation with complements, duals, dot products for
           pga3dp; added momentum tests and documentation; stricter numeric_types type
           checking; simplified rk_integration file structure; extended wdg/rwdg for
           even/odd PGA multivectors; fixed MSVC compatibility issues
- 2026/01: switched pga2dp basis bivectors from (e23, e31, e12) to (e31, e32, e12) for
           better compatibility with pga3dp where lines encode direction in bivectors;
           added metric signature as user input for each algebra in ga_prdxpr removing
           hard-coded elements; implemented recursive extended metric extraction from
           wedge/dot product rules with validation tests; added consistency checks for
           user input of multivector basis; updated rule generator to use header file
           input instead of hard-coding; added dynamics foundation with inertia map and
           bivector rate of change documentation; added comparison chapter of different
           approaches with table of contents; added pga2dp tables and basis variant
           comparison; renamed support() to sup(); added LICENSE file; prepared ideas
           for direct C++ codegen by ga_prdxpr; adapted ga_view for active bivectors
           after basis change
- 2026/02: introduced initial physics infrastructure for PGA: inertia map, inertia inverse,
           Runge-Kutta integration (rk_integration) with EGA3D reference test cases;
           added exp() and sqrt() for PGA with documentation and tests for the translation
           case; added get_motor_from_lines() for PGA 3D; added rgr() (right geometric
           reverse product) for PGA; refined PGA motor unitization; corrected reflection
           formulas for PGA; bulk_nrm_sq() and weight_nrm_sq() now return plain scalar
           values; added constexpr constructors and lv()/lm() helpers to bivec3dp;
           reordered movexdp() and added support for moving a motor in pga2dp;
           added bulk() and weight() to ga_lua for PGA; updated pga2dp output to new basis
           vectors; silenced unused-variable compiler warnings
- 2026/03: added exp() and sqrt() with corresponding tests for EGA; reworked and verified
           optimized implementations of rotate(), move2dp() and move3dp(); extended physics
           modelling with inertia for continuous mass distributions (flat plate 2D, cuboid
           3D) including documentation; extended coupled Newton-Euler equations and
           constrained motion documentation; implemented physics simulation for rigid body
           case with verification tests; added coupling between GA dynamics and classical
           dynamics equations in test cases; added combined rigid motion (translation and
           rotation) for a plate in 2D; implemented ODE-based plate simulation
           (active_plate_ode) in ga_view; added kinematics tests for 2D case; implemented
           pga3dp physics test for cuboid; added active frame transformation visualization
           to ga_view demonstrating body-frame (B_b) and world-frame (B_w) motion;
           added diagram_legend to ga_view; introduced separate executables for 2dp and 3dp
           application test cases; reordered ga_view test cases for better narrative flow;
           corrected ga_algebra.hpp for pga2dp basis vector change; removed shadowing
           warnings identified by cppcheck static analysis; switched selected tests from
           absolute to relative accuracy; added VTK 3D visualization architecture analysis
           and prep work; added GitHub repository setup guide for branch protection and
           coworker workflow
- 2026/04: implemented an initial complete Python wrapper for the ga library in two
           pieces: ga_bindgen (a libclang-based scanner that produces a manifest of the
           public C++ API) and ga_py (a nanobind extension generated from the manifest,
           exposing the full ga/ surface as ga_py.ega and ga_py.pga submodules); ported
           the Python wrapper to Windows; added vec3dp/vec2dp constructors from
           vec3d/vec2d; completed testing for physics modelling of rotations in moving
           systems; resolved bugs in several templated product expressions that surfaced
           during the wrapper work; established a Python test suite with 411 tests
           covering constants, grade lookup, EGA/PGA algebraic identities (randomized via
           hypothesis), and a JSON cross-check against the C++ reference output to ensure
           C++ and Python give the same results; renamed left_/right_ to l_/r_
           consistently across complements and duals for a uniform naming pattern; moved
           norms out of the fundamental type definitions into the algebras themselves;
           added regressive multivector products with ps and s for PGA; completed
           documentation on rotational accelerations; added active_ode_plate vector
           addition in ga_view; restructured ga_py / ga_bindgen documentation for
           first-time users (six-section ga_py/README with quick-start, demo script at
           ga_py/demo/hello_ga.py, with earlier scratch notes folded into the
           READMEs); various documentation improvements and a
           spellchecking pass
- 2026/07: added STA4D (space-time algebra, G(1,3,0)) with geometric-product rotor
           sandwich transforms, boosts, exp/log/sqrt, and closed-form transform_opt
           helpers; added the regressive inverse rinv() for PGA and completed inv()
           across all algebras; built out generic rigid-body dynamics
           (static_/kinematic_/dynamic_system{2,3}dp) with additive force elements
           (joint spring/damper, time-varying applied wrench, grounded spatial spring)
           and an opt-in closed_loop_system KKT constraint layer, all bound into
           ga_py and ga_lua; reorganized the project down to a self-contained generic
           library -- the Qt6 viewer and the application-specific test/model
           bundles were moved out of this repository, the generic dynamic_system{2,3}dp
           gained a protected extra_wrenches() subclass seam so an application can inject
           its own force elements without the base knowing about them, and the ga_docu
           documentation now ships as a generated PDF (its LaTeX sources are maintained
           outside this repository)
- 2026/09: BEHAVIOUR CHANGE -- operator== on every value type is now a RELATIVE
           comparison: equal when each component differs by less than
           eps * max(|a|_inf, |b|_inf, 1), i.e. a budget of 5-10 ulps of the operand at
           any magnitude, with the old absolute window retained below unit scale. The
           previous absolute tolerance was right near magnitude 1 and stricter than the
           floating-point grid above ~1e3 -- at an earth radius one ulp (9.3e-10) exceeded
           the fixed 1.11e-15 window by six orders of magnitude, so values agreeing to
           every digit a double carries compared unequal and is_close had to be reached
           for. The rule now lives in ONE place (detail::coeffs_equal), which the twelve
           operator== bodies call; is_close keeps the larger eps_congruent budget for
           independently computed operands. Note operator== is deliberately approximate
           and therefore NOT transitive: it must not be used to sort, to std::unique or
           to key an associative container. Also in this release: projections,
           reflections, antiprojections and inversions in PGA divide out the scale of the
           object projected/reflected on (they were quadratic in it and silently correct
           only for a unitized target); try_unitize() added for objects that may be
           ideal; central_antiproj2dp/3dp completes the projection family; and sta4ds
           nrm() returns a plain scalar like ega's, leaving the strong norm types to PGA
           where the metric separates bulk from weight
- 2026/09: the projection/rejection grade matrix completed, and its gates written:
           new overloads reject_from(BiVec3dp, TriVec3dp) (pga3dp), project_onto and
           reject_from for Vec4ds and BiVec4ds onto TriVec4ds (sta4ds), and
           project_onto/reject_from(BiVec3d, BiVec3d) (ega3d). Every algebra now has a
           projection-contract test case pinning both scaling contracts, containment,
           idempotence and the degenerate target. Two lessons are recorded at the
           functions: the sign of the textbook (A contracted into B) * inv(B) depends on
           BOTH grades here, because dot folds in the source's reversion -- an even-grade
           source needs the target as B / nrm_sq(B), not inv(B), and only idempotence sees
           the difference; and rejection = source - projection stays a BLADE only when the
           target is a hyperplane, which is why no bivector-onto-bivector pair exists in a
           4d algebra (the remainder there is non-simple, so it is no 2-plane at all)
- 2026/09: projections are computed from ONE named operation per algebra, and carry no
           grade-dependent sign anywhere. Where the grades differ it is the orthogonal
           projection rwdg(b, expansion(a,b)) over the target's squared norm --
           ortho_proj2dp/3dp (PGA, weight dual + weight_nrm_sq) and the new
           ortho_proj3d (EGA3D) / ortho_proj4ds (STA), with the metric dual + nrm_sq;
           where the grades are equal it is dot(a,b)/nrm_sq(b)*b, the only form a
           projection onto a blade of its own grade can take. project_onto delegates
           instead of repeating the expression, in PGA too. The classical
           (b >> a) * inv(b) is gone: its contraction and its inverse each fold in a
           reversion, so an even-grade source needed a (-1)^(j(j-1)/2) that nothing but
           idempotence could catch. Where the grades differ the new form is also faster
           (sta4ds vec->bivec 8.40 -> 2.07 ns, vec->trivec 5.03 -> 1.67 ns), because the
           classical product materialised grades that were then discarded. The ga_lua
           prelude, which still emulated the pre-try_unitize semantics, now matches the
           library
- 2026/09: is_simple() is RELATIVE, and guards the projections. It compared |B ^ B|
           against an absolute 5*machine_eps, a quantity that grows with the components
           squared, so it answered FALSE for genuine 2-blades from unit scale upward (its
           tests used basis blades, where the cancellation is bit-exact, and never saw
           it). It now divides by the sum of the squared components, which is exactly
           scale-invariant and stays defined where nrm_sq cannot serve as a gauge -- a
           Lorentzian metric has null blades, a degenerate one ideal lines.
           is_simple(BiVec3dp) is new (the Pluecker condition: is this bivector a line at
           all?). Both take the tolerance as a parameter defaulting to eps_congruent.
           Projections and reflections that can be given a bivector target in a 4d algebra
           now CHECK it and throw on a non-blade under _HD_GA_EXTENDED_TEST_BLADE_TARGET
           (on by default, droppable per target via ga_blade_guard(<target> OFF)); the
           check selects itself with if constexpr (requires { is_simple(b); }), so exactly
           the types that can fail are tested. It immediately found two places in this
           repository's own tests that projected onto a non-blade, one of them l1 + l2 --
           the sum of two lines, which in 4d is not a line
- 2026/09: the STA causal predicates are RELATIVE too. is_lightlike() tested B^2 == 0
           EXACTLY, so a null vector that was computed rather than typed was never null:
           boosting one leaves B^2 ~ -9e-16 at unit scale and ~ -4e-6 at 1e6, and since
           is_timelike/is_spacelike used strict comparisons, such a vector was classified
           by the SIGN OF THE ROUNDING. normalize() then divided it by nrm ~ 1e-8 instead
           of returning it unchanged, amplifying that rounding by eight orders of
           magnitude. The three now share one threshold relative to the sum of the squared
           components (the same gauge is_simple uses, and exactly scale-invariant since
           both quantities are quadratic), stay mutually exclusive and exhaustive, and
           take the tolerance as a parameter defaulting to eps_congruent. log() and
           angle() / rapidity() improve with them: a near-null plane now takes the branch
           whose limit is exp(B) = 1 + B, and near-null arguments are rejected instead of
           returning an ill-conditioned number
- 2026/09: inv() and normalize() judge degeneracy RELATIVELY (EGA, PGA, STA; CGA still to
           follow). The guard compared the divisor against an absolute 5*machine_eps, so
           inv() of a vector of magnitude 1e-9 threw although its inverse (7e7) is
           perfectly representable -- the same geometry in millimetres instead of metres
           failed, while a genuinely degenerate blade at a large scale passed. What makes
           a blade non-invertible is degeneracy, not size, so the divisor is now judged
           against the sum of the squared coefficients of the object it came from, raised
           to the divisor's own degree (the multivector inverses divide by a
           Hitzer-Sangwine determinant, which is quartic). In PGA that sum is
           bulk_nrm_sq + weight_nrm_sq, in STA the new coeff_sq(); in a EUCLIDEAN metric
           the divisor IS that sum, so the question collapses to "is the object zero" and
           the sites there call check_nonzero() instead -- the honest spelling. Two
           helpers replace check_normalization at 42 sites; a gate pins inv()/normalize()
           down to magnitude 1e-12 and the zero blade to a throw
- 2026/09: the same relative judgement in CGA, which completes it. The 17 inv() sites take
           the metric square against coeff_sq() raised to the divisor's degree, and with
           the null-pair metric that is not a formality: nrm_sq vanishes on every embedded
           point by construction, so the gauge has to be metric-free to exist at all.
           Three more families followed, each a RATIO of two quadratic forms and therefore
           independent of the object's weight -- radius_sq() (the antidot square over the
           round weight), is_flat()/is_round() (whose total_sq IS the sum of the squared
           coefficients, since the four-part split partitions them, so it is the gauge and
           not a threshold) and the generator lines of get_rotation() and
           get_loxodromic(). A sphere whose coefficients were of order 1e-8 has a round
           weight of order 1e-16 and used to throw out of all of them. The weight
           divisions -- unitize() and the dehomogenizing position() -- KEEP an absolute
           floor, because no relative form separates "ideal" from "very far away": the two
           differ exactly by that absolute comparison of weight against bulk. They now say
           so by calling the same check_unitization() PGA uses for them, which leaves
           check_normalization() to the two divisors that are genuinely dimensionless (a
           series value and a dilation factor, both of natural scale one). Gated per
           algebra by "a small object is not a degenerate one", at weights down to 1e-12;
           each conversion was falsified by restoring its absolute form
- 2026/09: ga_py links the ga library instead of reproducing its include path. The two
           development safety gates are INTERFACE compile definitions on the ga target, so
           every consumer gets them by linking it -- but ga_py added the include directory
           by hand and hard-coded _HD_GA_EXTENDED_TEST_DIV_BY_ZERO, so the extension had
           the division guard (copied) and not the blade-target guard (added later,
           never copied): project_onto(point, non-blade) returned a plausible wrong answer
           through the bindings while throwing in C++. ga_lua and ga_view link the target
           and always had both. Copying a definition rather than linking the library that
           owns it opts a target out of every gate added afterwards
- 2026/09: the generic templates the binding generator cannot type are bound from C++ now,
           not reimplemented in Python. The projection / antiprojection families (and
           ega.ortho_proj3d, sta.ortho_proj4ds), dist2dp / dist3dp, try_unitize and
           is_simple's defaulted tolerance live in the new hand-written
           ga_py/src/bindings_projections.cpp, one def per meaningful grade pair. The
           scanner DOES see these functions -- FUNCTION_TEMPLATE is collected beside
           FUNCTION_DECL -- but they are declared as decltype(auto) f(arg1&&, arg2&&), so
           the manifest carries no types to map onto a nanobind signature; project_onto is
           a template too and binds automatically, because it names concrete types. The
           Python reimplementation they replace had drifted twice, both measured through
           the bindings: it divided by an IDEAL target's weight (the library divides only
           above safe_epsilon^2, so the two stood 1e32 apart at weight_nrm_sq = 1e-32),
           and it had no blade-target guard, returning a plausible wrong answer where the
           library throws. try_unitize was not bound at all -- its bool* out-parameter has
           no nanobind mapping -- although the projection documentation tells the reader
           to call it; in Python it returns (object, unitized), the derived primitives
           registered first so a point3dp comes back a point3dp. central_antiproj2dp /
           central_antiproj3dp were never exposed, leaving the four-way family three
           quarters bound. The bulk/weight contractions and expansions deliberately STAY
           Python forwarders: each is a one-line composition of bound primitives,
           identical to its C++ body, and covers every grade pair the composed rwdg / wdg
           / dual accept -- enumerating pairs would narrow them. Five new gates, each
           falsified by restoring the behaviour it pins
- 2026/09: the Euclidean content of a pga object, as nine functions. pga lifts an ega
           quantity by a constructor -- Vec3dp(v, 1) for a point, Vec3dp(v, 0) for a
           direction, BiVec3dp(dir, mom) for a line -- but nothing took the return trip:
           no function in the pga surface returned an ega type, so a consumer computing in
           ega, binding the result to a location in pga and needing it back in ega again
           wrote the components out by hand. to_vec{2,3}d, to_bivec3d, to_scalar3d and
           to_pscalar2d close it, and WHICH part comes back is decided by the RETURN TYPE,
           since every grade has at most one part of each Euclidean type: a line's
           to_vec3d is its direction and its to_bivec3d its moment, a plane's to_vec3d its
           normal and its to_scalar3d its offset (dot(normal, p) + offset == 0 on the
           plane, so z == 3 is TriVec3dp(0, 0, 1, -3)). Nothing is normalized.
           to_vec3d(Vec3dp) is the one that has to ask about the weight, and it asks the
           way try_unitize does: an object carrying weight is a POINT, so its position is
           the bulk over the weight, and an ideal one is a DIRECTION, which is the bulk.
           The test is detail::has_weight on the squared weight, shared with try_unitize
           and detail::by_weight_sq, so the three never disagree -- and the result matches
           unitize() bit for bit. The hand-written vec3d(P.x / P.w, ...) it replaces
           differs by up to 4 ulp (three divisions against a reciprocal and three
           multiplications) and yields Vec3d(inf, inf, inf) for an ideal point. Bound in
           both wrappers: ga_py by a plain regeneration (the signatures are concrete, so
           the generator takes them), ga_lua by hand beside att() and sup()
- 2026/09: BiVec3dp's two-vector ctor is TAG-CONSTRAINED. It takes (Vec3d, BiVec3d) -- a
           direction and a moment -- where it used to accept any two Vec3_t through a
           same-tag and a different-tag overload, so line3d(A, B) with two POINTS compiled
           and silently meant "direction = A, moment = B". Measured on
           line3d(point3d{0,0,1}, point3d{1,0,1}): it yields Line3d(0,0,1,1,0,1), for
           which is_simple is FALSE -- not a line at all, since a line's direction and
           moment must be perpendicular, and a projection onto it now throws under the
           blade guard. The join of two points is join(A, B). Exactly one site in the tree
           used the unconstrained form, the library's own test of that ctor
- 2026/09: ga_lua sheds the same projection reimplementation ga_py did. The Lua prelude
           defined ortho_proj*/central_proj*/ortho_antiproj* and dist{2,3}dp itself, with
           the identical drift: `if n ~= 0.0 and n ~= 1.0` divided by an IDEAL target's
           weight where the library divides only above safe_epsilon^2, and there was no
           blade-target check, so projecting onto a non-blade answered instead of
           throwing.
           Both are gone -- the families are bound from C++ by one lambda per meaningful
           grade pair -- and verified against the C++ values: the ideal target now yields
           Vec3dp(1e-32, 2e-32, -3e-16, 1e-32) in Lua as in C++, and the non-blade target
           raises the library's own message. central_antiproj2dp / central_antiproj3dp had
           no binding at all (three quarters of the four-way family), and try_unitize had
           none either -- in Lua it returns (object, unitized), the language's own idiom
           for a result plus a status. Moving them found a defect the untyped prelude had
           hidden: test_forwarders.lua called BOTH antiprojections with their arguments
           the wrong way round (gr(a) < gr(b), which is a projection's precondition), and
           the prelude computed a meaningless expression that the script accepted because
           it only checked that a userdata came back. The typed binding rejects it. What
           stays in the prelude is the other kind: the 16 bulk/weight contractions and
           expansions plus the two sta expansions, each a one-line composition of bound
           primitives that cannot drift and covers every grade pair it accepts

- 2026/09: qp_ls_solve no longer cycles at a degenerate vertex. Two defects, found by a
           consumer counting the levels that ran to max_iter and were returned silently
           (every one a true cycle: 50x the cap, the point unmoved). The step's least
           squares judged A N's rank at A N's own scale, so a direction a level barely
           sees read as full rank and the step was the residual over ~1e-16 (2e16),
           blocked at zero by the row just released, which re-entered -- 660 iterations;
           it is judged at A's scale now, as solve_hierarchy and the working-set
           factorization already did. And a row released on a negative multiplier
           re-blocked the very next step at zero length forever: a lexicographic level's
           objective is singular whenever it has fewer independent rows than the freedom
           left, and the multiplier's sign then means nothing -- such a row is PINNED
           until x moves, which clears every pin (each iteration moves x, grows the
           working set, pins a row, or stops: all finite; a stop with pinned rows is
           optimal on its face). Three measured remedies were rejected first -- a
           dependent active row dropped before the multipliers decide, a relative
           approach test in the ratio step, a proximal damping of the step -- each fixed
           one instance and cycled on another. Gated by the three instances in
           ga_stencil_test (7 / 9 / 7 iterations, feasible, the objective not above its
           start); the 200-system sweep and every consumer unmoved. And exhausting
           max_iter THROWS now, in qp_ls_solve and bvls_solve alike (iters_out is set
           first): a point the iteration did not settle on is not an answer, and
           returned silently it read as one. The gates gained a second, independent
           oracle beside the brute force over every active set: the KKT certificate
           (multipliers on the whole tight set as a non-negative least squares, zero
           residual = optimal), on the 3-variable sweep, on a new sweep of 200 vertices
           built degenerate on purpose (all certified), and on the three instances --
           where one is NOT: a stop with pinned rows 23 % off its optimum, because the
           descent needs two dependent rows released together. Gated as the known
           failing stop it is; the certificate as an in-loop escape was tried and
           cycled elsewhere
- 2026/09: the robotics chapter of ga_docu states the actuation layer that the library
           carries: a joint's range and drive as its own specification with a neutral
           value; the prioritized stack under the drives' box -- the clipped torque solve,
           the acceleration-level box with no joint ever passive, and the least-squares
           program both are special cases of -- with what a saturated joint means in each;
           a demand refused with the number, the reachable part of a task row as the
           torque box's support function; and the solver's guarantees in one paragraph.
           The generic PDF is refreshed.

- 2026/09: the robotics chapter of ga_docu states how a demand the drives cannot deliver
           is answered: first by TIME -- the reference runs on its own clock, slowed by
           the deliverable fraction, its velocity and acceleration fed forward exactly by
           the chain rule -- and a refusal with the number only for a shortfall that
           persists at the slowest pace. The generic PDF is refreshed.

- 2026/10: the joint-space equation of motion of dynamic_system{2,3}dp is assembled
           RECURSIVELY: one forward pass for every frame's world motor, velocity and
           bias acceleration, composite inertias and wrenches accumulated from the leaves
           up (the composite rigid body algorithm and the Newton-Euler backward pass),
           each column of M walked up its coordinate's ancestors -- O(n^2) for M where
           the virtual-work sum over bodies and coordinate pairs was O(n^3). On a serial
           chain of 96 revolutes 40 us against 31 ms. The direct sum stays as
           mass_bias_direct(), the reference the recursive one is gated against to 1e-12
           on a tree carrying every joint family, a driven moving base and every force
           element.
           Forward dynamics -- joint_accelerations(), sync_accelerations() and the
           open-chain RK4 / ABM2 step -- runs on the articulated-body algorithm, O(n)
           with M never formed (a joint's coordinates as one block), and
           inverse_dynamics(qdd) is the recursive Newton-Euler algorithm; gated
           against the LU solve of the assembled M and M qdd - RHS and by their round
           trip. ABA's residual is the smaller one at every size measured; on a
           192-revolute chain it takes 73 us where the LU solve took 1.7 ms. The
           closed-loop KKT layer still solves with M, which it needs.
           coriolis_matrix() is the Christoffel-consistent C(q, qdot) (per body
           J^T (I Jdot + B(v) J), O(n^2)): C qdot is the velocity-product bias and
           Mdot - 2C is skew, gated against the bias and against M differentiated
           along the motion. mass_matrix() runs on the same composite walk.
           kkt_solve is kkt_factorize and one solve, bit for bit: the bordered system
           of either route (full row rank, or the reduced system of independent rows
           with minimum-norm multipliers) held as a kkt_factor that back-substitutes
           further right-hand sides. closed_loop_system{2,3}dp::dynamics_response()
           returns the constrained dynamics factored once, with delta(dtau): the
           response to a change of the generalised forces without a new solve.
           joint_torques() reads the registered actuator torques back per coordinate
           and set_accelerations(qdd) writes given accelerations into the frames --
           the two seams a controller needs to probe its plant on that response.
           The closed-loop quantities read one forward pass instead of walking each
           anchor, coordinate or body to the root again: the constraint Jacobian and
           its velocity-product term, and the centre of mass's velocity and
           acceleration. get_pos_trafo to a root and world_VA no longer allocate, and
           the recursions group coordinates by frame in two allocations instead of
           one per frame -- those changes byte-identical.
- 2026/10: projections onto the tangent plane of the ellipsoid (ga_usr_geodesics.hpp):
           the orthographic, gnomonic, stereographic and vertical perspective maps as
           ONE construction, the meet of the line from a projection centre with the
           tangent plane -- they differ only in where the centre sits, and the comment of
           each states what it preserves and what it is used for. azimuthal_map holds a
           projection at one point of the ellipsoid; is_drawable() bounds the region by
           the polar plane of the centre (exactly the horizon for the orthographic and
           perspective maps), clip_at() cuts a segment at it, limit_outline() samples the
           edge of the region, unproject() inverts the map, and densify() fills in an
           edge that is straight in (lat, lon). Gated against Snyder's spherical forms
           (to 1e-8 m), against the EPSG ellipsoidal orthographic and vertical perspective
           methods (to 2e-9 m, both are defined by this construction), by the defining
           properties (a gnomonic great circle is straight to 3e-15, the stereographic map
           is conformal on a sphere) and by the inverse (3e-16 rad). The EPSG oblique
           stereographic, which goes through a conformal sphere, differs by up to 3.2e-4
           of the distance from the centre -- measured and stated, not hidden.
- 2026/10: transverse Mercator in ga_usr_geodesics.hpp: transverse_mercator, utm_zone(),
           tm_forward() and tm_inverse() -- geodetic position <-> grid coordinates, for
           geodata delivered in UTM or a national grid. Krueger's series to n^6 (Karney
           2011) on the exact conformal latitude, the inverse latitude by Newton; plain
           numerics, no GA form claimed. Gated against PROJ at eight points over and
           beyond a zone (6e-7 m), the round trip (3e-9 m), the closed form on a sphere
           (2e-9 m) and the EPSG Guidance Note 7-2 example within its published rounding.
- 2026/10: the gnomonic comment states what the ellipsoid changes: the geocentre lies off
           the station's normal (21 km at 49 deg), so the map carries a north-south tilt
           the kinds with their centre on the normal do not have. Gated: the area excesses
           against the orthographic map go with 1/depth of the centre (perspective /
           stereographic to 2e-4), the gnomonic one too over a region centred on the
           station or with its centre moved onto the normal, and not over an uneven one.
- 2026/10: the geodesy layer reaches Python and Lua. ga_py: the reference ellipsoid is
           hand-bound (it carries member functions, so the generator skipped it -- and with
           it every function taking an `ellipsoid const&`, i.e. the whole ECEF / ENU layer);
           with it the generator binds geo_to_ecef, enu_at, the ENU motors, the projections
           onto the tangent plane and the transverse Mercator, plus the wgs84 / grs80
           constants; unproject is hand-bound and returns None beyond the limb. ga_lua: the
           same surface by hand, the ellipsoid an optional argument defaulting to wgs84.
           A cross-check: on a sphere the stereographic map equals the CGA inversion in the
           sphere about the antipode of radius 2R (to 8e-9 m), the two sharing no code.
- 2026/10: Lambert azimuthal equal-area in ga_usr_geodesics.hpp: lambert_azimuthal,
           laea_at(), etrs89_laea() (EPSG:3035, the EU's statistical grid), laea_forward()
           and laea_inverse() -- the map that keeps area. EPSG method 9820 through the
           authalic sphere, the inverse latitude by Newton on q; plain numerics, since the
           map is not a central projection and the tangent-plane meet does not cover it.
           Gated against PROJ (EPSG:3035 and the polar aspect, 5e-7 m), the spherical
           closed form, the round trip (4e-8 m) and the area of projected 2-deg cells
           against a direct integral over the ellipsoid (6e-9 relative).
- 2026/10: the 7-parameter Helmert datum transformation: helmert7, make_helmert7()
           (published units: m, arc seconds, ppm), and the two EPSG conventions as two
           named functions, helmert_position_vector() (1033, PROJ's towgs84) and
           helmert_coordinate_frame() (1032) -- they differ in the sign of the rotation,
           and confusing them costs ~110 m for a typical set. One motor sandwich of the
           point, re-weighted for the scale; the rotation is exact where EPSG linearizes
           it, the difference stated (0.33 mm for the DHDN set) and gated against PROJ's
           linearized and exact forms and an independent Rodrigues rotation (1e-9 m).
           Both additions reach Python and Lua.
- 2026/10: geodesics on the ellipsoid: geodesic_inverse() (distance and both azimuths),
           geodesic_direct() and geodesic_path() -- Bessel's auxiliary sphere in Karney's
           form, the two integrals by Gauss-Legendre quadrature instead of series, the
           inverse problem a bracketed root search on the departure azimuth (monotone
           in the canonical arrangement), so nearly antipodal pairs converge too; both
           ends on the equator and an end at a pole handled exactly. Agrees with
           GeographicLib (PROJ geod) to 2e-8 m over 2000 random pairs and the degenerate
           cases.
- 2026/10: the azimuthal equidistant map on it: azimuthal_equidistant, aeqd_at(),
           aeqd_forward() / aeqd_inverse() -- true distance and direction from the centre,
           the map of a flight network from one airport. The rigorous ellipsoidal form
           (PROJ's aeqd, to 1e-6 m); a route from the centre stays straight to 4e-8 m,
           and a route between two other places bulges (the falsifier). Python and Lua
           bound.
- 2026/10: magnetostatics in 2D and 3D (ga_usr_magnetostatics.hpp): the field and
           potential of a line current and of a straight current segment (Biot-Savart
           in closed form, the 2D kernel its long limit), the point dipole in the vector
           and the bivector convention, the Lorentz force, a magnetisation's surface
           current, and the Maxwell stress as one sandwich (b n b)/(2 mu0) -- the same
           expression in both dimensions -- with the wrench of a field on a closed
           contour or surface as one PGA bivector (in 3D a screw: the couple of a
           dipole pair comes out of the sum of force lines). Gated against classical
           closed forms (two dipoles' stress wrench against force line plus couple to
           3e-14); bound to Python and Lua (in Lua, stress_wrench takes the field
           as a function). The 12-point Gauss-Legendre rule moved to
           detail/ga_quadrature.hpp.
- 2026/10: the exact inverse of the Helmert transformation, one per convention:
           helmert_position_vector_inverse() and helmert_coordinate_frame_inverse() --
           the reversed motor, then the scale divided back out of the weight. Negating
           every parameter (EPSG's "reversible" methods) inverts only to first order and
           misses by 9 mm for the DHDN set; the exact inverse closes the round trip to
           3.7e-9 m on the surface, gated with an independent Rodrigues inverse (7e-9 m)
           and three falsifiers (negated parameters, the other convention, the scale left
           in). Bound to Python and Lua.
- 2026/10: an audit of the binding surface, C++ -> Python -> Lua, and the gaps it found
           closed. Python: the screw motor get_motor(L, theta, dist) (its third numeric
           template parameter was unknown to the generator), screw_axis3dp and the 3D
           screw_axis() (hand-bound: its pitch() member makes it no pure-data struct),
           the degree/minute/second geodesy (the generator learned std::string:
           dms2deg / dms2rad / deg2dms / rad2dms, geo_pos_dms{,2dp} -- to_geo_pos had
           been bound but could not be called), and the CGA expansions as forwarders
           (cross-checked against C++ with the STA ones). Lua: the transwedge products
           and coeff_sq in cga / sta, ega.cos / sin, the screw records and functions, the
           contact kinds, stopping_accel_bound, the dms text, the CGA expansions, and
           the motor-joint values of joint3dp (helical, cylindrical, spherical, planar),
           which the enum had been missing. Lua stands at 1834/1864, the rest skipped
           by decision (ga_lua/utilities/README.md).
- 2026/10: the signature is written G(p,q,r) -- p, q and r basis vectors squaring to
           +1, -1 and 0 -- so that n names the dimension n = p + q + r, as the
           documentation uses it throughout. algebra<P,Q,R> follows: its accessors
           n() and z() are now q() and r() (p() and dim_space() unchanged). The
           documentation's introduction now defines multivectors, grades, blades and
           the grade projection before using them, with a sketch of the grades of
           EGA3D and the component count per grade of every algebra.
- 2026/11: distances of bounded objects and a new reading off a motor, in PGA.
           segment_distance(A1, B1, A2, B2): the distance of two segments (pga2dp and
           pga3dp), clamped to their ends -- dist3dp of two lines is that of the
           unbounded lines and undetermined for parallel ones. convex_distance(faces,
           P) and convex_distance(faces, A, B): how far a point, or exactly a segment,
           is outside a convex region given by its face planes (3dp) or lines (2dp),
           the largest wedge with a face and so never more than the Euclidean
           distance; box_faces builds a box's faces. turn_about(M, axis): a motor's
           turn about a direction, the twist of the swing-and-twist split, from the
           motion's shortest representative -- what a ball joint's range is stated
           in. Shared arithmetic in detail/ga_segment_distance.hpp; gated against
           searches over sampled points and by planted defects. Bound to Python
           (convex_distance by hand: its faces are a std::span) and Lua, which stands
           at 1838/1868.
- 2026/11: the field of a uniformly magnetised box (ga_usr_magnetostatics.hpp):
           magnetised_box (centre, half extents, orientation rotor, magnetisation) and
           b_box, the closed form of the integral over its dipoles -- the field of its
           surface charge m . n, plus mu0 m inside; box_wrench(b, box), the wrench of an
           external field on it as one screw (Gauss-Legendre over its charged faces).
           Gated against the on-axis closed form, the exact superposition of its parts,
           Maxwell (no divergence or curl outside, the normal field continuous across a
           face), the far field (a cube's deviation from its dipole falls as (a/r)^4, a
           box of unequal sides' as (a/r)^2), a uniform field's couple, action = reaction
           as one wrench and a trace-free stiffness, each seen to fail on a planted
           defect. Bound to Python (magnetised_box in ga_py.ega and b_box;
           box_wrench, a template like stress_wrench, is not) and to Lua (all three,
           box_wrench taking the field as a Lua function), which stands at 1840/1870.
- 2026/11: couple(M) in pga2dp and pga3dp (ga_pga{2,3}dp_ops.hpp): a torque lifted to
           the bivector of zero weight whose bulk is M, the lift to_bivec3d /
           to_pscalar2d return from, with the same moment about every point.
           dipole_force (the gradient of dipole_coupling in closed form, vector and
           bivector convention) and dipole_wrench (the force line through the second
           dipole plus couple(cmt(B, m)), one screw) in ga_usr_magnetostatics.hpp.
           Gated: a couple's moment about every point, the force line moved sideways by
           one (2D), the force against its classical form written out, action =
           reaction as one bivector while neither the torques nor the force lines
           cancel alone, the stress wrench of two dipoles, and a magnetized disc's
           wrench as the force through its centre plus couple(mu ^ b(O)). Bound to
           Python together with the floating-point constants eps, eps_congruent and mu0
           (the emitter skipped every primitive constant), and to Lua, which now has
           eps_congruent too and stands at 1846/1876.
- 2026/11: l_undual / r_undual in ega2d and cga2dc, undual in ega3d and cga3dc: the
           inverse of the dual of the same handedness, as sta4ds already had it, so
           l_undual(l_dual(A)) == A holds under one name in every non-degenerate algebra.
           Computed as in sta4ds from the complements and the dual, l_undual(D) =
           r_cmpl(l_dual(r_cmpl(D))), it equals det(G) times the dual of the opposite
           handedness: the dual in EGA, its negative in STA and CGA. Gated per algebra on
           every typed overload and the full multivector, with the relation and a wrong
           pairing that does not invert; bound to Python and Lua (1852/1882).
           CHANGED: flat_point2dc(p) is now P ^ e4 = px e14 + py e24 + e34, the lifted
           pga2dp point and the carrier of the round point at p, as flat_point3dc is
           P ^ e5 (it was the negative). get_rotation and get_dilation of cga2dc are
           unchanged; their generators read -(theta/2) flat_point2dc(m) and
           r_antidual(flat_point2dc(m)), pinned exactly, as is car(round_point2dc(p, r))
           == flat_point2dc(p).
- 2026/11: value_t = float is a supported configuration. It is selected by the compile
           definition _HD_GA_VALUE_T_FLOAT (ga_value_t.hpp); double stays the default, and
           every translation unit of a program must agree. eps and eps_congruent are
           value_t now (they were double whatever the setting). What did not compile or
           gave wrong answers under float, each fix an exact no-op for double: a double
           argument met a float one in std::clamp/min/max and in braced initializers
           (utilities, geodesics, the 3D mechanics and constraints); the ODE integrator
           classes took std::vector<double> and now take value_t; Scalar_t had no
           conversion between element types, so every mixed-precision operator on a
           scalar or pseudoscalar failed to compile (an explicit conversion to another
           floating-point type and a converting constructor, as the vector types have);
           fd_step sized the default step for double's epsilon, ~800x too small for a
           float field (a gradient 4e-3 off instead of 1e-6); the parallel-lines bound of
           detail::segment_distance, 4.5e3 eps, called lines 1.3 degrees apart parallel
           in float and returned a distance ~2 % of their length off; the dt == 0 guard
           of stopping_accel_bound and max_explicit_stiffness, 1e-300, underflowed to
           zero. A build checks it: the four base suites a second time as
           ga_{ega,pga,sta,cga}_test_float, and a compile-only translation unit of every
           public header, all built by default.
           Their double tolerances go through ga_test/src/ga_test_tolerance.hpp
           (scaled_tol, per_precision, value_t_is_double); checks pinned to double's
           resolution run in a double build only. The double suites are unchanged,
           their output byte-identical.
- 2026/12: qp_ls_solve no longer creeps at a nearly degenerate vertex. Two instances a
           consumer handed it ran into max_iter and threw -- not cycles: the objective
           fell monotonically, by steps of 1e-4 against an x of 6e3. Two changes, each
           byte-identical wherever the solve converged before (every solver gate, every
           consumer). The ratio test judges whether a step approaches a row against the
           size of the dot product's terms, floored at the old absolute tol: against the
           bare tol a long step running along a face (a . p of -1e-10 to -1e-7 against
           terms of 3 to 1.6e3) blocked at zero length, 14036 iterations; now 57 - 131,
           the same optimum. (A relative approach test was rejected in 2026/09 as a remedy
           for that month's cycles, tried before the pins; beside them the three
           instances still take 7 / 9 / 7 iterations.) And the default max_iter is 100 *
           (n + q + r + 1), up from 20, for the creep that remains where a released row is
           almost tangent to the direction it frees: 3344 iterations, about 10 ms, the
           objective lowered by 3e-5. Gated by both instances (ga_qp_crawl_instances.hpp,
           "qp_ls_solve: two instances that crept at a nearly degenerate vertex"), each
           change falsified by reverting it alone.
- 2026/12: ega3d gains the Euler angles of a rotor: euler_zyz / rotor_from_euler_zyz
           (proper Euler angles, R = R_z(alpha) R_y(beta) R_z(gamma)) and euler_zyx /
           rotor_from_euler_zyx (yaw, pitch, roll, R = R_z(yaw) R_y(pitch) R_x(roll)).
           The angles rebuild the ROTOR, sign included, not merely its rotation -- R and
           -R turn every vector alike -- so the outer angles lie in (-2 pi, 2 pi]; at a
           gimbal lock only a combination of the outer angles is defined, and euler_zyz
           returns alpha = gamma (beta = 0) or alpha = -gamma (beta = pi), euler_zyx a
           roll of 0. Gated on a grid of rotors of both signs, at both locks and close
           to one, each read-off falsified by a mutant; bound to Python and Lua. cga3dc
           gains the orthonormal pair of its null basis as constants, e_plus_3dc =
           (e4 - e5)/√2 and e_minus_3dc = (e4 + e5)/√2, squaring to +1 and -1.
- 2026/12: the dense solver gains detail::sym_eigen, the symmetric eigenproblem
           A = V diag(lambda) V^T by cyclic Jacobi rotations for small matrices: the
           eigenvalues in the order the rotations leave them, column k of V the
           eigenvector of values[k], convergence judged relative to the matrix's scale;
           a non-square or non-symmetric input, or no convergence within max_sweeps,
           throws Solver_error. Gated on seeded sizes 1-8, a double eigenvalue and float,
           each refusal by its message.
- 2026/12: the gate of qp_ls_solve's crept instances corrected, and ga_stencil_test also
           built without FMA contraction; the solver is unchanged. The gate took the
           objective one build reached for the optimum, and builds that round
           differently failed it. Certified in 60-digit arithmetic (every working set of
           the ten nearly active rows), the optimum is a vertex of nine nearly dependent
           rows, its multipliers up to 1.9e13. Whether a * b + c is contracted into one
           FMA decides the path -- 3344, 388 or 230 iterations over sixteen builds --
           and every path ends on that vertex, its rows violated by 7e-12 to 6.4e-11,
           inside the tolerance, which the multipliers turn into 4e-6 to 3e-5 of the
           objective below the optimum; the start lies 1.3e-7 above it. So the 3e-5 by
           which the creep lowered the objective (the 2026/12 entry on the creep) is
           that path's rounding, not progress. The gate now checks the vertex's rows and
           the objective in a band of 1e-4 around the certified optimum, each falsified
           by a mutant. ga_stencil_test_no_fma builds the suite with -ffp-contract=off
           (not on MSVC, which computes the uncontracted path already), so a machine
           with FMA checks the arithmetic of one without.
- 2026/12: the space-time algebra gains electrodynamics, ga_usr_electrodynamics.hpp
           (included by ga_sta.hpp): speed_of_light; faraday_bivector(E, b, c), the
           field bivector F = sum (E_k/c) g_k4 + sum b_k r_dual(g_k4) -- the documented
           convention, which until now lived in two test lambdas; four_velocity(v, c),
           u = gamma (c g4 + v), refusing |v| >= c; lorentz_force(F, u, q) = q gr1(F u),
           the proper force, beside the two magnetostatic lorentz_force overloads; and
           lorentz_rotor_rate(F, R, q, m) = (q/2m) F R. SI units with c defaulted; c = 1
           gives natural units. The convention and the rotor-equation gates (cyclotron,
           hyperbolic motion, E x B drift) call the functions now; a new case checks the
           SI form against the classical gamma q (E + v x b) and against natural units,
           and that the rotor rate moves u by K/m; four mutants are refused. Bound to
           Python and Lua. The closed-surface rule sphere_surface() gains a Gauss's-law
           gate: a point charge's flux is q/eps0 inside the sphere and 0 outside, with
           eps0 = 1/(mu0 c^2) from the library's two constants. The glossary gains the
           Faraday bivector, the four-current and proper time.
- 2026/12: ga_usr_grid.hpp: grid_field<T, D>, a regular grid of values in one, two or
           three dimensions -- the storage a discretized field lives in. n nodes per
           axis, spacing h, an origin, and per axis a boundary kind: periodic (any
           integer index taken modulo n, the period n h) or bounded (an index outside
           0 .. n - 1 refused, the length (n - 1) h). One value per node, axis 0
           fastest; point(index) is origin + index h, not wrapped, as value_t / vec2d /
           vec3d, so the callable that samples a grid (sample(f)) is the one the calculus
           operators take. Algebra-independent like ga_usr_fd.hpp, in no umbrella yet.
           Gated in ga_stencil_test ("grid_field: layout, wrap-around, refusal and
           sampling"): the layout on a non-cubic grid, the wrap-around of large negative
           indices, a periodic field read at wrapped indices, the bounded axis's
           refusal, the refused constructions; four mutants refused, one per invariant.
- 2026/12: quadrature rules from the stencil generator (ga_usr_fd.hpp): quadrature_rule
           and make_quadrature(a, b, nodes, d_nodes), with integrate(rule, f [, df]).
           stencil_t's compact mode with the first derivative on the left-hand side
           relates f = F' at any nodes to F at the ends of [a, b], so the same generator
           that builds the difference schemes builds the integration rule at given nodes,
           with its order and leading error: the trapezoid, Simpson, Simpson's 3/8, Gauss
           at its own nodes, and with f' supplied at the ends Euler and Maclaurin's
           corrected trapezoid, whose f' terms enter the integral with a minus (folded
           into d_weights). For data that already lives at given nodes, such as a grid's;
           for an analytic integrand Gauss-Legendre stays the better rule. Gated in
           ga_stencil_test: the five rules' weights against the textbook, exactness for
           every power below the order and not at it, the composite order measured
           (2.00, 4.00), the formatter, the refusals; two mutants refused (the Hermite
           sign, the length scaling). Bound to Python (quadrature_rule in ga_py.ega).
- 2026/12: discrete operators on grid fields. ga_usr_grid.hpp gains grid_derivative(g,
           axis, deriv, order) -- the first or second derivative along one axis by
           explicit schemes of even order: centered across a periodic axis (its neighbours
           taken across the period), scheme_at()'s one-sided closures of the same order at
           a bounded axis's ends -- with grid_like and grid_map. ga_ega2d / ga_ega3d's
           calculus headers gain nabla, nabla_dot, nabla_wdg and laplacian on a
           grid_field<T, 2 / 3>: the same sums and grade projections as for a callable
           field, at every node. Gated: grid_derivative exact on every power up to its
           degree (the order for the first derivative, one more for the second) with the
           closures, its order measured on periodic and bounded axes (1.98 - 5.94), the
           closures' error stated beside the interior's; nabla of a vacuum plane wave
           E0 + dual(b0) on a periodic 3D grid against -sin(k.r) k F0, i.e. Maxwell's
           nabla f = -d_t f, at orders 2 and 4 (measured 1.99, 3.98); the grade split;
           the Laplacian; a quadratic field exact on a bounded grid; the 2D gradient and
           Laplacian. Four mutants refused (the offsets reversed, 1/h for 1/h^2, the
           closures fixed at order 2, e_i and d_i f swapped).
- 2026/12: a gate of the first-derivative schemes' dispersion (ga_stencil_test, "fd
           schemes: dispersion of the central and the staggered first derivative, and the
           zigzag mode"): central_scheme(1, 2 / 4) and staggered_scheme(1, 2 / 4) against
           their textbook modified wavenumbers, and the zigzag mode (-1)^i, which a
           centered collocated scheme cannot see (kt h = 0 at kh = pi) -- a frozen mode of
           grid_derivative at every order -- while a staggered one resolves it (kt h = 2,
           7/3). Test-only.
- 2026/12: a staggered grid field and its operators -- Yee's lattice as an option beside
           the collocated field. ga_usr_grid.hpp gains grid_placement and
           staggered_field<T, D> (D = 2, 3; T a graded EGA2D / EGA3D type), which stores
           one value per node but places each component at the center of the cell its
           blade spans: the scalar at the node, e_i on the edge along axis i, e_ij on the
           face, e123 in the cell -- E on the edges and the bivector B = dual(b) on the
           faces. point(idx, half) and holds(idx, half) give a component's position and
           whether it lies on the grid (half a spacing past the end of a bounded axis it
           does not, and that entry is never read and written as zero); sample() samples
           each component at its own position; to_nodes() / to_staggered() interpolate to
           the nodes and back, for output only. The calculus headers gain nabla_wdg and
           nabla_dot on a staggered field: each partial derivative is taken where its
           component sits and lands half a spacing along its axis, which is where the
           resulting blade sits, so nothing is interpolated and no dual is taken; any even
           order inside (staggered_scheme), one-sided closures of the same order at a
           bounded end, taken off the nodes (make_scheme). nabla_dot takes the lower grade
           of e_i * d_i f as the collocated nabla_dot does -- not e_i << d_i f, which
           differs from it by a sign on a bivector (e1 << e12 = -e2). The stencil layer
           gains an interpolation mode: stencil_lhs::f0 (f(x0) on the lhs, every point set
           on the rhs, Hermite data allowed; m data give order m), make_scheme(x0, 0, ...)
           and staggered_scheme(0, order), the midpoint interpolation; apply_scheme
           applies it without a power of h, fd_step refuses it. Gated in ga_stencil_test
           (the weights against Lagrange and cubic Hermite interpolation, the midpoint
           weights, the placement, exactness of the transfers below the order and not at
           it, the round trip's order measured 1.986 / 3.986 / 5.974) and in ga_ega_test,
           2D and 3D (every operator exact on polynomials of the order's degree with the
           closures at every face, the curl's order on a plane wave measured 1.993 / 3.985
           / 5.975, the divergence of a curl zero at rounding, relative 4.1e-15, on a box
           with a periodic axis); eleven mutants refused. grid_placement is bound to
           Python, and stencil_lhs gains f0 there.
- 2026/12: integrals and fluxes on grid fields -- the discrete Gauss law. ga_usr_grid.hpp
           gains grid_integral(g, lo, hi, order): the integral over the box of nodes lo ..
           hi by the tensor product of per-axis rules at the grid's own nodes, each cell
           integrated by make_quadrature on the `order` nodes around it and the weights
           summed -- the trapezoid rule at order 2, interior weights h with an end
           correction above it, any node count; on a staggered scalar it is the midpoint
           sum over the nodes' cells. The EGA2D / EGA3D calculus headers gain grid_flux(E,
           lo, hi[, order]), the outward flux through the box's surface as the integral of
           E ^ dA -- a pseudoscalar, (E . n) dA I -- on a collocated field by the same
           rules at the faces' nodes, on a staggered field through the dual box whose
           faces carry E's normal components at their centers (the midpoint rule). With
           the staggered nabla_dot of order 2 the discrete Gauss law is exact:
           grid_integral(nabla_dot(E, 2), lo, hi) == grid_flux(E, lo, hi) at rounding for
           any field, the sum telescoping. Gated in ga_stencil_test (the weights, exact on
           polynomials below the order and not at it, the order measured 2.000 / 4.026 /
           6.049, the midpoint sum, refusals) and in ga_ega_test, 2D and 3D (the exact
           identity at 6.9e-17 on random fields, a box across a periodic axis included,
           the order-4 divergence's wider stencil not telescoping; collocated exact on a
           polynomial, the gap at the order on a smooth field; a point charge, and in the
           plane a line charge, off the nodes: its flux 1 at least at the rule's order --
           order 4 converges faster on the closed surface, 5.4 - 5.7 measured -- and 0
           with the charge outside, its divergence and curl vanishing off the source at
           the scheme's order).
- 2026/12: Maxwell's equations on grid fields, the source-free time step (new header
           ga/ga_usr_maxwell.hpp, in ga_ega.hpp). The field is ONE multivector, f = E/c +
           B in EGA3D (E/c + B_z e12 in EGA2D, the transverse electric field), and (1/c)
           d_t f + nabla f = 0: grades 1 and 2 evolve it, grades 0 and 3 are the
           constraints. maxwell_step(f, dt, c, order) is one RK4 step of a collocated
           field, d_t f = -c <nabla f>_{1,2} with central schemes of even order (4 by
           default); maxwell_step(E, B, dt, c, order, time_order) one step of a staggered
           pair (E on the edges, B on the faces), the symmetric leapfrog B -= (dt/2) nabla
           ^ E, E -= c^2 dt nabla . B, B -= (dt/2) nabla ^ E, or Yoshida's fourth-order
           composition of three (time_order 4); maxwell_energy the energy times mu0, (1/2)
           integral <f rev(f)>_0 dV. The speed of light is an argument. Gated, EGA2D and
           EGA3D: a plane wave on the grid follows the scheme's own mode evolution to
           rounding after 200 steps (RK4: the factor R(-i c kt dt) per step; leapfrog and
           Yoshida: the 2 x 2 step matrix of the staggered wavenumber) -- the discrete
           dispersion relation -- and that relation converges to c k at the
           scheme's order (4.00 / 2.00 / 4.00, and 1.98 for the staggered order 4 under
           the leapfrog); RK4 damps a mode's energy by exactly |R|^{2n}, the leapfrog
           keeps it bounded (4.6e-5, Yoshida 6.8e-9 over 200 steps); the constraint grades
           of a field that is not divergence-free stay where they were, at rounding, on
           both layouts; run at c = 2, so a c where c^2 belongs fails.
- 2026/12: the field transformation on a grid. ga_usr_electrodynamics.hpp gains
           electric_field(F, c) and magnetic_field(F), the inverse of faraday_bivector:
           each component read with the scalar product on the basis bivector
           faraday_bivector puts it on, so the convention keeps one home; a field
           transformation is then one sandwich, transform(F, R), and E and b read back.
           Bound to Python (c explicit) and Lua (c optional). Gated in ga_sta_test
           ("electrodynamics on a grid -- a boosted plane wave evolves into the boost of
           the evolved wave"): the round trip at c = 1, 2 and SI; a plane wave along x
           boosted along x is scaled with its wave number, R F0 rev(R) = e^phi F0; the
           boosted configuration R F(rev(R) X R) rev(R), sampled at t = 0 on an EGA3D grid
           and evolved by maxwell_step, is the boost of the exactly evolved wave at the
           scheme's order -- 3.98 collocated + RK4, 1.99 leapfrog, 4.00 Yoshida; a boost
           inconsistent between the field and the events is refused. ga_sta_test now
           includes ga_ega.hpp beside ga_sta.hpp.
- 2026/12: a benchmark of Maxwell's equations on a grid
           (ga_test/utilities/bench_maxwell_grid.cpp, target ga_bench_maxwell_grid, built
           on demand): the library's maxwell_step, staggered and collocated, against a
           hand-written classical Yee update of six arrays of doubles, a null control (the
           same code again) and the same update written as a loop over the GA types
           (wdg(e_i, D_i E), gr1(e_i * D_i B)); the Yee kernels are first checked to give
           the same fields. Measured on one machine (64^3, ns per node and step):
           classical 3.4, GA loop 5.7, the library 165 staggered and 326 collocated -- the
           GA formulation costs about twice the classical arithmetic, the library's
           generic grid machinery about fifty times. It also states the cost at equal
           accuracy from the dispersion relations: for a phase error of 1e-3 per period
           classical Yee needs 88 points per wavelength, the collocated order 4 with RK4
           24, the staggered order 4 with Yoshida 17.
- 2026/12: the grid operators made fast, measured against the tag sta-grid-cost-baseline
           (ga_bench_maxwell_grid, 64^3, ns per node and step): the staggered maxwell_step
           165 -> 25.5, the collocated one 326 -> about 200 (classical Yee 3.5, the GA
           loop 5.6). The profile put 55 % of the staggered step in the index wrap of
           every sample read. grid_derivative and the staggered transfers (to_nodes,
           to_staggered) now run along lines of the axis, their stencil indices wrapped
           once; nabla_wdg and nabla_dot on a staggered field run in one pass over the
           nodes (detail::stagger_sum), one result grid instead of one per axis. The
           arithmetic is the same sequence: compiled without FMA contraction every
           operator's output is bit-identical to the tag's (a hash over all of them, every
           order and boundary kind); with contraction the compiler fuses differently in
           the new loop shape, a few ulps (7e-15 on values of 20) in the order-4 and
           order-6 bivector operators, and the order-2 results the bench compares with the
           classical update stay bit-identical. The collocated right-hand side
           differentiates only the grades it needs, the vector and the bivector part of f
           (about 200 -> 119); the bench adds two classical collocated references with the
           same weights (six arrays 215, six doubles per node with only the 12 derivatives
           taken 27.8).
- 2026/12: the Maxwell steps at the cost of hand-written classical code. The collocated
           maxwell_step now takes the field by its grades, maxwell_step(E, B, dt, c, order
           [, work]) with E and B grid fields at the nodes (as the staggered step does),
           so no zero grade is stored or computed; maxwell_energy(E, B, c) for both
           placements; the old maxwell_step(f, ...) on a multivector grid is gone. Each
           RK4 stage is ONE sweep over the grid that reads E's and B's neighbours
           together, differentiates only the 12 components the two curls take, applies the
           products with the basis vectors as the signed permutations they are (read off
           the library's own wdg and geometric product at compile time; the generic
           product multiplies by e_i's zeros, which IEEE arithmetic must carry out, and
           gives NaN on an infinite component), and writes the sum of the rates and the
           next stage's input in the same pass. The work arrays live in a
           maxwell_workspace the caller may keep between steps; they hold E and B together
           per node, since kept apart the two arrays' neighbours fell into the same cache
           sets on grids of 64 or 128 nodes per axis (2x slower there). The staggered step
           updates in place, one sweep per kick and drift. The sweeps apply a row of the
           common form (every periodic row, the inside of a bounded axis) with its length
           fixed at compile time and its weights in registers, and force their per-entry
           work inline (left out of line it cost the staggered step 2.5x). central_scheme
           and staggered_scheme are exactly symmetric now (the solve left a few ulps of
           asymmetry and a middle weight of 1.2e-16 in a centered first derivative, a
           fifth term in every application), and a bounded axis of grid_derivative takes
           the centered scheme inside. Measured with ga_bench_maxwell_grid (64^3, ns per
           node and step, one session): the staggered step 168.6 at the tag
           sta-grid-cost-baseline -> 5.7, as fast as the GA loop (5.7) and 1.6x the
           classical Yee update (3.6); the collocated step 332.5 -> 27.9 against a
           hand-written classical order-4 kernel at 20.9 (E and B together per node, the
           stencil written out, the RK4 stages fused). Over grids of 24 - 128 nodes per
           axis (--scan) the collocated ratio is 1.0 - 1.4 from 60 nodes on and 1.5 - 1.7
           on the small grids the classical kernel runs from cache. Every operator's
           output agrees with the previous state to 7.5e-16 relative, the order-2 ones to
           the bit.
- 2026/12: maxwell_step with a source. The collocated and the staggered step each take a
           source, maxwell_step(E, B, dt, c, order, work, source, t) and maxwell_step(E,
           B, dt, c, order, time_order, source, t): a callable source(t, J) that sets J --
           E's grid, E's type and placement -- to mu0 J at the time t, so that d_t E =
           -c^2 (<nabla B>_1 + mu0 J) from (1/c) d_t f + nabla f = mu0 (c rho - J). RK4
           samples it at t, t + dt/2 (once, for both middle stages) and t + dt, the
           leapfrog at each drift's midpoint (Yoshida's three drifts each at their own).
           Gauss's law needs no term: a step changes nabla . E -- the step's own
           derivatives -- by exactly -c^2 times the integrator's quadrature of nabla .
           (mu0 J), the discrete continuity equation, so eps0 nabla . E is the grid's
           charge and the step conserves it to rounding. Gated in 2D and 3D: that identity
           node by node from random fields and a time-dependent current (1.9e-14 relative
           collocated, 1.2e-14 leapfrog, 4.3e-13 Yoshida); a wire carrying I for T leaves
           q / eps0 = c^2 mu0 I T around its end, -q / eps0 around its start and nothing
           around both, in the divergence summed over a box on both layouts and in the
           flux through the dual box of the staggered one (1.9e-15 relative); a
           manufactured forced field (w = 1.3 c k) met at each scheme's order (3.97
           collocated, 1.96 leapfrog, 3.98 Yoshida). A source that changes its field's
           grid is refused before the step writes anything; the workspace's source fields
           follow the grid, its origin included. The source-free steps are unchanged (the
           source is a compile-time choice). Eight mutants refused.
- 2026/12: two MSVC findings of a Windows run fixed. ga_ega_test_float did not compile
           under /WX (C4056): two staggered test cases started a running minimum at
           1.0e300, beyond float's range -- undefined, and silent with clang and GCC; they
           start at std::numeric_limits<value_t>::max(). And MSVC ran the library's
           Maxwell steps at 4 - 5x the cost GCC 16 and Clang 23 gave them on the same
           machine (flat over the grid sizes, a per-entry cost): the grid sweep's
           per-entry and per-axis work and the steps' updates were lambdas, which MSVC
           cannot force inline. They are now function templates and function objects with
           HD_GA_GRID_FORCE_INLINE (__forceinline on MSVC); the lambda macro is gone. The
           outputs are bit-identical to before (every operator and step, the sourced ones
           included, with FMA contraction on and off), the cost unchanged with clang on
           arm64.
- 2026/12: a conducting wall for grid fields and the Maxwell steps. grid_boundary has a
           third kind, conducting: a perfect electric conductor through an axis's first
           and last node. Past a wall the field continues as its image -R(f), R the
           reflection in the wall: a component keeps its sign if its blade spans the axis
           and changes it if not, so e_a ^ f = 0 on the walls (no tangential E, no normal
           b). Every derivative is then the centered scheme up to the wall, and an
           operator on the walled grid is the periodic one on the domain doubled by the
           mirror: grid_derivative, the staggered nabla_wdg / nabla_dot, to_nodes /
           to_staggered, and both maxwell_step forms, which set the wall components (and a
           source's tangential current) to zero before they start. Gated in 2D and 3D
           against that doubled domain, built with the test's own index arithmetic: the
           operators to 2.5e-16, the collocated step at orders 2, 4 and 6 with and without
           a source to 2.7e-16, the staggered leapfrog and Yoshida steps to 5.3e-16, the
           energy a quarter of the doubled one; a conducting axis needs the nodes the
           doubled periodic axis needs (n >= order / 2 + 2 collocated), a type without
           blades is refused on it, and what lies off the grid of a staggered field is
           never read (gated with garbage there). How the boundary conditions are set --
           per axis, by the grid the fields live on -- is stated in ga_usr_grid.hpp and
           ga_usr_maxwell.hpp. Measured and documented there, not changed: a bounded axis
           ends in one-sided closures, which are unstable under the Maxwell steps above
           order 2 -- a pulse that reaches the end blows up after the same physical time
           at every time step. The steps without a conducting axis are bit-identical to
           before. Twenty-one mutants refused; a twenty-second pointed at a sign in the
           staggered transfers that no caller can reach (they move a component only
           along the axes of its blade), and that sign is gone.
- 2026/12: MSVC's Maxwell steps at the cost GCC and clang give them. MSVC unrolls no
           small loop over a value's components, so every component access in the grid
           sweep ran as a chain of compares and branches, and in the collocated step it
           stopped inlining the components' accessors: the library's steps cost 3.3 -
           4.35x there, where GCC and clang on the same machine were level. add_sample,
           add_axis_term and add_basis_product now expand those loops as folds over an
           index sequence, so the component index is a template constant, and the
           grid_blades accessors are forced inline. Measured with MSVC: the staggered step
           0.91 - 1.16x the GA loop of the classical update, the collocated one 1.04 -
           1.18x the classical order-4 kernel. The outputs are bit-identical (every
           operator and both steps, periodic, bounded and conducting axes). Not free with
           clang on arm64: the collocated step 9 - 10 % slower on 64^3 and 128^3 grids
           and 1 - 3 % elsewhere, an effect of the three folds together (no one of them
           alone moves it) -- 1.0 - 1.55x the classical kernel from 60 nodes per axis on.
- 2026/12: maxwell_step refuses an open (bounded) axis. Its one-sided closures make both
           steps unstable: a pulse that reaches the end grows without bound above order
           2, after the same physical time at every time step, and gains energy at order
           2 as well. The steps now throw std::invalid_argument on a bounded axis at every
           order, on both placements, with and without a source, before they write
           anything; periodic and conducting axes are taken as before, and the grid
           operators and maxwell_energy keep taking bounded axes. The gates that stepped
           open boxes run between conducting walls instead (the RK4 and leapfrog
           identities, a kept workspace, the charge a current deposits). Also: with a
           conducting axis the steps zeroed the wall components before the source's first
           values, so a source refused for changing its field's grid left the walls
           written; they now zero them after it (gated), outputs unchanged. And a test
           lambda's parameter shadowed an enclosing local, which GCC's -Wshadow refuses
           and clang's does not; renamed.
- 2026/12: maxwell_step refuses a time step above its stability limit, and maxwell_max_dt
           gives that limit for a grid, an order and an integrator. A mode moves on the
           grid with the frequency c |kt|, kt the wavenumber the spatial scheme sees, and
           the integrator follows it while c |kt| dt stays inside its stability interval
           on the imaginary axis (2 sqrt 2 for RK4, 2 for the leapfrog, 1.5734 for
           Yoshida's composition), so the step is stable for c dt sqrt(sum_a (K / h_a)^2)
           <= Lambda, K the scheme's largest wavenumber (central order 2, 4, 6: 1, 1.3722,
           1.5860; staggered order 2, 4: 2, 7/3). Measured on grids of noise, the
           staggered limits agree to three digits (3D: Yee 0.577, staggered order 4 with
           the leapfrog 0.495, with Yoshida's composition 0.389 h / c). Until now nothing
           checked dt, and one test stepped Yoshida's composition at 0.4 h / c in 3D,
           beyond its limit; it runs at 0.35 now. Gated: the limits against the closed
           forms in 2D and 3D and on unequal spacings, a step at the limit taken and one
           above it refused before it writes anything, noise at 0.98 of the limit bounded;
           seven mutants refused. Also: a comment and a test note warned that nrm_sq of a
           unit STA rotor is not 1; it is (it equals <rev(R) R>_0 on every even
           multivector), the warning predated the corrected metric.

- 2026/12: boundary conditions on grids, and a solver for Poisson's equation. A grid's
           boundary kind is set per END of an axis now (axis_boundary{lo, hi}; a single
           kind still means both ends, so every earlier construction is unchanged, and
           every earlier output is bit-identical), and two kinds are new: dirichlet (the
           value prescribed, held at the wall nodes; the derivatives close one-sidedly as
           at a bounded end) and neumann (the outward normal derivative prescribed: at the
           wall node the first derivative is the datum and the second the ghost-node row
           2 (u_1 - u_0) / h^2 + 2 q / h, the stencil generator's Hermite row; order 2).
           Their data are callables of the position in a grid_boundary_data, apart from
           the field; set_dirichlet_values writes the walls; grid_derivative and the EGA
           grid operators take the data. The staggered placement and the Maxwell steps
           refuse the two (a conducting wall is the condition of Maxwell's equations). New
           header ga_usr_poisson.hpp: grid_poisson_solve and grid_poisson_solver solve
           laplacian(u) - kappa u = rho (kappa >= 0) on 1D, 2D and 3D grids with
           dirichlet, neumann, periodic and conducting ends -- a conducting wall is per
           component a homogeneous dirichlet or neumann one -- by conjugate gradients in
           the inner product weighted by 1/2 per neumann or conducting wall, in which the
           rows are symmetric; without a dirichlet node and with kappa = 0 the condition
           for a solution is the discrete Gauss law, and the incompatible part is removed
           and reported. Everything the boundary conditions need is set up once (the rows,
           the interior runs, each boundary node's stencil, the weights); per iteration the
           solver costs what a hand-written classical CG of the same rows costs, 0.97 -
           1.01x on grids from 65^2 / 33^3 up (ga_bench_poisson_grid). Gated: the 1D
           tridiagonal recipes to rounding, order 2.000 on manufactured solutions in 1D,
           2D and 3D, the center of a square with one side held at V0 at exactly V0 / 4,
           the flux of E = -nabla phi through a box equal to the grid charge, an open
           domain through the free-space potential as dirichlet data (order 2) or walls
           far away (an error of about the potential at the walls), the symmetry in the
           weighted inner product and not in the plain one; ten mutants refused. Python
           binds the new enum values and grid_side.

- 2026/12: orders 4 and 6 at the walls of a grid, by the derivatives that are known
           there. grid_poisson_solve and grid_poisson_solver take order 2, 4 or 6: the
           centered difference at every unknown, its samples past a wall taken from the
           field's image and completed by the derivatives on the wall -- the datum, and
           further ones from the equation itself, which gives d_n^2 u = rho + (kappa - L)
           g on a dirichlet wall and d_n^3 u = d_n rho + (kappa - L) q on a neumann one, L
           the Laplacian along the wall, and so on in steps of two. Each known derivative
           is worth two orders. They are data and go to the right-hand side, so the matrix
           stays the plain image: symmetric with the same weights at every order, solved
           by the same conjugate gradients. Above order 2 the source is read on the
           dirichlet walls as well, and an axis needs order + 2 nodes. grid_derivative and
           the EGA grid operators take a neumann end at every even order now, the datum in
           the place of one value in each row near the end, with errors there 12 - 30
           times below those of the closure on values alone (h = 1/64). On one smooth
           problem in the cube with mixed walls: 5.3e-6 in 3.3 s at order 2 on 129^3,
           1.9e-7 in 21 ms at order 4 and 1.6e-10 in 35 ms at order 6 on 33^3. The solver
           at order 2 gives the same fields as before, to rounding, and its iteration is
           up to a fifth faster (one list of runs in storage order, the dot products
           summed run by run); its setup and set_dirichlet_values visit the walls only,
           not the whole grid. ga_bench_poisson_grid: orders 4 and 6, what the order buys,
           and a classical code whose sums are taken line by line as well -- against it
           1.0 - 1.1x at order 2 and 1.02 - 1.5x at orders 4 and 6, from 65^2 / 33^3 up.
           Gated: both orders in 1D, 2D and 3D on every kind of wall, with kappa and with
           data that vary along the walls; the symmetry at every order; the discrete Gauss
           law with the end corrections of the trapezoid rule; the limit of the method, a
           corner that is not smooth (order 4 at orders 4 and 6); 21 mutants refused.

- 2026/12: silent wrong answers on grids removed, and limits stated. (1) A field derived
           from one with neumann ends has bounded ends there: grid_derivative with d = 1,
           nabla, nabla_dot and nabla_wdg returned the operand's kinds, so a second
           operator took the normal derivative of the gradient as prescribed zero, and the
           divergence of a gradient was wrong on the wall at every spacing; laplacian
           keeps the kinds. (2) stencil_t, and with it make_scheme and make_quadrature,
           refuses points that determine no stencil (f at two points and f' at their
           midpoint), which returned weights of 1e18 and a plausible order; told by the
           cancellation in the equation whose terms sum to 1, below 1e9 on 57000 random
           sound sets and above 2e12 on 120000 singular ones. (3) grid_solve_options holds
           the order first: {4} is order 4 and no longer kappa = 4 at order 2. (4)
           grid_solve_report: the residual is that of the solution returned, not the
           iteration's running one (3e-12 against 2e-13 on 129^2 nodes), and the
           incompatibility of a singular problem relates the removed part to the totals of
           |rho| and |q|, so it no longer falls with the spacing when the data contradict
           the condition. (5) grid_poisson_solve refuses data on a periodic or a
           conducting end and a right-hand side that is not finite. (6) The header states
           the limit of a diffusion step above order 2, D dt >= h^2: at order 6 much
           shorter steps grow without bound at a neumann wall. Outputs on the other kinds
           of end are bit-identical. New gates for each, for the orders beside corners
           (order 2 for the largest error where data and equation disagree, 1 where a flux
           contradicts a held side) and for flux and charge at orders 4 and 6; twelve
           mutants refused.

- 2026/12: the Poisson solver's order 6 in 3D is as fast with GCC as with clang. GCC
           compares the addresses a loop reads with those it writes before it vectorizes
           it, at most 15 times; with every offset known at run time only, the 19 samples
           of that stencil are too many, and the sweep ran node by node, at 2.05x a
           hand-written solver on 97^3 and 2.3x on 33^3. The neighbours along axis 0 are 1,
           2 and 3 entries away, and the sweep now says so; the rows near the walls are
           summed in blocks of eight nodes at order 6, in an array that nothing read can
           overlap. Now 1.24x and 1.53x (GCC 16.2, Apple M5 Pro); clang 2 - 9 % faster at
           orders 2 and 4, nothing slower. The fields are bit-identical with clang, and
           with GCC to rounding (3e-15), which fuses the new loops differently. Also: a
           condition on a template parameter in grid_field's constructor, which MSVC
           refuses under /WX (C4127), is an if constexpr.
- 2026/12: qp_ls_solve stops where its objective is met. At an x that meets every row of
           A x = b to the rounding of the row's own terms nothing is left to gain, a
           least-squares objective cannot fall below zero; the iteration went on from
           there, on a gradient that was rounding noise, releasing and blocking rows
           without end, and ran into any iteration cap (two recorded instances, 13 and 29
           variables, now gated in ga_stencil_test). Solves that converged before return
           the same point; one gated instance needs 2 iterations in the place of 5.
- 2026/12: ga_lua's bindings in one file per subject (ga_lua/src/ga_lua_*.cpp: the types of
           each algebra, the functions by topic, constants, forwarders, geodesics,
           magnetostatics, electrodynamics). In one header they were one translation unit
           and the slowest step of a full build: 329 s and 17 GB of memory with GCC 16; now
           the largest file takes 61 s and 3.5 GB and they compile side by side. The code
           moved verbatim; every registered name and every script's output is the same. The
           helper scripts in ga_lua/utilities read and edit the files as a set.
- 2026/12: qp_ls_solve reports whether its stop is certified (certified_out, optional).
           The anti-cycling rule pins a row that came back at zero step, and the test
           that every active row pushes the right way passes a pinned row over; a stop
           that passes over a negative multiplier is not proven optimal, and was returned
           without a word. It is still returned, and now says so. One recorded instance
           is gated in ga_stencil_test. The cause, the pins at a degenerate vertex, is
           not repaired.
- 2026/12: a motor as a homogeneous matrix, and the polar decomposition.
           motion_matrix(M) is the matrix of move3dp / move2dp on the column vector of a
           point, [R t; 0 1], 4 x 4 in pga3dp and 3 x 3 in pga2dp, M unitized first;
           get_motor_from_matrix(m, tol) is its inverse: a bottom row (0, 0, 0, s) is
           divided by s, and the motor comes back with its pseudoscalar component not
           negative (ga_usr_frames.hpp). The matrix moves points; a plane's components
           move with T^-T, a line needs the 6 x 6 adjoint. ega3d gains
           polar_decomposition(A, tol) -> {R, S}, A x = rotate(S x, R) with S symmetric
           and positive semidefinite: R is fit_rotor's eigenvector for the pairs
           (e_k, A e_k), exact at a half turn and at rank two, where A (A^T A)^(-1/2)
           returns NaN; det A < 0 and a rank below two are refused. fit_rotor's
           eigenproblem moved into detail::ega3d_fit_rotor, its outputs bit-identical.
           ega2d gains ega3d's get_rotor_from_matrix(m, tol) and rotation_matrix(R) on
           2 x 2 matrices, the rotor from 2 + f1 e1 + f2 e2 = 4 c0 R or its companion
           for the half turn (-e12 at m = -1), and polar_decomposition(A, tol), whose R
           turns by atan2(a10 - a01, a00 + a11) and is unique for every A != 0 with
           det A >= 0, rank one included, so only det A < 0 and A = 0 are refused.
           The half angle is detail::ega2d_turn_rotor, which the pga2dp
           get_motor_from_matrix now uses too, its outputs bit-identical.
           Gated in both algebras, each check seen to fail under a mutant; bound to
           Python and Lua.
- 2026/12: the boundary term of the fundamental theorem of calculus on a box of grid
           nodes. ega3d and ega2d gain grid_surface_integral(f, lo, hi, order = 2) ->
           MVec3d / MVec2d, the integral of n f |dA| over the faces (in 2D the sides) of
           the box lo .. hi, n the outward unit normal on the LEFT of f by the geometric
           product, for a field of any type grid nabla takes, each face by
           grid_integral's rule of the given order at its own nodes. With
           grid_integral(nabla(f, order)) it is the discrete statement of
           int_V nabla f dV = oint n f |dA| (Hestenes & Sobczyk (7-3.11)); its scalar
           part is grid_flux's outflow, grid_flux(E) == I gr0(grid_surface_integral(E))
           in both algebras, its bivector part (in 2D the pseudoscalar part) the
           integral of n ^ E. Only node values are read: the grid's boundary kinds do not
           enter, a periodic axis may run across its period. Refused like grid_flux: an
           empty box, an odd order or one below 2, too few nodes, a node past a bounded
           axis. No staggered overload, and no Cauchy integral (its kernel stands left of
           n). grid_flux and the new function share a face visitor,
           detail::grid_box_faces (ga_usr_grid.hpp); grid_flux's results are
           bit-identical to before, with and without fused multiply-add. Gated: the
           theorem on the unit cube and square against the closed form at orders 2, 4,
           6, the errors falling at the order (3D 1.97 / 3.91 / 5.62, 2D 1.98 / 3.96 /
           5.87), where n on the right of f misses it by 3.7; grid_flux against the
           scalar part (exact); linear fields of every grade; a box across the periodic
           axis bit for bit against the unrolled grid and the theorem across the seam;
           the refusals. Three mutants refused: n on the right, the inward normal, a face
           dropped.
- 2026/12: small oscillations of a dynamic system, and the generalized symmetric
           eigenproblem. ga_solver.hpp gains generalized_sym_eigen(K, M, n, max_sweeps =
           50) -> {lambda, V}: K v = lambda M v for K and M symmetric, M positive
           definite, through the Cholesky factor M = L L^T (detail::cholesky, new) and
           sym_eigen on L^-1 K L^-T, LAPACK dsygv's route; lambda ascending, V
           M-orthonormal (V^T M V = Id). Refused with Solver_error: sizes, either matrix
           not symmetric (sym_eigen's test), M not positive definite (a pivot at or below
           n eps max_i M_ii), no convergence. The existing solvers are byte-identical.
           pga2dp and pga3dp gain linearize(sys, options) -> linearization{2,3}dp {n,
           q_dd0, M, D, G, K, N}, the equation M dq'' + (D + G) dq' + (K + N) dq = 0
           about the system's state: central differences of inverse_dynamics(q_dd0) -
           joint_torques() over every dof coordinate and its rate (step 1e-6, per
           coordinate in linearize_options{2,3}dp, defaulted), so gravity, springs,
           stops, grounded springs, force laws and the extra_wrenches() seam all
           enter; a motor joint
           perturbed in the integrator's chart M0 (x) rexp(1/2 h S_k); M =
           mass_bias().first, which keeps the inertia of driven joints that
           mass_matrix() leaves out. modal_analysis(sys, options) -> modes{2,3}dp
           {omega_sq ascending and signed, M-orthonormal shapes, M, K, q_dd0,
           asymmetry}: the undamped modes K phi = omega^2 M phi. Refused: a dof
           coordinate that moves, a state whose skew part N exceeds 1e-6 of K (not an
           equilibrium; with one degree of freedom N vanishes and q_dd0 is the check), a
           coordinate within the step of its range. The system is handed back bit for
           bit, also when a force law throws inside the analysis; loop closures are not
           seen. Gated: seeded pencils of sizes 1-8 to 1.3e-14, a double eigenvalue, a
           spread of 1e8 (a stiff and a soft spring: the soft mode exact), float, each
           refusal; a spring-mass chain fixed at one end and at both (Hestenes NFCM
           (6-3.17)-(6-3.40)) to 1.6e-15 and 4.3e-11; NFCM's double pendulum (exercise
           6-4.1) to 1.7e-13 of its closed form, K against the Hessian of
           potential_energy() to 4.2e-8, the slow mode back after one period to the
           amplitude squared; the stiffness converging as h^2; a ball-jointed pendulum
           equal to its three-revolute twin, with and without a grounded spring; a
           gimbal around a driven rotor (G = J Omega, mass_matrix() zero there); a bead
           on a spinning rod (k - m Omega^2, 2 m Omega); a free body on grounded springs;
           the state compared byte for byte. Six mutants refused: mass_matrix() for M,
           the eigenvalues of K alone, K's sign flipped, the motor perturbed on the
           left, a state off equilibrium accepted, the acceleration twists not restored.
           Python binds generalized_sym_eigen; linearize, modal_analysis and their
           structs stay C++, as the systems do.
- 2026/12: a small rotation is a small number, not none: the exponentials keep a small
           generator, in float as in double, and the ega3d logarithm gives it back.
           ega3d exp(B) returned the identity for |B| <= 5 machine epsilons (in float
           6.0e-7: a gyroscope step of 1e-7 rad was lost) and now returns 1 + B there, the
           Taylor series of cos and sinc cut after their constant terms, exact to rounding
           while |B| < sqrt(eps/2) (1.1e-8 in double, 2.4e-4 in float); exp(B, theta) did
           the same for a small theta or a small plane (only a zero angle or a zero
           bivector is the identity now). ega3d log had the mirror defect and read the
           zero generator below that size; it now returns gr2(R) / gr0(R) there, the
           series of atan(x) / x, exact for x^2 < 3 eps / 4, and sqrt follows. ega2d
           exp(pscalar) took its angle through a square that underflows in float below
           1.1e-19; the general exp of ega2d and sta4ds exp dropped the linear term of the
           series from the scalar part, up to five units of the last place below 1, for a
           generator up to 3.3e-8 in double and 7.7e-4 in float; cga3dc get_translation
           returned the identity for a displacement below machine epsilon. Every switch
           stays where the closed form always stopped, so no result for a larger
           generator changes. Left as they are, measured: two terms of second order in
           the generator, the scalar part of a pga3dp screw motor (dropped where the
           product of the generator's two parts is below eps) and the pseudoscalar part of
           a non-simple sta4ds exp (dropped where B ^ B is below 5 eps), each at most 5
           machine epsilons; the motion they perform and log(exp(B)) are the same to
           rounding. Gated in the contract tests ("... keeps a small bivector / motion in
           float and double", one per algebra family touched) at magnitudes 1e-3 to
           1e-20, to 4 units of the last place, in the double, float and no-FMA builds,
           both directions (log(exp(B)) == B and exp(log(R)) == R for a versor built by
           get_rotor, get_rotation or get_translation); each falsified by the old code.
           The PGA logarithms had the same defect -- pga2dp and pga3dp rlog() and
           pose3dp_from_motor() read every rotation below 5 machine epsilons as none, so a
           float build lost a rotation below 6.0e-7 rad on the way back -- and keep it now
           down to an ABSOLUTE threshold, detail::rotation_floor = 5 machine epsilons of
           double (1.1e-15 rad), in every precision. Below it a rotation is
           indistinguishable from the rounding of a double-precision motor and reads as
           none, as it always did in double: keeping it would hand a closed loop the
           rounding noise a composed motor carries (about 1e-17 rad), and the loop
           amplifies the last bit. Since the old switch in double was this same number,
           no double result changes. In float, from the threshold up to 6.0e-7, rlog()
           returns gr2(M) as the generator (pga3dp; pga2dp keeps the angle and the
           vector part as they stand), the series of phi / sin(phi) cut after its
           constant, and pose3dp_from_motor() scales the weight by 2 / c, the series of
           atan(x) / x; rlog_continued() gives a rotation below the threshold no pivot,
           as before. Gated in "pga2dp / pga3dp: rlog keeps a small rotation in float
           and double": both round trips at 1e-3 down to 2e-15 to 4 units of the last
           place for rotations, translations and screws built by get_motor() and for
           generators through rexp(), none below the threshold (5e-16 to 1e-20), and a
           translation kept at any size; it runs in the float build and fails there with
           the old logarithms.
- 2026/12: dop853_integrator, the Dormand-Prince 8(5,3) method with step control
           (Hairer's dop853.f), beside rk4_integrator and abm2_adaptive_integrator and
           with abm2_adaptive_integrator's interface: step(f, u, t, dt, atol, rtol) takes
           one accepted step, integrate() lands on t_end exactly, step_fixed() takes one
           step of a given length and can report the error norm it would have had. atol
           is a scalar or one value per component. Beyond dop853.f: the update and the
           time are summed with Kahan's compensation -- an increment that repeats rounds
           the same way every step, so u' = 0.1 summed plainly over 1e5 steps is 7.7e-10
           off, compensated exact -- and the first stage is reused only while the state is
           the one the last step left. The tableau, detail/ga_dop853_tableau.hpp, carries
           dop853.f's 30-digit values, copied by script from SciPy (BSD-3-Clause);
           ga_test/utilities/check_dop853_tableau.py checks them against all 200 order
           conditions up to order 8 and the two estimators' conditions, in exact
           arithmetic. Gated in ga_integrator_test: order 8 with fixed steps (236-248x
           per halving on a circular orbit), the error norm's h^8, the stage times (a
           coupled non-autonomous equation sees a single wrong one), the error against the
           tolerance, 16x fewer evaluations than RK4 on a Kepler orbit for a smaller
           error, the compensated update, the reuse after a change of the state, the
           refusals; each gate seen to fail under a mutant. Instantiated in the float
           header check; not bound to Python or Lua.
- 2026/12: satellite orbits on the earth's frames, ga_usr_orbits.hpp (in ga_pga.hpp).
           Kepler elements both ways: state_from_elements turns the perifocal state by
           one rotor (raan, i, argp composed); elements_from_state reads them from the
           angular momentum bivector L = x ^ v, the eccentricity vector (v << L)/gm - x_hat
           and the node e3 << L, with the conventional fall-backs for circular and
           equatorial orbits. The earth's rotation as a rotor (ecef_rotor; the ECEF
           velocity v - cmt(x, Omega)), earth_rotation_angle from a UT1 Julian date (IERS
           2010), subsatellite_point and look_angles from a station's ENU frame, and
           j2_acceleration. ks_propagator integrates the Kustaanheimo-Stiefel spinor
           (ks_from_state with the split start at -e1, ks_to_state) with Stiefel and
           Scheifele's time element by dop853_integrator, and lands on requested times by
           Newton's method on the last step. ECI is the epoch's ECEF turned by the rotation
           angle: no precession, nutation or polar motion; bound orbits only. Gated in
           ga_appl3dp_test (suite "PGA3DP: satellite orbits", 7 cases / 159 assertions):
           the spinor and back, Kepler's motion over 100 revolutions of five orbits (1 mm
           to 9.5 cm at rtol 1e-12, the error falling 1000x with the tolerance), J2's
           drift of the node and the perigee within 1 % of the first-order rates and the
           critical inclination, the propagator against Newton's equations with J2 (2.4e-5
           m and 3.2 cm after 10 revolutions), the earth's rotation, the elements both
           ways and their fall-backs, a Molniya ground track and a station's look angles
           against a computation in the meridian plane; each gate seen to fail under a
           mutant. Python binds the free functions, the four structs and the constants
           (ga_py/tests/test_orbits.py); ks_propagator, a stateful class, is not bound,
           as the dynamic systems are not. Not bound to Lua.
- 2026/12: ga_usr_linear_maps.hpp (in ga_pga.hpp): linear maps of a vector space carried
           to every grade, LinearMap3dp (4 x 4, projective and affine maps of points,
           lines and planes), LinearMap2dp (3 x 3, the plane's homographies) and
           LinearMap3d (ega3d), each built from a matrix, the images of the basis vectors
           or a motor / rotor. The images of the basis blades are wedges of the images of
           the basis vectors, prepared once (the exomorphism, f(a ^ b) = f(a) ^ f(b));
           apply(f, X) at every grade, compose, transpose, adjugate and inverse. The
           inverse is the transpose's exomorphism between complements, f^-1(X) =
           l_cmpl(f^T(r_cmpl X)) / det f, so it exists in PGA's degenerate metric, and its
           numerator for a singular map (the adjugate); both build every grade by that
           formula, since wedging the inverse's columns loses about one factor of the
           condition number per grade (a plane's round trip over 2000 random 4 x 4 maps:
           5.0e-10 by wedges, 1.7e-13 by the formula). inverse refuses a singular map
           against Hadamard's bound, not a small one. grade_matrix<k>(f), and a motor's
           line_matrix(M) (6 x 6) and plane_matrix(M) (4 x 4, the inverse transpose)
           beside motion_matrix. Gated in ga_pga_test (suite "linear maps", 4 cases, and
           one preconditions case): the extension law at every grade pair, the
           determinant against elimination, composition, the adjugate and the inverse, an
           ill-conditioned map's plane round trip against the wedged construction, a
           singular map's adjugate onto its null space, a motor's map against move3dp /
           move2dp and a rotor's against rotate; each gate seen to fail under a mutant.
           Not yet bound to Python or Lua.
- 2026/12: Camera3dp in ga_usr_linear_maps.hpp: a pinhole camera as the 3 x 4 map from
           pga3dp onto the image's pga2dp, built from a camera matrix or from a pose motor
           and the intrinsics (fx, fy, cx, cy, skew; it looks along its frame's +z). An
           image point (x, y, w) is the pixel (x/w, y/w), w the depth. project() is the
           map's exomorphism: points, lines (the join of their points' images) and planes
           (an area, zero through the center). The back-projections are the transpose's
           exomorphism between complements, one formula for the center, the ray of an image
           point and the plane of an image line, with no pseudo-inverse. The matrix's sign
           is normalized so that its left 3 x 3 block has a positive determinant: a point
           in front has a positive image weight, the center a positive weight, a ray points
           from the center into the scene, the plane of wdg(x1, x2) is oriented as
           wdg(center, X1, X2). Gated in ga_pga_test (suite "linear maps", 3 cases, and a
           preconditions case): pixels against the classical projection with skew, the
           exomorphism of a general camera, the center against the cofactor null vector and
           the camera's position, the incidences of rays and planes, the orientation and a
           negated matrix; each gate seen to fail under a mutant.
- 2026/12: the linear maps and the camera in Python: the classes linear_map3dp,
           linear_map2dp, camera3dp (ga_py.pga) and linear_map3d (ga_py.ega) hand-bound in
           ga_py/src/bindings_linear_maps.cpp (constructors, bounds-checked accessors,
           grade_matrix(f, k)); their names registered as hand-bound in emit_nanobind.py,
           so apply, compose, transpose, adjugate, inverse, project, center,
           back_project, line_matrix and plane_matrix are generated. fmt formatters for
           the four types (detail/fmt/ga_fmt_linear_maps.hpp): a map prints as its
           matrix of rows, the spec forwarded to every entry; gated in the PGA
           formatting suite. ga_py/tests/test_linear_maps.py (7 tests) checks the
           surface against numpy and closed forms. Not bound to Lua (listed in the
           ga_lua utilities README with the orbit records as decided skips).
- 2026/12: ga_test/utilities/bench_linear_maps.cpp (target ga_bench_linear_maps, on
           demand): what the linear maps and the camera cost against hand-written matrix
           code given the same precomputed matrices -- per point, line and plane for a
           general map; for a rigid motion against R p + t w, the structured line and
           plane forms and move3dp; the camera's projections and back-projections; and
           the setup of a map, its inverse (written plainly and by the compound
           identities) and a camera. Every pair's results agree before anything is
           timed, and a null control repeats the classical kernel.
- 2026/12: the linear maps at the cost of matrix code, as measured by that bench (Apple
           M5, clang): apply, project and back_project sum each component in ONE
           expression (written with the types' operators, the sum went through inlined
           calls, which clang's default does not fuse into multiply-adds: 1.55 times the
           matrix product, now level); transpose transposes the images of every grade
           (the compound matrices of A^T are those of A transposed), so adjugate and
           inverse form no new product (the inverse 62 -> 17 ns); the constructors build
           the plane images and the determinant from the line images (a map 26 -> 20 ns,
           a camera 30 -> 23 ns). Results change by rounding only; the gates are
           unchanged, and each new sign was seen to fail them when flipped.
- 2026/12: the mass properties of a closed triangle mesh in ga_pga3dp_ops_mechanics.hpp:
           get_mesh_inertia(vertices, triangles, density) returns the volume, the mass,
           the centre as a point and the inertia map about it in the mesh's axes
           (mesh_mass_properties3dp); make_body_from_mesh builds the body3dp. Every
           triangle spans a signed tetrahedron with the vertex centroid, its volume the
           wedge a ^ b ^ c / 6 of the edge vectors, its second moment in closed form;
           the tetrahedra of triangles facing away cancel what the others cover, so a
           non-convex body and a cavity come out right. The mesh must be closed and
           consistently oriented: a directed edge without its reverse, or one used twice,
           is refused with the edge named, as is a volume that is not positive. The
           vertex centroid as reference point keeps a mesh far from the origin at the
           rounding of its own coordinates (1e6 away: 1e-11; summed about the origin the
           result is noise). Gated in ga_appl3dp_test (suite "PGA3DP: mass properties of
           a closed mesh", 5 cases): polyhedra and a cavity against closed forms, the
           tetrahedra against Routh's equimomental point masses summed as point inertia
           maps, convergence of order two to the sphere and the cylinder, a mesh moved
           1e3 and 1e6 away; the refusals in its preconditions suite.
- 2026/12: move_inertia(I, M) and principal_axes(I) in ga_pga3dp_ops_mechanics.hpp.
           move_inertia is the inertia map of a body moved by a motor, the sandwich on
           the map's argument and on its value, both lines (L I L^-1 with L the line
           matrix): for a point mass it is the moved point mass, a translation is the
           whole parallel-axis shift with the coupling blocks, and maps moved into one
           frame add. principal_axes returns the motor of the principal frame about the
           map's origin and the three moments (principal_axes3dp): of the eigenvectors'
           48 orderings and signs the frame that turns the map's axes the least (the
           largest trace, always right-handed), so a principal body gets the identity;
           move_inertia(I, rrev(motor)) is then diagonal. Gated in the mass-properties
           suite (3 cases): a point mass and a composition of motions, the translation
           done by hand, a mesh moved by four motors (a half turn included) with its
           centre and its map about the origin, the L-bracket's principal axes at 45
           degrees with the moments 67/30, 35/6 and 217/30, a box already principal, and
           a box turned through 24 angles, each frame the least turn of the box's 24
           principal frames and never more than 62.8 degrees.
- 2026/12: ga_test/utilities/bench_mesh_mass_properties.cpp (target
           ga_bench_mesh_mass_properties, on demand): get_mesh_inertia against Eberly's
           divergence-theorem formula on icospheres of 320 to 81920 triangles, the
           baseline with the mesh moved to its vertex centroid as the library does,
           every arm's result agreeing before it is timed. Measured (Apple M5, clang):
           the sum over the signed tetrahedra 0.84 of the baseline's time, the library's
           whole call 2.25, of which the mesh check is 1.45 -- linear in the mesh. The
           first form of the check (all edges sorted, a binary search for every edge's
           partner) cost up to 20 times the baseline and grew with the mesh; it now
           buckets the edges by their lower vertex and pairs them within the bucket,
           with the same refusals and messages.
- 2026/12: the mass properties in Python: get_mesh_inertia and make_body_from_mesh
           hand-bound in ga_py/src/bindings_mechanics.cpp, the mesh as NumPy arrays
           (vertices (n, 3) of floats, triangles (m, 3) of integers; other dtypes and
           layouts converted on the way in, a negative index refused like one without a
           vertex); the records mesh_mass_properties3dp and principal_axes3dp and the
           functions move_inertia and principal_axes generated. fmt formatters for both
           records (detail/fmt/ga_fmt_mechanics.hpp), pinned in the 3D formatting suite.
           ga_py/tests/test_mass_properties.py (7 tests): the L-bracket against its closed
           form, a tetrahedron against numpy's determinant and NFCM's second moment, the
           dtype conversion, the body, the principal axes, a moved point mass, the
           refusals. Not bound to Lua (listed with the dynamics skips in the ga_lua
           utilities README).
- 2026/12: a restitution of the normal velocity alone. closed_loop_system{2,3}dp gains
           impact(e_rows), a restitution per active row (equal entries are impact(e), to
           the bit), impact_to(target), the impact onto prescribed row velocities
           (G q-dot+ = target), and constraint_rates(), the rows' velocities G q-dot.
           ground_contact{2,3}dp: a contact's spec::restitution (0 to 1, refused outside):
           at touchdown its point returns e times its normal velocity and sticks along
           the ground (impact_to with -e (n . v) n on its rows), and it leaves the ground
           at once, recorded as a lift-off at the touchdown's time; a rebound not above
           bounce_threshold() (1 cm/s, set_bounce_threshold) is plastic and stays, so a
           ball's bounces end instead of becoming infinitely many in a finite time.
           Without a restitution a touchdown is impact(0) as before (a consumer's whole
           test output compared byte for byte). Gated: a ball (2/5 m a^2) and a disc
           (1/2 m a^2) land obliquely on a floor and on a 30 degree slope and leave at
           5/7 and 2/3 of their tangential speed, e times their normal speed, their
           contact point at rest along the ground; a slow landing stays; a ball dropped
           under gravity lands eleven times, its impulses falling by e; the refusals with
           their messages.
- 2026/12: Coulomb friction for a point contact in 3D, sticking exactly. The closed-loop
           layer gains a fourth constraint kind, on_plane: a point of frame a on the
           plane through anchor b perpendicular to frame b's z axis (1 row; the
           Jacobian and the acceleration bias include the plane turning with frame b).
           set_loop_friction(c, mu) adds Coulomb friction against the sliding velocity
           (slip_velocity(c)); the force follows the normal multiplier, so that solve is
           not symmetric: q-ddot = M^-1 (tau - W^T lambda), (G M^-1 W^T) lambda = ...,
           and a sliding row whose pivot is not positive is refused (Painleve's
           paradox). ground_contact3dp: spec::mu and spec::mu_static (infinite by
           default: a contact sticks as before). A contact with friction sticks on its
           pin while its reaction stays in the cone |f_t| <= mu_static f_n, slides on an
           on_plane row once it leaves it, and sticks again when the sliding stops; both
           switches are events located by bisection, recorded with the new
           contact_event3dp (touchdown, lift_off, slip, stick) in the event's `kind`. A
           slip that may end within an interval has its direction held there, since a
           direction read from a velocity passing zero flips inside RK4's stages and the
           slip never crosses zero. Without friction nothing changes (a consumer's whole
           test output compared byte for byte). Gated: the row's velocity against a
           central difference of its residual (3e-12), a frictionless point gliding on a
           second free body (momentum kept, energy to fourth order), a slope at g (sin th
           - mu cos th) to 1e-12; a point mass at rest on a 20 degree slope with mu = 0.5
           stays to the bit, with mu = 0.3 slides at that rate at four headings,
           launched on a level floor sticks at v0/(mu g) to 1e-9 s, under a force k t
           slips at mu_s m g / k and sticks again after the force ends, at the closed
           forms; Painleve's rod bracketed at 4/3 +- 0.01; refusals with their messages.
           Python: contact_event3dp and the new enum value bound; Lua: on_plane added,
           contact_event3dp a decided skip (the contact layer is not bound).
- 2026/12: angle() accurate at every angle, in every algebra: atan2 of the sine and the
           cosine (the wedge or the commutator, the lines' regressive commutator, the
           planes' meet) in the place of the arc cosine of the cosine alone, which lost
           digits near 0 and pi and returned 0 for every angle below about 1e-8; ega2d's
           signed angle, which took the arc sine, near +-pi/2; sta4ds rapidity() from the
           hyperbolic sine, near 0. Same ranges, same refusals. fit_motor() refuses points
           on one line, or coincident ones, in its own words. jacobian(f, joints) returns
           every screw of a listed joint: of a joint with several degrees of freedom it
           returned the first alone, without a message; one column per joint, as before,
           where each has one.
- 2026/12: qp_ls_solve no longer stops short of the optimum, or creeps, on rows that are
           dependent up to the rounding of their data. The working set's rank is judged at
           `tol` (default 1e-10), like the equalities'; it was judged at 1e-12 whatever
           `tol` was, so the two faces of a limit without room, or a row the equalities
           already fix, counted as a direction of their own. A recorded instance that took
           93369 iterations to |A x - b| = 139 reaches 0 in 7; of a consumer's 10 million
           solves 9 end at a stop that is not proven, 119 before, each of the 9 optimal to
           rounding by an independent check. The cost per solve is unchanged. `tol` now says
           how exact the data is: a vertex that exists only below it is not resolved, a row
           may be left violated by a few `tol` of the size of x, and a caller with better
           data passes a smaller one. certified_out looks for other multipliers, by a
           non-negative least squares over all tight rows, where the working set's prove
           nothing; false means that none were found. Gated in ga_stencil_test by the
           instance and by 600 seeded programs against their exact counterparts.
- 2026/12: a ball and a wheel rolling and sliding on a plane in 3D. The closed-loop
           layer gains three constraint kinds for a round body on a FIXED plane (a plane
           on a degree of freedom or a driven joint is refused), its radius in `length`:
           rolling_ball and rolling_wheel hold the material velocity at the lowest point
           C at zero (3 rows; a ball's C = P - a n, a wheel's P + a d with d the unit
           rejection of -n from its axis, frame a's z axis; only C's height enters the
           residual), wheel_on_plane keeps a sliding wheel's C on the plane (1 row, with
           friction); the rows' rate carries omega x (C-dot - V(C)), the contact point
           moving over the body. on_plane takes an offset: a sliding ball's centre at its
           radius above the plane. slip_rate(c) is the slip's tangential rate.
           ground_contact3dp: contact kinds ball and wheel with spec::radius; such a
           contact touches at its lowest point, rolls while it sticks and slides with the
           friction at that point, which turns the body until the slip ends; set_kind
           refuses them, and friction on a flat contact is refused. Gated: a ball and a
           disc wheel roll down a 20 degree slope at 5/7 and 2/3 g sin th (RK4's order
           seen), a ball rolls and spins on a level floor with its velocity and energy
           kept to 1e-10, a leaning wheel rolls and turns with its energy error falling
           with the fifth power of the step, its normal row against a central difference
           (6.5e-11); through the contact layer a ball launched at v0 rolls from
           2 v0 / (7 mu g) at 5/7 v0 and a wheel from v0 / (3 mu g) at 2/3 v0 (to 1e-9 s,
           the speed by RK4's order), with backspin -3 v0 / a a ball rolls back at
           -v0 / 7, on the slope a ball rolls from rest with the friction 2/7 m g sin th
           when mu >= 2/7 tan th and slides otherwise, a ball landing with v0 along a
           rough floor rolls on at 5/7 v0 (with restitution 0.5 it leaves at that speed),
           a leaning wheel rolls on as in the closed-loop gate; refusals with their
           messages. Lua: the new kinds added.
- 2026/12: ga_test/utilities/bench_contact_friction.cpp (target
           ga_bench_contact_friction, on demand): what a sliding and a rolling contact
           cost per step against a pinned one, for a ball and a disc wheel on a level
           floor, each state held for the whole trial and checked before anything is
           timed -- on the closed-loop layer alone (the rows) and through
           ground_contact3dp (the rows and the event tests). Measured (Apple M5, clang,
           dt 1 ms): closed-loop layer, against a pin (7.3 us), rolling 1.11 (ball) and
           1.13 (wheel), sliding with friction 1.26 and 1.33, sliding without friction
           0.90, a free body 0.66; contact layer, against a pin contact (8.9 us), rolling
           1.21 and 1.24, rolling with a friction coefficient 1.57 and 1.61, sticking
           with friction 1.43, sliding 2.19 and 2.33. The contact layer's surplus with
           friction is repeated solves at one state: the cone test, the lift-off rule and
           the next step's cone test each solve again (a sliding contact also for its
           held direction), about 1.9 us each.
- 2026/12: the joint builders of dynamic_system{2,3}dp (add_revolute_body,
           add_prismatic_body; 3D also helical, cylindrical, spherical, planar) refuse a
           pivot that is not a unitized point and an axis, direction or normal that is not
           a unit direction, with std::invalid_argument and before anything is added. The
           joint's screw is linear in both, so until now pivot and axis exchanged, or a
           pivot of weight -1, reversed the joint, an axis of length 2 doubled every
           angle and a pivot of weight 0 made a hinge a slider, all without a message.
           What passes (to eps_congruent) is used as given: a consumer's results are
           unchanged to the bit. closed_loop_system{2,3}dp builds through the same calls;
           ga_py.systems refuses alike (ValueError). An axis given to a few digits
           (0.7071, 0.7071, 0) is refused too: bulk_normalize() it.
- 2026/12: grid_poisson_solve's message about a solve that did not converge is written
           with fmt; it followed the program's locale (1,2e-03 under a German one).
- 2026/12: ground_contact3dp::step solves the contact forces fewer times per step with
           friction, with identical results: the start of an interval solves only when
           a sticking contact's cone test needs it, sharing that solve with a sliding
           contact's held-direction test; the end solves only for a sticking contact, and
           the lift-off rule reads that solve's multipliers when the state and the
           friction configuration are unchanged (no slip held in the interval, no search
           re-stepped). The start of a step still solves anew: a caller may change a
           force between two steps without moving the state. Proven by a consumer's
           whole test output and by every friction path through the layer compared bit
           for bit, the stored accelerations included. Measured with
           ga_bench_contact_friction against the previous library, interleaved (Apple
           M5, clang): sticking with friction 12.6-13.2 -> 11.0-11.1 us per step,
           rolling with friction 13.7-14.4 -> 12.1, sliding 19.1-19.8 -> 15.0-15.1 (a
           wheel 20.1-21.0 -> 15.7-15.9); against a pin contact, sliding 1.65 instead
           of 2.14, sticking with friction 1.22 instead of 1.43.
- 2026/12: deg2dms() and rad2dms() write, and dms2deg(), dms2rad() and to_geo_pos() read,
           a decimal point in every locale. They went through snprintf and strtod, which
           follow the program's locale: with a decimal comma (a Qt program on a German
           system switches it on by itself) deg2dms() wrote 52°30'59,4"N, and dms2deg()
           refused 52°30'59.4"N, 13.4E and -33.8688. Now fmt::format and std::from_chars.
           Without such a locale every string and every parsed value is unchanged (a
           million angles compared to the bit). A decimal comma is refused everywhere;
           a hexadecimal number ("0x10"), which strtod read, is refused too.
- 2026/12: the gate of a ball and a wheel sliding into rolling also checks the distance
           slid (12 v0^2 / (49 mu g) for the ball, 5 v0^2 / (18 mu g) for the wheel; to
           RK4's order, 2.0e-9 m at dt 1 ms) and the share of kinetic energy kept (5/7,
           2/3; to 6e-11), both seen failing with the wrong closed forms.
- 2026/12: qp_ls_solve keeps the equalities to rounding whatever its start. The start may
           violate a row by up to 100 `tol`, since one solve's answer is the next one's
           start. Where such a row blocked a step, x was moved onto its face along the
           row's normal, by the offset over the row's length: off the equalities and the
           other active rows, the farther the shorter the row. On a consumer's instance
           an offset of 6 tol became 334 tol on another row, and the next solve refused
           that point as its start. The row keeps its offset now; a face the step itself
           reaches is landed on as before. Gated in ga_stencil_test: of 400 seeded starts
           50 tol off three rows the solver before this left 280 answers that it would
           itself refuse, now none.
- 2026/12: a ground contact's restitution is the energetic one, and friction acts during a
           touchdown's impact. Fixed: with spec::restitution = e the contact returned -e
           times its normal velocity (Newton's ratio), which can ADD energy where the
           body's inertia couples the slip and the normal direction -- a uniform rod
           landing on one end with e > 0.8 gains, 16 % in one case -- and could need a pulling
           impulse; a ball or a disc has no such coupling, so its gates never showed it.
           The ground now returns e^2 of the work its normal impulse took (Stronge), so no
           impact adds energy; for a ball and a disc nothing changes. With a friction
           coefficient (3D) the contact point slides, stops, sticks or turns back during
           the impact, followed over the normal impulse (Routh) in closed form while the
           slip keeps its direction and integrated where it turns; before, every impact
           stuck. Contacts of one mechanism landing together stick through it, their
           rebounds made ones the bodies can have and scaled down where different e would
           add energy. New: detail/ga_impact.hpp (detail::stronge_impact,
           detail::landing_rates). A contact with neither a restitution nor a friction
           coefficient lands as before, bit for bit. Gated in
           ga_appl3dp_impact_test.hpp: known answers of an independent implementation, a
           turning slip against a fine integration in the impulse, the energy, the
           friction cone and a pushing ground over 1500 random bodies, the rod in both
           dimensions, a ball landing on both sides of mu = 2/7 v_t / ((1 + e) v_n), two
           balls at one instant, a box on four corners with equal and different e.
- 2026/12: gate: a disc and a hoop rolling in a steady circle, leaning by b with the centre
           at the radius r, at W^2 = g tan b / ((1 + k) r + k/2 a sin b) (k the axial
           inertia over m a^2; r = 0: a coin spinning on the spot, 4 g / (a cos b)): one
           turn to RK4's order (5.6e-7 of the radius at 1000 steps), leaving the circle at
           1.01 W; through ground_contact3dp the ground's force, and rolling just above
           the friction coefficient W^2 r / g, sliding just below.
- 2026/12: ga_py: the C++ default arguments and keyword arguments. The scan records an
           overload's parameter names and defaults (`param_names`, `param_defaults` in the
           manifest), the emitter writes them as nb::arg("tol") = ..., so the C++ compiler
           evaluates them: is_close(a, b), geo_to_ecef(p), j2_acceleration(r, j2=0.0). 194
           overloads of the bound functions; until now a default was dropped and the
           argument required. Every earlier call by position works as before. An overload
           without defaults stays positional. The names of such an overload are Python API
           from now on. ga_py/tests/test_default_arguments.py audits the built module
           against the manifest; the stubs carry the names and values. is_simple's
           hand-written one-argument form is gone.
- 2026/12: where a field's gradient G = nabla f is known as a function, nabla(G, r) is the
           better laplacian, and sta4ds' nabla(G, x) the better dalembertian: first
           differences in the place of second ones, some 680 times more accurate at order 2
           and the default steps, 220 times at order 4 (float: 24 and 15). The operators'
           comments say so, and apply_scheme's refusal of a scheme with supplied
           derivative values names it. Measured instead of building operators that take
           such a scheme on a function: at its best step it is no better than the plain
           scheme of its order. Gated in ega2d, ega3d (a scalar and a vector field) and
           sta4ds.
- 2026/12: nabla, nabla_dot, nabla_wdg, laplacian, dalembertian and d_dt cost what the
           classical operators written out by hand cost. On a field of one grade given as
           a function: within 3 %, with a given step or their own, where they took up to
           17 times as long in 3D and 40 times in STA. The differences stay in the field's
           own type, the products with the basis vectors are the signs and places they
           are, and the full multivector is put together last. The order may be given as a
           template argument, nabla<4>(f, r); a scheme object works as before. On a grid:
           0.7 - 1.9 times a loop written by hand, where they took 3 - 20 times as long,
           now in one pass and without stored derivative grids. Fields of mixed grades
           take the former general form, which is also the reference in the tests.
           CHANGED: laplacian of a grid field returns the field's own type (it was a full
           multivector per node), so it can be handed to grid_poisson_solve as it is;
           code that read a grade off it, gr0(L(i, j)), reads L(i, j). New bench:
           ga_bench_field_operators.
- 2026/12: friction and rolling in the plane. closed_loop_system2dp has the constraint kinds
           on_line (a point on a line through a frame, or at a height above it, 1 row,
           with set_loop_friction) and rolling_disc (2 rows, on a fixed line), and
           slip_velocity(), slip_rate(); ground_contact2dp has spec::mu, spec::mu_static
           for a point contact, the contact kind disc (spec::radius), sliding(),
           contact_event2dp in the events' kind, and friction during a touchdown's impact.
           Refused for a flat contact and a segment. The defaults change nothing. Gated
           against closed forms (a disc launched without spin rolls from v0 / (3 mu g) at
           2/3 v0) and against the layer in space: a bouncing disc, a tumbling box, a rod
           sliding off its foot and a hinged pair give the same events at the same times
           and the same motion to 1e-12.
- 2026/12: friction with SEVERAL contacts on one mechanism, a box on its corners above all.
           The first version of ground_contact3dp's friction was right for one contact and
           for contacts that do not feel each other; for several on one body it refused
           ordinary motions, let contacts slip that hold, and could add energy. Of 600
           boxes and hinged pairs dropped at random it refused 501, called 3 more
           impossible and gained energy in 42; now it refuses 16 (as Painleve's paradox)
           and gains in none. Without a friction coefficient nothing changes, bit for
           bit; one contact alone changes by (1) and the direction in (4). Fixed, in both
           dimensions:
           (1) A slip that stopped and turned back repeated the stop and the start many
           times, 130 events where there are 10: the next direction was read from the
           rounding left of the velocity. A slip below 1e-12 (1 + the point's speed) now
           counts as at rest, slip_at_rest().
           (2) How the ground's force divides among the contacts of a rigid body is not
           determined, and the division the solver returned was tested against the cones,
           so a box at rest slipped at a corner. A contact now slips only if no division
           keeps every contact inside its cone (detail::cones_admit).
           (3) Rows that repeat others were judged from the friction side of the system,
           and the search for the friction's signs could cycle: a sliding box was refused
           as Painleve's paradox, or gained energy. The repetition is now read from the
           constraints alone, and where no signs agree the contacts are solved without
           friction for that step.
           (4) Which contacts start to slide, and which way, is one problem for all of
           them, solved together (detail::slip_ends); a contact that does not press
           neither holds nor rubs. Just after a slip starts, friction turns its direction
           faster than a step can follow (3D): the direction is the one the slip has at
           the interval's end, where the motion was wrong by up to 6e-4 m in one scene,
           falling only with the step's first power. Slips that end within the
           simultaneity window end together.
           (5) Contacts landing together, or beside others that are down, stuck through
           the impact whatever their friction coefficient, which could take a force
           outside every cone. The impact is now solved for all of them at once, in a
           phase of compression and one of restitution (Pfeiffer and Glocker), each
           contact pushing within its cone; a contact that is down may start to slide,
           stop or lift off through another's impact. A single contact is followed over
           its normal impulse as before.
           New: detail/ga_friction_solve.hpp; closed_loop_system{2,3}dp::apply_impulse()
           (the velocity jump of an impulse solved for elsewhere), force_jacobian(),
           slip_response(). A sliding contact costs 5 % more per step, a sticking or
           rolling one the same. Gated in ga_appl{2,3}dp_friction_test.hpp and
           ga_appl3dp_landing_test.hpp (4000 random contact sets, 95 dropped boxes and
           pairs: only pushing, inside the cones, never gaining energy). NOT handled:
           the lift-off test releases one contact at a time, so a box pushed past
           tipping stays on its corners.
- 2026/12: small rotations and scaled versors. pga3dp rexp keeps the scalar part of a small
           screw in float down to the logarithm's floor, 1.1e-15: dropped below 6e-7 it
           had the same sign in every step, and a screw built in 1000 steps moved a line
           4.6e-4 off, now 8e-7 (double unchanged to the bit). rsqrt of pga2dp and pga3dp
           takes a multiple of a motor as that motor, as every other algebra's root did
           already: of 2 M it was 6e-2 off. sta4ds sqrt no longer returns 1 for a rotor
           scaled below 3.3e-8 (float 7.7e-4). sta4ds log on the far sheet near a null
           plane returns the generator of -R, the same transformation, where the exact one
           is too large for exp to come back from: -(1 + N) with rounding in N had read as
           a generator of size 7e8. A rotation whose plane a fast observer sees strongly
           tilted (components of 40 in float, 1e6 in double) is no longer read as a boost.
           screw_axis: its comment states the rates it reads as none.
- 2026/12: field_length(L), the length over which a field changes, in the place of the
           step of nabla, nabla_dot, nabla_wdg, laplacian, dalembertian and (as a time)
           d_dt on a function: nabla(f, r, field_length(0.5)). The default step follows
           the position alone, h0 max(1, |r|), and is too large far from the origin or for
           a field that changes over a short length: the derivative of sin(x) at x = 1e6
           came out 0.93 off without an error, with the length 1.5e-7. The step is then
           h0 L max(1, |r| / L)^(1/(p+d)), from the rounding of the coordinates; also
           fd_step(scheme, scale, field_length(L)). The default is unchanged.
- 2026/12: several contacts can leave the ground TOGETHER, the open point of the entry on
           friction with several contacts. ground_contact{2,3}dp released a contact that
           pulls if it would rise once its constraint is removed, and asked that of one
           contact at a time: a box pushed past tipping, held down by its two rear corners
           (in the plane by the rear and the middle one of three points on its base edge),
           stayed at any push. Now, where a contact pulls and none would rise alone, the
           one that pulls most is let go and the forces are solved again, until none
           pulls; those let go leave together if all of them rise in the trial step, one
           that does not is held again. A contact that pushes once the others are gone is
           never let go. The rule for a single contact is unchanged and comes first, so a
           mechanism whose contacts leave one at a time moves as before, bit for bit. A
           box now tips over an edge or a corner with the motion it has on that edge's
           contacts alone, one step later. Against a search over every set of contacts, on
           random bodies pulled from rest: boxes without friction 961 of 1000 right (647
           before), boxes whose contacts stick 888 of the 966 that have an answer (561),
           chains of three links 948 of 1000 (433). Nearly all of the rest is the trial's
           limit, which is unchanged and now stated in the headers: a contact leaves if it
           rises by more than 1e-9 m in 1e-4 s, at 0.2 m/s^2; a slower one stays, so a box
           pushed only slightly past its tipping point stays too. A step in which a
           contact pulls and none leaves alone costs more (a box on its four corners 92
           us, 65 before), any other the same. Gated in ga_appl3dp_lift_off_test.hpp.
- 2026/12: a contact leaves the ground at 2e-4 m/s^2, a thousandth of the former limit of
           0.2 m/s^2, in ground_contact{2,3}dp, alone or with others. The trial step that
           decides it (1e-4 s without the contact's constraint) now reads the point's
           SPEED away from the ground, which must exceed 2e-8 m/s, in the place of the
           height gained (1e-9 m): the rounding of large coordinates disturbs a height
           first. A box pushed past its tipping point tips from 1.00004 of its tipping
           force on, 1.044 before, provided its contacts pull more than release_threshold,
           which is unchanged (0.5 N) and now the setting that decides for a light body:
           four corners under 2 kg leave at 1.10 as before, under 20 kg at 1.010, under
           200 kg at 1.001; set_release_threshold lowers it. On the random bodies of the
           entry above: boxes without friction 1000 of 1000 right (961 before), boxes
           whose contacts stick 959 of 966 (888), chains of three links 999 of 1000 (948).
           Everything that stood on the edge of the old limit moves a little: in a
           consumer's output some contacts let go one step of 1 ms earlier. Gated in
           ga_appl3dp_lift_off_test.hpp, whose random boxes and chains now carry ordinary
           weights.
- 2026/12: tests for 52 functions that had none: the text output of the geodesy, orbit and
           magnetostatics types, the linear maps applied to a scalar and to a full
           multivector, their transpose and the bivectors' images, dop853_integrator's
           counters and its reset(), sign() of a scalar type, the conversion of a scalar
           between float and double, == of two positions and two ellipsoids. None of them
           was wrong. reset() is needed where the right-hand side changes at the same state
           and time (a force switched on): the integrator notices a changed state or time
           by itself, not a changed function.
- 2026/12: bvls_solve no longer throws "no convergence within max_iter" on columns that
           depend on each other up to rounding. A box without friction on several
           contacts produced such a system: its contacts lie on one line, and 10 m or
           more from the origin the rounding of the coordinates takes them off it by
           1e-14 and more. The gradient saw that much, the inner least squares dropped
           it, and the variable released came straight back, for ever: of 1000 boxes
           pulled from rest 4 threw at 10 m, 29 at 1 km. A set of held variables that
           comes back now ends the iteration, at the optimum: without rounding every
           release lowers the residual, so no set can return. On 15000 random systems
           540 threw before and none does now, and every other answer is the same bit
           for bit. All 1000 boxes are right up to 1 km from the origin, and none makes
           the solver throw up to 1000 km. A contact without friction also counts as one
           direction of force instead of four equal ones. Gated in ga_stencil_test.cpp
           and, at 0 and 1000 m, in ga_appl3dp_lift_off_test.hpp.
- 2026/12: tests for the functions of ground_contact{2,3}dp that had none, on the same
           scenes in the plane and in space. set_bounce_threshold: how often a body
           bounces, when and with which impulses, against the closed form, for thresholds
           from 1 mm/s to 2 m/s. roll_loop: the multipliers of two rolling bodies on a
           slope, each at its own rows, are the contact forces. Contacts placed one at a
           time: a corner that would slide alone and is held once the next one is placed
           at the same instant leaves no slip in the record, while a slip of an earlier
           instant stays. None of them was wrong. A bounce threshold of 0 makes step()
           throw where the bounces accumulate, which the setter's comment now says.
- 2026/12: why the floor on a weight (unitize, try_unitize, to_vec3d, a projection's
           target) stays absolute, at detail::check_unitization, and two gates. Lowering it
           for an object that is small as a whole was tried: a plane met with itself then
           came back as a line made of rounding in every case, and the vector between
           nearby points of two bodies as a far point in two of three, where the floor
           errs in 3 to 4 of 1000 -- subtract the positions, to_vec3d(Q) - to_vec3d(P). A
           small plane is built from its unit edges. For CGA a gate shows that the
           projection's form does not give the nearest point of a sphere, the reason there
           is no project_onto.
- 2026/12: get_rotor_from_matrix, polar_decomposition (ega2d, ega3d) and
           get_motor_from_matrix (pga2dp, pga3dp) also take a std::mdspan: a matrix is
           read where it lies, by rows, by columns (Eigen's default) or as a block of a
           larger one (ga/detail/ga_matrix_view.hpp). Both extents are part of the
           view's type, since the size decides between the algebras; a view of dynamic
           extents, or of integers, does not compile. The result is the one of the
           array of rows, to the last bit. A float matrix in a program whose value_t is
           double needs a tolerance of its own, 1e-6 say. In Python the three functions
           took a NumPy array of any layout already; now a test holds it.
- 2026/12: ga_docu/ga_tutorial.pdf, a tutorial of 16 pages for readers who do not know
           geometric algebra, on one triangle in the plane and in space: the products of
           two vectors, projections, mirrors and rotors (ega2d), points, join and meet,
           distances and motors (pga2dp), a line through a plane (pga3dp), a formula
           sheet. Every number in it is a test (ga_appl2dp_tutorial_test.hpp). Its
           program is compiled and run by the build, target ga_tutorial, and its output
           compared with the printed one; the same program in Python is
           ga_py/demo/ga_tutorial.py.
- 2026/12: qp_ls_solve no longer goes round for ever at a degenerate vertex. The
           anti-cycling rule pinned a row that came back right after its release; where
           each release was blocked by another row the solve exchanged several rows at
           zero step length until the iteration cap, and threw (one instance of a
           consumer, 23 variables with 19 tight rows, at its optimum). A working set that
           comes back while x stands still is now recognized as the cycle, and the row
           about to be released there stays until x moves. On 560000 random programs at
           degenerate vertices 462 threw before and none does now; every answer is proven
           optimal, and every program solved before keeps its optimum. Gated in
           ga_stencil_test.cpp: the instance, one that went round short of its optimum,
           and 6000 seeded objectives.
- 2026/12: tests and comments from a review of the newest documentation sections; no
           result changes. QUEST with its sequential rotations is exact at a half turn, as
           fit_rotor is, so its failure there is that of the form without them: the test
           now runs both. New gates: nearly parallel directions pass fit_rotor's refusal
           about half of the time and then fix no rotation; the Jacobian of a bearing's
           residual, with the ray in it; the area of a small spherical triangle, whose
           trivector a ^ (b - a) ^ (c - a) keeps the digits that a ^ b ^ c loses. The
           contact layers' comments say which restitution applies where: Stronge's for a
           contact on its own, the ratio of the impulses (Poisson's) for contacts that
           feel each other. get_mesh_inertia's message for an edge without a partner also
           names vertices that are not shared, as in an STL file.
- 2026/12: a light body leaves the ground as a heavy one does. ground_contact{2,3}dp
           released a contact only where it pulled more than a fixed force, 0.5 N, which a
           box of 2 kg on its four corners reaches at 1.10 of its tipping force, one of
           2 g at a hundred times it. The threshold is now release_acceleration(), 1e-6
           m/s^2 by default, times the mass of the object that touches the ground:
           closed_loop_system{2,3}dp::object_mass(frame), new, the mass of all the bodies
           that joints and active loops connect to a frame's; a fixed frame, or one with a
           prescribed motion, connects nothing. It is there to keep rounding from being
           read as a pull (7.8e-10 m/s^2 measured at 1000 km from the origin, 0 at 1 km),
           so the separation test decides: boxes from 2 mg to 200 t, with two or eight
           contacts at the rear edge, all tip from 1.00004 of their tipping force on. The
           sole of a 2D segment contact rolls onto an end by the same threshold. BREAKING:
           set_release_threshold(force) is gone; set_release_acceleration(a) takes its
           place (a = force / mass), and release_threshold(contact) returns the force for
           one contact. Light contacts, and those near their lift-off, leave earlier than
           before; a step costs the same. Gated in ga_appl3dp_lift_off_test.hpp (masses
           over eleven orders, and a box of 2 g beside one of 200 t) and in the two API
           tests.
- 2026/12: places where the geometric-algebra form was slower than the classical one, by its
           formulation and not by its nature. fit_rotor (with it fit_motor and
           polar_decomposition) no longer calls the general eigensolver: Newton's method on
           the characteristic polynomial and a column of the adjugate, the general solver
           kept where two eigenvalues lie close, so the accuracy is the same or better (at
           half turns) and the same inputs are refused. b_dipole evaluates its reflection as
           2 (r . mu) r / r^2 - mu instead of two geometric products, the same field to
           rounding. New: to_linear_map(helmert_transform) and to_camera(azimuthal_map),
           both prepared for very many points -- a tangent-plane projection is a pinhole
           camera's, from ECEF to the map in one 3 x 4 matrix. The overloads of
           move2dp, move3dp, rotate_opt and transform_opt for a std::vector fill their
           result in place, up to 1.7 times faster on long vectors; motion_matrix(M) and a
           motor's linear map come from the motor's components, 3 times faster; the
           inverse of a linear map writes its entries without moving unit blades;
           get_mesh_inertia decides whether a mesh is closed in half the time and refuses
           the same meshes with the same messages; convex_distance is faster for a box, the
           laplacian on a periodic grid where its lines wrap. New gate: the complement of
           the momentum, -cmpl(I[Omega]), is the classical symmetric inertia matrix, in 2D
           and 3D. The Python bindings dropped a function whose signature names a linear map
           by its alias; it is bound now.
- 2026/12: the ground only pushes in an impact too. Where a contact landed without a
           restitution or friction coefficient, ground_contact{2,3}dp held everything that
           was down as if the ground could pull for that instant, so a block rocking on its
           corners stopped dead at its first landing. It rocks on now, by Housner's (1963)
           closed form: the rate after an impact is 1 - 3/2 sin^2(alpha) of the one
           before, tan(alpha) = width / height, met to 1.3e-8 on corners that stick or have
           a great friction coefficient, in the plane and in space, and on a 2D segment
           contact. An impact in which every contact pushes gives the same result bit for
           bit. Two defects found on the way: a sticking contact that would have to be
           pulled down where it lands is stopped along the ground alone, and leaves; a
           contact that an impact let go a rounding below the ground, and which was
           rising, landed again within 1e-10 s, over and over. New: set_hold_in_impacts(bool), off by default:
           what is down, and what lands without a restitution or friction, is held in an
           impact as before, for a controller that counts on its feet staying down.
           BEHAVIOR: a contact without a friction coefficient or a restitution can leave
           the ground when another one lands; a model that relied on it staying sets the
           new switch. A step costs the same. Gated in ga_appl3dp_rocking_test.hpp.
- 2026/12: modal_analysis (2D and 3D) refuses a state with gyroscopic coupling. K phi =
           omega^2 M phi leaves the matrix G out, and where a driven joint spins a rotor
           below hinges at rest G is not zero: a gimbal around such a rotor read 29.7
           rad/s twice where the motion has 12.3 and 71.7, and a bead on a spun rod read
           as unstable that stays at the axis. BEHAVIOR: std::invalid_argument where |G|
           exceeds 1e-6 of sqrt(|K| |M|); linearize() gives the matrices, and
           generalized_sym_eigen(K, M, n) the former answer. G is exactly zero without a
           driven joint and without a force law that reads the rates, so other models
           are not affected. Gated by the motions themselves. set_hold_in_impacts(true)
           now holds a contact that lands without a restitution or friction also when
           another contact of the system, on another body even, has a friction
           coefficient; until now that one sent every impact through the solution in
           which each contact only pushes, and the landing contact could leave.
- 2026/12: two boxes joined by a hinge, standing or landing almost straight, no longer
           jump, stand on their edges or stop the clock. Near the straight position a
           corner's constraint and the hinge's say almost the same thing, and each solve
           of a step decided by itself, at 1e-12, whether to count it twice.
           closed_loop_system{2,3}dp decides once per position now (constraint_rank(),
           new: constraint_rank(W) for other rows) and hands the answer to the forces, the
           impacts, the velocities and the position correction; the limit, 3e-5, follows
           from what a position correction can still mean, and turns and shifts are
           compared in the mechanism's own lever arm, so it is the same in any unit and at
           any size. minnorm_solve, nullspace_basis, kkt_solve and kkt_factorize take a
           rank the caller has decided (optional, the last argument). An impact no longer
           divides by the rounding left of a direction that other contacts hold.
           ground_contact{2,3}dp: a corner that can neither hold nor slide while another
           one pulls no longer flips between the two until 4096 events are counted, and a
           corner that sticks without limit comes to rest instead of hopping thousands of
           times in a step. Of 24960 random scenes with boxes and hinged pairs none stops
           any more, and the largest energy a step adds is 3e-5 J (up to 2 J before);
           boxes without friction 100 km from the origin leave the ground as at the origin
           (14 of 1000 threw). BEHAVIOR: a constraint that repeats others up to 3e-5
           counts as one of them in constraint_rank(), with the multipliers of the
           smallest norm; a step costs 4 to 7 % more. Gated in
           ga_appl3dp_hinged_pair_test.hpp, ga_appl3dp_landing_test.hpp,
           ga_appl3dp_lift_off_test.hpp and ga_stencil_test.cpp.
- 2026/12: plane3dc(n, d) returns the plane at weight one, n.x e4235 + n.y e4315 +
           n.z e4125 - d e3215 for the normalized n, and circle3dc(p, r, n) with it. Until
           now the plane was joined from three of its points and kept the weight of that
           join, 0.19 to 1 depending on the direction of the normal. It is the same plane
           and the same orientation, so projections, meets, congruence and the motors are
           not affected. BEHAVIOR: code that compares components, or reads a distance
           from the product of a point and a plane, gets the true value without dividing
           the weight out. Gated in ga_cga3dc_test.hpp.
- 2026/12: PGA: normal_from_plane(plane) and plane_from_normal(n, P), and in the plane
           normal_from_line(line) and line_from_normal(n, P): the unit normal of a plane
           or a line, and the unitized plane or line with a normal through a point, by
           default the origin. Neither the length of the normal nor the weight of the
           point moves the result; sup(), which existed, is the point nearest to the
           origin. The normal and the point may be projective or Euclidean (Vec3d,
           Vector3d, Point3d), also mixed. They settle the signs: the left weight dual
           of a plane is its normal, the right one the opposite, and a line's normal
           lies to the right of its direction. A projective normal that carries weight
           is refused, so exchanged projective arguments are too. In Python and Lua as
           well.
- 2026/12: ga_prdxpr --output=code: the bulk dual of a pseudoscalar (pga2dp, pga3dp) is
           emitted with its result type, a scalar; it was a pseudoscalar, since the type
           was read off the components that are not zero, and here all are. A complement
           or dual takes its result type from the grade now. The weight dual of a scalar,
           zero as well, is emitted with [[maybe_unused]]. The library had all six
           functions right, and the default output is unchanged.
- 2026/12: nabla_dot() is called nabla_contract() now, in ega2d, ega3d and sta4ds, for
           fields given as functions and on grids. The inner derivative is the right
           contraction sum_i (d_i f) >> e_i, a (k-1)-vector for a field of k-vectors;
           dot() is zero between different grades, so the former name promised another
           product. For a vector field alone the two agree, nabla . A = div A. BEHAVIOR:
           a caller renames the function; arguments and results are unchanged. The
           documentation writes the two halves of nabla X with the product as a
           subscript, nabla_>> X (nabla_contract) and nabla_^ X (nabla_wdg).
- 2026/12: ga_test/src/ga_derivative_examples_test.hpp: examples to be read for
           ga_docu.pdf, "Evaluating the derivative numerically", "Fields on a grid" and
           "Boundary conditions". The test cases follow the text, make the calls it
           describes, compute the numbers it states and name the cases that test the
           subject in detail: schemes, the step, quadrature, the conducting wall, the two
           placements, derivatives on a grid, the discrete Gauss law, and Poisson's
           equation with values and normal derivatives given on the walls. Two more
           integrate a derivative along a curve and over a box. Part of ga_stencil_test;
           alone with -tc='derivative example*'.
- 2026/12: ga_test/src/ga_appl2dp_appl_test.hpp: a third steering example, the turning
           circle of a car whose rear wheels turn by up to 5 degrees. The turning center
           is the meet of two axles; against the front wheels the circle of a typical
           passenger car gets one meter smaller (11.66 m to 10.63 m), with them larger.
           Parallel axles meet at infinity, so driving straight on is no special case.
- 2026/12: get_motor_from_planes() (pga3dp) and get_motor_from_lines() (pga2dp, pga3dp)
           refuse an ideal plane or line with std::invalid_argument, as get_motor(L, phi)
           does. BEHAVIOR: until now they returned a result that is no motor, of weight 0
           or NaN. Parallel planes and lines are finite and give a translation as before.
- 2027/01: ga_py: the dense solvers in Python. New are minnorm_solve, pseudo_inverse,
           nullspace_basis, bvls_solve, qp_ls_solve and kkt_solve, which were missing
           because they report a second result through an output pointer: the rank, the
           iterations, the multipliers, whether the optimum is proven. They are returned
           beside the solution, (x, rank). Every solver that takes a matrix takes a
           two-dimensional NumPy array now and returns arrays for it; the flat list with
           the sizes as arguments stays, lists for lists. BEHAVIOR: lu_solve,
           lstsq_solve, matrix_rank, nullspace_project and generalized_sym_eigen raise
           ValueError for a list whose length does not fit the sizes. Until now lu_solve,
           matrix_rank, nullspace_project and, with a damping, lstsq_solve read past the
           end of a list that was too short. See ga_py/README.md, section 4.6.
- 2027/01: the metric of the basis vectors alone as a view, in every algebra:
           ega2d_vec_metric_view() ... cga3dc_vec_metric_view() in ga/ga_usr_consts.hpp,
           n x n for n basis vectors. It shows the vectors' block of the extended metric
           <alg>_metric_view() and holds no numbers of its own.
- 2027/01: a number type of your own in the value types, the products and the sandwiches:
           specialize hd::ga::enable_numeric_type<T> for it (ga_type_tags.hpp); without
           that it is refused as before. The tests use it to count multiplications and
           additions (ga_test/src/ga_test_op_count.hpp): every product overload of the
           seven algebras, 2553 pairs of operands, evaluates exactly the terms its algebra
           gives it, and the counts of rotate, move2dp, move3dp and transform are pinned,
           for one object and for a list.
- 2027/01: grid fields in files for ParaView, ga/ga_usr_grid_vtk.hpp: write_vti(file, "E",
           E, "B", B, ...) writes the fields of one grid, write_pvd(file, steps) the list
           of a sequence in time. Vectors and bivectors are written as arrows, a bivector
           as its dual vector, multivectors grade by grade, staggered fields at the nodes.
           write_tiles(file, B) draws bivectors as what they are, tiles in their plane
           with the magnitude as area and an arrow for the orientation, for a field or for
           single bivectors. No new dependency: the files are written with the standard
           library, and neither VTK nor ParaView is needed to build, to run or to test.
           Not part of ga_ega.hpp. Where ParaView is installed, the target ga_vtk_pictures
           draws the field of two bar magnets both ways (ga_test/utilities/vtk_examples).
- 2027/01: smooth motions through given poses, in the plane and in space: motion_curve2dp
           / motion_curve3dp in ga/ga_usr_motion_curves.hpp, part of ga_pga.hpp. The curve
           passes every pose at its time with a continuous velocity and acceleration;
           at(t) gives the pose, the body twist and its rate exactly. The ends are free,
           at rest or given, or the twist at every pose is; a closed curve runs on lap
           after lap. One curve for rotation and translation: it does not depend on the
           world frame, nor on which point of the body carries its frame. Of order four
           through a sampled motion.
- 2027/01: motions built from parts with their own laws of time,
           ga/ga_usr_motion_laws.hpp, part of ga_pga.hpp: time_law (in a given time, or at
           a given speed with ramps), turning about an axis by any number of turns,
           shifting, compose(A, B), and motion_path2dp / motion_path3dp, a motion_curve by
           the distance a point of the body travels, so that a speed can be stated and a
           closed curve be run in laps without a stop. Pose, twist and its rate are exact
           throughout.
- 2027/01: BEHAVIOR: rk4_get_time counts the stages from 1 to 4, as rk4_step always did, in
           C++ and in Python. It counted 0 to 3, so every loop had to write
           rk4_get_time(t, dt, s - 1); write rk4_get_time(t, dt, s) now. Stage 0 throws,
           like every other number outside 1 to 4. The mdspan form of rk4_step refuses
           sizes that do not fit, as the vector form did.
- 2027/01: corrected: stencil_t refuses a point given twice in one of its sets
           (std::invalid_argument); it could return weights of 2e4 that cancel each other.
           det() of an integer matrix is rounded to the nearest integer; cut off, one in
           five random 3x3 matrices came out one too small in magnitude. tridiag_solve
           ignores a[0] and c[n-1], which lie outside the matrix, as it says: a large
           value there made it refuse a sound system.
- 2027/01: ga_usr_grid_vtk.hpp can be included alone (it used pi without including it).
           linear_step, smooth_step and smoother_step are a jump when both ends are equal,
           0 below and 1 from there on; exactly on the ends they returned NaN. New test
           ga_header_test: every public header compiled in a file of its own, and all of
           them linked into one program, so a missing include and a function that is not
           inline stop the build.
- 2027/01: ga_py: smooth motions in Python: motion_curve2dp / motion_curve3dp,
           motion_path2dp / motion_path3dp, the motion_state they return, and the motions
           from parts (turning, shifting, located, resting, compose, timed, velocity_at,
           acceleration_at) in ga_py.pga; law_state and time_law in ga_py. Names and
           arguments are those of C++. See ga_py/README.md, section 4.7.
- 2027/01: ga_py: files for ParaView from NumPy arrays: write_vti, write_tiles and
           write_pvd. A field is an array of the values at the nodes, or a pair (array,
           type) where the array cannot say what it holds. See ga_py/README.md, section
           4.8.
- 2027/01: BEHAVIOR: rotate_opt, move2dp_opt and move3dp_opt are gone. One object: call
           rotate, move2dp or move3dp. Many objects by one versor: hand over all of them,
           as rotate(vectors, R) -- in EGA rotate_opt(vectors, R) until now --,
           move2dp(points, M), move3dp(lines, M); in C++, Python and Lua. Objects that do
           not lie together: a linear_map3dp(M) built once (linear_map2dp, linear_map3d),
           and apply(f, X). A form that builds the versor's matrix for one object pays only
           in a loop, and only where the compiler can prove that writing the results leaves
           the versor unchanged; elsewhere it was the slowest of all.
- 2027/01: faster motions in EGA and PGA. rotate, move2dp and move3dp are written out
           without what cancels in their two products, and in PGA with the whole
           translation in one of them: a point of pga3dp takes 33 multiplications in place
           of 68. One object of PGA by a motor of its own moves 1.1 to 1.4 times faster
           (1.4 to 2.4 times without fused multiply-add, with clang), one vector or
           bivector of EGA as fast as before. The results are the same up to rounding,
           except for rotate of a vec2d, which did not change by a bit. The calls for a
           std::vector construct their result directly and are 1.1 to 1.7 times faster,
           and NEW ones write into existing memory, the objects' own included:
           rotate(vectors, R, out), move3dp(points, M, out). Motors and full multivectors
           move grade by grade, up to twice as fast. New bench ga_bench_transformations;
           new tests compare every form with the two products exactly, on integers.
- 2027/01: faster Lorentz transformations. transform of a vector, a trivector or a
           bivector of sta4ds is evaluated in light-cone coordinates: the pseudoscalar
           commutes with the even elements and squares to -1, so a rotor is a complex 2 x
           2 matrix A of its eight numbers, and R * X * rev(R) is A V A* for a vector or a
           trivector and A F adj(A) for a bivector. 42 and 60 multiplications in place of
           96 and 112. One object by a rotor of its own is 1.2 to 1.3 times faster,
           without fused multiply-add 1.4 to 2.3 times, and as fast as the same written by
           hand. Many objects by one rotor: transform(objects, R), and NEW into existing
           memory, the objects' own included, transform(objects, R, out), at 1.0 of the
           prepared Lorentz matrix there and 1.0 to 1.1 in a new std::vector, 1.1 to 1.4
           times faster than before. In Lua a table of objects. BEHAVIOR: transform_opt is
           gone; for one object and for a std::vector call transform. The results are the
           same up to rounding. The bench ga_sta_bench_transform is gone too, its arms are
           in ga_bench_transformations.
- 2027/01: faster conformal transformations. transform of cga2dc and cga3dc evaluates the
           motor as what it is for the points, a Moebius map x -> (a x + b) (c x + d)^-1,
           with complex numbers in the plane and quaternions in space: the sandwich is A S
           A* for the 2 x 2 matrices of the motor and of the object. In space a round
           point or a sphere takes 104 multiplications in place of 336 and a dipole, a
           circle or a line 192 in place of 416: 3.4 to 3.7 and 2.0 to 2.6 times faster,
           in the plane 1.3 to 1.5 times (without fused multiply-add 2.0 to 3.3 and 1.5 to
           2.3), and as fast as the same written by hand. NEW: many objects by one motor,
           transform(objects, M) for a std::vector and transform(objects, M, out) into
           existing memory, the objects' own included, in C++, Python and Lua (a table): 3
           to 25 times faster than a loop of single calls was. The results are the same up
           to rounding, and a large dilation loses fewer digits. New:
           ga/detail/ga_moebius_matrices.hpp. In every algebra the loop over many objects
           now keeps a copy of the matrix of its own.
- 2027/01: corrected: lines of cga2dc and cga3dc far from the origin. line2dc and line3dc
           were computed as the join of two points and lost digits with the square of the
           distance; they are written by their coefficients now, the direction and the
           moment p x v. get_rotation about an axis 1000 away is 200 times more accurate,
           1e6 away 2e5 times (a point beside the axis was 4e-5 off), and no axis is
           refused any more: until now most of those that point nearly at the origin from
           1000 away were ("non-simple generator"), and in float every axis beyond 1000,
           in double beyond 3e7 ("degenerate"). A zero direction still is, with the
           message "rotation axis direction is zero".
- 2027/01: join of pga2dp and pga3dp keeps its digits for points that lie close together
           far from the origin. The line through two points ran beside them by a unit of
           rounding times the square of the distance over their separation, 1e-4 for two
           points 1 apart at 1e6, and a plane through three likewise; now by rounding of
           the distance, for points of any weights. The moment is computed from the nearer
           point and the line's direction, P ^ (Q - P) for equal weights, and the plane's
           offset from its normal, wherever that loses less than the product does.
           Line2d(p, q) and Plane3d(p, q, r) too. wdg stays the product as it stands: half
           the time of a join. New: ga/detail/ga_join.hpp.
- 2027/01: NEW: join of three points at once. In pga3dp join(P, Q, R) is the plane through
           them, for vec3dp and point3d, and Plane3d(p, q, r) is built by it: its normal
           is exact to rounding of itself at any distance from the origin, where
           join(join(P, Q), R) tilts it. In cga3dc, which had no join, join(a, b, c) is
           the circle through three round points, with e5_3dc as one of them the line
           through the others: it passes its points by rounding times the square of their
           distance from the origin, where wdg(wdg(a, b), c) misses them with the cube and
           ends in circles without a real radius (in float from 1000 on, for points 1
           apart). In C++, Python and Lua. The tests, the Lua and Python examples join
           points with join now, where they used wdg.
- 2027/01: the tests compare small values relatively. doctest's Approx adds 1 to the
           magnitude it measures by, so a length, an angle or a threshold far below 1
           was compared with an absolute tolerance, and some checks could not fail. They
           are relative now, by .scale(0.0). And the 20 test cases that only printed
           check what they print, against closed forms and classical vector algebra.
           Every test header includes what it needs, so that an IDE reads it alone.
           gen_crosscheck_tests.py writes a check for overloads of three operands, join of
           three points. The pre-commit hook refuses cross-checks that are not current;
           ga_test/utilities/check_test_sources.py checks on demand that every test header
           compiles alone.
- 2027/01: motion_path in float finds the place at a distance to 16 roundings of the
           length, 2e-6 of it, where it was 5e-4; the table has some 2.5 times the
           entries for it. And its times may start anywhere, in double too: a curve whose
           times were far from zero, 1e5 s and a few seconds long, was refused with "the
           point all but stops", since the table asked for more than a time's rounding
           leaves. In double nothing changes for times that are not 1000 times as far
           from zero as the curve is long.
- 2027/01: one order of the #include lines in every C++ file, the generated bindings too:
           the C++ standard library, then the other libraries, then the library's own
           headers, an empty line between the groups and around them.
           ga_test/utilities/check_include_order.py checks it and, with --fix, restores
           it. No other line changed. ga_bench_transformations compiles again: since the
           conformal transformations it stopped at a function nothing used.
- 2027/01: ga_usr_grid.hpp can be read by cppcheck. Its parser stopped at a lambda that
           initialized a variable template, and with it in every program that includes
           ga_ega.hpp; a function takes the lambda's place, no program changes.
- 2027/01: corrected: the Python wrapper is off unless asked for with
           -D_GA_BUILD_PYTHON=ON, as the documents say. The option was on, so that a fresh
           clone without nanobind could not be configured.
- 2027/01: corrected: the dense solvers refuse sizes that do not fit. lu_solve,
           matrix_rank, nullspace_basis, nullspace_project, lstsq_solve with damping,
           kkt_factorize and kkt_solve read past the end of a vector that was shorter than
           the sizes given with it, where minnorm_solve, bvls_solve and qp_ls_solve always
           refused it. Now all throw a Solver_error with the function's name, for a vector
           that is too long as well. And an empty matrix is refused by lu_decomp, lu_solve
           and det (std::invalid_argument) and by the damped lstsq_solve and
           nullspace_project, where it was a crash. Every other call gives the same
           result, bit for bit.
- 2027/01: BEHAVIOR: flat or round in cga2dc and cga3dc is decided by the length of an
           object's radius. is_flat, is_round and is_degenerate compared the round part
           with the largest coefficient, which grows with the square of the distance from
           the origin: in double a sphere or circle of radius 1 was called flat from the
           distance 1.4e6 on and one about the origin from that radius on, in float from
           61, and position() refused it; radius_sq(), and with it radius() and
           dipole_points(), refused round objects from 7.7e3 on (51 in float). Now an
           object is flat from the radius 1e8 on, 300 in float (flat_radius), wherever it
           lies, and a round point is the point at infinity from 1.4e14 on, 2.6e5 in float
           (flat_distance). Computed lines moved along themselves, called round from 1e4
           on before, are flat. The optional argument of the three functions is this
           length now and no longer a relative tolerance: a value below 1 is refused
           (std::invalid_argument, a ValueError in Python, where its name is radius or
           distance). radius_sq() refuses what is_degenerate() names. The radius of a far
           object is only as good as its coefficients: see the comment at radius_sq().
