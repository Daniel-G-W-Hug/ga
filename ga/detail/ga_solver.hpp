#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Small dense linear-algebra solvers used by GA physics modelling.
//
// Sized for the small systems the physics poses -- the inertia matrices of PGA
// rigid-body dynamics (3x3 in 2D, 6x6 in 3D), the Jacobian stacks of a task
// hierarchy, the constraint blocks of a closed loop -- where pulling in a full
// BLAS/LAPACK stack would be excessive. Everything is dense, flat ROW-MAJOR
// std::vector<T> unless an mdspan overload is named, templated on T, and
// domain-agnostic: no GA and no physics knowledge anywhere in this file.
//
// Every entry point throws Solver_error rather than returning a silently wrong
// answer, and compares the sizes it is told with those of the vectors it is given: an
// entry too few would be read past the end. Trailing `*_out` pointers default to nullptr
// and are computed only when asked -- see "Optional out-parameters" in the project guide.
//
// INDEX -- pick by the SHAPE of the problem, not by the size of the matrix.
//
// 1.) SQUARE, one right-hand side: A x = b, A (n x n). LU with partial pivoting.
//
//       auto x = hd::ga::lu_solve(A, b, n);              // see lu_solve: singular?
//
//     For many right-hand sides on the SAME A, factor once and back-substitute
//     repeatedly -- the solution overwrites b:
//
//       hd::ga::lu_decomp(A, perm);                      // in place, mdspan
//       hd::ga::lu_backsubs(A, perm, b);                 // per right-hand side
//
//     and the determinant comes off the same factorization:
//
//       T const d = hd::ga::det(A);                      // mdspan
//
//     (For a system that may be rank-deficient, reach for minnorm_solve: lu_decomp
//     substitutes a tiny pivot rather than raising, so lu_solve would return an
//     answer scaled by that pivot's reciprocal.)
//
// 2.) TRIDIAGONAL: the systems compact/Pade finite differences and 1d operators
//     produce. Solved in O(n) by the Thomas algorithm, matrix-free -- the general
//     solver would be O(n^3) on them. `a`, `b`, `c` are the sub-, main and
//     super-diagonal, `d` the right-hand side:
//
//       auto x = hd::ga::tridiag_solve(a, b, c, d);
//
//     The four routes for the BOUNDARY rows (Dirichlet as an identity row or by
//     elimination into the rhs, Neumann restored to the band, BC-aware stencils) are
//     worked through at the function itself.
//
// 3.) ANY SHAPE, ANY RANK: the Moore-Penrose solution A^+ b, through a
//     rank-revealing pivoted Householder QR and a complete orthogonal decomposition.
//     Least squares when the system is over-determined, minimum norm when it is
//     under-determined, and both at once when the rank drops:
//
//       auto x = hd::ga::minnorm_solve(A, b, ncols);           // A^+ b
//       auto x = hd::ga::minnorm_solve(A, b, ncols, &rank);    // ... and the rank
//       auto x = hd::ga::lstsq_solve(A, b, ncols);             // the same function
//       auto x = hd::ga::lstsq_solve(A, b, ncols, 1.0e-6);     // Tikhonov instead
//
//     `lstsq_solve` IS `minnorm_solve` at damping 0; a positive `damping` selects the
//     Tikhonov normal-equation route, which trades exactness for a bounded answer
//     near a singularity. The same factorization answers the questions ABOUT A:
//
//       size_t const r = hd::ga::matrix_rank(A, rows, ncols);
//       auto const Ap  = hd::ga::pseudo_inverse(A, rows, ncols);  // A^+ itself
//       auto const N   = hd::ga::nullspace_basis(A, rows, ncols); // orthonormal
//       auto const vn  = hd::ga::nullspace_project(A, v, rows, ncols);
//
//     Whether a small pivot counts is a RELATIVE decision, rtol = 1e-12 of the largest;
//     minnorm_solve and kkt_solve take the rank from a caller that has decided it. A
//     mechanism decides it once per position for all its solves, with a limit and a unit
//     of its own: detail::constraint_rank().
//
//     Reach for `pseudo_inverse` only when A^+ is wanted as a MATRIX -- for a single
//     right-hand side `minnorm_solve` is the same answer without forming it.
//     `nullspace_project` removes from v everything A can see, which is how a task
//     hierarchy passes the freedom it did not spend down to the next level.
//
// 4.) EQUALITY-CONSTRAINED, the saddle point of rigid-body dynamics:
//
//       M qdd + G^T lambda = f ,    G qdd = g
//
//     with M (n x n), G (m x n), returning qdd and, on request, the multipliers:
//
//       auto qdd = hd::ga::kkt_solve(M, G, f, g, n, m, &lambda, &rank);
//
//     At full row rank of G this is one LU of the bordered system. At a RANK DROP --
//     a redundantly constrained mechanism, a closed loop pinned twice the same way --
//     it solves the reduced bordered system of a maximal independent row subset, so
//     qdd stays unique, and reports lambda for all rows as the minimum-norm solution
//     of G^T lambda = f - M qdd. It is deliberately NOT a minimum-norm solve of the
//     whole singular system: that minimizes |(qdd, lambda)| jointly and returns
//     motion for a mechanism that cannot move.
//
// 5.) BOX-CONSTRAINED least squares -- the bound is on the VARIABLES themselves:
//
//       minimize |A x - b|^2   subject to   lo <= x <= hi
//
//       auto x = hd::ga::bvls_solve(A, b, ncols, lo, hi);
//       auto x = hd::ga::bvls_solve(A, b, ncols, lo, hi, &iters);
//
//     Use it wherever an actuator has a limit: the answer is the constrained optimum,
//     not a least-squares answer afterwards clamped into the box, and for a box those
//     differ. Stark & Parker's active set, finite by construction; `max_iter` is a
//     guard and exhausting it THROWS, because a point the iteration did not settle on
//     is not an answer and returned silently it reads as one.
//
// 6.) GENERAL POLYTOPE -- when a constraint COUPLES the variables and a box cannot
//     state it (a friction cone, a centre-of-pressure polygon, a limit expressed in
//     other coordinates than the objective):
//
//       minimize 1/2 |A x - b|^2  subject to  E x = e,  C x >= d,  lo <= x <= hi
//
//       auto& x = hd::ga::qp_ls_solve(A, b, ncols, E, e, C, d, lo, hi, x, &iters);
//
//     `x` carries a FEASIBLE starting point IN and the answer OUT (pass empty E/e or
//     C/d for none). A caller always has such a point: the box's point nearest zero
//     when E and C are empty, or the previous level's solution in a hierarchy whose
//     next level only adds constraints that solution already meets. With E and C
//     empty this is bvls_solve's problem and returns its answer.
//
// 7.) SYMMETRIC EIGENPROBLEM: A = V diag(lambda) V^T for a real symmetric A (n x n),
//     by cyclic Jacobi rotations -- accurate to a few ulps and with eigenvectors that
//     are orthonormal to rounding, on the small matrices of this file:
//
//       auto const e = hd::ga::detail::sym_eigen(A, n);   // e.values, e.vectors
//
//     The eigenvalues come in the order the rotations leave them, not sorted; column k
//     of `vectors` (row-major) belongs to values[k]. A building block in `detail`, as
//     the QR primitives are.
//
// 8.) GENERALIZED SYMMETRIC EIGENPROBLEM: K v = lambda M v for K and M symmetric (n x n),
//     M positive definite -- the normal modes of M q'' + K q = 0, lambda = omega^2:
//
//       auto const [lambda, V] = hd::ga::generalized_sym_eigen(K, M, n);
//
//     The eigenvalues ASCENDING; column k of V (row-major) the eigenvector of lambda[k],
//     M-orthonormal (V^T M V = Id). Through the Cholesky factor of M (detail::cholesky)
//     and sym_eigen on L^-1 K L^-T, LAPACK dsygv's route.
//
// Adapted from the hd utility library and made internal to the ga library so the
// physics ops carry no external dependency.
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>   // std::min, std::max, std::swap
#include <cmath>       // std::abs, std::round
#include <limits>      // std::numeric_limits
#include <mdspan>      // std::mdspan, std::dextents, std::extents
#include <stdexcept>   // std::runtime_error, std::invalid_argument
#include <string>      // std::string
#include <type_traits> // std::type_identity_t
#include <utility>     // std::move
#include <vector>      // std::vector (scratch storage in det / lu_decomp)

namespace hd::ga {

/////////////////////////////////////////////////////////////////////////////////////////
// Solver_error: thrown on a malformed input (mismatched sizes, an empty matrix for
// lu_decomp), and by lu_decomp for a matrix with an all-zero ROW. Nothing else about
// singularity raises it: see lu_decomp.
//
// Caught locally in det() (a zero row -> returns 0). Callers that must refuse a
// numerically singular matrix test it themselves, RELATIVELY -- get_inertia_inverse
// compares |det| against Hadamard's bound -- because no single threshold inside the LU
// separates a singular system from a well-posed but ill-scaled or nearly dependent one.
/////////////////////////////////////////////////////////////////////////////////////////
struct Solver_error : std::runtime_error {
    explicit Solver_error(char const* msg) : std::runtime_error(msg) {}
    explicit Solver_error(std::string const& msg) : std::runtime_error(msg) {}
};


/////////////////////////////////////////////////////////////////////////////////////////
// LU decomposition with partial pivoting (Crout's algorithm with row pivoting).
//
//   a    - n×n matrix; on exit, contains L (below diag, unit diagonal implicit)
//          and U (on/above diag) packed in place.
//   perm - length-n permutation vector recording row swaps.
//
// SINGULAR INPUT: throws Solver_error only for an all-zero row. A pivot that vanishes
// during the elimination is replaced by 1e-20 and the factorization goes on, so a
// singular matrix yields a factorization -- and lu_solve a solution scaled by that
// pivot's reciprocal (measured: [[1,1],[1,1]] x = [1,2] gives x = [1e20, -1e20]).
// This is deliberate and relied upon: a legitimately tiny pivot looks the same as a
// substituted one to any fixed threshold, and the library hands the LU such systems
// on purpose -- a contact impact map whose two constraint rows differ by 2e-10 has a
// pivot of (2e-10)^2 and a correct solution, and a stencil matrix with columns scaled
// by its node spacing has pivot ratios down to 1e-49 and correct weights.
// (Measured over the test suites, 2026-10-15: well-posed solves keep
// min|U_ii|/max|U_ii| above 1e-9; the near-dependent and scaled ones fall to
// 1e-17..1e-49, interleaved with the truly singular ones.)
/////////////////////////////////////////////////////////////////////////////////////////
inline void lu_decomp(std::mdspan<double, std::dextents<size_t, 2>> a,
                      std::mdspan<int, std::dextents<size_t, 1>> perm)
{
    if (a.extent(0) != a.extent(1) || a.extent(0) != perm.extent(0)) {
        throw Solver_error("hd::ga::lu_decomp: matrix is non-square or "
                           "permutation-vector size incompatible.");
    }
    if (a.extent(0) == 0) throw Solver_error("hd::ga::lu_decomp: empty matrix.");

    constexpr double TINY = 1.e-20;
    int const ubound = static_cast<int>(a.extent(0)) - 1;

    // Per-row scaling factors (for implicit pivoting).
    std::vector<double> vv(a.extent(0));
    for (int i = 0; i <= ubound; ++i) {
        double aamax = 0.0;
        for (int j = 0; j <= ubound; ++j) {
            if (std::abs(a[i, j]) > aamax) aamax = std::abs(a[i, j]);
        }
        if (aamax == 0.0) {
            throw Solver_error("hd::ga::lu_decomp: singular matrix.");
        }
        vv[i] = 1.0 / aamax;
    }

    int imax = 0;
    for (int j = 0; j <= ubound; ++j) {
        if (j > 0) {
            for (int i = 0; i <= j - 1; ++i) {
                double sum = a[i, j];
                if (i > 0) {
                    for (int k = 0; k <= i - 1; ++k)
                        sum -= a[i, k] * a[k, j];
                    a[i, j] = sum;
                }
            }
        }
        double aamax = 0.0;
        for (int i = j; i <= ubound; ++i) {
            double sum = a[i, j];
            if (j > 0) {
                for (int k = 0; k <= j - 1; ++k)
                    sum -= a[i, k] * a[k, j];
                a[i, j] = sum;
            }
            double const dum = vv[i] * std::abs(sum);
            if (dum >= aamax) {
                imax = i;
                aamax = dum;
            }
        }
        if (j != imax) {
            for (int k = 0; k <= ubound; ++k) {
                double const dum = a[imax, k];
                a[imax, k] = a[j, k];
                a[j, k] = dum;
            }
            vv[imax] = vv[j];
        }
        perm[j] = imax;
        if (j != ubound) {
            if (a[j, j] == 0.0) a[j, j] = TINY;
            double const dum = 1.0 / a[j, j];
            for (int i = j + 1; i <= ubound; ++i)
                a[i, j] *= dum;
        }
    }
    if (a[ubound, ubound] == 0.0) a[ubound, ubound] = TINY;
}


/////////////////////////////////////////////////////////////////////////////////////////
// Back-substitution for the LU factorization produced by lu_decomp().
//
//   a    - LU-decomposed matrix from lu_decomp().
//   perm - permutation vector from lu_decomp().
//   b    - right-hand side; on exit, contains the solution x of A*x = b.
//
// Cheap to repeat for many right-hand sides against the same factorization.
/////////////////////////////////////////////////////////////////////////////////////////
inline void lu_backsubs(std::mdspan<double const, std::dextents<size_t, 2>> a,
                        std::mdspan<int const, std::dextents<size_t, 1>> perm,
                        std::mdspan<double, std::dextents<size_t, 1>> b)
{
    if (a.extent(0) != a.extent(1) || a.extent(0) != perm.extent(0) ||
        a.extent(0) != b.extent(0)) {
        throw Solver_error("hd::ga::lu_backsubs: matrix non-square, or "
                           "permutation / right-hand side size incompatible.");
    }

    int const ubound = static_cast<int>(a.extent(0)) - 1;

    int ii = -1; // sentinel: index of first non-zero element seen so far
    for (int i = 0; i <= ubound; ++i) {
        int const ll = perm[i];
        double sum = b[ll];
        b[ll] = b[i];
        if (ii != -1) {
            for (int j = ii; j <= i - 1; ++j)
                sum -= a[i, j] * b[j];
        }
        else if (sum != 0.0) {
            ii = i;
        }
        b[i] = sum;
    }

    for (int i = ubound; i >= 0; --i) {
        double sum = b[i];
        if (i < ubound) {
            for (int j = i + 1; j <= ubound; ++j)
                sum -= a[i, j] * b[j];
        }
        b[i] = sum / a[i, i];
    }
}


/////////////////////////////////////////////////////////////////////////////////////////
// Convenience: solve a small dense system A x = b given as flat ROW-MAJOR std::vector
// (A has n*n entries, b has n). Wraps lu_decomp + lu_backsubs -- the factorization is
// done in double, then cast back to T -- so the solver lives in ONE place for both 2D and
// 3D rigid-body physics (the joint-space mass matrix in forward dynamics). Returns x.
// Throws Solver_error only for an all-zero row; any other singular matrix returns a
// solution scaled by the reciprocal of a tiny pivot (see lu_decomp). A caller that must
// refuse such a system tests it relatively before or after the solve.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> lu_solve(std::vector<T> const& A_in, std::vector<T> const& b_in, size_t n)
{
    if (A_in.size() != n * n || b_in.size() != n) {
        throw Solver_error("hd::ga::lu_solve: A must have n * n entries and b n.");
    }
    std::vector<double> a(n * n), b(n);
    for (size_t i = 0; i < n * n; ++i)
        a[i] = static_cast<double>(A_in[i]);
    for (size_t i = 0; i < n; ++i)
        b[i] = static_cast<double>(b_in[i]);

    std::vector<int> perm(n);
    std::mdspan<double, std::dextents<size_t, 2>> am(a.data(), n, n);
    std::mdspan<int, std::dextents<size_t, 1>> pm(perm.data(), n);
    lu_decomp(am, pm);

    std::mdspan<double const, std::dextents<size_t, 2>> ac(a.data(), n, n);
    std::mdspan<int const, std::dextents<size_t, 1>> pc(perm.data(), n);
    std::mdspan<double, std::dextents<size_t, 1>> bm(b.data(), n);
    lu_backsubs(ac, pc, bm);

    std::vector<T> x(n);
    for (size_t i = 0; i < n; ++i)
        x[i] = static_cast<T>(b[i]);
    return x;
}


/////////////////////////////////////////////////////////////////////////////////////////
// Tridiagonal solve (Thomas algorithm): forward elimination + back substitution.
//
//     a[i] x_{i-1} + b[i] x_i + c[i] x_{i+1} = d[i]
//
// with a[0] and c[n-1] outside the matrix and ignored. The three diagonals are given
// as separate length-n vectors -- the n*n matrix is never formed.
//
// This is the solver the COMPACT (Pade) finite-difference schemes ask for. A compact
// scheme states the derivative implicitly, coupling its values at i-1, i and i+1, so
// evaluating one over a grid IS a tridiagonal system: one row per node, three entries
// each. Routing that through lu_decomp/lu_backsubs would build the full n*n matrix and
// factor it in O(n^3) to recover an O(n) answer -- for a 10^3-node grid, ~10^6 stored
// doubles and ~10^9 operations in place of ~10^4. Hence this one, which allocates two
// length-n work vectors and touches each row twice.
//
// The rhs and the solution are a GENERIC type: the coefficients are scalars while the
// unknowns may be multivectors (the derivative of a multivector field at every node).
// Only T + T and double * T are required of it -- which is why the elimination below
// adds (-a[i]) * x rather than subtracting, T needing no operator-.
//
// NO PIVOTING is done. That is what makes the algorithm O(n), and it is safe here
// because the systems this serves are DIAGONALLY DOMINANT -- for the compact first
// derivative |2/3| > |1/6| + |1/6|, for the second |5/6| > 2*|1/12|, and a
// discretized diffusion operator is dominant by construction. Dominance also bounds
// the multipliers, so no growth factor appears. A pivot that collapses anyway means
// the system is not of that kind, and throws rather than returning noise.
//
// -------------------------------------------------------------------------------------
// BOUNDARY ROWS -- how the first and last rows are built
// -------------------------------------------------------------------------------------
//
// The caller assembles a, b, c and d; this routine applies no boundary conditions of
// its own. The ONE rule it imposes is the band: row i may reference columns i-1, i and
// i+1 and nothing else. Interior rows of a 3-point stencil satisfy that automatically.
// The first and last rows do not, because a centred stencil has no neighbour to one
// side, so each needs a deliberate choice. The four that come up:
//
// 1.) DIRICHLET, as an identity row (simplest; the boundary node stays an unknown).
//     Give the row the trivial equation u_0 = g_0:
//
//         a[0] = 0      b[0] = 1      c[0] = 0      d[0] = g_0
//
//     Indexing stays 1:1 with the grid and the solution comes back including the
//     boundary values. It also makes that row strictly dominant, which is what braces
//     an interior that is only weakly so. This is what fd_derivative() does, and the
//     route to reach for unless the extra unknown is a problem.
//
// 2.) DIRICHLET, by ELIMINATION (the boundary node is not an unknown at all).
//     Solve for the interior only. Row 1's coefficient a[1] multiplies the KNOWN u_0,
//     so move that product to the right-hand side and zero the coefficient:
//
//         d[1] -= a[1] * g_0        a[1] = 0
//         d[n-2] -= c[n-2] * g_1    c[n-2] = 0
//
//     (with the system then assembled over the interior nodes alone). The minus sign
//     is the whole content of "bringing a known term to the other side": the equation
//     reads sum_k coeff_k u_k = rhs, so a term whose u is known leaves the left side
//     as MINUS its contribution. Both routes give the same interior values -- a test
//     in ga_stencil_test.cpp solves one problem both ways and compares.
//
// 3.) NEUMANN -- a derivative is prescribed, so the row IS a one-sided fd stencil,
//     and this is where the band rule bites. The 2-point one-sided stencil for u'
//     touches columns 0 and 1 and fits as it stands. The 2nd-order one-sided stencil
//     touches columns 0, 1 AND 2 -- one column too many. Restore the band with a
//     single step of Gaussian elimination against row 1, the only other row that
//     touches column 2:
//
//         f = w_2 / c[1]                          [w_2 = the out-of-band weight]
//         b[0] = w_0 - f * a[1]
//         c[0] = w_1 - f * b[1]
//         d[0] = g_0 - f * d[1]                   [g_0 = the prescribed derivative]
//
//     and symmetrically at the far end against row n-2. This is the general answer
//     whenever ONE row overhangs the band by a column, Neumann or not.
//
//     What it does NOT buy is accuracy, and it is worth being clear about that: a
//     boundary row one order below the interior scheme does not generally cost global
//     order. Measured on the advection-diffusion problem in ga_stencil_test.cpp, the
//     folded 2nd-order row and the plain 1st-order 2-point row BOTH converge at rate
//     2.00, and the 2-point row is the more accurate of the two by ~1.6x. So reach
//     for the elimination when the wide row is what you have -- not in the
//     expectation that a higher-order flux row will improve the solution. A ghost
//     node is the other classical answer and needs no elimination, at the cost of one
//     extra unknown.
//
// 4.) IMPLICITLY, by a BC-AWARE STENCIL -- the boundary condition built into the
//     boundary row's stencil rather than stated as a row of its own. A prescribed
//     derivative IS supplied derivative data, which is what make_scheme()'s aux_nodes
//     argument takes (ga_usr_fd.hpp), so the stencil is generated knowing it:
//
//         auto sc = make_scheme(x[0], 2, {x[0], x[1]}, {x[0]}, {x[0]});
//         //                            ^ f samples    ^ lhs   ^ f' supplied here
//
//     The prescribed value g_0 then enters the right-hand side through sc.aux_weights
//     and the u-columns stay on the left:
//
//         u''(x_0) = sc.weights[0] u_0 + sc.weights[1] u_1 + sc.aux_weights[0] g_0
//
//     What this buys is FOOTPRINT: one supplied derivative value is worth one node.
//     u'' from {x_0, x_1} plus a prescribed u'(x_0) is 1st order and touches columns
//     0 and 1; the plain one-sided u'' needs {x_0, x_1, x_2} for the same order and
//     overhangs the band. Supplying the condition is therefore the way to make a
//     boundary row fit the three diagonals WITHOUT the elimination of recipe 3 --
//     and it holds one order up too: 3 f-nodes plus u'(x_0) reach 2nd order where the
//     plain form needs 4. A homogeneous condition (u' = 0, the reflective boundary)
//     is the same construction with g_0 = 0, where the rhs term simply drops out.
//
// The same four apply to any operator assembled this way -- the shape of the boundary
// row is a property of the boundary condition, not of the equation being discretized.
// On grids of one to three dimensions the boundary kinds dirichlet and neumann
// (ga_usr_grid.hpp) build these rows themselves -- recipe 2 for a dirichlet end, recipe
// 4 with two nodes for a neumann end -- and grid_poisson_solve (ga_usr_poisson.hpp)
// solves with them.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> tridiag_solve(std::vector<double> const& a, std::vector<double> const& b,
                             std::vector<double> const& c, std::vector<T> const& d)
{
    size_t const n = b.size();
    if (n < 2 || a.size() != n || c.size() != n || d.size() != n) {
        throw Solver_error("hd::ga::tridiag_solve: diagonals and rhs must have the "
                           "same length n >= 2.");
    }

    // a pivot is judged against the size of the row it came from, so the test means
    // the same thing whatever the system is scaled in
    auto checked_pivot = [&](double piv, size_t i) {
        double const row = (i > 0 ? std::abs(a[i]) : 0.0) + std::abs(b[i]) +
                           (i + 1 < n ? std::abs(c[i]) : 0.0);
        if (!(std::abs(piv) > 1.0e-14 * row)) { // (refuses NaN and a row of zeros too)
            throw Solver_error("hd::ga::tridiag_solve: vanishing pivot -- the system "
                               "is singular or not diagonally dominant.");
        }
        return piv;
    };

    std::vector<double> cp(n, 0.0); // eliminated super-diagonal
    std::vector<T> dp(n, T{});      // eliminated right-hand side

    // forward elimination -- sweep down, removing the sub-diagonal
    double piv = checked_pivot(b[0], 0);
    cp[0] = c[0] / piv;
    dp[0] = (1.0 / piv) * d[0];
    for (size_t i = 1; i < n; ++i) {
        piv = checked_pivot(b[i] - a[i] * cp[i - 1], i);
        cp[i] = c[i] / piv;
        dp[i] = (1.0 / piv) * (d[i] + (-a[i]) * dp[i - 1]);
    }

    // back substitution -- sweep up
    std::vector<T> x(n, T{});
    x[n - 1] = dp[n - 1];
    for (size_t i = n - 1; i-- > 0;) {
        x[i] = dp[i] + (-cp[i]) * x[i + 1];
    }
    return x;
}


// The factorization primitives live in hd::ga::detail: they are the machinery behind
// matrix_rank / minnorm_solve / nullspace_basis, not API (and a struct of public
// fields would otherwise be picked up by the binding generator).
namespace detail {

/////////////////////////////////////////////////////////////////////////////////////////
// Rank-revealing QR: Householder reflections with column pivoting on an m x n matrix
// (flat ROW-MAJOR, double). On return `qr` holds R on and above the diagonal and the
// Householder vectors below it (unit leading entry implicit), `tau` the reflector
// scalars, `perm` the column permutation (A P = Q R, column k of A P is column perm[k]
// of A), and `rank` the numerical rank: the first k with |R_kk| <= rtol * |R_00|,
// R_00 being the largest-norm column's pivot. Column pivoting is what makes the
// diagonal of R reveal the rank -- it moves the largest remaining column to the front
// at every step, so a negligible pivot means every remaining column is negligible.
//
// This is the factorization the library reaches for wherever the rank of a map is in
// question: a constraint Jacobian at a singular configuration (a knee lock, a contact
// transition -- Featherstone's varying rank), a redundant task, a screw system's
// dimension. It replaces "throw on rank deficiency" with a rank DETERMINATION and a
// minimum-norm answer (see lstsq_solve). Householder rather than Gram-Schmidt because it
// is backward stable; QR rather than SVD because rank, a null-space basis and a
// minimum-norm solve need no singular values, and the SVD's extra work would buy only
// the manipulability ellipsoid, which belongs to a separate step.
/////////////////////////////////////////////////////////////////////////////////////////
// A caller that knows the rank from elsewhere passes it as max_rank: the factorization
// ends there, whatever is left of the columns.
struct qr_factor {
    std::vector<double> qr;   // m x n row-major: R above the diagonal, reflectors below
    std::vector<double> tau;  // reflector scalars, length min(m, n)
    std::vector<size_t> perm; // column permutation, length n
    size_t m{0}, n{0};
    size_t rank{0};
};

inline constexpr size_t any_rank = std::numeric_limits<size_t>::max();

inline qr_factor qr_decomp(std::vector<double> A, size_t m, size_t n,
                           double rtol = 1.0e-12, size_t max_rank = any_rank)
{
    if (A.size() != m * n) {
        throw Solver_error("hd::ga::qr_decomp: matrix size does not match m x n.");
    }
    qr_factor f;
    f.m = m;
    f.n = n;
    f.qr = std::move(A);
    size_t const kmax = std::min(m, n);
    f.tau.assign(kmax, 0.0);
    f.perm.resize(n);
    for (size_t j = 0; j < n; ++j)
        f.perm[j] = j;
    auto& a = f.qr;

    // squared column norms of the remaining submatrix, for the pivot choice
    std::vector<double> cn(n, 0.0);
    for (size_t j = 0; j < n; ++j)
        for (size_t i = 0; i < m; ++i)
            cn[j] += a[i * n + j] * a[i * n + j];

    double r00 = 0.0;
    f.rank = kmax;
    for (size_t k = 0; k < kmax; ++k) {
        // pivot: the column of largest remaining norm (recomputed from scratch -- these
        // matrices are small, and downdating norms is where pivoted QR goes wrong)
        size_t p = k;
        double best = -1.0;
        for (size_t j = k; j < n; ++j) {
            double s = 0.0;
            for (size_t i = k; i < m; ++i)
                s += a[i * n + j] * a[i * n + j];
            cn[j] = s;
            if (s > best) {
                best = s;
                p = j;
            }
        }
        if (p != k) {
            for (size_t i = 0; i < m; ++i)
                std::swap(a[i * n + k], a[i * n + p]);
            std::swap(f.perm[k], f.perm[p]);
            std::swap(cn[k], cn[p]);
        }
        // Householder reflector for column k, rows k..m-1
        double alpha = std::sqrt(best);
        if (k == 0) r00 = alpha;
        if (alpha <= rtol * r00 || k == max_rank) {
            // every remaining column is negligible: the rank is k
            f.rank = k;
            for (size_t kk = k; kk < kmax; ++kk)
                f.tau[kk] = 0.0;
            break;
        }
        if (a[k * n + k] > 0.0) alpha = -alpha; // v = x - alpha e_1 without cancellation
        double const v0 = a[k * n + k] - alpha;
        // scale the reflector so its leading entry is 1: v = (1, a[k+1..]/v0)
        for (size_t i = k + 1; i < m; ++i)
            a[i * n + k] /= v0;
        f.tau[k] = -v0 / alpha; // H = I - tau v v^T with v_0 = 1
        a[k * n + k] = alpha;   // R_kk
        // apply H to the remaining columns
        for (size_t j = k + 1; j < n; ++j) {
            double s = a[k * n + j];
            for (size_t i = k + 1; i < m; ++i)
                s += a[i * n + k] * a[i * n + j];
            s *= f.tau[k];
            a[k * n + j] -= s;
            for (size_t i = k + 1; i < m; ++i)
                a[i * n + j] -= s * a[i * n + k];
        }
    }
    return f;
}

// apply Q^T (transpose = true) or Q (false) of a factorization to a length-m vector
inline void qr_apply_q(qr_factor const& f, std::vector<double>& v, bool transpose)
{
    size_t const m = f.m, n = f.n;
    size_t const kmax = std::min(m, n);
    auto reflect = [&](size_t k) {
        if (f.tau[k] == 0.0) return;
        double s = v[k];
        for (size_t i = k + 1; i < m; ++i)
            s += f.qr[i * n + k] * v[i];
        s *= f.tau[k];
        v[k] -= s;
        for (size_t i = k + 1; i < m; ++i)
            v[i] -= s * f.qr[i * n + k];
    };
    if (transpose) { // Q^T = H_{kmax-1} ... H_0
        for (size_t k = 0; k < kmax; ++k)
            reflect(k);
    }
    else { // Q = H_0 ... H_{kmax-1} (each H is its own inverse)
        for (size_t k = kmax; k-- > 0;)
            reflect(k);
    }
}

} // namespace detail


/////////////////////////////////////////////////////////////////////////////////////////
// Numerical rank of an m x ncols matrix (flat ROW-MAJOR): the rank revealed by the
// pivoted QR at relative tolerance rtol. The library's answer to "how many independent
// constraints / how much mobility here" -- Featherstone's r in mobility = n - r.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
size_t matrix_rank(std::vector<T> const& A, size_t rows, size_t ncols,
                   double rtol = 1.0e-12)
{
    if (A.size() != rows * ncols) {
        throw Solver_error("hd::ga::matrix_rank: A must have rows * ncols entries.");
    }
    if (rows == 0 || ncols == 0) return 0;
    std::vector<double> a(rows * ncols);
    for (size_t i = 0; i < rows * ncols; ++i)
        a[i] = static_cast<double>(A[i]);
    return detail::qr_decomp(std::move(a), rows, ncols, rtol).rank;
}

/////////////////////////////////////////////////////////////////////////////////////////
// Minimum-norm least-squares solve of A x = b for ANY shape and rank, through a complete
// orthogonal decomposition: pivoted QR of A gives A P = Q [R11 R12; 0 0] with R11 the
// r x r leading block (r = rank); a second, unpivoted QR of [R11 R12]^T gives
// [R11 R12] = L Z^T with L lower-triangular r x r and Z orthonormal n x r, so
//
//     A P = Q [L Z^T; 0]      x = P Z L^-1 (Q^T b)_{1:r}
//
// is the solution of least residual and, among those, of least norm -- the Moore-Penrose
// answer A^+ b, at every rank. Where r = n the second QR is skipped (the solution is
// then plain back-substitution). This is what makes a mechanism survive a singular
// configuration: the solve returns a finite, continuous answer instead of throwing or
// inflating. Returns x (length ncols); writes the rank if `rank_out` is non-null. A
// caller that has decided the rank already passes it as `max_rank`.
/////////////////////////////////////////////////////////////////////////////////////////
namespace detail {

// The complete orthogonal decomposition the three functions below share: the pivoted
// QR of A and, at a rank drop, the second QR of [R11 R12]^T. Factored ONCE, it answers
// A^+ b for any number of right-hand sides (cod_solve) and yields the null space; the
// column-by-column pseudo-inverse used to pay the whole factorization per column.
struct cod_factor {
    qr_factor f; // A P = Q R
    qr_factor g; // [R11 R12]^T = Q_g R_g, present only when 0 < rank < n
    size_t m{0}, n{0};
};

// completes the pivoted QR of A
inline cod_factor cod_decomp(qr_factor f)
{
    cod_factor c;
    size_t const n = f.n, r = f.rank;
    c.m = f.m;
    c.n = n;
    c.f = std::move(f);
    if (r > 0 && r < n) {
        // T = [R11 R12] (r x n); factor T^T = Z L^T
        std::vector<double> Tt(n * r, 0.0); // n x r row-major
        for (size_t i = 0; i < r; ++i)
            for (size_t j = i; j < n; ++j)
                Tt[j * r + i] = c.f.qr[i * n + j];
        c.g = qr_decomp(std::move(Tt), n, r, 0.0);
    }
    return c;
}

inline cod_factor cod_decomp(std::vector<double> a, size_t m, size_t n, double rtol,
                             size_t max_rank = any_rank)
{
    return cod_decomp(qr_decomp(std::move(a), m, n, rtol, max_rank));
}

// A^+ b for one right-hand side (length m), in the original column order
inline std::vector<double> cod_solve(cod_factor const& c, std::vector<double> bb)
{
    size_t const r = c.f.rank, ncols = c.n;
    std::vector<double> x(ncols, 0.0);
    if (r == 0) return x;

    qr_apply_q(c.f, bb, true);         // c = Q^T b; only the first r entries matter
    std::vector<double> y(ncols, 0.0); // the solution in the permuted column order

    if (r == ncols) {
        // full column rank: back-substitute R11 y = c
        for (size_t i = r; i-- > 0;) {
            double s = bb[i];
            for (size_t j = i + 1; j < r; ++j)
                s -= c.f.qr[i * ncols + j] * y[j];
            y[i] = s / c.f.qr[i * ncols + i];
        }
    }
    else {
        // rank-deficient / underdetermined, through the second factorization. T has
        // full row rank r, so the threshold 0 keeps every column -- but qr_decomp
        // still PIVOTS them: T^T P = Q R, column i of T^T P being column perm[i] of T^T.
        // Hence T = P R^T Q^T, and T y = c becomes R^T w = P^T c with w = (Q^T y)_{1:r},
        // where (P^T c)_i = c_{perm[i]}: the right-hand side is read in the PIVOTED order
        // (forward substitution on the transposed upper factor). The inverse reading,
        // c_{perm[i]} = bb_i, agrees only when the permutation is its own inverse (the
        // identity, one swap) and otherwise returns a y that does not solve T y = c.
        qr_factor const& g = c.g;
        std::vector<double> cc(r);
        for (size_t i = 0; i < r; ++i)
            cc[i] = bb[g.perm[i]];
        std::vector<double> w(r, 0.0);
        for (size_t i = 0; i < r; ++i) {
            double s = cc[i];
            for (size_t j = 0; j < i; ++j)
                s -= g.qr[j * r + i] * w[j];
            w[i] = s / g.qr[i * r + i];
        }
        // y = Z w = Q_g [w; 0]  (Q_g is ncols x ncols, Z its first r columns)
        std::vector<double> yy(ncols, 0.0);
        for (size_t i = 0; i < r; ++i)
            yy[i] = w[i];
        qr_apply_q(g, yy, false);
        y = yy;
    }
    // undo the column permutation of the first factorization
    for (size_t k = 0; k < ncols; ++k)
        x[c.f.perm[k]] = y[k];
    return x;
}

} // namespace detail

template <typename T>
std::vector<T> minnorm_solve(std::vector<T> const& A, std::vector<T> const& b,
                             size_t ncols, size_t* rank_out = nullptr,
                             double rtol = 1.0e-12, size_t max_rank = detail::any_rank)
{
    size_t const m = b.size();
    if (A.size() != m * ncols) {
        throw Solver_error(
            "hd::ga::minnorm_solve: A must have b.size() * ncols entries.");
    }
    std::vector<double> a(m * ncols), bb(m);
    for (size_t i = 0; i < m * ncols; ++i)
        a[i] = static_cast<double>(A[i]);
    for (size_t i = 0; i < m; ++i)
        bb[i] = static_cast<double>(b[i]);

    detail::cod_factor const c =
        detail::cod_decomp(std::move(a), m, ncols, rtol, max_rank);
    if (rank_out) *rank_out = c.f.rank;
    auto const y = detail::cod_solve(c, std::move(bb));
    std::vector<T> x(ncols, T(0));
    for (size_t k = 0; k < ncols; ++k)
        x[k] = static_cast<T>(y[k]);
    return x;
}

/////////////////////////////////////////////////////////////////////////////////////////
// The Moore-Penrose pseudo-inverse A^+ of an m x ncols matrix (flat ROW-MAJOR), as an
// ncols x m matrix, from ONE complete orthogonal decomposition: column i of A^+ is
// minnorm_solve(A, e_i), bit for bit, at a single factorization instead of m of them.
// For the map that a controller inverts every tick (a torque -> acceleration matrix, a
// Jacobian) that is the difference between m QR factorizations and one. Writes the
// rank if `rank_out` is non-null, and the null space of A -- nullspace_basis's answer,
// from the same decomposition -- if `nullspace_out` is: a caller that needs both asks
// here and factors once.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> pseudo_inverse(std::vector<T> const& A, size_t rows, size_t ncols,
                              size_t* rank_out = nullptr, double rtol = 1.0e-12,
                              std::vector<T>* nullspace_out = nullptr)
{
    if (A.size() != rows * ncols) {
        throw Solver_error("hd::ga::pseudo_inverse: A must have rows * ncols entries.");
    }
    std::vector<double> a(rows * ncols);
    for (size_t i = 0; i < rows * ncols; ++i)
        a[i] = static_cast<double>(A[i]);
    detail::cod_factor const c = detail::cod_decomp(std::move(a), rows, ncols, rtol);
    if (rank_out) *rank_out = c.f.rank;
    std::vector<T> P(ncols * rows, T(0));
    for (size_t i = 0; i < rows; ++i) {
        std::vector<double> e(rows, 0.0);
        e[i] = 1.0;
        auto const x = detail::cod_solve(c, std::move(e));
        for (size_t k = 0; k < ncols; ++k)
            P[k * rows + i] = static_cast<T>(x[k]);
    }
    // the null space of the SAME decomposition, on request: what nullspace_basis(A,
    // rows, ncols, nullptr, rtol) returns, bit for bit, without factoring A again
    if (nullspace_out) {
        size_t const r = c.f.rank, k = ncols - r;
        nullspace_out->assign(ncols * k, T(0));
        for (size_t cc = 0; cc < k; ++cc) {
            std::vector<double> e(ncols, 0.0);
            e[r + cc] = 1.0;
            if (r > 0) detail::qr_apply_q(c.g, e, false);
            for (size_t j = 0; j < ncols; ++j)
                (*nullspace_out)[c.f.perm[j] * k + cc] = static_cast<T>(e[j]);
        }
    }
    return P;
}

/////////////////////////////////////////////////////////////////////////////////////////
// Orthonormal basis of the null space of an m x ncols matrix A: the ncols - rank
// vectors z with A z = 0, returned as an ncols x (ncols - rank) ROW-MAJOR matrix (one
// basis vector per column). From the complete orthogonal decomposition above, they are
// the trailing columns of Z, i.e. Q of the second factorization applied to the unit
// vectors e_r .. e_{ncols-1}, permuted back. Empty for full column rank. This is the
// redundancy of a task (the motions a Jacobian cannot see) and, for a screw system, the
// reciprocal system's dimension count.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> nullspace_basis(std::vector<T> const& A, size_t rows, size_t ncols,
                               size_t* rank_out = nullptr, double rtol = 1.0e-12,
                               size_t max_rank = detail::any_rank)
{
    if (A.size() != rows * ncols) {
        throw Solver_error("hd::ga::nullspace_basis: A must have rows * ncols entries.");
    }
    std::vector<double> a(rows * ncols);
    for (size_t i = 0; i < rows * ncols; ++i)
        a[i] = static_cast<double>(A[i]);
    detail::cod_factor const cod =
        detail::cod_decomp(std::move(a), rows, ncols, rtol, max_rank);
    size_t const r = cod.f.rank;
    if (rank_out) *rank_out = r;
    size_t const k = ncols - r;
    std::vector<T> N(ncols * k, T(0));
    if (k == 0) return N;
    // the null space of T = [R11 R12] is spanned by the last ncols - r columns of Q_g
    // (r == 0: every unit vector). The second factorization is made once, in
    // cod_decomp -- until 2026-09-23 it was redone for every basis vector.
    for (size_t c = 0; c < k; ++c) {
        std::vector<double> e(ncols, 0.0);
        e[r + c] = 1.0;
        if (r > 0) detail::qr_apply_q(cod.g, e, false);
        for (size_t j = 0; j < ncols; ++j)
            N[cod.f.perm[j] * k + c] = static_cast<T>(e[j]);
    }
    return N;
}

/////////////////////////////////////////////////////////////////////////////////////////
// Least-squares / minimum-norm dense solve of a (possibly non-square) system A x = b,
// where A is m x ncols (flat ROW-MAJOR, m = b.size()). Returns x (length ncols).
//
// Without damping this IS the Moore-Penrose solution A^+ b at every shape and rank,
// through the rank-revealing QR (minnorm_solve): square, underdetermined
// (minimum-norm), overdetermined (least-squares) and rank-deficient inputs are one
// case. A rank-deficient input no longer throws -- it gets the finite, continuous
// minimum-norm answer, which is what a mechanism passing through a singular
// configuration needs; ask matrix_rank() when the rank itself is the question.
//
// `damping` (default 0 = off) selects the OTHER route: Tikhonov regularization of the
// normal equations, adding lambda^2 = damping * trace(Gram)/rows to the diagonal before
// the shared LU. That trades exactness for a damped, continuous answer -- the standard
// damped-least-squares / Levenberg step -- and is kept because it is a different
// estimator, not a worse implementation of the same one: near a singularity the damped
// step stays bounded where the pseudo-inverse step (finite, but the inverse of a small
// pivot) grows. The scaling is relative to the Gram trace so one damping value works
// across problem scales. It applies at every shape: a square A takes the normal-equation
// route of the overdetermined case, (A^T A + lambda^2 I) x = A^T b. (Until 2026-10-27 a
// square A ignored the damping, although a square system near a singularity is where
// nullspace_project() advises it.)
//
// Domain- and dimension-agnostic (pure linear algebra over T): used by the closed-loop
// constraint solver for the position Newton step (A = constraint Jacobian G, b = -g), the
// velocity / acceleration distribution, and the velocity projection -- in both 2D and 3D,
// and available to any other caller (it carries no GA or physics knowledge).
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> lstsq_solve(std::vector<T> const& A, std::vector<T> const& b, size_t ncols,
                           double damping = 0.0)
{
    size_t const m = b.size();
    if (A.size() != m * ncols) {
        throw Solver_error("hd::ga::lstsq_solve: A must have b.size() * ncols entries.");
    }
    if (damping <= 0.0) return minnorm_solve(A, b, ncols);

    // add lambda^2 = damping * trace(G)/n to the diagonal of an n x n Gram matrix
    auto const regularize = [damping](std::vector<T>& G, size_t n) {
        T tr = T(0);
        for (size_t i = 0; i < n; ++i)
            tr += G[i * n + i];
        T const lam2 = T(damping) * tr / T(n);
        for (size_t i = 0; i < n; ++i)
            G[i * n + i] += lam2;
    };
    // no rank test is needed below: with damping > 0 the regularized Gram matrix is
    // positive definite, and an A of zeros has zero rows, which lu_decomp refuses

    if (ncols > m) {
        // minimum-norm: solve (A A^T) y = b (m x m), then x = A^T y
        std::vector<T> AAt(m * m, T(0));
        for (size_t i = 0; i < m; ++i)
            for (size_t j = 0; j < m; ++j) {
                T s = T(0);
                for (size_t k = 0; k < ncols; ++k)
                    s += A[i * ncols + k] * A[j * ncols + k];
                AAt[i * m + j] = s;
            }
        regularize(AAt, m);
        std::vector<T> const y = lu_solve(AAt, b, m);
        std::vector<T> x(ncols, T(0));
        for (size_t k = 0; k < ncols; ++k) {
            T s = T(0);
            for (size_t i = 0; i < m; ++i)
                s += A[i * ncols + k] * y[i];
            x[k] = s;
        }
        return x;
    }
    // square or overdetermined: normal equations (A^T A) x = A^T b (ncols x ncols)
    std::vector<T> AtA(ncols * ncols, T(0)), Atb(ncols, T(0));
    for (size_t a = 0; a < ncols; ++a) {
        for (size_t i = 0; i < m; ++i)
            Atb[a] += A[i * ncols + a] * b[i];
        for (size_t bb = 0; bb < ncols; ++bb) {
            T s = T(0);
            for (size_t i = 0; i < m; ++i)
                s += A[i * ncols + a] * A[i * ncols + bb];
            AtA[a * ncols + bb] = s;
        }
    }
    regularize(AtA, ncols);
    return lu_solve(AtA, Atb, ncols);
}


/////////////////////////////////////////////////////////////////////////////////////////
// BOUNDED-VARIABLE least squares: the minimiser of ||A x - b|| subject to a BOX on the
// decision variables, lo <= x <= hi. A (m x ncols, flat ROW-MAJOR), b (length m), and
// lo / hi (length ncols; +-infinity where a variable is unbounded, which is the neutral
// value and reduces the answer to lstsq_solve's).
//
// WHY THIS AND NOT A CLAMP. Solving unconstrained and then cutting each variable to its
// bound is one comparison per variable and it answers a DIFFERENT question: the cut
// vector is no longer the least-squares solution of anything, so whatever the residual
// was arranged to express is silently lost. This returns the constrained optimum
// instead, and for a BOX it is not an approximation of the quadratic program -- it IS
// the quadratic program's answer, reached in finitely many steps.
//
// HOW (the classical active-set method, Stark & Parker): hold each variable either FREE
// or AT a bound; solve the free columns alone against the residual the bound-held ones
// leave (dropping columns -- which is why minnorm_solve taking the matrix by column
// count is all that was needed); if a free variable lands outside its box, walk along
// the segment to the first bound it crosses and hold it there; when every free variable
// is inside, read the gradient g = A^T (A x - b) and RELEASE any held variable whose
// gradient says the residual would fall if it came off its bound. Each release strictly
// decreases the residual, so it terminates -- in exact arithmetic. In rounding the same
// held set can come back, and there it ends: at the optimum, see the release below.
// `max_iter` is a guard, not part of the method, `iters_out` reports what it actually
// took, and EXHAUSTING it throws: a point the iteration did not settle on is not an
// answer, and returned silently it reads as one (2026-09-24: seven levels of a consumer's
// stack ran to the cap unnoticed).
//
// WHAT IT DOES NOT DO, so the boundary is known in advance: the box is on the VARIABLES.
// A constraint that couples them -- a friction cone, a centre-of-pressure polygon, a
// bound on some A x rather than on x -- is a general polytope, where an active-set
// iteration can cycle and is not guaranteed to land on the optimum. That is where a
// real quadratic program earns its place.
//
// Domain- and dimension-agnostic (pure linear algebra over T), like the rest of this
// file: it carries no GA and no physics knowledge.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> bvls_solve(std::vector<T> const& A, std::vector<T> const& b, size_t ncols,
                          std::vector<T> const& lo, std::vector<T> const& hi,
                          size_t* iters_out = nullptr, size_t max_iter = 0)
{
    size_t const m = b.size();
    if (A.size() != m * ncols) {
        throw Solver_error("hd::ga::bvls_solve: A must have b.size() * ncols entries.");
    }
    if (lo.size() != ncols || hi.size() != ncols) {
        throw Solver_error("hd::ga::bvls_solve: lo and hi must have ncols entries.");
    }
    for (size_t j = 0; j < ncols; ++j)
        if (!(lo[j] <= hi[j]))
            throw Solver_error("hd::ga::bvls_solve: every bound must have lo <= hi.");

    if (max_iter == 0) max_iter = 3 * ncols + 10;

    enum class state { free_var, at_lo, at_hi };
    std::vector<state> st(ncols, state::free_var);
    std::vector<T> x(ncols, T(0));

    // start feasible: a variable whose box excludes 0 begins held at the near bound
    for (size_t j = 0; j < ncols; ++j) {
        if (lo[j] > T(0)) {
            x[j] = lo[j];
            st[j] = state::at_lo;
        }
        else if (hi[j] < T(0)) {
            x[j] = hi[j];
            st[j] = state::at_hi;
        }
    }

    auto residual = [&](std::vector<T> const& v) { // r = A v - b
        std::vector<T> r(m);
        for (size_t i = 0; i < m; ++i) {
            T acc = -b[i];
            for (size_t j = 0; j < ncols; ++j)
                acc += A[i * ncols + j] * v[j];
            r[i] = acc;
        }
        return r;
    };

    std::vector<std::vector<state>> seen; // the held sets a variable was released from
    size_t used = 0;
    for (; used < max_iter; ++used) {
        // the free columns, and what the held ones leave of b
        std::vector<size_t> fr;
        for (size_t j = 0; j < ncols; ++j)
            if (st[j] == state::free_var) fr.push_back(j);

        std::vector<T> cand = x;
        if (!fr.empty()) {
            std::vector<T> Af(m * fr.size()), bf(m);
            for (size_t i = 0; i < m; ++i) {
                T held = T(0);
                for (size_t j = 0; j < ncols; ++j)
                    if (st[j] != state::free_var) held += A[i * ncols + j] * x[j];
                bf[i] = b[i] - held;
                for (size_t c = 0; c < fr.size(); ++c)
                    Af[i * fr.size() + c] = A[i * ncols + fr[c]];
            }
            std::vector<T> const xf = minnorm_solve(Af, bf, fr.size());
            for (size_t c = 0; c < fr.size(); ++c)
                cand[fr[c]] = xf[c];
        }

        // does the free solve stay inside its box?
        T step = T(1);
        size_t hit = ncols;
        bool to_lo = false;
        for (size_t const j : fr) {
            if (cand[j] < lo[j] || cand[j] > hi[j]) {
                T const target = (cand[j] < lo[j]) ? lo[j] : hi[j];
                T const denom = cand[j] - x[j];
                T const t = (denom == T(0)) ? T(0) : (target - x[j]) / denom;
                if (t < step) {
                    step = t;
                    hit = j;
                    to_lo = (cand[j] < lo[j]);
                }
            }
        }
        if (hit != ncols) { // walk to the first bound crossed and hold that variable
            for (size_t j = 0; j < ncols; ++j)
                x[j] += step * (cand[j] - x[j]);
            x[hit] = to_lo ? lo[hit] : hi[hit];
            st[hit] = to_lo ? state::at_lo : state::at_hi;
            continue;
        }
        x = cand;

        // every free variable is inside: release a held one if the gradient wants it
        // -- but only if it wants it by more than rounding. Without that floor a
        // gradient of order the residual's own error releases a variable the next solve
        // puts straight back, and the iteration walks to its guard instead of stopping
        // (measured: every system in the seeded sweep hit `max_iter`, while still
        // returning the optimum, before this floor was added).
        std::vector<T> const r = residual(x);
        // The floor has to describe the rounding carried by g = A^T r, and that is set
        // by the magnitudes that CANCELLED to form r -- |A x| and |b| -- not by |r|
        // itself. The difference only shows when the target is exactly REACHABLE: r is
        // then ~0, a floor derived from it underestimates its own noise by orders of
        // magnitude, and a held variable is released on pure rounding. The next free
        // solve puts it straight back with a zero-length step, so x never moves and the
        // iteration alternates forever -- the `max_iter` guard below then fires on an
        // instance that HAS a clean answer, and raising the cap does not help.
        // Measured on a 2x3 instance whose exact fit leaves |r| ~ 1e-14 while
        // |A| ~ 181: the noise in g was 2.7e-12 against a floor of 1e-12.
        //
        // The other repair -- PINNING a variable that is released and comes straight
        // back at a zero-length step, the way qp_ls_solve pins a row -- was tried and
        // REJECTED here: a stop with something pinned can be off the optimum, and this
        // solver is the one the other's KKT certificate is computed with. Measured:
        // 2 of the 200 seeded degenerate vertices then failed their certificate, with
        // a KKT residual of 9.1e-01.
        T scale = T(0);
        for (size_t i = 0; i < m; ++i) {
            T ax = T(0);
            for (size_t j = 0; j < ncols; ++j)
                ax += std::abs(A[i * ncols + j] * x[j]);
            scale = std::max(scale, std::max(ax, std::abs(b[i])));
        }
        T gscale = T(0);
        for (size_t i = 0; i < m * ncols; ++i)
            gscale = std::max(gscale, std::abs(A[i]));
        // the constant is a small multiple of the MACHINE epsilon, not a literal
        // 1e-12: the floor has to track the rounding of the product above, and
        // 1e-12 is ~4500 machine epsilons, which overshoots it far enough to stop
        // a legitimate release (measured: it left an NNLS certificate short of its
        // optimum on 2 of 200 degenerate vertices)
        T const gtol = T(32) * std::numeric_limits<T>::epsilon() *
                       std::max(T(1), scale * gscale * T(m));
        size_t best = ncols;
        T best_g = gtol;
        for (size_t j = 0; j < ncols; ++j) {
            if (st[j] == state::free_var) continue;
            T g = T(0); // g_j = (A^T r)_j
            for (size_t i = 0; i < m; ++i)
                g += A[i * ncols + j] * r[i];
            // at the LOWER bound x may only rise, which helps when g < 0; at the UPPER
            // bound it may only fall, which helps when g > 0
            T const gain = (st[j] == state::at_lo) ? -g : g;
            if (gain > best_g) {
                best_g = gain;
                best = j;
            }
        }
        if (best == ncols) break; // optimal: no held variable wants to move
        // The floor cannot cover columns that depend on each other up to some 1e-12 of
        // their size (contacts on one line, far from the origin): the gradient sees the
        // little that sets them apart, times a target out of reach, while minnorm_solve
        // drops it as rounding, so the variable released comes back, for ever. Here x is
        // a function of the held set alone, so a held set seen before IS that cycle, and
        // as a true release lowers the residual, all of its releases were rounding: x is
        // the optimum as far as minnorm_solve tells columns apart. (2026-12-25; until
        // then such systems ran to `max_iter` and threw. No other answer is touched.)
        if (std::find(seen.begin(), seen.end(), st) != seen.end()) break;
        seen.push_back(st);
        st[best] = state::free_var;
    }
    if (iters_out) *iters_out = used;
    if (used >= max_iter)
        throw Solver_error("hd::ga::bvls_solve: no convergence within max_iter = " +
                           std::to_string(max_iter) +
                           " iterations -- a cycle, or a cap too small for the "
                           "instance; `iters_out` holds the count");
    return x;
}


/////////////////////////////////////////////////////////////////////////////////////////
// Least-squares QUADRATIC PROGRAM with equalities, general inequalities and a box:
//
//     minimize  1/2 |A x - b|^2   subject to   E x = e,   C x >= d,   lo <= x <= hi ,
//
// A (p x ncols), E (q x ncols) and C (r x ncols) flat ROW-MAJOR, b / e / d their
// right-hand sides (q or r may be zero: pass empty vectors), lo / hi of length ncols
// (+-infinity where a variable is unbounded). `x` holds a FEASIBLE starting point on
// entry -- every constraint satisfied, to `tol` -- and the answer on return. A caller
// always has one: the box's point nearest zero when E and C are empty, or the previous
// solution of a hierarchy whose next level only adds constraints that solution meets.
// Throws Solver_error if the start is not feasible.
//
// WHY THIS BESIDE bvls_solve. That one's box is on the VARIABLES, and its active set is
// searched one variable at a time. A constraint that COUPLES the variables -- a friction
// cone, a centre-of-pressure polygon, a bound on some rows of C x, a limit stated in one
// set of coordinates while the objective lives in another -- is a general polytope, the
// case bvls_solve's own comment names as where a real quadratic program earns its place.
// This is that program, sized for the small dense problems this library poses (tens of
// variables, tens of rows). With E and C empty it is bvls_solve's problem and returns
// its answer; with the box loose and C empty it is the equality-constrained least
// squares, whose solution satisfies the KKT conditions A^T (A x - b) = E^T lambda.
//
// HOW: the primal active-set method with a null-space step (Nocedal & Wright, ch. 16).
// A WORKING SET W holds constraints as equalities: every row of E, plus the inequality
// rows and box faces currently active. From the feasible x the step to the minimizer on
// W's affine set is
//
//     p = N z,   N = nullspace_basis(E_W),   z = argmin |(A N) z - (b - A x)| ,
//
// with z the minimum-norm solution, so a rank-deficient objective picks one minimizer
// rather than failing. If p is blocked by an inactive inequality, x moves to the first
// one hit and that row joins W; if p is zero, the multipliers
// lambda = argmin |E_W^T lambda - A^T (A x - b)| are read: an inequality whose
// multiplier is negative is holding the objective up and is RELEASED (the most negative
// first); when none is, the KKT conditions hold and x is the constrained optimum --
// global, since the objective is convex. Every iterate is feasible. A blocking
// constraint met at zero step length is added without moving, so the working set
// grows and a degenerate vertex is left in finitely many steps; `max_iter`
// (default 100 * (ncols + q + r + 1)) guards a pathological cycle, `iters_out` reports
// what it took, and exhausting the cap THROWS -- see bvls_solve. The cap is not a
// cycle detector alone: at a NEARLY degenerate vertex -- a released row almost tangent
// to the direction its release frees, its multiplier a ratio of two small numbers --
// the solve can creep, each step blocked a little way on by a row it just released.
// Measured on a consumer's instance (15 variables, 15 equalities, 52 rows): 3350
// iterations with FMA contraction (236 without), about 10 ms, from a start only
// 1.3e-7 above the optimum, at tol = 1e-12; its vertex is one of rows dependent to
// 3e-10, and at the default tolerance it takes 7 iterations to a point past it (`tol`,
// below).
// A CYCLE IS RECOGNIZED BY ITS WORKING SET (2026-12-25): one that recurs while x stands
// still would recur for ever, so the row about to be released there is kept until x
// moves (see the loop).
// AND IT STOPS WHERE THE OBJECTIVE IS MET (2026-12-20): an x at which every row of A x =
// b holds to the rounding of its own terms is an optimum whatever the multipliers read,
// and the iteration ends there -- before that it could loop without end at a zero
// residual, on a gradient that was rounding noise (see the loop).
//
// `tol` SAYS HOW EXACT THE DATA IS. Rows of the working set that are dependent to `tol`
// of their size count as dependent, so a direction only their difference would fix stays
// free (2026-12-24; at 1e-12 until then, whatever `tol` was). Data computed by a caller
// carries such differences where the program means none: the two faces of a limit that
// leaves no room, a row the equalities already fix. Taken at their word, they let one
// instance creep for 93000 iterations and left about one solve in 80000 of a consumer's
// runs at a stop it could not prove, some of them far short of the optimum. The price is
// a row violated by a few `tol` -- up to 5 of them measured -- of the LARGEST size x had
// during the solve, where the test of a start allows 100 of the size x has there. So an
// answer is a feasible start for the next solve unless x shrank twentyfold on the way. A
// row the start itself violates within that keeps its offset (2026-12-24), and the
// equalities are kept, whatever the start, to the rounding of the LONGEST of their rows.
// A caller whose data is more exact than that says so with a smaller `tol`.
//
// `certified_out` (optional) REPORTS WHETHER THE STOP IS PROVEN TO BE AN OPTIMUM. True
// where the objective is met, where no inequality is active, and where every active
// inequality's multiplier is non-negative. Where the stop passed over a PINNED row whose
// multiplier is negative -- the anti-cycling rule keeps such a row from being released
// again -- these multipliers prove nothing, and others may, since at a degenerate vertex
// they are not unique: then a non-negative least squares over all tight rows decides,
// and false means that it found no proof. Such a point may still be an optimum, where the
// tight rows are too nearly dependent for that solve. It costs a pass over the working
// set at the stop, the least squares where a pinned row was passed over, and nothing when
// not asked.
//
// WHAT IT DOES NOT DO: it is not a general QP with an arbitrary Hessian (the objective
// is a least-squares residual, which is what every use here has), and its tolerance is
// one number, `tol`, used relative to the size of x for "zero step", "active" and
// "negative multiplier" alike. IT DOES NOT SCALE THE DATA, so the caller does: each
// variable in units of its own bound, each row of E and C at most of unit length (by
// powers of two, which round nothing), the rows of A left alone, since their lengths are
// the objective's weights. Measured on a consumer's chains of solves, rows of up to 5e3
// beside the unit rows of the box (2026-12-26): 421 of 1680 runs ended in a start this
// function refuses, and none once both were scaled.
//
// Domain- and dimension-agnostic, like the rest of this file.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T>&
qp_ls_solve(std::vector<T> const& A, std::vector<T> const& b, size_t ncols,
            std::vector<T> const& E, std::vector<T> const& e, std::vector<T> const& C,
            std::vector<T> const& d, std::vector<T> const& lo, std::vector<T> const& hi,
            std::vector<T>& x, size_t* iters_out = nullptr, size_t max_iter = 0,
            double tol = 1.0e-10,
            std::vector<std::type_identity_t<T>> const* null_E = nullptr,
            bool* certified_out = nullptr)
{
    size_t const n = ncols, p = b.size(), q = e.size(), r = d.size();
    if (certified_out) *certified_out = true; // (until a stop says otherwise)
    if (A.size() != p * n || E.size() != q * n || C.size() != r * n) {
        throw Solver_error("hd::ga::qp_ls_solve: A, E and C must each have rows * ncols "
                           "entries.");
    }
    if (lo.size() != n || hi.size() != n || x.size() != n) {
        throw Solver_error("hd::ga::qp_ls_solve: lo, hi and x must have ncols entries.");
    }
    T const inf = std::numeric_limits<T>::infinity();
    if (max_iter == 0) max_iter = 100 * (n + q + r + 1);

    // every inequality as a "≥" row a^T x >= rhs: the r rows of C, then the lower and
    // the upper face of each bounded variable
    struct ineq {
        std::vector<T> a;
        T rhs;
    };
    std::vector<ineq> in;
    for (size_t i = 0; i < r; ++i)
        in.push_back({std::vector<T>(C.begin() + std::ptrdiff_t(i * n),
                                     C.begin() + std::ptrdiff_t((i + 1) * n)),
                      d[i]});
    for (size_t j = 0; j < n; ++j) {
        if (lo[j] > -inf) {
            std::vector<T> a(n, T(0));
            a[j] = T(1);
            in.push_back({a, lo[j]});
        }
        if (hi[j] < inf) {
            std::vector<T> a(n, T(0));
            a[j] = T(-1);
            in.push_back({a, -hi[j]});
        }
    }
    size_t const ni = in.size();
    auto scale = [&]() {
        T s = T(1);
        for (size_t j = 0; j < n; ++j)
            s = std::max(s, std::abs(x[j]));
        return s;
    };
    auto dotx = [&](std::vector<T> const& a, std::vector<T> const& v) {
        T s = T(0);
        for (size_t j = 0; j < n; ++j)
            s += a[j] * v[j];
        return s;
    };
    // the start must be feasible -- each row judged at ITS OWN scale: the larger of
    // |x|, its right-hand side and the terms it sums. Judged against |x| alone, a row
    // whose terms cancel to a small value is refused for its rounding: with x of order
    // 1e-6 and a right-hand side of order 100, a residual of 1e-8 -- eleven digits of
    // agreement -- read as a violation.
    {
        T const xs = scale();
        auto row_scale = [&](T const* a, T rhs) {
            T s = std::max(xs, std::abs(rhs));
            for (size_t j = 0; j < n; ++j)
                s = std::max(s, std::abs(a[j] * x[j]));
            return s;
        };
        for (size_t i = 0; i < q; ++i) {
            T s = -e[i];
            for (size_t j = 0; j < n; ++j)
                s += E[i * n + j] * x[j];
            if (std::abs(s) > T(tol) * T(100) * row_scale(&E[i * n], e[i]))
                throw Solver_error("hd::ga::qp_ls_solve: the starting point violates an "
                                   "equality constraint.");
        }
        for (auto const& c : in)
            if (dotx(c.a, x) < c.rhs - T(tol) * T(100) * row_scale(c.a.data(), c.rhs))
                throw Solver_error("hd::ga::qp_ls_solve: the starting point violates an "
                                   "inequality constraint or the box.");
    }
    std::vector<bool> active(ni, false);
    for (size_t i = 0; i < ni; ++i)
        active[i] = std::abs(dotx(in[i].a, x) - in[i].rhs) <= T(tol) * scale();

    // the equalities' null space ONCE: every working set's affine set lies inside it,
    // so an iteration factors only the active rows RESTRICTED to it -- a |W| x k0
    // matrix, not the (q + |W|) x n stack (which it was until 2026-09-23: on a
    // 15-variable stack with a dozen frozen rows that QR was most of the solver)
    std::vector<T> Z; // n x k0, orthonormal columns; empty when q == 0 (Z = I)
    size_t k0 = n;
    double const rank_tol = 1.0e-12; // nullspace_basis's own default, named here
    std::vector<T> ecol(n, T(0));    // E's column norms squared, for the scale below
    if (q > 0) {
        // a caller that has factored E already hands its null space in (null_E: what
        // nullspace_basis(E, q, n) returns, n x k0) -- a stack of levels computes it
        // for each level's rank before it calls, and it was factored again here
        if (null_E) {
            if (null_E->size() % n != 0)
                throw Solver_error("hd::ga::qp_ls_solve: null_E must have ncols rows.");
            Z = *null_E;
            k0 = Z.size() / n;
        }
        else {
            // E's rank is judged at the solver's OWN tolerance, not at rank_tol: a
            // direction of E below `tol` of its largest cannot be told from zero by the
            // feasibility test either, and counting it as an equality takes a real
            // degree of freedom away. Measured on a consumer's instance (a projector
            // I - P P^+ of rank 1 whose second pivot was 8.3e-13 against 0.62, a ratio
            // of 1.3e-12): judged at 1e-12 it had rank 2, the corner the solve started
            // on was then fully constrained one row early, and the solve stopped 20
            // from an optimum of 0 it reaches in five iterations at rank 1.
            size_t rq = 0;
            Z = nullspace_basis(E, q, n, &rq, std::max(rank_tol, tol));
            k0 = n - rq;
        }
        for (size_t i = 0; i < q; ++i)
            for (size_t j = 0; j < n; ++j)
                ecol[j] += E[i * n + j] * E[i * n + j];
    }
    auto Zat = [&](size_t j, size_t c) {
        return q > 0 ? Z[j * k0 + c] : (j == c ? T(1) : T(0));
    };

    // IS x AN OPTIMUM, whatever the working set (asked only by certified_out): are there
    // multipliers >= 0 on ALL tight rows that make up the gradient g? A non-negative
    // least squares in the equalities' null space, each row brought to unit length there;
    // what it leaves of the gradient is the steepest feasible descent, zero at an
    // optimum. A row with less than 100 tol of itself in that null space is constant on
    // E x = e to what the test of the start allows: what is left of it is E's rounding,
    // and a multiplier on it would prove anything
    auto proven_at = [&](std::vector<T> const& g) {
        auto restricted = [&](std::vector<T> const& a, std::vector<T>& az) {
            az.assign(k0, T(0)); // Z^T a, returned with its squared length
            for (size_t j = 0; j < n; ++j)
                for (size_t k = 0; k < k0; ++k)
                    az[k] += a[j] * Zat(j, k);
            T zz = T(0);
            for (T const v : az)
                zz += v * v;
            return zz;
        };
        T const tol_sq = T(1.0e4 * tol * tol);
        std::vector<std::vector<T>> rows;
        for (auto const& c : in) {
            if (std::abs(dotx(c.a, x) - c.rhs) > T(tol) * scale()) continue;
            std::vector<T> az;
            T const zz = restricted(c.a, az);
            if (zz <= tol_sq * dotx(c.a, c.a)) continue;
            for (auto& v : az)
                v /= std::sqrt(zz);
            rows.push_back(std::move(az));
        }
        size_t const nt = rows.size();
        if (nt == 0) return false;
        std::vector<T> gz, W(k0 * nt);
        T const gg = restricted(g, gz);
        for (size_t k = 0; k < k0; ++k)
            for (size_t t = 0; t < nt; ++t)
                W[k * nt + t] = rows[t][k];
        T rr = T(0);
        try {
            auto const y =
                bvls_solve(W, gz, nt, std::vector<T>(nt, T(0)), std::vector<T>(nt, inf));
            for (size_t k = 0; k < k0; ++k) {
                T s = -gz[k];
                for (size_t t = 0; t < nt; ++t)
                    s += W[k * nt + t] * y[t];
                rr += s * s;
            }
        }
        catch (Solver_error const&) { // (no answer is no proof)
            return false;
        }
        return rr <= tol_sq * gg;
    };

    // ANTI-CYCLING AT A DEGENERATE VERTEX. A lexicographic level's objective
    // |A x - b|^2 is singular whenever it has fewer independent rows than the freedom
    // left -- the rule, not the exception -- and the active-set inference "a negative
    // multiplier means the step leaves that row" presumes strict convexity. Measured
    // (2026-09-24, a consumer's instances): a row released on a multiplier of -2.05
    // blocked the very next step at alpha 0, re-entered, was released again, 520
    // times. So a row that re-blocks at zero step right after its release is PINNED --
    // it re-enters and the multipliers may not release it -- until x moves, which
    // clears every pin. Each iteration then moves x (the objective strictly
    // decreases), grows the working set, releases a row, pins one, or stops.
    // (One gated instance stopped 23 % off its KKT with three rows pinned, and until
    // 2026-10-02 this note blamed the pins: "the descent needs two dependent rows
    // released together". It did not. The instance's E had rank 1 and was judged rank
    // 2 -- see the null space of E above -- so the corner was fully constrained one row
    // early and every release re-blocked at zero; at the right rank it reaches its
    // optimum in five iterations, pinning nothing. The remedy tried against the wrong
    // cause -- the KKT certificate's residual as a descent step from a pinned stop --
    // cycled elsewhere and stays out. All three gated instances certify.)
    //
    // THE PINS SEE ONE ROW COME BACK; A CYCLE CAN HAVE MORE (2026-12-25). Where the row
    // that blocks is not the one just released, nothing was pinned, and the solve could
    // go round over several rows. Measured on a consumer's instance: 19 tight rows in
    // the 13 dimensions the equalities leave, seven of them exchanged at zero step
    // length, for ever -- at the optimum, whose computed multipliers had negative
    // entries while others prove it. So the working sets x was stationary on are kept
    // until x moves or a row is pinned. With x and the pins unchanged the iteration
    // depends on the set alone: one that recurs IS the cycle, and the row about to be
    // released is pinned. Between two moves of x there are then finitely many pins, and
    // between two pins finitely many sets. (x is unchanged to `tol`: a cycle could also
    // end by itself, on what steps shorter than that add up to, at the same optimum.
    // Ending the solve at the cycle where other multipliers prove the point was measured
    // too: the same answers, some 4 iterations sooner, so it is not done.)
    std::vector<bool> pinned(ni, false);
    size_t last_dropped = ni;
    std::vector<std::vector<bool>> seen; // the working sets, as said above
    size_t used = 0;
    // THE WORKING SET'S FACTORIZATION IS KEPT WHILE THE WORKING SET STANDS (2026-10-03).
    // Everything the step needs that does not depend on x -- N = Z null(W Z), A N, its
    // scale and its complete orthogonal decomposition -- is a function of W alone, and
    // an iteration that neither adds nor releases a row (the stationarity check after
    // an unblocked full step: about 30 % of all iterations on the lexicographic stacks
    // that call this, at 1.5 iterations a call) used to rebuild and refactor all of it.
    // Reused, the step is the same factors applied to the new residual: bit for bit
    // what the rebuild gave (measured: every consumer gate byte-identical), for 1 - 3 %
    // of their control tick -- the build and the factorization are not the bulk of an
    // iteration.
    bool have_cache = false;      // (an empty `active` must not read as a match)
    std::vector<bool> cached_for; // the working set the cache belongs to
    size_t ck = k0;
    std::vector<T> cN;
    bool chave_N = q > 0;
    size_t crw = 0;
    std::vector<T> cWZ;
    double ctol_wz = rank_tol;
    std::vector<T> cAN;
    T csAN = T(0);
    bool chave_cod = false;
    detail::cod_factor ccod;
    for (; used < max_iter; ++used) {
        std::vector<size_t> wi; // the working set
        for (size_t i = 0; i < ni; ++i)
            if (active[i]) wi.push_back(i);
        bool const reuse = have_cache && cached_for == active;

        // the step on W's affine set: p = N z, N = Z null(W Z)
        std::vector<T> resid(p);
        for (size_t i = 0; i < p; ++i) {
            T s = b[i];
            for (size_t j = 0; j < n; ++j)
                s -= A[i * n + j] * x[j];
            resid[i] = s;
        }
        // NOTHING LEFT TO GAIN: every row of the objective is met to the rounding of
        // its own terms. A least-squares objective cannot fall below zero, so this
        // feasible x is an optimum and the iteration stops on it. Until 2026-12-20 it
        // did not: the gradient A^T (A x - b) is rounding noise then, the multipliers
        // read off it mean nothing, and the step solved from it wanders along
        // directions the rows do not see -- released, blocked and released again
        // without end, into any cap. The bound is the rounding of the row's own sum, 8
        // (n + 1) eps times the magnitudes of its terms. Measured on the two instances
        // that looped (ga_qp_zero_residual_instances.hpp): they stop at once down to a
        // factor of 0.05 in the place of 8 and loop again at 0.002; up to 8e6 no gate's
        // answer moves, only two iteration counts
        if (p > 0) {
            bool met = true;
            for (size_t i = 0; i < p && met; ++i) {
                T terms = std::abs(b[i]);
                for (size_t j = 0; j < n; ++j)
                    terms += std::abs(A[i * n + j] * x[j]);
                met = std::abs(resid[i]) <=
                      T(8) * T(n + 1) * std::numeric_limits<T>::epsilon() * terms;
            }
            if (met) break;
        }
        std::vector<T> step(n, T(0));
        size_t k = k0;
        std::vector<T> N; // n x k; empty means the identity (no constraint at all)
        bool have_N = q > 0;
        size_t rw = 0;            // the rank of W Z, when it was factored
        std::vector<T> WZ;        // W Z itself, |W| x k0
        double tol_wz = rank_tol; // its rank tolerance, at the stack's scale
        if (reuse) {
            k = ck;
            N = cN;
            have_N = chave_N;
            rw = crw;
            WZ = cWZ;
            tol_wz = ctol_wz;
        }
        else if (!wi.empty() && k0 > 0) {
            WZ.assign(wi.size() * k0, T(0));
            for (size_t w = 0; w < wi.size(); ++w)
                for (size_t c = 0; c < k0; ++c) {
                    T s = T(0);
                    for (size_t j = 0; j < n; ++j)
                        s += in[wi[w]].a[j] * Zat(j, c);
                    WZ[w * k0 + c] = s;
                }
            // The rank of W Z is judged at the STACK's scale, not at W Z's own: a row
            // that is numerically dependent on the equalities (a box face on a variable
            // the equalities already fix) restricts to ~1e-13 of its size, and relative
            // to that matrix alone it would count as independent, cost a direction, and
            // leave the solve stationary at a worse point with every multiplier "right"
            // -- which is what the stacked factorization never did, its threshold being
            // relative to the largest column of [E; W].
            T sfull = T(0), swz = T(0);
            for (size_t j = 0; j < n; ++j) {
                T c = ecol[j];
                for (size_t w = 0; w < wi.size(); ++w)
                    c += in[wi[w]].a[j] * in[wi[w]].a[j];
                sfull = std::max(sfull, c);
            }
            for (size_t c = 0; c < k0; ++c) {
                T cc = T(0);
                for (size_t w = 0; w < wi.size(); ++w)
                    cc += WZ[w * k0 + c] * WZ[w * k0 + c];
                swz = std::max(swz, cc);
            }
            // And at `tol`, like E's (2026-12-24; rank_tol until then). Two rows that are
            // opposite in exact arithmetic -- the two faces of a limit that leaves no
            // room, restricted to a null space that carries E's rounding -- differ by
            // 1e-11 to 1e-10 of their size. Counted as two, they fix a direction neither
            // of them fixes, and their multipliers are the gradient over that difference,
            // large and of opposite sign: released, blocked at zero step, pinned,
            // stopped. Measured on such stops of a consumer's runs: |A x - b| 7082
            // where 868 is reached, 3151 against 2617, 87 against 65. At 1e-8 one of them
            // gains more by violating a row by 2e-7 of |x|, past what the test of the
            // start allows
            double const tol_w = std::max(rank_tol, tol);
            tol_wz = swz > T(0) ? tol_w * std::sqrt(double(sfull / swz)) : tol_w;
            auto const Nz =
                nullspace_basis(WZ, wi.size(), k0, &rw, tol_wz); // k0 x (k0 - rw)
            k = k0 - rw;
            N.assign(n * k, T(0));
            for (size_t j = 0; j < n; ++j)
                for (size_t c = 0; c < k; ++c) {
                    T s = T(0);
                    for (size_t i = 0; i < k0; ++i)
                        s += Zat(j, i) * Nz[i * k + c];
                    N[j * k + c] = s;
                }
            have_N = true;
        }
        else if (q > 0) N = Z;
        if (k0 == 0) k = 0;
        auto Nat = [&](size_t j, size_t c) {
            return have_N ? N[j * k + c] : (j == c ? T(1) : T(0));
        };
        if (!reuse) { // the cache now belongs to this working set
            have_cache = true;
            cached_for = active;
            ck = k;
            cN = N;
            chave_N = have_N;
            crw = rw;
            cWZ = WZ;
            ctol_wz = tol_wz;
            cAN.clear();
            csAN = T(0);
            chave_cod = false;
        }
        if (k > 0) {
            if (!reuse) {
                cAN.assign(p * k, T(0));
                for (size_t i = 0; i < p; ++i)
                    for (size_t c = 0; c < k; ++c) {
                        T s = T(0);
                        for (size_t j = 0; j < n; ++j)
                            s += A[i * n + j] * Nat(j, c);
                        cAN[i * k + c] = s;
                    }
            }
            std::vector<T> const& AN = cAN;
            // The step's least squares judges A N's rank at A's OWN scale, not at
            // A N's: restricted to the working set's null space a level may keep only
            // a numerically null trace of itself (a direction it barely sees), and
            // relative to that matrix alone the trace reads as full rank -- the step is
            // then the residual divided by ~1e-16, blocked at zero by the row just
            // released, which re-enters: a cycle at a degenerate vertex (measured on
            // a consumer's closed-loop instance, 2026-09-24: |step| 2e16, 660
            // iterations, returned silently).
            T sA = T(0);
            for (auto v : A)
                sA = std::max(sA, std::abs(v));
            if (!reuse) {
                csAN = T(0);
                for (auto v : AN)
                    csAN = std::max(csAN, std::abs(v));
            }
            T const sAN = csAN;
            T const tol_abs = T(rank_tol) * std::max(sA, T(1));
            if (sAN > tol_abs) {
                // minnorm_solve(AN, resid, k, nullptr, tol_abs / sAN), its factorization
                // kept across the iterations that share this working set
                if (!chave_cod) {
                    std::vector<double> a(p * k);
                    for (size_t i = 0; i < p * k; ++i)
                        a[i] = static_cast<double>(AN[i]);
                    ccod = detail::cod_decomp(std::move(a), p, k, double(tol_abs / sAN));
                    chave_cod = true;
                }
                std::vector<double> bb(p);
                for (size_t i = 0; i < p; ++i)
                    bb[i] = static_cast<double>(resid[i]);
                auto const yz = detail::cod_solve(ccod, std::move(bb));
                std::vector<T> z(k, T(0));
                for (size_t c = 0; c < k; ++c)
                    z[c] = static_cast<T>(yz[c]);
                for (size_t j = 0; j < n; ++j) {
                    T s = T(0);
                    for (size_t c = 0; c < k; ++c)
                        s += Nat(j, c) * z[c];
                    step[j] = s;
                }
            }
        }
        T pn = T(0);
        for (size_t j = 0; j < n; ++j)
            pn = std::max(pn, std::abs(step[j]));

        if (pn <= T(tol) * scale()) {
            // stationary on W: the multipliers decide whether to release or to stop
            if (wi.empty()) break;
            // the working set as an equality block, for the multipliers
            size_t const kw = q + wi.size();
            std::vector<T> Ew(kw * n, T(0));
            for (size_t i = 0; i < q; ++i)
                for (size_t j = 0; j < n; ++j)
                    Ew[i * n + j] = E[i * n + j];
            for (size_t w = 0; w < wi.size(); ++w)
                for (size_t j = 0; j < n; ++j)
                    Ew[(q + w) * n + j] = in[wi[w]].a[j];
            std::vector<T> g(n, T(0)); // A^T (A x - b) = -A^T resid
            for (size_t j = 0; j < n; ++j) {
                T s = T(0);
                for (size_t i = 0; i < p; ++i)
                    s -= A[i * n + j] * resid[i];
                g[j] = s;
            }
            std::vector<T> EwT(n * kw);
            for (size_t i = 0; i < kw; ++i)
                for (size_t j = 0; j < n; ++j)
                    EwT[j * kw + i] = Ew[i * n + j];
            auto const lambda = lstsq_solve(EwT, g, kw);
            T gscale = T(tol);
            for (size_t j = 0; j < n; ++j)
                gscale = std::max(gscale, std::abs(g[j]));
            size_t worst = ni;
            T most = -T(tol) * gscale;
            for (size_t w = 0; w < wi.size(); ++w)
                if (!pinned[wi[w]] && lambda[q + w] < most) {
                    most = lambda[q + w];
                    worst = wi[w];
                }
            last_dropped = worst;
            if (worst == ni) {
                // every active row the multipliers may release pushes the right way.
                // A PINNED row is passed over whatever its multiplier. Where one of them
                // is negative these multipliers prove nothing, and others may: at a
                // degenerate vertex they are not unique (certified_out)
                bool passed_over = false;
                for (size_t w = 0; w < wi.size() && !passed_over; ++w)
                    passed_over = pinned[wi[w]] && lambda[q + w] < -T(tol) * gscale;
                if (certified_out && passed_over) *certified_out = proven_at(g);
                break;
            }
            if (std::find(seen.begin(), seen.end(), active) != seen.end()) { // a cycle
                pinned[worst] = true;
                last_dropped = ni;
                seen.clear();
                continue;
            }
            seen.push_back(active);
            active[worst] = false;
            continue;
        }

        // the ratio test over the inactive inequalities
        T alpha = T(1);
        size_t block = ni;
        bool from_inside = true; // the blocking row was met before the step
        for (size_t i = 0; i < ni; ++i) {
            if (active[i]) continue;
            T const ap = dotx(in[i].a, step);
            // THE STEP APPROACHES A ROW only beyond the rounding of a . p, judged on the
            // size of its terms: against a bare `tol` a long step that runs along a
            // face read as approaching it, blocked at zero length and the solve crept.
            // Measured on a consumer's instance (15 variables): 2650 such blocks, |p|
            // about 2e3, a . p from -1e-10 to -1e-7 against terms of 3 to 1.6e3 -- 5e-12
            // to 1e-10 of them, rounding -- and 14036 iterations; judged on the terms,
            // 57 - 131 (the path depends on the build's rounding), the same optimum.
            // (A relative approach test was measured as a REMEDY for the cycles of
            // 2026-09, before the pins below existed, and rejected: alone it fixed one
            // of those instances and cycled on another. Beside the pins it moves none of
            // the three: 7 / 9 / 7 iterations, as before.)
            T terms = T(0);
            for (size_t j = 0; j < n; ++j)
                terms += std::abs(in[i].a[j] * step[j]);
            if (ap >= -T(tol) * std::max(T(1), terms)) continue; // not approaching
            T const room = dotx(in[i].a, x) - in[i].rhs; // >= 0, or the start's offset
            T const a_i = std::max(T(0), room) / (-ap);
            if (a_i < alpha) {
                alpha = a_i;
                block = i;
                from_inside = room >= T(0);
            }
        }
        if (alpha * pn > T(tol) * scale()) { // x moves: every pin is released
            std::fill(pinned.begin(), pinned.end(), false);
            last_dropped = ni;
            seen.clear();
        }
        else if (block < ni && block == last_dropped) {
            pinned[block] = true; // released, and back at zero step: not again
            seen.clear();
        }
        for (size_t j = 0; j < n; ++j)
            x[j] += alpha * step[j];
        if (block < ni) {
            active[block] = true;
            // land exactly on the face the step reached: what is left is the rounding of
            // x. A row the START violated -- by up to 100 tol, which its test allows --
            // keeps that offset, at which the working set then holds it. Moving x onto
            // its face goes along the row's normal, off the equalities and the other
            // active rows, by the offset over |a|: measured on a consumer's instance
            // (an offset of 6 tol, |a| = 0.05, |x| = 1e4), 1.1e-4, which left the
            // equalities off by 4e-5 and another row by 334 tol, a point the next solve
            // refused as its start (until 2026-12-24)
            T const viol = dotx(in[block].a, x) - in[block].rhs;
            if (from_inside && std::abs(viol) > T(0)) {
                T aa = T(0);
                for (size_t j = 0; j < n; ++j)
                    aa += in[block].a[j] * in[block].a[j];
                if (aa > T(0))
                    for (size_t j = 0; j < n; ++j)
                        x[j] -= viol * in[block].a[j] / aa;
            }
        }
    }
    if (iters_out) *iters_out = used;
    if (used >= max_iter && certified_out) *certified_out = false;
    if (used >= max_iter)
        throw Solver_error("hd::ga::qp_ls_solve: no convergence within max_iter = " +
                           std::to_string(max_iter) +
                           " iterations -- a cycle the anti-cycling rule did not "
                           "catch, or a cap too small for the instance; `iters_out` "
                           "holds the count");
    return x;
}

/////////////////////////////////////////////////////////////////////////////////////////
// Null-space projection of a secondary objective: given an m x ncols map A and a desired
// rate v (length ncols), return the part of v that A cannot see,
//
//     v_ns = (I - A^+ A) v = v - A^+ (A v) ,
//
// so that A v_ns == 0 to the accuracy of the solve. This is the standard redundancy
// resolution step: a redundant system's primary task fixes only m of its ncols freedoms,
// and the remaining ncols - m can serve a secondary objective WITHOUT disturbing the
// task -- posture centering, joint-limit avoidance, obstacle repulsion.
//
// `damping` is forwarded to lstsq_solve; pass a small positive value when A may approach
// rank deficiency, which is exactly where an unprojected secondary objective would
// otherwise be amplified.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::vector<T> nullspace_project(std::vector<T> const& A, std::vector<T> const& v,
                                 size_t rows, size_t ncols, double damping = 0.0)
{
    if (v.size() != ncols) {
        throw Solver_error("hd::ga::nullspace_project: v must have ncols entries.");
    }
    if (A.size() != rows * ncols) {
        throw Solver_error(
            "hd::ga::nullspace_project: A must have rows * ncols entries.");
    }
    std::vector<T> Av(rows, T(0)); // the task component of v
    for (size_t i = 0; i < rows; ++i) {
        T s = T(0);
        for (size_t k = 0; k < ncols; ++k)
            s += A[i * ncols + k] * v[k];
        Av[i] = s;
    }
    std::vector<T> const corr = lstsq_solve(A, Av, ncols, damping); // A^+ (A v)
    std::vector<T> out(ncols);
    for (size_t k = 0; k < ncols; ++k)
        out[k] = v[k] - corr[k];
    return out;
}


/////////////////////////////////////////////////////////////////////////////////////////
// How many of a MECHANISM's constraint rows G (m x n, flat ROW-MAJOR) hold by themselves:
// the one decision its forces, its velocities and its position correction share.
//
// Close to a position in which a constraint repeats others (a chain of links almost
// stretched, two hinged boxes standing on four corners of almost one line) its pivot p is
// small, and the position correction divides the residual r by it. The step r / p changes
// the pivot by about as much as its own length, so it means something only while
// r / p < p, p > sqrt(r): 1e-6 for the 1e-12 a loop is closed to. A smaller pivot is a
// repeated constraint with an error in it. Taken for a constraint, as by matrix_rank's
// 1e-12, it threw such a pair of boxes over by 37 degrees in one step and left others
// standing on their edges; taken for none by one of the solves and not by another, it
// does the same. In 12480 random scenes the limits from 1e-5 to 1e-4 left no such pair,
// 1e-6 two of them; at 1e-3 real constraints begin to count as none.
//
// The pivots are compared with the largest one, so the decision needs one unit for turns
// and shifts: a small body's turning would look negligible beside its shift. shift[k]
// marks the coordinates that shift (a unit of them moves every point by one length),
// angular[i] the rows that compare angles; both are counted in the longest lever arm of
// G, which makes the answer the same for a mechanism of any size, in any unit. A
// mechanism held at its pivots has no lever arm but errors: `size`, the radius of
// gyration of its bodies, is the least one counted.
/////////////////////////////////////////////////////////////////////////////////////////
namespace detail {

inline constexpr double constraint_rtol = 3.0e-5;

// the same limit for an inverse inertia, G M^-1 G^T, which goes with a pivot's square
template <typename T>
inline constexpr T constraint_rtol_sq = std::max(
    T(constraint_rtol * constraint_rtol), T(16) * std::numeric_limits<T>::epsilon());

template <typename T>
size_t constraint_rank(std::vector<T> const& G, size_t m, size_t n,
                       std::vector<char> const& angular, std::vector<char> const& shift,
                       double size = 0.0)
{
    double arm = size;
    for (size_t i = 0; i < m; ++i)
        for (size_t k = 0; k < n; ++k)
            if (!angular[i] && !shift[k])
                arm = std::max(arm, std::abs(static_cast<double>(G[i * n + k])));
    if (!(arm > 0.0)) return matrix_rank(G, m, n, constraint_rtol); // nothing to compare
    std::vector<double> scaled(m * n);
    for (size_t i = 0; i < m; ++i)
        for (size_t k = 0; k < n; ++k)
            scaled[i * n + k] = static_cast<double>(G[i * n + k]) *
                                (angular[i] ? arm : 1.0) * (shift[k] ? arm : 1.0);
    return qr_decomp(std::move(scaled), m, n, constraint_rtol).rank;
}

} // namespace detail

/////////////////////////////////////////////////////////////////////////////////////////
// Bordered (saddle-point / KKT) dense solve. For the equality-constrained system
//
//   | M   G^T | | x |   | f |
//   |         | |   | = |   |
//   | G   0   | | l |   | g |
//
// with M (n x n) symmetric, G (m x n) the constraint Jacobian (both flat ROW-MAJOR), f
// (length n) and g (length m) the right-hand sides. Builds the (n+m) x (n+m) bordered
// matrix and solves it through the shared square lu_solve. Returns x (length n); writes
// the Lagrange multipliers l (length m) into `lambda_out` if non-null, and the rank of G
// into `rank_out` if non-null.
//
// G MAY BE RANK-DEFICIENT, and it is as a matter of course: the rank of a closed-loop
// constraint matrix varies with the configuration (Featherstone 8.5, 8.10 -- a knee lock,
// a contact transition, an over-constrained loop). The bordered matrix is then singular,
// x stays uniquely determined while l is only determined up to the null space of G^T,
// and the constraint rows may be slightly inconsistent -- so the system is solved in the
// least-squares sense with the minimum-norm l (minnorm_solve). With G of full row rank
// the LU path is taken unchanged. Before this, a singular bordered matrix went through
// the LU's TINY pivot substitution and returned multipliers of order 1e16 without
// complaint -- at a knee lock of a legged mechanism, for instance.
//
// Domain- and dimension-agnostic (pure linear algebra over T): the closed-loop dynamics
// (2D and 3D) use it with M = joint-space mass matrix, G = constraint Jacobian, f =
// generalised force tau, g = -G-dot q-dot, to get the joint accelerations x = q-ddot and
// the constraint forces l. Carries no GA or physics knowledge.
/////////////////////////////////////////////////////////////////////////////////////////
// The bordered system FACTORED ONCE: kkt_solve's two routes split into the
// factorization and a solve that only back-substitutes -- at full row rank of G the LU of
// the whole bordered matrix; at a rank drop the LU of the reduced bordered system of a
// maximal independent row subset, and (when the multipliers are wanted) the complete
// orthogonal decomposition of G^T for their minimum-norm recovery. A caller who needs
// the response to many right-hand sides at one state -- a controller probing how each
// actuator moves each task, one generalised force column at a time -- pays the
// factorization once. kkt_solve is kkt_factorize and one solve, bit for bit.
template <typename T> struct kkt_factor {
    size_t n{0}, m{0}, rank{0};
    std::vector<size_t> keep; // the rows of G the LU carries (all m at full rank)
    std::vector<double> lu;   // the (n + keep.size())^2 bordered matrix, LU-factored
    std::vector<int> perm;    // its row permutation
    std::vector<T> M;         // M, for the multipliers at a rank drop (f - M q-ddot)
    detail::cod_factor gt;    // G^T's decomposition, at a rank drop when asked for
    bool multipliers{false};  // whether the factorization can give lambda

    // x (length n) for the right-hand sides f (n) and g (m); the multipliers l (m) into
    // lambda_out if non-null -- which needs the factorization made with multipliers
    std::vector<T> solve(std::vector<T> const& f, std::vector<T> const& g,
                         std::vector<T>* lambda_out = nullptr) const
    {
        if (f.size() != n || g.size() != m) {
            throw Solver_error("hd::ga::kkt_factor::solve: f must have n entries and g "
                               "m.");
        }
        size_t const rk = keep.size(), Nk = n + rk;
        std::vector<double> b(Nk, 0.0);
        for (size_t i = 0; i < n; ++i)
            b[i] = static_cast<double>(f[i]);
        for (size_t c = 0; c < rk; ++c)
            b[n + c] = static_cast<double>(g[keep[c]]);
        if (Nk > 0) {
            std::mdspan<double const, std::dextents<size_t, 2>> ac(lu.data(), Nk, Nk);
            std::mdspan<int const, std::dextents<size_t, 1>> pc(perm.data(), Nk);
            std::mdspan<double, std::dextents<size_t, 1>> bm(b.data(), Nk);
            lu_backsubs(ac, pc, bm);
        }
        std::vector<T> x(n);
        for (size_t i = 0; i < n; ++i)
            x[i] = static_cast<T>(b[i]);
        if (lambda_out) {
            if (!multipliers)
                throw Solver_error("hd::ga::kkt_factor::solve: the multipliers were "
                                   "asked for, but the factorization was made without");
            if (rank == m) {
                lambda_out->resize(m);
                for (size_t c = 0; c < m; ++c)
                    (*lambda_out)[c] = static_cast<T>(b[n + c]);
            }
            else {
                // G^T lambda = f - M q-ddot, minimum-norm lambda over all m rows
                std::vector<double> rhs_l(n);
                for (size_t i = 0; i < n; ++i) {
                    T acc = f[i];
                    for (size_t j = 0; j < n; ++j)
                        acc -= M[i * n + j] * x[j];
                    rhs_l[i] = static_cast<double>(acc);
                }
                auto const y = detail::cod_solve(gt, std::move(rhs_l));
                lambda_out->resize(m);
                for (size_t c = 0; c < m; ++c)
                    (*lambda_out)[c] = static_cast<T>(y[c]);
            }
        }
        return x;
    }
};

// `rank` is G's rank where the caller has decided it already (detail::constraint_rank()
// for a mechanism); without it the rank is matrix_rank's.
template <typename T>
kkt_factor<T> kkt_factorize(std::vector<T> const& M, std::vector<T> const& G, size_t n,
                            size_t m, bool multipliers = true,
                            size_t rank = detail::any_rank)
{
    if (M.size() != n * n || G.size() != m * n) {
        throw Solver_error("hd::ga::kkt_factorize: M must have n * n entries and G "
                           "m * n.");
    }
    kkt_factor<T> F;
    F.n = n;
    F.m = m;
    F.multipliers = multipliers;
    F.rank = (m == 0) ? 0 : (rank != detail::any_rank) ? rank : matrix_rank(G, m, n);

    // full row rank: every row; a rank drop: the best-conditioned maximal independent
    // subset -- see kkt_solve for why
    detail::qr_factor q; // of G^T, at a rank drop
    if (F.rank == m) {
        F.keep.resize(m);
        for (size_t c = 0; c < m; ++c)
            F.keep[c] = c;
    }
    else {
        // the subset is chosen by the pivoted QR of G^T: its column pivots are G's rows
        // in the order of their independence, so the first `rank` of them are the
        // best-conditioned maximal subset. Until 2026-10-27 the rows were taken greedily
        // in their given order, each kept if it raised the rank above 1e-12 of G's scale:
        // that admitted rows independent only to 7e-11 while a subset independent to 0.25
        // existed (a body landing on four corners, the line between two of them tilted
        // by ~1e-10), and the reduced system amplified the accelerations by 1e11. The
        // pivoting also keeps a tiny leading row from displacing a real one, which the
        // greedy order needed a rescaled tolerance for. Sorted, so the rows enter the
        // bordered system in G's order.
        std::vector<double> GT(n * m);
        for (size_t c = 0; c < m; ++c)
            for (size_t j = 0; j < n; ++j)
                GT[j * m + c] = static_cast<double>(G[c * n + j]);
        q = detail::qr_decomp(std::move(GT), n, m, 1.0e-12, F.rank);
        F.rank = q.rank;
        F.keep.assign(q.perm.begin(), q.perm.begin() + F.rank);
        std::sort(F.keep.begin(), F.keep.end());
    }
    size_t const rk = F.keep.size(), Nk = n + rk;
    F.lu.assign(Nk * Nk, 0.0);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            F.lu[i * Nk + j] = static_cast<double>(M[i * n + j]);
    for (size_t c = 0; c < rk; ++c)
        for (size_t j = 0; j < n; ++j) {
            double const gv = static_cast<double>(G[F.keep[c] * n + j]);
            F.lu[j * Nk + (n + c)] = gv;
            F.lu[(n + c) * Nk + j] = gv;
        }
    F.perm.assign(Nk, 0);
    if (Nk > 0) {
        std::mdspan<double, std::dextents<size_t, 2>> am(F.lu.data(), Nk, Nk);
        std::mdspan<int, std::dextents<size_t, 1>> pm(F.perm.data(), Nk);
        lu_decomp(am, pm);
    }
    if (F.rank < m && multipliers) { // the same factorization, so the same rank
        F.M = M;
        F.gt = detail::cod_decomp(std::move(q));
    }
    return F;
}

template <typename T>
std::vector<T> kkt_solve(std::vector<T> const& M, std::vector<T> const& G,
                         std::vector<T> const& f, std::vector<T> const& g, size_t n,
                         size_t m, std::vector<T>* lambda_out = nullptr,
                         size_t* rank_out = nullptr, size_t rank = detail::any_rank)
{
    // full row rank: the bordered matrix is regular, the shared LU is exact and cheap.
    // A rank drop: some rows of G are dependent (a knee lock, a body resting on two
    // pins, an over-constrained loop). q-ddot is still unique when the independent
    // rows constrain the coordinates consistently, so solve the REDUCED bordered
    // system built from a maximal independent subset of the rows by LU; then recover
    // the multipliers of ALL rows as the minimum-norm solution of Gᵀ λ = f - M q-ddot --
    // the constraint force is determined, its split over dependent rows is not, and
    // the least-norm split is the convention. (A minimum-norm solve of the whole
    // singular bordered matrix, the earlier route, is WRONG here: it minimises the
    // joint norm of (q-ddot, lambda) and returns accelerations for a system that
    // cannot move.) Factored once by kkt_factorize -- see there.
    kkt_factor<T> const F = kkt_factorize(M, G, n, m, lambda_out != nullptr, rank);
    if (rank_out) *rank_out = F.rank;
    return F.solve(f, g, lambda_out);
}


/////////////////////////////////////////////////////////////////////////////////////////
// Determinant of a square matrix via the LU factorization.
//
// The input span is not modified; data is copied into a local scratch
// buffer first. Returns T(0) for a matrix with an all-zero row (rather than
// propagating Solver_error). Any other singular matrix returns the computed value,
// which is a rounding-level number, NOT zero (measured: det([[1,1],[1,1]]) = -1e-20; a
// single point mass's 3x3 inertia gives 9e-20, its 6x6 one 1.9e-75). So never test
// `det == 0`: compare |det| against a scale, as get_inertia_inverse does against
// Hadamard's bound. For an integer T the result is rounded to the nearest integer.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T, typename Extents, typename LayoutPolicy, typename AccessorPolicy>
T det(std::mdspan<T, Extents, LayoutPolicy, AccessorPolicy> A)
{
    size_t const n = A.extent(0);

    // an empty matrix is refused here: below, lu_decomp's refusal would be taken for that
    // of a zero row
    if (n == 0 || n != A.extent(1)) {
        throw std::invalid_argument("hd::ga::det: matrix must be square and not empty.");
    }

    std::vector<double> data(n * n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            data[i * n + j] = static_cast<double>(A[i, j]);
        }
    }

    std::mdspan<double, std::dextents<size_t, 2>> a(data.data(), n, n);
    std::vector<int> perm_data(n);
    std::mdspan<int, std::dextents<size_t, 1>> perm(perm_data.data(), n);

    try {
        lu_decomp(a, perm);
    }
    catch (Solver_error const&) {
        return T(0); // Singular matrix has determinant 0.
    }

    double result = 1.0;
    for (size_t i = 0; i < n; ++i)
        result *= a[i, i];

    int swaps = 0;
    for (size_t i = 0; i < n; ++i) {
        if (perm[i] != static_cast<int>(i)) ++swaps;
    }

    if (swaps % 2 != 0) result = -result;

    // the determinant of an integer matrix is an integer: round, do not cut off
    if constexpr (std::is_integral_v<T>) result = std::round(result);
    return static_cast<T>(result);
}

/////////////////////////////////////////////////////////////////////////////////////////
// The symmetric eigenproblem by cyclic Jacobi rotations (Golub & Van Loan, Matrix
// Computations, Sec. 8.5): every off-diagonal entry (i, j) in turn is zeroed by the plane
// rotation J with t = tan(phi) the smaller root of t^2 + 2 theta t - 1 = 0,
// theta = (a_jj - a_ii) / (2 a_ij), and A <- J^T A J, V <- V J; sweeps repeat until the
// off-diagonal part is below (5 eps)^2 of the whole, relative to the matrix's own scale.
// The iteration converges quadratically; a sweep count past `max_sweeps` throws rather
// than return a matrix that is not diagonal, as does an input that is not square or not
// symmetric (to 1000 eps of its largest entry). For the small matrices of this file --
// each sweep is O(n^3) -- where it needs no workspace beyond V.
/////////////////////////////////////////////////////////////////////////////////////////
namespace detail {

template <typename T> struct sym_eigen_result {
    std::vector<T> values;  // the eigenvalues, in the order the rotations leave them
    std::vector<T> vectors; // n x n, row-major: COLUMN k the eigenvector of values[k]
};

template <typename T>
inline sym_eigen_result<T> sym_eigen(std::vector<T> a, size_t n, int max_sweeps = 50)
{
    if (a.size() != n * n) {
        throw Solver_error("sym_eigen: the matrix is not n x n");
    }
    T scale = T(0);
    for (T const x : a)
        scale = std::max(scale, std::abs(x));
    T const sym_tol = T(1000) * std::numeric_limits<T>::epsilon() * std::max(scale, T(1));
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (std::abs(a[i * n + j] - a[j * n + i]) > sym_tol) {
                throw Solver_error("sym_eigen: the matrix is not symmetric");
            }
        }
    }
    std::vector<T> v(n * n, T(0));
    for (size_t i = 0; i < n; ++i)
        v[i * n + i] = T(1);
    T const e = T(5) * std::numeric_limits<T>::epsilon();
    for (int sweep = 0;; ++sweep) {
        T off = T(0);
        T total = T(0);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                total += a[i * n + j] * a[i * n + j];
                if (i != j) off += a[i * n + j] * a[i * n + j];
            }
        }
        if (off <= e * e * total) break;
        if (sweep == max_sweeps) {
            throw Solver_error("sym_eigen: no convergence in max_sweeps sweeps");
        }
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                T const aij = a[i * n + j];
                if (aij == T(0)) continue;
                T const theta = (a[j * n + j] - a[i * n + i]) / (T(2) * aij);
                T const t = (theta >= T(0) ? T(1) : T(-1)) /
                            (std::abs(theta) + std::sqrt(theta * theta + T(1)));
                T const c = T(1) / std::sqrt(t * t + T(1));
                T const sn = t * c;
                for (size_t k = 0; k < n; ++k) { // A J
                    T const ki = a[k * n + i];
                    T const kj = a[k * n + j];
                    a[k * n + i] = c * ki - sn * kj;
                    a[k * n + j] = sn * ki + c * kj;
                }
                for (size_t k = 0; k < n; ++k) { // J^T (A J)
                    T const ik = a[i * n + k];
                    T const jk = a[j * n + k];
                    a[i * n + k] = c * ik - sn * jk;
                    a[j * n + k] = sn * ik + c * jk;
                }
                for (size_t k = 0; k < n; ++k) { // V J
                    T const ki = v[k * n + i];
                    T const kj = v[k * n + j];
                    v[k * n + i] = c * ki - sn * kj;
                    v[k * n + j] = sn * ki + c * kj;
                }
            }
        }
    }
    sym_eigen_result<T> r;
    r.values.resize(n);
    for (size_t i = 0; i < n; ++i)
        r.values[i] = a[i * n + i];
    r.vectors = std::move(v);
    return r;
}

} // namespace detail

/////////////////////////////////////////////////////////////////////////////////////////
// The Cholesky factor of a symmetric positive definite A (n x n, row-major): A = L L^T,
// L lower triangular with a positive diagonal, returned row-major with zeros above the
// diagonal. Only A's lower triangle is read. A pivot -- the diagonal of the remaining
// Schur complement, L_jj^2 -- at or below n eps max_i(A_ii) throws, as does a NaN: a
// matrix that is not positive definite, or so close to singular that its factor would
// carry no digit of the smallest direction. A building block of generalized_sym_eigen,
// in `detail` like sym_eigen.
/////////////////////////////////////////////////////////////////////////////////////////
namespace detail {

template <typename T> inline std::vector<T> cholesky(std::vector<T> const& a, size_t n)
{
    if (a.size() != n * n) {
        throw Solver_error("cholesky: the matrix is not n x n");
    }
    T diag_max = T(0);
    for (size_t i = 0; i < n; ++i)
        diag_max = std::max(diag_max, a[i * n + i]);
    T const pivot_floor = T(n) * std::numeric_limits<T>::epsilon() * diag_max;
    std::vector<T> L(n * n, T(0));
    for (size_t j = 0; j < n; ++j) {
        T d = a[j * n + j];
        for (size_t k = 0; k < j; ++k)
            d -= L[j * n + k] * L[j * n + k];
        if (!(d > pivot_floor)) {
            throw Solver_error("cholesky: the matrix is not positive definite");
        }
        T const ljj = std::sqrt(d);
        L[j * n + j] = ljj;
        for (size_t i = j + 1; i < n; ++i) {
            T s = a[i * n + j];
            for (size_t k = 0; k < j; ++k)
                s -= L[i * n + k] * L[j * n + k];
            L[i * n + j] = s / ljj;
        }
    }
    return L;
}

} // namespace detail

/////////////////////////////////////////////////////////////////////////////////////////
// THE GENERALIZED SYMMETRIC EIGENPROBLEM K v = lambda M v, K and M symmetric (n x n,
// row-major), M positive definite: the normal modes of M q'' + K q = 0, with
// lambda = omega^2 (negative for an unstable mode, zero for a free one). LAPACK dsygv's
// route (Golub & Van Loan, Matrix Computations, Sec. 8.7): the Cholesky factor
// M = L L^T turns the pencil into the ordinary symmetric problem
//
//     C w = lambda w,     C = L^-1 K L^-T,     v = L^-T w
//
// C by two triangular solves, symmetrized against their rounding, then diagonalized by
// sym_eigen under its own stopping rule. Returns {lambda, V}: the eigenvalues ASCENDING
// (sym_eigen leaves them unsorted; equal ones keep sym_eigen's order) and V row-major,
// column k the eigenvector of lambda[k], M-ORTHONORMAL, V^T M V = Id, so that
// V^T K V = diag(lambda) -- the normalization a modal analysis wants: a mode shape
// carries unit modal mass. Throws Solver_error, the message naming this function, for K
// or M not n x n, for either not symmetric (sym_eigen's test: to 1000 eps of its largest
// entry), for M not positive definite (a Cholesky pivot at or below n eps max_i(M_ii),
// see detail::cholesky) and when the rotations do not converge within max_sweeps.
//
// Accuracy, measured (ga_stencil_test.cpp): on seeded pencils of sizes 1 to 8 the
// residual K V - M V diag(lambda) to 1.3e-14 of (|K| + |lambda| |M|) |v|, V^T M V - Id
// to 1.4e-14. An eigenvalue carries an absolute error of about eps |K|. At a spread
// lambda_max / lambda_min = 1e8, a stiff and a soft spring in a chain return the soft
// mode exactly -- sym_eigen's stopping rule, relative to the whole matrix, loses
// nothing there -- while a pencil with that spread mixed into every entry returns its
// smallest eigenvalue to 2.4e-9, within the eps * 1e8 its own representation allows.
/////////////////////////////////////////////////////////////////////////////////////////
template <typename T>
std::pair<std::vector<T>, std::vector<T>>
generalized_sym_eigen(std::vector<T> const& K, std::vector<T> const& M, size_t n,
                      int max_sweeps = 50)
{
    if (K.size() != n * n || M.size() != n * n) {
        throw Solver_error("hd::ga::generalized_sym_eigen: K and M must be n x n");
    }
    auto is_symmetric = [n](std::vector<T> const& a) {
        T scale = T(0);
        for (T const x : a)
            scale = std::max(scale, std::abs(x));
        T const sym_tol =
            T(1000) * std::numeric_limits<T>::epsilon() * std::max(scale, T(1));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = i + 1; j < n; ++j)
                if (!(std::abs(a[i * n + j] - a[j * n + i]) <= sym_tol)) return false;
        return true;
    };
    if (!is_symmetric(K)) {
        throw Solver_error("hd::ga::generalized_sym_eigen: K is not symmetric");
    }
    if (!is_symmetric(M)) {
        throw Solver_error("hd::ga::generalized_sym_eigen: M is not symmetric");
    }
    std::vector<T> L;
    try {
        L = detail::cholesky(M, n);
    }
    catch (Solver_error const&) {
        throw Solver_error("hd::ga::generalized_sym_eigen: M is not positive definite");
    }
    // X = L^-1 K, column by column (forward substitution)
    std::vector<T> X(n * n);
    for (size_t c = 0; c < n; ++c) {
        for (size_t i = 0; i < n; ++i) {
            T s = K[i * n + c];
            for (size_t k = 0; k < i; ++k)
                s -= L[i * n + k] * X[k * n + c];
            X[i * n + c] = s / L[i * n + i];
        }
    }
    // C = X L^-T, i.e. row r of C solves L y = (row r of X)^T; then symmetrized
    std::vector<T> C(n * n);
    for (size_t r = 0; r < n; ++r) {
        for (size_t i = 0; i < n; ++i) {
            T s = X[r * n + i];
            for (size_t k = 0; k < i; ++k)
                s -= L[i * n + k] * C[r * n + k];
            C[r * n + i] = s / L[i * n + i];
        }
    }
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            T const s = (C[i * n + j] + C[j * n + i]) / T(2);
            C[i * n + j] = s;
            C[j * n + i] = s;
        }
    }
    detail::sym_eigen_result<T> e;
    try {
        e = detail::sym_eigen(std::move(C), n, max_sweeps);
    }
    catch (Solver_error const&) {
        throw Solver_error("hd::ga::generalized_sym_eigen: no convergence in max_sweeps "
                           "sweeps");
    }
    std::vector<size_t> order(n);
    for (size_t k = 0; k < n; ++k)
        order[k] = k;
    std::stable_sort(order.begin(), order.end(),
                     [&e](size_t a, size_t b) { return e.values[a] < e.values[b]; });
    // lambda sorted; V's column k = L^-T w of the eigenvector order[k] (back
    // substitution on L^T)
    std::vector<T> lambda(n);
    std::vector<T> V(n * n);
    for (size_t k = 0; k < n; ++k) {
        size_t const src = order[k];
        lambda[k] = e.values[src];
        for (size_t i = n; i-- > 0;) {
            T s = e.vectors[i * n + src];
            for (size_t j = i + 1; j < n; ++j)
                s -= L[j * n + i] * V[j * n + k];
            V[i * n + k] = s / L[i * n + i];
        }
    }
    return {std::move(lambda), std::move(V)};
}

} // namespace hd::ga
