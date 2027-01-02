// Hand-written bindings for the dense solvers of hd::ga (ga/detail/ga_solver.hpp).
//
// Why hand-written:
//
// - Six functions report a second result through an output pointer that defaults to
//   nullptr (rank_out, lambda_out, iters_out, certified_out): minnorm_solve,
//   pseudo_inverse, nullspace_basis, bvls_solve, qp_ls_solve, kkt_solve. The generator
//   drops them, as it cannot map the pointer. Here the extra results are returned beside
//   the solution, in a tuple, as try_unitize does in bindings_projections.cpp.
//
// - A matrix is taken in two forms: as a two-dimensional NumPy array, its sizes read from
//   its shape, and as the flat row-major list of C++, with the sizes as arguments. What
//   goes in decides what comes out: lists for lists, arrays for arrays (a matrix
//   two-dimensional). Vectors may be lists or arrays in both forms.
//
// - Several C++ functions leave the sizes to the caller: lu_solve, matrix_rank,
//   nullspace_basis, kkt_solve, ... read n * n entries of whatever they are given. A list
//   that is too short would be read past its end, so every size is checked here
//   (ValueError). For that reason the generator leaves lu_solve, lstsq_solve,
//   matrix_rank, nullspace_project and generalized_sym_eigen to this file as well
//   (SKIP_FREE_FN_NAMES in emit_nanobind.py); tridiag_solve checks its sizes itself.
//
// The array form of each function is registered BEFORE its list form: overloads are tried
// in that order, and an older NumPy converts an array of one entry to a number (2.5
// refuses it), so a matrix of one column would pass for a list there.

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "ga/detail/ga_solver.hpp"

namespace nb = nanobind;

namespace {

using vec = std::vector<double>;
using matrix_in = nb::ndarray<double const, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using matrix_out = nb::ndarray<nb::numpy, double, nb::ndim<2>>;
using vector_out = nb::ndarray<nb::numpy, double, nb::ndim<1>>;

vec flat(matrix_in const& A) { return vec(A.data(), A.data() + A.size()); }

// a NumPy array that owns the numbers of v
nb::capsule owner_of(vec* v)
{
    return nb::capsule(v, [](void* p) noexcept { delete static_cast<vec*>(p); });
}

vector_out to_array(vec v)
{
    auto* const p = new vec(std::move(v));
    return vector_out(p->data(), {p->size()}, owner_of(p));
}

matrix_out to_array(vec v, size_t rows, size_t ncols)
{
    auto* const p = new vec(std::move(v));
    return matrix_out(p->data(), {rows, ncols}, owner_of(p));
}

void require(bool ok, char const* function, char const* what)
{
    if (!ok) throw std::invalid_argument(std::string(function) + ": " + what);
}

size_t rank_or_any(std::optional<size_t> rank)
{
    return rank.value_or(hd::ga::detail::any_rank);
}

// the six functions with an output pointer, their sizes checked; both forms call these
std::pair<vec, size_t> minnorm(vec const& A, vec const& b, size_t ncols, double rtol,
                               std::optional<size_t> max_rank)
{
    require(A.size() == b.size() * ncols, "minnorm_solve",
            "A must have len(b) rows of ncols entries");
    size_t rank = 0;
    vec x = hd::ga::minnorm_solve(A, b, ncols, &rank, rtol, rank_or_any(max_rank));
    return {std::move(x), rank};
}

std::pair<vec, size_t> pinv(vec const& A, size_t rows, size_t ncols, double rtol)
{
    require(A.size() == rows * ncols, "pseudo_inverse",
            "A must have rows * ncols entries");
    size_t rank = 0;
    vec P = hd::ga::pseudo_inverse(A, rows, ncols, &rank, rtol);
    return {std::move(P), rank};
}

std::pair<vec, size_t> nullspace(vec const& A, size_t rows, size_t ncols, double rtol,
                                 std::optional<size_t> max_rank)
{
    require(A.size() == rows * ncols, "nullspace_basis",
            "A must have rows * ncols entries");
    size_t rank = 0;
    vec N = hd::ga::nullspace_basis(A, rows, ncols, &rank, rtol, rank_or_any(max_rank));
    return {std::move(N), rank};
}

std::pair<vec, size_t> bvls(vec const& A, vec const& b, size_t ncols, vec const& lo,
                            vec const& hi, size_t max_iter)
{
    require(A.size() == b.size() * ncols, "bvls_solve",
            "A must have len(b) rows of ncols entries");
    require(lo.size() == ncols && hi.size() == ncols, "bvls_solve",
            "lo and hi must have one entry per column of A");
    size_t iters = 0;
    vec x = hd::ga::bvls_solve(A, b, ncols, lo, hi, &iters, max_iter);
    return {std::move(x), iters};
}

std::tuple<vec, size_t, bool> qp_ls(vec const& A, vec const& b, size_t ncols,
                                    vec const& E, vec const& e, vec const& C,
                                    vec const& d, vec const& lo, vec const& hi, vec x,
                                    size_t max_iter, double tol)
{
    require(A.size() == b.size() * ncols, "qp_ls_solve",
            "A must have len(b) rows of ncols entries");
    require(E.size() == e.size() * ncols, "qp_ls_solve",
            "E must have len(e) rows of ncols entries");
    require(C.size() == d.size() * ncols, "qp_ls_solve",
            "C must have len(d) rows of ncols entries");
    require(lo.size() == ncols && hi.size() == ncols && x.size() == ncols, "qp_ls_solve",
            "lo, hi and x must have one entry per column of A");
    size_t iters = 0;
    bool certified = false;
    hd::ga::qp_ls_solve(A, b, ncols, E, e, C, d, lo, hi, x, &iters, max_iter, tol,
                        nullptr, &certified);
    return {std::move(x), iters, certified};
}

std::tuple<vec, vec, size_t> kkt(vec const& M, vec const& G, vec const& f, vec const& g,
                                 size_t n, size_t m, std::optional<size_t> rank_in)
{
    require(M.size() == n * n, "kkt_solve", "M must be n x n");
    require(G.size() == m * n, "kkt_solve", "G must be m x n");
    require(f.size() == n, "kkt_solve", "f must have n entries");
    require(g.size() == m, "kkt_solve", "g must have m entries");
    vec lambda;
    size_t rank = 0;
    vec x = hd::ga::kkt_solve(M, G, f, g, n, m, &lambda, &rank, rank_or_any(rank_in));
    return {std::move(x), std::move(lambda), rank};
}

vec lu(vec const& A, vec const& b, size_t n)
{
    require(A.size() == n * n, "lu_solve", "A must be n x n");
    require(b.size() == n, "lu_solve", "b must have n entries");
    return hd::ga::lu_solve(A, b, n);
}

vec lstsq(vec const& A, vec const& b, size_t ncols, double damping)
{
    require(A.size() == b.size() * ncols, "lstsq_solve",
            "A must have len(b) rows of ncols entries");
    return hd::ga::lstsq_solve(A, b, ncols, damping);
}

size_t rank_of(vec const& A, size_t rows, size_t ncols, double rtol)
{
    require(A.size() == rows * ncols, "matrix_rank", "A must have rows * ncols entries");
    return hd::ga::matrix_rank(A, rows, ncols, rtol);
}

vec project(vec const& A, vec const& v, size_t rows, size_t ncols, double damping)
{
    require(A.size() == rows * ncols, "nullspace_project",
            "A must have rows * ncols entries");
    require(v.size() == ncols, "nullspace_project",
            "v must have one entry per column of A");
    return hd::ga::nullspace_project(A, v, rows, ncols, damping);
}

std::pair<vec, vec> sym_eigen(vec const& K, vec const& M, size_t n, int max_sweeps)
{
    require(K.size() == n * n && M.size() == n * n, "generalized_sym_eigen",
            "K and M must be n x n");
    return hd::ga::generalized_sym_eigen(K, M, n, max_sweeps);
}

// an optional block of rows: None stands for no rows
vec rows_or_none(std::optional<matrix_in> const& A, std::optional<vec> const& rhs,
                 size_t ncols, char const* what)
{
    require(A.has_value() == rhs.has_value(), "qp_ls_solve", what);
    if (!A) return {};
    require(A->shape(0) == rhs->size() && A->shape(1) == ncols, "qp_ls_solve", what);
    return flat(*A);
}

} // anonymous namespace

void bind_solver(nb::module_& m)
{
    // ----- two-dimensional NumPy arrays ---------------------------------------------
    m.def(
        "minnorm_solve",
        [](matrix_in const& A, vec const& b, double rtol,
           std::optional<size_t> max_rank) {
            require(A.shape(0) == b.size(), "minnorm_solve", "A must have len(b) rows");
            auto [x, rank] = minnorm(flat(A), b, A.shape(1), rtol, max_rank);
            return std::pair{to_array(std::move(x)), rank};
        },
        nb::arg("A"), nb::arg("b"), nb::arg("rtol") = 1.0e-12,
        nb::arg("max_rank") = nb::none());
    m.def(
        "pseudo_inverse",
        [](matrix_in const& A, double rtol) {
            auto [P, rank] = pinv(flat(A), A.shape(0), A.shape(1), rtol);
            return std::pair{to_array(std::move(P), A.shape(1), A.shape(0)), rank};
        },
        nb::arg("A"), nb::arg("rtol") = 1.0e-12);
    m.def(
        "nullspace_basis",
        [](matrix_in const& A, double rtol, std::optional<size_t> max_rank) {
            size_t const ncols = A.shape(1);
            auto [N, rank] = nullspace(flat(A), A.shape(0), ncols, rtol, max_rank);
            return std::pair{to_array(std::move(N), ncols, ncols - rank), rank};
        },
        nb::arg("A"), nb::arg("rtol") = 1.0e-12, nb::arg("max_rank") = nb::none());
    m.def(
        "bvls_solve",
        [](matrix_in const& A, vec const& b, vec const& lo, vec const& hi,
           size_t max_iter) {
            require(A.shape(0) == b.size(), "bvls_solve", "A must have len(b) rows");
            auto [x, iters] = bvls(flat(A), b, A.shape(1), lo, hi, max_iter);
            return std::pair{to_array(std::move(x)), iters};
        },
        nb::arg("A"), nb::arg("b"), nb::arg("lo"), nb::arg("hi"),
        nb::arg("max_iter") = 0);
    m.def(
        "qp_ls_solve",
        [](matrix_in const& A, vec const& b, std::optional<matrix_in> const& E,
           std::optional<vec> const& e, std::optional<matrix_in> const& C,
           std::optional<vec> const& d, vec const& lo, vec const& hi, vec const& x,
           size_t max_iter, double tol) {
            size_t const ncols = A.shape(1);
            require(A.shape(0) == b.size(), "qp_ls_solve", "A must have len(b) rows");
            vec const Ef = rows_or_none(
                E, e, ncols, "E must have len(e) rows and A's columns, or both be None");
            vec const Cf = rows_or_none(
                C, d, ncols, "C must have len(d) rows and A's columns, or both be None");
            auto [y, iters, certified] =
                qp_ls(flat(A), b, ncols, Ef, e.value_or(vec{}), Cf, d.value_or(vec{}), lo,
                      hi, x, max_iter, tol);
            return std::tuple{to_array(std::move(y)), iters, certified};
        },
        nb::arg("A"), nb::arg("b"), nb::arg("E").none(), nb::arg("e").none(),
        nb::arg("C").none(), nb::arg("d").none(), nb::arg("lo"), nb::arg("hi"),
        nb::arg("x"), nb::arg("max_iter") = 0, nb::arg("tol") = 1.0e-10);
    m.def(
        "kkt_solve",
        [](matrix_in const& M, matrix_in const& G, vec const& f, vec const& g,
           std::optional<size_t> rank_in) {
            size_t const n = M.shape(0), mc = G.shape(0);
            require(M.shape(1) == n, "kkt_solve", "M must be square");
            require(G.shape(1) == n, "kkt_solve", "G must have as many columns as M");
            auto [x, lambda, rank] = kkt(flat(M), flat(G), f, g, n, mc, rank_in);
            return std::tuple{to_array(std::move(x)), to_array(std::move(lambda)), rank};
        },
        nb::arg("M"), nb::arg("G"), nb::arg("f"), nb::arg("g"),
        nb::arg("rank") = nb::none());
    m.def(
        "lu_solve",
        [](matrix_in const& A, vec const& b) {
            require(A.shape(0) == A.shape(1), "lu_solve", "A must be square");
            require(A.shape(0) == b.size(), "lu_solve", "A must have len(b) rows");
            return to_array(lu(flat(A), b, b.size()));
        },
        nb::arg("A"), nb::arg("b"));
    m.def(
        "lstsq_solve",
        [](matrix_in const& A, vec const& b, double damping) {
            require(A.shape(0) == b.size(), "lstsq_solve", "A must have len(b) rows");
            return to_array(lstsq(flat(A), b, A.shape(1), damping));
        },
        nb::arg("A"), nb::arg("b"), nb::arg("damping") = 0.0);
    m.def(
        "matrix_rank",
        [](matrix_in const& A, double rtol) {
            return rank_of(flat(A), A.shape(0), A.shape(1), rtol);
        },
        nb::arg("A"), nb::arg("rtol") = 1.0e-12);
    m.def(
        "nullspace_project",
        [](matrix_in const& A, vec const& v, double damping) {
            require(A.shape(1) == v.size(), "nullspace_project",
                    "v must have one entry per column of A");
            return to_array(project(flat(A), v, A.shape(0), A.shape(1), damping));
        },
        nb::arg("A"), nb::arg("v"), nb::arg("damping") = 0.0);
    m.def(
        "generalized_sym_eigen",
        [](matrix_in const& K, matrix_in const& M, int max_sweeps) {
            size_t const n = K.shape(0);
            require(K.shape(1) == n && M.shape(0) == n && M.shape(1) == n,
                    "generalized_sym_eigen", "K and M must be square and of one size");
            auto [lambda, V] = sym_eigen(flat(K), flat(M), n, max_sweeps);
            return std::pair{to_array(std::move(lambda)), to_array(std::move(V), n, n)};
        },
        nb::arg("K"), nb::arg("M"), nb::arg("max_sweeps") = 50);

    // ----- flat row-major lists, as in C++ -------------------------------------------
    m.def("minnorm_solve", &minnorm, nb::arg("A"), nb::arg("b"), nb::arg("ncols"),
          nb::arg("rtol") = 1.0e-12, nb::arg("max_rank") = nb::none(),
          "The Moore-Penrose solution A^+ b at any shape and rank: least squares where A "
          "has more rows than columns, minimum norm where it has fewer, both where its "
          "rank drops. Returns (x, rank); a pivot below rtol of the largest counts as "
          "zero.");
    m.def("pseudo_inverse", &pinv, nb::arg("A"), nb::arg("rows"), nb::arg("ncols"),
          nb::arg("rtol") = 1.0e-12,
          "The Moore-Penrose inverse A^+ as an ncols x rows matrix. Returns (A^+, rank). "
          "For one right-hand side minnorm_solve gives the same answer without forming "
          "it.");
    m.def("nullspace_basis", &nullspace, nb::arg("A"), nb::arg("rows"), nb::arg("ncols"),
          nb::arg("rtol") = 1.0e-12, nb::arg("max_rank") = nb::none(),
          "An orthonormal basis of the null space of A, one vector per COLUMN of an "
          "ncols x (ncols - rank) matrix. Returns (N, rank).");
    m.def("bvls_solve", &bvls, nb::arg("A"), nb::arg("b"), nb::arg("ncols"),
          nb::arg("lo"), nb::arg("hi"), nb::arg("max_iter") = 0,
          "The minimizer of |A x - b| within the box lo <= x <= hi (math.inf where a "
          "variable is unbounded). Returns (x, iterations); max_iter = 0 is the C++ "
          "default. Raises RuntimeError where it does not converge.");
    m.def(
        "qp_ls_solve", &qp_ls, nb::arg("A"), nb::arg("b"), nb::arg("ncols"), nb::arg("E"),
        nb::arg("e"), nb::arg("C"), nb::arg("d"), nb::arg("lo"), nb::arg("hi"),
        nb::arg("x"), nb::arg("max_iter") = 0, nb::arg("tol") = 1.0e-10,
        "The minimizer of |A x - b| with E x = e, C x >= d and lo <= x <= hi (empty "
        "lists for no rows). x is a FEASIBLE starting point and is not changed. Returns "
        "(x, iterations, certified); certified is False where the solver stopped at a "
        "point it could not prove to be the optimum. Raises RuntimeError for a start "
        "that is not feasible and where it does not converge.");
    m.def("kkt_solve", &kkt, nb::arg("M"), nb::arg("G"), nb::arg("f"), nb::arg("g"),
          nb::arg("n"), nb::arg("m"), nb::arg("rank") = nb::none(),
          "The constrained system M x + G^T l = f, G x = g, with M (n x n) symmetric and "
          "G (m x n) of any rank: the accelerations x and the multipliers l of a "
          "mechanism with constraints. Returns (x, l, rank of G); where rows of G depend "
          "on each other, l is the multiplier of minimum norm.");
    m.def("lu_solve", &lu, nb::arg("A"), nb::arg("b"), nb::arg("n"),
          "The solution of the square system A x = b. A singular A is not refused: "
          "minnorm_solve is the function for a system that may lose rank.");
    m.def("lstsq_solve", &lstsq, nb::arg("A"), nb::arg("b"), nb::arg("ncols"),
          nb::arg("damping") = 0.0,
          "minnorm_solve without the rank; with damping > 0 the damped least-squares "
          "(Tikhonov) solution instead.");
    m.def("matrix_rank", &rank_of, nb::arg("A"), nb::arg("rows"), nb::arg("ncols"),
          nb::arg("rtol") = 1.0e-12, "The number of pivots above rtol of the largest.");
    m.def("nullspace_project", &project, nb::arg("A"), nb::arg("v"), nb::arg("rows"),
          nb::arg("ncols"), nb::arg("damping") = 0.0,
          "The part of v that A does not see: v - A^+ A v.");
    m.def("generalized_sym_eigen", &sym_eigen, nb::arg("K"), nb::arg("M"), nb::arg("n"),
          nb::arg("max_sweeps") = 50,
          "K v = lambda M v for symmetric K and M, M positive definite: (lambda, V), the "
          "eigenvalues ascending, the eigenvectors the columns of V with V^T M V = 1.");
}
