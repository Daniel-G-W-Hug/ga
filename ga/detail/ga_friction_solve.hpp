#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_solver.hpp" // lu_solve, minnorm_solve, nullspace_basis, bvls_solve

#include <algorithm> // std::max, std::find
#include <array>     // std::array
#include <cmath>     // std::abs, std::sqrt
#include <cstddef>   // size_t
#include <limits>    // std::numeric_limits
#include <stdexcept> // std::runtime_error
#include <string>    // std::string, std::to_string
#include <utility>   // std::move, std::pair
#include <vector>    // std::vector

/////////////////////////////////////////////////////////////////////////////////////////
// provides the arithmetic of contacts with friction, shared by the closed-loop and
// contact layers of pga2dp and pga3dp:
//
// - detail::friction_solve()  -> the accelerations and multipliers when the friction
//                                forces follow the normal multipliers
// - detail::slip_response, detail::slip_end, detail::slip_ends()
//                             -> which of several contacts slip and which way, found
//                                together
// - detail::take_out_held()   -> without the directions the other constraints hold
// - detail::slip_or_rest()    -> the same for one contact
// - detail::force_cone, detail::cones_admit()
//                             -> whether contact forces inside their friction cones can
//                                add up to a given generalized force
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// A constraint row that may slide with friction: the constraint behind it, -1 for a row
// that does not, and whether its surface is one-sided and rubs only while it presses.
struct sliding_row {
    int constraint{-1};
    bool one_sided{false};
};

// Rows that carry A x = rhs (m x m) by themselves: x with every sliding row pushing the
// way the min-norm solution has it, a one-sided one never pulling, and one sliding row
// after another unloaded onto the rest until none of the loaded ones is left to spare.
// Which are left depends on the way taken through the null space (way: 0, 1, ...: along
// or against its first basis vector, its second, ...). Empty if there is no such x.
template <typename T>
std::vector<size_t> loaded_rows(std::vector<T> const& A, std::vector<T> const& rhs,
                                std::vector<sliding_row> const& sliding, size_t way)
{
    size_t const m = rhs.size();
    T const inf = std::numeric_limits<T>::infinity();
    std::vector<T> x = hd::ga::minnorm_solve(A, rhs, m), lo(m, -inf), hi(m, inf);
    T most = 0.0, size = 0.0, miss = 0.0;
    for (size_t i = 0; i < m; ++i) {
        most = std::max(most, std::abs(x[i]));
        size = std::max(size, std::abs(rhs[i]));
        if (sliding[i].constraint < 0) continue;
        if (sliding[i].one_sided || !(x[i] > T(0.0))) hi[i] = T(0.0);
        else lo[i] = T(0.0);
    }
    x = hd::ga::bvls_solve(A, rhs, m, lo, hi);
    for (size_t i = 0; i < m; ++i) {
        T r = -rhs[i];
        for (size_t j = 0; j < m; ++j)
            r += A[i * m + j] * x[j];
        miss = std::max(miss, std::abs(r));
    }
    std::vector<size_t> on;
    if (!(miss <= T(1e-9) * size)) return on;
    for (size_t i = 0; i < m; ++i)
        if (std::abs(x[i]) > T(1e-12) * most) on.push_back(i);
    while (!on.empty()) {
        size_t const k = on.size();
        std::vector<T> As(m * k);
        for (size_t i = 0; i < m; ++i)
            for (size_t j = 0; j < k; ++j)
                As[i * k + j] = A[i * m + on[j]];
        std::vector<T> const N = hd::ga::nullspace_basis(As, m, k);
        size_t const d = N.size() / k;
        if (d == 0) break;
        T const sign = (way % 2 == 0) ? T(1.0) : T(-1.0);
        size_t const c = (way / 2) % d;
        T step = inf;
        size_t off = k;
        for (size_t j = 0; j < k; ++j) {
            T const z = sign * N[j * d + c];
            if (sliding[on[j]].constraint < 0 || !(z * x[on[j]] < T(0.0))) continue;
            if (-x[on[j]] / z < step) {
                step = -x[on[j]] / z;
                off = j;
            }
        }
        if (off == k) break;
        for (size_t j = 0; j < k; ++j)
            x[on[j]] += step * sign * N[j * d + c];
        on.erase(on.begin() + long(off));
    }
    return on;
}

// M (n x n) q-ddot + W^T lambda = tau,  G (m x n) q-ddot = gbias, W the rows the forces
// act through: G's, a sliding row's with its friction. Not symmetric, so not kkt_solve:
// with M positive definite,
//
//     q-ddot = M^-1 (tau - W^T lambda),     (G M^-1 W^T) lambda = G M^-1 tau - gbias,
//
// solved min-norm (a contact set may be redundant). sliding describes the rows; spare is
// an orthonormal basis of null(G^T) (m x its dimension, empty if none), taken from G
// alone: whether a row repeats others must not depend on the friction, nor on the
// rounding of A, whose rank may come out larger. A sliding row's own pivot, its entry of
// G M^-1 W^T after the other rows, must be positive: otherwise no acceleration is
// consistent with the contact law, or two are, one pressing and one lifting off --
// Painleve's paradox, refused. Where
// rows of G repeat each other (a box on more corners than it needs) a repeated row has
// the pivot zero with or without friction, so there the test runs within a largest set of
// independent rows. `who` names the caller in the messages. `more` holds further
// right-hand sides for tau, solved with the same matrices; their accelerations and
// multipliers go to more_out.
//
// friction_solve_rows() takes the rows as they are; friction_solve(), below, also turns
// the friction of a row that pulls.
template <typename T>
std::vector<T> friction_solve_rows(
    std::vector<T> const& M, std::vector<T> const& G, std::vector<T> const& W,
    std::vector<T> const& tau, std::vector<T> const& gbias,
    std::vector<sliding_row> const& sliding, std::vector<T> const& spare,
    std::string const& who, std::vector<T>* lambda_out,
    std::vector<std::vector<T>> const& more = {},
    std::vector<std::pair<std::vector<T>, std::vector<T>>>* more_out = nullptr)
{
    size_t const n = tau.size(), m = gbias.size();
    // M^-1 tau and M^-1 W_j, the mass solve checked: M must be positive definite
    std::vector<T> const Mt = hd::ga::lu_solve(M, tau, n);
    T res = 0.0, scale = 0.0;
    for (size_t i = 0; i < n; ++i) {
        T ri = -tau[i];
        for (size_t k = 0; k < n; ++k)
            ri += M[i * n + k] * Mt[k];
        res = std::max(res, std::abs(ri));
        scale = std::max(scale, std::abs(tau[i]));
    }
    if (!(res <= 1e-8 * (scale + T(1.0))))
        throw std::runtime_error(who +
                                 ": sliding friction needs a "
                                 "positive definite mass matrix (no massless body)");
    std::vector<std::vector<T>> MW(m);
    for (size_t j = 0; j < m; ++j)
        MW[j] = hd::ga::lu_solve(
            M, std::vector<T>(W.begin() + long(j * n), W.begin() + long(j * n + n)), n);
    auto Grow = [&](size_t i, std::vector<T> const& x) {
        T s = 0.0;
        for (size_t k = 0; k < n; ++k)
            s += G[i * n + k] * x[k];
        return s;
    };
    std::vector<T> A(m * m);
    for (size_t i = 0; i < m; ++i)
        for (size_t j = 0; j < m; ++j)
            A[i * m + j] = Grow(i, MW[j]);

    // Painleve: a sliding row's pivot in B (m x m) after the other rows of the set K
    auto pivot_of = [m](std::vector<T> const& B, size_t i, std::vector<size_t> const& K) {
        T pivot = B[i * m + i];
        std::vector<T> Boo, Boi, Bio;
        for (size_t const a : K) {
            if (a == i) continue;
            for (size_t const b : K)
                if (b != i) Boo.push_back(B[a * m + b]);
            Boi.push_back(B[a * m + i]);
            Bio.push_back(B[i * m + a]);
        }
        if (Boi.empty()) return pivot;
        std::vector<T> const z = hd::ga::minnorm_solve(Boo, Boi, Boi.size());
        for (size_t a = 0; a < z.size(); ++a)
            pivot -= Bio[a] * z[a];
        return pivot;
    };
    // the first sliding row of K whose pivot is not positive, m if there is none; the
    // scale is the row's own entry without friction
    auto refused = [&](std::vector<size_t> const& K) {
        for (size_t const i : K) {
            if (sliding[i].constraint < 0) continue;
            std::vector<T> const Gi(G.begin() + long(i * n), G.begin() + long(i * n + n));
            T const P = Grow(i, hd::ga::lu_solve(M, Gi, n));
            if (!(pivot_of(A, i, K) > 1e-12 * P)) return i;
        }
        return m;
    };
    std::vector<size_t> K(m);
    for (size_t i = 0; i < m; ++i)
        K[i] = i;
    size_t bad = refused(K);
    if (bad != m) {
        // rows that repeat others leave K: those without a pivot in G M^-1 G^T
        std::vector<T> S(m * m);
        for (size_t j = 0; j < m; ++j) {
            std::vector<T> const Gj(G.begin() + long(j * n), G.begin() + long(j * n + n));
            std::vector<T> const MG = hd::ga::lu_solve(M, Gj, n);
            for (size_t i = 0; i < m; ++i)
                S[i * m + j] = Grow(i, MG);
        }
        T const repeats = constraint_rtol_sq<T>; // (a pivot of S)
        auto independent = [&](std::vector<size_t> const& order) {
            std::vector<size_t> set;
            for (size_t const i : order) {
                set.push_back(i);
                if (!(pivot_of(S, i, set) > repeats * S[i * m + i])) set.pop_back();
            }
            return set;
        };
        std::vector<size_t> const all = K;
        K = independent(all);
        if (K.size() < m) bad = refused(K);
        if (bad != m && K.size() < m) {
            // there are several such sets, and one that cannot carry the present load
            // says nothing: the test is for one that can
            std::vector<T> rhs(m);
            for (size_t i = 0; i < m; ++i)
                rhs[i] = Grow(i, Mt) - gbias[i];
            size_t const ways = 2 * (m - K.size());
            for (size_t way = 0; way < ways && bad != m; ++way) {
                std::vector<size_t> order = loaded_rows(A, rhs, sliding, way);
                size_t const loaded = order.size();
                if (loaded == 0) break;
                for (size_t const i : all)
                    if (std::find(order.begin(), order.end(), i) == order.end())
                        order.push_back(i);
                K = independent(order);
                // (the loaded ones come first; they may repeat each other all the same)
                if (K.size() >= loaded && K[loaded - 1] == order[loaded - 1])
                    bad = refused(K);
            }
        }
    }
    if (bad != m)
        throw std::runtime_error(
            who + ": the sliding point of constraint " +
            std::to_string(sliding[bad].constraint) +
            " has no consistent acceleration: its friction is too large for the "
            "configuration (Painleve's paradox)");

    // where rows repeat each other: lambda perpendicular to null(G^T), which A leaves
    // open (N^T A = 0 for N its orthonormal basis, `spare`)
    std::vector<T> An = A;
    if (size_t const d = spare.size() / std::max(m, size_t(1)); d > 0) {
        T size = 0.0;
        for (size_t i = 0; i < m; ++i)
            size = std::max(size, std::abs(A[i * m + i]));
        for (size_t i = 0; i < m; ++i)
            for (size_t j = 0; j < m; ++j)
                for (size_t k = 0; k < d; ++k)
                    An[i * m + j] += size * spare[i * d + k] * spare[j * d + k];
    }
    auto solve = [&](std::vector<T> const& Mtau, std::vector<T>& lambda) {
        std::vector<T> rhs(m);
        for (size_t i = 0; i < m; ++i)
            rhs[i] = Grow(i, Mtau) - gbias[i];
        lambda = hd::ga::minnorm_solve(An, rhs, m);
        std::vector<T> qdd = Mtau;
        for (size_t j = 0; j < m; ++j)
            for (size_t k = 0; k < n; ++k)
                qdd[k] -= lambda[j] * MW[j][k];
        return qdd;
    };
    std::vector<T> lambda;
    std::vector<T> qdd = solve(Mt, lambda);
    if (lambda_out) *lambda_out = lambda;
    if (more_out)
        for (auto const& t : more) {
            std::vector<T> lam;
            std::vector<T> q = solve(hd::ga::lu_solve(M, t, n), lam);
            more_out->push_back({std::move(q), std::move(lam)});
        }
    return qdd;
}

// The sliding rows of W at the multipliers' signs. W_r = G_r - mu s J rubs against the
// slip s while lambda_r < 0 presses, and along it where the row pulls: there it becomes
// G_r + mu s J, or G_r for a surface that rubs only while it presses.
template <typename T>
void oppose_slips(std::vector<T>& W, std::vector<T> const& G,
                  std::vector<sliding_row> const& sliding, std::vector<T> const& lambda)
{
    size_t const m = lambda.size(), n = (m > 0) ? W.size() / m : 0;
    for (size_t i = 0; i < m; ++i) {
        if (sliding[i].constraint < 0 || !(lambda[i] > T(0.0))) continue;
        for (size_t k = 0; k < n; ++k) {
            T const g = G[i * n + k];
            W[i * n + k] = sliding[i].one_sided ? g : T(2.0) * g - W[i * n + k];
        }
    }
}

// The same with the friction mu abs(lambda_r) against the slip whichever way a sliding
// row pushes: solved again with the rows that pull turned, until the signs agree. Among
// rows that repeat each other (a box on more corners than it needs) they may take turns
// for ever, or have no agreement at all: one that pulls with its friction and presses
// without. Such a row then goes without friction, as in slip_ends() (the layers' readings
// of its force still count mu N). rank: how many rows of G hold by themselves
// (constraint_rank()).
template <typename T>
std::vector<T>
friction_solve(std::vector<T> const& M, std::vector<T> const& G, std::vector<T> const& W,
               std::vector<T> const& tau, std::vector<T> const& gbias,
               std::vector<sliding_row> const& sliding, size_t rank,
               std::string const& who, std::vector<T>* lambda_out,
               std::vector<std::vector<T>> const& more = {},
               std::vector<std::pair<std::vector<T>, std::vector<T>>>* more_out = nullptr)
{
    size_t const m = gbias.size(), n = tau.size();
    std::vector<T> spare;
    if (m > 1) {
        std::vector<T> Gt(n * m);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; k < n; ++k)
                Gt[k * m + i] = G[i * n + k];
        spare = hd::ga::nullspace_basis(Gt, n, m, nullptr, 1.0e-12, rank);
    }
    std::vector<T> lambda, turned_for(m, T(0.0));
    std::vector<char> smooth(m, 0);
    std::vector<T> qdd = friction_solve_rows(M, G, W, tau, gbias, sliding, spare, who,
                                             &lambda, more, more_out);
    for (size_t pass = 0;; ++pass) {
        size_t first = m;
        for (size_t i = m; i-- > 0;)
            if (sliding[i].constraint >= 0 && !smooth[i] &&
                (lambda[i] > T(0.0)) != (turned_for[i] > T(0.0)))
                first = i;
        if (first == m) break;
        if (pass <= m) turned_for = lambda;
        else smooth[first] = 1;
        std::vector<T> Wt = W;
        oppose_slips(Wt, G, sliding, turned_for);
        for (size_t i = 0; i < m; ++i)
            for (size_t k = 0; smooth[i] && k < n; ++k)
                Wt[i * n + k] = G[i * n + k];
        if (more_out) more_out->clear();
        qdd = friction_solve_rows(M, G, Wt, tau, gbias, sliding, spare, who, &lambda,
                                  more, more_out);
    }
    if (lambda_out) *lambda_out = lambda;
    return qdd;
}

// How the slip rates and the normal forces of k sliding contacts follow from the
// tangential forces p of the ground on them, taken AGAINST the slip:
//
//     a = a0 - D p,     N = N0 + E p
//
// each contact with one tangent in the plane and two in space (nt); rows and columns are
// ordered contact by contact. `alone`: the inverse inertia along a contact's tangents
// (the larger one) with no constraint at work, what take_out_held() measures D against.
template <typename T> struct slip_response {
    size_t nt{1};
    std::vector<T> a0, N0; // k nt, k
    std::vector<T> D, E;   // (k nt) x (k nt), k x (k nt)
    std::vector<T> alone;  // k
};

// one of the contacts: its slip velocity along its tangents, its friction coefficient
// and the one up to which it stays at rest; a direction marked fixed is kept. Out: the
// direction its friction acts against, the tangential force p and the normal force N it
// has with it, and whether it still slides
template <typename T> struct slip_end {
    std::array<T, 2> v{};
    T mu{0.0};
    T mu_rest{0.0};
    std::array<T, 2> dir{};
    bool fixed{false};
    std::array<T, 2> p{};
    T N{0.0};
    bool slides{true};
};

// Take the directions out in which the other constraints hold a contact already: two
// corners of a box that stick hold a third one along the ground, one hinged to the ground
// leaves it a single direction. What is left of the inverse inertia D along such a
// direction is rounding, and friction found by dividing by it has no bound and no
// meaning. It gets no slip and no part of the others' friction, and so none of its own.
//
// For an IMPACT, where v is all there is. Not for the slips of a motion: a corner of a
// box that turns about another one is held across its path and still accelerates that
// way, towards the center of its circle -- a part of a0 this would delete.
template <typename T> void take_out_held(slip_response<T>& r, std::vector<slip_end<T>>& c)
{
    size_t const k = c.size(), nt = r.nt, cols = k * nt;
    for (size_t i = 0; i < k; ++i) {
        size_t const o = i * nt;
        auto D = [&](size_t a, size_t b) -> T& { return r.D[a * cols + b]; };
        // the principal directions of its own block of D, and D along them
        std::array<std::array<T, 2>, 2> dir{{{T(1.0), T(0.0)}, {T(0.0), T(1.0)}}};
        std::array<T, 2> along{D(o, o), T(0.0)};
        if (nt == 2) {
            T const mean = T(0.5) * (D(o, o) + D(o + 1, o + 1));
            T const x = T(0.5) * (D(o, o) - D(o + 1, o + 1));
            T const y = T(0.5) * (D(o, o + 1) + D(o + 1, o));
            T const turn = T(0.5) * std::atan2(y, x), half = std::sqrt(x * x + y * y);
            dir = {{{std::cos(turn), std::sin(turn)}, {-std::sin(turn), std::cos(turn)}}};
            along = {mean + half, mean - half};
        }
        for (size_t q = 0; q < nt; ++q) {
            if (along[q] > constraint_rtol_sq<T> * r.alone[i]) continue;
            auto const& e = dir[q];
            auto part = [&](auto const& at) { // take e's part out of (at(0), at(1))
                T sum = 0.0;
                for (size_t a = 0; a < nt; ++a)
                    sum += e[a] * at(a);
                for (size_t a = 0; a < nt; ++a)
                    at(a) -= sum * e[a];
            };
            part([&](size_t a) -> T& { return r.a0[o + a]; });
            part([&](size_t a) -> T& { return c[i].v[a]; });
            for (size_t j = 0; j < cols; ++j)
                part([&](size_t a) -> T& { return D(o + a, j); });
            for (size_t j = 0; j < cols; ++j)
                part([&](size_t a) -> T& { return D(j, o + a); });
            for (size_t a = 0; a < nt; ++a)
                for (size_t b = 0; b < nt; ++b)
                    D(o + a, o + b) += r.alone[i] * e[a] * e[b];
        }
    }
}

// One contact: the tangential force p in w = b - K p (K 2 x 2; in the plane its second
// row is the identity's), with the normal force N = Nr + e p, Nr > 0. Returns 0 where p
// = K^-1 b keeps it at rest, abs(p) <= mu_rest N; otherwise the c > 0 of the slip w = c p
// that goes on, abs(p) = mu N.
template <typename T>
T slip_or_rest(std::array<T, 4> const& K, std::array<T, 2> const& b,
               std::array<T, 2> const& e, T Nr, T mu, T mu_rest, std::array<T, 2>& p)
{
    // p of (K + c) p = b, and whether it leaves the cone
    auto at = [&](T c) {
        T const k0 = K[0] + c, k3 = K[3] + c, det = k0 * k3 - K[1] * K[2];
        return std::array<T, 2>{(k3 * b[0] - K[1] * b[1]) / det,
                                (k0 * b[1] - K[2] * b[0]) / det};
    };
    auto outside = [&](std::array<T, 2> const& y, T limit) {
        return !(std::sqrt(y[0] * y[0] + y[1] * y[1]) <=
                 limit * (Nr + e[0] * y[0] + e[1] * y[1]));
    };
    p = at(T(0.0));
    if (!outside(p, mu_rest)) return T(0.0);
    T const Kn = std::abs(K[0]) + std::abs(K[1]) + std::abs(K[2]) + std::abs(K[3]);
    T const bn = std::sqrt(b[0] * b[0] + b[1] * b[1]);
    T const en = std::sqrt(e[0] * e[0] + e[1] * e[1]);
    T lo = T(0.0), hi = Kn + T(2.0) * bn * (T(1.0) + mu * en) / (mu * Nr);
    for (int it = 0; it < 200 && hi - lo > T(1e-15) * hi; ++it) {
        T const mid = T(0.5) * (lo + hi);
        if (outside(at(mid), mu)) lo = mid;
        else hi = mid;
    }
    p = at(hi);
    return hi;
}

// The directions of several slips after the time dt, found together:
//
//     w = v + dt (a0 - D p),     w = c p with c >= 0,     abs(p) = mu N where c > 0,
//
// the slip going on, friction against it; or w = 0 and abs(p) <= mu_rest N: friction
// brings it to rest, or keeps it there. Contacts on one body turn each other's slips, so
// this is one problem and not one per contact. Solved contact by contact, each exactly
// with the others' forces as they are (Gauss-Seidel), until none changes: false if they
// still did after `sweeps`.
template <typename T>
bool slip_ends(slip_response<T> const& r, std::vector<slip_end<T>>& c, T dt,
               int sweeps = 2000)
{
    size_t const k = c.size(), nt = r.nt, cols = k * nt;
    std::vector<T> p(cols, T(0.0));
    std::vector<char> moving(k);   // which of them move at the start
    std::vector<int> loose(k, 0);  // how often each broke loose during the solve
    std::vector<char> stuck(k, 1); // what it did in the last sweep
    for (size_t i = 0; i < k; ++i)
        moving[i] = c[i].v[0] != T(0.0) || c[i].v[1] != T(0.0);
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        T change = 0.0, size = 0.0;
        for (size_t i = 0; i < k; ++i) {
            // this contact's own matrices, and the others' effect
            std::array<T, 2> b{}, e{}, x{};
            std::array<T, 4> K{}; // dt D_ii
            T Nr = r.N0[i];
            for (size_t j = 0; j < cols; ++j)
                if (j / nt != i) Nr += r.E[i * cols + j] * p[j];
            for (size_t a = 0; a < nt; ++a) {
                size_t const row = i * nt + a;
                b[a] = c[i].v[a] + dt * r.a0[row];
                for (size_t j = 0; j < cols; ++j)
                    if (j / nt != i) b[a] -= dt * r.D[row * cols + j] * p[j];
                for (size_t q = 0; q < nt; ++q)
                    K[a * 2 + q] = dt * r.D[row * cols + i * nt + q];
                e[a] = r.E[i * cols + i * nt + a];
            }
            if (nt == 1) K[3] = T(1.0);
            T const mu = c[i].mu;
            c[i].slides = true;
            if (c[i].fixed) {
                T const den = T(1.0) - mu * (e[0] * c[i].dir[0] + e[1] * c[i].dir[1]);
                if (Nr > T(0.0) && den > T(0.0))
                    x = {mu * Nr / den * c[i].dir[0], mu * Nr / den * c[i].dir[1]};
            }
            else if (!(mu * Nr > T(0.0))) { // no friction, or it carries nothing
                T const bn = std::sqrt(b[0] * b[0] + b[1] * b[1]);
                if (bn > T(0.0)) c[i].dir = {b[0] / bn, b[1] / bn};
            }
            else {
                // (one that breaks loose again after another's friction had caught it
                // has left its static friction behind: with mu_rest > mu the two would
                // take turns for ever)
                T const cc =
                    slip_or_rest(K, b, e, Nr, mu, (loose[i] > 1) ? mu : c[i].mu_rest, x);
                c[i].slides = cc > T(0.0);
                if (c[i].slides && stuck[i]) ++loose[i];
                stuck[i] = !c[i].slides;
                // (one that moves on by nothing but rounding has come to rest)
                T const Kn = std::abs(K[0]) + std::abs(K[1]) + std::abs(K[2]) +
                             ((nt == 1) ? T(0.0) : std::abs(K[3]));
                if (moving[i] && cc <= T(1e-6) * Kn) c[i].slides = false;
                T const xn = std::sqrt(x[0] * x[0] + x[1] * x[1]);
                if (xn > T(0.0)) c[i].dir = {x[0] / xn, x[1] / xn};
            }
            c[i].N = Nr + e[0] * x[0] + e[1] * x[1];
            c[i].p = x;
            for (size_t a = 0; a < nt; ++a) {
                change = std::max(change, std::abs(x[a] - p[i * nt + a]));
                size = std::max(size, std::abs(x[a]));
                p[i * nt + a] = x[a];
            }
        }
        if (change <= T(1e-13) * size) return true;
    }
    return false;
}

// The force a contact with friction can exert: N (n + mu u), N >= 0, u any combination of
// the tangents with abs(u) <= 1. The members are the generalized forces (length n) of a
// unit force along the normal and along each tangent -- one in the plane, two
// perpendicular ones in space.
template <typename T> struct force_cone {
    std::vector<T> normal;
    std::vector<std::vector<T>> tangents;
    T mu{0.0};
};

// Whether the generalized force Q is a sum of one force out of every cone, multiples
// (>= 0) of the columns `pushes` and arbitrary multiples of the columns `free`. A body
// resting on several contacts leaves the split of its load among them open -- two corners
// of a box may push against each other along the ground, and four share its weight in
// many ways -- and it stays at rest as long as SOME split keeps every contact inside its
// cone; that the split a solver happened to return leaves one says nothing.
//
// Non-negative least squares on the cones' edges n + mu u. In the plane a cone has two;
// in space the round cone starts with four, and edges are added where they lower the
// residual until Q is reached or the residual proves that no edge gets there. The
// equations are scaled to the size of their coefficients, and Q counts as reached when
// the residual is below tol abs(Q).
template <typename T>
bool cones_admit(std::vector<T> const& Q, std::vector<std::vector<T>> const& free,
                 std::vector<std::vector<T>> const& pushes,
                 std::vector<force_cone<T>> const& cones, T tol)
{
    size_t const n = Q.size();
    std::vector<T> scale(n, T(0.0));
    auto widen = [&](std::vector<T> const& c, T f) {
        for (size_t i = 0; i < n; ++i)
            scale[i] = std::max(scale[i], std::abs(f * c[i]));
    };
    for (auto const& c : free)
        widen(c, T(1.0));
    for (auto const& c : pushes)
        widen(c, T(1.0));
    for (auto const& c : cones) {
        widen(c.normal, T(1.0));
        for (auto const& t : c.tangents)
            widen(t, c.mu);
    }
    for (T& si : scale)
        si = (si > T(0.0)) ? T(1.0) / si : T(1.0);

    std::vector<std::vector<T>> cols;
    std::vector<T> lo;
    auto add = [&](std::vector<T> c, T bound) {
        for (size_t i = 0; i < n; ++i)
            c[i] *= scale[i];
        cols.push_back(std::move(c));
        lo.push_back(bound);
    };
    T const inf = std::numeric_limits<T>::infinity();
    for (auto const& c : free)
        add(c, -inf);
    for (auto const& c : pushes)
        add(c, T(0.0));
    // the edge n + mu (a t1 + b t2) of cone c, (a, b) a unit direction
    struct direction {
        size_t cone;
        T a, b;
    };
    std::vector<direction> dir(cols.size(), direction{cones.size(), T(0.0), T(0.0)});
    auto add_edge = [&](size_t c, T a, T b) {
        std::vector<T> e = cones[c].normal;
        for (size_t i = 0; i < n; ++i) {
            e[i] += cones[c].mu * a * cones[c].tangents[0][i];
            if (cones[c].tangents.size() > 1)
                e[i] += cones[c].mu * b * cones[c].tangents[1][i];
        }
        add(std::move(e), T(0.0));
        dir.push_back({c, a, b});
    };
    bool round = false;
    for (size_t c = 0; c < cones.size(); ++c) {
        if (!(cones[c].mu > T(0.0))) { // no friction: the cone is its normal
            add_edge(c, T(0.0), T(0.0));
            continue;
        }
        add_edge(c, T(1.0), T(0.0));
        add_edge(c, T(-1.0), T(0.0));
        if (cones[c].tangents.size() < 2) continue;
        round = true;
        add_edge(c, T(0.0), T(1.0));
        add_edge(c, T(0.0), T(-1.0));
    }

    std::vector<T> b(n);
    T size = T(0.0);
    for (size_t i = 0; i < n; ++i) {
        b[i] = Q[i] * scale[i];
        size = std::max(size, std::abs(b[i]));
    }
    if (!(size > T(0.0))) return true;
    for (int pass = 0; pass < 40; ++pass) {
        size_t const nc = cols.size();
        std::vector<T> A(n * nc);
        for (size_t j = 0; j < nc; ++j)
            for (size_t i = 0; i < n; ++i)
                A[i * nc + j] = cols[j][i];
        std::vector<T> const x = hd::ga::bvls_solve(A, b, nc, lo, std::vector<T>(nc, inf),
                                                    nullptr, 50 * nc + 100);
        std::vector<T> r = b;
        T res = T(0.0), rr = T(0.0);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < nc; ++j)
                r[i] -= A[i * nc + j] * x[j];
            res = std::max(res, std::abs(r[i]));
            rr += r[i] * r[i];
        }
        if (res <= tol * size) return true;
        if (!round) return false;
        // the edges to add: the one along the residual, where it still lowers it, and the
        // one along the tangential force the contact carries now. The residual separates
        // Q from the cones once no edge gains more than half its square over the load.
        std::vector<direction> next;
        T load = T(0.0), gain = T(0.0);
        for (size_t c = 0; c < cones.size(); ++c) {
            if (cones[c].tangents.size() < 2) continue;
            T f1 = T(0.0), f2 = T(0.0), N = T(0.0);
            for (size_t j = 0; j < nc; ++j) {
                if (dir[j].cone != c) continue;
                f1 += x[j] * dir[j].a;
                f2 += x[j] * dir[j].b;
                N += x[j];
            }
            load += N;
            T gn = T(0.0), g1 = T(0.0), g2 = T(0.0);
            for (size_t i = 0; i < n; ++i) {
                gn += r[i] * scale[i] * cones[c].normal[i];
                g1 += r[i] * scale[i] * cones[c].tangents[0][i];
                g2 += r[i] * scale[i] * cones[c].tangents[1][i];
            }
            T const g = std::sqrt(g1 * g1 + g2 * g2), f = std::sqrt(f1 * f1 + f2 * f2);
            gain = std::max(gain, gn + cones[c].mu * g);
            if (!(cones[c].mu > T(0.0))) continue;
            if (g > T(0.0)) next.push_back({c, g1 / g, g2 / g});
            if (f > T(0.0)) next.push_back({c, f1 / f, f2 / f});
        }
        if (!(gain * load > T(0.5) * rr)) return false;
        for (direction const& e : next)
            add_edge(e.cone, e.a, e.b);
    }
    return false;
}

} // namespace hd::ga::detail
