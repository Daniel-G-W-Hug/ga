#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_friction_solve.hpp" // slip_response, slip_end, slip_ends
#include "ga_solver.hpp"         // lu_solve, minnorm_solve

#include <algorithm> // std::max, std::min
#include <array>     // std::array
#include <cmath>     // std::abs, std::hypot, std::sqrt
#include <cstddef>   // size_t
#include <limits>    // std::numeric_limits
#include <stdexcept> // std::runtime_error
#include <vector>    // std::vector

/////////////////////////////////////////////////////////////////////////////////////////
// provides the arithmetic of an impact with restitution and friction, shared by the
// ground contacts of pga2dp and pga3dp:
//
// - detail::stronge_impact()  -> one contact, its velocity followed over the normal
//                                impulse (slip, its turning, its stop, sticking or a new
//                                slip), ended by Stronge's energetic restitution
// - detail::landing_rates()   -> the row velocities after the landing of one or several
//                                contacts, for an impact onto prescribed rates
//
// Plain numerics on purpose: what they work on is the contact's inverse inertia, a matrix
// between impulses and velocities, whatever algebra built it.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// ONE CONTACT WITH FRICTION. v = (v_t1, v_t2, v_n) is its velocity, closing with v_n < 0,
// B its inverse inertia (dv = B dP for the impulse P on the body, symmetric). While the
// normal impulse P_n grows, Coulomb's law fixes the tangential impulse with it (Routh):
//
//     slip:    dP_t/dP_n = -mu s,  s = v_t / |v_t|
//     stick:   dP_t/dP_n = -B_tt^-1 B_tn,  if that is at most mu_s long
//
// and a contact that cannot stick starts to slip in the one direction the impulse drives
// it. The restitution is ENERGETIC (Stronge): with W the work of the normal impulse, the
// impact ends when the ground has given back e^2 of the work it took,
//
//     W_end = (1 - e^2) W_min ,
//
// so the energy never increases: that work is not positive, and friction's neither. The
// ratio of the normal velocities, v_n+ = -e v_n- (Newton's), has no such bound: for a
// body that lands off its centre the normal impulse also drives the slip, and the energy
// of the slip comes back in v_n. The two agree for a contact whose slip and normal
// directions are decoupled (B_tn = 0), a ball's or a disc's.
//
// A slip that keeps its direction is solved in closed form, piece by piece (always so for
// a ball and for a motion in a plane); one that turns is integrated in sigma, dP_n =
// |v_t| dsigma, in which the equation is smooth up to the slip's stop.
inline std::array<double, 3> stronge_impact(std::array<std::array<double, 3>, 3> const& B,
                                            std::array<double, 3> v, double mu,
                                            double mu_s, double e)
{
    if (!(v[2] < 0.0)) return v; // not closing: nothing to give back
    double const Btn = std::hypot(B[0][2], B[1][2]);
    double const Btt = std::max(std::abs(B[0][0]) + std::abs(B[0][1]),
                                std::abs(B[1][1]) + std::abs(B[0][1]));
    double const speed = std::hypot(v[0], v[1], v[2]);
    double const stop = 1.0e-13 * speed; // a slip below it has stopped
    double W = 0.0, W_min = 0.0;
    bool compressing = true;

    // the rate dv/dP_n for the tangential impulse ratio k
    auto rate = [&B](double k1, double k2) {
        return std::array<double, 3>{B[0][0] * k1 + B[0][1] * k2 + B[0][2],
                                     B[1][0] * k1 + B[1][1] * k2 + B[1][2],
                                     B[2][0] * k1 + B[2][1] * k2 + B[2][2]};
    };
    // a piece of constant rate a, ended at the latest at the impulse p_max: true when the
    // impact is over, false when p_max came first
    auto straight = [&](std::array<double, 3> const& a, double p_max) {
        for (;;) {
            double p = std::numeric_limits<double>::infinity();
            bool turn = false; // v_n through zero
            if (compressing) {
                if (a[2] > 0.0) {
                    p = std::max(0.0, -v[2] / a[2]);
                    turn = true;
                }
            }
            else {
                double const need = std::max(0.0, (1.0 - e * e) * W_min - W);
                double const disc = v[2] * v[2] + 2.0 * a[2] * need;
                if (disc >= 0.0 && (a[2] > 0.0 || v[2] > 0.0)) {
                    double const root = v[2] + std::sqrt(disc);
                    p = (need > 0.0) ? 2.0 * need / root : 0.0;
                }
                else {
                    p = (a[2] < 0.0) ? std::max(0.0, -v[2] / a[2]) : p;
                    turn = true;
                }
            }
            double const step = std::min(p, p_max);
            if (!(step < std::numeric_limits<double>::infinity()))
                throw std::runtime_error("stronge_impact: the normal impulse never ends "
                                         "the impact (the inverse inertia is not "
                                         "positive definite)");
            W += v[2] * step + 0.5 * a[2] * step * step;
            for (size_t i = 0; i < 3; ++i)
                v[i] += a[i] * step;
            if (p_max < p) return false;
            if (!turn) return true;
            v[2] = 0.0;
            compressing = !compressing;
            if (!compressing) W_min = std::min(W_min, W);
            p_max -= step;
        }
    };

    if (mu == 0.0) { // no friction: one straight piece
        straight(rate(0.0, 0.0), std::numeric_limits<double>::infinity());
        return v;
    }

    double const inf = std::numeric_limits<double>::infinity();
    double const h = 5.0e-3 / (mu * Btt + Btn); // the step in sigma of a turning slip
    for (size_t guard = 0; std::hypot(v[0], v[1]) > stop; ++guard) {
        if (guard > 10000000)
            throw std::runtime_error("stronge_impact: the slip does not end");
        double const vt = std::hypot(v[0], v[1]);
        double const s1 = v[0] / vt, s2 = v[1] / vt;
        auto const a = rate(-mu * s1, -mu * s2);
        if (std::abs(s1 * a[1] - s2 * a[0]) <= 1.0e-13 * (mu * Btt + Btn)) {
            // the slip keeps its direction: straight until it stops, or for good
            double const along = s1 * a[0] + s2 * a[1];
            std::array<double, 3> const as{along * s1, along * s2, a[2]};
            if (straight(as, along < 0.0 ? -vt / along : inf)) return v;
            v[0] = v[1] = 0.0;
            break;
        }
        // it turns: one RK4 step in sigma, the state (v, W)
        using state = std::array<double, 4>;
        auto f = [&](state const& y) {
            double const n = std::hypot(y[0], y[1]);
            state d{};
            for (size_t i = 0; i < 3; ++i)
                d[i] = -mu * (B[i][0] * y[0] + B[i][1] * y[1]) + n * B[i][2];
            d[3] = n * y[2];
            return d;
        };
        state const y0{v[0], v[1], v[2], W};
        auto advance = [&](double hs) {
            auto at = [&y0](state const& d, double c) {
                state y = y0;
                for (size_t i = 0; i < 4; ++i)
                    y[i] += c * d[i];
                return y;
            };
            state const k1 = f(y0), k2 = f(at(k1, 0.5 * hs)), k3 = f(at(k2, 0.5 * hs)),
                        k4 = f(at(k3, hs));
            state y = y0;
            for (size_t i = 0; i < 4; ++i)
                y[i] += hs / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            return y;
        };
        double const W_end = (1.0 - e * e) * W_min;
        auto passed = [&](state const& y) { // the event this phase waits for
            return compressing ? y[2] >= 0.0 : (y[3] >= W_end || y[2] < 0.0);
        };
        state y = advance(h);
        bool const event = passed(y);
        if (event) {
            double lo = 0.0, hi = h;
            for (int i = 0; i < 60; ++i) {
                double const mid = 0.5 * (lo + hi);
                (passed(advance(mid)) ? hi : lo) = mid;
            }
            y = advance(hi);
        }
        v = {y[0], y[1], y[2]};
        W = y[3];
        if (!event) continue;
        if (compressing) {
            v[2] = 0.0;
            compressing = false;
            W_min = std::min(W_min, W);
            if (e == 0.0) return v;
        }
        else if (W >= W_end) return v;
        else compressing = true; // pressed again before the work was returned
    }
    v[0] = v[1] = 0.0;

    // the slip has stopped: stick if the cone holds the impulse that takes, else slip on
    // in the direction s of a rate parallel to it, B_tn - mu B_tt s = c s with c > 0. The
    // length of (mu B_tt + c)^-1 B_tn falls with c and is 1 at the one solution
    std::vector<double> const Btt_m{B[0][0], B[0][1], B[1][0], B[1][1]};
    std::vector<double> const k = minnorm_solve(Btt_m, {-B[0][2], -B[1][2]}, 2);
    if (std::hypot(k[0], k[1]) <= std::max(mu, mu_s)) {
        std::array<double, 3> const a{0.0, 0.0, rate(k[0], k[1])[2]};
        straight(a, inf);
        return v;
    }
    auto dir = [&](double c) {
        double const p = mu * B[0][0] + c, q = mu * B[0][1], r = mu * B[1][1] + c;
        double const det = p * r - q * q;
        return std::array<double, 2>{(r * B[0][2] - q * B[1][2]) / det,
                                     (p * B[1][2] - q * B[0][2]) / det};
    };
    double lo = 0.0, hi = Btn;
    for (int i = 0; i < 200; ++i) {
        double const mid = 0.5 * (lo + hi);
        auto const d = dir(mid);
        (std::hypot(d[0], d[1]) > 1.0 ? lo : hi) = mid;
    }
    auto const d = dir(hi);
    std::array<double, 3> const a{hi * d[0], hi * d[1], rate(-mu * d[0], -mu * d[1])[2]};
    straight(a, inf);
    return v;
}

// one contact an impact reaches, among the active rows: its rows, tangential ones first
// (a flat contact's three angular ones after its normal), and its laws. mu infinite: it
// sticks. A contact that is already on the ground takes part as well, with e = 0: it can
// slip, stop or lift off in the impact of another
struct landing {
    size_t first{}; // its first row
    size_t count{}; // how many rows (a contact with friction: 2 in the plane, 3 in space)
    size_t normal{}; // the row of its normal velocity (closing: negative)
    double e{0.0};
    double mu{std::numeric_limits<double>::infinity()};
    double mu_static{std::numeric_limits<double>::infinity()};
};

struct landing_result {
    std::vector<double> rates;    // every row's velocity after the impact
    std::vector<double> impulses; // ... and the impulse P on the bodies through it
    std::vector<int> leaves;      // per contact: it leaves the ground
    std::vector<int> slips;       // ... it slides on along the ground
};

// THE VELOCITIES AFTER A LANDING. M (n x n) the mass matrix, G (m x n) every active row,
// the contacts' included, Gv their velocities before. The other rows are held at zero.
//
// A contact with a finite mu that no other one feels follows stronge_impact(). Contacts
// that feel each other are solved together, in two phases (Pfeiffer and Glocker):
//
//     compression:   0 <= P  _|_  v_n >= 0
//     restitution:   0 <= P - e P_c  _|_  v_n >= 0      (P_c the first phase's impulse)
//
// with Coulomb's law between the impulses of each phase and the slip at its end,
// slip_ends(): abs(P_t) <= mu P, and against the slip where there is one. So a contact
// only pushes, it never exerts more along the ground than its friction allows, and one
// that others already hold up (the fourth corner of a box) lands without an impulse. For
// one contact that sticks this is stronge_impact() again: the normal impulse returned is
// e times the one taken. The restitution's e are scaled down together where they would
// leave more energy than there was (possible with different e).
//
// A contact that sticks (mu infinite) and closes, but would have to pull to rest where it
// is, takes an impulse along the ground alone: that stops its slip and turns its closing
// into an opening. A contact with a finite mu slides on there, however great that is.
//
// A direction the held rows stop already takes no impulse of its own: what is left of its
// inverse inertia is then rounding, and dividing a rounding velocity by it gave impulses
// of 1e14 N s (take_out_held()). The limit is the one of the mechanism's other solves.
//
// A contact that would leave no faster than `threshold` stays, at rest along its normal.
inline landing_result landing_rates(std::vector<double> const& M,
                                    std::vector<double> const& G,
                                    std::vector<double> const& Gv, size_t n,
                                    std::vector<landing> const& lands, double threshold)
{
    size_t const m = Gv.size();
    double const repeats = constraint_rtol_sq<double>;
    // the rows' inverse inertia A = G M^-1 G^T
    std::vector<double> A(m * m);
    for (size_t i = 0; i < m; ++i) {
        std::vector<double> const g(G.begin() + long(i * n),
                                    G.begin() + long((i + 1) * n));
        std::vector<double> const x = lu_solve(M, g, n);
        for (size_t j = 0; j < m; ++j)
            for (size_t k = 0; k < n; ++k)
                A[j * m + i] += G[j * n + k] * x[k];
    }
    // rows `keep` seen with the rows `held` stopped: their inverse inertia and velocities
    struct reduced {
        std::vector<double> S, u;
    };
    auto hold = [](std::vector<double> const& S, std::vector<double> const& u, size_t dim,
                   std::vector<size_t> const& keep, std::vector<size_t> const& held) {
        size_t const nk = keep.size(), nh = held.size();
        reduced r{std::vector<double>(nk * nk), std::vector<double>(nk)};
        for (size_t i = 0; i < nk; ++i) {
            r.u[i] = u[keep[i]];
            for (size_t j = 0; j < nk; ++j)
                r.S[i * nk + j] = S[keep[i] * dim + keep[j]];
        }
        if (nh == 0) return r;
        std::vector<double> H(nh * nh);
        for (size_t i = 0; i < nh; ++i)
            for (size_t j = 0; j < nh; ++j)
                H[i * nh + j] = S[held[i] * dim + held[j]];
        for (size_t j = 0; j <= nk; ++j) { // the last column: the held rows' velocities
            std::vector<double> b(nh);
            for (size_t i = 0; i < nh; ++i)
                b[i] = (j < nk) ? S[held[i] * dim + keep[j]] : u[held[i]];
            std::vector<double> const x = minnorm_solve(H, b, nh);
            for (size_t i = 0; i < nk; ++i)
                for (size_t k = 0; k < nh; ++k)
                    (j < nk ? r.S[i * nk + j] : r.u[i]) -=
                        S[keep[i] * dim + held[k]] * x[k];
        }
        return r;
    };

    std::vector<size_t> own, other; // the contacts' rows, and the rest
    std::vector<size_t> start(lands.size());
    std::vector<int> lands_here(m, 0);
    for (size_t c = 0; c < lands.size(); ++c) {
        start[c] = own.size();
        for (size_t k = 0; k < lands[c].count; ++k) {
            own.push_back(lands[c].first + k);
            lands_here[lands[c].first + k] = 1;
        }
    }
    for (size_t i = 0; i < m; ++i)
        if (!lands_here[i]) other.push_back(i);
    reduced const L = hold(A, Gv, m, own, other);
    size_t const nl = own.size();

    landing_result out{std::vector<double>(m, 0.0), std::vector<double>(m, 0.0),
                       std::vector<int>(lands.size(), 0),
                       std::vector<int>(lands.size(), 0)};
    std::vector<size_t> group;
    for (size_t c = 0; c < lands.size(); ++c) {
        landing const& l = lands[c];
        size_t const o = start[c];
        double const free_nn = A[l.normal * m + l.normal];
        bool alone = l.mu < std::numeric_limits<double>::infinity() &&
                     l.count == l.normal - l.first + 1 && l.count <= 3 &&
                     L.S[(o + l.count - 1) * nl + o + l.count - 1] > repeats * free_nn;
        for (size_t i = o; alone && i < o + l.count; ++i)
            for (size_t j = 0; j < nl; ++j)
                if ((j < o || j >= o + l.count) &&
                    std::abs(L.S[i * nl + j]) >
                        1.0e-12 * std::sqrt(std::abs(L.S[i * nl + i] * L.S[j * nl + j])))
                    alone = false;
        if (!alone) {
            group.push_back(c);
            continue;
        }
        // its rows among (along the ground, along the ground, normal); in the plane the
        // second one stays empty
        auto slot = [last = l.count - 1](size_t i) { return i == last ? size_t(2) : i; };
        std::array<std::array<double, 3>, 3> B{};
        std::array<double, 3> v{};
        for (size_t i = 0; i < l.count; ++i) {
            v[slot(i)] = L.u[o + i];
            for (size_t j = 0; j < l.count; ++j)
                B[slot(i)][slot(j)] =
                    0.5 * (L.S[(o + i) * nl + o + j] + L.S[(o + j) * nl + o + i]);
        }
        auto w = stronge_impact(B, v, l.mu, l.mu_static, l.e);
        out.leaves[c] = w[2] > threshold;
        if (!out.leaves[c]) { // the end of the compression: at rest along the normal
            w = stronge_impact(B, v, l.mu, l.mu_static, 0.0);
            double const pull = -w[2] / B[2][2]; // (one that opened slowly)
            for (size_t i = 0; i < 3; ++i)
                w[i] = (i == 2) ? 0.0 : w[i] + B[i][2] * pull;
        }
        out.slips[c] = std::hypot(w[0], w[1]) > 1.0e-12 * std::hypot(v[0], v[1], v[2]);
        std::vector<double> block(l.count * l.count), dw(l.count);
        for (size_t i = 0; i < l.count; ++i) {
            out.rates[l.first + i] = w[slot(i)];
            dw[i] = w[slot(i)] - v[slot(i)];
            for (size_t j = 0; j < l.count; ++j)
                block[i * l.count + j] = B[slot(i)][slot(j)];
        }
        std::vector<double> const P = minnorm_solve(block, dw, l.count);
        for (size_t i = 0; i < l.count; ++i)
            out.impulses[l.first + i] = P[i];
    }
    // what the other rows take, once the contacts' impulses are known
    auto with_others = [&](landing_result r) {
        std::vector<double> Aoo, b;
        for (size_t const i : other) {
            double x = -Gv[i];
            for (size_t const j : own)
                x -= A[i * m + j] * r.impulses[j];
            b.push_back(x);
            for (size_t const j : other)
                Aoo.push_back(A[i * m + j]);
        }
        if (!other.empty()) b = minnorm_solve(Aoo, b, other.size());
        for (size_t i = 0; i < other.size(); ++i)
            r.impulses[other[i]] = b[i];
        return r;
    };
    if (group.empty()) return with_others(out);

    // the group's impulses P on the contacts' rows, and the velocities u + S P they give
    size_t const ng = group.size();
    double fastest = 0.0;
    for (double const x : L.u)
        fastest = std::max(fastest, std::abs(x));
    double const still = 1.0e-12 * fastest;
    enum class part { held, give, free }; // the normal at rest, its impulse given, none
    struct phase {
        std::vector<double> P, v;
        std::vector<int> slides; // unless friction brought it to rest
        bool found{true};
    };
    auto velocities = [&](std::vector<double> v, std::vector<double> const& P) {
        for (size_t i = 0; i < nl; ++i)
            for (size_t j = 0; j < nl; ++j)
                v[i] += L.S[i * nl + j] * P[j];
        return v;
    };
    auto hard = [&](size_t g) {
        return !(lands[group[g]].mu < std::numeric_limits<double>::infinity());
    };
    auto normal_of = [&](size_t g) {
        return start[group[g]] + lands[group[g]].normal - lands[group[g]].first;
    };
    // one distribution of the parts: the rows H at rest, the tangential rows T of the
    // contacts with friction by Coulomb's law
    auto solve = [&](std::vector<double> const& u, std::vector<part> const& parts,
                     std::vector<double> const& given) {
        phase r{std::vector<double>(nl, 0.0), {}, std::vector<int>(ng, 1), true};
        std::vector<size_t> H, T, rubbing, at(ng, 0);
        for (size_t g = 0; g < ng; ++g) {
            if (parts[g] == part::free) continue;
            landing const& l = lands[group[g]];
            for (size_t i = start[group[g]]; i < start[group[g]] + l.count; ++i) {
                if (i == normal_of(g)) {
                    if (parts[g] == part::give) r.P[i] = given[g];
                    else {
                        at[g] = H.size();
                        H.push_back(i);
                    }
                }
                else (hard(g) ? H : T).push_back(i);
            }
            if (!hard(g)) rubbing.push_back(g);
        }
        std::vector<double> const u1 = velocities(u, r.P);
        size_t const nh = H.size(), nt = T.size();
        std::vector<double> Shh(nh * nh);
        for (size_t i = 0; i < nh; ++i)
            for (size_t j = 0; j < nh; ++j)
                Shh[i * nh + j] = L.S[H[i] * nl + H[j]];
        // P_H = -x_u + X p for the tangential impulses -p
        auto held_by = [&](auto const& rhs) {
            std::vector<double> b(nh);
            for (size_t i = 0; i < nh; ++i)
                b[i] = rhs(H[i]);
            return nh == 0 ? b : minnorm_solve(Shh, b, nh);
        };
        std::vector<double> const xu = held_by([&](size_t i) { return u1[i]; });
        std::vector<std::vector<double>> X(nt);
        for (size_t j = 0; j < nt; ++j)
            X[j] = held_by([&](size_t i) { return L.S[i * nl + T[j]]; });
        std::vector<double> p(nt, 0.0);
        if (nt > 0) {
            slip_response<double> q{nt / rubbing.size(),
                                    std::vector<double>(nt, 0.0),
                                    std::vector<double>(rubbing.size()),
                                    std::vector<double>(nt * nt),
                                    std::vector<double>(rubbing.size() * nt),
                                    std::vector<double>(rubbing.size())};
            std::vector<slip_end<double>> ends(rubbing.size());
            for (size_t i = 0; i < nt; ++i) {
                double v = u1[T[i]];
                for (size_t k = 0; k < nh; ++k)
                    v -= L.S[T[i] * nl + H[k]] * xu[k];
                q.a0[i] = v;
                for (size_t j = 0; j < nt; ++j) {
                    double d = L.S[T[i] * nl + T[j]];
                    for (size_t k = 0; k < nh; ++k)
                        d -= L.S[T[i] * nl + H[k]] * X[j][k];
                    q.D[i * nt + j] = d;
                }
            }
            for (size_t c = 0; c < rubbing.size(); ++c) {
                size_t const g = rubbing[c];
                bool const holds = parts[g] == part::held;
                ends[c].mu = lands[group[g]].mu;
                ends[c].mu_rest = std::max(ends[c].mu, lands[group[g]].mu_static);
                q.N0[c] = holds ? -xu[at[g]] : given[g];
                for (size_t j = 0; j < nt; ++j)
                    q.E[c * nt + j] = holds ? X[j][at[g]] : 0.0;
                for (size_t j = c * q.nt; j < (c + 1) * q.nt; ++j)
                    q.alone[c] = std::max(q.alone[c], A[own[T[j]] * m + own[T[j]]]);
            }
            take_out_held(q, ends);
            r.found = slip_ends(q, ends, 1.0, 300);
            for (size_t j = 0; j < nt; ++j)
                p[j] = ends[j / q.nt].p[j % q.nt];
            for (size_t c = 0; c < rubbing.size(); ++c)
                r.slides[rubbing[c]] = ends[c].slides;
        }
        for (size_t i = 0; i < nh; ++i) {
            r.P[H[i]] = -xu[i];
            for (size_t j = 0; j < nt; ++j)
                r.P[H[i]] += X[j][i] * p[j];
        }
        for (size_t j = 0; j < nt; ++j)
            r.P[T[j]] = -p[j];
        r.v = velocities(u, r.P);
        return r;
    };
    // where that finds none: one contact after another strikes, by its own laws from the
    // velocities the last one left, until none closes. Every strike pushes, within its
    // friction, and takes energy out, so this comes to an end; the order has a say in it
    auto in_turn = [&](std::vector<double> const& u, std::vector<double> const& given) {
        phase r{std::vector<double>(nl, 0.0), u, std::vector<int>(ng, 1), true};
        auto strike = [&](size_t g, double N) { // N < 0: what stops the contact
            size_t const o = start[group[g]], k = lands[group[g]].count,
                         in = normal_of(g);
            auto S = [&](size_t i, size_t j) { return L.S[i * nl + j]; };
            bool stop = N < 0.0;
            std::vector<double> x(k, 0.0);
            if (hard(g)) { // its rows at rest, the normal one or with N
                auto at_rest = [&]() {
                    std::vector<double> B(k * k), c(k);
                    for (size_t i = 0; i < k; ++i) {
                        bool const given_N = o + i == in && !stop;
                        c[i] =
                            given_N ? N : -r.v[o + i] - (stop ? 0.0 : S(o + i, in) * N);
                        for (size_t j = 0; j < k; ++j)
                            B[i * k + j] = (stop || (!given_N && o + j != in))
                                               ? S(o + i, o + j)
                                           : (given_N && i == j) ? 1.0
                                                                 : 0.0;
                    }
                    return minnorm_solve(B, c, k);
                };
                x = at_rest();
                if (stop && x[in - o] < 0.0) {
                    // it would pull: stopped along the ground alone, which turns its
                    // closing into an opening
                    stop = false;
                    N = 0.0;
                    x = at_rest();
                }
            }
            else {
                size_t const nt = k - 1; // the tangential rows come first
                double const mu = lands[group[g]].mu;
                double const mu_s = std::max(mu, lands[group[g]].mu_static);
                double const f = stop ? 1.0 / S(in, in) : 0.0;
                if (stop) N = -r.v[in] * f;
                slip_response<double> q{nt, {}, {N}, {}, {}, {0.0}};
                for (size_t i = 0; i < nt; ++i) {
                    size_t const row = own[o + i];
                    q.a0.push_back(r.v[o + i] + S(o + i, in) * N);
                    q.E.push_back(S(in, o + i) * f);
                    q.alone[0] = std::max(q.alone[0], A[row * m + row]);
                    for (size_t j = 0; j < nt; ++j)
                        q.D.push_back(S(o + i, o + j) - S(o + i, in) * S(in, o + j) * f);
                }
                std::vector<slip_end<double>> one(1);
                take_out_held(q, one);
                std::array<double, 4> K{0.0, 0.0, 0.0, 1.0};
                std::array<double, 2> b{}, e{}, p{};
                for (size_t i = 0; i < nt; ++i) {
                    b[i] = q.a0[i];
                    e[i] = q.E[i];
                    for (size_t j = 0; j < nt; ++j)
                        K[i * 2 + j] = q.D[i * nt + j];
                }
                if (mu * N > 0.0) (void)slip_or_rest(K, b, e, N, mu, mu_s, p);
                for (size_t i = 0; i < nt; ++i)
                    x[i] = -p[i];
                x[nt] = N + e[0] * p[0] + e[1] * p[1];
            }
            for (size_t i = 0; i < k; ++i) {
                r.P[o + i] += x[i];
                for (size_t j = 0; j < nl; ++j)
                    r.v[j] += S(j, o + i) * x[i];
            }
        };
        for (size_t g = 0; g < ng; ++g)
            if (given[g] > 0.0) strike(g, given[g]);
        for (int pass = 0; pass < 100000; ++pass) {
            size_t worst = ng;
            for (size_t g = 0; g < ng; ++g) {
                size_t const in = normal_of(g), r0 = lands[group[g]].normal;
                if (r.v[in] < -still && L.S[in * nl + in] > repeats * A[r0 * m + r0] &&
                    (worst == ng || r.v[in] < r.v[normal_of(worst)]))
                    worst = g;
            }
            if (worst == ng) break;
            strike(worst, -1.0);
        }
        return r;
    };
    // a phase: a contact that would pull is let go, one that would close is held, one
    // after the other, the worst first (one without friction limits holds the ground it
    // is on, or leaves it faster than the threshold)
    auto run = [&](std::vector<double> const& u, std::vector<double> const& given) {
        std::vector<part> parts(ng, part::held);
        std::vector<int> stays(ng, 0);
        for (size_t g = 0; g < ng; ++g)
            if (given[g] > 0.0) parts[g] = part::give;
        phase r = solve(u, parts, given);
        for (size_t pass = 0; r.found; ++pass) {
            double most = 0.0, worst = 0.0;
            for (size_t g = 0; g < ng; ++g)
                most = std::max(most, std::abs(r.P[normal_of(g)]));
            size_t change = ng;
            for (size_t g = 0; g < ng; ++g) {
                double const P = r.P[normal_of(g)], v = r.v[normal_of(g)];
                double off = 0.0;
                if (parts[g] == part::held) {
                    if (!stays[g] && P < -1.0e-12 * most) off = -P / most;
                }
                else if (v < -still) off = -v / fastest;
                if (off > worst) {
                    worst = off;
                    change = g;
                }
            }
            for (size_t g = 0; change == ng && g < ng; ++g) {
                double const v = r.v[normal_of(g)];
                if (!hard(g) || parts[g] == part::held || v > threshold) continue;
                stays[g] = 1;
                change = g;
            }
            if (change == ng) return r;
            if (pass == 8 * ng) break;
            parts[change] = parts[change] == part::held ? part::free : part::held;
            r = solve(u, parts, given);
        }
        return in_turn(u, given);
    };
    phase const pressed = run(L.u, std::vector<double>(ng, 0.0));
    phase end = pressed;
    std::vector<double> back(ng, 0.0);
    bool any = false;
    for (size_t g = 0; g < ng; ++g) {
        back[g] = lands[group[g]].e * std::max(0.0, pressed.P[normal_of(g)]);
        any = any || back[g] > 0.0;
    }
    if (any) {
        auto returned = [&](double s) { // (a rebound not above the threshold is none)
            std::vector<double> given = back;
            for (double& x : given)
                x *= s;
            for (;;) {
                phase r = run(pressed.v, given);
                bool slow = false;
                for (size_t g = 0; g < ng; ++g)
                    if (given[g] > 0.0 && !(r.v[normal_of(g)] > threshold)) {
                        given[g] = 0.0;
                        slow = true;
                    }
                if (!slow) return r;
            }
        };
        // the energy the impulses add, and what they are measured against
        auto gain = [&](phase const& r) {
            double sum = 0.0, size = 0.0;
            for (size_t i = 0; i < nl; ++i) {
                double const P = pressed.P[i] + r.P[i];
                sum += 0.5 * P * (L.u[i] + r.v[i]);
                size += std::abs(P * L.u[i]);
            }
            return sum - 1.0e-12 * size;
        };
        end = returned(1.0);
        if (gain(end) > 0.0) {
            double lo = 0.0, hi = 1.0;
            for (int i = 0; i < 50; ++i) {
                double const mid = 0.5 * (lo + hi);
                (gain(returned(mid)) > 0.0 ? hi : lo) = mid;
            }
            end = returned(lo);
        }
        for (size_t i = 0; i < nl; ++i)
            end.P[i] += pressed.P[i];
    }
    // the contacts that stay end at rest along their normals, and those friction brought
    // to rest stay so: what is left of an opening not above the threshold is taken out,
    // which takes energy out. No more, though, than such slow openings have on their own:
    // where they are the small end of a large motion (a pair of links almost in line),
    // stopping them would stop that too, and the fastest of them leaves after all (unless
    // the others hardly notice). One that sticks without limit then comes back at once
    // and loses a few thousandths of its slip at every touch: thousands of them in a
    // millisecond until it rests. It stays as soon as stopping it takes no more energy
    // than a rebound at the threshold has. (One with a friction limit is left to hop:
    // pressed down it slides on, more often into Painleve's paradox)
    std::vector<int> stays(ng, 1), leaves(ng, 0);
    for (bool again = true; again;) {
        std::vector<size_t> N;
        double alone = 0.0;
        size_t fast = ng;
        for (size_t g = 0; g < ng; ++g) {
            double const v = end.v[normal_of(g)];
            stays[g] = !leaves[g] && !(v > std::max(still, threshold));
            if (!stays[g]) continue;
            size_t const o = start[group[g]], first = N.size();
            for (size_t i = o; i < o + lands[group[g]].count; ++i)
                if (i == normal_of(g) || hard(g) || !end.slides[g]) N.push_back(i);
            if (!(v > still)) continue;
            // stopped alone, with every row it is stopped by
            size_t const k = N.size() - first;
            std::vector<double> S(k * k), x(k);
            for (size_t i = 0; i < k; ++i) {
                x[i] = end.v[N[first + i]];
                for (size_t j = 0; j < k; ++j)
                    S[i * k + j] = L.S[N[first + i] * nl + N[first + j]];
            }
            x = minnorm_solve(S, x, k);
            for (size_t i = 0; i < k; ++i)
                alone += x[i] * end.v[N[first + i]];
            if (fast == ng || v > end.v[normal_of(fast)]) fast = g;
        }
        std::vector<double> Snn(N.size() * N.size()), b(N.size()), P(nl, 0.0);
        for (size_t i = 0; i < N.size(); ++i) {
            b[i] = -end.v[N[i]];
            for (size_t j = 0; j < N.size(); ++j)
                Snn[i * N.size() + j] = L.S[N[i] * nl + N[j]];
        }
        if (!N.empty()) b = minnorm_solve(Snn, b, N.size());
        double taken = 0.0;
        for (size_t i = 0; i < N.size(); ++i) {
            P[N[i]] = b[i];
            taken -= b[i] * end.v[N[i]];
        }
        std::vector<double> const v = velocities(end.v, P);
        double most = 0.0;
        for (size_t i = 0; i < nl; ++i)
            most = std::max(most, std::abs(v[i] - end.v[i]));
        again = false;
        auto let_go = [&]() {
            leaves[fast] = 1;
            again = true;
        };
        if (fast != ng && taken > 4.0 * alone && most > 1.0e-3 * threshold) {
            size_t const in = normal_of(fast);
            double const rebound = threshold * threshold / L.S[in * nl + in];
            if (!hard(fast) || taken > rebound) let_go();
        }
        for (size_t g = 0; !again && g < ng; ++g)
            if (!stays[g] && !(v[normal_of(g)] > 0.0)) {
                // (one that leaves closes when another is stopped)
                if (fast == ng) break;
                let_go();
            }
        if (again) continue;
        end.v = v;
        for (size_t const i : N)
            end.P[i] += P[i];
    }
    for (size_t g = 0; g < ng; ++g) {
        size_t const c = group[g], o = start[c];
        landing const& l = lands[c];
        out.leaves[c] = !stays[g];
        double slip = 0.0;
        for (size_t i = 0; i < l.count; ++i) {
            out.rates[l.first + i] = end.v[o + i];
            out.impulses[l.first + i] = end.P[o + i];
            if (l.first + i != l.normal) slip = std::max(slip, std::abs(end.v[o + i]));
        }
        if (!out.leaves[c]) out.rates[l.normal] = 0.0;
        out.slips[c] = !out.leaves[c] && end.slides[g] && !hard(g) && slip > still;
        for (size_t i = 0; i < l.count; ++i)
            if (!out.leaves[c] && !out.slips[c]) out.rates[l.first + i] = 0.0;
    }
    return with_others(out);
}

} // namespace hd::ga::detail
