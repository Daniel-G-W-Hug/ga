#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_solver.hpp" // lu_solve, minnorm_solve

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

// one landing contact among the active rows: its rows, tangential ones first (a flat
// contact's three angular ones after its normal), and its laws. mu infinite: it sticks
struct landing {
    size_t first{};  // its first row
    size_t count{};  // how many rows
    size_t normal{}; // the row of its normal velocity (closing: negative)
    double e{0.0};
    double mu{std::numeric_limits<double>::infinity()};
    double mu_static{std::numeric_limits<double>::infinity()};
};

struct landing_result {
    std::vector<double> rates; // every row's velocity after the impact
    std::vector<int> leaves;   // per landing contact: it rebounds
    std::vector<int> slips;    // ... it slides on along the ground
};

// THE VELOCITIES AFTER A LANDING. M (n x n) the mass matrix, G (m x n) every active row,
// the landing contacts' included, Gv their velocities before. The other rows are held at
// zero.
//
// A contact with a finite mu that no other landing contact feels follows
// stronge_impact(). The others stick: their tangential (and angular) rows are stopped
// FIRST, which changes the normal velocities to u, and then each normal row returns -e u.
// That is the limit of infinite friction of the same law, and for one contact it never
// gains energy, where -e times the velocity BEFORE the stop can (a uniform rod with e >
// 0.8). Several contacts landing together with different e could still; their rebounds
// are then scaled down together to the energy they landed with. A frictional contact
// coupled to another one landing with it sticks through the impact: simultaneous
// frictional impacts are a complementarity problem, which this is not.
//
// A rebound not above `threshold` stays: the contact ends at rest along its normal.
inline landing_result landing_rates(std::vector<double> const& M,
                                    std::vector<double> const& G,
                                    std::vector<double> const& Gv, size_t n,
                                    std::vector<landing> const& lands, double threshold)
{
    size_t const m = Gv.size();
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

    std::vector<size_t> own, other; // the landing contacts' rows, and the rest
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

    landing_result out{std::vector<double>(m, 0.0), std::vector<int>(lands.size(), 0),
                       std::vector<int>(lands.size(), 0)};
    std::vector<size_t> group;
    for (size_t c = 0; c < lands.size(); ++c) {
        landing const& l = lands[c];
        size_t const o = start[c];
        double const free_nn = A[l.normal * m + l.normal];
        bool alone = l.mu < std::numeric_limits<double>::infinity() && l.count == 3 &&
                     L.S[(o + 2) * nl + o + 2] > 1.0e-9 * free_nn;
        for (size_t i = o; alone && i < o + 3; ++i)
            for (size_t j = 0; j < nl; ++j)
                if ((j < o || j >= o + 3) &&
                    std::abs(L.S[i * nl + j]) >
                        1.0e-12 * std::sqrt(std::abs(L.S[i * nl + i] * L.S[j * nl + j])))
                    alone = false;
        if (!alone) {
            group.push_back(c);
            continue;
        }
        std::array<std::array<double, 3>, 3> B{};
        for (size_t i = 0; i < 3; ++i)
            for (size_t j = 0; j < 3; ++j)
                B[i][j] = 0.5 * (L.S[(o + i) * nl + o + j] + L.S[(o + j) * nl + o + i]);
        std::array<double, 3> const v{L.u[o], L.u[o + 1], L.u[o + 2]};
        auto w = stronge_impact(B, v, l.mu, l.mu_static, l.e);
        out.leaves[c] = l.e > 0.0 && v[2] < 0.0 && w[2] > threshold;
        if (!out.leaves[c]) { // the end of the compression: at rest along the normal
            w = stronge_impact(B, v, l.mu, l.mu_static, 0.0);
            w[2] = 0.0;
        }
        out.slips[c] = std::hypot(w[0], w[1]) > 1.0e-12 * std::hypot(v[0], v[1], v[2]);
        for (size_t i = 0; i < 3; ++i)
            out.rates[l.first + i] = w[i];
    }
    if (group.empty()) return out;

    std::vector<size_t> normals, held;
    for (size_t c : group)
        for (size_t k = 0; k < lands[c].count; ++k)
            (lands[c].first + k == lands[c].normal ? normals : held)
                .push_back(start[c] + k);
    reduced const N = hold(L.S, L.u, nl, normals, held);
    size_t const ng = group.size();
    std::vector<double> w(ng, 0.0);
    for (size_t i = 0; i < ng; ++i) {
        double const e = lands[group[i]].e;
        double const back = (N.u[i] < 0.0) ? -e * N.u[i] : N.u[i];
        if (e > 0.0 && back > threshold) w[i] = back;
    }
    // A rigid body may not be able to leave at these rebounds (four corners of a box have
    // three independent normal velocities): with the staying contacts held, the leaving
    // ones take the nearest motion the bodies have; one it does not lift stays too
    for (bool again = ng > 1; again;) {
        again = false;
        std::vector<size_t> leave, stay;
        for (size_t i = 0; i < ng; ++i)
            (w[i] > 0.0 ? leave : stay).push_back(i);
        if (leave.empty()) break;
        reduced const R = hold(N.S, N.u, ng, leave, stay);
        size_t const nw = leave.size();
        std::vector<double> wl(nw), wp(nw, 0.0);
        for (size_t i = 0; i < nw; ++i)
            wl[i] = w[leave[i]];
        std::vector<double> y = minnorm_solve(R.S, wl, nw);
        double after = 0.0;
        for (size_t i = 0; i < nw; ++i) {
            for (size_t k = 0; k < nw; ++k)
                wp[i] += R.S[i * nw + k] * y[k];
            after += wp[i] * y[i];
        }
        for (size_t i = 0; i < nw; ++i)
            if (!(wp[i] > threshold)) {
                w[leave[i]] = 0.0;
                again = true;
            }
        if (again) continue;
        y = minnorm_solve(N.S, N.u, ng);
        double before = 0.0;
        for (size_t i = 0; i < ng; ++i)
            before += N.u[i] * y[i];
        double const scale =
            (after > before) ? std::sqrt(std::max(0.0, before) / after) : 1.0;
        for (size_t i = 0; i < nw; ++i)
            w[leave[i]] = scale * wp[i];
    }
    for (size_t i = 0; i < ng; ++i) {
        out.rates[lands[group[i]].normal] = w[i];
        out.leaves[group[i]] = w[i] > 0.0;
    }
    return out;
}

} // namespace hd::ga::detail
