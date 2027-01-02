// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>   // std::array
#include <cmath>   // std::sqrt, std::cosh, std::sinh, std::log, std::atan2, std::hypot
#include <mdspan>  // std::mdspan (rk4_step on a spinor)
#include <utility> // std::pair
#include <vector>  // std::vector

#include "doctest/doctest.h"

#include "ga/ga_usr_magnetostatics.hpp" // traction(): the magnetic Maxwell stress

#include "ga/ga_sta.hpp"
#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// closed-form fields and spin motions from the spacetime-algebra literature
// (Doran & Lasenby, Geometric Algebra for Physicists; Hestenes), pinned on the library
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("STA literature: fields and spin")
{
    // the size of a multivector as the root of its squared coefficients: metric-free, so
    // it vanishes for zero only (nrm() vanishes on the whole light cone)
    template <typename M> value_t lit_size(M const& m)
    {
        return std::sqrt(value_t(detail::coeff_sq(m)));
    }

    // Doran & Lasenby (7.88), the Lienard-Wiechert field of a point charge q (natural
    // units), X the retarded null vector from the charge to the field point, v its
    // velocity and vdot its acceleration there:
    //
    //     F = q/(4 pi) (X ^ v + 1/2 X Omega X) / (X . v)^3,     Omega = vdot ^ v
    //
    // rad = -1 negates the radiation term (a falsifier)
    inline bivec4ds lienard_wiechert(vec4ds const& X, vec4ds const& v, vec4ds const& vdot,
                                     value_t q, value_t rad = 1.0)
    {
        bivec4ds const Om = wdg(vdot, v);
        bivec4ds const num = wdg(X, v) + (0.5 * rad) * gr2(X * Om * X);
        value_t const xv = value_t(dot(X, v));
        return (q / (4.0 * pi * xv * xv * xv)) * num;
    }

    // The one-qubit spinor of ega3d, psi = a0 + a1 e23 + a2 e31 + a3 e12 (Doran &
    // Lasenby's a0 + a_k I sigma_k), as the rest-frame rotor of sta4ds,
    // a0 + a_k r_dual(sigma_k) with sigma_k = g_k ^ g4: the dual carries ega3d's
    // dual(e_k) = e_jk over (the case "the magnetic part of F is the DUAL of the field
    // vector" pins that map)
    inline mvec4ds_e pauli_to_sta(mvec3d_e const& psi)
    {
        bivec3d const pb = gr2(psi);
        return mvec4ds_e(scalar4ds(value_t(gr0(psi))),
                         pb.x * r_dual(g14_4ds) + pb.y * r_dual(g24_4ds) +
                             pb.z * r_dual(g34_4ds),
                         pscalar4ds(0.0));
    }

    // Doran & Lasenby (8.49), the spin-1/2 Schroedinger equation in a magnetic field B
    // as the multivector equation psidot = 1/2 gyro I B psi, I B = dual(B) in ega3d
    inline mvec3d_e pauli_rate(vec3d const& Bf, mvec3d_e const& psi, value_t gyro)
    {
        return (0.5 * gyro) * mvec3d_e(ega::operator*(ega::dual(Bf), psi));
    }

    // classical RK4 (the library's rk4_step) on a spinor of either algebra, from psi at
    // t = 0, rate(t, psi) its derivative; returns the state after every step
    template <typename S, typename Rate>
    std::vector<S> rk4_spinor_run(S psi, Rate const& rate, value_t dt, int nsteps)
    {
        std::vector<S> out;
        out.reserve(size_t(nsteps) + 1);
        out.push_back(psi);
        std::array<S, 2> uh_mem{};
        S dpsi{};
        std::mdspan<S, std::dextents<size_t, 1>> const u(&psi, 1);
        std::mdspan<S, std::dextents<size_t, 2>> const uh(uh_mem.data(), 2, 1);
        std::mdspan<S const, std::dextents<size_t, 1>> const rhs(&dpsi, 1);
        for (int n = 0; n < nsteps; ++n) {
            value_t const t0 = value_t(n) * dt;
            for (size_t rk = 1; rk <= 4; ++rk) {
                dpsi = rate(rk4_get_time(t0, dt, rk), psi);
                rk4_step(u, uh, rhs, dt, rk);
            }
            out.push_back(psi);
        }
        return out;
    }

    TEST_CASE("sta4ds: the field of a uniformly accelerated charge -- Doran & Lasenby "
              "(7.88), (7.99)-(7.105)")
    {
        // Doran & Lasenby 7.3.3: a charge with constant proper acceleration g moves on
        // x0(tau) = a (sinh(g tau) g4 + cosh(g tau) g3), a = 1/g (7.99), and its retarded
        // proper time has a closed form (7.103), the root of a quadratic in e^{g tau},
        // which the book states twice, for e^{g tau} and for e^{-g tau}. With it the
        // Lienard-Wiechert field (7.88) is an exact radiating solution: X . v is (7.104),
        // the numerator X ^ v + 1/2 X vdot v X the cylindrical form (7.105), with D&L's
        // I sigma_phi = r_dual(sigma_phi) (their I is -I_4ds), and nabla F = 0 off the
        // worldline -- the library's sta4ds nabla, 6th-order central differences of the
        // field at h = 1e-3.
        //
        // Measured at three events, with and without fused multiply-add (at most):
        // |X^2| 3.6e-15, the two forms of (7.103) 3.3e-16, X . v 1.3e-15,
        // (7.105) 2.2e-15, |nabla F| / |F| 3.0e-12 / 3.5e-12 (the closed form's
        // cancellation in tau, divided by h).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units, and a 6th-order difference at h = 1e-3 needs double");
            return;
        }
        fmt::println("sta4ds: the field of a uniformly accelerated charge -- Doran & "
                     "Lasenby (7.88), (7.99)-(7.105)");

        value_t const g = 0.7, a = 1.0 / g, q = 1.0;
        auto x0 = [&](value_t tau) {
            return vec4ds{0.0, 0.0, a * std::cosh(g * tau), a * std::sinh(g * tau)};
        };
        auto vel = [&](value_t tau) {
            return vec4ds{0.0, 0.0, std::sinh(g * tau), std::cosh(g * tau)};
        };
        auto acc = [&](value_t tau) {
            return vec4ds{0.0, 0.0, g * std::cosh(g * tau), g * std::sinh(g * tau)};
        };
        // (7.103): A = a^2 + r^2 - t^2, D = (A^2 - 4 a^2 (z^2 - t^2))^(1/2);
        // root = +1 takes the quadratic's other root
        auto quad = [&](vec4ds const& p) {
            value_t const A = a * a + p.x * p.x + p.y * p.y + p.z * p.z - p.w * p.w;
            value_t const D = std::sqrt(A * A - 4.0 * a * a * (p.z * p.z - p.w * p.w));
            return std::array<value_t, 2>{A, D};
        };
        auto tau_up = [&](vec4ds const& p, value_t root) {
            auto const [A, D] = quad(p);
            return std::log((A + root * D) / (2.0 * a * (p.z - p.w))) / g;
        };
        auto tau_down = [&](vec4ds const& p) {
            auto const [A, D] = quad(p);
            return -std::log((A + D) / (2.0 * a * (p.z + p.w))) / g;
        };
        auto field = [&](value_t rad) {
            return [&, rad](vec4ds const& p) {
                value_t const tau = tau_up(p, -1.0);
                return lienard_wiechert(p - x0(tau), vel(tau), acc(tau), q, rad);
            };
        };
        fd_scheme const d1 = central_scheme(1, 6);
        value_t const h = 1.0e-3;

        // three events in front of the horizon z + t = 0, and with z > t, where the
        // quadratic has two positive roots
        for (vec4ds const& p : {vec4ds{0.8, -0.5, 1.9, 0.6}, vec4ds{2.0, 1.0, 1.6, 1.2},
                                vec4ds{-1.1, 0.3, 3.0, 2.5}}) {
            CAPTURE(p);
            value_t const tau = tau_up(p, -1.0);
            vec4ds const X = p - x0(tau);
            vec4ds const v = vel(tau);
            // X is null and points to the future: the retarded root
            CHECK(std::abs(value_t(dot(X, X))) < 1.0e-13);
            CHECK(X.w > 0.0);
            CHECK(std::abs(tau_down(p) - tau) < 1.0e-14);
            // (7.104): X . v = D / (2a)
            CHECK(std::abs(value_t(dot(X, v)) - quad(p)[1] / (2.0 * a)) < 2.0e-14);
            // (7.105), in cylindrical coordinates about the g3 axis:
            //
            //     X ^ v + 1/2 X vdot v X = (1/2a)(z^2 - rho^2 - t^2 - a^2) sigma3
            //                              + (z rho / a) sigma_rho + (t rho / a) I
            //                              sigma_phi
            //
            value_t const rho = std::hypot(p.x, p.y), ph = std::atan2(p.y, p.x);
            bivec4ds const s_rho = std::cos(ph) * g14_4ds + std::sin(ph) * g24_4ds;
            bivec4ds const s_phi = -std::sin(ph) * g14_4ds + std::cos(ph) * g24_4ds;
            bivec4ds const num = wdg(X, v) + 0.5 * gr2(X * wdg(acc(tau), v) * X);
            bivec4ds const base =
                (0.5 / a) * (p.z * p.z - rho * rho - p.w * p.w - a * a) * g34_4ds +
                (p.z * rho / a) * s_rho;
            CHECK(lit_size(num - (base + (p.w * rho / a) * r_dual(s_phi))) < 3.0e-14);
            // the free-field equation off the worldline
            auto const Fr = field(1.0);
            CHECK(lit_size(nabla(Fr, p, d1, h)) < 5.0e-11 * lit_size(Fr(p)));

            // FALSIFICATION: (a) the quadratic's other root is the ADVANCED event, on the
            // future light cone; (b) the library's pseudoscalar for D&L's I in (7.105)
            // misses by 0.79 or more; (c) the radiation term negated is no solution,
            // |nabla F| / |F| 0.62 or more
            vec4ds const Xa = p - x0(tau_up(p, 1.0));
            CHECK(std::abs(value_t(dot(Xa, Xa))) < 1.0e-13);
            CHECK(Xa.w < 0.0);
            CHECK(lit_size(num - (base + (p.w * rho / a) * bivec4ds(I_4ds * s_phi))) >
                  0.1);
            auto const Fw = field(-1.0);
            CHECK(lit_size(nabla(Fw, p, d1, h)) > 0.1 * lit_size(Fw(p)));
        }
    }

    TEST_CASE("sta4ds: the field of a charge on a circular orbit -- Doran & Lasenby "
              "(7.88), (7.111)-(7.116), (7.66)")
    {
        // Doran & Lasenby 7.3.4: the orbit (7.111), a = sinh(alpha) / omega, has the
        // velocity v = R g4 rev(R) with
        //
        //     R = exp(-omega tau I sigma3 / 2) exp(alpha sigma2 / 2)
        //
        // (7.112)-(7.113), D&L's I sigma3 being r_dual(sigma3). Its retarded time is
        // the root of (7.114) in the bracket (7.115), found by bisection; X . v is
        // (7.116), nabla F = 0 off the worldline, and the energy-momentum tensor of this
        // radiating field, T(n) = -1/2 F n F, is conserved: nabla . T(n) = 0 for a
        // constant n (7.66). The book's errata correct the cosine's argument in (7.114)
        // to (omega tau - phi).
        //
        // Measured at three events, with and without fused multiply-add (at most):
        // (7.112) 2.3e-16, |X^2| 1.1e-14, X . v 8.9e-16, |nabla F| / |F| 8.8e-13 /
        // 1.3e-12, |nabla . T(n)| / |T(n)| 7.5e-13 / 4.5e-13.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units, and a 6th-order difference at h = 1e-3 needs double");
            return;
        }
        fmt::println("sta4ds: the field of a charge on a circular orbit -- Doran & "
                     "Lasenby (7.88), (7.111)-(7.116), (7.66)");

        value_t const alpha = 0.4, om = 1.0, a = std::sinh(alpha) / om, q = 1.0;
        value_t const ca = std::cosh(alpha), sa = std::sinh(alpha);
        auto x0 = [&](value_t tau) {
            return vec4ds{a * std::cos(om * tau), a * std::sin(om * tau), 0.0, tau * ca};
        };
        auto vel = [&](value_t tau) {
            return vec4ds{-sa * std::sin(om * tau), sa * std::cos(om * tau), 0.0, ca};
        };
        auto acc = [&](value_t tau) {
            return vec4ds{-om * sa * std::cos(om * tau), -om * sa * std::sin(om * tau),
                          0.0, 0.0};
        };
        for (value_t const tau : {0.7, 2.9, -1.3}) {
            CAPTURE(tau);
            auto const R =
                exp((-0.5 * om * tau) * r_dual(g34_4ds)) * exp((0.5 * alpha) * g24_4ds);
            CHECK(lit_size(transform(g4_4ds, R) - vel(tau)) < 3.0e-15);
            // FALSIFICATION: the library's pseudoscalar for D&L's I turns the orbit the
            // other way, 0.20 or more off
            auto const Rw = exp((-0.5 * om * tau) * bivec4ds(I_4ds * g34_4ds)) *
                            exp((0.5 * alpha) * g24_4ds);
            CHECK(lit_size(transform(g4_4ds, Rw) - vel(tau)) > 0.1);
        }
        // the retarded proper time: (7.114) solved in the bracket (7.115) by bisection;
        // sgn = +1 takes the uncorrected cos(omega tau + phi)
        auto tau_ret = [&](vec4ds const& p, value_t sgn) {
            value_t const rho = std::hypot(p.x, p.y), ph = std::atan2(p.y, p.x);
            value_t const r2 = p.x * p.x + p.y * p.y + p.z * p.z;
            auto f = [&](value_t tau) {
                return tau * ca +
                       std::sqrt(r2 + a * a -
                                 2.0 * a * rho * std::cos(om * tau + sgn * ph)) -
                       p.w;
            };
            value_t lo = (p.w - std::sqrt(r2 + 2.0 * a * rho + a * a)) / ca;
            value_t hi = (p.w - std::sqrt(r2 - 2.0 * a * rho + a * a)) / ca;
            for (int k = 0; k < 200; ++k) {
                value_t const mid = 0.5 * (lo + hi);
                if (mid <= lo || mid >= hi) break;
                if (f(mid) < 0.0) lo = mid;
                else hi = mid;
            }
            return 0.5 * (lo + hi);
        };
        auto field = [&](value_t sgn, value_t rad) {
            return [&, sgn, rad](vec4ds const& p) {
                value_t const tau = tau_ret(p, sgn);
                return lienard_wiechert(p - x0(tau), vel(tau), acc(tau), q, rad);
            };
        };
        // the energy-momentum tensor's column T(n) of a field
        vec4ds const n{0.3, -0.5, 0.2, 1.1};
        auto tensor = [&n](auto const& Ff) {
            return [&n, Ff](vec4ds const& y) {
                bivec4ds const Fy = Ff(y);
                return vec4ds(-0.5 * gr1(Fy * n * Fy));
            };
        };
        fd_scheme const d1 = central_scheme(1, 6);
        value_t const h = 1.0e-3;

        for (vec4ds const& p : {vec4ds{3.0, 1.0, 0.5, 4.0}, vec4ds{-2.0, 2.5, -1.0, 6.0},
                                vec4ds{1.5, -3.0, 2.0, 5.0}}) {
            CAPTURE(p);
            value_t const tau = tau_ret(p, -1.0);
            vec4ds const X = p - x0(tau);
            CHECK(std::abs(value_t(dot(X, X))) < 2.0e-13);
            CHECK(X.w > 0.0);
            // (7.116)
            value_t const rho = std::hypot(p.x, p.y), ph = std::atan2(p.y, p.x);
            value_t const r2 = p.x * p.x + p.y * p.y + p.z * p.z;
            value_t const xv116 =
                ca * std::sqrt(r2 + a * a - 2.0 * a * rho * std::cos(om * tau - ph)) +
                rho * sa * std::sin(om * tau - ph);
            CHECK(std::abs(value_t(dot(X, vel(tau))) - xv116) < 1.0e-14);
            // the free-field equation off the worldline, and (7.66)
            auto const Fr = field(-1.0, 1.0);
            CHECK(lit_size(nabla(Fr, p, d1, h)) < 2.0e-11 * lit_size(Fr(p)));
            auto const Tr = tensor(Fr);
            CHECK(std::abs(value_t(gr0(nabla(Tr, p, d1, h)))) <
                  1.0e-11 * lit_size(Tr(p)));

            // FALSIFICATION: (a) the uncorrected cos(omega tau + phi) finds no null X,
            // |X^2| 1.2 or more, and its field no solution, |nabla F| / |F| 0.11 or
            // more; (b) the radiation term negated solves neither equation, |nabla F| /
            // |F| 0.22 or more, |nabla . T(n)| / |T(n)| 0.085 or more
            vec4ds const Xe = p - x0(tau_ret(p, 1.0));
            CHECK(std::abs(value_t(dot(Xe, Xe))) > 0.1);
            auto const Fe = field(1.0, 1.0);
            CHECK(lit_size(nabla(Fe, p, d1, h)) > 0.01 * lit_size(Fe(p)));
            auto const Fw = field(-1.0, -1.0);
            CHECK(lit_size(nabla(Fw, p, d1, h)) > 0.1 * lit_size(Fw(p)));
            auto const Tw = tensor(Fw);
            CHECK(std::abs(value_t(gr0(nabla(Tw, p, d1, h)))) > 0.01 * lit_size(Tw(p)));
        }
    }

    TEST_CASE("sta4ds: a uniformly moving charge is the boosted Coulomb field -- Doran & "
              "Lasenby (7.91)-(7.98)")
    {
        // Doran & Lasenby 7.3.2: for a charge moving with constant velocity v = R g4
        // rev(R) the retarded time is (7.91), X . v = |x ^ v| (7.92)-(7.93), and the
        // field (7.88) is the Coulomb field with g4 replaced by v (7.94) -- the Coulomb
        // field transformed by R, F'(x) = R F(rev(R) x R) rev(R) (7.95). In the g4 frame
        // (7.97)-(7.98):
        //
        //     E = q gamma (r - v t) / (4 pi d^3)
        //     B = q gamma / (4 pi d^3) I r ^ v = q gamma / (4 pi d^3) v x r
        //     d^2 = gamma^2 (|v| t - v . r / |v|)^2 + r^2 - (r . v)^2 / v^2
        //
        // E points at the charge's PRESENT position. Read back with electric_field and
        // magnetic_field.
        //
        // Measured at three events, relative to |F|, with and without fused multiply-add:
        // (7.88) with vdot = 0 2.5e-15 / 6.5e-16, (7.95) 3.0e-16, E 3.8e-16, B 1.8e-16,
        // |nabla F| / |F| 3.8e-13 / 8.8e-13; |X^2| 5.0e-15.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units, and a 6th-order difference at h = 1e-3 needs double");
            return;
        }
        fmt::println("sta4ds: a uniformly moving charge is the boosted Coulomb field -- "
                     "Doran & Lasenby (7.91)-(7.98)");

        value_t const q = 1.0, beta = 0.6;
        value_t const gam = 1.0 / std::sqrt(1.0 - beta * beta);
        vec3d const dir{0.48, -0.6, 0.64}; // a unit vector
        vec3d const vrel = beta * dir;     // the relative velocity
        auto const R = get_boost(dir.x * g14_4ds + dir.y * g24_4ds + dir.z * g34_4ds,
                                 std::atanh(beta));
        vec4ds const v = transform(g4_4ds, R);
        // (7.93)-(7.94): F = q/(4 pi) x ^ v / |x ^ v|^3, |x ^ v|^2 = (x . v)^2 - x^2
        auto F94 = [&](vec4ds const& p) {
            value_t const xv = value_t(dot(p, v));
            value_t const n2 = xv * xv - value_t(dot(p, p));
            return (q / (4.0 * pi * n2 * std::sqrt(n2))) * wdg(p, v);
        };
        // the Coulomb field of a charge at rest at the origin
        auto coulomb = [&](vec4ds const& y) {
            value_t const yv = value_t(dot(y, g4_4ds));
            value_t const n2 = yv * yv - value_t(dot(y, y));
            return (q / (4.0 * pi * n2 * std::sqrt(n2))) * wdg(y, g4_4ds);
        };
        fd_scheme const d1 = central_scheme(1, 6);
        value_t const h = 1.0e-3;

        for (vec4ds const& p : {vec4ds{0.8, -0.5, 1.9, 0.6}, vec4ds{2.0, 1.0, 0.5, 1.2},
                                vec4ds{-1.1, 0.3, 3.0, 2.5}}) {
            CAPTURE(p);
            bivec4ds const F = F94(p);
            value_t const Fsz = lit_size(F);
            // (7.91): tau = v . x - ((v . x)^2 - x^2)^(1/2)
            value_t const xv = value_t(dot(p, v));
            value_t const tau = xv - std::sqrt(xv * xv - value_t(dot(p, p)));
            vec4ds const X = p - tau * v;
            CHECK(std::abs(value_t(dot(X, X))) < 1.0e-13);
            CHECK(X.w > 0.0);
            CHECK(lit_size(lienard_wiechert(X, v, vec4ds{}, q) - F) < 3.0e-14 * Fsz);
            // (7.95)
            bivec4ds const Fb = transform(coulomb(transform(p, rev(R))), R);
            CHECK(lit_size(Fb - F) < 5.0e-15 * Fsz);
            // (7.97)-(7.98)
            vec3d const r{p.x, p.y, p.z};
            value_t const t = p.w;
            value_t const rv = value_t(ega::dot(r, dir));
            value_t const d2 = gam * gam * (beta * t - rv) * (beta * t - rv) +
                               value_t(ega::dot(r, r)) - rv * rv;
            value_t const k = q * gam / (4.0 * pi * d2 * std::sqrt(d2));
            CHECK(lit_size(electric_field(F, 1.0) - k * (r - t * vrel)) < 5.0e-15 * Fsz);
            CHECK(lit_size(magnetic_field(F) - k * ega::cross(vrel, r)) < 5.0e-15 * Fsz);
            // the free-field equation
            CHECK(lit_size(nabla(F94, p, d1, h)) < 1.0e-11 * Fsz);

            // FALSIFICATION: (a) the argument transformed the wrong way, R x rev(R),
            // misses (7.94) by 0.52 |F| or more; (b) the non-relativistic Coulomb field
            // of the present position, without the flattening gamma brings, misses E by
            // 0.17 |F| or more
            bivec4ds const Fbw = transform(coulomb(transform(p, R)), R);
            CHECK(lit_size(Fbw - F) > 0.1 * Fsz);
            vec3d const rp = r - t * vrel;
            value_t const rn = std::sqrt(value_t(ega::dot(rp, rp)));
            CHECK(lit_size(electric_field(F, 1.0) -
                           (q / (4.0 * pi * rn * rn * rn)) * rp) > 0.1 * Fsz);
        }
    }

    TEST_CASE("sta4ds: the energy-momentum tensor T(n) = -1/2 F n F -- Doran & Lasenby "
              "(7.60)-(7.65), (13.35)")
    {
        // Doran & Lasenby (7.60)-(7.62): T(n) = -1/2 F n F is the flux of 4-momentum
        // across the hypersurface perpendicular to n. In SI, with the field bivector
        // F = faraday_bivector(E, b) in tesla, T(n) = -(1/(2 mu0)) F n F in J/m^3, and
        // column by column
        //
        //     T(g4)  = u g4 + S / c              u = (eps0 E^2 + b^2 / mu0) / 2
        //     T(g_k) = sigma(e_k) - (S_k / c) g4      S = E x b / mu0
        //
        // with sigma the Maxwell stress,
        //
        //     sigma(n) = eps0 ((E . n) E - E^2 n / 2) + ((b . n) b - b^2 n / 2) / mu0
        //
        // which is the library's magnetic traction, traction(b, n) = (1/(2 mu0)) b n b,
        // applied to b and to E / c (eps0 = 1 / (mu0 c^2)). The components of T(g_k) on
        // g1, g2, g3 ARE sigma_kj, with a plus: the index form's T^kj = -sigma_kj is
        // undone by the lowered g_k (g_k . g_k = -1).
        //
        // Further: (13.35) T(a) = F . (F . a) - 1/2 a F . F, D&L's inner product of two
        // bivectors being the scalar part of their geometric product, here
        // gr0(F * F) = E^2 / c^2 - b^2; the symmetry a . T(b) = T(a) . b (7.64) and the
        // vanishing trace (stated with (13.35)); and (7.65), the energy density an
        // observer of velocity v = R g4 rev(R) measures, v . T(v), is that of the fields
        // in its own frame, rev(R) F R, and positive -- an observer moving along the
        // Poynting vector sees less of it.
        //
        // Measured relative to u, with and without fused multiply-add: the columns
        // 5.7e-17 / 1.6e-16, (13.35) 7.3e-16 / 6.7e-16, the symmetry 1.7e-16 / 2.6e-16,
        // the trace 0 / 1.6e-16, (7.65) 1.7e-16 / 8.5e-16 (of the observer's density).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        fmt::println("sta4ds: the energy-momentum tensor T(n) = -1/2 F n F -- Doran & "
                     "Lasenby (7.60)-(7.65), (13.35)");

        value_t const c = speed_of_light, eps0 = 1.0 / (mu0 * c * c);
        vec3d const E{1.2e8, -0.7e8, 2.1e8}, b{0.9, 0.2, -0.5};
        bivec4ds const F = faraday_bivector(E, b);
        auto T = [&](vec4ds const& n) { return vec4ds((-0.5 / mu0) * gr1(F * n * F)); };
        // the classical energy density and Poynting vector, written out
        value_t const u = 0.5 * (eps0 * (E.x * E.x + E.y * E.y + E.z * E.z) +
                                 (b.x * b.x + b.y * b.y + b.z * b.z) / mu0);
        vec3d const S{(E.y * b.z - E.z * b.y) / mu0, (E.z * b.x - E.x * b.z) / mu0,
                      (E.x * b.y - E.y * b.x) / mu0};
        value_t const tol = 1.0e-14 * u;

        CHECK(lit_size(T(g4_4ds) - vec4ds{S.x / c, S.y / c, S.z / c, u}) < tol);
        vec4ds const gk[3] = {g1_4ds, g2_4ds, g3_4ds};
        vec3d const ek[3] = {ega::e1_3d, ega::e2_3d, ega::e3_3d};
        value_t const Sk[3] = {S.x, S.y, S.z};
        for (int k = 0; k < 3; ++k) {
            CAPTURE(k);
            vec3d const sig = traction(b, ek[k]) + traction((1.0 / c) * E, ek[k]);
            vec4ds const Tk = T(gk[k]);
            CHECK(lit_size(Tk - vec4ds{sig.x, sig.y, sig.z, -Sk[k] / c}) < tol);
            // FALSIFICATION: the index form's -sigma read as the components misses by
            // 0.45 u or more
            CHECK(lit_size(Tk - vec4ds{-sig.x, -sig.y, -sig.z, -Sk[k] / c}) > 0.1 * u);
        }

        // (13.35)
        value_t const F2 = value_t(gr0(F * F));
        for (vec4ds const& n : {vec4ds{0.4, 1.1, -0.3, 0.8}, vec4ds{0.0, 0.6, 0.8, 1.0},
                                vec4ds{-0.2, 0.1, 0.5, 3.0}}) {
            CAPTURE(n);
            vec4ds const T35 = (1.0 / mu0) * ((F >> (F >> n)) - 0.5 * F2 * n);
            CHECK(lit_size(T(n) - T35) < tol);
            // FALSIFICATION: F . F read as the library's dot(F, F), which carries the
            // reverse and is -gr0(F * F) for a bivector, misses by 0.62 u or more
            vec4ds const T35w =
                (1.0 / mu0) * ((F >> (F >> n)) - 0.5 * value_t(dot(F, F)) * n);
            CHECK(lit_size(T(n) - T35w) > 0.1 * u);
        }

        // (7.64) and the trace, sum_mu g^mu . T(g_mu) with g^k = -g_k, g^4 = g4
        vec4ds const a1{0.4, 1.1, -0.3, 0.8}, a2{-0.7, 0.2, 0.9, 1.6};
        CHECK(std::abs(value_t(dot(a1, T(a2))) - value_t(dot(T(a1), a2))) < tol);
        value_t const tr =
            -value_t(dot(g1_4ds, T(g1_4ds))) - value_t(dot(g2_4ds, T(g2_4ds))) -
            value_t(dot(g3_4ds, T(g3_4ds))) + value_t(dot(g4_4ds, T(g4_4ds)));
        CHECK(std::abs(tr) < tol);

        // (7.65), an observer boosted along the Poynting vector and turned
        auto const R = get_boost(bivec4ds{S.x, S.y, S.z, 0.0, 0.0, 0.0}, 0.9) *
                       get_rotor(bivec4ds{0.0, 0.0, 0.0, 0.3, 0.8, -0.5}, 1.1);
        vec4ds const vo = transform(g4_4ds, R);
        auto energy_density = [&](bivec4ds const& Fo) {
            vec3d const Eo = electric_field(Fo), bo = magnetic_field(Fo);
            return 0.5 *
                   (eps0 * value_t(ega::dot(Eo, Eo)) + value_t(ega::dot(bo, bo)) / mu0);
        };
        value_t const uo = energy_density(transform(F, rev(R)));
        value_t const vTv = value_t(dot(vo, T(vo)));
        CHECK(vTv > 0.0);
        CHECK(vTv < 0.5 * u); // measured 0.24 u
        CHECK(std::abs(vTv - uo) < 1.0e-14 * uo);
        // FALSIFICATION: the fields transformed the wrong way, R F rev(R), give 18.7
        // times the observer's density, 4.2 u off
        CHECK(std::abs(vTv - energy_density(transform(F, R))) > u);
    }

    TEST_CASE("sta4ds: a spin in a magnetic field obeys the rotor equation with g = 2 -- "
              "Doran & Lasenby (8.49)-(8.52)")
    {
        // Doran & Lasenby (8.47)-(8.51): the spin-1/2 Schroedinger equation in a magnetic
        // field, for the multivector psi of ega3d, is psidot = 1/2 gamma I B psi (8.49),
        // and with psi = rho^(1/2) R the rotor equation Rdot = 1/2 gamma I B R (8.51).
        // Carried to sta4ds (pauli_to_sta above) it is the classical rotor equation of a
        // charge, dR/dtau = (q / 2m) F R with F = I B = faraday_bivector(0, B), i.e.
        // lorentz_rotor_rate, for q / m = gamma: for g = 2 the library's classical spin
        // IS the Pauli equation, not an approximation to it. (8.52): in a constant field
        // psi(t) = exp(gamma I B t / 2) psi0, and the spin vector psi sigma3 rev(psi)
        // precesses about B at omega0 = gamma |B| -- CLOCKWISE for gamma > 0 (Larmor,
        // ds/dt = gamma s x B; the book states the rate, not the sense), pinned against
        // Rodrigues' rotation by -omega0 t about B, in both algebras.
        //
        // Measured, with and without fused multiply-add: the rate 1.4e-17 / 0, the
        // precessed spin 1.2e-15 / 5.7e-16.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        fmt::println("sta4ds: a spin in a magnetic field obeys the rotor equation with "
                     "g = 2 -- Doran & Lasenby (8.49)-(8.52)");

        value_t const gyro = 1.3; // the gyromagnetic ratio
        for (auto const& [Bf, psi] :
             {std::pair{vec3d{0.4, -0.2, 0.9},
                        mvec3d_e(scalar3d(0.3), bivec3d{-0.7, 0.4, 0.5})},
              std::pair{vec3d{-1.1, 0.6, 0.25},
                        mvec3d_e(scalar3d(-0.8), bivec3d{0.1, 0.9, -0.3})}}) {
            CAPTURE(Bf);
            bivec4ds const F = faraday_bivector(vec3d{}, Bf, 1.0);
            mvec4ds_e const R = pauli_to_sta(psi);
            mvec4ds_e const dR = pauli_to_sta(pauli_rate(Bf, psi, gyro));
            CHECK(lit_size(lorentz_rotor_rate(F, R, gyro, 1.0) - dR) < 1.0e-15);
            // FALSIFICATION: g = 1, a magnetic moment of q / 2m, misses by 0.32 or more
            CHECK(lit_size(lorentz_rotor_rate(F, R, 0.5 * gyro, 1.0) - dR) > 0.1);
        }

        // (8.52)
        vec3d const Bf{0.4, -0.2, 0.9};
        value_t const bn = std::sqrt(value_t(ega::dot(Bf, Bf)));
        vec3d const k = (1.0 / bn) * Bf;
        mvec3d_e const psi0 = ega::get_rotor(ega::e31_3d, 1.0);
        vec3d const s0 = ega::rotate(ega::e3_3d, psi0);
        bivec4ds const F = faraday_bivector(vec3d{}, Bf, 1.0);
        auto rodrigues = [&](value_t th) {
            return std::cos(th) * s0 + std::sin(th) * ega::cross(k, s0) +
                   ((1.0 - std::cos(th)) * value_t(ega::dot(k, s0))) * k;
        };
        for (value_t const t : {0.37, 1.9, 4.2}) {
            CAPTURE(t);
            mvec3d_e const psi = mvec3d_e(
                ega::operator*(ega::exp((0.5 * gyro * t) * ega::dual(Bf)), psi0));
            mvec4ds_e const R = exp((0.5 * gyro * t) * F) * pauli_to_sta(psi0);
            vec3d const s = ega::rotate(ega::e3_3d, psi);
            vec4ds const S = transform(g3_4ds, R);
            vec3d const want = rodrigues(-gyro * bn * t);
            CHECK(lit_size(s - want) < 2.0e-14);
            CHECK(lit_size(S - vec4ds{want.x, want.y, want.z, 0.0}) < 2.0e-14);
            // FALSIFICATION: the counter-clockwise sense misses by 0.53 or more
            CHECK(lit_size(s - rodrigues(gyro * bn * t)) > 0.1);
        }
    }

    TEST_CASE("sta4ds: a spin in a rotating field, NMR and Rabi's formula -- Doran & "
              "Lasenby (8.53)-(8.66)")
    {
        // Doran & Lasenby (8.53)-(8.66): a field B1 rotating in the sigma1 sigma2 plane
        // at om over a constant B0 sigma3, B = S (B1 sigma1 + B0 sigma3) rev(S) with
        // S = exp(-om t I sigma3 / 2). In the frame turning with S the field is
        // constant, which gives the closed form
        //
        //     psi(t) = exp(-om t I sigma3 / 2)
        //              exp((omega0 + om) t I sigma3 / 2 + omega1 t I sigma1 / 2) psi0
        //
        // (8.60), omega0 = gamma B0, omega1 = gamma B1, and from it Rabi's formula (8.66)
        // for a spin flip from spin up, P_down = (omega1 sin(alpha t / 2) / alpha)^2,
        // alpha^2 = (om + omega0)^2 + omega1^2: resonant at om = -omega0, the field
        // turning with the spin's clockwise precession.
        //
        // RK4 (rk4_step) over 12 time units on the Pauli spinor (ega3d) and on
        // lorentz_rotor_rate (sta4ds, q / m = gamma): the two agree step for step in
        // this time-dependent field, the rotor converges to (8.60) at fourth order, and
        // P_down = (1 - s3) / 2, read off the spin vector, follows (8.66). Measured,
        // with and without fused multiply-add: step for step 5.6e-17 / 0; against (8.60)
        // 1.77e-8 at 600 steps and 1.10e-9 at 1200, a ratio of 16.000; Rabi 5.4e-10.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: RK4 over 1200 steps and a convergence "
                    "order need double");
            return;
        }
        fmt::println(
            "sta4ds: a spin in a rotating field, NMR and Rabi's formula -- Doran "
            "& Lasenby (8.53)-(8.66)");

        value_t const gyro = 1.0, B0 = 2.0, B1 = 0.3, om = -1.7;
        value_t const om0 = gyro * B0, om1 = gyro * B1;
        auto Bt = [&](value_t t) {
            return vec3d{B1 * std::cos(om * t), B1 * std::sin(om * t), B0};
        };
        auto pauli = [&](value_t t, mvec3d_e const& psi) {
            return pauli_rate(Bt(t), psi, gyro);
        };
        auto rotor = [&](value_t t, mvec4ds_e const& R) {
            return lorentz_rotor_rate(faraday_bivector(vec3d{}, Bt(t), 1.0), R, gyro,
                                      1.0);
        };
        auto rotor_rev = [&](value_t t, mvec4ds_e const& R) {
            return lorentz_rotor_rate(faraday_bivector(vec3d{}, -Bt(t), 1.0), R, gyro,
                                      1.0);
        };
        // (8.60), D&L's I sigma_k = r_dual(sigma_k)
        auto closed = [&](value_t t) {
            return exp((-0.5 * om * t) * r_dual(g34_4ds)) *
                   exp((0.5 * (om0 + om) * t) * r_dual(g34_4ds) +
                       (0.5 * om1 * t) * r_dual(g14_4ds));
        };
        // (8.66); sgn = -1 puts the resonance at om = +omega0
        auto rabi = [&](value_t t, value_t sgn) {
            value_t const al = std::sqrt((om + sgn * om0) * (om + sgn * om0) + om1 * om1);
            value_t const s = om1 * std::sin(0.5 * al * t) / al;
            return s * s;
        };
        auto p_down = [](mvec4ds_e const& R) -> value_t {
            return 0.5 * (1.0 - transform(g3_4ds, R).z);
        };

        // spin up at t = 0; 600 and 1200 steps, sampled at every time unit
        value_t const t_end = 12.0;
        int const n1 = 600;
        mvec3d_e const up3(scalar3d(1.0));
        mvec4ds_e const up4(scalar4ds(1.0), bivec4ds{}, pscalar4ds(0.0));
        auto const ps = rk4_spinor_run(up3, pauli, t_end / n1, n1);
        auto const Rs = rk4_spinor_run(up4, rotor, t_end / n1, n1);
        auto const Rr = rk4_spinor_run(up4, rotor_rev, t_end / n1, n1);
        auto const Rh = rk4_spinor_run(up4, rotor, t_end / (2 * n1), 2 * n1);

        value_t step_diff = 0.0, step_diff_rev = 0.0;
        for (size_t j = 0; j < ps.size(); ++j) {
            step_diff = std::max(step_diff, lit_size(Rs[j] - pauli_to_sta(ps[j])));
            step_diff_rev =
                std::max(step_diff_rev, lit_size(Rr[j] - pauli_to_sta(ps[j])));
        }
        CHECK(step_diff < 1.0e-15);

        value_t e1 = 0.0, e2 = 0.0, rabi_err = 0.0, rabi_err_sgn = 0.0;
        for (int j = 1; j <= 12; ++j) {
            value_t const t = value_t(j);
            size_t const i = size_t(j * n1 / 12);
            e1 = std::max(e1, lit_size(Rs[i] - closed(t)));
            e2 = std::max(e2, lit_size(Rh[2 * i] - closed(t)));
            rabi_err = std::max(rabi_err, std::abs(p_down(Rh[2 * i]) - rabi(t, 1.0)));
            rabi_err_sgn =
                std::max(rabi_err_sgn, std::abs(p_down(Rh[2 * i]) - rabi(t, -1.0)));
        }
        CHECK(e1 / e2 > 15.0);
        CHECK(e1 / e2 < 17.0);
        CHECK(e2 < 2.0e-8);
        CHECK(rabi_err < 1.0e-8);

        // FALSIFICATION: (a) the field reversed in the rotor equation misses the Pauli
        // spinor by 1.99; (b) Rabi's formula with the resonance at om = +omega0 misses
        // P_down by 0.495
        CHECK(step_diff_rev > 0.1);
        CHECK(rabi_err_sgn > 0.1);
    }
}
