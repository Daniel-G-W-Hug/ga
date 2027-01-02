// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The formulas of ga_docu.pdf, section "Motion", in EGA: each evaluated as it is printed,
// against vector algebra, a derivative or a known number. The formulas that the other
// headers of this suite check are not repeated here (reflections and the part of a
// sandwich that is kept: ga_ega_contract_test.hpp).
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "doctest/doctest.h"

#include "ga/detail/ga_solver.hpp" // detail::sym_eigen
#include "ga_test_crosscheck.hpp"  // xcheck::rng
#include "ga_test_tolerance.hpp"   // scaled_tol, value_t_is_double

#include "ga/ga_ega.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)

namespace ega_motion {

// the size of a difference: the root of the summed squares of the coefficients
template <typename A, typename B> value_t off(A const& a, B const& b)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(B(a - b))));
}

// a printed number: right to half a unit of its last digit
inline bool shown(value_t x, double printed, double half_unit)
{
    return std::abs(double(x) - printed) <= half_unit;
}
inline bool shown(vec2d const& v, double x, double y, double half_unit)
{
    return shown(v.x, x, half_unit) && shown(v.y, y, half_unit);
}

} // namespace ega_motion

TEST_SUITE("EGA motion")
{
    TEST_CASE("ega3d: two reflections are a turn by twice the angle of the mirrors")
    {
        // R = m n for the mirrors with the unit normals n, then m: the scalar part is the
        // cosine of the angle between them, the bivector part lies in the plane they
        // span, and x'' = -m (-n x n) m = R x rev(R) turns by twice that angle, from n
        // toward m. The turned vector is written out in an orthonormal frame.
        using namespace ega_motion;
        value_t const third = value_t(1.0) / value_t(3.0);
        vec3d const u = third * vec3d(1.0, 2.0, 2.0);
        vec3d const w = third * vec3d(2.0, 1.0, -2.0);
        vec3d const axis = cross(u, w);
        bivec3d const B = wdg(u, w);
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        for (double const half : {-1.3, -0.4, 0.2, 0.9, 1.5}) {
            CAPTURE(half);
            value_t const c = value_t(std::cos(half)), s = value_t(std::sin(half));
            vec3d const n = u, m = c * u + s * w;
            mvec3d_e const R = m * n;
            CHECK(std::abs(value_t(gr0(R)) - c) < tol);
            CHECK(off(gr2(R), -s * B) < tol);
            CHECK(off(rev(R), mvec3d_e(n * m)) < tol);
            CHECK(off(R, exp(value_t(-half) * B)) < tol);
            CHECK(off(R, get_rotor(B, value_t(2.0 * half))) < tol);

            value_t const c2 = value_t(std::cos(2.0 * half));
            value_t const s2 = value_t(std::sin(2.0 * half));
            vec3d const x = value_t(0.7) * u - value_t(1.1) * w + value_t(0.4) * axis;
            vec3d const turned = (value_t(0.7) * c2 + value_t(1.1) * s2) * u +
                                 (value_t(0.7) * s2 - value_t(1.1) * c2) * w +
                                 value_t(0.4) * axis;
            vec3d const once(-gr1(n * x * n));
            vec3d const twice(-gr1(m * once * m));
            CHECK(off(twice, turned) < value_t(2.0) * tol);
            CHECK(off(vec3d(gr1(R * x * rev(R))), turned) < value_t(2.0) * tol);
            // FALSIFICATION: the mirrors in the other order turn the other way
            CHECK(off(vec3d(gr1(rev(R) * x * R)), turned) > 0.1);
        }
    }

    TEST_CASE("ega3d: a generator and its rate commute where the plane is fixed")
    {
        // B = theta B_hat with B_hat of unit size: B_hat . B_hat' = 0, and the commutator
        // of B with its rate is theta^2 times that of B_hat with B_hat', which does not
        // vanish in space once the plane turns
        using namespace ega_motion;
        bivec3d const P(0.6, 0.0, 0.8), Q(0.0, 1.0, 0.0); // orthogonal unit planes
        for (double const t : {0.3, 1.1, 2.5}) {
            CAPTURE(t);
            bivec3d const Bh =
                value_t(std::cos(2.0 * t)) * P + value_t(std::sin(2.0 * t)) * Q;
            bivec3d const Bh_rate = value_t(-2.0 * std::sin(2.0 * t)) * P +
                                    value_t(2.0 * std::cos(2.0 * t)) * Q;
            value_t const theta = value_t(0.4 + 0.5 * t), theta_rate = value_t(0.5);
            bivec3d const B = theta * Bh;
            bivec3d const B_rate = theta_rate * Bh + theta * Bh_rate;
            auto const commutator = [](bivec3d const& a, bivec3d const& b) {
                return mvec3d_e(a * b - b * a);
            };
            CHECK(std::abs(value_t(dot(Bh, Bh_rate))) < scaled_tol(1.0e-15));
            CHECK(off(commutator(B, B_rate), theta * theta * commutator(Bh, Bh_rate)) <
                  scaled_tol(1.0e-14));
            CHECK(nrm(gr2(commutator(Bh, Bh_rate))) > 1.0);
            // a fixed plane: the rate is a multiple of B
            CHECK(off(commutator(B, theta_rate * Bh), mvec3d_e{}) < scaled_tol(1.0e-15));
        }
    }

    TEST_CASE("ega3d: the rate of a rotor, and the velocity of what it carries")
    {
        // M(t) turns in a changing plane, so no step may rest on B and its rate
        // commuting. The derivatives are central differences with h = 1e-5, whose own
        // error is below 1e-9 here.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: central differences at h = 1e-5 are "
                    "below its resolution");
            return;
        }
        using namespace ega_motion;
        value_t const h = 1.0e-5, tol = 1.0e-8;
        mvec3d_e const M_0 = exp(bivec3d(0.2, -0.4, 0.3));
        auto const M_at = [&](value_t t) {
            bivec3d const B = bivec3d(0.5, -0.3, 0.8) + t * bivec3d(0.4, 1.1, -0.6) +
                              t * t * bivec3d(-0.7, 0.2, 0.5);
            return mvec3d_e(exp(value_t(-0.5) * B) * M_0);
        };
        auto const rate = [h](auto const& f) {
            return (value_t(0.5) / h) * (f(h) - f(-h));
        };
        mvec3d_e const M = M_at(0.0);
        mvec3d_e const M_dot = rate(M_at);
        mvec3d_e const rev_dot = rate([&](value_t t) { return rev(M_at(t)); });

        // the unit rotor, its derivative and that of its reverse
        CHECK(off(M * rev(M), mvec3d_e(scalar3d(1.0), bivec3d{})) < 1.0e-15);
        CHECK(off(rev(M) * M, mvec3d_e(scalar3d(1.0), bivec3d{})) < 1.0e-15);
        CHECK(off(M_dot * rev(M) + M * rev_dot, mvec3d_e{}) < tol);
        CHECK(off(rev_dot, -(rev(M) * M_dot * rev(M))) < tol);
        // M_dot rev(M) is a bivector, the negative of its reverse
        CHECK(std::abs(value_t(gr0(M_dot * rev(M)))) < tol);
        CHECK(off(M_dot * rev(M), -rev(M_dot * rev(M))) < tol);
        CHECK(nrm(M_dot) > 0.3);

        // the rates in both frames, and what links them
        bivec3d const Omega_w = gr2(value_t(-2.0) * M_dot * rev(M));
        bivec3d const Omega_b = gr2(value_t(-2.0) * rev(M) * M_dot);
        CHECK(off(M_dot, value_t(-0.5) * (Omega_w * M)) < tol);
        CHECK(off(M_dot, value_t(-0.5) * (M * Omega_b)) < tol);
        CHECK(off(Omega_w, bivec3d(gr2(M * Omega_b * rev(M)))) < tol);
        CHECK(off(Omega_b, bivec3d(gr2(rev(M) * Omega_w * M))) < tol);
        CHECK(off(Omega_w, Omega_b) > 0.1); // they differ

        // X_dot = cmt(X, Omega_w) for a constant X_b of any grade, which keeps its grade
        vec3d const x_b(1.0, -0.42, 0.6);
        bivec3d const A_b(0.3, 1.2, -0.5);
        auto const carried = [&](auto const& X, value_t t) {
            return M_at(t) * X * rev(M_at(t));
        };
        vec3d const x_w = gr1(carried(x_b, 0.0));
        vec3d const x_dot = rate([&](value_t t) { return vec3d(gr1(carried(x_b, t))); });
        CHECK(off(x_dot, cmt(x_w, Omega_w)) < tol);
        CHECK(off(x_dot, -cmt(Omega_w, x_w)) < tol);
        CHECK(off(x_dot, cmt(Omega_w, x_w)) > 0.5); // FALSIFICATION: the other order
        bivec3d const A_w = gr2(carried(A_b, 0.0));
        bivec3d const A_dot =
            rate([&](value_t t) { return bivec3d(gr2(carried(A_b, t))); });
        CHECK(off(A_dot, cmt(A_w, Omega_w)) < tol);
        CHECK(value_t(gr3(carried(I_3d, 0.0))) == doctest::Approx(1.0)); // does not move

        // the classical forms: omega the vector whose dual is Omega_w
        vec3d const omega = undual(Omega_w);
        CHECK(dual(e3_3d) == e12_3d);
        CHECK(off(cmt(x_w, Omega_w), cross(omega, x_w)) < scaled_tol(1.0e-14));

        // a point that moves in the body adds its own velocity, carried by M
        vec3d const v_b(0.6, 0.2, -0.3);
        vec3d const moved_dot =
            rate([&](value_t t) { return vec3d(gr1(carried(vec3d(x_b + t * v_b), t))); });
        CHECK(off(moved_dot, cmt(x_w, Omega_w) + vec3d(gr1(M * v_b * rev(M)))) < tol);
        // ... the same in body coordinates
        CHECK(off(vec3d(gr1(rev(M) * moved_dot * M)), cmt(x_b, Omega_b) + v_b) < tol);

        // a pose with the position x_C of the centre of mass: the velocity is taken from
        // x_C, or with v_O, the velocity of the body point at the origin, from anywhere
        auto const x_C = [](value_t t) {
            return vec3d(vec3d(2.6, 0.9, -0.4) + t * vec3d(0.7, -0.5, 1.2));
        };
        vec3d const x_C_dot(0.7, -0.5, 1.2);
        vec3d const X_w = x_C(0.0) + x_w;
        vec3d const X_dot =
            rate([&](value_t t) { return vec3d(x_C(t) + vec3d(gr1(carried(x_b, t)))); });
        CHECK(off(X_dot, x_C_dot + cmt(vec3d(X_w - x_C(0.0)), Omega_w)) < tol);
        CHECK(off(X_dot, x_C_dot + cross(omega, vec3d(X_w - x_C(0.0)))) < tol);
        vec3d const v_O = x_C_dot - cross(omega, x_C(0.0));
        CHECK(off(X_dot, v_O + cross(omega, X_w)) < tol);
        // FALSIFICATION: measured from the origin instead of from x_C
        CHECK(off(X_dot, x_C_dot + cmt(X_w, Omega_w)) > 0.5);
    }

    TEST_CASE("ega2d: the numbers of the figures on the body frame and a moving point")
    {
        using namespace ega_motion;
        value_t const deg = value_t(pi / 180.0);
        auto const pose = [&](vec2d const& x_C, double turn_deg, vec2d const& X_b) {
            auto const M = get_rotor(I_2d, value_t(turn_deg) * deg);
            return vec2d(x_C + M * X_b * rev(M));
        };
        vec2d const X_b(1.0, -0.42);
        CHECK(shown(pose(vec2d(2.6, 0.9), 20.0, X_b), 3.68, 0.85, 0.005));
        CHECK(shown(pose(vec2d(5.0, 2.8), 70.0, X_b), 5.74, 3.60, 0.005));

        // the body turning about O at omega = 1, drawn at 30 deg
        auto const M = get_rotor(I_2d, value_t(30.0) * deg);
        pscalar2d const Omega_w = e12_2d;
        vec2d const X_a = M * X_b * rev(M);
        CHECK(shown(X_a, 1.076, 0.136, 0.0005));
        CHECK(shown(cmt(X_a, Omega_w), -0.136, 1.076, 0.0005));
        vec2d const X_s = M * vec2d(1.2, 0.0) * rev(M);
        vec2d const slide = M * vec2d(0.6, 0.0) * rev(M);
        CHECK(shown(X_s, 1.039, 0.6, 0.0005));
        CHECK(shown(cmt(X_s, Omega_w), -0.6, 1.039, 0.0005));
        CHECK(shown(slide, 0.52, 0.3, 0.0005));
        CHECK(shown(vec2d(cmt(X_s, Omega_w) + slide), -0.08, 1.339, 0.0005));
    }

    TEST_CASE("ega2d / ega3d: a vector in the plane of its turn needs one factor")
    {
        // u B = -B u for u in the plane of the unit bivector B, so the rotor on the left
        // passes to the right with its angle reversed:
        // exp(-theta/2 B) u exp(theta/2 B) = u exp(theta B)
        //                                  = cos(theta) u + sin(theta) (B >> u)
        using namespace ega_motion;
        value_t const third = value_t(1.0) / value_t(3.0);
        vec3d const a = third * vec3d(1.0, 2.0, 2.0);
        vec3d const b = third * vec3d(2.0, 1.0, -2.0);
        bivec3d const B = wdg(a, b);
        vec3d const u = value_t(1.3) * a - value_t(0.4) * b;
        value_t const tol = scaled_tol(1.0e-14);
        CHECK(off(mvec3d_u(B * u), mvec3d_u(-(u * B))) < tol);
        for (double const th : {-2.4, -0.7, 0.5, 1.9}) {
            CAPTURE(th);
            value_t const theta = value_t(th);
            value_t const c = std::cos(theta), s = std::sin(theta);
            mvec3d_e const R = exp(value_t(-0.5) * theta * B);
            vec3d const turned = (value_t(1.3) * c + value_t(0.4) * s) * a +
                                 (value_t(1.3) * s - value_t(0.4) * c) * b;
            CHECK(off(vec3d(gr1(R * u * exp(value_t(0.5) * theta * B))), turned) < tol);
            CHECK(off(vec3d(gr1(u * exp(theta * B))), turned) < tol);
            CHECK(off(vec3d(c * u + s * vec3d(B >> u)), turned) < tol);
            // the other contraction turns the other way
            CHECK(off(vec3d(c * u + s * vec3d(u << B)), rotate(u, rev(R))) < tol);
            // FALSIFICATION: not for a vector that leaves the plane
            vec3d const out = u + cross(a, b);
            CHECK(off(mvec3d_u(out * exp(theta * B)), mvec3d_u(rotate(out, R))) > 0.1);

            vec2d const p(0.8, -1.7);
            auto const R2 = get_rotor(I_2d, theta);
            CHECK(off(vec2d(p * exp(pscalar2d(theta))), rotate(p, R2)) < tol);
            CHECK(off(vec2d(c * p + s * vec2d(I_2d >> p)), rotate(p, R2)) < tol);
        }
    }

    TEST_CASE("ega3d: Wahba's sum is a quadratic form in the rotor")
    {
        // sum_i w_i v_i . (R u_i rev(R)) is the scalar part of rev(R) sum_i w_i v_i R
        // u_i, a quadratic form in R's four components, so its maximum over the unit
        // rotors is the top eigenvector of psi -> sum_i w_i v_i psi u_i. Its matrix on
        // {1, e23, e31, e12} has the product v_i u_i in its first row and column, and it
        // is Davenport's K with the signs of the bivector rows and columns reversed.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using namespace ega_motion;
        xcheck::rng rnd(4711);
        std::vector<vec3d> u, v;
        std::vector<value_t> w;
        mvec3d_e const R_true = get_rotor(bivec3d(0.3, -0.4, 0.866), 1.9);
        for (int i = 0; i < 5; ++i) {
            u.push_back(normalize(vec3d{rnd(), rnd(), rnd()}));
            v.push_back(normalize(vec3d(rotate(u.back(), R_true) +
                                        value_t(0.05) * vec3d{rnd(), rnd(), rnd()})));
            w.push_back(value_t(1.0) + value_t(0.5) * rnd());
        }
        auto const map = [&](mvec3d_e const& psi) {
            mvec3d_e sum{};
            for (size_t i = 0; i < u.size(); ++i)
                sum += w[i] * mvec3d_e(v[i] * (psi * u[i]));
            return sum;
        };
        auto const gain = [&](mvec3d_e const& R) {
            value_t sum = 0.0;
            for (size_t i = 0; i < u.size(); ++i)
                sum += w[i] * value_t(dot(v[i], vec3d(gr1(R * u[i] * rev(R)))));
            return sum;
        };
        mvec3d_e const any = normalize(mvec3d_e{0.3, -0.8, 0.4, 0.6});
        CHECK(std::abs(value_t(gr0(rev(any) * map(any))) - gain(any)) < 1.0e-14);

        std::array<mvec3d_e, 4> const basis{
            mvec3d_e{1.0, 0.0, 0.0, 0.0}, mvec3d_e{0.0, 1.0, 0.0, 0.0},
            mvec3d_e{0.0, 0.0, 1.0, 0.0}, mvec3d_e{0.0, 0.0, 0.0, 1.0}};
        std::vector<value_t> G(16);
        for (size_t c = 0; c < 4; ++c) {
            mvec3d_e const col = map(basis[c]);
            G[0 * 4 + c] = col.c0;
            G[1 * 4 + c] = col.c1;
            G[2 * 4 + c] = col.c2;
            G[3 * 4 + c] = col.c3;
        }
        mvec3d_e vu{};
        for (size_t i = 0; i < u.size(); ++i)
            vu += w[i] * mvec3d_e(v[i] * u[i]);
        std::array<value_t, 4> const first{vu.c0, vu.c1, vu.c2, vu.c3};
        // Davenport's K for q^T K q, q = (w, x, y, z): from P = sum_i w_i u_i v_i^T
        std::array<std::array<value_t, 3>, 3> P{};
        for (size_t i = 0; i < u.size(); ++i) {
            std::array<value_t, 3> const a{u[i].x, u[i].y, u[i].z};
            std::array<value_t, 3> const b{v[i].x, v[i].y, v[i].z};
            for (size_t r = 0; r < 3; ++r)
                for (size_t c = 0; c < 3; ++c)
                    P[r][c] += w[i] * a[r] * b[c];
        }
        value_t const tr = P[0][0] + P[1][1] + P[2][2];
        std::array<value_t, 3> const z{P[1][2] - P[2][1], P[2][0] - P[0][2],
                                       P[0][1] - P[1][0]};
        auto const K = [&](size_t r, size_t c) {
            if (r == 0 && c == 0) return tr;
            if (r == 0) return z[c - 1];
            if (c == 0) return z[r - 1];
            return P[r - 1][c - 1] + P[c - 1][r - 1] - (r == c ? tr : value_t(0.0));
        };
        value_t worst = 0.0, unsigned_K = 0.0;
        for (size_t r = 0; r < 4; ++r) {
            CHECK(std::abs(G[r * 4 + 0] - first[r]) < 1.0e-14);
            CHECK(std::abs(G[0 * 4 + r] - first[r]) < 1.0e-14);
            for (size_t c = 0; c < 4; ++c) {
                value_t const sign = ((r == 0) == (c == 0)) ? 1.0 : -1.0;
                worst = std::max(worst, std::abs(G[r * 4 + c] - sign * K(r, c)));
                unsigned_K = std::max(unsigned_K, std::abs(G[r * 4 + c] - K(r, c)));
            }
        }
        CHECK(worst < 1.0e-14);
        CHECK(unsigned_K > 0.1); // FALSIFICATION: without the reversed signs

        auto const eig = hd::ga::detail::sym_eigen(G, 4);
        size_t top = 0;
        for (size_t k = 1; k < 4; ++k)
            if (eig.values[k] > eig.values[top]) top = k;
        mvec3d_e const R_top{eig.vectors[0 * 4 + top], eig.vectors[1 * 4 + top],
                             eig.vectors[2 * 4 + top], eig.vectors[3 * 4 + top]};
        CHECK(is_same_rotation(R_top, fit_rotor(u, v, w), 1.0e-12));
        CHECK(std::abs(gain(fit_rotor(u, v, w)) - eig.values[top]) < 1.0e-13);
    }

    TEST_CASE("ega3d: the covariance of a fitted rotor")
    {
        // directions v_i with the noise sigma_i and the weights sigma_i^-2: the error of
        // the fit, a small rotation vector in the world frame, has the covariance
        // (sum_i sigma_i^-2 (Id - v_i v_i^T))^-1. Compared with the scatter of 4000 fits,
        // which carries a statistical error of about 2 %
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the noise of 1e-3 is too close to its "
                    "resolution");
            return;
        }
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        using namespace ega_motion;
        xcheck::rng rnd(20261231);
        mvec3d_e const R = get_rotor(bivec3d(0.3, -0.4, 0.866), 1.9);
        // three directions within a cone: the turn about their middle is the least known
        std::vector<vec3d> const u{normalize(vec3d(1.0, 0.1, 0.0)),
                                   normalize(vec3d(1.0, -0.3, 0.4)),
                                   normalize(vec3d(1.0, 0.2, -0.5))};
        std::vector<value_t> const sigma{1.0e-3, 2.0e-3, 1.5e-3};
        std::vector<value_t> weight;
        mat3 info{}, info_full{};
        for (size_t i = 0; i < u.size(); ++i) {
            weight.push_back(1.0 / (sigma[i] * sigma[i]));
            vec3d const vi = rotate(u[i], R);
            std::array<value_t, 3> const c{vi.x, vi.y, vi.z};
            for (size_t r = 0; r < 3; ++r)
                for (size_t k = 0; k < 3; ++k) {
                    info[r][k] += weight[i] * ((r == k ? 1.0 : 0.0) - c[r] * c[k]);
                    info_full[r][k] += weight[i] * (r == k ? 1.0 : 0.0);
                }
        }
        auto const inverse3 = [](mat3 const& a) {
            vec3d const r0{a[0][0], a[0][1], a[0][2]}, r1{a[1][0], a[1][1], a[1][2]},
                r2{a[2][0], a[2][1], a[2][2]};
            vec3d const c0 = cross(r1, r2), c1 = cross(r2, r0), c2 = cross(r0, r1);
            value_t const d = value_t(dot(r0, c0));
            return mat3{{{c0.x / d, c1.x / d, c2.x / d},
                         {c0.y / d, c1.y / d, c2.y / d},
                         {c0.z / d, c1.z / d, c2.z / d}}};
        };
        mat3 const predicted = inverse3(info), without = inverse3(info_full);
        mat3 found{};
        int const fits = 4000;
        for (int n = 0; n < fits; ++n) {
            std::vector<vec3d> v;
            for (size_t i = 0; i < u.size(); ++i) {
                // uniform on [-1, 1] has the variance 1/3
                value_t const s = sigma[i] * std::sqrt(3.0);
                v.push_back(
                    normalize(vec3d(rotate(u[i], R) + s * vec3d{rnd(), rnd(), rnd()})));
            }
            // R_hat = exp(-1/2 dual(delta)) R
            vec3d const delta =
                undual(bivec3d(value_t(-2.0) *
                               log_shortest(mvec3d_e(fit_rotor(u, v, weight) * rev(R)))));
            std::array<value_t, 3> const c{delta.x, delta.y, delta.z};
            for (size_t r = 0; r < 3; ++r)
                for (size_t k = 0; k < 3; ++k)
                    found[r][k] += c[r] * c[k] / value_t(fits);
        }
        value_t largest = 0.0, worst = 0.0, wrong = 0.0;
        for (size_t r = 0; r < 3; ++r)
            for (size_t k = 0; k < 3; ++k) {
                largest = std::max(largest, std::abs(predicted[r][k]));
                worst = std::max(worst, std::abs(found[r][k] - predicted[r][k]));
                wrong = std::max(wrong, std::abs(found[r][k] - without[r][k]));
            }
        CAPTURE(worst / largest);
        CHECK(worst / largest < 0.08);
        CHECK(wrong / largest > 0.4); // FALSIFICATION: without the part along v_i
    }

    TEST_CASE("ega3d: at a pitch of 90 deg only one angle of roll and yaw is left")
    {
        // at +90 deg their difference, at -90 deg their sum. The roll is set to zero and
        // the yaw read from the image of e2
        using namespace ega_motion;
        value_t const tol = scaled_tol(1.0e-14);
        for (double const sgn : {1.0, -1.0}) {
            CAPTURE(sgn);
            value_t const pitch = value_t(sgn * 0.5 * pi);
            auto const R = rotor_from_euler_zyx(value_t(0.9), pitch, value_t(sgn * 0.3));
            auto const same =
                rotor_from_euler_zyx(value_t(1.4), pitch, value_t(sgn * 0.8));
            CHECK(is_same_rotation(R, same));
            auto const read = euler_zyx(R);
            CHECK(read[2] == 0.0);
            CHECK(std::abs(read[1] - pitch) < tol);
            CHECK(std::abs(read[0] - value_t(0.6)) < tol);
            vec3d const y = rotate(e2_3d, R);
            CHECK(std::abs(std::atan2(-y.x, y.y) - value_t(0.6)) < tol);
        }
        // the pitch by atan2 against the horizontal length of the moved e1
        auto const R = rotor_from_euler_zyx(value_t(0.4), value_t(-1.1), value_t(0.7));
        vec3d const x = rotate(e1_3d, R);
        CHECK(std::abs(std::atan2(-x.z, std::hypot(x.x, x.y)) + value_t(1.1)) < tol);
        CHECK(std::abs(std::atan2(x.y, x.x) - value_t(0.4)) < tol);
    }
}
