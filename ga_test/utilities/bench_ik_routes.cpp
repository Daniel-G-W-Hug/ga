// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The cost of closed-form inverse kinematics by three routes, for one arm: a shoulder
// at height d1 turning about the vertical, and two links a2, a3 in the plane that turn
// contains. Every route returns the SAME deliverable -- the elbow positions of both
// branches for a target -- and their agreement is checked before anything is timed.
//
//   route A   the textbook closed form (Lynch and Park 6.1.1): angles by atan2, the
//             elbow from them; A' the same without atan2 round trips; A'' the triangle
//             itself: the foot of the elbow's height on the line to the target, and the
//             height along the perpendicular in the arm's plane, both branches at once
//   route B   CGA: the meet of the shoulder sphere, the wrist sphere and the arm's
//             plane is a dipole whose two points are the elbows; also with the shoulder
//             sphere hoisted out of the call
//   route C   PGA: the elbow as the point at distance a2 from the shoulder towards the
//             target, turned about the plane's normal line through the shoulder by the
//             motor exp(+-phi/2 l), phi from the law of cosines; C literally (acos,
//             rexp), C' with the motor written from the half-angle cosine and sine
//   route D   EGA: the direction to the target lies in the plane of the turn, so the
//             two-sided product with half the angle is a one-sided one with the whole,
//             exp(-phi/2 B) u exp(phi/2 B) = u exp(phi B) = cos(phi) u + sin(phi) (B >>
//             u), and cos(phi) comes from the law of cosines as it is: no half angle, no
//             sandwich. It is A'' as an expression in vectors and bivectors
//
// How a route is written moves the time more than the algebra does (A against A'', C
// against D); a route formed in two more coordinates pays for them in every product.
// On demand only (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_ik_routes
//     ./build/ga_test/ga_bench_ik_routes
/////////////////////////////////////////////////////////////////////////////////////////

#include <chrono>
#include <cmath>
#include <vector>

#include <fmt/format.h>

#include "ga/ga_cga.hpp"
#include "ga/ga_pga.hpp"

using namespace hd::ga;
using namespace hd::ga::cga;

static double const link_d1 = 0.30, link_a2 = 0.50, link_a3 = 0.40;

struct pt {
    double x, y, z;
};
struct two {
    pt a, b;
};

// ---- route A: Lynch 6.1.1 -----------------------------------------------------------
static two routeA(double px, double py, double pz)
{
    double const t1 = std::atan2(py, px);
    double const r2 = px * px + py * py, s = pz - link_d1;
    double const D =
        (r2 + s * s - link_a2 * link_a2 - link_a3 * link_a3) / (2 * link_a2 * link_a3);
    double const rho = std::sqrt(r2);
    double const c1 = std::cos(t1), s1 = std::sin(t1);
    two out{};
    pt* o[2] = {&out.a, &out.b};
    int k = 0;
    for (int sgn : {+1, -1}) {
        double const t3 = std::atan2(sgn * std::sqrt(1 - D * D), D);
        double const t2 =
            std::atan2(s, rho) -
            std::atan2(link_a3 * std::sin(t3), link_a2 + link_a3 * std::cos(t3));
        double const rr = link_a2 * std::cos(t2);
        *o[k++] = pt{rr * c1, rr * s1, link_d1 + link_a2 * std::sin(t2)};
    }
    return out;
}


// ---- route A', a FAIR closed form: no atan2 round-trips at all ----------------------
// A competent implementation never forms the angles it does not need.  cos/sin t1 are
// px/rho, py/rho; (c3,s3) are (D, +-sqrt(1-D^2)) directly; and cos/sin t2 come from the
// angle-DIFFERENCE identities on the two atan2 arguments.  Result: no transcendental
// except sqrt.  This is the implementation route B must actually beat.
static two routeA_opt(double px, double py, double pz)
{
    double const r2 = px * px + py * py, s = pz - link_d1;
    double const rho = std::sqrt(r2);
    double const c1 = px / rho, s1 = py / rho;
    double const D =
        (r2 + s * s - link_a2 * link_a2 - link_a3 * link_a3) / (2 * link_a2 * link_a3);
    double const hyp1 = std::sqrt(s * s + r2);
    double const cA = rho / hyp1, sA = s / hyp1;
    double const q = std::sqrt(1.0 - D * D);
    two out{};
    pt* o[2] = {&out.a, &out.b};
    int k = 0;
    for (int sgn : {+1, -1}) {
        double const s3 = sgn * q, c3 = D;
        double const bx = link_a2 + link_a3 * c3, by = link_a3 * s3;
        double const hyp2 = std::sqrt(bx * bx + by * by);
        double const cB = bx / hyp2, sB = by / hyp2;
        double const c2 = cA * cB + sA * sB; // cos(t2) = cos(A - B)
        double const s2 = sA * cB - cA * sB; // sin(t2) = sin(A - B)
        double const rr = link_a2 * c2;
        *o[k++] = pt{rr * c1, rr * s1, link_d1 + link_a2 * s2};
    }
    return out;
}

// ---- route B: CGA meet chain --------------------------------------------------------
static two routeB(double px, double py, double pz)
{
    double const rho = std::sqrt(px * px + py * py);
    auto const Ssh = sphere3dc(0.0, 0.0, link_d1, link_a2);
    auto const Swr = sphere3dc(px, py, pz, link_a3);
    auto const Pl = plane3dc(-py / rho, px / rho, 0.0, 0.0);
    auto const du = unitize(rwdg(rwdg(Ssh, Swr), Pl));
    double const rr = std::sqrt(radius_sq(du));
    auto const c = cen(du);
    auto const a = att(du);
    return {{c.x + rr * a.x, c.y + rr * a.y, c.z + rr * a.z},
            {c.x - rr * a.x, c.y - rr * a.y, c.z - rr * a.z}};
}

// route B with the shoulder sphere HOISTED (it is configuration-independent)
static QuadVec3dc<double> const Ssh_const = sphere3dc(0.0, 0.0, link_d1, link_a2);
static two routeB_hoisted(double px, double py, double pz)
{
    double const rho = std::sqrt(px * px + py * py);
    auto const du = unitize(rwdg(rwdg(Ssh_const, sphere3dc(px, py, pz, link_a3)),
                                 plane3dc(-py / rho, px / rho, 0.0, 0.0)));
    double const rr = std::sqrt(radius_sq(du));
    auto const c = cen(du);
    auto const a = att(du);
    return {{c.x + rr * a.x, c.y + rr * a.y, c.z + rr * a.z},
            {c.x - rr * a.x, c.y - rr * a.y, c.z - rr * a.z}};
}


// ---- route C: the PGA motor route, literally (acos + rexp) --------------------------
static two routeC(double px, double py, double pz)
{
    using namespace hd::ga::pga;
    double const rho = std::sqrt(px * px + py * py);
    vec3dp const b{0.0, 0.0, link_d1, 1.0};
    double const dx = px, dy = py, dz = pz - link_d1;
    double const d = std::sqrt(dx * dx + dy * dy + dz * dz);
    double const cphi =
        (link_a2 * link_a2 + d * d - link_a3 * link_a3) / (2 * link_a2 * d);
    double const phi = std::acos(cphi);
    vec3dp const p0{link_a2 * dx / d, link_a2 * dy / d, link_d1 + link_a2 * dz / d, 1.0};
    auto const l = wdg(b, vec3dp{-py / rho, px / rho, 0.0, 0.0}); // unit line along n
    auto const Mp = rexp(0.5 * phi * l), Mm = rexp(-0.5 * phi * l);
    auto const jp = move3dp(p0, Mp), jm = move3dp(p0, Mm);
    return {{jp.x / jp.w, jp.y / jp.w, jp.z / jp.w},
            {jm.x / jm.w, jm.y / jm.w, jm.z / jm.w}};
}

// ---- route C': the same motor written fairly (half-angle cos/sin, no acos/sin/cos) ---
static two routeC_fair(double px, double py, double pz)
{
    using namespace hd::ga::pga;
    double const rho = std::sqrt(px * px + py * py);
    vec3dp const b{0.0, 0.0, link_d1, 1.0};
    double const dx = px, dy = py, dz = pz - link_d1;
    double const d = std::sqrt(dx * dx + dy * dy + dz * dz);
    double const cphi =
        (link_a2 * link_a2 + d * d - link_a3 * link_a3) / (2 * link_a2 * d);
    double const ch = std::sqrt(0.5 * (1.0 + cphi)), sh = std::sqrt(0.5 * (1.0 - cphi));
    vec3dp const p0{link_a2 * dx / d, link_a2 * dy / d, link_d1 + link_a2 * dz / d, 1.0};
    auto const l = wdg(b, vec3dp{-py / rho, px / rho, 0.0, 0.0});
    mvec3dp_e const Mp{scalar3dp(0.0), sh * l, pscalar3dp(ch)};
    mvec3dp_e const Mm{scalar3dp(0.0), -sh * l, pscalar3dp(ch)};
    auto const jp = move3dp(p0, Mp), jm = move3dp(p0, Mm);
    return {{jp.x, jp.y, jp.z}, {jm.x, jm.y, jm.z}};
}

// ---- route A'', the triangle in coordinates: foot and height -------------------------
static two routeA_triangle(double px, double py, double pz)
{
    double const z = pz - link_d1, r2 = px * px + py * py, q = r2 + z * z;
    double const d = std::sqrt(q), rho = std::sqrt(r2);
    double const c = (link_a2 * link_a2 + q - link_a3 * link_a3) / (2 * link_a2 * d);
    double const s = std::sqrt(1.0 - c * c);
    double const k = link_a2 * c / d, h = link_a2 * s / (d * rho);
    double const x = k * px, y = k * py, w = link_d1 + k * z;     // the foot
    double const ex = -h * z * px, ey = -h * z * py, ez = h * r2; // the height
    return {{x + ex, y + ey, w + ez}, {x - ex, y - ey, w - ez}};
}

// ---- route D: the one-sided product in the plane of the turn ------------------------
static two routeD(double px, double py, double pz)
{
    using namespace hd::ga::ega;
    vec3d const b{0.0, 0.0, link_d1}, t = vec3d{px, py, pz} - b;
    value_t const q = nrm_sq(t), d = std::sqrt(q);
    value_t const c = (link_a2 * link_a2 + q - link_a3 * link_a3) / (2 * link_a2 * d);
    value_t const s = std::sqrt(1.0 - c * c);
    bivec3d const B = wdg(t, e3_3d); // the arm's plane, of size d * rho
    vec3d const foot = b + (link_a2 * c / d) * t;
    vec3d const height = (link_a2 * s / (d * value_t(nrm(B)))) * vec3d(B >> t);
    vec3d const jp = foot + height, jm = foot - height;
    return {{jp.x, jp.y, jp.z}, {jm.x, jm.y, jm.z}};
}

template <typename F>
static double bench(char const* tag, F f, std::vector<pt> const& tgt, int reps,
                    double& sink)
{
    auto const t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; ++r)
        for (auto const& t : tgt) {
            auto const o = f(t.x, t.y, t.z);
            sink += o.a.x + o.a.y + o.a.z + o.b.x + o.b.y + o.b.z;
        }
    auto const t1 = std::chrono::steady_clock::now();
    double const ns = std::chrono::duration<double, std::nano>(t1 - t0).count() /
                      double(reps * tgt.size());
    fmt::println("  {:<28} {:8.1f} ns/call", tag, ns);
    return ns;
}

int main()
{
    // a spread of reachable targets, so nothing constant-folds
    std::vector<pt> tgt;
    for (int i = 0; i < 64; ++i) {
        double const t1 = 0.1 * i, t2 = 0.3 + 0.017 * i, t3 = -1.3 + 0.02 * i;
        double const r = link_a2 * std::cos(t2) + link_a3 * std::cos(t2 + t3);
        tgt.push_back({r * std::cos(t1), r * std::sin(t1),
                       link_d1 + link_a2 * std::sin(t2) + link_a3 * std::sin(t2 + t3)});
    }
    // agreement check first -- a benchmark of two different answers is worthless
    double worst = 0.0;
    for (auto const& t : tgt) {
        auto const A = routeA(t.x, t.y, t.z), B = routeB(t.x, t.y, t.z);
        // routes label the branches oppositely; compare as an unordered pair
        double const d1_ =
            std::hypot(std::hypot(A.a.x - B.b.x, A.a.y - B.b.y), A.a.z - B.b.z);
        double const d2_ =
            std::hypot(std::hypot(A.b.x - B.a.x, A.b.y - B.a.y), A.b.z - B.a.z);
        worst = std::max(worst, std::max(d1_, d2_));
    }
    double worstO = 0.0;
    for (auto const& t : tgt) {
        auto const A = routeA(t.x, t.y, t.z), O = routeA_opt(t.x, t.y, t.z);
        worstO = std::max(
            worstO, std::hypot(std::hypot(A.a.x - O.a.x, A.a.y - O.a.y), A.a.z - O.a.z));
        worstO = std::max(
            worstO, std::hypot(std::hypot(A.b.x - O.b.x, A.b.y - O.b.y), A.b.z - O.b.z));
    }
    fmt::println(
        "agreement over {} targets: worst |A - B| = {:.3e},  |A - A\'| = {:.3e}\n",
        tgt.size(), worst, worstO);


    for (auto f : {routeA_triangle, routeC, routeC_fair, routeD}) {
        double w = 0.0;
        for (auto const& t : tgt) {
            auto const A = routeA(t.x, t.y, t.z), C = f(t.x, t.y, t.z);
            auto dd = [](pt p, pt q) {
                return std::hypot(std::hypot(p.x - q.x, p.y - q.y), p.z - q.z);
            };
            w = std::max(w, std::min(std::max(dd(A.a, C.a), dd(A.b, C.b)),
                                     std::max(dd(A.a, C.b), dd(A.b, C.a))));
        }
        fmt::println("route {} vs A: worst = {:.3e}",
                     f == routeA_triangle ? "A\'\'"
                     : f == routeC        ? "C"
                     : f == routeC_fair   ? "C\'"
                                          : "D",
                     w);
    }
    double sink = 0.0;
    int const reps = 20000;
    fmt::println("timing ({} targets x {} reps):", tgt.size(), reps);
    double const a_ = bench("route A (naive closed form)", routeA, tgt, reps, sink);
    double const ao_ = bench("route A' (fair closed form)", routeA_opt, tgt, reps, sink);
    double const at_ =
        bench("route A\'\' (the triangle)", routeA_triangle, tgt, reps, sink);
    double const b_ = bench("route B (CGA meet)", routeB, tgt, reps, sink);
    double const h_ = bench("route B (sphere hoisted)", routeB_hoisted, tgt, reps, sink);
    bench("route C (PGA motor, literal)", routeC, tgt, reps, sink);
    double const cf_ = bench("route C' (PGA motor, fair)", routeC_fair, tgt, reps, sink);
    double const d_ = bench("route D (one-sided product)", routeD, tgt, reps, sink);
    double const at2_ = bench("route A\'\' again", routeA_triangle, tgt, reps, sink);
    fmt::println("\n  CGA / naive closed form = {:.2f}x", b_ / a_);
    fmt::println("  CGA / FAIR closed form  = {:.2f}x   (hoisted: {:.2f}x)", b_ / ao_,
                 h_ / ao_);
    fmt::println("  against the triangle A\'\': A {:.2f}x, A\' {:.2f}x, CGA {:.2f}x, C\' "
                 "{:.2f}x, D {:.2f}x (A\'\' again {:.2f}x)",
                 a_ / at_, ao_ / at_, h_ / at_, cf_ / at_, d_ / at_, at2_ / at_);
    fmt::println("  sink = {:.6f}  (prevents dead-code elimination)", sink);
    return 0;
}
