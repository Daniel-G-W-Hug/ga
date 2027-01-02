// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// What moving an object by a versor costs in EGA and PGA (rotate, move2dp, move3dp),
// against the classical code for the same motion, written out by hand.
//
//   A  one versor for many objects. Classical: the rotation matrix and the translation,
//      prepared once and written into existing memory. The library: one call per object,
//      and the calls for all of them, into a new std::vector and into existing memory
//
//   B  a versor of its own for each object. Classical, in its own storage: a unit
//      quaternion and a translation (in 2D the cosine and the sine of the angle and a
//      translation). By hand from the versor's numbers: what one would write for a unit
//      dual quaternion -- the same numbers as the library gets, but a versor that is not
//      a unit one gives a wrong result, where the library scales by its square.
//
// Every form is compared with the two products of the sandwich before it is timed; a
// difference ends in exit 1. Each number is the median over 21 trials taken in turn, in
// ns per object for the classical form and as a multiple of it for the others; "again"
// is the classical form a second time: the noise. 1024 objects, so that in and out stay
// in the first-level cache. Run it on a quiet machine, some 2 s. On demand only
// (EXCLUDE_FROM_ALL):
//
//     cmake --build build --target ga_bench_transformations
//     ./build/ga_test/ga_bench_transformations
/////////////////////////////////////////////////////////////////////////////////////////

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

#include <algorithm>   // std::sort, std::max
#include <chrono>      // std::chrono::steady_clock
#include <cmath>       // std::sqrt
#include <cstddef>     // std::size_t
#include <cstdint>     // std::uint64_t
#include <cstdlib>     // EXIT_FAILURE
#include <functional>  // std::function
#include <span>        // std::span
#include <string>      // std::string
#include <type_traits> // std::is_same_v
#include <vector>      // std::vector

#include <fmt/format.h>

#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#endif

// A timed loop is a function of its own: inside the measuring code a compiler inlines
// more than it does at a user's call. What runs once per object is a function object that
// is forced inline, since MSVC forces no lambda inline.
#if defined(_MSC_VER) && !defined(__clang__)
#define BENCH_NOINLINE __declspec(noinline)
#define BENCH_INLINE __forceinline
#else
#define BENCH_NOINLINE [[gnu::noinline]]
#define BENCH_INLINE [[gnu::always_inline]] inline
#endif

using namespace hd::ga;
namespace ega = hd::ga::ega;
namespace pga = hd::ga::pga;

namespace {

using std::size_t;
constexpr size_t n_obj = 1024;
constexpr int n_trials = 21;
constexpr int n_passes = 100;

// a portable generator: draws in [-1, 1)
struct lcg {
    std::uint64_t s;
    double next()
    {
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        return double(s >> 11) * (2.0 / 9007199254740992.0) - 1.0;
    }
};

// the memory behind p counts as read and written here
void keep(void const* p)
{
#if defined(_MSC_VER) && !defined(__clang__)
    static void const* volatile sink;
    sink = p;
    _ReadWriteBarrier();
#else
    asm volatile("" : : "r"(p) : "memory");
#endif
}

/////////////////////////////////////////////////////////////////////////////////////////
// the classical forms, every component one expression: clang fuses a * b + c only within
// one expression
/////////////////////////////////////////////////////////////////////////////////////////
struct angle2d { // the cosine and the sine of the angle: the rotation matrix's numbers
    double c, s;
};
struct pose2d {
    double c, s, tx, ty;
};
struct matrix3d {
    double r[9];
};
struct pose3d {
    double r[9], t[3];
};
struct quaternion {
    double w, x, y, z;
};
struct quaternion_pose {
    double w, x, y, z, t[3];
};

template <typename A> // matrix3d, pose3d
BENCH_INLINE auto turn(A const& a, double x, double y, double z, double& X, double& Y,
                       double& Z) -> decltype(void(a.r))
{
    X = a.r[0] * x + a.r[1] * y + a.r[2] * z;
    Y = a.r[3] * x + a.r[4] * y + a.r[5] * z;
    Z = a.r[6] * x + a.r[7] * y + a.r[8] * z;
}
template <typename A> // quaternion, quaternion_pose
BENCH_INLINE auto turn(A const& q, double x, double y, double z, double& X, double& Y,
                       double& Z) -> decltype(void(q.w))
{
    double const a = 2.0 * (q.y * z - q.z * y);
    double const b = 2.0 * (q.z * x - q.x * z);
    double const c = 2.0 * (q.x * y - q.y * x);
    X = x + q.w * a + q.y * c - q.z * b;
    Y = y + q.w * b + q.z * a - q.x * c;
    Z = z + q.w * c + q.x * b - q.y * a;
}

struct classical {
    BENCH_INLINE vec2d operator()(vec2d const& v, angle2d const& a) const
    {
        return {a.c * v.x - a.s * v.y, a.s * v.x + a.c * v.y};
    }
    template <typename A> BENCH_INLINE vec3d operator()(vec3d const& v, A const& a) const
    {
        double x, y, z;
        turn(a, v.x, v.y, v.z, x, y, z);
        return {x, y, z};
    }
    template <typename A>
    BENCH_INLINE bivec3d operator()(bivec3d const& B, A const& a) const
    {
        double x, y, z;
        turn(a, B.x, B.y, B.z, x, y, z);
        return {x, y, z};
    }
    BENCH_INLINE vec2dp operator()(vec2dp const& p, pose2d const& a) const
    {
        return {a.c * p.x - a.s * p.y + a.tx * p.z, a.s * p.x + a.c * p.y + a.ty * p.z,
                p.z};
    }
    BENCH_INLINE bivec2dp operator()(bivec2dp const& l, pose2d const& a) const
    {
        double const x = a.c * l.x - a.s * l.y, y = a.s * l.x + a.c * l.y;
        return {x, y, l.z + a.tx * y - a.ty * x};
    }
    template <typename A>
    BENCH_INLINE vec3dp operator()(vec3dp const& p, A const& a) const
    {
        double x, y, z;
        turn(a, p.x, p.y, p.z, x, y, z);
        return {x + a.t[0] * p.w, y + a.t[1] * p.w, z + a.t[2] * p.w, p.w};
    }
    template <typename A>
    BENCH_INLINE bivec3dp operator()(bivec3dp const& l, A const& a) const
    {
        double dx, dy, dz, mx, my, mz;
        turn(a, l.vx, l.vy, l.vz, dx, dy, dz);
        turn(a, l.mx, l.my, l.mz, mx, my, mz);
        return {dx,
                dy,
                dz,
                mx + a.t[1] * dz - a.t[2] * dy,
                my + a.t[2] * dx - a.t[0] * dz,
                mz + a.t[0] * dy - a.t[1] * dx};
    }
    template <typename A>
    BENCH_INLINE trivec3dp operator()(trivec3dp const& p, A const& a) const
    {
        double x, y, z;
        turn(a, p.x, p.y, p.z, x, y, z);
        return {x, y, z, p.w - (x * a.t[0] + y * a.t[1] + z * a.t[2])};
    }
};

// by hand from a unit versor's own numbers: no factor for its weight anywhere
struct by_hand {
    BENCH_INLINE vec2d operator()(vec2d const& v, mvec2d_e const& R) const
    {
        double const s2 = R.c1 + R.c1, k = 1.0 - s2 * R.c1, h = s2 * R.c0;
        return {k * v.x + h * v.y, k * v.y - h * v.x};
    }
    template <typename X> BENCH_INLINE X operator()(X const& v, mvec3d_e const& R) const
    {
        return classical{}(v, quaternion{R.c0, -R.c1, -R.c2, -R.c3});
    }
    BENCH_INLINE vec2dp operator()(vec2dp const& p, mvec2dp_u const& M) const
    {
        double const vx = M.c1 * p.z - M.c2 * p.y, vy = M.c2 * p.x - M.c0 * p.z;
        return {p.x + 2.0 * (M.c3 * vx - M.c2 * vy), p.y + 2.0 * (M.c3 * vy + M.c2 * vx),
                p.z};
    }
    BENCH_INLINE bivec2dp operator()(bivec2dp const& l, mvec2dp_u const& M) const
    {
        double const kx = -M.c2 * l.y, ky = M.c2 * l.x, kz = M.c0 * l.x + M.c1 * l.y;
        return {l.x + 2.0 * (M.c3 * kx - M.c2 * ky), l.y + 2.0 * (M.c3 * ky + M.c2 * kx),
                l.z + 2.0 * (M.c3 * kz + M.c0 * kx + M.c1 * ky)};
    }
    BENCH_INLINE vec3dp operator()(vec3dp const& p, mvec3dp_e const& M) const
    {
        double const vx = M.c1, vy = M.c2, vz = M.c3, c = M.c7, s = M.c0 * p.w;
        double const ax = vy * p.z - vz * p.y + M.c4 * p.w;
        double const ay = vz * p.x - vx * p.z + M.c5 * p.w;
        double const az = vx * p.y - vy * p.x + M.c6 * p.w;
        return {p.x + 2.0 * (c * ax + vy * az - vz * ay - s * vx),
                p.y + 2.0 * (c * ay + vz * ax - vx * az - s * vy),
                p.z + 2.0 * (c * az + vx * ay - vy * ax - s * vz), p.w};
    }
    BENCH_INLINE bivec3dp operator()(bivec3dp const& l, mvec3dp_e const& M) const
    {
        double const vx = M.c1, vy = M.c2, vz = M.c3, mx = M.c4, my = M.c5, mz = M.c6;
        double const c = M.c7, s = M.c0;
        double const ax = vy * l.vz - vz * l.vy;
        double const ay = vz * l.vx - vx * l.vz;
        double const az = vx * l.vy - vy * l.vx;
        double const bx = vy * l.mz - vz * l.my + my * l.vz - mz * l.vy;
        double const by = vz * l.mx - vx * l.mz + mz * l.vx - mx * l.vz;
        double const bz = vx * l.my - vy * l.mx + mx * l.vy - my * l.vx;
        return {l.vx + 2.0 * (c * ax + vy * az - vz * ay),
                l.vy + 2.0 * (c * ay + vz * ax - vx * az),
                l.vz + 2.0 * (c * az + vx * ay - vy * ax),
                l.mx + 2.0 * (c * bx + s * ax + vy * bz - vz * by + my * az - mz * ay),
                l.my + 2.0 * (c * by + s * ay + vz * bx - vx * bz + mz * ax - mx * az),
                l.mz + 2.0 * (c * bz + s * az + vx * by - vy * bx + mx * ay - my * ax)};
    }
    BENCH_INLINE trivec3dp operator()(trivec3dp const& p, mvec3dp_e const& M) const
    {
        double const vx = M.c1, vy = M.c2, vz = M.c3, c = M.c7;
        double const ax = vy * p.z - vz * p.y;
        double const ay = vz * p.x - vx * p.z;
        double const az = vx * p.y - vy * p.x;
        return {p.x + 2.0 * (c * ax + vy * az - vz * ay),
                p.y + 2.0 * (c * ay + vz * ax - vx * az),
                p.z + 2.0 * (c * az + vx * ay - vy * ax),
                p.w + 2.0 * (M.c0 * (vx * p.x + vy * p.y + vz * p.z) -
                             c * (M.c4 * p.x + M.c5 * p.y + M.c6 * p.z) -
                             (M.c4 * ax + M.c5 * ay + M.c6 * az))};
    }
};

/////////////////////////////////////////////////////////////////////////////////////////
// the library
/////////////////////////////////////////////////////////////////////////////////////////
struct moved {
    template <typename X> BENCH_INLINE X operator()(X const& x, mvec2d_e const& R) const
    {
        return ega::rotate(x, R);
    }
    template <typename X> BENCH_INLINE X operator()(X const& x, mvec3d_e const& R) const
    {
        return ega::rotate(x, R);
    }
    template <typename X> BENCH_INLINE X operator()(X const& x, mvec2dp_u const& M) const
    {
        return pga::move2dp(x, M);
    }
    template <typename X> BENCH_INLINE X operator()(X const& x, mvec3dp_e const& M) const
    {
        return pga::move3dp(x, M);
    }
};
template <typename X, typename V>
std::vector<X> new_vector(std::vector<X> const& x, V const& M)
{
    if constexpr (std::is_same_v<V, mvec2dp_u>) return pga::move2dp(x, M);
    else if constexpr (std::is_same_v<V, mvec3dp_e>) return pga::move3dp(x, M);
    else return ega::rotate(x, M);
}

// the overload that writes into existing memory, where the library has it
template <typename X, typename V>
constexpr bool has_into = requires(std::span<X const> in, V const& M, std::span<X> out) {
    pga::move3dp(in, M, out);
} || requires(std::span<X const> in, V const& M, std::span<X> out) {
    pga::move2dp(in, M, out);
} || requires(std::span<X const> in, V const& M, std::span<X> out) {
    ega::rotate(in, M, out);
};
template <typename X, typename V>
void into(std::vector<X> const& x, V const& M, std::vector<X>& out)
{
    if constexpr (std::is_same_v<V, mvec2dp_u>) pga::move2dp(x, M, out);
    else if constexpr (std::is_same_v<V, mvec3dp_e>) pga::move3dp(x, M, out);
    else ega::rotate(x, M, out);
}

// the sandwich itself, what every form is compared with: the two products, in EGA the
// geometric product with the reverse, in PGA the regressive one with its own reverse
template <typename X, typename V> auto two_products(X const& x, V const& M)
{
    if constexpr (std::is_same_v<V, mvec2d_e> || std::is_same_v<V, mvec3d_e>) {
        using namespace hd::ga::ega;
        return M * x * rev(M);
    }
    else {
        using namespace hd::ga::pga;
        return rgpr(rgpr(M, x), rrev(M));
    }
}
vec2d sandwich(vec2d const& x, mvec2d_e const& R) { return vec2d(two_products(x, R)); }
template <typename V> vec3d sandwich(vec3d const& x, V const& M)
{
    return vec3d(gr1(two_products(x, M)));
}
template <typename V> bivec3d sandwich(bivec3d const& x, V const& M)
{
    return bivec3d(gr2(two_products(x, M)));
}
template <typename V> vec2dp sandwich(vec2dp const& x, V const& M)
{
    return vec2dp(gr1(two_products(x, M)));
}
template <typename V> bivec2dp sandwich(bivec2dp const& x, V const& M)
{
    return bivec2dp(gr2(two_products(x, M)));
}
template <typename V> vec3dp sandwich(vec3dp const& x, V const& M)
{
    return vec3dp(gr1(two_products(x, M)));
}
template <typename V> bivec3dp sandwich(bivec3dp const& x, V const& M)
{
    return bivec3dp(gr2(two_products(x, M)));
}
template <typename V> trivec3dp sandwich(trivec3dp const& x, V const& M)
{
    return trivec3dp(gr3(two_products(x, M)));
}

/////////////////////////////////////////////////////////////////////////////////////////
// the timed loops and their medians
/////////////////////////////////////////////////////////////////////////////////////////
template <typename F, typename X, typename A>
BENCH_NOINLINE void one_for_all(A const& a_in, X const* in, X* out, size_t n)
{
    A const a = a_in;
    for (size_t k = 0; k < n; ++k)
        out[k] = F{}(in[k], a);
}
template <typename F, typename X, typename A>
BENCH_NOINLINE void one_for_each(A const* a, X const* in, X* out, size_t n)
{
    for (size_t k = 0; k < n; ++k)
        out[k] = F{}(in[k], a[k]);
}

struct arm {
    std::string name;
    std::function<void()> f;
    std::vector<double> ns{};
};

void time_in_turn(std::string const& object, std::vector<arm>& arms)
{
    using clk = std::chrono::steady_clock;
    for (int t = 0; t < n_trials; ++t) {
        for (arm& a : arms) {
            auto const t0 = clk::now();
            for (int p = 0; p < n_passes; ++p)
                a.f();
            a.ns.push_back(
                std::chrono::duration<double, std::nano>(clk::now() - t0).count() /
                (double(n_passes) * double(n_obj)));
        }
    }
    for (arm& a : arms)
        std::sort(a.ns.begin(), a.ns.end());
    double const base = arms[0].ns[n_trials / 2];
    fmt::print("{:<15} {:5.2f} ns", object, base);
    for (size_t k = 1; k < arms.size(); ++k)
        fmt::print(" | {} {:4.2f}", arms[k].name, arms[k].ns[n_trials / 2] / base);
    fmt::print("\n");
}

double largest_difference = 0.0;

template <typename X> void compare(X const& got, X const& want)
{
    largest_difference = std::max(
        largest_difference, std::sqrt(double(hd::ga::detail::coeff_sq(X(got - want)))));
}

template <typename X, typename Draw, typename V, typename Prepare, typename Compact>
void measure(std::string const& object, bool own, Draw draw,
             std::vector<V> const& versors, Prepare prepare, Compact compact)
{
    std::vector<X> in(n_obj), out(n_obj);
    for (X& x : in)
        x = draw();
    V const& V0 = versors[0];
    auto const prepared = prepare(V0);
    std::vector<decltype(compact(V0))> compacts;
    for (V const& M : versors)
        compacts.push_back(compact(M));

    std::vector<X> const all = new_vector(in, V0);
    if constexpr (has_into<X, V>) into(in, V0, out);
    for (size_t k = 0; k < n_obj; ++k) {
        X const want = sandwich(in[k], versors[k]), want0 = sandwich(in[k], V0);
        compare(classical{}(in[k], prepared), want0);
        compare(classical{}(in[k], compacts[k]), want);
        compare(by_hand{}(in[k], versors[k]), want);
        compare(moved{}(in[k], versors[k]), want);
        compare(all[k], want0);
        if constexpr (has_into<X, V>) compare(out[k], want0);
    }

    std::vector<arm> arms;
    auto const shared = [&]<typename F, typename A>(char const* name, F, A const& a) {
        arms.push_back({name, [&in, &out, &a] {
                            one_for_all<F>(a, in.data(), out.data(), n_obj);
                            keep(out.data());
                        }});
    };
    auto const each = [&]<typename F, typename A>(char const* name, F, A const& a) {
        arms.push_back({name, [&in, &out, &a] {
                            one_for_each<F>(a.data(), in.data(), out.data(), n_obj);
                            keep(out.data());
                        }});
    };
    if (own) {
        each("classical", classical{}, compacts);
        each("again", classical{}, compacts);
        each("by hand from the versor", by_hand{}, versors);
        each("rotate / move*", moved{}, versors);
    }
    else {
        shared("matrix", classical{}, prepared);
        shared("again", classical{}, prepared);
        shared("rotate / move*", moved{}, V0);
        arms.push_back({"new std::vector", [&] {
                            auto const r = new_vector(in, V0);
                            keep(r.data());
                        }});
        if constexpr (has_into<X, V>) {
            arms.push_back({"into memory", [&] {
                                into(in, V0, out);
                                keep(out.data());
                            }});
        }
    }
    time_in_turn(object, arms);
}

// the compiler and whether it optimizes: unoptimized, the numbers say nothing about the
// forms. GCC and clang tell it by a macro; MSVC tells only a debug runtime
bool print_build()
{
#if defined(__clang__)
    fmt::print("clang {}.{}", __clang_major__, __clang_minor__);
#elif defined(__GNUC__)
    fmt::print("GCC {}.{}", __GNUC__, __GNUC_MINOR__);
#elif defined(_MSC_VER)
    fmt::print("MSVC {}", _MSC_FULL_VER);
#endif
#if (defined(__GNUC__) && !defined(__OPTIMIZE__)) || defined(_DEBUG) || !defined(NDEBUG)
    fmt::print(", NOT OPTIMIZED: build it with -O3 -DNDEBUG (MSVC: /O2 /DNDEBUG)\n");
    return false;
#else
    fmt::print(", optimized\n\n");
    return true;
#endif
}

} // namespace

int main()
{
    if (!print_build()) return EXIT_FAILURE;
    lcg gen{7};
    auto const r = [&] { return gen.next(); };

    std::vector<mvec2d_e> R2;
    std::vector<mvec3d_e> R3;
    std::vector<mvec2dp_u> M2;
    std::vector<mvec3dp_e> M3;
    for (size_t k = 0; k < n_obj; ++k) {
        R2.push_back(ega::get_rotor(ega::I_2d, 3.0 * r()));
        double const a = r(), b = r(), c = r(), d = r(), e = r(), f = r();
        R3.push_back(ega::exp(bivec3d{a, b, c}));
        M2.push_back(pga::rexp(vec2dp{a, b, c}));
        M3.push_back(pga::rexp(bivec3dp{a, b, c, d, e, f}));
    }
    // the classical data of a versor, read off the images of the basis
    auto const angle = [](mvec2d_e const& R) {
        vec2d const f = ega::rotate(vec2d{1.0, 0.0}, R);
        return angle2d{f.x, f.y};
    };
    auto const matrix = [](mvec3d_e const& R) {
        vec3d const f = ega::rotate(vec3d{1.0, 0.0, 0.0}, R),
                    g = ega::rotate(vec3d{0.0, 1.0, 0.0}, R),
                    h = ega::rotate(vec3d{0.0, 0.0, 1.0}, R);
        return matrix3d{{f.x, g.x, h.x, f.y, g.y, h.y, f.z, g.z, h.z}};
    };
    auto const quat = [](mvec3d_e const& R) {
        return quaternion{R.c0, -R.c1, -R.c2, -R.c3};
    };
    auto const plane_pose = [](mvec2dp_u const& M) {
        vec2dp const f = pga::move2dp(vec2dp{1.0, 0.0, 0.0}, M),
                     o = pga::move2dp(vec2dp{0.0, 0.0, 1.0}, M);
        return pose2d{f.x, f.y, o.x, o.y};
    };
    auto const pose = [](mvec3dp_e const& M) {
        auto const T = pga::motion_matrix(M);
        return pose3d{{T[0][0], T[0][1], T[0][2], T[1][0], T[1][1], T[1][2], T[2][0],
                       T[2][1], T[2][2]},
                      {T[0][3], T[1][3], T[2][3]}};
    };
    auto const quat_pose = [&](mvec3dp_e const& M) {
        pose3d const a = pose(M);
        return quaternion_pose{M.c7, M.c1, M.c2, M.c3, {a.t[0], a.t[1], a.t[2]}};
    };

    for (bool const own : {false, true}) {
        fmt::print("{}\n", own ? "\nB  a versor of its own for each object"
                               : "A  one versor for many objects");
        measure<vec2d>(
            "EGA2D vector", own, [&] { return vec2d{r(), r()}; }, R2, angle, angle);
        measure<vec3d>(
            "EGA3D vector", own, [&] { return vec3d{r(), r(), r()}; }, R3, matrix, quat);
        measure<bivec3d>(
            "EGA3D bivector", own, [&] { return bivec3d{r(), r(), r()}; }, R3, matrix,
            quat);
        measure<vec2dp>(
            "PGA2DP point", own, [&] { return vec2dp{r(), r(), 1.0}; }, M2, plane_pose,
            plane_pose);
        measure<bivec2dp>(
            "PGA2DP line", own, [&] { return bivec2dp{r(), r(), r()}; }, M2, plane_pose,
            plane_pose);
        measure<vec3dp>(
            "PGA3DP point", own, [&] { return vec3dp{r(), r(), r(), 1.0}; }, M3, pose,
            quat_pose);
        measure<bivec3dp>(
            "PGA3DP line", own, [&] { return bivec3dp{r(), r(), r(), r(), r(), r()}; },
            M3, pose, quat_pose);
        measure<trivec3dp>(
            "PGA3DP plane", own, [&] { return trivec3dp{r(), r(), r(), r()}; }, M3, pose,
            quat_pose);
    }
    bool const ok = largest_difference < 1.0e-13;
    fmt::print("\nlargest difference from the two products: {:.1e}, {}\n",
               largest_difference, ok ? "ok" : "TOO LARGE");
    return ok ? 0 : EXIT_FAILURE;
}
