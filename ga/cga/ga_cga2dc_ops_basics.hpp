#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "../detail/ga_foundation.hpp"     // ga library headers and infrastructure
#include "../detail/type_t/ga_mvec2dc.hpp" // cga2dc multivectors incl. even/uneven
#include "../detail/type_t/ga_type2dc.hpp" // cga2dc concrete types

#include "../detail/ga_error_handling.hpp" // unitize() zero-division checks

/////////////////////////////////////////////////////////////////////////////////////////
// provides cga2dc basic operations:
//
// - gr_inv()                      -> grade involution
// - rev()                         -> reversion
// - rrev()                        -> regressive reversion
// - conj()                        -> Clifford conjugation
// - cconj()                       -> conformal conjugate (round part kept,
//                                    flat part negated)
//
// - r_cmpl()                      -> right complement (non-metric)
// - l_cmpl()                      -> left complement (non-metric)
//
// - r_dual()                      -> right metric dual
// - l_dual()                      -> left metric dual
// - r_antidual()                  -> right metric antidual
// - l_antidual()                  -> left metric antidual
// - r_undual(), l_undual()        -> inverses of r_dual / l_dual
//
// - round_bulk(),                 -> the four-part bulk/weight split
//   round_weight(),
//   flat_bulk(), flat_weight()
//
// - round_bulk_nrm{,_sq}(),       -> the four part norms
//   round_weight_nrm{,_sq}(),
//   flat_bulk_nrm{,_sq}(),
//   flat_weight_nrm{,_sq}()
//
// - center_nrm{,_sq}()            -> weighted distance origin <-> center
// - is_flat(), is_round()         -> which object kind a grade carries (flat =
//                                    contains the point at infinity e4)
// - is_degenerate()               -> has the object no round weight, hence no
//                                    centre and no radius? (independent of
//                                    flat/round: a concentric meet is round)
// - unitize()                     -> scale so the round weight norm equals one
/////////////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// the antidot square rdot(u, u), which is radius_nrm_sq(u) = r^2 w^2, signed, written
// out: is_flat() and is_degenerate() need it below the layer that has the products
template <typename T> constexpr T antidot_sq(BiVec2dc<T> const& B)
{
    return T(-2.0) * (B.vx * B.mx + B.vy * B.my) - B.vz * B.vz + B.mz * B.mz;
}
template <typename T> constexpr T antidot_sq(TriVec2dc<T> const& t)
{
    return t.x * t.x + t.y * t.y - T(2.0) * t.z * t.w;
}

} // namespace hd::ga::detail

namespace hd::ga::cga {

////////////////////////////////////////////////////////////////////////////////
// grade inversion operation: reverse the sign of odd blades
// gr_inv(A_r) = (-1)^r A_r
// pattern for r = 0, 1, 2, 3, ...: + - + - + - ...
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> gr_inv(Scalar2dc<T> s)
{
    // grade 0: no sign change
    return s;
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> gr_inv(Vec2dc<T> const& v)
{
    // grade 1: sign reversal
    return -v;
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> gr_inv(BiVec2dc<T> const& B)
{
    // grade 2: no sign change
    return B;
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> gr_inv(TriVec2dc<T> const& t)
{
    // grade 3: sign reversal
    return -t;
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> gr_inv(PScalar2dc<T> ps)
{
    // grade 4: no sign change
    return ps;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> gr_inv(MVec2dc_E<T> const& M)
{
    // grade 0, 2, and 4: no sign change
    return M;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> gr_inv(MVec2dc_U<T> const& M)
{
    // grade 1 and 3: sign reversal
    return -M;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> gr_inv(MVec2dc<T> const& M)
{
    // grade 0, 2, and 4: no sign change
    // grade 1 and 3: sign reversal
    return MVec2dc<T>(gr_inv(gr0(M)), gr_inv(gr1(M)), gr_inv(gr2(M)), gr_inv(gr3(M)),
                      gr_inv(gr4(M)));
}


////////////////////////////////////////////////////////////////////////////////
// reversion operation: reverses the factors in a blade
// rev(A_r) = (-1)^(r*(r-1)/2) A_r
// pattern for r = 0, 1, 2, 3, ...: + + - - + + - - ...
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> rev(Scalar2dc<T> s)
{
    // grade 0: no sign change
    return s;
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> rev(Vec2dc<T> const& v)
{
    // grade 1: no sign change
    return v;
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> rev(BiVec2dc<T> const& B)
{
    // grade 2: sign reversal
    return -B;
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> rev(TriVec2dc<T> const& t)
{
    // grade 3: sign reversal
    return -t;
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> rev(PScalar2dc<T> ps)
{
    // grade 4: no sign change
    return ps;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> rev(MVec2dc_E<T> const& M)
{
    // grade 0, 4: no sign change
    // grade 2: sign change
    return MVec2dc_E<T>(rev(gr0(M)), rev(gr2(M)), rev(gr4(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> rev(MVec2dc_U<T> const& M)
{
    // grade 1: no sign change
    // grade 3: sign change
    return MVec2dc_U<T>(rev(gr1(M)), rev(gr3(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> rev(MVec2dc<T> const& M)
{
    // grade 0: no sign change
    // grade 1: no sign change
    // grade 2: sign change
    // grade 3: sign change
    // grade 4: no sign change
    return MVec2dc<T>(rev(gr0(M)), rev(gr1(M)), rev(gr2(M)), rev(gr3(M)), rev(gr4(M)));
}


////////////////////////////////////////////////////////////////////////////////
// regressive reversion operation: reverse of complement + backtrafo
// rrev(A_r) = l_cmpl((-1)^(r*(r-1)/2) r_cmpl(A_r)) = (-1)^((n-r)*((n-r)-1)/2) A_r
// pattern for n=4, r = 0, 1, 2, 3, ...: + - - + + - - ...
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> rrev(Scalar2dc<T> s)
{
    // grade 0: no sign change
    return s;
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> rrev(Vec2dc<T> const& v)
{
    // grade 1: sign reversal
    return -v;
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> rrev(BiVec2dc<T> const& B)
{
    // grade 2: sign reversal
    return -B;
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> rrev(TriVec2dc<T> const& t)
{
    // grade 3: no sign change
    return t;
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> rrev(PScalar2dc<T> ps)
{
    // grade 4: no sign change
    return ps;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> rrev(MVec2dc_E<T> const& M)
{
    // grade 0, 4: no sign change
    // grade 2: sign reversal
    return MVec2dc_E<T>(rrev(gr0(M)), rrev(gr2(M)), rrev(gr4(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> rrev(MVec2dc_U<T> const& M)
{
    // grade 1: sign reversal
    // grade 3: no sign change
    return MVec2dc_U<T>(rrev(gr1(M)), rrev(gr3(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> rrev(MVec2dc<T> const& M)
{
    // grade 0: no sign change
    // grade 1: sign reversal
    // grade 2: sign reversal
    // grade 3: no sign change
    // grade 4: no sign change
    return MVec2dc<T>(rrev(gr0(M)), rrev(gr1(M)), rrev(gr2(M)), rrev(gr3(M)),
                      rrev(gr4(M)));
}


////////////////////////////////////////////////////////////////////////////////
// Clifford conjugation (identical sign pattern to regressive reverse for cga2dc):
// conj(A_r) = (-1)^(r*(r+1)/2) A_r
// pattern for r = 0, 1, 2, 3, ...: + - - + + - - + + ...
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> conj(Scalar2dc<T> s)
{
    // grade 0: no sign change
    return s;
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> conj(Vec2dc<T> const& v)
{
    // grade 1: sign reversal
    return -v;
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> conj(BiVec2dc<T> const& B)
{
    // grade 2: sign reversal
    return -B;
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> conj(TriVec2dc<T> const& t)
{
    // grade 3: no sign change
    return t;
}

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> conj(PScalar2dc<T> ps)
{
    // grade 4: no sign change
    return ps;
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> conj(MVec2dc_E<T> const& M)
{
    // grade 0, 4: no sign change
    // grade 2: sign change
    return MVec2dc_E<T>(conj(gr0(M)), conj(gr2(M)), conj(gr4(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> conj(MVec2dc_U<T> const& M)
{
    // grade 1: sign reversal
    // grade 3: no sign change
    return MVec2dc_U<T>(conj(gr1(M)), conj(gr3(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> conj(MVec2dc<T> const& M)
{
    // grade 0: no sign change
    // grade 1: sign reversal
    // grade 2: sign reversal
    // grade 3: no sign change
    // grade 4: no sign change
    return MVec2dc<T>(conj(gr0(M)), conj(gr1(M)), conj(gr2(M)), conj(gr3(M)),
                      conj(gr4(M)));
}
////////////////////////////////////////////////////////////////////////////////
// conformal conjugate: keep the round part, negate the flat part (i.e. negate
// every component carrying a factor of the infinity dimension e4)
//
//     cconj(u) = round_bulk(u) + round_weight(u) - flat_bulk(u) - flat_weight(u)
//
// An involution. The conjugate of a round object has its center REFLECTED
// through the origin at the same distance and its radius adjusted such that
// for a unitized u
//
//     dot(u, cconj(u)) = squared distance origin <-> center
//
// which is the alternate form of the center norm. (Note: distinct from the
// Clifford conjugation conj() above, which is a grade involution.)
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> cconj(Vec2dc<T> const& v)
{
    return Vec2dc<T>(v.x, v.y, v.z, -v.w);
}
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> cconj(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.vx, B.vy, B.vz, -B.mx, -B.my, -B.mz);
}
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> cconj(TriVec2dc<T> const& t)
{
    return TriVec2dc<T>(-t.x, -t.y, -t.z, t.w);
}


////////////////////////////////////////////////////////////////////////////////
// complement operations (non-metric)
//
// The complement fills a blade up to the pseudoscalar of the space:
//
//     l_cmpl(u) ^ u = I_2dc        u ^ r_cmpl(u) = I_2dc
//
// For the even-dimensional cga2dc the left and right complement differ at the
// odd grades (as for ega2d, pga3dp, sta4ds).
////////////////////////////////////////////////////////////////////////////////

// cga2dc l_cmpl :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> l_cmpl(Scalar2dc<T> s)
{
    return PScalar2dc<T>(T(s));
}

// cga2dc l_cmpl :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> l_cmpl(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(-v.y, v.x, -v.z, -v.w);
}

// cga2dc l_cmpl :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> l_cmpl(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.my, -B.mx, B.mz, -B.vy, B.vx, B.vz);
}

// cga2dc l_cmpl :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> l_cmpl(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(-t.y, t.x, t.z, t.w);
}

// cga2dc l_cmpl :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> l_cmpl(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(T(ps));
}

// cga2dc l_cmpl :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> l_cmpl(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(l_cmpl(gr4(M)), l_cmpl(gr2(M)), l_cmpl(gr0(M)));
}

// cga2dc l_cmpl :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> l_cmpl(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(l_cmpl(gr3(M)), l_cmpl(gr1(M)));
}

// cga2dc l_cmpl :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> l_cmpl(MVec2dc<T> const& M)
{
    return MVec2dc<T>(l_cmpl(gr4(M)), l_cmpl(gr3(M)), l_cmpl(gr2(M)), l_cmpl(gr1(M)),
                      l_cmpl(gr0(M)));
}

// cga2dc r_cmpl :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> r_cmpl(Scalar2dc<T> s)
{
    return PScalar2dc<T>(T(s));
}

// cga2dc r_cmpl :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> r_cmpl(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(v.y, -v.x, v.z, v.w);
}

// cga2dc r_cmpl :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> r_cmpl(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.my, -B.mx, B.mz, -B.vy, B.vx, B.vz);
}

// cga2dc r_cmpl :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> r_cmpl(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(t.y, -t.x, -t.z, -t.w);
}

// cga2dc r_cmpl :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> r_cmpl(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(T(ps));
}

// cga2dc r_cmpl :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> r_cmpl(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(r_cmpl(gr4(M)), r_cmpl(gr2(M)), r_cmpl(gr0(M)));
}

// cga2dc r_cmpl :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> r_cmpl(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(r_cmpl(gr3(M)), r_cmpl(gr1(M)));
}

// cga2dc r_cmpl :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> r_cmpl(MVec2dc<T> const& M)
{
    return MVec2dc<T>(r_cmpl(gr4(M)), r_cmpl(gr3(M)), r_cmpl(gr2(M)), r_cmpl(gr1(M)),
                      r_cmpl(gr0(M)));
}
////////////////////////////////////////////////////////////////////////////////
// duals (= complement of the metric image: dual(a) = cmpl(G a))
//
// The cga2dc metric is non-degenerate, so there is no bulk/weight dual split
// (as needed for the degenerate pga metrics): the extended metric G is a
// signed permutation that pairs every projective (w-bearing) blade with a
// round (u-bearing) partner blade, and the duals stay single-term:
//
//     l_dual(a) = l_cmpl(G a)        r_dual(a) = r_cmpl(G a)
//
////////////////////////////////////////////////////////////////////////////////

// cga2dc l_dual :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> l_dual(Scalar2dc<T> s)
{
    return PScalar2dc<T>(T(s));
}

// cga2dc l_dual :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> l_dual(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(-v.y, v.x, v.w, v.z);
}

// cga2dc l_dual :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> l_dual(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.vy, -B.vx, -B.mz, -B.my, B.mx, B.vz);
}

// cga2dc l_dual :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> l_dual(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(t.y, -t.x, t.w, t.z);
}

// cga2dc l_dual :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> l_dual(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(-T(ps));
}

// cga2dc l_dual :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> l_dual(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(l_dual(gr4(M)), l_dual(gr2(M)), l_dual(gr0(M)));
}

// cga2dc l_dual :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> l_dual(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(l_dual(gr3(M)), l_dual(gr1(M)));
}

// cga2dc l_dual :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> l_dual(MVec2dc<T> const& M)
{
    return MVec2dc<T>(l_dual(gr4(M)), l_dual(gr3(M)), l_dual(gr2(M)), l_dual(gr1(M)),
                      l_dual(gr0(M)));
}

// cga2dc r_dual :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> r_dual(Scalar2dc<T> s)
{
    return PScalar2dc<T>(T(s));
}

// cga2dc r_dual :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> r_dual(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(v.y, -v.x, -v.w, -v.z);
}

// cga2dc r_dual :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> r_dual(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.vy, -B.vx, -B.mz, -B.my, B.mx, B.vz);
}

// cga2dc r_dual :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> r_dual(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(-t.y, t.x, -t.w, -t.z);
}

// cga2dc r_dual :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> r_dual(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(-T(ps));
}

// cga2dc r_dual :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> r_dual(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(r_dual(gr4(M)), r_dual(gr2(M)), r_dual(gr0(M)));
}

// cga2dc r_dual :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> r_dual(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(r_dual(gr3(M)), r_dual(gr1(M)));
}

// cga2dc r_dual :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> r_dual(MVec2dc<T> const& M)
{
    return MVec2dc<T>(r_dual(gr4(M)), r_dual(gr3(M)), r_dual(gr2(M)), r_dual(gr1(M)),
                      r_dual(gr0(M)));
}
////////////////////////////////////////////////////////////////////////////////
// antiduals (= complement of the anti-metric image: antidual(a) = cmpl(AG a))
//
// The antidual uses the metric anti-exomorphism AG (the extended metric built
// w.r.t. the antiwedge product). For cga2dc the anti-exomorphism equals -G
// (verified at rule-generation time), so the antidual is the negated dual:
//
//     l_antidual(a) = -l_dual(a)     r_antidual(a) = -r_dual(a)
//
////////////////////////////////////////////////////////////////////////////////

// cga2dc l_antidual :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> l_antidual(Scalar2dc<T> s)
{
    return PScalar2dc<T>(-T(s));
}

// cga2dc l_antidual :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> l_antidual(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(v.y, -v.x, -v.w, -v.z);
}

// cga2dc l_antidual :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> l_antidual(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(-B.vy, B.vx, B.mz, B.my, -B.mx, -B.vz);
}

// cga2dc l_antidual :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> l_antidual(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(-t.y, t.x, -t.w, -t.z);
}

// cga2dc l_antidual :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> l_antidual(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(T(ps));
}

// cga2dc l_antidual :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> l_antidual(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(l_antidual(gr4(M)), l_antidual(gr2(M)), l_antidual(gr0(M)));
}

// cga2dc l_antidual :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> l_antidual(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(l_antidual(gr3(M)), l_antidual(gr1(M)));
}

// cga2dc l_antidual :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> l_antidual(MVec2dc<T> const& M)
{
    return MVec2dc<T>(l_antidual(gr4(M)), l_antidual(gr3(M)), l_antidual(gr2(M)),
                      l_antidual(gr1(M)), l_antidual(gr0(M)));
}

// cga2dc r_antidual :: s -> ps
template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> r_antidual(Scalar2dc<T> s)
{
    return PScalar2dc<T>(-T(s));
}

// cga2dc r_antidual :: vec -> trivec
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> r_antidual(Vec2dc<T> const& v)
{
    return TriVec2dc<T>(-v.y, v.x, v.w, v.z);
}

// cga2dc r_antidual :: bivec -> bivec
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> r_antidual(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(-B.vy, B.vx, B.mz, B.my, -B.mx, -B.vz);
}

// cga2dc r_antidual :: trivec -> vec
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> r_antidual(TriVec2dc<T> const& t)
{
    return Vec2dc<T>(t.y, -t.x, t.w, t.z);
}

// cga2dc r_antidual :: ps -> s
template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> r_antidual(PScalar2dc<T> ps)
{
    return Scalar2dc<T>(T(ps));
}

// cga2dc r_antidual :: mv_e -> mv_e
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> r_antidual(MVec2dc_E<T> const& M)
{
    return MVec2dc_E<T>(r_antidual(gr4(M)), r_antidual(gr2(M)), r_antidual(gr0(M)));
}

// cga2dc r_antidual :: mv_u -> mv_u
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> r_antidual(MVec2dc_U<T> const& M)
{
    return MVec2dc_U<T>(r_antidual(gr3(M)), r_antidual(gr1(M)));
}

// cga2dc r_antidual :: mv -> mv
template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> r_antidual(MVec2dc<T> const& M)
{
    return MVec2dc<T>(r_antidual(gr4(M)), r_antidual(gr3(M)), r_antidual(gr2(M)),
                      r_antidual(gr1(M)), r_antidual(gr0(M)));
}


////////////////////////////////////////////////////////////////////////////////
// un-duals: the inverse of the dual of the same handedness,
//
//     l_undual(l_dual(A)) == A,    r_undual(r_dual(A)) == A
//
// computed from the complements and the dual, as in ega2d and sta4ds:
//
//     l_undual(D) = r_cmpl( l_dual( r_cmpl(D) ) )
//     r_undual(D) = l_cmpl( r_dual( l_cmpl(D) ) )
//
// They depend on the metric only through G^2 = I, which holds for the conformal
// metric too, although it is not diagonal. With det(G) = -1 they equal the NEGATED dual
// of the opposite handedness, l_undual == -r_dual and r_undual == -l_dual; the plain
// dual of the opposite handedness returns -A.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> l_undual(Scalar2dc<T> s)
{
    return r_cmpl(l_dual(r_cmpl(s)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> l_undual(Vec2dc<T> const& v)
{
    return r_cmpl(l_dual(r_cmpl(v)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> l_undual(BiVec2dc<T> const& B)
{
    return r_cmpl(l_dual(r_cmpl(B)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> l_undual(TriVec2dc<T> const& t)
{
    return r_cmpl(l_dual(r_cmpl(t)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> l_undual(PScalar2dc<T> ps)
{
    return r_cmpl(l_dual(r_cmpl(ps)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> l_undual(MVec2dc_E<T> const& M)
{
    return r_cmpl(l_dual(r_cmpl(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> l_undual(MVec2dc_U<T> const& M)
{
    return r_cmpl(l_dual(r_cmpl(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> l_undual(MVec2dc<T> const& M)
{
    return r_cmpl(l_dual(r_cmpl(M)));
}


template <typename T>
    requires(numeric_type<T>)
constexpr PScalar2dc<T> r_undual(Scalar2dc<T> s)
{
    return l_cmpl(r_dual(l_cmpl(s)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> r_undual(Vec2dc<T> const& v)
{
    return l_cmpl(r_dual(l_cmpl(v)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> r_undual(BiVec2dc<T> const& B)
{
    return l_cmpl(r_dual(l_cmpl(B)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> r_undual(TriVec2dc<T> const& t)
{
    return l_cmpl(r_dual(l_cmpl(t)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr Scalar2dc<T> r_undual(PScalar2dc<T> ps)
{
    return l_cmpl(r_dual(l_cmpl(ps)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_E<T> r_undual(MVec2dc_E<T> const& M)
{
    return l_cmpl(r_dual(l_cmpl(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc_U<T> r_undual(MVec2dc_U<T> const& M)
{
    return l_cmpl(r_dual(l_cmpl(M)));
}

template <typename T>
    requires(numeric_type<T>)
constexpr MVec2dc<T> r_undual(MVec2dc<T> const& M)
{
    return l_cmpl(r_dual(l_cmpl(M)));
}

////////////////////////////////////////////////////////////////////////////////
// bulk/weight split
//
// Every component belongs to exactly one of four parts, by whether the blade
// contains the infinity dimension e4 (flat part: yes, round part: no) and
// the origin e3 (weight: yes, bulk: no):
//
//     round bulk:   no e4, no e3      round weight: no e4, with e3
//     flat bulk:    with e4, no e3    flat weight:  with e4 and e3
//
// The round weight carries the homogeneous weight of a round object, so
// unitizing makes the round weight norm one.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> round_bulk(Vec2dc<T> const& v)
{
    return Vec2dc<T>(v.x, v.y, T(0.0), T(0.0)); // e1, e2
}
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> round_bulk(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(T(0.0), T(0.0), B.vz, T(0.0), T(0.0), T(0.0)); // e12
}
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> round_bulk([[maybe_unused]] TriVec2dc<T> const& t)
{
    return TriVec2dc<T>(T(0.0), T(0.0), T(0.0), T(0.0)); // (none at grade 3)
}
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> round_weight(Vec2dc<T> const& v)
{
    return Vec2dc<T>(T(0.0), T(0.0), v.z, T(0.0)); // e3
}
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> round_weight(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(B.vx, B.vy, T(0.0), T(0.0), T(0.0), T(0.0)); // e31, e32
}
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> round_weight(TriVec2dc<T> const& t)
{
    return TriVec2dc<T>(T(0.0), T(0.0), T(0.0), t.w); // e321
}
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> flat_bulk(Vec2dc<T> const& v)
{
    return Vec2dc<T>(T(0.0), T(0.0), T(0.0), v.w); // e4
}
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> flat_bulk(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(T(0.0), T(0.0), T(0.0), B.mx, B.my, T(0.0)); // e14, e24
}
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> flat_bulk(TriVec2dc<T> const& t)
{
    return TriVec2dc<T>(T(0.0), T(0.0), t.z, T(0.0)); // e124
}
template <typename T>
    requires(numeric_type<T>)
constexpr Vec2dc<T> flat_weight([[maybe_unused]] Vec2dc<T> const& v)
{
    return Vec2dc<T>(T(0.0), T(0.0), T(0.0), T(0.0)); // (no e34-type component)
}
template <typename T>
    requires(numeric_type<T>)
constexpr BiVec2dc<T> flat_weight(BiVec2dc<T> const& B)
{
    return BiVec2dc<T>(T(0.0), T(0.0), T(0.0), T(0.0), T(0.0), B.mz); // e34
}
template <typename T>
    requires(numeric_type<T>)
constexpr TriVec2dc<T> flat_weight(TriVec2dc<T> const& t)
{
    return TriVec2dc<T>(t.x, t.y, T(0.0), T(0.0)); // e314, e324
}

////////////////////////////////////////////////////////////////////////////////
// the four part norms (Euclidean lengths of the four component groups) and the
// center norm
//
//     center_nrm(u) = sqrt( round_bulk_nrm^2 + flat_weight_nrm^2 )
//
// is the weighted distance between the origin and the object's center. (The
// radius norm is defined in the geometric layer -- it needs the product-layer
// antidot square rdot(u, u).)
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm_sq(Vec2dc<T> const& v)
{
    return v.x * v.x + v.y * v.y;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm_sq(BiVec2dc<T> const& B)
{
    return B.vz * B.vz;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm_sq([[maybe_unused]] TriVec2dc<T> const& t)
{
    return T(0.0);
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm_sq(Vec2dc<T> const& v)
{
    return v.z * v.z;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm_sq(BiVec2dc<T> const& B)
{
    return B.vx * B.vx + B.vy * B.vy;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm_sq(TriVec2dc<T> const& t)
{
    return t.w * t.w;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm_sq(Vec2dc<T> const& v)
{
    return v.w * v.w;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm_sq(BiVec2dc<T> const& B)
{
    return B.mx * B.mx + B.my * B.my;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm_sq(TriVec2dc<T> const& t)
{
    return t.z * t.z;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm_sq([[maybe_unused]] Vec2dc<T> const& v)
{
    return T(0.0);
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm_sq(BiVec2dc<T> const& B)
{
    return B.mz * B.mz;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm_sq(TriVec2dc<T> const& t)
{
    return t.x * t.x + t.y * t.y;
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm(Vec2dc<T> const& v)
{
    return std::sqrt(round_bulk_nrm_sq(v));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm(BiVec2dc<T> const& B)
{
    return std::sqrt(round_bulk_nrm_sq(B));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_bulk_nrm(TriVec2dc<T> const& t)
{
    return std::sqrt(round_bulk_nrm_sq(t));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm(Vec2dc<T> const& v)
{
    return std::sqrt(round_weight_nrm_sq(v));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm(BiVec2dc<T> const& B)
{
    return std::sqrt(round_weight_nrm_sq(B));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T round_weight_nrm(TriVec2dc<T> const& t)
{
    return std::sqrt(round_weight_nrm_sq(t));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm(Vec2dc<T> const& v)
{
    return std::sqrt(flat_bulk_nrm_sq(v));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm(BiVec2dc<T> const& B)
{
    return std::sqrt(flat_bulk_nrm_sq(B));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_bulk_nrm(TriVec2dc<T> const& t)
{
    return std::sqrt(flat_bulk_nrm_sq(t));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm(Vec2dc<T> const& v)
{
    return std::sqrt(flat_weight_nrm_sq(v));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm(BiVec2dc<T> const& B)
{
    return std::sqrt(flat_weight_nrm_sq(B));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T flat_weight_nrm(TriVec2dc<T> const& t)
{
    return std::sqrt(flat_weight_nrm_sq(t));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm_sq(Vec2dc<T> const& v)
{
    return round_bulk_nrm_sq(v) + flat_weight_nrm_sq(v);
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm_sq(BiVec2dc<T> const& B)
{
    return round_bulk_nrm_sq(B) + flat_weight_nrm_sq(B);
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm_sq(TriVec2dc<T> const& t)
{
    return round_bulk_nrm_sq(t) + flat_weight_nrm_sq(t);
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm(Vec2dc<T> const& v)
{
    return std::sqrt(center_nrm_sq(v));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm(BiVec2dc<T> const& B)
{
    return std::sqrt(center_nrm_sq(B));
}
template <typename T>
    requires(numeric_type<T>)
constexpr T center_nrm(TriVec2dc<T> const& t)
{
    return std::sqrt(center_nrm_sq(t));
}

////////////////////////////////////////////////////////////////////////////////
// flat/round classification
//
// The grade alone does not say which object a component set describes: a
// bivector is a dipole or a flat point, a trivector a circle or a line. What
// separates the two kinds is the point at infinity e4. A flat object carries
// e4 in every one of its blades, a round object does not, so in terms of the
// split above a flat object is the one without a round part:
//
//     u is flat   <=>   round_bulk(u) == 0 and round_weight(u) == 0
//                 <=>   wdg(u, e4) == 0
//
// the second form because wedging with e4 annihilates exactly those blades
// that already contain it. The split form is used here: it needs no product,
// which keeps the test in this layer.
//
// An object that was computed has a round part of rounding, and then the question is
// one of LENGTH: a circle or dipole whose radius is `radius` or more is called
// flat, a round point at the distance `distance` or more is the point at infinity. With
// w, b, W, B the norms of the round weight, round bulk, flat weight and flat bulk and N
// the radius norm (N = r w for a round object, N = W for a flat one; the square root of
// |radius_nrm_sq|),
//
//     flat   <=>   w radius <= N   and   b <= N / radius + w B / N
//
// The second condition allows the round bulk that the round weight explains where the
// object lies, B / N being a flat object's distance from the origin, and no more: it
// keeps the meet of two concentric circles round, which has a round bulk and no round
// weight. For a vector, whose one flat object is e4:
//
//     flat   <=>   hypot(w, b) distance <= 2 B
//
// Neither depends on the object's weight, and the first not on its place: a circle of
// radius 1 is round at every distance from the origin. The default limits and their
// reasons: flat_radius and flat_distance in ga_value_t.hpp. The zero element is not an
// object (rejected by check_nonzero in an extended-test build).
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline bool is_flat(Vec2dc<T> const& v, value_t distance = flat_distance<T>)
{
    hd::ga::detail::check_flat_limit(distance);
    T const round_sq = round_bulk_nrm_sq(v) + round_weight_nrm_sq(v);
    T const flat_sq = flat_bulk_nrm_sq(v);
    hd::ga::detail::check_nonzero<T>(round_sq + flat_sq, "conformal object");
    return round_sq * T(distance) * T(distance) <= T(4.0) * flat_sq;
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_flat(BiVec2dc<T> const& B, value_t radius = flat_radius<T>)
{
    hd::ga::detail::check_flat_limit(radius);
    hd::ga::detail::check_nonzero<T>(round_weight_nrm_sq(B) + round_bulk_nrm_sq(B) +
                                         flat_bulk_nrm_sq(B) + flat_weight_nrm_sq(B),
                                     "conformal object");
    return hd::ga::detail::is_flat_by_radius(round_weight_nrm(B), round_bulk_nrm(B),
                                             flat_bulk_nrm(B),
                                             hd::ga::detail::antidot_sq(B), radius);
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_flat(TriVec2dc<T> const& t, value_t radius = flat_radius<T>)
{
    hd::ga::detail::check_flat_limit(radius);
    hd::ga::detail::check_nonzero<T>(round_weight_nrm_sq(t) + round_bulk_nrm_sq(t) +
                                         flat_bulk_nrm_sq(t) + flat_weight_nrm_sq(t),
                                     "conformal object");
    return hd::ga::detail::is_flat_by_radius(round_weight_nrm(t), round_bulk_nrm(t),
                                             flat_bulk_nrm(t),
                                             hd::ga::detail::antidot_sq(t), radius);
}

// a round object is one that is not flat (the two are complementary for every
// non-zero object)

template <typename T>
    requires(numeric_type<T>)
inline bool is_round(Vec2dc<T> const& v, value_t distance = flat_distance<T>)
{
    return !is_flat(v, distance);
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_round(BiVec2dc<T> const& B, value_t radius = flat_radius<T>)
{
    return !is_flat(B, radius);
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_round(TriVec2dc<T> const& t, value_t radius = flat_radius<T>)
{
    return !is_flat(t, radius);
}

////////////////////////////////////////////////////////////////////////////////
// degeneracy: has the object a centre at all?
//
// A SEPARATE question from flat vs round, and independent of it. The round
// weight is a round object's homogeneous weight; where it vanishes the object
// has no finite centre, hence no radius either, and unitize(), radius_sq(),
// radius() and position() all refuse. Every flat object has no round weight --
// but so does a case that is NOT flat, and that is the one worth naming: the
// meet of two CONCENTRIC circles keeps a round bulk, so is_flat is false,
// while the meet has no centre to speak of.
//
//     u degenerate   <=>   round_weight(u) == 0
//
// Why a function rather than `round_weight_nrm_sq(u) == 0.0` at the call site:
// exact equality only catches exactly-equal centres, and a meet computed
// through a chain lands near zero instead. So it is asked as is_flat() asks: has the
// object a radius, real or imaginary, of `radius` or more (flat_radius by default)? A
// round point has none: its centre is gone where it lies at `distance` or beyond.
//
// The intended use is the three-way ladder of any meet-based intersection,
// which needs no comparison of the inputs' centres:
//
//     auto m = rwdg(a, b);
//     if (is_degenerate(m))    -> concentric: no centre, no radius
//     else if (radius_sq(m)<0) -> no real intersection (imaginary radius)
//     else                     -> real: radius(m), position(m)
//
// A merely NEAR-concentric pair leaves a small round weight and a hugely negative
// radius_sq, "no intersection" by the second branch, until its imaginary radius reaches
// the limit too. radius_sq() refuses what is degenerate, so ask in this order.
////////////////////////////////////////////////////////////////////////////////

template <typename T>
    requires(numeric_type<T>)
inline bool is_degenerate(Vec2dc<T> const& v, value_t distance = flat_distance<T>)
{
    hd::ga::detail::check_flat_limit(distance);
    T const w_sq = round_weight_nrm_sq(v), b_sq = round_bulk_nrm_sq(v);
    T const d_sq = T(distance) * T(distance);
    return w_sq * d_sq <= b_sq || (w_sq + b_sq) * d_sq <= T(4.0) * flat_bulk_nrm_sq(v);
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_degenerate(BiVec2dc<T> const& B, value_t radius = flat_radius<T>)
{
    hd::ga::detail::check_flat_limit(radius);
    return hd::ga::detail::radius_beyond(round_weight_nrm_sq(B),
                                         hd::ga::detail::antidot_sq(B), radius);
}

template <typename T>
    requires(numeric_type<T>)
inline bool is_degenerate(TriVec2dc<T> const& t, value_t radius = flat_radius<T>)
{
    hd::ga::detail::check_flat_limit(radius);
    return hd::ga::detail::radius_beyond(round_weight_nrm_sq(t),
                                         hd::ga::detail::antidot_sq(t), radius);
}

// scale a round object so its round weight becomes one (throws for flat objects).
// Where the round weight is a SINGLE coefficient (round point, sphere, 2dc circle) it
// is divided out signed, so the result has round weight +1 whatever the sign it came
// with; where it has several (dipole, 3dc circle) its norm becomes one and the
// object's orientation is kept -- there is no sign to divide by.
// HINT: unitize() cannot be constexpr due to the checks for division by zero
//       which might throw
template <typename T>
    requires(numeric_type<T>)
inline Vec2dc<T> unitize(Vec2dc<T> const& v)
{
    hd::ga::detail::check_unitization<T>(std::abs(v.z), "round point (round weight)");
    T const inv = T(1.0) / v.z; // the round weight, signed
    return Vec2dc<T>(v.x * inv, v.y * inv, T(1.0), v.w * inv);
}
template <typename T>
    requires(numeric_type<T>)
inline BiVec2dc<T> unitize(BiVec2dc<T> const& B)
{
    T const wn = round_weight_nrm(B);
    hd::ga::detail::check_unitization<T>(wn, "dipole (round weight)");
    T const inv = T(1.0) / wn;
    return BiVec2dc<T>(B.vx * inv, B.vy * inv, B.vz * inv, B.mx * inv, B.my * inv,
                       B.mz * inv);
}
template <typename T>
    requires(numeric_type<T>)
inline TriVec2dc<T> unitize(TriVec2dc<T> const& t)
{
    hd::ga::detail::check_unitization<T>(std::abs(t.w), "circle (round weight)");
    T const inv = T(1.0) / t.w; // the round weight, signed
    return TriVec2dc<T>(t.x * inv, t.y * inv, t.z * inv, T(1.0));
}


} // namespace hd::ga::cga
