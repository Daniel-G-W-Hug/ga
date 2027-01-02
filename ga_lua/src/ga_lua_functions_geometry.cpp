// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_functions_geometry.cpp -- attitude and support, projections and distances,
// angles, rotors and motors, duals and complements, congruence

#include "ga_lua.hpp"
#include <stdexcept>
#include <vector>

namespace {

// Many objects by one versor: a Lua table of objects of one type, 1, 2, ..., becomes the
// std::vector that the C++ call takes, and its result a table again. The first entry says
// which of the types X... the table holds.
template <typename... X> struct one_of {};

template <typename V, typename Fn, typename X, typename... Rest>
sol::object apply_to_table(sol::table const& t, V const& versor, Fn fn,
                           one_of<X, Rest...>)
{
    bool const first_is_x = t.size() == 0 || t.get<sol::object>(1).is<X>();
    if constexpr (sizeof...(Rest) > 0) {
        if (!first_is_x) return apply_to_table(t, versor, fn, one_of<Rest...>{});
    }
    std::vector<X> objects;
    objects.reserve(t.size());
    for (size_t i = 1; i <= t.size(); ++i) {
        sol::object const o = t.get<sol::object>(i);
        if (!o.is<X>())
            throw std::invalid_argument("a table of objects of one type is needed");
        objects.push_back(o.as<X>());
    }
    return sol::make_object(t.lua_state(), sol::as_table(fn(objects, versor)));
}

} // namespace

void register_functions_geometry(sol::state& lua)
{
    auto ega = lua["ega"].get_or_create<sol::table>();
    auto pga = lua["pga"].get_or_create<sol::table>();
    auto cga = lua["cga"].get_or_create<sol::table>();
    auto sta = lua["sta"].get_or_create<sol::table>();

    using namespace hd::ga;
    using namespace hd::ga::ega;
    using namespace hd::ga::pga;
    using namespace hd::ga::cga;
    using namespace hd::ga::sta;

    ////////////////////////////////////////////////////////////////////////////////
    // attitude and support for pga
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("att", sol::overload(
                                // PGA 2DP attitude
                                sol::resolve<scalar2dp(vec2dp const&)>(att),
                                sol::resolve<vec2dp(bivec2dp const&)>(att),
                                sol::resolve<bivec2dp(pscalar2dp)>(att),
                                // PGA 3DP attitude
                                sol::resolve<scalar3dp(vec3dp const&)>(att),
                                sol::resolve<vec3dp(bivec3dp const&)>(att),
                                sol::resolve<bivec3dp(trivec3dp const&)>(att),
                                sol::resolve<trivec3dp(pscalar3dp)>(att)));
    cga.set_function("att", sol::overload(
                                // cga
                                sol::resolve<scalar2dc(vec2dc const&)>(att),
                                sol::resolve<vec2dc(bivec2dc const&)>(att),
                                sol::resolve<bivec2dc(trivec2dc const&)>(att),
                                sol::resolve<scalar3dc(vec3dc const&)>(att),
                                sol::resolve<vec3dc(bivec3dc const&)>(att),
                                sol::resolve<bivec3dc(trivec3dc const&)>(att),
                                sol::resolve<trivec3dc(quadvec3dc const&)>(att)));

    pga.set_function("sup", sol::overload(
                                // PGA 2DP support
                                sol::resolve<vec2dp(bivec2dp const&)>(sup),
                                // PGA 3DP support
                                sol::resolve<vec3dp(bivec3dp const&)>(sup),
                                sol::resolve<vec3dp(trivec3dp const&)>(sup)));

    // a plane (3dp) or a line (2dp) from its normal and a point, by default the origin,
    // and the unit normal back
    pga.set_function("normal_from_plane",
                     sol::resolve<vec3dp(trivec3dp const&)>(normal_from_plane));
    pga.set_function("normal_from_line",
                     sol::resolve<vec2dp(bivec2dp const&)>(normal_from_line));
    pga.set_function(
        "plane_from_normal",
        sol::overload(
            [](vec3dp const& n) { return plane_from_normal(n); },
            [](vec3d const& n) { return plane_from_normal(n); },
            sol::resolve<trivec3dp(vec3dp const&, vec3dp const&)>(plane_from_normal),
            sol::resolve<trivec3dp(vec3d const&, vec3d const&)>(plane_from_normal),
            sol::resolve<trivec3dp(vec3dp const&, vec3d const&)>(plane_from_normal),
            sol::resolve<trivec3dp(vec3d const&, vec3dp const&)>(plane_from_normal)));
    pga.set_function(
        "line_from_normal",
        sol::overload(
            [](vec2dp const& n) { return line_from_normal(n); },
            [](vec2d const& n) { return line_from_normal(n); },
            sol::resolve<bivec2dp(vec2dp const&, vec2dp const&)>(line_from_normal),
            sol::resolve<bivec2dp(vec2d const&, vec2d const&)>(line_from_normal),
            sol::resolve<bivec2dp(vec2dp const&, vec2d const&)>(line_from_normal),
            sol::resolve<bivec2dp(vec2d const&, vec2dp const&)>(line_from_normal)));

    // the Euclidean (ega) content of a pga object -- the return trip of the lift, which
    // is a ctor (vec3dp(v, 1) for a point, vec3dp(v, 0) for a direction). WHICH part
    // comes back is decided by the RETURN TYPE, so each name needs no argument beyond
    // the object: a line's to_vec3d is its direction and its to_bivec3d its moment; a
    // plane's to_vec3d its normal and its to_scalar3d its offset. to_vec3d(vec3dp) asks
    // about the weight the way try_unitize does -- a point gives its position, an ideal
    // vector its direction.
    pga.set_function("to_vec2d",
                     sol::overload(sol::resolve<vec2d(vec2dp const&)>(to_vec2d),
                                   sol::resolve<vec2d(bivec2dp const&)>(to_vec2d)));
    pga.set_function("to_pscalar2d",
                     sol::resolve<pscalar2d(bivec2dp const&)>(to_pscalar2d));
    pga.set_function("to_vec3d",
                     sol::overload(sol::resolve<vec3d(vec3dp const&)>(to_vec3d),
                                   sol::resolve<vec3d(bivec3dp const&)>(to_vec3d),
                                   sol::resolve<vec3d(trivec3dp const&)>(to_vec3d)));
    pga.set_function("to_bivec3d", sol::resolve<bivec3d(bivec3dp const&)>(to_bivec3d));
    pga.set_function("to_scalar3d",
                     sol::resolve<scalar3d(trivec3dp const&)>(to_scalar3d));

    ////////////////////////////////////////////////////////////////////////////////
    // projections, antiprojections and distances
    //
    // These are declared in the library as fully generic forwarding templates
    // (decltype(auto) f(arg1&&, arg2&&)), so sol::resolve has no overload to pick and
    // each instantiation is named by a lambda instead -- one per meaningful grade pair,
    // with gr(a) < gr(b) for a projection and gr(a) > gr(b) for an antiprojection.
    //
    // They used to be reimplemented in the Lua prelude below, and that reimplementation
    // had drifted: it divided by an IDEAL target's weight, where the library divides only
    // above safe_epsilon^2 (detail::by_weight_sq), and it carried no blade-target check,
    // so a projection onto a non-blade returned a plausible wrong answer instead of
    // throwing. Binding the library function makes both impossible.
    ////////////////////////////////////////////////////////////////////////////////

    pga.set_function("ortho_proj2dp",
                     sol::overload([](vec2dp const& a, bivec2dp const& b) {
                         return ortho_proj2dp(a, b);
                     }));
    pga.set_function("central_proj2dp",
                     sol::overload([](vec2dp const& a, bivec2dp const& b) {
                         return central_proj2dp(a, b);
                     }));
    pga.set_function("ortho_antiproj2dp",
                     sol::overload([](bivec2dp const& a, vec2dp const& b) {
                         return ortho_antiproj2dp(a, b);
                     }));
    pga.set_function("central_antiproj2dp",
                     sol::overload([](bivec2dp const& a, vec2dp const& b) {
                         return central_antiproj2dp(a, b);
                     }));

    pga.set_function(
        "ortho_proj3dp",
        sol::overload(
            [](vec3dp const& a, bivec3dp const& b) { return ortho_proj3dp(a, b); },
            [](vec3dp const& a, trivec3dp const& b) { return ortho_proj3dp(a, b); },
            [](bivec3dp const& a, trivec3dp const& b) { return ortho_proj3dp(a, b); }));
    pga.set_function(
        "central_proj3dp",
        sol::overload(
            [](vec3dp const& a, bivec3dp const& b) { return central_proj3dp(a, b); },
            [](vec3dp const& a, trivec3dp const& b) { return central_proj3dp(a, b); },
            [](bivec3dp const& a, trivec3dp const& b) { return central_proj3dp(a, b); }));
    pga.set_function(
        "ortho_antiproj3dp",
        sol::overload(
            [](bivec3dp const& a, vec3dp const& b) { return ortho_antiproj3dp(a, b); },
            [](trivec3dp const& a, vec3dp const& b) { return ortho_antiproj3dp(a, b); },
            [](trivec3dp const& a, bivec3dp const& b) {
                return ortho_antiproj3dp(a, b);
            }));
    pga.set_function(
        "central_antiproj3dp",
        sol::overload(
            [](bivec3dp const& a, vec3dp const& b) { return central_antiproj3dp(a, b); },
            [](trivec3dp const& a, vec3dp const& b) { return central_antiproj3dp(a, b); },
            [](trivec3dp const& a, bivec3dp const& b) {
                return central_antiproj3dp(a, b);
            }));

    // the same operation in ega3d (one higher-grade target below the pseudoscalar) and
    // in sta4ds; the metric dual replaces the weight dual there
    ega.set_function("ortho_proj3d", sol::overload([](vec3d const& a, bivec3d const& b) {
                         return hd::ga::ega::ortho_proj3d(a, b);
                     }));
    sta.set_function("ortho_proj4ds", sol::overload(
                                          [](vec4ds const& a, bivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          },
                                          [](vec4ds const& a, trivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          },
                                          [](bivec4ds const& a, trivec4ds const& b) {
                                              return hd::ga::sta::ortho_proj4ds(a, b);
                                          }));

    // the euclidean distance as a homogeneous magnitude. The library dispatches on the
    // grade sum with if constexpr; the pairs whose sum exceeds the pseudoscalar (line to
    // line in 2dp, line to plane and plane to plane in 3dp) have no expression there and
    // so no binding here either
    pga.set_function(
        "dist2dp",
        sol::overload([](vec2dp const& a, vec2dp const& b) { return dist2dp(a, b); },
                      [](vec2dp const& a, bivec2dp const& b) { return dist2dp(a, b); },
                      [](bivec2dp const& a, vec2dp const& b) { return dist2dp(a, b); }));
    pga.set_function(
        "dist3dp",
        sol::overload([](vec3dp const& a, vec3dp const& b) { return dist3dp(a, b); },
                      [](vec3dp const& a, bivec3dp const& b) { return dist3dp(a, b); },
                      [](vec3dp const& a, trivec3dp const& b) { return dist3dp(a, b); },
                      [](bivec3dp const& a, vec3dp const& b) { return dist3dp(a, b); },
                      [](bivec3dp const& a, bivec3dp const& b) { return dist3dp(a, b); },
                      [](trivec3dp const& a, vec3dp const& b) { return dist3dp(a, b); }));

    // distances of bounded objects: two segments, and a point or a segment from a
    // convex region given by its faces -- a table of lines (2dp) or planes (3dp), as
    // box_faces returns it. The segment form reports where and on which face through
    // out-parameters in C++; here it returns (distance, t, face), the face counted
    // from 1 as Lua counts.
    pga.set_function(
        "segment_distance",
        sol::overload(sol::resolve<value_t(vec2dp const&, vec2dp const&, vec2dp const&,
                                           vec2dp const&)>(segment_distance),
                      sol::resolve<value_t(vec3dp const&, vec3dp const&, vec3dp const&,
                                           vec3dp const&)>(segment_distance)));
    pga.set_function(
        "box_faces",
        sol::overload(
            [](value_t dx, value_t dy, vec2dp const& centre) {
                auto const f = box_faces(dx, dy, centre);
                return sol::as_table(std::vector<bivec2dp>(f.begin(), f.end()));
            },
            [](value_t dx, value_t dy, value_t dz, vec3dp const& centre) {
                auto const f = box_faces(dx, dy, dz, centre);
                return sol::as_table(std::vector<trivec3dp>(f.begin(), f.end()));
            }));
    auto faces_of = [](sol::table const& t, auto proto) {
        std::vector<decltype(proto)> v;
        v.reserve(t.size());
        for (size_t i = 1; i <= t.size(); ++i)
            v.push_back(t.get<decltype(proto)>(i));
        return v;
    };
    pga.set_function("convex_distance",
                     sol::overload(
                         [=](sol::table const& t, vec2dp const& P) {
                             return convex_distance(faces_of(t, bivec2dp{}), P);
                         },
                         [=](sol::table const& t, vec3dp const& P) {
                             return convex_distance(faces_of(t, trivec3dp{}), P);
                         },
                         [=](sol::table const& t, vec2dp const& A, vec2dp const& B) {
                             value_t where = 0.0;
                             size_t face = 0;
                             value_t const d = convex_distance(faces_of(t, bivec2dp{}), A,
                                                               B, &where, &face);
                             return std::make_tuple(d, where, face + 1);
                         },
                         [=](sol::table const& t, vec3dp const& A, vec3dp const& B) {
                             value_t where = 0.0;
                             size_t face = 0;
                             value_t const d = convex_distance(faces_of(t, trivec3dp{}),
                                                               A, B, &where, &face);
                             return std::make_tuple(d, where, face + 1);
                         }));

    // try_unitize reports whether it divided through a trailing bool* out-parameter,
    // which has no place in a Lua signature; here it returns the pair (object, unitized),
    // Lua's own idiom for a result plus a status. The projections' documentation points
    // at it: a result may legitimately be ideal, and unitize() would refuse that.
    pga.set_function("try_unitize", sol::overload(
                                        [](vec2dp const& v) {
                                            bool u = false;
                                            auto const r = try_unitize(v, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](bivec2dp const& B) {
                                            bool u = false;
                                            auto const r = try_unitize(B, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](vec3dp const& v) {
                                            bool u = false;
                                            auto const r = try_unitize(v, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](bivec3dp const& B) {
                                            bool u = false;
                                            auto const r = try_unitize(B, &u);
                                            return std::make_tuple(r, u);
                                        },
                                        [](trivec3dp const& t) {
                                            bool u = false;
                                            auto const r = try_unitize(t, &u);
                                            return std::make_tuple(r, u);
                                        }));

    ////////////////////////////////////////////////////////////////////////////////
    // angles and rotations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("angle",
                     sol::overload(
                         // EGA angle functions
                         sol::resolve<value_t(vec2d const&, vec2d const&)>(angle),
                         sol::resolve<value_t(vec3d const&, vec3d const&)>(angle),
                         sol::resolve<value_t(bivec3d const&, bivec3d const&)>(angle),
                         sol::resolve<value_t(vec3d const&, bivec3d const&)>(angle),
                         sol::resolve<value_t(bivec3d const&, vec3d const&)>(angle)));
    pga.set_function(
        "angle", sol::overload(
                     // PGA angle functions
                     sol::resolve<value_t(vec2dp const&, vec2dp const&)>(angle),
                     sol::resolve<value_t(bivec2dp const&, bivec2dp const&)>(angle),
                     sol::resolve<value_t(vec3dp const&, vec3dp const&)>(angle),
                     sol::resolve<value_t(bivec3dp const&, bivec3dp const&)>(angle),
                     sol::resolve<value_t(trivec3dp const&, bivec3dp const&)>(angle),
                     sol::resolve<value_t(bivec3dp const&, trivec3dp const&)>(angle),
                     sol::resolve<value_t(trivec3dp const&, trivec3dp const&)>(angle)));
    sta.set_function("angle",
                     sol::overload(
                         // sta
                         sol::resolve<value_t(vec4ds const&, vec4ds const&)>(angle)));

    ega.set_function("angle_to_re", sol::resolve<value_t(mvec2d_e const&)>(angle_to_re));

    ega.set_function("exp",
                     sol::overload(sol::resolve<mvec2d_e(pscalar2d, value_t)>(exp),
                                   sol::resolve<mvec3d_e(bivec3d const&, value_t)>(exp),
                                   // ega
                                   sol::resolve<mvec2d_e(pscalar2d)>(exp),
                                   sol::resolve<mvec2d(mvec2d const&)>(exp),
                                   sol::resolve<mvec3d_e(bivec3d const&)>(exp),
                                   sol::resolve<mvec3d(pscalar3d)>(exp),
                                   sol::resolve<mvec3d(mvec3d const&)>(exp)));
    sta.set_function("exp", sol::overload(
                                // sta
                                sol::resolve<mvec4ds_e(bivec4ds const&)>(exp),
                                // sta
                                sol::resolve<mvec4ds_e(pscalar4ds)>(exp)));

    ega.set_function(
        "get_rotor",
        sol::overload(sol::resolve<mvec2d_e(pscalar2d, value_t)>(get_rotor),
                      sol::resolve<mvec3d_e(bivec3d const&, value_t)>(get_rotor)));

    // the Euler angles of an ega3d rotor and back: proper Euler angles (ZYZ) and yaw,
    // pitch, roll (ZYX); the angles come as a table of three numbers
    ega.set_function("euler_zyz",
                     sol::resolve<std::array<value_t, 3>(mvec3d_e const&)>(euler_zyz));
    ega.set_function("euler_zyx",
                     sol::resolve<std::array<value_t, 3>(mvec3d_e const&)>(euler_zyx));
    ega.set_function(
        "rotor_from_euler_zyz",
        sol::resolve<mvec3d_e(value_t, value_t, value_t)>(rotor_from_euler_zyz));
    ega.set_function(
        "rotor_from_euler_zyx",
        sol::resolve<mvec3d_e(value_t, value_t, value_t)>(rotor_from_euler_zyx));

    // the rotor of a frame or of a rotation matrix, the matrix of a rotor, and the rotor
    // fitted to pairs of directions; a matrix is a table of rows, two (ega2d) or three
    // (ega3d), m[i][j] = e_i . f_j
    ega.set_function(
        "get_rotor_from_frame",
        sol::overload(
            sol::resolve<mvec3d_e(vec3d const&, vec3d const&, vec3d const&, value_t)>(
                get_rotor_from_frame),
            [](vec3d const& f1, vec3d const& f2, vec3d const& f3) {
                return get_rotor_from_frame(f1, f2, f3);
            }));
    auto const to_matrix3 = [](sol::table const& t) {
        std::array<std::array<value_t, 3>, 3> m{};
        for (size_t i = 0; i < 3; ++i) {
            sol::table const row = t[i + 1];
            for (size_t j = 0; j < 3; ++j)
                m[i][j] = row[j + 1];
        }
        return m;
    };
    auto const to_matrix2 = [](sol::table const& t) {
        std::array<std::array<value_t, 2>, 2> m{};
        for (size_t i = 0; i < 2; ++i) {
            sol::table const row = t[i + 1];
            for (size_t j = 0; j < 2; ++j)
                m[i][j] = row[j + 1];
        }
        return m;
    };
    // a table of two rows is an ega2d matrix, one of three an ega3d matrix
    auto const rotor_of_matrix =
        [to_matrix2, to_matrix3](sol::table const& t, value_t tol, sol::this_state L) {
            if (t.size() == 2) {
                return sol::make_object(L, get_rotor_from_matrix(to_matrix2(t), tol));
            }
            if (t.size() != 3) {
                throw std::invalid_argument(
                    "get_rotor_from_matrix: the matrix needs two rows (ega2d) or three "
                    "(ega3d)");
            }
            return sol::make_object(L, get_rotor_from_matrix(to_matrix3(t), tol));
        };
    ega.set_function(
        "get_rotor_from_matrix",
        sol::overload(
            [rotor_of_matrix](sol::table const& t, value_t tol, sol::this_state L) {
                return rotor_of_matrix(t, tol, L);
            },
            [rotor_of_matrix](sol::table const& t, sol::this_state L) {
                return rotor_of_matrix(t, eps_congruent, L);
            }));
    ega.set_function(
        "rotation_matrix",
        sol::overload(
            [](mvec3d_e const& R) { return sol::as_nested(rotation_matrix(R)); },
            [](mvec2d_e const& R) { return sol::as_nested(rotation_matrix(R)); }));
    // a linear map as a stretch, then a turn: returns R and S (a table of two or three
    // rows, as A)
    auto const polar_of_matrix =
        [to_matrix2, to_matrix3](sol::table const& t, value_t tol, sol::this_state L) {
            if (t.size() == 2) {
                auto const [R, S] = polar_decomposition(to_matrix2(t), tol);
                return std::make_tuple(sol::make_object(L, R),
                                       sol::make_object(L, sol::as_nested(S)));
            }
            if (t.size() != 3) {
                throw std::invalid_argument(
                    "polar_decomposition: the matrix needs two rows (ega2d) or three "
                    "(ega3d)");
            }
            auto const [R, S] = polar_decomposition(to_matrix3(t), tol);
            return std::make_tuple(sol::make_object(L, R),
                                   sol::make_object(L, sol::as_nested(S)));
        };
    ega.set_function(
        "polar_decomposition",
        sol::overload(
            [polar_of_matrix](sol::table const& t, value_t tol, sol::this_state L) {
                return polar_of_matrix(t, tol, L);
            },
            [polar_of_matrix](sol::table const& t, sol::this_state L) {
                return polar_of_matrix(t, eps_congruent, L);
            }));
    // the homogeneous matrix of a motor and back: a table of four rows (pga3dp) or of
    // three (pga2dp), acting on the column vector of a point
    pga.set_function(
        "motion_matrix",
        sol::overload(
            [](mvec3dp_e const& M) { return sol::as_nested(motion_matrix(M)); },
            [](mvec2dp_u const& M) { return sol::as_nested(motion_matrix(M)); }));
    auto const motor_of_matrix = [to_matrix3](sol::table const& t, value_t tol,
                                              sol::this_state L) {
        if (t.size() == 3) {
            return sol::make_object(L, get_motor_from_matrix(to_matrix3(t), tol));
        }
        if (t.size() != 4) {
            throw std::invalid_argument(
                "get_motor_from_matrix: the matrix needs three rows (pga2dp) or four "
                "(pga3dp)");
        }
        std::array<std::array<value_t, 4>, 4> m{};
        for (size_t i = 0; i < 4; ++i) {
            sol::table const row = t[i + 1];
            for (size_t j = 0; j < 4; ++j)
                m[i][j] = row[j + 1];
        }
        return sol::make_object(L, get_motor_from_matrix(m, tol));
    };
    pga.set_function(
        "get_motor_from_matrix",
        sol::overload(
            [motor_of_matrix](sol::table const& t, value_t tol, sol::this_state L) {
                return motor_of_matrix(t, tol, L);
            },
            [motor_of_matrix](sol::table const& t, sol::this_state L) {
                return motor_of_matrix(t, eps_congruent, L);
            }));
    // the lists come as Lua tables (of vec3d / vec3dp, the weights of numbers)
    ega.set_function(
        "fit_rotor",
        sol::overload(
            [faces_of](sol::table const& u, sol::table const& v, sol::table const& w) {
                return fit_rotor(faces_of(u, vec3d{}), faces_of(v, vec3d{}),
                                 faces_of(w, value_t{}));
            },
            [faces_of](sol::table const& u, sol::table const& v) {
                return fit_rotor(faces_of(u, vec3d{}), faces_of(v, vec3d{}));
            }));
    pga.set_function(
        "get_motor_from_frame",
        sol::overload(
            sol::resolve<mvec3dp_e(vec3dp const&, vec3d const&, vec3d const&,
                                   vec3d const&, value_t)>(get_motor_from_frame),
            [](vec3dp const& P, vec3d const& f1, vec3d const& f2, vec3d const& f3) {
                return get_motor_from_frame(P, f1, f2, f3);
            }));
    pga.set_function(
        "fit_motor",
        sol::overload(
            [faces_of](sol::table const& p, sol::table const& q, sol::table const& w) {
                return fit_motor(faces_of(p, vec3dp{}), faces_of(q, vec3dp{}),
                                 faces_of(w, value_t{}));
            },
            [faces_of](sol::table const& p, sol::table const& q) {
                return fit_motor(faces_of(p, vec3dp{}), faces_of(q, vec3dp{}));
            }));
    sta.set_function("get_rotor",
                     sol::overload(
                         // sta
                         sol::resolve<mvec4ds_e(bivec4ds const&, value_t)>(get_rotor)));

    ega.set_function(
        "rotate",
        sol::overload(
            sol::resolve<vec2d(vec2d const&, mvec2d_e const&)>(rotate),
            sol::resolve<mvec2d(mvec2d const&, mvec2d_e const&)>(rotate),
            sol::resolve<vec3d(vec3d const&, mvec3d_e const&)>(rotate),
            sol::resolve<bivec3d(bivec3d const&, mvec3d_e const&)>(rotate),
            sol::resolve<mvec3d(mvec3d const&, mvec3d_e const&)>(rotate),
            // many objects by one rotor
            [](sol::table const& t, mvec2d_e const& R) {
                return apply_to_table(
                    t, R, [](auto const& x, auto const& V) { return rotate(x, V); },
                    one_of<vec2d>{});
            },
            [](sol::table const& t, mvec3d_e const& R) {
                return apply_to_table(
                    t, R, [](auto const& x, auto const& V) { return rotate(x, V); },
                    one_of<vec3d, bivec3d>{});
            }));

    // PGA motor functions (analogue to EGA get_rotor)
    pga.set_function(
        "get_motor",
        sol::overload(
            // PGA 2DP motor functions
            sol::resolve<mvec2dp_u(vec2dp const&, value_t)>(get_motor),
            sol::resolve<mvec2dp_u(vec2dp const&)>(get_motor),
            // PGA 3DP motor functions
            sol::resolve<mvec3dp_e(bivec3dp const&, value_t)>(get_motor),
            sol::resolve<mvec3dp_e(vec3dp const&)>(get_motor),
            // pga
            sol::resolve<mvec2dp_u(vector2d const&)>(get_motor),
            sol::resolve<mvec3dp_e(vector3d const&)>(get_motor),
            sol::resolve<mvec3dp_e(bivec3dp const&, value_t, value_t)>(get_motor)));

    pga.set_function(
        "get_motor_from_lines",
        sol::resolve<mvec2dp_u(bivec2dp const&, bivec2dp const&)>(get_motor_from_lines));

    pga.set_function("get_motor_from_planes",
                     sol::resolve<mvec3dp_e(trivec3dp const&, trivec3dp const&)>(
                         get_motor_from_planes));

    // PGA movement functions (analogue to EGA rotate)
    pga.set_function(
        "move2dp",
        sol::overload(
            sol::resolve<vec2dp(vec2dp const&, mvec2dp_u const&)>(move2dp),
            sol::resolve<bivec2dp(bivec2dp const&, mvec2dp_u const&)>(move2dp),
            // pga
            sol::resolve<mvec2dp_u(mvec2dp_u const&, mvec2dp_u const&)>(move2dp),
            sol::resolve<mvec2dp(mvec2dp const&, mvec2dp_u const&)>(move2dp),
            // many objects by one motor
            [](sol::table const& t, mvec2dp_u const& M) {
                return apply_to_table(
                    t, M, [](auto const& x, auto const& V) { return move2dp(x, V); },
                    one_of<vec2dp, bivec2dp>{});
            }));

    pga.set_function(
        "move3dp",
        sol::overload(
            sol::resolve<vec3dp(vec3dp const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<bivec3dp(bivec3dp const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<trivec3dp(trivec3dp const&, mvec3dp_e const&)>(move3dp),
            // pga
            sol::resolve<mvec3dp_e(mvec3dp_e const&, mvec3dp_e const&)>(move3dp),
            sol::resolve<mvec3dp(mvec3dp const&, mvec3dp_e const&)>(move3dp),
            // many objects by one motor
            [](sol::table const& t, mvec3dp_e const& M) {
                return apply_to_table(
                    t, M, [](auto const& x, auto const& V) { return move3dp(x, V); },
                    one_of<vec3dp, bivec3dp, trivec3dp>{});
            }));

    ////////////////////////////////////////////////////////////////////////////////
    // dualization operations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("dual", sol::overload(sol::resolve<scalar3d(pscalar3d)>(dual),
                                           sol::resolve<vec3d(bivec3d const&)>(dual),
                                           sol::resolve<bivec3d(vec3d const&)>(dual),
                                           sol::resolve<pscalar3d(scalar3d)>(dual),
                                           sol::resolve<mvec3d_u(mvec3d_e const&)>(dual),
                                           sol::resolve<mvec3d_e(mvec3d_u const&)>(dual),
                                           sol::resolve<mvec3d(mvec3d const&)>(dual)));
    cga.set_function("dual", sol::overload(
                                 // cga
                                 sol::resolve<pscalar3dc(scalar3dc)>(dual),
                                 sol::resolve<quadvec3dc(vec3dc const&)>(dual),
                                 sol::resolve<trivec3dc(bivec3dc const&)>(dual),
                                 sol::resolve<bivec3dc(trivec3dc const&)>(dual),
                                 sol::resolve<vec3dc(quadvec3dc const&)>(dual),
                                 sol::resolve<scalar3dc(pscalar3dc)>(dual),
                                 sol::resolve<mvec3dc_u(mvec3dc_e const&)>(dual),
                                 sol::resolve<mvec3dc_e(mvec3dc_u const&)>(dual),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(dual)));

    ega.set_function("l_dual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(l_dual),
                                   sol::resolve<vec2d(vec2d const&)>(l_dual),
                                   sol::resolve<pscalar2d(scalar2d)>(l_dual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_dual),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_dual)));
    cga.set_function("l_dual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(l_dual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(l_dual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(l_dual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(l_dual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(l_dual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_dual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_dual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(l_dual)));
    sta.set_function("l_dual", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(l_dual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(l_dual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(l_dual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(l_dual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(l_dual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(l_dual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(l_dual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(l_dual)));

    ega.set_function("r_dual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(r_dual),
                                   sol::resolve<vec2d(vec2d const&)>(r_dual),
                                   sol::resolve<pscalar2d(scalar2d)>(r_dual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_dual),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_dual)));
    cga.set_function("r_dual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(r_dual),
                                   sol::resolve<trivec2dc(vec2dc const&)>(r_dual),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(r_dual),
                                   sol::resolve<vec2dc(trivec2dc const&)>(r_dual),
                                   sol::resolve<scalar2dc(pscalar2dc)>(r_dual),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_dual),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_dual),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(r_dual)));
    sta.set_function("r_dual", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(r_dual),
                                   sol::resolve<trivec4ds(vec4ds const&)>(r_dual),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(r_dual),
                                   sol::resolve<vec4ds(trivec4ds const&)>(r_dual),
                                   sol::resolve<scalar4ds(pscalar4ds)>(r_dual),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(r_dual),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(r_dual),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(r_dual)));

    // the un-duals: the inverse of the dual of the same handedness (sta4ds: below)
    ega.set_function("l_undual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(l_undual),
                                   sol::resolve<vec2d(vec2d const&)>(l_undual),
                                   sol::resolve<pscalar2d(scalar2d)>(l_undual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_undual),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_undual)));
    ega.set_function("r_undual",
                     sol::overload(sol::resolve<scalar2d(pscalar2d)>(r_undual),
                                   sol::resolve<vec2d(vec2d const&)>(r_undual),
                                   sol::resolve<pscalar2d(scalar2d)>(r_undual),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_undual),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_undual)));
    ega.set_function("undual",
                     sol::overload(sol::resolve<scalar3d(pscalar3d)>(undual),
                                   sol::resolve<vec3d(bivec3d const&)>(undual),
                                   sol::resolve<bivec3d(vec3d const&)>(undual),
                                   sol::resolve<pscalar3d(scalar3d)>(undual),
                                   sol::resolve<mvec3d_u(mvec3d_e const&)>(undual),
                                   sol::resolve<mvec3d_e(mvec3d_u const&)>(undual),
                                   sol::resolve<mvec3d(mvec3d const&)>(undual)));
    cga.set_function("l_undual", sol::overload(
                                     // cga
                                     sol::resolve<pscalar2dc(scalar2dc)>(l_undual),
                                     sol::resolve<trivec2dc(vec2dc const&)>(l_undual),
                                     sol::resolve<bivec2dc(bivec2dc const&)>(l_undual),
                                     sol::resolve<vec2dc(trivec2dc const&)>(l_undual),
                                     sol::resolve<scalar2dc(pscalar2dc)>(l_undual),
                                     sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_undual),
                                     sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_undual),
                                     sol::resolve<mvec2dc(mvec2dc const&)>(l_undual)));
    cga.set_function("r_undual", sol::overload(
                                     // cga
                                     sol::resolve<pscalar2dc(scalar2dc)>(r_undual),
                                     sol::resolve<trivec2dc(vec2dc const&)>(r_undual),
                                     sol::resolve<bivec2dc(bivec2dc const&)>(r_undual),
                                     sol::resolve<vec2dc(trivec2dc const&)>(r_undual),
                                     sol::resolve<scalar2dc(pscalar2dc)>(r_undual),
                                     sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_undual),
                                     sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_undual),
                                     sol::resolve<mvec2dc(mvec2dc const&)>(r_undual)));
    cga.set_function("undual", sol::overload(
                                   // cga
                                   sol::resolve<pscalar3dc(scalar3dc)>(undual),
                                   sol::resolve<quadvec3dc(vec3dc const&)>(undual),
                                   sol::resolve<trivec3dc(bivec3dc const&)>(undual),
                                   sol::resolve<bivec3dc(trivec3dc const&)>(undual),
                                   sol::resolve<vec3dc(quadvec3dc const&)>(undual),
                                   sol::resolve<scalar3dc(pscalar3dc)>(undual),
                                   sol::resolve<mvec3dc_u(mvec3dc_e const&)>(undual),
                                   sol::resolve<mvec3dc_e(mvec3dc_u const&)>(undual),
                                   sol::resolve<mvec3dc(mvec3dc const&)>(undual)));

    ////////////////////////////////////////////////////////////////////////////////
    // complement operations
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function("r_cmpl", sol::overload(
                                   // EGA 2D r_cmpl functions
                                   sol::resolve<pscalar2d(scalar2d)>(r_cmpl),
                                   sol::resolve<vec2d(vec2d const&)>(r_cmpl),
                                   sol::resolve<scalar2d(pscalar2d)>(r_cmpl),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(r_cmpl),
                                   sol::resolve<mvec2d(mvec2d const&)>(r_cmpl)));
    pga.set_function("r_cmpl", sol::overload(
                                   // PGA 3DP r_cmpl functions (8 total)
                                   sol::resolve<pscalar3dp(scalar3dp)>(r_cmpl),
                                   sol::resolve<trivec3dp(vec3dp const&)>(r_cmpl),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(r_cmpl),
                                   sol::resolve<vec3dp(trivec3dp const&)>(r_cmpl),
                                   sol::resolve<scalar3dp(pscalar3dp)>(r_cmpl),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(r_cmpl),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(r_cmpl),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(r_cmpl)));
    cga.set_function("r_cmpl", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(r_cmpl),
                                   sol::resolve<trivec2dc(vec2dc const&)>(r_cmpl),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(r_cmpl),
                                   sol::resolve<vec2dc(trivec2dc const&)>(r_cmpl),
                                   sol::resolve<scalar2dc(pscalar2dc)>(r_cmpl),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(r_cmpl),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(r_cmpl),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(r_cmpl)));
    sta.set_function("r_cmpl", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(r_cmpl),
                                   sol::resolve<trivec4ds(vec4ds const&)>(r_cmpl),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(r_cmpl),
                                   sol::resolve<vec4ds(trivec4ds const&)>(r_cmpl),
                                   sol::resolve<scalar4ds(pscalar4ds)>(r_cmpl),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(r_cmpl),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(r_cmpl),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(r_cmpl)));

    ega.set_function("l_cmpl", sol::overload(
                                   // EGA 2D l_cmpl functions
                                   sol::resolve<pscalar2d(scalar2d)>(l_cmpl),
                                   sol::resolve<vec2d(vec2d const&)>(l_cmpl),
                                   sol::resolve<scalar2d(pscalar2d)>(l_cmpl),
                                   sol::resolve<mvec2d_e(mvec2d_e const&)>(l_cmpl),
                                   sol::resolve<mvec2d(mvec2d const&)>(l_cmpl)));
    pga.set_function("l_cmpl", sol::overload(
                                   // PGA 3DP l_cmpl functions (8 total)
                                   sol::resolve<pscalar3dp(scalar3dp)>(l_cmpl),
                                   sol::resolve<trivec3dp(vec3dp const&)>(l_cmpl),
                                   sol::resolve<bivec3dp(bivec3dp const&)>(l_cmpl),
                                   sol::resolve<vec3dp(trivec3dp const&)>(l_cmpl),
                                   sol::resolve<scalar3dp(pscalar3dp)>(l_cmpl),
                                   sol::resolve<mvec3dp_u(mvec3dp_u const&)>(l_cmpl),
                                   sol::resolve<mvec3dp_e(mvec3dp_e const&)>(l_cmpl),
                                   sol::resolve<mvec3dp(mvec3dp const&)>(l_cmpl)));
    cga.set_function("l_cmpl", sol::overload(
                                   // cga
                                   sol::resolve<pscalar2dc(scalar2dc)>(l_cmpl),
                                   sol::resolve<trivec2dc(vec2dc const&)>(l_cmpl),
                                   sol::resolve<bivec2dc(bivec2dc const&)>(l_cmpl),
                                   sol::resolve<vec2dc(trivec2dc const&)>(l_cmpl),
                                   sol::resolve<scalar2dc(pscalar2dc)>(l_cmpl),
                                   sol::resolve<mvec2dc_e(mvec2dc_e const&)>(l_cmpl),
                                   sol::resolve<mvec2dc_u(mvec2dc_u const&)>(l_cmpl),
                                   sol::resolve<mvec2dc(mvec2dc const&)>(l_cmpl)));
    sta.set_function("l_cmpl", sol::overload(
                                   // sta
                                   sol::resolve<pscalar4ds(scalar4ds)>(l_cmpl),
                                   sol::resolve<trivec4ds(vec4ds const&)>(l_cmpl),
                                   sol::resolve<bivec4ds(bivec4ds const&)>(l_cmpl),
                                   sol::resolve<vec4ds(trivec4ds const&)>(l_cmpl),
                                   sol::resolve<scalar4ds(pscalar4ds)>(l_cmpl),
                                   sol::resolve<mvec4ds_u(mvec4ds_u const&)>(l_cmpl),
                                   sol::resolve<mvec4ds_e(mvec4ds_e const&)>(l_cmpl),
                                   sol::resolve<mvec4ds(mvec4ds const&)>(l_cmpl)));

    ega.set_function("cmpl", sol::overload(
                                 // EGA 3D cmpl functions
                                 sol::resolve<pscalar3d(scalar3d)>(cmpl),
                                 sol::resolve<bivec3d(vec3d const&)>(cmpl),
                                 sol::resolve<vec3d(bivec3d const&)>(cmpl),
                                 sol::resolve<scalar3d(pscalar3d)>(cmpl),
                                 sol::resolve<mvec3d_u(mvec3d_e const&)>(cmpl),
                                 sol::resolve<mvec3d_e(mvec3d_u const&)>(cmpl),
                                 sol::resolve<mvec3d(mvec3d const&)>(cmpl)));
    pga.set_function("cmpl", sol::overload(
                                 // PGA 2DP cmpl functions (7 total)
                                 sol::resolve<pscalar2dp(scalar2dp)>(cmpl),
                                 sol::resolve<bivec2dp(vec2dp const&)>(cmpl),
                                 sol::resolve<vec2dp(bivec2dp const&)>(cmpl),
                                 sol::resolve<scalar2dp(pscalar2dp)>(cmpl),
                                 sol::resolve<mvec2dp_u(mvec2dp_e const&)>(cmpl),
                                 sol::resolve<mvec2dp_e(mvec2dp_u const&)>(cmpl),
                                 sol::resolve<mvec2dp(mvec2dp const&)>(cmpl)));
    cga.set_function("cmpl", sol::overload(
                                 // cga
                                 sol::resolve<pscalar3dc(scalar3dc)>(cmpl),
                                 sol::resolve<quadvec3dc(vec3dc const&)>(cmpl),
                                 sol::resolve<trivec3dc(bivec3dc const&)>(cmpl),
                                 sol::resolve<bivec3dc(trivec3dc const&)>(cmpl),
                                 sol::resolve<vec3dc(quadvec3dc const&)>(cmpl),
                                 sol::resolve<scalar3dc(pscalar3dc)>(cmpl),
                                 sol::resolve<mvec3dc_u(mvec3dc_e const&)>(cmpl),
                                 sol::resolve<mvec3dc_e(mvec3dc_u const&)>(cmpl),
                                 sol::resolve<mvec3dc(mvec3dc const&)>(cmpl)));

    ////////////////////////////////////////////////////////////////////////////////
    // projections, rejections and reflections
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function(
        "project_onto",
        sol::overload(
            // EGA projection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(project_onto),
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(project_onto),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(project_onto),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(project_onto)));
    pga.set_function(
        "project_onto",
        sol::overload(
            // PGA 2DP projection functions
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(project_onto),
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(project_onto),
            // PGA 3DP projection functions
            sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(project_onto),
            sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(project_onto),
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(project_onto),
            // pga
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(project_onto)));
    sta.set_function(
        "project_onto",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(project_onto),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(project_onto),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(project_onto),
            sol::resolve<bivec4ds(bivec4ds const&, trivec4ds const&)>(project_onto)));

    ega.set_function(
        "reject_from",
        sol::overload(
            // EGA rejection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(reject_from),
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(reject_from),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(reject_from),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(reject_from)));
    pga.set_function(
        "reject_from",
        sol::overload(
            // PGA 2DP rejection functions
            sol::resolve<vec2dp(vec2dp const&, vec2dp const&)>(reject_from),
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(reject_from),
            // PGA 3DP rejection functions
            sol::resolve<vec3dp(vec3dp const&, vec3dp const&)>(reject_from),
            sol::resolve<vec3dp(vec3dp const&, bivec3dp const&)>(reject_from),
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(reject_from),
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(reject_from)));
    sta.set_function(
        "reject_from",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reject_from),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(reject_from),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(reject_from),
            sol::resolve<bivec4ds(bivec4ds const&, trivec4ds const&)>(reject_from)));

    ega.set_function(
        "reflect_on",
        sol::overload(
            // EGA 2D reflection functions
            sol::resolve<vec2d(vec2d const&, vec2d const&)>(reflect_on),
            // EGA 3D reflection functions
            sol::resolve<vec3d(vec3d const&, vec3d const&)>(reflect_on),
            sol::resolve<vec3d(vec3d const&, bivec3d const&)>(reflect_on),
            sol::resolve<bivec3d(bivec3d const&, bivec3d const&)>(reflect_on)));
    pga.set_function(
        "reflect_on",
        sol::overload(
            // PGA 2DP reflection functions
            sol::resolve<vec2dp(vec2dp const&, bivec2dp const&)>(reflect_on),
            sol::resolve<bivec2dp(bivec2dp const&, bivec2dp const&)>(reflect_on),
            // PGA 3DP reflection functions
            sol::resolve<vec3dp(vec3dp const&, trivec3dp const&)>(reflect_on),
            sol::resolve<bivec3dp(bivec3dp const&, trivec3dp const&)>(reflect_on),
            sol::resolve<trivec3dp(trivec3dp const&, trivec3dp const&)>(reflect_on)));
    sta.set_function(
        "reflect_on",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reflect_on),
            sol::resolve<vec4ds(vec4ds const&, trivec4ds const&)>(reflect_on),
            sol::resolve<vec4ds(vec4ds const&, bivec4ds const&)>(reflect_on),
            sol::resolve<bivec4ds(bivec4ds const&, bivec4ds const&)>(reflect_on)));

    ega.set_function(
        "reflect_on_vec",
        sol::overload(sol::resolve<vec2d(vec2d const&, vec2d const&)>(reflect_on_vec),
                      sol::resolve<vec3d(vec3d const&, vec3d const&)>(reflect_on_vec)));
    sta.set_function(
        "reflect_on_vec",
        sol::overload(
            // sta
            sol::resolve<vec4ds(vec4ds const&, vec4ds const&)>(reflect_on_vec)));

    ////////////////////////////////////////////////////////////////////////////////
    // testing for congruence
    ////////////////////////////////////////////////////////////////////////////////

    ega.set_function(
        "is_congruent",
        sol::overload(
            // EGA 2D congruence (with explicit tolerance)
            sol::resolve<bool(scalar2d, scalar2d, value_t)>(is_congruent),
            sol::resolve<bool(vec2d const&, vec2d const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2d, pscalar2d, value_t)>(is_congruent),
            // EGA 2D congruence (with default tolerance)
            [](scalar2d a, scalar2d b) { return is_congruent(a, b); },
            [](vec2d const& a, vec2d const& b) { return is_congruent(a, b); },
            [](pscalar2d a, pscalar2d b) { return is_congruent(a, b); },
            // EGA 3D congruence (with explicit tolerance)
            sol::resolve<bool(scalar3d, scalar3d, value_t)>(is_congruent),
            sol::resolve<bool(vec3d const&, vec3d const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3d const&, bivec3d const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar3d, pscalar3d, value_t)>(is_congruent),
            // EGA 3D congruence (with default tolerance)
            [](scalar3d a, scalar3d b) { return is_congruent(a, b); },
            [](vec3d const& a, vec3d const& b) { return is_congruent(a, b); },
            [](bivec3d const& a, bivec3d const& b) { return is_congruent(a, b); },
            [](pscalar3d a, pscalar3d b) { return is_congruent(a, b); }));
    // is a pga3dp bivector a line at all? (Pluecker condition; 3d has no such question)
    pga.set_function(
        "is_simple",
        sol::overload([](bivec3dp const& B) { return is_simple(B); },
                      sol::resolve<bool(bivec3dp const&, value_t)>(is_simple)));

    pga.set_function(
        "is_congruent",
        sol::overload(
            // PGA 2DP congruence (with explicit tolerance)
            sol::resolve<bool(scalar2dp, scalar2dp, value_t)>(is_congruent),
            sol::resolve<bool(vec2dp const&, vec2dp const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec2dp const&, bivec2dp const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2dp, pscalar2dp, value_t)>(is_congruent),
            // PGA 2DP congruence (with default tolerance)
            [](scalar2dp a, scalar2dp b) { return is_congruent(a, b); },
            [](vec2dp const& a, vec2dp const& b) { return is_congruent(a, b); },
            [](bivec2dp const& a, bivec2dp const& b) { return is_congruent(a, b); },
            [](pscalar2dp a, pscalar2dp b) { return is_congruent(a, b); },
            // PGA 3DP congruence (with explicit tolerance)
            sol::resolve<bool(scalar3dp, scalar3dp, value_t)>(is_congruent),
            sol::resolve<bool(vec3dp const&, vec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3dp const&, bivec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec3dp const&, trivec3dp const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar3dp, pscalar3dp, value_t)>(is_congruent),
            // PGA 3DP congruence (with default tolerance)
            [](scalar3dp a, scalar3dp b) { return is_congruent(a, b); },
            [](vec3dp const& a, vec3dp const& b) { return is_congruent(a, b); },
            [](bivec3dp const& a, bivec3dp const& b) { return is_congruent(a, b); },
            [](trivec3dp const& a, trivec3dp const& b) { return is_congruent(a, b); },
            [](pscalar3dp a, pscalar3dp b) { return is_congruent(a, b); }));
    cga.set_function(
        "is_congruent",
        sol::overload(
            // cga
            sol::resolve<bool(scalar2dc, scalar2dc, value_t)>(is_congruent),
            sol::resolve<bool(vec2dc const&, vec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec2dc const&, bivec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec2dc const&, trivec2dc const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar2dc, pscalar2dc, value_t)>(is_congruent),
            sol::resolve<bool(scalar3dc, scalar3dc, value_t)>(is_congruent),
            sol::resolve<bool(vec3dc const&, vec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec3dc const&, bivec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec3dc const&, trivec3dc const&, value_t)>(is_congruent),
            sol::resolve<bool(quadvec3dc const&, quadvec3dc const&, value_t)>(
                is_congruent),
            sol::resolve<bool(pscalar3dc, pscalar3dc, value_t)>(is_congruent)));
    sta.set_function(
        "is_congruent",
        sol::overload(
            // sta
            sol::resolve<bool(scalar4ds, scalar4ds, value_t)>(is_congruent),
            sol::resolve<bool(vec4ds const&, vec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(bivec4ds const&, bivec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(trivec4ds const&, trivec4ds const&, value_t)>(is_congruent),
            sol::resolve<bool(pscalar4ds, pscalar4ds, value_t)>(is_congruent)));
}
