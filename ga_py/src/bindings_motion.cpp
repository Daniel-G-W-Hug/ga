// Hand-written bindings for smooth motions (ga/ga_usr_motion_curves.hpp) and for motions
// built from parts with their own laws of time (ga/ga_usr_motion_laws.hpp).
//
// Why hand-written: the curve, the path and the state are class templates over the
// dimension with member functions, time_law has private data, and the functions take or
// return these types, so the generator drops all of them. Only the enumeration
// curve_ends, which it can bind, comes from the generated layer.
//
// Where they are: what belongs to an algebra in ga_py.pga, under the C++ names with their
// suffix 2dp / 3dp; law_state and time_law, which know of no algebra, in ga_py. `compose`
// joins the overloads of the linear maps, which the generated layer has registered
// before.

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <fmt/format.h>

#include <stdexcept>
#include <string>
#include <vector>

#include "ga/ga_pga.hpp"

namespace nb = nanobind;
using namespace nb::literals;
using namespace hd::ga;
using namespace hd::ga::pga;

namespace {

template <int D> std::string suffix() { return (D == 2) ? "2dp" : "3dp"; }

// x through its fmt formatter, with the format specification if there is one
template <typename X> std::string text(X const& x, std::string const& spec)
{
    if (spec.empty()) return fmt::format("{}", x);
    return fmt::format(fmt::runtime("{:" + spec + "}"), x);
}

// __repr__, __str__ and __format__ from describe(x, spec), which applies the
// specification to every number it prints
template <typename C, typename Describe>
void add_format(nb::class_<C>& cls, Describe describe)
{
    cls.def("__repr__", [describe](C const& x) { return describe(x, ""); })
        .def("__str__", [describe](C const& x) { return describe(x, ""); })
        .def("__format__", [describe](C const& x, std::string const& spec) {
            try {
                return describe(x, spec);
            }
            catch (fmt::format_error const& err) {
                throw std::invalid_argument(err.what());
            }
        });
}

// what the plane and space have in common
template <int D> void bind_motion(nb::module_& pga)
{
    using curve = motion_curve<D>;
    using state = motion_state<D>;
    using path = motion_path<D>;
    using motor = typename curve::motor_type;
    using twist = typename curve::twist_type;
    using point = typename path::point_type;

    auto states = nb::class_<state>(
                      pga, ("motion_state" + suffix<D>()).c_str(),
                      "The pose of a motion at one time, a motor, with the twist in the "
                      "body frame and the rate of the twist.")
                      .def(
                          "__init__",
                          [](state* self, motor const& pose, twist const& omega,
                             twist const& rate) { new (self) state{pose, omega, rate}; },
                          "pose"_a, "twist"_a = twist{}, "accel"_a = twist{})
                      .def_rw("pose", &state::pose)
                      .def_rw("twist", &state::twist)
                      .def_rw("accel", &state::accel);
    add_format(states, [](state const& s, std::string const& spec) {
        return "motion_state" + suffix<D>() + "(pose=" + text(s.pose, spec) +
               ", twist=" + text(s.twist, spec) + ", accel=" + text(s.accel, spec) + ")";
    });

    auto curves =
        nb::class_<curve>(
            pga, ("motion_curve" + suffix<D>()).c_str(),
            "A smooth motion through given poses (motors), each at its time: pose, twist "
            "and "
            "the twist's rate are continuous. It depends neither on the world frame nor "
            "on "
            "the point of the body that carries its frame. Raises ValueError for fewer "
            "than "
            "two poses, times that do not increase and a pose that is no motor.")
            .def(nb::init<std::vector<value_t>, std::vector<motor> const&, curve_ends>(),
                 "times"_a, "poses"_a, "ends"_a,
                 "the ends free, at rest, or closed to a loop (the last pose the first "
                 "one)")
            .def(nb::init<std::vector<value_t>, std::vector<motor> const&, twist const&,
                          twist const&>(),
                 "times"_a, "poses"_a, "first"_a, "last"_a,
                 "with the body twists at the first and the last pose given")
            .def(nb::init<std::vector<value_t>, std::vector<motor> const&,
                          std::vector<twist>>(),
                 "times"_a, "poses"_a, "twists"_a,
                 "with the body twist at every pose given: the twist is continuous, its "
                 "rate "
                 "is not")
            .def("at", &curve::at, "t"_a,
                 "the motion_state at the time t; of a closed curve at any time, lap "
                 "after "
                 "lap")
            .def("t_begin", &curve::t_begin)
            .def("t_end", &curve::t_end)
            .def("times", &curve::times)
            .def("twists", &curve::twists, "the body twists at the poses")
            .def("is_closed", &curve::is_closed);
    add_format(curves, [](curve const& c, std::string const& spec) {
        return "motion_curve" + suffix<D>() + "(" + std::to_string(c.times().size()) +
               " poses, t = " + text(c.t_begin(), spec) + " .. " + text(c.t_end(), spec) +
               (c.is_closed() ? ", closed)" : ")");
    });

    auto paths =
        nb::class_<path>(pga, ("motion_path" + suffix<D>()).c_str(),
                         "A motion curve by the distance that a point of the body "
                         "travels, its origin if "
                         "none is given. The curve's own times shape the way only.")
            .def(nb::init<curve, point const&>(), "curve"_a,
                 "point"_a = hd::ga::detail::motion_algebra<D>::origin())
            .def(
                "length", [](path const& p) { return p.length(); },
                "of the whole curve, of one lap if it is closed")
            .def(
                "at", [](path const& p, value_t distance) { return p.at(distance); },
                "distance"_a,
                "the motion_state by the distance: twist and accel per unit of it")
            .def(
                "at", [](path const& p, law_state const& law) { return p.at(law); },
                "law"_a,
                "the motion_state in time, the distance and its rates from a law_state")
            .def("time_at", &path::time_at, "distance"_a,
                 "the curve's time at which the point has travelled the distance")
            .def("curve", &path::curve, nb::rv_policy::reference_internal)
            .def("point", &path::point, nb::rv_policy::copy);
    add_format(paths, [](path const& p, std::string const& spec) {
        return "motion_path" + suffix<D>() + "(" +
               std::to_string(p.curve().times().size()) + " poses, length " +
               text(p.length(), spec) + (p.curve().is_closed() ? ", closed)" : ")");
    });

    pga.def(
        "resting", [](motor const& M) { return resting(M); }, "M"_a,
        "a pose that stays, as a motion_state");
    pga.def(
        "compose", [](state const& A, state const& B) { return compose(A, B); }, "A"_a,
        "B"_a,
        "the motion B in the frame that A carries: the pose first B, then A, with the "
        "twist and its rate");
    pga.def(
        "timed", [](state const& s, law_state const& u) { return timed(s, u); }, "s"_a,
        "u"_a, "the motion s, taken at u.value, run by the law_state u");
    pga.def(
        "velocity_at", [](state const& s, point const& X) { return velocity_at(s, X); },
        "s"_a, "X"_a,
        "the velocity of the body's point X (body frame, unitized), a direction in the "
        "world frame");
    pga.def(
        "acceleration_at",
        [](state const& s, point const& X) { return acceleration_at(s, X); }, "s"_a,
        "X"_a, "the acceleration of the body's point X, a direction in the world frame");
}

} // namespace

void bind_motion_curves(nb::module_& top, nb::module_& pga)
{
    auto law_states =
        nb::class_<law_state>(
            top, "law_state",
            "A number that changes in time, at one time: its value, its "
            "rate and its acceleration.")
            .def(
                "__init__",
                [](law_state* self, value_t value, value_t rate, value_t accel) {
                    new (self) law_state{value, rate, accel};
                },
                "value"_a = 0.0, "rate"_a = 0.0, "accel"_a = 0.0)
            .def_rw("value", &law_state::value)
            .def_rw("rate", &law_state::rate)
            .def_rw("accel", &law_state::accel)
            .def("offset_by", &law_state::offset_by, "start"_a,
                 "the same from another start");
    add_format(law_states, [](law_state const& u, std::string const& spec) {
        return "law_state(value=" + text(u.value, spec) + ", rate=" + text(u.rate, spec) +
               ", accel=" + text(u.accel, spec) + ")";
    });

    auto laws =
        nb::class_<time_law>(
            top, "time_law",
            "How an angle or a distance runs in time, from standstill to "
            "standstill with a continuous acceleration: made by in_time or "
            "at_speed.")
            .def_static("in_time", &time_law::in_time, "distance"_a, "duration"_a,
                        "over the distance in the duration, the minimum-jerk step")
            .def_static(
                "at_speed", &time_law::at_speed, "distance"_a, "speed"_a, "ramp"_a,
                "over the distance at a constant speed, reached and left within ramp")
            .def("at", &time_law::at, "t"_a,
                 "the law_state at the time t; before the begin and after the end it "
                 "holds "
                 "the value there")
            .def("duration", &time_law::duration)
            .def("distance", &time_law::distance);
    add_format(laws, [](time_law const& law, std::string const& spec) {
        return "time_law(distance=" + text(law.distance(), spec) +
               ", duration=" + text(law.duration(), spec) + ")";
    });

    bind_motion<2>(pga);
    bind_motion<3>(pga);

    // the parts, each an argument type of its own algebra
    char const* const turning_doc = "the turn about a fixed line (pga3dp) or point "
                                    "(pga2dp) by the angle of a law_state";
    pga.def(
        "turning", [](bivec3dp const& l, law_state const& u) { return turning(l, u); },
        "line"_a, "angle"_a, turning_doc);
    pga.def(
        "turning", [](vec2dp const& P, law_state const& u) { return turning(P, u); },
        "point"_a, "angle"_a, turning_doc);
    char const* const shifting_doc =
        "the translation along a direction by the distance of a law_state";
    pga.def(
        "shifting", [](vec3dp const& d, law_state const& u) { return shifting(d, u); },
        "direction"_a, "distance"_a, shifting_doc);
    pga.def(
        "shifting", [](vec2dp const& d, law_state const& u) { return shifting(d, u); },
        "direction"_a, "distance"_a, shifting_doc);
    char const* const located_doc = "the translation that puts the origin to p, with the "
                                    "velocity v and the acceleration a";
    pga.def(
        "located",
        [](vec3d const& p, vec3d const& v, vec3d const& a) { return located(p, v, a); },
        "p"_a, "v"_a = vec3d{}, "a"_a = vec3d{}, located_doc);
    pga.def(
        "located",
        [](vec2d const& p, vec2d const& v, vec2d const& a) { return located(p, v, a); },
        "p"_a, "v"_a = vec2d{}, "a"_a = vec2d{}, located_doc);
}
