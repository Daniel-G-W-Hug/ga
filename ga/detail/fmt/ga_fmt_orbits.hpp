#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <string>

#include "fmt/format.h"

// Pull in the orbit functionality
#include "../../ga_usr_orbits.hpp"

////////////////////////////////////////////////////////////////////////////////
// Formatters for the orbit types (ga_usr_orbits.hpp), which includes this header
// itself -- the types must be complete before the specializations below.
//
// The format spec is forwarded to the members, so "{:.3f}" etc. work as they do for
// the GA types.
////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// the part of a format string between ':' and '}', kept to format each member with
struct orbits_spec {

    fmt::string_view spec{};

    constexpr auto parse(fmt::format_parse_context& ctx) -> decltype(ctx.begin())
    {
        auto const begin = ctx.begin();
        auto it = begin;
        while (it != ctx.end() && *it != '}')
            ++it;
        spec = fmt::string_view(begin, static_cast<size_t>(it - begin));
        return it;
    }

    std::string child() const { return fmt::format("{{:{}}}", spec); }
};

} // namespace hd::ga::detail

template <> struct fmt::formatter<hd::ga::orbit_state> : hd::ga::detail::orbits_spec {

    template <typename FormatContext>
    auto format(hd::ga::orbit_state const& s, FormatContext& ctx) const
    {
        auto const c = child();
        auto out = fmt::format_to(ctx.out(), "orbit_state(x = ");
        out = fmt::format_to(out, fmt::runtime(c), s.x);
        out = fmt::format_to(out, " m, v = ");
        out = fmt::format_to(out, fmt::runtime(c), s.v);
        out = fmt::format_to(out, " m/s, t = ");
        out = fmt::format_to(out, fmt::runtime(c), s.t);
        return fmt::format_to(out, " s)");
    }
};

template <> struct fmt::formatter<hd::ga::kepler_elements> : hd::ga::detail::orbits_spec {

    template <typename FormatContext>
    auto format(hd::ga::kepler_elements const& el, FormatContext& ctx) const
    {
        auto const c = child();
        auto out = fmt::format_to(ctx.out(), "kepler_elements(a = ");
        out = fmt::format_to(out, fmt::runtime(c), el.a);
        out = fmt::format_to(out, " m, e = ");
        out = fmt::format_to(out, fmt::runtime(c), el.e);
        out = fmt::format_to(out, ", i = ");
        out = fmt::format_to(out, fmt::runtime(c), el.i);
        out = fmt::format_to(out, " rad, raan = ");
        out = fmt::format_to(out, fmt::runtime(c), el.raan);
        out = fmt::format_to(out, " rad, argp = ");
        out = fmt::format_to(out, fmt::runtime(c), el.argp);
        out = fmt::format_to(out, " rad, nu = ");
        out = fmt::format_to(out, fmt::runtime(c), el.nu);
        return fmt::format_to(out, " rad)");
    }
};

template <> struct fmt::formatter<hd::ga::look_angle> : hd::ga::detail::orbits_spec {

    template <typename FormatContext>
    auto format(hd::ga::look_angle const& la, FormatContext& ctx) const
    {
        auto const c = child();
        auto out = fmt::format_to(ctx.out(), "look_angle(azimuth = ");
        out = fmt::format_to(out, fmt::runtime(c), la.azimuth);
        out = fmt::format_to(out, " rad, elevation = ");
        out = fmt::format_to(out, fmt::runtime(c), la.elevation);
        out = fmt::format_to(out, " rad, range = ");
        out = fmt::format_to(out, fmt::runtime(c), la.range);
        return fmt::format_to(out, " m)");
    }
};

template <> struct fmt::formatter<hd::ga::ks_state> : hd::ga::detail::orbits_spec {

    template <typename FormatContext>
    auto format(hd::ga::ks_state const& k, FormatContext& ctx) const
    {
        auto const c = child();
        auto out = fmt::format_to(ctx.out(), "ks_state(U = ");
        out = fmt::format_to(out, fmt::runtime(c), k.U);
        out = fmt::format_to(out, ", Up = ");
        out = fmt::format_to(out, fmt::runtime(c), k.Up);
        out = fmt::format_to(out, ", E = ");
        out = fmt::format_to(out, fmt::runtime(c), k.E);
        out = fmt::format_to(out, " m^2/s^2, tau = ");
        out = fmt::format_to(out, fmt::runtime(c), k.tau);
        return fmt::format_to(out, " s)");
    }
};
