#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <string>

#include "fmt/format.h"

// Pull in the linear maps
#include "../../ga_usr_linear_maps.hpp"

////////////////////////////////////////////////////////////////////////////////
// Formatters for the linear maps and the camera (ga_usr_linear_maps.hpp), which
// includes this header itself -- the types must be complete before the specializations
// below. A map prints as its matrix, a list of rows (column j the image of e_j):
//
//     LinearMap3dp([[2, 1, 0, 3], [0, 1, 4, 1], [1, 0, 1, 2], [0.5, 0, 0, 1]])
//
// The format spec is forwarded to every entry, so "{:.3f}" etc. work as they do for the
// GA types.
////////////////////////////////////////////////////////////////////////////////

namespace hd::ga::detail {

// the part of a format string between ':' and '}', kept to format each entry with
struct linear_maps_spec {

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

    // name([[row 0], [row 1], ...]), each entry formatted with the spec
    template <typename Out, typename Matrix>
    Out write_matrix(Out out, char const* name, Matrix const& m) const
    {
        std::string const c = fmt::format("{{:{}}}", spec);
        out = fmt::format_to(out, "{}([", name);
        for (size_t i = 0; i < m.size(); ++i) {
            out = fmt::format_to(out, "{}[", i == 0 ? "" : ", ");
            for (size_t j = 0; j < m[i].size(); ++j) {
                if (j > 0) out = fmt::format_to(out, ", ");
                out = fmt::format_to(out, fmt::runtime(c), m[i][j]);
            }
            out = fmt::format_to(out, "]");
        }
        return fmt::format_to(out, "])");
    }
};

} // namespace hd::ga::detail

template <typename T>
struct fmt::formatter<hd::ga::pga::LinearMap3dp<T>> : hd::ga::detail::linear_maps_spec {

    template <typename FormatContext>
    auto format(hd::ga::pga::LinearMap3dp<T> const& f, FormatContext& ctx) const
    {
        return write_matrix(ctx.out(), "LinearMap3dp", hd::ga::pga::grade_matrix<1>(f));
    }
};

template <typename T>
struct fmt::formatter<hd::ga::pga::LinearMap2dp<T>> : hd::ga::detail::linear_maps_spec {

    template <typename FormatContext>
    auto format(hd::ga::pga::LinearMap2dp<T> const& f, FormatContext& ctx) const
    {
        return write_matrix(ctx.out(), "LinearMap2dp", hd::ga::pga::grade_matrix<1>(f));
    }
};

template <typename T>
struct fmt::formatter<hd::ga::ega::LinearMap3d<T>> : hd::ga::detail::linear_maps_spec {

    template <typename FormatContext>
    auto format(hd::ga::ega::LinearMap3d<T> const& f, FormatContext& ctx) const
    {
        return write_matrix(ctx.out(), "LinearMap3d", hd::ga::ega::grade_matrix<1>(f));
    }
};

template <typename T>
struct fmt::formatter<hd::ga::pga::Camera3dp<T>> : hd::ga::detail::linear_maps_spec {

    template <typename FormatContext>
    auto format(hd::ga::pga::Camera3dp<T> const& c, FormatContext& ctx) const
    {
        return write_matrix(ctx.out(), "Camera3dp", c.matrix());
    }
};
