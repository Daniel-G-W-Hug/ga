#pragma once

// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <cstddef> // std::size_t
#include <vector>  // std::vector

#include "fmt/format.h"

// Pull in the finite-difference and quadrature types
#include "../../ga_usr_fd.hpp"

////////////////////////////////////////////////////////////////////////////////
// Formatter for the quadrature rule of ga_usr_fd.hpp, which includes this header
// itself at its end -- the type must be complete before the specialization below.
//
// The format spec is forwarded to the numbers, so "{:.3f}" etc. work as they do for
// the GA types.
////////////////////////////////////////////////////////////////////////////////

template <> struct fmt::formatter<hd::ga::quadrature_rule> {

    fmt::string_view spec_{};

    constexpr auto parse(format_parse_context& ctx) -> decltype(ctx.begin())
    {
        auto const begin = ctx.begin();
        auto it = begin;
        while (it != ctx.end() && *it != '}')
            ++it;
        spec_ = fmt::string_view(begin, static_cast<size_t>(it - begin));
        return it;
    }

    template <typename FormatContext>
    auto format(hd::ga::quadrature_rule const& x, FormatContext& ctx) const
    {
        auto const child = fmt::format("{{:{}}}", spec_);
        auto list = [&](auto out, std::vector<double> const& v) {
            out = fmt::format_to(out, "[");
            for (std::size_t i = 0; i < v.size(); ++i) {
                if (i > 0) out = fmt::format_to(out, ", ");
                out = fmt::format_to(out, fmt::runtime(child), v[i]);
            }
            return fmt::format_to(out, "]");
        };

        auto out =
            fmt::format_to(ctx.out(), "quadrature_rule(order = {}, nodes = ", x.order);
        out = list(out, x.nodes);
        out = fmt::format_to(out, ", weights = ");
        out = list(out, x.weights);
        if (!x.d_nodes.empty()) {
            out = fmt::format_to(out, ", d_nodes = ");
            out = list(out, x.d_nodes);
            out = fmt::format_to(out, ", d_weights = ");
            out = list(out, x.d_weights);
        }
        return fmt::format_to(out, ")");
    }
};
