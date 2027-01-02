#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <stdexcept> // std::invalid_argument
#include <vector>    // std::vector

#include "ga_lua.hpp"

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
