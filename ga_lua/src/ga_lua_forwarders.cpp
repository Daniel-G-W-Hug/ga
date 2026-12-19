// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

// ga_lua_forwarders.cpp -- functions defined in Lua itself, over the bound ones

#include "ga_lua.hpp"

////////////////////////////////////////////////////////////////////////////////
// Lua-level forwarders for the PGA contraction / expansion / projection /
// distance products. These are generic C++ `if constexpr` templates that cannot
// be bound by sol::resolve, so - exactly as the Python wrapper does in
// ga_py/python/ga_py/__init__.py - they are defined as thin Lua functions over the
// already-registered primitives (rwdg, wdg, the bulk/weight duals, unitize, the
// norms, att, gr). One definition works for every operand type because those
// primitives are themselves overloaded.
//
// pga2dp is odd-dimensional (single bulk_dual / weight_dual); pga3dp is
// even-dimensional (left/right l_bulk_dual / r_bulk_dual / l_weight_dual /
// r_weight_dual). The contraction/expansion side must match the operand side.
////////////////////////////////////////////////////////////////////////////////
void register_forwarders(sol::state& lua)
{
    // These live in the per-algebra tables, like every other operation and like
    // ga_py's pga.* / sta.* -- and every call INSIDE them must be qualified too:
    // after the move to per-algebra tables nothing is global any more, so an
    // unqualified rwdg() here is a nil call at RUNTIME. No input script exercises
    // these forwarders, so only calling them catches it
    // (ga_lua/input/test_forwarders.lua).
    lua.script(R"lua(
        -- PGA 2dp bulk/weight contractions:  rwdg(dual(a), b) / rwdg(a, dual(b))
        function pga.l_bulk_contract2dp(a, b)   return pga.rwdg(pga.bulk_dual(a), b)   end
        function pga.l_weight_contract2dp(a, b) return pga.rwdg(pga.weight_dual(a), b) end
        function pga.r_bulk_contract2dp(a, b)   return pga.rwdg(a, pga.bulk_dual(b))   end
        function pga.r_weight_contract2dp(a, b) return pga.rwdg(a, pga.weight_dual(b)) end

        -- PGA 2dp bulk/weight expansions:  wdg(dual(a), b) / wdg(a, dual(b))
        function pga.l_bulk_expand2dp(a, b)   return pga.wdg(pga.bulk_dual(a), b)   end
        function pga.l_weight_expand2dp(a, b) return pga.wdg(pga.weight_dual(a), b) end
        function pga.r_bulk_expand2dp(a, b)   return pga.wdg(a, pga.bulk_dual(b))   end
        function pga.r_weight_expand2dp(a, b) return pga.wdg(a, pga.weight_dual(b)) end

        -- PGA 3dp bulk/weight contractions (left/right complement variants)
        function pga.l_bulk_contract3dp(a, b)
            return pga.rwdg(pga.l_bulk_dual(a), b)
        end
        function pga.l_weight_contract3dp(a, b)
            return pga.rwdg(pga.l_weight_dual(a), b)
        end
        function pga.r_bulk_contract3dp(a, b)
            return pga.rwdg(a, pga.r_bulk_dual(b))
        end
        function pga.r_weight_contract3dp(a, b)
            return pga.rwdg(a, pga.r_weight_dual(b))
        end

        -- PGA 3dp bulk/weight expansions
        function pga.l_bulk_expand3dp(a, b)   return pga.wdg(pga.l_bulk_dual(a), b)   end
        function pga.l_weight_expand3dp(a, b) return pga.wdg(pga.l_weight_dual(a), b) end
        function pga.r_bulk_expand3dp(a, b)   return pga.wdg(a, pga.r_bulk_dual(b))   end
        function pga.r_weight_expand3dp(a, b) return pga.wdg(a, pga.r_weight_dual(b)) end

        -- NOTE what is NOT here any more: the projection / antiprojection families
        -- and dist2dp / dist3dp used to be reimplemented in this prelude. They are
        -- bound from C++ now (see "projections, antiprojections and distances"
        -- above), because their bodies carry a threshold, a blade-target guard and
        -- an if-constexpr dispatch that a prelude can only reproduce by copying
        -- constants -- and when it did, it drifted. What stays here is the other
        -- kind: each function below is a one-line composition of already-bound
        -- primitives, identical to its C++ body, so it cannot drift, and it covers
        -- every grade pair the composed rwdg / wdg / dual accept.

        -- STA4D expansions (generic C++ templates, mirroring ga_py's forwarders):
        --   l_expand4ds(a,b) = wdg(l_dual(a), b) ;  r_expand4ds(a,b) = wdg(a, r_dual(b))
        function sta.l_expand4ds(a, b) return sta.wdg(sta.l_dual(a), b) end
        function sta.r_expand4ds(a, b) return sta.wdg(a, sta.r_dual(b)) end

        -- CGA expansions (generic C++ templates, mirroring ga_py's forwarders); the
        -- 5d algebra takes the one dual for both sides, as its C++ forms do:
        --   l_expand2dc(a,b) = wdg(l_dual(a), b) ;  r_expand2dc(a,b) = wdg(a, r_dual(b))
        --   l_expand3dc(a,b) = wdg(dual(a), b)   ;  r_expand3dc(a,b) = wdg(a, dual(b))
        function cga.l_expand2dc(a, b) return cga.wdg(cga.l_dual(a), b) end
        function cga.r_expand2dc(a, b) return cga.wdg(a, cga.r_dual(b)) end
        function cga.l_expand3dc(a, b) return cga.wdg(cga.dual(a), b) end
        function cga.r_expand3dc(a, b) return cga.wdg(a, cga.dual(b)) end
    )lua");
}
