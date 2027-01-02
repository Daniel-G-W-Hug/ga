#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "fmt/ga_fmt_cga.hpp"            // CGA type formatters
#include "fmt/ga_fmt_core.hpp"           // Core infrastructure
#include "fmt/ga_fmt_ega.hpp"            // EGA type formatters
#include "fmt/ga_fmt_geodesics.hpp"      // Geodesics formatters
#include "fmt/ga_fmt_linear_maps.hpp"    // Linear map and camera formatters
#include "fmt/ga_fmt_magnetostatics.hpp" // Magnetostatics formatters
#include "fmt/ga_fmt_mechanics.hpp"      // Mechanics type formatters (Inertia)
#include "fmt/ga_fmt_orbits.hpp"         // Orbit formatters
#include "fmt/ga_fmt_pga.hpp"            // PGA type formatters
#include "fmt/ga_fmt_sta.hpp"            // STA type formatters

/////////////////////////////////////////////////////////////////////////////////////////
// Unified formatting support for all GA library types (backward compatibility)
// This file maintains compatibility with existing includes while providing
// the option to use more granular includes for better compilation performance
/////////////////////////////////////////////////////////////////////////////////////////

// For new code, consider using the more specific includes:
// - #include "detail/fmt/ga_fmt_core.hpp" // Core infrastructure only
//
// - #include "detail/fmt/ga_fmt_cga.hpp"  // CGA types only
// - #include "detail/fmt/ga_fmt_ega.hpp"  // EGA types only
// - #include "detail/fmt/ga_fmt_pga.hpp"  // PGA types only
// - #include "detail/fmt/ga_fmt_sta.hpp"  // STA types only
//
// Usage examples:
//
// bivec3d p{1.0, 2.0, 3.0};
// fmt::print(" p = {}\n", p);
//
// std::vector<BiVec3d<double>> vp1{{1.0, 1.0, 1.0}, {1.5, 2.0, 3.0}};
// fmt::print(" vp1 = {}\n", fmt::join(vp1, ", "));