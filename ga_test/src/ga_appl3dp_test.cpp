// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include "doctest/doctest.h"

// Include PGA3DP application test files.
// IMPORTANT: doctest runs test suites ordered by filename (--order-by=file default).
// Any new header added here must be named so that it appears at the correct position
// in alphabetical order to preserve the intended test execution sequence:
//   ga_appl3dp_3d_cmp_test.hpp   ('3' < 'a') -> comparison tests first
//   ga_appl3dp_appl_test.hpp     ('a' < 'p') -> application tests second
//   ga_appl3dp_mechanics_test.hpp              -> physics tests
// The API, formatting, friction, hinged pair, impact, landing and preconditions headers
// ('api', 'fmt', 'friction', 'hinged_pair', 'impact', 'landing', 'preconditions') need no
// particular position.
#include "ga_appl3dp_3d_cmp_test.hpp"
#include "ga_appl3dp_api_test.hpp"
#include "ga_appl3dp_appl_test.hpp"
#include "ga_appl3dp_fmt_test.hpp"
#include "ga_appl3dp_friction_test.hpp"
#include "ga_appl3dp_hinged_pair_test.hpp"
#include "ga_appl3dp_impact_test.hpp"
#include "ga_appl3dp_landing_test.hpp"
#include "ga_appl3dp_lift_off_test.hpp"
#include "ga_appl3dp_literature_test.hpp"
#include "ga_appl3dp_magnetostatics_test.hpp"
#include "ga_appl3dp_mass_properties_test.hpp"
#include "ga_appl3dp_mechanics_test.hpp"
#include "ga_appl3dp_orbits_test.hpp"
#include "ga_appl3dp_preconditions_test.hpp"
#include "ga_appl3dp_rocking_test.hpp"
