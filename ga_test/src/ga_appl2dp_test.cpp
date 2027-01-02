// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include "doctest/doctest.h"

// Include PGA2DP application test files.
// IMPORTANT: doctest runs test suites ordered by filename (--order-by=file default).
// Any new header added here must be named so that it appears at the correct position
// in alphabetical order to preserve the intended test execution sequence:
//   ga_appl2dp_2d_cmp_test.hpp   ('2' < 'a') -> comparison tests first
//   ga_appl2dp_appl_test.hpp     ('a' < 'p') -> application tests second
//   ga_appl2dp_mechanics_test.hpp              -> physics tests
// The API, formatting, friction, preconditions and tutorial headers ('api', 'fmt',
// 'friction', 'preconditions', 'tutorial') need no particular position.
#include "ga_appl2dp_2d_cmp_test.hpp"
#include "ga_appl2dp_api_test.hpp"
#include "ga_appl2dp_appl_test.hpp"
#include "ga_appl2dp_fmt_test.hpp"
#include "ga_appl2dp_friction_test.hpp"
#include "ga_appl2dp_magnetostatics_test.hpp"
#include "ga_appl2dp_mechanics_test.hpp"
#include "ga_appl2dp_preconditions_test.hpp"
#include "ga_appl2dp_tutorial_test.hpp"
