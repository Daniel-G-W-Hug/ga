// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include "doctest/doctest.h"
#include "fmt/chrono.h"  // chrono support
#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_cga.hpp"

// tolerances shared by the double and the value_t = float build
#include "ga_test_tolerance.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)

// Include dimension-specific test files
#include "ga_cga2dc_crosscheck_test.hpp"
#include "ga_cga2dc_test.hpp"
#include "ga_cga3dc_crosscheck_test.hpp"
#include "ga_cga3dc_test.hpp"
#include "ga_cga_contract_test.hpp"
#include "ga_cga_flat_round_test.hpp"
#include "ga_cga_fmt_test.hpp"
#include "ga_cga_motion_test.hpp"
#include "ga_cga_preconditions_test.hpp"
#include "ga_cga_translation_test.hpp"
