// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

#include "fmt/chrono.h"  // chrono support
#include "fmt/format.h"  // formatting
#include "fmt/ostream.h" // ostream support
#include "fmt/ranges.h"  // support printing of (nested) containers & tuples

// include functions to be tested
#include "ga/ga_ega.hpp" // the EGA3D grid fields of the field-on-a-grid case
#include "ga/ga_sta.hpp"

// tolerances shared by the double and the value_t = float build
#include "ga_test_tolerance.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

// Include dimension-specific test files (just prepared, not yet included)
#include "ga_sta4ds_crosscheck_test.hpp"
#include "ga_sta4ds_test.hpp"
#include "ga_sta_contract_test.hpp"
#include "ga_sta_fmt_test.hpp"
#include "ga_sta_literature_fields_test.hpp"
#include "ga_sta_literature_motion_test.hpp"
#include "ga_sta_motion_test.hpp"
#include "ga_sta_translation_test.hpp"
