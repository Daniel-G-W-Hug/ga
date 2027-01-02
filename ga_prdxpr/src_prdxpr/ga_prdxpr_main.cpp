// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.
// Complete configurable GA product expression generator for all four algebras

#include <exception>
#include <vector>

#include <fmt/core.h>

#include "algebras/ga_prdxpr_cga2dc_config.hpp"
#include "algebras/ga_prdxpr_cga3dc_config.hpp"
#include "algebras/ga_prdxpr_ega2d_config.hpp"
#include "algebras/ga_prdxpr_ega3d_config.hpp"
#include "algebras/ga_prdxpr_pga2dp_config.hpp"
#include "algebras/ga_prdxpr_pga3dp_config.hpp"
#include "algebras/ga_prdxpr_sta4ds_config.hpp"
#include "cli/ga_prdxpr_options.hpp"
#include "generator/ga_prdxpr_generator.hpp"
#include "rules/ga_prdxpr_metric_export.hpp"
#include "rules/ga_prdxpr_rule_generator.hpp"

using namespace configurable;

// Helper function to generate all products for an algebra with proper separators
void generate_algebra_products(ConfigurableGenerator& generator,
                               std::vector<ProductConfig> const& configs,
                               AlgebraData const& algebra_data, bool is_last_algebra,
                               GeneratorOptions const& options)
{
    bool first_product = true;

    // Suppress decorative separators when only --output=code is requested:
    // they're display-only for human readers and a long run of '-' tokens confuses
    // clang-format (it parses '--' as decrement operators).
    bool const emit_separators = options.should_show_coeffs() ||
                                 options.should_show_tables() ||
                                 options.should_show_metrics();

    for (size_t i = 0; i < configs.size(); ++i) {
        ProductConfig const& config = configs[i];

        // Filter products if requested
        if (!options.should_generate_product(config.product_name)) {
            continue;
        }

        // Add separator before product (except first)
        if (!first_product && emit_separators) {
            fmt::println(
                "-------------------------------------------------------------------");
            fmt::println("");
        }
        first_product = false;

        generator.generate_product_expressions(algebra_data, config, options);
    }

    // Unary complements / duals are rule-table ops (not binary ProductConfigs), so they
    // have their own code-emission path (only active for --output=code).
    generator.emit_unary_products_code(algebra_data, options);

    // Add separator after last product if not the last algebra
    if (!first_product && !is_last_algebra && emit_separators) {
        fmt::println(
            "-------------------------------------------------------------------");
        fmt::println("");
    }
}

int main(int argc, char const* argv[])
{
    try {
        // Parse command-line arguments
        ArgumentParser parser(argc, argv);

        // Handle special flags
        if (parser.should_show_help()) {
            parser.print_help();
            return 0;
        }

        if (parser.should_show_list()) {
            parser.print_list();
            return 0;
        }

        if (parser.has_error()) {
            fmt::println("Error: {}", parser.get_error_message());
            fmt::println("");
            parser.print_help();
            return 1;
        }

        GeneratorOptions const& options = parser.get_options();
        ConfigurableGenerator generator;

        // EGA2D
        if (options.should_generate_algebra("ega2d") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto ega2d_algebra = create_ega2d_algebra_data();
            std::vector<ProductConfig> ega2d_configs = {
                get_ega2d_gpr_config(),         get_ega2d_gpr_alt_config(),
                get_ega2d_twdg1_config(),       get_ega2d_cmt_config(),
                get_ega2d_wdg_config(),         get_ega2d_dot_config(),
                get_ega2d_dot_alt_config(),

                get_ega2d_l_contract_config(),  get_ega2d_r_contract_config(),

                get_ega2d_l_expand_config(),    get_ega2d_r_expand_config(),

                get_ega2d_rgpr_config(),        get_ega2d_rgpr_alt_config(),
                get_ega2d_rtwdg1_config(),      get_ega2d_rcmt_config(),
                get_ega2d_rwdg_config(),        get_ega2d_rdot_config(),

                get_ega2d_sandwich_gpr_config()};

            generate_algebra_products(generator, ega2d_configs, ega2d_algebra, false,
                                      options);
        }

        // EGA3D
        if (options.should_generate_algebra("ega3d") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto ega3d_algebra = create_ega3d_algebra_data();
            std::vector<ProductConfig> ega3d_configs = {
                get_ega3d_gpr_config(),         get_ega3d_gpr_alt_config(),
                get_ega3d_twdg1_config(),       get_ega3d_cmt_config(),
                get_ega3d_wdg_config(),         get_ega3d_dot_config(),

                get_ega3d_l_contract_config(),  get_ega3d_r_contract_config(),

                get_ega3d_l_expand_config(),    get_ega3d_r_expand_config(),

                get_ega3d_rgpr_config(),        get_ega3d_rgpr_alt_config(),
                get_ega3d_rtwdg1_config(),      get_ega3d_rcmt_config(),
                get_ega3d_rwdg_config(),        get_ega3d_rdot_config(),

                get_ega3d_sandwich_gpr_config()};

            generate_algebra_products(generator, ega3d_configs, ega3d_algebra, false,
                                      options);
        }

        // PGA2DP
        if (options.should_generate_algebra("pga2dp") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto pga2dp_algebra = create_pga2dp_algebra_data();
            std::vector<ProductConfig> pga2dp_configs = {
                get_pga2dp_gpr_config(),
                get_pga2dp_gpr_alt_config(),
                get_pga2dp_twdg1_config(),
                get_pga2dp_cmt_config(),
                get_pga2dp_wdg_config(),
                get_pga2dp_dot_config(),

                get_pga2dp_l_bulk_contract_config(),
                get_pga2dp_r_bulk_contract_config(),

                get_pga2dp_l_weight_contract_config(),
                get_pga2dp_r_weight_contract_config(),

                get_pga2dp_l_bulk_expand_config(),
                get_pga2dp_r_bulk_expand_config(),

                get_pga2dp_l_weight_expand_config(),
                get_pga2dp_r_weight_expand_config(),

                get_pga2dp_rgpr_config(),
                get_pga2dp_rgpr_alt_config(),
                get_pga2dp_rtwdg1_config(),
                get_pga2dp_rcmt_config(),
                get_pga2dp_rwdg_config(),
                get_pga2dp_rdot_config(),

                get_pga2dp_sandwich_rgpr_config()};

            generate_algebra_products(generator, pga2dp_configs, pga2dp_algebra, false,
                                      options);
        }

        // PGA3DP
        if (options.should_generate_algebra("pga3dp") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto pga3dp_algebra = create_pga3dp_algebra_data();
            std::vector<ProductConfig> pga3dp_configs = {
                get_pga3dp_gpr_config(),
                get_pga3dp_gpr_alt_config(),
                get_pga3dp_twdg1_config(),
                get_pga3dp_cmt_config(),
                get_pga3dp_wdg_config(),
                get_pga3dp_dot_config(),

                get_pga3dp_l_bulk_contract_config(),
                get_pga3dp_r_bulk_contract_config(),

                get_pga3dp_l_weight_contract_config(),
                get_pga3dp_r_weight_contract_config(),

                get_pga3dp_l_bulk_expand_config(),
                get_pga3dp_r_bulk_expand_config(),

                get_pga3dp_l_weight_expand_config(),
                get_pga3dp_r_weight_expand_config(),

                get_pga3dp_rgpr_config(),
                get_pga3dp_rgpr_alt_config(),
                get_pga3dp_rtwdg1_config(),
                get_pga3dp_rcmt_config(),
                get_pga3dp_rwdg_config(),
                get_pga3dp_rdot_config(),

                get_pga3dp_sandwich_rgpr_config()};

            generate_algebra_products(generator, pga3dp_configs, pga3dp_algebra, true,
                                      options);
        }

        // STA4DS
        if (options.should_generate_algebra("sta4ds") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto sta4ds_algebra = create_sta4ds_algebra_data();
            std::vector<ProductConfig> sta4ds_configs = {
                get_sta4ds_gpr_config(),         get_sta4ds_gpr_alt_config(),
                get_sta4ds_twdg1_config(),       get_sta4ds_cmt_config(),
                get_sta4ds_wdg_config(),         get_sta4ds_dot_config(),

                get_sta4ds_l_contract_config(),  get_sta4ds_r_contract_config(),

                get_sta4ds_l_expand_config(),    get_sta4ds_r_expand_config(),

                get_sta4ds_rgpr_config(),        get_sta4ds_rgpr_alt_config(),
                get_sta4ds_rtwdg1_config(),      get_sta4ds_rcmt_config(),
                get_sta4ds_rwdg_config(),        get_sta4ds_rdot_config(),

                get_sta4ds_sandwich_gpr_config()};

            generate_algebra_products(generator, sta4ds_configs, sta4ds_algebra, true,
                                      options);
        }

        // CGA2DC (non-orthogonal null-basis metric; the geometric product goes
        // through the multi-term basis-table path inside the generator)
        if (options.should_generate_algebra("cga2dc") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {
            auto cga2dc_algebra = create_cga2dc_algebra_data();
            std::vector<ProductConfig> cga2dc_configs = {
                get_cga2dc_gpr_config(),          get_cga2dc_gpr_alt_config(),
                get_cga2dc_twdg1_config(),        get_cga2dc_cmt_config(),
                get_cga2dc_wdg_config(),          get_cga2dc_dot_config(),

                get_cga2dc_l_contract_config(),   get_cga2dc_r_contract_config(),

                get_cga2dc_l_expand_config(),     get_cga2dc_r_expand_config(),

                get_cga2dc_rgpr_config(),         get_cga2dc_rgpr_alt_config(),
                get_cga2dc_rtwdg1_config(),       get_cga2dc_rcmt_config(),
                get_cga2dc_rwdg_config(),         get_cga2dc_rdot_config(),

                get_cga2dc_sandwich_rgpr_config()};

            generate_algebra_products(generator, cga2dc_configs, cga2dc_algebra, false,
                                      options);
        }

        if (options.should_generate_algebra("cga3dc") &&
            (options.should_show_coeffs() || options.should_show_tables() ||
             options.should_show_code())) {

            auto cga3dc_algebra = create_cga3dc_algebra_data();
            std::vector<ProductConfig> cga3dc_configs = {
                get_cga3dc_gpr_config(),          get_cga3dc_gpr_alt_config(),
                get_cga3dc_twdg1_config(),        get_cga3dc_cmt_config(),
                get_cga3dc_wdg_config(),          get_cga3dc_dot_config(),
                get_cga3dc_l_contract_config(),   get_cga3dc_r_contract_config(),
                get_cga3dc_l_expand_config(),     get_cga3dc_r_expand_config(),
                get_cga3dc_rgpr_config(),         get_cga3dc_rgpr_alt_config(),
                get_cga3dc_rtwdg1_config(),       get_cga3dc_rcmt_config(),
                get_cga3dc_rwdg_config(),         get_cga3dc_rdot_config(),
                get_cga3dc_sandwich_rgpr_config()};

            generate_algebra_products(generator, cga3dc_configs, cga3dc_algebra, true,
                                      options);
        }

        // Generate extended metric exports for all algebras (if requested)
        if (options.should_show_metrics()) {

            // Export metrics for each algebra (filtered by algebra selection)
            if (options.should_generate_algebra("ega2d")) {
                AlgebraConfig ega2d_config = get_ega2d_algebra_config();
                print_metrics_for_algebra(ega2d_config);
            }

            if (options.should_generate_algebra("ega3d")) {
                AlgebraConfig ega3d_config = get_ega3d_algebra_config();
                print_metrics_for_algebra(ega3d_config);
            }

            if (options.should_generate_algebra("pga2dp")) {
                AlgebraConfig pga2dp_config = get_pga2dp_algebra_config();
                print_metrics_for_algebra(pga2dp_config);
            }

            if (options.should_generate_algebra("pga3dp")) {
                AlgebraConfig pga3dp_config = get_pga3dp_algebra_config();
                print_metrics_for_algebra(pga3dp_config);
            }

            if (options.should_generate_algebra("sta4ds")) {
                AlgebraConfig sta4ds_config = get_sta4ds_algebra_config();
                print_metrics_for_algebra(sta4ds_config);
            }

            // The cga algebras carry the non-orthogonal null-basis metric; the
            // export uses the full Gram computation, and the zero entries on
            // the signature diagonal additionally trigger the regressive
            // metric export (which for these non-degenerate algebras is the
            // anti-exomorphism, i.e. the negated extended metric)
            if (options.should_generate_algebra("cga2dc")) {
                AlgebraConfig cga2dc_config = get_cga2dc_algebra_config();
                print_metrics_for_algebra(cga2dc_config);
            }

            if (options.should_generate_algebra("cga3dc")) {
                AlgebraConfig cga3dc_config = get_cga3dc_algebra_config();
                print_metrics_for_algebra(cga3dc_config);
            }
        }

        // End-of-run summary of all OutputCase validation warnings (silent if
        // none were collected). Surfaces problems that are easy to miss when
        // generation otherwise succeeds and produces a long stdout stream.
        print_validation_summary();

        return 0;
    }
    catch (std::exception const& e) {
        fmt::println("Error: {}", e.what());
        return 1;
    }
}
