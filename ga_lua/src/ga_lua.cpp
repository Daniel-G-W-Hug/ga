// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_lua.hpp"

#include "fmt/format.h" // fmt::print, fmt::println
#include <exception>    // std::exception
#include <filesystem>   // std::filesystem::exists
#include <iostream>     // std::cerr, std::cin
#include <string>       // std::string

#ifdef _HD_GA_HAVE_READLINE
#include <readline/history.h>
#include <readline/readline.h>
#endif

void print_usage(const char* program_name)
{
    fmt::println("Usage: {} [options] [script_file]\n", program_name);
    fmt::println("Options:");
    fmt::println("  -h, --help     Show this help message");
    fmt::println("  -i, --interactive  Start interactive shell");
    fmt::println("  -d, --default  Run the default demo script\n");
    fmt::println("Arguments:");
    fmt::println("  script_file    Lua script file to execute\n");
    fmt::println("Examples:");
    fmt::println("  {}                     # Run default demo script", program_name);
    fmt::println("  {} -i                  # Interactive shell", program_name);
    fmt::println("  {} -d                  # Run default demo script", program_name);
    fmt::println("  {} my_script.lua       # Run custom script file", program_name);
}

void run_interactive_shell(sol::state& lua)
{
    fmt::println("GA Lua Interactive Shell");
    fmt::println("Type 'quit' or 'exit' to leave, 'help' for GA functions");
    fmt::println("All GA types and functions are available (e.g., vec2d.new(1,2))");
#ifdef _HD_GA_HAVE_READLINE
    fmt::println("Use arrow keys for history, Tab for completion\n");
#else
    fmt::println("");
#endif

    std::string input;
    int line_number = 1;

    while (true) {
#ifdef _HD_GA_HAVE_READLINE
        char* line = readline(fmt::format("ga_lua[{}]> ", line_number).c_str());
        if (!line) {
            // EOF (Ctrl+D on Unix, Ctrl+Z on Windows)
            fmt::println("\nExiting...");
            break;
        }
        input = line;

        // Add non-empty lines to history
        if (!input.empty()) {
            add_history(line);
        }

        free(line);
#else
        fmt::print("ga_lua[{}]> ", line_number);

        if (!std::getline(std::cin, input)) {
            // EOF (Ctrl+D on Unix, Ctrl+Z on Windows)
            fmt::println("\nExiting...");
            break;
        }
#endif

        // Trim whitespace and check for special commands
        if (input.empty()) {
            continue;
        }

        if (input == "quit" || input == "exit") {
            break;
        }

        if (input == "help") {
            fmt::println("Available GA functions and types:");
            fmt::println("  2D: scalar2d, vec2d, pscalar2d, mvec2d_e, mvec2d");
            fmt::println(
                "  3D: scalar3d, vec3d, bivec3d, pscalar3d, mvec3d_e, mvec3d_u, mvec3d");
            fmt::println("  Functions: dot, wdg, nrm, normalize, inv, dual, etc.");
            fmt::println(
                "  Constants: e1_2d, e2_2d, I_2d, e1_3d, e2_3d, e3_3d, I_3d, etc.");
            fmt::println("  Example: v = vec2d.new(1, 2); print(v); print(nrm(v))");
            fmt::println("");
            fmt::println("IMPORTANT - Reference vs Value Semantics:");
            fmt::println("  local v = u           -- Creates alias (reference), changes "
                         "affect both");
            fmt::println(
                "  local v = u:copy()    -- Creates independent copy (value semantics)");
            fmt::println("  Use :copy() method for independent copies of GA objects\n");
            continue;
        }

        try {
            // Execute the input as Lua code
            auto result = lua.safe_script(input, sol::script_pass_on_error);
            if (!result.valid()) {
                sol::error err = result;
                std::cerr << "Error: " << err.what() << "\n";
            }
        }
        catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
        }

        line_number++;
    }
}

// GA_LUA_INPUT_DIR is the relative path from the ga_lua binary's *build* directory to
// its source input/ directory, computed by CMake via file(RELATIVE_PATH) and injected as
// a compile definition (see ga_lua/CMakeLists.txt). Computing it at configure time makes
// it context-aware: it resolves correctly no matter where this repository is checked out
// or how deeply it is nested (a standalone checkout yields ../../ga_lua/input; a more
// deeply nested build gets the correspondingly longer path automatically). The path stays
// relative (portable, works on Windows) and assumes ga_lua is run from its build
// directory, as documented. The fallback below only applies to a non-CMake build.
#ifndef GA_LUA_INPUT_DIR
#define GA_LUA_INPUT_DIR "../../ga_lua/input"
#endif

std::string get_script_directory()
{
    // Return directory path for Lua scripts to use via dofile().
#ifdef _WIN32
    // MSVC multi-config puts the exe one level deeper (build/ga_lua/<Debug|Release>/),
    // so prepend one extra level relative to the CMake-computed build-dir path.
    return "../" GA_LUA_INPUT_DIR "/";
#else
    return GA_LUA_INPUT_DIR "/";
#endif
}

std::string get_default_script_path()
{
    // Default demo script lives in the same input/ directory as the dofile() targets.
    return get_script_directory() + "ga_lua.lua";
}

int main(int argc, char* argv[])
{
    bool interactive_mode = false;
    // bool use_default_script = false;
    bool use_default_script = true; // let's run the default script for now as standard
    std::string script_file;

    // Parse command line arguments
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        if (arg == "-h" || arg == "--help") {
            print_usage(argv[0]);
            return 0;
        }
        else if (arg == "-i" || arg == "--interactive") {
            interactive_mode = true;
        }
        else if (arg == "-d" || arg == "--default") {
            use_default_script = true;
        }
        else if (arg.size() > 0 && arg[0] == '-') {
            std::cerr << "Unknown option: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
        else {
            // Assume it's a script file
            if (!script_file.empty()) {
                std::cerr << "Multiple script files specified\n";
                print_usage(argv[0]);
                return 1;
            }
            script_file = arg;
            use_default_script = false; // User provided a script, not using default
        }
    }

    // Determine execution mode
    if (interactive_mode) {
        // Interactive mode explicitly requested - don't run any script
        use_default_script = false;
    }
    else if (script_file.empty() && !interactive_mode) {
        // No script file and no interactive mode - default to default script
        use_default_script = true;
        script_file = get_default_script_path();
    }
    else if (use_default_script && script_file.empty()) {
        // -d flag was used - run default script
        script_file = get_default_script_path();
    }
    // If script_file is not empty (user provided script), just use it as-is

    try {
        sol::state lua;
        lua.open_libraries();

        register_2d_types(lua);          // EGA (G(2,0,0))
        register_3d_types(lua);          // EGA (G(3,0,0))
        register_2dp_types(lua);         // PGA (G(2,0,1))
        register_3dp_types(lua);         // PGA (G(3,0,1))
        register_4ds_types(lua);         // STA (G(1,3,0))
        register_2dc_types(lua);         // CGA (G(3,1,0))
        register_3dc_types(lua);         // CGA (G(4,1,0))
        register_convenience_types(lua); // subclasses; after the base value types
        register_physics_pods(lua);      // pose / kin_state / joint_state / enums
        register_geodesics(lua);         // ellipsoid, positions, projections, UTM
        register_magnetostatics(lua);    // line currents, segments, dipoles, stress
        register_electrodynamics(lua);   // field bivector, Lorentz force, rotor EOM
        register_functions(lua);
        register_constants(lua);
        register_forwarders(lua); // Lua-level template forwarders (after primitives)

        // Set script directory as global variable for platform-aware path handling
        lua["script_dir"] = get_script_directory();

        if (interactive_mode) {
            run_interactive_shell(lua);
        }
        else {
            // Check if script file exists
            if (!std::filesystem::exists(script_file)) {
                if (use_default_script) {
                    std::cerr << "Error: Default script '" << script_file
                              << "' not found\n";
                    std::cerr << "Make sure you're running from the correct directory\n";
                }
                else {
                    std::cerr << "Error: Script file '" << script_file << "' not found\n";
                }
                return 1;
            }

            if (use_default_script) {
                fmt::println("Running default demo script: {}\n", script_file);
            }
            else {
                fmt::println("Running script: {}\n", script_file);
            }
            lua.safe_script_file(script_file);
        }
    }
    catch (sol::error const& e) {
        std::cerr << "Lua error: " << e.what() << "\n";
        return -3;
    }
    catch (std::exception const& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return -2;
    }
    catch (...) {
        std::cerr << "ERROR: Unexpected error occurred\n";
        return -1;
    }

    return 0;
}