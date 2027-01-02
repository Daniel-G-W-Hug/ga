# Create tests for header-only files in namespace hd

##################################################################
# usage: execute "cd build && cmake .." from build directory
#
# to build:  "cmake --build ." from build directory
##################################################################
#]]
#[[ hint: backet comment will not be formated by cmake-format]]

cmake_minimum_required(VERSION 3.28)

# Prefer an installed LLVM/clang over the platform default. MUST precede project(),
# which is where the compiler is resolved and cached; see the module for the rationale
# and the (conservative) conditions under which it applies.
include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/prefer_llvm_toolchain.cmake")

#
# for trial of new features, libs or system values"
#
project(
  ga
  VERSION 0.1
  LANGUAGES CXX)

# Root of THIS (public `ga`) source tree. Use GA_ROOT -- not CMAKE_SOURCE_DIR -- for the
# repo-root include path and exporter paths in the sub-CMakeLists, so the build works both
# standalone AND when this repo is added as a subdirectory of a larger enclosing build (no
# matter how deeply it is nested there, where CMAKE_SOURCE_DIR is that build's root, not
# this one). CMAKE_CURRENT_SOURCE_DIR here is always this repo's
# root. Propagates to all add_subdirectory descendants as a normal variable.
set(GA_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")

# set(CMAKE_VERBOSE_MAKEFILE ON)  // alternative: make VERBOSE=1
# add_definitions(-Dxxx)

# specify the C++ standard
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED YES)
set(CMAKE_CXX_EXTENSIONS OFF)  # Disable GNU extensions (-std=c++23 instead of -std=gnu++23)

# Build type (Debug | Release | RelWithDebInfo | MinSizeRel).
#
# Single-config generators (Ninja, Unix Makefiles -- what VS Code's CMake Tools uses) read
# CMAKE_BUILD_TYPE. Defaulting it through the CACHE (not a plain set) lets the IDE / cmake-gui
# see and change it, and the STRINGS property gives the IDE a build-type dropdown, so Debug
# and Release are selectable directly from VS Code (status-bar variant or the CMake cache
# editor). An explicit -DCMAKE_BUILD_TYPE=... (e.g. from CMake Tools) overrides the default.
# Multi-config generators (Xcode, Visual Studio) ignore CMAKE_BUILD_TYPE and choose the
# configuration at build time (CMAKE_CONFIGURATION_TYPES), so the default is skipped there.
get_property(_is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT _is_multi_config AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Debug" CACHE STRING
      "Build type: Debug | Release | RelWithDebInfo | MinSizeRel" FORCE)
  message(STATUS "Build type not specified: defaulting to Debug.")
endif()
# The STRINGS dropdown only applies to single-config generators, where the cache variable
# above exists. Multi-config generators (Visual Studio, Xcode) never create CMAKE_BUILD_TYPE
# as a cache entry, so guard the property to avoid "could not find CACHE variable".
if(NOT _is_multi_config)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               Debug Release RelWithDebInfo MinSizeRel)
endif()

if(MSVC)
  # warning level 4 and all warnings as errors
  add_compile_options(/bigobj /Wall /W4 /WX /EHs /utf-8)
  # C4702 (unreachable code) is raised inside fmt's headers, not our own: since fmt 12
  # the trailing fallback in println() is statically dead wherever the utf-8 path is a
  # compile-time constant, which is the case on Windows. It is emitted by the optimizer
  # rather than the parser, so the external-header machinery cannot reach it -- neither
  # /external:W0 nor /external:templates- suppresses it (both verified), even though
  # CMake already passes third-party include dirs as /external:I. A targeted /wd4702 is
  # the only option that keeps /WX in force for every other warning. Drop this again
  # once fmt no longer trips it.
  add_compile_options(/wd4702)
  # C4714: a function marked __forceinline was not inlined. The optimizer says so once per
  # call; it is a missed optimization and no defect, and must not stop a build.
  add_compile_options(/wd4714)
else()
  # -Wshadow catches the same family MSVC's /W4 reports as C4456-4459 (local/parameter/
  # member/global shadowing). -Werror makes every warning fatal, matching the /WX the
  # MSVC branch above already carries -- so a warning fails the build on EVERY platform
  # instead of surfacing on one and stopping only the other. Enabled after measuring a
  # ZERO warning backlog across a full clean build with this exact flag set; third-party
  # includes arrive via -isystem, so external headers cannot trip it.
  # add_compile_options(-Wall -Wextra -Wconversion -pedantic)
  add_compile_options(-Wall -Wextra -Wshadow -pedantic -Werror)
endif()

### Projection normalization (_HD_GA_FAST_PROJECTION_ON_UNITIZED)
# is OFF by default: projections, reflections and inversions divide out the scale of the
# object projected/reflected on, so they are correct for a target of any scale. A consumer
# whose targets are always unitized can drop that step for its own targets with
#     target_compile_definitions(<target> PRIVATE _HD_GA_FAST_PROJECTION_ON_UNITIZED)
# documented in ga/CMakeLists.txt beside the definition, and in BUILD_USAGE.md.

### Extended checking of divisions / normalizations (_HD_GA_EXTENDED_TEST_DIV_BY_ZERO)
# is ON by default for every target that links `ga`, as an INTERFACE usage requirement
# of the library target, and switched off per consumer target with
# ga_division_guard(<target> OFF). Both live in ga/CMakeLists.txt beside the target --
# the reasoning, the cost and the bench that measures it are documented there.

#################################################################
# Cross-platform dependency management
#################################################################

# Add our custom cmake modules to the module path
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# Optional lua wrapper that provides lua scripting and an interactive ga_lua shell
option(_GA_USE_LUA "Build the lua_wrapper (requires sol2 and optionally readline)" ON)

# Optional readline support for ga_lua interactive shell.
# Forced OFF (and hidden from the cache UI) when _GA_USE_LUA is OFF, since
# readline is only consumed by ga_lua/src/ga_lua.cpp.
include(CMakeDependentOption)
cmake_dependent_option(_GA_USE_READLINE
    "Enable readline support for interactive ga_lua shell" ON
    "_GA_USE_LUA" OFF)

# Optional Python wrapper (nanobind module + cross-check exporter), off unless asked for:
# it requires Python 3.10+ and nanobind installed in the Python environment that CMake's
# find_package(Python) discovers, and a fresh clone has neither.
option(_GA_BUILD_PYTHON "Build the ga_py Python wrapper and its test-data exporter" OFF)

# Include and setup dependencies
include(dependencies)
setup_ga_dependencies()

#################################################################
# Project modules
#################################################################

add_subdirectory(ga)                     # ga library (header only)
add_subdirectory(ga_test)                # tests for header only library

if(_GA_USE_LUA)
    add_subdirectory(ga_lua)             # lua scripting for ga
endif()

add_subdirectory(ga_prdxpr)              # generate product expressions

if(_GA_BUILD_PYTHON)
    add_subdirectory(ga_py)              # nanobind Python wrapper
endif()

#################################################################
# Summary
#################################################################

# Print dependency summary
message(STATUS "")
message(STATUS "GA Project Configuration Summary:")
message(STATUS "=================================")
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ standard: ${CMAKE_CXX_STANDARD}")
if(TARGET fmt::fmt OR TARGET fmt::fmt-header-only)
    message(STATUS "fmt: ✓ Available")
else()
    message(STATUS "fmt: ✗ Missing")
endif()
if(TARGET doctest::doctest)
    message(STATUS "doctest: ✓ Available")
else()
    message(STATUS "doctest: ✗ Missing")
endif()
if(_GA_USE_LUA)
    if(TARGET sol2::sol2)
        message(STATUS "sol2: ✓ Available")
    else()
        message(STATUS "sol2: ✗ Missing")
    endif()
    if(Lua_FOUND OR LUA_FOUND OR GA_HAS_LUA)
        message(STATUS "Lua: ✓ Available")
    else()
        message(STATUS "Lua: ✗ Missing")
    endif()
else()
    message(STATUS "sol2: — Skipped (_GA_USE_LUA=OFF)")
    message(STATUS "Lua:  — Skipped (_GA_USE_LUA=OFF)")
endif()
message(STATUS "")