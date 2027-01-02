# incrementally add test files needed

set(EXEC_NAME ga_lua)

# one file per subject: sol2's bindings in a single translation unit were the slowest
# step of a full build by far (see src/ga_lua.hpp)
set(SOURCES                                    #dep: lua, sol2, ga
  src/ga_lua.cpp
  src/ga_lua.hpp
  src/ga_lua_tables.hpp
  src/ga_lua_constants.cpp
  src/ga_lua_electrodynamics.cpp
  src/ga_lua_forwarders.cpp
  src/ga_lua_functions.cpp
  src/ga_lua_functions_basics.cpp
  src/ga_lua_functions_cga.cpp
  src/ga_lua_functions_geometry.cpp
  src/ga_lua_functions_products.cpp
  src/ga_lua_functions_regressive.cpp
  src/ga_lua_functions_transforms.cpp
  src/ga_lua_geodesics.cpp
  src/ga_lua_magnetostatics.cpp
  src/ga_lua_physics_pods.cpp
  src/ga_lua_types_cga.cpp
  src/ga_lua_types_convenience.cpp
  src/ga_lua_types_ega.cpp
  src/ga_lua_types_pga.cpp
  src/ga_lua_types_sta.cpp
)

add_executable(${EXEC_NAME} ${SOURCES})

target_include_directories(${EXEC_NAME} PRIVATE ${GA_ROOT})

# Relative path from the ga_lua build directory to its source input/ directory, resolved
# at configure time so it stays correct no matter where this repository is checked out or
# how deeply it is nested (e.g. added via add_subdirectory from a larger enclosing build).
# A standalone checkout resolves to ../../ga_lua/input; a more deeply nested one gets the
# correspondingly longer path automatically. Kept relative (portable / Windows-safe);
# consumed by get_script_directory() in ga_lua.cpp. Assumes ga_lua is run from its build
# directory (the documented convention).
file(RELATIVE_PATH GA_LUA_INPUT_REL
     "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/input")
target_compile_definitions(${EXEC_NAME} PRIVATE GA_LUA_INPUT_DIR="${GA_LUA_INPUT_REL}")

# Dependencies are handled by the main CMakeLists.txt dependency system
# Just link against the targets that should be available

# Lua is required and should be found by the dependency system
if(NOT GA_HAS_LUA)
    message(FATAL_ERROR "Lua not found - please install Lua 5.1 or later on your system")
endif()

# Debug: Check what Lua variables we received
message(STATUS "ga_lua: DEBUG - LUA_INCLUDE_DIR=${LUA_INCLUDE_DIR}")
message(STATUS "ga_lua: DEBUG - LUA_LIBRARIES=${LUA_LIBRARIES}")

# CRITICAL: Lua include directory must come FIRST so sol2 finds the right lua.h
# sol2 uses __has_include(<lua/lua.h>) so we need the PARENT of LUA_INCLUDE_DIR
# (e.g. /opt/homebrew/opt/lua@5.4/include) before system paths, not just the
# leaf directory (e.g. .../include/lua). Without this, sol2 picks up the
# system-wide Lua (5.5+) from /opt/homebrew/include/lua/lua.h.
get_filename_component(LUA_INCLUDE_PARENT "${LUA_INCLUDE_DIR}" DIRECTORY)
target_include_directories(${EXEC_NAME} BEFORE PRIVATE ${LUA_INCLUDE_PARENT} ${LUA_INCLUDE_DIR})
target_link_libraries(${EXEC_NAME} PRIVATE ${LUA_LIBRARIES} ga)

# sol2 3.5.0 workaround: compat-5.4.h uses `LUA_VERSION_NUM > 504` instead of
# `>= 504`, so it never defines LUA_ERRGCMM for Lua 5.4 (where it was removed).
# Value mirrors what compat-5.4.h would compute: LUA_ERRERR(5) + 2 = 7.
if(LUA_VERSION_STRING VERSION_GREATER_EQUAL "5.4" AND
   LUA_VERSION_STRING VERSION_LESS "5.5")
    message(STATUS "ga_lua: Applying LUA_ERRGCMM=7 workaround for sol2 3.5.0 + Lua 5.4")
    target_compile_definitions(${EXEC_NAME} PRIVATE LUA_ERRGCMM=7)
endif()

# sol2 is header-only - add AFTER Lua includes to ensure correct lua.h is found
if(SOL2_INCLUDE_DIRS)
    target_include_directories(${EXEC_NAME} PRIVATE ${SOL2_INCLUDE_DIRS})
    message(STATUS "ga_lua: Using sol2 headers from ${SOL2_INCLUDE_DIRS}")
    message(STATUS "ga_lua: Include order: Lua (${LUA_INCLUDE_DIR}) then sol2 (${SOL2_INCLUDE_DIRS})")
else()
    # Fallback: try to find sol2::sol2 target for backwards compatibility
    if(TARGET sol2::sol2)
        target_link_libraries(${EXEC_NAME} PRIVATE sol2::sol2)
        message(STATUS "ga_lua: Using sol2::sol2 target")
    else()
        message(FATAL_ERROR "sol2 not found - dependency system may not be working correctly")
    endif()
endif()

# Helper function to link fmt to a target
function(link_fmt_to_target target_name)
    if(TARGET fmt::fmt-header-only)
        target_link_libraries(${target_name} PRIVATE fmt::fmt-header-only)
    elseif(TARGET fmt::fmt)
        target_link_libraries(${target_name} PRIVATE fmt::fmt)
        # On MSVC, fmt needs to be compiled - define FMT_HEADER_ONLY=0 to use compiled version
        if(MSVC)
            target_compile_definitions(${target_name} PRIVATE FMT_HEADER_ONLY=0)
        endif()
    else()
        message(FATAL_ERROR "fmt library not found - dependency system may not be working correctly")
    endif()
endfunction()

# Link fmt to executable
link_fmt_to_target(${EXEC_NAME})

# Note: DLL copying not needed - using static Lua library (lua54.lib) for clean deployment

# Optional readline support for better interactive experience
if(_GA_USE_READLINE AND TARGET readline::readline)
    target_compile_definitions(${EXEC_NAME} PRIVATE _HD_GA_HAVE_READLINE)
    target_link_libraries(${EXEC_NAME} PRIVATE readline::readline)
    message(STATUS "ga_lua: Using readline for enhanced interactive experience")
elseif(_GA_USE_READLINE AND GA_HAS_READLINE)
    # Fallback to raw library if target not created
    target_compile_definitions(${EXEC_NAME} PRIVATE _HD_GA_HAVE_READLINE)
    target_link_libraries(${EXEC_NAME} PRIVATE ${READLINE_LIBRARY})
    message(STATUS "ga_lua: Using readline (fallback method)")
else()
    message(STATUS "ga_lua: readline not available or disabled")
endif()

# Fix for macOS C++ runtime linking - sol2 requires proper hash symbol resolution
if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(STATUS "ga_lua: Configuring robust C++ runtime linking for sol2 compatibility")
    
    # Comprehensive Homebrew LLVM detection
    set(NEEDS_EXPLICIT_LIBCXX FALSE)
    
    # Check 1: Compiler path explicitly contains Homebrew
    if(CMAKE_CXX_COMPILER MATCHES "/opt/homebrew")
        message(STATUS "ga_lua: Detected Homebrew LLVM compiler: ${CMAKE_CXX_COMPILER}")
        set(NEEDS_EXPLICIT_LIBCXX TRUE)
    endif()
    
    # Check 2: Homebrew paths in CMAKE_PREFIX_PATH
    if(CMAKE_PREFIX_PATH MATCHES "/opt/homebrew")
        message(STATUS "ga_lua: Detected Homebrew in CMAKE_PREFIX_PATH")
        set(NEEDS_EXPLICIT_LIBCXX TRUE)
    endif()
    
    # Check 3: Check if LUA_LIBRARIES comes from Homebrew
    if(LUA_LIBRARIES MATCHES "/opt/homebrew")
        message(STATUS "ga_lua: Detected Homebrew Lua libraries")
        set(NEEDS_EXPLICIT_LIBCXX TRUE)
    endif()
    
    # Check 4: Check various CMake variables for Homebrew paths
    get_cmake_property(_variableNames VARIABLES)
    foreach(_variableName ${_variableNames})
        if("${${_variableName}}" MATCHES "/opt/homebrew")
            message(STATUS "ga_lua: Detected Homebrew in ${_variableName}")
            set(NEEDS_EXPLICIT_LIBCXX TRUE)
            break()
        endif()
    endforeach()
    
    if(NEEDS_EXPLICIT_LIBCXX)
        message(STATUS "ga_lua: Applying Homebrew LLVM-compatible linking strategy")
        # Essential for Homebrew LLVM: explicit stdlib specification
        target_compile_options(${EXEC_NAME} PRIVATE -stdlib=libc++)
        target_link_options(${EXEC_NAME} PRIVATE -stdlib=libc++)
        
        # Critical: Add Homebrew LLVM C++ library path to ensure we link against the right libc++
        target_link_options(${EXEC_NAME} PRIVATE -L/opt/homebrew/opt/llvm/lib/c++)
        target_link_options(${EXEC_NAME} PRIVATE -Wl,-rpath,/opt/homebrew/opt/llvm/lib/c++)
        
        # Link the complete C++ runtime to resolve __hash_memory symbols using explicit paths
        target_link_libraries(${EXEC_NAME} PRIVATE /opt/homebrew/opt/llvm/lib/c++/libc++.dylib)
        target_link_libraries(${EXEC_NAME} PRIVATE /opt/homebrew/opt/llvm/lib/c++/libc++abi.dylib)
    else()
        # Safety fallback: always ensure C++ runtime is linked for sol2's hash operations
        message(STATUS "ga_lua: Applying standard C++ runtime linking for sol2 compatibility")
        target_link_libraries(${EXEC_NAME} PRIVATE c++)
    endif()
endif()

