# Overview on modules

- **ga**: header-only library for geometric algebra in 2d and 3d
- **ga_test**: tests for the ga header-only library
- **ga_lua**: lua scripting interface based on the ga library
- **ga_prdxpr**: code generator for GA product expressions
- **ga_py**: Python wrapper around the `ga/` library — see
  [`ga_py/README.md`](ga_py/README.md) for installation and usage
- **ga_bindgen**: contributor tool that scans `ga/` headers with libclang and emits the
  `ga_py` bindings — see [`ga_bindgen/README.md`](ga_bindgen/README.md)
- **ga_docu**: a short tutorial and the documentation, both as PDF

Readers who do not know geometric algebra yet can start with the tutorial,
[`ga_docu/ga_tutorial.pdf`](ga_docu/ga_tutorial.pdf): 15 pages on one triangle, from the
area spanned by two vectors to motions and to a line through a plane in space. It assumes
vectors and the dot product. The documentation,
[`ga_docu/ga_docu.pdf`](ga_docu/ga_docu.pdf), continues from there.

## Repository structure

This **public `ga` repository** holds the generic geometric-algebra library and its
generic tooling: the header-only library, `ga_prdxpr`, `ga_lua`, `ga_py`/`ga_bindgen`, the
test suite, a generated documentation PDF (`ga_docu/ga_docu.pdf`), and the tutorial with
its LaTeX sources (`ga_docu/ga_tutorial.*`).

Application-specific cases are **not part of this repository**, and nothing here depends
on them — this repo is self-contained. The build carries a generic overlay hook
(`GA_PRIVATE_DIR`, see
`ga_test/CMakeLists.txt`) so an enclosing build can attach modules of its own; standalone
builds leave it unset and nothing extra is added.

**Branches:** `develop` is the active development branch; `main` is the stable baseline.
Base your work on `develop`.

## Dependencies

A C++23 compiler whose standard library provides `std::mdspan`: Clang with libc++ (macOS),
MSVC 2022, or GCC >= 16 (GCC 15's libstdc++ lacks `<mdspan>`). Minimum versions: fmt 12.0,
doctest 2.5 — older system packages are replaced by fetched ones automatically.
[`BUILD_USAGE.md`](BUILD_USAGE.md) lists the tested compilers and the packages per
platform.

- ga: fmt (must be included by every user — header-only lib!)
- ga_test: fmt, doctest
- ga_lua: fmt, lua, sol2
- ga_prdxpr: fmt
- ga_py: fmt, Python 3.10+, Python packages `nanobind` (build) and
  `pytest`/`hypothesis`/`numpy` (tests). End users do **not** need libclang.
- ga_bindgen: Python 3.10+, libclang (provided by a full LLVM install; the pip `libclang`
  package alone is insufficient on macOS because its resource directory is missing). Only
  contributors regenerating bindings need this.

## Installing dependencies on macOS

```bash
brew install fmt         # always required
brew install doctest     # only required for ga_test
brew install lua         # lua and sol2 only required for ga_lua
# sol2 to be installed from: https://github.com/ThePhD/sol2
brew install python      # only required for ga_py (>= 3.10)
brew install llvm        # only required for ga_bindgen (provides usable libclang)
```

For `ga_py` (Python wrapper) install and venv setup, see [`ga_py/README.md
§3`](ga_py/README.md#3-quick-start--running-your-first-python-script).

## Installing dependencies on Windows

```text
fmt:      https://github.com/fmtlib/fmt
doctest:  https://github.com/doctest/doctest
lua:      winget install --id DEVCOM.Lua   (need an x64 lua binary or linking will fail)
sol2:     https://github.com/ThePhD/sol2
python:   winget install --id Python.Python.3.12   (only for ga_py; any 3.10+ works)
LLVM:     https://releases.llvm.org/   (only for ga_bindgen)
```

For `ga_py` (Python wrapper) install and venv setup, see [`ga_py/README.md
§3`](ga_py/README.md#3-quick-start--running-your-first-python-script).

## Usage of the ga library

0) Enclose the headers

    ```cpp
    #include "ga/ga_ega.hpp"   // Euclidean GA (2d, 3d)
    #include "ga/ga_pga.hpp"   // Projective GA (2dp, 3dp)
    #include "ga/ga_cga.hpp"   // Conformal GA (2dc, 3dc)
    #include "ga/ga_sta.hpp"   // Spacetime algebra (4ds)
    ```

    as needed.

1) Make all available that is needed for GA, e.g. by

    ```cpp
    using namespace hd::ga;
    using namespace hd::ga::ega;   // or ::pga, ::cga, ::sta
    ```

2) Create a try catch block to catch any exceptions thrown by GA code

    ```cpp
    try {

        // call GA stuff here

    } catch (std::exception const& e) {

        // whichever alternative suits your needs
        qDebug() << "Something went wrong: " << e.what();
        std::cout << "Something went wrong: " << e.what();
        fmt::print("Something went wrong: {}", e.what());

        // ... or similar

    }
    ```

3) Due to low operator priority it is important to always enclose the left and right
   contraction performed by operator<<() and operator>>() in braces!

4) To compile use

    ```bash
    cd build
    cmake ..
    cmake --build .
    ```

## GA Product Expression Generator (ga_prdxpr)

The `ga_prdxpr` tool generates optimized C++ expressions for geometric algebra operations
across multiple algebras. It supports selective output generation through command-line
arguments.

### Quick Reference - Common Workflows

```bash
# View only product tables for one algebra (no coefficient expressions)
cd build/ga_prdxpr && ./ga_prdxpr --algebra=ega2d --output=tables && cd ../..

# View only coefficient expressions for one product (no tables)
cd build/ga_prdxpr && ./ga_prdxpr --algebra=ega3d --products=gpr --output=coeffs && cd ../..

# Compare one product across multiple algebras
cd build/ga_prdxpr && ./ga_prdxpr --algebra=ega2d,ega3d --products=gpr --output=coeffs && cd ../..
```

### All Command-Line Options

```bash
cd build/ga_prdxpr && ./ga_prdxpr --help && cd ../..         # Show help with examples
cd build/ga_prdxpr && ./ga_prdxpr --list && cd ../..         # List available algebras and products
cd build/ga_prdxpr && ./ga_prdxpr && cd ../..                # Generate everything (searchable reference)
```

**Filtering Options:**

- `--algebra=NAMES` or `--a=NAMES`: Generate only specified algebras (comma-separated)
  - Example: `--algebra=ega2d,ega3d`
  - Available: `ega2d`, `ega3d`, `pga2dp`, `pga3dp`, `cga2dc`, `cga3dc`, `sta4ds`
  - Special keywords: `all` (all algebras), `none` (no algebras)

- `--products=NAMES` or `--p=NAMES`: Generate only specified products (comma-separated)
  - Example: `--products=gpr,wdg,dot`
  - Common products: `gpr`, `wdg`, `dot`, `cmt`, `rgpr`, `rwdg`, `rdot`, `rcmt`,
    `l_contract`, `r_contract`, `l_expand`, `r_expand` (PGA: `l_bulk_contract`,
    `l_weight_expand`, … ), `sandwich_gpr` / `sandwich_rgpr`
  - With `--output=code` also: the complements `l_cmpl` / `r_cmpl` / `cmpl` and the duals
    `l_dual` / `r_dual` / `dual` (PGA `bulk_dual` / `weight_dual` variants)
  - Run `--list` for the full per-algebra set; special keywords `all` / `none`

- `--output=TYPES` or `--o=TYPES`: Show only specified output types (comma-separated)
  - Example: `--output=coeffs,tables`
  - Types: `coeffs` (coefficient expressions), `tables` (basis multiplication tables),
    `metrics` (C++ array exports), `code` (ready-to-paste C++ implementations; opt-in only)
  - Special keywords: `all` (all types), `none` (no types)

- `--show-sym-asym=BOOL`: Show symmetric/asymmetric parts of basis tables
  - Values: `true`, `false`, `yes`, `no`, `1`, `0`
  - Default: `false`
  - Example: `--show-sym-asym=true`

### Use Case Examples

```bash
# Generate everything for EGA2D only
cd build/ga_prdxpr && ./ga_prdxpr --algebra=ega2d && cd ../..

# Show only basis tables for all algebras
cd build/ga_prdxpr && ./ga_prdxpr --output=tables && cd ../..

# Show tables with symmetric/asymmetric decomposition
cd build/ga_prdxpr && ./ga_prdxpr --output=tables --show-sym-asym=true && cd ../..

# Compare geometric product across all algebras (expressions only)
cd build/ga_prdxpr && ./ga_prdxpr --products=gpr --output=coeffs && cd ../..

# Generate metric exports for PGA algebras only
cd build/ga_prdxpr && ./ga_prdxpr --algebra=pga2dp,pga3dp --output=metrics && cd ../..

# View wedge and dot products for EGA3D (tables and expressions)
cd build/ga_prdxpr && ./ga_prdxpr --algebra=ega3d --products=wdg,dot && cd ../..
```

### C++ Code Generation (`--output=code`)

Beyond coefficient expressions and basis tables, ga_prdxpr can emit
ready-to-paste C++ function implementations for diverse products.
Opt-in only — never appears in the default output:

```bash
ga_prdxpr --algebra=ega2d --output=code                  # one algebra
ga_prdxpr --algebra=pga3dp --products=gpr --output=code  # one product
ga_prdxpr --output=all                                   # everything
```

### Available Algebras

- **ega2d**: Euclidean Geometric Algebra 2D G(2,0,0)
- **ega3d**: Euclidean Geometric Algebra 3D G(3,0,0)
- **pga2dp**: Projective Geometric Algebra 2D G(2,0,1)
- **pga3dp**: Projective Geometric Algebra 3D G(3,0,1)
- **cga2dc**: Conformal Geometric Algebra 2D G(3,1,0) (null basis stored)
- **cga3dc**: Conformal Geometric Algebra 3D G(4,1,0) (null basis stored)
- **sta4ds**: Spacetime Algebra G(1,3,0)

### Common Product Types

- Geometric product (available as `operator*()` in the library)
- `wdg` - Wedge (outer) product
- `dot` - Inner (dot) product
- `cmt` - Commutator product
- Left (bulk) contraction (implemented as `operator<<()` in the library)
- Right (bulk) contraction (implemented as `operator>>()` in the library)
- Left expansion (EGA `l_expand`; PGA uses `l_bulk_expand2dp()`/`l_weight_expand2dp()`)
- Right expansion (EGA `r_expand`; PGA uses `r_bulk_expand2dp()`/`r_weight_expand2dp()`)
- `rgpr` - Regressive geometric product
- `rwdg` - Regressive wedge product
- `rdot` - Regressive inner (dot) product
- `rcmt` - Regressive commutator product
- Geometric sandwich product R ⟑ X ⟑ rev(R) → implemented as `rotate()` in EGA
- Regressive sandwich product M ⟇ X ⟇ rrev(M) → implemented as `move2dp()`/`move3dp()` in PGA
- Complements `l_cmpl` / `r_cmpl` (odd dim: `cmpl`) and duals `l_dual` / `r_dual`
  (odd dim: `dual`; degenerate PGA: `bulk_dual` / `weight_dual`) — emitted by
  `--output=code` (they implement `*_ops_basics.hpp`)

**Note**: PGA algebras have additional products for bulk/weight operations
(`l_bulk_contract2dp()`, `r_weight_expand3dp()`, etc.). Use `--list` or
`--algebra=pga2dp` / `--algebra=pga3dp` to see all available products.

### Default Behavior

With no arguments, `ga_prdxpr` generates complete output for all algebras, products, and
output types. This serves as a comprehensive searchable reference.
