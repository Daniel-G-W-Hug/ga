# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this
repository.

## Commit policy (MANDATORY)

**Never commit on your own initiative.** After completing and verifying a change, present
the result and wait for the user's explicit request to commit. This includes follow-up
work: an instruction like "apply the fixes" or an earlier "commit everything" authorizes
that step only -- it does NOT extend to committing later changes in the same session.
When in doubt, leave the working tree for review and say it is ready.

## Project Paths and Build System

**CRITICAL PATH INFORMATION:**

- **Project Root**: the repo checkout, written `<repo>/` below. Checkout locations
  differ per machine and per OS, so paths here are always repo-relative -- do not
  hardcode one. Derive an absolute path from the session's working directory or from
  `git rev-parse --show-toplevel` when a tool needs one.
- **Build Directory**: `<repo>/build/`
- **Running binaries**: from `build/`, by their path below it (`./ga_test/ga_ega_test`).
- **Source Files**: the library's headers under `<repo>/ga/` (one folder per algebra
  family, `ga/<family>/`); the modules' sources in `<repo>/[module]/src/` or
  `<repo>/ga_prdxpr/src_prdxpr/`
- **Temporary and debug files** never go into the source tree: use the session's
  scratchpad directory when the session provides one, `build/` otherwise.

**Build Directory Structure:**

```text
<repo>/build/                                       # Main build directory (working directory)
├── ga_lua/ga_lua                                   # Lua interface executable
├── ga_test/                                        # doctest-based test suite
│   ├── ga_ega_test                                 #   Euclidean GA tests (2D/3D)
│   ├── ga_pga_test                                 #   Projective GA tests (2dp/3dp)
│   ├── ga_sta_test                                 #   Space-Time Algebra (STA4D) tests
│   ├── ga_cga_test                                 #   Conformal GA tests (cga2dc + cga3dc)
│   ├── ga_{ega,pga,sta,cga}_test_float             #   the four base suites with value_t = float
│   ├── ga_appl2dp_test                             #   PGA2D applications (kinematics/frame trees)
│   ├── ga_appl3dp_test                             #   PGA3D applications (generic geometry/kinematics/mechanics)
│   ├── ga_integrator_test                          #   ODE integrators: RK4, ABM2, DOP853 (+ timing)
│   ├── ga_stencil_test                             #   FD stencil generator (detail/ga_stencil.hpp)
│   ├── ga_header_test                              #   every public header compiled alone, all linked together
│   ├── ga_stencil_test_no_fma                      #   the same without FMA contraction (not on MSVC)
│   ├── ga_export_python_cases                      #   emits cross-check JSON for ga_py tests (python_utilities/)
│   ├── ga_bench_transformations                    #   rotate / move* / transform, one and many objects, vs classical code
│   ├── ga_bench_linear_maps                        #   linear maps and the camera vs matrix code
│   ├── ga_bench_field_operators                    #   nabla and laplacian of a function vs classical code
│   ├── ga_bench_mesh_mass_properties               #   mesh mass properties vs Eberly's formula
│   ├── ga_bench_contact_friction                   #   a sliding and a rolling contact vs a pin, per step
│   ├── ga_bench_maxwell_grid                       #   Maxwell on a grid: the GA forms vs classical code (--scan)
│   ├── ga_bench_poisson_grid                       #   Poisson on a grid: the solver vs a classical CG
│   └── ga_vtk_examples                             #   example files for ParaView; target ga_vtk_pictures draws them
├── ga_prdxpr/                                      # Code generator + its own tests/tools
│   ├── ga_prdxpr                                   #   main product-expression generator
│   ├── ga_prdxpr_parser_test                       #   sandwich expression parser tests
│   ├── ga_prdxpr_rule_generator_test               #   rule/metric/dual/complement table dump
│   └── ga_prdxpr_viscmp                            #   visual comparison helper
└── ga_py/_ga_py.cpython-<ver>-<plat>.so            # nanobind Python extension (opt-in, see below)
```

**Notes:**

- The `ga_py` extension is built only when CMake is configured with
  `-D_GA_BUILD_PYTHON=ON` (see the "Python wrapper" section). Without that flag the
  `build/ga_py/` directory is absent.
- `ga_lua` requires Lua + sol2 — the target is skipped when the optional dependency is
  not found (see "Dependencies").
- Source modules without a runtime binary: `ga/` (header-only library), `ga_bindgen/`
  (libclang scanner, run via its own venv — see "Python wrapper").
- **Scope of this repository:** the generic library, generators, bindings, generic tests,
  a generated `ga_docu/ga_docu.pdf`, and a short tutorial for readers who do not know
  geometric algebra, `ga_docu/ga_tutorial.pdf` with its LaTeX sources beside it.
  Application-specific test bundles and the LaTeX sources of `ga_docu.pdf` are not part
  of it. An enclosing build may attach modules of its own through the `GA_PRIVATE_DIR`
  overlay hook (see `ga_test/CMakeLists.txt`); standalone builds simply leave it unset.

This project uses CMake (minimum version 3.28) with C++23 standard.

**IMPORTANT: Always use out-of-source builds exclusively in the `build/` directory.**

```bash
# Configure (from project root)
mkdir -p build
cd build
cmake ..

# Build (from build directory)  
cmake --build .

# Clean build (if needed)
cd .. && rm -rf build && mkdir build && cd build && cmake ..
```

**Critical Build Requirements:**

- ALL build artifacts must be generated in `build/` directory only
- NEVER run cmake directly in source directories (ga_lua/, ga_test/, etc.)
- NEVER run make/ninja commands outside `build/` directory
- Build directory structure: `build/ga_lua/`, `build/ga_test/`, `build/ga_prdxpr/`, etc.
- Always run builds from the project root's `build/` directory

**A NEW FILE IS NOT DONE UNTIL IT IS IN THE CMake FILE LIST (2026-08-30).** After
adding, renaming or deleting any source or header, check the enclosing
`CMakeLists.txt` and update its file list. Nothing enforces this, and the failure
is silent in both directions:

- **`ga` is an INTERFACE library**, so its `set(HEADERS ...)` list is never
  compiled -- an omission produces no error, no warning, and not even a wrong
  build, because ninja tracks headers through the compiler's own depfiles and
  rebuilds correctly regardless. The list is the target's *declared file set*:
  what an IDE shows for the target, and the manifest a rename is checked
  against. It is invisible precisely because nothing depends on it.
- **A stale entry** -- a path left behind by a rename or deletion -- is the same
  class in reverse, and equally quiet for the same reason.

That is how `ga/CMakeLists.txt` came to be missing **29 of its 101 headers**: the
entire CGA algebra (`ga_cga.hpp`, both `ops` triples, the six `mvec*dc` headers,
`ga_fmt_cga.hpp`) plus its storage primitives `vec5_t`,
`bvec10_t`, `mvec32_t`, and later additions -- the three `ops_calculus` headers,
both `ops_contact` headers, `ga_usr_fd.hpp`, `ga_usr_geodesics.hpp`. Each was
added over months by someone who never had a reason to open the build file. The
check is one comparison of the list against the directory; run it whenever a file
appears or disappears, not once a year.

**Build Workflow:**

1. Always start from the project root directory (`<repo>/`)
2. Ensure `build/` directory exists: `mkdir -p build`
3. Navigate to build directory: `cd build`
4. Configure: `cmake ..`
5. Build: `cmake --build .`
6. Run executables: `cd ga_lua && ./ga_lua && cd ..`, `cd ga_test && ./ga_ega_test &&
   cd ..`, etc.
7. For refactoring with reference output data always match reference output 100%
   character-identical

## Running Tests

Execute test binaries from the build directory (ensure you're in `build/` directory):

```bash
cd ga_test && ./ga_ega_test && cd ..    # Tests for Euclidean GA
cd ga_test && ./ga_pga_test && cd ..    # Tests for Projective GA
```

**Runtime note (Debug builds):** `ga_appl3dp_test` (generic geometry/mechanics, 37586
assertions) is the long pole in a `Debug` build (the default `CMAKE_BUILD_TYPE`) — a
2-minute command timeout may kill it mid-run. Give it a generous timeout (>=300 s) and run
it on its own rather than chained behind the other suites. For a fast full-suite pass,
configure a separate `Release` build (`cmake -DCMAKE_BUILD_TYPE=Release ..`), where it
takes about 28 s (measured 2026-12-26) — at the cost of a longer one-off compile.

**`doctest::Approx` is absolute for small values -- write `.scale(0.0)` for them.** It
accepts a deviation of `epsilon * (1 + max(|a|, |b|))`, so a value below 1 is compared
against `epsilon` itself, and a value below `epsilon` equals anything, zero included: a
contact's threshold of 1e-6 passed the default 1.2e-5 whatever it was. Lengths, angles and
errors in SI units are such values. `Approx(v).epsilon(e).scale(0.0)` is relative alone;
for a value that passes through zero give its amplitude, `.scale(amplitude)`, and for an
expected zero the size of what cancels (with `.scale(0.0)` even two exact zeros compare
unequal). Likewise a difference tested against a bound, `abs(a - b) < tol`: where both
values are smaller than `tol`, it cannot fail.

**Selecting a test case whose name contains a comma — escape it as `\,`.** doctest
tokenises every filter string (`-tc`/`--test-case`, `-tce`, `-ts`, `-tse`, `-sc`, …) on
commas, so an UNESCAPED comma splits the pattern in two and the filter matches nothing —
while reporting `0 passed / N skipped`, which reads exactly like a pass rather than like a
filter that selected nothing. `parseCommaSepArgs` honours a backslash escape, so the case
is perfectly selectable; a comma in a `TEST_CASE` name is allowed and needs no rename.
About a third of this tree's case names contain one, so this comes up often. Verified on
doctest 2.5.3, both directions and for exclusion filters too:

```bash
./ga_test/ga_pga_test -tc="some case, with a comma"    # 0 cases — matches NOTHING
./ga_test/ga_pga_test -tc='some case\, with a comma'   # 1 case  — the intended one
```

Use SINGLE quotes in the shell, or it eats the backslash before doctest sees it. When a
filter returns an unexpected count, check the escaping before concluding anything about
the tests: prefer exact full case names over wildcard substrings, since a wildcard can
widen a selection silently while an exact name fails loudly.

### The equivariance pattern -- a reading off a motor is tested at more than one heading

A number read off a motor (an angle, a heading, a controller's error) goes through the
logarithm, a chart that is one-to-one only near the identity, and a test at heading zero
sees none of its failure classes (wrap and double cover, non-additivity, conditioning
near a half turn). `ga_test/src/ga_test_equivariance.hpp` turns the WHOLE scene -- every
motor `M` becomes `G ⟇ M` -- by 0, 90, 180, 270, 365 and 719 degrees about a vertical
axis off the origin, and returns the largest deviation: `body_invariance{2,3}dp` (a
body-frame reading must not change) and `world_covariance{2,3}dp` (a world-frame reading
must turn with `G`). Use it for every new reading off a motor, with a falsification arm
(the absolute-log reading fails both by ~12; see the PGA contract tests).

### Counting what an operation evaluates (`ga_test_op_count.hpp`)

`ga_test/src/ga_test_op_count.hpp` counts the multiplications and additions an operation
evaluates while it runs: `op_count::count([&] { return rotate(v, R); })`, with the
operands built over the number type `counted` (`op_count::general<vec3d>()`) instead of
`value_t`. Two checks per algebra stand on it, in the contract tests: **a product
evaluates the terms of its algebra and no more** (one multiplication per pair of blades
whose product is not zero; no count is written down), and **the sandwiches' counts are
pinned**, for one object and for a list. A change that makes a sandwich cheaper updates
its number; one that makes it dearer owes a reason. Count before claiming that a form
needs fewer operations, and bench before claiming that it is faster: the compiler removes
common expressions and vectorizes. Not countable: what calls `<cmath>` or divides under a
guard (`exp`, `log`, `nrm`, `unitize`, `inv`).

### Generated cross-check tests -- regenerate when an overload is added or removed

`ga_test/src/ga_<alg>_crosscheck_test.hpp` (one per algebra) are GENERATED by
`ga_test/utilities/gen_crosscheck_tests.py`: every typed product overload of
`ga_<alg>_ops_products.hpp` and every typed unary operation of `ga_<alg>_ops_basics.hpp`
is checked against the same operation on the full multivector, operands and result lifted
into it. A dropped term, a wrong sign or a result type too narrow for the true result
shows up as a disagreement. The overload list is read from the headers with libclang, so
after adding, removing or renaming an overload, regenerate and rebuild:

```bash
ga_bindgen/.venv/bin/python ga_test/utilities/gen_crosscheck_tests.py
ga_bindgen/.venv/bin/python ga_test/utilities/gen_crosscheck_tests.py --check  # stale?
```

**The library's pre-commit hook refuses a commit whose cross-checks are not current**
(2027-01-02), on the staged content and in some 3 seconds, where a products or basics
header, a cross-check or the generator is staged
(`ga_test/utilities/check_test_sources.py --staged`). It also refuses when the generator
stops, as it does for an overload of three operands that its table `CALL3` does not know.

**Every test header compiles alone; check it on demand.** A header that leaves the
library, doctest or its `using namespace` lines to the test program still builds, but an
IDE reads it on its own and marks its names as unknown. No hook checks it: run the script
from time to time, and after adding a test header.

```bash
python3 ga_test/utilities/check_test_sources.py            # all headers, some 20 s, and
                                                           # the cross-checks
python3 ga_test/utilities/check_test_sources.py ga_test/src/ga_pga3dp_test.hpp   # one
```

A typed overload that DIFFERS from its full-multivector form on purpose goes in the
generator's `EXEMPT` set, with the reason, and is pinned by hand instead: `unitize()` of a
PGA vector divides by the signed weight, of a multivector by the unsigned weight norm.
The hand-written companions, one set per suite: `ga_<family>_fmt_test.hpp` (the
formatting contract, run-time format specs included), `..._contract_test.hpp` (the
arithmetic of every value type and the remaining operations against known answers) and
`..._preconditions_test.hpp` (refused inputs, with the message pinned).

## Running Applications

Execute applications from the build directory:

```bash
cd ga_lua && ./ga_lua && cd ..                    # Interactive Lua shell
cd ga_lua && ./ga_lua script.lua && cd ..         # Run Lua script
cd ga_prdxpr && ./ga_prdxpr --help && cd ..       # Code generator - see README.md for details
```

**Note:** For complete `ga_prdxpr` usage documentation, see the
[README.md](README.md#ga-product-expression-generator-ga_prdxpr) file.

## Project Architecture

This is a header-only geometric algebra library (`ga/`) with accompanying modules:

- **ga/**: Core header-only GA library: Euclidean (EGA 2D/3D), projective (PGA
  2DP/3DP), space-time (STA4DS) and conformal (CGA 2DC/3DC) algebra
- **ga_test/**: Test suite using doctest framework
- **ga_lua/**: Lua scripting interface for GA operations
- **ga_py/**, **ga_bindgen/**: the Python bindings and their generator (see "Python
  wrapper")
- **ga_prdxpr/**: Code generator for GA product expressions, all seven algebras (`ega2d`,
  `ega3d`, `pga2dp`, `pga3dp`, `sta4ds`, `cga2dc`, `cga3dc`)

### Notation Conventions

When writing documentation, comments, or mathematical expressions for this codebase, use
the following notation:

| Symbol       | Unicode | LaTeX                         | Meaning                                     |
| ------------ | ------- | ----------------------------- | ------------------------------------------- |
| ⟑            | U+27D1  | `\wedgedot` (MnSymbol)        | Geometric product (EGA/STA)                 |
| ⟇            | U+27C7  | `\veedot` (MnSymbol)          | Regressive geometric product (PGA)          |
| $\tilde{M}$  | —       | `\tilde{}`                    | Reverse of M (`rev(M)` in code)             |
| $\utilde{M}$ | —       | `\utilde{}` / `\undertilde{}` | Regressive reverse of M (`rrev(M)` in code) |

**Notes:**

- **Markdown files** (`.md`): use `\utilde{}` — works natively in LaTeX (Markdown
  previewers) without a package import
- **LaTeX documentation** (`ga_docu`): use `\undertilde{}` from the `accents` package
  (`\usepackage{accents}`)
- **LaTeX math (`ga_docu` `.tex`)**: write the geometric product as `\wedgedot` (⟑) and the
  regressive product as `\veedot` (⟇), both from `MnSymbol` — not as bare juxtaposition.
  `\wedgedot` is the EGA/STA product, `\veedot` the PGA product; e.g. rotor sandwich
  `R \wedgedot X \wedgedot \rev{R}`, motor sandwich `M \veedot X \veedot \rrev{M}`. Prose
  and `.md` may use the Unicode ⟑/⟇ directly.
- For unit motors, `rev(M)` and `rrev(M)` coincide as group inverses, but the symbols and
  function names are kept distinct throughout this codebase
- Motor composition (PGA) uses ⟇: `M₁ ⟇ M₂` corresponds to `rgpr(M1, M2)` in code
- The rigid-motion sandwich differs by algebra — the product and the reverse must match:
  - **EGA / STA** (rotor): $R ⟑ X ⟑ \tilde{R}$ — geometric product `⟑` with reverse `rev`;
    corresponds to `rotate(X, R)` (EGA) / `transform(X, R)` (STA) in code
  - **PGA** (motor): $M ⟇ X ⟇ \utilde{M}$ — regressive product `⟇` with regressive reverse
    `rrev`; corresponds to `move2dp(X, M)` / `move3dp(X, M)` in code

### Markdown Formatting

When writing or editing `.md` files in this repository, wrap prose at **column 90** to
match the editor's auto-wrap setting (VS Code line break at column 90). This applies to
paragraphs, bullet items, blockquotes, and lead-in sentences before code blocks.

**Exceptions — keep on a single line even if wider than 90 columns:**

- **Tables** — Markdown table rows must stay on one physical line; let columns be as wide
  as needed. Do not soft-wrap table cells.
- **Code fences** — preserve the original code's line lengths verbatim; do not reflow code
  to fit 90 columns.
- **URLs and reference-style link targets** — let them overrun rather than break the link.
- **Headings** — keep on one line even if a long heading exceeds 90.

**Column 90 means 90 CHARACTERS, and `awk length` counts BYTES (2026-09-13).** This prose
uses em dashes and `—` is three bytes in UTF-8, so `awk 'length>90'` reports a compliant
line as 92 and a checking pass then "fixes" lines that were fine. Check with Python:

```bash
python3 -c "
for i, l in enumerate(open('FILE', encoding='utf-8'), 1):
    if len(l.rstrip()) > 90: print(i, len(l.rstrip()))"
```

To see only what a change introduced, subtract the lines already over the limit at `HEAD`
(`git show HEAD:FILE`) — most long-lived files here have a few, and re-wrapping those is
churn, not a fix.

### C++ Formatting (clang-format — MANDATORY before writing/committing)

**Run clang-format on every C++ file you generate or edit, before considering the change
done.** The repo style is a **committed repo-local `.clang-format` at the repo root**
(added so co-workers get identical formatting regardless of their global config; it is a
verbatim copy of the maintainer's former global `~/.clang-format`). clang-format finds it
by searching upward from the file's directory, so the file must live **inside the repo
tree** when formatted (a temp file under `/tmp/` silently falls back to LLVM defaults — see
the "clang-format gotcha" note later in this file).

**Version floor — 22 or later, NOT a pin (2026-08-30).** The tree was first
formatted with **clang-format 22.x**, and the config alone does not pin output across
majors (different versions can reorder includes and break lines differently) — so the
question is empirical, and it was measured rather than assumed: **clang-format 23
produces byte-identical output to 22 on every tracked C/C++ file.** The format guard
therefore accepts **22 or newer** and skips only on something older, which could
reflow the tree.

**Before raising the floor, re-measure.** The check is one loop, and it is the only
thing that makes the floor trustworthy:

```bash
# 0 differing files = that major agrees with the tree and may become the new floor
for f in $(git ls-files '*.hpp' '*.cpp'); do
    clang-format "$f" | cmp -s - "$f" || echo "would reformat: $f"
done
```

An enclosing build that adds sources of its own should run the same sweep over those
too before trusting the result.

```bash
clang-format -i path/to/file.cpp   # format in place (picks up the repo-root .clang-format)
```

Why this matters: the editor reformats on save with the same config, so unformatted output
gets reflowed later — which **churns line numbers and re-sorts `#include` groups**,
producing noisy, hard-to-review diffs and stale `file:line` references. Formatting up
front avoids that.

Key settings to match even when hand-writing (full config in the repo-root `.clang-format`):

- **`ColumnLimit: 90`** — the hard wrap limit (this is the minimum to respect).
- `IndentWidth: 4`, `UseTab: Never`; `BreakBeforeBraces: Stroustrup`; `IndentCaseLabels:
  true`.
- `PointerAlignment: Left` / `ReferenceAlignment: Left` → `Type* p`, `Type& r` (compatible
  with the east-const convention below: `Type const& name`).
- **Includes stand in three groups: the C++ standard library, then the other libraries
  (fmt, Eigen, doctest, ...), then our own headers.** An empty line separates the groups,
  one stands before the first include and one after the last. clang-format sorts within
  each group and moves nothing across an empty line, so let it settle the order there.
  Our own headers may keep several blocks; system headers (`<unistd.h>`), includes inside
  an `#if` and includes placed after code on purpose stay where they are. Check it after
  adding a file or an include (about a second; `--fix` moves the lines):

  ```bash
  python3 ga_test/utilities/check_include_order.py
  ```
- `EmptyLineBeforeAccessModifier: Always`, `EmptyLineAfterAccessModifier: Always`;
  `MaxEmptyLinesToKeep: 2`.

#### Comment formatting — protect display formulas from reflow

clang-format reflows each run of consecutive `//` lines as one paragraph (ReflowComments),
which **collapses an indented formula or matrix into the surrounding prose** when nothing
separates them. To keep a display block readable:

- **Bound every display block with blank `//` lines.** An empty comment line is a
  paragraph boundary clang-format will not cross, so the block survives intact. Without
  it, a `//   X = ...` line wedged between two prose lines gets reflowed into the text.
- **Indent display lines** (4–5 spaces after `//`) so equations read as set-apart blocks.
- **Keep multi-line blocks contiguous** — matrix rows / multi-line equations take blank
  `//` lines only at the block's *outer* boundaries, never between the rows.
- **A definition list is the opposite of a matrix** — its items are *separate* blocks, so
  put a blank `//` between every item and keep each item to one line; otherwise reflow
  merges adjacent items and orphans the wrapped words. Aligning the `:` reads well (see
  the `joint{2,3}dp` enums).

```cpp
// prose introducing the step ... :
//
//     P_new = P (x) exp(0.5 * B_rel * dt)        [P = body->parent motor]
//
// prose continuing after the formula ...
```

The mechanics headers (`ga/pga/ga_pga{2,3}dp_ops_mechanics.hpp`) follow this throughout.

### Library Usage Patterns

The library provides four entry points, one per algebra family:

- `#include "ga/ga_ega.hpp"` for Euclidean GA (2D, 3D)
- `#include "ga/ga_pga.hpp"` for Projective GA (2dp, 3dp)
- `#include "ga/ga_sta.hpp"` for Space-Time Algebra (4ds)
- `#include "ga/ga_cga.hpp"` for Conformal GA (2dc, 3dc)

Critical usage requirements:

1. Refused inputs throw: `std::runtime_error` from the degeneracy guards
   (`ga/detail/ga_error_handling.hpp`), `std::invalid_argument` for a violated
   precondition. A program catches them at its top level, as `ga_lua` does; doctest
   reports one that escapes a test case as a failure.
2. Use namespace `hd::ga` and one of `hd::ga::ega`, `hd::ga::pga`, `hd::ga::sta` or
   `hd::ga::cga`
3. **Always enclose left/right contractions (`<<` and `>>` operators) in parentheses due
   to operator precedence**
4. The base scalar type `value_t` is double, or float with the compile definition
   `_HD_GA_VALUE_T_FLOAT` for the whole program (see `ga/ga_value_t.hpp`)

### Header layering — where to find a `ga/` operation

Each algebra's operations are split across a fixed set of `ga/<family>/ga_<alg>_ops*.hpp`
headers (`<family>` ∈ `ega, pga, sta, cga` — the four umbrellas `ga/ga_<family>.hpp` stay
at `ga/`)
(`<alg>` ∈ `ega2d, ega3d, pga2dp, pga3dp, sta4ds, cga2dc, cga3dc`), layered by what they
build on. **Every
file lists the functions it provides in a `// provides ... operations:` comment placed
directly after its includes, BEFORE the first `namespace` line** — read that block first
when hunting for a function; it is the authoritative per-file index. The position is
uniform on purpose (moved there 2026-09-13): the block describes the FILE, and in the
seven headers that open a `hd::ga::detail` section first it used to sit after those
helpers instead — as far down as line 247 in `ga_sta4ds_ops.hpp`, where nobody looking
for the index would find it. The split:

| File | Provides (operations defined there) |
| ---- | ----------------------------------- |
| `ga_<alg>_ops_basics.hpp` | involutions (`gr_inv`, `rev`, `rrev`, `conj`); complements (`l_cmpl`/`r_cmpl`, `cmpl`); duals (`*_bulk_dual`, `*_weight_dual`); `bulk`/`weight`; norms (`bulk_nrm{,_sq}`, `weight_nrm{,_sq}`, `geom_nrm{,_sq}`); `bulk_normalize`, `unitize`; **CGA only:** the four-part round/flat split (`round_bulk`/`round_weight`/`flat_bulk`/`flat_weight` + their norms), `center_nrm{,_sq}`, `cconj`, and **`is_flat`/`is_round`** — which of the two object kinds a grade carries (a bivector is a dipole OR a flat point, a trivector a circle OR a line, a quadvector a sphere OR a plane; flat = carries the point at infinity, tested on the split so it needs no product, and by a LENGTH since 2027-01-02: flat from the radius `flat_radius` on, 1e8 in double and 300 in float, wherever the object lies; the optional argument is that length, a relative tolerance is refused; `is_degenerate` and `radius_sq` follow the same rule -- gates: the suite "CGA flat or round") |
| `ga_<alg>_ops_products.hpp` | `dot`/`rdot`; `wdg`/`join`, `rwdg`/`meet`; contractions (`<<`, `>>`, `*_bulk/weight_contract`); expansions (`*_bulk/weight_expand`); `cmt`/`rcmt`; `operator*`(=`gpr`)/`rgpr`; `inv`/`rinv` |
| `ga_<alg>_ops.hpp` | higher-level ops built on basics+products: `angle` (atan2 of the sine and the cosine since 2026-12-24, accurate at every angle; `rapidity` in STA likewise from the sinh); **`exp`/`log`/`sqrt`** (w.r.t. `gpr`, EGA/STA only) and **`rexp`/`rlog`/`rsqrt`** (w.r.t. `rgpr`, PGA/CGA — the r-prefix marks the regressive product; the unprefixed names stay reserved there); **one logarithm contract in every algebra (2026-12-22)**: `log` / `rlog` invert their exponential on the versor, on both sheets, wherever it determines its generator (sta4ds: a far-sheet boost reads `f B + pi J`), within 64 eps of -1 the generator of -R (ega2d: `log(-1) = pi`, its plane is unique), `sqrt` / `rsqrt` = `exp(log / 2)` (the PGA `rsqrt` keeps its closed form on the near sheet and computes `rexp(rlog / 2)` on the far one, where the closed form missed by up to 1.9e-3 near a full turn; near the far root a product-built motor's logarithm amplifies its rounding, \~1/angle^2, and cga3dc may refuse such a product -- gates "pga2dp / pga3dp: rlog and rsqrt over angles, pitches and distances", "cga2dc / cga3dc: rlog and rsqrt over rotations, translations, dilations"), and `log_shortest` (EGA, STA) reads the transformation like `rlog_shortest`; the sta4ds `log` takes a rotor as simple when its pseudoscalar part is rounding at the rotor's scale, and the plane of the larger of its two parts directly (until 2026-12-22 it threw for a boost with a turn of 1e-8 rad and returned the null rotor 1 + N, \|N\| = 30, 179 off; gate "sta4ds: log inverts exp on the rotor; far-sheet boosts; the far root"), and on the far sheet near a null plane, where `exp` of the exact generator loses more than 1e-3 of R, the generator of -R (2026-12-24; until then -(1 + N) with rounding in N read 7e8, and a turn whose plane a fast observer sees tilted was read as a boost: gate "sta4ds: log near a null plane"); **the root of any multiple of a versor is the versor's root, in every algebra** (2026-12-24: the PGA `rsqrt` unitizes first, sta4ds' `sqrt` no longer reads a rotor scaled below 3e-8 as 1); pga3dp `rexp` keeps a screw's scalar part down to `detail::rotation_floor` in every precision (dropped, it added up over the steps of a motion in float; double unchanged to the bit); **PGA only (2026-10-28): reading a motion off a motor as a NUMBER** — `rlog_shortest` (the shortest representative, \|angle\| ≤ π), `motion_error_body` / `motion_error_world` (the twist from `M_ref` to `M`, the log of the RELATIVE motor), `rlog_continued` (the generator nearest a previous one, so a read-out follows any number of turns) — ga_docu "Reading an angle off a motor"; an absolute `rlog` is not an error, its components are not separate motions; `get_motor*`; `move{2,3}dp`/`rotate`; **EGA3D only (2026-12-12): the Euler angles of a rotor** -- `euler_zyz` / `rotor_from_euler_zyz` (proper, R = R_z R_y R_z) and `euler_zyx` / `rotor_from_euler_zyx` (yaw, pitch, roll); the angles rebuild the ROTOR, sign included, so the outer ones lie in (-2 pi, 2 pi], and at a gimbal lock `euler_zyz` returns alpha = gamma (beta = 0) or alpha = -gamma (beta = pi), `euler_zyx` a roll of 0; **EGA: a rotor from a rotation matrix and back** (`get_rotor_from_matrix`, `rotation_matrix`, EGA2D and EGA3D; from a frame `get_rotor_from_frame`, EGA3D only; matrices act on column vectors, stored as arrays of rows; the 2D rotor from the half-angle form `2 + f1 e1 + f2 e2 = 4 c0 R` or its companion, `detail::ega2d_turn_rotor`, -e12 at m = -1), **fitted to pairs of directions** (`fit_rotor`: the top eigenvector of a symmetric 4 x 4 problem on the even subalgebra, the kernel `detail::ega3d_fit_rotor` returning the rotor and the eigen-gap, each caller wording its own refusal) **and the polar decomposition (2026-12-22, EGA2D and EGA3D)**: `polar_decomposition(A, tol)` -> `{R, S}`, `A x = rotate(S x, R)`, R with c0 >= 0, S symmetric positive semidefinite; R is fit_rotor's eigenvector for the pairs `(e_k, A e_k)`, exact at a half turn and at rank two (where `A (A^T A)^(-1/2)` returns NaN); refuses `det A < 0` (fit_rotor gives the nearest rotation there) and a rank below two; in 2D R turns by `atan2(a10 - a01, a00 + a11)` (`detail::ega2d_turn_rotor`), unique for every A != 0 with det A >= 0, rank one included, so only `det A < 0` and `A = 0` are refused -- gates "ega2d: the rotor of a rotation matrix, and back", "ega3d: the rotor of a frame, of a rotation matrix, and fitted to pairs", "ega2d: the polar decomposition, a stretch then a turn", "ega3d: the polar decomposition, a stretch then a turn"; projections/rejections, `reflect_on`/`invert_on`, `expand`, `att`, `dist*`, **PGA only (2026-11-14): distances of bounded objects** — `segment_distance` (two segments, clamped to their ends; `dist3dp` of two lines is the unbounded lines'), `convex_distance(faces, P)` / `convex_distance(faces, A, B)` with `box_faces` (how far a point, or exactly a segment, is outside a convex region given by its face planes / lines: the largest wedge with a face, never more than the Euclidean distance) — **and `turn_about(M, axis)`** (pga3dp: a motor's turn about a direction, the twist of the swing-and-twist split, what a ball joint's range is stated in; not `twist_angle`, a twist is a velocity here); `is_congruent`/`is_close`; the versor-equality test, named per algebra's sandwich verb: `is_same_rotation` (EGA), `is_same_motion` (PGA), `is_same_transform` (STA); **PGA only: `to_vec{2,3}d` / `to_bivec3d` / `to_scalar3d` / `to_pscalar2d`** -- the Euclidean (ega) content of a pga object, the return trip of the lift (see the EGA/PGA bridge below) -- **and `couple(M)`**, a torque lifted to the bivector of zero weight whose bulk is `M` (2026-11-28; `to_bivec3d` / `to_pscalar2d` its return trip, the same moment about every point); **`normal_from_plane(t)` / `plane_from_normal(n, P = O_3dp)`, in 2D `normal_from_line(l)` / `line_from_normal(n, P = O_2dp)`** (2026-12-28): the unit normal and the unitized plane or line, inverse to each other with `sup()` as the point; each argument projective or Euclidean (`Vec3d`, `Vector3d`, `Point3d`; the position then decides what it is), a projective normal with weight (a point: exchanged arguments), a zero normal and ideal objects refused; the signs they settle -- the plane's normal is the LEFT weight dual, a line's normal lies to the right of its direction, `l_z = n . P` but `t_w = -n . P` |
| `ga_<alg>_ops_mechanics.hpp` (PGA2DP/3DP only) | rigid-body dynamics: `Inertia{2,3}dp`, **`get_mesh_inertia` / `make_body_from_mesh`** (3D: the volume, centre and inertia map of a closed triangle mesh as `mesh_mass_properties3dp`, the mesh's closedness and orientation checked, the vertex centroid as reference point), **`move_inertia(I, M)`** (the map of the body moved by a motor: `L I L^-1`, a translation the whole parallel-axis shift), **`principal_axes(I)`** (the principal frame's motor and moments; a principal body gets the identity), `pose`/`motor` converters (`motor_from_pose3dp`, `pose3dp_from_motor`), moving-frame kinematics, `static_/kinematic_/dynamic_system{2,3}dp`, force elements (`grounded_spring`), **the joint builders refuse what their screw would misread** (2026-12-24, `std::invalid_argument` before anything is added: a pivot that is not a unitized point, an axis, direction or normal that is not a unit direction, to `eps_congruent`; the screw is linear in both, so a pivot of weight -1 reversed the joint, an axis of length 2 doubled its angles and pivot and axis exchanged reversed it, all silently; `closed_loop_system{2,3}dp` builds through them, `ga_py.systems` refuses alike), **`moment_about(R, F)`** (the torque of a force line about a point, `bulk(F) - r ^ att(F)`, same expression in 2D and 3D), **`jacobian_columns` / `jacobian`** (a frame's space or body Jacobian: the world joint screws as twists, or flat row-major; `jacobian(f, joints)` the columns of the listed joints, every screw of each), **`screw_axis`** (Chasles' axis, full angle and distance of a motor or twist; `screw_axis{2,3}dp`; of a motor its SHORTEST representative since 2026-10-28, so `M` and `-M` read alike), **`total_mass` / `centre_of_mass` / `centre_of_mass_velocity` / `centre_of_mass_acceleration` / `gravity_wrench`** (the centre of mass as the unitized projective point sum `Σ mᵢ Cᵢ` — its weight IS the total mass, no division; gravity as ONE wrench, the sum of force lines, whose moment about the centre of mass vanishes; the velocity and acceleration are the SAME mass weighting applied to the bodies' own, so all three agree by construction — `total_mass() * a_C` is the net external force, the centroidal statement a walking controller commands), **`total_momentum()`** (the whole mechanism's momentum as ONE bivector: its weight is `total_mass() * v_C`, its moment about a point the angular momentum there, and in free flight the moment about the centre of mass is conserved whatever the joints do — a hand-rolled sum over SOME of the bodies is not), `set_joint` / `set_joint_rate` / `dof_joints`, **`mass_bias()`** (the `{M, RHS}` of the joint-space equation of motion `M q̈ = RHS + τ − Gᵀλ` in ONE assembly pass, the registered actuator torques EXCLUDED — the read-off a torque-computing feedback law consumes without seeing its own output; unlike `mass_matrix()` it retains driven-joint moving-base inertia), **the assembly behind it is RECURSIVE since 2026-10-01** (the composite rigid body algorithm and the Newton-Euler backward pass -- one forward pass for the world motors, velocities and bias accelerations, composite inertias and wrenches from the leaves up, each column of `M` walked up its coordinate's ancestors; on a 96-revolute chain 40 us against 31 ms); **`mass_bias_direct()`** keeps the O(n^3) virtual-work sum as the reference it is gated against to 1e-12 over every joint family with a driven moving base -- nothing in the dynamics calls it, **forward dynamics by the articulated-body algorithm since 2026-10-01** (`joint_accelerations()`, `sync_accelerations()` and the open-chain RK4 / ABM2 step: O(n), `M` never formed; the gate keeps the LU solve of `mass_bias()` as its reference, equal to 1e-12, ABA the smaller residual of the two -- on a 192-revolute chain 73 us against 1.7 ms; the closed-loop KKT layer still solves with `M`, which it needs) and **`inverse_dynamics(qdd)`** (the recursive Newton-Euler algorithm, O(n): the `tau` of `M q̈ = RHS + tau` in `mass_bias()`'s convention, registered actuator torques excluded; gated against `M q̈ − RHS` and by the round trip `inverse_dynamics(ABA(tau)) = tau`), **`coriolis_matrix()`** (2026-10-01: `C(q, q̇)`, the Christoffel-consistent factorization `C = Σ Jᵀ(I J̇ + B(v) J)`, `B(v) x = ½([v, I x] − I[v, x] + [x, I v])` with `[a, b] = rcmt(a, b)`, O(n²) per subtree; `C q̇` is the velocity-product bias where nothing but the coordinates moves, and `Ṁ − 2C` is skew with a driven base too -- gated by both, `Ṁ` by central differences along the motion at second order; each gate alone misses one of the two ways to break `B`), **`joint_torques()`** (the registered actuator torques at the current clock, one per dof coordinate -- what `mass_bias()` leaves out; a controller that probes its plant by setting a torque reads the change here), `mass_matrix()` (the dof joints' bodies only, the driven ones left out; by the same composite walk since 2026-10-01); and, as free functions after the class, **`linearize(sys, options)`** -> `linearization{2,3}dp` (2026-12-22: `M dq'' + (D + G) dq' + (K + N) dq = 0` about the current state, by central differences of `inverse_dynamics(q_dd0) - joint_torques()` over every dof coordinate and its rate, step 1e-6 or one per coordinate in `linearize_options{2,3}dp`; a motor joint perturbed in the integrator's chart `M0 ⟇ rexp(½ h S_k)`; M is `mass_bias().first`, which keeps a driven joint's inertia -- `mass_matrix()` there can be zero; every force the dynamics sees enters, the `extra_wrenches()` seam included; the system handed back bit for bit, also after a throw inside) and **`modal_analysis(sys, options)`** -> `modes{2,3}dp` (`K φ = ω² M φ` by `generalized_sym_eigen`, ω² ascending and signed, M-orthonormal shapes, `q_dd0`, `|N|/|K|`; refuses a moving dof coordinate, gyroscopic coupling -- |G| above 1e-6 of sqrt(|K| |M|), a rotor on a driven joint, whose frequencies are not those of K and M --, a skew part N above 1e-6 of K -- not an equilibrium; with one dof N vanishes and `q_dd0` is the check -- and, like `linearize`, a coordinate within h of its range; undamped modes; a closed loop's tree is analysed without its closures). Gated in `ga_appl{2,3}dp_mechanics_test.hpp`: NFCM's spring chain and double pendulum against closed forms (and K against the Hessian of `potential_energy()`), h-convergence, a ball joint against its three-revolute twin with and without a grounded spring, a gimbal around a driven rotor, a bead on a spinning rod, a body on grounded springs, the state compared byte for byte; six mutants refused, and the `extra_wrenches()` subclass hook (2D and 3D) for application-specific wrenches |
| `ga_<alg>_ops_constraints.hpp` (PGA2DP/3DP only) | the opt-in `closed_loop_system{2,3}dp` KKT layer: loop closures of three kinds — `coincidence` (a pin / ball joint), `distance` (a rod), `frame` (a weld) — and in 3D a fourth, `on_plane` (a point on a plane through a frame, 1 row; 2026-12-24) with **`set_loop_friction(c, mu)`** (Coulomb friction against `slip_velocity(c)`, a non-symmetric solve through `M^-1`, Painlevé's paradox refused; `dynamics_response()` refuses while it is active), given an offset `length` the point at that height (a sliding ball's centre); and three round kinds on a FIXED plane (2026-12-24; a plane on a degree of freedom or a driven joint refused): `rolling_ball` / `rolling_wheel` (3 rows, the material velocity at the lowest point C held at zero, only C's height a position residual; the rate carries `ω × (Ċ − V(C))`, C moving over the body) and `wheel_on_plane` (1 row, a sliding wheel, friction allowed), radius in `length`, a wheel's axis frame a's z axis, `slip_rate(c)` the slip's tangential rate; in 2D (2026-12-24) **`on_line`** (1 row, friction allowed, the slip a signed speed along frame b's x axis) and **`rolling_disc`** (2 rows, a fixed line); in both `slip_at_rest(c)` (below 1e-12 (1 + the point's speed)), `slip_direction(c)` / 2D `slip_sign(c)` (the way friction takes it to slide, the hint at rest), `force_jacobian(lambda)` (the rows the forces act through), `slip_response(loops)` (how several slips and their normal forces answer the friction, for the contact layer's joint solves) — each contributing its constraint-subspace rows, switchable at run time (`set_loop_active`, contact state; `set_loop_anchors` moves a contact to a new touchdown point) with the row count `constraint_rows()` following; `object_mass(i)`, the mass of all bodies that joints and active loops connect to frame i's (a fixed or driven frame connects nothing); **`impact(e)`** / `activate_loop_with_impact(c, e)` — the impulsive velocity jump a newly active constraint demands (Featherstone §11.7: `M Δq̇ = −Gᵀ Λ`, `G q̇⁺ = −e G q̇⁻`, the same bordered `kkt_solve` at velocity level), returning the impulses `Λ` in the `λ` convention; **`impact(e_rows)`** (a restitution per active row) and **`impact_to(target)`** (2026-12-24: the rows' velocities after the impact prescribed, `G q̇⁺ = target`, with **`constraint_rates()`** = `G q̇` to compute it from: a rebound along a contact normal) and **`apply_impulse(Lambda)`** (the velocity jump of an impulse solved for elsewhere: a landing of several contacts with friction); **`sync_accelerations(lambda_out = nullptr)`** (the CONSTRAINED analogue of the base class's: it writes the KKT accelerations into the per-frame relative accel twists so `point_acceleration` / `centre_of_mass_acceleration` report the actual constrained dynamics instead of the velocity-product bias left after `step()`; since 2026-09-24 it also hands out the multipliers of that same solve, so a caller that reads accelerations AND reactions runs the dynamics once — the base version runs the FREE forward dynamics, a different problem with a different answer for a mechanism standing on closed contacts); **`set_accelerations(qdd)`** (`sync_accelerations`' write half: given accelerations into the per-frame accel twists without a solve -- for a `dynamics_response()` answer plus a `delta`), **`dynamics_response()`** (2026-10-01: the same KKT system FACTORED ONCE -- `qdd` and `lambda` equal to `joint_accelerations(&lambda)` bit for bit, and `delta(dtau)`, the response to a change of the generalised forces by back-substitution alone; the read a controller probing its actuators needs); **`constraint_jacobian()`** (the active `G`, `m × n` row-major over `dof_coords()` — with `mass_bias()` the whole constrained equation of motion read off for an external law; `constraint_row_offset(c)` the row mapping of one constraint's `λ` block); `assemble()` tolerates a sub-millimetre least-squares STALL (a rank-deficient or slightly inconsistent closure leaves residual outside `G`'s row space — the singular configuration's answer, returned, not thrown; a large floor still throws); **one rank decision per position (2026-12-26)**: `constraint_rank()` (and `constraint_rank(W)` for other rows, `force_jacobian()`'s) goes through `detail::constraint_rank()` with the bodies' largest radius of gyration as the least lever arm, and every solve of a step is given its answer -- the forces, the impacts, the velocity projection and the position correction; each used to decide by itself at 1e-12, and a hinged pair of boxes near its straight position was thrown over by a position correction of 37° or stood on its edge |
| `ga_<alg>_ops_contact.hpp` (PGA2DP/3DP, 2026-08-27) | **unilateral ground contact** as EVENTS on the closed-loop layer: `ground_contact{2,3}dp` — the ground is a LINE in 2D / a PLANE in 3D (`ground_line(P0, P1)` / `ground_plane(P0, P1, P2)`, a slope as natural as a floor), the signed height the incidence `wdg(P, ground)` (sign fixed by the construction), the landing point `project_onto`; `add(spec)` registers a `point` (pin) or `flat` (weld) contact (`unilateral` by default; `false` = a bilateral pin that may pull — a clamped foot, or a held-torso statics whose pins pull by construction — landed and released by hand only), `step(dt)` locates each touchdown by bisection on the system itself, reset to the pre-event state for each trial and restored if one throws (exact in time, not one step late; a law registered on the system that reads it sees the trial's state -- until 2026-10-27 the trials ran on copies, whose laws read the original at the end of the interval), and resolves EVERY event of the step (until 2026-10-27 it gave up after 16 and left the rest of `dt` unintegrated; a cap of 4096 now throws), engages it with the impact map and releases a contact whose normal reaction turns to a pull beyond `release_threshold(c)` (`release_acceleration()`, 1e-6 m/s² by default, times the `object_mass` of what touches the ground; a fixed 0.5 N until 2026-12-26; Selig's `λ_y → 0`) AND that would SEPARATE — a trial step with the constraint removed (on the system, restored after) must move the point away from the ground, else it is a RESTING contact and stays (the pure rule released a landed foot and re-landed it every millisecond); EVERY point that can reach the ground is registered as a contact (feet, knees, torso corners), so a falling mechanism lands on whatever touches first instead of sinking; `set_unilateral(idx, on)` switches a pin between unilateral and bilateral at run time (a foot about to be lifted by its muscles); `set_kind` switches pin ↔ flat foot at run time (the ankle moment, the centre of pressure `cop`, `tipping`); **a SEGMENT contact (2D, 2026-09-14; `spec.segment` with a second point `end_b` — a sole, an edge)** switches BY ITSELF between a pin at either end and a weld: the other end's touchdown welds it inside the same impact map, an end pulling beyond `release_threshold(c)` rolls it onto a pin at the other end (the weld's reaction split into end forces `F_B = m / s_B`, `F_A = N − F_B`), `pinned_end` / `end_point` / `event::end` report it and `set_kind` refuses it — it never holds more than three rows, where two pins on one rigid segment are four on three degrees of freedom, near-dependent once it tilts (the 3D twin, a polygon sole, is not built); Identical code in both dimensions: a `point` contact is 2 / 3 rows, a `flat` one 3 / 6, the 3D centre of pressure a 2-vector in the foot's axes against a foot rectangle — SIGNED, `r = (−T_y, T_x) / N` for the weld's couple `T`, the pressure under the load (until 2026-09-18 it was mirrored through the contact point, and only its magnitude was gated; the application test's check is signed now). `spec`/`event` are nested in the class so the binding generator leaves them with it (meaningless without the unbound stateful class); **`read_reactions(lambda)`** (2026-09-24: the reactions from multipliers the caller already holds -- the `lambda` of `sync_accelerations` / `joint_accelerations` at the current state -- where the no-argument form runs the KKT solve again), **`reaction_wrench()`** (the net ground reaction as ONE bivector -- the active contacts' force lines `wdg(P_i, f_i)` plus each flat foot's ankle couple, the force as its weight and the moment as its bulk) and **`zmp()`** (the zero-moment point, `rwdg(reaction_wrench(), ground())` -- the SAME one-line meet in both dimensions, exact on a slope: in 2D a wrench IS its line of action, and in 3D, where two feet pushing and rubbing sum to a SCREW with no line of action at all, the meet still lands on the ZMP because `rwdg(couple along n, ground()) == 0` annihilates exactly the normal torque the definition permits to survive -- a tangential couple does not; Tedrake's `sum(p_i N_i)/sum(N_i)` is its special case for point contacts on level ground, with or without friction -- on a slope, written with vertical force components, only without friction (gated: "the ZMP meet and the centre-of-pressure formula, with friction", 2D and 3D)); only `contact_kind{2,3}dp` is bound; `pin_loop` / `weld_loop` name the loop constraints behind a contact (with `constraint_row_offset`, an external law addresses a foot's `λ` block); **a copy of the layer is attached to a copy of its system**, `ground_contact{2,3}dp(other, cl_copy)` — the layer acts through a pointer, so the plain copy is private (it would keep stepping the original), and a system with a different loop count is refused; **simultaneous touchdowns share ONE impact map** — contacts crossing within `simultaneity()` (default 1 µs; negative = one at a time) of the first are engaged together (in sequence a level rod's first end took the pinned-end quarter of m v instead of half; when the final contact set is the same, the order changes only the impulse split, not the post-impact motion); **a contact's restitution** (`spec::restitution`, 0 to 1, 2026-12-24): ENERGETIC (Stronge) -- the ground returns `e²` of the work of the normal impulse, `e` times the normal velocity for a ball or a disc; Newton's ratio, used for a few hours, could ADD energy where the inertia couples slip and normal, a rod landing on one end with e > 0.8 -- computed by `detail::landing_rates()` / `detail::stronge_impact()` (`detail/ga_impact.hpp`) and applied by `impact_to`; without a `mu` it sticks along the ground, with one it slides, stops or turns back during the impact ; contacts that feel each other -- landing together, or already down -- are solved TOGETHER in two phases, compression and restitution (Pfeiffer and Glocker), each only pushing and inside its cone, so one that is down may start to slide, stop or lift off (the first version let them stick whatever their `mu`; until 2026-12-26 a landing without `mu` and `e` held everything that was down as if the ground could pull, and a rocking block stopped dead: it follows Housner's `1 - 3/2 sin²α` now, `ga_appl3dp_rocking_test.hpp`; **`set_hold_in_impacts(true)`** restores the holding, for a controller that counts on its feet; bilateral contacts hold either way); their `e` are scaled down together where different ones would add energy; it leaves at once, a lift-off at the touchdown's time; a rebound not above `bounce_threshold()` (1 cm/s) is plastic and stays, so a ball's bounces end (gated: a ball and a disc land obliquely on a floor and on a 30° slope and leave at 5/7 and 2/3 of their tangential speed; a drop lands eleven times, its impulses falling by e); **Coulomb friction** for a point contact (`spec::mu`, `spec::mu_static`; infinite by default, so nothing changes without it; 3D and 2D, 2026-12-24): stick on the pin while the reaction stays in the cone, slip on an `on_plane` row with the friction force once it leaves it, stick again when the slip stops -- events located by bisection and recorded as `contact_event{2,3}dp` (`touchdown`, `lift_off`, `slip`, `stick`) in the event's `kind`; a slip that may end within an interval has its direction held there (a direction read from a velocity passing zero flips inside RK4's stages and the slip never crosses zero); `sliding(idx)`; friction acts during the touchdown impact too (gated: a point mass at rest on a 20° slope stays to the bit at μ = 0.5, slides at g (sin θ − μ cos θ) at μ = 0.3 and four headings, sticks at v0/(μ g) to 1e-9 s on a level floor, slips at μs m g / k under a growing force; Painlevé's rod at 4/3 ± 0.01); **a ball or a wheel** (`contact_kind3dp::ball` / `wheel` with `spec::radius`, 2026-12-24; `set_kind` refuses them, friction on a flat contact is refused): it touches at its lowest point (`contact_point`), sticking it ROLLS on a rolling loop (`roll_loop(idx)`), sliding its lowest point stays on the ground with the friction there, which turns the body until the slip ends -- the angular momentum about the contact point kept, so a ball launched at v0 rolls from 2 v0 / (7 μ g) at 5/7 v0 (a disc wheel from v0 / (3 μ g) at 2/3 v0, with backspin −3 v0 / a a ball rolls back at −v0 / 7), the speed's residue RK4's own on a spinning body, gated by its order; a ball landing with v0 along a rough floor rolls on at 5/7 v0; in 2D the round kind is **`disc`** (from v0 / (3 μ g) at 2/3 v0); **several contacts on one body** (a box on its corners, 2026-12-24): the division of the ground's force among them is open, so a sticking contact slips only if NO division keeps every contact inside its cone (`detail::cones_admit`), and `force(idx)` reports one division, the smallest; until then the solver's own division was tested and a box at rest slipped at a corner; which contacts start to slide, and which way, is one problem for all of them (`detail::slip_ends`), a contact that does not press has no friction, and where no signs of the friction agree the step is solved without it; of 600 boxes and hinged pairs dropped at random the first version refused 501 and gained energy in 42, this one refuses 16 and gains in none (gated: "several contacts with friction landing together"); a slip that has just started gets the direction it has at the interval's end (3D: friction turns it faster than RK4 can follow, first order before); the plane and space agree on four scenes to 1e-12 m, events and times included ("friction scenes in the plane and in space agree"). **several contacts leave together** (2026-12-24): contacts can hold a body down between them, each kept by the others (a box's rear corners, pushed past tipping), so where one pulls and none would separate alone, the one that pulls most is let go and the forces solved again until none pulls, and those let go are released together if all rise in the trial step (`lifting_together()`; one that does not is held again; one that pushes once the others are gone is never let go; gated: "contacts that leave the ground together", against a search over every set of contacts); a contact leaves, alone or with others, if its point moves away from the ground faster than 2e-8 m/s after the trial step of 1e-4 s, at 2e-4 m/s² (until 2026-12-24 by a height gained, 0.2 m/s²); so a box tips from 1.00004 of its tipping force on, 2 mg to 200 t (the threshold only keeps rounding from being read as a pull); **no event loop without time passing (2026-12-26)**: a corner that can neither hold nor slide where an interval starts is left out of the event tests until the next event, whether `start_slips()` found an answer or not (`hold_unsettled()`), and another division of the ground's force is searched for ANY contact that pulls, not only for one with a friction limit; hinged pairs threw at 4096 events before. Gated in `ga_appl3dp_hinged_pair_test.hpp`; boxes 100 km from the origin leave the ground as at the origin ("the contacts a resting box keeps") |
| `ga_<alg>_ops_calculus.hpp` (EGA2D/3D, STA4DS) | differential calculus on multivector FIELDS: the vector derivative `nabla` and its graded parts `nabla_contract` (inner, grade-lowering) / `nabla_wdg` (outer, grade-raising), `laplacian`; `d_dt` in EGA, where time is a parameter, and `dalembertian` in STA, where it is a coordinate and the sum runs over the RECIPROCAL basis. PGA/CGA have none. **An operator refuses a scheme for the wrong derivative** (2026-11-29, `detail::require_deriv` in `ga_usr_fd.hpp`): `nabla` takes a first-derivative scheme, `laplacian` / `dalembertian` a second-derivative one, `std::invalid_argument` otherwise -- until then the weights were applied with the wrong power of h and returned a plausible wrong number; `d_dt` takes either, its scheme choosing the time derivative; **where a field's gradient `G = nabla f` is known as a function, `nabla(G, r)` is the better `laplacian`** (and `dalembertian`; 2026-12-24): first differences for second ones, some 680 / 220 times more accurate at orders 2 / 4 and the default steps, any grade -- which is why no operator on a function takes a scheme with supplied derivative values; **a field of ONE grade is differentiated in its own type** (2026-12-24, functions and grids, every grade): on a FUNCTION the differences stay in the field's type, nabla's two parts are written out in their components (`detail::<alg>_lower`, `_raise`), the factor is applied once to the finished sums and the full multivector put together last; order, weights and the step's constant are known to the compiler (`detail::central_diff<Deriv, Order>` in `ga_usr_fd.hpp`), **another even order as a template argument, `nabla<4>(f, r)`** (also `nabla_contract`, `nabla_wdg`, `laplacian`, `dalembertian`, `d_dt`) -- within 3 % of hand-written classical code, where the general form's products of full multivectors take 12 (EGA3D) and 40 (STA) times as long, nearly all of it by zeros (`ga_bench_field_operators`); a scheme object is data and costs 7 - 10 ns per call for recognizing `central_scheme()`'s orders 2 - 6 (`is_central_scheme`, by comparing, so a changed weight is applied as it is), any other scheme is summed from its lists; on a GRID the operators run in one pass on the Maxwell steps' sweep (`detail::node_part`, `node_nabla`, `node_laplacian` in `ga_usr_grid.hpp`; until then three stored derivative grids and full products per node, 3 - 20 times the classical loop, now 0.7 - 1.9), and **`laplacian` of a grid field returns the FIELD'S type** (it was `MVec`; eight components stored for one number cost 3 - 4 times), so it goes straight into `grid_poisson_solve`; the general form stays for mixed grades and is the tests' reference (hand the field over as an `mvec3d`), the grid's is the sum of `e_i * grid_derivative()` over every kind of end; 143 mutants refused; **the length over which a field changes in the place of the step, `nabla(f, r, field_length(0.5))`** (2026-12-24, every operator on a function, `d_dt` with a time, any scheme or order): h = h0 L max(1, \|r\| / L)^(1/(p+d)), where the default h0 max(1, \|r\|) is too large far from the origin and the derivative wrong without an error (sin x at 1e6: 0.93 off, now 1.5e-7); the default is unchanged; **EGA2D/3D also on a GRID field** (`grid_field<T, 2 / 3>`, 2026-12-13): `nabla`, `nabla_contract`, `nabla_wdg`, `laplacian` with an even scheme order -- the same sums and grade projections at every node, the partials from `grid_derivative`; gated on a vacuum plane wave (Maxwell's nabla f = -d_t f at orders 2 and 4); **and on a STAGGERED field** (`staggered_field<T, 2 / 3>`, Yee's lattice, 2026-12-13): `nabla_wdg` and `nabla_contract` take each partial derivative where its component sits and land it where the resulting blade sits -- no interpolation, no dual, any even order, off-node one-sided closures at a bounded end; `nabla_contract` takes the lower grade of `e_i * d_i f` like the collocated one, NOT `e_i << d_i f`, which differs from it by a sign on a bivector (`e1 << e12 = -e2`); the divergence of a curl is zero at rounding at every order and boundary kind (the per-axis operators commute); **`grid_flux(E, lo, hi[, order])`** (EGA2D/3D, 2026-12-13): the outward flux of a vector grid field through the surface of a box of nodes as the integral of `E ^ dA` -- a pseudoscalar, (E . n) dA I; collocated by `grid_integral`'s rules at the faces' nodes, staggered through the DUAL box whose faces carry E's normal components at their centers (midpoint), where `grid_integral(nabla_contract(E, 2), lo, hi) == grid_flux(E, lo, hi)` holds exactly (the discrete Gauss law: the sum telescopes); gated on random fields and on a point / line charge (flux 1 at least at the rule's order, 0 outside); **`grid_surface_integral(f, lo, hi[, order])`** (EGA2D/3D, 2026-12-22): the boundary term of the fundamental theorem on a box of nodes, the integral of `n f |dA|` (2D `|dl|`) with n the outward unit normal on the LEFT of f, as `MVec3d` / `MVec2d`, for any field type grid `nabla` takes; with `grid_integral(nabla(f, p), lo, hi, p)` the discrete `int_V nabla f dV = oint n f |dA|` (Hestenes & Sobczyk (7-3.11)); its scalar part is `grid_flux`'s outflow, `grid_flux(E) == I gr0(grid_surface_integral(E))` in both algebras (exactly: the products with e_a are exact), its bivector part (2D: pseudoscalar) the integral of `n ^ E`; each face by `grid_integral`'s rule at its own nodes; only node values are read (the boundary kinds do not enter, a periodic axis may run across its period); refused like `grid_flux`; no staggered overload, and no Cauchy integral (its kernel stands left of n); `grid_flux` and it share the face visitor `detail::grid_box_faces`, `grid_flux` bit-identical to before; gated on the unit cube / square against the closed form at orders 2, 4, 6, the errors falling at the order (3D 1.97 / 3.91 / 5.62, 2D 1.98 / 3.96 / 5.87; the 3D field's face rules of orders 4 and 6 are exact, so a second field gates the faces there), three mutants refused (n on the right, the inward normal, a face dropped) |

So e.g. `exp`/`log` (and `rexp`/`rlog`) live in `ga_<alg>_ops.hpp` (not basics/products); the pose↔motor and
`rcmt`-velocity-field helpers used together with them are in `ops_mechanics.hpp` (PGA) and
`ops_products.hpp` (`rcmt`). EGA/STA have no `mechanics`/`constraints` headers.

#### Moving between EGA and PGA: the lift is a ctor, the return trip is `to_*`

A quantity belongs in EGA when its position is merely where it is evaluated (a field
value, an energy density) and in PGA when its position is part of what it is (a force on
its line of action, a pose) — ga_docu, "Choosing the algebra", states the doctrine. Both directions are one
call:

| direction | how |
| --------- | --- |
| EGA → PGA, a **point** | `Vec3dp(v, 1.0)`, or `Point3dp(v)` |
| EGA → PGA, a **direction** | `Vec3dp(v, 0.0)` — an ideal vector, so `wdg(P, f)` is the wrench of a force `f` at `P` |
| EGA → PGA, a **line** | `BiVec3dp(dir, mom)` — an ega vector and an ega BIVECTOR, in that order |
| EGA → PGA, a **torque** | `couple(M)` — the bivector of zero weight whose bulk is `M` (2D: a pseudoscalar `M`), so `wdg(P, f) + couple(M)` is the general wrench |
| PGA → EGA | `to_vec3d` / `to_bivec3d` / `to_scalar3d` (2dp: `to_vec2d` / `to_pscalar2d`) |

**Which part a `to_*` returns is decided by the RETURN TYPE**, because every grade has
at most one part of each Euclidean type: `to_vec3d(BiVec3dp)` is a line's direction and
`to_bivec3d(BiVec3dp)` its moment; `to_vec3d(TriVec3dp)` a plane's normal and
`to_scalar3d(TriVec3dp)` its offset (with `dot(normal, p) + offset == 0` on the plane, so
`z == 3` is `TriVec3dp(0, 0, 1, -3)`). Nothing is normalized — a unit normal
is `normal_from_plane` (2dp: `normal_from_line`), and `plane_from_normal(n, P)` /
`line_from_normal(n, P)` build the plane or line back from it and a point (each argument
projective or Euclidean).

**`to_vec3d(Vec3dp)` asks about the weight, the way `try_unitize` does**: an object that
carries weight is a POINT, so its position is the bulk divided by the weight; an ideal one
is a DIRECTION, which is the bulk itself. The test is `detail::has_weight` on the squared
weight, shared with `try_unitize` and `detail::by_weight_sq`, so none of the three
disagrees about which objects carry weight — and the result agrees with `unitize()` bit
for bit. The
hand-written `vec3d(P.x / P.w, …)` it replaces differs by up to 4 ulp (three divisions
versus a reciprocal and three multiplications) and returns `Vec3d(inf, inf, inf)` for an
ideal point.

**`BiVec3dp`'s two-vector ctor is tag-constrained, and that is the point.** It takes
`(Vec3d, BiVec3d)` — a direction and a moment. It used to accept any two `Vec3_t`, so
`line3d(A, B)` with two POINTS compiled and silently meant "direction = A, moment = B":
measured on `line3d(point3d{0,0,1}, point3d{1,0,1})` it yields `Line3d(0,0,1,1,0,1)`, for
which **`is_simple` is false** — not a line at all, because a line's direction must lie in
the plane of its moment bivector, `wdg(d, m) == 0` (classically: perpendicular to the
moment VECTOR). The join of two points is
`join(A, B)`, which also keeps its digits far from the origin, where `wdg(A, B)` does not.

**Points are joined with `join`; `wdg` is for the product itself.** A line through two
points is `join(P, Q)`, a plane `join(P, Q, R)`, a circle of CGA3DC `join(a, b, c)`: the
same value as the wedge product, without its loss of digits far from the origin, and the
name says what is built. Write it so in tests, examples and scenes, since they are what is
copied. `wdg` stays where the product is the subject (its identities, outermorphisms,
formulas quoted from the literature) and for a point with a direction, `wdg(P, f)`, a
force or a joint axis.

**`Vector3d` / `Point3d` are NOT lifts** — they are 3-component `Vec3d`s with an
*implied* `w`, so they do not work as PGA operands everywhere: `wdg(point3d, point3d)`
compiles but
`wdg(point3dp, vector3d)` does not. Wrap with `vec3dp(V, 0.0)` when mixing.

#### Constants, user types, utilities, the solver (the non-`ops` headers)

The per-algebra `ops*.hpp` above are the operations. The cross-cutting building blocks
people reach for repeatedly live in a fixed set of headers — check here before grepping
the whole tree or hand-rolling a helper:

| File | Provides |
| ---- | -------- |
| `ga/ga_value_t.hpp` | the scalar type `value_t`: `double`, or `float` with the compile definition `_HD_GA_VALUE_T_FLOAT` -- set per target and the same in every translation unit of one program (mixing is an ODR violation), never by editing the header. A build checks float on every run: `ga_{ega,pga,sta,cga}_test_float` (the base suites again, their tolerances through `ga_test/src/ga_test_tolerance.hpp`: `scaled_tol` for rounding budgets, `per_precision` for truncation bounds, `value_t_is_double` to guard checks pinned to double's resolution) and the compile-only `ga_float_headers_check`; `eps` (equality) and `eps_congruent`, both of type `value_t` and derived from its machine epsilon; the lengths `flat_radius<T>` and `flat_distance<T>` from which on the conformal algebras call a round object flat; the coefficient comparators `detail::coeffs_congruent` (equal up to a scale factor) and `detail::coeffs_close` (equal within a relative tolerance) |
| `ga/ga_usr_consts.hpp` | named constants per algebra: basis blades (`e1_3dp`, `e23_3dp`, …), **origins** (`O_2dp`, `O_3dp`), projection/attitude blades (`e423_3dp`, …), and `pi`; for cga3dc the orthonormal pair of the null basis, `e_plus_3dc = (e4 - e5)/√2` and `e_minus_3dc = (e4 + e5)/√2` (squares +1 and -1; 2026-12-12); the metric tables as `std::mdspan` views: the extended metric `<alg>_metric_view()`, the basis vectors' part of it `<alg>_vec_metric_view()` (n x n, on the same entries; 2027-01-01) and, in PGA and CGA, the regressive one `<alg>_rmetric_view()` |
| `ga/ga_usr_types.hpp` | the user value-type aliases (`vec3dp`, `bivec3dp`, `mvec3dp{,_e,_u}`, `scalar2d`, … — the `value_t` instantiations of the templates) |
| `ga/ga_usr_types_mechanics.hpp` | physics aliases (`Inertia{2,3}dp`, `pose{2,3}dp`, kinematic frame/system types); **included after** the physics `ops` headers (it aliases templates they define) |
| `ga/ga_usr_utilities.hpp` | `deg2rad`/`rad2deg`/`rpm2radps`; **`rk4_step`** (an `mdspan` form and a `std::vector` form) and `rk4_get_time`, the time of a stage: BOTH count the stages from 1 to 4 and throw for any other number (until 2027-01-01 `rk4_get_time` counted 0 to 3); step/easing helpers `linear_step`/`smooth_step`/`smoother_step` (with equal ends a jump, 0 below and 1 from there on); `sign` (never zero: `+1` at `0`) vs `signum` (the classical three-valued one); the ODE integrators `rk4_integrator`, `abm2_integrator`, `abm2_adaptive_integrator` and `dop853_integrator` (Dormand-Prince 8(5,3) with step control, the update and the time summed compensated, scalar or per-component `atol`) |
| `ga/detail/ga_solver.hpp` | the small dense linear solver, every entry point comparing the sizes it is told with those of its vectors (a `Solver_error` otherwise; since 2027-01-02 all of them) — `lu_solve`; `lstsq_solve` = `minnorm_solve` (the Moore–Penrose `A⁺b` at ANY shape and rank, through a rank-revealing pivoted Householder QR + complete orthogonal decomposition; the optional `damping` selects the Tikhonov normal-equation route instead), `matrix_rank`, `nullspace_basis` (orthonormal); `kkt_solve` (constrained KKT: LU at full row rank of `G`; at a rank drop the REDUCED bordered system of a maximal independent row subset by LU — the best-conditioned one, the first pivots of the pivoted QR of `Gᵀ` (since 2026-10-27; the rows taken greedily in their given order admitted one independent only to 7e-11 while a subset independent to 0.25 existed, and a box landing flat on four corners diverged to accelerations of 1e11 in the next step) — `q̈` unique — then `λ` for all rows as the minimum-norm solution of `Gᵀλ = f − M q̈`; the rank reported. **Not** a minimum-norm solve of the whole singular bordered matrix: that minimises the joint norm of `(q̈, λ)` and returned accelerations for a rod pinned at both ends, i.e. for a system that cannot move — found 2026-08-27 by the contact layer, fixed the same day; since 2026-10-01 it is **`kkt_factorize`** + one `solve`, bit for bit: the factorization of either route held as a `kkt_factor`, so many right-hand sides at one state cost one factorization and a back-substitution each). **The complete orthogonal decomposition's SECOND QR pivots too** (fixed 2026-09-14): its permutation was read the wrong way round, invisible whenever it is its own inverse (the identity, one swap — every fixed test matrix) and otherwise a step that did not solve `A x = b` at all; from 2026-08-26 every UNDERDETERMINED solve whose pivot order was a longer cycle was wrong, the closed-loop position Newton and velocity projection among them. Found by a closed loop (two welded segments, 6 x 9) whose Newton diverged from a 1e-6 error; gated by a 600-system seeded sweep in `ga_stencil_test.cpp`. The QR primitives live in `detail::` so the binding generator does not scan them; used by the physics assembly and the closed-loop layer. **`bvls_solve`** (bounded-variable least squares, the box-constrained optimum by the Stark–Parker active set, not a clamp) and **`qp_ls_solve`** (2026-09-23: the least-squares QUADRATIC PROGRAM — `min ½\|Ax − b\|²` under equalities `Ex = e`, general inequalities `Cx ≥ d` and a box — by a primal active-set method with a null-space step, from a feasible start; it does not scale its data, so the caller brings each variable to units of its own bound and each row of `E` and `C` to at most unit length (rows of up to 5e3 beside unit ones ended 421 of a consumer's 1680 runs in a refused start, 2026-12-26); with `E`, `C` empty it is `bvls_solve`'s answer; gated in `ga_stencil_test` against every active set over 200 seeded systems; it is the program `bvls_solve`'s comment names for constraints that COUPLE the variables. **2026-09-24: the equalities' null space is factored ONCE per call and each working set is factored RESTRICTED to it** (a `\|W\| x k0` matrix per iteration instead of the `(q + \|W\|) x n` stack, which was most of the solver's time on a 15-variable stack with a dozen frozen rows) -- and the restricted matrix's rank is judged at the STACK's scale: relative to its own, a box face on a variable the equalities already fix (its restriction ~1e-13) counted as independent, cost a direction, and the solve stopped at a WORSE point with every multiplier reading right -- found only by the byte-diff of a consumer's run (a load split jittering by 50 N while every acceleration was unchanged), gated by "an active row dependent on the equalities does not cost a direction". **2026-09-24, two more, both found by a consumer's cap-hit count: the step's least squares judged `A N`'s rank at `A N`'s own scale (a direction a level barely sees read as full rank, the step 2e16, blocked at zero by the row just released -- 660 iterations, returned silently); and at a degenerate vertex a row released on a negative multiplier re-blocked the next step at zero length forever, because a lexicographic level's objective is SINGULAR whenever it has fewer rows than the freedom left and the multiplier's sign then means nothing -- such a row is now PINNED until `x` moves. Three instances gate both in `ga_stencil_test`, and since the same day exhausting `max_iter` THROWS in `qp_ls_solve` and `bvls_solve` alike (`iters_out` set first) -- a point the iteration did not settle on is not an answer. Since 2026-12-25 `bvls_solve` ends where a set of held variables comes back: only rounding can bring one back, with columns that depend on each other up to 1e-12, and the point is then the optimum (such systems ran to `max_iter`; no other answer changed, bit for bit). The gates have TWO independent oracles (`qp_gate::` in that test): the brute force over every active set and a KKT certificate (the tight set's multipliers as a non-negative least squares via `bvls_solve`; zero residual = optimal, whatever the degeneracy), on the 3-variable sweep, on 200 vertices constructed degenerate, and on the instances -- all three certify since 2026-10-02: the one that stopped 23 % off its optimum did so because E's rank was judged at 1e-12 (a projector of rank 1 with a second pivot at 1.3e-12 counted as a second equality, which cost a real degree of freedom), not because of the pinned rows it was blamed on; E's rank is now judged at the solver's own tolerance.** **2026-12-20: it stops where the objective is met** -- an `x` at which every row of `A x = b` holds to the rounding of its own terms (8 (n + 1) eps times the magnitudes of the row's terms) is an optimum, since a least-squares objective cannot fall below zero. Until then the iteration could loop without end there, releasing and blocking rows on a gradient that was rounding noise, into any cap: two instances of a lexicographic consumer (13 and 29 variables), gated in `ga_stencil_test` ("two instances that looped at a zero residual", the data in `ga_qp_zero_residual_instances.hpp`; without the rule both throw). The factor's window is measured: the loop returns below 0.05 in the place of 8, and up to 8e6 no gate's answer moves. **`tol` says how exact the data is (2026-12-24)**: the working set's rank is judged at `tol` (default 1e-10), like E's, and no longer at 1e-12 whatever `tol` was. Rows that are dependent in exact arithmetic -- the two faces of a limit without room, a row the equalities already fix -- differ by 1e-11 to 1e-10 as computed; counted as independent they fixed a direction neither fixes, with multipliers of 1e10 of either sign: released, blocked at zero step, pinned, stopped short of the optimum, or a creep of 93369 iterations to \|A x - b\| = 139 where 0 is feasible (7 iterations now). **A row the start violates keeps its offset (2026-12-24)**: a start may be off a row by 100 `tol`; where that row blocked, x was moved onto its face along the normal, off the equalities and the other active rows by the offset over the row's length, until a consumer's next solve refused the point (334 `tol`). Gated by "a start a little off a row's face keeps the equalities". The price: a vertex that exists only below `tol` is not resolved (the first crept instance, its nine rows dependent to 3e-10, needs `tol` 1e-11 or less), and a row may be left violated by a few `tol` of the size of x, inside the 100 the test of a start allows. Gated in "qp_ls_solve: dependent rows as computed -- fixed by the equalities, or a limit without room" (the instance in `ga_qp_fixed_rows_instance.hpp`, and 600 seeded programs whose answer must be an optimum of the EXACT program; the rank at 1e-12 misses 158 of them) and "qp_ls_solve: tol says how exact the data is -- nine rows that are eight". **`certified_out`** (optional, the last argument; 2026-12-20) reports whether the stop is proven to be an optimum: the objective met, no inequality active, every active inequality's multiplier non-negative, or, where the stop passed over a PINNED row whose multiplier is negative, other multipliers found by a non-negative least squares over all tight rows (2026-12-24; at a degenerate vertex they are not unique). False means that no proof was found, not that the point is wrong: 9 of a consumer's 10 million solves read so, all nine optimal to rounding by an independent check. Gated in "qp_ls_solve: a stop it cannot certify is reported" (`ga_qp_pinned_stop_instance.hpp`; the falsifier the fixed-rows instance at `tol` = 1e-13, which stops short and has to say so). The null space argument before it is a non-deduced context, so `nullptr` can be written there. **A cycle over several rows is recognized by its working set (2026-12-25)**: the pins saw only a row that came back right after its release; where each release was blocked by ANOTHER row the solve exchanged rows at zero step length until its cap and threw (a consumer's instance: 23 variables, 19 tight rows, at its optimum). The working sets `x` was stationary on are kept until `x` moves or a row is pinned; one that recurs IS the cycle, and the row about to be released is pinned. 462 of 560000 seeded degenerate programs threw before, none now, every answer certified. Gated in "qp_ls_solve: a cycle over several rows at a degenerate vertex" (`ga_qp_degenerate_cycle_instances.hpp`; its second instance goes round short of the optimum, so that ending the solve at a cycle fails). **`pseudo_inverse`** (2026-09-24): `A^+` from ONE complete orthogonal decomposition -- column `i` is `minnorm_solve(A, e_i)` bit for bit (gated), at one factorization instead of `m`; `minnorm_solve` and `nullspace_basis` share that decomposition (`detail::cod_decomp` / `cod_solve`), and `nullspace_basis` no longer redoes its second QR once PER BASIS VECTOR, which it did until then). Plus **`tridiag_solve`** — Thomas algorithm, O(n) and matrix-free, for the tridiagonal systems compact FD schemes and 1d operators produce (the general solver would be O(n³) on them). Its comment block documents the FOUR boundary-row routes (Dirichlet as an identity row / by elimination into the rhs, Neumann restored to the band, and BC-aware stencils that consume the prescribed derivative) — each one worked through in `ga_stencil_test.cpp`. Plus **`detail::sym_eigen`** (2026-12-13): the symmetric eigenproblem `A = V diag(λ) Vᵀ` by cyclic Jacobi rotations, for the file's small matrices — the eigenvalues unsorted, in the order the rotations leave them, column `k` of `V` (row-major) the eigenvector of `values[k]`, convergence judged relative to the matrix's own scale; a matrix that is not square or not symmetric, or that does not converge within `max_sweeps`, throws `Solver_error`. In `detail` so the binding generator does not scan it, like the QR primitives; gated in `ga_stencil_test.cpp` (reconstruction and orthonormality to 1e-13 relative on seeded sizes 1-8, definite and indefinite, a double eigenvalue, `float`, each refusal by its message, V's rows as eigenvectors as the falsifier). Plus **`generalized_sym_eigen(K, M, n)`** (2026-12-22): `K v = λ M v` for K and M symmetric, M positive definite -- the normal modes -- through the Cholesky factor `M = L Lᵀ` (**`detail::cholesky`**, a pivot at or below `n eps max Mᵢᵢ` refused) and `sym_eigen` on `L⁻¹ K L⁻ᵀ`, LAPACK dsygv's route; returns `{λ, V}`, λ ASCENDING, V row-major with column `k` the eigenvector of `λ[k]`, M-orthonormal (`Vᵀ M V = Id`); each refusal (sizes, either matrix not symmetric by sym_eigen's test, M not positive definite, no convergence) throws `Solver_error` naming the function. Public and bound in Python (a tuple; `max_sweeps` defaulted). Gated in `ga_stencil_test.cpp`: seeded pencils of sizes 1-8 (residual 1.3e-14, `Vᵀ M V - Id` 1.4e-14), a double eigenvalue, a spread of 1e8 -- a stiff and a soft spring return the soft mode exactly, so sym_eigen's stopping rule loses nothing; a pencil with the spread mixed into every entry 2.4e-9, the eps × 1e8 of its own representation -- `float`, each refusal; the falsifier is sym_eigen of `M⁻¹ K` (refused as asymmetric, its symmetric part 5 % off). Plus **`detail::constraint_rank(G, m, n, angular, shift, size)`** (2026-12-26): how many of a MECHANISM's rows hold by themselves, for the closed-loop layers. The limit is 3e-5 of the largest pivot (`constraint_rtol`; its square for an inverse inertia, `constraint_rtol_sq`) and not 1e-12, because a position correction divides a residual of 1e-12 by the pivot and is worth something only while the quotient stays below the pivot, above 1e-6; angles are counted in the longest lever arm, at least the bodies' radius of gyration, so the answer does not depend on the unit or the size of the mechanism. `kkt_solve` / `kkt_factorize` (`rank`) and `minnorm_solve` / `nullspace_basis` (`max_rank`) take a rank the caller has decided |
| `ga/detail/ga_stencil.hpp` | finite-difference stencil generator — `stencil_t` (Fornberg-style weights, order, truncation error via `lu_decomp`/`lu_backsubs`), `fact` (compile-time table, no mutable statics). Its three point sets (f, f', f'') are independent and `x0` need not be a node, so explicit, compact/Padé, staggered and Hermite stencils are all one construction. The order test is RELATIVE to the residual's own magnitude, hence scale-independent, and it THROWS rather than reporting order 0 — an absolute threshold silently misreported every order ≥ 8. **Points that determine no stencil are refused** (2026-12-15; f at two points and f' at their midpoint): the system is singular, and rounding solved it with weights of 1e18 and a plausible order; told by the cancellation in the one equation whose terms sum to 1, a pure number at any spacing (sound sets below 1e9, singular ones above 2e12); a point given twice in one set is refused by itself (2027-01-01), since its weights may stay far below that limit (2e4) |
| `ga/ga_usr_fd.hpp` | the algebra-independent finite-difference substrate the calculus headers build on: `fd_scheme`; the builders `make_scheme` (the general one — any node set, `x0` off-node, plus `aux_nodes` for supplied f'/f'' data), `central_scheme`, `staggered_scheme` (midpoint/Yee), `compact_scheme` (implicit Padé — couples neighbouring derivative values, so it needs a grid and cannot be evaluated at a point), `scheme_at` (arbitrary/stretched grids; minimal CENTRED footprint inside, widened one-sided closures at the ends); `apply_scheme<T>` (the one weight-application loop, shared by all three calculus headers), `fd_derivative`, `fd_step` (uses the leading truncation COEFFICIENT, not just the order, reproducing the textbook `cbrt(3·eps)`; with a `field_length` the step for a field that changes over that length). `central_scheme` and `staggered_scheme` are exactly symmetric (2026-12-13): the solve left a few ulps of asymmetry and, in a centered first derivative, a middle weight of 1.2e-16 that every application carried as a fifth term. Coordinates go to `stencil_t` as they are — no normalisation; **quadrature rules from the same generator** (2026-12-13): `quadrature_rule` / `make_quadrature(a, b, nodes, d_nodes)` / `integrate(rule, f [, df])` -- stencil_t's compact mode with f' on the left relates f = F' at the nodes to F at the ends of [a, b], so it yields the rule at given nodes with its order: the trapezoid, Simpson, Simpson 3/8, Gauss at its nodes, Euler-Maclaurin with f' at the ends (the f' terms enter with a MINUS, folded into `d_weights`); for data at given nodes (a grid's), Gauss-Legendre stays better for an analytic integrand; gated in `ga_stencil_test` (two mutants); bound to Python, deliberately not to Lua; **an interpolation mode** (2026-12-13): `stencil_lhs::f0` puts f(x0) itself on the lhs and every point set on the rhs (Hermite data allowed; m data give order m; x0 on an f point refused), `make_scheme(x0, 0, nodes, {x0})`, and `staggered_scheme(0, order)` the midpoint interpolation; `apply_scheme` applies it without a power of h, `fd_step` refuses it; gated against Lagrange and cubic Hermite interpolation |
| `ga/ga_usr_grid.hpp` | `grid_field<T, D>` (D = 1, 2, 3; 2026-12-13): a regular grid of values -- n nodes per axis, spacing h, an origin, and per axis `grid_boundary::periodic` (any integer index taken modulo n, period n h) or `bounded` (an index outside 0 .. n - 1 refused with `std::invalid_argument`, length (n - 1) h); one value per node in one `std::vector`, axis 0 fastest (`linear` / `index_of`); `point(index)` = origin + index h, NOT wrapped, as `value_t` / `vec2d` / `vec3d`, so one callable f(r) samples a grid (`sample(f)`) and is handed to the calculus operators. Algebra-independent, in no umbrella (the binding generator does not see it); gated in `ga_stencil_test` ("grid_field: layout, wrap-around, refusal and sampling", four mutants refused); **`grid_derivative(g, axis, deriv, order)`**: the first or second derivative along one axis by explicit even-order schemes -- centered across a periodic axis (needs order + 1 nodes), `scheme_at()`'s one-sided closures of the same order at a bounded axis's ends (order + deriv nodes); exact on every power up to its degree (the order for d/dx, one more for d2/dx2), its order measured 1.98 - 5.94; `grid_like<U>(g)`, `grid_map(g, fn)`; `grid_boundary` reaches Python through the umbrellas, Lua skips it; **the staggered placement** (2026-12-13): `grid_field<T, D, grid_placement::staggered>` = `staggered_field<T, D>` (D = 2, 3; T a graded EGA2D / EGA3D type) stores one value per node but places each component at the center of the cell its blade spans -- the scalar at the node, e_i on the edge, e_ij on the face, e123 in the cell, i.e. Yee's E on the edges and B on the faces; `point(idx, half)` and `holds(idx, half)` (half a spacing past a bounded end the entry is not part of the field: never read, written as zero), `sample` per component at its own position, `to_nodes` / `to_staggered` the interpolation there and back (output only); the placement is a template parameter, so a staggered field cannot reach the collocated operators; gated with the transfers exact below the order and the round trip's order measured; **`grid_integral(g, lo, hi, order)`** (2026-12-13): the integral over the box of nodes lo .. hi, the tensor product of per-axis rules at the grid's own nodes -- each cell by `make_quadrature` on the `order` nodes around it, summed: the trapezoid rule at order 2, interior weights h with an end correction above it (1/3, 31/24, 5/6, 25/24 at order 4), any node count; on a staggered scalar the midpoint sum over the nodes' cells; `detail::grid_box_faces(g, lo, hi, order, name, visit)` (2026-12-22) walks the faces of such a box with `grid_integral`'s weights at the faces' nodes, for `grid_flux` and `grid_surface_integral`; **the work runs along lines of an axis** (2026-12-13): `grid_derivative` and the staggered transfers with their stencil indices wrapped once per axis, a bounded axis of `grid_derivative` with the centered scheme inside (the same weights as a periodic axis, to the bit); **the sweep** (`detail::axis_sweep`, `axis_sweep_pair`): in one pass over the nodes the sum over the axes of the product of e_i with the derivative along i of the components that product takes -- the staggered `nabla_wdg` / `nabla_contract` (`detail::stagger_sum`) and both Maxwell steps run on it, a time step's update fused into the pass; the products with a basis vector applied as the signed permutations they are (`detail::add_basis_product`, the table read off the library's own product at compile time -- the generic product multiplies by e_i's zeros and gives NaN on an infinite component), a row of the axis's common form (every periodic row, the inside of a bounded one) with its length fixed at compile time and its weights in registers, the per-entry work forced inline (`HD_GA_GRID_FORCE_INLINE`; written as function templates and function objects, never as lambdas, which MSVC cannot force inline -- out of line it cost clang's staggered step 2.5x and MSVC's Maxwell steps 4 - 5x; and every loop over a value's components written as a fold over an index sequence, the `grid_blades` accessors forced inline: MSVC unrolls none of those loops and ran each component access as a chain of branches, 3 - 4x more; with clang on arm64 the folds cost the collocated step 9 - 10 % on 64^3 and 128^3, outputs bit-identical) -- measured in `ga_bench_maxwell_grid` against the tag `sta-grid-cost-baseline` (64^3: the staggered Maxwell step 168.6 -> 5.7 ns per node and step, as fast as the GA loop of the classical update); **`grid_boundary::conducting`** (2026-12-13): a perfect electric conductor through an axis's first and last node; past a wall the field continues as its image -R(f), a component keeping its sign if its blade spans the axis (so e_a ^ f = 0 on the walls: no tangential E, no normal b), every derivative the centered scheme up to the wall -- an operator on the walled grid IS the periodic one on the domain doubled by the mirror (`grid_derivative`, the staggered operators and transfers; gated against that doubled domain built by the test's own index arithmetic, 2.5e-16); an axis needs what the doubled periodic one needs, n >= order / 2 + 2 (staggered 2 (n - 1) >= order); a type without blades (a full multivector, a plain number) is refused on it; what lies off the grid of a staggered field (half a spacing past a bounded or conducting end) is never read, and the operators write zero there (gated with garbage there); **boundary conditions per END** (2026-12-14): `axis_boundary{lo, hi}` per axis (a single kind means both ends, so every earlier construction is unchanged, an array of single kinds included; periodic and conducting only paired, refused at one end), and two kinds more: `grid_boundary::dirichlet` (the value prescribed: the wall nodes hold it; every derivative as at a bounded end, to the bit, at every order) and `grid_boundary::neumann` (the outward normal derivative d_n u prescribed, n = -e_a at the lower end: at the wall node the first derivative IS the datum and the second the ghost-node row 2 (u_1 - u_0) / h^2 + 2 q / h, `make_scheme`'s Hermite row, of order 1 there -- a solve keeps order 2; above order 2 (2026-12-15) every row near the end takes the datum in the place of one value, order + deriv - 1 values and the datum (`detail::neumann_near_row`), exact on the same polynomials as a bounded end's closure, the error near the wall 12 - 30x below it at h = 1/64); both act on every component alike; their data a `grid_boundary_data<T, D>` (per axis and end a callable of the position, the form `sample` takes; an end without one is homogeneous), apart from the field because `grid_like` and the operators' results copy the kinds -- except that a FIRST derivative's result (`grid_derivative` with d = 1, `nabla`, `nabla_contract`, `nabla_wdg`) has a `bounded` end where its operand had a neumann one (2026-12-15; what is prescribed there is u's normal derivative, not its gradient's, and the divergence of a gradient was wrong on the wall at every spacing), while `laplacian` keeps the kinds and can be a solve's right-hand side; `set_dirichlet_values(u, data)` writes the dirichlet walls (the lower axis at a corner); `grid_derivative(g, axis, d, p, data)` and the EGA2D / EGA3D grid operators take the data as an optional second argument; the staggered placement refuses the two at construction, the Maxwell steps before they write; without either kind every output is bit-identical to before (881041 values: the operators, the staggered transfers, both steps) and the operators' time unchanged |
| `ga/ga_usr_grid_vtk.hpp` | grid fields written for ParaView (2027-01-01): `write_vti(file, "E", E, "B", B, ...)`, the fields of one grid in a file of VTK image data, and `write_pvd(file, steps)`, the list of a sequence's times and files. Written with the standard library alone, no VTK, binary and without rounding. A bivector of ega3d goes out as its components on e23, e31, e12, those of its dual vector, so the arrow drawn is normal to its plane; a multivector as one array per grade; a staggered field through `to_nodes`; a periodic axis closed by its first node. **Bivectors as tiles:** `write_tiles(file, B[, options])` (a field of bivectors, of ega2d pseudoscalars, or the grade 2 of multivectors) and `write_tiles(file, points, bivectors)`: a square in the bivector's plane, its area the magnitude, an arrow for the orientation, the two sides told apart (`side`, what ParaView shows; `color`, orange and blue, with "Map Scalars" off); `tile_options` = `every`, `largest_edge`, `area`; it returns the area per magnitude, which the next file of a sequence takes as `area`, or every step is drawn to its own scale. NOT in `ga_ega.hpp`: include it where a field is written. Gates, with a reader of their own: the suite "grid fields in a file" of `ga_stencil_test`. Example pictures, two bar magnets as arrows and as tiles: `cmake --build build --target ga_vtk_pictures` (`ga_test/utilities/vtk_examples.{cpp,py}`), a target that exists where ParaView is found |
| `ga/ga_usr_geodesics.hpp` | geodesy on a reference ellipsoid: `ellipsoid` (`wgs84`, `grs80`), `geo_pos` (geodetic latitude, longitude, height along the normal; from degree/minute/second text via `to_geo_pos`; written and read with a decimal point in every locale since 2026-12-24), `geo_to_ecef` / `ecef_to_geo` (Bowring), the local frame `enu_at` and its motor `enu_to_ecef_motor` (ENU -> ECEF, `rrev` back), the meridian-section forms `un_*`; the projections onto the tangent plane, `azimuthal` (orthographic, gnomonic, stereographic, perspective), as ONE meet `rwdg(wdg(C, P), xy_3dp)` in the station's local frame -- `make_azimuthal_map`, `to_local`, `is_drawable` (the polar plane of C, i.e. the horizon), `project`, `clip_at`, `unproject`, `limit_outline`, `densify`; the transverse Mercator `transverse_mercator` / `utm_zone` / `tm_forward` / `tm_inverse` (Krüger's series to n^6, plain numerics); the Lambert azimuthal equal-area map `lambert_azimuthal` / `laea_at` / `etrs89_laea` (EPSG:3035) / `laea_forward` / `laea_inverse` (through the authalic sphere, plain numerics -- not a central projection); the geodesic problems `geodesic_inverse` (distance, both azimuths) / `geodesic_direct` / `geodesic_path` (Bessel's auxiliary sphere, the integrals by Gauss-Legendre quadrature, the inverse a bracketed root search that converges up to the antipode; GeographicLib to 2e-8 m) and on them the azimuthal equidistant map `azimuthal_equidistant` / `aeqd_at` / `aeqd_forward` / `aeqd_inverse` (true distance and direction from the centre); and the datum transformation `helmert7` / `make_helmert7` with the two EPSG conventions as two NAMED functions, `helmert_position_vector` (1033) and `helmert_coordinate_frame` (1032), which differ in the rotation's sign (one motor sandwich plus a re-weighting for the scale; exact rotation, EPSG's linearized one differs by `\|r\|^2 \|X\| / 2`), each with its exact inverse `helmert_position_vector_inverse` / `helmert_coordinate_frame_inverse` (the reversed motor, the scale divided back out; negating the parameters inverts only to first order, 9 mm for DHDN). `ellipsoid` carries member functions, so the Python binding hand-binds it (`ga_py/src/bindings_geodesics.cpp`); for very many points a prepared Helmert set as one linear map, `to_linear_map(t)`, and an `azimuthal_map` as a camera from ECEF, `to_camera(m)` (2026-12-26: 1.1 and 0.9 times the classical forms, where the motor's sandwich and the meet take 5) |
| `ga/ga_usr_orbits.hpp` | satellite orbits on the earth's frames (in `ga_pga.hpp`): `earth_gm`, `earth_omega`, `earth_j2`; `orbit_state`, `kepler_elements`, `state_from_elements` / `elements_from_state` (L = x ^ v, the eccentricity vector `(v << L)/gm - x_hat`, the node `e3 << L`; fall-backs for circular and equatorial orbits); `earth_rotation_angle(jd_ut1)` (IERS 2010), `ecef_rotor`, `to_ecef` (the frame's rate as `cmt(x, Omega)`), `subsatellite_point`, `look_angles`; `j2_acceleration`; the Kustaanheimo-Stiefel spinor `ks_state`, `ks_from_state` (the split start at -e1) / `ks_to_state`, and `ks_propagator`: the spinor with Stiefel and Scheifele's time element, integrated by `dop853_integrator`, landing on requested times. ECI is the epoch's ECEF (no precession or nutation); bound orbits only |
| `ga/ga_usr_motion_curves.hpp` | smooth motions through given poses (in `ga_pga.hpp`; 2027-01-01): `motion_curve2dp` / `motion_curve3dp(times, poses, curve_ends::free \| at_rest \| closed)` (closed: the last pose is the first, the motion runs on lap after lap, by a cyclic system), or with the first and the last body twist, or with a twist for every pose (then the velocity alone is continuous, and a pose changed moves its two segments only); `.at(t)` -> pose, body twist and its rate, the exact derivatives. A segment is the cumulative cubic Hermite form in motors, `M_k rexp(b1 w1) rexp(b2 w2) rexp(b3 w3) rexp(b4 w4)`, the fourth factor `w4 = rcmt(w1, w3)` the commutator term without which the curve is of order 3 where the axis turns (gated: 4.00 with it); the twists at the poses, for a continuous acceleration, by Newton with a block tridiagonal system (blocks 3 x 3 / 6 x 6, at most 5 steps in the probes), lengths weighed by the largest shift. It depends neither on the world frame nor on the body's point its frame sits at, which a position curve beside an orientation curve does (gated, with that pair as the falsifier); so a point of a turning body leaves the straight line between poses on a line. From pose to pose the shorter way, at most half a turn: laps are not counted. Refused (`std::runtime_error`) where a far turn in a short segment is followed by a long one. Gates: `ga_pga_motion_curve_test.hpp`, both dimensions by the same functions |
| `ga/ga_usr_motion_laws.hpp` | motions from parts with their own laws of time, on `motion_state` (pose, body twist, its rate; all exact; in `ga_pga.hpp`; 2027-01-01): `time_law::in_time(distance, duration)` and `::at_speed(distance, speed, ramp)`, `.at(t)` -> `law_state` (value, rate, accel), held before and after; the parts `turning(line or point, angle)`, whose angle is a number and so counts turns, `shifting(direction, distance)`, `located(p, v, a)` (a position by any formula), `resting(M)`; `compose(A, B)` = the motion B in the frame A carries (A (x) B, the rate with `rcmt(Omega_A', Omega_B)`); `timed(s, u)` a motion run by a law; `velocity_at` / `acceleration_at(s, X)` of a body point, world frame. `motion_path2dp` / `motion_path3dp(curve[, X])`: a curve by the distance its point X travels, `.length()`, `.at(law.at(t))` at the stated speed; a table of quintics for the curve's time, the derivatives from the curve itself, so the speed is exact; the curve's ends must be free or it must be closed (a point at rest has no distance to go by); laps = multiples of the length. Gates: `ga_pga_motion_law_test.hpp` |
| `ga/ga_usr_linear_maps.hpp` | linear maps carried to every grade (in `ga_pga.hpp`): `LinearMap3dp` (4 x 4: projective and affine maps of points, lines, planes), `LinearMap2dp` (3 x 3: homographies), `LinearMap3d` (ega3d), from a matrix (array of rows, column j the image of e_j), the images of the basis vectors or a motor / rotor; the basis blades' images are wedges, prepared once (the exomorphism f(a ^ b) = f(a) ^ f(b)); `apply(f, X)` at every grade, `compose`, `transpose`, `inverse` (the transpose's exomorphism between complements, `l_cmpl(f^T(r_cmpl X)) / det`: works in PGA; refused against Hadamard's bound, not for a small map), `adjugate` (its numerator, for a singular map too); both build every grade by that formula, since wedging the inverse's columns loses a factor of the condition number per grade; `grade_matrix<k>(f)`; a motor's `line_matrix(M)` (6 x 6) and `plane_matrix(M)` (4 x 4, T^-T) beside `motion_matrix`; applying a map costs the matrix product (level with hand-written matrix code, `ga_bench_linear_maps`), and `transpose` transposes every grade's images, so `adjugate` and `inverse` form no new product. `Camera3dp`: a pinhole camera, pga3dp -> pga2dp (image point (x, y, w), w the depth), from a 3 x 4 matrix or a pose motor and fx, fy, cx, cy, skew; `project` points, lines, planes; `center`, `back_project` of an image point (its ray) and an image line (its plane), all by `l_cmpl(transpose(P)(cmpl(Y)))`; the matrix's sign normalized so that its left 3 x 3 block has det > 0 (in front: image weight > 0; rays point into the scene); the inverse writes the complementary grade's entries, transposed, into the new map (signs from the complement at compile time), and a motor's map comes from its R and t (2026-12-26) |
| `ga/ga_usr_frames.hpp` | pga operations built on the ega rotor of the directions (in `ga_pga.hpp`): `get_motor_from_frame` (a point and three directions, exact at every angle), `fit_motor` (point pairs: the weighted centroids matched, then `fit_rotor` about them), and (2026-12-22) `motion_matrix` / `get_motor_from_matrix`: the homogeneous matrix `[R t; 0 1]` of `move3dp` / `move2dp` on a point's column vector, 4 x 4 / 3 x 3, M unitized first, so M, -M and any multiple give one matrix; back with a bottom row `(0, 0, 0, s)` divided by s and the pseudoscalar component not negative, the block refused as `get_rotor_from_frame` refuses it (2D: its own two messages; its half angle is `detail::ega2d_turn_rotor`, shared with the ega2d `get_rotor_from_matrix`). Points only: a plane's components (a 2D line's equation coefficients) move with `T^-T`, a 3D line needs the 6 x 6 adjoint, which is not provided; a pga3dp affine map is `polar_decomposition` of its block, then `get_motor_from_matrix` with the turn. Gates "pga3dp: the motor of a frame, and a motor fitted to point pairs", "pga2dp / pga3dp: a motor as a homogeneous matrix, and back" |
| `ga/ga_usr_magnetostatics.hpp` | magnetostatics in 2D and 3D, the FIELD in EGA and the WRENCH in PGA (the doctrine of the EGA/PGA bridge): `mu0`; 2D -- `line_current` (carried as its dual `I_z e12`) and its field `b_line_current` (the right dual of the vector inverse, `(mu0/(2 pi)) I_z r_dual((r - p)^-1)`) and potential `A_line_current` (a pseudoscalar, the flux function), `lorentz_force` (`dual(I) >> b = I_z r_dual(b)`), `surface_current` (`dual(K) = m ^ n`), `magnetised_disc_currents`, the closed-contour rule `circle_contour`; 3D -- `current_segment` with `b_segment` / `A_segment` (Biot-Savart in closed form, the 2D kernel its long limit), `circle_loop`, `lorentz_force` (`dual(I dl ^ b)`), `b_dipole` in the vector AND the bivector convention (the same expression: the dual of a reflection sandwich is the sandwich of the dual; every vector/bivector identification is the metric DUAL, never `cmpl` or a product with the pseudoscalar), `dipole_coupling`, `dipole_force` (its gradient in closed form, both conventions) and `dipole_wrench` (the force line through the second dipole plus `couple(cmt(B, m))`, one screw; `W_ij + W_ji = 0` though the forces are not central), `surface_current` (`dual(m ^ n)`), `magnetised_sphere_currents`, the closed-surface rule `sphere_surface`; `magnetised_box` with `b_box` (a uniformly magnetised box's field in closed form, inside and outside -- the corner sums of its surface charge m . n; it differs from its dipole at (a/r)^4 for a cube, at (a/r)^2 for unequal sides) and `box_wrench(b, box)` (the wrench of any external field on it, Gauss-Legendre over its charged faces, one screw; templated like `stress_wrench`, about 10^4 dipole kernels per pair, so an oracle and a table filler, not a loop kernel); in both dimensions `traction` -- the Maxwell stress as ONE sandwich `(b n b)/(2 mu0)`, the same expression in 2D and 3D, `-(B n B)/(2 mu0)` for the bivector field -- and `stress_wrench`, `sum wdg(P, t) ds` (2D) / `dA` (3D), which in 3D sums force lines to a SCREW, so a couple appears with no couple term written. Gated in `ga_appl{2,3}dp_test` ("magnetostatics 2d/3d") against classical closed forms; bound to Python (the structs in `ga_py.ega`, `mu0` a float since 2026-11-28; the span sums and the templated `stress_wrench` and `box_wrench` are not bound) and to Lua (`register_magnetostatics`: all of it, `mu0` a global, the sums over a table, `stress_wrench` and `box_wrench` taking the field as a Lua function); `b_dipole` evaluates its reflection by the inner product, `2 (r.m) r - m`, not as two geometric products (2026-12-26, 1.9 times faster) |
| `ga/ga_usr_electrodynamics.hpp` | electrodynamics in STA4DS, included by `ga_sta.hpp` (2026-12-13): `speed_of_light`; `faraday_bivector(E, b, c)` -- the field bivector `F = sum (E_k/c) g_k4 + sum b_k r_dual(g_k4)`, the documented convention (E on the time-space bivectors with a plus, b on the space-space ones with a minus; the Lorentz force fixes the pair, the transformation law alone does not); `four_velocity(v, c)` -- `u = gamma (c g4 + v)`, `u . u = c^2`, refusing `\|v\| >= c` and NaN; `lorentz_force(F, u, q)` -- the proper force `q gr1(F u)`, an overload beside the two magnetostatic ones; `lorentz_rotor_rate(F, R, q, m)` -- `(q/2m) F R`, so `u = c transform(g4, R)` moves by `K/m` (a constant F integrates to `exp((q tau/2m) F) R(0)`). SI with c defaulted; c = 1 gives natural units. Gated in `ga_sta_test` (the convention, the rotor equation's cyclotron / hyperbolic / E x B gates, "electrodynamics in SI units"; four mutants refused); bound to Python (c optional since 2026-12-24) and Lua (`register_electrodynamics`, c optional, `lorentz_force` one overload set of all three forces); **`electric_field(F, c)` / `magnetic_field(F)`** (2026-12-13): the inverse of `faraday_bivector`, each component read with the scalar product on the basis bivector it was put on (one home for the convention), so a field transformation is `transform(F, R)` and E, b read back; gated by a boosted plane wave evolving on an EGA3D grid into the boost of the evolved wave at the scheme's order |
| `ga/ga_usr_maxwell.hpp` | Maxwell's equations on EGA2D / EGA3D grid fields, the time step without and with a source (in `ga_ega.hpp`; 2026-12-13): the field is one multivector f = E/c + B and (1/c) d_t f + nabla f = 0, grades 1-2 the evolution, 0 and 3 the constraints; the steps hold f by its grades, E and B in grid fields of their own types, so no zero grade is stored or computed (d_t E = -c^2 <nabla B>_1, d_t B = -nabla_^ E); `maxwell_step(E, B, dt, c, order[, work])` one RK4 step of a collocated pair (central order 4 by default; each stage one sweep reading E's and B's neighbours together, the rate sum and the next input written in the same pass; the work arrays in a `maxwell_workspace{2,3}d` the caller may keep between steps, rebuilt when the grid or the order change, E and B together per node), `maxwell_step(E, B, dt, c, order, time_order)` one symmetric leapfrog step of a staggered pair in place (E on the edges, B on the faces; Yoshida's fourth-order composition at time_order 4), `maxwell_step(..., source, t)` with a source on either placement (`source(t, J)` sets J, E's grid and type, to mu0 J at the time t; d_t E = -c^2 (<nabla B>_1 + mu0 J); RK4 samples it at t, t + dt/2, t + dt, the leapfrog at each drift's midpoint; a step changes `nabla_contract(E)` by exactly -c^2 times the integrator's quadrature of `nabla_contract(mu0 J)` -- the discrete continuity equation, so eps0 nabla . E is the grid's charge, conserved to rounding), `maxwell_energy(E, B, c)` the energy times mu0 for both placements, (1/2) integral <f rev(f)>_0; c an argument (natural units as often as SI); gated: a plane wave follows the scheme's own mode evolution to rounding (the discrete dispersion relation) which converges to c k at the order, the energy (RK4 damps by exactly \|R\|^{2n}, the leapfrog stays bounded), the constraints kept at rounding on both layouts, run at c = 2; the collocated step equals the RK4 written with the grid operators on mixed boundaries at orders 2-6 (2D and 3D), the staggered step the leapfrog of `nabla_wdg` / `nabla_contract` to the bit, a kept workspace gives the fresh one's step to the bit; with a source the continuity identity node by node, a wire's deposited charge q / eps0 in a box and in the staggered dual box's flux to rounding, a manufactured forced field at each scheme's order; cost (`ga_bench_maxwell_grid --scan`): the collocated step 1.0 - 1.55x a hand-written classical order-4 kernel on grids of 60 - 128 nodes per axis; **boundaries per axis from the grid** (2026-12-13): periodic; conducting -- a step zeroes the wall components (a source's tangential current too) before it starts and is then the periodic step on the doubled domain to rounding (2.7e-16 collocated at orders 2-6 with and without a source, 5.3e-16 staggered, the energy a quarter of the doubled one); bounded -- REFUSED by the steps at every order (std::invalid_argument before any write; the one-sided closures are unstable: a pulse reaching the end blows up after the same physical time at every dt, 32 nodes: collocated 8.4 / 1.6 crossing times at orders 4 / 6, staggered 5.5 at 4, and at order 2 its energy still grows); the grid operators and `maxwell_energy` take it; the walls are zeroed after a source's first values, so a refused source leaves the field untouched; no absorbing boundary; **the time step** (2026-12-14): `maxwell_max_dt(E, c, order[, time_order])` gives the stability limit c dt sqrt(sum_a (K / h_a)^2) <= Lambda (K the spatial scheme's largest wavenumber, Lambda the integrator's interval on the imaginary axis: RK4 2 sqrt 2, leapfrog 2, Yoshida 1.5734), and a step above it is refused before it writes anything (3D on equal spacings: collocated 1.63 / 1.19 / 1.03 h/c at orders 2 / 4 / 6, staggered 0.577 / 0.495 with the leapfrog and 0.454 / 0.389 with Yoshida at orders 2 / 4) |
| `ga/ga_usr_poisson.hpp` | Poisson's equation on a grid with its boundary conditions (in `ga_ega.hpp`; 2026-12-14): laplacian(u) - kappa u = rho, kappa >= 0 (kappa > 0 one implicit diffusion step), D = 1, 2, 3, the value a plain number or a graded EGA2D / EGA3D type, every end dirichlet, neumann, periodic or conducting (a conducting wall is per component a homogeneous dirichlet or neumann one; a bounded end is refused, it prescribes nothing); `grid_poisson_solve(rho[, data[, options[, report_out]]])` and `grid_poisson_solver<T, D>` (set up once -- the rows, the weights, the dirichlet nodes, and the runs of nodes of one stencil in storage order, the interior's and one per position near a wall -- then `solve(rho, data)` per right-hand side, e.g. implicit time steps); **orders 2, 4 and 6** (`grid_solve_options::order`, default 2; 2026-12-15): the centered second derivative at every unknown, its samples past a wall from the field's IMAGE completed by the derivatives known ON the wall -- at a dirichlet wall u(-x) = -u(x) + 2 [g + x^2/2 d^2 u + x^4/24 d^4 u], at a neumann one u(-x) = u(x) - 2 [x d u + x^3/6 d^3 u + x^5/120 d^5 u] -- the datum the first term, the next ones from the equation itself, d^(j+2) u = d^j rho + (kappa - L) d^j u, L the Laplacian along the wall: order / 2 known derivatives keep the order, each one left out costs two (gated); they are data, folded into the right-hand side once per solve, so the matrix is the plain image, symmetric at every order -- a one-sided closure keeps the order but not the symmetry, and a symmetric closure with diagonal weights (summation by parts) stops at global order 5 for a 7-point interior; above order 2 rho is read on the dirichlet walls too, and an axis needs order + 2 nodes; the order is that of a solution smooth up to the walls (rho = -1 with u = 0 on a square: order 4 at the center at orders 4 and 6, order 2 for the largest error; a flux that contradicts a held side beside it: order 2 inside and 1 at the corner, at every order); conjugate gradients in the inner product weighted by H (1/2 per neumann or conducting wall a node lies on), in which the rows are symmetric (`apply` / `inner` public; the symmetry gated, the plain sum's asymmetry its falsifier); a dirichlet node's term moves to the right-hand side and the iteration never visits the node; without a dirichlet node and with kappa = 0 the compatibility condition is the discrete Gauss law (trapezoid sums on both sides, above order 2 with the Euler-Maclaurin end corrections), the incompatible part removed and reported (`grid_solve_report::incompatibility`, relative to the totals of \|rho\| and \|q\| since 2026-12-15, so it falls at the scheme's order for data that satisfy the condition and does not fall for data that contradict it), the zero-mean solution returned; no convergence within the limit throws `std::runtime_error`; `report.residual` is the returned solution's, not the iteration's running one; data on a periodic or conducting end and a right-hand side that is not finite are refused; `order` is the options' first member, so `{4}` is order 4; **a diffusion step above order 2 needs D dt >= h^2** (order 6 grows without bound at a neumann wall past kappa h^2 = 20, gated); gated: the 1D tridiagonal recipes to rounding, order 2.000 on manufactured solutions in 1D / 2D / 3D (dirichlet, neumann, mixed, periodic, kappa), the center of a square with one side at V0 exactly V0 / 4, a conducting box equal to its components' dirichlet / neumann solves, the flux of E = -nabla phi through a box equal to the grid charge to the solver's residual (the three-point second difference summed with trapezoid weights telescopes to the central first difference); cost (`ga_bench_poisson_grid`, M2 Pro, 2026-12-15, against a classical code whose dot products are summed line by line): per unknown and iteration 1.0 - 1.1x a hand-written classical CG of the same rows at order 2 from 65^2 / 33^3 up, 1.02 - 1.5x at orders 4 and 6 (the rows near the walls, whose share falls with the size), the same iterations and field; the sweep states axis 0's offsets as constants, or GCC finds more addresses to compare than it allows itself (15) and leaves order 6 in 3D unvectorized, 2.05x on 97^3 instead of 1.24x (2026-12-15); what the order buys in 3D with mixed walls: 5.3e-6 in 3.3 s at order 2 on 129^3, 1.9e-7 in 21 ms at order 4 and 1.6e-10 in 35 ms at order 6 on 33^3 |
| `ga/detail/ga_impact.hpp` | the arithmetic of an impact: `detail::stronge_impact(B, v, mu, mu_s, e)`, one contact followed over the normal impulse with Coulomb friction (Routh) to the energetic restitution (Stronge), a slip of constant direction in closed form, a turning one integrated; `detail::landing_rates()`, the row velocities after one or several contacts land, those that feel each other solved together in two phases, each only pushing (a sticking one that would have to be pulled where it lands is stopped along the ground alone, and leaves), the impulses handed out for `apply_impulse` (used by both ground contacts); since 2026-12-26 a direction the held rows stop already takes no impulse of its own (dividing by the rounding left of its inverse inertia gave impulses of 1e14 N s), and a contact that sticks without limit stays down once stopping it takes no more energy than one rebound at the threshold speed (it hopped thousands of times in a step, losing a few thousandths of its slip each time) |
| `ga/detail/ga_friction_solve.hpp` | the arithmetic of contacts with friction, shared by both dimensions: `detail::friction_solve()`, the accelerations and multipliers when friction follows the normal multipliers (through `M^-1`, Painlevé's paradox refused, tested within a largest independent set where rows repeat); `detail::force_cone`, `detail::slip_ends()` (`slip_or_rest()` for one), which contacts slide and which way at an interval's end, solved together; `detail::cones_admit()`, whether forces inside friction cones can add up to a given generalised force (non-negative least squares on the cones' edges; the round cone's edges added until the force is reached or the residual proves it is not); `detail::take_out_held()`, for an impact, takes the directions out in which the other constraints hold a contact already -- not for the slips of a motion, where a corner on a circle has an acceleration across its path that it would delete |
| `ga/detail/ga_versor_matrices.hpp` | how `rotate` / `move2dp` / `move3dp` / `transform` move many objects by one versor (2027-01-02): the matrix of a versor for each kind of object (`turn_matrix2d`, `turn_matrix3d`, `point_matrix{2,3}dp`, `line_matrix{2,3}dp`, `plane_matrix3dp`, `lorentz_matrix4ds`, `lorentz_matrix_bivec4ds`), applied to all of them (`apply_to_all`, into a new `std::vector` built from the results or into existing memory, in place too), and `HD_GA_FORCE_INLINE`. One object is moved by the sandwich written out, in the `ops` headers; in STA by `light_cone_rotor`, which stands here: the rotor as a complex 2 x 2 matrix `A`, `A V A*` for a vector or trivector, `A F adj(A)` for a bivector. The forms that built the matrix for one object (`rotate_opt`, `move*_opt`, `transform_opt`) were retired the same day: in a loop they pay only where the compiler can prove that writing the results leaves the versor unchanged, and are the slowest where it cannot; for objects that do not lie together build a `LinearMap3dp(M)` once. Every form is the sandwich's two products as a polynomial, so the tests compare them EXACTLY on integers (`ga_test_sandwich_forms.hpp`); the times: `ga_bench_transformations` |
| `ga/detail/ga_moebius_matrices.hpp` | how `transform` (CGA) moves one object and many (2027-01-02). A conformal motor is the Moebius map `x -> (a x + b) (c x + d)^-1`, with complex numbers in CGA2DC and quaternions in CGA3DC (the units are the lines through the origin along the axes), and `M ⟇ X ⟇ rrev(M)` is `A S A*` for the 2 x 2 matrices of motor and object, for ANY numbers in both: `moebius_map2dc`, `moebius_map3dc`. 40 multiplications for a round point or a circle of the plane (the two products: 96), 56 for a dipole (112); in space 104 for a round point or a sphere (336), 192 for a dipole or a circle (416). A large dilation loses fewer digits than in the products, since `a` and `d` are formed first. Lists: the motor's matrix for the object's coefficients, built once from products of `A`'s entries (`conformal_matrix2dc` 4 x 4, `conformal_matrix_bivec2dc` 6 x 6, `conformal_matrix3dc` 5 x 5, `conformal_matrix_lines3dc` 10 x 10), all applied by `coefficient_matrix`, a loop over an array: written out row by row, GCC 16 does not vectorize the 10 x 10. Gates: "cga2dc / cga3dc: every form of a transformation is the sandwich, exactly", "... a motor is the matrix of a Moebius map" |
| `ga/detail/ga_join.hpp` | the arithmetic of `join` (2027-01-02): the wedge product, the rounding put where it does no harm. Of two points, a line and a point, or three points in PGA, and of three round points in CGA3DC (their circle; with `e5_3dc` the line). The moment of the line through two points is computed from the nearer one and the line's direction, `(P x v) / w_P` (`P ^ (Q - P)` for equal weights), where the bound of its rounding is smaller than the plain product's, and a plane's offset from its normal and the point; for points apart, and for a direction, it is `wdg` as it stands. `wdg(P, Q)` misses its own points by rounding times `D^2 / \|PQ\|` at the distance D from the origin (1e-4 at 1e6 for two points 1 apart), `join(P, Q)` by rounding times D, for weights of any size, at twice the time (3 ns for 1.4). Three points at once, from their differences: the plane's normal is exact to rounding of itself, where `join(join(P, Q), R)` tilts it by rounding times D; the circle passes its points by rounding times `D^2`, what its coefficients can hold, where `wdg(wdg(P, Q), R)` misses them by `D^3` and ends without a real radius. Exact on integers. Gates: "pga2dp / pga3dp: a join is the wedge product, exactly", "... the join of points close together, far from the origin", "cga3dc: the join of three points, exactly and far from the origin" |
| `ga/detail/ga_matrix_view.hpp` | a matrix in foreign memory: the concept `detail::matrix_view` (a `std::mdspan` of floating-point entries, both extents static) and `detail::matrix_rows()`, which reads it into the array of rows; behind the `std::mdspan` overloads of `get_rotor_from_matrix`, `polar_decomposition` (ega) and `get_motor_from_matrix` (pga) |
| `ga/detail/ga_quadrature.hpp` | `detail::gauss_legendre12()`: the 12-point Gauss-Legendre rule, shared by the geodesic integrals and the closed-surface rules of the magnetostatics |
| `ga/detail/ga_dop853_tableau.hpp` | the Dormand-Prince 8(5,3) tableau of `dop853_integrator`, dop853.f's 30-digit values; `ga_test/utilities/check_dop853_tableau.py` checks them against the 200 order conditions in exact arithmetic |
| `ga/detail/ga_segment_distance.hpp` | the plain arithmetic two distances of bounded objects share in 2D and 3D: `detail::segment_distance` (two segments from their end points' coordinates, tolerances relative to the lengths) and `detail::envelope_min` (the least value of the upper envelope of straight lines over the unit interval, walked exactly); used by `segment_distance` / `convex_distance` of pga2dp and pga3dp |

`ga/detail/` also holds the foundation the user types are built on
(`ga_foundation`, `ga_error_handling`, `ga_fmt_support`). The per-algebra
aggregation headers that used to sit beside them (`ga_core_types`, `ga_ega_types`,
`ga_pga_types`, `ga_sta_types`, `ga_cga_types`) were retired on 2026-09-13: only the
two CGA `ops_basics` ever included one, the other three were dead, and every
`ops_basics` now names the `detail/type_t/` headers it actually uses.
The four umbrella headers `ga/ga_{ega,pga,sta,cga}.hpp` include the whole stack in the
right order, so user code includes only those (see "Library Usage Patterns"). When a
numeric helper seems missing, the solver and `rk4_step` above are the usual answer —
don't re-derive them.

### Type System Architecture

- Template types: `Scalar2d<T>`, `Vec2d<T>`, `BiVec2d<T>`, `MVec2d_E<T>`, etc.
- User convenience types: `scalar2d`, `vec2d`, `bivec2d`, `mvec2d`, etc. (based on
  `value_t`)
- Multivector types differentiate between even (`_E`), odd (`_U`), and full (`MVec`)
  multivectors
- Function call arguments for scalar and pscalar use `Scalar2d<T> a`, etc. directly
  instead of `Scalar2d<T> const& a` (cheap to copy), while for vector and bivector, etc.
  use `Vec2d<T> const&` for unmodifiable arguments
- The number type `T` is one `numeric_type` admits: the built-in floating-point and
  integer types, and a type of your own once `enable_numeric_type<T>` is specialized to
  `true` for it (`ga/detail/type_t/ga_type_tags.hpp`; the tests' operation counter is one)
- **A zero value is `T{}`** (value-initialisation): every storage template declares its
  members `T x{};` and defaults its default constructor, so `vec3dp{}`, `bivec3dp{}`,
  `mvec2d{}` and, in templates, `Vec3d<T>{}` are the zero of their type. Write that, not
  `vec3dp{0.0, 0.0, 0.0, 0.0}`, and not a local `zero` alias used only once (a name is
  worth it where the zero is reused, e.g. `{z, z, z}`). Two exceptions: the named
  constants in `ga_usr_consts.hpp` (`O_2d`, `O_3d`) spell their components like every
  other entry of that table, and a POINT is never written `{}` -- `point2dc(0.0, 0.0)`
  is the conformal point at the origin, a null vector, not zero.
  Swept on 2026-10-27 across the tree: every suite's output identical before and after.
- **CRITICAL**: ALWAYS use "east const" convention (see dedicated section below)

### Prefer the GA formulation when one exists at equal effort

If a quantity has an equivalent GA expression that costs no more to write than the
coordinate form — a moment about a point as `bulk(F) - r ^ att(F)` (in the plane, up to the pseudoscalar's orientation,
`R ^ F`), a collinearity test as `wdg(a, wdg(k, h))`, a transport as one motor
sandwich, a Lie-group integrator's correction as two `rcmt`s — write the GA form, and
where it helps the reader give the coordinate form in the comment. This is a
geometric-algebra library; a `2D cross product` helper beside a `wdg` that does the same
job is the smell. The test for "equivalent": the GA form removes a frame/convention
bookkeeping step, unifies cases that were separate (2D and 3D by the same expression
above all), or makes an identity checkable. Where the GA form is dimension-specific
(`R ^ F` is a moment only in the plane), say so at the definition. Where no GA form
exists — rank, eigenvalues, time scaling, an LU solve — use the plain one and do not
disguise it: dressing numerics in bivectors costs clarity and buys nothing.

### East const convention (MANDATORY)

**This codebase uses "east const" (const on the right) convention throughout.**

When writing or modifying ANY C++ code in this repository, you MUST follow these rules:

**✅ CORRECT (East const):**

```cpp
// Function parameters - references
void foo(std::string const& str);
void bar(AlgebraConfig const& config);
void baz(prd_rules const& rules);
Vec3d<T> const& getVector();

// Function parameters - pointers
void process(int const* data);
char const* getMessage();

// Local variables and member variables
std::vector<int> const values = {1, 2, 3};
auto const& item = container[0];
size_t const n = basis.size();
mvec_coeff const& basis = config.multivector_basis;

// Return types
std::string const& getName() const;
std::vector<int> const getValues();
```

**❌ INCORRECT (West const - DO NOT USE):**

```cpp
// DO NOT write any of these patterns:
const std::string& str           // Wrong! Use: std::string const& str
const AlgebraConfig& config      // Wrong! Use: AlgebraConfig const& config
const auto& item                 // Wrong! Use: auto const& item
const size_t n                   // Wrong! Use: size_t const n
```

**EXCEPTIONS (Keep "const" on the left in these cases ONLY):**

1. **Static and extern declarations with initialization:**

   ```cpp
   static const std::string one_str{"1"};     // OK - static initialization
   extern const prd_rules gpr_rules;          // OK - extern declaration
   inline const std::string& one_str() { ... } // OK - inline function return
   ```

2. **Member function const qualifiers:**

   ```cpp
   void getValue() const;              // OK - member function qualifier
   int operator[](size_t i) const;     // OK - const member function
   ```

3. **Const iterator types (standard library convention):**

   ```cpp
   std::vector<int>::const_iterator it;  // OK - STL convention
   ```

**WHY East const?**

- **Consistency**: Type qualifiers read left-to-right: `int const*` = "pointer to const
  int"
- **Clarity**: `T const&` clearly shows "const reference to T"
- **No Ambiguity**: With templates, `T const` works uniformly regardless of what T is
- **This Project's Standard**: All existing code in ga/ and ga_prdxpr/ follows this
  convention

**IMPORTANT FOR CODE GENERATION:**

When you generate new C++ code (functions, classes, templates), you MUST:

- Use east const for ALL function parameters taking references: `Type const&`
- Use east const for ALL function parameters taking pointers: `Type const*`
- Use east const for ALL local const variables: `auto const`, `size_t const`, etc.
- Use east const for ALL return types: `std::string const&`, `Type const`, etc.

**This is NOT optional** - all code must follow this convention for consistency with the
existing codebase.

### Optional out-parameters: the `T* = nullptr` pattern

Several functions report an EXTRA diagnostic through a trailing pointer that defaults to
`nullptr` -- `minnorm_solve(A, b, m, rank_out)` and `kkt_solve` (the rank). The pointer
is not an oversight and not an owning pointer; it is this codebase's spelling of
**"compute this only if the caller asks"**, and the distinction is why a plain return
struct does not replace it: a diagnostic that costs its own decomposition must not be
charged to a caller who wants only the solution.

What such a pointer IS, and the reason the usual pointer hazards do not apply here:

- **non-owning** -- the callee never frees, stores or copies it;
- **write-only, single assignment** -- it is an output slot, never read;
- **valid only for the duration of the call** -- nothing outlives the frame, so there is
  no lifetime question;
- **never subject to arithmetic or indexing** -- so no overrun class exists.

The one hazard that remains is dereferencing null, so the rule is mechanical:

```cpp
if (cond_out) *cond_out = ...;      // ALWAYS guard; never dereference unconditionally
```

When ADDING one: give it a default of `nullptr`, put it last, name it `*_out`, guard every
dereference, and say in the function's comment what it reports and when it is worth asking
for. When CALLING one: pass `nullptr` (or omit it) unless the value is used -- passing a
pointer to a variable that is then ignored silently buys the computation.

**A reference-taking overload is safer and equally fast**, and is the better choice for a
NEW family of functions (a reference cannot be null, and the laziness is preserved by
having two overloads rather than one nullable parameter). It is deliberately not used for
the functions above: they were written to one convention and a second idiom for the same
job beside it costs more clarity than the null check does. Change them together or not at
all.

### Windows/MSVC identifier traps (`near`, `far`, ...)

**Never name a variable `near` or `far`.** `<windows.h>` defines both as EMPTY macros ---
the legacy 16-bit memory-model keywords --- and on MSVC it arrives through doctest's
implementation section, so `auto near = big;` preprocesses to `auto = big;`. The compiler
reports `C2513: no variable declared before "="` followed by a cascade of syntax errors
pointing at the *following* lines, so the declaration the error names is not the one that
is wrong: the NAME is. Use `nearby`, or `is_near` for a comparison helper.

This has bitten twice. First at the `is_near` lambda in `ga_appl3dp_mechanics_test.hpp`,
which carries the warning in a comment; then again in the two `is_close` cases in
`ga_ega{2,3}d_test.hpp`, written later without it. The second time is the instructive
one --- it broke `ga_ega_test` and NOTHING else, so the tree looked healthy on a
Clang-only run and the failure waited for a Windows build to surface it.

The same applies to the other identifiers the Windows headers claim: `small`
(`rpcndr.h`), `interface` (`basetyps.h`), `ERROR` (`wingdi.h`), `IN`/`OUT` (`windef.h`),
the calling conventions `pascal` and `cdecl` with their upper-case forms (`minwindef.h`:
a lambda named `pascal` becomes `auto const __stdcall = ...`), and `min`/`max` unless
`NOMINMAX` is defined. One grep before naming costs less than a
Windows-only build failure that somebody else finds:

```bash
grep -rnE '\b(auto|value_t|double|int)( const)? +(near|far|small)\b' --include=*.hpp .
```

### Function-body style for ops_products

In `ga/<family>/*_ops_products.hpp`, primitive product functions follow a uniform
canonical form (enforced project-wide; produced by
`ga_prdxpr --output=code`):

- **Flat-constructor returns** use temp-vars:

  ```cpp
  ctype const c0 = ...;
  ctype const c1 = ...;
  return Type<ctype>(c0, c1, ...);
  ```

  Applies to `MVec`, `MVec_E`, `MVec_U`, `Vec`, `BiVec`, `TriVec`, `Plane`,
  `Line`, etc. Single-value (`Scalar`, `PScalar`) returns stay inline.
  Composite returns (`MVec_E(Scalar(...), BiVec(...))`) keep nested
  sub-constructors.

- **Zero-result functions** use the `[[maybe_unused]]` form with
  anonymous parameters and `return Type<ctype>(0.0);` (paren-init, not
  `{0.0}` brace-init).

- **Strong-typed `Scalar`/`PScalar` operands** must be wrapped with
  `ctype(...)` when used in coefficient arithmetic, e.g.
  `ctype const c0 = ctype(s) * M.c0;`. Without the wrap the strong type
  doesn't implicitly convert to `ctype`.

- **Semantic delegations are intentional**: ~32 functions across the
  four algebras delegate to other primitives (e.g.
  `gpr(v,v) = MVec_E(dot(v,v), wdg(v,v))`). These encode GA identities
  and are kept by design — codegen emits the expanded form there, so a
  re-validation will report ~32 mismatches as expected, not as bugs.

### Dependencies

Required: fmt library (header-only)
Optional: doctest (testing), Lua + sol2 (scripting), readline
(for enhanced interactive scripting experience)

Install on macOS: `brew install fmt doctest lua readline`

### Windows Dependency Management (vcpkg + System Lua)

**Critical Windows Build Requirements:**

The Windows build uses a hybrid approach: vcpkg for most dependencies + direct system Lua
static linking. This avoids ABI compatibility issues between MSVC and different Lua
implementations.

**Build Command Sequence** (PowerShell — the default Windows shell; in Git Bash use the
POSIX equivalents `rm -rf build && mkdir build && cd build`):

```powershell
cd <your checkout root>
Remove-Item -Recurse -Force build -ErrorAction SilentlyContinue
mkdir build; cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE=C:/vcpkg/scripts/buildsystems/vcpkg.cmake
cmake --build . --target ga_lua --config Debug
```

**Expected Success Indicators:**

- ✅ `"Using system-installed Lua with static linking (no vcpkg)"`
- ✅ `"✓ Found static system lua: headers at C:/Users/[USERNAME]/AppData/Local/Programs/Lua/include, lib at C:/Users/[USERNAME]/AppData/Local/Programs/Lua/lib/lua54.lib"`
- ✅ `"ga_lua: Using sol2 headers from ...vcpkg_installed/x64-windows/include"`
- ✅ `"ga_lua: Include order: Lua (...) then sol2 (...)"`
- ✅ Final: `"ga_lua.vcxproj -> ...ga_lua.exe"` (NO DLL copying message)

**Troubleshooting Windows Build Issues:**

1. **CMake Variable Issues**: Check `ga_lua: DEBUG - LUA_INCLUDE_DIR=` and
   `LUA_LIBRARIES=` are populated
2. **Include Order Problems**: Lua headers MUST come before sol2 in
   `target_include_directories`
3. **Static Linking Verification**: Should link to `lua54.lib`, NOT `lua54.dll`
4. **vcpkg Integration**: Ensure `CMAKE_TOOLCHAIN_FILE` points to vcpkg toolchain

**Key Architecture Files:**

- `cmake/vcpkg_dependencies.cmake` - System Lua detection + vcpkg integration
- `ga_lua/CMakeLists.txt` - Include ordering + static linking (no DLL copying)
- `vcpkg.json` - Dependencies without Lua (fmt, doctest, sol2 only)

**Prerequisites:**

- vcpkg installed at `C:/vcpkg/`
- System Lua 5.4+ installed at `C:/Users/[USERNAME]/AppData/Local/Programs/Lua/`
- MSVC compiler (Visual Studio 2022 recommended)

### Development Notes

- Compiler definitions: `-D_HD_GA_EXTENDED_TEST_DIV_BY_ZERO` (extended testing),
  `-D_HD_GA_HAVE_READLINE`(readline support)
- The library supports switching between debug/release builds via CMAKE_BUILD_TYPE
- MSVC uses `/bigobj` flag due to template instantiation complexity
- Additional compiler definitions start with `_HD_GA_` in order to be consistent
  with already existing definitions
- Use the existing cmake infrastructure as much as possible to test changes

**LINK the `ga` target; never copy one of its compile definitions (2026-09-12).** The
development safety gates (`_HD_GA_EXTENDED_TEST_DIV_BY_ZERO`,
`_HD_GA_EXTENDED_TEST_BLADE_TARGET`) are INTERFACE definitions on the `ga` INTERFACE
library, so `target_link_libraries(<target> PRIVATE ga)` is what delivers them — with the
include path and anything added later. A target that instead adds
`${GA_PROJECT_ROOT}` to its include path by hand and hard-codes one `-D` gets exactly the
gates that existed the day someone typed them. That is how the Python extension came to
have the division guard (copied) and not the blade-target guard (added later, never
copied): `project_onto(point, non_blade)` returned a plausible wrong answer through the
bindings while throwing in C++, for months. `ga_lua` links the target and
always had both. The check is one line per target:

```bash
ninja -t commands <target> | grep -m1 -- "-c " | tr ' ' '\n' | grep HD_GA
```

## GA Product Expression Generator (ga_prdxpr/)

The `ga_prdxpr/` directory contains a sophisticated **code generator** that produces
optimized C++ expressions for geometric algebra operations. It supports four complete
algebras: EGA2D, EGA3D, PGA2DP, and PGA3DP, plus STA4D (G(1,3,0), algebra name
`sta4ds`). STA4D's `.cases` are populated for `dot, gpr, wdg, l/r contraction,
rwdg, cmt, twdg1, rtwdg1` (374 signatures, all pasted into the library); `rdot, rcmt,
rgpr` remain empty by design (the regressive products are fleshed out for PGA).

**Transwedge products (`twdg1` / `rtwdg1`, `gpr (alternative)` / `rgpr (alternative)`)
are provided for ALL SEVEN algebras.** `gpr (alternative)` is Lengyel's decomposition
`a ⟑ b = Σₖ (-1)^[k(k-1)/2] (a ⨉ₖ b)` evaluated from wedge, complement and dual alone
(no geometric product anywhere in the derivation), and `twdg1` is its k=1 summand; the
`r`-prefixed pair is the regressive counterpart. The sum reproduces the algebra's own
`gpr` / `rgpr` basis product table cell for cell in every algebra, including the two
CGA algebras whose null-pair metric is NOT orthogonal — there the individual summands
stay single-term while their sum collapses onto shared basis elements, which is exactly
how the multi-term geometric product arises. Consequence for the generator: for cga2dc
and cga3dc these four products go through the **multi-term** path
(`uses_mt_basis_table` / `get_mt_basis_table_for_product`), because the single-term
`prd_table` can only concatenate the summand strings and the single-term extractor then
mangles the coefficient expressions (silently — it produced no validator warning).

### C++ Code Generation (`--output=code`)

`ga_prdxpr --output=code` emits ready-to-paste C++ implementations for primitive
products in the canonical form documented under "Function-body style for
ops_products" above. Source files `ga/<family>/*_ops_products.hpp` are ~95% char-identical
with this output post-`clang-format`; the remaining ~5% are intentional semantic
delegations.

- Module: `ga_prdxpr/src_prdxpr/codegen/` (`ga_codegen_types.{hpp,cpp}`,
  `ga_codegen_emitter.{hpp,cpp}`).
- Validation pipeline: `ga_prdxpr/src_prdxpr/codegen/tools/`
  (`diff_codegen.py`, `inline_to_tempvars.py`, `expand_delegations.py`).
- Default output (`ga_prdxpr` with no args) is a stable reference (currently 58088
  lines, see the README's "Verification" section) — `code` is opt-in only.
- See `ga_prdxpr/README.md` for usage, the invocation matrix, and the
  "Open Codegen Work" section (sandwich product codegen, STA4D rollout).

### Codegen gotchas: non-primitive products and hand-coded duals

- **Expansions are non-primitive**: `l_expand`/`r_expand` have no entry in the
  emitter's `product_to_cpp_function` map, so `--output=code` skips them (logs
  `// SKIP ... non-primitive product 'l_expand'`) even though their `.cases`
  exist for `coeffs`/`tables`. Implement them in the library as thin wrappers
  over dual+wedge: `l_expand(a,b) = wdg(l_dual(a), b)`,
  `r_expand(a,b) = wdg(a, r_dual(b))`.
- **Duals are complement∘metric** (`dual(a) = cmpl(G·a)`; degenerate PGA splits into
  bulk/weight variants). Hand-transcribing the complement/dual tables from
  `ga_prdxpr_rule_generator_test` output is error-prone — a flipped-sign bivector dual in
  sta4ds made the contraction identity `a << b == rwdg(l_dual(a), b)` fail *only* at grade
  2 (the rule generator was correct; the hand copy wasn't). Guard every algebra with a
  **transcription gate** test: `dual(e) == nrm_sq(e) * cmpl(e)` per unit basis blade
  (bulk/weight and l/r variants for PGA). The contraction is the metric interior product
  (`= dot` on equal grades); the `rwdg(dual)` form is exact at every grade only when the
  dual is correct. **`--output=code` now emits the complements and duals**
  (`l_cmpl`/`r_cmpl`/`cmpl`, `l_dual`/`r_dual`/`dual`, PGA `bulk`/`weight`; graded inputs
  as flat forms, aggregates `mv`/`mv_e`/`mv_u` as grade-wise delegations) — so they can be
  regenerated and spliced into `*_ops_basics.hpp` (see
  `utilities/splice_generated_code.py` below) instead of hand-transcribed. The
  transcription gate stays valuable as a guard.

### Key Components

**Configuration System:**

- `ga_prdxpr_*.hpp`: User defined information on algebra, rules and coefficients
- `ga_prdxpr_*_config.cpp`: Algebra-specific configurations defining basis, coefficients,
  and product rules to be used for product generation
- **AlgebraConfig**: Complete algebra specification (basis elements, complement rules,
  etc.)
- **ProductDefinition**: Configures product types (geometric, wedge, contraction,
  sandwich, etc.)
- **ProductCase**: Individual expression cases with specific coefficient combinations

**Generation Engine:**

- `generator/ga_prdxpr_generator.cpp`: Main generation logic with algebra-specific
  handlers
- **Dimensional dispatch**: 2D, 3D, 4D specialized implementations
- **Product-specific handlers**: Each ProductType gets specialized mathematical treatment

### Critical Mathematical Patterns

**Complement Transformations for regressive products:**

- for odd dimensinal algebras ega3d, pga2dp: `cmpl(operation(cmpl(A), cmpl(B)))`
- for even dimensinal algebras ega2d, pga3dp, sta4ds: `l_cmpl(operation(r_cmpl(A), r_cmpl(B)))`

**Coefficient Usage Patterns:**

```cpp
A/B                   // Pure multivector × multivector operations
A_even/B_even         // Even part operations (rotors)
R_even/R_rev_even     // Rotor operations (EGA)
R_odd/R_rrev_odd      // Motor operations (PGA)
svps/svps             // Symmetric scalar/vector/pseudoscalar
svps1/svps2           // Asymmetric patterns (e.g., v1.x*v2.y)
```

**Sandwich Products (Two-Step Pattern):**

1. `rotor/motor * object → intermediate_result` (with parentheses via
   `brace_switch::use_braces`)
2. `intermediate_result * rev/rrev(rotor/motor) → final_result`

**Section ordering inside `.cases` blocks:**

Single-grade entries are grouped by section comments in this order, top-down:

- 4D algebras (pga3dp, sta4d): `// mv` → `// mv_e` → `// mv_u` → `// ps`
  → `// trivec` → `// bivec` → `// vec` → `// s`
- 3D algebras (ega3d, pga2dp): same order, no `// trivec` section
- 2D algebra (ega2d): no `// mv_u` and no `// trivec` (those filters
  don't exist in `filter_2d`)

Used uniformly across `gpr`, `wdg`, `rgpr`, `rwdg`, `cmt`, `dot`, etc.

### Algebra-Specific Behaviors

**EGA2D/EGA3D (Euclidean):**

- Standard complement sequences
- Rotor-based sandwich products with `rev()` operations based on geometric product `gpr()`
- Coefficient pattern: R_even/R_rev_even

**PGA2DP/PGA3DP (Projective):**

- Regressive complement transformations
- Motor-based sandwich products with `rrev()` operations based on regressive geometric
  product `rgpr()`

**Success Criteria:**

- Character-perfect match with reference implementation
- All product types working (geometric, wedge, contraction, sandwich, etc.)
- Mathematical accuracy verified against known GA identities

### Common Pitfalls

1. **Coefficient Mismatches**: Each ProductType needs algebra-specific coefficient
   analysis
2. **Operator Precedence**: Always parenthesize left/right contractions (`<<`, `>>`) in GA
   expressions
3. **Output Format**: Case descriptions must match mathematical reality exactly

### Working with ga_prdxpr configs

A small set of conventions and tools makes editing `ga_prdxpr_<algebra>_config.cpp`
predictable.

#### `case_name` format

Both forms are accepted by the parser, the codegen, and the validator:

- Infix:      `"X * Y -> Z"`, `"X ^ Y -> Z"`, `"X << Y -> Z"`, `"X >> Y -> Z"`
- Functional: `"gpr(X,Y) -> Z"`, `"wdg(X,Y) -> Z"`, `"dot(X,Y) -> Z"`, …

The functional form is the standardised style across the configs. The codegen reads
only the result token after `->`; the actual C++ function name comes from
`ProductConfig.product_name`, never from `case_name`. So `case_name` is purely a
descriptive label — it can be reformatted freely.

#### Typed-zero convention (`-> 0` vs `-> 0 ps`)

When a case is identically zero, only two result-side forms are allowed:

- **Bare `-> 0`** — scalar zero (codegen emits `Scalar*<ctype>(0.0)`). This is the
  default for any zero result.
- **`-> 0 ps`** — pseudoscalar zero (codegen emits `PScalar*<ctype>(0.0)`). Use this
  only when the natural return type would be pseudoscalar.

Other typed forms (`-> 0 s`, `-> 0 vec`, `-> 0 bivec`, …) are NOT used:

- `-> 0 s` is redundant with bare `-> 0`.
- `-> 0 vec`/`-> 0 bivec`/etc. break the convention.

Validator check G enforces this (see below).

#### Validator: checks A–H

Every `ga_prdxpr` run validates each declared `OutputCase` and emits warnings to
stderr (with an end-of-run summary). Implementation lives in
[ga_prdxpr_generator.cpp](ga_prdxpr/src_prdxpr/generator/ga_prdxpr_generator.cpp)
inside `validate_case`.

| Check | Catches                                                                                                                                        |
| ----- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| **A** | `case_name` LHS/RHS token does not match `left_filter_name`/`right_filter_name`                                                                |
| **B** | Result token after `->` is not a known filter for this algebra                                                                                 |
| **C** | Computed non-zero components fall outside the declared result type's basis support (suggests the minimal sufficient type)                      |
| **D** | Functional `case_name` function name does not match `ProductConfig.product_name` (e.g. a `gpr(...)` entry sitting inside a `wdg` config)       |
| **E** | Declared a non-zero result type but the actual computation is identically zero (suggests `-> 0` or `-> 0 ps`)                                  |
| **F** | Coefficient with `_even`/`_odd` suffix paired with a filter other than `mv_e`/`mv_u` (parity mismatch — typically silently produces all zeros) |
| **G** | Typed-zero uses anything other than `ps` (e.g. `-> 0 s` or `-> 0 vec`)                                                                         |
| **H** | Declared-zero case (`-> 0` / `-> 0 ps`) whose computation is non-zero (converse of E; typical for transplants from a degenerate algebra)       |

Warnings are non-fatal — generation continues so a single run surfaces every issue.

#### Workflow for adding new product entries

The proven recipe (used to expand wdg, rwdg, dot, rdot, cmt across algebras):

1. **Find the matching `gpr` block** for the same algebra. `gpr` is the canonical
   complete enumeration of `(LHS, RHS)` pair combinations — it covers every grade
   pair that has a meaning in the algebra.
2. **Copy** the relevant section (typically the single-grade lines under
   `// ps` / `// trivec` / `// bivec` / `// vec` / `// s`) into the target
   product's block.
3. **Rename** `gpr(` to the target product (`wdg(`, `cmt(`, `rwdg(`, …).
   Initial result types come from `gpr` and will mostly be wrong — the validator
   will fix them.
4. **Run `ga_prdxpr` for the algebra**. Validator check E lists every entry whose
   computation is identically zero, and check C lists every entry whose declared
   type is too narrow.
5. **Apply suggested fixes**. Zero results → `-> 0` (or `-> 0 ps` if the suggested
   type is pseudoscalar). Tighten over-wide types (e.g. `mv_e` → `bivec`) when
   only one grade survives — `cmt` typically picks the antisymmetric grade out of
   `gpr`'s wider result.
6. **Re-run** until clean. Most products converge in 1–2 iterations.

Single-grade × single-grade pair completeness is the standard scope; only
`gpr`/`wdg` carry the `// mv_e` and `// mv_u` cross-grade sections.

#### Discovering non-zero entries (the "tight scalar" scan)

Use this technique when you don't know which `(LHS, RHS)` pairs have non-zero
results — typical for `l_*_expand` / `r_*_expand` (PGA expansions) and similar
products where most grade combinations yield zero.

Trick: declare every candidate pair with the **narrowest non-zero type**
(`-> s`). Then for each entry the validator emits exactly one of two
warnings, which together give you the full picture:

- **Check E** fires when the computation is identically zero — you can drop
  the entry (or keep as `-> 0` / `-> 0 ps` if you want completeness).
- **Check C** fires when the result has components outside `s`'s mask, and
  its `suggested minimal result type: 'X'` line tells you the right type
  to declare.

Why `-> s` and not `-> mv`: with `-> mv` everything fits, so check C never
fires — you'd see only the zeros, not the suggested types. The narrowest
non-zero type forces check C to suggest the minimal sufficient type for
every non-zero entry.

Recipe:

1. **Fill the empty (or partial) block** with all single-grade pairs declared
   as `-> s`, using the standard coefficient pattern (`svBps1`/`svBps2` for
   same-grade pairs, `svBps`/`svBps` for cross-grade — substitute
   `svBtps`/`svBtps1`/`svBtps2` for 4D algebras).
2. **Run `ga_prdxpr --algebra=<a> --product=<p>`** and collect:
   - `grep "identically zero"` → the zero entries (drop or mark `-> 0`).
   - `grep "suggested minimal"` → the non-zero entries with their proper
     result types.
3. **Filter** the non-zero set by the result-type criterion you care about
   (e.g. for expansions: keep only `vec`/`bivec`/`trivec` results — drop
   entries that produce `s` or `ps`, which carry less geometric meaning).
4. **Replace the scan block** with the filtered list, with proper section
   labels (`// ps`, `// trivec`, `// bivec`, `// vec`, `// s`).

This was the workflow used to populate all PGA bulk/weight expansions and
ega3d / sta4d `l_expand` / `r_expand`. Typically converges in one
scan + one finalisation edit per block.

#### Algebra-specific completeness scope

Not every product is meaningful in every algebra. Convention:

- **`gpr`, `wdg`, `dot`, `cmt`** — defined for every algebra; complete coverage
  expected (`mv,mv` plus all relevant pair combinations).
- **`rgpr`, `rwdg`, `rdot`, `rcmt`** — regressive products are most useful in PGA
  (where the dual structure carries the projective geometry). They appear in
  other algebras too (e.g. `rwdg` is used in EGA applications), but the more
  complete coverage of `rgpr`, `rdot`, and `rcmt` is added to PGA only.
- **`cmt` scope**: just `cmt(mv, mv)` plus all single-grade × single-grade pairs
  (no `mv_e`/`mv_u` cross-grade entries). Deliberate scope decision.

#### Validation utilities

Audit scripts complementing the in-process validator live in
[ga_prdxpr/src_prdxpr/algebras/validation_utilities/](ga_prdxpr/src_prdxpr/algebras/validation_utilities/):

- `pair_coverage.sh` — pair-count matrix per (algebra, product).
- `compare_products.sh <p1> <p2> <alg>` — diff two products' pair sets within one
  algebra.
- `compare_algebras.sh <product>` — diff one product's pair sets across same-dim
  algebras.
- `library_coverage.py` — compare what `ga_prdxpr --output=code` emits against
  what's in the library headers: `ga/<family>/ga_<algebra>_ops_products.hpp` **plus**
  `ga_<algebra>_ops_basics.hpp` (where the generated complements/duals are
  spliced). Reports which generated functions
  still need to be copy-pasted into the library; supports `--show-code` for
  paste-ready blocks and `--diff` for body comparison after clang-format
  normalisation. Uses `--algebra=ALGEBRAS` (comma-separated, mirrors
  `ga_prdxpr`'s CLI).

The validator finds **wrong** declarations; these scripts find **missing** ones.

A companion tool that *applies* generator output (rather than only reporting mismatches)
lives in [ga_prdxpr/src_prdxpr/utilities/](ga_prdxpr/src_prdxpr/utilities/):

- `splice_generated_code.py` — regenerate selected products via
  `ga_prdxpr --output=code`, clang-format them, and splice the matching function blocks
  into a library header **by signature** (comments, namespaces, hand-written delegations
  and unrelated products are left intact). Used to keep `dot` / contractions
  (`*_ops_products.hpp`) and the complements / duals (`*_ops_basics.hpp`) in sync.

**clang-format gotcha (bit us once):** clang-format finds the project style (the repo-root
`.clang-format`) by searching **upward from the input file's directory**. A temp file
under `/tmp/` is not under the repo, so clang-format silently falls back to LLVM defaults
(2-space indent, `Type const &name`) and the output will not match the library. Always
clang-format files **inside the repo tree** — the splicer writes its temp file into the
repo for exactly this reason.

### Key Files for Modifications in ga_prdxpr subfolder

Source tree is split by role under `ga_prdxpr/src_prdxpr/`:

- `generator/ga_prdxpr_generator.cpp`: core generation logic and product-specific handlers
- `algebras/ga_prdxpr_<alg>_config.cpp`: per-algebra `ProductConfig` builders — the
  primary user-editable surface for adding products or tweaking coefficient patterns
- `algebras/ga_prdxpr_<alg>.{hpp,cpp}`: per-algebra basis, coefficient strings, and
  rule-set instantiation at static-init time
- `rules/ga_prdxpr_rule_generator.cpp`: rule-generation engine (basis multiplication,
  metric / dual / complement rule generation) — shared across algebras
- `core/ga_prdxpr_common.{hpp,cpp}`: foundational types and table operations
- `codegen/ga_codegen_*.{hpp,cpp}`: `--output=code` C++ emitter

**CMakeLists ordering constraint**: in `SOURCES`, every
`algebras/ga_prdxpr_<alg>_config.cpp` must be listed *before* the matching
`algebras/ga_prdxpr_<alg>.cpp`. The `*.cpp` TU's static initializer calls
`get_<alg>_algebra_config()` (defined in the `_config.cpp` TU), which reads
namespace-scope `const` globals that have internal linkage — one copy per TU. Listing the
config TU first preserves the dynamic-init order the layout relies on.

**Important**: The ga_prdxpr system is a **complete, production-ready geometric algebra
code generator** that produces mathematically accurate, optimized C++ expressions for all
supported algebras.

### Static Initialization Order Safety in ga_prdxpr

Generating complement/dual rules at static-init time caused a static-init-order
fiasco (segfaults). Root causes: inter-dependent static string constants, and
`const` rule tables initialized from `extern` rules not yet constructed.

Safety patterns (keep these when adding rules):

1. **Constants as inline functions**, not static variables:

   ```cpp
   // UNSAFE: static const std::string one_str{"1"s};
   inline const std::string& one_str() { static const std::string s{"1"s}; return s; }
   ```

2. **Staged init**: generate all rules in one pass (`generate_algebra_rules(config)`),
   then assign to the individual `const` tables — no cross-references during init.
3. **No extern references in `const` initializers**: give derived (dual) rule tables
   explicit literal values, not `= some_extern_rules`.

## Python wrapper (ga_py / ga_bindgen)

`ga_bindgen/` scans `ga/*.hpp` with libclang into `manifest.json`; `ga_py/` turns that
into a nanobind extension (`_ga_py`) exposing submodules `ega` / `pga` / `cga` / `sta`
plus the top-level `hd::ga` free functions.

**Two venvs — never conflate:** `ga_bindgen/.venv` (scan/emit, needs `libclang`) vs
`ga_py/.venv` (build + tests, needs `pytest hypothesis numpy nanobind`).

**CREATE A VENV FROM THE UNVERSIONED INTERPRETER PATH, NOT FROM A BARE `python3`
(2026-09-12).** On macOS/Homebrew, `/opt/homebrew/bin/python3.14` points into the
*versioned* Cellar (`.../Cellar/python@3.14/3.14.7/...`), and so does `sys.base_prefix`
when the invoking interpreter is ITSELF a venv. Whatever path `venv` records lands in
`pyvenv.cfg`'s `home =` and in the `bin/python3.X` symlink — so a venv created that way
dies at the next patch bump, with its interpreter symlink pointing at a Cellar directory
Homebrew has deleted. The failure reads as a shell bug rather than a stale venv:

```text
zsh: .../.venv/bin/py.test: bad interpreter: .../.venv/bin/python3.14: no such file or directory
```

Two compounding causes, and the second is the one that surprises you: the `bin/` symlink
is versioned while `/opt/homebrew/opt/python@3.14/bin/python3.14` is the stable one
Homebrew repoints on upgrade; and **a bare `python3` resolves through `PATH`, which may be
an ACTIVE VENV** — creating a venv from another venv resolves `home` to the Cellar path
even when that parent venv's own `home` is the durable one. `pyvenv.cfg` records the
creating `command` verbatim, so which interpreter built a venv is always recoverable.

```bash
/opt/homebrew/opt/python@3.14/bin/python3.14 -m venv <path>/.venv    # NOT `python3.14`
grep '^home' <path>/.venv/pyvenv.cfg    # anything under Cellar/ will break on an upgrade
```

**Regeneration chain** (after changing the C++ API; steps 2 and 5 need CMake configured
with `-D_GA_BUILD_PYTHON=ON`):

```bash
ga_bindgen/.venv/bin/python ga_bindgen/src/scan.py            # -> manifest.json
ga_bindgen/.venv/bin/python ga_bindgen/src/emit_nanobind.py   # -> ga_py/src/generated/*.cpp
cmake --build build --target _ga_py                           # rebuild the extension
PYTHONPATH=build/ga_py:ga_py/python ga_py/.venv/bin/python ga_bindgen/src/emit_stubs.py  # -> *.pyi
cmake --build build --target regenerate_python_test_data      # -> cross-check JSON
PYTHONPATH=build/ga_py:ga_py/python ga_py/.venv/bin/python -m pytest ga_py/tests/
```

**Hand-sync surface.** The generated layer (`register_all.cpp`, `bindings_*.cpp`) is
automatic, but adding a new algebra / type / function requires manual edits to these
NON-generated files — each one surfaced as a test failure when missed:

- `ga_py/src/module.cpp` — create the submodule and pass it to `register_all`
- `ga_py/python/ga_py/__init__.py` — import/forward the submodule and update `__all__`
- `ga_bindgen/src/emit_stubs.py` — add `<submod>.pyi` to `STUB_FILES`
- `ga_test/python_utilities/export_python_cases.cpp` — representative cross-check cases
- `ga_py/tests/conftest.py` — `FIELD_ORDER` for new struct-shaped types
- `ga_py/tests/test_cross_check.py` — `_TYPE_LOCATIONS` submodule scan loop
- `ga_py/tests/test_constants.py` — `EXPECTED` table **and** the total-count assertion
- `ga_py/tests/test_{coverage,scalars,grade_lookup}.py` — per-type parametrize lists
- `ga_py/tests/test_stubs.py` — `STUBS` dict and the `__format__` parametrize

Helpers used only by the C++ ops (not public API) belong in `hd::ga::detail`, which
`scan.py` excludes from the binding — see the STA rotor section below.

**Eight files are HAND-written and the generator never touches them** (`ga_py/src/`):
`bindings_rk4_step.cpp` (templated on `VecType`), `bindings_mechanics.cpp` (the `inertia*`
struct shapes; `screw_axis3dp`, whose `pitch()` member makes it no pure-data struct; and
`get_mesh_inertia` / `make_body_from_mesh`, whose `std::span` meshes become NumPy arrays
`(n, 3)` of floats and `(m, 3)` of integers -- their result records are generated),
`bindings_projections.cpp` (the fully generic `decltype(auto) f(arg1&&, arg2&&)`
templates: the projection / antiprojection families, `dist{2,3}dp`, `try_unitize`, and
`convex_distance`, whose faces are a `std::span` the generator cannot map),
`bindings_geodesics.cpp` (the `ellipsoid`, which has member functions and so is no
pure-data struct -- without it every geodesy function, all taking an `ellipsoid const&`,
was dropped silently -- and `unproject`, whose `bool*` miss flag becomes a `None` return),
`bindings_linear_maps.cpp` (the classes `linear_map3dp`, `linear_map2dp`,
`linear_map3d` and `camera3dp`, whose names `emit_nanobind.py` registers as hand-bound so
that `apply`, `inverse`, `project`, `back_project`, ... are generated, and
`grade_matrix(f, k)`, whose C++ form takes the grade as a template argument and returns
`auto`), `bindings_motion.cpp` (the motion curves, the paths and the parts with their laws
of time: class templates over the dimension with member functions, and functions that take
them), `bindings_grid_vtk.cpp` (the files for ParaView: Python has no grid fields, so they
take NumPy arrays, copy them into grid fields and call the library's own functions), and
`bindings_solver.cpp` (the dense solvers that take a matrix, for flat lists
and for two-dimensional NumPy arrays: six have an output pointer, whose value is returned
beside the solution, and the other five are on `emit_nanobind.py`'s `SKIP_FREE_FN_NAMES`,
since the C++ functions read `n * n` entries of whatever they are given and a generated
overload passed a list that is too short straight on; every size is checked there). Adding one means a declaration + call in `module.cpp` and an entry in
`ga_py/CMakeLists.txt`'s source list. **`bind_geodesics_types()` and
`bind_linear_maps_types()` run BEFORE `register_all`**: the generated constants `wgs84` /
`grs80` are converted at import and need the class registered, and the generated functions
then name the Python classes in their signatures.

**A generated function has its C++ default arguments (2026-12-24).** The scan records the
names and the defaults of an overload that has any (`param_names`, `param_defaults` in the
manifest, the default as C++ source text), and the emitter writes them as `nb::arg("tol")
= double(eps_congruent)`, so the C++ compiler evaluates them and Python reads `is_close(a,
b)`, `is_close(a, b, rel_tol=1e-9)`, `geo_to_ecef(p)`. nanobind wants every argument named
once one is: **the parameter names of such an overload are Python API**, and renaming one
in C++ breaks a caller's keyword. An overload without defaults stays positional. Not
generated: a function whose defaulted parameter is an output pointer (`minnorm_solve`'s
`rank_out`), dropped like any type that does not resolve; the solvers, `try_unitize` and
`unproject` have hand-written forms that return it. `test_default_arguments.py` audits the built
module against the manifest.

**The line between a C++ binding and a Python forwarder in `__init__.py`** — both exist
for the same reason, that a fully generic template has no signature the emitter can map —
is **whether the C++ body is a one-line composition of already-bound primitives.** If it
is (the bulk/weight contractions and expansions: `l_bulk_contract2dp(a, b)` IS
`rwdg(bulk_dual(a), b)`), the Python forwarder is strictly better: it cannot drift, and it
covers every grade pair the composed primitives accept, where a C++ binding covers only
the pairs someone enumerated. If the body carries a threshold, a guard or an
`if constexpr` dispatch, a Python wrapper can only reproduce it by copying constants — and
when it did, it drifted twice (it divided by an ideal target's weight, which the library
leaves alone below `safe_epsilon²`, and it had no blade-target guard). Those belong in
C++. Do not "finish" either half into the other; `ga_py/README.md` §6.10 states this with
the measurements.

**Binding scope.** The generator binds user type-aliases (the GA value types), free
functions, operators, constants, and **pure-data structs** — concrete (non-template)
aggregates whose members are *all* public fields (the physics PODs `pose2dp`/`pose3dp`,
`kin_state2dp`/`kin_state3dp`). Stateful classes (`static_/kinematic_/dynamic_system*`)
are NOT bound by design — reproduce their behaviour in Python from the bound primitives
(see `ga_py/tests/test_merry_go_round.py`, which reconstructs `kinematic_system2dp`). A
new pure-data struct is auto-bound by a plain regeneration and does NOT trip the hand-sync
failures above — the coverage/cross-check lists don't assert completeness, and their
float-arity ctor pattern doesn't fit a field-typed ctor (`pose2dp(vec2dp, double)`), so
cover a new struct with a dedicated test instead. Give the C++ type an fmt formatter (in
`ga/detail/fmt/`) so the generated `__str__`/`__format__` (which call `fmt::format("{}",
v)`) work.

**A pure-data struct whose field type is HAND-bound is skipped silently (2026-08-27).**
`emit_data_struct_binding` resolves every field through the type map built from the
scan's eligible types; a hand-bound type (`inertia{2,3}dp` in
`ga_py/src/bindings_mechanics.cpp`) is not among them, so `body{2,3}dp` was dropped with
no message — while the `make_*_body` builders returning it WERE bound, and failed only at
call time ("Unable to convert function return value"). The hand-bound names are injected
into the map next to the `twist` aliases in `emit_nanobind.py`; add any future hand-bound
type there too, and give the struct an fmt formatter (`__repr__`) and its field types an
`operator==` (the generated `__eq__` compares fields).

**The generator drops an overload WITHOUT A MESSAGE whenever one of its types does
not resolve -- audit the binding surface, do not assume it (2026-10-29).** One audit
(the manifest's overloads against the built module's `__nb_signature__`s) found four
classes at once: a third numeric template parameter (`V`, the screw motor
`get_motor(L, theta, dist)`, unbound for eleven months); `std::string` (the
degree/minute/second geodesy); a returned struct with a member function (`screw_axis3dp`,
which took the 3D `screw_axis` overloads with it); and generic templates without a Python
forwarder (the CGA expansions). The fifth class is worse than a drop: **bound but
uncallable** -- `to_geo_pos(geo_pos_dms)` was emitted while `geo_pos_dms` was not, and
nanobind spells a type it does not know by its C++ name in the signature, so grepping
every `__nb_signature__` for `hd::ga::` finds the class in one pass. The resolver now
knows `V` and `std::string`, `screw_axis3dp` is hand-bound and registered next to
`ellipsoid`, and the CGA expansions have forwarders.

**Adding a FIELD to an already-bound pure-data struct** (e.g. new `joint_state{2,3}dp`
members) is a hand-sync trap even though it needs no manifest/scope edits: the generated
binding emits a single *all-fields, positional, no-defaults* constructor, so the arity grows
(`joint_state2dp` went 5 -> 8 args) and **every positional call site in `ga_py/tests/`
breaks at runtime** (`incompatible function arguments`). After regenerating, grep the tests
for the struct ctor and append the new trailing args (and assert the new fields round-trip).
If you only want C++ state that should NOT widen the Python ctor, store it OUTSIDE the bound
struct — e.g. `dynamic_system`'s applied-wrench / driven-joint specs live in side
`std::unordered_map`s on the (unbound) system, not as `joint_state` fields, precisely to
avoid this churn.

**libclang version resilience.** The pip `libclang` package is pinned ≤18.x while the
system LLVM (Homebrew) may be much newer. `scan.py` does NOT require a matching dylib — it
tolerates unknown libclang `CursorKind` ids (e.g. the C++20 parenthesized aggregate-init
expression, which appears in member initialisers like `pose(origin, angle)`), skipping
them since they only occur inside bodies the scanner never collects. A newer system LLVM
is fine; do NOT hardcode a versioned `libclang` path in `clang_setup.py` (keep it
system-agnostic across macOS/Windows).

## Congruence Testing (`is_congruent`)

Two GA elements are **congruent** if they span the same subspace up to a non-zero
scalar — scalar multiples, **regardless of sign or magnitude**.

**Algorithm (unified `A = k*B`)** — all graded overloads delegate to the shared
`hd::ga::detail::coeffs_congruent<N>(a, b, rel_tol)` in `ga/ga_value_t.hpp`:

1. Component-wise zero detection (robust for degenerate PGA metrics), using an absolute
   `eps` floor independent of `rel_tol`.
2. Fix the scale factor `k` from the **largest-magnitude** component of `b` (NOT the first
   non-zero): dividing by the dominant component keeps `k` well-conditioned, so a small
   pivot's rounding is never amplified onto the dominant entries (amplification factor
   `max_component / pivot_component` is unbounded for a first-non-zero pivot).
3. Verify `a = k*b` for all components within a **relative** tolerance.
4. Scalars and top-grade pseudoscalars: any two non-zero ones are congruent (own overloads,
   not via the helper).

**Two tolerance lessons (both essential):**

- **Relative**, not absolute — scale the per-component threshold by the operands
  (`rel_tol * max(|components|, 1)`), since absolute `eps` is meaningless across magnitudes.
- **The default is `eps_congruent`, not machine `eps`.** Congruence is almost always
  asked of two *independently computed* quantities (results of wedge/dual/motor chains)
  whose difference has accumulated error far beyond a single rounding; machine `eps`
  (~1.11e-15) rejects geometrically-identical operands. Pass a tighter/looser `tolerance`
  only for a specific reason.
- **`eps_congruent` is `4.5e3 * numeric_limits<value_t>::epsilon()`, NOT a literal.** The
  factor is the error budget (~4500 roundings, i.e. 3-4 significant digits given up to
  accumulation); for `double` it evaluates to 9.99e-13, the historical `1e-12`. It must
  stay expressed in machine epsilons because `value_t` is a switch: as a literal, `1e-12`
  sits 1e5 times *below* `float`'s machine epsilon, so one ulp of rounding already exceeds
  it and `is_congruent`/`is_close` would answer "different" for every independently
  computed pair.
- **`is_close(a, b, rel_tol)` is the `k == 1` sibling** (`detail::coeffs_close`): same
  relative-tolerance machinery, but asking for the same *value* rather than the same
  subspace. Provided for the PGA graded types + motors.

### `operator==`: relative, five to ten ulps, and NOT an equivalence relation

**Every value type compares through ONE rule**, `detail::coeffs_equal` in
`ga/detail/ga_error_handling.hpp`: componentwise,

```text
equal  <=>  |a_i - b_i| < eps * max(|a|_inf, |b|_inf, 1)   for every component i
```

The twelve `operator==` bodies (`Scalar_t`, `Vec2/3/4/5_t`, `BVec6/10_t`,
`MVec2/4/8/16/32_t`) are one call each, so the rule is stated once and a type definition
does not change when the rule does. `operator!=` delegates.

Three properties a caller has to know:

- **It is relative, with a floor of 1.** `eps` is `ulp(1)`, so `eps * scale` lies between
  `ulp(scale)` and `2 * ulp(scale)`: the budget is **5 to 10 ulps of the operand**,
  constant in relative terms at every magnitude. Below unit scale the floor takes over
  and the window is the absolute `eps`, which is what it always was.
- **The scale is taken over the whole object, not per component.** A point at
  `(1e6, 0)` must not demand that its second component match to `1e-15` absolute: at that
  magnitude a computed zero carries the rounding of the coordinates it came from.
- **It is not transitive** (`a == b` and `b == c` does not give `a == c`), so it is not an
  equivalence relation: never sort, `std::unique`, or key a `std::map` on these types. For
  an exact comparison, compare components directly.

**This replaced an absolute tolerance (changed 2026-09-12), and the reason is worth
keeping.** The old rule compared every component against a fixed `5 * machine_eps`. That
is right near magnitude 1 and quietly wrong above it: the window stayed at `1.11e-15`
while one ulp grew with the operands, so from about magnitude `1e3` the comparison was
**stricter than the floating-point grid** and two values as close as doubles can be
compared unequal. At an earth radius one ulp is `9.3e-10` — nearly a million times the old
window — which made `operator==` useless exactly where coordinates are large, and was the
reason `is_close` had to be reached for wherever coordinates carry a physical scale.

The change is a strict loosening above unit scale and identical below it, so of ~76000
assertions in the suites exactly **four** moved: the four that pinned the old behaviour
("one ulp apart at 1e6 must compare unequal"), now restated as the new contract. The
contract itself is gated per algebra (`"<alg>: the comparison contract"`), asserting the
budget in ulps at magnitudes 1, 1e3, 1e6 and 6.371e6.

**Notes:**

- Use type-specific overloads with `requires`, not generic templates — same-grade
  high-order wedges are undefined (e.g. `wdg(BiVec3d, BiVec3d)` → grade 4 in 3D).
- Provided per graded type in every algebra (EGA2D/3D, PGA2DP/3DP, STA4DS), as the grade
  structure allows. `is_close` mirrors that same coverage.
- **The versor-equality test is a third, distinct question: do two versors describe the
  same transformation?** Provided in every algebra, named after that algebra's
  sandwich verb, because the transformation each covers differs: `is_same_rotation`
  (EGA2D/3D, `rotate`), `is_same_motion` (PGA2DP/3DP, `move{2,3}dp` -- a rigid
  motion, i.e. rotation *and* translation), `is_same_transform` (STA4DS,
  `transform` -- a Lorentz transformation, so boosts too). Versors **double-cover**
  the transformations — the
  sandwich is quadratic in `M`, so `M` and `-M` move every object identically while
  comparing unequal component by component (a 2π turn returns `-1`, and a versor coming
  back from a log/exp round trip, a composition chain or a frame-tree walk routinely
  arrives negated). `operator==` therefore asks about the *representation*; this asks
  about the *motion*. It is decided by ACTION — where the origin and the axis directions
  land — not by comparing coefficients up to a sign, which keeps it right for non-unit
  motors: a scaled motor leaves points where they were (`unitize` divides the `|M|²` back
  out) but stretches directions, so it is correctly reported as a different motion. The
  EGA/STA forms compare where the basis directions land; the PGA form also compares the
  origin's image, since a motion translates.

## Projections and rejections: the contract, the sign trap, and when a rejection is a blade

**The contract (one sentence): the scale of the object projected ONTO is divided out, the
scale of what is projected is kept.** So `f(a, λb) == f(a, b)` and `f(μa, b) == μ f(a, b)`
for every projection, rejection, reflection, antiprojection and inversion. The projective
expression is QUADRATIC in the target — the dual is linear in it and the meet brings it in
a second time — so the division is written out: by `nrm_sq(b)` in EGA/STA, and in PGA by
`detail::by_weight_sq(result, weight_nrm_sq(target))`, which
`_HD_GA_FAST_PROJECTION_ON_UNITIZED` removes per translation unit when a consumer knows
its targets are unit (see `ga/CMakeLists.txt`). Without it a plane straight out of a wedge
scales the projection onto it by its weight squared, silently. Every algebra has a
`"<alg>: the projection contract"` / `"projections do not depend on the target's scale"`
test case pinning both contracts, containment, idempotence and the degenerate target.

**TWO expressions, the same two in EVERY algebra, and no grade-dependent signs anywhere
(decided 2026-09-12).**

| case | expression | why this one |
| ---- | ---------- | ------------ |
| `gr(a) != gr(b)` | the orthogonal projection, named per algebra and called by `project_onto`: **`ortho_proj2dp` / `ortho_proj3dp`** (PGA), **`ortho_proj3d`** (EGA3D), **`ortho_proj4ds`** (STA) — all one expression, `rwdg(b, expansion(a, b))` over the target's squared norm, with the **weight** dual + `weight_nrm_sq` in PGA (degenerate metric) and the **metric** dual + `nrm_sq` in EGA/STA. No `ortho_proj2d`: in ega2d the only higher-grade target is the pseudoscalar, so the projection is the identity | no reversion in wedge, antiwedge or dual, hence no sign at any grade pair; no inverse, which PGA could not supply; and the faster one — the classical product materialises grades that are then discarded |
| `gr(a) == gr(b)` | `dot(a, b) / nrm_sq(b) * b` | the projection onto a blade of its own grade can only be a multiple of it, so there is no sign to get wrong either; and a dot, a division and a scaling beat a dual plus two products. Lengyel's form would serve here too, just slower |

**The alternative is the classical `(b >> a) * inv(b)`, and it does — which is why it is
not used.** Both of its operations carry a reversion: the contractions take `rev(a)` and
not `a` (the convention that makes `dot(A,A)` positive definite), and `inv(b) =
rev(b)/nrm_sq(b)`. On a blade the reversion is a scalar, so the correct classical form is

```text
P_b(a) = (-1)^(j(j-1)/2) * (b >> a) * inv(b)        j = gr(a)
```

`+1` up to grade one, `−1` at grades two and three, `+1` again at four. **A sign like that
is the thing that gets written wrong**, because nothing obvious catches it: the negated
result still lies in `b`, still satisfies both scaling contracts, and still sums with its
rejection to `a`. Only **idempotence** separates them — without the sign, projecting `b`
onto itself returns `rev(b)`. Both forms were verified against each other over every
`(j,k)` pair in ega3d and sta4ds (~370 random blade pairs per cell, agreement to
`6.6e-14`, against an outermorphism reference `P(a∧b) = P(a)∧P(b)` that uses neither
formula), and the sign was shown necessary by forcing it to `+1`, which fails in exactly
the `−1` cells.

**The projective form is also the faster one wherever the grades differ**, because the
classical expression materialises grades that are then discarded (`(t >> v) * inv(t)`
builds grades 1 and 3 to keep grade 1). Measured, `-O3`, separate binaries per
formulation, all result components consumed:

| case | classical | projective |
| ---- | --------- | ---------- |
| sta4ds vec → bivec | 8.40 ns | **2.07 ns** |
| sta4ds vec → trivec | 5.03 ns | **1.60 ns** |
| ega3d vec → bivec | 1.21–1.54 ns | 1.15–1.36 ns |
| sta4ds bivec → trivec | 1.83 ns | 1.87 ns |
| ega3d bivec → bivec (equal grades) | **0.76–0.80 ns** | 0.85–0.98 ns |

The last row is why the equal-grade case keeps its own direct expression: `dot * inv` is
three multiplies and a reciprocal, and dual + wedge + antiwedge cannot beat it — and there
is no sign to avoid there anyway.

**A target that is not a BLADE is outside the contract, and the library now SAYS so.**
`bivec4ds{1,0.5,2,0.25,3,1}` has `wdg(B,B) = 7.5`, so it spans no 2-plane and the result
is not even idempotent — there is nothing to project onto. `is_simple()` answers the
question (pga3dp and sta4ds; it is the Plücker condition), and the projections and
reflections that can be given such a target check it and **throw** under
`_HD_GA_EXTENDED_TEST_BLADE_TARGET`, on by default and droppable per target with
`ga_blade_guard(<target> OFF)`. Only 4d and up at grade 2 can violate it: in 3d, and for a
vector or hyperplane target in any dimension, simplicity is automatic and nothing is
checked. The hook is `if constexpr (requires { is_simple(b); })`, so exactly the types
that can fail are tested and adding `is_simple` for a new type extends the guard by
itself.

**It found two cases in this repository's own tests**, which is the argument for having
it: one deliberately built non-blade, and `l1 + l2` — the sum of two lines, which in 4d is
not a line (`wdg(l3,l3) == 2`). Both called `sup()`, i.e. projected the origin onto a
subspace that does not exist.

The SOURCE is free: both expressions are linear in it, so a non-simple grade-`j` source
projects as the sum of its blade parts and carries the same sign (measured:
`P(W1) + P(W2) == P(W)`).

**When `rejection = source - projection` is still a geometric object.** For a vector the
difference is exact and orthogonal, because the space splits in two. At grade ≥ 2 it
splits in THREE — `Λ²V = Λ²B ⊕ (B ∧ B⊥) ⊕ Λ²B⊥` — and the projection catches only the
first summand, so the remainder sweeps up the mixed part as well. Whether that remainder
is a blade depends on ONE thing: **is the target a hyperplane?** If the complement is
1-dimensional, `Λ²B⊥ = 0`, only two summands survive, and every element of `B ∧ n` is
simple. Measured over 2000 random cases each (`wdg(B, B) == 0` is simplicity in 4d):

| case | complement | rejection simple? |
| --- | --- | --- |
| pga3dp line → plane | 1D | always (`4e-16`) |
| sta4ds 2-plane → hyperplane | 1D | always (`7e-15`) |
| ega3d bivector → bivector | 1D (and every 3d bivector is simple) | always |
| sta4ds bivector → bivector | 2D | **never** (2000 of 2000 non-simple) |

That last row is why the grade matrix has no bivector-onto-bivector pair in a 4d algebra,
and it is a semantics decision rather than a missing cell: the alternative definition
(project onto the complement) loses the mixed part, so `proj + rej != A` there — for
`A = g13` with target `g12`, BOTH projections are zero while `A` is not. Filling those
cells needs a decision about what "rejection" should mean, like `reflect_on` with a line
target in PGA (a half-turn, not a mirror).

**What a projective rejection IS, concretely (pga3dp, line from plane):** the line through
the point where the original line pierces the plane, perpendicular to the plane —
`rwdg(reject_from(B, t), t) == rwdg(B, t)` because the projection lies in the plane and
contributes nothing to the meet, and `is_congruent(rej, r_weight_expand3dp(unitize(rwdg(B,
t)), t))`. A line IN the plane rejects to zero, one already perpendicular to itself, and a
line PARALLEL to it has no piercing point — there the rejection loses its attitude and
what is left is an ideal bivector carrying the offset.

## Inverses: `inv()` (geometric) vs `rinv()` (regressive)

Two distinct multiplicative inverses live in `*_ops_products.hpp`:

- **`inv(u)`** — inverse w.r.t. the geometric product: `u ⟑ inv(u) = inv(u) ⟑ u = 1`
  (scalar identity). Implemented (Hitzer–Sangwine 2016 formula for the multivector cases)
  for **every graded + multivector type in all five algebras**, with two metric caveats:
  the **PGA pseudoscalars are NOT invertible** (degenerate metric — intentionally
  omitted), but the **STA pseudoscalar IS** (`I_4ds² = -1`, so `inv(I_4ds) = -I_4ds`).
- **`rinv(u)`** — inverse w.r.t. the regressive geometric product `rgpr` (`⟇`):
  `u ⟇ rinv(u) = rinv(u) ⟇ u = Iₙ` (the pseudoscalar is the rgpr identity). Defined as the
  geometric inverse carried through the complement (dual) map:
  - odd-dim (pga2dp): `rinv(u) = cmpl(inv(cmpl(u)))`
  - even-dim (pga3dp): `rinv(u) = l_cmpl(inv(r_cmpl(u))) = r_cmpl(inv(l_cmpl(u)))`
    (both forms coincide)

  **`rinv()` exists for PGA2DP and PGA3DP ONLY** — `rgpr`/`⟇` is implemented only in PGA
  (regressive products are PGA-scoped by design; EGA/STA have no `rgpr`, so `rinv` there
  is neither defined nor testable). Its degeneracy is the **mirror image** of `inv()`'s:
  the **scalar has no `rinv`** (dual to the pseudoscalar having no `inv`), while the
  **pseudoscalar gains an `rinv`** (dual to the scalar's `inv`). `rinv()` is bound into
  `ga_py` (regenerate via the scan chain if its signature set changes).

### Which degeneracy guard to reach for (`detail/ga_error_handling.hpp`)

Four helpers, and picking the wrong one has twice produced a library that rejected
perfectly good geometry. The deciding question is **what degree the divisor carries and
whether the result is a ratio**, not "does this divide?":

| helper | use when | form |
| ------ | -------- | ---- |
| `check_invertible(divisor, gauge)` | the divisor is a METRIC quantity — a squared norm, a Hitzer–Sangwine determinant, a regressive square — and the result is invariant under rescaling the operand | relative: `\|divisor\| > eps * gauge`, the gauge being `coeff_sq` raised to the divisor's own degree. The negated comparison also rejects NaN |
| `check_nonzero(divisor)` | the divisor IS the object's own gauge — a Euclidean squared norm, a scalar, or a "the zero element is not an object" precondition | only zero (or an underflow) fails |
| `check_unitization(weight)` | the WEIGHT divisions: `unitize()`, and the dehomogenizing accessors (`position()`) | absolute, deliberately — no relative form separates "ideal" from "very far away", since the two differ exactly by that comparison of weight against bulk. Nor may it be lowered for an object that is small as a whole: a weight that should be zero is the rounding of the operands, which the result no longer shows (tried and refused 2026-12-25, the reasons at the function) |
| `check_normalization(magnitude)` | the divisor is DIMENSIONLESS with natural scale one — a series coefficient, a dilation factor | absolute, and appropriate: the number is already a ratio |

`detail::coeff_sq(x)` (one overload per storage template, in `detail/type_t/`) is the
metric-free gauge: the plain sum of the squared coefficients. It is **not** a norm, and
that is the point — `nrm_sq` vanishes on a null blade in a Lorentzian or conformal metric
and on an ideal one in a degenerate metric, i.e. exactly where a gauge is needed. In a
Euclidean metric the divisor and the gauge are the SAME quantity, the ratio is 1 by
construction, and the question collapses to `check_nonzero`.

The failure mode an absolute floor produces is **scale dependence**: `inv(v)` threw at
`|v| ~ 1e-9` although its inverse `7e7` is representable, so the same geometry in
millimetres instead of metres failed — while a genuinely degenerate blade at a large scale
sailed through. Each algebra gates this with `"<alg>: a small object is not a degenerate
one"` (EGA/PGA/STA/CGA).

## STA4D rotor operations (`ga_sta4ds_ops.hpp`)

STA transforms via the geometric-product rotor sandwich `X' = R ⟑ X ⟑ rev(R)` (like
ega3d, not pga3dp's regressive motors). Gotchas worth remembering:

- **Causal character & rotor branch read the geometric square, not `nrm_sq`.**
  `is_timelike`/`is_spacelike`/`is_lightlike` and the `exp` rotation-vs-boost split test
  the sign of `B² = gr0(X ⟑ X)` (the blade times itself), computed by
  `detail::sta4ds_geom_sq`. Under the exomorphism metric `nrm_sq` is the *reverse-norm*
  `⟨rev(X) X⟩₀` = the extended metric `P`, which is sign-flipped from `B²` at grades 2,3 —
  so `nrm_sq` must NOT drive causal character. (`detail::sta4ds_geom_sq` is a hand-written
  transcription of `gr0(X⟑X)`; a test pins it to the geometric product.) The `P`
  (metric) vs `B²` (geometric square) distinction is the key subtlety here.

- **Versor norm and `nrm_sq` agree on an even multivector.** `nrm_sq(MVec4ds_E)` is the
  reverse-norm, the extended metric, and equals `gr0(rev(X) ⟑ X)`: 1 on a unit rotor,
  rotation or boost (measured 2026-12-14). An older note said it gave `cos(2a)` /
  `cosh(2φ)` -- that was the blade-square metric, corrected long ago. For a NON-simple
  rotor neither is the whole norm: `rev(X) ⟑ X` then has a `g1234` part, so `sqrt` and
  renormalisation use the Study normalisation (`detail::sta4ds_nearest_rotor`).
  `sqrt(R)` is `exp(½ log(R))` (since 2026-12-22), and `log` follows the logarithm
  contract of every algebra: the exact inverse of `exp` on the ROTOR, on both sheets,
  wherever the rotor determines its generator (a far-sheet boost `-exp(f B̂)` reads
  `f B̂ + π J`, J its dual rotation plane); within 64 eps of -1 the generator of -R, and
  so on the far sheet near a null plane, where the exact one is too large for `exp` to
  come back from (2026-12-24);
  `log_shortest` (PGA / CGA: `rlog_shortest`) reads the transformation's shorter one.

- **`transform` is evaluated in light-cone coordinates (2027-01-02).** `g1234` commutes
  with the even elements and squares to -1, so a rotor is a complex 2×2 matrix `A` of its
  eight numbers, and `R ⟑ X ⟑ rev(R)` is `A V A*` for a vector or a trivector and
  `A F adj(A)` for a bivector: 42 and 60 multiplications, where the two products took 96
  and 112. That holds for any eight numbers, not only for a unit rotor, so the tests
  compare it with the two products EXACTLY, on integers. Many objects by one rotor,
  `transform(objects, R)` or into existing memory `transform(objects, R, out)`, use the
  Lorentz matrix, built once: 4×4, and for bivectors a complex 3×3, since the image of
  `I ⟑ B` is `I` times that of `B`. `transform_opt` for one object is gone, as in EGA and
  PGA. The helpers live in `hd::ga::detail` (`ga/detail/ga_versor_matrices.hpp`): that
  keeps them out of the bindgen scan **and** avoids a `hd::ga::sta::detail` namespace,
  which would shadow the `detail::safe_epsilon` etc. used unqualified inside
  `hd::ga::sta`. Bench: `ga_bench_transformations`.

- **Planned physics tier**: an STA differential-operator/electrodynamics layer (vector
  derivative ∇, Maxwell `∇F = J`, Lorentz force + proper-time rotor EOM) is planned;
  `ga/detail/ga_stencil.hpp` (FD stencil weights) is its numeric groundwork.

- **STA `get_rotor` and `get_boost` both take a POSITIVE half angle (`+theta/2`,
  `+phi/2`), while ega3d's `get_rotor` writes `-theta/2` -- and both rotors turn the same
  way.** In STA the spatial basis vectors square to -1, which supplies the flip ega3d
  writes out (`e1 -> e2` for `e12` in both). Copying ega3d's literal `-theta/2` into STA
  silently reverses the rotation. Each sign makes a positive parameter a positive-sense
  active transform (a `+theta` right-handed rotation; a boost with `gamma = cosh(phi)`).
  Called out at both function comments and in `ga_docu` ("Motion in STA"). (Corrected
  2026-11-28: this note said STA `get_rotor` negated, which it has not done since
  2026-08-16.)

## STA metric: the dependency map, and what a projective STA would change

Moved here from the documentation (2026-11-28), where it was maintainer reading. The
single root of the STA metric is the vector signature `g` (plus the basis and its
canonical order). Three branches grow from it, and the code depends on keeping them
apart:

- **Combinatorial / signature-direct** (not via the extended metric): the wedge product
  (orientation only), the complements (metric-blind), the regressive wedge, and the
  geometric product, which uses the signature directly via `g_i ⟑ g_i = g_ii`.
- **Extended-metric branch** (`G`, the wedge exomorphism seeded by `g`): `G` and the
  regressive metric `Ḡ` with `G Ḡ = det(g) Id`, from which follow the dot product and
  `nrm_sq()` (the reverse-norm), the duals `A★ = r_cmpl(G A)`, and in turn the
  contractions, the expansions, the dual round trip and the un-duals.
- **Geometric-square branch** (causal and rotor physics, not the metric): `B² =
  gr0(B ⟑ B) = σ(k) P`, from which follow the causal character (`is_timelike` & co.), the
  branch of the rotor `exp` / `sqrt`, and the transform `R ⟑ X ⟑ rev(R)`.

What moves when something changes:

- **Flipping the signature** `(-,-,-,+) ↔ (+,+,+,-)` moves the metric and the
  geometric-square branch; the causal-character labels are signature-parity invariant.
- **Adding a null direction** (a projective STA, e.g. `G(1,3,1)`, `det = 0`) changes only
  the extended-metric branch. `G Ḡ = det(g) Id` is universal and the determinant decides
  the regime: with `det = 0`, `G Ḡ = 0`, so `G` and `Ḡ` get disjoint support and the dual
  splits into the bulk dual `r_cmpl(G A)` and the weight dual `r_cmpl(Ḡ A)`, as in PGA.
  Multiplying by the pseudoscalar then reaches only the bulk dual, since it has no
  inverse; complement-after-metric still gives both. The library has no projective STA.
- **Changing the complement convention** moves the complements, the dual, the regressive
  wedge and the contractions.

## Rigid-body dynamics (`dynamic_system{2,3}dp`, `ga_pga{2,3}dp_ops_mechanics.hpp`)

**Three kinds of force element** feed the joint-space generalised force `tau` (all additive;
with none attached the gravity/bias path is byte-unchanged):

- `set_joint_spring_damper(idx, k, c, q0)` — a linear spring + damper on a joint
  *coordinate*: `tau_j += -k(q-q0) - c q̇` (torsional for revolute, linear for prismatic).
  On a SPHERICAL or CYLINDRICAL motor joint (2026-10-27) it acts on the joint's own
  coordinates of its motion from the motor it holds when attached,
  `2 rlog(rrev(M_0) ⟇ M) = Σ θ_k S_k`, `tau_k += -k θ_k - c rate_k`, with its potential
  `½ k |θ|²` counted in `potential_energy()` -- stored physics, so allowed on a passive
  joint and carried by a copy. A PLANAR or FREE joint (in 2D the free joint, the only
  motor joint) refuses it: rotation and translation do not commute there, and the same
  spring drifts in energy independently of the step (measured 9.5e-3 / 2.4e-4 over 2 s at
  every dt, against ×32 convergence on the spherical and cylindrical joints).
  Past a full turn the two differ (2026-10-28): a CYLINDRICAL joint's spring is a
  torsion spring, its `θ` continued from the last committed step (`rlog_continued`) so
  the torque keeps growing with the winding -- read off the motor alone it reversed at
  one turn while the energy stayed conserved, which the energy gate cannot see. A
  SPHERICAL joint's potential is a function of the motor, maximal at a full turn about
  any axis (the motor `-1`); wound past it the joint unwinds towards two turns.
- `set_applied_wrench(idx, fn)` — an external wrench (world frame), projected onto the
  supporting joint screws: a function of *time* `fn(t) -> bivecNdp`, or a *law*
  `law(s, t)` handed the system it acts on (see "Force functions in two forms" below).
- `add_grounded_spring(idx, anchor_b, [p0_world,] k, c)` — a *configuration-dependent*
  spring/damper tying a body-fixed point `anchor_b` to a ground anchor `p0_world` with
  anisotropic world-axis stiffness `k` + isotropic damping `c`. Its restoring wrench
  `wdg(P, F)` is recomputed from the live pose/velocity each RK4 sub-step (NOT a function of
  time). Because it acts at a physical point, ONE spring yields both a translational
  stiffness AND, via its lever arm, a tilt stiffness `k·l²` (e.g. two radial springs at
  axial `±l` give the emergent tilt stiffness). Contributes its potential to
  `potential_energy()`.

- `set_joint_torque(idx, fn)` — an *actuator*: `tau_j += fn(t)` directly on a coordinate
  joint (a motor at a joint acts equally and oppositely on parent and child, so in joint
  space it IS the generalised force — no projection); the overload taking a
  `std::vector<value_t>(t)` gives one value per screw of a motor joint. A driven joint
  ignores it. Not conservative: `∫ τ q̇ dt` is what `total_energy()` changes by (gated
  by convergence order). A feedback torque is written as a *law* `law(s, t)` (below).
  Refused on a passive joint (`joint_drive{2,3}dp::actuated == false`), and a joint
  carrying a torque cannot be made passive.

**Force functions in two forms (2026-10-27).** `set_applied_wrench` and `set_joint_torque`
(scalar and per-screw) each take a *function of time* `fn(t)` or a *law* `law(s, t)`,
which is also handed `s`, the `dynamic_system{2,3}dp const&` it acts on. The types are
public members of the system: `wrench_fn` / `wrench_law`, `torque_fn` / `torque_law`,
`torque_vec_fn` / `torque_vec_law`.

```cpp
sys.set_joint_torque(j, [j, k, c](dynamic_system3dp const& s, value_t) {
    return -k * s.joint_phi(j) - c * s.joint_omega(j);   // a PD hold, read from s
});
```

- **A law that depends on the state reads it from `s`, never through a captured
  reference.** `s` is the system being stepped: an RK4 stage, a contact layer's trial,
  and a COPY, which carries its laws along. A captured reference reads the system it
  captured wherever the law runs, so in a forecast copy it reads the original, which
  stands still while the copy runs: the copy integrates a frozen law. Measured on a
  pendulum held by a PD law, a 0.3 s forecast was 1.25 rad off (2D, 1.59 rad in 3D)
  through a captured reference and identical to the actual run as a law (gate: "a law is
  handed the system it acts on - a forecast runs true").
- **The contact layer steps the system ITSELF** for each trial of its touchdown search
  and its lift-off test, and restores it afterwards (until 2026-10-27 it stepped copies).
  So a captured-reference law is right inside one layer's search too (gate: "the search
  reads the trial's state"; on copies a stiff spring law's touchdown was 3.0e-6 s off,
  now 6.8e-9 s, RK4's own error) -- but still wrong in a copy made for a forecast. Write
  new laws as laws, and keep the time form for what depends on time alone.
- **`s` holds the stage's configuration**: `joint_phi`, `joint_rates` and, since
  2026-10-27, `joint_motor` are the RK4 stage's values inside a step. A motor joint's
  committed motor stays the step's start until the step ends (the generator accumulates on
  top of it), and until then `joint_motor()` returned it there too -- a law reading it
  integrated the configuration frozen at the step's start: a ball-joint spring drifted in
  energy by 7.4 over 2 s at dt 2 ms, against 7e-7 now.
- **Either form is called at every RK4 stage and on every trial**, so it must be a
  function of the state and the time; a law that accumulates inside its closure counts
  the trials.
- **`s` is `const`:** the read-only accessors (`get_pos_trafo`, `twist_world`,
  `point_velocity`, the relative and acceleration readers, `world_VA`, the centre-of-mass
  family, momenta and energies) are `const` since 2026-10-27, so a law reads but cannot
  change the system. A helper a law calls takes the system as `const&` too.
- **Clear with a typed empty function** (`set_joint_torque(j, torque_fn{})`); a bare `{}`
  or `nullptr` is ambiguous between the two forms.
- **Migrating a law:** `[&sys, j](value_t t) { ... sys.joint_phi(j) ... }` becomes
  `[j](dynamic_system3dp const& s, value_t t) { ... s.joint_phi(j) ... }`. A force line
  through a body's live position reads that position from `s` as
  `unitize(move3dp(O_3dp, s.get_pos_trafo(f, 0)))`, not through a model object that holds
  a reference to the system.

**Application-specific force elements via subclassing.** `dynamic_system{2,3}dp` expose a
`protected virtual extra_wrenches()` (returns `{}` in the base; the 2D twin gated by a
subclass reproducing `set_applied_wrench` and `add_grounded_spring`); `assemble_mass_bias` folds
each returned `(frame, world-wrench)` pair onto the frame's supporting joints exactly like
the grounded-spring path. A subclass overrides it to inject configuration-dependent wrenches
(e.g. a contact/penalty model) without the base knowing anything about them — the generic
base stays free of any application vocabulary.

**Joint families (2026-08-26): two families, one integrator.** `joint{2,3}dp` splits into
*coordinate joints* — `revolute`, `prismatic`, `helical` (3D) — carrying a scalar
`phi`/`omega` with `M(q) = rest ⟇ rexp(½ q S)` (exact), and *motor joints* —
`cylindrical`, `spherical`, `planar` (3D) and `free` — carrying `screws` (the body-frame
subspace, a Lie subalgebra), `rate[k]` and the relative motor `M` (the truth for that
family; `apply_joint_state` reconciles). Motor joints are integrated by the RKMK
retraction `M ← M ⟇ rexp(½B)`, `Ḃ = Ω + ½[B,Ω] + 1/12[B,[B,Ω]]` (`state_rates` /
`commit_state`), inside the ONE coupled RK4 over `dof_coords()` (`coord{frame, k}`;
`dof_joints()` still lists the frames). **`add_body` with mass IS the free joint** (6
screws in 3D, 3 in 2D) — a floating base in the coupled solve, so a chain hung on it loads
it; there is no separate free-body integrator any more (the Python mirror `systems.py`
keeps one, valid for an ISOLATED free body only). A universal joint is two revolutes plus
a massless carrier — its axes span no subalgebra, so a native type would leave its
manifold. Gates: momentum + energy of a free-floating chain (2D + 3D), 4th-order
convergence of the root pose (the planar conservation gate is BLIND to a dropped
retraction term — pose error leaves planar momentum intact — so the order gate is the one
that sees it), and motor joints vs. their composed 1-dof twins. That last gate is by
CONVERGENCE, not tolerance: at equal dt the three-revolute chain's own RK4 truncation error
is ~1e5× the spherical joint's (3.9e-7 vs 2.4e-12 under dt-halving at dt = 1e-3), so the
difference is required to fall 16× per halving. Adding a field to `joint_state` widens the
bound Python/Lua ctors (see the bindgen note).

**`assemble_mass_bias` moving-base invariant (do NOT regress).** The assembler sums each
body's inertia over **dof joints ∪ kinematically-driven joints**, projecting every
inertia-bearing body onto its *ancestor* dof joints. A driven joint is a moving base: its
body inertia loads the joints above it and its prescribed velocity feeds their Newton-Euler
bias (so a driven spinning rotor produces the clamped gyroscopic/centrifugal dynamics).
Refactoring the body list back to dof-joints-only **silently drops driven-joint inertia** →
a singular mass matrix when a driven joint carries the only inertia below a dof joint (e.g. a
motor-clamped rotor spin). Only indirectly tested (via a driven spinning rotor), so guard
it deliberately.

## Geometric Algebra Mathematical Foundations

### Core GA Conventions

- **G(p,q,r)**: p positive, q negative, r null (degenerate) basis vectors; the dimension
  is n = p + q + r (so `n` is free for the dimension, as the documentation uses it).
- **Grades**: scalar 0, vector 1, bivector 2, trivector 3, … pseudoscalar n.
- **Products**: geometric (full, carries metric), wedge `^` (antisymmetric, 0 on
  repeats), dot (symmetric, extended-metric contraction).
- Basis is 1-based (`e1,e2,…` / `g1,…`); the rule generator handles 0-based too.

### PGA motion: velocity twists are dimension-dependent (do NOT assume bivector)

The motor rate / velocity "twist" `Omega = 2 * Mdot ⟇ rrev(M)` (the `exp` generator of a
motor) has a grade that **depends on the dimension** — do not assume it is always a
bivector (a common, wrong assumption carried over from 3D):

- **pga2dp**: motors are odd-grade (`MVec2dp_U`), so `Mdot ⟇ rrev(M)` is odd → the twist
  `Omega` is a **vector** (`Vec2dp`); `rexp(Vec2dp)` builds the motor. (The kinematics
  `twist2dp` alias is a `vec2dp` for exactly this reason.)
- **pga3dp**: motors are even-grade (`MVec3dp_E`), so the twist `Omega` is a **bivector**
  (`BiVec3dp`); `rexp(BiVec3dp)` builds the motor.

(This mirrors the odd/even-dimensional split already noted for complements.)

The PGA rate-of-change of a point is `Xdot = rcmt(Omega, X)` — **argument order matters**:
`rcmt(Omega, X) = -rcmt(X, Omega)` (twist first); the sign/order differs from EGA's
`cmt(r, Omega_E)`. Moving-frame kinematic fields (see the `ga_docu` PDF, "Moving coordinate
systems"): velocity `rcmt(Omega, X)`, centripetal `rcmt(Omega, rcmt(Omega, r))`, Coriolis
`2*rcmt(Omega, v_rel)`, frame/Euler `rcmt(Omega_dot, r)`. Full derivations in the `ga_docu`
PDF (modelling-motion chapter).

### Pseudoscalar centrality: `I` commutes with everything iff the dimension is ODD

For a grade-`k` element `A_k` in `n` dimensions the pseudoscalar obeys
`I * A_k = (-1)^{k(n-1)} * A_k * I`, so **`I` is central (commutes with every multivector)
exactly when `n` is odd**; for even `n` it commutes with the even grades and anticommutes
with the odd ones. Centrality follows from the DIMENSION alone — the metric fixes `I^2`
independently, and the two vary independently:

| algebra | `n` | `I^2` | `I` central | centre |
| ------- | --- | ----- | ----------- | ------ |
| ega2d | 2 | -1 | no | scalars |
| ega3d | 3 | -1 | **yes** | `span{1, I}` ≅ ℂ |
| pga2dp | 3 | 0 | **yes** | `span{1, I}` ≅ dual numbers |
| pga3dp | 4 | 0 | no | scalars |
| sta4ds | 4 | -1 | no | scalars |
| cga2dc | 4 | -1 | no | scalars |
| cga3dc | 5 | -1 | **yes** | `span{1, I}` ≅ ℂ |

Three consequences that bite in code:

- **`cmt(X, I) == 0` identically wherever `I` is central** — the commutator with a central
  element vanishes by definition. So `cmt` cannot stand in for a product against a
  pseudoscalar in ega3d/pga2dp/cga3dc; `cmt(vec, pscalar)`, `cmt(bivec, pscalar)` and
  `cmt(pscalar, pscalar)` are all zero there.
- **A unit central versor generates no motion**: `E * X * rev(E) = X * E * rev(E) = X`.
  That is why `exp(PScalar3d)` (ega3d) is NOT a rotor despite having unit magnitude — it
  acts by left multiplication (a duality rotation), not by the sandwich. Contrast
  `exp(PScalar2d)`
  (ega2d), where the pseudoscalar is the bivector and the result IS a rotor.
- **Left multiplication by `I` is the dual of the REVERSE**, not the dual:
  `I * X == l_dual(rev(X))` (verified across grades; in EGA the dual and the complement
  coincide, so `I * X == cmpl(rev(X))` there). The reversion sign is easy to drop — it
  flips at grades 2 and 3.

Reader-facing statement with the derivation and the per-algebra table: the "Central
element" and "Duality rotation" entries in the glossary of `ga_docu.pdf`.

### Dualities: the dual or the complement -- never a product with the pseudoscalar (user, 2026-10-25)

**This library does not express a duality as a multiplication with the pseudoscalar.** The
complement is defined by the outer product (`u ^ r_cmpl(u) = I`, Lengyel), the dual as the
complement after the extended metric (`dual(u) = cmpl(G u)`). Every identification of a
grade-k quantity with a grade-(n-k) one -- a field vector and its induction bivector, a
moment vector and its plane, a cross product, a gradient turned by 90 degrees -- is
written with these, in code (`dual()`, `r_dual()`, `l_dual()`, `cmpl()`) and in the
documentation, never as `I x`, `x I` or "`B = I3 b`". That is the
literature's convention, and mixing it in obscures the library's own; it also carries a
reversion sign (`I * X == l_dual(rev(X))`, see above) that is easy to drop.

**Which of the two:** if the identification uses the METRIC -- a direction and the plane
perpendicular to it, a cross product, a Hodge star, a quarter turn of a gradient -- it is
the DUAL, also in EGA, where it happens to evaluate as the complement. A metric-free
statement (orientation, a join or a meet) uses the complement. **The test:** would the
formula still hold in an algebra whose metric is not the identity? Formulate it in STA,
where dual and complement differ in sign on half the blades (the time-space bivectors
`g_k4`): only the dual reproduces Ampere's law there (gated: `ga_sta4ds_test.hpp`, "the
magnetic part of F is the DUAL of the field vector").

**Scalar couplings use the library's scalar product** `dot` (positive definite on
bivectors), not the scalar part of a geometric product: for two EGA3D bivectors
`gr0(m * B) == -dot(m, B)`. That sign put a wrong `U = -<m B>_0` into the documentation
once (found and fixed 2026-10-25; the code had always used `dot`).

### Supported Algebra Types

**EGA2D - G(2,0,0)**: Euclidean 2D

- Basis: `{1, e1, e2, e12}`
- Metric: `{+1, +1}`
- Extended Metric: `{1, 1, 1, 1}`

**EGA3D - G(3,0,0)**: Euclidean 3D

- Basis: `{1, e1, e2, e3, e23, e31, e12, e123}`
- Metric: `{+1, +1, +1}`
- Extended Metric: `{1, 1, 1, 1, 1, 1, 1, 1}`

**PGA2DP - G(2,0,1)**: Projective 2D

- Basis: `{1, e1, e2, e3, e31, e32, e12, e321}`
- Metric: `{+1, +1, 0}`
- Extended Metric: `{1, 1, 1, 0, 0, 0, 1, 0}`

**PGA3DP - G(3,0,1)**: Projective 3D

- Basis: `{1, e1, e2, e3, e4, e41, e42, e43, e23, e31, e12, e423, e431, e412, e321, e1234}`
- Metric: `{+1, +1, +1, 0}`
- Extended Metric: `{1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0}`

**STA4D - G(1,3,0)**: Space-Time Algebra (library type `sta4ds`, `*_4ds` types)

- Basis: `{1, g1, g2, g3, g4, g14, g24, g34, g23, g31, g12, g234, g314, g124, g123, g1234}`
- Metric: `{-1, -1, -1, +1}` (space-like g1,g2,g3; time-like g4 with g4² = +1) —
  i.e. G(1,3,0): 1 positive (g4), 3 negative (g1,g2,g3)
- Extended Metric: `{1, -1, -1, -1, +1, -1, -1, -1, +1, +1, +1, +1, +1, +1, -1, -1}`
  (the wedge exomorphism `P = ∏ gᵢ`, same construction as EGA/PGA — see below)

### Extended Metric Calculation Rules

**Standard Algebras (EGA, PGA):**

- **Vectors**: Use base metric signature directly
- **Higher grades**: Product of constituent vector metrics
- **Pseudoscalar**: Determinant of metric tensor
- **Mixed signatures**: Apply conforming property G(a ∧ b) = G(a) ∧ G(b)

**Space-Time Algebra (STA4D):** NO special rules — STA follows the **Standard Algebras**
rule above. The extended metric is the wedge exomorphism `P(e_S) = ∏_{i∈S} g_i` (product
of the constituent vector metrics), seeded by the signature `{-1,-1,-1,+1}`:

- **Vectors**: g1, g2, g3 → -1; g4 → +1
- **Bivectors**: with g4 (g14, g24, g34) → -1; without g4 (g23, g31, g12) → +1
- **Trivectors**: with g4 (g234, g314, g124) → +1; without g4 (g123) → -1
- **Pseudoscalar**: determinant = -1

CRITICAL: these are the *metric exomorphism* values `P`, NOT the blade squares
`e_S ⟑ e_S` (which carry the reversion sign and are sign-flipped at grades 2,3). An
earlier `is_minkowski` override stored the blade squares in the metric slot — that was a
bug, now removed. Do NOT reintroduce "special" STA metric rules. The blade square (the
**geometric square** `B² = gr0(X⟑X)`) is a separate quantity used only for causal
character / rotors — see "STA4D rotor operations" above.

### Automatic Rule Generation System

The rule generator builds, per algebra from its `AlgebraConfig` (basis, metric
signature, canonical ordering):

- geometric-product rules via `multiply_basis_elements()` (sign = #swaps to
  canonical order),
- the extended (dot) metric for every basis blade,
- complement and dual rule tables.

Output is validated character-identical against the reference for all five
algebras. `ga_prdxpr_rule_generator_test` prints these tables — the source of
truth for the hand-coded complement/dual functions (guard them with the
transcription gate above).
