# ga_py — Python wrapper for the geometric algebra library

**Just want to use it?** Read [§1](#1-what-is-ga_py) (what it is) and
[§3](#3-quick-start--build-and-run) (build + run your first script). [§4](#4-using-the-library)
covers day-to-day usage and the gotchas worth knowing. Everything from §5 on is for
contributors and can be skipped.

## Contents

End users:

- [1. What is ga_py?](#1-what-is-ga_py) — one-paragraph overview + first example
- [2. Relationship to the C++ library](#2-relationship-to-the-c-library) — how the math stays fast
- [3. Quick start — build and run](#3-quick-start--build-and-run) — prerequisites, setup,
  hello-world, tests, API reference
- [4. Using the library](#4-using-the-library) — constants, EGA↔PGA naming differences, CGA,
  day-1 gotchas (typed scalars, `^` precedence, submodules), the solvers, smooth motions,
  pictures with ParaView

Contributors:

- [5. For contributors](#5-for-contributors) — the two venvs, layout, build modes,
  regenerating bindings, performance internals
- [6. Open items / future work](#6-open-items--future-work) — wheels, stubs, numpy
  buffer protocol, `rk4_step`, physics, and other deferred items

## 1. What is ga_py?

`ga_py` is a Python module that exposes the C++ geometric algebra library (`ga/`) to
Python. Types (`vec3d`, `bivec3d`, `mvec3d`, …), operators (`+`, `-`, `*`, `^`, `<<`,
`>>`), and free functions (`gpr`, `wdg`, `dot`, `nrm`, …) all map 1:1 to their C++
counterparts. The four algebras live in submodules:

- `ga_py.ega` — Euclidean GA (mirrors `hd::ga::ega`)
- `ga_py.pga` — Projective GA (mirrors `hd::ga::pga`)
- `ga_py.cga` — Conformal GA (mirrors `hd::ga::cga`)
- `ga_py.sta` — Spacetime GA (mirrors `hd::ga::sta`)

Free functions in the `hd::ga` top-level namespace are re-exported at `ga_py.*` (so
`ga_py.deg2rad(180.0)` works).

```python
import ga_py

v = ga_py.ega.vec3d(1.0, 2.0, 3.0)
B = ga_py.ega.bivec3d(0.0, 0.0, 1.0)
m = v + B                                    # cross-grade addition → mvec3d
print(m, m.gr1(), m.gr2())                   # extract grade components
```

The value type is fixed to `double` in v1 (see [§6.4](#64-float-value_t-support)).

## 2. Relationship to the C++ library

`ga/` is the source of truth. `ga_py` is a real C++ extension module compiled from
bindings that are *generated* from the `ga/` headers — there is no Python
re-implementation of the math.

```text
ga/*.hpp ──libclang──► ga_bindgen/manifest.json ──emitter──► 
ga_py/src/generated/*.cpp ──nanobind+C++ compile──► _ga_py.so / _ga_py.pyd
```

When Python evaluates `v1 + v2`, nanobind dispatches to a generated lambda that calls the
corresponding `hd::ga` operator — compiled, inlined, and optimized exactly like a normal
C++ call. The only per-call cost is the Python ↔ C nanobind crossing (a few hundred ns),
unavoidable for any Python binding. For details see
[§5.5](#55-performance--whats-compiled-vs-interpreted).

The binding generator lives in [`ga_bindgen/`](../ga_bindgen/README.md). End users do not
need it; it is run by contributors when the C++ headers change. Generated bindings are
committed to git so end users build `ga_py` without libclang installed.

## 3. Quick start — build and run

This section assumes you only want to *use* the library. You do **not** need
libclang/LLVM, nor any of the binding-generation toolchain.

### 3.1 Prerequisites

| Platform    | Required                                                                                                                                             |
| ----------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| **macOS**   | `brew install fmt` · Python 3.10+ (`brew install python`) · CMake 3.28+                                                                              |
| **Linux**   | `fmt` (apt/distro pkg) · Python 3.10+ · CMake 3.28+                                                                                                  |
| **Windows** | [vcpkg](https://github.com/microsoft/vcpkg) at `C:/vcpkg/` with `vcpkg install fmt` · Python 3.10+ on PATH · MSVC / Visual Studio 2022 · CMake 3.28+ |

### 3.2 One-time setup

> **Working directory for sections 3.2 – 3.5: the project root** — i.e. the directory
> containing `ga/`, `ga_py/`, `build/`, `CMakeLists.txt`, and this README's parent. All
> commands below use paths relative to that root; running them from anywhere else will
> fail with `file not found` or build into the wrong location.

```bash
# 1) Clone the repo and cd into the project root (this is the cwd for everything below)
git clone <repo-url> ga
cd ga                                  # project root — keep this as cwd

# 2) Create the wrapper venv and install runtime + test dependencies
#    (run from the project root)
python3 -m venv ga_py/.venv          # but see the caveat below the block
ga_py/.venv/bin/pip install nanobind pytest hypothesis numpy

# 3) Configure and build with the Python wrapper enabled
#    (run from the project root)
#    NOTE: Windows users — skip this `cmake --build build` line and use the
#    Developer Command Prompt block below instead (it needs --config Release).
cmake -S . -B build -D_GA_BUILD_PYTHON=ON
cmake --build build
```

> **Create the venv from a plain system interpreter, never from an active venv.**
> `python3` resolves through `PATH`, so with a venv active the new venv is built from THAT
> one, and its `pyvenv.cfg` `home =` ends up pointing into a versioned interpreter
> directory — on macOS/Homebrew `.../Cellar/python@3.14/<patch>/...`, which the next
> `brew upgrade` deletes, leaving `.venv/bin/python3.14` dangling and every command in it
> reporting `bad interpreter`, which reads as a shell fault rather than a stale venv. Pass
> the unversioned path explicitly (`/opt/homebrew/opt/python@3.14/bin/python3.14` on
> Homebrew) and check with `grep '^home' ga_py/.venv/pyvenv.cfg` — anything under
> `Cellar/` will break.

`ga_py/CMakeLists.txt` automatically picks up `ga_py/.venv/bin/python` and uses its
`nanobind` — no need to set `Python_EXECUTABLE` or `CMAKE_PREFIX_PATH`.

**Windows (Developer Command Prompt)** — open via Start → "Developer Command Prompt for
VS 2022". cwd is still the project root (e.g. `C:\path\to\ga`):

```bat
rem cwd: project root, e.g.  cd C:\path\to\ga

rem 1) Create the wrapper venv (do this BEFORE cmake configure)
python -m venv ga_py\.venv
ga_py\.venv\Scripts\pip install nanobind pytest hypothesis numpy

rem 2) Configure and build
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE=C:/vcpkg/scripts/buildsystems/vcpkg.cmake -D_GA_BUILD_PYTHON=ON
cmake --build build --target _ga_py --config Release
```

> **Debug vs Release on Windows.** `--config Release` always works and is the safe default.
> **Debug** also works *unless* your Python install ships debug libs (`python3XX_d.lib`):
>
> - **No debug libs** (the common case — stock python.org / PyManager installs): FindPython
>   links the *release* runtime even in the Debug config, so the `.pyd` loads under the
>   normal interpreter. `_ga_py` stays in the default build, so a bare `cmake --build build`
>   (or VS Code's `ALL_BUILD`, which builds Debug) builds it too.
> - **Debug libs present**: a Debug `.pyd` links the debug runtime (unloadable by the normal
>   interpreter) and fails to link first — use `--config Release`. CMake detects this and
>   excludes `_ga_py` from the default build, so build it explicitly with the command above.
>
> The configure log prints `ga_py: no debug Python lib …` or `… found …` to show which path
> applies.
>
> **Troubleshooting:**
>
> - `LNK1104: cannot open file "python3XX.lib"` — the debug-libs-present case built in Debug:
>   `Python.h` requests the release-named lib while CMake links the debug one. Build
>   `--config Release`.
> - *"Could not find a package configuration file provided by nanobind"* — stale cache from a
>   failed configure: `cmake -Unanobind_DIR build`, then rebuild.

After the build, the compiled extension lands at (paths relative to the project root):

- macOS / Linux: `build/ga_py/_ga_py.<tag>.so`
- Windows: `build\ga_py\<Config>\_ga_py.cp3xx-win_amd64.pyd` — `<Config>` is `Release` or
  `Debug`, matching the `--config` you built with (Debug only when no debug Python libs are
  installed; see the Note above). Use the matching directory on `PYTHONPATH` below.

### 3.3 Make Python find the module

There is no `pip install .` / wheel workflow yet (see
[§6.1](#61-packaging-as-pip-installable-wheels)). `PYTHONPATH` must cover **both** the
directory holding the compiled `_ga_py` extension and the `ga_py/python` directory that
holds the pure-Python `ga_py/` package wrapper. The relative paths below assume the
project root as cwd:

```bash
# macOS / Linux (bash / zsh) — cwd: project root
export PYTHONPATH="$PWD/build/ga_py:$PWD/ga_py/python"
```

```bat
rem Windows Command Prompt — cwd: project root
set PYTHONPATH=%CD%\build\ga_py\Release;%CD%\ga_py\python
```

```powershell
# Windows PowerShell — cwd: project root
$env:PYTHONPATH = "$PWD\build\ga_py\Release;$PWD\ga_py\python"
```

(Using `$PWD` / `%CD%` resolves the relative paths to absolute ones, so `PYTHONPATH` keeps
working if you later `cd` elsewhere in the same shell.)

### 3.4 Hello-world script

A ready-to-run demo lives at [`ga_py/demo/hello_ga.py`](demo/hello_ga.py). It exercises
the two core GA operations — the wedge product and the geometric product — and verifies
the foundational identity `v1 * v2 = dot(v1, v2) + wdg(v1, v2)`. With `PYTHONPATH` set per
§3.3, run it from the project root:

```bash
ga_py/.venv/bin/python ga_py/demo/hello_ga.py            # macOS / Linux
ga_py\.venv\Scripts\python.exe ga_py\demo\hello_ga.py    # Windows
```

Expected output:

```text
m = MVec3d(0,1,2,3,0,0,1,0)
|v| = 3.7416573867739413
v1 ^ v2 = BiVec3d(1,-1.5,2)
v1 * v2 = MVec3d_E(8.5,1,-1.5,2)
gr0(v1*v2) = 8.5   dot(v1, v2) = 8.5
gr2(v1*v2) = BiVec3d(1,-1.5,2)    wdg(v1, v2) = BiVec3d(1,-1.5,2)
line = BiVec2dp(3,4,-2)
```

If this runs without `ImportError` and the `gr0`/`gr2` values match `dot`/`wdg`, the
install is good.

[`ga_py/demo/ga_tutorial.py`](demo/ga_tutorial.py) is the program of the tutorial for
readers new to geometric algebra (`ga_docu/ga_tutorial.pdf`) in Python; it prints the same
lines as the C++ program there.

### 3.5 Verify with the test suite

With `PYTHONPATH` set per §3.3, from the project root:

```bash
ga_py/.venv/bin/pytest ga_py/tests/            # macOS / Linux
ga_py\.venv\Scripts\pytest ga_py\tests\        # Windows
```

1105 tests, ~3 s. They cover constants, grade lookup, EGA/PGA algebraic identities (via
`hypothesis`), the CGA objects and conformal versors, numpy interop, `rk4_step`
integration, and a JSON cross-check against the C++ reference outputs.

### 3.6 Where to find the API reference

The Python surface mirrors the C++ headers exactly. Until `.pyi` stub generation lands
([§6.2](#62-stub-generation-pyi-and-mypy)), the authoritative reference is the C++ source:

- EGA: `ga/ega/ga_ega2d_ops.hpp`, `ga/ega/ga_ega3d_ops.hpp`, `ga/ga_usr_consts.hpp`
- PGA: `ga/pga/ga_pga2dp_ops.hpp`, `ga/pga/ga_pga3dp_ops.hpp`, `ga/ga_usr_consts.hpp`
- CGA: `ga/cga/ga_cga2dc_ops.hpp`, `ga/cga/ga_cga3dc_ops.hpp`, `ga/ga_usr_consts.hpp`
  (worked example: [`demo/cga_objects.py`](demo/cga_objects.py))
- STA: `ga/sta/ga_sta4ds_ops.hpp`, `ga/ga_usr_consts.hpp`
  (worked example: [`demo/sta_spacetime.py`](demo/sta_spacetime.py))

Use `dir(ga_py.ega)` / `dir(ga_py.pga)` / `dir(ga_py.cga)` / `dir(ga_py.sta)` for a quick
interactive listing.

## 4. Using the library

### 4.1 Constants and basis vectors

Every constant declared in `ga/ga_usr_consts.hpp` is exposed as a module attribute on the
matching submodule:

```python
v = 2 * ga_py.ega.e1 + 3 * ga_py.ega.e2     # 2*e1 + 3*e2
I = ga_py.ega.I_3d                          # pseudoscalar
```

107 constants are bound today; new ones in `ga_usr_consts.hpp` appear automatically when
bindings are regenerated.

### 4.2 Coming from EGA, working in PGA — naming differences

The `ga_py.ega` and `ga_py.pga` submodules deliberately do **not** mirror each other
one-to-one. PGA's degenerate metric (one null basis vector) splits several Euclidean
concepts into two halves, and PGA models *rigid motions* rather than *rotations*. If you
transfer an EGA workflow naively into `ga_py.pga`, several familiar function names will
not be there. Calling them raises `TypeError`. The differences below are by C++ design,
not binding gaps:

| EGA function                      | PGA equivalent(s)                                                                          | Why different                                                                                                                                                                          |
| --------------------------------- | ------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `nrm`, `nrm_sq`, `normalize`      | `bulk_nrm`, `weight_nrm`, `geom_nrm` (and `_sq` variants); `bulk_normalize`, `unitize`     | Degenerate metric splits the norm. You must pick which part you want: bulk (Euclidean part), weight (ideal part), or the geometric norm combining both. `unitize` enforces weight = 1. |
| `dual`, `l_dual`, `r_dual`        | `bulk_dual`, `weight_dual`, `l_bulk_dual`, `r_bulk_dual`, `l_weight_dual`, `r_weight_dual` | Same reason: dualization splits along the bulk/weight decomposition.                                                                                                                   |
| `rotate`                          | `move2dp`, `move3dp`                                                                       | PGA composes rotations and translations into a single *motor*, applied via `move*`. The naming is honest — it is a rigid motion, not just a rotation.                                  |
| `cross`                           | (none)                                                                                     | The 3D vector cross product is not generally defined on PGA elements. Use `wdg` (wedge) followed by an appropriate complement.                                                         |
| `gs_orthogonal`, `gs_orthonormal` | (none)                                                                                     | Gram–Schmidt requires the Euclidean inner product.                                                                                                                                     |
| `get_rotor`                       | `get_motor`, `get_motor_from_lines`, `get_motor_from_planes`                               | Rotors live in EGA; motors are their PGA generalization with translation.                                                                                                              |

PGA also adds many functions with no EGA counterpart (`join`, `meet`, `att`, `expand`,
`bulk`, `weight`, `unitize`, `rgpr`, `rrev`, `rdot`, `rwdg`, `rcmt`, the
`central_proj*`/`ortho_proj*`/`ortho_antiproj*` families, the `*_contract*` and
`*_expand*` families, `get_motor_from_*`, …). These follow PGA's geometric-incidence and
bulk/weight conventions; see the C++ headers (`ga/ga_pga*.hpp`) for the definitions.

Functions that exist in **both** submodules with the same name (`wdg`, `dot`, `cmpl`,
`rev`, `inv`, `gr_inv`, `cmt`, `conj`, `exp`, `sqrt`, `angle`, `is_congruent`,
`project_onto`, `reject_from`, `reflect_on`, `rwdg`, `rtwdg1`, `twdg1`, `l_cmpl`,
`r_cmpl`) dispatch on argument type — calling `ga_py.ega.wdg(vec3d, vec3d)` and
`ga_py.pga.wdg(vec3dp, vec3dp)` both Just Work; their meanings are analogous but the
resulting types live in different algebras.

### 4.3 CGA — objects carry their own geometry

`ga_py.cga` covers both conformal algebras: `cga2dc` (circles, dipoles and flats in the
plane) and `cga3dc` (spheres, circles, dipoles, planes and lines in space). Points embed
as null vectors, so the rounds are *joins* of points (`wdg`) and the flats are the same
joins with the point at infinity appended. Intersections are the meet (`rwdg`), and the
result is a single object whose **squared radius carries the case distinction**: positive
means two real intersections, zero tangency, negative no real intersection.

```python
from ga_py import cga

# an off-center chord: intersect a sphere with a line, no case distinction
sphere = cga.sphere3dc(0.0, 0.0, 0.0, 2.0)        # center (0,0,0), radius 2
line = cga.line3dc(0.0, 1.0, 0.0, 1.0, 0.0, 0.0)  # through (0,1,0), along x
dipole = cga.rwdg(sphere, line)                   # meet -> a point pair
print(cga.radius_sq(dipole))                      # 3.0  -> two real hits
d = cga.unitize(dipole)
ctr, dir_, r = cga.unitize(cga.cen(d)), cga.att(d), cga.radius_sq(d) ** 0.5
# the two points: ctr +/- r * dir_  ->  (-1.7320508, 1, 0) and (1.7320508, 1, 0)

cga.radius_sq(cga.rwdg(sphere, cga.line3dc(0, 3, 0, 1, 0, 0)))   # -5.0 -> a miss

M = cga.get_translation(1.0, 2.0, 3.0)            # a conformal versor
moved = cga.unitize(cga.transform(sphere, M))     # center (1,2,3), r^2 still 4
```

A ready-to-run version of all of this — the null embedding, the joins, the properties,
the three intersection cases and the versors — is
[`ga_py/demo/cga_objects.py`](demo/cga_objects.py):

```bash
ga_py/.venv/bin/python ga_py/demo/cga_objects.py            # macOS / Linux
ga_py\.venv\Scripts\python.exe ga_py\demo\cga_objects.py    # Windows
```

Its numbers are the ones pinned in `ga_py/tests/test_cga.py` and in the C++ suite, so a
divergence is a failure rather than a variant.

`cen` / `radius_sq` / `car` / `con` / `par` / `ccr` / `att` read the geometry back off an
object; `get_translation`, `get_rotation`, `get_dilation`, `get_transversion`,
`get_loxodromic` build the versors, applied with `transform` (and `invert_on` for
inversion in a sphere). The versor exponential family is `rexp` / `rlog` / `rsqrt` — the
`r` prefix marks the regressive product, as in PGA.

### 4.4 Gotchas worth knowing up front

These are not bugs — they are consequences of mirroring a strongly-typed C++ library 1:1
in Python. You will hit them sooner or later; better to know about them on day 1.

#### Typed scalars vs. plain floats

Some "scalar-valued" operations return a **typed wrapper** (`scalar3d`, `pscalar3dp`, …)
while others return a **plain Python `float`**. The split mirrors the C++ signature:

- C++ `Scalar3d<T>` / `PScalar3d<T>` return → Python typed wrapper.
- C++ `T` return → Python `float`.

| Returns plain `float`                        | Returns a typed wrapper                                   |
| -------------------------------------------- | --------------------------------------------------------- |
| `ega.nrm(v)`, `ega.nrm_sq(v)`                | `ega.dot(v, v)` → `scalar3d`                              |
| `pga.bulk_nrm_sq(p)`, `pga.weight_nrm_sq(p)` | `pga.dot(p, q)` → `scalar3dp`                             |
|                                              | `pga.bulk_nrm(p)` → `scalar3dp`                           |
|                                              | `pga.weight_nrm(p)` → `pscalar3dp`                        |
|                                              | `pga.att(p)`, `gr0(M)`, `gr1(M)`, …                       |
|                                              | `pga.geom_nrm(p)` → `dualnum3dp` (bulk + weight together) |

Typed wrappers preserve the C++ type-safety guarantees — you cannot accidentally mix a
`scalar2d` with a `pscalar3d` in arithmetic. They also do **not** participate in
arithmetic with Python numbers:

```python
import ga_py
v = ga_py.ega.vec3d(1.0, 2.0, 3.0)
ns = ga_py.ega.nrm_sq(v)       # plain float (14.0) — fine to do arithmetic
d  = ga_py.ega.dot(v, v)       # scalar3d(14) — typed; needs float() to mix
ns + 1.0                       # 15.0  ✓
d + 1.0                        # TypeError
float(d) + 1.0                 # 15.0  ✓
```

If you need a plain Python number from a typed wrapper — for `assert n < 1e-9`, for
`math.sqrt(n)`, for `+`/`-`/`*` with a Python number — wrap in `float(...)`. The bound
types implement `__float__`, so the conversion is cheap and explicit.

#### Wedge `^` has lower precedence than `+` and `*` in Python

C++ users habitually write `a + b ^ c` expecting it to mean `a + (b ^ c)`. In Python, `^`
is XOR's symbol and binds *less tightly* than `+` and `*`:

```python
a + b ^ c       # Python parses as (a + b) ^ c   — different from the C++ habit
a * b ^ c       # Python parses as (a * b) ^ c
v << b ^ c      # Python parses as (v << b) ^ c
```

Defensively parenthesize wedges:

```python
a + (b ^ c)     # always safe
(v >> u) + (u ^ v)
```

This is not a bug in `ga_py` — it is Python's operator table, the same for all programs
that use `^`. Surface it in your own examples.

#### Nanobind submodule attributes don't behave like Python submodules

`ga_py.ega`, `ga_py.pga`, and `ga_py.sta` are exposed as attributes on the `ga_py` package
(they are `nanobind` sub-modules of the C extension). They work fine for attribute access:

```python
import ga_py
v = ga_py.ega.vec3d(1, 2, 3)        # works
e = ga_py.ega                       # works as alias
```

But you cannot use the `from … import` form, because they are not registered in
`sys.modules`:

```python
import ga_py.ega                    # ModuleNotFoundError
from ga_py import ega               # works (attribute access, not submodule import)
```

If you want `ega` as a short name, use `from ga_py import ega` or `e = ga_py.ega`.

### 4.5 Default arguments and keywords

A function has the default arguments of its C++ declaration (since 2026-12-24), and an
overload that has any takes its arguments by name as well:

```python
ega.is_close(a, b)                       # rel_tol = eps_congruent
ega.is_close(a, b, rel_tol=1e-9)
pga.geo_to_ecef(p)                       # el = wgs84
ga_py.j2_acceleration(r, j2=0.0)         # gm and the radius at their defaults
help(ega.is_close)                       # the names and the values
```

An overload without defaults takes its arguments by position only. The names are those of
the C++ declaration. A function with an output pointer as a defaulted parameter has a
hand-written form that returns the value beside its result (the solvers of section 4.6,
`try_unitize`, `unproject`).

### 4.6 The dense solvers

The solvers the library's own dynamics uses are functions of `ga_py`. A matrix is a
two-dimensional NumPy array; the results are NumPy arrays then:

```python
import math
import numpy as np
import ga_py

A = np.array([[1.0, 2.0]])
x, rank = ga_py.minnorm_solve(A, [3.2])              # [0.64, 1.28], rank 1
x, iterations = ga_py.bvls_solve(A, [3.2], [-1, -1], [1, 1])     # [1, 1]: in the box

# a mass of 2 kg resting on the ground: M x + G^T l = f, G x = g
x, l, rank = ga_py.kkt_solve(np.diag([2.0, 2.0]), np.array([[0.0, 1.0]]),
                             [0.0, -19.62], [0.0])   # x = 0, l = -19.62

# |x - (2, 1)| smallest with x1 + x2 = 1 and x2 >= 0.2, from a feasible start
free = [math.inf] * 2
x, iterations, certified = ga_py.qp_ls_solve(
    np.eye(2), [2.0, 1.0], np.array([[1.0, 1.0]]), [1.0],
    np.array([[0.0, 1.0]]), [0.2], [-math.inf] * 2, free, [0.5, 0.5])   # [0.8, 0.2]
```

| Function | Returns |
| -------- | ------- |
| `lu_solve(A, b)` | `x`, for a square `A` |
| `tridiag_solve(a, b, c, d)` | `x`; `a`, `b`, `c` the sub-, main and super-diagonal |
| `minnorm_solve(A, b)` | `(x, rank)`: least squares and minimum norm at any shape and rank |
| `lstsq_solve(A, b, damping=0.0)` | `x`: the same, or the damped solution |
| `pseudo_inverse(A)`, `nullspace_basis(A)` | `(matrix, rank)`; the basis vectors are columns |
| `matrix_rank(A)`, `nullspace_project(A, v)` | the rank; the part of `v` that `A` does not see |
| `generalized_sym_eigen(K, M)` | `(lambda, V)` of `K v = lambda M v` |
| `bvls_solve(A, b, lo, hi)` | `(x, iterations)`: least squares in a box |
| `qp_ls_solve(A, b, E, e, C, d, lo, hi, x)` | `(x, iterations, certified)`: with `E x = e` and `C x >= d`, `None` for no rows; `x` is a feasible start |
| `kkt_solve(M, G, f, g)` | `(x, l, rank)`: constrained dynamics, `G` of any rank |

The form of C++ works as well: a matrix as a flat row-major list with its sizes as
arguments, `lu_solve([2.0, 0.0, 0.0, 4.0], [2.0, 4.0], 2)`, and lists as the results. A
size that does not fit raises `ValueError`; a start that is not feasible, and an iteration
that does not converge, `RuntimeError`. What each function guarantees is described in
`ga/detail/ga_solver.hpp`. For large or sparse systems use SciPy: these are written for
tens of variables.

### 4.7 Smooth motions through given poses

A `motion_curve3dp` (in the plane `motion_curve2dp`) passes given poses at given times
with a continuous velocity and acceleration. A `motion_path3dp` is the same curve by the
distance traveled, so that a `time_law` can state the speed:

```python
import ga_py
from ga_py import pga

def pose(x, y, angle):                   # a shift after a turn about the z axis
    z_axis = pga.wdg(pga.O_3dp, pga.vec3dp(0, 0, 1, 0))
    return pga.rgpr(pga.get_motor(pga.vec3dp(x, y, 0, 0)), pga.get_motor(z_axis, angle))

poses = [pose(0, 0, 0.0), pose(1, 0.3, 0.7), pose(2, 1, 1.5)]
curve = pga.motion_curve3dp([0.0, 1.0, 2.5], poses, ga_py.curve_ends.free)
s = curve.at(1.7)                        # s.pose (a motor), s.twist, s.accel
p = pga.move3dp(pga.O_3dp, s.pose)       # where the body's origin is
v = pga.velocity_at(s, pga.O_3dp)        # and its velocity

path = pga.motion_path3dp(curve)
law = ga_py.time_law.at_speed(path.length(), speed=0.5, ramp=0.3)
s = path.at(law.at(1.0))                 # at 0.5 along the way, from rest to rest
```

Motions are also built from parts, each with its own law of time: `turning(line, angle)`,
`shifting(direction, distance)`, `located(p, v, a)`, `resting(M)`, joined by `compose(A,
B)`. What each of them guarantees is described in `ga/ga_usr_motion_curves.hpp` and
`ga/ga_usr_motion_laws.hpp`.

### 4.8 Pictures with ParaView

`write_vti` writes the fields of one grid to a file that ParaView opens; nothing has to be
installed for the writing. Python has no grid fields, so a field is a NumPy array of the
values at the nodes, indexed `[i, j, k]`, with one more axis for the components of a
value:

```python
import numpy as np
import ga_py
from ga_py import ega

x, y, z = np.meshgrid(*3 * [np.linspace(-1, 1, 21)], indexing="ij")
E = np.stack([x, y, z], axis=-1)                 # a vector field
B = np.stack([0 * x, 0 * y, 1 - x**2], axis=-1)  # e23, e31, e12 of a bivector field

grid = dict(spacing=(0.1, 0.1, 0.1), origin=(-1, -1, -1))
ga_py.write_vti("field.vti", {"E": E, "B": (B, ega.bivec3d), "div E": 3 + 0 * x}, **grid)
ga_py.write_tiles("tiles.vtp", B, every=5, **grid)
```

| Function | Writes |
| -------- | ------ |
| `write_vti(file, fields, spacing, origin=None, periodic=False)` | `fields` is a dict. A plain array is a field of numbers or of vectors; for any other type give the pair `(array, type)`, as for `B` above. A multivector is written grade by grade. `periodic` adds the node that closes a period |
| `write_tiles(file, field, spacing, origin=None, every=1, largest_edge=0, area=0)` | every bivector as a tile in its plane, the area proportional to the magnitude, with an arrow in its sense of rotation. Returns the area drawn for the magnitude 1, which is the `area` for the next file of a sequence |
| `write_tiles(file, points, bivectors, largest_edge=0, area=0)` | single bivectors, as arrays of the shape `(n, 3)` or as lists of `vec3d` and `bivec3d` |
| `write_pvd(file, steps)` | the list of a sequence, pairs `(time, file)`: the file to open |

The components of a value stand in the order in which `np.array(value)` gives them. An
array that does not fit raises `ValueError`, a file that cannot be written `RuntimeError`.

## 5. For contributors

This section covers everyday wrapper development, regenerating bindings after C++ changes,
and the technical background on why the math is fast. End users do not need any of it.

### 5.1 The two virtual environments — don't mix them

Wrapper development and binding regeneration use separate venvs with different
dependencies:

| Venv path             | Used for                                                                                                  | Dependencies                                |
| --------------------- | --------------------------------------------------------------------------------------------------------- | ------------------------------------------- |
| `ga_py/.venv`         | Running the wrapper and its tests; everyday development of `ga_py/` itself                                | `nanobind`, `pytest`, `hypothesis`, `numpy` |
| `ga_bindgen/.venv`    | Regenerating bindings via `ga_bindgen` (only contributors touching `ga/*.hpp` or the generator need this) | `libclang`                                  |

If you run `pytest ga_py/tests/` from the wrong venv, `pytest` won't be on PATH (or
`hypothesis` will be missing) — `conftest.py` prints a hint pointing here. If you run
`python ga_bindgen/src/scan.py` from the wrong venv, `libclang` won't be importable.

The bindgen venv is created on demand by contributors — see
[`ga_bindgen/README.md`](../ga_bindgen/README.md#first-time-setup) for the full first-time
setup (system LLVM install + `python -m venv ga_bindgen/.venv` + `pip install libclang`).
Once it exists, activate it like the wrapper venv:

```bash
# macOS / Linux
source ga_py/.venv/bin/activate           # wrapper / tests
source ga_bindgen/.venv/bin/activate      # binding regeneration (separate session)
```

```bat
rem Windows
ga_py\.venv\Scripts\activate
ga_bindgen\.venv\Scripts\activate
```

### 5.2 Layout

```text
ga_py/
├── CMakeLists.txt              # nanobind + scikit-build target
├── README.md                   # this file
├── src/
│   ├── module.cpp              # hand-written entry point (NB_MODULE)
│   ├── bindings_rk4_step.cpp   # hand-written: rk4_step per VecType (§6.5)
│   ├── bindings_mechanics.cpp  # hand-written: the inertia surface (§6.6), screw_axis3dp
│   ├── bindings_projections.cpp # hand-written: the generic templates (§6.10)
│   ├── bindings_geodesics.cpp  # hand-written: the ellipsoid and unproject (geodesy)
│   ├── bindings_linear_maps.cpp # hand-written: the linear maps and the camera
│   ├── bindings_solver.cpp     # hand-written: the dense solvers (§4.6)
│   ├── bindings_motion.cpp     # hand-written: smooth motions and time laws (§4.7)
│   ├── bindings_grid_vtk.cpp   # hand-written: files for ParaView from arrays (§4.8)
│   └── generated/              # produced by ga_bindgen — do not edit
│       ├── bindings_*.cpp      # one file per bound user type (46 today)
│       ├── bindings_constants_*.cpp
│       ├── bindings_functions_*.cpp
│       ├── register_all.cpp    # dispatcher in inheritance-topological order
│       └── bindings_list.cmake # generated source list, included by CMakeLists.txt
├── python/
│   └── ga_py/__init__.py       # re-exports ega/pga/sta submodules + Python forwarders
│                               #   for the generic C++ templates that are
│                               #   one-line compositions (see §6.10)
└── tests/
    ├── conftest.py             # tolerance fixtures, component extraction
    ├── test_constants.py       # T1: constants verification (143 tests)
    ├── test_grade_lookup.py    # T2: gr() / rgr() coverage (30 tests)
    ├── test_identities_ega.py  # T3: EGA algebraic identities via hypothesis (15)
    ├── test_identities_pga.py  # T4: PGA algebraic identities via hypothesis (20)
    ├── test_cross_check.py     # T5: replays C++ reference cases via JSON
    └── data/
        └── ga_test_cases.json  # captured (op, args, expected) tuples from C++
```

The `python/ga_py/__init__.py` shim contains pure-Python forwarders for some of the `ga/`
free functions written as fully-generic C++ templates (`template<typename A, typename B>
auto f(A&&, B&&)`) — there is no overload list for the generator to enumerate. Those
forwarders compose already-bound C++ functions; they contain **no Python math**. The
generic templates that are NOT one-line compositions are bound from C++ instead, in
`src/bindings_projections.cpp` — §6.10 says which and why the line falls there.

### 5.3 Build modes

#### Recommended: top-level integrated build

The Python wrapper is gated by the `_GA_BUILD_PYTHON` CMake option (off by default).
Enable it once and the wrapper builds alongside everything else:

```bash
cmake -S . -B build -D_GA_BUILD_PYTHON=ON
cmake --build build
```

> **Windows:** whether `_ga_py` is part of the default "build all" (and `ALL_BUILD`, which
> builds the Debug config) depends on your Python install — see the Debug-vs-Release Note in
> §3.2. With no debug Python libs (the common case) it stays in the default build and
> `cmake --build build` builds it too. If debug Python libs are installed, CMake excludes it
> from the default build (a Debug link would fail) — build it explicitly with
> `cmake --build build --target _ga_py --config Release`. On macOS/Linux it is always part of
> the default build.

#### Standalone wrapper build (faster iteration)

```bash
cmake -S ga_py -B build/ga_py
cmake --build build/ga_py
```

Same auto-detection of `ga_py/.venv` applies.

### 5.4 Regenerating bindings after C++ changes

When `ga/` gains new types, operators, or functions:

> **First time?** See [`ga_bindgen/README.md` §
> First-time setup](../ga_bindgen/README.md#first-time-setup) — install LLVM, create
> `ga_bindgen/.venv`, install `libclang`. Then:

```bash
source ga_bindgen/.venv/bin/activate               # libclang venv
python3 ga_bindgen/src/scan.py                     # ga/*.hpp → manifest.json
python3 ga_bindgen/src/emit_nanobind.py            # manifest → bindings_*.cpp
cmake --build build                                # recompile
```

Generated files are committed so PR diffs show exactly what new Python surface a C++
change exposes. Full toolchain reference:
[`ga_bindgen/README.md`](../ga_bindgen/README.md).

### 5.5 Performance — what's compiled vs interpreted

A common worry about Python wrappers is that the math will be re-implemented in
interpreted Python and pay an interpreter tax per operation. **That is not the case
here.**

When Python evaluates `v1 + v2`:

```text
Python:  v1 + v2
            │
            ▼  nanobind dispatch — type check + unwrap (one C call, ~few hundred ns)
C++:     [](vec3d const& a, vec3d const& b) { return a + b; }
            │
            ▼  compiled C++ — ADL resolves to operator+ for Vec3_t<double, vec3d_tag>
C++:     hd::ga::operator+(...)
            │
            ▼  inlined and optimized exactly like a normal C++ call

Result wrapped back into a Python `vec3d` object.
```

The lambdas in `src/generated/` are real C++ code, compiled with full optimization,
instantiating the GA templates for `value_t = double`. There is **no Python
re-implementation of the math** anywhere. The only per-call overhead is the Python ↔ C
nanobind dispatch, which is unavoidable for any Python binding regardless of how the C++
is packaged.

#### Why isn't there a separate `libga_compiled.a` that the wrapper links against?

It would not change runtime speed. The same template instantiations would run with the
same machine code whether they live inside `_ga_py.so` directly (today) or in a separate
static archive (alternative). The only thing such a library can improve is **compile
time**: today every `bindings_*.cpp` re-instantiates the same `Vec3_t<double, vec3d_tag>`
etc., and a precompiled archive could do the work once. For the current ~50 binding files
compiling in ~30 s, this is not yet painful, so the precompiled-archive optimization is
deferred.

#### Where Python *would* be slower than raw C++

Two places — both unrelated to whether the math itself is "compiled":

1. **Per-call dispatch overhead.** Each Python → C++ crossing costs ~89–94 ns in Release
   (measured on both macOS arm64 and Windows x86-64 — essentially identical). For
   million-call inner loops on tiny types (e.g., adding millions of `vec3d`s in a Python
   `for` loop), this dominates. The Tier 1 numpy buffer protocol
   ([§6.3](#63-numpy-buffer-protocol--tier-1)) does *not* eliminate this — it just gives
   the per-call cost a different shape. The real fix is **batching** via a future Tier 2
   array API (one Python call doing N elements' work in C++), still deferred.
2. **Object lifetime overhead.** Every result is a new Python object with a refcounted
   handle. Negligible for normal use; adds up in tight loops.

Neither is fixed by precompiled libraries; both are fixed (when needed) by vectorized
array APIs.

### 5.6 Refreshing cross-check test data (T5)

`tests/test_cross_check.py` replays a JSON snapshot of `(op, args, expected)` tuples
emitted by the C++ side and verifies the Python wrapper produces bit-equivalent results
within tolerance. The C++ exporter is `ga_test/python_utilities/export_python_cases.cpp`, an executable
separate from the doctest binaries that uses the production `ga/` headers.

The snapshot is committed to git. Refresh it whenever the case set changes:

```bash
cmake --build build --target regenerate_python_test_data
```

This builds `ga_export_python_cases` and runs it, writing
`ga_py/tests/data/ga_test_cases.json`. Both the executable and the convenience target only
exist when `_GA_BUILD_PYTHON=ON`. After regenerating, run `pytest
ga_py/tests/test_cross_check.py` to verify.

## 6. Open items / future work

Items deliberately deferred or not started in v1. Listed in rough priority order.

### 6.1 Packaging as pip-installable wheels

The wrapper is currently built via direct CMake; there is no `pip install ga_py` flow. To
get there:

- Add `pyproject.toml` with `scikit-build-core` as the build backend; declare `nanobind`
  (build-only) and `numpy` (runtime, for buffer protocol) as dependencies.
- Set up `cibuildwheel` on GitHub Actions for Python 3.10 × {macOS Intel + ARM, Linux
  x86_64, Windows x86_64} = 4 wheels.
- Publish a source distribution (sdist) too.
- Additional Python versions (3.11/3.12/3.13) extend the cibuildwheel matrix without
  design changes.

`nanobind`, `fmt`, and `ga/` are all header-only — no vcpkg/brew dependencies on the
wheel-building side, so CI stays simple.

### 6.2 Stub generation `.pyi` and mypy

Type stubs are generated by
[`ga_bindgen/src/emit_stubs.py`](../ga_bindgen/src/emit_stubs.py) and committed to the
wrapper package:

```text
ga_py/python/ga_py/__init__.pyi   # top-level free functions, rk4_step overloads
ga_py/python/ga_py/ega.pyi        # Euclidean GA surface
ga_py/python/ga_py/pga.pyi        # Projective GA surface + runtime forwarders
ga_py/python/ga_py/py.typed       # PEP 561 marker
```

Pipeline: `nanobind.stubgen` against the compiled extension (full `@overload` resolution
for operators, free functions and the four `rk4_step` `VecType` instantiations), then two
post-passes — `__format__` injection on every bound class, and signatures for the
pure-Python forwarders that `__init__.py` injects into `ga_py.pga` / `ga_py.sta` at import
time (the `*_contract*` / `*_expand*` families).

Those forwarders are typed loosely as `(a: Any, b: Any) -> Any` — they are generic
compositions whose return type depends on the (a, b) input combination. The projection
families, `dist{2,3}dp` and `try_unitize` used to be in that group and are now bound from
C++ (§6.10), so stubgen types them per pair: `def ortho_proj3dp(a: vec3dp, b: trivec3dp)
-> vec3dp`. A typed stub is one of the reasons to bind rather than forward.

Regenerate via the dedicated CMake target (depends on `_ga_py` being built):

```bash
cmake --build build --target regenerate_python_stubs
```

The wrapper venv must have `nanobind` installed (it does by default — `pip install
nanobind` in §3.2). Stubs are committed to git so end users never need to regenerate.

Verified clean with `mypy --strict` on smoke checks against the public API. The current
demos under `ga_py/demo/` will report `--strict` warnings for missing annotations on
demo-author-written classes; that's about demo style, not stub coverage. Adding
annotations to the demos and wiring `mypy --strict` into the test suite is a small
follow-up.

### 6.3 numpy buffer protocol — Tier 1

**Status: done.** Every bound vec-shape and inherited-shape type exposes `__array__` plus
a numpy-ndarray constructor overload. Round-trip is closed: `T(np.array(t)) == t`
component-wise.

```python
import numpy as np, ga_py
v = ga_py.ega.vec3d(1.0, 2.0, 3.0)
np.array(v)                              # array([1., 2., 3.])
ga_py.ega.vec3d(np.array([4., 5., 6.]))  # vec3d(4, 5, 6)
np.stack([np.array(v) for v in vs])      # (N, 3) batch
```

#### What this surface is for

- **Library interop.** scipy, matplotlib, pandas, JAX, etc. probe `__array__`
  internally. Without it you'd write a manual flatten/unflatten closure; with it
  things Just Work.
- **Ergonomics.** `np.array(v)` is one expression instead of three field reads, with
  no risk of getting the field order wrong.
- **Matrices.** `get_rotor_from_matrix`, `get_motor_from_matrix` and
  `polar_decomposition` take an array of any memory layout; a `float32` one needs a
  tolerance of its own, `tol=1e-6`.
- **Memoryview / PEP 3118 downstream paths.** `cffi`, `np.frombuffer`, etc.
- **Tier 2 prerequisite.** A future batch API (`vec3d.from_array(arr_2d)`) would build
  on the same protocol.

#### What it is *not*

It is **not a speed win for tight inner loops on small types.** The buffer-protocol
fixed cost (ndarray construction + Python/C++ boundary crossing) is on the order of
0.4 µs in Release, 0.7 µs in Debug — which exceeds the cost of three Python attribute
reads on a vec3d. See [`ga_py/benchmark/`](benchmark/) for reproducible numbers.

**macOS / arm64 / Apple M-series** (Python 3.14, NumPy 2.4):

| operation (N=10 000) | OLD attribute access | NEW buffer protocol | mode |
| --- | ---: | ---: | --- |
| vec3d single `np.array(v)` | 0.38 µs / 0.67 µs | 0.71 µs / 1.42 µs | Rel / Dbg |
| vec3d list → (N, 3) array | 3.4 / 3.7 ms | 9.5 / 14.9 ms | Rel / Dbg |
| mvec3d (8) list → (N, 8) array | 4.9 / 8.4 ms | 9.2 / 15.7 ms | Rel / Dbg |
| mvec4d (16) list → (N, 16) array | 8.5 / 14.8 ms | 9.2 / 14.7 ms | Rel / Dbg |
| mvec4d (16) array → list-of-T | **3.5** / 13.6 ms | **3.1** / 14.9 ms | Rel / Dbg |

On macOS the crossover is around 16 components: NEW matches or edges out OLD at mvec4d.

**Windows 11 x86-64 / MSVC** (Python 3.13, NumPy 2.4):

| operation (N=10 000) | OLD attribute access | NEW buffer protocol | mode |
| --- | ---: | ---: | --- |
| vec3d single `np.array(v)` | 0.40 µs / 0.60 µs | 0.70 µs / 1.30 µs | Rel / Dbg |
| vec3d list → (N, 3) array | 1.8 / 3.1 ms | 10.1 / 17.0 ms | Rel / Dbg |
| mvec3d (8) list → (N, 8) array | 4.1 / 7.3 ms | 10.2 / 17.1 ms | Rel / Dbg |
| mvec4d (16) list → (N, 16) array | 6.9 / 13.9 ms | 11.2 / 17.8 ms | Rel / Dbg |
| mvec4d (16) array → list-of-T | **2.6** / 12.9 ms | **3.0** / 13.4 ms | Rel / Dbg |

On Windows the crossover in the list→array direction does not happen even at 16
components — OLD wins by ~60% in Release. The array→list direction also stays with OLD.
Manual attribute access is the safe default on all platforms.

#### Recommended idioms

**Use `np.array(v)` when:**

- You need to hand a GA element to a numpy-aware library — it's the only path that
  works without a wrapper.
- Readability matters more than tens of nanoseconds per call.
- You're working with `mvec3d`/`mvec4d`-sized payloads where the gap is in the noise.

**Stick with manual field access when:**

- You're inside a hot inner loop on `vec*` / `bivec*` / small types.
- You need to mutate components in place — `np.array(v)` returns a fresh copy each
  call, so writing through it does *not* update the C++ object.

```python
# Fast path for tight loops on small types:
for v in vs:
    n2 = v.x * v.x + v.y * v.y + v.z * v.z   # ~3× faster than np.dot(np.array(v), ...)

# Fast path for handing data to a library:
trajectory = np.stack([np.array(v) for v in vs])  # one-shot, then numpy from here

# Fast path for repacking after numpy math:
v2 = ga_py.ega.vec3d(arr_row)  # at mvec4d this is faster than vec3d(*arr_row.tolist())
```

#### Memory model

Copy-out, copy-in. `__array__` allocates a fresh `double[N]` and hands ownership to
numpy via a capsule; the ndarray ctor reads N doubles into the type's existing
N-double C++ ctor via placement-new. The C++ object's storage is never aliased, so
the protocol is safe regardless of struct padding — and `np.array(v)` is always a
snapshot, never a live view.

(Zero-copy aliasing was considered. It would save ~0.1 µs per call but introduce
mutation-across-language-boundary footguns and a struct-layout assumption, while
still failing to beat manual attribute access on small types — the dominant cost is
ndarray construction, not the memcpy. See the discussion archive for details.)

#### Coverage

`vec*`, `bivec*`, `trivec*`, `mvec*` (all `_e`/`_u` variants), `dualnum*`, plus the
inherited PGA primitives `point*`, `line*`, `plane3d`. Scalars/pseudoscalars use
`float(s)` and are not in scope. Tier 2 (vectorized array-of-multivector ops) remains
deferred indefinitely.

Generator hook: `emit_array_protocol` in
[`ga_bindgen/src/emit_nanobind.py`](../ga_bindgen/src/emit_nanobind.py), called from
both `emit_type_binding` and `emit_inherited_binding`. Tests live in
[`ga_py/tests/test_numpy_interop.py`](tests/test_numpy_interop.py); reference
benchmark runs in [`ga_py/benchmark/`](benchmark/).

### 6.4 Float `value_t` support

Currently locked to `double`. Float (and possibly `long double`) support would require a
build-flag-driven manifest instantiation, doubling the binding surface. Revisit if user
demand justifies it.

### 6.5 Time integration with `rk4_step`

`hd::ga::rk4_step` is the project's fixed-step Runge–Kutta 4th-order time integrator. It
is bound for the four vector-shaped GA types most commonly used in physics simulations:
`vec2d`, `vec3d`, `vec2dp`, `vec3dp`. Bivectors and trivectors are not bound today;
extending the enumeration is mechanical (one `m.def` per type in
[`ga_py/src/bindings_rk4_step.cpp`](src/bindings_rk4_step.cpp)).

#### One-off integrator step

```python
import ga_py

# Integrate du/dt = -u over [0, T] starting from u0 = (1, 2, 3).
u = [ga_py.ega.vec3d(1.0, 2.0, 3.0)]
uh = ([ga_py.ega.vec3d(0, 0, 0)], [ga_py.ega.vec3d(0, 0, 0)])  # scratch
dt, n_steps = 0.01, 100

for _ in range(n_steps):
    for rk_step in (1, 2, 3, 4):
        rhs = [ga_py.ega.vec3d(-u[0].x, -u[0].y, -u[0].z)]
        u, uh = ga_py.rk4_step(u, uh, rhs, dt, rk_step)

print(u[0])   # ≈ Vec3d(0.367879, 0.735759, 1.103638), i.e. u0 * exp(-T)
```

#### C++ vs. Python signature differences

The C++ surface has *two* `rk4_step` overloads. The mdspan-based one mutates its arguments
in place; the std::vector overload (added for nanobind) takes inputs by value and returns
the updated state as a `std::pair`:

| Aspect    | C++ mdspan                  | C++ std::vector / Python                                   |
| --------- | --------------------------- | ---------------------------------------------------------- |
| `u`, `uh` | mutated through the span    | taken by value, returned in a `std::pair`                  |
| Return    | `void`                      | `(u_new, (uh0_new, uh1_new))`                              |
| Use when  | tight in-place loops in C++ | calling from Python, or wherever value-style reads cleaner |

The `uh` shape is `std::array<std::vector<VecType>, 2>` mirroring the `[2 × n]` layout of
the mdspan version; in Python it surfaces as a 2-tuple of lists. Both overloads run
identical arithmetic — the C++ test suite cross-checks them step-by-step on a known
trajectory.

Python users who want adaptive step size, event detection, or dense output should still
reach for `scipy.integrate.solve_ivp` with a `vec3d`-flattening closure — `rk4_step` is a
*fixed-step* primitive, kept in ga because the C++ side uses it and binding parity is
cheap. The Tier 1 numpy buffer protocol ([§6.3](#63-numpy-buffer-protocol--tier-1)) makes
that flattening syntactically clean (`np.array(v)` / `vec3d(arr)`), but for `vec3d`-sized
payloads it is *not* faster than reading `v.x, v.y, v.z` by hand — see §6.3's
"Recommended idioms" subsection. In tight RHS evaluations on small types, manual unpack
remains the fast path until a Tier 2 batch API arrives.

### 6.6 Rigid-body physics (inertia + body-frame Euler ODE)

The PGA physics types and free functions are exposed under `ga_py.pga`:

| 2dp surface                             | 3dp surface                                 |
| --------------------------------------- | ------------------------------------------- |
| `inertia2dp` (3×3)                      | `inertia3dp` (6×6)                          |
| `get_point_inertia(m, X)`               | `get_point_inertia(m, X)`                   |
| `get_plate_inertia(m, w, h, P_pivot=…)` | `get_cuboid_inertia(m, w, h, d, L_pivot=…)` |
| `get_inertia_inverse(I)`                | `get_inertia_inverse(I)`                    |
| `compute_omega_dot(I_inv, F, Omega, I)` | `compute_omega_dot(I_inv, F, Omega, I)`     |

The inertia types support `+=` / `-=` accumulation, element access via `I[row, col]`
(2-tuple subscript), and `__call__` for the inertia map. In 2dp `__call__` is overloaded —
`I(vec2dp)` is the forward map and `I(bivec2dp)` the inverse map; in 3dp both maps are
`bivec3dp → bivec3dp` and dispatch is by inertia-vs-inverse instance, not argument type.

A worked example combining motors, the inertia surface, and `rk4_step` for a 2D plate
pendulum pinned at its top-right corner is in
[`ga_py/demo/plate_pendulum.py`](demo/plate_pendulum.py) — it ports the C++ doctest case
"pga2dp: combined motion (rigid 1-body system)" in
`ga_test/src/ga_appl2dp_mechanics_test.hpp` line-for-line and reproduces the same
trajectory (energy drift < 1 µJ over 60 RK4 steps).

The bindings are hand-written in
[`ga_py/src/bindings_mechanics.cpp`](src/bindings_mechanics.cpp) — same pattern as
`bindings_rk4_step.cpp`. The `Inertia*` types don't fit any of the bindgen's autogenerated
emit shapes (struct holding `std::array<T, N>` storage with `view()`-returning-mdspan and
overloaded `operator()` for the inertia map), so explicit binding is the smallest path.

### 6.7 Demo / teaching scripts

`ga_py/demo/hello_ga.py` (the §3.4 install-check) is the first one;
`demo/cga_objects.py` (§4.3, conformal objects and versors),
`demo/sta_spacetime.py` (causal character, observer splits, boosts and rotations) and
`demo/plate_pendulum.py` (§6.6, mechanics) follow the same pattern. Topical follow-ups
still pending: `demo/ega_basics.py`, `demo/pga_basics.py`, `demo/rotors_and_motors.py`,
etc. — minimal scripts demonstrating the `import ga_py` workflow on focused themes.

### 6.8 Documentation site

Sphinx + autodoc was deliberately deferred until docstrings exist (also not yet started).
The natural ordering when picked up: docstrings → autodoc → Sphinx site.

### 6.9 Excluded namespace `hd::ga::detail`

The scanner has an explicit allow-list (`TARGET_NAMESPACES = {"hd::ga", "hd::ga::ega",
"hd::ga::pga", "hd::ga::sta"}` in `ga_bindgen/src/scan.py`). Anything in `hd::ga::detail` is filtered out
at scan time and never reaches Python. This is intentional — `detail` contains tolerance
helpers (`safe_epsilon`), runtime guards (`check_division_by_zero`, `check_normalization`,
`check_unitization`) that the public API already calls, the `extended_testing_enabled()`
compile-time flag, and `fmt::formatter` specializations reached transitively through
`__str__`. None are part of the public C++ API and none belong in the Python surface.

If a `detail` helper later turns out to be useful from Python, the right move is **not**
to relax the scanner's allow-list — it's to **promote that specific symbol out of
`detail`** in the C++ library. `hd::ga::detail` is the universally-recognised C++ idiom
for "internal; subject to change without notice"; breaking that convention to suit a
binding generator would muddy the public surface for C++ users too.

### 6.10 Generic templates: forwarded in Python, or bound in C++?

Some `ga/` free functions are declared as fully generic forwarding templates,

```cpp
template <typename arg1, typename arg2> decltype(auto) ortho_proj3dp(arg1&&, arg2&&)
```

and the generator cannot type them: `manifest.json` records `param_types: ["arg1 &&",
"arg2 &&"]` with a `decltype(auto)` return, which the emitter's resolver has nothing to
map onto a nanobind signature. (The scanner *does* see them — `FUNCTION_TEMPLATE` is
collected beside `FUNCTION_DECL`. The obstacle is the generic form, not the template:
`project_onto` is a template too and is bound automatically, because it is templated on
the scalar type only and names concrete types in its signature.)

There are two ways to expose such a function, and the line between them is **whether the
C++ body is a one-line composition of already-bound primitives**:

| | forward in `python/ga_py/__init__.py` | bind in `src/bindings_projections.cpp` |
| --- | --- | --- |
| which | the bulk/weight contractions and expansions (16 in PGA), `sta.l_expand4ds` / `r_expand4ds` | the projection / antiprojection families (8 in PGA + `ega.ortho_proj3d` + `sta.ortho_proj4ds`), `dist{2,3}dp`, `try_unitize` |
| why | the Python wrapper IS the C++ body — `l_bulk_contract2dp(a, b)` is `rwdg(bulk_dual(a), b)` in both — so it cannot drift, and the bound `rwdg` / `wdg` / `dual` it composes cover every grade pair automatically | the body carries a threshold (`detail::by_weight_sq` divides only when `weight_nrm_sq > safe_epsilon²`), a guard (`is_simple` under `_HD_GA_EXTENDED_TEST_BLADE_TARGET`) or an `if constexpr` dispatch on the grade sum. A Python wrapper can only reproduce those by copying constants, and when it did, it drifted |
| cost | typed loosely in the stub: `(a: Any, b: Any) -> Any` | the operand pairs are hand-kept, one `def` per meaningful grade combination |

The second column used to be the first, and the two drifts are what moved it. Both are now
gates in `tests/test_projection_matrix.py`:

- an **ideal target** (`weight_nrm_sq = 1e-32`) keeps its weight, because the library
  divides only above `safe_epsilon²`; the Python wrapper divided whenever the weight was
  not exactly zero, putting the two results 10³² apart;
- a **non-blade target** throws, since it represents no subspace; the Python wrapper
  returned a plausible wrong answer.

Two gaps closed at the same time. **`try_unitize` was not bound at all** — it reports
whether it divided through a trailing `bool*` out-parameter, which has no nanobind
mapping — although the projection documentation tells the reader to call it on a result
for a canonical representative. In Python it returns `(object, unitized)`, and the derived
primitives keep their own type (`point3dp` in, `point3dp` out), so the *derived* overloads
are registered first: nanobind resolves in registration order, and a `vec3dp` overload
registered earlier would upcast the point and hand back a `vec3dp`. **`is_simple`
required its tolerance explicitly**, because the generator dropped default arguments;
since 2026-12-24 it binds them (section 4.5), and the hand-written one-argument form is
gone.

Adding a pair is one line. A pair that is missing shows up as a `TypeError`, not as a
wrong answer — which is the right failure direction, but it is a second place that has to
follow the library. The better end state is a declared pair list the emitter
instantiates from (one table in `emit_nanobind.py`, regenerated with everything else,
stubs typed by the generator); it subsumes this file and is deferred only because it
changes the generator.
