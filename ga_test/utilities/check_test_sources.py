#!/usr/bin/env python3
"""Two properties of the test sources that no build notices when they are lost.

1. Every test header (ga_test/src/*.hpp) compiles ALONE. The test programs include the
   library, doctest and their using-directives before the headers, so a header that
   leaves one of them out still builds -- but an IDE reads it on its own and marks every
   name it cannot find.
2. The generated cross-checks (ga_<alg>_crosscheck_test.hpp) are what their generator
   writes for the library as it is. An overload added without regenerating them is not
   cross-checked, and one the generator cannot handle stops it -- which nobody sees until
   somebody runs it again.

Usage (from anywhere in the repository):

    python3 ga_test/utilities/check_test_sources.py             # both, some 20 s
    python3 ga_test/utilities/check_test_sources.py ga_test/src/ga_pga3dp_test.hpp ...
                                                                # these headers alone
    python3 ga_test/utilities/check_test_sources.py --staged    # the commit hook's part

The headers are checked on demand only: run it from time to time, and after adding a test
header. --staged is the second check alone, on the STAGED content (exported to a temporary
folder), where a products or basics header, a cross-check or the generator is staged;
.githooks/pre-commit calls it.

The headers need a compiler with C++23 (clang++ or g++; CXX overrides the choice) that
finds doctest and fmt, the cross-checks ga_bindgen/.venv with libclang. What is missing is
skipped with a message, never counted as a failure.

Exit: 0, or 1 when a header does not compile alone or a cross-check is out of date.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = "ga_test/src"
GENERATOR = "ga_test/utilities/gen_crosscheck_tests.py"
# what the cross-checks are generated from, and by
GENERATED_FROM = re.compile(r"^(ga/\w+/ga_\w+_ops_(products|basics)\.hpp"
                            r"|ga_test/src/ga_\w+_crosscheck_test\.hpp"
                            r"|ga_test/utilities/gen_crosscheck_tests\.py)$")
COMPILERS = ("/opt/homebrew/opt/llvm/bin/clang++", "/usr/local/opt/llvm/bin/clang++",
             "clang++-23", "g++-16", "clang++", "g++")
INCLUDE_DIRS = ("/opt/homebrew/include", "/usr/local/include")
FLAGS = ["-std=c++23", "-fsyntax-only", "-w", "-DFMT_HEADER_ONLY=1",
         "-D_HD_GA_EXTENDED_TEST_DIV_BY_ZERO", "-D_HD_GA_EXTENDED_TEST_BLADE_TARGET"]


def note(text):
    print(f"check_test_sources: {text}", file=sys.stderr)


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True,
                          text=True, check=True).stdout


def find_compiler():
    """the command that compiles a header alone, or None"""
    system = [f"-isystem{d}" for d in INCLUDE_DIRS if Path(d).is_dir()]
    probe = ("#include <mdspan>\n#include \"doctest/doctest.h\"\n"
             "#include \"fmt/format.h\"\nstd::dextents<int, 2> x;\n")
    own = os.environ.get("CXX")
    for name in ((own,) if own else COMPILERS):
        path = shutil.which(name)
        if not path:
            continue
        cmd = [path, *FLAGS, *system]
        if subprocess.run([*cmd, "-x", "c++", "-"], input=probe, text=True,
                          capture_output=True).returncode == 0:
            return cmd
    return None


def check_headers(names):
    """number of test headers that do not compile alone, None when not checked"""
    cmd = find_compiler()
    if not cmd:
        note("no C++23 compiler that finds doctest and fmt -- headers NOT checked")
        return None

    def alone(name):
        r = subprocess.run([*cmd, "-x", "c++", "-I", str(ROOT), "-"], cwd=ROOT / SRC,
                           input=f'#include "{ROOT / SRC / name}"\n', text=True,
                           capture_output=True)
        return name, r.returncode, r.stderr

    bad = 0
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 4) - 2)) as pool:
        for name, code, err in pool.map(alone, names):
            if code == 0:
                continue
            bad += 1
            lines = [l for l in err.splitlines() if "error:" in l]
            print(f"{SRC}/{name} does not compile alone ({len(lines)} errors):")
            for l in lines[:3]:
                print("    " + l.replace(str(ROOT) + "/", ""))
    if bad:
        print("Include what the header uses, and state its using-directives, as the other "
              "test headers do.")
    return bad


def check_generated(tree):
    """1 when the cross-checks are not what the generator writes, None when not checked"""
    venv = ROOT / "ga_bindgen/.venv"
    python = next((p for p in (venv / "bin/python", venv / "Scripts/python.exe")
                   if p.exists()), None)
    if not python or subprocess.run([str(python), "-c", "import clang.cindex"],
                                    capture_output=True).returncode != 0:
        note("ga_bindgen/.venv with libclang not found -- cross-checks NOT checked")
        return None
    if not shutil.which("clang-format"):
        note("clang-format not found -- cross-checks NOT checked")
        return None
    r = subprocess.run([str(python), str(tree / GENERATOR), "--check"],
                       capture_output=True, text=True)
    if r.returncode == 0:
        return 0
    stale = [l for l in r.stdout.splitlines() if l.startswith("OUT OF DATE")]
    if stale:
        print(f"the generated cross-checks are not current. {stale[0]}")
        print(f"Regenerate them: ga_bindgen/.venv/bin/python {GENERATOR}")
    else:
        print(f"{GENERATOR} stops with an error:")
        for l in (r.stderr or r.stdout).strip().splitlines()[-3:]:
            print("    " + l)
    return 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--staged", action="store_true",
                    help="the cross-checks alone, on the staged content")
    ap.add_argument("headers", nargs="*", help="only these test headers")
    a = ap.parse_args()

    if not a.staged:
        names = ([Path(h).name for h in a.headers] or
                 sorted(p.name for p in (ROOT / SRC).glob("*.hpp")))
        bad = check_headers(names)
        if bad == 0:
            print(f"{len(names)} test headers compile alone")
        old = None if a.headers else check_generated(ROOT)
        if old == 0:
            print("the generated cross-checks are current")
        return 1 if bad or old else 0

    staged = git("diff", "--cached", "--name-only", "--no-renames", "-z").split("\0")
    if not any(GENERATED_FROM.match(f) for f in staged):
        return 0
    with tempfile.TemporaryDirectory(prefix="ga_staged_") as tmp:
        tree = Path(tmp).resolve()
        git("checkout-index", "--all", f"--prefix={tree}/")
        return 1 if check_generated(tree) else 0


if __name__ == "__main__":
    sys.exit(main())
