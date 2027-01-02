#!/usr/bin/env python3
"""Check, and on request restore, the order of the #include lines.

The rule, for every C++ file:

    1. the C++ standard library's headers,
    2. the other libraries' (fmt, Eigen, doctest, nanobind, ...),
    3. this project's own,

an empty line between two of these classes, and one before the first and after the last
#include. clang-format then sorts inside each block and moves nothing across an empty line
(IncludeBlocks: Preserve).

    python3 ga_test/utilities/check_include_order.py                 # this repository
    python3 ga_test/utilities/check_include_order.py --fix [file ...]
    python3 <here> --root <another repository> [--skip <folder> ...]

The check takes about a second and lists each file with the lines that break the rule;
exit status 1 if there is one. --fix moves the lines, with the comments that belong to
them, and runs clang-format over what it changed. Without files: every C++ file git tracks.

What the rule leaves alone:

- several blocks of this project's own headers, kept apart on purpose and in their order;
- a comment on a line of its own above an #include starts a block of its own, which is
  why a class may have more than one where the later ones carry such a comment;
- system headers (<unistd.h>, <intrin.h>, ...), counted with the lines around them, and
  every #include inside an #if: they stay where they are;
- an #include after code (a formatter that needs the types complete, at a file's end) is
  ordered among its neighbors only.

A preprocessor line between two #includes (a #define the next header reads) is never
crossed: where that leaves classes out of order, the file is listed and moved by hand.
"""
import argparse
import os
import re
import subprocess
import sys

CXX = set("""
algorithm any array atomic barrier bit bitset cassert cctype cerrno cfenv cfloat charconv
chrono cinttypes climits clocale cmath codecvt compare complex concepts condition_variable
contracts coroutine csetjmp csignal cstdarg cstddef cstdint cstdio cstdlib cstring ctime
cuchar cwchar cwctype debugging deque exception execution expected filesystem flat_map
flat_set format forward_list fstream functional future generator hazard_pointer hive
initializer_list inplace_vector iomanip ios iosfwd iostream istream iterator latch limits
linalg list locale map mdspan memory memory_resource meta mutex new numbers numeric
optional ostream print queue random ranges ratio rcu regex scoped_allocator semaphore set
shared_mutex simd source_location span spanstream sstream stack stacktrace stdexcept
stdfloat stop_token streambuf string string_view strstream syncstream system_error
text_encoding thread tuple type_traits typeindex typeinfo unordered_map unordered_set
utility valarray variant vector version
assert.h ctype.h errno.h fenv.h float.h inttypes.h iso646.h limits.h locale.h math.h
setjmp.h signal.h stdarg.h stddef.h stdint.h stdio.h stdlib.h string.h time.h
""".split())
SYSTEM = re.compile(r"^(sys|mach|arpa|netinet)/|^(unistd|execinfo|dlfcn|cxxabi|pthread|sched"
                    r"|fcntl|poll|intrin|immintrin|arm_neon|arm_sve|[Ww]indows|io|direct"
                    r"|process|psapi)\.h$")
LIBRARY = re.compile(r"^(fmt|nanobind|nlohmann|Eigen|doctest|readline|sol|emscripten)/"
                     r"|^(pugixml|lua|lauxlib|lualib|Python)\b|^Q[A-Zt]\w*$")
INCLUDE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]')
NAMES = {1: "a C++ header", 2: "a library's header", 3: "a header of our own"}


def kind(line):
    """1 C++, 2 another library, 3 our own, 0 a system header"""
    q, h = INCLUDE.match(line).groups()
    if q == "<" and h in CXX:
        return 1
    if SYSTEM.search(h):
        return 0
    return 2 if LIBRARY.search(h) else 3


def segments(lines):
    """Runs of #include lines outside #if with nothing but comments and empty lines
    between them: [first line, last line] with the comments that belong to them, and
    whether code (True) or a preprocessor line (False) separates a run from the last."""
    out, depth, start, last, comment, code = [], 0, None, None, None, True
    block_comment = False

    def close():
        nonlocal start, last
        if start is not None:
            out.append((start, last, sep))
        start = last = None

    sep = True
    for i, line in enumerate(lines):
        s = line.strip()
        if block_comment or s.startswith("/*"):
            if comment is None:
                comment = i
            block_comment = "*/" not in s
            continue
        if INCLUDE.match(line) and depth == 0:
            if start is None:
                # a comment that opens the file is the file's, not its first #include's
                start, sep = comment or i, code
                code = False
            last, comment = i, None
        elif s.startswith("//"):
            # indented, right under an #include: the rest of its trailing comment
            if last == i - 1 and line[:1].isspace():
                last = i
            elif comment is None:
                comment = i
        elif not s:
            comment = None
        else:
            close()
            comment = None
            if s.startswith("#"):
                if re.match(r"#\s*if", s):
                    depth += 1
                elif re.match(r"#\s*endif", s):
                    depth = max(0, depth - 1)
            elif depth == 0:
                code = True
    close()
    return out


def units(lines):
    """The blocks of a segment as [class, lines, starts with a comment of its own], a
    block of several classes taken apart."""
    out = []
    for block in re.split(r"\n(?:[ \t]*\n)+", "\n".join(lines)):
        items, lead = [], []
        for line in block.split("\n"):
            if INCLUDE.match(line):
                items.append([kind(line), lead + [line], bool(lead)])
                lead = []
            elif items and line[:1].isspace() and not lead:
                items[-1][1].append(line)
            else:
                lead.append(line)
        if not items:  # a comment by itself: with what follows
            out.append([None, lead, True])
            continue
        known = [k for k, _, _ in items if k] or [1]
        prev = None
        for it in items:  # a system header goes with the line before it
            it[0] = prev = it[0] or prev or known[0]
        if lead:
            items[-1][1] += lead
        for k in (1, 2, 3):
            part = [it for it in items if it[0] == k]
            if part:
                out.append([k, [x for it in part for x in it[1]], part[0][2]])
    for a, b in zip(out, out[1:]):
        if a[0] is None:
            b[1][:0], b[2] = a[1] + [""], True
    return [u for u in out if u[0] is not None] or None


def ordered(lines):
    us = units(lines)
    if us is None:
        return lines
    done = []
    for k in (1, 2, 3):
        for u in (u for u in us if u[0] == k):
            if k < 3 and done and done[-1][0] == k and not u[2]:
                done[-1][1] += u[1]
            else:
                done.append([k, list(u[1])])
    return "\n\n".join("\n".join(u[1]) for u in done).split("\n")


def findings(lines):
    """[(line number, what is wrong)]"""
    bad, before = [], 0
    for start, last, sep in segments(lines):
        if start > 0 and lines[start - 1].strip():
            bad.append((start + 1, "no empty line before the includes"))
        if last + 1 < len(lines) and lines[last + 1].strip():
            bad.append((last + 1, "no empty line after the includes"))
        highest = 0 if sep else before
        prev = None  # the class of the #include right above, None after an empty line
        for i in range(start, last + 1):
            if not lines[i].strip():
                prev = None
            if not INCLUDE.match(lines[i]):
                continue
            k = kind(lines[i])
            if not k:
                continue
            if k < highest:
                bad.append((i + 1, f"{NAMES[k]} after {NAMES[highest]}"))
            elif prev and k != prev:
                bad.append((i + 1, f"no empty line between {NAMES[prev]} and {NAMES[k]}"))
            highest, prev = max(highest, k), k
        before = highest
        if not bad and ordered(lines[start:last + 1]) != lines[start:last + 1]:
            bad.append((start + 1, "one class of headers in several blocks"))
    return bad


def fix(lines):
    for start, last, _ in reversed(segments(lines)):
        new = ordered(lines[start:last + 1])
        if last + 1 < len(lines) and lines[last + 1].strip():
            new = new + [""]
        if start > 0 and lines[start - 1].strip():
            new = [""] + new
        lines = lines[:start] + new + lines[last + 1:]
    return lines


def main():
    here = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--fix", action="store_true", help="move the lines into order")
    ap.add_argument("--root", default=here, help="the repository (default: this one)")
    ap.add_argument("--skip", action="append", default=[], help="a folder to leave out")
    a = ap.parse_args()
    if a.files:
        files = [os.path.abspath(f) for f in a.files]
    else:
        out = subprocess.run(["git", "-C", a.root, "ls-files", "*.hpp", "*.h", "*.cpp"],
                             capture_output=True, text=True, check=True).stdout
        skip = tuple(s.rstrip("/") + "/" for s in a.skip)
        files = [os.path.join(a.root, f) for f in out.splitlines()
                 if not (skip and f.startswith(skip))]
    bad = changed = 0
    for path in files:
        with open(path, encoding="utf-8", newline="") as f:
            text = f.read()
        lines = text.split("\n")
        found = findings(lines)
        if found and a.fix:
            with open(path, "w", encoding="utf-8", newline="") as f:
                f.write("\n".join(fix(lines)))
            subprocess.run(["clang-format", "-i", path], check=True)
            changed += 1
            with open(path, encoding="utf-8", newline="") as f:
                found = findings(f.read().split("\n"))
        if found:
            bad += 1
            for n, what in found[:3]:
                print(f"{os.path.relpath(path, a.root)}:{n}: {what}")
    print(f"{len(files)} files, " + (f"{changed} changed, " if a.fix else "") +
          f"{bad} against the rule")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
