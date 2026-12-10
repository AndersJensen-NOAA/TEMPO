#!/usr/bin/env python3
"""Compare two bfb_run.sh output directories.

Usage: bfb_compare.py <reference_dir> <test_dir>

Exit status is 0 only when every output file present in both directories is
identical and neither directory has files the other lacks. Comment lines
(starting with '#') and wall-clock timing lines are ignored. For files that
differ, the largest absolute and relative difference over all numbers is
reported so near-misses (reordered sums) can be told from real changes.
"""
import math
import sys
from pathlib import Path


def physics_lines(path):
    """Lines that carry results: drops '#' comment lines and wall-clock
    timing lines, which the GPU branch's tests add and which never match."""
    return [
        line
        for line in path.read_text().split("\n")
        if not line.lstrip().startswith("#") and "compute time" not in line
    ]


def numbers(path):
    vals = []
    for line in physics_lines(path):
        for tok in line.split():
            try:
                vals.append(float(tok))
            except ValueError:
                vals.append(tok)
    return vals


def compare(a, b):
    va, vb = numbers(a), numbers(b)
    if len(va) != len(vb):
        return f"different shape ({len(va)} vs {len(vb)} tokens)"
    max_abs = max_rel = 0.0
    ndiff = 0
    for x, y in zip(va, vb):
        if x == y:
            continue
        ndiff += 1
        if isinstance(x, str) or isinstance(y, str):
            return f"text differs: {x!r} vs {y!r}"
        if math.isnan(x) or math.isnan(y):
            return "NaN mismatch"
        d = abs(x - y)
        max_abs = max(max_abs, d)
        scale = max(abs(x), abs(y))
        if scale > 0:
            max_rel = max(max_rel, d / scale)
    return f"{ndiff} values differ, max abs {max_abs:.3e}, max rel {max_rel:.3e}"


def main():
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    ref, new = (Path(p) / "output" for p in sys.argv[1:3])
    ref_files = {p.name for p in ref.glob("*.txt")}
    new_files = {p.name for p in new.glob("*.txt")}
    if not ref_files or not new_files:
        for d, files in ((ref, ref_files), (new, new_files)):
            if not files:
                print(f"no output files in {d} (give the run directories that hold output/)")
        print("RESULT: NOT COMPARED")
        return 2
    ok = True
    for name in sorted(ref_files - new_files):
        print(f"only in reference: {name}")
        ok = False
    for name in sorted(new_files - ref_files):
        print(f"only in test:      {name}")
        ok = False
    ndiff = 0
    for name in sorted(ref_files & new_files):
        a, b = ref / name, new / name
        if physics_lines(a) != physics_lines(b):
            ndiff += 1
            ok = False
            print(f"DIFFERS {name}: {compare(a, b)}")
    common = len(ref_files & new_files)
    print(f"{common - ndiff}/{common} shared files bit-for-bit identical")
    print("RESULT: BIT-FOR-BIT" if ok else "RESULT: DIFFERENT")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
