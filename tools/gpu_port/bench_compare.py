#!/usr/bin/env python3
"""Compare two tile_bench_state.bin files written by tile_bench.

Usage: bench_compare.py <reference.bin> <test.bin>

Prints, for each field, how many values differ and the largest absolute and
relative difference (relative to the largest magnitude of that field in the
reference, so values near zero don't dominate). Exit status 0 when the files
are identical, 1 when they differ, 2 when they can't be compared.
"""
import struct
import sys
from array import array

try:
    import numpy as np
except ImportError:  # plain Python is slower but needs nothing installed
    np = None

FIELDS = ["t", "qv", "qc", "qr", "qi", "qs", "qg", "ni", "nr", "nc", "nwfa",
          "nifa", "ng", "qb"]
PRECIP = ["rain_precip", "snow_precip", "graupel_precip"]


def read(path):
    with open(path, "rb") as f:
        head = f.read(16)
        ni, nj, nz, nfield = struct.unpack("<4i", head)
        if nfield != len(FIELDS):
            sys.exit(f"{path}: {nfield} fields, expected {len(FIELDS)}")
        raw = f.read()
    if np is not None:
        data = np.frombuffer(raw, dtype="<f8")
    else:
        data = array("d")
        data.frombytes(raw)
        if sys.byteorder != "little":
            data.byteswap()
    n3 = ni * nz * nj
    n2 = ni * nj
    if len(data) != len(FIELDS) * n3 + len(PRECIP) * n2:
        sys.exit(f"{path}: unexpected size for {ni} x {nj} x {nz}")
    out = {}
    for k, name in enumerate(FIELDS):
        out[name] = data[k * n3:(k + 1) * n3]
    base = len(FIELDS) * n3
    for k, name in enumerate(PRECIP):
        out[name] = data[base + k * n2:base + (k + 1) * n2]
    return (ni, nj, nz), out


def main():
    if len(sys.argv) != 3:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    shape_a, a = read(sys.argv[1])
    shape_b, b = read(sys.argv[2])
    if shape_a != shape_b:
        print(f"different tiles: {shape_a} vs {shape_b}")
        return 2
    ndiff_files = 0
    print(f"{'field':16s} {'differ':>9s} {'of':>9s} {'max abs':>10s} {'max rel':>10s}")
    for name in FIELDS + PRECIP:
        x, y = a[name], b[name]
        if np is not None:
            d = np.abs(x - y)
            n, dmax, scale = int(np.count_nonzero(d)), float(d.max()), float(np.max(np.abs(x)))
        else:
            n, dmax, scale = 0, 0.0, 0.0
            for p, q in zip(x, y):
                if p != q:
                    n += 1
                    dmax = max(dmax, abs(p - q))
                scale = max(scale, abs(p))
        scale = scale or 1.0
        if n:
            ndiff_files += 1
        print(f"{name:16s} {n:9d} {len(x):9d} {dmax:10.3e} {dmax / scale:10.3e}")
    if ndiff_files == 0:
        print("RESULT: BIT-FOR-BIT")
        return 0
    print(f"RESULT: DIFFERENT ({ndiff_files} fields)")
    return 1


if __name__ == "__main__":
    sys.exit(main())
