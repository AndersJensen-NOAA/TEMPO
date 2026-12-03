#!/usr/bin/env python3
"""Compare the per-test times of two run_tempo_tests logs, test by test.

Usage: compare_times.py <run.log A> <run.log B>

Meant for the port vs PR 40 as submitted (e.g. <port build dir>/results.<job>/gpu_c40/run.log
vs <pr40 build dir>/results.<job>/gpu_c40/run.log). PR 40's log has fewer tests and no time
step in its labels, but its tests are the first ones of the port's, in the same order,
so the logs are matched line by line for as long as the test names agree.
"""
import re
import sys

LINE = re.compile(r'^(?P<label>.*?)\s+compute time:\s+(?P<sec>[0-9.Ee+-]+)\s*s\s*$')


def read(path):
    out = []
    with open(path) as f:
        for line in f:
            m = LINE.match(line.rstrip('\n'))
            if m:
                out.append((m.group('label').strip(), float(m.group('sec'))))
    return out


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a, b = read(sys.argv[1]), read(sys.argv[2])
    if not a or not b:
        sys.exit('no "compute time" lines in ' + (sys.argv[1] if not a else sys.argv[2]))
    print(f'A: {sys.argv[1]}\nB: {sys.argv[2]}\n')
    print(f'{"test (label from A)":52s} {"A (s)":>10s} {"B (s)":>10s} {"A/B":>7s}')
    sa = sb = 0.0
    n = 0
    for (la, ta), (lb, tb) in zip(a, b):
        if la.split()[0] != lb.split()[0]:
            break
        n += 1
        sa += ta
        sb += tb
        ratio = f'{ta / tb:7.2f}' if tb > 0 else '      -'
        print(f'{la[:52]:52s} {ta:10.4f} {tb:10.4f} {ratio}')
    ratio = f'{sa / sb:7.2f}' if sb > 0 else '      -'
    print(f'{"total of the " + str(n) + " shared tests":52s} {sa:10.4f} {sb:10.4f} {ratio}')
    if n < min(len(a), len(b)):
        print(f'\n(only in A: {len(a) - n} tests; only in B: {len(b) - n} tests)')


if __name__ == '__main__':
    main()
