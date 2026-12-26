"""Exact cross-check of a proposed position-dependent pair schedule."""

import sys
from bisect import bisect_left
from itertools import combinations_with_replacement
from pathlib import Path

from overshoot import F, Q, Z, bonus, constants, floor, inspect


def require(condition, why):
    if not condition:
        raise ValueError(why)


def regions(data, left, right):
    previous = left
    for a, b, r in data:
        require(all(type(v) is int for v in (a, b, r)), "integer expected")
        require(a == previous and a < b <= right and r > 1, "partition or threshold")
        previous = b
    require(previous == right, "missing endpoint")


def check(rows, cells, shift=False):
    regions(rows, 0, 166666)
    regions(cells, 500000, 1000000)
    thresholds = [r for a, b, r in rows]
    require(thresholds == sorted(thresholds), "threshold order")
    endpoints = [b for a, b, r in rows]
    stats = [0, 0, 0, 0]
    for (a, b, s), (c, d, t) in combinations_with_replacement(cells, 2):
        # x,y are the positions of even partners. The offer position is
        # xy/(x+y). Depth in millionths is min(2xy/(x+y)-1/2,1/2-xy/(x+y))
        # in normalized coordinates. The two lower bounds use opposite corners.
        u = F(2 * a * c, a + c) - 500000
        v = 500000 - F(b * d, b + d)
        depth = min(u, v)
        j = bisect_left(endpoints, depth)
        if j == len(endpoints):
            stats[2] += 1
            continue
        r = thresholds[j]
        k = 0
        while r * Z**k < max(s, t):
            k += 1
        require(min(s, t) * Z**k <= r, "no common integer shift")
        if k == 0:
            stats[0] += 1
        elif Z * s * t <= r * r:
            stats[1] += 1
        else:
            require(shift, "pair threshold product is too large")
            stats[3] += 1
    return stats


def evaluate(rows, cells, shift=False):
    print("individual, product, irrelevant, extra shifts", check(rows, cells, shift))
    aux = constants()
    savings = {r: bonus(r, aux) for r in sorted(set(r for a, b, r in cells))}
    old = sum(F(3 * (b - a), 1000000 * r) for a, b, r in rows)
    first = sum(F(b - a, 2000000 * r) for a, b, r in cells)
    new = sum(F((b - a) * (Q - savings[r]), 2000000 * Q * r) for a, b, r in cells)
    print("thresholds", len(savings), "costs", float(old), float(first), float(new))
    return floor((old - new) * 10**22)


if __name__ == "__main__":
    rows = inspect(Path(sys.argv[1]))
    cells = inspect(Path(sys.argv[2]))
    change = evaluate(rows, cells, "--shift" in sys.argv)
    print("saving", change)
    print("conditional total above 5/8", int(sys.argv[3]) + change)
