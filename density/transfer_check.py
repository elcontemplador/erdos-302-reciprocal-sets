"""Verify the conditional numerical improvement for problem 302.

Run python -B transfer_check.py rows_final.json shift.json
with unpacked.py in the same directory. Requires Python's standard library.
The prior per-count loss inputs remain assumptions.
"""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil, factorial, floor
from pathlib import Path

from unpacked import Q, exp, score, setup

UNIT = 10**22
BASE = 5954580153067979419


def partition(data, start, end):
    for a, b, r in data:
        assert all(type(v) is int for v in (a, b, r))
        assert a == start and a < b and r > 1
        start = b
    assert start == end


def shifts(rows, cells):
    partition(rows, 0, 166666)
    partition(cells, 500000, 1000000)
    assert len(rows) == 196
    assert all(r[2] <= s[2] for r, s in zip(rows, rows[1:]))
    # Enumerate reciprocal positions in millionths with all endpoints closed.
    # The two branches project to [2/(500000+h),2/(500000+l)] and
    # [1/(500000-l),1/(500000-h)]. Partner range [1/b+1/d,1/a+1/c].
    hist = Counter()
    uses = Counter()
    powers = [(127**k, 100**k) for k in range(32)]
    for (a, b, s), (c, d, t) in combinations_with_replacement(cells, 2):
        bound = None
        for l, h, r in rows:
            i = (b + d) * (500000 + l) - 2 * b * d
            j = (a + c) * (500000 + h) - 2 * a * c
            u = (b + d) * (500000 - h) - b * d
            v = (a + c) * (500000 - l) - a * c
            if not ((i <= 0 <= j) or (u <= 0 <= v)):
                continue
            if (i < 0 < j) or (u <= 0 < v):
                uses["nonempty"] += 1
            else:
                uses["closure only"] += 1
            if bound is None or r < bound:
                bound = r
        if bound is None:
            hist["irrelevant"] += 1
            continue
        # Find all admissible shifts in the test range, including k=0.
        ok = [
            k
            for k, (p, q) in enumerate(powers)
            if max(s, t) * q <= bound * p and min(s, t) * p <= bound * q
        ]
        assert ok, (a, c, s, t, bound)
        hist[min(ok)] += 1
    print("Least shifts", hist, "row overlaps", uses, flush=True)


def flow(old):
    # Check time constants and the old-kernel assumption numerically.
    time = F(8713, 1000)
    cap = ceil(time * F(6, 5)) + 28
    assert cap == 39 and exp(time)[0] > 6000
    err = F(3, 10**8)
    assert err > F(1, 6000**2) + F(1, 10**12)
    a, b = F(100001197, 100000000), F(49999997, 49998800)
    assert a == 1 + F(12, 10**6) - err
    assert b * F("0.499988") == F(1, 2) - err
    cut = 346
    g = a**784
    maximum = g * b ** (cut - cap)
    # Direct Taylor bound for P(Y=0), Y~Poisson(395), no approximate
    # Poisson recurrence. Bound the penalty polynomial by exact arithmetic.
    e395 = sum(F(395**n, factorial(n)) for n in range(1050))
    penalty_poly = F(0)
    for n in range(cut):
        gap = maximum - g * b ** max(0, n - cap)
        assert gap >= 0
        penalty_poly += gap * F(395**n, factorial(n))
    vol = F(3 * 166666, 4000000)
    core = old + F(BASE, UNIT)
    exact_lower = (maximum - 1) * core - vol * penalty_poly / e395
    assert floor(exact_lower * UNIT) >= 118713376458118920
    print("Direct Taylor gain >=", floor(exact_lower * UNIT), flush=True)
    # Also recover the published weaker number using its prescribed grids.
    assert exp(F(1, 2))[0] * F(606530660, 10**9) > 1
    grid = 10**205
    mass = ceil(F(606530660, 10**9) ** 790 * grid)
    rounded = 0
    for n in range(cut):
        gap = maximum - g * b ** max(0, n - cap)
        rounded += ceil(10**20 * gap) * mass
        mass = ceil(F(395 * mass, n + 1))
    shown = (F(floor(10**20 * maximum), 10**20) - 1) * core - vol * F(rounded, grid * 10**20)
    assert floor(shown * UNIT) == 118713376458118920
    return floor(shown * UNIT)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows, cells = (json.loads(Path(arg).read_text("ascii")) for arg in sys.argv[1:])
    shifts(rows, cells)
    old = sum(F(3 * (b - a), 1000000 * r) for a, b, r in rows)
    extra = flow(old)
    weights = Counter()
    for a, b, s in cells:
        weights[s] += b - a
    assert sum(weights.values()) == 500000
    aux = setup()
    new = sum(F(length * (Q - score(s, *aux)), 2000000 * Q * s) for s, length in weights.items())
    drop = floor((old - new) * UNIT)
    assert drop == 566580157767461933
    total = BASE + drop + extra
    assert total == 6639873687293560272
    print("thresholds", len(weights), "cost reduction", drop, "flow gain", extra)
    print("conditional lower bound, units of 1e-22:", 5 * UNIT // 8 + total)


if __name__ == "__main__":
    main()
