"""Finite checks for APPLICATIONS.md. Run with python -B cuts.py.

All 1,024 labelled 3-uniform hypergraphs on five vertices are considered.
Labelling the vertices in order covers every possible order. These tests
concern the discrete steps only. They do not prove any asymptotic estimate.
"""

import itertools as it
from collections import Counter
from fractions import Fraction

N = 5
TRIPLES = [sum(1 << v for v in group) for group in it.combinations(range(N), 3)]
MASKS = range(1 << N)
SIZE = [x.bit_count() for x in MASKS]
PREFIX = [(1 << i) - 1 for i in range(N + 1)]


def audit(edges):
    # Each bit represents a vertex. The lowest bit of an edge is its first.
    boundary = [sum({x & -x for x in edges if x & p and x & ~p}) for p in PREFIX]
    width = max(SIZE[b] for b in boundary)
    counts = [sum(x & e == e for e in edges) for x in MASKS]
    legal = [x for x in MASKS if not counts[x]]
    f = max(SIZE[x] for x in legal)
    maxima = [x for x in legal if SIZE[x] == f]
    totals = Counter()

    # Check every ordered pair of maxima, updating by removals before adds.
    for A, D in it.product(maxima, repeat=2):
        totals["maximum pairs"] += 1
        prev = A
        added = removed = 0
        for p, B in zip(PREFIX, boundary):
            u = ((A & ~p) | (D & p)) & ~B
            assert not counts[u] and SIZE[u] >= f - 2 * width
            assert SIZE[prev & u] >= f - 2 * width - 1
            assert SIZE[prev & ~u] <= 1
            assert not (added & u & ~prev) and not (removed & prev & ~u)
            added |= u & ~prev
            removed |= prev & ~u
            prev = u
        assert prev == D
        assert SIZE[added] + SIZE[removed] <= 2 * N

    # Exact-size argument. Verify the image and the multiplicity bound
    # for every r = low + width < f. No activity needs to be selected.
    for low in range(f - width):
        r = low + width
        images = Counter()
        for A, D in it.product(legal, repeat=2):
            if not (SIZE[A] <= r < SIZE[D]):
                continue
            totals["counting pairs"] += 1
            i = next(i for i, p in enumerate(PREFIX) if SIZE[(A & ~p) | (D & p)] == r)
            p, B = PREFIX[i], boundary[i]
            u = ((A & ~p) | (D & p)) & ~B
            v = ((D & ~p) | (A & p)) & ~B
            assert low <= SIZE[u] <= low + width
            assert not counts[u] and not counts[v]
            assert 0 <= SIZE[A] + SIZE[D] - SIZE[u] - SIZE[v] <= 2 * width
            images[i, u, v] += 1
        assert max(images.values(), default=0) <= 4**width

    # The envelope is piecewise linear with breakpoints whose denominators
    # are at most the number of edges. Test them and the endpoints exactly.
    for k in range(len(edges) + 1):
        totals["budgets"] += 1
        best = max(SIZE[x] for x in MASKS if counts[x] <= k)
        _, a, b = min(
            (Fraction(max(SIZE[x] * b + a * (k - counts[x]) for x in MASKS), b), a, b)
            for b in range(1, max(1, len(edges)) + 1)
            for a in range(b + 1)
        )
        score = [SIZE[x] * b - a * counts[x] for x in MASKS]
        val = max(score)
        assert best * b <= val + k * a <= (best + 2 * width + 1) * b
        if not a:
            assert best == N
            continue
        priced = [x for x in MASKS if score[x] == val]
        left = [x for x in priced if counts[x] <= k]
        right = [x for x in priced if counts[x] >= k]
        assert left and right
        for A, D in it.product(left, right):
            valid = False
            for p, B in zip(PREFIX, boundary):
                totals["priced cuts"] += 1
                u = (A & ~p) | (D & p)
                m = counts[A & ~p] + counts[D & p]
                assert abs(SIZE[u] * b - a * m - val) <= width * b
                assert counts[u & ~B] <= m
                if m <= k and a * (k - m) <= b:
                    valid = True
                    assert SIZE[u & ~B] * b >= val + k * a - (2 * width + 1) * b
            assert valid
    return totals


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    stats = Counter()
    for mask in range(1 << len(TRIPLES)):
        edges = [e for i, e in enumerate(TRIPLES) if mask >> i & 1]
        stats.update(audit(edges))
        stats["graphs"] += 1
    assert stats == {
        "graphs": 1024,
        "maximum pairs": 16986,
        "budgets": 6144,
        "priced cuts": 243840,
        "counting pairs": 72564,
    }
    print("PASS", dict(stats))


if __name__ == "__main__":
    main()
