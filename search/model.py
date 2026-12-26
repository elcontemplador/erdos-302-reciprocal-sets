"""Experiments with the reciprocal-triple hypergraph."""

from collections import defaultdict
from math import gcd, isqrt


def triples(n):
    for v in range(2, isqrt(n) + 1):
        for u in range(1, min(v, n // v - v + 1)):
            if gcd(u, v) == 1:
                a, b, c = u * v, u * (u + v), v * (u + v)
                for k in range(1, n // c + 1):
                    yield k * a, k * b, k * c


def incidence(edges):
    inc = defaultdict(set)
    for i, edge in enumerate(edges):
        for x in edge:
            inc[x].add(i)
    return inc


def components(edges):
    inc = incidence(edges)
    while inc:
        vertices = [next(iter(inc))]
        take = set()
        while vertices:
            for i in inc.pop(vertices.pop(), ()):
                if i not in take:
                    vertices.extend(edges[i])
                    take.add(i)
        yield sorted(edges[i] for i in take)


def simplify(edges):
    forced = []
    while True:
        singles = {e[0] for e in edges if len(e) == 1}
        if singles:
            forced.extend(sorted(singles))
            edges = [e for e in edges if singles.isdisjoint(e)]
        pairs = {e for e in edges if len(e) == 2}
        if pairs:
            edges = [
                e
                for e in edges
                if len(e) < 3 or (e[:2] not in pairs and e[1:] not in pairs and e[::2] not in pairs)
            ]
        inc = incidence(edges)
        remove = set()
        for x, meet in inc.items():
            for y in edges[min(meet)]:
                if x != y and (meet < inc[y] or (meet == inc[y] and x > y)):
                    remove.add(x)
                    break
        if not remove:
            return sorted(edges), sorted(forced)
        edges = sorted({tuple(x for x in e if x not in remove) for e in edges})


def highs(edges, ip=False, timeout=30, log=False):
    import highspy as hi
    import numpy as np

    H = hi.Highs()
    H.setOptionValue("output_flag", log)
    H.setOptionValue("threads", 1)
    H.setOptionValue("time_limit", float(timeout))
    H.setOptionValue("mip_rel_gap", 0.0)
    vertices = sorted(incidence(edges))
    idx = {v: i for i, v in enumerate(vertices)}
    m = len(edges)
    n = len(vertices)
    H.addCols(n, np.ones(n), np.zeros(n), np.ones(n) if ip else np.full(n, np.inf), 0, [], [], [])
    flat = np.array([idx[x] for e in edges for x in e], np.int32)
    starts = np.cumsum([0] + [len(e) for e in edges], dtype=np.int32)
    H.addRows(m, np.ones(m), np.full(m, np.inf), len(flat), starts, flat, np.ones(len(flat)))
    if ip:
        H.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.uint8))
    return H, vertices
