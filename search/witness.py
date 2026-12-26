"""Cheap primal search. A covering set is always checked directly."""

import random
import time
from itertools import combinations

from model import components, incidence, simplify, triples


def minimum_small(g):
    verts = sorted(incidence(g))
    for k in range(len(verts) + 1):
        for S in combinations(verts, k):
            s = set(S)
            if all(not s.isdisjoint(e) for e in g):
                return s


def local_search(edges, start, timeout, target=0, seed=10):
    t0 = time.perf_counter()
    rng = random.Random(seed)
    inc = incidence(edges)
    sol = set(start) & set(inc)
    W = [1] * len(edges)
    rem = [len(sol.intersection(e)) for e in edges]
    holes = {i for i, t in enumerate(rem) if not t}
    last = {x: -1 for x in inc}

    def add(x):
        sol.add(x)
        for i in inc[x]:
            if rem[i] == 0:
                holes.remove(i)
            rem[i] += 1

    def remove(x):
        sol.remove(x)
        for i in inc[x]:
            rem[i] -= 1
            if rem[i] == 0:
                holes.add(i)

    def loss(x):
        return sum(W[i] for i in inc[x] if rem[i] == 1)

    def gain(x):
        return sum(W[i] for i in inc[x] if not rem[i])

    while holes:
        e = edges[next(iter(holes))]
        add(max(e, key=gain))
    best = sol.copy()
    age = 0
    tabu = None

    def out():
        assert all(not best.isdisjoint(e) for e in edges)
        return best

    while time.perf_counter() - t0 < timeout:
        age += 1
        if not holes:
            if len(sol) < len(best):
                best = sol.copy()
            if len(best) <= target:
                return out()
            x = min(sol, key=lambda x: (loss(x), last[x]))
            remove(x)
            last[x] = age
        else:
            cands = rng.sample(tuple(sol), min(len(sol), 35))
            x = min((x for x in cands if x != tabu), key=lambda x: (loss(x), last[x]))
            remove(x)
            last[x] = age
            e = edges[rng.choice(tuple(holes))]
            a = max((v for v in e if v != x), key=lambda v: (gain(v), -last[v]))
            add(a)
            last[a] = age
            tabu = a
            for i in holes:
                W[i] += 1
            if age % 5000 == 0:
                W = [w // 2 + 1 for w in W]
    return out()


def make(n, init, target, dt=0.5):
    edges = sorted(triples(n))
    forced = set()
    # Full reduction for a good start.
    simple, fc = simplify(edges)
    forced.update(fc)
    G = sorted(components(simple), key=len, reverse=True)
    for small in G[1:]:
        assert len(incidence(small)) < 24
        forced.update(minimum_small(small))
    A = local_search(G[0], init, dt, target - len(forced), seed=n)
    D = forced | A
    if all(not init.isdisjoint(e) for e in edges) and len(init) < len(D):
        D = set(init)
    assert all(not D.isdisjoint(e) for e in edges)
    return D
