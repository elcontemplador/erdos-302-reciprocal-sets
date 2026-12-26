"""Separation of odd walks in the pair graph of a hitting-set relaxation."""

import sys
import time
from collections import Counter
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from explore import addrows, triangles
from model import highs
from prove import get_main


def odd(g, V, solution, check=0.999999, cap=40):
    # For every edge e, connect a pair uv of e by a link with
    # length x(u)+x(v)+2 sum_{w in e-{u,v}} x(w) -1.
    # An odd cycle of length <1 violates an integer covering inequality.
    k = len(V)
    idx = {v: i for i, v in enumerate(V)}
    x = {v: t for v, t in zip(V, solution)}
    links = {}
    for i, e in enumerate(g):
        r = 2 * sum(x[v] for v in e) - 1.0
        for u, v in combinations(e, 2):
            c = max(0.0, r - x[u] - x[v])
            a, b = idx[u], idx[v]
            if c < check and ((a, b) not in links or c < links[a, b][0]):
                links[a, b] = links[b, a] = (c, i)
    ii, jj = zip(*links)
    E = csr_matrix(([t[0] for t in links.values()], (ii, np.array(jj) + k)), shape=(2 * k, 2 * k))
    # Undirected search on two copies of the vertex set swaps
    # parity at each edge, and preserves zero length links.
    d, p = dijkstra(E, directed=False, indices=np.arange(k), limit=check, return_predecessors=True)
    lengths = d[np.arange(k), np.arange(k) + k]
    seen = set()
    for a in np.argsort(lengths):
        if lengths[a] >= check:
            break
        j = a + k
        used = []
        while j != a:
            b = p[a, j]
            used.append(links[j % k, b % k][1])
            j = b
        key = tuple(sorted(used))
        if key in seen:
            continue
        seen.add(key)
        cnt = Counter(v for i in used for v in g[i])
        support = tuple(sorted(v for v in cnt for _ in range((cnt[v] + 1) // 2)))
        assert len(used) % 2 == 1
        rhs = (len(used) + 1) // 2
        if len(set(support)) == len(support) and len(used) <= cap:
            yield support, rhs, key


def enrich(n, steps=12, threshold=0.28):
    g = get_main(n)
    t0 = time.perf_counter()
    H, V = highs(g)
    T = triangles(g)
    addrows(H, V, [(r, 2) for r in T])
    H.run()
    xs = dict(zip(V, H.getSolution().col_value))
    T = [(r, 2) for r in T if sum(xs[v] for v in r) < 2 + threshold]
    H, V = highs(g)
    addrows(H, V, T)
    H.setOptionValue("presolve", "off")
    H.run()
    known = set(T)
    generators = {t: None for t in T}
    for it in range(steps):
        sol = H.getSolution().col_value
        for s, r, j in odd(g, V, sol):
            generators.setdefault((s, r), j)
        new = generators.keys() - known
        print(
            it,
            "time",
            round(time.perf_counter() - t0, 3),
            "lp",
            round(H.getObjectiveValue(), 7),
            "new",
            len(new),
            Counter(r for s, r in new),
        )
        if not new:
            break
        known |= new
        addrows(H, V, sorted(new))
        H.run()
    return generators, H, V


def cycle_build(n, threshold, steps, retain):
    from prove import matrix

    g = get_main(n)
    generators, H, V = enrich(n, steps, threshold)
    x = dict(zip(V, H.getSolution().col_value))
    rows = []
    names = []
    rhs = []
    for (s, r), j in sorted(generators.items()):
        if sum(x[v] for v in s) - r >= retain and not (r == 2 and j is None):
            continue
        rows.append(s)
        rhs.append(r)
        names.append(s if j is None else {"odd": j})
    HH, V = matrix(g, [])
    addrows(HH, V, list(zip(rows, rhs)))
    HH.run()
    print("LP", HH.getObjectiveValue(), "cuts", len(rows))
    return g, rows, names, HH, V, rhs


if __name__ == "__main__":
    enrich(int(sys.argv[1]), int(sys.argv[2]))
