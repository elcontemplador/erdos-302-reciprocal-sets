"""LP strengthening and branching experiments, no part of final verifier."""

from itertools import combinations

import numpy as np

from model import incidence


def triangles(edges):
    # All triangles of constraints with no common vertex imply at least 2.
    inc = incidence(edges)
    rows = set()
    for e in edges:
        for i, j in combinations(e, 2):
            for f in inc[i] - inc[j]:
                for k in edges[f]:
                    if k <= max(i, j) or k in e:
                        continue
                    for g in inc[k] & inc[j] - inc[i]:
                        t = tuple(sorted(set(e + edges[f] + edges[g])))
                        if not set(e).intersection(edges[f], edges[g]):
                            rows.add(t)
    return sorted(rows, key=lambda t: (len(t), t))


def addrows(H, V, rows):
    idx = {v: i for i, v in enumerate(V)}
    rhs = [r[1] for r in rows]
    flat = np.array([idx[x] for e, k in rows for x in e], np.int32)
    starts = np.cumsum([0] + [len(e) for e, k in rows], dtype=np.int32)
    H.addRows(
        len(rows),
        np.array(rhs, dtype=float),
        np.full(len(rows), np.inf),
        len(flat),
        starts,
        flat,
        np.ones(len(flat)),
    )
