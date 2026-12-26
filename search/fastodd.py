"""ctypes binding for odd.c."""

import ctypes as C
from collections import Counter
from pathlib import Path

import numpy as np


class Odd:
    def __init__(self, g, V):
        n = len(V)
        self.g = g
        self.V = V
        self.lib = C.CDLL(str(Path(__file__).parent.resolve() / "tmp" / "odd.dll"))
        self.sep = self.lib.separate
        self.sep.argtypes = [
            C.c_int,
            C.c_int,
            C.c_void_p,
            C.c_void_p,
            C.c_double,
            C.c_void_p,
            C.c_int,
        ]
        self.sep.restype = C.c_int
        ind = {v: i for i, v in enumerate(V)}
        self.rows = np.array(
            [[ind[x] for x in e] + [-1] * (3 - len(e)) for e in g], dtype=np.int32, order="C"
        )
        self.answer = np.zeros((n, 48), dtype=np.int32)

    def cut(self, x, threshold=0.999999, cap=13):
        x = np.ascontiguousarray(x, dtype=np.float64)
        n = len(self.V)
        assert len(x) == n
        t = self.sep(
            n,
            len(self.g),
            self.rows.ctypes.data,
            x.ctypes.data,
            threshold,
            self.answer.ctypes.data,
            n,
        )
        if t < 0:
            raise ValueError("graph size or input rejected")
        seq = self.answer[:t]
        xval = dict(zip(self.V, x.tolist()))
        seen = set()
        found = []
        for row in seq[seq[:, 0] <= cap]:
            w = tuple(sorted(row[1 : row[0] + 1].tolist()))
            if w in seen:
                continue
            seen.add(w)
            count = Counter(v for i in w for v in self.g[i])
            if max(count.values()) > 2:
                continue
            assert len(w) % 2 and min(w) >= 0 and max(w) < len(self.g)
            s = tuple(sorted(count))
            r = (len(w) + 1) // 2
            val = r - sum(xval[v] for v in s)
            if val > 1e-6:
                found.append((val, s, r, w))
        return sorted(found, reverse=True)
