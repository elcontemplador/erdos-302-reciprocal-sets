"""A proof-producing LP branching search. No solver is needed for checking."""

import argparse
import json
import time
from pathlib import Path

import highspy as hi
import numpy as np
from scipy import sparse

from explore import addrows, triangles
from model import components, highs, simplify, triples

ROOT = Path(__file__).parent


def parseopts():
    p = argparse.ArgumentParser()
    p.add_argument("n", type=int)
    p.add_argument(
        "budget", type=int, help="max allowed cover size on the largest reduced component"
    )
    p.add_argument("name")
    p.add_argument("--mode", type=int, default=1)
    p.add_argument("--slack", type=float, default=0.28)
    p.add_argument("--limit", type=int, default=200000)
    p.add_argument("--cycles", type=int, default=0)
    p.add_argument("--retain", type=float, default=0.055)
    p.add_argument("--stride", type=int, default=3)
    p.add_argument("--threshold", type=float, default=0.82)
    p.add_argument("--margin", type=float, default=1.6)
    p.add_argument("--batch", type=int, default=36)
    p.add_argument("--cap", type=int, default=11)
    p.add_argument("--rounds", type=int, default=1)
    p.add_argument("--force", type=str, default="")
    return p.parse_args()


def get_main(n):
    simplified, forced = simplify(sorted(triples(n)))
    return max(components(simplified), key=len)


def matrix(g, cuts):
    H, V = highs(g)
    addrows(H, V, [(e, 2) for e in cuts])
    H.setOptionValue("presolve", "off")
    H.setOptionValue("solver", "simplex")
    H.setOptionValue("simplex_strategy", 1)
    H.setOptionValue("simplex_dual_edge_weight_strategy", 2)
    H.setOptionValue("time_limit", hi.kHighsInf)
    H.run()
    return H, V


def build(n, slack):
    g = get_main(n)
    allcuts = triangles(g)
    H, V = matrix(g, allcuts)
    sol = H.getSolution().col_value
    x = dict(zip(V, sol))
    cuts = [e for e in allcuts if sum(x[v] for v in e) < 2 + slack]
    H, V = matrix(g, cuts)
    return g, cuts, H, V


def sparse_matrix(rows, V):
    idx = {v: i for i, v in enumerate(V)}
    indices = [idx[v] for row in rows for v in row]
    ptr = np.cumsum([0] + [len(row) for row in rows], dtype=int)
    return sparse.csr_matrix(
        (np.ones(len(indices), dtype=np.int64), indices, ptr), shape=(len(rows), len(V))
    )


class Found(Exception):
    pass


class Limit(Exception):
    pass


class Proof:
    def __init__(self, options):
        opt = self.opt = options
        self.n, self.budget = opt.n, opt.budget
        self.prefix = ROOT / "tmp" / opt.name
        self.start = time.perf_counter()
        self.tally = self.leaves = 0
        self.levels = []
        if opt.cycles:
            from cycles import cycle_build

            self.g, self.cuts, self.header, self.H, self.V, rhs = cycle_build(
                opt.n, opt.slack, opt.cycles, opt.retain
            )
        else:
            self.g, self.cuts, self.H, self.V = build(opt.n, opt.slack)
            self.header = self.cuts
            rhs = [2] * len(self.cuts)
        self.rows = self.g + self.cuts
        self.rhs = np.array([1] * len(self.g) + rhs, dtype=np.int64)
        self.A = sparse_matrix(self.rows, self.V)
        self.G = self.A[: len(self.g)].astype(float)
        self.AT = self.A.transpose().tocsr()
        self.deg = np.ravel(self.G.sum(axis=0))
        self.fixed = np.full(len(self.V), -1, dtype=np.int32)
        self.splits = []
        self.pc = np.zeros((2, len(self.V)))
        self.npc = np.zeros((2, len(self.V)))
        self.file = None
        self.last = 0

    def emit(self, item):
        self.file.write((json.dumps(item, separators=(",", ":")) + "\n").encode())

    def elapsed(self):
        return time.perf_counter() - self.start

    def cert(self, y):
        # A rounded dual vector is merely a proposal. Check the bound with
        # exact integers, allowing overloaded vertices at the correct cost.
        for scale in (20, 100, 1000, 100000, 100000000):
            w = np.rint(np.maximum(0, y) * scale).astype(np.int64)
            load = self.AT @ w
            loss = np.where(
                self.fixed == 1,
                load - scale,
                np.where(self.fixed == 0, 0, np.maximum(0, load - scale)),
            )
            if int(w @ self.rhs) - int(loss.sum()) > scale * self.budget:
                I = np.flatnonzero(w)
                self.emit([scale, I.tolist(), w[I].tolist()])
                self.leaves += 1
                return True
        return False

    def choose(self, x, obj, depth):
        f = np.maximum(0, np.minimum(x, 1.0 - x))
        if f.max() < 1e-6:
            sel = [v for v, y in zip(self.V, x) if y > 0.5]
            if len(sel) <= self.budget and all(not set(sel).isdisjoint(e) for e in self.g):
                Path(str(self.prefix) + ".solution.json").write_text(json.dumps(sel))
                raise Found
        mode = self.opt.mode
        if mode == 0:
            score = self.deg * f**0.8
        else:
            slack = np.maximum(0, self.G @ x - 1)
            w = 1 / (0.4 + slack) ** 2
            score = (0.25 + f) * (self.G.T @ w)
            if mode == 2:
                score *= np.sqrt(np.prod((self.pc + 0.7) / (self.npc + 1), axis=0))
            if mode == 3:
                score = (self.G.T @ (slack < 0.000001)) * (0.1 + f)
            if mode == 4:
                score = (self.G.T @ w) * f
        score[(f < 1e-6) | (self.fixed >= 0)] = 0
        i = int(score.argmax())
        if score[i] == 0:
            i = int(np.flatnonzero(self.fixed < 0)[0])
        return i

    def set(self, i, b):
        self.fixed[i] = b
        if b < 0:
            self.H.changeColBounds(i, 0.0, hi.kHighsInf)
        else:
            self.H.changeColBounds(i, b, b)
