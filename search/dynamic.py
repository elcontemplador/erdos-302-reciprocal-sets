"""Experimental local separation, producing a checkable tree and a cut dictionary."""

import gzip
import shutil
from pathlib import Path

import highspy as hi
import numpy as np

from fastodd import Odd
from prove import Found, Limit, Proof, addrows, parseopts


class Local(Proof):
    def __init__(self, opt):
        super().__init__(opt)
        self.sep = Odd(self.g, self.V)
        self.idx = {x: i for i, x in enumerate(self.V)}
        self.catalog = list(self.header)
        self.base = len(self.rows)
        self.idmap = {(s, int(self.rhs[i])): i for i, s in enumerate(self.rows)}
        self.local = []
        self.Gi = np.arange(len(self.g))
        self.attempts = self.nbatch = self.ncuts = self.pruned = 0

    def pushcuts(self, sol):
        self.attempts += 1
        L = self.sep.cut(sol.col_value, self.opt.threshold, self.opt.cap)
        if not L:
            return False
        active = {e[0] for e in self.local}
        add = []
        for d, s, r, w in L:
            key = s, r
            row_id = self.idmap.get(key)
            if row_id is None:
                row_id = len(self.g) + len(self.catalog)
                self.catalog.append({"odd": list(w)})
                self.idmap[key] = row_id
            if row_id < self.base or row_id in active:
                continue
            add.append((s, r))
            active.add(row_id)
            self.local.append((row_id, r, tuple(self.idx[v] for v in s)))
            if len(add) >= self.opt.batch:
                break
        if not add:
            return False
        self.nbatch += 1
        self.ncuts += len(add)
        addrows(self.H, self.V, add)
        return True

    def popcuts(self, n):
        if len(self.local) > n:
            r = np.arange(self.base + n, self.base + len(self.local), dtype=np.int32)
            self.H.deleteRows(len(r), r)
            del self.local[n:]

    def cert(self, y):
        for scale in (20, 100, 1000, 100000, 100000000):
            w = np.rint(np.maximum(0, y) * scale).astype(np.int64)
            core = w[: self.base]
            load = self.AT @ core
            total = int(core @ self.rhs)
            active = []
            for j in np.flatnonzero(w[self.base :]):
                i, r, s = self.local[j]
                q = int(w[self.base + j])
                total += q * r
                active.append((i, q))
                for v in s:
                    load[v] += q
            loss = np.where(
                self.fixed == 1,
                load - scale,
                np.where(self.fixed == 0, 0, np.maximum(0, load - scale)),
            )
            if total - int(loss.sum()) > scale * self.budget:
                I = np.flatnonzero(core)
                ids = I.tolist() + [i for i, q in active]
                weights = core[I].tolist() + [q for i, q in active]
                self.emit([scale, ids, weights])
                self.leaves += 1
                return True
        return False

    def impossible(self):
        vals = self.A @ (self.fixed != 0).astype(np.int64)
        bad = np.flatnonzero(vals < self.rhs)
        if len(bad):
            idx = int(bad[0])
        else:
            idx = next(i for i, r, s in self.local if sum(self.fixed[v] != 0 for v in s) < r)
        self.emit([0, idx])
        self.leaves += 1

    def visit(self, depth=0, parent=0, partial=1.0):
        H = self.H
        self.tally += 1
        H.run()
        if H.getModelStatus() == hi.HighsModelStatus.kInfeasible:
            self.impossible()
            return
        assert H.getModelStatus() == hi.HighsModelStatus.kOptimal
        val = H.getObjectiveValue()
        sol = H.getSolution()
        if depth:
            i, t = self.splits[-1]
            self.pc[t, i] += max(0, val - parent)
            self.npc[t, i] += 1
        if val > self.budget + 1e-8 and self.cert(np.asarray(sol.row_dual)):
            return
        if self.tally > self.opt.limit:
            raise Limit
        n = len(self.local)
        if depth % self.opt.stride == 0 or val >= self.budget - self.opt.margin:
            for _ in range(self.opt.rounds):
                if not self.pushcuts(sol):
                    break
                H.run()
                if H.getModelStatus() == hi.HighsModelStatus.kInfeasible:
                    self.impossible()
                    self.popcuts(n)
                    return
                assert H.getModelStatus() == hi.HighsModelStatus.kOptimal
                val = H.getObjectiveValue()
                sol = H.getSolution()
                if val > self.budget + 1.0e-8 and self.cert(np.asarray(sol.row_dual)):
                    self.pruned += 1
                    self.popcuts(n)
                    return
        x = np.array(sol.col_value)
        i = self.choose(x, val, depth)
        key = self.V[i]
        self.emit(key)
        if depth < 5 or self.elapsed() - self.last > 20:
            self.last = self.elapsed()
            detail = (
                f"time {self.last:.2f} nodes {self.tally} leaves {self.leaves} fraction {self.progress:.9f} cost {val:.4f} branch {key} path "
                + "".join(str(z) for _, z in self.splits)
            )
            detail += f" cuts {len(self.local)}/{len(self.catalog)} batches {self.nbatch} attempt {self.attempts} pruned {self.pruned}"
            print(detail, flush=True)
            self.file.flush()
            Path(str(self.prefix) + ".status").write_text(
                f"{self.last:.2f} {self.tally} {self.leaves} {self.progress:.9f} {val:.4f} [ {detail}"
            )
        basis = H.getBasis()
        for bit in (0, 1):
            self.set(i, bit)
            self.splits.append((i, bit))
            before = self.progress
            self.visit(depth + 1, val, partial * 0.5)
            self.progress = before + partial * 0.5
            self.splits.pop()
            self.set(i, -1)
            H.setBasis(basis)
        self.popcuts(n)

    def run(self):
        self.progress = 0
        assert not self.opt.force
        body = str(self.prefix) + ".body.gz"
        with gzip.open(body, "wb", compresslevel=2) as self.file:
            try:
                self.visit()
            except Found:
                print("FOUND", self.n, self.budget, self.tally, self.elapsed())
                return
            except Limit:
                print("LIMIT", self.tally, self.progress, self.elapsed())
                return
        path = str(self.prefix) + ".tree.gz"
        with gzip.open(path, "wb", compresslevel=5) as self.file:
            self.emit([self.n, self.budget, [], self.catalog])
        with open(path, "ab") as out, open(body, "rb") as src:
            shutil.copyfileobj(src, out)
        print("PROVED", self.n, self.budget)
        print("nodes", self.tally, "leaves", self.leaves, "time", self.elapsed())


if __name__ == "__main__":
    Local(parseopts()).run()
