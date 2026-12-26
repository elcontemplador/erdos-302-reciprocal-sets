"""Improve selected anchor witnesses. An exact identity is not assumed."""

import json
import lzma
import struct
import sys
from pathlib import Path

from model import components, incidence, simplify, triples
from witness import local_search, minimum_small


def refine(n, initial, goal, wait):
    g = sorted(triples(n))
    clean, f = simplify(g)
    basic = set(f)
    main = []
    for part in components(clean):
        if len(incidence(part)) <= 14:
            basic.update(minimum_small(part))
        else:
            main.extend(part)
    if main:
        basic.update(local_search(main, initial, wait, goal - len(basic), n))
    assert all(not basic.isdisjoint(e) for e in g)
    return basic


def blocks(lo, hi):
    known = {}
    if not 6 <= lo <= hi <= 13:
        raise ValueError("Choose indices between 6 and 13")
    reference = Path("tmp/prev302.txt")
    if reference.is_file():
        for l in reference.read_text().splitlines():
            if not l or l.startswith("#"):
                continue
            n, y = map(int, l.split())
            known[n] = n - y
    candidates = {}
    for a, b, r, _, omitted in json.loads(Path("../finite/table.json").read_text()):
        for n in range(a, b + 1):
            known[n] = r
            candidates[n] = set(x for x in omitted if x <= n)
    work = Path("tmp/refine")
    work.mkdir(exist_ok=True)
    for j in range(lo, hi + 1):
        block = f"j{j}.xz"
        old = lzma.decompress((Path("tmp/interval") / block).read_bytes())
        bits = [v for (v,) in struct.iter_unpack("<I", old)]
        bests = []
        for i in range(32):
            n = (33 + i) << (j - 6)
            best = {x for x in range(1, n + 1) if not bits[x - 1] & (1 << i)}
            initial = len(best)
            goal = known.get(n, 0)
            if n in candidates:
                t = candidates[n]
                if len(t) < len(best):
                    best = t
            wait = 1 if j <= 11 else 0.72
            for z in range(3 if j <= 11 else 1):
                if len(best) <= goal:
                    break
                start = [best, bests[-1] if bests else best, set()][z]
                w = refine(n, start, goal, wait)
                if len(w) < len(best):
                    best = w
            assert len(best) >= goal
            assert all(not best.isdisjoint(e) for e in triples(n))
            bests.append(best)
            if len(best) < initial:
                for x in range(1, n + 1):
                    if x in best:
                        bits[x - 1] &= ~(1 << i)
                    else:
                        bits[x - 1] |= 1 << i
            print(n, initial, len(best), goal)
        (work / block).write_bytes(
            lzma.compress(struct.pack("<" + "I" * len(bits), *bits), preset=2)
        )


if __name__ == "__main__":
    blocks(*map(int, sys.argv[1:]))
