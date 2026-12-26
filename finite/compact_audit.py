"""Independent single-process audit of the reciprocal-triple extrema.

Usage: python -B compact_audit.py PATH_TO_FINITE
Only table.json and the .xz archives are read. Standard library only.

Build triples from the divisors of a^2. Operate on bit masks, explicitly
certify replacements, and solve small components by branching. At a dual
leaf use the heaviest free vertices, not a threshold or excess estimate.
"""

import json
import lzma
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import perf_counter


def bits(mask):
    while mask:
        v = mask & -mask
        yield v
        mask -= v


def decode(mask):
    return tuple(v.bit_length() - 1 for v in bits(mask))


def encode(vertices, limit):
    assert type(vertices) is list
    assert all(type(v) is int and 1 <= v <= limit for v in vertices)
    assert len(set(vertices)) == len(vertices)
    return sum(1 << v for v in vertices)


def triples(last):
    # (b-a)(c-a)=a^2. Since b<c, d=b-a is strictly smaller than a.
    for a in range(1, last):
        square = a * a
        for d in range(1, min(a, last - a + 1)):
            q, r = divmod(square, d)
            if not r and a + q <= last:
                yield (1 << a) | (1 << (a + d)) | (1 << (a + q))


def components(edges):
    # Merge vertex blocks, preserving disjointness after every insertion.
    parts = []
    for e in edges:
        block = e
        for j in range(len(parts) - 1, -1, -1):
            if block & parts[j]:
                block |= parts.pop(j)
        parts.append(block)
    for block in parts:
        family = tuple(e for e in edges if e & block)
        assert family and all(e & block == e for e in family)
        yield block, family


@lru_cache(maxsize=16384)
def opt(edges):
    if not edges:
        return 0
    # Every cover must select at least one member of the first edge.
    return 1 + min(opt(tuple(e for e in edges if not e & v)) for v in bits(edges[0]))


def small_difference(edges, previous):
    # Components in the larger instance partition its edges. Shrinking
    # the instance restricts each component independently. Exact gains on
    # the small ones give a lower bound because all other gains are >= 0.
    increment = 0
    for block, family in components(edges):
        if block.bit_count() <= 16 and block.bit_length() - 1 > previous:
            old = tuple(e for e in family if e.bit_length() - 1 <= previous)
            delta = opt(family) - opt(old)
            assert delta >= 0
            increment += delta
    return increment


def reduce_to_core(edges):
    offset = 0
    while True:
        assert edges and 0 not in edges
        forced = sum(e for e in edges if e.bit_count() == 1)
        offset += forced.bit_count()
        edges = {e for e in edges if not e & forced}
        # A triple containing an existing pair is redundant.
        edges = {e for e in edges if not any((e ^ v) in edges for v in bits(e))}
        degree = Counter()
        together = defaultdict(Counter)
        for e in edges:
            vertices = tuple(bits(e))
            degree.update(vertices)
            for v in vertices:
                together[v].update(vertices)
        # Choose a representative that hits every edge hit by v. Break
        # equal-degree ties by label. The containment check below certifies
        # that simultaneous replacements do not break any edge.
        rep = {}
        for v in sorted(degree, key=lambda x: (-degree[x], x)):
            candidates = [u for u in together[v] if together[v][u] == degree[v]]
            rep[v] = min(candidates, key=lambda x: (-degree[x], x))
        if all(v == u for v, u in rep.items()):
            break
        new = set()
        for e in edges:
            retained = sum(v for v in bits(e) if rep[v] == v)
            assert retained and all(retained & rep[v] for v in bits(e))
            new.add(retained)
        edges = new
    parts = sorted(components(edges), key=lambda x: -len(x[1]))
    assert len(parts) == 1 or len(parts[0][1]) > len(parts[1][1])
    for _, family in parts[1:]:
        offset += opt(family)
    return offset, sorted(parts[0][1], key=decode)


def augmented_rows(base, cuts, n):
    assert type(cuts) is list
    core = set(base)
    supports = base[:]
    demand = [1] * len(base)
    for cut in cuts:
        if type(cut) is dict:
            # A selected vertex can contribute to at most two of these
            # constraints. Hence at least ceil(number of constraints/2)
            # distinct vertices must be selected on their union.
            ids = cut["odd"]
            assert set(cut) == {"odd"} and type(ids) is list and len(ids) % 2
            seen = twice = 0
            for i in ids:
                assert type(i) is int and 0 <= i < len(base)
                e = base[i]
                assert not twice & e
                twice |= seen & e
                seen |= e
            supports.append(seen)
            demand.append((len(ids) + 1) // 2)
        else:
            support = encode(cut, n)
            assert 2 <= len(cut) <= 6
            # For each possible single selected vertex an entire core
            # constraint is left uncovered inside the remaining support.
            for v in bits(support):
                rest = tuple(bits(support ^ v))
                assert any(sum(sub) in core for k in (2, 3) for sub in combinations(rest, k))
            supports.append(support)
            demand.append(2)
    return supports, demand


def large_integer(first, it):
    # The first octet is already consumed. Decode the continuation digits.
    i = first & 127
    factor = 128
    while True:
        c = next(it)
        i += factor * (c & 127)
        if c < 128:
            assert c != 0, "noncanonical integer"
            return i
        factor *= 128


def check_archive(path, base, n, expected):
    unpack = lzma.LZMADecompressor(format=lzma.FORMAT_XZ)
    data = unpack.decompress(path.read_bytes())
    assert unpack.eof and not unpack.unused_data
    start = data.index(b"\n")
    key, budget, fixed, cuts = json.loads(data[:start])
    assert type(key) is int and key == n
    assert type(budget) is int and budget + 1 == expected and fixed == []
    masks, rhs = augmented_rows(base, cuts, n)
    # Use dense vertex indices in numerical work. A foreign cut label fails.
    vertices = sorted({v for e in base for v in decode(e)})
    index = {v: i for i, v in enumerate(vertices)}
    rows = [tuple(index[x] for x in decode(mask)) for mask in masks]
    zero = [0] * len(vertices)
    pending = [((), ())]
    stats = Counter(trees=1, cuts=len(cuts))
    least = None
    # Preorder. Branch labels and the two leaf tags share a varint alphabet.
    it = iter(memoryview(data)[start + 1 :])
    for head in it:
        assert pending, "extra tree records"
        yes, no = pending.pop()
        if head >= 2:
            v = index[(head if head < 128 else large_integer(head, it)) - 1]
            assert v not in yes and v not in no
            pending.extend([(yes + (v,), no), (yes, no + (v,))])
            stats["branches"] += 1
            continue
        if head == 0:
            c = next(it)
            i = c if c < 128 else large_integer(c, it)
            assert sum(v not in no for v in rows[i]) < rhs[i]
            stats["impossible"] += 1
            continue
        c = next(it)
        scale = c if c < 128 else large_integer(c, it)
        c = next(it)
        size = c if c < 128 else large_integer(c, it)
        assert scale > 0 and 0 < size <= len(rows)
        ids = []
        i = -1
        for _ in range(size):
            c = next(it)
            delta = c if c < 128 else large_integer(c, it)
            assert delta > 0
            i += delta
            ids.append(i)
        assert i < len(rows)
        load = zero.copy()
        demand = 0
        for i in ids:
            c = next(it)
            weight = (c or scale) if c < 128 else large_integer(c, it)
            demand += rhs[i] * weight
            for v in rows[i]:
                load[v] += weight
        room = budget - len(yes)
        if room < 0:
            stats["overbudget"] += 1
            continue
        for v in yes:
            demand -= load[v]
            load[v] = 0
        for v in no:
            load[v] = 0
        # Any completion can collect at most the sum of the largest
        # remaining loads, even without imposing any of the constraints.
        load.sort(reverse=True)
        gap = demand - sum(load[:room])
        assert gap > 0, ("dual failure", n, stats, yes, no)
        least = gap if least is None else min(least, gap)
        stats["dual"] += 1
    leaves = stats["dual"] + stats["impossible"] + stats["overbudget"]
    assert not pending and leaves == stats["branches"] + 1
    return stats, f"{leaves} leaves, {len(cuts)} cuts, min gap {least}"


def audit(root):
    started = perf_counter()
    table = json.loads((root / "table.json").read_text("ascii"))
    assert type(table) is list and table
    first, last = table[0][0], table[-1][1]
    assert type(first) is int and type(last) is int and 0 < first <= last
    edges = tuple(triples(last))
    stats = Counter()
    previous = first - 1
    previous_cost = None
    certified = {}
    for a, b, k, key, witness in table:
        assert all(type(x) is int for x in (a, b, k, key))
        assert previous + 1 == a <= b <= last
        cover = encode(witness, b)
        assert cover.bit_count() == k
        # Verify the witness by restriction at every integer of the row.
        for n in range(a, b + 1):
            assert all(cover & e for e in edges if e.bit_length() <= n + 1)
        family = {e for e in edges if e.bit_length() <= a + 1}
        if key == 0:
            assert previous_cost is not None
            delta = small_difference(family, previous)
            assert previous_cost + delta == k
            stats["increments"] += 1
            msg = f"component gain {delta}"
        else:
            offset, base = reduce_to_core(family)
            target = k - offset
            if key == a:
                local, msg = check_archive(root / f"{a}.xz", base, a, target)
                stats.update(local)
                certified[a] = (base, target)
            else:
                old, lower = certified[key]
                current = set(base)
                assert lower >= target
                for e in old:
                    assert e in current or any(f & e == f for f in current)
                stats["reused"] += 1
                msg = f"implies core at {key}"
        assert cover.bit_length() <= a + 1, "witness exceeds first endpoint"
        stats["values"] += b - a + 1
        previous, previous_cost = b, k
        print(f"{a}..{b}: f(n)=n-{k}, {msg}, {perf_counter() - started:.1f}s", flush=True)
    assert {p.name for p in root.glob("*.xz")} == {f"{a}.xz" for a in certified}
    print("PASS", first, last, dict(stats), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    audit(Path(sys.argv[1]))
