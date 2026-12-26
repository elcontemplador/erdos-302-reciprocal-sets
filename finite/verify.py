"""Exact checker for reciprocal-triple extrema. Python 3, standard library only."""

import gzip
import json
import lzma
import sys
from itertools import combinations
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def triples(n):
    # For every b<c there is at most one possible a, namely bc/(b+c).
    for c in range(3, n + 1):
        for b in range(2, c):
            a, rem = divmod(b * c, b + c)
            if rem == 0:
                yield (a, b, c)


def brute_cover(family):
    vertices = sorted(set().union(*family))
    for k in range(len(vertices) + 1):
        for choice in combinations(vertices, k):
            cover = set(choice)
            if all(not cover.isdisjoint(e) for e in family):
                return k
    raise ValueError("uncoverable edge")


def small_gain(edges, earlier, now):
    """Track components on <=16 vertices in the UNREDUCED graph at now."""
    family = {e for e in edges if e[2] <= now}
    gain = 0
    while family:
        component = {family.pop()}
        vertices = set(next(iter(component)))
        while True:
            more = {e for e in family if not vertices.isdisjoint(e)}
            if not more:
                break
            family -= more
            component.update(more)
            vertices.update(*more)
        if len(vertices) <= 16 and max(vertices) > earlier:
            old = {e for e in component if e[2] <= earlier}
            gain += brute_cover(component) - brute_cover(old)
    return gain


def reduce_graph(original):
    """Return an exact additive offset and one remaining hypergraph."""
    family = {frozenset(e) for e in original}
    offset = 0
    while True:
        require(frozenset() not in family, "empty edge")
        mandatory = {next(iter(e)) for e in family if len(e) == 1}
        offset += len(mandatory)
        family = {e for e in family if e.isdisjoint(mandatory)}
        # Only sizes 2 and 3 remain. A contained pair implies the triple.
        family = {
            e
            for e in family
            if len(e) == 2 or all(frozenset(p) not in family for p in combinations(e, 2))
        }
        common = {}
        for e in family:
            for v in e:
                common[v] = common.get(v, e) & e
        # If every edge containing x contains y, x can be replaced by y.
        # Use the smaller label for ties of equal incidence families.
        erase = {x for x in common if any(x not in common[y] or y < x for y in common[x])}
        if not erase:
            break
        family = {e - erase for e in family}

    components = []
    while family:
        component = {family.pop()}
        vertices = set(next(iter(component)))
        while True:
            adjacent = {e for e in family if not vertices.isdisjoint(e)}
            if not adjacent:
                break
            family -= adjacent
            component.update(adjacent)
            vertices.update(*adjacent)
        components.append(sorted(tuple(sorted(e)) for e in component))
    components.sort(key=len, reverse=True)
    require(
        components and (len(components) == 1 or len(components[0]) > len(components[1])),
        "ambiguous main component",
    )
    for small in components[1:]:
        offset += brute_cover(small)
    return offset, components[0]


def check_cuts(base, cuts):
    """Prove every extra row from the underlying edges."""
    edges = set(base)
    require(type(cuts) is list, "cut list expected")
    for row in cuts:
        if type(row) is dict:
            ids = row["odd"]
            require(
                type(ids) is list
                and len(ids) % 2 == 1
                and all(type(i) is int and 0 <= i < len(base) for i in ids),
                "invalid odd collection",
            )
            counts = {}
            for i in ids:
                for x in base[i]:
                    counts[x] = counts.get(x, 0) + 1
            require(max(counts.values()) <= 2, "multiplicity above two")
            yield tuple(sorted(counts)), (len(ids) + 1) // 2
            continue
        require(
            type(row) is list
            and all(type(x) is int for x in row)
            and row == sorted(set(row))
            and 2 <= len(row) <= 6,
            "invalid support",
        )
        inside = [set(e) for k in (2, 3) for e in combinations(row, k) if e in edges]
        require(inside and not set.intersection(*inside), "invalid two-hit cut")
        yield tuple(row), 2


def items(stream, compact):
    """Header is always JSON. Compact preorder uses unsigned base-128 integers."""
    yield json.loads(stream.readline())
    if not compact:
        for line in stream:
            yield json.loads(line)
        return
    data = iter(stream.read())

    def natural():
        result = shift = 0
        while True:
            v = next(data, None)
            require(v is not None, "truncated integer")
            result += (v & 127) << shift
            if v < 128:
                return result
            shift += 7

    for head in data:
        if head == 0:
            yield [0, natural()]
        elif head == 1:
            scale, length = natural(), natural()
            indices, i = [], -1
            for _ in range(length):
                i += natural()
                indices.append(i)
            yield [scale, indices, [natural() or scale for _ in range(length)]]
        else:
            key = head if head < 128 else (head & 127) + (natural() << 7)
            yield key - 1


def check_tree(stream, base, n, budget, compact=False):
    source = items(stream, compact)

    def item():
        value = next(source, None)
        require(value is not None, "truncated tree")
        return value

    h, k, fixed, cuts = item()
    require(type(h) is int and type(k) is int and (h, k, fixed) == (n, budget, []), "wrong header")
    extra = list(check_cuts(base, cuts))
    rows = base + [row for row, _ in extra]
    rhs = [1] * len(base) + [r for _, r in extra]
    vertices = set().union(*base)
    require(all(set(row) <= vertices for row, _ in extra), "foreign cut vertex")
    yes, no = set(), set()

    def visit():
        node = item()
        if type(node) is int:
            require(
                node in vertices and node not in yes and node not in no,
                "invalid branching variable",
            )
            no.add(node)
            left = visit()
            no.remove(node)
            yes.add(node)
            right = visit()
            yes.remove(node)
            return left + right
        require(type(node) is list and len(node) in (2, 3), "invalid leaf")
        if len(node) == 2:
            tag, i = node
            require(
                type(tag) is int
                and tag == 0
                and type(i) is int
                and 0 <= i < len(rows)
                and len(set(rows[i]) - no) < rhs[i],
                "no contradiction in claimed row",
            )
            return 1
        scale, indices, weights = node
        require(
            type(scale) is int
            and scale > 0
            and type(indices) is list
            and type(weights) is list
            and len(indices) == len(weights),
            "invalid weight vector",
        )
        load = [0] * (n + 1)
        demand = 0
        for i, w in zip(indices, weights):
            require(
                type(i) is int and 0 <= i < len(rows) and type(w) is int and w > 0,
                "invalid row or weight",
            )
            demand += w * rhs[i]
            for v in rows[i]:
                load[v] += w
        # Every feasible cover has load >= demand. Its forced choices cost
        # one unit each; every additional choice contributes at most scale
        # plus its own nonnegative excess. Vertices in no cannot contribute.
        bound = sum(load[v] for v in yes) + scale * (budget - len(yes))
        bound += sum(
            load[v] - scale for v in vertices if load[v] > scale and v not in no and v not in yes
        )
        require(demand > bound, "leaf does not rule out the budget")
        return 1

    leaves = visit()
    sentinel = object()
    require(next(source, sentinel) is sentinel, "trailing data")
    return leaves


def check_table(directory):
    table = json.loads((directory / "table.json").read_text(encoding="ascii"))
    require(type(table) is list and table, "table expected")
    last = table[-1][1]
    require(type(last) is int and last > 0, "invalid limit")
    edges = list(triples(last))
    certificates = {}
    previous = None
    values = {}
    for start, stop, cost, origin, witness in table:
        require(
            all(type(x) is int for x in (start, stop, cost, origin))
            and 0 < start <= stop <= last
            and (previous is None or previous + 1 == start),
            "invalid interval",
        )
        require(
            type(witness) is list
            and len(witness) == cost
            and all(type(x) is int and 1 <= x <= stop for x in witness)
            and sorted(set(witness)) == witness,
            "invalid witness",
        )
        omitted = set(witness)
        require(all(not omitted.isdisjoint(e) for e in edges if e[2] <= stop), "uncovered triple")
        offset, core = reduce_graph(e for e in edges if e[2] <= start)
        target = cost - offset
        if origin == start:
            archive = directory / f"{start}.xz"
            compact = archive.is_file()
            opener = lzma.open if compact else gzip.open
            if not compact:
                archive = directory / f"{start}.tree.gz"
            with opener(archive, "rb") as data:
                leaves = check_tree(data, core, start, target - 1, compact)
            certificates[start] = (core, target)
            proof = f"main >= {target}, {leaves} checked leaves"
        elif origin == 0:
            require(previous is not None, "no earlier interval")
            delta = small_gain(edges, previous, start)
            require(
                previous - values[previous] + delta >= cost,
                "insufficient gain in independent components",
            )
            proof = f"disjoint components add {delta}"
        else:
            require(origin in certificates, "unknown earlier tree")
            old, value = certificates[origin]
            new = set(core)
            require(
                value >= target
                and all(e in new or any(p in new for p in combinations(e, 2)) for e in old),
                "invalid reuse",
            )
            proof = f"reuses {origin}"
        print(f"{start}..{stop}: R = {cost}, {proof}", flush=True)
        for t in range(start, stop + 1):
            values[t] = t - cost
        previous = stop
    return values


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    result = check_table(root)
    print(f"Verified {len(result)} values from {min(result)} to {max(result)}.")
