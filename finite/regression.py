"""Small independent optima and tests of the exact verifier on altered data."""

import io
import json
import random
from itertools import combinations

from verify import check_tree, reduce_graph, triples


def brute(edges, n):
    masks = [sum(1 << (x - 1) for x in edge) for edge in edges]
    return min(i.bit_count() for i in range(1 << n) if all(i & m for m in masks))


def reductions():
    n = 9
    universe = [row for d in (2, 3) for row in combinations(range(1, n + 1), d)]
    rng = random.Random(302)
    completed = 0
    for _ in range(300):
        edges = rng.sample(universe, rng.randrange(7, 28))
        try:
            offset, core = reduce_graph(edges)
        except ValueError as err:
            if str(err) != "ambiguous main component":
                raise
            continue
        if brute(edges, n) != offset + brute(core, n):
            raise ArithmeticError(edges)
        completed += 1
    if completed < 150:
        raise ArithmeticError("too few reductions")
    print("Brute-force reduction checks", completed)


def tree_tests():
    base = [(1, 2), (1, 3), (2, 3)]

    def test(body, cuts=(), k=1, compact=False):
        h = json.dumps([3, k, [], list(cuts)]) + "\n"
        if not compact:
            body = "".join(json.dumps(t) + "\n" for t in body).encode()
        return check_tree(io.BytesIO(h.encode() + body), base, 3, k, compact)

    leaf = [2, [0, 1, 2], [1, 1, 1]]
    tree = [1, 2, [0, 0], [1, [1], [1]], [1, [2], [1]]]
    wire = bytes([2, 3, 0, 0, 1, 1, 1, 2, 0, 1, 1, 1, 3, 0])
    priced = [[1, [3], [1]]]
    good = [
        test([leaf]),
        test(tree),
        test(wire, compact=True),
        test(priced, [[1, 2, 3]]),
        test(priced, [{"odd": [0, 1, 2]}]),
    ]
    if good != [1, 3, 3, 1, 1]:
        raise ArithmeticError("wrong number of leaves")
    alterations = [
        ([leaf], [], 2, False),  # equality is not enough
        ([leaf, leaf], [], 1, False),  # extra node
        (tree[:-1], [], 1, False),  # missing right branch
        ([1, 1, *tree], [], 1, False),  # repeated decision
        ([4, *tree], [], 1, False),  # outside support
        ([[0, 0]], [], 1, False),  # row can still be met
        ([[2, [0, 1, 2], [1, 1, 0]]], [], 1, False),  # nonpositive weight
        ([[2, [0, 1], [1, 1]]], [], 1, False),  # non-strict bound
        (priced, [[1, 2]], 1, False),  # common vertex
        (priced, [{"odd": [0, 1]}], 1, False),  # even number of rows
        (priced, [{"odd": [0, 0, 1]}], 1, False),  # excessive multiplicity
        (priced, [{"odd": [0, 1, 3]}], 1, False),  # nonexistent source
        (wire[:-1], [], 1, True),  # truncated integer
        (wire + b"\x00\x00", [], 1, True),  # extra compact node
        (wire[:-1] + b"\x80", [], 1, True),  # missing continuation byte
    ]
    for pos, args in enumerate(alterations):
        try:
            test(*args)
        except ValueError:
            continue
        raise ArithmeticError(f"altered example accepted at {pos}")
    print("Valid trees", len(good), "rejected changes", len(alterations))


def tiny_triples():
    for n in range(1, 51):
        direct = {(a, b, c) for a, b, c in combinations(range(1, n + 1), 3) if b * c == a * (b + c)}
        if direct != set(triples(n)):
            raise ArithmeticError(n)
    print("Triple enumeration checked up to 50")


if __name__ == "__main__":
    tiny_triples()
    reductions()
    tree_tests()
