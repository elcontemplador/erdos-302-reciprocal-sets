"""Repeat a branch search for one row of ../finite/table.json and audit it."""

import json
import lzma
import subprocess
import sys
from pathlib import Path

from compact import save

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "finite"
sys.path.insert(0, str(DATA))
from verify import check_tree, reduce_graph, triples

OPTIONS = (
    "--cycles 7 --retain .01 --stride 4 --cap 11 --threshold .76 "
    "--batch 24 --margin .75 --mode 2 --limit 350000"
).split()


def rebuild(n):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    table = json.loads((DATA / "table.json").read_bytes())
    possible = {a: cost for a, end, cost, origin, witness in table if a == origin}
    if n not in possible:
        raise ValueError(f"Choose one of {sorted(possible)}")
    off, core = reduce_graph(triples(n))
    budget = possible[n] - off - 1
    work = HERE / "tmp"
    work.mkdir(exist_ok=True)
    name = f"rebuild{n}"
    raw = work / f"{name}.tree.gz"
    packed = work / f"{name}.xz"
    if any(work.glob(name + ".*")):
        raise FileExistsError(f"Choose a fresh workspace for {name}")
    subprocess.run(
        [sys.executable, "-B", "-u", str(HERE / "dynamic.py"), str(n), str(budget), name, *OPTIONS],
        cwd=HERE,
        check=True,
    )
    if not raw.is_file():
        raise RuntimeError("The search did not return a proof tree")
    save(raw, packed, len(core))
    with lzma.open(packed, "rb") as stream:
        leaves = check_tree(stream, core, n, budget, True)
    print(f"Verified R({n}) >= {budget + off + 1} with {leaves} leaves")


if __name__ == "__main__":
    rebuild(int(sys.argv[1]))
