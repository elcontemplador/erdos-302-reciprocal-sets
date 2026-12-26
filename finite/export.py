"""Read the table, check the plain text expansion or compare to Koch's CSV."""

from pathlib import Path
import hashlib
import csv
import json
import sys

HERE = Path(__file__).resolve().parent
CSV_DIGEST = "b219b90f57d2693629c8664b46503bafa6ea05498e425535a0c17a80616f647f"


def expansion():
    result = {}
    for a, b, r, _, _ in json.loads((HERE / "table.json").read_bytes()):
        for n in range(a, b + 1):
            if n in result or (result and max(result) + 1 != n):
                raise ValueError(f"Bad endpoint {n}")
            result[n] = n - r
    return result


def compare(values, path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != CSV_DIGEST:
        raise ValueError("Expected the cited unchanged Table_1_to_10000.csv")
    data = {int(row["N"]): row for row in csv.DictReader(raw.decode("utf-8-sig").splitlines())}
    exact = above = below = 0
    for n, v in values.items():
        row = data[n]
        lo, hi = int(row["f_min"]), int(row["f_max"])
        if not lo <= v <= hi or (row["f_exact"] and int(row["f_exact"]) != v):
            raise ArithmeticError((n, v, lo, hi))
        exact += bool(row["f_exact"])
        above += v > lo
        below += v < hi
    print("Previously exact in that CSV", exact)
    print("Rows with empty exact field", len(values) - exact)
    print("Strictly above its lower endpoint", above)
    print("Strictly below its upper endpoint", below)


if __name__ == "__main__":
    values = expansion()
    content = "".join(f"{n} {v}\n" for n, v in values.items())
    if sys.argv[1:] == ["--print"]:
        print(content, end="")
    else:
        if content != (HERE / "values.txt").read_text("ascii"):
            raise ArithmeticError("The expansion differs from values.txt")
        print("Plain text expansion agrees with table.json", len(values), "rows")
        if len(sys.argv) > 1:
            compare(values, sys.argv[1])
