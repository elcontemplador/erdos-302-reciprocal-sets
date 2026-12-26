"""Check the transfer constants using exact integers and fractions.

No attempt is made here to establish the imported loss estimates.
The hypothesis and the proof are stated in TRANSFER.md.
"""

import hashlib
import json
from pathlib import Path

from flow import UNITS, compare
from overshoot import floor
from spatial import evaluate, require

HERE = Path(__file__).resolve().parent
BASELINE = 5954580153067979419
ROW_FILE = "d3c2645b8aead9bcc94c2543c1f08d6ddffed5a220e1ec6b5551c77b4995839b"


def check():
    if not __debug__:
        raise RuntimeError("Run without -O so that precision checks are enabled.")
    data = (HERE / "rows_final.json").read_bytes()
    require(hashlib.sha256(data).hexdigest() == ROW_FILE, "wrong reference rows")
    rows = json.loads(data)
    cells = json.loads((HERE / "shift.json").read_bytes())
    require(len(rows) == 196 and len(cells) == 144, "unexpected size")
    saving = evaluate(rows, cells, shift=True)
    require(saving == 566580157767461933, "different erasure cost")
    extra = floor(UNITS * compare(rows, BASELINE, cut=346)[0])
    require(extra == 118713376458118920, "different flow comparison")
    total = BASELINE + saving + extra
    require(total == 6639873687293560272, "wrong sum")
    print("All displayed floats above are informational.")
    print("Verified integer contributions in units of 10^-22")
    print("Imported baseline", BASELINE)
    print("Erasure savings ", saving)
    print("Flow improvement", extra)
    print("Conditional lower bound", f"0.{5 * UNITS // 8 + total:022d}")


if __name__ == "__main__":
    check()
