"""Generate finite lower witnesses for the prime recurrence with greedy.c."""

import lzma
import sys
from pathlib import Path
from time import perf_counter as clock

import numpy as np
from play import run


def anchor(n):
    if n < 6:
        return n, bytearray([0] + [1] * n)
    choices = [(2, 120, 0)]
    if n <= 8192:
        choices.extend([(1, 165, 1350), (2, 165, 450), (2, 100, 0), (2, 120, 450)])
    if n <= 512:
        choices.extend(
            (m, e, f)
            for m in [1, 2]
            for e in [50, 70, 90, 120, 150, 180, 210]
            for f in [0, 450, 900, 1350, 1800]
        )
    return max((run(n, *p) for p in choices), key=lambda p: p[0])


def generate(B):
    t0 = clock()
    outdir = Path("tmp/interval")
    outdir.mkdir(parents=True, exist_ok=True)
    for j in range(5, B + 1):
        p = outdir / f"j{j}.xz"
        if p.exists():
            continue
        side = 1 << j
        words = np.zeros(side, dtype="<u4")
        counts = []
        for i in range(32):
            n = i + 1 if j == 5 else (33 + i) << (j - 6)
            size, b = anchor(n)
            flags = np.frombuffer(b, dtype=np.uint8)[1:]
            assert size == int(flags.sum())
            words[:n] |= flags.astype("<u4") << i
            counts.append((n, size))
            if n > 300000 and i % 8 == 7:
                print("step", j, n, size, round(clock() - t0, 1))
        data = lzma.compress(words.tobytes(), preset=2)
        p.write_bytes(data)
        print(
            j,
            len(data),
            counts[-1],
            round(min(c / n for n, c in counts), 6),
            round(clock() - t0, 2),
            flush=True,
        )


if __name__ == "__main__":
    B = int(sys.argv[1])
    if not 5 <= B <= 23:
        raise ValueError("Choose an integer in [5,23]")
    generate(B)
