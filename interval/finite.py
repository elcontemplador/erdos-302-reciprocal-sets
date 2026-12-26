"""Stand-alone verification of sets encoded in 32 height columns per block."""

import lzma
import struct
from math import gcd, isqrt


def require(ok, message):
    if not ok:
        raise ValueError(message)


def baseline(n):
    return (n + 1) // 2 + (n // 4 + 1) // 2


def check_block(j, directory, full=True):
    end = 1 << j
    data = lzma.decompress((directory / f"j{j}.xz").read_bytes())
    require(len(data) == 4 * end, "incorrect block length")
    bits = int.from_bytes(data, "little")
    lane = ((1 << (32 * end)) - 1) // ((1 << 32) - 1)
    pairs = []
    for i in range(32):
        n = i + 1 if j == 5 else (33 + i) << (j - 6)
        selection = bits & (lane << i)
        require(selection.bit_length() <= 32 * n, "entry beyond height")
        pairs.append((n, selection.bit_count()))
    if full:
        # Simultaneously check all 32 selections. One word per vertex.
        masks = [0] + [v for (v,) in struct.iter_unpack("<I", data)]
        for w in range(3, isqrt(2 * end) + 1):
            for v in range(w // 2 + 1, min(w, end // w + 1)):
                if gcd(v, w) != 1:
                    continue
                u = w - v
                a, b, c = u * v, u * w, v * w
                for d in range(1, end // c + 1):
                    if masks[d * a] & masks[d * b] & masks[d * c]:
                        raise ValueError((j, d * a, d * b, d * c))
    return pairs


def bounds(B, directory, full=True):
    points = []
    for j in range(5, B + 1):
        block = check_block(j, directory, full)
        points.extend(block)
        if full:
            print("Checked through", 1 << j, "final set size", block[-1][1], flush=True)
    return points


def gains(points):
    yield 0
    prev, keep = 0, 0
    for end, items in points:
        for n in range(prev + 1, end + 1):
            yield max(0, max(keep, n - end + items) - baseline(n))
        prev, keep = end, items
