"""Reduce the per-certificate size. Reindex used cuts, encode, recheck independently."""

import gzip
import json
import lzma
from collections import Counter


def natural(buf, n):
    if n < 0 or type(n) is not int:
        raise ValueError(n)
    while n > 127:
        buf.append((n & 127) | 128)
        n >>= 7
    buf.append(n)


def save(data, p, base, level=3):
    with gzip.open(data, "rb") as f:
        n, b, forced, allcuts = json.loads(next(f))
        assert not forced
        count = Counter()
        for line in f:
            if not line.startswith(b"["):
                continue
            item = json.loads(line)
            if item[0] == 0:
                count[item[1]] += 1
            else:
                count.update(item[1])
    ids = sorted((i for i in count if i >= base), key=lambda j: (-count[j], j))
    cuts = [allcuts[i - base] for i in ids]
    mapping = {i: j for j, i in enumerate(ids, base)}
    remap = lambda i: i if i < base else mapping[i]
    with gzip.open(data, "rb") as f, lzma.open(p, "wb", preset=level) as out:
        next(f)
        out.write((json.dumps([n, b, forced, cuts], separators=(",", ":")) + "\n").encode())
        buf = bytearray()
        for line in f:
            if not line.startswith(b"["):
                natural(buf, int(line) + 1)
                continue
            item = json.loads(line)
            if not item[0]:
                buf.append(0)
                natural(buf, remap(item[1]))
                continue
            scale, indices, weights = item
            buf.append(1)
            natural(buf, scale)
            natural(buf, len(indices))
            v = sorted((remap(i), w) for i, w in zip(indices, weights))
            last = -1
            for i, w in v:
                natural(buf, i - last)
                last = i
            for i, w in v:
                natural(buf, 0 if w == scale else w)
            if len(buf) >= 65536:
                out.write(buf)
                buf.clear()
        if buf:
            out.write(buf)
