"""Heuristic for position-dependent integer translates of a common barrier."""

import json
import sys
from pathlib import Path

import numpy as np
from overshoot import Z, floor, inspect


def grid(rows, step=1):
    # Cell boundaries in position x. A centre at x means y=1-x over
    # the upper strip scaled by 1/2, or y=x-1/2 in the lower strip.
    pts = {500000, 666667, 1000000}
    for lo, hi, r in rows[::step]:
        pts.add(500000 + hi)
        pts.add(1000000 - 2 * hi)
    return sorted(pts)


def relation(rows, pts):
    right = np.asarray(pts[1:], dtype=np.int64)
    left = np.asarray(pts[:-1], dtype=np.int64)
    up = right[:, None] + right
    low = left[:, None] + left
    imin = np.minimum(
        500000 - (right[:, None] * right) // up,
        (2 * left[:, None] * left + low - 1) // low - 500000,
    )
    prices = sorted(set(r for a, b, r in rows))
    rmap = np.array([prices.index(r) for a, b, r in rows] + [len(prices) - 1])
    bounds = np.array([b for a, b, r in rows])
    ix = rmap[np.searchsorted(bounds, imin)]
    caps = np.zeros((len(prices), max(prices) + 1), dtype=np.int32)
    for i, r in enumerate(prices):
        left = 0
        for k in range(-60, 61):
            right = min(max(prices), floor(r * Z**k))
            caps[i, left + 1 : right + 1] = min(max(prices), floor(r * Z ** (-k)))
            left = right
            if left == max(prices):
                break
    return ix, caps, np.asarray(prices)


def merged(points, s):
    data = []
    for a, b, r in zip(points, points[1:], s):
        if data and data[-1][2] == r:
            data[-1][1] = b
        else:
            data.append([a, b, int(r)])
    return data


def search(w, ix, caps, prices, seed, init=None, epochs=15):
    rng = np.random.default_rng(seed)
    m = prices[np.diag(ix)]

    def maximum(s):
        return np.minimum(m, caps[ix, s].min(axis=1))

    if init is None:
        S = np.minimum(m, (m * rng.uniform(0.78, 1.05, size=len(m))).astype(np.int32))
        S = np.minimum(S, maximum(S))
    else:
        S = np.array(init, dtype=np.int32)
        assert np.all(S <= maximum(S))
    for it in range(epochs):
        lim = maximum(S)
        weight = w * (1 / S - 1 / lim)
        if it == 0:
            order = np.argsort(-weight * rng.uniform(0.35, 2.0, size=len(m)))
        else:
            order = rng.permutation(len(S))
        score = w / S
        start = sum(score)
        for i in order:
            mx = int(m[i])
            s = int(S[i])
            if s == mx:
                continue
            local = caps[ix[i], S]
            if min(local) > s:
                S[i] = min(mx, min(local))
                score[i] = w[i] / S[i]
                s = S[i]
                if s == mx:
                    continue
            # A larger threshold can force other thresholds down. Check all
            # relevant step values, plus trial points within the gaps.
            T = np.unique(
                np.r_[s + 1, mx, local[(local > s) & (local <= mx)], rng.integers(s + 1, mx + 1, 6)]
            )
            trial = np.minimum(caps[ix[i], T[:, None]], S)
            trial[:, i] = T
            fee = (w / trial).sum(axis=1)
            j = fee.argmin()
            if fee[j] + 1.0e-19 < score.sum():
                S = trial[j].copy()
                score = w / S
        assert np.all(S <= maximum(S))
        if start - sum(score) < 1e-14 and it >= 2:
            break
    return S


def run(rows, path, runs, step=1):
    pts = grid(rows, step)
    ix, caps, prices = relation(rows, pts)
    w = np.diff(pts) / 2.0e6
    best = 1
    init = None
    for run in range(runs):
        s = search(w, ix, caps, prices, run + 434, init if run % 3 == 2 else None)
        cost = sum(w / s)
        if cost < best:
            best = cost
            init = s
            cells = merged(pts, s)
            print(run, len(cells), len(set(s)), cost, flush=True)
            Path(path).write_text(json.dumps(cells) + "\n")


if __name__ == "__main__":
    run(
        inspect(Path(sys.argv[1])),
        sys.argv[2],
        int(sys.argv[3]),
        int(sys.argv[4]) if len(sys.argv) > 4 else 1,
    )
