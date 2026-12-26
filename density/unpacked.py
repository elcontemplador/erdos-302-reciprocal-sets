"""Reproduce the two #302 cost reductions without packing, imports from
the other verifiers or external libraries. All bound decisions are exact.
"""

from bisect import bisect_left
from fractions import Fraction as R
from math import ceil, factorial, floor

Q = 2**56
P = 10**32
z = R(127, 100)


def exp(x):
    """Bracket exp(x) for x in [0,10] via scaling and squaring."""
    assert 0 <= x <= 10
    small = x / 64
    t = a = R(1)
    for j in range(1, 48):
        t = t * small / j
        a += t
    # Tail after term 47 bounded by twice term 48
    b = a + t * small / 24
    lo, hi = floor(a * 10**80), ceil(b * 10**80)
    for _ in range(6):
        lo, hi = lo**2 // 10**80, -(-(hi**2) // 10**80)
    return R(lo, 10**80), R(hi, 10**80)


def setup():
    assert exp(R(5713, 1000))[0] > 300
    assert R(1, 90000) + R(1, 10**12) < R(12, 10**6)
    # Sieve primes and sum the exact fixed-point grid.
    odd = set(range(3, 10001, 2))
    for u in range(3, 101, 2):
        odd.difference_update(range(u * u, 10001, 2 * u))
    assert len(odd) == 1228
    lower = [0, R("5.47449") - R(1, 180000)]
    upper = [0, R("5.47451") + R(1, 180000)]
    for j in range(2, 45):
        m = sum(P // (p**j) for p in odd)
        lower.append(R(m, P))
        upper.append(R(m + 1228, P) + R(1, (j - 1) * 10000 ** (j - 1)))
    # Remainder beyond exponent 44
    tail = lambda s: s**45 * R(47, 44) / (45 * 3**44 * (3 - s))
    a = sum(upper[j] / j for j in range(1, 45)) + tail(R(1))
    p = [floor(P / exp(a)[1])]
    for i in range(1, 45):
        p.append(floor(sum(v * lower[i - k] for k, v in enumerate(p)) / i))
    p = [a * Q // P for a in p]
    pin = exp(R("0.500012"))[1]
    step = [floor(Q * R("0.499988") ** j / (pin * factorial(j))) for j in range(13)]
    assert sum(step) < Q and sum(p) < Q
    left = sum(lower[j] * (z**j - 1) / j for j in range(1, 45))
    right = sum(upper[j] * (z**j - 1) / j for j in range(1, 45)) + tail(z)
    dl = floor(exp(left)[0] * P)
    du = ceil(exp(right)[1] * P)
    fl, fu = exp(R("0.135"))
    f = floor(P * fl)
    g = ceil(P * fu)
    levels = []
    for i in range(791):
        levels.append((dl, du))
        dl, du = dl * f // P, -(-du * g // P)
    print("D0", levels[0], "initial and kernel masses", sum(p), sum(step), flush=True)
    return p, step, levels


down = [floor(P * z**n) for n in range(650)]
up = [ceil(P * z**n) for n in range(650)]


def score(r, p, step, levels):
    # Conventional convolution of nonnegative 56-bit integer arrays.
    state = p[:]
    offset = 0
    excess = 0
    for i, (l, u) in enumerate(levels):
        if i:
            dest = [0] * (len(state) + 12)
            for j, w in enumerate(state):
                for k, v in enumerate(step):
                    dest[j + k] += v * w
            state = [v // Q for v in dest]
        assert 0 <= sum(state) < Q
        safe = bisect_left(up, l * r)
        hit = bisect_left(down, u * r)
        assert 0 <= safe <= hit < 650 and offset + len(state) < 650
        excess += (
            sum(
                state[j - offset] * (down[j] - u * r)
                for j in range(max(offset, hit), offset + len(state))
            )
            // u
        )
        del state[max(0, safe - offset) :]
        if not any(state):
            break
        first = next(j for j, x in enumerate(state) if x)
        offset += first
        state = state[first:]
    assert 0 <= excess < Q
    return excess
