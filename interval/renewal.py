"""Rigorously rounded lower bounds for the large-prime recurrence."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path

from finite import baseline, bounds, gains, require

B = 23  # direct sets up to 2**B
D = 64  # logarithmic grid denominator
Q = 10**12  # scale for step heights
R = 10**13  # scale for prime masses
ETA = 37  # (37/64) < log2(3/2)
ROOT = Path(__file__).resolve().parent


def root_upper(i):
    """Return a strict upper enclosure of 2**(i/D), scaled by Q."""
    n = (Q**D) << i
    h = D
    while h > 1:
        n = isqrt(n)
        h //= 2
    require(D == 64, "the grid denominator must be 64")
    return n + 1


def initial(anchors):
    """Bound (f(floor X)-b(floor X))/X for X in each grid cell."""
    g = list(gains(anchors))
    require(len(g) == (1 << B) + 1, "wrong final height")
    for n, extra in enumerate(g[1:], 1):
        require((baseline(n) + extra) * 4 > 3 * n, "direct coverage below 3/4")

    # Compute exact integer floors of the lower and upper real endpoints.
    def lower_floor(i):
        return (root_upper(i) - 1) // Q

    row = []
    for i in range(D, B * D):
        a, b = lower_floor(i), lower_floor(i + 1)
        end = b if (i + 1) % D == 0 else b + 1
        den = root_upper(i + 1)
        w = min(g[t] * Q * Q // min((t + 1) * Q, den) for t in range(a, end))
        row.append((i, w))
    return row


def rectangles(row, stop):
    """A nonnegative decomposition, with endpoints measured in 1/D units."""
    stack = [(0, 0)]
    for right, height in row + [(stop, 0)]:
        left = right
        while height < stack[-1][1]:
            left, h = stack.pop()
            yield left, right, h - max(height, stack[-1][1])
        if height > stack[-1][1]:
            stack.append((left, height))


@lru_cache(maxsize=None)
def error(t, upper):
    """Bound the one-sided error for a prime endpoint >= 2**(t/(2D))."""
    # log 2 > .693. Intermediate bound is Dusart 2010, Theorem 6.10.
    L = F(t * 693, 2 * D * 1000)
    require(t >= 2 * D * 10, "prime endpoint too small")
    if t >= 2 * D * 22:
        value = F(1, 5) / L**3  # Dusart 2018, Theorem 5.6
    elif t >= 2 * D * 14 or not upper:
        value = F(1, 10) / L**2 + F(4, 15) / L**3
    else:
        value = F(1, 2) / L**2  # Rosser and Schoenfeld 1962, Thm 5
    return -((-R * value.numerator) // value.denominator)


def log_lower(num, den):
    """Compute a lower bound for 2 atanh(num/den), scaled by R."""
    t = R * num // den
    y = t * t // R
    # Lower powers through t^13 by Horner, each division downward.
    a = R // 13
    for i in (11, 9, 7, 5, 3, 1):
        a = R // i + a * y // R
    return 2 * t * a // R


def mass(a, b, l, h):
    """A common prime harmonic mass across log2 X in [a/D,b/D]."""
    # Endpoints doubled to handle (x + ETA/D)/2.
    r = min(2 * h, a + ETA)
    if r <= 2 * l:
        return 0
    s = min(2 * h, b + ETA)
    # Choose the smaller of the two arguments of 2 atanh.
    i, j = r - 2 * l, 4 * a - 2 * l - r
    k, m = s - 2 * l, 4 * b - 2 * l - s
    if i * m > k * j:
        i, j = k, m
    lower = log_lower(i, j)
    loss = error(2 * a - 2 * l, False) + error(2 * a - r, True)
    return max(0, lower - loss)


def collision(a):
    # At most half the square of a harmonic mass. log((a+t)/(a-t))
    # is bounded above by 2*(t/a)/(1-(t/a)^2).
    up = -((-2 * R * ETA * a) // (a * a - ETA * ETA))
    up += error(a + ETA, True) + error(a - ETA, False)
    return -((-Q * up * up) // (2 * R * R))


def fill(row, stop):
    start = B * D
    while start < stop * D:
        step = D // 16 if start < 64 * D else D // 4 if start < 128 * D else D // 2
        end = start + step
        require(end + ETA < 2 * start, "unknown quotients")
        total = sum(
            v * mass(start, end, l, h) for l, h, v in rectangles(row, start) if 2 * l < start + ETA
        )
        next_value = total // R - collision(start)
        require(next_value >= 0, "negative profile value")
        row.append((start, next_value))
        start = end
    return row


if __name__ == "__main__":
    table = fill(initial(bounds(B, ROOT)), 512)
    print("cells", len(table), "last cell", table[-1])
