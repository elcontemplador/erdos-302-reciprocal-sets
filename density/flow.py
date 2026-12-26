"""A positive transport comparison of the survival vectors. Exact arithmetic."""

import math
import sys
from fractions import Fraction as F
from pathlib import Path

from overshoot import T0, ceil, exp_bounds, floor, inspect

UNITS = 10**22


def constants():
    # log X_6 > 6000. The reciprocal-prime theorem and all higher
    # intensities give an error < 3*10^-8 for subsequent half-steps.
    assert exp_bounds(T0 + 3)[0] > 6000
    eps = F(3, 10**8)
    assert 1 / F(6000**2) + F(1, 10**12) < eps
    err = F(12, 10**6)
    A = 1 + err - eps
    B = (F(1, 2) - eps) / (F(1, 2) - err)
    cap = math.ceil((T0 + 3) * F(6, 5)) + 28
    assert cap == 39
    return A, B, cap


def poisson_upper(last):
    # Upper bounds on Poisson(395) probabilities with denominator 10^205.
    unit = 10**205
    q = F(606530660, 10**9)
    assert q * exp_bounds(F(1, 2))[0] > 1
    a = ceil(q**790 * unit)
    yield F(a, unit)
    for n in range(1, last + 1):
        a = (395 * a + n - 1) // n
        yield F(a, unit)


def compare(rows, original, cut=346):
    A, B, cap = constants()
    cost = sum(F(3 * (b - a), 10**6 * r) for a, b, r in rows)
    S = cost + F(original, UNITS)
    volume = F(3 * 166666, 4 * 10**6)
    # m_T is bounded for decreasing test functions by Poisson(395).
    # Make the multiplier constant above cut. The penalty uses upper
    # Poisson probabilities and upper multipliers rounded upwards.
    scale = 10**20
    g = A**784
    slopes = [g * B ** max(0, n - cap) for n in range(cut + 1)]
    c = F(floor(scale * slopes[cut]), scale)
    penalty = sum(
        F(ceil(scale * (slopes[cut] - u)), scale) * p for u, p in zip(slopes, poisson_upper(cut))
    )
    gain = (c - 1) * S - volume * penalty
    return gain, c, penalty


if __name__ == "__main__":
    rows = inspect(Path(sys.argv[1]))
    for k in [330, 340, 344, 345, 346, 347, 348, 350]:
        gain, c, p = compare(rows, int(sys.argv[2]), k)
        print(k, float(c), float(p), float(gain), floor(UNITS * gain))
