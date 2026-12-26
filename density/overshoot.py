"""A rational first-crossing certificate for the even-partner deletion cost."""

import json
from fractions import Fraction as F
from math import factorial, isqrt

# Prime cutoff X_i=exp(exp(t0 + i/2)). Time includes the observation shift.
Z = F(127, 100)
T0 = F(5713, 1000)
STEPS = 790
LIM = 10000
ORDER = 44
PREC = 10**32
BITS = 56
Q = 1 << BITS
WIDTH = 2 * BITS + 2


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def exp_bounds(x):
    """Lower and upper rational bounds for exp(x) for 0 <= x < 10."""
    assert 0 <= x < 10
    s = t = F(1)
    for k in range(1, 81):
        t = t * x / k
        s += t
    return s, s + t * x / 81 / (1 - x / 82)


def prime_bounds():
    # Rosser and Schoenfeld (1962), Thm 5, and .26149 < B < .26151.
    assert exp_bounds(T0)[0] > 300
    err = F(1, 2 * 300**2)
    lo = [F(0), T0 + F(26149, 100000) - F(1, 2) - err]
    hi = [F(0), T0 + F(26151, 100000) - F(1, 2) + err]
    primes = [n for n in range(3, LIM + 1, 2) if all(n % d for d in range(3, isqrt(n) + 1, 2))]
    for j in range(2, ORDER + 1):
        a = sum(PREC // p**j for p in primes)
        lo.append(F(a, PREC))
        hi.append(F(a + len(primes), PREC) + F(1, (j - 1) * LIM ** (j - 1)))
    return lo, hi


def remainder(z):
    # Bound sum_{j>ORDER, p>=3} (z/p)^j/j by a geometric tail
    # and bound sum_{n>=3} (3/n)^(ORDER+1) by 1+3/ORDER.
    return (z / 3) ** (ORDER + 1) * (1 + F(3, ORDER)) / (ORDER + 1) / (1 - z / 3)


def prepare():
    lo, hi = prime_bounds()

    def series(v, weight):
        return sum(weight(j) * v[j] / j for j in range(1, ORDER + 1))

    # Bounds for the initial distribution by logarithmic differentiation.
    p = [1 / exp_bounds(series(hi, lambda j: 1) + remainder(F(1)))[1]]
    p[0] = F(floor(p[0] * PREC), PREC)
    for k in range(1, ORDER + 1):
        a = sum(p[k - j] * lo[j] for j in range(1, k + 1)) / k
        p.append(F(floor(a * PREC), PREC))
    initial = [floor(x * Q) for x in p]

    # Unit-jump terms in log pgf of a step. Higher intensities < 10^-12.
    assert F(1, 90000) + F(1, 10**12) < F(12, 10**6)
    weight0 = 1 / exp_bounds(F(500012, 10**6))[1]
    trans = [floor(Q * weight0 * F(499988, 10**6) ** j / factorial(j)) for j in range(13)]
    assert sum(initial) < Q and sum(trans) < Q

    # Uniform log D_i upper/lower bounds with slope .135 per step.
    a = series(lo, lambda j: Z**j - 1)
    b = series(hi, lambda j: Z**j - 1) + remainder(Z)
    dl = floor(PREC * exp_bounds(a)[0])
    du = ceil(PREC * exp_bounds(b)[1])
    fl, fu = exp_bounds((Z - 1) / 2)
    fl, fu = floor(PREC * fl), ceil(PREC * fu)
    levels = []
    for i in range(STEPS + 1):
        levels.append((dl, du))
        dl = dl * fl // PREC
        du = (du * fu + PREC - 1) // PREC
    return initial, trans, levels


def pack(values):
    return sum(value << (WIDTH * i) for i, value in enumerate(values))


def constants():
    initial, trans, levels = prepare()
    powers = [(floor(PREC * Z**n), ceil(PREC * Z**n)) for n in range(650)]
    masks = [0]
    for _ in powers:
        masks.append((masks[-1] << WIDTH) + Q - 1)
    return pack(initial), pack(trans), levels, powers, masks


def bonus(R, aux):
    """Lower bound on E[(M_tau-R)1_{tau <= 790}] in units of 1/Q."""
    state, trans, levels, powers, masks = aux
    safe = hit = total = 0
    for i, (dl, du) in enumerate(levels):
        if i:
            state = (state * trans) >> BITS
        while powers[safe][1] < R * dl:
            safe += 1
        while powers[hit][0] < R * du:
            hit += 1
        assert safe <= hit
        # The lower input mass of certain first hits is disjoint in time.
        v = state >> (hit * WIDTH)
        n = hit
        acc = 0
        while v:
            mass = v & (Q - 1)
            acc += mass * (powers[n][0] - R * du)
            n += 1
            v >>= WIDTH
        total += acc // du
        # Keep only paths known to have missed. Drop the ambiguity band.
        state &= masks[safe]
    assert 0 <= total < Q
    return total


def inspect(path):
    return json.loads(path.read_text(encoding="ascii"))
