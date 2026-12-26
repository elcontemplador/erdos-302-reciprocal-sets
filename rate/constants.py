"""Exact brackets for the parameters in RATE.md. Standard library only."""

from fractions import Fraction as F


def require(ok):
    if not ok:
        raise ArithmeticError("failed rational comparison")


def log_bounds(x, terms=32):
    """For x >= 1 truncate 2 atanh(t), bounding the remainder geometrically."""
    require(x >= 1)
    t = (x - 1) / (x + 1)
    lo = 2 * sum(t**j / j for j in range(1, 2 * terms, 2))
    hi = lo + 2 * t ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))
    return lo, hi


def a(q):
    return 2 / q**2 + 1 / q**3


def difference(q):
    x = a(q)
    base = 1 - x - 3 * (1 - 1 / q**2) + 1 / q**3
    return tuple(base + x * (lx + 3 * lq) for lx, lq in zip(log_bounds(x), log_bounds(q)))


def check(name, interval, lo, hi):
    require(F(lo) < interval[0] <= interval[1] < F(hi))
    print(lo, "<", name, "<", hi)


def main():
    q0, q1 = F("1.5367"), F("1.5368")
    lo, hi = F("1.536703581683743"), F("1.536703581683744")
    require(1 < q0 < lo < hi < q1)
    # A is decreasing, so the difference decreases on this whole interval.
    require(1 < a(q1) < a(q0) < 2)
    require(log_bounds(2 / a(q0))[0] > F(1, 2))
    require(difference(q0)[0] > 0 and difference(q1)[1] < 0)
    require(difference(lo)[0] > 0 and difference(hi)[1] < 0)
    print("Opposite signs at both brackets. A exp(1/2) < 2.")
    print("1.536703581683743 < q < 1.536703581683744")
    x, y = a(hi), a(lo)
    lx, ly = log_bounds(x)[0], log_bounds(y)[1]
    lq, hq = log_bounds(lo)[0], log_bounds(hi)[1]
    check("A", (x, y), "1.1225030049039", "1.1225030049040")
    # x log x - x + 1 is increasing on (1, infinity).
    check("delta", (x * lx - x + 1, y * ly - y + 1), "0.00721458460770", "0.00721458460772")
    b0, b1 = 1 / (ly + 3 * hq), 1 / (lx + 3 * lq)
    check("b", (b0, b1), "0.712007397352", "0.712007397353")
    check("nu", (F(1, 2) + b0 * lx, F(1, 2) + b1 * ly), "0.582280299380", "0.582280299381")


if __name__ == "__main__":
    main()
