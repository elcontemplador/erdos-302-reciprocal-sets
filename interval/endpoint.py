"""An all-height continuation of the finite calculation, by exact moments."""

from fractions import Fraction as F
from math import factorial

from renewal import ROOT, B, D, Q, baseline, bounds, fill, initial, rectangles, require

C0 = F("0.305")
T = 192
H = 512
DEG = 12
A0, A1 = F("0.222820"), F("0.222821")


def log12(y):
    require(1 <= y <= 2, "outside log interval")
    t = (y - 1) / (y + 1)
    u = sum(2 * t**j / j for j in range(1, 30, 2))
    return u, u + 2 * t**31 / (31 * (1 - t * t))


L2, U2 = log12(F(2))


def log_low(x):
    y = F(x)
    k = 0
    while y >= 2:
        y /= 2
        k += 1
    return k * L2 + log12(y)[0]


def exp_lo(x):
    require(0 <= x <= 5, "outside exponential interval")
    z = F(1)
    for i in range(20, 0, -1):
        z = 1 + z * x / i
    return z


def alpha_check():
    require(L2 > F("0.693"), "log two")

    # Integral from zero to one half of t^(-a)/(1-t), using 48 terms.
    def series(a):
        return sum(F(1, 2**j) / (j - a) for j in range(1, 49))

    h = A0 * U2
    ex = exp_lo(h) + h**21 / factorial(21) / (1 - h / 22)
    require(ex * (series(A0) + F(1, 2**48) / 48) < 1, "lower root bracket")
    require(exp_lo(A1 * L2) * series(A1) > 1, "upper root bracket")


def down(x):
    return F((x * 10**13) // 1, 10**13)


def power_low(x, alpha=A0):
    # Quantize the lower log before exponentiation to keep fractions short.
    return down(exp_lo(alpha * down(log_low(x))))


def tail(table):
    alpha_check()
    for i, h in table:
        if 40 * D <= i < H * D:
            require(F(h, Q) * power_low(F(i, D)) > C0, ("base for power", i))
    part = [(i, h) for i, h in table if i < T * D]
    require(part[0][0] == D and (T * D in {i for i, h in table}), "grid split")
    endpoints = part + [(T * D, 0)]
    rect = list(rectangles(part, T * D))
    amplitude = sum(F(h, Q) for l, r, h in rect)
    # Integral of t^(-alpha) (t/T)^j is T^(1-alpha)/(j+1-alpha).
    factor = C0 * T / power_low(T)
    m = []
    for j in range(DEG):
        p = j + 1
        z = sum(h * (r**p - l**p) for (l, h), (r, _) in zip(endpoints, endpoints[1:]))
        m.append(F(z, Q * p * D**p * T**j) - factor / (p - A1))
    require(min(m) >= 0, "a moment bound is negative")
    r = F(T, H)
    remainder = factor * r**DEG / ((DEG + 1 - A1) * (1 - r))
    prime_error = F(10) * (amplitude + C0) / H**2
    require(F(2, 5) * (2 / L2) ** 3 < 10, "prime constant")
    require(m[0] > remainder + prime_error, "insufficient surplus")
    print("Zeroth moment lower bound", down(m[0]))
    print("Upper bound for all errors", -down(-remainder - prime_error))
    print("All", DEG, "moment tests and the power base passed.")


def milestones(table):
    require(
        all(
            baseline(n) >= F(5 * n - 2, 8) and baseline(n + 8) == baseline(n) + 5 for n in range(8)
        ),
        "residue check",
    )
    floor_loss = F(1, 4 * 2**B)
    for x, goal in [(57, "0.75"), (340, "0.7085"), (512, "0.70")]:
        w = min(F(h, Q) for i, h in table if B * D <= i < x * D)
        require(F(5, 8) + w - floor_loss > F(goal), ("finite milestone", x))
        print("Through log2 N <", x, "above base grid, density >", goal)
    for x, goal in [
        (512, "0.70"),
        (1024, "0.69"),
        (2048, "0.68"),
        (65536, "0.65"),
        (2**22, "0.635"),
    ]:
        # Bound x^alpha above by a series with a geometric tail.
        require(x & (x - 1) == 0, "power of two")
        y = A1 * (x.bit_length() - 1) * U2
        v = exp_lo(y) + y**21 / factorial(21) / (1 - y / 22)
        require(F(5, 8) + C0 / v - floor_loss > F(goal), ("power milestone", x))
        print("Through log2 N <=", x, "on power range, density >", goal)


if __name__ == "__main__":
    table = fill(initial(bounds(B, ROOT)), H)
    tail(table)
    milestones(table)
    print("All numerical checks passed.")
