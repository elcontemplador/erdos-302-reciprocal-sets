"""Second check of PRIMES.md from the 19 membership files alone.

python -B prime_audit.py [directory containing j5.xz through j23.xz]

Uses byte histograms, nonprimitive triples, binary-search endpoints,
dyadic arithmetic, incremental interval weights and Decimal's correctly
rounded ln and exp. No other project module is imported.
"""

import lzma
import sys
from array import array
from collections import Counter
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

U = 128  # log2 coordinate units
S = 1 << 46  # density and mass units
E = 74  # eta * U
C = F(61, 200)
T, H = 192, 512


def check(condition, info):
    if not condition:
        raise ValueError(info)


def anchors(folder):
    for j in range(5, 24):
        size = 1 << j
        data = lzma.decompress((folder / f"j{j}.xz").read_bytes())
        check(len(data) == 4 * size, j)
        mask = array("I", [0])
        check(mask.itemsize == 4, "need 32 bit words")
        mask.frombytes(data)
        if sys.byteorder != "little":
            mask.byteswap()
        # Permit repetitions of the same triple in the enumeration.
        v = 2
        while v * (v + 1) <= size:
            for u in range(1, min(v, size // v - v + 1)):
                a = u * v
                b, c = a + u * u, a + v * v
                for d in range(1, size // c + 1):
                    if mask[a * d] & mask[b * d] & mask[c * d]:
                        raise ValueError((j, d * a, d * b, d * c))
            v += 1
        # Count each group of eight bitplanes by byte frequencies.
        for offset in range(4):
            column = data[offset::4]
            freq = Counter(column)
            for k in range(8):
                i = offset * 8 + k
                n = i + 1 if j == 5 else (33 + i) * size // 64
                bit = 1 << k
                check(all(not x & bit for x in set(column[n:])), (j, i))
                yield n, sum(t for x, t in freq.items() if x & bit)


def base(n):
    return 5 * (n // 8) + (0, 1, 1, 2, 3, 4, 4, 5)[n % 8]


def grid_floor(i):
    """floor(S * 2**(i/64)), using an integer binary search."""
    target = 1 << (46 * 64 + i)
    lo, hi = 0, S << (i // 64 + 1)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**64 <= target:
            lo = mid
        else:
            hi = mid
    return lo


def direct(folder):
    surplus = array("I", [0])
    start = prev = 0
    for end, count in anchors(folder):
        check(end > start, end)
        for n in range(start + 1, end + 1):
            lower = max(prev, count - (end - n), base(n))
            check(4 * lower > 3 * n, n)
            surplus.append(lower - base(n))
        prev, start = count, end
    check(start == 2**23, start)
    print("Direct check through", start, "last size", prev, flush=True)
    low = 2 * S
    for i in range(64, 23 * 64):
        high = grid_floor(i + 1)
        # 2**(k/64) can be integral only for 64 dividing k.
        ceiling = high // S + int((i + 1) % 64 != 0)
        density = min(
            surplus[n] * S * S // min((n + 1) * S, high + 1) for n in range(low // S, ceiling)
        )
        yield 2 * i, density
        low = high


def ceil_ratio(n, d):
    return (n + d - 1) // d


@lru_cache(None)
def error(t, positive):
    check(t >= 10 * U, ("small endpoint", t))
    inv = F(1000 * U, 693 * t)
    if t >= 22 * U:
        e = inv**3 / 5
    elif t >= 14 * U or not positive:
        e = inv**2 * (3 + 8 * inv) / 30
    else:
        e = inv**2 / 2
    return ceil_ratio(S * e.numerator, e.denominator)


def mass(a, b, l, h):
    x = a - min(h, (a + E) // 2)
    y = b - min(h, (b + E) // 2)
    if a - l <= x:
        return 0
    p, q = (a - l, x) if (a - l) * y <= (b - l) * x else (b - l, y)
    # Sum 2 atanh((p-q)/(p+q)) by adding lower powers explicitly.
    z = ((p - q) << 46) // (p + q)
    z2 = (z * z) >> 46
    result = 0
    for k in range(1, 22, 2):
        result += (2 * z) // k
        z = (z * z2) >> 46
    return max(0, result - error(a - l, False) - error(x, True))


def profile(folder):
    check(2**101 < 3**64, "eta")
    open_bands, closed = [], []
    row = []

    def add(i, w):
        check(w >= 0, ("negative cell", i))
        delta = w - (row[-1][1] if row else 0)
        row.append((i, w))
        while delta < 0:
            l, width = open_bands.pop()
            lost = min(-delta, width)
            closed.append((l, i, lost))
            delta += lost
            if width > lost:
                open_bands.append((l, width - lost))
        if delta:
            open_bands.append((i, delta))

    for pair in direct(folder):
        add(*pair)
    for lo, hi, step in [(23, 64, 8), (64, 128, 32), (128, 512, 64)]:
        for a in range(lo * U, hi * U, step):
            b = a + step
            check(b + E < 2 * a, "dependency")
            value = sum(v * mass(a, b, l, h) for l, h, v in closed)
            value += sum(v * mass(a, b, l, a) for l, v in open_bands)
            m = ceil_ratio(2 * S * a * E, (a + E) * (a - E))
            m += error((a + E) // 2, True) + error((a - E) // 2, False)
            add(a, (2 * value - m * m) // (2 * S))
    print("Profile cells", len(row), flush=True)
    return row


def power(x, up, exact_alpha=None):
    """Enclose x**alpha for x>=1, using either end of the bracket."""
    check(x >= 1, "power domain")
    with localcontext() as ctx:
        ctx.prec = 38
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        near = ctx.next_plus if up else ctx.next_minus
        alpha = Decimal(exact_alpha or ("0.222821" if up else "0.222820"))
        x = Decimal(x.numerator) / Decimal(x.denominator)
        return F(near((alpha * near(x.ln())).exp()))


def continuation(row):
    a0, a1 = F("0.222820"), F("0.222821")
    with localcontext() as ctx:
        ctx.prec = 38
        check(F(ctx.next_minus(Decimal(2).ln())) > F(693, 1000), "log 2")
    # Use 80 terms for the root bracket and bound the rest geometrically.
    for alpha, lower in [(a0, True), (a1, False)]:
        z = sum(F(1, 1 << j) / (j - alpha) for j in range(1, 81))
        if lower:
            check(power(2, True, "0.222820") * (z + F(1, 80 << 80)) < 1, "root lower")
        else:
            check(power(2, False, "0.222821") * z > 1, "root upper")
    floor_loss = F(1, 4 << 23)
    for x, goal in [(57, "0.75"), (340, "0.7085"), (512, "0.70")]:
        level = min(w for t, w in row if 23 * U <= t < x * U)
        density = F(5, 8) + F(level, S) - floor_loss
        check(density > F(goal), x)
        print("Grid at", x, float(density))
    for x, goal in [
        (512, "0.70"),
        (1024, "0.69"),
        (2048, "0.68"),
        (65536, "0.65"),
        (2**22, "0.635"),
    ]:
        density = F(5, 8) + C / power(x, True) - floor_loss
        check(density > F(goal), x)
        print("Power at", x, float(density))
    best = min((F(w, S) * power(F(i, U), False), F(i, U)) for i, w in row if i >= 40 * U)
    check(best[0] > C, best)
    print("Minimum scaled power", float(best[0]), "at", best[1])
    first = [(i, w) for i, w in row if i < T * U]
    # Integrate jumps by parts. The amplitude equals the positive variation.
    jumps = []
    last = 0
    for i, w in first + [(T * U, 0)]:
        jumps.append((i, w - last))
        last = w
    amp = F(sum(max(0, d) for i, d in jumps), S)
    factor = C * T / power(T, False)
    moments = []
    for p in range(1, 13):
        num = -sum(d * i**p for i, d in jumps)
        exact = F(num * T, S * p * (T * U) ** p)
        moments.append(exact - factor / (p - a1))
    check(min(moments) >= 0, moments)
    check(F(2, 5) * F(2000, 693) ** 3 < 10, "prime error")
    r = F(T, H)
    cost = factor * r**12 / ((13 - a1) * (1 - r)) + 10 * (amp + C) / H**2
    check(moments[0] > cost, (moments[0], cost))
    print("M0", float(moments[0]), "cost", float(cost), "amplitude", float(amp))
    print("All checks passed.")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    continuation(profile(folder))
