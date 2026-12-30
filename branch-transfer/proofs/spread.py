"""Pressure on actual residue classes after deleting the multiples of b.

One fixed schedule, with all common controls copied from dyadic. This uses
only the original moduli, before any prime compression. See SPREAD.md.
"""

from itertools import combinations
from functools import lru_cache
from fractions import Fraction as F
from math import factorial, prod, gcd
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
from baseline import P, HERE, S, build, fmt, require, c, elementary_checks, mid_tail, schedule
from count_base import mass_table, scalar
from initial import STANDARD
from extended import COUNT, LIMIT

CUTOFF = 10001
SHORT = 239999
RATE = F(11, 6)
PRICE = 10**16
OLD_FLOOR = F(173, 200)
# The same tests work for any b <= 1000 supported on these eleven primes.
LIST = tuple(range(2, 33)) + (
    33,
    35,
    36,
    40,
    42,
    45,
    48,
    50,
    54,
    60,
    63,
    64,
    70,
    72,
    75,
    80,
    84,
    90,
    96,
    100,
    105,
    108,
    120,
    128,
    -6,
    -12,
    -24,
    -48,
    -18,
    -36,
    -72,
    -30,
    -60,
    -120,
    -210,
)


def up(x):
    return -(-x // 1)


def mask(n):
    val = 0
    for j, p in enumerate(P):
        if n % p == 0:
            val |= 1 << j
            while n % p == 0:
                n //= p
    return val if n == 1 else None


@lru_cache(None)
def old_multiples(b):
    h = mask(b)
    require(h is not None and b > 1, "smooth base")
    # Exact Euler sums, then remove all forbidden small moduli.
    amt = [F(0)] * 2048
    for t in range(2048):
        if t & h == h:
            amt[t] = F(1, b) * prod(
                F(p if h >> j & 1 else 1, p - 1) for j, p in enumerate(P) if t >> j & 1
            )
    for m in range(b, CUTOFF, b):
        t = mask(m)
        if t is not None:
            amt[t] -= F(1, m)
    require(min(amt) >= 0, "old multiples")
    return amt


def factors(b):
    powers = []
    for p in P:
        if b % p:
            continue
        z = 1
        while b % p == 0:
            z *= p
            b //= p
        powers.append(z)
    require(b == 1, "old powers")
    return tuple(powers)


def old_losses(b, Q):
    divisors = (b,) if b > 0 else factors(-b)
    counts = [F(0)] * 2048
    for i in range(1, len(divisors) + 1):
        for part in combinations(divisors, i):
            w = old_multiples(prod(part))
            counts = [x + (y if i % 2 else -y) for x, y in zip(counts, w)]
    odd, even = STANDARD.masses(CUTOFF, 0)
    require(all(0 <= x <= y for x, y in zip(counts[::2], odd)), "deleted odd rows")
    avoid = STANDARD.zeta(counts[::2])[::-1]
    total = F(0)
    price = F(0)
    for i, (gross, removed) in enumerate(zip(even, counts[1::2])):
        require(0 <= removed <= gross, "deleted even rows")
        touched = avoid[0] - avoid[i]
        cost = removed + (gross - removed) * touched / (1 + touched)
        total += cost * Q[2046 - 2 * i]
        price += (removed + counts[2 * i]) * Q[2046 - 2 * i]
    return OLD_FLOOR * total, price


def stages(folder, rows, omega, bases):
    selected = [(p, a * (10**6 // den)) for p, a, den in rows if p <= LIMIT and 10**6 % den == 0]
    require(len(selected) == COUNT, "complete profile")
    eta = prod(F(p - 1, p) for p in P)
    with (folder / "spread.txt").open("w", encoding="ascii") as f:
        print(len(selected), file=f)
        print(*(int(S * eta * x) for x in omega), file=f)
        for p, a in selected:
            print(p, a, file=f)
    exe = build(folder, "spread", HERE / "spread.cpp")
    output = check_output([str(exe), *map(str, bases)], cwd=folder, text=True).splitlines()
    require(len(output) == 2 + len(bases), "number of deletion tests")
    print(*output[:2], sep="\n", flush=True)
    result = {}
    for exp, line in zip(bases, output[2:]):
        b, live, groups, m, n = map(int, line.split())
        require(b == exp and 0 < groups <= live and 0 < m < S and 0 < n < S, "deletion data")
        result[b] = (F(m, S), F(n, S))
    return result


def prices(rows):
    """Directed upper caps for eligible m up to one million."""
    end = 1000000
    tag = [PRICE] * (end + 1)
    high = bytearray(end + 1)
    for p, a, den in rows:
        if p > SHORT:
            break
        require(F(den, den - a) <= RATE, "rate maximum")
        for t in range(p, end + 1, p):
            tag[t] = -(-(tag[t] * den) // (den - a))
            high[t] += 1
    # Remove numbers with a larger prime. At most one such prime
    # can occur below the explicit threshold.
    for p, a, den in rows:
        if p <= SHORT:
            continue
        if p > end:
            break
        for t in range(p, end + 1, p):
            high[t] = 100
    # Every row price can also include the old odd survival factor off
    # its support. For a chosen test cell take the union with that support.
    supp = [0] * (end + 1)
    for j, p in enumerate(P):
        for t in range(p, end + 1, p):
            supp[t] |= 1 << j
    full = [0 if i < CUTOFF or n > 9 else -(-u // i) for i, (u, n) in enumerate(zip(tag, high))]
    return full, supp, high


def cap_list(code, table, survival, later):
    b = abs(code)
    separate = code < 0
    raw, supp, rough = table
    end = len(raw) - 1
    divs = factors(b) if separate else (b,)
    mask_b = mask(b)
    w = [up(PRICE * x) for x in survival]
    limit = up(PRICE * max(RATE**3 / end, RATE**4 / (min(divs) * 37 * 41 * 43 * 47)))
    caps = []
    seen = bytearray(end + 1)
    for d in divs:
        for m in range(d, end + 1, d):
            if not raw[m] or seen[m] or (later and not rough[m]):
                continue
            seen[m] = 1
            h = gcd(b, m)
            v = -(-(w[supp[m] | mask_b] * raw[m] * h) // (PRICE * b))
            if v > limit:
                caps.append(v)
    return sorted(caps, reverse=True), limit


def needed(data, price):
    if price <= 0:
        return 0
    caps, limit = data
    target = up(PRICE * price)
    total = 0
    for i, v in enumerate(caps, 1):
        total += v
        if total >= target:
            return i
    return len(caps) + up(F(target - total, limit))


def quotas(code, survival, whole, risk, table):
    # For one prime power or the union of several, all rows outside
    # the deletion family are independent of the final digits jointly.
    b = abs(code)
    fs = factors(b)
    p = prod(r for r in P if b % r == 0) if code < 0 or len(fs) == 1 else 1
    groups = b // p
    ceiling = survival[mask(groups)]
    old_cap = sum(v * w for v, w in zip(survival, old_multiples(b))) if code > 0 else F(0)

    def scores(later=False):
        caps = cap_list(code, table, survival, later)
        labels = []
        total = 0
        for r in range(groups):
            lower = (whole - F(r, groups) * ceiling) / p - risk - (old_cap if later else 0)
            # For a union one row can be counted for several parents.
            # Work with the per-parent cap in that case. For ordinary
            # multiples, aggregate the distinct rows over all parents.
            if code < 0:
                n = needed(caps, lower / (groups - r))
            else:
                count = needed(caps, lower)
                if not r:
                    total = count
                n = up(F(count, groups - r))
            if not n:
                break
            labels.append(n)
        return labels, total

    h, total = scores()
    later, rest = scores(True) if code > 0 and b <= 32 else ([], 0)
    return p, h, later, total, rest


def spread(folder, rows, Q, ordinary, omega, record, bases=LIST, joint=None):
    import cylinders

    require(record["max_rate"] + OLD_FLOOR <= 1, "old rate")
    require(
        len(set(bases)) == len(bases)
        and all(1 < abs(b) <= 1000 and mask(abs(b)) is not None for b in bases),
        "base list",
    )
    # The price for primes beyond 239999 uses the original shorter tail.
    _, middle, tail = mid_tail(c, ordinary, rows)
    risk = middle + tail
    z = sum(up(F(10**15 * den, (p - 1) * (den - a))) for p, a, den in rows if p <= SHORT)
    z = F(z, 10**15)
    eta = prod(F(p - 1, p) for p in P)
    require(0 < z < 2, "elementary symmetric tail")
    high = z**10 / (eta * factorial(10) * (1 - z / 11))
    print("Smaller horizon", SHORT, "tail upper", fmt(risk), "ten-prime allowance", fmt(high))
    rebates = stages(folder, rows, omega, bases)
    table = prices(rows)
    hits = {}
    if joint is None:
        joint = cylinders.evaluate(folder)
    basic = [Q[2046 & ~s] for s in range(2048)]
    for b, (amount, saved) in rebates.items():
        old, _ = old_losses(b, Q)
        g = Q[-1] + old - record["finite"] + amount + saved
        cut = high * sum(F(1, d) for d in (factors(-b) if b < 0 else (b,)))
        bad = risk / Q[-1] + cut
        p, h, later, total, rest = quotas(b, basic, g, bad, table)

        def merge(a, b):
            return [max(x, y) for x, y in zip(a + [0] * len(b), b + [0] * len(a)) if x or y]

        if cylinders.split(b):
            comp, area = joint.upper(b)
            lower = comp[0] - area
            danger = risk * comp[0] / Q[-1] + cut
            p1, h0, l0, t0, r0 = quotas(b, comp, lower, danger, table)
            require(p == p1, "grid agreement")
            print(
                "Nested",
                b,
                "survival",
                fmt(comp[0], False),
                "cost",
                fmt(area),
                "pressure",
                fmt(lower, False),
                "risk",
                fmt(danger),
                "lower counts",
                *h0,
                "later",
                *l0,
            )
            h = merge(h, h0)
            later = merge(later, l0)
            total = max(total, t0)
            rest = max(rest, r0)
        if p > 1 and b > 0:
            print(
                "All parents",
                b,
                "disjoint shifted pairs",
                total,
                "later",
                rest,
                "disjoint full tuples",
                total if p == 2 else up(F(total, p)),
                "later",
                rest if p == 2 else up(F(rest, p)),
            )
            if b == 4:
                require(total >= 3300 and rest >= 1872, "global matching at four")
        hits[b] = (p, h, later)
        print(
            "Base",
            b,
            "scalar",
            fmt(amount, False),
            "joint",
            fmt(saved, False),
            "old",
            fmt(old, False),
            "pressure",
            fmt(g, False),
            "risk",
            fmt(bad),
            "children",
            p,
            "combined counts",
            *h,
            "later",
            *later,
            flush=True,
        )
    return hits


if __name__ == "__main__":
    Q, ordinary, weights, _ = mass_table()
    rows = list(schedule(c))
    elementary_checks(rows)
    with TemporaryDirectory(prefix="c90-spread-") as td:
        folder = Path(td)
        record = {}
        scalar(folder, c, rows, Q, weights, deficit_floor=OLD_FLOOR, record=record)
        results = spread(folder, rows, Q, ordinary, weights, record)
        require(len(results[12][1]) >= 4 and len(results[4][1]) == 2, "tested residue patterns")
        for code, expected in [
            (4, [1650, 329]),
            (12, [698, 335, 132, 17]),
            (24, [216, 99, 38, 7]),
            (-12, [807, 666]),
            (-24, [384, 345, 272, 87]),
            (-210, [27]),
        ]:
            counts = results[code][1]
            require(
                len(counts) >= len(expected) and all(u >= v for u, v in zip(counts, expected)),
                "actual label quotas",
            )
        require(results[3][2] and results[3][2][0] >= 852, "later ternary rows")
        print("PASS under the analytic reduction, dispersion of actual labels at 10001")
