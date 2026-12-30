"""Common residue tests on the enlarged joint function.

The upper budgets are proved by split_budget.py. This verifier proves the
cut side, including the conditional consequences for the original rows.
There are no optimizer inputs. All lower prices are rounded down.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, build, fmt, require
from continuation import STANDARD_RATES, K
from extended import change
from initial import Initial
from prefix import SupportTree
from split_budget import BUDGET

UNIT = 10**18
D = 10**6
TOP = 10**6
DEPTH = 12
LIMIT = 199
HEIGHT = 105
GRID = 1 << 54
BINARY = 3


def coefficients(block):
    """Lower bounds on the binary cell average, on supports containing 3.

    For the deep later increments drop just the deep old terms.
    These pairs are absent from the binary prices and from the transfers.
    """
    require(block.last == 43 and K == 12465 and BINARY == 3, "old block")
    W = block.law(K)[0][::2][::-1]
    masses = block.masses(K, BINARY)[1:]
    tree = SupportTree(block, 1)
    tree.check(block)

    def apply(t, z):
        return z[t] + sum(a * (z[t] - z[u]) for u, _, a in tree.out(t))

    hit = list(range(1, block.size, 2))
    K3 = [apply(t, W) for t in hit]
    costs = []
    for e in range(1, BINARY + 2):
        m = [
            w
            * sum(
                (1 << min(e, d)) * a
                for d, a in enumerate(row, 1)
                if min(d, e) <= BINARY
            )
            for w, row in zip(W, zip(*masses))
        ]
        z = block.zeta(m)[::-1]
        x = [max(0, int((k - apply(t, z)) * D)) for k, t in zip(K3, hit)]
        require(0 < min(x) <= max(x) <= D, "positive coefficient at every 3-hit")
        costs.append(x)
    print(
        "Cell floors at depths 1, 2, 3 and above",
        *[min(x) for x in costs],
        "per million",
        flush=True,
    )
    return list(zip(*costs))


def suffix(tmp, alt):
    """Run the unrestricted height envelope through the full horizon.

    Expose the array immediately AFTER each requested prime. Every grid
    used for the short probe heights contains the corresponding integer.
    """
    probe = r"""
        if(p<=199){
            check(pure && p>=47 && N==1 && !CAPPED);
            cout << "Probe " << p << " " << d << " " << show(lam-S);
            for(int h=1;h<=210;++h){
                check(grid[h-1].h==h);
                cout << " " << show(next[h]);
            }
            cout << endl;
            if(p==47) return;
        }
"""
    source = change(
        (HERE / "suffix.cpp").read_text(encoding="ascii"),
        [
            ("if (pure && (p <= 103 || p > CUT)) continue;", probe, 1),
            ("    run(sel,false);", "", 1),
        ],
    )
    path = tmp / "all-suffix.cpp"
    path.write_text(source, encoding="ascii")
    exe = build(tmp, "all-suffix", path)
    width, base = (512, 256) if alt else (128, 128)
    raw = check_output(
        [str(exe), str(STANDARD_RATES), str(width), str(base)], text=True
    )
    first, *other = raw.splitlines()
    require(
        first.startswith("Sieve 98222287 2833551430 blocks ")
        and first.endswith("unit " + str(GRID)),
        "sieve",
    )
    primes = [i for i in range(47, LIMIT + 1) if all(i % p for p in range(2, i))]
    rates = list(map(int, STANDARD_RATES.read_text(encoding="ascii").split()))[3:]
    require(
        len(primes) == len(other) == 32 and HEIGHT == 105 and LIMIT == 199,
        "probe count",
    )
    out = []
    before = F(1)
    for p, d, line in zip(primes, rates, reversed(other)):
        name, *values = line.split()
        q, r, slope, *u = map(int, values)
        require(
            name == "Probe"
            and p == q
            and 0 < r == d < D // 2
            and 0 < slope < 255 * GRID
            and len(u) == 2 * HEIGHT,
            "probe",
        )
        require(
            all(0 <= v <= slope * i for i, v in enumerate(u, 1)), "linear upper bound"
        )
        c = F(D, D - r)
        rows = [F()]
        for h in range(1, HEIGHT + 1):
            bound = ((p - 1) * u[2 * h - 1] + slope * h * (3 + F(1, p - 1))) / (
                GRID * p * p
            )
            rows.append(bound)
        out.append((q, r, c, before, rows))
        before *= 1 - c / p
    print(
        "Full suffix",
        width,
        base,
        len(out),
        "primes through",
        LIMIT,
        "last miss product lower",
        fmt(before, False),
    )
    return out


def roots(block, limit):
    """Enumerate exactly the selected odd geometric roots."""

    def rec(i, N, mask, div):
        if mask & 1:
            yield N, mask >> 1, sorted(div)
        for b in range(i, len(block.odd)):
            p = block.odd[b]
            if N * p > limit:
                break
            t = p
            current = div.copy()
            while N * t <= limit:
                current.extend(x * t for x in div)
                yield from rec(b + 1, N * t, mask | (1 << b), current)
                t *= p

    yield from rec(0, 1, 0, [1])


def bands(costs, start, stop):
    if start > BINARY:
        return [costs[-1]] * (stop - start + 1)
    c = D
    out = []
    for e in range(start, stop + 1):
        c = min(c, costs[min(e - 1, BINARY)])
        out.append(c)
    return out


def max_unlike(n, colors):
    # Balanced occupancies minimize equal pairs.
    k, r = divmod(n, colors)
    return (n * (n - 1) - colors * k * (k - 1) - 2 * r * k) // 2


def thresholds(upper, probes, density):
    """Integer pure loads on the common denominator p^2(p-1)D.

    Column caps use the exact x=delta-a kink, including the higher pure
    powers. The selected set counts only actual first-power candidates.
    """
    out = []
    for p, r, c, miss, values in probes:
        require(p**3 >= upper, "higher powers complete")
        denom = D * p * p * (p - 1)
        scales = [int(UNIT * density * miss * c * max(0, 1 - c * b)) for b in values]
        short = [
            ((upper - 1) // ((1 << e) * p), (upper - 1) // ((1 << e) * p * p))
            for e in range(DEPTH + 1)
        ]
        out.append((p, scales, denom, denom * r // D, short))
    return out


def offers(block, coefs, probes, first, j, limit=TOP):
    density = prod(F(p - 1, p) for p in block.odd)
    data = thresholds(first, probes, density)
    colors = 1 << j
    for N, t, ds in roots(block, limit):
        h = len(ds)
        if j * h > HEIGHT:
            continue
        coeff = bands(coefs[t], j, DEPTH) + [0]
        for p, values, den, delta, short in data:
            C = values[j * h]
            if not C:
                continue
            a = 0
            # For all earlier binary depths take all old divisors.
            for r, s in short[:j]:
                a += D * (
                    h * p * p
                    - (p - 1) * (p * bisect_right(ds, r) + bisect_right(ds, s))
                )
            if a >= delta:
                continue
            n = 0
            load = a
            for e in range(j, DEPTH + 1):
                r, s = short[e]
                denied = bisect_right(ds, r)
                n += h - denied
                load += D * (h * p * p - (p - 1) * (p * denied + bisect_right(ds, s)))
                if n < 2 or load <= delta:
                    continue
                jump = min(delta - a, load - delta)
                m = e - j
                numerator = C * (2 * coeff[m] - coeff[m + 1])
                unit = den * N * (D << (e + 1))
                # Lower bound when the first-power candidates split.
                single = (numerator * min(den // p, jump)) // unit
                if single == 0:
                    continue
                # Lower price per disagreeing unordered pair.
                pair = min(
                    numerator * (den // p) // (unit * (n - 1)),
                    numerator * jump // (unit * max_unlike(n, colors)),
                )
                yield single, pair, n, N, e, p


def lower_count(hist, target):
    """Minimum number needed for the target, allowing the largest first."""
    if target <= 0:
        return 0
    count = 0
    for w in sorted(hist, reverse=True):
        if hist[w] * w >= target:
            return count + (target + w - 1) // w
        count += hist[w]
        target -= w * hist[w]
    raise ArithmeticError("insufficient mass")


def concentration(mass, budget, bins):
    """Some displayed set must contain a large actual monochromatic subset."""
    best = 1
    for k in range(1, max(mass, default=0) + 1):
        # Otherwise each present row has at most k-1 agreeing partners.
        forced = sum(w * n * max(0, n - k) for n, w in mass.items())
        if (bins - 1) * forced > 2 * bins * budget:
            best = k + 1
    return best


def value(block, costs, probes, first, j):
    budget = BUDGET[first] * UNIT
    require(budget.denominator == 1, "integral budget")
    budget = int(budget)
    bins = 1 << j
    # Round UP per-pair shares to get an upper bound on what a given
    # number of good pairs could buy. No rounding is used on the demand.
    top = Counter()
    shares = Counter()
    mass = Counter()
    count = volume = 0
    cap = 0
    for w, pair, n, N, e, p in offers(block, costs, probes, first, j):
        count += 1
        volume += w
        top[w] += 1
        shares[(w + n - 2) // (n - 1)] += n - 1
        mass[n] += pair
        cap = max(cap, N * p * (1 << e))
    require(
        count > 0 and volume > 0 and cap <= TOP * LIMIT * (1 << DEPTH), "test family"
    )
    good = volume - (budget * bins) // (bins - 1)
    centers = lower_count(top, good)
    pairs = lower_count(shares, good)
    present = lower_count(top, volume - budget)
    clique = concentration(mass, budget, bins)
    print(
        "K",
        first,
        "prefix",
        bins,
        "groups",
        count,
        "weight lower",
        fmt(F(volume, UNIT), False),
        "present",
        present,
        "complete",
        centers,
        "divisor pairs",
        pairs,
        "same residue subset",
        clique,
        "largest modulus",
        cap,
        flush=True,
    )
    return present, centers, pairs, clique


def local(probes, block):
    # A short check with the actual rates of the 12431 comparison.
    p, r, c, miss, B = probes[0]
    require(p == 47 and r == 91149 and miss == 1, "first prime")
    N = 3**7
    ds = [3**i for i in range(8)]
    a = (
        F(8, p - 1)
        - F(sum(p * x < 12431 for x in ds), p)
        - F(sum(p * p * x < 12431 for x in ds), p * p)
    )
    rows = [2 * p * x for x in ds if 2 * p * x >= 12431]
    require(rows == [22842, 68526, 205578] and B[8] + F(r, D) < 1, "example")

    def f(k, b):
        h = a + F(k, p)
        return b / (1 - h) if h < F(r, D) else c * (h + b - F(r, D))

    def d(b):
        return f(3, b) + f(0, b) - f(1, b) - f(2, b)

    density = prod(F(i - 1, i) for i in block.odd) / N
    price = min(d(F()), d(B[8])) * F(7366, 20000) * density
    require(price > F(752, 10**9), "local surcharge")
    print(
        "First bundle",
        rows,
        "boost upper",
        fmt(B[8]),
        "price if split lower",
        fmt(price, False),
    )


def pins(block, costs, probes):
    from shared_cuts import optimize

    events = []
    for w, _, n, N, e, p in offers(block, costs, probes, 12401, 2, limit=2000):
        if p != 53:
            continue
        ids = tuple(
            (p * d) << s
            for d in range(1, N + 1)
            if not N % d
            for s in range(2, e + 1)
            if (p * d) << s >= 12401
        )
        require(len(ids) == n and len(set(ids)) == n, "original membership")
        events.append((ids, w))
    a, b = 79500, 19080
    require(
        all(a not in ids or b not in ids for ids, w in events), "separate local optima"
    )
    value, lift = optimize(events, [a], [b])
    require(value > 0 and lift[a] != lift[b], "strict common-label gain")
    print(
        "Mod-four pinned example",
        a,
        b,
        "prime",
        53,
        "events",
        len(events),
        "row vertices",
        len(lift),
        "separate minimum",
        0,
        "shared integer minimum",
        value,
        "lower",
        fmt(F(value, UNIT), False),
        flush=True,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    args = parser.parse_args()
    block = Initial(43)
    costs = coefficients(block)
    with TemporaryDirectory(prefix="c90-cut-") as path:
        probes = suffix(Path(path), args.alternate)
    local(probes, block)
    pins(block, costs, probes)
    for first in BUDGET:
        for j in range(1, 11 if first == 12428 else 6):
            value(block, costs, probes, first, j)
    print("PASS conditional binary-label consequences given the two residual budgets")


if __name__ == "__main__":
    main()
