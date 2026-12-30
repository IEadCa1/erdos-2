"""Reciprocal sums at K=10001 via a marked Bernoulli law.

The simple source certificate and its integer aggregation are proved in
DENSITY.md. This check uses the archive's original common schedule.
"""

from bisect import bisect_right
from collections import Counter
from itertools import accumulate
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
from baseline import HERE, F, P, S, build, c, elementary_checks, fmt, prod, require, schedule
from count_base import mass_table, scalar
from initial import STANDARD

K = 10001
POWER = 1 << 24
MAX_HITS = 11
MAX_PRIME = 1500000
LO = F(16, 15)
HI = F(11, 6)
Z = F(33, 500)
TAGS = [(level - j, j) for level in range(MAX_HITS + 1) for j in range(level + 1)]
INFINITE = 10**9
DEN = 10**6


def up(x):
    return -(-x // 1)


def smooth_counts():
    """A subdistribution for the number of divisors of the smooth cofactor."""
    out = {1: S}
    for p in P:
        nxt = Counter()
        for t, w in out.items():
            h = w * (p - 1) // p
            e = 1
            while h and t * e <= 4096:
                nxt[t * e] += h
                e += 1
                h //= p
        out = nxt
    require(0 < sum(out.values()) <= S, "cofactor probability")
    return out


def cuts(smooth, hits, delta, fee=Z):
    """Offers spend at most fee per unit reciprocal of any single modulus."""
    hist = Counter()
    for t, w in smooth.items():
        for ell, p in enumerate(hits):
            if w * p >= S:
                hist[t << ell] += w * p // S
    ranks = sorted(hist)
    cdf = list(accumulate(hist[t] for t in ranks))
    require(0 < cdf[-1] <= S and max(ranks) < INFINITE, "cofactor CDF")
    data = []
    for a, b in TAGS:
        cap = fee * (1 - delta) / (LO**a * HI**b)
        threshold = S * (1 - cap)
        i = bisect_right(cdf, int(threshold))
        if i == len(ranks):
            data.append((INFINITE, 0))
            continue
        value = ranks[i]
        part = int((cdf[i] - threshold) * POWER / hist[value])
        require(
            0 <= part <= POWER and S - cdf[i] + F(part * hist[value], POWER) <= S * cap, "column price"
        )
        data.append((value, part))
    # Adding a selected prime, or changing it from low to high, may
    # only decrease the offer at a fixed rank. Verify this on the
    # rounded steps, including an identically zero offer.
    order = {key: (v, -part) for key, (v, part) in zip(TAGS, data)}
    for i, j in TAGS:
        for next_key in ((i + 1, j), (i, j + 1), (i - 1, j + 1)):
            if next_key in order:
                require(order[i, j] <= order[next_key], "nested source offers")
    return data


def transitions(p, a, b):
    rate = F(b, b - a)
    require(LO <= rate <= HI and 2 * a < b and 0 < a, "rate split")
    # Change the rate on the selection side. On the history side
    # the probabilities must be multiplied by the respective rate.
    hi = (rate - LO) / (HI - LO)
    low, high = (1 - hi) * LO / p, hi * HI / p
    require(low + high == rate / p and low / LO + high / HI == F(1, p), "split identities")
    return 1 - rate / p, low, high


def evolution(data, counts, p, a, b):
    """Append one marked hit. Also carry the sums of 1/(r-1)
    on the two groups of prior prime hits, times their probabilities.
    All entries are rounded down. Excess counts can be discarded permanently.
    """
    miss, low, high = transitions(p, a, b)
    x, m = low.numerator, low.denominator
    y, n = high.numerator, high.denominator
    z, t = miss.numerator, miss.denominator
    for k in range(len(TAGS) - 1, -1, -1):
        i, j = TAGS[k]
        r, s, h = data[k]
        u, v, w = data[k - i - j] if i else (0, 0, 0)
        g, d, e = data[k - i - j - 1] if j else (0, 0, 0)
        # Previous level of (i,j) is (i-1,j) at the same high index
        # and (i,j-1) one position before that.
        data[k] = (
            r * z // t + u * x // m + g * y // n,
            s * z // t + v * x // m + d * y // n + u * x // (m * (p - 1)),
            h * z // t + w * x // m + e * y // n + g * y // (n * (p - 1)),
        )
    # Independently propagate just the number of hits for the upper
    # quantile. This part does not require any rate labels.
    den = p * (b - a)
    for l in range(MAX_HITS, 0, -1):
        counts[l] = (counts[l] * (den - b) + counts[l - 1] * b) // den
    counts[0] = counts[0] * (den - b) // den


def bands(rows, fee=Z, ratio=1):
    smooth = smooth_counts()
    counts = [S] + [0] * MAX_HITS
    data = [(S, 0, 0)] + [(0, 0, 0)] * (len(TAGS) - 1)
    start = 0
    while start < len(rows) and rows[start][0] <= MAX_PRIME:
        left = rows[start][0]
        last = start
        sums = [[0, 0, 0] for _ in TAGS]
        delta = 0
        while (
            last < len(rows)
            and rows[last][0] <= MAX_PRIME
            and 1000 * rows[last][0] <= left * (1000 + ratio)
            and (rows[last][0] <= 30000) == (left <= 30000)
        ):
            p, a, b = rows[last]
            delta = max(delta, up(F(DEN * a, b)))
            den = p * (b - a)
            for k, (m, u, v) in enumerate(data):
                sums[k][0] += b * m // den
                sums[k][1] += b * u // den
                sums[k][2] += b * v // den
            evolution(data, counts, p, a, b)
            last += 1
        require(0 < 2 * delta < DEN and 0 < sum(counts) <= S, "band probability")
        yield left, rows[last - 1][0], delta, sums, cuts(smooth, counts, F(delta, DEN), fee)
        start = last


def write(folder, rows, w, fee=Z, ratio=1):
    eta = prod(F(p - 1, p) for p in P)
    bins = list(bands(rows, fee, ratio))
    with (folder / "tagged.txt").open("w", encoding="ascii") as f:
        print(K, MAX_PRIME, MAX_HITS, POWER, S, len(bins), file=f)
        print(*(int(S * eta * x) for x in w), file=f)
        for a, b, d, data, offers in bins:
            print(a, b, d, file=f)
            for weights, rule in zip(data, offers):
                print(*weights, *rule, file=f)
    print(
        "Verified source classes",
        len(TAGS) * len(bins),
        "bands",
        len(bins),
        "end",
        bins[-1][1],
        flush=True,
    )


def old_price(Q, floor, fee=Z):
    """Every old row receives its own price. The odd prices use the
    loss of avoidance ratios in the conditional allowances of even rows.
    """
    W = Q[::2][::-1]
    odd, even = STANDARD.masses(K, 0)
    w = [v * floor - fee for v in W]
    require(min(w) >= 0, "nonnegative remaining price")
    net = STANDARD.zeta([a * b for a, b in zip(w, even)])[::-1]
    total = sum(odd)
    overlap = [(net[0] - x) / (1 + total) for x in net]
    require(min(overlap) >= 0, "odd price")
    return sum(even) * fee + sum(min(fee, y) * a for a, y in zip(odd, overlap))


def net_gain(folder, rows):
    early = [(p, a) for p, a, b in rows if p <= 2000 and b == DEN]
    require(len(early) == 292 and early[-1][0] == 1999, "early stages")
    with (folder / "early-tags.txt").open("w", encoding="ascii") as f:
        print(len(early), file=f)
        for p, a in early:
            print(p, a, file=f)
    exe = build(folder, "net", HERE / "density_gain.cpp")
    text = check_output([str(exe)], cwd=folder, text=True)
    print(text.strip())
    amounts = text.strip().splitlines()[-1].split()
    require(len(amounts) == 7 and amounts[0] == "credits", "net gain values")
    units = list(map(int, amounts[1:]))
    require(min(units) >= 0 and sum(units) > 0, "positive improvement")
    return F(sum(units), S)


def joint_saving(folder, rows):
    """Propagate lower gains for a revealed pair of tag counts."""
    early = [(p, a) for p, a, b in rows if p <= 9900 and b == DEN]
    require(len(early) == 1209 and early[-1][0] == 9887, "joint stages")
    with (folder / "joint-primes.txt").open("w", encoding="ascii") as out:
        print(len(early), file=out)
        for p, a in early:
            print(p, a, file=out)
    exe = build(folder, "joint", HERE / "density_joint.cpp")
    text = check_output([str(exe)], cwd=folder, text=True)
    print(text.strip())
    parts = text.strip().splitlines()[-1].split()
    require(len(parts) == 3 and parts[0] == "saving" and int(parts[2]) == S, "joint credit")
    amount = F(int(parts[1]), S)
    require(0 < amount < 1, "joint credit range")
    return amount


def run():
    Q, _, w, _ = mass_table()
    rows = list(schedule(c))
    elementary_checks(rows)
    with TemporaryDirectory(prefix="c90-density-") as td:
        folder = Path(td)
        value = scalar(folder, c, rows, Q, w, deficit_floor=F(173, 200))
        price = old_price(Q, F(173, 200))
        print("Scalar gap upper", fmt(value - Q[-1]), "old credits lower", fmt(price, False))
        write(folder, rows, w)
        exe = build(folder, "density", HERE / "density.cpp")
        log = check_output([str(exe)], cwd=folder, text=True)
        print(log.strip())
        closing = log.strip().splitlines()[-1].split()
        require(len(closing) == 4 and closing[0] == "totals" and int(closing[3]) == S, "marked totals")
        v, u = [F(int(i), S) for i in closing[1:3]]
        require(0 < v <= u < 1, "availability")
        coarse = net_gain(folder, rows)
        print("Earlier net saving lower", fmt(coarse, False), flush=True)
        improvement = joint_saving(folder, rows)
        require(improvement > coarse, "stronger joint certificate")
        print("Net joint improvement lower", fmt(improvement, False))
        small = (v + improvement + Q[-1] - value) / Z
        large = (u + price + improvement + Q[-1] - value) / Z
        print("Restricted reciprocal sum lower", fmt(small, False))
        print("Total reciprocal sum lower", fmt(large, False))
        require(small > F(259, 100) and large > F(581, 200), "sum bounds")
        print("PASS under the analytic reduction, reciprocal sums at 10001")


if __name__ == "__main__":
    run()
