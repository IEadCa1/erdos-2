"""Concentration cuts for old rows at K=10001. No fitted angles are inputs.

For a subprobability Y in a group, permit arbitrary mass loss and
measure the excess over a density ceiling C times uniform on each cell.
The lower witnesses use a second enumeration, independent of atoms.py.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import prod
from common import check, library, text

K = 10001
S = 1 << 84
H = F(60, 890)


def smallest(support, d, tail, k, count):
    # Multiplicative sequence with duplicate removal by independent cursors.
    base = (1 << d) * prod(support)
    factors = ((2,) if tail else ()) + tuple(support)
    if not factors:
        return [base] if base >= k else []
    seq = [base]
    heads = [0] * len(factors)
    nexts = [p * base for p in factors]
    start = 0
    while len(seq) - start < count or seq[-1] < k:
        n = min(nexts)
        seq.append(n)
        if seq[-2] < k:
            start += 1
        for i, p in enumerate(factors):
            if nexts[i] == n:
                heads[i] += 1
                nexts[i] = p * seq[heads[i]]
    return seq[start:]


def support_groups(primes, depth, k):
    # The host computes the same mass by a grouped subtraction for each
    # exponent. Here remove short denominators with a single factorization.
    small = {}
    for m in range(2, k, 2):
        e = (m & -m).bit_length() - 1
        v = m >> e
        mask = 0
        for j, p in enumerate(primes):
            if v % p == 0:
                mask |= 1 << j
                while v % p == 0:
                    v //= p
        if v == 1:
            key = min(e, depth), mask
            small[key] = small.get(key, F()) + F(1, m)
    for d in range(1, depth + 1):
        for mask in range(1 << len(primes)):
            support = tuple(p for j, p in enumerate(primes) if mask >> j & 1)
            t = F(
                1, (1 << (d - int(d == depth))) * prod(p - 1 for p in support)
            ) - small.get((d, mask), 0)
            if t:
                yield d, mask, support, t


def integer_envelopes(denoms, total, n, mults, lambdas):
    # Take floors on the retained atoms and a ceiling on total mass.
    # Each (a,b) below means a/b times uniform, i.e. p=a/(n*b).
    u = -(-total * S // 1)
    prefix = [0]
    for z in denoms:
        prefix.append(prefix[-1] + S // z)
    check(prefix[-1] <= u, "nominal mass")
    for a, b in mults:
        size = n * b
        if size <= a:
            yield 0, [0] * len(lambdas)
            continue
        obligate = 0
        peak = where = 0
        for k, A in enumerate(prefix[1:], 1):
            if k * a >= size:
                break
            delta = size * A - u * k * a
            if delta > 0:
                obligate = max(obligate, delta // (size - k * a))
                if delta // size > peak:
                    peak = delta // size
                    where = k
        line = []
        for l, m in lambdas:
            # Interpolate between consecutive atom-count cuts so that
            # the coefficient of the deficit equals lambda.
            j, t = divmod((m - l) * size, m * a)
            check(
                j < len(prefix) and (not t or j + 1 < len(prefix)),
                "enough atoms for the chord",
            )
            lower = (
                m * a * prefix[j]
                + t * (prefix[j + 1] - prefix[j] if t else 0)
                - a * (m - l) * u
            ) // (m * a)
            # The unthinned peak is usable only when lambda is at
            # least its deficit coefficient. Otherwise dilute with zero.
            compatible = (
                peak
                if where * a * m >= (m - l) * size
                else peak * l * size // (m * (size - where * a))
            )
            line.append(max(compatible, lower))
        yield obligate, line


def verify(depth, ceilings, lams):
    check(
        2 <= depth <= 10 and min(ceilings) >= 1 and all(0 <= u <= 1 for u in lams),
        "bounds",
    )
    Initial, _ = library()
    block = Initial(43)
    W = block.law(K)[0][::2][::-1]
    masses = block.masses(K, depth - 1)
    total = [0] * len(ceilings)
    scores = [[0] * len(lams) for _ in ceilings]
    counters = [0] * len(ceilings)
    mults = [(x.numerator, x.denominator) for x in ceilings]
    lambdas = [(x.numerator, x.denominator) for x in lams]
    check(min(W) > 0 and max(W) <= 1, "support weights")
    hits = 0
    for d, s, ps, t in support_groups(block.odd, depth, K):
        check(t == masses[d][s] > 0, "independent mass reconstruction")
        n = 1 << d
        wanted = -(-n // min(ceilings))
        denoms = smallest(ps, d, d == depth, K, int(wanted))
        if len(denoms) < wanted:
            check(t == sum((F(1, m) for m in denoms), F()), "finite class")
            denoms = denoms + [S + 1] * (int(wanted) - len(denoms))
        check(denoms[0] >= K, "first modulus")
        z = W[s]
        for i, (need, values) in enumerate(
            integer_envelopes(denoms, t, n, mults, lambdas)
        ):
            total[i] += int(z * need)
            counters[i] += int(need > 0)
            for j, v in enumerate(values):
                scores[i][j] += int(z * v)
        hits += 1
    check(hits == sum(x > 0 for layer in masses[1:] for x in layer), "full group list")
    print(
        "Depth", depth, "nominal groups", hits, "last group includes deeper exponents"
    )
    out = []
    for cap, x, count, row in zip(ceilings, total, counters, scores, strict=True):
        best, j = max((F(v, S) - lams[j] * H, j) for j, v in enumerate(row))
        print(
            "Density multiplier",
            str(cap),
            "thinning lower",
            text(F(x, S)),
            "active",
            count,
            "lambda",
            str(lams[j]),
            "aggregate excess lower",
            text(best),
        )
        out.append((cap, F(x, S), lams[j], best))
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--depth", type=int, default=9)
    ap.add_argument("--caps", type=F, nargs="+", default=[F(2), F(5, 2)])
    opts = ap.parse_args()
    print(
        "Hypothesis: the K=10001 preliminary comparison bounds the total deficit by", H
    )
    print(
        "The concentration statements use that hypothesis. They do not exclude a cover."
    )
    res = verify(opts.depth, opts.caps, [F(j, 20) for j in range(1, 21)])
    if opts.depth == 9 and opts.caps == [F(2), F(5, 2)]:
        check(min(min(d - H, z) for c, d, l, z in res) > 0, "positive margin")
    print("PASS leading-atom inequalities")
