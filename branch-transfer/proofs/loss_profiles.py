"""Exact prices for nested cutoffs and for several axes with two cutoffs each.

Only the Python standard library is used. See LOSS_PROFILES.md. Examples
    python3 -B loss_profiles.py --chain 2 2 2 --fees 0 1 1
    python3 -B loss_profiles.py --axes 2 3 --fees 0 2 3 -1
"""

from argparse import REMAINDER, ArgumentParser
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def check(condition, what):
    if not condition:
        raise ValueError(what)


def chain_price(bases, fees):
    """Entry j in bases indexes the digit immediately AFTER cutoff j."""
    check(len(bases) == len(fees) and all(b >= 2 for b in bases), "chain input")
    records = [F()] * (len(fees) + 1)
    h = F()
    for i in reversed(range(len(fees))):
        records[i] = h + F(bases[i], bases[i] - 1) * fees[i]
        h += fees[i]
    return max(records), records.index(max(records))


def chain_mixture(bases, loss, full=1):
    """Invert the normalized truncation simplex, accepting full=0 as well."""
    check(len(loss) == len(bases) and all(b >= 2 for b in bases), "inverse dimensions")
    used = F()
    mixture = []
    for b, t in zip(bases, loss):
        atom = F(b - 1, b) * (t - used)
        check(atom >= 0, "outside the truncation simplex")
        mixture.append(atom)
        used += atom
    check(used <= full, "total budget exceeded")
    return mixture + [full - used]


def ratios(bases):
    check(bases and all(type(b) is int and b >= 2 for b in bases), "bases")
    values = [F(1)]
    for b in bases:
        values += [x * F(b - 1, b) for x in values]
    return values


def edges(n):
    for s in range(1 << n):
        for i in range(n):
            if not (s >> i) & 1:
                yield s, s | (1 << i)


def cube_mixture(bases, loss):
    """Return the coefficients of nested upper sets for unnormalized losses."""
    g = ratios(bases)
    check(len(loss) == len(g), "cube input")
    m = [v / r for v, r in zip(loss, g)]
    check(m[0] >= 0 and all(m[i] <= m[j] for i, j in edges(len(bases))), "order cone")
    result = []
    old = F()
    for t in sorted(set(m)):
        if t > old:
            result.append((t - old, [i for i, v in enumerate(m) if v >= t]))
            old = t
    return result


def cube_price(bases, fees):
    """Maximum-weight nonempty upper set. Verify the primal and the dual.

    The largest vertex is mandatory. Its fee is handled separately since
    its contribution is independent of the upper set.
    """
    g = ratios(bases)
    check(len(fees) == len(g), "one fee per mask")
    full = len(g) - 1
    w = [a * b / g[-1] for a, b in zip(fees, g)]
    n = len(bases)
    src, sink = full + 1, full + 2
    cap = [{} for _ in range(sink + 1)]

    def add(i, j, x):
        cap[i][j] = x
        cap[j][i] = F()

    total = sum(max(F(), v) for v in w[:-1])
    for i, a in enumerate(w[:-1]):
        if a > 0:
            add(src, i, a)
        if a < 0:
            add(i, sink, -a)
    for i, j in edges(n):
        if j != full:
            add(i, j, total + 1)
    flow = F()
    while True:
        parent = {src: src}
        q = deque([src])
        while q and sink not in parent:
            i = q.popleft()
            for j, a in cap[i].items():
                if a > 0 and j not in parent:
                    parent[j] = i
                    q.append(j)
        if sink not in parent:
            break
        tip = sink
        v = total
        while tip != src:
            v = min(v, cap[parent[tip]][tip])
            tip = parent[tip]
        check(v > 0, "augmenting path")
        tip = sink
        while tip != src:
            p = parent[tip]
            cap[p][tip] -= v
            cap[tip][p] += v
            tip = p
        flow += v
    cut = {s for s in parent if s < full} | {full}
    opt = sum(w[i] for i in cut)
    # A nonnegative transfer on i -> j replaces v times m_i by v times
    # m_j, increasing the objective on every monotone table 0<=m<=1.
    moves = [(i, j, cap[j][i]) for i, j in edges(n) if j != full and cap[j][i] > 0]
    check(all(i not in cut or j in cut for i, j in edges(n)), "upper set")
    check(total + w[-1] - flow == opt, "maximum closure")
    verify_dual(bases, fees, opt, cut, moves)
    return opt, sorted(cut), moves


def verify_dual(bases, fees, price, cut, moves):
    g = ratios(bases)
    h = [a * x / g[-1] for a, x in zip(fees, g)]
    k = len(g) - 1
    check(
        len(h) == len(g) and k in cut and set(cut) <= set(range(k + 1)), "certificate"
    )
    check(all(i not in cut or j in cut for i, j in edges(len(bases))), "monotonicity")
    check(sum(h[i] for i in cut) == price, "value of the witness")
    for i, j, v in moves:
        check(0 <= i < j <= k and i & j == i and v >= 0, "direction of transfer")
        h[i] -= v
        h[j] += v
    check(h[k] + sum(max(F(), v) for v in h[:k]) == price, "dual equality")


def upsets(n):
    # Include the empty upper set during the recursion.
    hist = [0, 1]
    for i in range(n):
        hist = [lo | (hi << (1 << i)) for lo in hist for hi in hist if lo & hi == lo]
    return hist


def table(bases, upper):
    """Construct a monotone supermodular cost on the column indicators."""
    all_masks = (1 << (1 << len(bases))) - 1
    check(0 < upper <= all_masks, "nonempty upper set")
    if upper & 1:
        check(upper == all_masks, "empty-set membership")
        # Permanent incompatible pair and one masking column per axis.
        return [2 * max(0, x.bit_count() - 1) for x in range(1 << (2 + len(bases)))]
    values = []
    for x in range(1 << sum(bases)):
        hits = fees = seen = mask = 0
        zero = True
        offset = 0
        for i, b in enumerate(bases):
            local = (x >> offset) & ((1 << b) - 1)
            z = local.bit_count()
            mask |= int(local > 1) << i
            zero &= local & 1 == 0
            fees += z * seen
            hits += z
            seen += z
            offset += b
        values.append(hits + fees - int(zero and (upper >> mask) & 1))
    return values


def supermodular(v):
    n = len(v)
    rates = 0
    for x in range(n):
        left = (n - 1) ^ x
        while left:
            a = left & -left
            left -= a
            check(v[x | a] >= v[x], "increasing cost")
            other = left
            while other:
                b = other & -other
                other -= b
                check(
                    v[x | a | b] + v[x] >= v[x | a] + v[x | b], "increasing differences"
                )
                rates += 1
    return rates


def gaps(bases, u, v):
    """Enumerate all true labels and their aligned counterparts."""
    g = [0] * (1 << len(bases))
    for pt in product(*(range(b) for b in bases)):
        for s in range(len(g)):
            real = nest = 0
            if u & 1:
                for i, x in enumerate(pt):
                    if not x and s >> i & 1:
                        real |= 1 << (i + 2)
                nest = real
                # Average the auxiliary axis by multiplying out both atoms.
                g[s] += v[nest | 3] + v[nest] - v[real | 1] - v[real | 2]
                continue
            offset = 0
            for i, (x, b) in enumerate(zip(pt, bases)):
                if s >> i & 1:
                    real |= 1 << (offset + x)
                    if x == 0:
                        nest |= ((1 << b) - 1) << offset
                offset += b
            g[s] += v[nest] - v[real]
    return [F(t, prod(bases) * (2 if u & 1 else 1)) for t in g]


def tests():
    rng = Random(381)
    num = 0
    for n in range(1, 6):
        for bases in product((2, 3), repeat=n):
            for w in product((-2, 0, 3), repeat=n):
                c, slot = chain_price(bases, w)
                x = [F(rng.randrange(5)) for j in range(n + 1)]
                z = [sum(x[:j]) + x[j] * F(b, b - 1) for j, b in enumerate(bases)]
                check(chain_mixture(bases, z, sum(x)) == x, "inverse")
                check(
                    sum(a * b for a, b in zip(w, z)) <= c * sum(x), "signed inequality"
                )
                rays = [F()] + [
                    sum(w[j + 1 :]) + F(b, b - 1) * w[j] for j, b in enumerate(bases)
                ]
                check(max(rays) == rays[(slot + 1) % (n + 1)] == c, "maximal ray")
                num += 1
    print("Variable-branching signed cutoffs", num)
    costs = trials = 0
    for bases in ((2, 3), (2, 3, 4), (2, 2, 2, 2)):
        g = ratios(bases)
        for u in upsets(len(bases)):
            if not u:
                continue
            price = table(bases, u)
            costs += supermodular(price)
            z = gaps(bases, u, price)
            expect = [t * ((u >> i) & 1) for i, t in enumerate(g)]
            check(z == expect, "upper-set witness loss")
            check(
                cube_mixture(bases, z) == [(F(1), [i for i, x in enumerate(z) if x])],
                "ray",
            )
            trials += 1
    print("Upper-set constructions", trials, "two-entry tests", costs)
    for n in range(1, 6):
        bases = (2, 3, 5, 7, 11)[:n]
        all_sets = upsets(n)
        check(len(all_sets) == [0, 3, 6, 20, 168, 7581][n], "upper sets")
        g = ratios(bases)
        for _ in range(12):
            fees = [F(rng.randrange(-18, 19), rng.randrange(1, 7)) for _ in g]
            ans, _, _ = cube_price(bases, fees)
            w = [a * x / g[-1] for a, x in zip(fees, g)]
            best = max(
                sum(t for i, t in enumerate(w) if u >> i & 1) for u in all_sets if u
            )
            check(best == ans, "exhaustive maximum")
        print("Axes", n, "extreme profiles", len(all_sets) - 1, "exact duals", 12)
    # The axes are independent, yet the inverse tensor coordinate is negative.
    e = [F(), F(1, 2), F(2, 3), F(1, 3)]
    check(cube_mixture((2, 3), e) == [(F(1), [1, 2, 3])], "mixed hinge")
    check(e[3] - 2 * e[1] / 3 - e[2] / 2 + e[0] / 3 == -F(1, 3), "tensor obstruction")
    print("PASS sharp loss profiles and signed upper-set transfers")


def main():
    p = ArgumentParser(description=__doc__)
    args = p.add_mutually_exclusive_group()
    args.add_argument("--chain", nargs="+", type=int)
    args.add_argument("--axes", nargs="+", type=int)
    p.add_argument("--fees", nargs=REMAINDER)
    a = p.parse_args()
    if a.chain or a.axes:
        check(a.fees, "supply rational fees")
        w = list(map(F, a.fees))
        if a.chain:
            c, j = chain_price(a.chain, w)
            print("Best constant", c, "attained at", j)
        else:
            c, cut, flow = cube_price(a.axes, w)
            print("Best constant", c, "upper set", cut)
            for i, j, h in flow:
                print("Transfer", i, j, h)
    else:
        check(not a.fees, "select a profile")
        tests()


if __name__ == "__main__":
    main()
