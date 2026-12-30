"""Fixed-denominator obstructions for mod-four agreements.

See RESISTANCE.md. Word 0 is the root, 1 is z, words 2,...,k+1 are
ordinary. Word 2 is w. This module constructs the table, the finite
dipole flows and an exact mixture description after a requested omission.
The sampler and tests are separate. No floating point is needed.
"""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import gcd
import json

from sharp_four import DATA, table, repair as symmetric_repair

FLOW, HIGH, LOW = F(448), F(2188, 7), F(1556, 7)
CAPACITY = {"flow": FLOW, "high": HIGH, "low": LOW}
ACTIVE = {"flow": F(11, 14), "high": F(3, 8), "low": F(1, 8)}
START = 345
W = 2
G = F(2)


def need(test, message):
    if not test:
        raise ArithmeticError(message)


def pair(i, j):
    need(i != j, "distinct labels")
    return (i, j) if i < j else (j, i)


def nonzero(items):
    return {k: v for k, v in items.items() if v}


def counts(pool, b):
    """Law of the number of active labels in one product cell."""
    need(pool in ("low", "high") and b in (7, 8), "product cell")
    if pool == "low":
        return {2: F(b, 16), 0: 1 - F(b, 16)}
    nums = (842, 4333, 3577) if b == 7 else (69, 409, 616)
    return {2 * i: F(v, sum(nums)) for i, v in enumerate(nums)}


def sizes(b, h):
    """Flow component. h is the signed sum required in this cell."""
    need(b in (7, 8) and abs(h) <= 4, "cell imbalance")
    base = {5: F(3, 4), 7: F(1, 4)} if h % 2 else {4: F(1, 4), 6: F(3, 4)}
    if b == 7:
        return base
    other = {5: F(1, 4), 7: F(3, 4)} if h % 2 else {6: F(3, 4), 8: F(1, 4)}
    out = Counter()
    for coef, law in ((3, base), (11, other)):
        for k, w in law.items():
            out[k] += coef * w / 14
    return dict(out)


def tilt(b, h, k):
    return (b - 1) * k / (4 * (b * ACTIVE["flow"] - abs(h)) * (k + abs(h)))


@dataclass(frozen=True)
class Network:
    k: int

    def __post_init__(self):
        need(self.k >= START, "use the small construction below 345")
        n, m = self.n, self.m
        need(n <= m <= 2 * n and 7 * n + 8 * m == self.k, "cell sizes")

    @property
    def n(self):
        lo = (self.k + 22) // 23
        return lo + (-self.k - lo) % 8

    @property
    def m(self):
        return (self.k - 7 * self.n) // 8

    @property
    def merged(self):
        return 2 * self.n - self.m

    def cell(self, i):
        need(1 <= i <= self.k + 1, "leaf index")
        if i == 1:
            return -1
        j = i - 2
        return j // 7 if j < 7 * self.n else self.n + (j - 7 * self.n) // 8

    def words(self, a):
        need(-1 <= a < self.n + self.m, "cell index")
        if a == -1:
            return range(1, 2)
        if a < self.n:
            return range(2 + 7 * a, 9 + 7 * a)
        i = 2 + 7 * self.n + 8 * (a - self.n)
        return range(i, i + 8)

    def midpoint(self, arc):
        return self.n + (arc // 2 if arc < 2 * self.merged else arc - self.merged)

    def arcs(self, a):
        """The original directed arcs whose midpoints form secondary cell a."""
        t = a - self.n
        need(0 <= t < self.m, "secondary cell")
        return (2 * t, 2 * t + 1) if t < self.merged else (t + self.merged,)

    def edges(self):
        """Two oriented unit edges per arc, including for a former loop."""
        for t in range(2 * self.n):
            b = self.midpoint(t)
            yield t // 2, b
            yield b, t % self.n

    def multiplicity(self, a, b):
        if b < a:
            a, b = b, a
        if not 0 <= a < self.n <= b:
            return 0
        return sum(int(a == t // 2) + int(a == t % self.n) for t in self.arcs(b))

    def entry(self, i, j, den=1000):
        """Integer numerators at any requested denominator at least 985."""
        need(0 <= i < j <= self.k + 1 and den >= 985, "entry indices or denominator")
        pad = den - 1000
        if i == 0:
            x, y = 503, 503
        elif i == 1:
            x, y = 654, 492 - int(j == W)
        else:
            a, b = self.cell(i), self.cell(j)
            if a != b:
                x, y = 654, 492 - 2 * self.multiplicity(a, b)
            elif a < self.n:
                x, y = 647, 456
            else:
                x, y = 644, 449 + 4 * len(self.arcs(a))
        return x + pad, y + pad

    def route(self, a, b):
        """Rational unit flow, without a linear solver, from a to b."""
        need(0 <= min(a, b) and max(a, b) < self.n + self.m and a != b, "endpoints")
        # Start with the first incident subdivided arc for a secondary
        # endpoint. Split evenly along the two half edges of that arc.
        n = self.n
        steps = (64 * n * n).bit_length()
        scale = 1 << (steps + 1)
        active = [0] * n
        out = [0] * (4 * n)
        for u, sign in ((a, 1), (b, -1)):
            if u < n:
                active[u] += sign * scale
            else:
                t = self.arcs(u)[0]
                f = sign * (scale // 2)
                out[2 * t] -= f
                out[2 * t + 1] += f
                active[t // 2] += f
                active[t % n] += f
        path = [0] * (2 * n)
        for _ in range(steps):
            later = [0] * n
            for u, w in enumerate(active):
                need(w % 2 == 0, "integral split")
                for t in (2 * u, 2 * u + 1):
                    path[t] += w // 2
                    later[t % n] += w // 2
            active = later
        need(sum(active) == 0 and max(map(abs, active)) <= 2, "residual imbalance")
        # Send the small remaining imbalance up the tree t -> floor(t/2).
        for t in range(n - 1, 0, -1):
            path[t] -= active[t]
            active[t // 2] += active[t]
        for t, v in enumerate(path):
            out[2 * t] += v
            out[2 * t + 1] += v
        balance = [0] * (n + self.m)
        for (s, t), w in zip(self.edges(), out, strict=True):
            balance[s] += w
            balance[t] -= w
        need(
            nonzero(dict(enumerate(balance))) == {a: scale, b: -scale},
            "flow divergence",
        )
        need(sum(w * w for w in out) < 36 * scale * scale, "flow energy")
        return tuple(F(w, scale) for w in out)


def small_table(k, den):
    n, A, B = table(k)
    delta = den - n
    need(delta >= 0 and gcd(*(n - x for x in A + B)) == 1, "padding")
    return [[x + delta for x in r] for r in (A, B)]


def old_type(i, j):
    return int(i > 0) * 2 + int((j > 1) if not i else (i > 1))


def small_law(k, den, kind, level, i, j):
    data = json.loads(DATA.read_text(encoding="ascii"))
    name = ("z", "u", "zu", "uv")[old_type(i, j)]
    original = table(k)[0]
    law = Counter(symmetric_repair(data, k, name, kind, level))
    fixed = [1] + [x for x in (i, j) if x >= 2]
    law[(0,) * len(fixed), 0, 0] += 2 * (den - original)
    need(sum(law.values()) == 2 * den, "small padded total")
    return fixed, [(w / (2 * den), *atom) for atom, w in sorted(law.items()) if w]


def internal(net, i):
    """Pair coefficients with row sums -e_i in one cell."""
    cell = net.words(net.cell(i))
    b = len(cell)
    return {
        (l, r): -F(1, b - 1) if i in (l, r) else F(1, (b - 1) * (b - 2))
        for l, r in combinations(cell, 2)
    }


def correction(net, i, j):
    """Local opposite-pair masses for one unit of ordinary sign change."""
    if net.cell(i) == net.cell(j):
        return {(i, j): F(-1)}
    return {**internal(net, i), **internal(net, j)}


def r_weights(cell, i, j):
    """The within-cell measure changing only the co-occupancy on i,j.

    A key is the set of occupied places. Conditional signs are uniform
    with sum zero. Average the six-place identity over all extensions.
    """
    supports = [set(s) for s in combinations(cell, 6) if i in s and j in s]
    weights = Counter()
    for six in supports:
        for omitted in combinations(sorted(six), 2):
            order = int(i in omitted) + int(j in omitted)
            w = F((1, -1, 3)[order], 4 * len(supports))
            keep = tuple(sorted(six.difference(omitted)))
            weights[keep] += w
            weights[()] += w
            for edge in combinations(keep, 2):
                weights[edge] -= w / 3
    return nonzero(weights)


def centered(cell, i):
    """Zero total with one unit change of the first occupancy of i."""
    if i == 1:
        return {(1,): F(1), (): F(-1)}
    b = len(cell)
    terms = {
        e: F(1, b - 1) if i in e else -F(1, (b - 1) * (b - 2))
        for e in combinations(cell, 2)
    }
    return {**terms, (): F(-1, 2)}


@dataclass(frozen=True)
class Action:
    pool: str
    name: str
    labels: tuple
    coefficient: F
    bound: F

    @property
    def price(self):
        return self.bound * abs(self.coefficient)


def prescriptions(k, level, i, j):
    """Desired changes from the proposed table, in numerator units."""
    need(level in (1, 2) and 0 <= i < j <= k + 1, "omission")
    x, m, joint, sign = (Counter() for _ in range(4))
    if i:
        d = G if i == 1 else G / 2
        sign[i, j] = d
        if level == 1:
            joint[i, j] = -d
    else:
        a = G / (k if j == 1 else 2 * k - (3 if level == 1 else 1))
        m[j] = a if level == 1 else a / 2
        if level == 1:
            x[j] = -2 * a
        for t in range(1, k + 2):
            if t != j:
                sign[pair(j, t)] = a
                if level == 1:
                    joint[pair(j, t)] = -a
    return x, m, joint, sign


def moments(net, actions):
    """Reconstruct all marginal changes from the actions.

    Changes are relative to the balanced base. External terms created
    by varying a single product cell cancel before entries are compared.
    """
    x, m, joint, sign, cross = (Counter() for _ in range(5))
    for action in actions:
        w, e, name = action.coefficient, action.labels, action.name
        if name == "two":
            m[e[0]] += w
        elif name == "singleton":
            x[1] += w
            x[e[0]] += w
            joint[1, e[0]] += w
            sign[1, e[0]] -= w
        elif name == "transport":
            sign[1, e[0]] += w
            sign[1, e[1]] -= w
        elif name == "activation":
            x[1] += w
            cross[1] += w * ACTIVE[action.pool]
        elif name == "joint":
            joint[e] += w
        elif name == "route":
            need(net.cell(e[0]) != net.cell(e[1]), "crossing")
            sign[e] += w
            for i in e:
                for f, a in internal(net, i).items():
                    sign[f] += w * a
        elif name == "local":
            for f, a in correction(net, *e).items():
                for t in f:
                    x[t] += a * w
                    cross[t] += a * w * ACTIVE[action.pool]
                sign[f] -= a * w
                joint[f] += a * w
        elif name != "base":
            raise ArithmeticError("unknown action")
    need(not nonzero(cross), "cross-cell effects cancel")
    return x, m, joint, sign


def check_actions(net, den, actions, i, j, level):
    for pool, total in {
        **CAPACITY,
        "blank": den - sum(CAPACITY.values()),
    }.items():
        need(sum(a.price for a in actions if a.pool == pool) == total, "price ledger")
    need(
        all(a.price > 0 and (a.pool != "blank" or a.coefficient > 0) for a in actions),
        "signs",
    )
    x, m, r, p = moments(net, actions)
    p[1, W] += G  # Difference from the unbalanced proposal.
    want = prescriptions(net.k, level, i, j)
    need(
        all(nonzero(u) == nonzero(v) for u, v in zip((x, m, r, p), want)),
        "all entries of the four moment arrays",
    )
    # Decode the actual agreement changes. A modified root affects every
    # pair containing the other leaf of that root entry.
    support = set(r) | set(p)
    diff = {}
    for a in set(x) | set(m):
        if x[a] or m[a]:
            diff[0, a] = (-x[a], -x[a] - m[a])
            for b in range(1, net.k + 2):
                if a != b:
                    support.add(pair(a, b))
    for a, b in support:
        da = -x[a] - x[b] + 2 * r[a, b]
        db = -x[a] - x[b] - m[a] - m[b] + (3 * r[a, b] + p[a, b]) * F(1, 2)
        if da or db:
            diff[a, b] = (da, db)
    need(set(diff) == {(i, j)}, "a second affected pair")
    da, db = diff[i, j]
    need(db and da == (2 * db if level == 1 else 0), "a second affected level")
    return da, db


def signed(net, den, level, i, j):
    x, m, r, p = prescriptions(net.k, level, i, j)
    acts = []
    left = {**CAPACITY, "blank": den - sum(CAPACITY.values())}

    def add(pool, cost, w, key, *terms):
        if w:
            a = Action(pool, key, terms, F(w), F(cost))
            left[pool] -= a.price
            need(left[pool] >= 0, "exhausted reserve on " + pool)
            acts.append(a)

    # Take care of nonzero row sums using a single ordinary hit and z.
    for t, w in m.items():
        add("blank", 1, w, "two", t)
    d = Counter({t: w for t, w in x.items() if t != 1})
    ordinary = {(a, b): w for (a, b), w in p.items() if a != 1}
    for (a, b), w in ordinary.items():
        d[a] += w
        d[b] += w
    need(all(v >= 0 for v in d.values()) and sum(d.values()) <= G, "row sums")
    need(sum(ordinary.values()) <= F(688, 687), "ordinary change")
    for t, w in d.items():
        add("blank", 1, w, "singleton", t)
        r[1, t] -= w
    # Complete the signed z-row by transporting from word w.
    ends = Counter(d)
    for (a, b), v in p.items():
        if a == 1:
            ends[b] += v
    need(sum(ends.values()) == G, "amount transported")
    for t, amount in ends.items():
        if t != W:
            add("flow", F(28 * 14, 11), amount, "transport", t, W)

    def product_change(upper, lower, amt, name, *terms):
        add("high", upper, -amt / 2, name, *terms)
        add("low", lower, 3 * amt / 2, name, *terms)

    product_change(F(8, 3), 8, x[1] - sum(d.values(), F()), "activation", 1)
    for (a, b), v in ordinary.items():
        if net.cell(a) != net.cell(b):
            add("flow", 376, v, "route", a, b)
        product_change(75, 56, v, "local", a, b)
        for edge, w in correction(net, a, b).items():
            r[edge] -= v * w
    # Only the co-occupancies remain.
    for (a, b), w in r.items():
        if a == 1:
            add("high", F(88, 3), w, "joint", a, b)
        elif net.cell(a) == net.cell(b):
            add("high", 38, w, "joint", a, b)
        else:
            add("low", 64, w, "joint", a, b)
    for pool, total in left.items():
        add(pool, 1, total, "base")
    diff = check_actions(net, den, acts, i, j, level)
    return acts, diff


def recipe(net, den, kind, level, i, j):
    """A mixture of one or two nonnegative laws, omitting one scalar."""
    need(kind in ("agreement", "signed") and den >= 985, "coordinate system")
    acts, (da, db) = signed(net, den, level, i, j)
    if level == 2 or kind == "signed":
        return [(F(1), acts, (da, db))]
    second, (u, v) = signed(net, den, 2, i, j)
    w = v / (v - db)
    need(not u and 0 < w < 1 and w * db + (1 - w) * v == 0, "repair agreement")
    return [(w, acts, (da, db)), (1 - w, second, (u, v))]


def describe(k, den):
    need(k >= 3 and den >= 985, "k >= 3 and denominator >= 985")
    out = {"ordinary": k, "denominator": den, "root": 0, "special": 1}
    if k < START:
        A, B = small_table(k, den)
        out.update(
            pair_types=["0z", "0i", "zi", "ir"],
            mod2=A,
            mod4=B,
            violation=str(-F(k, 2 * den)),
        )
    else:
        net = Network(k)
        out.update(
            count7=net.n,
            count8=net.m,
            merged_pairs=net.merged,
            w=W,
            violation=str(-G / den),
            rule="RESISTANCE.md, Section 1",
            numerator_offset=den - 1000,
        )
    return out


def entry(k, den, i, j):
    need(0 <= i < j < k + 2, "word pair")
    if k >= START:
        return Network(k).entry(i, j, den)
    a, b = small_table(k, den)
    t = old_type(i, j)
    return a[t], b[t]


def serialize(plan):
    return [
        {
            "probability": str(prob),
            "change_of_numerators": list(map(str, delta)),
            "terms": [
                [a.pool, a.name, list(a.labels), str(a.coefficient), str(a.bound)]
                for a in terms
            ],
        }
        for prob, terms, delta in plan
    ]


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--ordinary", type=int, default=400)
    ap.add_argument("--denominator", type=int, default=1000)
    ap.add_argument("--entry", nargs=2, type=int, metavar=("I", "J"))
    ap.add_argument("--flow", nargs=2, type=int, metavar=("CELL", "CELL"))
    ap.add_argument("--expand", action="store_true", help="write all pair numerators")
    ap.add_argument("--omit", nargs=4, metavar=("KIND", "LEVEL", "I", "J"))
    args = ap.parse_args()
    k, den = args.ordinary, args.denominator
    out = describe(k, den)
    if args.entry:
        out["entry"] = [*args.entry, *entry(k, den, *args.entry)]
    if args.expand:
        out["by_pair"] = [
            [i, j, *entry(k, den, i, j)] for i, j in combinations(range(k + 2), 2)
        ]
    if args.flow:
        route = Network(k).route(*args.flow)
        out["cells"] = args.flow
        out["unit_flow"] = list(map(str, route))
        out["energy"] = str(sum(x * x for x in route))
    if args.omit:
        kind = args.omit[0]
        level, i, j = map(int, args.omit[1:])
        need(level in (1, 2) and 0 <= i < j <= k + 1, "omitted entry")
        out["omit"] = [kind, level, i, j]
        if k < START:
            fixed, law = small_law(k, den, kind, level, i, j)
            out["fixed_indices"] = fixed
            out["law"] = [[str(w), *atom] for w, *atom in law]
        else:
            out["recipe"] = serialize(recipe(Network(k), den, kind, level, i, j))
    print(json.dumps(out))


if __name__ == "__main__":
    main()
