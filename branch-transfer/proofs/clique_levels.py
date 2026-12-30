"""Exact clique tests for words of any depth and any integer radices.

Counting and all internal position indices start at zero. The CLI and the
price format number the levels starting at one. See CLIQUES.md.
"""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
import json

from control_lp import solve_max
from triple_tree import ensure


def parameters(n, radix):
    ensure(
        type(n) is int
        and n >= 2
        and radix
        and all(type(t) is int and t >= 2 for t in radix),
        "need at least two labels and arities at least two",
    )


def balance(n, q):
    t, r = divmod(n, q)
    return q * comb(t, 2) + r * t


def cap(n, q):
    return comb(n, 2) - q * balance(n, q)


def row(radix, chosen):
    """The nonzero coefficients of the selected contrast sum, and the product."""
    p = 1
    w = {}
    for i in sorted(chosen):
        w[i] = p
        p *= radix[i]
    return w, p


def contrasts(n, radix, counts):
    return tuple(
        x - b * y for x, b, y in zip((comb(n, 2),) + tuple(counts), radix, counts)
    )


def support_facet(n, radix, chosen):
    """For the full pair hull on a clique of at least three vertices."""
    parameters(n, radix)
    ensure(
        n >= 3
        and chosen
        and len(set(chosen)) == len(chosen)
        and min(chosen) >= 0
        and max(chosen) < len(radix),
        "clique and distinct levels",
    )
    q = prod(radix[i] for i in chosen)
    if n <= q:
        return False
    r = n % q
    if len(chosen) > 1:
        return 2 <= r <= q - 2
    return r != 0 and (min(chosen) == 0 or n != q + 1 or n == 3)


def allocate(radix, order, index):
    """One word as an integer, in the original digit order."""
    value = [0] * len(radix)
    t = index
    for pos in order:
        t, value[pos] = divmod(t, radix[pos])
    result = 0
    for b, x in reversed(list(zip(radix, value))):
        result = result * b + x
    return result


def tuple_counts(radix, labels):
    # Independently reconstruct totals from the actual integer residues.
    mod = 1
    out = []
    for b in radix:
        mod *= b
        cells = Counter(x % mod for x in labels)
        out.append(sum(comb(h, 2) for h in cells.values()))
    return tuple(out)


def totals(n, radix, order):
    """Recover all totals by the tight triangular system, without listing n words."""
    parameters(n, radix)
    ensure(
        len(set(order)) == len(order) and all(0 <= i < len(radix) for i in order),
        "digit order",
    )
    current = {}
    for i in order:
        w, p = row(radix, list(current) + [i])
        target = cap(n, p) - sum(w[t] * z for t, z in current.items())
        current[i], r = divmod(target, w[i])
        ensure(r == 0, "integer signed score")
    h = comb(n, 2)
    out = []
    for i, b in enumerate(radix):
        if i in current:
            old = h
            h, r = divmod(h - current[i], b)
            ensure(r == 0 and 0 <= h <= old, "integer agreement count")
        out.append(h)
    return tuple(out)


@dataclass(frozen=True)
class Optimum:
    value: F
    order: tuple
    counts: tuple
    dual: tuple

    def words(self, n, radix):
        labels = tuple(allocate(radix, self.order, t) for t in range(n))
        ensure(tuple_counts(radix, labels) == self.counts, "attaining assignment")
        return labels


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def verify(n, radix, cost, best):
    """Check a nonnegative combination of monotonicity and subset inequalities."""
    d = len(radix)
    bound = F()
    pay = [F()] * d
    for kind, indices, w in best.dual:
        ensure(w > 0, "multiplier sign")
        if kind == "equal":
            i = indices[0]
            pay[i] += w
            if i:
                pay[i - 1] -= w
            else:
                bound += w * comb(n, 2)
        else:
            ensure(kind == "subset", "dual type")
            a, p = row(radix, indices)
            bound += w * cap(n, p)
            for t, z in a.items():
                pay[t] -= w * z * radix[t]
                if t:
                    pay[t - 1] += w * z
                else:
                    bound -= w * z * comb(n, 2)
    ensure(tuple(pay) == tuple(cost), "dual coefficients")
    ensure(bound == best.value == dot(cost, best.counts), "dual and primal agree")
    return best


def maximum(n, radix, cost):
    """Maximize the given linear price on the d agreement totals.

    Eliminate negative contrast prices by freezing that digit. Greedily
    match all remaining positive prices by a chain of subsets.
    """
    parameters(n, radix)
    d = len(radix)
    ensure(
        len(cost) == d and all(type(x) in (int, F, str) for x in cost),
        "rational objective",
    )
    cost = tuple(map(F, cost))
    # First replace y_i by (y_{i-1}-s_i)/b_i from right to left.
    coef = list(cost)
    u = [F()] * d
    dual = []
    for i in reversed(range(d)):
        if coef[i] > 0:
            # s_i has negative price. Pay the bound y_i <= y_{i-1}.
            dual.append(("equal", (i,), coef[i]))
            c = coef[i]
        else:
            c = coef[i] / radix[i]
            u[i] = -c
        if i:
            coef[i - 1] += c
    active = {i for i, v in enumerate(u) if v}
    removed = []
    while active:
        w, _ = row(radix, active)
        delta, i = min((u[t] / a, t) for t, a in w.items())
        ensure(delta > 0, "positive ratio")
        dual.append(("subset", tuple(w), delta))
        for t, a in w.items():
            u[t] -= delta * a
            ensure(u[t] >= 0, "price sign")
        tied = sorted(t for t in active if u[t] == 0)
        ensure(i in tied, "a support shrinks")
        active.difference_update(tied)
        removed.extend(tied)
    order = tuple(reversed(removed))
    out = totals(n, radix, order)
    return verify(n, radix, cost, Optimum(dot(cost, out), order, out, tuple(dual)))


def best_subset(n, radix, s):
    """Maximize the excess of a contrast sum with a product-indexed DP."""
    parameters(n, radix)
    ensure(len(s) == len(radix), "array width")
    # Once product >= n, the cap is constant. Every remaining digit
    # can be kept or skipped using just the following suffix optimum.
    suffix = [(F(), 0)] * (len(s) + 1)
    for i in reversed(range(len(s))):
        v, mask = suffix[i + 1]
        suffix[i] = max((v, mask), (s[i] + radix[i] * v, mask | (1 << i)))
    records = {1: (F(), 0)}
    best = (F(), 0)
    for i, (b, z) in enumerate(zip(radix, s)):
        other = dict(records)
        for p, (v, mask) in records.items():
            nxt = p * b
            val = v + p * z
            newmask = mask | (1 << i)
            if nxt >= n:
                w, extra = suffix[i + 1]
                best = max(best, (val + nxt * w - comb(n, 2), newmask | extra))
            elif nxt not in other or val > other[nxt][0]:
                other[nxt] = (val, newmask)
        records = other
    for p, (v, mask) in records.items():
        best = max(best, (v - cap(n, p), mask))
    excess, mask = best
    chosen = tuple(i for i in range(len(radix)) if mask >> i & 1)
    w, p = row(radix, chosen)
    ensure(excess == sum(s[t] * a for t, a in w.items()) - cap(n, p), "witness subset")
    return excess, chosen


def separate(n, radix, counts):
    parameters(n, radix)
    ensure(len(radix) == len(counts), "one total per level")
    previous = comb(n, 2)
    for i, t in enumerate(counts):
        if t > previous:
            return {"excess": t - previous, "increasing_at": i + 1}
        previous = t
    s = contrasts(n, radix, counts)
    excess, chosen = best_subset(n, radix, s)
    if excess > 0:
        w, p = row(radix, chosen)
        return {
            "excess": excess,
            "levels": [i + 1 for i in chosen],
            "contrast_weights": list(w.values()),
            "maximum": cap(n, p),
        }
    return None


def mixture(n, radix, uniform):
    """Column generation using the maximizer. The weights are per random permutation."""
    ensure(
        len(radix) == len(uniform) and all(0 <= p <= 1 for p in uniform),
        "probability data",
    )
    pairs = comb(n, 2)
    target = tuple(p * pairs for p in uniform)
    ensure(separate(n, radix, target) is None, "separate first")
    columns = [((), (pairs,) * len(radix))]
    while True:
        size = len(columns)
        limits = [(dict.fromkeys(range(size), 1), 1)]
        for t, p in enumerate(uniform):
            a = {i: F(v[t], pairs) for i, (_, v) in enumerate(columns)}
            limits.extend(((a, p), ({i: 1 - v for i, v in a.items()}, 1 - p)))
        value, x, y = solve_max([1] * size, limits)
        if value == 1:
            support = [(h, w, v) for h, (w, v) in zip(x, columns) if h]
            ensure(
                len(support) <= len(radix) + 1
                and all(t > 0 for t, _, _ in support)
                and sum(t for t, _, _ in support) == 1,
                "positive mixture",
            )
            actual = tuple(
                sum(t * v[i] for t, _, v in support) for i in range(len(radix))
            )
            ensure(actual == target, "recovered agreement totals")
            return support
        cost = tuple(b - a for a, b in zip(y[1::2], y[2::2]))
        new = maximum(n, radix, cost)
        ensure(new.value > pairs * (y[0] + sum(y[2::2]) - 1), "improving column")
        ensure(all(v != new.counts for _, v in columns), "distinct column")
        columns.append((new.order, new.counts))


def price(n, levels):
    """A row in the optional binary price format of ORACLE.md."""
    ensure(
        1 <= len(levels) <= 7
        and list(levels) == sorted(set(levels))
        and min(levels) >= 1
        and max(levels) <= 7
        and n >= 2,
        "price request",
    )
    return {
        "levels": list(levels),
        "variables": list(range(n)),
        "constant": cap(n, 1 << len(levels)),
        "terms": [
            [i, j, *(1 << t for t in range(len(levels)))]
            for i, j in combinations(range(n), 2)
        ],
        "units": 1 << max(levels),
    }


def minimum_uniform(size, length, constant, terms):
    """Recognize all uniform complete signed objectives, including a final flip.

    Only the last nonzero layer may have independent signs on the words.
    Changing that layer cannot invalidate the earlier comparisons.
    """
    if size < 2 or not length or len(terms) != comb(size, 2):
        return None
    coeff = terms[0][2:]
    last = next((i for i in reversed(range(length)) if coeff[i]), None)
    if last is None:
        return None
    if any(
        (a, b) != (i, j)
        for (a, b, *_), (i, j) in zip(terms, combinations(range(size), 2))
    ):
        return None
    base = list(coeff)
    if size >= 3:
        # The triangle 01,02,12 removes all three individual signs.
        if terms[1][2 + last] * terms[size - 1][2 + last] * base[last] < 0:
            base[last] = -abs(base[last])
        else:
            base[last] = abs(base[last])
    signs = [1] + [1 if t[last + 2] * base[last] > 0 else -1 for t in terms[: size - 1]]
    for i, j, *v in terms:
        z = list(base)
        z[last] *= signs[i] * signs[j]
        if v != z:
            return None
    radix = (2,) * length
    # The supplied word price uses g_i=2A_i-A_{i-1}=-s_i per pair.
    cost = [-2 * x for x in base]
    for i in range(1, length):
        cost[i - 1] += base[i]
    best = maximum(size, radix, cost)
    value = constant - base[0] * comb(size, 2) - best.value
    labels = best.words(size, radix)
    witness = tuple(a ^ ((1 << last) if t < 0 else 0) for a, t in zip(labels, signs))
    return value, witness


def levels(row):
    return [x + 1 for x in row]


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--labels", type=int, required=True)
    ap.add_argument("--radix", type=int, nargs="+")
    op = ap.add_mutually_exclusive_group(required=True)
    op.add_argument(
        "--weights", nargs="+", help="maximize a price on the agreement totals"
    )
    op.add_argument(
        "--agreement", nargs="+", help="same pair probabilities on each level"
    )
    op.add_argument("--facet", type=int, nargs="+", help="one-based subset of levels")
    op.add_argument(
        "--price", type=int, nargs="+", help="binary price row at selected levels"
    )
    ap.add_argument(
        "--words", action="store_true", help="include the actual maximizing words"
    )
    args = ap.parse_args()
    n = args.labels
    rad = args.radix
    if args.price is not None:
        result = [price(n, args.price)]
    else:
        if not rad:
            ap.error("supply --radix unless using --price")
        if args.weights:
            ans = maximum(n, rad, args.weights)
            result = {
                "maximum": ans.value,
                "least_significant_first": levels(ans.order),
                "agreement_totals": ans.counts,
                "dual": [[name, levels(key), v] for name, key, v in ans.dual],
            }
            if args.words:
                result["words"] = ans.words(n, rad)
        elif args.agreement:
            probs = tuple(map(F, args.agreement))
            cut = separate(n, rad, tuple(comb(n, 2) * p for p in probs))
            if cut is not None:
                result = {"violation": cut}
            else:
                law = mixture(n, rad, probs)
                result = {
                    "permutation_mixture": [
                        [w, levels(seq), tot] for w, seq, tot in law
                    ]
                }
        else:
            chosen = tuple(x - 1 for x in args.facet)
            result = {
                "levels": args.facet,
                "facet_of_pair_hull": support_facet(n, rad, chosen),
            }
    print(json.dumps(result, default=str))
