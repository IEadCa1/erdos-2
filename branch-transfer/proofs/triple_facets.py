"""Facets, exact populations, and long memory for three prefix words.

All tests are over rational numbers. The default run independently forms
the deterministic vectors and checks the affine rank of each listed face.
See MEMORY.md for the all-depth arguments.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import lcm
import json

from triple_tree import SIGNS, ensure, build, verify


def patterns(k):
    return range(0 if k == 2 else 1, 4)


def faces(caps):
    """Indices are one based for levels and for the distinguished pair."""
    D = len(caps)
    for t, k in enumerate(caps, 1):
        for j in patterns(k):
            for past in product(range(4), repeat=max(0, t - 2)):
                yield ("test", t, j, past)
    for t in range(2, D + 1):
        for r in (1, 2, 3):
            yield ("step", t, r, ())
    if D > 1 or caps[0] > 2:
        for r in (1, 2, 3):
            yield ("last", D, r, ())


def count(caps):
    d = len(caps)
    if d == 1:
        return 4 if caps[0] == 2 else 6
    return (
        3 * d
        + len(patterns(caps[0]))
        + sum(len(patterns(k)) * 4 ** (i - 1) for i, k in enumerate(caps[1:], 1))
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def change(prev, now):
    return tuple(a - b for a, b in zip(prev, now))


def products(data):
    prev = (1, 1, 1)
    out = []
    for a in data:
        out.append(tuple(2 * x - y for x, y in zip(a, prev)))
        prev = a
    return tuple(out)


def agreements(gs):
    prev = (F(1),) * 3
    out = []
    for g in gs:
        prev = tuple((x + y) / 2 for x, y in zip(prev, g))
        out.append(prev)
    return tuple(out)


def value(face, data):
    kind, t, r, past = face
    prev = (1, 1, 1) if t == 1 else data[t - 2]
    row = data[t - 1]
    if kind == "step":
        return prev[r - 1] - row[r - 1]
    if kind == "last":
        return row[r - 1]
    now = 1 + sum(e * (2 * a - b) for e, a, b in zip(SIGNS[r], row, prev))
    return now - sum(dot(SIGNS[j], change(data[i], data[i + 1])) for i, j in enumerate(past) if j)


def tight(caps, data):
    """Identify a unique tight inequality, or reject if more than one."""
    prev = (1, 1, 1)
    past = []
    debt = 0
    unique = True
    hit = []
    for t, (k, row) in enumerate(zip(caps, data), 1):
        diff = change(prev, row)
        if t > 1:
            for j, u in enumerate(diff, 1):
                ensure(u >= 0, "pair monotonicity")
                if not u:
                    hit.append(("step", t, j, ()))
        for r in patterns(k):
            lhs = 1 + sum(e * (2 * a - b) for e, a, b in zip(SIGNS[r], row, prev))
            ensure(lhs >= debt, "signed test")
            if lhs == debt:
                ensure(unique, "several prefix choices")
                hit.append(("test", t, r, tuple(past)))
        if t > 1:
            options = [0] + [dot(e, diff) for e in SIGNS[1:]]
            extra = max(options)
            past.append(options.index(extra))
            unique &= options.count(extra) == 1
            debt += extra
        prev = row
    if len(caps) > 1 or caps[0] > 2:
        for j, v in enumerate(prev, 1):
            ensure(v >= 0, "last level")
            if not v:
                hit.append(("last", len(caps), j, ()))
    ensure(len(hit) <= 1, "two active faces")
    return hit[0] if hit else None


def witness(caps, face):
    d = len(caps)
    e = F(1, 100 * d)
    kind, t, r, past = face or ("interior", 0, 0, ())
    data = []
    prev = (F(1),) * 3
    debt = F(0)
    for s in range(1, d + 1):
        m = [F(1, 2)] * 3 if s == 1 else [e] * 3
        if 2 <= s < t and past and past[s - 2]:
            m[past[s - 2] - 1] = 3 * e
        if s == t:
            x = (sum(prev) - 1 + debt) / 2
            if kind == "step":
                m[r - 1] = 0
            elif kind == "last":
                m = [F(2, 3) * x] * 3
                m[r - 1] = prev[r - 1]
            elif r == 0:
                m = [a - x / 3 for a in prev]
            else:
                m = [e] * 3
                m[r - 1] = prev[r - 1] - x + 2 * e
        prev = change(prev, m)
        data.append(prev)
        debt += max(0, 2 * max(m) - sum(m))
    ensure(tight(caps, data) == face, "isolated facet")
    return tuple(data)


def deterministic(caps):
    """First split, retained pair, second split. No LP code is used."""
    d = len(caps)
    one = (1, 1, 1)
    zero = (0, 0, 0)
    points = [(one,) * d]
    for i, k in enumerate(caps):
        if k >= 3:
            points.append((one,) * i + (zero,) * (d - i))
        for r in range(3):
            keep = tuple(int(j == r) for j in range(3))
            for j in range(i + 1, d + 1):
                points.append((one,) * i + (keep,) * (j - i) + (zero,) * (d - j))
    ensure(len(set(points)) == 1 + 3 * d * (d + 1) // 2 + sum(k >= 3 for k in caps), "vertex count")
    return points


def span(points):
    """Homogeneous rank modulo a prime gives a lower bound over the rationals."""
    p = 1000003
    rows = {}
    for point in points:
        v = [1] + [a for r in point for a in r]
        for j, h in rows.items():
            if v[j]:
                v = [(x - v[j] * y) % p for x, y in zip(v, h)]
        pos = next((j for j, x in enumerate(v) if x), None)
        if pos is not None:
            c = pow(v[pos], -1, p)
            rows[pos] = [(c * x) % p for x in v]
    return len(rows)


def population(caps, data, n):
    """Find integral transitions with n equally likely draws if they exist."""
    x = n
    prev = (n, n, n)
    stages = []
    for k, prob in zip(caps, data):
        row = tuple(F(u) * n for u in prob)
        if any(a.denominator != 1 or a < 0 or a > b for a, b in zip(row, prev)):
            return None
        row = tuple(map(int, row))
        m = change(prev, row)
        w = min(x, sum(m) // 2, sum(m) - max(m))
        after = x - w
        if after > min(row) or (k == 2 and x + 2 * after > sum(row)):
            return None
        amounts = [max(0, w - u) for u in m]
        rest = w - sum(amounts)
        flow = {("A", "A"): after, ("Z", "Z"): n - sum(prev) + 2 * x}
        for r in range(3):
            add = min(rest, row[r] - after - amounts[r])
            rest -= add
            amounts[r] += add
            flow["A", r] = amounts[r]
            flow[r, r] = row[r] - after - amounts[r]
            flow[r, "Z"] = prev[r] - x - flow[r, r]
        flow["A", "Z"] = rest
        ensure(min(flow.values()) >= 0, "integral flow")
        stages.append({edge: F(a, n) for edge, a in flow.items() if a})
        x = after
        prev = row
    verify(caps, data, stages)
    return stages


def minimum_population(caps, data):
    n = lcm(*(F(a).denominator for row in data for a in row))
    if population(caps, data, n) is not None:
        return n
    if population(caps, data, 2 * n) is not None:
        return 2 * n
    return None


def hidden(caps):
    """Infeasibility invisible in every proper projection, in either basis."""
    d = len(caps)
    ensure(d >= 3, "need at least three layers")
    r = lambda s: 1 + (s % 2)
    target = ("test", d, r(d), tuple(r(s) for s in range(2, d)))
    center = witness(caps, target)
    step = F(1, 6400 * d)
    point = [list(v) for v in center]
    point[-1][r(d) - 1] -= step
    point = tuple(map(tuple, point))
    deficit = -value(target, point)
    ensure(deficit == 2 * step and build(caps, point) is None, "global separation")
    choices = []
    for in_g in (False, True):
        mapping = agreements if in_g else tuple
        src = products(point) if in_g else point
        for k in range(d):
            j = (2 if k == 0 else r(k + 1) - 1) if in_g else (0 if k < d - 1 else r(d) - 1)
            # Perturb a single entry of the unobserved row back to the face.
            new = [list(row) for row in src]
            new[k][j] += 1
            slope = value(target, mapping(new)) + deficit
            ensure(abs(slope) >= F(1, 4), "missing normal")
            new[k][j] += deficit / slope - 1
            data = tuple(tuple(w) for w in mapping(new))
            after = products(data) if in_g else data
            ensure(all(after[s] == src[s] for s in range(d) if s != k), "projection")
            flow = build(caps, data)
            ensure(flow is not None and value(target, data) == 0, "genuine completion")
            verify(caps, data, flow)
            choices.append((in_g, k, data))
    return point, choices


def check_facets(caps, full=True):
    d = len(caps)
    witness(caps, None)
    seen = 0
    if full:
        points = deterministic(caps)
        ensure(span(points) == 3 * d + 1, "ambient rank")
    for face in faces(caps):
        witness(caps, face)
        if full:
            values = [value(face, v) for v in points]
            ensure(min(values) == 0, "validity")
            ensure(span([v for v, a in zip(points, values) if a == 0]) == 3 * d, "facet rank")
        seen += 1
    ensure(seen == count(caps), "facet count")
    return seen


def small_grids():
    trials = 0
    for caps in ((2, 2), (3, 2), (2, 3), (3, 3), (2, 2, 2), (3, 3, 3)):
        points = deterministic(caps)
        for n in (1, 2, 3):
            # Compare all sums of deterministic vertices with the exact
            # integer recursion, including arrays with no such decomposition.
            integral = set()
            for bag in combinations_with_replacement(points, n):
                integral.add(tuple(tuple(sum(x) for x in zip(*group)) for group in zip(*bag)))
            seqs = list(combinations_with_replacement(range(n + 1), len(caps)))
            for columns in product(seqs, repeat=3):
                raw = tuple(reversed(tuple(zip(*columns))))
                data = tuple(tuple(F(x, n) for x in row) for row in raw)
                result = population(caps, data, n)
                ensure((result is not None) == (raw in integral), "integer recognition")
                trials += 1
    return trials


def emit(d):
    caps = (2,) * d
    point, choices = hidden(caps)
    print("Denied data at depth", d, "test shortfall", F(1, 3200 * d))
    print("Agreement probabilities", json.dumps(point, default=str))
    print("Signed products", json.dumps(products(point), default=str))
    for g, k, data in choices:
        print("Drop", ("g" if g else "A"), k + 1, "completion in A", json.dumps(data, default=str))


def tests():
    checked = 0
    for d in range(1, 5):
        for caps in product((2, 3), repeat=d):
            checked += check_facets(caps)
    for d in (5, 6):
        checked += check_facets((2,) * d, d == 5)
    print("Facets with isolated rational witnesses", checked)
    print("Binary facet counts", *[count((2,) * d) for d in range(1, 9)])
    cases = small_grids()
    ensure(minimum_population((2,), ((F(1, 2),) * 3,)) == 4, "two atoms cannot suffice")
    ensure(
        minimum_population((3, 3, 3), ((F(2, 3),) * 3, (F(1, 3),) * 3, (0, F(1, 3), F(1, 3)))) == 6,
        "integer rounding at consecutive levels",
    )
    print("Uniform population tests", cases)
    projections = 0
    for d in (*range(3, 11), 16, 32, 64):
        for caps in ((2,) * d, (3,) * d, (2, 3) * (d // 2) + (2,) * (d % 2)):
            projections += len(hidden(caps)[1])
    print("Realizable proper projections of impossible full data", projections)
    print("PASS three-word facet ranks, population sizes and long memory")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--depth", type=int, help="show all row-deletion completions of an example")
    args = p.parse_args()
    if args.depth is None:
        tests()
    else:
        emit(args.depth)
