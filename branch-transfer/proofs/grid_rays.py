"""Certify every ray and facet of three joint truncation grids.

No linear program is run. Check the projected inequalities by nonnegative
sums of the ideal constraints, enumerate the resulting cone by integer
intersections, then lift every generator to the original constraints.
"""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path

from ideal_system import require, system, tree

ROOT = Path(__file__).resolve().parent
PROFILES = {
    36: (((2, 2), (3, 3)), 19, 23),
    60: (((2, 2), (3,), (5,)), 49, 30),
    72: (((2, 2, 2), (3, 3)), 34, 58),
}


def primitive(v):
    d = gcd(*v)
    require(d > 0, "zero direction")
    return tuple(x // d for x in v)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def rank(rows):
    piv = {}
    for r in rows:
        while any(r):
            p = next(i for i, t in enumerate(r) if t)
            if p not in piv:
                piv[p] = primitive(r)
                break
            row = piv[p]
            r = tuple(x * row[p] - y * r[p] for x, y in zip(r, row))
    return len(piv)


def enumerate_rays(n, rows):
    # Start with the nonnegative orthant. Incidence masks include all
    # coordinate inequalities, retained even if they become redundant.
    active = {
        (tuple(int(i == j) for i in range(n))): ((1 << n) - 1) ^ (1 << j)
        for j in range(n)
    }
    peak = len(active)
    pending = list(rows)
    for k in range(len(rows)):

        def cost(w, active=active):
            signs = [dot(w, y) for y in active]
            return sum(a < 0 for a in signs) * sum(a > 0 for a in signs)

        a = min(pending, key=cost)
        pending.remove(a)
        value = {y: dot(a, y) for y in active}
        label = 1 << (n + k)
        new = {
            y: v | (label if not value[y] else 0)
            for y, v in active.items()
            if value[y] >= 0
        }
        for y, u in active.items():
            if value[y] <= 0:
                continue
            for z, v in active.items():
                if value[z] >= 0:
                    continue
                both = u & v
                # The face containing the two old rays is an edge of
                # a base of the cone exactly when it has no third ray.
                if any(
                    (w & both) == both for t, w in active.items() if t != y and t != z
                ):
                    continue
                p = primitive([value[y] * s - value[z] * r for r, s in zip(y, z)])
                require(dot(a, p) == 0 and min(p) >= 0, "boundary")
                require(p not in new, "repeated intersection")
                new[p] = both | label
        active = new
        peak = max(peak, len(active))
    rays = sorted(active)
    require(
        rank(rays) == n and all(dot(a, y) >= 0 for a in rows for y in rays),
        "dimension and signs",
    )
    require(
        all(rank([y for y in rays if not dot(a, y)]) == n - 1 for a in rows),
        "facet rank",
    )
    for i in range(n):
        coordinate = tuple(int(t == i) for t in range(n))
        if rank([y for y in rays if y[i] == 0]) == n - 1:
            require(coordinate in rows, "missing coordinate facet")
    return rays, peak


@cache
def reach(branches, kind):
    if not branches or kind == 0:
        return 0
    return 1 + max(reach(branches[1:], t - 1) for t in tree(branches).types[kind] if t)


@cache
def use_nodes(branches, kind, start):
    """A histogram of deepest descendants below a node at the starting level.

    Multiply the masses at that level by b_{j+1}-1 to work with integers.
    At the final level every existing node has weight one.
    """
    if not branches:
        return ((0, 1),)
    row = tree(branches).types[kind]
    if not start:
        zeros = row.count(0)
        return ((reach(branches, kind), zeros),) if zeros else ()
    stats = {}
    for t in row:
        if t:
            for d, w in use_nodes(branches[1:], t - 1, start - 1):
                stats[d + 1] = stats.get(d + 1, 0) + w
    return tuple(sorted(stats.items()))


def lift(e, upper):
    start = tuple(map(min, zip(*upper)))
    out = []
    for ids in product(*(range(n) for n in e.sizes)):
        buckets = [use_nodes(b, t, s) for b, t, s in zip(e.axes, ids, start)]
        v = 0
        for pairs in product(*buckets):
            if tuple(d for d, w in pairs) in upper:
                v += prod(w for d, w in pairs)
        out.append(v)
    visible = e.test(out)
    expected = tuple(
        prod(
            b[j] if i == j else b[j] - 1
            for b, i, j in zip(e.axes, x, start)
            if j < len(b)
        )
        if x in upper
        else 0
        for x in e.words
    )
    require(expected == visible, "projection of ideal lift")
    return primitive(visible)


def upsets(dim):
    if not dim:
        return [(), ((),)]
    smaller = upsets(dim[1:])
    allowed = {u: [v for v in smaller if set(u) <= set(v)] for u in smaller}
    last = [(u, tuple((0, *x) for x in u)) for u in smaller]
    for i in range(1, dim[0]):
        last = [
            (v, points + tuple((i, *x) for x in v))
            for u, points in last
            for v in allowed[u]
        ]
    return [points for u, points in last]


def certificate(number, show=False):
    axes, expected, facets = PROFILES[number]
    data = json.loads((ROOT / f"mod{number}.json").read_text(encoding="ascii"))
    e = system(axes)
    require(e.axes == tuple(map(tuple, data["axes"])), "grid")
    rows = []
    count = 0
    for p, terms in data["cert"]:
        require(
            all(type(x) is int for x in p) and primitive(p) == tuple(p),
            "integer normal",
        )
        e.dual(p, [(i, F(v)) for i, v in terms])
        count += len(terms)
        rows.append(tuple(p))
    require(len(rows) == len(set(rows)) == facets, "facet count")
    rays, peak = enumerate_rays(len(e.observed), rows)
    families = upsets(tuple(len(b) + 1 for b in axes))
    witnesses = sorted(lift(e, frozenset(u)) for u in families if u)
    require(
        len(witnesses) == expected and witnesses == rays,
        "complete list of realizations",
    )
    print(
        "Grid",
        number,
        "rays",
        expected,
        "facets",
        facets,
        "dual multipliers",
        count,
        "peak rays",
        peak,
        "ideal entries checked",
        e.n * len(witnesses),
    )
    if show:
        print("Cutoffs", e.words)
        for p in rows:
            print("Nonnegative linear form", *p)
        for y in rays:
            print("Attainable ray", *y)
    return rows, rays


def missed(rows):
    # Row-major, the first coordinate is the retained binary depth.
    Y = ((0, 0, 8), (0, 12, 12), (9, 6, 8))
    from chain_and_trit import mixture

    for X, b, q in ((Y, 2, 3), (list(zip(*Y)), 3, 2)):
        for a in range(2):
            for c in range(a + 1, 3):
                mixture([b, b], q, [F(w[a]) for w in X], [F(w[c]) for w in X])
    p = (0, 0, -9, 0, -36, 18, -8, 48, 0)
    score = dot(p, sum(Y, ()))
    require(p in rows and score == -72, "additional test")
    print("All six two-slice tests pass, mixed facet has value", score)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--list", type=int, choices=sorted(PROFILES))
    opt = cli.parse_args()
    for number in PROFILES:
        if opt.list and opt.list != number:
            continue
        rows, rays = certificate(number, bool(opt.list))
        if number == 36:
            missed(rows)
    print("PASS sharp cones on the grids at 36, 60 and 72")
