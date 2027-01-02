"""Independent tiny-game and count tests, with deliberate bad certificates."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import adaptive as a
import counts as c
import block_demo as d


def rejected(fn):
    try:
        fn()
    except ValueError:
        return
    raise ValueError("bad record accepted")


def require(x):
    if not x:
        raise ValueError("test disagreement")


def brute(p, opponent):
    # Enumerate the endpoint rates, every root, and all placements.
    keys = a.order(p)
    live = [(F(1), a.height(p, v)) if a.height(p, v) > 1 else (F(1),) for v in keys]
    roots = (
        [p.weights]
        if p.weights
        else [tuple(F(int(j == i)) for i in range(p.axes[0])) for j in range(p.axes[0])]
    )
    best = None
    for root, row in product(roots, product(*live)):
        rates = dict(zip(keys, row))
        m = {v: F(1) for v in p.leaves}
        for leaf in m:
            w = root[leaf[0]]
            for depth in range(1, len(leaf)):
                w = w * rates[leaf[:depth]] / p.axes[depth]
            m[leaf] = w
        score = 1 - sum(m.values())
        for b, distribution in zip(p.bundles, opponent):
            for A, y in zip(b.choices, distribution):
                score += b.weight * y * sum(m[p.leaves[j]] for j in A)
        if best is None or score < best:
            best = score
    return best


def direct(p, proposed):
    dead, m = a.forward(p, proposed)
    return dead + max(
        sum(b.weight * sum(m[i] for i in chosen) for b, chosen in zip(p.bundles, move))
        for move in product(*(b.choices for b in p.bundles))
    )


def trees():
    gen = Random(1801333)
    cases = 0
    for _ in range(36):
        rows = []
        for k in (0, 1):
            for _ in range(gen.randrange(4)):
                rows.append((6, k + 2 * gen.randrange(3)))
        for _ in range(gen.randrange(18)):
            rows.append((30, gen.randrange(30)))
        offers = [(m, F(gen.randint(1, 7), gen.randint(3, 13))) for m in (1, 3, 5, 30)]
        p = a.tree(
            (2, 3, 5),
            (F(2), F(3)),
            rows,
            offers,
            (F(1, 3), F(2, 3)) if gen.randrange(2) else (),
        )
        cert = a.optimize(p)
        require(brute(p, cert.adversary) == cert.value == direct(p, cert.control))
        require(a.dual(p, cert.adversary, (1, 2)) >= cert.value)
        cases += 1
    p = a.tree(d.AXES, d.CAPS, d.instance(), d.OFFERS)
    p0 = a.optimize(p)
    bad = dict(p0.control.rates)
    bad[0,] = F(2)
    rejected(lambda: a.verify(p, replace(p0, control=replace(p0.control, rates=bad))))
    rejected(lambda: a.verify(p, replace(p0, adversary=p0.adversary[:-1])))
    rejected(lambda: a.verify(p, replace(p0, value=p0.value - F(1, 10**6))))
    rejected(lambda: a.primal(p, replace(p0.control, root=d.FLAT, rates={})))
    rejected(lambda: a.tree((2, 4), (1,), [], []))
    rejected(lambda: a.tree((2, 3), (1,), [(7, 0)], []))
    rejected(lambda: a.tree((2, 3), (1,), [(2, 0)], []))
    rejected(lambda: a.tree((2, 3), (1.25,), [], []))
    rejected(lambda: a.tree((2, 3), (3,), [], []))
    # Same labels, arbitrary integer lifts leave the game unchanged.
    require(
        a.tree(d.AXES, d.CAPS, [(m, z + 125 * m) for m, z in d.instance()], d.OFFERS)
        == p
    )
    print("Endpoint strategies and placement maxima", cases, "negative checks", 9)


def count_cases():
    gen = Random(19021)
    tot = 0
    for _ in range(120):
        cell = c.Cell(gen.randrange(4), gen.randrange(7), gen.randrange(12))
        p = c.Problem(
            3,
            5,
            F(2),
            F(7, 3),
            ((cell,),),
            F(gen.randrange(17), 4),
            F(2, 7),
            F(gen.randrange(8), 6),
            F(gen.randrange(4), 10),
        )
        g = gen.randint(max(0, 3 - cell.at_p), 3)
        t = F(gen.randrange(9), 3)
        T = t + F(gen.randrange(8), 4)
        best, z = c.separate(p, cell, g, t, T, 0)
        vals = []
        for live in product(range(p.q + 1), repeat=g):
            if sum(max(0, p.q - cell.at_q - l) for l in live) > cell.at_both:
                continue
            subtotal = p.p_price * p.q * t if g else F()
            for l in live:
                if not l:
                    continue
                k = p.q_price + F(l) * (p.common - 1)
                r = min(T, p.second * t, F(p.q, l) * t)
                subtotal += min(k * t, k * r)
            vals.append(subtotal)
        require(best == max(vals))
        tot += len(vals)
    p = c.example((1, 1, 2, 2), True)
    s = c.solve(p)
    require(s.value == F(773, 780))
    rejected(lambda: c.verify(p, replace(s, dual=(F(0),) * len(s.dual))))
    rejected(lambda: c.verify(p, replace(s, point=(F(0),) * len(s.point))))
    rejected(lambda: c.verify(p, replace(s, cuts=s.cuts[1:])))
    rejected(
        lambda: c.verify(
            p,
            replace(
                s,
                cuts=(replace(s.cuts[0], live=(-1,), peak=(False,), g=1),) + s.cuts[1:],
            ),
        )
    )
    rejected(lambda: c.verify(p, replace(s, value=F(1))))
    print("Enumerated feasible count vectors", tot, "negative checks", 5)


if __name__ == "__main__":
    trees()
    count_cases()
    print("PASS independent adaptive checks")
