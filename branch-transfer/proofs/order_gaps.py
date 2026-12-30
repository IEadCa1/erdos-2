"""Classify a grid and construct a smallest support missed by every order."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, permutations, product
from math import factorial
from random import Random

from prefix_closure import Tree, change, check, closure, replay


def initial(axis, leaf):
    return axis.labels[leaf][1] % axis.width[1]


def delete(axes, values, j):
    masses = defaultdict(lambda: defaultdict(int))
    for u, w in values.items():
        masses[change(u, j, 0)][initial(axes[j], u[j])] += w
    return {
        p: sum(v.values()) - max(v.values()) for p, v in masses.items() if len(v) > 1
    }


def ordered(axes, w, order):
    v = dict(w)
    for j in order:
        if not v:
            return 0
        v = delete(axes, v, j)
    return sum(v.values())


def pairs(t):
    check(t.n >= 3, "two pairs needed")
    keys = t.last
    return next(
        (a, b)
        for a, b in combinations(combinations(keys, 2), 2)
        if initial(t, a[0]) != initial(t, a[1]) and initial(t, b[0]) != initial(t, b[1])
    )


def exceptional(axes):
    n = len(axes)
    if n == 1:
        return []
    if n == 2:
        for i in (0, 1):
            a, b = axes[i], axes[1 - i]
            if a.n < 4 * a.width[1] or b.n < 3:
                continue
            u = a.children[0][0]
            other = next(j for j in a.last if initial(a, j) != 0)

            def hits(a=a, u=u):
                for x, y in combinations(a.below(u), 2):
                    if a.lca(x, y) == u:
                        yield x, y

            first = next(hits())
            second = next(z for z in hits() if set(z).isdisjoint(first))
            (v, w), (v0, s) = pairs(b)
            check(v == v0, "pair common symbol")
            points = (
                [(x, v) for x in first]
                + [(x, w) for x in second]
                + [(other, v), (other, s)]
            )
            return [x[::-1] if i else x for x in points]
        return []
    rich = [i for i, t in enumerate(axes) if t.n >= 3]
    if len(rich) < 2:
        return []
    j, k = rich[-2:]
    e = next(i for i in range(n) if i not in (j, k))
    (a, b), c = pairs(axes[j])
    (p, q), d = pairs(axes[k])
    result = []
    for i in (0, 1):
        for r, s in product(((a, b)[i],), d if i else (p, q)):
            el = [t.last[:2] for t in axes]
            el[e] = el[e][:1]
            el[j] = [r]
            el[k] = [s]
            result.extend(product(*el))
        for r, s in product(c if i else (a, b), ((p, q)[i],)):
            el = [t.last[:2] for t in axes]
            el[e] = el[e][1:]
            el[j] = [r]
            el[k] = [s]
            result.extend(product(*el))
    return result


def demo(axes, report=True):
    cells = exceptional(axes)
    if not cells:
        if report:
            print("Every positive support admits a positive fixed order.")
        return 0
    need = 6 if len(axes) == 2 else 2 ** len(axes)
    check(len(cells) == len(set(cells)) == need, "expected size")
    support = dict.fromkeys(cells, 1)
    goal = (0,) * len(axes)
    value, edges = closure(axes, support)
    check(value[goal] == 1 and replay(axes, edges, goal) == need, "joint proof")
    for order in permutations(range(len(axes))):
        check(ordered(axes, support, order) == 0, "positive fixed order")
    if report:
        print(
            "Minimum exceptional support",
            len(cells),
            "fixed orders",
            factorial(len(axes)),
        )
        print(
            "Cells",
            sorted(tuple(t.labels[v][1] for t, v in zip(axes, u)) for u in cells),
        )
    return need


def checks():
    patterns = [[2], [3], [4], [2, 2], [3, 2], [2, 3], [2, 4], [2, 2, 2], [3, 2, 2]]
    yes = cases = 0
    for n in range(1, 4):
        for q in product(patterns if n < 3 else patterns[:6], repeat=n):
            t = list(map(Tree, q))
            size = demo(t, False)
            cases += 1
            if size:
                yes += 1
    rng = Random(243)
    for _ in range(24):
        demo([Tree(rng.choice(patterns[:3])) for j in range(4)], False)
    print(
        "Small shape classifications",
        cases,
        "constructions",
        yes,
        "additional grids",
        24,
    )
    # Independently check the negative side on small grids.
    for q in ([[2, 2], [3]], [[2], [2], [3]], [[3], [3]], [[2, 3], [2]]):
        t = list(map(Tree, q))
        full = list(product(*(a.last for a in t)))
        orders = list(permutations(range(len(q))))
        for mask in range(1 << len(full)):
            w = {u: 1 for i, u in enumerate(full) if mask >> i & 1}
            if any(ordered(t, w, o) for o in orders):
                continue
            check(not closure(t, w)[0][(0,) * len(q)], "classification")
        print("All supports", q, 1 << len(full))
    demo([Tree([2, 2]), Tree([3]), Tree([5])])
    demo([Tree([2, 2, 2]), Tree([3])])
    print("PASS order obstructions and explicit replay on prefix trees")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--axes", nargs="+", help="arities per axis, for example 2,2 3 5")
    config = cli.parse_args()
    if config.axes:
        demo([Tree(list(map(int, x.split(",")))) for x in config.axes])
    else:
        checks()
