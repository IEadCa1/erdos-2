"""Support decision and constructive positive lower bound on prefix products.

Supply --input with a JSON object containing a list of axes (their arities
from the low end), an optional common budget, and a list of distinct marked
cells. Each cell is [residue0,...,residueKminus1,weight]. The optional target
is a list of [depth,residue] pairs. This computes the best single derivation,
not the maximum coefficient in general. Run without arguments for tests.
"""

import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def change(p, j, v):
    return p[:j] + (v,) + p[j + 1 :]


class Tree:
    def __init__(self, arities):
        check(all(type(r) is int and r >= 2 for r in arities), "invalid branching")
        self.width = [1]
        self.labels = [(0, 0)]
        self.path = [0]
        self.children = [[]]
        ids = [0]
        for j, r in enumerate(arities, 1):
            old = ids
            self.width.append(self.width[-1] * r)
            ids = []
            for m in range(self.width[-1]):
                u = old[m % len(old)]
                v = len(self.path)
                ids.append(v)
                self.labels.append((j, m))
                self.path.append(self.path[u] | (1 << (v - 1)))
                self.children.append([])
                self.children[u].append(v)
        self.index = {q: i for i, q in enumerate(self.labels)}
        self.last = ids
        self.n = len(ids)
        self.h = len(arities)

    def loc(self, d, r):
        check(
            type(d) is int and type(r) is int and (d, r) in self.index, "invalid prefix"
        )
        return self.index[d, r]

    def below(self, j):
        k, r = self.labels[j]
        return self.last[r :: self.width[k]]

    def lca(self, x, y):
        m = self.path[x] & self.path[y]
        return m.bit_length()

    def ideals(self):
        ids = [0]
        for v, m in enumerate(self.path):
            if v:
                f = 1 << (v - 1)
                ids += [z | f for z in ids if z & m == m ^ f]
        return ids

    def interpolation(self, z):
        coefficients = []
        for j, q in enumerate(self.path):
            if j and q & z != q:
                continue
            c = 1 - sum((z >> (v - 1)) & 1 for v in self.children[j])
            if c:
                coefficients.append((j, c))
        return coefficients


def closure(axes, positive):
    """Bottom-up evaluation with maxima in each single-coordinate fibre."""
    value = {}
    edges = {}
    down = {}
    for u in product(*(range(len(t.path) - 1, -1, -1) for t in axes)):
        best = positive.get(u, 0)
        maxima = []
        for j, t in enumerate(axes):
            left = right = (0, u)
            for v in t.children[u[j]]:
                cand = down[change(u, j, v)][j]
                if cand[0] > left[0]:
                    left, right = cand, left
                elif cand[0] > right[0]:
                    right = cand
            maxima.append(left)
            if right[0] > best:
                best = right[0]
                edges[u] = (j, left[1], right[1])
        value[u] = best
        down[u] = [q if q[0] > best else (best, u) for q in maxima]
    return value, edges


def slow(axes, support):
    seen = set(support)
    while True:
        add = set()
        for j, t in enumerate(axes):
            grid = defaultdict(list)
            for u in seen:
                grid[change(u, j, 0)].append(u[j])
            for p, v in grid.items():
                for x, y in combinations(v, 2):
                    add.add(change(p, j, t.lca(x, y)))
        if not add - seen:
            return seen
        seen.update(add)


def selected(u, edges):
    if u not in edges:
        yield u
    else:
        _, l, r = edges[u]
        yield from selected(l, edges)
        yield from selected(r, edges)


def solve(spec):
    axes = [Tree(a) for a in spec["axes"]]
    check(len(axes) > 0, "empty grid")
    goal = spec.get("target", [(0, 0)] * len(axes))
    p = tuple(t.loc(*v) for t, v in zip(axes, goal, strict=True))
    a = F(str(spec.get("budget", 1)))
    check(a > 0, "positive budget required")
    marks = {}
    for *labels, weight in spec["cells"]:
        q = tuple(t.loc(t.h, v) for t, v in zip(axes, labels, strict=True))
        h = F(str(weight))
        check(h >= 0 and q not in marks, "invalid marked cell")
        marks[q] = min(h, a)
    values, edges = closure(axes, marks)
    n = prod(t.n for t in axes)
    print("Prefix grid", *(t.n for t in axes), "target", goal)
    if not values[p]:
        print(
            "Optimal coefficient zero. A witness is given by formula (2) of PREFIX_CLOSURE.md."
        )
        return
    cells = list(selected(p, edges))
    check(len(cells) == len(set(cells)), "repeated leaf")
    print("Positive lower bound", values[p], "mean coefficient", values[p] / n)
    print("Number of cells in the derivation", len(cells))

    def proof(u):
        name = [t.labels[q] for t, q in zip(axes, u)]
        if u in edges:
            j, l, r = edges[u]
            x = proof(l)
            y = proof(r)
            print(x, "and", y, "on axis", j, "give", name)
        return name

    proof(p)


def interpolate(axes, seen):
    """Exhaust the ideal product on small inputs, checking the signed extension."""
    k = len(axes)
    base = k + 1 if k <= 2 else 2 * k + 1
    selected_sets = [[t.interpolation(i) for i in t.ideals()] for t in axes]
    count = 0
    for tuple_of_sets in product(*selected_sets):
        price = 0
        for parts in product(*tuple_of_sets):
            node = tuple(a for a, b in parts)
            if node not in seen:
                price += prod(b for a, b in parts) * base ** sum(
                    t.labels[v][0] for t, v in zip(axes, node)
                )
        check(price >= 0, "negative modular extension")
        count += 1
    return count


def canonical(axes, node):
    chains = []
    for j, t in zip(node, axes):
        ids = t.below(j)
        masks = [t.path[i] for i in ids]
        counts = Counter(
            b for m in masks for b in range(m.bit_length()) if (m >> b) & 1
        )
        chains.append(
            [sum(1 << b for b, n in counts.items() if n > r) for r in range(len(ids))]
        )
    return Counter(product(*chains))


def replay(axes, edges, goal):
    """Replay a derivation with a reserved output at each step of the induction."""

    def paths(v):
        return tuple(t.path[j] for t, j in zip(axes, v))

    def box(v):
        return Counter(
            paths(x) for x in product(*(t.below(j) for t, j in zip(axes, v)))
        )

    def combine(left, right, j):
        a, b = left[j], right[j]
        check(change(left, j, b) == right, "one varying axis")
        return change(left, j, a & b), change(left, j, a | b)

    def sort(items, j):
        fibres = defaultdict(list)
        for state, m in items.items():
            v = change(state, j, 0)
            for _ in range(m):
                x = state
                line = fibres[v]
                for i, y in enumerate(line):
                    x, line[i] = combine(x, y, j)
                line.append(x)
        return Counter(x for group in fibres.values() for x in group)

    def descend(v):
        if v not in edges:
            check(all(not t.children[x] for t, x in zip(axes, v)), "unmarked terminal")
            return Counter()
        j, l, r = edges[v]
        sent, unused = combine(paths(l), paths(r), j)
        check(sent == paths(v), "wrong intersection")
        local = descend(l) + descend(r)
        local[unused] += 1
        rest = box(v)
        rest.subtract(box(l))
        rest.subtract(box(r))
        check(min(rest.values()) >= 0, "overlapping descendant boxes")
        for i in range(len(axes)):
            if i != j:
                rest = sort(rest, i)
        result = sort(local + rest, j)
        expected = canonical(axes, v)
        expected.subtract([paths(v)])
        check(result == expected, "missing distinguished copy")
        return result

    cells = list(selected(goal, edges))
    check(len(cells) == len(set(cells)), "disjoint cells")
    check(
        len(cells) >= 2 ** sum(bool(t.children[x]) for t, x in zip(axes, goal)), "size"
    )
    body = descend(goal)
    body.update([paths(goal)])
    v = goal
    for j in range(len(v)):
        if v[j] == 0:
            continue
        u = change(v, j, 0)
        rest = box(u) - box(v)
        for i in range(len(axes)):
            if i != j:
                rest = sort(rest, i)
        body = sort(body + rest, j)
        check(body == canonical(axes, u), "box enlargement")
        v = u
    return len(cells)


def tests():
    from weighted_twelve import PRICES

    two = [Tree([2, 2]), Tree([3])]
    support = list(product(*(t.last for t in two)))
    price_masks = [sum(1 << j for j, x in enumerate(p[:-1]) if x) for p in PRICES]
    total = derivations = 0
    for bits in range(1 << 12):
        v, e = closure(two, {x: 1 for j, x in enumerate(support) if (bits >> j) & 1})
        ok = all(bits & m for m in price_masks)
        check(bool(v[0, 0]) == ok, "twelve-cell decision")
        total += ok
        if ok:
            replay(two, e, (0, 0))
            derivations += 1
    check(total == 2724, "twelve positive supports")
    print("Mod four and a trit", 1 << 12, "positive supports", total)
    three = [Tree([2]), Tree([2]), Tree([3])]
    words = list(product(*(t.last for t in three)))
    positive = 0
    for bits in range(1 << 12):
        initial = {x: 1 for j, x in enumerate(words) if (bits >> j) & 1}
        v, e = closure(three, initial)
        check(slow(three, initial) == {x for x, y in v.items() if y}, "three axes")
        if v[0, 0, 0]:
            positive += 1
            replay(three, e, (0, 0, 0))
            derivations += 1
    print("Three independent first digits", 1 << 12, "positive supports", positive)
    rng = Random(12384)
    states = checked = 0
    for arity, trials in [
        ([[2, 2], [3]], 80),
        ([[2, 2], [3], [2]], 35),
        ([[2, 2], [2, 2]], 36),
        ([[2, 2, 2], [3]], 14),
        ([[3, 2], [2], [2]], 8),
    ]:
        axes = [Tree(a) for a in arity]
        words = list(product(*(t.last for t in axes)))
        for _ in range(trials):
            w = {x: rng.randrange(5) for x in words}
            v, e = closure(axes, w)
            for h in range(1, 5):
                seen = slow(axes, [x for x in w if w[x] >= h])
                check(seen == {x for x, y in v.items() if y >= h}, "threshold search")
                checked += 1
            for goal in rng.sample(sorted(e), min(4, len(e))):
                result = replay(axes, e, goal)
                check(result >= 2, "nontrivial proof")
                derivations += 1
            states += interpolate(axes, {x for x, y in v.items() if y})
    print(
        "Additional threshold comparisons", checked, "two-pass completions", derivations
    )
    print("Nonnegativity on ideal tuples", states)
    print("PASS prefix closure on arbitrary products")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    arg = parser.parse_args()
    if arg.input:
        solve(json.loads(arg.input.read_text(encoding="utf-8"), parse_float=str))
    else:
        tests()


if __name__ == "__main__":
    main()
