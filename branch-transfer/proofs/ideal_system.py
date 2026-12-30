"""Orbit-reduced linear system from IDEAL_LOSSES.md. Standard library only.

A tree is specified by the list of its branching numbers. For example
    python3 -B proofs/ideal_system.py --tree 2 2 --tree 3 3
writes the dimensions of the test for binary and ternary depths zero to two.
"""

import json
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from pathlib import Path


def require(b, s):
    if not b:
        raise ValueError(s)


@dataclass(frozen=True)
class Tree:
    branches: tuple
    types: tuple
    single: tuple
    pairs: tuple
    path: tuple
    full: tuple


@cache
def tree(branches):
    """The child type is zero for absence, or one plus its subtree index."""
    if not branches:
        return Tree((), ((),), ((),), ((),), (0,), (0,))
    b = branches[0]
    require(type(b) is int and b >= 2, "branching")
    sub = tree(branches[1:])
    types = tuple(combinations_with_replacement(range(len(sub.types) + 1), b))
    index = {v: i for i, v in enumerate(types)}

    def pos(one):
        return index[(0,) * (b - 1) + (1 + one,)]

    path = (0,) + tuple(pos(x) for x in sub.path)
    full = (0,) + tuple(index[(x + 1,) * b] for x in sub.full)

    def update(row, pick, second=None):
        out = list(row)
        i, u = pick
        out[i] = u
        if second is not None:
            j, v = second
            out[j] = v
        return index[tuple(sorted(out))]

    single = []
    pairs = []
    for row in types:
        acts = []
        edges = set()
        for i, v in enumerate(row):
            if not v:
                acts.append((i, 1))
            else:
                acts.extend((i, t + 1) for t in sub.single[v - 1])
                for a, c, both in sub.pairs[v - 1]:
                    x = update(row, (i, 1 + a))
                    y = update(row, (i, 1 + c))
                    edges.add((min(x, y), max(x, y), update(row, (i, 1 + both))))
        for a, c in combinations(acts, 2):
            if a[0] == c[0]:
                continue
            x = update(row, a)
            y = update(row, c)
            edges.add((min(x, y), max(x, y), update(row, a, c)))
        single.append(tuple(sorted({update(row, a) for a in acts})))
        pairs.append(tuple(sorted(edges)))
    return Tree(branches, types, tuple(single), tuple(pairs), path, full)


@dataclass
class System:
    axes: tuple
    sizes: tuple
    words: tuple
    observed: tuple
    local: list

    @property
    def n(self):
        return prod(self.sizes)

    def test(self, v):
        require(len(v) == self.n and min(v) >= 0, "nonnegative extension")
        for u, a, b, t in self.local:
            require(v[u] + v[t] <= v[a] + v[b], ("submodular extension", u, a, b, t))
        return tuple(v[i] for i in self.observed)

    def dual(self, weights, links):
        """Certify weights dot L >= 0 by exact nonnegative multipliers.

        links are (local row number, nonnegative integer or Fraction).
        Each remaining coefficient is the price on one H>=0.
        """
        require(len(weights) == len(self.observed), "price length")
        residual = [F()] * self.n
        for i, v in zip(self.observed, weights):
            require(type(v) in (int, F), "exact price")
            residual[i] += v
        for i, v in links:
            require(
                type(i) is int
                and 0 <= i < len(self.local)
                and type(v) in (int, F)
                and v >= 0,
                "multiplier",
            )
            u, a, b, t = self.local[i]
            residual[u] += v
            residual[t] += v
            residual[a] -= v
            residual[b] -= v
        require(min(residual) >= 0, "unpaid entry in dual")
        return [(i, v) for i, v in enumerate(residual) if v]


def system(axes):
    trees = [tree(tuple(a)) for a in axes]
    sizes = tuple(len(t.types) for t in trees)
    strides = [prod(sizes[j + 1 :]) for j in range(len(trees))]
    words = tuple(product(*(range(len(t.path)) for t in trees)))
    observed = tuple(
        sum(t.path[i] * s for i, s, t in zip(q, strides, trees)) for q in words
    )
    rows = []
    for j, t in enumerate(trees):
        d = strides[j]
        for a in range(prod(sizes[:j])):
            for b in range(d):
                root = a * sizes[j] * d + b
                for i, edges in enumerate(t.pairs):
                    for l, r, e in edges:
                        rows.append(
                            (root + i * d, root + l * d, root + r * d, root + e * d)
                        )
    return System(tuple(map(tuple, axes)), sizes, words, observed, rows)


def labelled(bases):
    """An independent enumeration of ideals with all vertices distinguished."""
    t = tree(tuple(bases))
    if not bases:
        return [0], [[]]
    b = bases[0]
    classes, edges = labelled(bases[1:])
    # Include absence as a separate state. In an absent coordinate the
    # only legal move inserts the child root with an empty subtree.
    options = [[0]]
    options.extend(e for e in edges)
    words = list(product(range(-1, len(classes)), repeat=b))
    addresses = {w: n for n, w in enumerate(words)}
    rank = {x: n for n, x in enumerate(t.types)}
    ids = []
    moves = []
    for word in words:
        tag = tuple(sorted(0 if x < 0 else classes[x] + 1 for x in word))
        ids.append(rank[tag])
        moves.append(
            [
                addresses[(*word[:i], v, *word[i + 1 :])]
                for i, u in enumerate(word)
                for v in options[u + 1]
            ]
        )
    return ids, moves


def test():
    for w in ((2,), (3,), (4,), (2, 2), (3, 2), (2, 3), (3, 3), (2, 2, 2)):
        t = tree(w)
        ids, steps = labelled(w)
        single = [set() for _ in t.types]
        checks = [set() for _ in t.types]
        for i, nxt in enumerate(steps):
            single[ids[i]].update(ids[j] for j in nxt)
            for a, b in combinations(nxt, 2):
                inter = set(steps[a]) & set(steps[b])
                require(len(inter) == 1, "unique join")
                both = inter.pop()
                checks[ids[i]].add(
                    (min(ids[a], ids[b]), max(ids[a], ids[b]), ids[both])
                )
        require(
            tuple(tuple(sorted(q)) for q in checks) == t.pairs
            and tuple(tuple(sorted(q)) for q in single) == t.single,
            "orbit check",
        )
        print(
            "Axis",
            w,
            "labelled ideals",
            len(ids),
            "types",
            len(t.types),
            "local rows",
            sum(map(len, t.pairs)),
        )
    for axes in [
        ((2, 2), (3,)),
        ((2, 2), (3, 3)),
        ((2, 2, 2), (3,)),
        ((2,), (3,), (5,)),
    ]:
        a = system(axes)
        require(len(set(a.observed)) == len(a.words), "path collapse")
        require(a.test([1] * a.n) == (1,) * len(a.observed), "constant test")
        print(
            "Axes",
            axes,
            "variables",
            a.n,
            "rows",
            len(a.local),
            "losses",
            len(a.observed),
        )
    print("PASS complete submodular ideal constraints")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--tree", action="append", nargs="+", type=int)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    if not a.tree:
        require(not a.output, "specify the axes first")
        test()
        return
    e = system(a.tree)
    print(
        "Variables",
        e.n,
        "submodular inequalities",
        len(e.local),
        "observed losses",
        len(e.observed),
    )
    if a.output:
        with a.output.open("x", encoding="utf-8") as out:
            json.dump(vars(e), out, separators=(",", ":"))
            out.write("\n")


if __name__ == "__main__":
    main()
