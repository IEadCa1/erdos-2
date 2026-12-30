"""Sharp comparisons for a prefix tree and one digit with sufficient budget.

Input JSON has "radices" in low to high order, "weights" in ordinary
numerical residue order with a row for each leaf, and optionally "budget".
A missing budget is taken equal to the largest row sum. All entries may
be rational strings. The solver uses the standard library. --write saves
a pair of witnesses and --check verifies existing witnesses independently.
"""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from random import Random

from control_lp import solve_max
from feedback import check


class Tree:
    """Node zero is the root. The final edge at each leaf goes outside."""

    def __init__(self, radices, weights, budget=None):
        check(
            len(radices) > 0
            and all(type(b) is int and b >= 2 for b in radices)
            and len(weights) == prod(radices),
            "nontrivial tree",
        )
        q = len(weights[0])
        check(q >= 2 and all(len(x) == q for x in weights), "digit columns")
        w = [tuple(map(F, x)) for x in weights]
        check(all(min(x) >= 0 for x in w), "nonnegative entries")
        self.weights = w
        self.q = q
        self.budget = F(budget) if budget is not None else max(map(sum, w))
        check(self.budget >= 0, "nonnegative budget")
        self.radices = list(radices)
        self.parent = [-1]
        self.children = [[]]
        level = [0]
        self.nodes = [(0, 0)]
        for i, b in enumerate(radices):
            new = []
            for j in range(b * len(level)):
                p = level[j % len(level)]
                self.parent.append(p)
                self.children[p].append(len(self.children))
                new.append(len(self.children))
                self.children.append([])
                self.nodes.append((i + 1, j))
            level = new
        self.leaves = level
        self.n = len(self.nodes)
        self.totals = [[F() for _ in range(q)] for _ in range(self.n)]
        self.size = [0] * self.n
        for v, row in zip(level, w, strict=True):
            self.totals[v] = list(row)
            self.size[v] = 1
        for v in range(self.n - 1, 0, -1):
            p = self.parent[v]
            self.size[p] += self.size[v]
            for j, x in enumerate(self.totals[v]):
                self.totals[p][j] += x
        self.edges = [
            (u, v) for u, sons in enumerate(self.children) for v in (sons or [-1])
        ]
        self.bundles = [s for s in range(1, 1 << q) if s.bit_count() > 1]
        self.in_color = [[s for s in self.bundles if s >> j & 1] for j in range(q)]
        self.cols = {
            (u, s): 1 + i
            for i, (u, s) in enumerate(product(range(self.n), self.bundles))
        }

    def supply(self, u, v):
        if v < 0:
            return list(self.totals[u])
        return [x - y for x, y in zip(self.totals[u], self.totals[v])]

    def count(self, u, v):
        return self.size[u] - (self.size[v] if v >= 0 else 0)

    def lp(self):
        # For an edge exiting a leaf the lower endpoint's stock is zero.
        entries = 1 + len(self.cols)
        objective = [F(1)] + [F()] * (entries - 1)
        rules = []
        locations = []
        for u, v in self.edges:
            for j, cap in enumerate(self.supply(u, v)):
                row = {self.cols[u, s]: 1 for s in self.in_color[j]}
                if v >= 0:
                    row.update({self.cols[v, s]: -1 for s in self.in_color[j]})
                rules.append((row, cap))
                locations.append((u, v, j))
            if v >= 0:
                for s in self.bundles:
                    rules.append(({self.cols[u, s]: -1, self.cols[v, s]: 1}, F()))
                    locations.append(None)
            if not u:
                row = {0: 1}
                for s in self.bundles:
                    r = s.bit_count() - 1
                    row[self.cols[0, s]] = -r
                    row[self.cols[v, s]] = r
                rules.append((row, F()))
                locations.append((u, v, self.q))
        return objective, rules, locations

    def solve(self):
        c, rows, where = self.lp()
        value, x, z = solve_max(c, rows)
        check(all(t >= 0 for t in (*x, *z)), "LP signs")
        check(
            all(sum(x[i] * p for i, p in y.items()) <= b for y, b in rows),
            "LP feasibility",
        )
        price = {k: y for k, y in zip(where, z, strict=True) if k is not None}
        check(
            len(price) == len(self.edges) * self.q + len(self.children[0]),
            "price dimensions",
        )
        ratio = sum(price[0, v, self.q] for v in self.children[0])
        check(ratio >= 1, "root potential")
        costs = []
        for u, v in self.edges:
            r = price[u, v, self.q] / ratio if not u else F()
            costs.append([r] + [price[u, v, j] for j in range(self.q)])
        stock = [[x[self.cols[u, s]] for s in self.bundles] for u in range(self.n)]
        answer = {
            "value": str(value),
            "bundles": self.bundles,
            "stock": stock,
            "prices": costs,
        }
        self.verify(answer)
        return answer

    def verify(self, answer):
        # This check reads no simplex basis or multipliers. There is
        # one stock for each bundle, one price for each exiting edge.
        value = F(answer["value"])
        check(value >= 0 and answer["bundles"] == self.bundles, "reported price")
        stock = [list(map(F, x)) for x in answer["stock"]]
        check(
            len(stock) == self.n
            and all(len(x) == len(self.bundles) and min(x) >= 0 for x in stock),
            "stock domain",
        )
        rate = [list(map(F, x)) for x in answer["prices"]]
        check(
            len(rate) == len(self.edges)
            and all(len(x) == self.q + 1 and min(x) >= 0 for x in rate),
            "edge prices",
        )
        check(sum(x[0] for x in rate) == 1, "root normalization")
        cap = F()
        total = F()
        outgoing = [[] for _ in self.nodes]
        for (u, v), row in zip(self.edges, rate, strict=True):
            check(not u or not row[0], "only root potentials")
            outgoing[u].append((v, row))
            supply = self.supply(u, v)
            total += sum(x * y for x, y in zip(row[1:], supply))
            amount = sum(supply)
            gain = F()
            for k, s in enumerate(self.bundles):
                y = stock[u][k] - (stock[v][k] if v >= 0 else 0)
                check(y >= 0, "containment")
                gain += (s.bit_count() - 1) * y
                for j in range(self.q):
                    if s >> j & 1:
                        supply[j] -= y
            check(min(supply) >= 0 and amount >= gain, "per-color supply")
            cap = max(cap, (amount - gain) / self.count(u, v))
            check(u or gain >= value, "payment at every root branch")
        check(total == value, "cost of upper witness")
        # Check the upper witness on all ideals by minimum boundary cost.
        for s in range(1 << self.q):
            best = [F()] * self.n
            for u in reversed(range(self.n)):
                for v, r in outgoing[u]:
                    at = (1 - s.bit_count()) * r[0] + sum(
                        r[j + 1] for j in range(self.q) if s >> j & 1
                    )
                    best[u] += min(at, best[v]) if v >= 0 else at
            check(best[0] >= 0, "nonnegative modular witness")
        check(cap <= max(map(sum, self.weights)), "budget bound")
        return cap

    def report(self, answer):
        needed = self.verify(answer)
        c = F(answer["value"])
        cells = self.size[0] * self.q
        print("Tree", self.radices, "digit", self.q, "observations", cells)
        print(
            "Non-singleton bundles",
            len(self.bundles),
            "total LP variables",
            1 + len(self.cols),
        )
        print("Budget", self.budget, "sufficient for this witness", needed)
        if self.budget >= needed or not c:
            print("Exact price", c, "mean", c / cells)
        else:
            # Scale the first and second passes together. Monotonicity
            # in the marked weights gives the lower end.
            lower = c * self.budget / needed
            if not self.budget:
                print("Exact price", 0, "mean", 0)
            else:
                print("Price interval", lower, c)
        print("Upper witness and every boundary cut checked")


def load(path):
    data = json.loads(path.read_text(encoding="utf8"))
    return Tree(data["radices"], data["weights"], data.get("budget"))


def samples():
    from path_prices import path_value
    from trit_pruning import raw_prices
    from weighted_twelve import DATA, optimal

    n = 0
    # Compare all nontrivial ray representatives of the twelve-cell law.
    for w, *_ in json.loads(DATA.read_text())["lower"]:
        x = [w[3 * j : 3 * j + 3] for j in range(4)]
        tree = Tree([2, 2], x)
        z = tree.solve()
        check(F(z["value"]) == w[-1] == optimal(w[:12])[0], "twelve cells")
        n += 1
    check(n == 119, "number of weights")
    print("Twelve-cell representatives", n)
    rng = Random(1269)
    count = 0
    for d in range(1, 5):
        for _ in range(12):
            first = [
                [F(rng.randrange(10), 7) for _ in range(2)] for _ in range(1 << (d - 1))
            ]
            second = [
                [F(rng.randrange(10), 7) for _ in range(2)] for _ in range(1 << (d - 1))
            ]
            w = [
                row
                for s, t in zip(first, second)
                for row in ([*s, F()], [t[0], F(), t[1]])
            ]
            best = min(path_value(side)[2] for side in (first, second))
            tree = Tree([2] * d, w)
            check(F(tree.solve()["value"]) == best, "two columns per arm")
            count += 1
    print("Path comparisons at depths 1 to 4", count)
    total = 0
    for r, q in (
        ([2], 4),
        ([3], 3),
        ([3, 2], 3),
        ([2, 2, 2], 3),
        ([2, 2], 4),
        ([2], 5),
        ([2, 2, 2, 2], 3),
    ):
        for k in range(8):
            w = [[rng.randrange(k + 2) for j in range(q)] for i in range(prod(r))]
            tree = Tree(r, w)
            cert = tree.solve()
            if q == 3 and r[0] == 2:
                a, p, _, dist, _ = raw_prices(w)
                check(max(a, p) <= F(cert["value"]) <= dist, "pruning interval")
            total += 1
    print("Additional two-sided certificates", total)
    folder = Path(__file__).resolve().parent.parent / "examples"
    tree = load(folder / "tree-twenty-four.json")
    record = tree.solve()
    checked = folder / "tree-twenty-four-proof.json"
    tree.verify(json.loads(checked.read_text()))
    check(
        F(record["value"]) == F(5, 2) and raw_prices(tree.weights)[3] == 3,
        "fractional example",
    )
    tree.report(record)
    for field in ["stock", "value", "prices"]:
        bad = json.loads(json.dumps(record, default=str))
        if field == "value":
            bad[field] = "3"
        elif field == "stock":
            bad[field][0] = [0] * 4
        else:
            bad[field][0][0] = 0
        try:
            tree.verify(bad)
        except ArithmeticError:
            continue
        raise ArithmeticError("changed certificate accepted")
    print("PASS tree and digit prices, both certificates and rejection controls")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", type=Path)
    modes.add_argument("--check", type=Path)
    args = parser.parse_args()
    if not args.file:
        if args.write or args.check:
            parser.error("provide an input table")
        samples()
        return
    tree = load(args.file)
    if args.check:
        certificate = json.loads(args.check.read_text())
    else:
        certificate = tree.solve()
    tree.report(certificate)
    if args.write:
        with args.write.open("x", encoding="utf8") as fp:
            json.dump(certificate, fp, default=str, indent=1)
            fp.write("\n")


if __name__ == "__main__":
    main()
