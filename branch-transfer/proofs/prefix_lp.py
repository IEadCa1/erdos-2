"""Exact separation or construction for joint low-digit agreement data.

Run without arguments to test the small cases, or supply JSON with fields
"words", "alphabets", "agreement". Each row contains probabilities as
integers or strings in lexicographic order of pairs. Digits are low first.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
from random import Random
from control_lp import solve_max
from triple_tree import violation, ensure


@dataclass(frozen=True)
class Law:
    atoms: tuple  # pairs (probability, integer residues)


@dataclass(frozen=True)
class Separator:
    constant: F
    weights: tuple  # constant + sum weights[t][i] * A[t][i] >= 0

    def value(self, rows):
        return self.constant + sum(a * b for x, y in zip(rows, self.weights) for a, b in zip(x, y))


@lru_cache(None)
def parts(n, k):
    """Canonical restricted-growth strings for at most k child blocks."""
    if n == 0:
        return ((),)
    return tuple(p + (i,) for p in parts(n - 1, k) for i in range(min(k, max(p, default=-1) + 2)))


@lru_cache(None)
def refine(pi, k):
    groups = [[j for j, a in enumerate(pi) if a == h] for h in range(max(pi) + 1)]
    result = []
    for split in product(*(parts(len(g), k) for g in groups)):
        p = [None] * len(pi)
        for i, (g, v) in enumerate(zip(groups, split)):
            for j, s in zip(g, v):
                p[j] = (i, s)
        labels = {}
        result.append(tuple(labels.setdefault(v, len(labels)) for v in p))
    return tuple(result)


def parse(n, caps, data):
    if type(n) is not int or n < 2 or not caps or any(type(k) is not int or k < 2 for k in caps):
        raise ValueError("words or alphabets")
    count = n * (n - 1) // 2
    if len(data) != len(caps) or any(len(row) != count for row in data):
        raise ValueError("one agreement probability for each pair and level")
    if any(type(x) not in (int, str, F) for row in data for x in row):
        raise ValueError('use strings such as "1/3" for non-integer entries')
    rows = tuple(tuple(map(F, row)) for row in data)
    if not all(0 <= x <= 1 for row in rows for x in row):
        raise ValueError("agreement probabilities must lie in [0,1]")
    return rows


def evaluate(n, caps, atoms):
    r = 1
    rows = []
    for k in caps:
        r *= k
        row = tuple(
            sum((w for w, v in atoms if (v[i] - v[j]) % r == 0), F(0))
            for i, j in combinations(range(n), 2)
        )
        rows.append(row)
    ensure(
        all(w > 0 and len(v) == n and all(type(x) is int and 0 <= x < r for x in v) for w, v in atoms)
        and sum(w for w, v in atoms) == 1,
        "invalid word mixture",
    )
    return tuple(rows)


def minimum(n, caps, cut):
    """Price the inequality on all paths, independently of simplex duals."""
    edges = list(combinations(range(n), 2))
    now = {(0,) * n: cut.constant}
    for k, w in zip(caps, cut.weights):
        nxt = {}
        for pi, x in now.items():
            for child in refine(pi, k):
                y = x + sum(a for a, (i, j) in zip(w, edges) if child[i] == child[j])
                if child not in nxt or y < nxt[child]:
                    nxt[child] = y
        now = nxt
    return min(now.values())


def verify(n, caps, data, answer):
    rows = parse(n, caps, data)
    if isinstance(answer, Law):
        ensure(evaluate(n, caps, answer.atoms) == rows, "wrong agreement probabilities")
    else:
        ensure(
            isinstance(answer, Separator)
            and len(answer.weights) == len(rows)
            and all(len(x) == len(y) for x, y in zip(answer.weights, rows)),
            "cut size",
        )
        ensure(minimum(n, caps, answer) >= 0 and answer.value(rows) < 0, "not a separator")


def separate(n, caps, data):
    rows = parse(n, caps, data)
    edges = list(combinations(range(n), 2))
    cols = []
    source = (0,) * n
    current = [source]
    links = {}
    laws = []
    flow = []
    for t, k in enumerate(caps):
        before = links
        links = {}
        marg = [[{}, {}] for _ in edges]
        record = {}
        for pi in current:
            here = []
            for child in refine(pi, k):
                j = len(cols)
                here.append(j)
                cols.append(int(t == 0))
                links.setdefault(child, []).append(j)
                for r, (a, b) in enumerate(edges):
                    marg[r][int(child[a] == child[b])][j] = 1
                record.setdefault(pi, []).append((j, child))
            if t:
                cons = {e: 1 for e in before[pi]}
                cons.update({e: -1 for e in here})
                flow.extend([(cons, 0), ({j: -x for j, x in cons.items()}, 0)])
        for (no, yes), value in zip(marg, rows[t]):
            laws.extend([(no, 1 - value), (yes, value)])
        current = list(links)
        if not t:
            start = ({j: 1 for j in range(len(cols))}, 1)
        if t == 0:
            graph = []
        graph.append(record)
    opt, x, y = solve_max(cols, [start] + laws + flow)
    if opt < 1:
        neg = y[1 : 1 + len(laws) : 2]
        pos = y[2 : 1 + len(laws) : 2]
        prices = [b - a for a, b in zip(neg, pos)]
        r = len(edges)
        answer = Separator(
            y[0] + sum(neg) - 1, tuple(tuple(prices[j : j + r]) for j in range(0, len(prices), r))
        )
        ensure(answer.value(rows) == opt - 1, "dual value")
    else:
        ensure(opt == 1, "source bound")
        residual = list(x)
        total = F(0)
        atoms = []
        while total < 1:
            v = [0] * n
            radix = 1
            pi = source
            path = []
            for k, record in zip(caps, graph):
                j, child = next((j, s) for j, s in record[pi] if residual[j] > 0)
                path.append(j)
                digits = {}
                for i, (g, h) in enumerate(zip(pi, child)):
                    group = digits.setdefault(g, {})
                    digit = group.setdefault(h, len(group))
                    ensure(digit < k, "excess children")
                    v[i] += digit * radix
                radix *= k
                pi = child
            cost = min(residual[e] for e in path)
            atoms.append((cost, tuple(v)))
            total += cost
            for e in path:
                residual[e] -= cost
        answer = Law(tuple(atoms))
    verify(n, caps, rows, answer)
    return answer


def tests():
    x = ((F(1, 2), F(1, 2), 1, 1, F(1, 2), F(1, 2)), (F(1, 2), 0, F(1, 2), F(1, 2), 0, 0))
    four = separate(4, (2, 2), x)
    ensure(isinstance(four, Separator), "four words")
    print(
        "Four-word certificate on all tuples", minimum(4, (2, 2), four), "on the example", four.value(x)
    )
    rng = Random(58117)
    checks = 0
    for caps, ntrials in [((2, 2, 2), 20), ((2, 3, 2), 20), ((3, 3), 20)]:
        for _ in range(ntrials):
            triples = [
                tuple(sorted((F(rng.randrange(9), 8) for _ in caps), reverse=True)) for _ in range(3)
            ]
            rows = tuple(zip(*triples))
            ans = separate(3, caps, rows)
            ensure(isinstance(ans, Law) == (violation(caps, rows) is None), "three-word theorem")
            checks += 1
    for n, caps in [(4, (2, 2)), (4, (3, 2, 2)), (5, (2, 2))]:
        for _ in range(3):
            atoms = tuple((F(1, 10), tuple(rng.randrange(4) for j in range(n))) for _ in range(10))
            data = evaluate(n, caps, atoms)
            ensure(isinstance(separate(n, caps, data), Law), "reconstruction")
            checks += 1
    print("Other rational path checks", checks)
    print("PASS exact separation and joint laws")


def run(file):
    inp = json.loads(Path(file).read_text(encoding="utf-8"))
    n = inp["words"]
    caps = inp["alphabets"]
    data = parse(n, caps, inp["agreement"])
    result = separate(n, caps, data)
    if isinstance(result, Law):
        obj = {"feasible": True, "atoms": [(str(w), v) for w, v in result.atoms]}
    else:
        obj = {
            "feasible": False,
            "constant": str(result.constant),
            "weights": [[str(v) for v in row] for row in result.weights],
            "minimum_on_words": str(minimum(n, caps, result)),
            "value_on_input": str(result.value(data)),
        }
    print(json.dumps(obj, indent=2))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?")
    args = parser.parse_args()
    if args.file:
        run(args.file)
    else:
        tests()
