"""Evaluate the block price in RECTANGLE_PRICES.md or check both sorting passes."""

import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm, prod
from pathlib import Path
from random import Random

from prefix_closure import change, check

BASE = Path(__file__).resolve().parents[1]


def parse(spec):
    sizes = spec["shape"]
    check(
        len(sizes) >= 2 and all(type(n) is int and n >= 2 for n in sizes),
        "alphabet sizes",
    )
    k = len(sizes)
    budget = F(str(spec["budget"]))
    check(budget > 0 and spec["blocks"], "nonempty test")
    alph = [set(range(n)) for n in sizes]
    rows = []
    for record in spec["blocks"]:
        p = tuple(record["peak"])
        check(len(p) == k and all(type(x) is int for x in p), "peak")
        used = [set() for _ in p]
        parts = []
        for weight, *sides in record["pieces"]:
            v = F(str(weight))
            check(v > 0 and len(sides) == k, "rectangle width")
            for j, S in enumerate(sides):
                check(
                    all(type(i) is int for i in S)
                    and p[j] in S
                    and len(set(S)) == len(S)
                    and set(S) <= alph[j],
                    "disjoint alphabets and common peak",
                )
                used[j].update(S)
            parts.append((v, tuple(tuple(sorted(s)) for s in sides)))
        check(parts and sum(w for w, t in parts) <= budget, "clipped peak")
        rows.append((p, tuple(tuple(sorted(s)) for s in used), parts))
        for i, s in enumerate(used):
            alph[i] -= s
    return sizes, budget, rows, alph


def price(spec, show=False):
    sizes, budget, rows, _ = parse(spec)
    n = len(sizes)
    terms = []
    for _, _, parts in rows:
        u = [F()] * (n + 1)
        for w, p in parts:
            a = [len(s) - 1 for s in p]
            u[0] += w * prod(a)
            for j in range(n):
                u[j + 1] += w * prod(a[:j] + a[j + 1 :])
        terms.append(u)
    b = sum(v[0] for v in terms)
    extra = [sum(z) - max(z) for z in list(zip(*terms))[1:]]
    last = [b + z for z in extra]
    value = b + sum(extra)
    if show:
        print("Grid", *sizes, "budget", budget)
        print("Inside each block", b, "extra by axis", *extra)
        print("Sequential totals by last axis", *last)
        print("Sharp total", value, "mean", value / prod(sizes))
    return value, last, terms


def sequential(w, order):
    for i in order:
        cells = defaultdict(list)
        for u, v in w.items():
            cells[change(u, i, -1)].append(v)
        w = {q: sum(s) - max(s) for q, s in cells.items()}
    return sum(w.values())


def cells(tile):
    return [tuple(1 << i for i in t) for t in product(*tile)]


def merge(p, q, j):
    check(change(p, j, 0) == change(q, j, 0), "common fibre")
    return change(p, j, p[j] & q[j]), change(q, j, p[j] | q[j])


def sort(items, j, record):
    queue = defaultdict(list)
    for p in items:
        f = queue[change(p, j, 0)]
        for i, q in enumerate(f):
            if p[j] & q[j] not in (p[j], q[j]):
                record.append((p, q, j))
            p, f[i] = merge(p, q, j)
        f.append(p)
    return [p for row in queue.values() for p in row]


def ordered(items, record):
    for j in range(len(items[0])):
        items = sort(items, j, record)
    return items


def singletons(cur, n):
    rest = Counter({p: m for p, m in cur.items() if sum(bool(x) for x in p) != 1})
    for j in range(n):
        states = [p for p in cur.elements() if p[j] and sum(bool(x) for x in p) == 1]
        rest.update(sort(states, j, []))
    return rest


def replay(spec):
    sizes, budget, rows, rest = parse(spec)
    c, last, _ = price(spec)
    n = len(sizes)
    den = lcm(
        budget.denominator, *(w.denominator for p, u, sub in rows for w, _ in sub)
    )
    copies = int(den * budget)
    check(copies * prod(sizes) <= 7000, "small replay size")
    full = list(product(*(range(j) for j in sizes)))
    marked = Counter()
    moved = Counter()
    blocks = {u: v for _, u, v in rows}
    slices = [
        [u[j] for _, u, _ in rows] + [(x,) for x in sorted(rest[j])] for j in range(n)
    ]
    second = []
    assembled = []
    for tile in product(*slices):
        slots = copies
        for w, part in blocks.get(tile, []):
            count = int(w * den)
            slots -= count
            bits = []
            for s, t in zip(tile, part):
                complement = tuple(x for x in s if x not in t)
                bits.append([t] + ([complement] if complement else []))
            for _ in range(count):
                marked.update(product(*part))
                later = []
                for t in product(*bits):
                    if t == part:
                        first = ordered(cells(t), [])
                        moved.update(first)
                        later += first
                    else:
                        later += ordered(cells(t), second)
                assembled += ordered(later, second)
        for _ in range(slots):
            assembled += ordered(cells(tile), second)
    check(
        all(
            sequential(marked, order) == last[order[-1]] * den
            for order in permutations(range(n))
        ),
        "sequential formula",
    )
    bound = Counter(ordered(assembled, second))
    got = singletons(moved, n)
    check(got[(0,) * n] == den * c, "first pass")
    for x in full:
        got[tuple(1 << i for i in x)] += copies - marked[x]
    for p, q, j in second:
        if sum(bool(x) for x in p) < 2:
            continue
        check(got[p] > 0 and got[q] > 0, "missing reserved pair")
        got.subtract((p, q))
        got.update(merge(p, q, j))
    complete = Counter(product(*([[0] * (m - 1) + [(1 << m) - 1] for m in sizes])))
    target = Counter({t: copies * v for t, v in complete.items()})
    check(bound == target and singletons(got, n) == target, "complete product")
    return marked


def witness(spec, marked, rng):
    sizes, budget, rows, _ = parse(spec)
    c, _, terms = price(spec)
    k = len(sizes)
    den = lcm(
        budget.denominator, *(w.denominator for p, u, sub in rows for w, _ in sub)
    )
    peak = [max(range(len(rows)), key=lambda i, j=j: terms[i][j + 1]) for j in range(k)]
    sat = {x for x, v in marked.items() if v == budget * den and rng.getrandbits(1)}
    laws = {}
    for X in product(*(range(1 << n) for n in sizes)):
        parts = []
        h = 1
        q = 0
        for n, (p, u, z) in enumerate(rows):
            sel = [j for j, x in enumerate(p) if X[j] >> x & 1]
            current = int(not sel or (len(sel) == 1 and peak[sel[0]] != n))
            h += current - 1
            support = [
                tuple(x for x in side if X[j] >> x & 1) for j, side in enumerate(u)
            ]
            if current and any(t in sat for t in product(*support)):
                q += 1
            parts.append(list(map(len, support)))
        cross = sum(
            s[i] * t[j]
            for i, j in combinations(range(k), 2)
            for a, s in enumerate(parts)
            for b, t in enumerate(parts)
            if a != b
        )
        h += 2 * len(rows) * cross
        check(0 <= q <= h, "witness ordering")
        if all(x in (0, (1 << b) - 1) for x, b in zip(X, sizes)):
            check(not q, "chain costs")
        laws[X] = (h, q)
    check(laws[(0,) * k] == (1, 0), "normalization")
    for X, (h, q) in laws.items():
        for j, r in enumerate(sizes):
            for a, b in combinations(
                [1 << i for i in range(r) if not X[j] >> i & 1], 2
            ):
                u = change(X, j, X[j] | a)
                v = change(X, j, X[j] | b)
                y = change(X, j, X[j] | a | b)
                check(h + laws[y][0] == laws[u][0] + laws[v][0], "separate modularity")
                check(q + laws[y][1] <= laws[u][1] + laws[v][1], "selective saturation")
    price_paid = F()
    for x, w in marked.items():
        h, q = laws[tuple(1 << i for i in x)]
        raw = F(w, den) + int(x in sat)
        price_paid += (h - q) * raw + budget * q
    check(price_paid == c, "attaining price")
    return len(laws)


def sharp(k):
    blocks = []
    start = [0] * k
    for j in range(k):
        for _ in range(2):
            p = start.copy()
            for a in range(k):
                start[a] += 2 - (a == j)
            tile = [list(range(i, h)) for i, h in zip(p, start)]
            blocks.append({"peak": p, "pieces": [[1, *tile]]})
    return {"shape": start, "budget": 1, "blocks": blocks}


def test():
    rng = Random(8217)
    total = 0
    for k in range(2, 9):
        c, s, _ = price(sharp(k))
        check(c == k and s == [1] * k, "sharp factor")
    print("Sharp factors", *range(2, 9))
    example = json.loads((BASE / "examples" / "rectangles.json").read_text())
    price(example, True)
    total += witness(example, replay(example), rng)
    iterations = 0
    for n in (2, 3, 4):
        for _ in range(36):
            blocks = rng.choice([1, 2])
            sizes = [rng.randint(max(2, blocks), 4 if n == 2 else 3) for _ in range(n)]
            a = rng.randint(1, 4)
            sets = []
            for size in sizes:
                left = list(range(size))
                rng.shuffle(left)
                if blocks == 1:
                    sets.append([left])
                else:
                    i = rng.randint(1, size - 1)
                    sets.append([left[:i], left[i:]])
            classes = []
            for sides in zip(*sets):
                marks = [v[0] for v in sides]
                parts = []
                for _ in range(rng.randint(1, a)):
                    part = [
                        [u[0]] + [i for i in u[1:] if rng.getrandbits(1)] for u in sides
                    ]
                    parts.append([F(1, 2), *part])
                classes.append({"peak": marks, "pieces": parts})
            model = {"shape": sizes, "budget": F(a, 2), "blocks": classes}
            occ = replay(model)
            total += witness(model, occ, rng)
            iterations += 1
    print("Rational arrays", iterations, "ideal states", total)
    print("PASS disjoint rectangles, two sorting passes and sharp witnesses")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path)
    opts = cli.parse_args()
    if opts.input:
        price(json.loads(opts.input.read_text(encoding="utf-8")), True)
    else:
        test()
