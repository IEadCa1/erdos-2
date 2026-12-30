"""A rational one-entry repair for signed Ramanujan contrasts.

No optimizer is used. The row indices are zero based. The first n-d signs
are positive. An entry consists of two different rows and one divisor
greater than one. For the proof and conventions see DIVISOR_REPAIR.md.
"""

import json
from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, perm
from random import Random

from alphabet_ray import threshold
from contrast_space import check, contrast, degree, divisors


def low(q, n, d, j):
    """Smallest sum of squares with j negatives on the larger cells."""
    r = (n - 2 * d) % q

    def sq(v, m):
        u, f = divmod(v, m)
        return u * u * m + (2 * u + 1) * f

    return sq(j, r) + sq(d - j, q - r)


def complete(q, n, d, high, fixed):
    """Complete a tuple with prescribed leading occurrences of each sign."""
    h, r = divmod(n - 2 * d, q)
    a = n - d
    used = [sum(b == 1 for b, x in fixed), sum(b == -1 for b, x in fixed)]
    check(used[0] <= a and used[1] <= d, "enough named rows")
    # high specifies the cells one above h on the undistinguished part.
    signed = [h + int(z in high) for z in range(q)]
    neg = [0] * (d - used[1])
    signed[0] += len(neg)
    pos = [z for z, count in enumerate(signed) for _ in range(count)]
    u = tuple([z for b, z in fixed if b == 1] + pos)
    v = tuple([z for b, z in fixed if b == -1] + neg)
    check(len(u) == a and len(v) == d, "completion size")
    counts = Counter(u)
    counts.subtract(v)
    check(
        sorted(counts[j] for j in range(q)) == [h] * (q - r) + [h + 1] * r,
        "balanced corner",
    )
    return u, v


def templates(q, n, d):
    r = (n - 2 * d) % q
    out = {}
    for x, y in product(range(2), repeat=2):
        for k in (1, -1):
            if k < 0 and d < 2:
                continue
            # Cancel two opposite signs. The third sign chooses 0 or 1.
            high = set(range(2, r + 1)) if k > 0 else set(range(r + 1))
            out[("move", k, x, y)] = complete(q, n, d, high, [(1, x), (-1, x), (k, y)])
        for u, v in ((1, 1), (1, -1), (-1, -1)):
            if u == v == -1 and d < 2:
                continue
            hi = set(range(4, r + 2))
            if u < 0:
                hi.update((0, 1))
            if v < 0:
                hi.update((2, 3))
            out[("pair", u, v, x, y)] = complete(q, n, d, hi, [(u, x), (v, y + 2)])
    return out


def moments(q, n, d, word):
    u, v = word
    c, e = Counter(u), Counter(v)
    h = (n - 2 * d) // q
    return (sum(e[i] for i in e if c[i] - e[i] > h), sum(x * x for x in e.values()))


def package(q, n, d):
    """Embed all the small trades in an exchangeable law at the exact endpoint."""
    a = n - d
    h, r = divmod(a - d, q)
    check(
        q >= 4 and 1 <= d < a and 2 <= r <= q - 2 and 2 * a > q, "interior signed case"
    )
    lam = threshold(n, d, q)
    alpha = (1 - (q - 1) * lam) / q
    t = F(d * r * (n - q + r), q * n)
    s = d + d * (d - 1) * alpha
    hist = templates(q, n, d)
    m = len(hist)
    u, v = zip(*(moments(q, n, d, row) for row in hist.values()))
    u = F(sum(u), m)
    v = F(sum(v), m)
    diag = [(t, u), (d - t, d - u), (d * d - s, d * d - v)]
    for j in range(d):
        x = low(q, n, d, j)
        slope = low(q, n, d, j + 1) - x
        diag.append((s - x - slope * (t - j), v - x - slope * (u - j)))
    check(all(x >= 0 and y >= 0 for x, y in diag), "convex moment data")
    eta = min([F(1, 2)] + [x / y for x, y in diag if y > 0])
    check(F(1, 16 * q * n**4) <= eta <= F(1, 2), "planted probability")
    t = (t - eta * u) / (1 - eta)
    s = (s - eta * v) / (1 - eta)
    check(0 <= t <= d, "mean on the larger cells")
    j = t // 1
    z = t - j
    y = j + int(z > 0)
    floor = (1 - z) * low(q, n, d, j) + z * low(q, n, d, y)
    check(floor <= s <= d * d, "square moment")
    f = (s - floor) / (d * d - floor) if floor < d * d else F()
    rules = []
    for k, peak, wt in (
        (j, False, (1 - z) * (1 - f)),
        (y, False, z * (1 - f)),
        (0, True, f * (1 - t / d)),
        (d, True, f * t / d),
    ):
        if not wt:
            continue

        def group(count, slots):
            if peak:
                return [count] + [0] * (slots - 1)
            b, c = divmod(count, slots)
            return [b + 1] * c + [b] * (slots - c)

        e = group(k, r) + group(d - k, q - r)
        c = [v + h + int(i < r) for i, v in enumerate(e)]
        word = tuple(
            tuple(j for j, x in enumerate(row) for _ in range(x)) for row in (c, e)
        )
        rules.append(((1 - eta) * wt, word))
    weights = [*rules, *[(eta / m, w) for w in hist.values()]]
    actual = [F(), F(), F()]
    for p, (x, y) in weights:
        c, b = Counter(x), Counter(y)
        actual[0] += p * sum(t * (t - 1) for t in c.values())
        actual[1] += p * sum(t * (t - 1) for t in b.values())
        actual[2] += p * sum(t * b[k] for k, t in c.items())
    check(
        sum(t for t, w in weights) == 1
        and actual
        == [a * (a - 1) * alpha, d * (d - 1) * alpha, a * d * (F(2, q) - alpha)],
        "full endpoint",
    )
    # This is at least the simple uniform gain in the theorem.
    paths = comb(n, 2)
    eps = eta / (m * n**3 * (8 * (paths - 1) + 4 * q * paths))
    check(eps >= F(1, 1024 * q * q * n**9), "perturbation size")
    return hist, rules, eta, lam, eps


def routes(n, d, pair):
    """Move one signed quantity from every other pair to the root."""
    signs = [1] * (n - d) + [-1] * d
    root = tuple(sorted(pair))
    check(0 <= root[0] < root[1] < n, "different row indices")
    todo = deque([root])
    parent = {root: None}
    depth = {root: 0}
    # For each shared row and each possible new sign, scan once only.
    seen = set()
    while todo:
        u, v = key = todo.popleft()
        for k, b in ((u, v), (v, u)):
            if (k, signs[b]) in seen:
                continue
            seen.add((k, signs[b]))
            for i, x in enumerate(signs):
                child = tuple(sorted((k, i)))
                if i == k or x == signs[b] or child in parent:
                    continue
                parent[child] = key
                depth[child] = depth[key] + 1
                todo.append(child)
    check(
        len(parent) == comb(n, 2) and max(depth.values()) <= 4,
        "connected in four steps",
    )
    count = Counter({key: 1 for key in parent})
    changes = Counter()
    steps = []
    for key, w in reversed(parent.items()):
        if w is None:
            continue
        k = next(iter(set(key).intersection(w)))
        i, j = sorted(set(key) ^ set(w))
        check(signs[i] == 1 and signs[j] == -1, "cancel opposite signs")
        scale = -signs[key[0]] * signs[key[1]] * count[key]
        for a in (key, w):
            changes[a] += scale * signs[a[0]] * signs[a[1]]
        steps.append((i, j, k, scale))
        count[w] += count[key]
    check(
        all(changes[e] == (-1 if e != root else len(parent) - 1) for e in parent),
        "flow conservation",
    )
    return steps


def plan(q, n, d, i, j, s):
    template, rules, eta, lam, eps = package(q, n, d)
    i, j = sorted((i, j))
    check(s > 1 and s in divisors(q), "deleted contrast")
    b = [1] * (n - d) + [-1] * d
    moves = routes(n, d, (i, j))
    u = (q - 1) * eps / q
    terms = {k: [] for k in template}
    for p, w, k, c in moves:
        ids = (p, k, w) if b[k] > 0 else (p, w, k)
        for x, y in product(range(2), repeat=2):
            terms["move", b[k], x, y].append((ids, c * u * (1 if x == y else -1) / 2))
    count = comb(n, 2)
    for x, y in product(range(2), repeat=2):
        # Multiply this coefficient by the kernel evaluated at pi(0), pi(2).
        terms["pair", b[i], b[j], x, y].append(
            ((i, j), F((q - 3) * b[i] * b[j] * (1 if x == y else -1), q) * count * eps)
        )
    records = {}
    total = F()
    for key, block in terms.items():
        signs = [1, -1, key[1]] if key[0] == "move" else list(key[1:3])
        plus = sum(x > 0 for x in signs)
        num = perm(n - d, plus) * perm(d, len(signs) - plus)
        multiplier = F(len(terms) * num, 1) / eta
        table = {ids: c * multiplier for ids, c in block}
        check(len(table) == len(block), "distinct named instances")
        bound = 1 if key[0] == "move" else q
        total += sum(abs(x) * bound for x in table.values())
        records[key] = plus, len(signs) - plus, table
    check(total <= 1, "nonnegative mixture after every corner modification")
    return template, rules, eta, lam, eps, records


def event(p, rng):
    check(0 <= p <= 1, "probability")
    return rng.randrange(p.denominator) < p.numerator


def sample(q, n, d, i, j, s, num, seed):
    """Exact rational decisions with a reproducible source of random bits."""
    template, rules, eta, lam, eps, records = plan(q, n, d, i, j, s)
    rng = Random(seed)
    keys = list(template)
    out = []
    a = n - d
    while len(out) < num:
        mask = list(range(q))
        rng.shuffle(mask)
        pos = list(range(a))
        neg = list(range(a, n))
        rng.shuffle(pos)
        rng.shuffle(neg)
        density = F(1)
        if event(eta, rng):
            key = rng.choice(keys)
            word = template[key]
            h, k, table = records[key]
            t = table.get(tuple(pos[:h] + neg[:k]), F())
            if key[0] == "pair":
                t *= 1 + F((q - 1) * contrast(s, mask[0] - mask[2]), degree(s))
            density += t
        else:
            rest = 1 - eta
            for w, word in rules:
                if event(w / rest, rng):
                    break
                rest -= w
            else:
                raise ArithmeticError("residual law exhausted")
        if event(density / 2, rng):
            y = [0] * n
            for r, x in zip(pos + neg, word[0] + word[1]):
                y[r] = mask[x]
            out.append(y)
    return {
        "modulus": q,
        "rows": n,
        "minus": d,
        "deleted": [i, j, s],
        "endpoint": str(lam),
        "lambda": str(lam + eps),
        "samples": out,
    }


def tests():
    cases = 0
    for q in range(4, 42):
        for n in range(4, 38):
            for d in range(1, n // 2):
                if not (2 <= (n - 2 * d) % q <= q - 2 and 2 * (n - d) > q):
                    continue
                package(q, n, d)
                cases += 1
    print("Rational planted laws", cases)
    kinds = 0
    for q, n, d in (
        (4, 4, 1),
        (4, 8, 3),
        (6, 6, 2),
        (8, 9, 2),
        (9, 10, 3),
        (12, 11, 2),
        (30, 24, 6),
    ):
        a = n - d
        for (i, j), s in product(
            [(0, 1), (0, n - 1)] + ([(a, n - 1)] if d >= 2 else []), divisors(q)[1:]
        ):
            plan(q, n, d, i, j, s)
            kinds += 1
    print("Named sign and contrast cases", kinds)
    # Check the signed density by enumeration for the first full instance.
    from itertools import permutations

    q, n, d = 4, 4, 1
    for i, j in ((0, 1), (0, 3)):
        for e in (2, 4):
            hist, rules, eta, lam, eps, records = plan(q, n, d, i, j, e)
            wt = Counter()
            for key, (u, v) in hist.items():
                h, k, D = records[key]
                for permute in permutations(range(4)):
                    for row in permutations(range(3)):
                        f = D.get(row[:h] + (3,) * k, F())
                        if key[0] == "pair":
                            f *= 1 + F(
                                3 * contrast(e, permute[0] - permute[2]), degree(e)
                            )
                        check(0 <= 1 + f <= 2, "density range")
                        y = [0] * 4
                        for r, z in zip((*row, 3), u + v):
                            y[r] = permute[z]
                        wt[tuple(y)] += eta * (1 + f) / (len(hist) * 24 * 6)
            for p, (u, v) in rules:
                for permute in permutations(range(4)):
                    for row in permutations(range(3)):
                        y = [0] * 4
                        for r, z in zip((*row, 3), u + v):
                            y[r] = permute[z]
                        wt[tuple(y)] += p / (24 * 6)
            check(
                min(wt.values()) >= 0 and sum(wt.values()) == 1,
                "exhaustive probability",
            )
            for (x, y), s in product(combinations(range(4), 2), (2, 4)):
                target = (1 if y == 3 else -1) * degree(s) * (lam + eps)
                actual = sum(w * contrast(s, z[x] - z[y]) for z, w in wt.items())
                if (x, y, s) == (i, j, e):
                    check(
                        abs(actual - target) == (q - 1) * comb(n, 2) * eps,
                        "missing correction",
                    )
                else:
                    check(actual == target, "repaired contrast")
    print("PASS mixed divisor repairs and explicit enumeration at four")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--modulus", type=int)
    ap.add_argument("--rows", type=int)
    ap.add_argument("--minus", type=int)
    ap.add_argument("--delete", type=int, nargs=3, metavar=("I", "J", "D"))
    ap.add_argument("--samples", type=int, default=5)
    ap.add_argument("--seed", type=int, default=900)
    args = ap.parse_args()
    if args.modulus:
        print(
            json.dumps(
                sample(
                    args.modulus,
                    args.rows,
                    args.minus,
                    *args.delete,
                    args.samples,
                    args.seed,
                )
            )
        )
    else:
        tests()
