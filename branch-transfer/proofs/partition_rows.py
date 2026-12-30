"""Compile and check separate sorts on arbitrary flat n by 3 alphabets.

One source table, with one occurrence of each cross incidence. Repeated
copies of this same input are allowed. Data letters are pairs of bit masks.
"""

import argparse
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from random import Random

from unfinished_sorts import DATA, Product, check, obstruction, verify, witness

PARTS = ((3, 4), (2, 5), (1, 6), (1, 2, 4), (7,))
RAW = (1, 2, 4)
FIVE = Path(__file__).with_name("five_parts.json")


def raw(n):
    return Counter((1 << k, j) for k in range(n) for j in RAW)


def goal(n):
    return Counter(product([0] * (n - 1) + [(1 << n) - 1], [0, 0, 7]))


def blank(n):
    return Counter({(0, 0): 2 * n, (0, 7): n}) if n else Counter()


def scale(k, bag):
    return Counter({key: k * v for key, v in bag.items()}) if k else Counter()


def labels(n, t):
    check(type(n) is int and n > 0, "row count")
    occ = [[] for _ in range(n)]
    cols = [0, 0, 0]
    check(sum(t.values()) == 3 * n and min(t.values()) > 0, "table size")
    for (x, y), q in t.items():
        check(
            all(type(i) is int for i in (x, y, q)) and 0 <= x < 1 << n and 0 <= y < 8,
            "letter",
        )
        for j in range(3):
            if y & (1 << j):
                cols[j] += q
        while x:
            k = x & -x
            occ[k.bit_length() - 1].extend([y] * q)
            x -= k
    check(cols == [n, n, n], "column counts")
    mask = Counter()
    for i, L in enumerate(occ):
        typ = tuple(sorted(j for j in L if j))
        check(len(L) == 3 and typ in PARTS, "row counts or cross incidence")
        mask[typ] += 1 << i
    return [mask[p] for p in PARTS if mask[p]]


def execute(t, a, b, q):
    x, y = a
    u, v = b
    check((x == u) ^ (y == v) and type(q) is int and q > 0, "one changing axis")
    f = (x & u, y & v)
    g = (x | u, y | v)
    check(f not in (a, b) and t[a] >= q and t[b] >= q, "improper move or deficit")
    t[a] -= q
    t[b] -= q
    t[f] += q
    t[g] += q
    return f, g


def chain(t, ax, fixed, steps):
    # Insert each occurrence into the current chain. Skip the empty ones.
    def key(x):
        return (fixed, x) if ax else (x, fixed)

    if ax:
        while True:
            for u, v in combinations(range(1, 8), 2):
                if u & v in (u, v):
                    continue
                a, b = key(u), key(v)
                q = min(t[a], t[b])
                if q:
                    execute(t, a, b, q)
                    steps.append((a, b, q))
                    break
            else:
                return
    todo = [
        p[ax]
        for p, q in t.items()
        if p[1 - ax] == fixed and p[ax] and q
        for _ in range(q)
    ]
    acc = []
    for u in todo:
        for i, w in enumerate(acc):
            if not u:
                break
            if u & w not in (u, w):
                a, b = key(u), key(w)
                execute(t, a, b, 1)
                steps.append((a, b, 1))
            acc[i], u = u | w, u & w
        if u:
            acc.append(u)


def canonical(table):
    t = table.copy()
    steps = []
    for y in range(8):
        chain(t, 0, y, steps)
    chain(t, 1, 0, steps)
    return +t, steps


def representative(d, types):
    return canonical(
        Counter(
            (1 << i, y) for i, B in enumerate(types) for y in B + (0,) * (3 - len(B))
        )
    )[0]


def compress(n, groups):
    # Produce one raw copy on the d super-rows and finish the empty rows.
    t = raw(n)
    steps = []
    for G in groups:
        for y in RAW:
            u = G & -G
            left = G - u
            while left:
                v = left & -left
                a, b = (u, y), (v, y)
                execute(t, a, b, 1)
                steps.append((a, b, 1))
                left -= v
                u += v
    chain(t, 1, 0, steps)
    return +t, steps


@lru_cache(maxsize=5)
def small(d):
    return Product(((d,), (3,)))


@lru_cache(maxsize=1)
def tables():
    return json.loads(DATA.read_text())


def reduced(t, d, ncopies):
    """All d symbols are distinct partition types. At most five survive."""
    P = small(d)
    row = bytes(sorted(P.pos[v] for v in t.elements()))

    def decode(steps, order):
        return [(P.letters[order[x]], P.letters[order[y]], q) for x, y, q in steps]

    ids = range(len(P.letters))
    if d == 5:
        z = json.loads(FIVE.read_text())
        check(row == bytes(sorted(z["terminal"])), "five types")
        # One reserve table starts and ends each three-copy loop.
        k, r = divmod(ncopies, 3)
        return k + 1, [(k, decode(z["loop"], ids)), (1, decode(z["tails"][r], ids))]
    pre = []
    while True:
        for i, j in combinations(range(len(row)), 2):
            a, b = row[i], row[j]
            if (a, b) in P.ops:
                u = list(row)
                u[i], u[j] = P.ops[a, b]
                row = bytes(sorted(u))
                pre.append((a, b, 1))
                break
        else:
            break
    out = [(ncopies, decode(pre, ids))]
    if row == P.goal:
        return 0, out
    check(d >= 3, "small table failed")
    certs = tables()[0 if d == 3 else 3]
    for z in certs:
        v = bytes(z["terminal"])
        for f in P.group:
            if bytes(sorted(v.translate(f))) == row:
                verify(P, v, z)
                ans = witness(P, z, ncopies)
                out.extend((k, decode(seq, f)) for k, seq in ans["instructions"])
                return ans["reserve"], out
    raise ValueError("unclassified compressed table")


def replay(start, schedule):
    t = start.copy()
    for repeats, seq in schedule:
        check(type(repeats) is int and repeats > 0, "repeat count")
        before = t.copy()
        for a, b, q in seq:
            execute(t, tuple(a), tuple(b), q)
        if repeats > 1:
            # Inventories before each instruction are affine in the iteration.
            # Check the two extreme iterations, including every prefix.
            delta = t.copy()
            delta.subtract(before)
            for k in delta:
                t[k] += delta[k] * (repeats - 2)
            check(min(t.values()) >= 0, "negative inventory between iterations")
            for a, b, q in seq:
                execute(t, tuple(a), tuple(b), q)
    return +t


def compile_sorts(n, t, h):
    check(type(h) is int and h > 0, "positive repetitions")
    groups = labels(n, t)
    d = len(groups)

    def expand(xy):
        x, y = xy
        return (sum(G for i, G in enumerate(groups) if (x >> i) & 1), y)

    def lift(u):
        return Counter({expand(k): v for k, v in u.items()})

    a, first = canonical(t)
    empty = blank(n - d)
    x0 = Counter({G: 1 << j for j, G in enumerate(groups)})

    def shrink(mask):
        return sum(bit for G, bit in x0.items() if mask & G)

    c = a.copy()
    c.subtract(empty)
    check(min(c.values()) >= 0, "filler")
    little = Counter({(shrink(x), y): v for (x, y), v in (+c).items()})
    check(
        lift(little) + empty == a and lift(goal(d)) + empty == goal(n), "identical rows"
    )
    k, plan = reduced(little, d, h)
    S, prep = compress(n, groups)
    check(S == lift(raw(d)) + empty, "grouping")
    full = [(h, first), (k, prep)]
    for repeat, seq in plan:
        full.append((repeat, [(expand(x), expand(y), w) for x, y, w in seq]))
    full = [(r, seq) for r, seq in full if r > 0 and seq]
    check(
        replay(scale(h, t) + scale(k, raw(n)), full) == scale(h + k, goal(n)),
        "final table",
    )
    cap = 0 if n < 3 else ((h + 2) // 3 if n == 3 else h // 3 + 1)
    check(0 <= k <= cap, "reserve cap")
    return k, full


def bounds():
    P = small(5)
    z = json.loads(FIVE.read_text())
    T = Counter(z["terminal"])
    S = Counter(P.raw)
    C = Counter(P.goal)
    canon = representative(5, PARTS)
    check(T == Counter(P.pos[v] for v in canon.elements()), "five-block shape")
    check(
        P.play(scale(3, T) + scale(2, S), z["loop"]) == scale(4, C) + S,
        "preserved table",
    )
    check(len(z["tails"]) == 3, "remainders")
    for r, seq in enumerate(z["tails"]):
        check(P.play(scale(r, T) + S, seq) == scale(r + 1, C), "five-type tail")
    print(
        "All five types, verified 3 T + 2 S to 4 C + S, instructions",
        len(z["loop"]) + sum(map(len, z["tails"])),
    )
    P = small(4)
    z = tables()[3][3]
    free = [P.pos[0, j] for j in range(8)]
    check(
        all(not p[i] for p in [z["lower"], *z["obstruction"]] for i in free),
        "projection",
    )
    T = bytes(z["terminal"])
    check(
        Counter(T)
        == Counter(P.pos[v] for v in representative(4, PARTS[:4]).elements()),
        "four groups",
    )
    verify(P, T, z)
    trace = obstruction(P, T, z, free)
    check(trace[-1] == -2, "strict projection")
    print("Free empty rows at the four-row obstruction", trace)


def test():
    bounds()
    count = 0
    for d in range(1, 6):
        for types in combinations(PARTS, d):
            t = representative(d, types)
            for h in [1, 2, 3, 4, 5, 6, 10**20 + 1]:
                compile_sorts(d, t, h)
                count += 1
    rng = Random(2303)
    for n in (1, 2, 3, 4, 5, 6, 11, 23, 83, 127):
        for _ in range(10):
            t = raw(n)
            for _ in range(2 * n):
                a, b = rng.sample(list(+t), 2)
                if (a[0] == b[0]) ^ (a[1] == b[1]):
                    i = int(a[0] == b[0])
                    if a[i] & b[i] not in (a[i], b[i]):
                        execute(t, a, b, 1)
            compile_sorts(n, +t, rng.randrange(1, 10**8))
            count += 1
    for h in [3, 4, 5, 3000]:
        n = 1200
        groups = [sum(1 << i for i in range(j, n, 5)) for j in range(5)]
        t = Counter(
            (sum(g for j, g in enumerate(groups) if (x >> j) & 1), y)
            for x, y in representative(5, PARTS).elements()
        ) + blank(n - 5)
        check(compile_sorts(n, t, h)[0] == 1 + h // 3, "five-type optimum")
        count += 1
    good = representative(4, PARTS[:4])
    k, steps = compile_sorts(4, good, 18)
    for trial in (
        lambda: replay(good, [(2, [((1, 1), (2, 2), 1)])]),
        lambda: replay(scale(18, good) + scale(k - 1, raw(4)), steps),
        lambda: labels(4, good + Counter({(0, 0): 1})),
        lambda: labels(1, Counter({(1, 2): 3})),
    ):
        try:
            trial()
        except ValueError:
            continue
        raise ValueError("a negative control survived")
    print("PASS flat row compression, replayed", count, "plans and four rejections")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?", type=Path)
    p.add_argument("--copies", type=int, default=1)
    p.add_argument("--write", type=Path)
    args = p.parse_args()
    if args.file is None:
        test()
        return
    obj = json.loads(args.file.read_text())
    n = obj["rows"]
    T = Counter(tuple(x) for x in obj["table"])
    price, plan = compile_sorts(n, T, args.copies)
    if args.write:
        args.write.write_text(
            json.dumps(
                {
                    "rows": n,
                    "table": obj["table"],
                    "copies": args.copies,
                    "reserve": price,
                    "instructions": plan,
                },
                indent=1,
            )
            + "\n"
        )
    print(
        "Rows",
        n,
        "groups",
        len(labels(n, T)),
        "copies",
        args.copies,
        "sufficient reserve",
        price,
        "moves",
        sum(m * sum(x[2] for x in seq) for m, seq in plan),
    )
    print("PASS exact replay")


if __name__ == "__main__":
    main()
