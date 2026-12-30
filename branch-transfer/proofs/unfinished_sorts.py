"""Exact cost factors and integer reserves for partial separate sorts.

No optimizers and no floating point operations. A letter is a tuple of ideals.
A row is a sorted list of letters, with repetitions retained.
"""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

DATA = Path(__file__).with_suffix(".json")
NAMES = ("three", "cube", "mod12", "flat")
CASES = (((3,), (3,)), ((2,), (2,), (2,)), ((2, 2), (3,)), ((4,), (3,)))
TOTAL = (4495, 736, 1193414, 298373)
ENDS = (19, 9, 439, 205)


def check(flag, why):
    if not flag:
        raise ValueError(why)


def axis(radices):
    if len(radices) == 1:
        q = radices[0]
        masks = list(range(1 << q))
        paths = [1 << j for j in range(q)]
        target = [0] * (q - 1) + [masks[-1]]
        group = permutations(range(q))
    else:
        check(radices == (2, 2), "unknown tree")
        masks = [
            i
            for i in range(64)
            if all(not i & (4 << k) or i & (1 << (k % 2)) for k in range(4))
        ]
        paths = [5, 10, 17, 34]
        target = [0, 0, 3, 63]
        # Interchange parities and swap either sibling pair.
        group = [
            [a, a ^ 1] + [2 + (k ^ a ^ (b if k % 2 == 0 else c)) for k in range(4)]
            for a in (0, 1)
            for b, c in product((0, 2), repeat=2)
        ]
    orders = []
    for g in group:
        orders.append(
            {i: sum(((i >> k) & 1) << l for k, l in enumerate(g)) for i in masks}
        )
    return masks, paths, target, orders


class Product:
    def __init__(self, spec):
        ax = [axis(a) for a in spec]
        self.letters = list(product(*(a[0] for a in ax)))
        self.pos = pos = {x: i for i, x in enumerate(self.letters)}

        def table(j):
            return bytes(sorted(pos[x] for x in product(*(a[j] for a in ax))))

        self.raw = table(1)
        self.goal = table(2)
        self.ops = ops = {}
        for i, j in combinations(range(len(pos)), 2):
            x, y = self.letters[i], self.letters[j]
            if sum(r != s for r, s in zip(x, y)) != 1:
                continue
            a = pos[tuple(r & s for r, s in zip(x, y))]
            b = pos[tuple(r | s for r, s in zip(x, y))]
            if a != i:
                check(a < i < j < b, "bad lattice order")
                ops[i, j] = (a, b)
        self.moves = [(*key, *out) for key, out in ops.items()]
        axes = range(len(ax))
        self.group = []
        for order in permutations(axes) if len(set(spec)) == 1 else [axes]:
            for g in product(*(a[3] for a in ax)):
                f = bytes(pos[tuple(g[j][x[j]] for j in order)] for x in self.letters)
                check(len(set(f)) == len(pos), "permutation")
                check(
                    all(
                        ops[tuple(sorted((f[i], f[j])))] == (f[a], f[b])
                        for i, j, a, b in self.moves
                    ),
                    "symmetry",
                )
                self.group.append(f + bytes(range(len(f), 256)))
        for row in (self.raw, self.goal):
            check(self.orbit(row) == {row}, "invariant table")
        check(
            not any(p in ops for p in combinations(self.goal, 2)), "target is reducible"
        )

    def orbit(self, row):
        return {bytes(sorted(row.translate(g))) for g in self.group}

    def enumerate(self):
        # Expand one representative per orbit. Store all row images as compact byte strings.
        todo = [self.raw]
        seen = {self.raw}
        terminals = {}
        examined = 0
        while todo:
            v = todo.pop()
            examined += 1
            any_move = False
            for i, j in combinations(range(len(v)), 2):
                x, y = v[i], v[j]
                if (x, y) not in self.ops:
                    continue
                any_move = True
                w = list(v)
                w[i], w[j] = self.ops[x, y]
                row = bytes(sorted(w))
                if row in seen:
                    continue
                orbit = self.orbit(row)
                check(seen.isdisjoint(orbit), "overlapping orbits")
                seen.update(orbit)
                todo.append(row)
            if not any_move:
                orbit = self.orbit(v)
                terminals[min(orbit)] = len(orbit)
        return len(seen), examined, sorted(terminals.items())

    def play(self, bag, seq):
        bag = bag.copy()
        for x, y, q in seq:
            check(
                all(type(k) is int for k in (x, y, q)) and q > 0, "instruction format"
            )
            check(
                (x, y) in self.ops and min(bag[x], bag[y]) >= q,
                "illegal move or negative inventory",
            )
            a, b = self.ops[x, y]
            bag[x] -= q
            bag[y] -= q
            bag[a] += q
            bag[b] += q
        return +bag


def cost(p, row):
    return sum(p[x] for x in row)


def available(moves, src, back):
    known = set(src)
    while True:
        old = len(known)
        for x, y, a, b in moves:
            if back:
                x, y, a, b = a, b, x, y
            if x in known and y in known:
                known.update((a, b))
        if old == len(known):
            return known


def increments(p, moves):
    return [p[a] + p[b] - p[x] - p[y] for x, y, a, b in moves]


def obstruction(P, row, z, free=()):
    # At equality all positive increments are forbidden. Discard also the
    # steps whose inputs or outputs cannot be present even with free copies.
    a, b = z["sharp"]
    initial = b * row + (a - b) * P.raw
    final = a * P.goal
    moves = P.moves
    trace = []
    for p in [z["lower"], *z["obstruction"]]:
        check(len(p) == len(P.pos) and all(type(i) is int for i in p), "potential")
        slopes = increments(p, moves)
        check(min(slopes) >= 0, "potential decreases on an allowed move")
        change = cost(p, final) - cost(p, initial)
        if change < 0:
            return trace + [change]
        check(change == 0, "potential has positive slack")
        tight = [m for m, s in zip(moves, slopes) if not s]
        fwd = available(tight, set(initial).union(free), False)
        rev = available(tight, set(final).union(free), True)
        moves = [
            (x, y, u, v)
            for x, y, u, v in tight
            if x in fwd and y in fwd and u in rev and v in rev
        ]
        trace.append((len(tight), len(moves)))
        if not moves:
            check(Counter(initial) != Counter(final), "vacuous obstruction")
            return trace
    raise ValueError("no obstruction proved")


def verify(P, row, z):
    a, b = z["sharp"]
    check(type(a) is type(b) is int and b > 0 and a in (b, b + 1), "bad ratio")
    p = z["lower"]
    check(len(p) == len(P.pos) and all(type(i) is int for i in p), "cost format")
    check(min(increments(p, P.moves)) >= 0, "separate supermodularity")
    full = cost(p, P.goal) - cost(p, P.raw)
    check(
        full > 0 and b * (cost(p, row) - cost(p, P.raw)) == a * full,
        "matching lower bound",
    )
    if row == P.goal:
        check(z["sharp"] == [1, 1] and "obstruction" not in z, "goal")
        return 0, None
    T, S, C = map(Counter, (row, P.raw, P.goal))

    def copies(n, bag):
        return Counter({x: n * v for x, v in bag.items() if n})

    def times(n):
        return copies(n, C)

    held = Counter()
    proof = None
    if "obstruction" in z:
        proof = obstruction(P, row, z)
        held = P.play(S, z["pre"])
    else:
        check(a == b + 1, "a stuck row cannot be the target")
    lhs = held + copies(b, T) + copies(a - b, S)
    check(P.play(lhs, z["loop"]) == held + times(a), "loop failed")
    lo = 0 if proof else 1
    check(len(z["tails"]) == b - lo, "missing remainders")
    for r, steps in enumerate(z["tails"], lo):
        start = held if proof else S
        check(P.play(start + copies(r, T), steps) == times(r + 1), "tail failed")
    return len(z.get("pre", [])) + len(z["loop"]) + sum(map(len, z["tails"])), proof


def show_examples():
    # Two smallest obstruction patterns. The functions ignore all other leaves.
    def grid(x, y):
        if x == 0:
            return 0
        if x == 7:
            return y.bit_count()
        if x in (1, 2, 4):
            need = 7 ^ (4 // x)
            return int(y & need == need)
        missing = 7 ^ x
        return int(bool(y & missing)) + int(y & x == x)

    def cube(x, y, z):
        return min(
            2,
            int(bool(x & 1 and y & 1 and z == 3))
            + int(bool(x & 2 and y == 3 and z & 1))
            + int(bool(x == 3 and y & 2 and z & 2)),
        )

    for spec, fn, steps, full, used in [
        (
            CASES[0],
            grid,
            [((1, 1), (1, 2)), ((1, 4), (2, 4)), ((4, 2), (4, 4)), ((2, 1), (4, 1))],
            3,
            4,
        ),
        (
            CASES[1],
            cube,
            [((1, 1, 1), (1, 1, 2)), ((2, 1, 1), (2, 2, 1)), ((1, 2, 2), (2, 2, 2))],
            2,
            3,
        ),
    ]:
        P = Product(spec)
        f = [fn(*v) for v in P.letters]
        check(min(increments(f, P.moves)) >= 0, "obstruction not supermodular")
        check(cost(f, P.raw) == 0 and cost(f, P.goal) == full, "original or final cost")
        bag = P.play(
            Counter(P.raw), [(*sorted((P.pos[x], P.pos[y])), 1) for x, y in steps]
        )
        check(cost(f, bag.elements()) == used, "partial cost")
        print(
            "Small obstruction", spec, "initial", 0, "partial", used, "complete", full
        )


def witness(P, z, n):
    a, b = z["sharp"]
    row = bytes(z["terminal"])
    if row == P.goal:
        return {"reserve": 0, "copies": n, "instructions": []}
    k, r = divmod(n, b)
    special = "obstruction" in z
    price = k * (a - b) + int(special or r > 0)
    seq = []
    if special:
        seq.append([1, z["pre"]])
    if k:
        seq.append([k, z["loop"]])
    if special or r:
        seq.append([1, z["tails"][r if special else r - 1]])
    return {"reserve": price, "copies": n, "instructions": seq}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=NAMES)
    parser.add_argument(
        "--orbit", type=int, help="0-based index in lexicographic order"
    )
    parser.add_argument("--copies", type=int, default=3)
    parser.add_argument(
        "--write", type=Path, help="output a checked plan for the named orbit"
    )
    args = parser.parse_args()
    if args.orbit is not None and args.case is None:
        parser.error("--orbit needs --case")
    if args.write and args.orbit is None:
        parser.error("--write needs --orbit")
    if args.copies < 1:
        parser.error("positive copy count required")
    data = json.loads(DATA.read_text())
    check(len(data) == len(CASES), "case count")
    show_examples()
    total = 0
    for j, key in enumerate(NAMES):
        if args.case and args.case != key:
            continue
        P = Product(CASES[j])
        reached, orbits, ends = P.enumerate()
        check(
            (reached, sum(n for _, n in ends)) == (TOTAL[j], ENDS[j]),
            "wrong enumeration",
        )
        check(len(data[j]) == len(ends) and P.goal in dict(ends), "missing terminal")
        print(
            key,
            "letters",
            len(P.letters),
            "operations",
            len(P.ops),
            "reachable",
            reached,
            "orbits",
            orbits,
            "terminal",
            ENDS[j],
            "orbits",
            len(ends),
        )
        report = Counter()
        for i, ((row, count), z) in enumerate(zip(ends, data[j])):
            check(
                row == bytes(z["terminal"]) and count == z["count"], "terminal mismatch"
            )
            size, proof = verify(P, row, z)
            total += size
            ratio = Fraction(*z["sharp"])
            report[ratio, bool(proof)] += count
            if proof and ratio > 1:
                print("Strict threshold at orbit", i, "successive restrictions", proof)
        for (q, strict), count in sorted(report.items()):
            print("  ratio", q, "strict" if strict else "attained", "tables", count)
        if args.orbit is not None:
            if not 0 <= args.orbit < len(ends):
                parser.error("orbit index out of range")
            z = data[j][args.orbit]
            answer = witness(P, z, args.copies)
            print(
                "orbit",
                args.orbit,
                "copies",
                args.copies,
                "minimum reserve",
                answer["reserve"],
            )
            print("terminal", *[P.letters[v] for v in z["terminal"]])
            if args.write:
                answer.update(
                    case=key,
                    orbit=args.orbit,
                    letters=P.letters,
                    terminal=z["terminal"],
                    raw=list(P.raw),
                    goal=list(P.goal),
                )
                args.write.write_text(json.dumps(answer, indent=1) + "\n")
    print("PASS separate sorting, exact factors, replayed instruction lines", total)


if __name__ == "__main__":
    main()
