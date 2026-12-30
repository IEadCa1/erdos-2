"""Optimal common orientations via a mixture of insertion orders.

The certificate consists of one subset and one probability distribution
on orders. Input tables are indexed by subset masks, with row zero in
the low bit. See ORDERED.md Section 7.
"""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random

from control_lp import solve_max
from ordered_labels import check


def test_cost(n, values):
    check(type(n) is int and n >= 1 and len(values) == 1 << n, "subset table length")
    check(all(type(v) in (str, int, F) for v in values), "exact prices required")
    a = tuple(map(F, values))
    check(not a[0], "cost at empty set")
    for x in range(1 << n):
        missing = [1 << j for j in range(n) if not x >> j & 1]
        for h in missing:
            check(a[x + h] >= a[x], "decreasing price")
        for h, k in combinations(missing, 2):
            check(
                a[x + h + k] + a[x] >= a[x + h] + a[x + k], "negative mixed increment"
            )
    return a


def marginals(table, order):
    active = 0
    fees = [None] * len(order)
    for i in order:
        nxt = active | 1 << i
        fees[i] = table[nxt] - table[active]
        active = nxt
    return fees


def verify(n, A, B, result):
    left = test_cost(n, A)
    right = test_cost(n, B)
    mask = result["mask"]
    check(type(mask) is int and 0 <= mask < 1 << n, "row set")
    val = F(result["price"])
    check(val == left[mask] + right[(1 << n) - 1 - mask], "attaining set")
    a = [F()] * n
    b = [F()] * n
    total = F()
    for weight, order in result["mixture"]:
        w = F(weight)
        check(
            w > 0
            and all(type(i) is int for i in order)
            and sorted(order) == list(range(n)),
            "order",
        )
        total += w
        for i, (f, g) in enumerate(
            zip(marginals(left, order), marginals(right, order[::-1]))
        ):
            a[i] += w * f
            b[i] += w * g
    check(total == 1 and sum(map(max, a, b)) == val, "upper mixture")


def solve(n, A, B):
    left = test_cost(n, A)
    right = test_cost(n, B)
    seen = []
    rows = [({i: 1}, 1) for i in range(n)]
    order = tuple(range(n))
    while True:
        check(order not in seen, "repeated violated order")
        seen.append(order)
        a = marginals(left, order)
        b = marginals(right, order[::-1])
        row = {i: b[i] - a[i] for i in range(n)}
        row[n] = 1
        rows.append((row, sum(b)))
        value, x, dual = solve_max([0] * n + [1], rows)
        order = tuple(sorted(range(n), key=lambda i: -x[i]))
        a = marginals(left, order)
        b = marginals(right, order[::-1])
        actual = sum(x[i] * a[i] + (1 - x[i]) * b[i] for i in range(n))
        if actual < value:
            continue
        check(actual == value, "optimal threshold")
        weights = dual[n:]
        norm = sum(weights)
        check(norm >= 1 and min(weights) >= 0, "order dual")
        mix = [(str(w / norm), o) for w, o in zip(weights, seen) if w]
        active = 0
        full = (1 << n) - 1
        for i in order + (-1,):
            if left[active] + right[full - active] == value:
                result = {"mask": active, "price": str(value), "mixture": mix}
                verify(n, left, right, result)
                return result
            if i >= 0:
                active |= 1 << i
        raise ArithmeticError("no attaining threshold")


def test():
    rng = Random(473)
    worst = 0
    greedy = 0
    cases = 0
    for n in range(1, 9):
        for _ in range(8):

            def random_cost(n=n):
                terms = [
                    (
                        rng.randint(1, 6),
                        rng.randint(0, 17),
                        [rng.randrange(6) for i in range(n)],
                    )
                    for j in range(5)
                ]
                return [
                    sum(
                        F(c, 13)
                        * max(0, sum(x for i, x in enumerate(w) if mask >> i & 1) - t)
                        for c, t, w in terms
                    )
                    for mask in range(1 << n)
                ]

            A, B = random_cost(), random_cost()
            result = solve(n, A, B)
            optimum = max(x + y for x, y in zip(A, B[::-1]))
            order = list(range(n))
            natural = sum(map(max, marginals(A, order), marginals(B, order[::-1])))
            check(F(result["price"]) == optimum <= natural, "enumerated price")
            worst = max(worst, len(result["mixture"]))
            greedy += int(optimum < natural)
            cases += 1
    check(worst > 1, "nontrivial mixtures")
    try:
        test_cost(2, [0, 1, 1, 1])
    except ValueError:
        pass
    else:
        raise ArithmeticError("submodular input accepted")
    print(
        "Exact common orientations",
        cases,
        "single-order overstatements",
        greedy,
        "largest returned mixture",
        worst,
    )
    print("PASS ordered row prices and matching deterministic assignments")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path)
    args = ap.parse_args()
    if args.path:
        doc = json.loads(args.path.read_text(encoding="utf-8"))
        answer = solve(doc["rows"], doc["left"], doc["right"])
        print(json.dumps(answer, separators=(",", ":")))
    else:
        test()
