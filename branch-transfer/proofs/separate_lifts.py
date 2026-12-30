"""Separate the lifted facets for M = base * b, b >= 3, base >= 2.

No trial enumeration of the facets is used. The complete scan over roots
shares its pair totals. A nonnegative minimum tests only this family.
See ROOTS.md, DIVISORS.md and FULL_LEVELS.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path
from random import Random
import json
from divisor_face import divisors, phi, greedy, vertex, coefficients, integral, f
from full_levels import priced, separate
from triple_tree import ensure


def load(data):
    modulus = data["modulus"]
    ds = data["divisors"]
    table = data["by_pair"]
    den = data.get("denominator", 1)
    ensure(
        type(modulus) is int and modulus >= 6 and type(den) is int and den > 0,
        "modulus and denominator",
    )
    words = data.get("words", modulus + 2)
    ensure(type(words) is int and words >= 5, "number of labels")
    n = words - 1
    count = n * words // 2
    ensure(
        all(type(d) is int for d in ds)
        and set(ds) <= set(divisors(modulus)[1:])
        and len(set(ds)) == len(ds) == len(table),
        "divisor rows",
    )
    A, R = {}, {}
    for d, row in zip(ds, table):
        ensure(
            len(row) == count and all(type(x) in (int, str) for x in row),
            "use integers or quoted fractions",
        )
        R[d] = [F(0)] * words
        for (i, j), x in zip(combinations(range(words), 2), row):
            v = F(x) / den
            ensure(0 <= v <= 1, "probability")
            A[i, j, d] = A[j, i, d] = v
            R[d][i] += v
            R[d][j] += v
    return n, modulus, A, R


def transform(b, uniform):
    """The coefficient of each order mass, apart from the offset U_b/b."""
    ds = divisors(b)
    z = {h: F(uniform.get(b // h, 0), b // h) for h in ds}
    offset = z[1]
    for p in ds[1:]:
        if len(divisors(p)) != 2:
            continue
        for h in reversed(ds):
            if h % p == 0:
                z[h] -= z[h // p]
    return offset, {h: -z[h] / phi(h) for h in ds[1:]}


def ordered(b, uniform):
    offset, weights = transform(b, uniform)
    out, s, value = [], 1, offset
    for h in sorted(weights, key=weights.get):
        t = lcm(h, s)
        if t > s:
            out.append(h)
            value += (f(b, t) - f(b, s)) * weights[h]
            s = t
    ensure(s == b, "ordered costs")
    return value, tuple(out)


def scan(n, modulus, A, R, totals, base, roots, flip=False):
    """First total all unordered pairs. Each root now costs O(n + tau(b) log tau(b))."""
    b = modulus // base
    ensure(base >= 2 and b >= 3 and b * base == modulus, "factorization")
    ensure(all(base * d in R for d in divisors(b)), "missing branch rows")
    if flip:
        ensure(
            base == 2 and b % 2 and all(d in R for d in divisors(b)[1:]),
            "a root flip needs base two, odd suffix size and all divisor rows",
        )
    # C_i at the last row. For a flip adjust the root pair separately.
    last = [b * y - (b + 1) * x / 2 for x, y in zip(R[base], R[modulus])]
    for root in roots:
        ensure(0 <= root <= n, "root")
        normal = R[base][root]
        fixed = n - normal if flip else normal
        U = {}
        for d in divisors(b)[1:]:
            all_C = d * totals[base * d] - (d + 1) * totals[base] / 2
            core = d * R[base * d][root] - (d + 1) * normal / 2
            changed = (
                d * (R[d][root] - R[base * d][root]) - (d + 1) * fixed / 2
                if flip
                else core
            )
            U[d] = (
                F(n * (n + 1) * (d - 1), 2)
                + all_C
                - 2 * core
                - 2 * (n - 1) * changed
                - (d - 1) * fixed
            )
        # The omitted constant here is the same for both special leaves.
        score = {}
        for i in range(n + 1):
            if i == root:
                continue
            x, y = A[root, i, base], A[root, i, modulus]
            entry = b * y - (b + 1) * x / 2
            if flip:
                x, y = 1 - x, A[root, i, b] - y
            current = b * y - (b + 1) * x / 2
            score[i] = last[i] - entry - (n - 2) * current - (b - 1) * x
        light = max(score, key=score.get)
        heavy = min((i for i in score if i != light), key=score.get)
        value, steps = ordered(b, U)
        value += (score[heavy] - score[light]) / b
        yield value, base, root, light, heavy, steps, U


def main(data, r=None, flip=False, base=None, all_bases=False, provide_form=False):
    n, M, A, R = load(data)
    totals = {d: sum(row) for d, row in R.items()}
    bases = [data.get("base", 2) if base is None else base]
    if all_bases:
        ensure(base is None and not flip, "use one scan mode")
        bases = [a for a in divisors(M)[1:] if M // a >= 3]
    ensure(bases and all(type(k) is int and k >= 2 for k in bases), "available bases")
    trials = (
        x
        for a in bases
        for x in scan(
            n, M, A, R, totals, a, [r] if r is not None else range(n + 1), flip
        )
    )
    score, a, root, light, heavy, steps, U = min(trials, key=lambda x: x[0])
    b = M // a
    order = [root, light, heavy] + [
        i for i in range(n + 1) if i not in (root, light, heavy)
    ]
    flips = [0] if flip else []
    c, terms = coefficients(b, n, steps, flips, a)
    direct = c + sum(v * A[order[i], order[j], d] for (i, j, d), v in terms.items())
    ensure(direct == score, "direct facet price")
    result = {
        "value": str(score),
        "base": a,
        "root": root,
        "light": light,
        "heavy": heavy,
        "flipped": flip,
        "orders": steps,
        "variables": order,
    }
    if provide_form:
        form = integral(b, n, steps, flips, a)
        form["terms"] = [
            [*sorted((order[i], order[j])), d, q] for i, j, d, q in form["terms"]
        ]
        form["terms"].sort()
        result["integer_form"] = form
    if a == 2 and not b & (b - 1):
        D = b.bit_length()
        g = [F(0)] + [U[1 << (t - 1)] for t in range(2, D + 1)]
        Y = [(z - x) / (1 << i) for i, (x, z) in enumerate(zip(g, g[1:]))]
        opt, X = separate(Y)
        ensure(opt == ordered(b, U)[0], "independent binary minimum")
        bits = "".join(
            "0" if v == F(1, 4 ** (D - t)) else "1" for t, v in enumerate(X[1:-1], 2)
        )
        result["corner"] = bits
        if D <= 7:
            row = priced(n, bits)
            row["variables"] = order
            value = F(row["constant"])
            for i, j, *v in row["terms"]:
                prev = F(1)
                for t, price in enumerate(v, 1):
                    z = A[order[i], order[j], 1 << t]
                    value += price * (2 * z - prev)
                    prev = z
            ensure(
                value * F(n * (3 * n - 1), 4 * row["constant"]) == score,
                "signed price check",
            )
            result["price"] = row
    return result


def tests():
    from entry_witness import CASES, filename

    root = Path(__file__).resolve().parents[1] / "examples"
    for M, a in CASES:
        db = json.loads((root / filename(M, a)).read_text())
        out = main(db, None, M == 6, provide_form=True)
        ensure(F(out["value"]) < 0, "separation")
        print(
            "Modulus",
            M,
            "base",
            a,
            "orders",
            out["orders"],
            "reference",
            out["root"],
            "light",
            out["light"],
            "heavy",
            out["heavy"],
        )
        if M != 6:
            ensure(F(main(db, all_bases=True)["value"]) <= F(out["value"]), "all bases")
        if M == 8:
            from linear_prices import compile_rows

            compile_rows([out["price"]], 3, 10)
        w = db["basis"][-1]
        db["denominator"] = 1
        db["by_pair"] = [
            [int((i - j) % d == 0) for i, j in combinations(w, 2)]
            for d in db["divisors"]
        ]
        ensure(F(main(db, None, M == 6)["value"]) >= 0, "deterministic input")
        ensure(F(main(db, all_bases=True)["value"]) >= 0, "deterministic all bases")
    rng = Random(716)
    for b in range(3, 122):
        U = {d: F(rng.randrange(-26, 26), 13) for d in divisors(b)[1:]}
        cost, path = ordered(b, U)
        ensure((cost, path) == greedy(b, U), "dual Mobius transform")
        ensure(vertex(b, path), "admissible order list")
    print("PASS all-root separation on six tables, transform against the inverse")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path, nargs="?")
    ap.add_argument("--root", type=int)
    ap.add_argument("--flip", action="store_true")
    how = ap.add_mutually_exclusive_group()
    how.add_argument(
        "--base", type=int, help="initial divisor m, with b = M/m at least three"
    )
    how.add_argument(
        "--all-bases", action="store_true", help="scan all admissible initial divisors"
    )
    fmt = ap.add_mutually_exclusive_group()
    fmt.add_argument(
        "--price", action="store_true", help="emit only a binary matrix record"
    )
    fmt.add_argument(
        "--form",
        action="store_true",
        help="include an integer inequality in input order",
    )
    args = ap.parse_args()
    if args.path:
        data = json.loads(args.path.read_text(encoding="utf-8"))
        result = main(data, args.root, args.flip, args.base, args.all_bases, args.form)
        if args.price:
            ensure(
                "price" in result, "requires a binary chain of three to seven levels"
            )
            print(json.dumps([result["price"]]))
        else:
            result.pop("price", None)
            print(json.dumps(result))
    else:
        tests()
