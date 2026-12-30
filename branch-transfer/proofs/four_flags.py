"""Construct or separate a table on mod four and single-digit axes.

Use each subset as a row, starting with the empty set and with the FIRST
listed optional digit as the low bit of the mask. Each row contains the
unscaled losses at main depths zero, one and two.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import prod

from ideal_system import require
from loss_profiles import edges, ratios


class Violation(ValueError):
    """One of the necessary inequalities fails."""


def passes(cond, msg):
    if not cond:
        raise Violation(msg)


def transform(n, values, minimum):
    """Superset minima or subset maxima, retaining a realizing index."""
    data = list(values)
    index = list(range(1 << n))
    for bit in range(n):
        b = 1 << bit
        for i in range(0, len(data), 2 * b):
            for j in range(i, i + b):
                x, y = (j, j + b) if minimum else (j + b, j)
                if data[x] > data[y] if minimum else data[x] < data[y]:
                    data[x] = data[y]
                    index[x] = index[y]
    return data, index


def complete(table, q=2):
    """Normalized, integer or rational entries. Produce hidden values."""
    require(type(q) is int and q >= 2, "branching at the second level")
    N = len(table)
    n = N.bit_length() - 1
    require(N and (1 << n) == N and all(len(a) == 3 for a in table), "table shape")
    _A, B, C = zip(*table)
    for s, (a, b, c) in enumerate(table):
        passes(min(a, b, c) >= 0, f"negative entry at mask {s}")
        passes(2 * b >= a, f"first bit fails at mask {s}")
    for s, t in edges(n):
        passes(
            all(x <= y for x, y in zip(table[s], table[t])),
            f"order from mask {s} to {t}",
        )
    D, up = transform(n, [2 * b - a for a, b, c in table], True)
    H, side = transform(n, [q * c - (q - 1) * b for a, b, c in table], True)
    J, down = transform(n, [2 * (c - h) for c, h in zip(C, H)], False)
    for s in range(N):
        r = down[s]
        v = D[s] + 2 * (C[s] - B[s])
        if J[s] > v:
            raise Violation(
                f"R={r} S={s} T={side[r]} U={up[s]}, inequality (4) fails, {J[s]} > {v}"
            )
    out = []
    for (a, b, c), d, f, h in zip(table, D, H, J):
        e = max(F((q - 1) * d, q), h)
        require(
            min(d, e, f) >= 0 and e <= d + 2 * (c - b) and 2 * (c - f) <= e,
            "hidden counts",
        )
        out.append((a, b, c, d, e, f))
    return out


def unscale(bases, table):
    scales = ratios(bases) if bases else [F(1)]
    require(len(scales) == len(table), "one row for every subset")
    return [tuple(F(x) / y for x in row) for row, y in zip(table, scales)]


def interpolated(row, q, first, second):
    """An absent branch has index zero. With i children its index is i+1."""
    a, b, c, d, e, f = row

    def lerp(x, y, z, j):
        if j == 1:
            return x
        return F((q - j + 1) * y + (j - 2) * z, q - 1)

    x, y = sorted((first, second))
    require(0 <= x <= y <= q + 1, "ideal domain")
    if not x:
        return a if not y else lerp(b, c, f, y)
    return F(lerp(d, e, 0, x) + lerp(d, e, 0, y), 2)


def check_extension(bases, table, q=2):
    """Independently test every ideal type, including all auxiliary counts."""
    from ideal_system import system, tree

    ext = complete(unscale(bases, table), q)
    tree0 = tree((2, q))
    group = system(((2, q),) + tuple((p,) for p in bases))
    full = []
    for i in product(*(range(n) for n in group.sizes)):
        mask = sum(1 << j for j, h in enumerate(i[1:]) if h)
        scalar = prod(F(p - h, p) for p, h in zip(bases, i[1:]))
        full.append(scalar * interpolated(ext[mask], q, *tree0.types[i[0]]))
    path = group.test(full)
    for idx, (e, *bits) in enumerate(group.words):
        mask = sum(a << j for j, a in enumerate(bits))
        require(path[idx] == table[mask][e], "path values")
    return len(full)


def fork_rows(k, q=2):
    """Irredundant candidates. Each row acts on normalized subset triples."""
    m = 1 << k
    yield ("base",), [(0, 0, 1)]
    for s, t in edges(k):
        for j in range(3):
            yield ("order", s, t, j), [(s, j, -1), (t, j, 1)]
    for u in range(m):
        yield ("one", u), [(u, 1, 2), (u, 0, -1)]
        for s in range(m):
            if s & ~u:
                continue
            yield ("two", s, u), [(u, 1, 2), (u, 0, -1), (s, 2, 2 * q), (s, 1, -2 * q)]
        for t in range(m):
            if not (u & ~t and t & ~u):
                continue
            for s in range(m):
                if s & ~u or (s & ~t == 0 and s != u & t):
                    continue
                r = s & t
                terms = [
                    (u, 1, 2),
                    (u, 0, -1),
                    (s, 2, 2),
                    (s, 1, -2),
                    (r, 2, -2),
                    (t, 2, 2 * q),
                    (t, 1, -2 * (q - 1)),
                ]
                yield ("fork", s, t, u), terms


def expanded(k, q=2):
    for name, terms in fork_rows(k, q):
        row = [0] * (3 << k)
        for s, j, v in terms:
            row[3 * s + j] += v
        yield name, tuple(row)


def to_original(normal, bases):
    """Normalize a row to the original units and the grid certificate order."""
    from grid_rays import primitive

    m = 1 << len(bases)
    g = ratios(bases) if bases else [F(1)]
    out = []
    for j in range(3):
        for s in range(m):
            t = int(f"{s:0{len(bases)}b}"[::-1], 2)
            out.append(normal[3 * t + j] * prod(x - 1 for x in bases) / g[t])
    require(all(v.denominator == 1 for v in out), "common denominator")
    return primitive([int(v) for v in out])


def basic():
    from grid_rays import certificate

    rows, rays = certificate(60)
    cuts = [to_original(w, (3, 5)) for name, w in expanded(2)]
    require(
        len(cuts) == len(rows) and set(cuts) == set(rows), "entire mod-60 facet list"
    )
    num = 0
    for ray in rays:
        table = [tuple(ray[j * 4 + s] for j in range(3)) for s in (0, 2, 1, 3)]
        num += check_extension((3, 5), table)
    print(
        "Matches every mod-60 facet",
        len(rows),
        "realizations",
        len(rays),
        "ideal values",
        num,
    )
    table = [(0, 0, 15), (0, 20, 10), (12, 12, 12), (8, 24, 16)]
    actual = unscale((3, 5), table)
    for m in [1, 2]:
        x = [actual[0], actual[m], actual[m], actual[3]]
        complete(x)
    # Each pair of main levels leaves a one-step cube after rescaling.
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        require(all(2 * row[j] >= row[i] for row in actual), "rectangular tests")
    try:
        complete(actual)
    except Violation as bad:
        print("Both maximal chains and all proper rectangles pass")
        print("Full table rejected", bad)
        require("inequality (4)" in str(bad), "counterexample reason")
    else:
        raise ValueError("missed incompatible extensions")


def facet_count(k):
    require(type(k) is int and k >= 0, "number of optional axes")
    return 6**k - 2 * 5**k + 2 * 4**k - 3**k + (3 * k + 4) * (1 << k) // 2 + 1


def polynomial_witnesses():
    """Check simultaneous strictness at every q>=2 using integer polynomials."""
    import json
    from pathlib import Path

    sheets = json.loads(
        (Path(__file__).resolve().parent / "flags_witness.json").read_text(
            encoding="ascii"
        )
    )
    require(len(sheets) == 4, "all small dimensions")
    count = pairs = 0
    for k, sheet in enumerate(sheets):
        labels, constant = zip(*expanded(k, 2))
        after = dict(expanded(k, 3))
        n = 3 << k
        require(
            len(sheet) == len(labels) == len(after) == facet_count(k),
            "small facet count",
        )
        terms = []
        for label, p in zip(labels, constant):
            u = after[label]
            terms.append(
                [(i, x, y - x) for i, (x, y) in enumerate(zip(p, u)) if x or y]
            )
        for j, (name, record) in enumerate(sheet):
            require(
                tuple(name) == labels[j]
                and 1 <= len(record) <= 2
                and all(len(z) == n and all(type(v) is int for v in z) for z in record),
                "exposing vector",
            )
            a = record[0]
            b = record[1] if len(record) == 2 else [0] * n
            for d, row in enumerate(terms):
                c0 = c1 = c2 = 0
                for i, x, y in row:
                    c0 += x * a[i]
                    c1 += x * b[i] + y * a[i]
                    c2 += y * b[i]
                if d == j:
                    require(c0 == c1 == c2 == 0, "identity on the selected face")
                else:
                    require(c0 > 0 and c1 >= 0 and c2 >= 0, "strict on every other row")
                pairs += 1
            count += 1
    print(
        "Polynomial witnesses",
        count,
        "rows checked",
        pairs,
        "all second branchings at least two",
    )


def lift_sanity():
    """Check the separation by projections on every pair of rows through k=4."""
    count = 0
    for k in range(5):
        rows = list(expanded(k))
        require(len(rows) == facet_count(k), "formula for number of facets")
        index = [dict(expanded(n)) for n in range(min(k, 3) + 1)]
        projections = {}
        for name, row in rows:
            base = 0
            if name[0] == "fork":
                _, s, t, u = name
                x = (s & ~t) or (u & ~t)
                y = t & ~u
                base = (x & -x) | (y & -y)
            if name[0] == "order":
                base = name[1] ^ name[2]
            opts = {base | (1 << j) for j in range(k)} or {0}
            same = None
            for mask in opts:
                if mask not in projections:
                    axes = [i for i in range(k) if mask >> i & 1]
                    ns = len(axes)
                    mapping = [
                        sum((s >> a & 1) << b for b, a in enumerate(axes))
                        for s in range(1 << k)
                    ]

                    def project(form, mapping=mapping, ns=ns):
                        p = [0] * (3 << ns)
                        for j, v in enumerate(form):
                            if v:
                                p[3 * mapping[j // 3] + j % 3] += v
                        return tuple(p)

                    projections[mask] = ns, {label: project(v) for label, v in rows}
                n, values = projections[mask]
                p = values[name]
                require(p in index[n].values(), "projection preserves chosen row")
                colliding = {
                    other for other, v in values.items() if not any(v) or v == p
                }
                same = colliding if same is None else same & colliding
            require(same == {name}, "separation by at most three coordinates")
            count += len(rows) - 1
    print("Ordered pairs of distinct rows tested through four axes", count)


def exhaust():
    # Enumerate all monotone normalized integer inputs through height 2.
    levels = [
        z
        for z in product(range(3), repeat=4)
        if z[0] <= min(z[1], z[2]) and max(z[1], z[2]) <= z[3]
    ]
    tested = passed = 0
    for q in [2, 3]:
        rows = [[(i, w) for i, w in enumerate(a) if w] for label, a in expanded(2, q)]
        for a, b, c in product(levels, repeat=3):
            table = list(zip(a, b, c))
            flat = sum(table, ())
            ok = all(sum(flat[i] * z for i, z in v) >= 0 for v in rows)
            try:
                complete(table, q)
            except Violation:
                require(not ok, "expanded rows missed the violation")
            else:
                require(ok, "expanded rows reject extension")
                passed += 1
            tested += 1
    print("Monotone integer input tables", tested, "admissible", passed)


def products():
    from random import Random

    rng = Random(4864)
    total = 0
    n = 0
    for q, bases in ((2, ()), (3, (2,)), (5, (3,)), (2, (3, 5, 7)), (4, (2, 2, 2))):
        nmask = 1 << len(bases)
        scales = ratios(bases) if bases else [F(1)]
        for _ in range(8):
            table = [[F() for j in range(3)] for mask in range(nmask)]
            for trial in range(7):
                # At each selector subset, one increasing suffix on the
                # main levels. Later thresholds on smaller subsets.
                first = rng.randrange(3)
                start = [rng.randrange(first, 4) for _ in range(nmask)]
                for i in range(1, nmask):
                    start[i] = min(start[j] for j in range(i + 1) if j & i == j)
                for s in range(nmask):
                    for j in range(start[s], 3):
                        h = (F(2), F(q, q - 1), F(1))[first] if j == first else F(1)
                        table[s][j] += h * scales[s]
            total += check_extension(bases, table, q)
            n += 1
    print(
        "Realizations checked against the ideal inequalities", n, "ideal values", total
    )


def test():
    basic()
    polynomial_witnesses()
    lift_sanity()
    exhaust()
    products()
    print("Facet counts at 0 to 8 optional axes", *[facet_count(i) for i in range(9)])
    print("PASS main two-level loss test, single digits and exposing vectors")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bases", type=int, nargs="*", help="optional coordinates in mask order"
    )
    parser.add_argument("--q", type=int, default=2, help="second branching, default 2")
    parser.add_argument("--table", nargs="+", type=F)
    parser.add_argument("--count", type=int)
    args = parser.parse_args()
    if args.count is not None:
        print("Facets", facet_count(args.count))
    elif args.table is not None:
        bases = args.bases or []
        v = args.table
        if len(v) != (3 << len(bases)):
            parser.error("three losses per subset")
        table = [v[i : i + 3] for i in range(0, len(v), 3)]
        try:
            result = complete(unscale(bases, table), args.q)
        except Violation as exc:
            print("Infeasible", exc)
        else:
            print("Feasible, normalized A B C D E F by mask")
            for i, row in enumerate(result):
                print(i, *row)
    else:
        test()
