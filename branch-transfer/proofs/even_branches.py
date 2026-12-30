"""Parity pressure from a restricted table and the original odd base.

For an even deletion the odd-only columns do not change. A portion of
the true first-depth increment can be recovered from unaffected supports.
The other later prices use a single parity law. See EVEN_BRANCHES.md.
"""

import gzip
from argparse import ArgumentParser
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from axis_prices import TAIL, K, compile_omission, setup, table
from baseline import HERE, S, build, fmt, mid_tail, require
from chains import avoidance, cofactor_prices, corrections, count, sources
from extended import change
from haar import build_checker, powers_of_two
from incidence import profile
from initial import STANDARD, Initial
from mixed74 import price_count, weights
from mixed_axes import DEN, coefficients
from spread import old_multiples

R = 4
SIZES = {
    72: (16400, 253),
    74: (14400, 220),
    76: (18100, 305),
    78: (15900, 250),
    84: (6230, 70),
    90: (1550, 15),
    96: (2160, 21),
    102: (1550, 14),
}


def certificate():
    found = {}
    with gzip.open(HERE / "even-branches.txt.gz", "rt", encoding="ascii") as f:
        require(f.readline().strip() == "C90-even-1", "even header")
        for b in SIZES:
            idx, n = map(int, f.readline().split())
            require(idx == b and 0 < n <= 10240, "even dimension")
            select, rate, d = [list(map(int, f.readline().split())) for j in range(3)]
            require(
                len(select) == len(rate) == len(d) == n
                and select == sorted(set(select))
                and min(select) >= 0
                and min(rate) >= 0
                and max(rate) <= DEN
                and min(d) > 0
                and max(d) < 1 << 49,
                "even prices",
            )
            found[b] = select, rate, d
        require(not f.read().strip(), "even trailing data")
    return found


def restricted(b):
    q, _ = avoidance(b)
    W = q[::2][::-1]
    full = STANDARD.masses(K, 3)[1:]
    cuts = [old_multiples(lcm(b, 1 << d))[1::2] for d in range(1, 5)] + [[0] * len(W)]
    m = [
        [x - y + z for x, y, z in zip(row, u, v)]
        for row, u, v in zip(full, cuts, cuts[1:])
    ]
    require(
        min(map(min, m)) >= 0
        and sum(w * v for w, v in zip(W, map(sum, zip(*m)))) == W[0] - q[-1],
        "restricted old masses",
    )
    return q, W, m


def ordinary(folder, alt, block):
    """Get the base lower table and a first-depth lower increment."""

    def layer(up):
        if block.last == 31:
            return table(folder, compile_omission(folder, alt, up), 0, alt, up)
        direct, discount, interface = sources(True)
        if alt:
            text = change(
                interface,
                [('#include "../../dyadic/proofs/discount.cpp"', discount, 1)],
            )
            flags = ["-Wno-return-type"] + (["-DUPPER_PRICE"] if up else [])
        else:
            text = direct
            flags = [] if up else ["-DLOWER"]
        path = folder / "normal.cpp"
        path.write_text(text, encoding="utf-8")
        exe = build(folder, "normal", path, flags)
        head, *data = [
            list(map(int, row.split()))
            for row in check_output(
                [str(exe), str(K)], cwd=folder, text=True
            ).splitlines()
        ]
        if alt:
            require(head.pop() > 0, "auxiliary states")
        return head, data

    l, lo = layer(False)
    h, hi = layer(True)
    require(
        len(lo) == len(hi) == block.size
        and l[1] == h[1] == 10**11
        and l[3:] == [28, 1]
        and h[3:] == [28, 0]
        and all(
            len(r) == 29 and len(t) == 58 and 0 <= r[0] <= t[0] and r[1] >= 0
            for r, t in zip(lo, hi)
        ),
        "odd-only inputs",
    )
    return [(F(r[0], h[1]), F(max(0, r[1] - t[0]), 2 * h[1])) for r, t in zip(lo, hi)]


def first_prices(b, block, values):
    part = b
    while part % 2 == 0:
        part //= 2
    mask = 0
    for i, p in enumerate(block.odd):
        if part % p == 0:
            mask |= 1 << i
            while part % p == 0:
                part //= p
    require(part == 1 and b % 2 == 0 and mask > 0, "even restriction")
    result = [v for _, v in values]
    if b % 4:
        for t in range(block.size):
            if t & mask == mask:
                result[t] = max(
                    values[t ^ (1 << i)][1] / (p - 1)
                    for i, p in enumerate(block.odd)
                    if mask >> i & 1
                )
    return result


def build_form(b, block, old, vals, cut, tail, record):
    Q, W, ms = old
    n = block.size
    chosen, requested, diagonal = record
    require(chosen[-1] < 5 * n, "type range")
    position = {v: i for i, v in enumerate(chosen)}
    A = [x for x, y in vals]
    rates, B = coefficients(
        block, W, [w * (2 * a + 4 * d + 8 * e) for w, a, d, e in zip(W, *ms[:3])], False
    )
    groups = [ms[0], [a + b0 for a, b0 in zip(ms[1], ms[2])], ms[3]]
    u = [z for item in groups for z in item]
    q = [x * W[i % n] for i, x in enumerate(u)]
    require(sum(q) == W[0] - Q and min(u) >= 0, "assignment identity")
    g = [F()] * (3 * n)
    room = []
    for j, t in enumerate(B):
        occupied = F()
        for i, (r, l) in t.items():
            s = A[j] * r / DEN
            g[i] += s
            g[n + i] += s
            g[2 * n + i] += A[j] * l / DEN
            occupied += 2 * ((q[i] + q[n + i]) * r + q[2 * n + i] * l) / DEN
        room.append(rates[j] - occupied)
    require(min(room) >= 0, "parity sign")
    # P is the first depth and the residual at every support.
    first = first_prices(b, block, vals)
    V = [x + y for x, y in zip(cut[::2], cut[1::2])]
    later = first + [v - a - f for v, a, f in zip(V, A, first)]
    require(min(later) >= 0 and min(g) >= 0, "label masses")
    budget = (
        sum(k * v for k, v in zip(rates, V))
        - sum(x * y for x, y in zip(q, g))
        + tail
        - Q
    )
    c = [1 - x - tail / Q for x in g]
    require(min(c) > tail / Q, "deficit coefficient")
    weighted = [a * (1 - x) for a, x in zip(q, g)] + [
        rates[t % n] * a for t, a in enumerate(later)
    ]
    z = [int(S * weighted[i]) for i in chosen]
    error = sum(weighted) - F(sum(z), S)
    require(error >= 0, "omitted contrast weights")
    iold = [i for i in chosen if i < 3 * n]
    i1 = [i for i in iold if i < n]
    qq = [int(S * x) for x in q]
    uu = [int(S * x) for x in u]
    ff = [int(S * x) for x in later]
    beta = {i: requested[position[i]] for i in iold}
    matrix = {}
    cost = [0] * (3 * n)
    cross = [0] * (3 * n)

    def edge(i, j, v):
        if v == 0:
            return
        x, y = position[i], position[j]
        require(x < y and (x, y) not in matrix and 0 < v < 1 << 49, "contact")
        matrix[x, y] = v
        cost[i] += 2 * v
        if j < 3 * n:
            cost[j] += 2 * v
        else:
            cross[i] += 2 * v
            z[x] -= 2 * v
            z[y] -= 2 * v

    for j in chosen:
        if j >= 3 * n:
            t = (j - 3 * n) % n
            for i, (a, d) in B[t].items():
                for r in (0, 1, 2) if j < 4 * n else (0,):
                    v = i + r * n
                    if v in position:
                        h = (
                            qq[v]
                            * ff[j - 3 * n]
                            * (d if r == 2 else a)
                            // (2 * S * DEN)
                        )
                        edge(v, j, h)
        else:
            for i in i1:
                if i >= j:
                    break
                if i & (j % n):
                    continue
                val = qq[i] * uu[j] * beta[j]
                if j < n:
                    val = max(val, qq[j] * uu[i] * beta[i])
                edge(i, j, val // (2 * S * DEN))
    require(
        min(z) >= 0
        and max(z) < S
        and all(F(v, S) <= x * (a - tail / Q) for v, x, a in zip(cross, q, c)),
        "adjusted balance",
    )
    penalty = 0
    for i in iold:
        k = c[i] - F(beta[i], DEN)
        require(k >= 0, "earlier target rate")
        penalty += max(0, cost[i] - diagonal[position[i]] - int(k * q[i] * S))
    net = F(2 * sum(matrix.values()) - sum(diagonal) - penalty, S)
    mass = F(SIZES[b][0], 10**6)
    Rcap = budget + 2 * mass + tail + error
    lower = net - Rcap**2 / (1 << R)
    print(
        "Modulus", b, "combined gap upper", fmt(budget), "contrast cap upper", fmt(Rcap)
    )
    print(
        "Form",
        len(z),
        "vertices",
        len(matrix),
        "edges",
        "net lower",
        fmt(net, False),
        "deduction lower",
        fmt(lower, False),
        "tested allowance",
        fmt(mass),
        flush=True,
    )
    require(Rcap > 0 and lower > budget + mass, "insufficient parity credit")
    return z, diagonal, matrix, mass


def check_form(tmp, record, exe, dense):
    weights, diag, edges, mass = record
    n = len(weights)
    s = [1] * n if dense else powers_of_two(diag, weights, R)
    ds = [d * a * a for d, a in zip(diag, s)]
    u = [v * a for v, a in zip(weights, s)]
    require(
        min(ds) > 0 and max(ds) < 1 << 49 and 0 <= min(u) <= max(u) < S,
        "scaled entries",
    )
    dest = tmp / "parity.txt"
    with dest.open("w", encoding="ascii") as f:
        print(n, len(edges), R, file=f)
        print(*ds, file=f)
        print(*u, file=f)
        for (i, j), v in edges.items():
            h = v * s[i] * s[j]
            require(i < j and 0 < h < 1 << 49, "scaled edge")
            print(i, j, h, file=f)
    text = check_output([str(exe), str(dest)], text=True).strip()
    require("positive integer lower pivots " + str(n) + "," in text, "parity form")
    print(text, flush=True)
    return mass


def run(folder, alt, dense):
    cert = certificate()
    # The sparse checker uses this block only for a deterministic
    # elimination order. Our vertices are compact and arbitrarily ordered.
    exe = build_checker(folder, Initial(43, HERE / "support43.txt"), dense, True)
    for mode in (31, 37):
        block = Initial(mode)
        if mode == 31:
            Q0, _, rows = setup(folder)
            raw = cofactor_prices(rows)
        else:
            params, rows = profile()
            require(rows[0][0] == 37 and rows[1][0] == 41, "moved prime")
            rows = rows[1:]
            params = dict(params, P0=list(block.primes))
            (folder / "deltas.txt").write_text(
                " ".join(map(str, params["deltas_num"][1:])), encoding="ascii"
            )
            (folder / "density.txt").write_text(
                str(int(S * prod(F(p - 1, p) for p in block.odd))), encoding="ascii"
            )
            Q, W, official, ms = weights(block)
            _, a, y = mid_tail(params, official, rows)
            tail = F(1324, 10**6)
            require(a + y < tail, "tail with 37 old")
        vals = ordinary(folder, alt, block)
        targets = [b for b in SIZES if (b == 74) == (mode == 37)]
        for b, cut in corrections(folder, alt, targets, block):
            if mode == 31:
                q, W, ms = restricted(b)
                Q = q[-1]
                tail = TAIL * Q / Q0[-1]
            record = build_form(b, block, (Q, W, ms), vals, cut, tail, cert[b])
            amount = check_form(folder, record, exe, dense)
            if b == 74:
                n = price_count(rows, block, W, amount)
            else:
                n, _ = count(b, q, amount, raw)
            print("Original multiple", b, "rows", n, flush=True)
            require(n >= SIZES[b][1], "original row quota")
    print("PASS under the restricted parity comparison")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-gates-") as tmp:
        run(Path(tmp), args.alternate, args.dense)
