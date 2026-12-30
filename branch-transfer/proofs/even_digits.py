"""Use three real binary levels in a restricted comparison.

The first-depth submeasure is fixed before extending the remaining laws
by uniform digits. No label is taken from a proxy root. See EVEN_DIGITS.md.
"""

import gzip
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from axis_prices import END, TAIL, setup
from baseline import HERE, S, build, fmt, require
from chains import cofactor_prices, corrections, count
from continuation import parse
from even_branches import first_prices, ordinary, restricted
from extended import change
from haar import build_checker, powers_of_two
from incidence import MAXRATE, profile
from initial import Initial
from mixed74 import price_count, weights
from mixed_axes import DEN, coefficients
from signed_prices import compile_stream

REQUESTS = {70: (21100, 360), 74: (15620, 250)}
POWER = (4, 5, 6)


def extension(folder, alt):
    text = change(
        (HERE / "suffix.cpp").read_text(),
        [
            ("constexpr L OLD = 43;", "constexpr L OLD = 37;", 1),
            ("constexpr L CUT = 1500000;", "constexpr L CUT = 239999;", 1),
            (
                "constexpr bool EXTRA_TEST = CAPPED;",
                "constexpr bool EXTRA_TEST = true;",
                1,
            ),
            ("if (!CAPPED) run(sel,true);", "", 1),
            ("old == 14 && through == 114141", "old == 12 && through == 21209", 1),
            ("steps[old].p == 47 && steps[old+12].p == 103", "steps[old].p == 41", 1),
        ],
    )
    src = folder / "through37.cpp"
    src.write_text(text, encoding="ascii")
    exe = build(folder, "over", src)
    width, grid = (2048, 256) if alt else (4096, 512)
    raw = check_output(
        [str(exe), str(HERE / "omit73.txt"), str(width), str(grid)], text=True
    )
    x, z, table = parse(raw, height=True)
    cap = F(1170, 10**6)
    require(
        not table
        and 0 < x
        and 0 < z
        and x + z < cap
        and END < 239999
        and MAXRATE >= F(1000, 489),
        "extension through 37",
    )
    print("Extended upper cost", fmt(x + z), "common cap", fmt(cap))
    return cap


def requested(b, n):
    with gzip.open(HERE / f"even{b}.txt.gz", "rt", encoding="ascii") as f:
        version, number = f.readline().split()
        require(version == "C90-cells-1" and int(number) == b, "cells header")
        select = list(map(int, f.readline().split()))
        rates = list(map(int, f.readline().split()))
        diag = [list(map(int, f.readline().split())) for _ in POWER]
        require(
            select == sorted(set(select))
            and 1 <= len(select) <= 6 * n
            and min(select) >= 0
            and max(select) < 6 * n
            and len(rates) == sum(i < 4 * n for i in select)
            and all(0 <= x <= DEN for x in rates)
            and all(
                len(d) == len(select) and all(0 <= x < 1 << 49 for x in d) for d in diag
            ),
            "selection and rates",
        )
        fee, words = compile_stream(f, 3, len(select))
    return select, rates, diag, fee, words


def layer(tmp, checker, t, coeff, d, weight, valid, dense):
    ix = {i: j for j, i in enumerate(valid)}
    full = [d[i] for i in valid]
    z = [weight[i] for i in valid]
    require(valid and all(v > 0 for v in full) and min(z) >= 0, "active variables")
    r = POWER[t]
    scales = [1] * len(z) if dense else powers_of_two(full, z, r)
    diag = [v * a * a for v, a in zip(full, scales)]
    rank = [u * a for u, a in zip(z, scales)]
    require(max(diag) < 1 << 49 and max(rank) < S, "diagonal congruence")
    dest = tmp / f"coupled{t}.txt"
    with dest.open("w", encoding="ascii") as out:
        print(len(z), sum(v != 0 for v in coeff.values()), r, file=out)
        print(*diag, file=out)
        print(*rank, file=out)
        for (i, j), v in coeff.items():
            if not v:
                continue
            a, c = ix[i], ix[j]
            h = v * scales[a] * scales[c]
            require(a < c and abs(h) < 1 << 49, "matrix entry")
            print(a, c, h, file=out)
    info = check_output([str(checker), str(dest)], text=True).strip()
    require(
        "positive integer lower pivots " + str(len(z)) + "," in info, "positive form"
    )
    print("Checked depth", t + 1, info, flush=True)


def comparison(b, block, old, vals, cut, tail, folder, exe, dense):
    Q, W, ms = old
    n = block.size
    select, betas, diag, fee, terms = requested(b, n)
    addr = {s: i for i, s in enumerate(select)}
    u = [x for row in ms for x in row]
    q = [w * W[i % n] for i, w in enumerate(u)]
    require(min(u) >= 0 and sum(q) == W[0] - Q, "restricted mass")
    A = [x for x, _ in vals]
    K, B = coefficients(
        block, W, [w * (2 * a + 4 * d + 8 * e) for w, a, d, e in zip(W, *ms[:3])], False
    )
    g = [F()] * (4 * n)
    room = []
    require(0 < min(K) <= max(K) <= 1, "support coefficient")
    for j, row in enumerate(B):
        use = deep = F()
        for i, (a, h) in row.items():
            for r in range(4):
                g[i + r * n] += A[j] * (a if r < 3 else h) / DEN
            use += 2 * ((q[i] + q[n + i] + q[2 * n + i]) * a + q[3 * n + i] * h) / DEN
            deep += (2 * q[i] + 4 * q[n + i] + 8 * q[2 * n + i]) * a / DEN
        room.append(K[j] - max(use, deep))
    require(min(room) >= 0, "real increments through depth three")
    first = first_prices(b, block, vals)
    V = [x + y for x, y in zip(cut[::2], cut[1::2])]
    later = first + [v - a - f for v, a, f in zip(V, A, first)]
    require(min(later) >= 0 and min(g) >= 0, "nonnegative later masses")
    gap = sum(k * v for k, v in zip(K, V)) - sum(x * y for x, y in zip(q, g)) + tail - Q
    c = [1 - x - tail / Q for x in g]
    require(min(c) > tail / Q, "deficit rate")
    raw = [a * (1 - x) for a, x in zip(q, g)] + [
        K[t % n] * a for t, a in enumerate(later)
    ]
    z = [int(S * raw[i]) for i in select]
    err = sum(raw) - F(sum(z), S)
    require(err >= 0, "rounding")
    powers = (1, 2, 3, 4, 1, 3)
    depth = [powers[i // n] for i in select]
    occupied = [Counter() for _ in POWER]
    inc = [0] * (4 * n)
    cross = [0] * (4 * n)
    adjusted = z.copy()

    def add(i, j, value):
        if not value:
            return
        a, y = addr[i], addr[j]
        hold = min(depth[a], depth[y])
        table = occupied[hold - 1]
        require(0 < value < 1 << 49 and a < y and (a, y) not in table, "pair rate")
        table[a, y] = value
        inc[i] += 2 * value
        if j < 4 * n:
            inc[j] += 2 * value
        elif hold == 1:
            cross[i] += 2 * value
            adjusted[a] -= 2 * value
            adjusted[y] -= 2 * value

    U = [int(S * t) for t in u]
    M = [int(S * t) for t in q]
    F0 = [int(S * t) for t in later]
    oldids = select[: len(betas)]
    for j in select:
        if j >= 4 * n:
            for i, (a, h) in B[j % n].items():
                for r in range(4 if j < 5 * n else 3):
                    k = i + n * r
                    if k in addr:
                        val = M[k] * F0[j - 4 * n] * (a if r < 3 else h)
                        add(k, j, val // (2 * S * DEN))
        else:
            for i in oldids:
                if i >= min(j, 3 * n):
                    break
                if (i % n) & (j % n):
                    continue
                val = M[i] * U[j] * betas[addr[j]]
                if i // n == j // n:
                    val = max(val, M[j] * U[i] * betas[addr[i]])
                add(i, j, val // (2 * S * DEN))
    require(
        min(adjusted) >= 0
        and all(F(x, S) <= v * (k - tail / Q) for x, v, k in zip(cross, q, c)),
        "first adjustment",
    )
    loss = 0
    for h, i in enumerate(oldids):
        available = c[i] - F(betas[h], DEN)
        require(available >= 0, "target reserve")
        supported = sum(d[h] << t for t, d in enumerate(diag))
        loss += max(0, inc[i] - supported - int(q[i] * S * available))
    fixed = 2 * sum(sum(v.values()) for v in occupied)
    cost = fee + loss + sum(sum(d) << t for t, d in enumerate(diag))
    H = F(REQUESTS[b][0], 10**6)
    cap = gap + 2 * H + tail + err
    net = F(fixed - cost, S)
    deduction = net - cap * cap * sum(F(1 << t, 1 << r) for t, r in enumerate(POWER))
    print("Restriction", b, "rows", len(z), "sign room lower", fmt(min(room), False))
    print(
        "Mixed gap upper",
        fmt(gap),
        "cap upper",
        fmt(cap),
        "price lower",
        fmt(net, False),
    )
    print(
        "Final deduction lower",
        fmt(deduction, False),
        "allowance",
        fmt(H),
        "separation lower",
        fmt(deduction - gap - H, False),
        flush=True,
    )
    require(cap >= 0 and deduction > gap + H, "positive separation")
    collected = Counter()
    for t in (2, 1, 0):
        collected.update(occupied[t])
        d = diag[t].copy()
        mat = collected.copy()
        for i, j, v in terms[t]:
            if depth[i] <= t or depth[j] <= t:
                continue
            if i == j:
                d[i] += 2 * v
            else:
                mat[min(i, j), max(i, j)] += v
        live = [i for i, k in enumerate(depth) if k > t]
        layer(folder, exe, t, mat, d, adjusted if not t else z, live, dense)
    return H


def run(folder, alt, dense):
    exe = build_checker(folder, Initial(43, HERE / "support43.txt"), dense, True)
    for b in REQUESTS:
        if b == 70:
            block = Initial(31)
            Q0, _, rows = setup(folder)
            raw = cofactor_prices(rows)
            q, W, ms = restricted(b)
            Q = q[-1]
            tail = TAIL * Q / Q0[-1]
        else:
            require(b == 74, "even restrictions")
            block = Initial(37)
            params, rows = profile()
            require(rows[0][0] == 37 and rows[1][0] == 41, "initial primes")
            rows = rows[1:]
            (folder / "deltas.txt").write_text(
                " ".join(map(str, params["deltas_num"][1:])), encoding="ascii"
            )
            (folder / "density.txt").write_text(
                str(int(S * prod(F(p - 1, p) for p in block.odd))), encoding="ascii"
            )
            Q, W, _, ms = weights(block)
            tail = extension(folder, alt)
        vals = ordinary(folder, alt, block)
        [(key, cut)] = list(corrections(folder, alt, [b], block))
        require(key == b, "chain output")
        H = comparison(b, block, (Q, W, ms), vals, cut, tail, folder, exe, dense)
        total = price_count(rows, block, W, H) if b == 74 else count(b, q, H, raw)[0]
        print("Multiple", b, "count", total, flush=True)
        require(total >= REQUESTS[b][1], "requested row count")
    print("PASS original multiples from the three-level completion")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-completed-") as tmp:
        run(Path(tmp), args.alternate, args.dense)
