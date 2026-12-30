"""Omit a prime from the later comparison at minimum 10001.

Rebuild all finite tables. The one-prime test also yields a family
of mixed divisibility tests by interpolation on the old roots.
See AXES.md. The computations never use input logs.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import (
    HERE,
    UPSTREAM,
    S,
    build,
    c,
    elementary_checks,
    fmt,
    mid_tail,
    require,
    schedule,
)
from extended import change
from initial import STANDARD
from spread import mask

K = 10001
SMALL = (37, 41, 43, 47, 53, 59, 61)
TAIL = F(1219, 10**6)
SCALE = 10**16
END = 30000


def setup(folder):
    rows = list(schedule(c))
    elementary_checks(rows)
    early = [p for p, _, _ in rows if p <= 239999]
    require(
        len(early) == 21210
        and early[:10] == list(SMALL) + [67, 71, 73]
        and c["P_R"] == 239999
        and list(STANDARD.primes) == c["P0"],
        "prime schedule",
    )
    require(
        max(F(b, b - a) for _, a, b in rows) <= F(21, 10)
        and F(c["delta_tail_den"], c["delta_tail_den"] - c["delta_tail_num"])
        <= F(21, 10),
        "uniform distortion rate",
    )
    Q, weights = STANDARD.law(K)
    _, a, b = mid_tail(c, weights, rows)
    require(0 < a + b < TAIL, "ordinary scalar tail")
    print("Full tail upper", fmt(a + b), "cap", fmt(TAIL), flush=True)
    (folder / "deltas.txt").write_text(
        " ".join(map(str, c["deltas_num"])), encoding="ascii"
    )
    density = int(S * prod(F(p - 1, p) for p in STANDARD.odd))
    (folder / "density.txt").write_text(str(density), encoding="ascii")
    return Q, weights, rows


def compile_omission(folder, alternate, upper=True):
    # Do read the omitted rate to preserve the order of all subsequent ones.
    if not alternate:
        source = change(
            (UPSTREAM / "tower.cpp").read_text(),
            [
                ("int K;", "int K, omit;", 1),
                ("listp.push_back", "if(i!=omit)listp.push_back", 1),
                ("listp.size()==21210", "listp.size()==(omit ? 21209U : 21210U)", 1),
                ("ok(argc==2);K=", "ok(argc==3);omit=stoi(argv[2]);K=", 1),
            ],
        )
        flags = [] if upper else ["-DLOWER"]
    else:
        core = change(
            (UPSTREAM / "discount.cpp").read_text(),
            [
                ("int K;", "int K, omit;", 1),
                ("P.emplace_back(p,v);", "if(p!=omit) P.emplace_back(p,v);", 1),
                ("P.size()==21210", "P.size()==(omit ? 21209U : 21210U)", 1),
            ],
        )
        source = change(
            (HERE / "alternate.cpp").read_text(),
            [
                ('#include "../../dyadic/proofs/discount.cpp"', core, 1),
                ("test(argc==2);K=", "test(argc==3);omit=stoi(argv[2]);K=", 1),
            ],
        )
        flags = ["-Wno-return-type"] + (["-DUPPER_PRICE"] if upper else [])
    name = "omit_hi" if upper else "omit_lo"
    target = folder / (name + ".cpp")
    target.write_text(source, encoding="utf-8")
    return build(folder, name, target, flags)


def table(folder, program, omitted, alternate, upper=True):
    require(omitted in (0, *SMALL, 67, 71, 73), "known coordinate")
    raw = check_output([str(program), str(K), str(omitted)], cwd=folder, text=True)
    header, *data = [list(map(int, row.split())) for row in raw.splitlines()]
    if alternate:
        require(header.pop() > 0, "complementary states")
    _, unit, slope, depth, flag = header
    require(
        (unit, depth, flag) == (10**11, 28, int(not upper))
        and slope > 0
        and len(data) == 1024
        and all(len(row) == 29 * (1 + int(upper)) and min(row) >= 0 for row in data),
        "root table",
    )
    return header, data


def upper_integrals(top):
    (_, unit, slope, d, _), rows = top
    out = []
    for mean, v in zip(STANDARD.moments(), rows):
        a = [((r + 1) * mean * slope - v[d + 1 + r]) / unit for r in range(d + 1)]
        # The last entry includes the sum of all terms beyond d.
        require(min(a) >= 0, "root upper bounds")
        out.append(
            [x / (2 << r) for r, x in enumerate(a)]
            + [mean * slope * (d + 3) / (unit * (2 << d))]
        )
    return out


def chord(weights, whole, without, j):
    """Omit 2^j*p. Full multiplier j/(e+1) when e>=j."""
    score = F()
    for t, (row, short) in enumerate(zip(whole, without)):
        for e, (u, v) in enumerate(zip(row, short)):
            a = F(min(e + 1, j), e + 1)
            # e=29 denotes the first-moment remainder over e>=29.
            # The displayed fraction dominates the true fraction there.
            # If the numerical upper bounds happen to be reversed, the
            # larger one is still valid.
            score += weights[2 * t + int(e > 0)] * (v + a * max(0, u - v))
    return score


def cap_list(Q, rows, p, odd=False, all_rows=False):
    """Prices on a fixed first digit, or on one whole real column.

    A whole column's price is 1/p of its conditional price when the
    p-axis is uniform. In the 2^j*p tests p can still be distorted.
    """
    rates = {q: F(b, b - a) for q, a, b in rows if q <= END}
    # At most two other prime factors can occur below END.
    tail = max(F(21, 10) ** 2 / END, F(21, 10) ** 3 / (37 * 41 * 43))
    if all_rows:
        tail *= rates[p]
    limit = -(-tail * SCALE // 1)
    numbers = []
    for d in range((K - 1) // p + 1, END + 1):
        v = d
        for q in STANDARD.primes:
            while v % q == 0:
                v //= q
        support = mask(d // v)
        val = Q[(2046 if odd else 2047) & ~support] / d
        while v % p == 0:
            v //= p
        if all_rows:
            val *= rates[p]
        q = 37
        while q * q <= v:
            if v % q == 0:
                val *= rates[q]
                while v % q == 0:
                    v //= q
            q += 2
        if v > 1:
            val *= rates[v]
        numbers.append((d, -(-val * SCALE // 1)))
    return numbers, limit


def least(prices, cap, x):
    """Number of distinct columns needed to exceed x, with upward prices."""
    if x <= 0:
        return 0
    remain = x * SCALE
    used = 0
    for v in sorted(prices, reverse=True):
        if v <= cap:
            break
        remain -= v
        used += 1
        if remain < 0:
            return used
    return used + int(remain // cap) + 1


def counts(Q, rows, p, pressure, odd=False):
    nums, limit = cap_list(Q, rows, p, odd)
    w = [x for _, x in nums]
    per = least(w, limit, pressure)
    total = max(p * per, least(w, limit, p * pressure))
    print(
        "Member",
        p,
        "pressure above",
        fmt(pressure, False),
        "each residue",
        per,
        "total multiples",
        total,
        flush=True,
    )
    return per, total


def mixed(Q, weights, rows, whole, without, p):
    nums, limit = cap_list(Q, rows, p, all_rows=True)
    gap = Q[-1] - chord(weights, whole, without, 1) - TAIL
    amount = least([v for i, v in nums if i % 2 == 0], limit, p * gap)
    print("Joint multiple", 2 * p, "pressure above", fmt(gap, False), "rows", amount)
    return amount


def parity_test(folder, alt, high, weights):
    """Use the total parity payment instead of also applying a matrix."""
    from haar import geometry, parity_vector
    from incidence import DELTA, profile
    from neighbors import credit

    params, rows = profile()
    (folder / "deltas.txt").write_text(
        " ".join(map(str, params["deltas_num"])), encoding="ascii"
    )
    ps = [r for r in rows if r[0] != 67]
    require(len(ps) == len(rows) - 1, "one omitted rate")
    _, a, b = mid_tail(params, weights, ps)
    cap = F(1224, 10**6)
    require(0 < a + b < cap, "tail omitting 67")
    print("Tail after omitting 67 upper", fmt(a + b), "cap", fmt(cap))
    low = compile_omission(folder, alt, False)
    top = table(folder, high, 67, alt)
    bottom = table(folder, low, 67, alt, False)
    data = STANDARD.tables(K, top, bottom, cap)
    budget = [0] * (4 * STANDARD.size)
    _, model, _, q, _, _, z, R, extra, gap, prices = geometry(
        K, 3, data, budget, STANDARD, "all-odd", False, uncovered=DELTA
    )
    gap += DELTA
    R += 2 * DELTA
    print("Allowance on the missed set for 67", fmt(DELTA))
    terms = {(i, j): h for t, i, j, h in prices if t == 0 and j >= len(q)}
    adjusted = parity_vector(K, STANDARD, data, model, q, z, terms)
    amount = credit(K, STANDARD, data, model, q, z, adjusted, terms, R)
    print("Odd contributions at 67 lower", fmt(extra, False))
    print("Endpoint without 67 upper", fmt(1 + gap - extra - amount), flush=True)
    require(extra + amount > gap, "omission of 67")


def run(folder, alt):
    Q, weights, rows = setup(folder)
    high = compile_omission(folder, alt)
    whole = upper_integrals(table(folder, high, 0, alt))
    expected = ((11, 839), (8, 605), (7, 503), (5, 341), (3, 170), (1, 61), (1, 61))
    for p, (n, m) in zip(SMALL, expected, strict=True):
        without = upper_integrals(table(folder, high, p, alt))
        pressure = Q[-1] - chord(weights, whole, without, 0) - TAIL
        require(pressure > 0, "prime not forced")
        if p in (59, 61):
            require(
                pressure > F(542 if p == 59 else 319, 100000), "input for pair test"
            )
        per, total = counts(Q, rows, p, pressure)
        require(per >= n and total >= m, "whole-prime quotas")
        if p in (37, 41):
            combined = mixed(Q, weights, rows, whole, without, p)
            require(combined >= (63 if p == 37 else 2), "chord quotas")
    parity_test(folder, alt, high, weights)
    print("PASS under the omitted-axis comparison for primes 37 through 67")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-axis-") as tmp:
        run(Path(tmp), args.alternate)
