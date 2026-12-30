"""Bound the number of original multiples of 74 at minimum 10001.

Move 37 into the initial block. The odd-only base is then unchanged by
deletion of the multiples of 2*37. Its lower table pays the assignment
term. The upper table uses the chain substitution. See INCIDENCE.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from axis_prices import END, SCALE, K, least
from baseline import S, build, fmt, mid_tail, require, sub
from chains import corrections, sources
from extended import change
from incidence import MAXRATE, profile
from initial import Initial
from mixed_axes import DEN, coefficients


def weights(block):
    """Remove all and only the even allowances involving 37."""
    bit = 1 << (len(block.odd) - 1)
    Q = block.law(K)[0]
    W = Q[::2][::-1]
    even = block.masses(K, 0)[1]
    allowed = [x if not i & bit else F() for i, x in enumerate(even)]
    updated = Q.copy()
    for n in range(block.size):
        if n & bit:
            updated[2 * n + 1] = Q[2 * n] - sum(
                allowed[s] * Q[2 * (n ^ s)] for s in sub(n)
            )
    require(all(a <= b <= 1 for a, b in zip(Q, updated)), "larger avoidance")
    official = []
    for t in range(len(updated)):
        d = t ^ (len(updated) - 1)
        x = updated[d]
        prob = F(1)
        for j, p in enumerate(block.primes):
            if t >> j & 1:
                break
            prob *= F(p - 1, p)
            x -= (updated[d ^ (1 << j)] - updated[d]) / (p * prob)
        official.append(x)
    require(0 < min(official) <= max(official) <= 1, "positive tail weights")
    masses = [
        [x if not i & bit else F() for i, x in enumerate(row)]
        for row in block.masses(K, 3)[1:]
    ]
    require(
        [sum(row) for row in zip(*masses)] == allowed
        and sum(x * w for x, w in zip(allowed, W)) == W[0] - updated[-1],
        "even assignment identity",
    )
    return updated[-1], W, official, masses


def odd_base(folder, alternate):
    direct, discount, interface = sources(True)
    if alternate:
        source = change(
            interface, [('#include "../../dyadic/proofs/discount.cpp"', discount, 1)]
        )
        flags = ["-Wno-return-type"]
    else:
        source = direct
        flags = ["-DLOWER"]
    path = folder / "base.cpp"
    path.write_text(source, encoding="utf-8")
    exe = build(folder, "base", path, flags)
    header, *lines = [
        list(map(int, row.split()))
        for row in check_output([str(exe), str(K)], cwd=folder, text=True).splitlines()
    ]
    if alternate:
        require(header.pop() > 0, "other state count")
    require(
        len(lines) == 2048
        and len(header) == 5
        and header[1] == 10**11
        and header[3:] == [28, 1]
        and all(len(x) == 29 and min(x) >= 0 for x in lines),
        "base table",
    )
    return [F(x[0], header[1]) for x in lines]


def assigned(W, masses, block, lower, tail, Q):
    # K_J and B_Ji are computed with the restricted shallow price data.
    m1, m2, m3, m4 = masses
    shallow = [w * (2 * a + 4 * b + 8 * c) for w, a, b, c in zip(W, m1, m2, m3)]
    rates, terms = coefficients(block, W, shallow, False)
    low = [F()] * block.size
    high = [F()] * block.size
    for y, row in zip(lower, terms):
        for i, (u, v) in row.items():
            low[i] += y * u / DEN
            high[i] += y * v / DEN
    require(max(max(low), max(high)) + tail / Q <= 1, "old deficit retained")
    gain = sum(
        w * (a * (x + y + z) + b * u)
        for w, a, b, x, y, z, u in zip(W, low, high, m1, m2, m3, m4)
    )
    return rates, gain


def price_count(rows, block, W, amount):
    cap = [F(1, t) for t in range(1, END + 1)]
    for q, a, b in rows:
        if q > END:
            break
        for t in range(q, END + 1, q):
            cap[t - 1] *= F(b, b - a)
    masks = [1 << (len(block.odd) - 1)] * (END + 1)
    for i, p in enumerate(block.odd):
        for t in range(p, END + 1, p):
            masks[t] |= 1 << i
    values = [
        -(-SCALE * cap[t - 1] * W[masks[t]] // 1)
        for t in range((K - 1) // 74 + 1, END + 1)
    ]
    tail = max(MAXRATE**2 / END, MAXRATE**3 / (41 * 43 * 47))
    return least(values, -(-SCALE * tail // 1), 74 * amount)


def run(folder, alternate):
    block = Initial(37)
    params, rows = profile()
    require(rows[0][0] == 37 and rows[1][0] == 41, "move 37 into the old set")
    params = dict(params, P0=list(block.primes))
    rows = rows[1:]
    (folder / "deltas.txt").write_text(
        " ".join(map(str, params["deltas_num"][1:])), encoding="ascii"
    )
    (folder / "density.txt").write_text(
        str(int(S * prod(F(p - 1, p) for p in block.odd))), encoding="ascii"
    )
    Q, W, official, masses = weights(block)
    print("Avoidance without 74 lower", fmt(Q, False), flush=True)
    _, mid, last = mid_tail(params, official, rows)
    require(mid + last < F(1324, 10**6), "tail with 37 old")
    tail = F(1324, 10**6)
    print("Restricted tail upper", fmt(mid + last), "common cap", fmt(tail), flush=True)
    [(b, prices)] = list(corrections(folder, alternate, [74], block))
    require(b == 74, "right group")
    lower = odd_base(folder, alternate)
    rates, gain = assigned(W, masses, block, lower, tail, Q)
    finite = sum(q * (a + b) for q, a, b in zip(rates, prices[::2], prices[1::2]))
    pressure = Q + gain - finite - tail
    print(
        "Gross upper", fmt(finite), "odd assignment deduction lower", fmt(gain, False)
    )
    print("Pressure for multiples of 74 lower", fmt(pressure, False))
    number = price_count(rows, block, W, pressure)
    print("Original multiples of 74 lower", number)
    require(number >= 150, "multiples of 74")
    print("PASS under the mixed chain comparison, 150 or more multiples of 74")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-74-") as folder:
        run(Path(folder), args.alternate)
