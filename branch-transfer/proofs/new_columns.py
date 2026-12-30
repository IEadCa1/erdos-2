"""Six insertions at the largest prime of each modulus.

The column at 103 was already paid in the continuation calculation.
Each further payment assumes the preceding columns are present.
See TRIADIC.md for the common bounds and order of operations.
"""

from argparse import ArgumentParser
from collections import defaultdict
from math import prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, F, build, c, elementary_checks, fmt, require, schedule
from continuation import STANDARD_RATES, K
from initial import Initial

MORE = F(102, 10**6)
FACTORS = {
    12462: (67, (2, 3, 31)),
    12461: (733, (17,)),
    12460: (89, (2, 2, 5, 7)),
    12459: (4153, (3,)),
    12458: (6229, (2,)),
    12457: (12457, ()),
}
UNIT = 1 << 54


def histories(ops, factors):
    """Uniform forced factors, followed by the remaining independent laws."""
    groups = defaultdict(F)

    def visit(i, h, divisors, weight):
        if i == len(ops):
            groups[h, len(divisors)] += weight
            return
        p, z = ops[i]
        if p not in factors:
            visit(i + 1, h, divisors, weight * (1 - z / p))
        expanded = divisors
        mass = weight * z * (p - 1) / (p * p)
        power = p
        for d in range(2, 54 // h + 1):
            expanded = expanded + [
                r * power for r in divisors if r * power < prod(factors)
            ]
            if d > factors.count(p):
                visit(i + 1, h * d, expanded, mass)
            power *= p
            mass /= p

    visit(0, 1, [1], F(1))
    return groups


def height_law(ops, factors, end=1024):
    """Lower sublaw of the divisor count, charging discarded mass in full."""
    scale = 1 << 100
    mass = [0] * (end + 1)
    mass[1] = scale
    for p, z in ops:
        a, b = z.numerator, z.denominator
        new = [0] * (end + 1)
        for h, v in enumerate(mass):
            if not v:
                continue
            if p not in factors:
                new[h] += v * (p * b - a) // (p * b)
            part = v * a * (p - 1) // (b * p * p)
            next_h = h * 2
            while next_h <= end and part:
                if next_h // h > factors.count(p):
                    new[next_h] += part
                part //= p
                next_h += h
        mass = new
    return {(h, 0): F(v, scale) for h, v in enumerate(mass) if v}


def charge(new, table, block, rows):
    p, factors = FACTORS[new]
    ops = [(q, F(1)) for q in block.primes] + [
        (q, F(b, b - a)) for q, a, b in rows if 43 < q < p
    ]
    require(all(1 <= c < q for q, c in ops) and block.last == 43, "rates")
    _, a, b = next(r for r in rows if r[0] == p)
    delta = F(a, b)
    cc = 1 / (1 - delta)
    div = prod(factors)
    require(
        new == p * div
        and all(t in block.primes for t in factors)
        and (K - 1) // p == div
        and K == 12465,
        "single additional modulus",
    )
    if p < 100:
        require(
            (K - 1) // (p * p) == (2 if p == 67 else 1) and 2 in factors and p**3 > K,
            "second power",
        )
        ops.sort(key=lambda t: t[0] not in factors)
        data = histories(ops, factors)
    else:
        require(p * p > K, "no second power exclusion")
        data = height_law(ops, factors)
    lam, *grid = table
    require(
        0 < lam < 256
        and len(grid) == (108 if p < 100 else 2048)
        and all(0 <= x <= lam * h for h, x in enumerate(grid, 1)),
        "scalar envelope",
    )
    leftover = F(1, div) - sum(data.values())
    require(0 <= leftover < 1 and min(data.values()) > 0, "early multiplier law")
    answer = leftover * cc / p
    step = F(1, p)
    for (h, d), amount in data.items():
        # For 67 and 89 subtract all the exact first and second power
        # exclusions. At larger primes remove just the extra row from a
        # full scalar load. Convexity in this load gives an upper charge.
        pure = F(h, p - 1) - (d + 1) * step - ((K - 1) // (p * p)) * step * step
        require(pure >= 0, "pure load")
        B = grid[2 * h - 1] * F(p - 1, p * p) + lam * h * F(3 * p - 2, (p - 1) * p * p)

        def phi(x, B=B):
            return max(B / (1 - min(delta, x)), cc * (x + B - delta))

        shock = phi(pure + step) - phi(pure)
        require(0 <= shock <= cc * step, "shock bound")
        answer += amount * shock
    print(
        "Modulus",
        new,
        "prime",
        p,
        "classes",
        len(data),
        "remaining probability upper",
        fmt(leftover),
        "charge upper",
        fmt(answer),
        flush=True,
    )
    return answer


def extra_columns(tmp, block, coarser):
    params = dict(
        c, deltas_num=list(map(int, STANDARD_RATES.read_text(encoding="ascii").split()))
    )
    rows = list(schedule(params))
    elementary_checks(rows)
    require(
        params["P_R"] == 239999
        and params["mid_breaks"][:2] == [500000, 1500000]
        and params["mid_deltas_num"][:2] == [4500, 4288]
        and params["mid_deltas_den"] == 10000,
        "shared rates",
    )
    exe = build(tmp, "extra-columns", HERE / "suffix.cpp", ["-DEXTRA_COLUMNS"])
    width, base = (2048, 256) if coarser else (4096, 512)
    print("Additional probes grid", width, base, flush=True)
    out = check_output(
        [str(exe), str(STANDARD_RATES), str(width), str(base)], cwd=tmp, text=True
    )
    header, *body = [s.split() for s in out.splitlines()]
    require(
        header[0] == "Sieve"
        and header[1:3] == ["98222287", "2833551430"]
        and int(header[-1]) == UNIT
        and len(body) == len(FACTORS),
        "supplement grid",
    )
    data = {}
    require(
        tuple(FACTORS) == tuple(range(12462, 12456, -1)),
        "coverage of the full interval",
    )
    primes = sorted((v[0] for v in FACTORS.values()), reverse=True)
    require(len(set([103] + primes)) == len(primes) + 1, "distinct later primes")
    for p, row in zip(primes, body, strict=True):
        require(row[:2] == ["Probe", str(p)], "scalar price probe")
        data[p] = [F(int(v), UNIT) for v in row[2:]]
    result = sum(charge(m, data[p], block, rows) for m, (p, _) in FACTORS.items())
    print("Six further column charges upper", fmt(result), "cap", fmt(MORE))
    require(0 < result < MORE, "additional charge")
    print("PASS six further insertions with earlier columns retained", flush=True)
    return MORE


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--coarser", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-extra-columns-") as path:
        extra_columns(Path(path), Initial(43), args.coarser)
