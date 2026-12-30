"""Late moduli below the table cutoff, inserted in descending order.

For each individual modulus, earlier additions are already present.
See TRIADIC.md for the measure and the conditional scalar estimate.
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

FIRST = 12442
MORE = F(378, 10**6)
PROBE_SCALE = 1 << 54
LAW_SCALE = 1 << 104


def valuation(n, p):
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count


def depth_cap(p):
    if p <= 67:
        return 84
    if p < 200:
        return 128
    if p < 300:
        return 160
    if p < 1000:
        return 320
    return 1024


def profile(ops, div, square, end):
    """Sublaw with exact divisors through div-1 in the first segment.

    After all forced factors and all primes below div, larger primes
    change the divisor count without affecting either short exclusion.
    Process their product independently. Lost mass is charged at the cap.
    """
    state = {(1, (1,) if div > 1 else ()): LAW_SCALE}
    large = []
    for p, cost in sorted(ops, key=lambda x: div % x[0] != 0):
        exponent = valuation(div, p)
        a, b = cost.numerator, cost.denominator
        if not exponent and p >= div:
            large.append((p, a, b))
            continue
        new = defaultdict(int)
        for (h, ds), mass in state.items():
            if not exponent:
                new[h, ds] += mass * (p * b - a) // (p * b)
            part = mass * a * (p - 1) // (p * p * b)
            power = p
            active = ds
            for v in range(2, end // h + 1):
                if part == 0:
                    break
                if power < div:
                    active = active + tuple(r * power for r in ds if r * power < div)
                if v > exponent:
                    new[h * v, active] += part
                power *= p
                part //= p
        state = new

    law = [0] * (end + 1)
    law[1] = LAW_SCALE
    for p, a, b in large:
        updated = [0] * (end + 1)
        for h, mass in enumerate(law):
            if not mass:
                continue
            updated[h] += mass * (p * b - a) // (p * b)
            part = mass * a * (p - 1) // (p * p * b)
            v = 2 * h
            while v <= end and part:
                updated[v] += part
                v += h
                part //= p
        law = updated

    result = defaultdict(int)
    for (h, ds), mass in state.items():
        count = sum(v <= square for v in ds)
        for mult in range(1, end // h + 1):
            part = mass * law[mult] // LAW_SCALE
            if part:
                result[h * mult, len(ds), count] += part
    return result


def charge(new, p, table, block, rows):
    ops = [(q, F(1)) for q in block.primes] + [
        (q, F(b, b - a)) for q, a, b in rows if 43 < q < p
    ]
    require(all(1 <= z < q for q, z in ops) and block.last == 43, "rates")
    _, a, b = next(r for r in rows if r[0] == p)
    delta = F(a, b)
    cc = 1 / (1 - delta)
    div = new // p
    square = (new - 1) // (p * p)
    require(p * div == new and square < div and 43 < p and p**3 > new, "pure stage")
    exps = [valuation(div, q) for q, _ in ops]
    require(prod(q**e for e, (q, _) in zip(exps, ops)) == div, "earlier factors")
    total = prod((cost / q**e for e, (q, cost) in zip(exps, ops) if e), start=F(1))
    data = profile(ops, div, square, depth_cap(p))

    lam, *grid = table
    require(
        0 < lam < 256
        and len(grid) == 2048
        and all(0 <= x <= lam * h for h, x in enumerate(grid, 1)),
        "scalar grid",
    )
    leftover = total - F(sum(data.values()), LAW_SCALE)
    require(0 <= leftover <= 1 and min(data.values()) > 0, "earlier sublaw")
    answer = leftover * cc / p
    step = F(1, p)
    by_height = {}
    for (h, d, t), mass in data.items():
        # All multiples already allowed here are strictly above new.
        base = F(h, p - 1) - (d + 1) * step - t * step * step
        require(base >= 0 and h > d >= t >= 0, "pure counts")
        if h not in by_height:
            by_height[h] = grid[2 * h - 1] * F(p - 1, p * p) + lam * h * F(
                3 * p - 2, (p - 1) * p * p
            )
        B = by_height[h]

        def phi(u, B=B):
            return max(B / (1 - min(delta, u)), cc * (u + B - delta))

        inc = phi(base + step) - phi(base)
        require(0 <= inc <= cc * step, "price slope")
        answer += F(mass, LAW_SCALE) * inc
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
    exe = build(
        tmp, "additional", HERE / "suffix.cpp", ["-DEXTRA_COLUMNS", "-DTHROUGH_12442"]
    )
    width, base = (2048, 256) if coarser else (4096, 512)
    print("Additional probes grid", width, base, flush=True)
    out = check_output(
        [str(exe), str(STANDARD_RATES), str(width), str(base)], cwd=tmp, text=True
    )
    header, *body = [s.split() for s in out.splitlines()]
    require(
        header[0] == "Sieve"
        and header[1:3] == ["98222287", "2833551430"]
        and int(header[-1]) == PROBE_SCALE,
        "supplement grid",
    )
    require(K == 12465 and FIRST == 12442, "cutoff and insertion list")
    stages = {
        m: max(p for p, _, _ in rows if p <= m and m % p == 0)
        for m in range(12462, FIRST - 1, -1)
    }
    ordered = sorted(set(stages.values()), reverse=True)
    require(len(ordered) == len(body) and max(ordered) < 239999, "all price probes")
    lookup = {}
    for p, row in zip(ordered, body, strict=True):
        require(row[:2] == ["Probe", str(p)], "probe prime")
        lookup[p] = [F(int(x), PROBE_SCALE) for x in row[2:]]
    cost = sum(charge(m, p, lookup[p], block, rows) for m, p in stages.items())
    print("Additional column charges upper", fmt(cost), "cap", fmt(MORE), flush=True)
    require(cost < MORE, "column prepayment")
    print("PASS additional insertions at the final primes")
    return MORE


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--coarser", action="store_true")
    flags = ap.parse_args()
    with TemporaryDirectory(prefix="c90-insertions-") as d:
        extra_columns(Path(d), Initial(43), flags.coarser)
