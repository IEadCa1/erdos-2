"""Group all smooth divisors into a single charge per rough part."""

from tempfile import TemporaryDirectory
import os
import subprocess
from math import isqrt
from baseline import S, HERE, F, Path, prod, P, require, fmt
from census import profile, DEN
from count_base import mass_table, scalar
from scalar import initial, S as BIG

R = 128
POWER = 38 * R


def tables(tmp, rows, weights, limit):
    mean, _m3, dist = initial(P, weights)
    exact = sum(
        w * prod(F(2 * p - 1, p * (p - 1)) if t >> j & 1 else F(p - 1, p) for j, p in enumerate(P))
        for t, w in enumerate(weights)
    )
    require(F(mean, BIG) >= exact, "moment")
    # Each entry includes tau and W. Any omitted moment is charged in full
    # when forming the upper bound on a rough group's conditional price.
    old = [(h, h * x * S // BIG) for h, x in dist.items() if h <= 100000 and h * x * S >= BIG]
    masses = []
    for i in range(POWER + 3 * R + 1):
        num = (S**R) << i
        v = num >> POWER
        for j in range(7):
            v = isqrt(v)
        require(v**R << POWER <= num < (v + 1) ** R << POWER, "price grid")
        masses.append(min(7 * S, v))
    early = [(p, v * (DEN // b)) for p, v, b in rows if p <= limit and DEN % b == 0]
    require(len(early) == sum(1 for p, a, b in rows if p <= limit), "rates")
    with (tmp / "parts.txt").open("w", encoding="ascii") as f:
        print(len(early), len(old), -(-exact * S // 1), file=f)
        print(*masses, file=f)
        for h, x in old:
            print(h, x, file=f)
        for p, a in early:
            num = (p * (DEN - a)) ** R
            shift = (num // DEN**R).bit_length() - 1
            require((DEN**R << shift) <= num < (DEN**R << (shift + 1)), "rank")
            print(p, a, shift, file=f)
    return len(early), early[-1][0]


def parts(tmp, rows, weights, limit):
    n, p = tables(tmp, rows, weights, limit)
    prog = tmp / "parts"
    subprocess.run(
        [
            os.environ.get("CXX", "g++"),
            "-O3",
            "-std=c++17",
            "-ftrapv",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-D_GLIBCXX_ASSERTIONS",
            str(HERE / "rough.cpp"),
            "-o",
            str(prog),
        ],
        cwd=tmp,
        check=True,
    )
    raw = subprocess.check_output([str(prog)], cwd=tmp, text=True).splitlines()
    print(raw[0], flush=True)
    require(raw[0].endswith(f"stages {n} last {p}"), "horizon")
    records = [tuple(map(int, r.split())) for r in raw[1:]]
    require([r[0] for r in records] == list(range(19, 2, -1)), "degree")
    val = 0
    for d, x, z in records:
        val += x
        require(x >= 0 and z == val, "subtotal")
    return {d: F(z, S) for d, x, z in records}


def counts(sums, gap):
    penalty = F(1, 1 << 38)
    for j in (4, 3):
        count = -(-(sums[j] - gap) // penalty)
        print("Rough degree >=", j, "price lower", fmt(sums[j], False), "different rough parts", count)
    return count


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor

    params, rows = profile()
    Q, _, weights, _ = mass_table()
    with TemporaryDirectory(prefix="c90-parts-") as d, ThreadPoolExecutor(1) as executor:
        tmp = Path(d)
        task = executor.submit(parts, tmp, rows, weights, 750000)
        gap = scalar(tmp, params, rows, Q, weights) - Q[-1]
        print("Scalar gap upper", fmt(gap), flush=True)
        from residual import saving

        sums = task.result()
        bonus = saving(tmp, rows, weights, True, 750000)
        print("Gap after joint saving upper", fmt(gap - bonus))
        require(counts(sums, gap - bonus) > 2500000000, "size bound")
        print("PASS under the analytic reduction.")
