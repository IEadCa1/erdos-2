"""Independent enumeration of the integer bounds on a finite prime range."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, build, require
from box_prices import BOXES
from count_cuts import UNIT, D, Initial, lower_count
from extended import change

LIMIT = 243
BUDGETS = (1, 10**8, 10**10, 10**12, 10**14, 10**16)


def run(folder):
    # Keep the modulus thresholds and the full depth, decrease only
    # the range of smooth roots, then compare against explicit lists.
    src = change(
        (HERE / "box_counts.cpp").read_text(),
        [("Top=10000000", f"Top={LIMIT}", 1), ("roots>10000", "roots>20", 1)],
    )
    path = folder / "compare.cpp"
    path.write_text(src)
    exe = build(folder, "compare", path)
    primes = [p for p in range(47, 200) if all(p % d for d in range(2, p))]
    subset = {47, 53, 59, 103, 197}
    profiles = [
        (
            p,
            60001 + p * 517,
            [(UNIT // (3 + i % 6) if p in subset else 0) for i in range(106)],
        )
        for p in primes
    ]
    costs = [
        [(5483 * i + v) % D for v in (811111, 129999, 397000, 881121)]
        for i in range(8192)
    ]
    data = [*BUDGETS]
    for x in costs:
        data.extend(x)
    for p, u, d in profiles:
        data.extend([p, u, *d])
    out = check_output(
        [str(exe)], text=True, cwd=folder, input=" ".join(map(str, data))
    )
    head, *rows = out.splitlines()
    require(tuple(map(int, head.split()[2:])) == BOXES, "divisors")
    cases = 0
    roots = []
    for m in range(1, LIMIT + 1, 2):
        left = m
        t = 0
        for bit, p in enumerate(Initial(43).odd):
            if left % p:
                continue
            t |= 1 << bit
            while not left % p:
                left //= p
        if left == 1:
            roots.append((m, t, [i for i in range(1, m + 1) if not m % i]))
    for j in range(1, 11):
        whole = saved = num = 0
        sets = [Counter() for d in BOXES]
        ratio = Counter()
        for m, t, div in roots:
            h = len(div)
            if j * h > 105:
                continue
            price = {
                e: min(
                    costs[t][min(3, k - 1)] * (1 << (e - k)) for k in range(j, e + 1)
                )
                for e in range(j, 19)
            }
            price[19] = 0
            for p, a, scales in profiles:
                if p not in subset:
                    continue

                def term(k, cut, p=p, div=div):
                    ps = [p * r * (1 << k) for r in div]
                    return (
                        F(len(ps), p - 1)
                        - F(sum(x < cut for x in ps), p)
                        - F(sum(x * p < cut for x in ps), p * p)
                    )

                high = sum(term(k, 12362) for k in range(j))
                if high >= F(a, D):
                    continue
                low = sum(term(k, 12397) for k in range(j))
                members = []
                for e in range(j, 19):
                    low += term(e, 12397)
                    members.extend((p * d) << e for d in div if p * d << e >= 12397)
                    value = min(F(1, p), F(a, D) - high, low - F(a, D))
                    n = len(members)
                    if n < 2 or value <= 0:
                        continue
                    w = int(
                        F(
                            scales[j * h] * (2 * price[e] - price[e + 1]),
                            m * D * (2 << e),
                        )
                        * value
                    )
                    if w <= 0:
                        continue
                    num += 1
                    whole += w
                    delta = int(w * (1 - F(1, (1 << j) ** (n - 1))))
                    saved += delta
                    ratio[-(-delta // (n - 1))] += n - 1
                    centre = max(members)
                    # Find an actual predecessor in the packet, without
                    # assuming what its largest possible value should be.
                    for box, hist in zip(BOXES, sets):
                        goal, r = divmod(centre, box)
                        if (
                            not r
                            and goal in members
                            and any(y < goal and goal % y == 0 for y in members)
                        ):
                            hist[w] += 1
        line, *body = rows[(j - 1) * 7 : j * 7]
        require(
            list(map(int, line.split()[1::2]))
            == [1 << j, len(roots), num, whole, saved],
            "prices",
        )
        for cost, row in zip(BUDGETS, body, strict=True):
            pairs = lower_count(ratio, saved - cost)
            expected = [
                lower_count(f, sum(k * x for k, x in f.items()) - cost) for f in sets
            ]
            require(
                list(map(int, row.split())) == [1 << j, cost, pairs, *expected],
                "divisor-grid test",
            )
        cases += num
    require(cases > 1000, "test size")
    print(
        "Smooth roots",
        len(roots),
        "positive packets",
        cases,
        "box comparisons",
        60 * len(BOXES),
    )
    print("PASS explicit divisor sets and occupancy prices")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-box-examples-") as tmp:
        run(Path(tmp))
