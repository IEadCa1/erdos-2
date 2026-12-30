"""Small rational models for INHERITANCE.md and REUSE.md.

The examples include multiply-parented nodes, clipped parents, partial
color rows, and deliberately invalid files. No optimizer is used.
"""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from gzip import open as gzip_open
from io import StringIO
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from baseline import S, require
from inheritance import read
from initial import Initial


def dot(x, y):
    return (3 * sum(a * b for a, b in zip(x, y)) - sum(x) * sum(y)) / 2


def trim(raw, lower):
    """Fill up to one unit in component order after committing every lower bound."""
    require(
        all(0 <= x <= y for x, y in zip(lower, raw)) and sum(lower) <= 1,
        "local existence",
    )
    rest = min(F(1), sum(raw)) - sum(lower)
    out = []
    for a, b in zip(lower, raw):
        extra = min(b - a, rest)
        out.append(a + extra)
        rest -= extra
    require(rest == 0, "complete allocation")
    return out


def cuts(x, y, z, r):
    i, j, k = (1 - sum(t) for t in (x, y, z))
    require(1 - (i + j) / 2 + 2 * dot(x, y) >= 0, "strengthened pair")
    require(1 - k / 2 + dot(x, y) - dot(x, z) - dot(y, z) >= 0, "strengthened triple")
    residual = [a - r * b for a, b in zip(x, y)]
    require(min(residual) >= 0, "residual nonnegative")
    require(
        dot(residual, residual) <= (1 - r) ** 2 - (1 - r) * i + (2 * r - r * r) * j,
        "link norm",
    )
    require(1 - r - i + r * j + 2 * dot(residual, z) >= 0, "residual with a partner")


def graphs():
    rng = Random(10883)
    count = Counter()
    for colors in range(2, 8):
        for _ in range(28):
            raw = []
            kept = []
            all_links = []
            for i in range(15):
                # Every possible earlier node is allowed to be a parent.
                nums = [rng.randint(0, 20) for _ in range(i)]
                scale = max(1, sum(sorted(nums, reverse=True)[:colors]))
                rates = [F(j, scale) for j in nums]
                count["overfull"] += int(sum(rates) > 1)

                def maxima(items, rates=rates, colors=colors):
                    return [
                        max((row[c] * r for row, r in zip(items, rates)), default=F())
                        for c in range(colors)
                    ]

                before = [x + F(rng.randint(0, 6), 6 * colors) for x in maxima(raw)]
                after = trim(before, maxima(kept))
                count["clipped"] += int(sum(before) > 1)
                require(sum(after) == min(1, sum(before)), "exact trimmed total")
                all_links.extend((i, j, r) for j, r in enumerate(rates) if r > 0)
                raw.append(before)
                kept.append(after)
            totals = list(map(sum, zip(*kept)))
            common = min(totals)
            scaled = [
                [v * common / m if m else F() for v, m in zip(row, totals)]
                for row in kept
            ]
            require(all(m == common for m in map(sum, zip(*scaled))), "balance")
            for i, j, r in all_links:
                require(
                    all(a >= r * b for a, b in zip(scaled[i], scaled[j])), "inheritance"
                )
                count["links"] += 1
                if colors == 3:
                    k = next(t for t in range(15) if t not in (i, j))
                    cuts(scaled[i], scaled[j], scaled[k], r)
                    count["trits"] += 1
        # A star: distinct full parents force slightly too much at the center.
        r = F(2, 2 * colors - 1)
        laws = [[int(j == i) for j in range(colors)] for i in range(colors)]
        forced = [max(row[c] * r for row in laws) for c in range(colors)]
        require((colors - 1) * r <= 1 < sum(forced), "largest q is necessary")
    # Independent proportional trimming can erase an obligatory color.
    parent = [F(1), F(0), F(0)]
    before = [F(1, 2), F(1), F(0)]
    after = trim(before, [x / 2 for x in parent])
    require(
        before[0] / sum(before) < after[0] == F(1, 2), "proportional counterexample"
    )
    require(min(count.values()) > 0, "test coverage")
    print(
        "Graph links",
        count["links"],
        "three-color local tests",
        count["trits"],
        "rows clipped",
        count["clipped"],
        "incoming sums above one",
        count["overfull"],
    )


def mutations():
    block = Initial(43)
    with TemporaryDirectory(prefix="test-inheritance-") as temp:
        path = Path(temp) / "test.gz"

        def test(fracs, child=7, cap=S // 100, fee=2000, idx=2):
            headers = ["C90-inherit-1 4 0 0 3 1"]
            mask = [3, 5, 6, child]
            sizes = [S // 4] * 3 + [cap]
            text = headers + [f"1 {t} {w} 100" for t, w in zip(mask, sizes)]
            text += [f"3 {j} {v} 1000000" for j, v in enumerate(fracs)]
            text += [f"0 {idx} {fee}"]
            with gzip_open(path, "wt", encoding="ascii") as f:
                f.write("\n".join(text) + "\n")
            with redirect_stdout(StringIO()):
                return read(
                    path,
                    block,
                    [80] * 4096,
                    [F(1)] * 4096,
                    {(1, x): F(w, S) for x, w in zip(mask, sizes)},
                    F(1),
                )

        valid = (300, 300, 400)
        _, _, diag, mat = test(valid)
        require(diag == [90100, 90100, 160100, 3000100], "norm expansion")
        require(
            mat[0, 3] == -300000 and mat[2, 3] == -402000 and mat[0, 2] == 600,
            "residual expansion",
        )
        errors = [
            ((300, 300, 401), {}),
            (valid, {"child": 9}),
            (valid, {"cap": S // 2}),
            (valid, {"fee": 2001}),
            (valid, {"idx": 0}),
        ]
        for sequence, params in errors:
            try:
                test(sequence, **params)
            except ArithmeticError:
                continue
            raise ArithmeticError("broken inheritance file accepted")
    print("Accepted one legal star, rejected", len(errors), "malformed proposals")


def intervals():
    rng = Random(3366)
    strict = 0
    for _ in range(500):
        lo, old, new, hi = sorted(F(x, 1000) for x in rng.sample(range(1000), 4))
        k, g = sorted(F(x, 101) for x in rng.sample(range(102), 2))
        g -= k
        actual = k * old + (k + g) * (new - old)
        fine = k * hi + g * (hi - lo)
        crude = k * old + (k + g) * (hi - lo)
        require(actual <= fine <= crude, "interval cancellation")
        strict += int(fine < crude)
    print("Two-table cancellations", 500, "strict", strict)


if __name__ == "__main__":
    graphs()
    mutations()
    intervals()
    print("PASS color inheritance, signed adjustments and two-table rounding")
