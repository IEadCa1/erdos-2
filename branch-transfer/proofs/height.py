"""A separate restricted comparison at 10001 with no multiples of 128.

This program does not test unrestricted systems at 10001. The finite
exponents already stop at depth six. See HEIGHT.md.
"""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
from baseline import HERE, c, require, schedule, elementary_checks, tower, mid_tail, fmt
from initial import Initial
from cylinders import avoidance
from haar import forms, pivots, build_checker, read
from binary_tail import bounded_tail
from partners import conclusions

K = 10001
CAP = 6
MOD = 1 << (CAP + 1)


class Limited(Initial):
    """At every root cap the binary depth, keeping all odd labels."""

    def __init__(self):
        super().__init__(31)
        self.binary_cap = CAP

    @lru_cache(None)
    def masses(self, k, depth):
        require(k == K and depth >= 0, "binary cap domain")
        table = super().masses(k, max(depth, CAP))
        result = [row if j <= CAP else [F(0)] * self.size for j, row in enumerate(table[: depth + 1])]
        tail = [sum(t[depth + 1 : CAP + 1], F(0)) for t in zip(*table)]
        return result + [tail]

    @lru_cache(None)
    def law(self, k):
        require(k == K, "capped old law")
        compl, weights = avoidance(MOD)
        return compl[::-1], weights

    def capped(self, top, bottom, tail):
        head, high = top
        h2, low = bottom
        count, unit, slope, depth, flag = head
        require(
            (count, unit, depth, flag) == (2098581, 10**11, 28, 0)
            and h2[0:2] == head[0:2]
            and h2[3:] == [depth, 1]
            and len(high) == len(low) == self.size,
            "old tables",
        )
        newhi = []
        newlo = []
        for u, v, mean in zip(high, low, self.moments()):
            require(
                len(u) == 2 * (depth + 1) and len(v) == depth + 1 and min(u) >= 0 and min(v) >= 0,
                "raw root output",
            )
            f = []
            g = []
            discount = []
            for e in range(depth + 1):
                j = min(e, CAP)
                f.append(u[j])
                g.append(v[j])
                # The slope in the ordinary comparison is kept fixed.
                # Increase only the certified discount, rounding down.
                discount.append(u[j + 1 + depth] + int((e - j) * slope * mean))
            newhi.append(f + discount)
            newlo.append(g)
        ratio = self.law(K)[0][-1] / super().law(K)[0][-1]
        require(ratio >= 1, "unchanged tail normalization")
        return self.tables(K, (head, newhi), (h2, newlo), tail * ratio)


def evaluate(tmp, block, rates):
    params = c.copy()
    data = list(map(int, rates.read_text(encoding="ascii").split()))
    require(len(data) == 21210 and all(0 < x < 500000 for x in data), "height schedule")
    params["deltas_num"] = data
    rows = list(schedule(params))
    elementary_checks(rows)
    (tmp / "deltas.txt").write_text(" ".join(map(str, data)), encoding="ascii")
    with ThreadPoolExecutor(2) as pool:
        high = pool.submit(tower, tmp, K, False)
        low = pool.submit(tower, tmp, K, True)
        _, original = Initial(31).law(K)
        _, middle, tail = mid_tail(params, original, rows)
        table = block.capped(high.result(), low.result(), middle + tail)
    sharp = bounded_tail(params, rows, block.law(K)[1], CAP)
    credit = table[-1] - sharp
    require(0 <= credit <= table[-1], "improved binary tail")
    print("Restricted tail saving lower", fmt(credit, False))
    return table, credit, params, rows


def run(tmp, certfile, dense, loss, rates):
    block = Limited()
    cert = read(certfile, block)
    require(cert[0] == K and cert[1] <= CAP and 0 <= loss < 1, "restricted parameters")
    print("Cutoff", K, "restrict v2 at most", CAP, "permitted scaled uncovered mass", loss, flush=True)
    table, credit, params, rows = evaluate(tmp, block, rates)
    score, gap = forms(tmp, table, cert, block=block, transport="allocated", uncovered=loss)
    score += credit
    depth = cert[1]
    del cert
    pivots(tmp, build_checker(tmp, block, dense), depth, block)
    print("Deduction lower", fmt(score, False), "required excess upper", fmt(gap))
    print("Endpoint upper", fmt(1 + gap - score))
    require(score > gap, "no restricted separation")
    conclusions(params, rows, loss)
    print("PASS under the analytic reduction, restrictions on original rows divisible by 128")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=HERE / "height128.txt.gz")
    parser.add_argument("--rates", type=Path, default=HERE / "height128.txt")
    parser.add_argument("--dense", action="store_true")
    parser.add_argument("--loss", type=F, default=F(3, 2000))
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-height-") as folder:
        run(Path(folder), args.certificate, args.dense, args.loss, args.rates)
