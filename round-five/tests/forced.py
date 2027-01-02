"""Compare the compiled upper-cap implementation to a direct rational experiment."""

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from subprocess import run, check_output
from os import environ
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import check

A = 1 << 60
D = 10**6


@lru_cache(None)
def dist(start):
    law = [F(1)]
    for p in (37, 53, 107, 211, 509, 997, 1999, 4001, 10009):
        delta = F(43000 + (p % 19) * 19000, D)
        nex = [F()] * (1 + len(law))
        for k, z in enumerate(law):
            hit = 1 / (p * (1 - min(delta, start * 2**k / (p - 1))))
            nex[k + 1] += z * hit
            nex[k] += z * (1 - hit)
        law = nex
    check(min(law) > 0 and sum(law) == 1, "unrounded kernel")
    return tuple(law)


def exact(t, d, j, r, low, high):
    m = (1 + t % 3) * (1 + (t // 3) % 2) * (1 + t // 6)
    prob = F(1, 32)
    for e, x in enumerate((m, m + 1, 2 * m + 1, 4 * m + 3, 10 * m + 7), 1):
        tau = F(d * x, m)
        law = dist(F(3, 2) * tau * 2**j)
        for z, p in enumerate(law):
            l = z + j
            c = comb(l - r, j - r)
            s = sum(comb(l - r, i) for i in range(j + 1 - r)) + (r << l)
            take = min(F(1), max(F(), (1 + high) * (s - F(low, D) / tau) / c))
            prob += p * take / 2**e
    return prob


def main():
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "cap"
        run(
            [
                environ.get("CXX", "c++"),
                "-O2",
                "-std=c++17",
                "-pthread",
                "-ftrapv",
                "-D_GLIBCXX_ASSERTIONS",
                str(Path(__file__).resolve().with_suffix(".cpp")),
                "-o",
                str(out),
            ],
            check=True,
        )
        data = check_output([str(out)], text=True)
    seen = set()
    tight = 0
    for line in data.splitlines():
        *key, reported = map(int, line.split())
        check(tuple(key) not in seen, "duplicate case")
        seen.add(tuple(key))
        direct = exact(*key)
        check(0 < direct <= F(reported, A) <= 1, "underpriced forced law")
        tight += direct == F(reported, A)
    check(len(seen) == 2240 and 0 < tight < len(seen), "coverage")
    print("Exact forced experiments", len(seen), "tight", tight)
    print("PASS independent rational check of ordinary and high-side source ceilings")


if __name__ == "__main__":
    main()
