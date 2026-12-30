"""Compact exact compiler of signed unit prices at selected binary levels.

At each selected level before the last, the row signs are fixed. At
the last they may change independently. The normalization is precisely
that of linear_prices.py. See SIGNED.md.
"""

import gzip
from argparse import ArgumentParser
from array import array
from collections import Counter
from functools import lru_cache
from pathlib import Path

from signed_tree import price, require


@lru_cache(maxsize=2048)
def pattern(depth, mask, n, earlier, final):
    require(
        1 <= depth <= 7
        and 0 < mask < 1 << depth
        and 2 <= n <= 24
        and 0 <= earlier < 1 << n
        and 0 <= final < 1 << n,
        "unsigned shape",
    )
    levels = [t + 1 for t in range(depth) if (mask >> t) & 1]

    def signs(bits):
        return [1 - 2 * ((bits >> k) & 1) for k in range(n)]

    row = price(signs(earlier), signs(final), levels, 1 << depth)
    terms = [[] for _ in range(depth)]
    for i, j, *parts in row["terms"]:
        for t, v in zip(levels, parts):
            terms[t - 1].append((i, j, -v * (1 << (depth - t))))
    return row["constant"], terms


class Triplets:
    """A re-iterable list of exact integer amounts with low storage cost."""

    def __init__(self):
        self.i = array("i")
        self.j = array("i")
        self.cost = array("q")

    def add(self, i, j, w):
        self.i.append(i)
        self.j.append(j)
        self.cost.append(w)

    def __iter__(self):
        return zip(self.i, self.j, self.cost)

    def __len__(self):
        return len(self.cost)


def compile_stream(stream, depth, naux):
    head = stream.readline().split()
    require(len(head) == 4 and head[0] == "C90-sign-sums-1", "signed sums header")
    D, N, count = map(int, head[1:])
    require(D == depth and naux == N and 0 <= count <= 3_000_000, "input dimensions")
    result = [Triplets() for _ in range(depth)]
    fee = 0
    stats = Counter()
    for _ in range(count):
        mask, a, b, m, *ids = map(int, stream.readline().split())
        n = len(ids)
        require(0 < m < 1 << 47 and all(0 <= i < N for i in ids), "law or multiplier")
        c, entries = pattern(depth, mask, n, a, b)
        fee += (m << depth) * c
        stats[n, mask] += 1
        for t, layer in enumerate(entries):
            for i, j, v in layer:
                result[t].add(ids[i], ids[j], v * m)
    require(not stream.read().strip(), "excess sign records")
    print("Compiled signed sets", sorted(stats.items()), "fee units", fee, flush=True)
    return fee, result


def read(path, depth, naux):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        return compile_stream(stream, depth, naux)


def test():
    from io import StringIO

    from linear_prices import compile_rows

    stream = StringIO()
    raw = []
    for mask in range(1, 8):
        levels = [j + 1 for j in range(3) if mask >> j & 1]
        for n in range(2, 7):
            for s, t in ((1, 2), (0, 0), (2, 3), (3, 1)):
                if len(levels) == 1:
                    s = t
                ids = list(range(n))
                # Distinct occurrences at the same law are independent.
                if n == 5:
                    ids[3] = 2
                a, b = ([1 - 2 * ((v >> k) & 1) for k in range(n)] for v in (s, t))
                print(mask, s, t, 17, *ids, file=stream)
                raw.append(price(a, b, levels, 17 * 8, ids))
    record = StringIO(f"C90-sign-sums-1 3 6 {len(raw)}\n" + stream.getvalue())
    fee, detail = compile_stream(record, 3, 6)
    v, full = compile_rows(raw, 3, 6)
    require(fee == v and [list(h) for h in detail] == full, "two price compilers")
    invalid = [
        "1 2 1 1 0 1",
        "0 0 0 1 1 2",
        "3 0 0 -1 0 1",
        "3 8 0 1 1 2",
        "3 0 0 1 1 6",
    ]
    for line in invalid:
        try:
            compile_stream(StringIO("C90-sign-sums-1 3 6 1\n" + line + "\n"), 3, 6)
        except ValueError:
            pass
        else:
            raise ArithmeticError("invalid signed price accepted")
    print("PASS exact signed sums on all seven level sets and rejection controls")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("file", nargs="?", type=Path)
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--variables", type=int, default=52472)
    args = ap.parse_args()
    if args.file:
        fee, details = read(args.file, args.depth, args.variables)
        print("PASS integer costs", fee, "terms", list(map(len, details)))
    else:
        test()
