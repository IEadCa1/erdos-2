"""Pay a separate list of parity inequalities inside each pressure interval.

These are ordinary links and signed parity sums only.  Every multiplier
is charged in the interval in which it is used. They contribute nothing
to the assignment rebates or to the ordinary lower diagonal guarantee.
"""

import gzip
from collections import Counter

from baseline import HERE, F, S, fmt, require
from signed_prices import read


class Within:
    def __init__(self, marked, laws, prefix):
        self.marked = marked
        self.fixed = []
        self.laws = laws
        self.prefix = prefix

    def insert(self, j, diagonal):
        from haar import outer

        result, fee = self.marked.insert(j, diagonal)
        n = len(self.laws)
        tag = self.prefix + ("-left" if j == 0 else "-right")
        with gzip.open(HERE / (tag + ".gz"), "rt", encoding="ascii") as src:
            require(src.readline().strip() == "C90-local-parity-1", "interval law list")
            prices = [int(x) for x in src.readline().split()]
            require(
                len(prices) == n - 16384
                and all(0 <= x < 1 << 49 for x in prices)
                and not src.read().strip(),
                "interval law charges",
            )
        additions = Counter()
        for law, h in zip(self.laws[16384:], prices, strict=True):
            if h:
                outer(additions, diagonal, h, law, law, False)
        weight, sets = read(HERE / (tag + ".hgz"), 3, n)
        require(not len(sets[1]) and not len(sets[2]), "parity-only sums")
        for i, k, h in sets[0]:
            outer(additions, diagonal, h, self.laws[i], self.laws[k], True)
        result.update(additions)
        self.fixed.append(sum(prices) + weight)
        total = F(sum(prices) + weight, S)
        print(
            "Separate parity charges",
            j + 1,
            "link upper",
            fmt(F(sum(prices), S)),
            "signed upper",
            fmt(F(weight, S)),
            flush=True,
        )
        return result, fee + total
