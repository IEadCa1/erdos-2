"""Pool unused supports at the same depth without losing balance mass."""

from baseline import require


class Pool:
    def __init__(self, path, block):
        n = block.size
        rows = [list(map(int, r.split())) for r in path.read_text(encoding="ascii").splitlines()]
        require(
            len(rows) == 2
            and all(v == sorted(set(v)) and len(v) == 2047 and 0 <= min(v) <= max(v) < n for v in rows),
            "support masks",
        )
        self.old, self.later = rows
        self.width = len(self.old) + 1
        self.size = n
        self.address = []
        for row in rows:
            offsets = [self.width - 1] * n
            for slot, mask in enumerate(row):
                offsets[mask] = slot
            self.address.append(offsets)

    def locate(self, i, depth):
        m, r = divmod(i, self.size)
        return m * self.width + self.address[int(m > depth)][r]

    def expand(self, values, depth):
        """Put zero reserves on every unpriced old vertex."""
        require(
            len(values) == self.width * (depth + 1) and not any(values[self.width - 1 :: self.width]),
            "reserve of unused supports",
        )
        return [values[self.locate(i, depth)] for i in range((depth + 1) * self.size)]

    def reduce(self, values):
        out = []
        for start in range(0, len(values), self.size):
            out.extend(values[start + j] for j in self.old)
            out.append(0)
        return out

    def assemble(self, depth, links, z, prices):
        width = self.width
        addr = [self.locate(i, depth) for i in range(len(z))]
        live = [s % width < width - 1 for s in addr]
        weights = [0] * (2 * (depth + 1) * width)
        for i, v in enumerate(z):
            weights[addr[i]] += v
        require(sum(z) == sum(weights) and min(weights) >= 0, "pooled contrast")
        paired = [(addr[i], addr[j], p) for i, j, p in links if live[i] and live[j]]

        def selected():
            for t, i, j, h in prices:
                if live[i] and live[j]:
                    require(addr[i] < addr[j], "support order")
                    yield t, addr[i], addr[j], h

        return paired, weights, selected()

    def ordering(self):
        raw = self.old + [self.size - 1] + self.later + [self.size - 1]
        # This is solely a fill-reducing permutation for sparse elimination.
        return (
            "auto mask=[n](int i){static constexpr int arr[4096]={"
            + ",".join(map(str, raw))
            + "};return arr[i%2048+(i>=n/2?2048:0)];};\n"
            "    auto pop=[&](int i){return __builtin_popcount(unsigned(mask(i)));};"
        )
