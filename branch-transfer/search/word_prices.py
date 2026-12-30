"""Candidate prices on exact three-word and four-word inequalities.

All record coefficients are reconstructed by proofs/haar.py. Only integers
write back to a witness. The sampler here affects the search, not validity.
"""

from itertools import combinations

from reprice import S, np, require, dot
from quadruples import four_cuts


def terms(record):
    """Yield (layer, left, right, coefficient) after normalizing to constant 1."""
    if len(record) == 6:
        i, j, k, edge, s, t = record
        for r, (a, b) in enumerate(combinations((i, j, k), 2)):
            sign = -1 if r == edge else 1
            yield 0, a, b, sign / 5
            yield 1, a, b, -2 * sign / 5
            yield 2, a, b, 4 * (s, t, s * t)[r] / 5
    else:
        i, j, k, m, lo, hi, number = record
        pattern = four_cuts()[number]
        for level, offset in ((lo, 1), (hi, 7)):
            for r, (a, b) in enumerate(combinations((i, j, k, m), 2)):
                value = pattern[offset + r]
                if value:
                    yield level, a, b, value / pattern[0]


def multiplier(record):
    if len(record) == 6:
        return 10
    return (2 << record[5]) * four_cuts()[record[6]][0]


def sample(z, weights, depth, rng, count=60000):
    """Price the most violated of the inequalities in each sampled tuple."""
    patterns = np.array(four_cuts(), float)
    matrix = patterns[:, 1:] / patterns[:, :1]
    signs = np.array([(1, 1, 1), (-1, 1, -1), (-1, -1, 1), (1, -1, -1)])
    for lo, hi in combinations(range(len(z)), 2):
        scale = np.where(depth >= hi, np.maximum(weights[0] * 0.18, weights[hi]) ** 0.65, 0.0)
        if np.count_nonzero(scale) < 3:
            continue
        for length in [3, 4] if (lo, hi) == (0, 2) else [4]:
            ids = rng.choice(len(scale), (count, length), p=scale / scale.sum())
            ids.sort(axis=1)
            ids = ids[np.all(np.diff(ids) > 0, axis=1)]
            if not len(ids):
                continue

            def gram(layer):
                return np.column_stack(
                    [dot(z[layer, i], z[layer, j]) for i, j in combinations(ids.T, 2)]
                )

            if length == 3:
                first = gram(0) - 2 * gram(1)
                last = np.einsum("ia,ja->ij", gram(2), signs)
                require(np.isfinite(last).all(), "nonfinite triple score")
                delta = 1 + (first.sum(axis=1) - 2 * first.max(axis=1) + 4 * last.min(axis=1)) / 5
                extra = np.column_stack((first.argmax(axis=1), signs[last.argmin(axis=1), :2]))
            else:
                cor = np.column_stack((gram(lo), gram(hi)))
                n = len(ids)
                extra = np.empty((n, 3), dtype=int)
                delta = np.empty(n)
                extra[:, 0] = lo
                extra[:, 1] = hi
                for start in range(0, n, 4000):
                    group = slice(start, start + 4000)
                    values = 1 + np.einsum("ia,ja->ij", cor[group], matrix)
                    require(np.isfinite(values).all(), "nonfinite four-word score")
                    delta[group] = values.min(axis=1)
                    extra[group, 2] = values.argmin(axis=1)
            bad = np.flatnonzero(delta < -0.012)
            score = delta[bad] * np.min(scale[ids[bad]], axis=1) ** 0.7
            for idx in bad[np.argsort(score)[:2200]]:
                yield tuple(map(int, ids[idx])) + tuple(map(int, extra[idx]))


class WordCuts:
    def __init__(self, rows, lib):
        self.pool = {tuple(r[:-1]): multiplier(r[:-1]) * r[-1] / S for r in rows}
        self.lib = lib

    def rebuild(self, weights):
        offsets = [0]
        ids = []
        co = []
        active = []
        for key in self.pool:
            for t, i, j, c in terms(key):
                ids.append((t, i, j))
                co.append(c)
            offsets.append(len(ids))
            last = 2 if len(key) == 6 else key[5]
            active.append([(last, v) for v in key[: 3 if len(key) == 6 else 4]])
        self.ids = np.array(ids, dtype=np.int32).reshape(-1, 3)
        self.coeff = np.array(co, float)
        self.offset = np.array(offsets, dtype=np.int32)
        d, n = weights.shape
        t, i, j = self.ids.T
        require(
            not len(t) or (min(t) >= 0 and max(t) < d and min(i) >= 0 and max(j) < n and np.all(i < j)),
            "word-cut index",
        )
        freq = np.zeros(n)
        for row in active:
            for t, v in row:
                freq[v] += 1
        self.factor = np.array(
            [
                (7.8 if len(row) == 3 else 3.5) / sum(freq[v] / weights[t, v] for t, v in row)
                for row in active
            ]
        )
        self.current = np.array(list(self.pool.values()), float)
        self.next = np.zeros_like(self.current)

    def scales(self, penalty, n, d):
        fresh = np.zeros((d, n))
        amounts = np.repeat(penalty, np.diff(self.offset)) * np.abs(self.coeff)
        t, i, j = self.ids.T
        np.add.at(fresh, (t, i), amounts)
        np.add.at(fresh, (t, j), amounts)
        return fresh

    def value(self, z, grad, penalty):
        require(
            z.shape == grad.shape and z.dtype == grad.dtype == penalty.dtype == np.float64,
            "word-cut gradient",
        )
        buffers = (self.offset, self.ids, self.coeff, z, grad, self.current, penalty, self.next)
        require(all(v.flags.c_contiguous for v in buffers), "word-cut array")
        return self.lib.word_cuts(
            z.shape[2], len(self.current), z.shape[1], *(v.ctypes.data for v in buffers)
        )

    def update(self):
        self.current[:] = self.next
        self.pool = dict(zip(self.pool, self.current))

    def export(self):
        out = []
        for rec, v in self.pool.items():
            r = int(v * S / multiplier(rec))
            if r > 0:
                out.append((*map(int, rec), r))
        return sorted(out, key=len)
