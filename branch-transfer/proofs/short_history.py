"""Distinguish the two largest exclusion cutoffs of active rough primes."""

from density import S, TAGS, MAX_HITS, transitions
from baseline import require


def small_states(prefix, p):
    """For hits r<p record the two largest floor(10000/(pr)).
    All suffix hits have a cutoff bounded by the second one.
    """
    now = {(0, 0, 0, 0): (S, 0, 0)}
    for r, a, b in prefix:
        require(37 <= r < p, "earlier rough prime")
        prob = transitions(r, a, b)
        later = {}
        h = 10000 // (p * r)
        for (u, v, s, t), (z, x, y) in now.items():
            for label, rate in enumerate(prob):
                i, j = u + int(label == 1), v + int(label == 2)
                if i + j > MAX_HITS:
                    continue
                x0, y0 = rate.numerator, rate.denominator
                key = (i, j, s, t)
                if label:
                    require(i + j == 1 or h <= s, "descending cutoffs")
                    key = (i, j, h if i + j == 1 else s, h if i + j == 2 else t)
                weight, low, high = later.get(key, (0, 0, 0))
                weight += z * x0 // y0
                low += x * x0 // y0
                high += y * x0 // y0
                if label == 1:
                    low += z * x0 // (y0 * (r - 1))
                if label == 2:
                    high += z * x0 // (y0 * (r - 1))
                later[key] = weight, low, high
        now = later
    return now


def write_extra(path, rows):
    total = 0
    with path.open("w", encoding="ascii") as f:
        for n, (p, a, b) in enumerate(rows):
            if p > 270:
                break
            if p < 37:
                continue
            data = small_states(rows[:n], p)
            charge = p * (b - a)
            grouped = {}
            for (u, v, s, t), w in data.items():
                row = tuple(x * b // charge for x in w)
                if row[0]:
                    grouped.setdefault((s, t), {})[u, v] = row
            print(p, len(grouped), file=f)
            for (s, t), record in sorted(grouped.items()):
                total += len(record)
                print(s, t, file=f)
                for key in TAGS:
                    print(*record.get(key, (0, 0, 0)), file=f)
        print(-1, file=f)
    return total
