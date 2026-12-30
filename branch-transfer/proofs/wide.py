"""Mod-four data that fail only when all the words are used.

With n=5 the 15 words are L_0,...,L_4 followed by R_01,...,R_34 in
lexicographic order. Each missing incidence admits an explicit full
completion. See MEMORY.md for a construction for all odd n >= 5.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod, lcm
from argparse import ArgumentParser
from pathlib import Path
import json

from triple_tree import ensure


def signs(n, k):
    for ones in combinations(range(n), k):
        yield tuple(1 if i in ones else -1 for i in range(n))


def entry(i, e):
    return int(i == e[0]) - int(i == e[1])


def parameters(n):
    ensure(n >= 5 and n % 2 == 1, "use an odd size >= 5")
    s = n // 2
    pairs = list(combinations(range(n), 2))
    m = len(pairs)
    eta = F(1, 10)
    c = F(s + 1, n) + eta / m
    even = m + m % 2
    return s, pairs, m, eta, c, even


def target(n):
    _, pairs, m, _, c, M = parameters(n)
    first = []
    second = []
    for i, j in combinations(range(n + m), 2):
        if i < n <= j:
            first.append(F(1, M))
            second.append((1 + c * entry(i, pairs[j - n])) / (2 * M))
        else:
            first.append(F(1))
            second.append(F(1, 2))
    return first, second


def gap(n, rows):
    """Violation of the unrestricted inequality with the parity error terms."""
    _, pairs, m, _, _, _ = parameters(n)
    loc = {a: k for k, a in enumerate(combinations(range(n + m), 2))}
    prob = lambda i, j: rows[0][loc[i, j]]
    v = lambda i, j: 2 * rows[1][loc[i, j]] - prob(i, j)
    lhs = sum(v(i, n + e) - v(j, n + e) for e, (i, j) in enumerate(pairs))
    rhs = (n * n - 1) // 2 * prob(0, n)
    rhs += (n - 1) * sum(1 - prob(0, i) for i in range(1, n))
    rhs += 2 * sum(1 - prob(n, n + j) for j in range(1, m))
    return lhs - rhs


def law(n, special, missing):
    """Return the left-symbol probability and the conditional means of
    the independent right symbols on the event of equal parities.
    """
    s, pairs, m, eta, c, M = parameters(n)
    ensure(special in pairs and missing in special, "chosen incidence")
    p = c - eta
    a = (n - 2) * (c - p / 2) - s * (1 - p)
    b = 1 - p - a
    # Under the uniform law of s positive symbols, the three cases are
    # (++), (--), and a split at the two special endpoints.
    pa = F(s - 1, 2 * n)
    pb = F(s + 1, 2 * n)
    pc = F(s + 1, n)
    restricted = F(s * s - 1, 2 * n * (2 * s - 1))
    ensure(a >= pa / 2 and b >= pb and p >= pc / 2, "likelihood bound")
    ensure(eta / 2 <= pa / 2 and 3 * eta / 2 <= pb and eta / 2 <= restricted / 2, "perturbations")
    rows = []
    for x in signs(n, s):

        def mode(e):
            return (x[e[0]] + x[e[1]]) // 2

        density = {1: a / pa, -1: b / pb, 0: p / pc}[mode(special)]
        means = []
        for e in pairs:
            # On a split, saturate the cut by choosing the first sign.
            y = F(x[e[0]] - x[e[1]], 2)
            u = mode(e)
            if u and e == special:
                beta = -eta * entry(missing, e)
                y = (-beta / (2 * pa) if u == 1 else -3 * beta / (2 * pb)) / density
            if u and e != special:
                other = set(special) - set(e)
                if len(other) == 1:
                    (i,) = set(special) & set(e)
                    (k,) = other
                    if x[k] < 0:
                        beta = -eta * entry(i, e)
                        y = -beta / (2 * restricted * density)
            ensure(abs(y) <= 1, "sign mean")
            means.append(y)
        rows.append((density / comb(n, s), x, tuple(means)))
    ensure(sum(row[0] for row in rows) == 1, "mass")
    return rows


def compressed(n, special, missing):
    """Verify all conditional cross products and the unique exceptional cell."""
    s, pairs, m, eta, c, M = parameters(n)
    terms = law(n, special, missing)
    for i in range(n):
        for j, e in enumerate(pairs):
            real = sum(p * x[i] * y[j] for p, x, y in terms)
            want = entry(i, e) * (c - 2 * eta * int(i == missing and e == special))
            ensure(real == want, "conditional cross product")
    # A uniform balanced mask has off-diagonal product -1/(M-1).
    # It cancels all same-side correlations when parities differ.
    ensure(M % 2 == 0 and M >= max(n, m) and F(1, M) - (1 - F(1, M)) / (M - 1) == 0, "mask")
    return terms


def atoms(n, rows):
    """Enumerate actual mod-four words (only needed for one small example)."""
    s, pairs, m, _, _, M = parameters(n)
    masks = list(signs(M, M // 2))
    for p, x, means in rows:
        free = [j for j, a in enumerate(means) if abs(a) < 1]
        for bits in product((-1, 1), repeat=len(free)):
            y = list(map(int, means))
            for j, v in zip(free, bits):
                y[j] = v
            mass = p * prod((1 + y[j] * means[j]) / 2 for j in free)
            if not mass:
                continue
            yield mass / M, tuple(1 - v for v in (*x, *y))
            off = mass * (M - 1) / (M * len(masks))
            for mask in masks:
                left = tuple(1 - v * w for v, w in zip(x, mask))
                right = tuple(2 - v * w for v, w in zip(y, mask))
                yield off, left + right


def direct(n):
    """Compare actual residues without using the sign identities for the target."""
    s, pairs, m, eta, c, M = parameters(n)
    terms = compressed(n, pairs[0], 0)
    # Common denominator allows the exhaustive inner loop to use integers.
    denom = 1
    count = 0
    for p, _ in atoms(n, terms):
        denom = lcm(denom, p.denominator)
        count += 1
    labels = list(combinations(range(n + m), 2))
    a = [0] * len(labels)
    b = [0] * len(labels)
    total = 0
    for mass, words in atoms(n, terms):
        fee = int(mass * denom)
        ensure(min(words) >= 0 and max(words) < 4 and fee > 0, "atom")
        total += fee
        for k, (i, j) in enumerate(labels):
            if words[i] == words[j]:
                a[k] += fee
                b[k] += fee
            elif (words[i] - words[j]) % 2 == 0:
                a[k] += fee
    ensure(denom == total, "total law")
    ideal = target(n)
    for k, pair in enumerate(labels):
        ensure(F(a[k], denom) == ideal[0][k], "first digit")
        want = ideal[1][k] - eta / M * int(pair == (0, n))
        ensure(F(b[k], denom) == want, "second digit")
    return count


def matching(n):
    """The signed second level alone is also a mixture of complete sign laws."""
    s, pairs, m, eta, c, M = parameters(n)
    used = set()
    for offset in range(1, n):
        positions = []
        for i in range(n):
            e = tuple(sorted((i, (i + offset) % n)))
            positions.append(e)
            used.add((i, e))
        ensure(len(set(positions)) == n, "right coordinates are disjoint")
    ensure(len(used) == 2 * m and (n - 1) * c / M <= 1, "matching mixture")


def write(n, path):
    _, _, m, _, _, _ = parameters(n)
    data = {
        "words": n + m,
        "alphabets": [2, 2],
        "agreement": [[str(v) for v in row] for row in target(n)],
    }
    with path.open("x", encoding="ascii") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def run(n):
    s, pairs, m, eta, c, M = parameters(n)
    value = gap(n, target(n))
    ensure(value == 2 * eta / M and value > 0 and c <= 1, "global cut")
    matching(n)
    for special in pairs:
        for missing in special:
            compressed(n, special, missing)
    print("Words", n + m, "unrestricted violation", value, "completions missing one incidence", 2 * m)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--size", type=int, help="odd n giving n(n+1)/2 words")
    p.add_argument("--write", type=Path, help="write the small instance in agreement format")
    args = p.parse_args()
    if args.size is None:
        for n in (5, 7):
            run(n)
        print("Direct assignments in one 15-word completion", direct(5))
        sample = Path(__file__).resolve().parents[1] / "examples" / "wide15.json"
        if sample.exists():
            v = json.loads(sample.read_text())
            ensure(
                v["words"] == 15
                and v["alphabets"] == [2, 2]
                and tuple([F(a) for a in row] for row in v["agreement"]) == target(5),
                "example",
            )
    else:
        run(args.size)
    if args.write:
        write(args.size or 5, args.write)
    print("PASS full mod-four obstruction and all proper restrictions")
