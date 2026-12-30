"""Two signed contrasts with one observation omitted. See PAIR_REPAIR.md.

This is the exact reader and constructive verifier for the two-parameter
region. All interpolation nodes are evaluated on actual sign-group sizes.
No polynomial optimizer or floating-point solver is used.
"""

import gzip
import json
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from signed_tree import check_signs, counts, require

SOURCE = Path(__file__).resolve().parents[1] / "examples" / "repair-atoms.json.gz"


def mixed(a, b, u, v):
    return 0 < a + (u == 1) + (v == 1) < a + b + 2


def parameters(n, split, corner):
    """Return L, L lambda, L mu, L delta at one repair boundary corner."""
    require(n >= 4 and n % 2 == 0 and corner in (1, 2, 3), "size or corner")
    t = n - 1
    if not split:
        require(n % 4 == 2, "one-sign boundary")
    if split and n == 4 and corner == 2:
        L, l, q = 17, 3, 5
    elif corner == 3:
        L, l, q = 3 * n * t + (2 if split else -2), 3 * n - 2, 3 * n - 2
    elif split and corner == 1:
        L, l, q = t * (n * t + 2), n * t + 2, t * t + 1
    elif split:
        L, l, q = t * (n * t - 2), (n - 2) * t - 4, n * t - 2
    elif corner == 1:
        L, l, q = t * (n + 1), n + 1, n
    else:
        L, l, q = t * (n + 1), n - 1, n + 1
    twice = (4 - 3 * n) * L + n * t * (l + 2 * q)
    require(
        twice % 2 == 0 and twice > 0 and 0 <= max(l, q) * t <= L and min(l, q) >= 0,
        "boundary",
    )
    return L, l, q, twice // 2


def shapes():
    """Roots representing arbitrary group sizes. The first group may be larger."""
    for a in range(8):
        for b in range(a + 1):
            for u, v in ((1, 1), (1, -1), (-1, -1)):
                if (a - b + u + v) % 4 != 2 or a + b < 2:
                    continue
                for deleted in (1, 2):
                    # Corner 3 only needed for constant first signs.
                    for corner in range(1, 3 if mixed(a, b, u, v) else 4):
                        yield a, b, u, v, deleted, corner


def moment(a, b, pattern):
    """Two special rows and counts within two exchangeable populations."""
    x, y, p, q, U, V, W, Z = pattern
    require(
        all(type(k) is int for k in pattern)
        and (x, y) in ((1, 1), (1, -1), (-1, 1))
        and 0 <= p <= a
        and 0 <= q <= b,
        "special positions",
    )
    pos = counts(p, a - p, U, W)
    neg = counts(q, b - q, V, Z)
    t1 = 1 + int(x == 1) * y
    t2 = int(x == -1) * y

    def first(z):
        return z[0] + z[2] - z[1] - z[3]

    def second(z):
        return z[0] - z[2], z[1] - z[3]

    # Reconstruct every sum from four-residue counts.
    i, j = first(pos), first(neg)
    h, k = second(pos), second(neg)

    def dot(s, t):
        return s[0] * t[0] + s[1] * t[1]

    z = (t1 - 1, t2)
    return [
        1,
        x,
        i,
        j,
        x * i,
        x * j,
        i * i,
        i * j,
        j * j,
        z[0],
        h[0],
        k[0],
        dot(z, h),
        dot(z, k),
        dot(h, h),
        dot(h, k),
        dot(k, k),
    ]


def target(key, x, y):
    """Unnormalized target for the full table. Independent of the coefficient generator."""
    a, b, u, v, deleted, corner = key
    A = a + x
    B = b + y
    n = A + B + 2
    L, l, q, d = parameters(n, mixed(A, B, u, v), corner)
    out = [2 * L]
    for level, r in ((1, l), (2, q)):
        puncture = (2 if level == 1 else 1) * d if deleted == level else 0
        f, g, s = (u, v, -1) if level == 1 else (1, 1, 1)
        out.extend(
            [
                f * g * (-2 * r + puncture),
                -2 * r * f * A,
                -2 * r * f * s * B,
                -2 * r * g * A,
                -2 * r * g * s * B,
                2 * A * (L - (A - 1) * r),
                -2 * r * s * A * B,
                2 * B * (L - (B - 1) * r),
            ]
        )
    return out


def rest(key, x, y):
    """Contribution of x,y added rows in matched groups of four."""
    a, b, u, v, _, corner = key
    L, l, q, _ = parameters(a + b + x + y + 2, mixed(a, b, u, v), corner)
    if x * y:
        z = min(x, y)
        require(z % 4 == 0 and x * y * max(l, q) <= z * L, "extension probability")
    return (
        [0] * 6
        + [2 * x * y * l] * 3
        + [0] * 5
        + [2 * x * y * q, -2 * x * y * q, 2 * x * y * q]
    )


def weights(a, b, rows):
    """Check the atoms, then accumulate their vector of moments."""
    total = [F()] * 17
    for row in rows:
        *pattern, p, q = row
        require(type(p) is int and type(q) is int and min(p, q) > 0, "positive atom")
        vec = moment(a, b, pattern)
        for j, v in enumerate(vec):
            total[j] += F(p * v, q)
    return total


def read(path):
    with gzip.open(path, "rt", encoding="ascii") as src:
        data = json.load(src)
    require(
        type(data) is dict
        and set(data) == {"version", "blocks"}
        and data["version"] == "signed-entries-1",
        "catalogue",
    )
    full = {}
    for row in data["blocks"]:
        *tag, points = row
        require(len(tag) == 8 and all(type(t) is int for t in tag), "tag")
        key = tuple(tag[:6])
        i, j = tag[6:]
        require(
            i >= 0
            and j >= 0
            and i + j <= 3
            and (key[0] >= 4 or not i)
            and (key[1] >= 4 or not j),
            "powers",
        )
        cell = full.setdefault(key, {})
        require((i, j) not in cell and 0 < len(points) <= 17, "unique powers")
        cell[i, j] = points
    require(set(full) == set(shapes()), "all sizes, orientations, levels and corners")
    return full


def verify(full):
    total = atoms = grids = 0
    for key, cell in full.items():
        a, b = key[:2]
        V = {ij: weights(a, b, p) for ij, p in cell.items()}
        total += len(cell)
        atoms += sum(map(len, cell.values()))
        for x in (0, 4, 8, 12) if a >= 4 else (0,):
            for y in (0, 4, 8, 12) if b >= 4 else (0,):
                found = rest(key, x, y)
                for (i, j), v in V.items():
                    m = x**i * y**j
                    for k, t in enumerate(v):
                        found[k] += m * t
                require(
                    found == target(key, x, y),
                    ("moment identity", key, x, y, found, target(key, x, y)),
                )
                grids += 1
    return total, atoms, grids


def root_size(n):
    return n if n < 4 else 4 + n % 4


def oriented(first, last, edge, deleted, corner):
    check_signs(first, last)
    require(
        len(first) >= 4 and len(first) % 2 == 0 and sum(first) % 4 == 2,
        "nonzero remainder two",
    )
    require(
        len(edge) == 2
        and len(set(edge)) == 2
        and 0 <= min(edge) <= max(edge) < len(first),
        "edge",
    )
    b = list(first)
    i, j = edge
    p = [l for l in range(len(b)) if l not in edge and b[l] == 1]
    q = [l for l in range(len(b)) if l not in edge and b[l] == -1]
    if root_size(len(p)) < root_size(len(q)):
        b = [-x for x in b]
        p, q = q, p
    if b[i] < b[j]:
        i, j = j, i
    a, d = root_size(len(p)), root_size(len(q))
    key = (a, d, b[i], b[j], deleted, corner)
    return key, [i, j], p, q


def recipe(full, first, last, edge, deleted, corner):
    key, marked, plus, minus = oriented(first, last, edge, deleted, corner)
    require(key in full, "use corner 1 or 2 for mixed signs")
    a, b, u, v, deleted, corner = key
    x = len(plus) - a
    y = len(minus) - b
    L, l, q, delta = parameters(len(first), mixed(a, b, u, v), corner)
    rate = Counter()
    for (i, j), vals in full[key].items():
        for row in vals:
            *pattern, p0, q0 = row
            rate[tuple(pattern)] += F(p0 * x**i * y**j, q0 * 2 * L)
    require(sum(rate.values()) == 1, "normalized law")
    states = []
    for (f, g, r, s, U, V, W, Z), w in sorted(rate.items()):
        if w:
            states.append(
                [
                    int(f < 0) + 2 * int(g < 0),
                    counts(r, a - r, U, W),
                    counts(s, b - s, V, Z),
                    str(w),
                ]
            )
    k = min(x, y)
    return {
        "first_marked_residue": 0,
        "marked": marked,
        "plus": plus,
        "minus": minus,
        "lambda_value": str(F(l, L)),
        "mu_value": str(F(q, L)),
        "correction": str(F(delta, L * deleted)),
        "states": states,
        "matched_fours": k // 4,
        "all_equal_first_probability": str(F(x * y * l, 4 * k * L)) if k else "0",
        "independent_second_probability": str(F(x * y * q, k * L)) if k else "0",
        "extra_uniform_fours": [(x - k) // 4, (y - k) // 4],
        "flip_second": [i for i, c in enumerate(last) if c == -1],
    }


def boundary(n, split):
    h = F(1, n - 1)
    result = [(h, F(), "parity")]
    for j in [1, 2] if split else [1, 3, 2]:
        L, l, q, _ = parameters(n, split, j)
        result.append((F(l, L), F(q, L), j))
    result.append((F(), h, "second"))
    return result


def mix(n, split, x, y):
    """Barycentric weights in the first quadrant. None means no repair."""
    if x < 0 or y < 0:
        return None
    seg = boundary(n, split)
    for index, (c, d, k) in enumerate(seg[1:]):
        a, b, j = seg[index]
        den = a * d - b * c
        require(den > 0, "corner order")
        t = (x * d - y * c) / den
        s = (y * a - x * b) / den
        if min(t, s, 1 - t - s) >= 0:
            return [(w, z) for w, z in ((t, j), (s, k), (1 - t - s, "uniform")) if w]
    return None


def minimum(n, split):
    require(n >= 4 and n % 2 == 0 and (split or n % 4 == 2), "sign types")
    if n == 4:
        return 14, 4, 3
    if n == 6:
        return 16, 2, 3
    if not split:
        return 3 * n - 1, 3, 3
    return 4 * n, 4, 4


def combination(full, b, c, edge, level, x, y):
    n = len(b)
    check_signs(b, c)
    require(n >= 4 and n % 2 == 0 and sum(b) % 4 == 2, "sign condition")
    require(
        len(edge) == 2 and len(set(edge)) == 2 and 0 <= min(edge) <= max(edge) < n,
        "two distinct rows",
    )
    terms = mix(n, len(set(b)) > 1, x, y)
    delta = (4 - 3 * n + n * (n - 1) * (x + 2 * y)) / 2
    pieces = []
    for w, j in terms or []:
        sample = recipe(full, b, c, edge, level, j) if type(j) is int else j
        pieces.append([str(w), sample])
    return {
        "lambda_value": str(x),
        "mu_value": str(y),
        "realizable": (delta <= 0 and terms is not None),
        "first": list(b),
        "last": list(c),
        "deleted": [*edge, level],
        "repairable": terms is not None,
        "mixture": pieces,
    }


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--first")
    p.add_argument("--last")
    p.add_argument("--edge", nargs=2, type=int, default=[0, 1])
    p.add_argument("--level", type=int, choices=(1, 2), default=1)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--corner", type=int, choices=(1, 2, 3))
    g.add_argument("--equal", action="store_true", help="signed denominator n")
    g.add_argument(
        "--minimum", action="store_true", help="minimum probability denominator"
    )
    g.add_argument("--parameters", type=F, nargs=2, help="nonnegative lambda and mu")
    args = p.parse_args()
    cat = read(SOURCE)
    if args.first:
        from signed_tree import parse

        b = parse(args.first)
        c = parse(args.last or "+" * len(b))
        verify(cat)
        if args.corner or not (args.equal or args.minimum or args.parameters):
            obj = recipe(cat, b, c, args.edge, args.level, args.corner or 1)
        else:
            if args.minimum:
                T, l, q = minimum(len(b), len(set(b)) > 1)
                x, y = F(l, T), F(q, T)
            elif args.equal:
                x = y = F(1, len(b))
            else:
                x, y = args.parameters
            obj = combination(cat, b, c, args.edge, args.level, x, y)
        print(json.dumps(obj, indent=2))
    else:
        n, t, g = verify(cat)
        print(
            "Cases",
            len(cat),
            "blocks",
            n,
            "positive rational atoms",
            t,
            "grid checks",
            g,
        )
        print("PASS simultaneous pair moments after one deleted signed observation")


if __name__ == "__main__":
    main()
