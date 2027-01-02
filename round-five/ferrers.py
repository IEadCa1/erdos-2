"""Sharp survivor counts for a grid with fractional row, column and cell budgets.

The outer search enumerates *partitions*, never placements or histories.
For each partition a three-equation simplex proposes matching upper and
lower prices. Independent checks use only rational inequalities. See GRID.md.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm
from argparse import ArgumentParser
from common import check


def shape(rows, width):
    g = tuple(sorted(rows, reverse=True))
    check(
        g
        and type(width) is int
        and width > 0
        and all(type(x) is int and 0 <= x <= width for x in g),
        "grid",
    )
    return g


def partitions(h, w, n):
    """All nonincreasing vectors of length h in [0,w] with sum n."""
    if not 0 <= n <= h * w:
        return
    if not h:
        yield ()
        return
    for x in range(min(w, n), (n + h - 1) // h - 1, -1):
        for tail in partitions(h - 1, x, n - x):
            yield (x,) + tail


def residuals(g, w):
    """Cost at each integral choice of i rows and j columns."""
    z = [0] * (w + 1)
    out = [(len(g), j, 0) for j in range(w + 1)]
    for i in reversed(range(len(g))):
        for j in range(g[i]):
            z[j] += g[i] - j
        out.extend((i, j, v) for j, v in enumerate(z))
    return out


@dataclass(frozen=True)
class Price:
    row: F
    col: F
    constant: F
    mix: tuple
    minimum: F


def verify(g, w, B, A, p):
    """Check the dual for every layout and a mixture on the nested layout."""
    g = shape(g, w)
    check(min(B, A, p.row, p.col, p.minimum) >= 0, "directions")
    check(
        all(
            p.constant <= p.row * i + p.col * j + sum(max(x - j, 0) for x in g[i:])
            for i in range(len(g) + 1)
            for j in range(w + 1)
        ),
        "cuts",
    )
    check(p.minimum == p.constant - p.row * B - p.col * A, "dual value")
    check(
        1 <= len(p.mix) <= 3
        and all(
            type(i) is int
            and type(j) is int
            and 0 <= i <= len(g)
            and 0 <= j <= w
            and t > 0
            for i, j, t in p.mix
        ),
        "integral patterns",
    )
    check(
        sum(t for i, j, t in p.mix) == 1
        and sum(i * t for i, j, t in p.mix) <= B
        and sum(j * t for i, j, t in p.mix) <= A,
        "mix budgets",
    )
    cost = sum(t * sum(max(0, k - j) for k in g[i:]) for i, j, t in p.mix)
    check(cost == p.minimum, "matching price")
    return p


def solve(g, w, B, A, *, audit=True):
    """Minimize expected F(i,j) with E i <= B and E j <= A.

    F decreases, so both means can be saturated after truncation. All
    pricing and pivot decisions below are made with integer determinants.
    """
    g = shape(g, w)
    check(all(type(x) in (int, F) and x >= 0 for x in (A, B)), "budget")
    h = len(g)
    b, a = F(min(h, B)), F(min(w, A))
    pts = residuals(g, w)
    s = lcm(a.denominator, b.denominator)
    x, y = int(b * s), int(a * s)
    # The corners are (h,0), (h,w), (0,0), (0,w).
    bottom = h * (w + 1)
    base = [0, bottom, bottom + w] if b * w + a * h <= h * w else [0, w, bottom + w]
    used = set()
    while True:
        key = tuple(sorted(base))
        check(key not in used, "repeated basis")
        used.add(key)
        p = [pts[i] for i in base]
        adj = []
        for k in range(3):
            i, j, _ = p[(k + 1) % 3]
            u, v, _ = p[(k + 2) % 3]
            adj.append((j - v, u - i, i * v - u * j))
        det = sum(c for _, _, c in adj)
        check(det != 0, "singular basis")
        if det < 0:
            det = -det
            adj = [(-i, -j, -k) for i, j, k in adj]
        weights = [i * x + j * y + k * s for i, j, k in adj]
        check(min(weights) >= 0, "basis feasibility")
        r, c, d = [sum(p[k][2] * adj[k][i] for k in range(3)) for i in range(3)]
        # Bland's rule, with an exact zero test and rational ratio ties.
        enter = next(
            (
                k
                for k, (i, j, value) in enumerate(pts)
                if det * value < r * i + c * j + d
            ),
            None,
        )
        if enter is None:
            break
        u, v, _ = pts[enter]
        steps = [i * u + j * v + k for i, j, k in adj]
        leave = min(
            (F(weights[k], step), base[k], k)
            for k, step in enumerate(steps)
            if step > 0
        )[2]
        base[leave] = enter
    # At a saturated outer edge a supporting plane may slope upward.
    # Flatten such a slope at the right boundary using monotonicity.
    d += max(0, r) * h + max(0, c) * w
    r, c = min(0, r), min(0, c)
    mix = tuple(
        (i, j, F(t, det * s)) for (i, j, _), t in zip(p, weights, strict=True) if t
    )
    # With a zero optimum the constant zero plane works on all
    # budgets, including the part outside the truncated rectangle.
    if d + r * b + c * a == 0:
        r = c = d = 0
    z = Price(F(-r, det), F(-c, det), F(d, det), mix, F(d + r * b + c * a, det))
    return verify(g, w, B, A, z) if audit else z


def capacity(h, w, B, A, D):
    """Maximum size of any survivor set allowed by the three budgets.

    Supply each positive cell with total price >=1. Existence at size
    n implies existence at every smaller size by deleting cells.
    """
    check(type(h) is int and type(w) is int and min(h, w) > 0, "grid size")
    check(all(type(x) in (int, F) and x >= 0 for x in (A, B, D)), "budget")

    def find(n):
        for g in partitions(h, w, n):
            z = solve(g, w, B, A, audit=False)
            if z.minimum <= D:
                return g, verify(g, w, B, A, z)
        return None

    lo, hi = 0, h * w + 1
    hit = find(0)
    while lo + 1 < hi:
        n = (lo + hi) // 2
        good = find(n)
        if good:
            lo, hit = n, good
        else:
            hi = n
    # Verify only the final separating layer and the one attaining layout.
    cuts = {}
    for g in partitions(h, w, hi):
        z = solve(g, w, B, A)
        check(z.minimum > D, "missing obstruction")
        key = (z.row, z.col, z.constant)
        cuts[key] = cuts.get(key, 0) + 1
    check(hit and sum(hit[0]) == lo and hit[1].minimum <= D, "attained area")
    return lo, hit, cuts


def report(h, w, B, A, D):
    n, (g, p), cuts = capacity(h, w, B, A, D)
    print("Grid", h, "by", w, "row", B, "column", A, "cell", D)
    print("Maximum area", n, "attained by", *g, "singleton cost", p.minimum)
    print("Mixture", *(f"({i},{j})@{z}" for i, j, z in p.mix))
    print(
        "Blocked at",
        n + 1,
        "partitions",
        sum(cuts.values()),
        "distinct cuts",
        len(cuts),
    )
    print("Necessary pure reciprocal sum", F(h * w - n, h * w))
    return n


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--grid", type=int, nargs=2, default=(12, 7))
    cli.add_argument(
        "--budgets",
        type=F,
        nargs=3,
        default=[F(0), F(7, 5), F(3, 5)],
        metavar=("ROW", "COLUMN", "CELL"),
    )
    opt = cli.parse_args()
    report(*opt.grid, *opt.budgets)
    print("PASS fractional survivor bound on the specified grid")
