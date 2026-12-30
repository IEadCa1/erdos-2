"""Classify the 24 losses at main depths 0..2 and three optional digits.

--enumerate also runs the complete integer half-space intersection at q=2.
--fees takes eight triples of unscaled prices in increasing subset-mask
order. The three optional digits default to 3,5,7, with 3 as low bit.
"""

import json
import os
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from four_flags import check_extension, complete, expanded
from grid_rays import dot, primitive, rank
from ideal_system import require
from loss_profiles import edges, ratios

ROOT = Path(__file__).resolve().parent


def motions():
    """One representative from each orbit under permuting the three flags."""
    bank = json.loads((ROOT / "flag_motions.json").read_text(encoding="ascii"))
    require(len(bank) == 350, "orbit count")
    out = {}
    for j, (x, v) in enumerate(bank):
        require(
            len(x) == len(v) == 24
            and all(type(y) is int for y in x + v)
            and x[-1] > 0
            and v[-1] >= 0,
            "affine representative",
        )
        for p in permutations(range(3)):
            order = [
                sum(((s >> a) & 1) << b for b, a in enumerate(p)) for s in range(8)
            ]
            start = tuple(z for s in order for z in x[3 * s : 3 * s + 3])
            velocity = tuple(z for s in order for z in v[3 * s : 3 * s + 3])
            require(
                primitive(start) == start and tuple(x) <= start,
                "canonical representative",
            )
            if start in out:
                require(out[start] == (velocity, j), "conflicting descriptions")
            out[start] = velocity, j
    require(len(out) == 1489, "orbit expansion")
    return out


def vectors(q):
    require(type(q) is int and q >= 2, "second branching")
    return [
        tuple(a + (q - 2) * b for a, b in zip(x, v))
        for x, (v, _) in sorted(motions().items())
    ]


def upper_sets():
    """All nonempty up-sets, expressed by the first active depth per mask."""
    # Threshold is 3 on a missing row. The last row must be present.
    ans = set()
    for labels in product(range(4), repeat=8):
        if labels[-1] == 3 or any(labels[s] < labels[t] for s, t in edges(3)):
            continue
        x = tuple(
            0 if i < start else 2 if i == labels[-1] < 2 else 1
            for start in labels
            for i in range(3)
        )
        ans.add(primitive(x))
    return ans


def table(x, bases):
    g = ratios(bases)
    require(len(g) == 8 and len(x) == 24, "table dimensions")
    return [tuple(g[s] * t for t in x[3 * s : 3 * s + 3]) for s in range(8)]


def optimize(q, bases, fees):
    """Maximize a signed linear combination per unit of complete loss."""
    require(len(fees) == 24, "24 prices required")

    def item(x):
        y = sum(table(x, bases), ())
        z = tuple(t / y[-1] for t in y)
        return dot(z, fees), z

    return max(map(item, vectors(q)))


def separator(q):
    """A ray not obtainable by adding the up-set directions."""
    n = q - 1
    a = (0, 0, 0)
    b = (0, q, n)
    c = (0, q, q)
    d = (2 * q, q, q)
    z = (2 * q, 2 * q, 2 * q - 1)
    return sum((a, b, c, c, a, b, d, z), ())


def separation(x, q):
    a, b, c = zip(*(x[3 * s : 3 * s + 3] for s in range(8)))
    return 2 * q * (b[1] - c[1]) - 2 * (b[3] - b[2] + b[6]) + a[6]


def trajectory_check():
    # Rows are linear in q, including the change at q=2.
    W = [w for _, w in expanded(3, 2)]
    W3 = [w for _, w in expanded(3, 3)]
    terms = [
        [(i, u, v - u) for i, (u, v) in enumerate(zip(x, y)) if u or v]
        for x, y in zip(W, W3)
    ]
    rays = motions()
    upper = upper_sets()
    require(len(upper) == 886 and upper <= set(rays), "up-set rays")
    require(all(separation(x, 2) <= 0 for x in upper), "upper set inequality")
    sizes = Counter()
    heights = Counter()
    equalities = 0
    hit = set()
    true_count = 0
    for x, (v, j) in rays.items():
        zeros = []
        for i, coef in enumerate(terms):
            a = b = c = 0
            for idx, w, d in coef:
                a += w * x[idx]
                b += w * v[idx] + d * x[idx]
                c += d * v[idx]
            require(min(a, b, c) >= 0, "nonnegative coefficient")
            if not a:
                require(b == c == 0, "the face must persist")
                zeros.append(i)
        require(rank([W[i] for i in zeros]) == 23, "exposed ray")
        require(tuple(zeros) not in hit, "repeated tight pattern")
        hit.add(tuple(zeros))
        complete([x[3 * i : 3 * i + 3] for i in range(8)])
        if x in upper:
            require(
                v == tuple(int(bool(s) and not x[-3] and x[-2] > 0) for s in x),
                "parametric upper-set direction",
            )
        else:
            sizes[j] += 1
            heights[x[-1], v[-1]] += 1
            true_count += 1
        # Exact separation constant on this ray. The slack can have
        # degree three because the inequality contains the branching twice.
        values = []
        for z0 in range(4):
            y = tuple(r + z0 * w for r, w in zip(x, v))
            q = 2 + z0
            values.append(2 * q * y[-1] - (2 * q - 1) * separation(y, q))
        equalities += not any(values)
        # Recover 6 times the coefficients in powers of z0.
        c0, c1, c2, c3 = values
        cub = c3 - 3 * c2 + 3 * c1 - c0
        quad = 3 * (c2 - 2 * c1 + c0) - 3 * cub
        lin = 6 * (c1 - c0) - quad - cub
        require(
            c0 >= 0 and min(lin, quad, cub) >= 0 and (c0 > 0 or not any(values)),
            "polynomial gap",
        )
    require(
        heights == {(2, 2): 54, (3, 2): 549} and equalities == 88, "terminal values"
    )
    print("Equality rays in the sharp comparison", equalities)
    require(
        true_count == 603 and Counter(sizes.values()) == {3: 7, 6: 97},
        "additional orbits",
    )
    # Coefficients of each affine line are determined by q=2 and q=3.
    x = separator(2)
    v = tuple(z - y for z, y in zip(separator(3), x))
    require(
        x in rays and rays[x][0] == v and x not in upper,
        "separator is one of the moving rays",
    )
    for q in (2, 3, 7, 43):
        require(separation(separator(q), q) == 2 * q, "gap in rigid inequality")
    entries = check_extension((3, 5, 7), table(x, (3, 5, 7)))
    print(
        "Mod 420 counterexample, separation",
        separation(x, 2),
        "ideal values checked",
        entries,
    )
    print(
        "Upper sets",
        len(upper),
        "additional",
        true_count,
        "additional orbits",
        len(sizes),
    )
    print(
        "Candidate rays",
        len(hit),
        "active rank 23 on each",
        "trajectory inequalities",
        len(rays) * len(W),
    )
    return set(rays)


def enumeration(target):
    """Run the integer C++17 elimination and compare unduplicated lists."""
    rows = [w for name, w in expanded(3, 2)]
    priority = (0, 3, 2, 1, 6, 4, 5, 7)
    data = []
    for row in rows:
        h = max(priority.index(j // 3) for j, v in enumerate(row) if v)
        data.append(" ".join(map(str, (h, *row))))
    with TemporaryDirectory(prefix="c90-flags-") as name:
        exe = Path(name) / "intersection"
        run(
            [
                os.environ.get("CXX", "g++"),
                "-O3",
                "-std=c++17",
                "-ftrapv",
                "-Wall",
                "-Wextra",
                str(ROOT / "flag_intersect.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        ans = run(
            [str(exe)],
            check=False,
            input="\n".join(data) + "\n",
            text=True,
            capture_output=True,
        )
        require(ans.returncode == 0, ans.stderr[-300:])
        rows_out = [tuple(map(int, r.split())) for r in ans.stdout.splitlines()]
        trace = [tuple(map(int, r.split())) for r in ans.stderr.splitlines()]
    require(sorted(x[1] for x in trace) == list(range(120)), "each row considered once")
    require(rows_out == sorted(target), "complete halfspace intersection")
    print(
        "Integer enumeration, cuts",
        len(trace),
        "peak rays",
        max(x[2] for x in trace),
        "final",
        len(rows_out),
    )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--q", type=int, default=2)
    p.add_argument("--bases", nargs=3, type=int, default=(3, 5, 7))
    p.add_argument("--fees", nargs=24, type=F)
    p.add_argument("--ray", type=int)
    p.add_argument("--enumerate", action="store_true")
    args = p.parse_args()
    if args.fees is not None or args.ray is not None:
        if args.fees is not None:
            gain, amounts = optimize(args.q, args.bases, args.fees)
            print("Maximum per unit of complete loss", gain)
        else:
            rays = vectors(args.q)
            require(0 <= args.ray < len(rays), "ray index")
            y = sum(table(rays[args.ray], args.bases), ())
            amounts = [t / y[-1] for t in y]
        for i in range(8):
            print("Mask", i, *amounts[3 * i : 3 * i + 3])
        if not args.enumerate:
            return
    target = trajectory_check()
    if args.enumerate:
        enumeration(target)
        print("PASS complete rays and incidence for three single digits")
    else:
        print(
            "PASS affine family and incidence checks, use --enumerate for completeness"
        )


if __name__ == "__main__":
    main()
