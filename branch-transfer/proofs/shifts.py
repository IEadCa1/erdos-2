"""Construct a matching and a minimum vertex cover for two shifted cells.

Input rows are (modulus,residue).  The graph uses the whole common
divisor, including the higher digits of the base.  See SHIFTS.md.
"""

from argparse import ArgumentParser
from math import gcd, lcm
from pathlib import Path
from random import Random
import json
from triple_tree import ensure


def powers(n):
    out = []
    j = 2
    while j * j <= n:
        if n % j == 0:
            y = 1
            while n % j == 0:
                y *= j
                n //= j
            out.append((j, y))
        j += 1
    if n > 1:
        out.append((n, n))
    return out


def parts(rows, b, x, h):
    ensure(type(b) is int and b > 1 and type(h) is int and type(x) is int, "grid")
    ensure(len(set(m for m, a in rows)) == len(rows), "distinct moduli")
    fac = powers(b)
    ensure(all(h % q and h % (q // p) == 0 for p, q in fac), "change every final digit")
    left = {}
    right = {}
    for j, (m, a) in enumerate(rows):
        ensure(type(m) is int and m > 1 and type(a) is int, "integer row")
        if not any(m % q == 0 for p, q in fac):
            continue
        if (a - x) % gcd(m, b) == 0:
            left[j] = (m, a)
        if (a - x - h) % gcd(m, b) == 0:
            right[j] = (m, a)
    ensure(not (left.keys() & right.keys()), "bipartition")
    # Include ij iff there is one integer t satisfying t=x mod b,
    # t=a_i mod m_i and t+h=a_j mod m_j.
    return {
        i: [j for j, (v, a) in right.items() if (a - u - h) % gcd(m, v) == 0]
        for i, (m, u) in left.items()
    }


def konig(G):
    """Use augmenting paths, then reachability from unmatched left vertices."""
    L, R = {}, {}
    for base in G:
        visited = {base}
        pred = {}
        todo = [base]
        walk = None
        for cur in todo:
            for j in G[cur]:
                if j in pred:
                    continue
                pred[j] = cur
                if j not in R:
                    walk = j
                    break
                if R[j] not in visited:
                    visited.add(R[j])
                    todo.append(R[j])
            if walk is not None:
                break
        while walk is not None:
            i = pred[walk]
            older = L.get(i)
            L[i] = walk
            R[walk] = i
            walk = older
    Z = set(G) - set(L)
    Q = list(Z)
    seen = set()
    for i in Q:
        for j in G[i]:
            if L.get(i) == j or j in seen:
                continue
            seen.add(j)
            ensure(j in R, "augmenting path remains")
            if R[j] not in Z:
                Q.append(R[j])
                Z.add(R[j])
    cover = (set(G) - Z) | seen
    ensure(
        len(set(L.values())) == len(L) == len(cover) and all(j in G[i] for i, j in L.items()), "matching"
    )
    ensure(all(i in cover or j in cover for i in G for j in G[i]), "vertex cover")
    return sorted(L.items()), sorted(cover)


def tests():
    ensure(konig(parts([(8, 0), (16, 2)], 4, 0, 2))[0] == [(0, 1)], "higher bits agree")
    ensure(not konig(parts([(8, 0), (16, 2)], 4, 0, 6))[0], "higher bits disagree")
    rng = Random(21239)
    period = 2**5 * 3**3 * 5
    moduli = [j for j in range(2, period + 1) if period % j == 0]
    checked = positive = changed = 0
    for b in (2, 3, 4, 8, 9, 12, 24, 36):
        fs = powers(b)
        shifts = [
            h
            for h in range(1, period)
            if all(h % q and h % (q // p) == 0 for p, q in fs)
            and all(h % q == 0 for p, q in powers(period) if b % p)
        ]
        for _ in range(16):
            rows = [(d, rng.randrange(d)) for d in moduli if d >= 4 and rng.randrange(6)]
            keep = [(d, a) for d, a in rows if not any(d % q == 0 for p, q in fs)]
            survivors = {t for t in range(period) if all((t - a) % d for d, a in keep)}
            covered = [{j for j, (d, a) in enumerate(rows) if t % d == a} for t in range(period)]
            missing = {t for t in survivors if not covered[t]}
            h = rng.choice(shifts)
            ensure(all((t + h) % period in survivors for t in survivors), "retained invariance")
            for x in range(b):
                G = parts(rows, b, x, h)
                links, c = konig(G)
                actual = {
                    (i, j)
                    for t in range(x, period, b)
                    for i in covered[t]
                    for j in covered[(t + h) % period]
                    if i in G and any(rows[j][0] % q == 0 for p, q in fs)
                }
                ensure(actual == {(i, j) for i in G for j in G[i]}, "full CRT test")
                lhs = sum(1 for t in survivors if t % b == x) - sum(
                    1 for t in missing if t % b in (x, (x + h) % b)
                )
                caps = sorted(
                    (period // lcm(b, d) for d, a in rows if any(d % q == 0 for p, q in fs)),
                    reverse=True,
                )
                ensure(
                    lhs <= sum(period // lcm(b, rows[i][0]) for i in c) <= sum(caps[: len(links)]),
                    "one price per vertex of a cover",
                )
                checked += 1
                positive += int(lhs > 0)
                changed += int(len(links) < min(len(G), len({j for row in G.values() for j in row})))
    ensure(positive > 0 and changed > 0, "nontrivial matching tests")
    print("Shifted grids", checked, "positive demands", positive, "noncomplete matches", changed)
    print("PASS simultaneous shifted hits, full gcd and paired certificates")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path)
    args = ap.parse_args()
    if args.path:
        d = json.loads(args.path.read_text("utf-8"))
        m, c = konig(parts(d["rows"], d["modulus"], d["cell"], d["shift"]))
        print("Maximum matching on zero-based row indices", m)
        print("Minimum vertex cover", c)
        print("PASS common size", len(m))
    else:
        tests()
