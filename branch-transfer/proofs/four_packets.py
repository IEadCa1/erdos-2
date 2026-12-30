"""Four nominal labels with fixed marginal row counts.

Flat modulo four, or the three children and the outside of a ternary node.
Use ordered_labels.py for the tree retaining parity inside modulo four.
The construction colors weighted packets and verifies every pair directly.
"""

import json
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from random import Random

from ordered_labels import check, setup


def parts(counts):
    D, _ = setup(counts)
    check(len(counts[0]) == 4, "four labels required")
    nodes = []
    for c in range(4):
        thresholds = sorted({D} | {row[c] for row in counts if row[c]})
        left = 0
        for high in thresholds:
            S = sum((1 << i) for i, row in enumerate(counts) if row[c] >= high)
            nodes.append((c, S, high - left, high))
            left = high
    adj = [0] * len(nodes)
    for i, j in combinations(range(len(nodes)), 2):
        if nodes[i][0] == nodes[j][0] or nodes[i][1] & nodes[j][1]:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return nodes, adj


def members(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def full_cliques(adj):
    """Maximal cliques by pivoting. No approximation to the weight test."""

    def rec(take, left, done):
        if not left | done:
            yield take
            return
        v = max(members(left | done), key=lambda i: (left & adj[i]).bit_count())
        for i in members(left & ~adj[v]):
            flag = 1 << i
            yield from rec(take | flag, left & adj[i], done & adj[i])
            left ^= flag
            done |= flag

    yield from rec(0, (1 << len(adj)) - 1, 0)


def obstruction(counts):
    nodes, adj = parts(counts)
    D = sum(counts[0])
    for C in full_cliques(adj):
        ids = tuple(members(C))
        if sum(nodes[i][2] for i in ids) > D:
            return tuple(
                max([0] + [nodes[i][3] for i in ids if nodes[i][0] == c])
                for c in range(4)
            )
    return None


def small_witness(counts):
    if obstruction(counts) is None:
        return None
    rows = list(range(len(counts)))
    for j in reversed(range(len(counts))):
        rest = [i for i in rows if i != j]
        if rest and obstruction([counts[i] for i in rest]):
            rows = rest
    check(len(rows) <= 4, "four-row theorem")
    return {"rows": rows, "thresholds": obstruction([counts[i] for i in rows])}


def solve(counts):
    bad = small_witness(counts)
    if bad:
        return bad
    nodes, adj = parts(counts)
    cliques = list(full_cliques(adj))
    weights = [v for c, S, v, t in nodes]
    arms = [
        tuple(i for i, (label, S, v, t) in enumerate(nodes) if label == c)
        for c in range(4)
    ]
    D = sum(counts[0])
    full = (1 << len(counts)) - 1
    atoms = []
    while D:
        residual = [
            (mask, D - sum(weights[i] for i in members(mask))) for mask in cliques
        ]
        check(min(s for mask, s in residual) >= 0, "clique bound")
        for chosen in product(*([i for i in arm if weights[i]] for arm in arms)):
            seen = 0
            key = 0
            for i in chosen:
                if seen & nodes[i][1]:
                    break
                seen |= nodes[i][1]
                key |= 1 << i
            else:
                if seen != full:
                    continue
                amount = min(
                    [weights[i] for i in chosen]
                    + [s for mask, s in residual if not mask & key]
                )
                if amount <= 0:
                    continue
                w = tuple(
                    next(nodes[i][0] for i in chosen if nodes[i][1] >> j & 1)
                    for j in range(len(counts))
                )
                atoms.append((amount, w))
                for i in chosen:
                    weights[i] -= amount
                D -= amount
                break
        else:
            raise ArithmeticError("expected a color class")
    check(not any(weights), "leftover packets")
    return {"atoms": atoms}


def verify(counts, result):
    D, _ = setup(counts)
    n = len(counts)
    check(len(counts[0]) == 4, "four symbols")
    if "atoms" in result:
        seen = [[0] * 4 for i in counts]
        total = 0
        for v, labels in result["atoms"]:
            check(type(v) is int and v > 0 and len(labels) == n, "color counts")
            total += v
            for i, c in enumerate(labels):
                check(type(c) is int and 0 <= c < 4, "label")
                seen[i][c] += v
                for j, b in enumerate(labels):
                    if c != b:
                        check(counts[i][c] > counts[j][c], "pair not nested")
        check(
            total == D and all(list(a) == b for a, b in zip(counts, seen)),
            "wrong marginals",
        )
        return
    rows = result["rows"]
    t = result["thresholds"]
    check(
        len(t) == 4 and all(type(x) is int and 0 <= x <= D for x in t) and sum(t) > D,
        "thresholds",
    )
    check(len(set(rows)) == len(rows) <= 4 and all(0 <= i < n for i in rows), "witness")
    for a, b in combinations(range(4), 2):
        if t[a] * t[b]:
            check(
                any(counts[i][a] >= t[a] and counts[i][b] >= t[b] for i in rows),
                "missing intersection",
            )


BOUNDARY = ((4, 4, 4, 3), (5, 3, 3, 4), (3, 5, 3, 4), (3, 3, 5, 4))


def brute(data):
    words = [
        sorted(set(permutations([j for j, x in enumerate(row) for _ in range(x)])))
        for row in data
    ]
    for others in product(*words[1:]):
        atoms = [(1, c) for c in zip(words[0][0], *others)]
        try:
            verify(data, {"atoms": atoms})
        except ValueError:
            continue
        return True
    return False


def tests():
    witness = solve(BOUNDARY)
    verify(BOUNDARY, witness)
    check(
        witness["thresholds"] == (4, 4, 4, 4) and len(witness["rows"]) == 4,
        "sharp obstruction",
    )
    for omit in range(4):
        test = BOUNDARY[:omit] + BOUNDARY[omit + 1 :]
        result = solve(test)
        verify(test, result)
        check("atoms" in result, "single deletion")
    print("All four one-row deletions lift at denominator 15")
    good = bad = 0
    for D, n in [(2, 5), (3, 3)]:
        rows = [
            tuple(r.count(i) for i in range(4))
            for r in combinations_with_replacement(range(4), D)
        ]
        for test in combinations_with_replacement(rows, n):
            result = solve(test)
            verify(test, result)
            possible = "atoms" in result
            check(possible == brute(test), "brute sample check")
            good += int(possible)
            bad += int(not possible)
    print("Small exact problems", good + bad, "obstructions", bad)
    rng = Random(412)
    total = 0
    for _ in range(300):
        D = rng.randrange(2, 33)
        a = []
        for j in range(rng.randrange(4, 14)):
            points = [0] + sorted(rng.randrange(D + 1) for i in range(3)) + [D]
            a.append(tuple(points[i + 1] - points[i] for i in range(4)))
        result = solve(a)
        verify(a, result)
        total += int("atoms" in result)
    print("Larger random cases", 300, "realizable", total)
    print("PASS four-label clique witnesses and integral lift")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path)
    args = ap.parse_args()
    if args.path:
        data = json.loads(args.path.read_text(encoding="utf-8"))["counts"]
        result = solve(data)
        verify(data, result)
        print(json.dumps(result, separators=(",", ":")))
    else:
        tests()
