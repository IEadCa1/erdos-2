"""Choose the order of binary and ternary digits for maximal cell overlaps.

This is a constructive test on marginal histograms. A failure returns a
cut in the divisor lattice with a small obstruction on each outgoing edge.
Only the selected chain of prefix moduli is being tested.
"""

import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path
from random import Random

from four_packets import solve as solve4
from four_packets import verify as verify4
from ordered_labels import check, obstruction, three


def validate(counts):
    check(counts and all(len(row) == len(counts[0]) for row in counts), "input width")
    m = len(counts[0])
    check(m >= 2, "nonempty alphabet")
    n = m
    for p in (2, 3):
        while not n % p:
            n //= p
    check(n == 1, "modulus must be 2-3-smooth")
    D = sum(counts[0])
    check(
        D > 0
        and all(
            all(type(t) is int and t >= 0 for t in row) and sum(row) == D
            for row in counts
        ),
        "sample sizes",
    )
    return D, m


def local(counts, D, m, r, p):
    result = []
    for row in counts:
        terms = tuple(sum(row[r + t * m :: p * m]) for t in range(p))
        result.append(terms + (D - sum(terms),))
    return result


def decision(counts, D, m, p):
    atoms = []
    for r in range(m):
        sets = local(counts, D, m, r, p)
        if p == 2:
            fault = obstruction(sets, D)
            if fault:
                i, x = fault
                return {"cell": r, "rows": i, "medians": x}
            A = []
            for active, right, n in three(sets, D):
                y = tuple(
                    (right >> i) & 1 if (active >> i) & 1 else 2
                    for i in range(len(sets))
                )
                A.append((n, y))
        else:
            answer = solve4(sets)
            verify4(sets, answer)
            if "rows" in answer:
                return dict(cell=r, **answer)
            A = answer["atoms"]
        atoms.append(A)
    return {"slices": atoms}


def glue(samples, laws, m, p):
    for r, law in enumerate(laws):
        choices = defaultdict(list)
        for n, y in law:
            active = tuple(i for i, a in enumerate(y) if a != p)
            choices[active].append((n, y))
        nxt = Counter()
        for x, v in samples.items():
            active = tuple(i for i, a in enumerate(x) if a % m == r)
            stack = choices[active]
            while v:
                check(stack, "missing common active set")
                n, y = stack.pop()
                h = min(n, v)
                out = tuple(a if t == p else a + m * t for a, t in zip(x, y))
                nxt[out] += h
                if n > h:
                    stack.append((n - h, y))
                v -= h
        check(not any(choices.values()), "leftover conditional samples")
        samples = nxt
    return samples


def solve(counts, order=None):
    D, M = validate(counts)
    if order is not None:
        check(all(p in (2, 3) for p in order) and prod(order) == M, "requested order")
    parents = {1: None}
    bad = []
    queue = [1]
    for level, m in enumerate(queue):
        if m == M:
            break
        for p in (2, 3) if order is None else [order[level]]:
            child = m * p
            if M % child != 0 or child in parents:
                continue
            ans = decision(counts, D, m, p)
            if "slices" in ans:
                parents[child] = (m, p, ans["slices"])
                queue.append(child)
            else:
                bad.append(dict(modulus=m, prime=p, **ans))
    if M not in parents:
        return {
            "reachable": sorted(parents),
            "cut": [x for x in bad if x["modulus"] * x["prime"] not in parents],
        }
    path = []
    m = M
    while m != 1:
        m, p, slices = parents[m]
        path.append((m, p, slices))
    samples = Counter({(0,) * len(counts): D})
    for m, p, slices in reversed(path):
        samples = glue(samples, slices, m, p)
    return {
        "order": [j for i, j, s in reversed(path)],
        "atoms": [(v, x) for x, v in sorted(samples.items())],
    }


def verify(counts, answer, required=None):
    D, M = validate(counts)
    n = len(counts)
    if "atoms" in answer:
        seq = answer["order"]
        check(
            prod(seq) == M
            and all(z in (2, 3) for z in seq)
            and (required is None or list(seq) == list(required)),
            "output order",
        )
        count = [[0] * M for row in counts]
        moduli = []
        m = 1
        for p in seq:
            m *= p
            moduli.append(m)
        totals = {
            b: [[sum(row[r::b]) for r in range(b)] for row in counts] for b in moduli
        }
        for v, x in answer["atoms"]:
            check(
                type(v) is int
                and v > 0
                and len(x) == n
                and all(type(u) is int and 0 <= u < M for u in x),
                "atom",
            )
            for i, a in enumerate(x):
                count[i][a] += v
            for b in moduli:
                z = totals[b]
                for i, j in combinations(range(n), 2):
                    u, t = x[i] % b, x[j] % b
                    check(
                        u == t or (z[i][u] > z[j][u] and z[j][t] > z[i][t]), "inclusion"
                    )
        check(all(list(row) == a for row, a in zip(counts, count)), "marginals")
        return
    cut = set(answer["reachable"])
    check(
        1 in cut and M not in cut and all(m > 0 and not M % m for m in cut),
        "divisor cut",
    )
    if required is None:
        claims = {
            (m, p)
            for m in cut
            for p in (2, 3)
            if not M % (m * p) and (m * p) not in cut
        }
    else:
        claims = set()
        m = 1
        for p in required:
            if m in cut and m * p not in cut:
                claims.add((m, p))
            m *= p
        check(m == M, "chain endpoint")
    for bad in answer["cut"]:
        m, p = bad["modulus"], bad["prime"]
        r = bad["cell"]
        check((m, p) in claims and 0 <= r < m, "boundary step")
        data = local(counts, D, m, r, p)
        if p == 3:
            verify4(data, bad)
        else:
            ids = bad["rows"]
            check(
                len(ids) == len(set(ids)) == 3 and all(0 <= i < n for i in ids),
                "triple",
            )
            t = tuple(sorted(data[i][j] for i in ids)[1] for j in range(3))
            check(t == tuple(bad["medians"]) and sum(t) > D, "binary obstruction")
        claims.remove((m, p))
    check(not claims, "unchecked outgoing edge")


def brute(counts, seq):
    rows = [
        tuple(
            sorted(set(permutations([x for x, v in enumerate(row) for i in range(v)])))
        )
        for row in counts
    ]
    for rest in product(*rows[1:]):
        ans = {"order": seq, "atoms": [(1, x) for x in zip(rows[0][0], *rest)]}
        try:
            verify(counts, ans)
        except ValueError:
            continue
        return True
    return False


def regression():
    total = one = none = 0
    words = [
        tuple(t.count(i) for i in range(6))
        for t in combinations_with_replacement(range(6), 2)
    ]
    for test in combinations_with_replacement(words, 3):
        good = 0
        for seq in [(2, 3), (3, 2)]:
            ans = solve(test, seq)
            verify(test, ans, seq)
            check(("atoms" in ans) == brute(test, seq), "two-sample enumeration")
            good += int("atoms" in ans)
        ans = solve(test)
        verify(test, ans)
        check(bool(good) == ("atoms" in ans), "best chain")
        total += 1
        one += int(good == 1)
        none += int(not good)
    print("Three rows modulo six", total, "one order only", one, "neither order", none)
    rng = Random(2323)
    choices = 0
    for M, sequence in [(12, (2, 2, 3)), (18, (2, 3, 3)), (24, (2, 2, 2, 3))]:
        seqs = sorted(set(permutations(sequence)))
        for _ in range(37):
            test = [[0] * M for i in range(5)]
            for row in test:
                for i in range(2):
                    row[rng.randrange(M)] += 1
            ans = solve(test)
            verify(test, ans)
            check(any(brute(test, s) for s in seqs) == ("atoms" in ans), "mixed lift")
            choices += 1
    print("Higher mixed-word tests", choices)
    print("PASS selecting a digit order and separating all failed chains")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("path", nargs="?", type=Path)
    ap.add_argument("--order", nargs="+", type=int)
    args = ap.parse_args()
    if args.path:
        counts = json.loads(args.path.read_text(encoding="utf-8"))["counts"]
        ans = solve(counts, args.order)
        verify(counts, ans, args.order)
        print(json.dumps(ans, separators=(",", ":")))
    else:
        regression()
