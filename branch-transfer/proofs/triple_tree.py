"""Recognize the pairwise prefix data of three jointly distributed words.

The decision and witness both use exact arithmetic. Each pair is numbered
by its position in PAIRS. The two signs per row are encoded through the
probability that a pair separated at a particular depth. See TRIPLES.md.
"""

from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import lcm
from random import Random


PAIRS = ((0, 1), (0, 2), (1, 2))
SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def ensure(b, s):
    if not b:
        raise ArithmeticError(s)


def rows(caps, values):
    if len(caps) != len(values) or any(type(k) is not int or k < 2 for k in caps):
        raise ValueError("alphabet")
    if any(len(v) != 3 for v in values):
        raise ValueError("triple dimensions")
    return [(F(1),) * 3] + [tuple(F(x) for x in row) for row in values]


def violation(caps, values):
    """Return a separating inequality, or None. Only the last level changes
    when going from the binary to the larger-alphabet test."""
    a = rows(caps, values)
    debt = F(0)
    cuts = []
    for t, k in enumerate(caps, 1):
        if not all(0 <= x <= y for x, y in zip(a[t], a[t - 1])):
            return ("invalid pair", t)
        change = [y - x for x, y in zip(a[t], a[t - 1])]
        g = [2 * x - y for x, y in zip(a[t], a[t - 1])]
        for signs in SIGNS[0 if k == 2 else 1 :]:
            delta = 1 + sum(x * y for x, y in zip(signs, g)) - debt
            if delta < 0:
                return ("triple", t, signs, tuple(cuts), -delta)
        add = 2 * max(change) - sum(change)
        if add > 0:
            cuts.append((t, change.index(max(change))))
            debt += add
    return None


def build(caps, values):
    """Return a compact list of transitions on the five possible partitions.

    States 0, 1, 2 mean just that pair is together. A means all together
    and Z means all separate. The output consists of flows, not conditional
    probabilities. A failure returns None.
    """
    if violation(caps, values) is not None:
        return None
    a = rows(caps, values)
    x = F(1)
    ans = []
    for t, k in enumerate(caps, 1):
        prev = a[t - 1]
        now = a[t]
        m = [y - z for y, z in zip(prev, now)]
        new_loss = max(0, 2 * max(m) - sum(m))
        w = min(x, (sum(m) - new_loss) / F(2))
        new = [max(0, w - z) for z in m]
        remaining = w - sum(new)
        # When w<x no residual is left. Otherwise allocate the whole
        # remainder if possible, with direct A->Z available at arity >=3.
        for r in range(3):
            put = min(remaining, now[r] - (x - w) - new[r])
            ensure(put >= 0, "split capacities")
            new[r] += put
            remaining -= put
        ensure(remaining >= 0 and (k >= 3 or not remaining), "unplaced split")
        move = {("A", "A"): x - w, ("A", "Z"): remaining, ("Z", "Z"): 1 - sum(prev) + 2 * x}
        for r in range(3):
            move["A", r] = new[r]
            move[r, r] = now[r] - (x - w) - new[r]
            move[r, "Z"] = prev[r] - x - move[r, r]
        ensure(min(move.values()) >= 0, "negative flow")
        ans.append({edge: mass for edge, mass in move.items() if mass})
        x -= w
    verify(caps, values, ans)
    return ans


def verify(caps, values, flow):
    """Independent verification by partition refinement and conservation."""
    a = rows(caps, values)
    ensure(len(a) == len(flow) + 1, "witness depth")
    current = {"A": F(1)}
    for t, (k, stage) in enumerate(zip(caps, flow), 1):
        target = {}
        used = {}
        for (i, j), v in stage.items():
            ensure(v > 0 and i in current and j in ("A", 0, 1, 2, "Z"), "states")
            ensure(i == j or i == "A" or j == "Z", "merging separated words")
            ensure(k >= 3 or (i, j) != ("A", "Z"), "binary split")
            used[i] = used.get(i, 0) + v
            target[j] = target.get(j, 0) + v
        ensure(used == current and sum(target.values()) == 1, "conservation")
        current = target
        ensure(
            tuple(current.get("A", 0) + current.get(i, 0) for i in range(3)) == a[t], "wrong pair data"
        )


def atomize(caps, values, flow):
    """Construct 2q actual equiprobable triples for denominator q."""
    verify(caps, values, flow)
    q = lcm(*(v.denominator for row in rows(caps, values) for v in row))
    cells = [("A", [0, 0, 0]) for _ in range(2 * q)]
    radix = 1
    for k, stage in zip(caps, flow):
        moves = {}
        for (i, j), mass in stage.items():
            n = 2 * q * mass
            ensure(n.denominator == 1, "atom count")
            moves.setdefault(i, []).extend([j] * int(n))
        for t, (i, words) in enumerate(cells):
            j = moves[i].pop()
            if i != j:
                if i == "A" and j == "Z":
                    ensure(k >= 3, "third digit")
                    words[1] += radix
                    words[2] += 2 * radix
                elif i == "A":
                    words[3 - sum(PAIRS[j])] += radix
                else:
                    words[PAIRS[i][0]] += radix
            cells[t] = (j, words)
        radix *= k
    result = [w for _, w in cells]
    ensure(average(caps, result) == rows(caps, values)[1:], "word probabilities")
    return result


def average(caps, atoms):
    R = 1
    out = []
    for k in caps:
        R *= k
        out.append(tuple(F(sum((a[i] - a[j]) % R == 0 for a in atoms), len(atoms)) for i, j in PAIRS))
    return out


def separation():
    # Every old single-level signed triangle, sibling inequality and
    # single-level matrix test holds, but the third level is incompatible.
    g = [(F(1), 0, 0), (0, F(1, 2), F(1, 2)), (F(-1, 3),) * 3]
    a = []
    prev = (1, 1, 1)
    for r in g:
        p = tuple(F(x + y, 2) for x, y in zip(prev, r))
        ensure(all(0 <= x <= y for x, y in zip(p, prev)), "sibling test")
        ensure(min(1 + sum(x * y for x, y in zip(s, r)) for s in SIGNS) >= 0, "old triangle")
        x, y, z = r
        ensure(max(map(abs, r)) <= 1 and 1 + 2 * x * y * z >= x * x + y * y + z * z, "Gram matrix")
        prev = p
        a.append(p)
    ensure(build([2, 2], a[:2]) is not None, "first two digits")
    v = violation([2, 2, 2], a)
    ensure(v == ("triple", 3, (1, 1, 1), ((2, 0),), F(1, 2)), "strict separation")
    ensure(build([2, 2, 3], a) is not None, "role of alphabet")
    return v


def exhaustive(caps, q):
    # Enumerate every decreasing triple on the q-grid and, independently,
    # the empirical marginals of every multiset of 2q deterministic atoms.
    R = 1
    for k in caps:
        R *= k
    atom_types = set()
    for y, z in product(range(R), repeat=2):
        atom_types.add(tuple(int(x) for row in average(caps, [(0, y, z)]) for x in row))
    # Repeated Minkowski sums, with collisions merged.
    possible = {(0,) * (3 * len(caps))}
    for _ in range(2 * q):
        possible = {tuple(a + b for a, b in zip(v, w)) for v in possible for w in atom_types}
    seq = [tuple(reversed(xs)) for xs in combinations_with_replacement(range(q + 1), len(caps))]
    tested = good = 0
    for triples in product(seq, repeat=3):
        key = tuple(2 * x for row in zip(*triples) for x in row)
        data = [tuple(F(x, q) for x in row) for row in zip(*triples)]
        out = build(caps, data)
        ensure((key in possible) == (out is not None), "grid comparison")
        tested += 1
        good += int(out is not None)
    return tested, good


if __name__ == "__main__":
    print("Forbidden three-level data, excess", separation()[-1])
    for alph, q in [((2, 2), 5), ((2, 2, 2), 2), ((2, 3), 3), ((3, 2, 2), 2)]:
        print("Alphabets", alph, "grid denominator", q, "tested and feasible", exhaustive(alph, q))
    rng = Random(453281)
    for j in range(120):
        caps = [rng.choice([2, 2, 3, 5]) for _ in range(1 + j % 13)]
        vals = []
        for i in range(12):
            r = [0, 0, 0]
            radix = 1
            for k in caps:
                if rng.randrange(3) == 0:
                    for t in range(3):
                        r[t] += radix * rng.randrange(k)
                radix *= k
            vals.append(r)
        data = average(caps, vals)
        flow = build(caps, data)
        ensure(flow is not None, "rejected a true law")
        atomize(caps, data, flow)
    print("PASS recognition and reconstruction of three-word pair marginals")
