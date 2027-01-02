"""Projection of a limited number of whole labels onto two coprime axes.

Only the atom supplies may be reduced. Every retained part of a given
row uses one common residue on the product. No independent-label model
for the two projections is used.
"""

from fractions import Fraction as F
from itertools import product
from dataclasses import dataclass
from common import check


def exact(v):
    check(
        all(type(x) in (int, F) and x >= 0 for x in v),
        "nonnegative rational capacities",
    )
    return tuple(map(F, v))


def count_profile(a, b):
    """A concave column-sum bound, valid for any two finite marginals."""
    a, b = exact(a), exact(b)
    check(a and b, "nonempty axes")

    def upper(x, y):
        inc = []
        for cap in y:
            spent = F()
            for z in sorted(x, reverse=True):
                v = min(cap - spent, z)
                inc.append(v)
                spent += v
        out = [F()]
        for g in sorted(inc, reverse=True):
            out.append(out[-1] + g)
        return out

    return tuple(
        min(x, y, sum(a), sum(b)) for x, y in zip(upper(a, b), upper(b, a), strict=True)
    )


def support_profile(a, b):
    """Exhaust the possible supports. For a fixed support the inner
    minimum is the bipartite weighted vertex-cover capacity."""
    a, b = exact(a), exact(b)
    n, m = len(a), len(b)
    check(n * m <= 16 and n and m, "tiny exhaustive test")
    rows = [
        sum((q for i, q in enumerate(a) if not (u >> i & 1)), F())
        for u in range(1 << n)
    ]
    cols = [sum((q for j, q in enumerate(b) if v >> j & 1), F()) for v in range(1 << m)]
    joins = [0] * (1 << n)
    best = [F()] * (n * m + 1)
    for mask in range(1 << (n * m)):
        cost = rows[0]
        for u in range(1, 1 << n):
            bit = u & -u
            joins[u] = joins[u - bit] | (
                (mask >> ((bit.bit_length() - 1) * m)) & ((1 << m) - 1)
            )
            cost = min(cost, rows[u] + cols[joins[u]])
        k = mask.bit_count()
        if cost > best[k]:
            best[k] = cost
    return tuple(best)


def threshold(total, atoms, congestion):
    """Loss conditional on normalized target marginals (or cell caps)."""
    z = F()
    ans = F()
    kstar = 0
    for i, u in enumerate(sorted(exact(atoms), reverse=True), 1):
        if i >= len(congestion) or congestion[i] >= 1:
            break
        z += u
        loss = (z - total * congestion[i]) / (1 - congestion[i])
        if loss > ans:
            ans = loss
            kstar = i
    return ans, kstar


def cut_capacity(A, B, caps, u, v):
    """A is the first marginal, B the second. Left part U and right part V
    are on the source side of the cut."""
    return (
        sum((a for i, a in enumerate(A) if not u >> i & 1), F())
        + sum((b for j, b in enumerate(B) if v >> j & 1), F())
        + sum(
            (
                caps[i][j]
                for i in range(len(A))
                if u >> i & 1
                for j in range(len(B))
                if not v >> j & 1
            ),
            F(),
        )
    )


def assignment_value(A, B, weights, choices):
    cap = [[F() for _ in B] for _ in A]
    for w, (i, j) in zip(weights, choices, strict=True):
        cap[i][j] += w
    # Given U, put j on the source side whenever its incoming capacity
    # from U would exceed the price of cutting its outgoing edge.
    out = []
    for u in range(1 << len(A)):
        v = sum(
            1 << j
            for j, b in enumerate(B)
            if sum(z[j] for i, z in enumerate(cap) if u >> i & 1) > b
        )
        out.append((cut_capacity(A, B, cap, u, v), u, v))
    return min(out)


@dataclass(frozen=True)
class Split:
    prefix: tuple
    u: int
    v: int


def enumerate_cuts(A, B, weights, families, limit):
    """Prove that the total assignable amount is at most limit.
    A leaf prices a partial placement and grants every as-yet unassigned
    atom whose family can cross this cut. Return a counterexample on failure.
    """
    A, B, weights = exact(A), exact(B), exact(weights)
    check(
        len(weights) == len(families) and 0 < len(A) <= 12 and len(B) > 0, "incidence"
    )
    for f in families:
        check(
            f
            and len(set(f)) == len(f)
            and all(0 <= i < len(A) and 0 <= j < len(B) for i, j in f),
            "allowed label",
        )
    proof = []

    def visit(prefix):
        d = len(prefix)
        value, u, v = assignment_value(A, B, weights[:d], prefix)
        rest = sum(
            weights[i]
            for i in range(d, len(weights))
            if any((u >> x & 1) and not (v >> y & 1) for x, y in families[i])
        )
        if value + rest <= limit:
            proof.append(Split(prefix, u, v))
            return None
        if d == len(weights):
            return prefix
        for cell in families[d]:
            fail = visit(prefix + (cell,))
            if fail is not None:
                return fail
        return None

    fail = visit(())
    return tuple(proof) if fail is None else (), fail


def verify_cuts(A, B, weights, families, limit, proof):
    A, B, weights = exact(A), exact(B), exact(weights)
    check(
        len(weights) == len(families)
        and all(
            f
            and len(f) == len(set(f))
            and all(0 <= i < len(A) and 0 <= j < len(B) for i, j in f)
            for f in families
        ),
        "placements",
    )
    cuts = {s.prefix: s for s in proof}
    check(len(cuts) == len(proof), "repeated cut")

    def visit(prefix):
        d = len(prefix)
        cut = cuts.pop(prefix, None)
        if cut is None:
            check(d < len(weights), "uncertified assignment")
            for cell in families[d]:
                visit(prefix + (cell,))
            return
        u, v = cut.u, cut.v
        check(0 <= u < (1 << len(A)) and 0 <= v < (1 << len(B)), "cut set")
        charge = sum(x for i, x in enumerate(A) if not u >> i & 1) + sum(
            y for j, y in enumerate(B) if v >> j & 1
        )
        for i, w in enumerate(weights):
            z = (prefix[i],) if i < d else families[i]
            if any((u >> x & 1) and not (v >> y & 1) for x, y in z):
                charge += w
        check(charge <= limit, "cut capacity")

    visit(())
    check(not cuts, "unused certificate")


def check_marginal(A, x, pos):
    check(len(x) == len(pos), "marginal sizes")
    return (
        tuple(sum((w for w, q in zip(x, pos) if q == i), F()) for i in range(len(A)))
        == A
    )


def example():
    moduli = (13500, 14580, 22500, 24300)
    check(len(set(moduli)) == 4 and min(moduli) >= 10001, "old moduli")
    for n in moduli:
        check(n % 12 == 0 and n % 8 != 0 and n % 5 == 0, "joint cell")
        for p in (2, 3, 5):
            while n % p == 0:
                n //= p
        check(n == 1, "same old support")
    # Divide out W_{3,5}/24300, which is positive.
    w = tuple(F(24300, n) for n in moduli)
    A = (F(1),) * 4
    B = (F(4, 3),) * 3
    x = A
    y = (F(4, 3), F(4, 3), F(1), F(1, 3))
    check(
        all(a <= q and b <= q for a, b, q in zip(x, y, w, strict=True)),
        "nominal allowances",
    )
    check(
        check_marginal(A, x, (0, 1, 2, 3)) and check_marginal(B, y, (0, 1, 2, 2)),
        "separate feasible allocations",
    )
    expected = (F(0), F(1), F(2), F(3), F(10, 3), F(11, 3), *((F(4),) * 7))
    check(
        count_profile(A, B) == support_profile(A, B) == expected, "mod 12 support costs"
    )
    # A matching allocation fills two cells in color zero and one in
    # each of the other colors. Each CRT label occurs on just one row.
    cells = ((0, 0), (1, 0), (2, 1), (3, 2))
    residues = tuple(
        next(r for r in range(12) if r % 4 == a and r % 3 == b) for a, b in cells
    )
    chosen = (F(1), F(1, 3), F(1), F(1))
    check(
        all(z <= v for z, v in zip(chosen, w)) and sum(chosen) == expected[4],
        "achievable target",
    )
    check(
        all(
            sum(z for z, r in zip(chosen, residues) if r % d == i) <= v
            for d, arr in ((4, A), (3, B))
            for i, v in enumerate(arr)
        ),
        "both projections",
    )
    print("Distinct old moduli", *moduli, "common unit W_{3,5}/24300")
    print(
        "Each separate marginal admits mass 4. Joint maximum",
        expected[4],
        "residues",
        *residues,
    )
    print("Joint support profile", *[str(v) for v in expected[:7]])
    return w, A, B


if __name__ == "__main__":
    w, A, B = example()
    allowed = (tuple(product(range(4), range(3))),) * 4
    proof, failure = enumerate_cuts(A, B, w, allowed, F(10, 3))
    check(failure is None, "cut success")
    verify_cuts(A, B, w, allowed, F(10, 3), proof)
    print(
        "Verified cover of",
        12**4,
        "placement choices by",
        len(proof),
        "vertex-cover cuts",
    )
    print("PASS local two-marginal relaxation. This is not a covering exclusion.")
