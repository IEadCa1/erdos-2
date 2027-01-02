"""Global reciprocal tests on the actual 12 by 7 residue grid.

The 7-only suffix and full-cell suffix have projection budgets A,D.
The 12-only suffix and unrestricted suffix are absent in the example.
All checks use the Python standard library. See GRID.md.
"""

from fractions import Fraction as F
from math import gcd, isqrt
from itertools import combinations_with_replacement
from common import check, text
from ferrers import capacity

A = F(7, 5)
D = F(3, 5)
H = 12
W = 7
U = 1 << 96


def rates(w, a, cap):
    return tuple(min(cap, F(w, i)) if i > a else F(1) for i in range(w + 1))


def envelope(h, w, a, d, cap):
    """Maximize over all count vectors by dynamic programming."""
    check(h >= 1 and w >= 2 and min(a, d) >= 0 and 1 <= cap <= w, "count game")
    r = rates(w, a, cap)
    f = [F()] + [r[j] * (a - j) for j in range(1, w + 1)]
    states = {0: (d * max(r), ())}
    for _ in range(h):
        new = {}
        for n, (val, word) in states.items():
            for j, v in enumerate(f):
                k = n + j
                t = val + v
                if k not in new or t > new[k][0]:
                    new[k] = t, word + (j,)
        states = new
    return r, states


def adaptive():
    r, states = envelope(H, W, A, D, A)
    check(all(1 <= x <= A and x * j <= W for j, x in enumerate(r)), "legal rates")
    last = max(n for n, (v, _) in states.items() if v >= 0)
    check(last == 16, "integer cutoff")
    val, witness = max(
        (v, tuple(sorted(g))) for n, (v, g) in states.items() if n > last
    )
    # Independent enumeration in units of 1/150.
    scores = []
    for j in range(W + 1):
        x = (A - j) * r[j] if j else F()
        check((x * 150).denominator == 1, "scale")
        scores.append(int(150 * x))
    direct = [None] * (H * W + 1)
    tests = 0
    for g in combinations_with_replacement(range(W + 1), H):
        k = sum(g)
        score = sum(scores[x] for x in g) + 126
        direct[k] = score if direct[k] is None else max(direct[k], score)
        tests += 1
    check(
        tests == 50388
        and 150 * D * max(r) == 126
        and all(F(q, 150) == states[n][0] for n, q in enumerate(direct)),
        "exhaustive scores",
    )
    check(val == -F(19, 150) and witness == (1,) * 11 + (6,), "worst vector")
    # Seven 1's and five 2's, all containing the same column.
    # A full-cell price can be placed on a surviving singleton.
    x = 7 * (A - 1) + D
    y = 5 * (A - 2)
    check(x > 0 > y and x + y == F(2, 5), "common-cap certificate")
    print("Adaptive 7-rates for 0..7 survivors", *r)
    print("Histograms checked", tests, "maximum survivor count not excluded", last)
    print("Worst histogram with at least 17 survivors", *witness)
    print(
        "Adaptive upper",
        1 + val / (H * W),
        "common-cap diagnostic lower",
        1 + (x + y) / (H * W),
    )
    print("Necessary pure reciprocal sum from adaptive rule", 1 - F(last, H * W))
    return last


def prime_list(n):
    flags = bytearray(b"\1") * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if flags[p]:
            flags[p * p :: p] = bytearray((n - p * p) // p + 1)
    return [x for x in range(2, n + 1) if flags[x]]


def divisor_tail(factors, k):
    """Enclose sum_{m|N, m>=k} 1/m in integer units of 2^-96.

    N is specified by prime powers only. Its divisor count can be huge.
    """
    lo = hi = U
    used = 1
    count = 1
    prev = 1
    for p, e in sorted(factors):
        check(p > prev and 0 < e <= 10, "ordered factors")
        prev = p
        t = p**e
        q = (p * t - 1) // (p - 1)
        lo = lo * q // t
        hi = -(-hi * q // t)
        count *= e + 1
        if p < k:
            used *= t
    for j in range(1, k):
        if used % j:
            continue
        lo -= -(-U // j)
        hi -= U // j
        count -= 1
    check(count > 0 and 0 < lo <= hi and hi - lo < 1 << 32, "tight interval")
    return F(lo, U), F(hi, U), count


def catalogue():
    """Three explicitly specified finite lists of distinct moduli."""
    ps = prime_list(777071)
    exterior = [(p, 6) for p in ps if 5 <= p <= 233 and p != 7]
    check(all(gcd(p, 84) == 1 for p, _ in exterior), "exterior")
    pure = [(2, 2), (3, 1), (7, 1)] + exterior

    def suffix(bound):
        return [(7, 4)] + [(p, 1) for p in ps if 251 < p <= bound]

    a = suffix(777071)
    d = suffix(16607)
    L, M, N = divisor_tail(pure, 10001)
    al, ah, an = divisor_tail(a, 1429)
    dl, dh, dn = divisor_tail(d, 1429)
    # Every suffix has d=1, the column projection is exactly 7 and the
    # singleton projection is exactly 84. Only the former is odd.
    check(
        7 * 1429 >= 10001 and all(p == 7 or p > 251 for p, e in a + d), "suffix factors"
    )
    check(max(p for p, _ in exterior) < 251 and 7**4 >= 1429, "pure/suffix separation")
    raw = L + al / 7 + dl / 84
    check(ah < A and dh < D and M < F(17, 21) and raw > 1, "catalogue")
    print("Pure reciprocal sum", text(L), text(M, True), "terms", N)
    print(
        "Column budget",
        text(al),
        text(ah, True),
        "log2 count in",
        an.bit_length() - 1,
        an.bit_length(),
    )
    print(
        "Singleton budget",
        text(dl),
        text(dh, True),
        "log2 count in",
        dn.bit_length() - 1,
        dn.bit_length(),
    )
    print(
        "Ordinary reciprocal sum lower", text(raw), "uniform union bound inconclusive"
    )
    print("Adaptive pure-sum shortfall lower", text(F(17, 21) - M))
    return M


def project(moduli, R):
    """Conservative budget from a list, forgetting suffix activity on R.

    Partial row projections can always be enlarged to a column (if
    divisible by 7) or to the whole grid.
    """
    check(type(R) is int and R > 0 and gcd(R, 84) == 1, "exterior modulus")
    check(
        len(set(moduli)) == len(moduli)
        and all(type(m) is int and m > 1 for m in moduli),
        "distinct rows",
    )
    pure = F()
    money = {1: F(), 12: F(), 7: F(), 84: F()}
    for m in moduli:
        d = gcd(m, R)
        a = gcd(m, 84)
        t = m // (d * a)
        if t == 1:
            pure += F(1, m)
        else:
            j = a if a in money else gcd(a, 7)
            money[j] += F(1, t)
    return pure, money


def check_list(moduli, R):
    pure, g = project(moduli, R)
    v = g[1]
    if v >= 1:
        return False
    n, _, _ = capacity(12, 7, *(g[i] / (1 - v) for i in (12, 7, 84)))
    return pure < 1 - F(n, 84)


if __name__ == "__main__":
    last = adaptive()
    bound, hit, cuts = capacity(H, W, F(), A, D)
    check(bound == 13 and sum(cuts.values()) == 103, "sharp budget test")
    print(
        "Fractional price test",
        bound,
        "survivors, necessary pure reciprocal sum",
        1 - F(bound, 84),
    )
    check(catalogue() < 1 - F(last, H * W), "global failure")
    print(
        "PASS no assignment covers this finite catalogue. No unrestricted bound here."
    )
