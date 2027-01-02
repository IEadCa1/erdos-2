"""Prices for triples sharing two balanced mod-12 tables. See STABILITY.md."""

from fractions import Fraction as F
from itertools import combinations
from common import check
from collision import matrix, inner, margins, family

MINIMUM = F(1, 16)
ENERGY = F(5, 24)
SLOPE = F(15, 11)


def implied_pair(first, second):
    """Only the two upper bounds on the triangle totals are needed."""
    check(
        all(type(x) in (int, F) and x >= MINIMUM for x in (first, second)),
        "infeasible upper bound for a balanced triple",
    )
    return max(F(), ENERGY - SLOPE * (first + second - 2 * MINIMUM))


def spread_cost(z):
    """Mass to budget for rebalancing the two marginal vectors."""
    r, c = z
    check(
        len(r) == 4
        and len(c) == 3
        and all(type(x) in (int, F) and x >= 0 for x in (*r, *c))
        and sum(r) == sum(c) == 1,
        "probability marginals",
    )
    return sum(max(F(), x - F(1, 4)) for x in r) + sum(max(F(), x - F(1, 3)) for x in c)


def weighted_cut(a, b, c, d):
    """Lower bound on 30*I_AB + 15*(I_AC+I_AD+I_BC+I_BD) + 11*I_CD."""
    u, v, w, z = map(spread_cost, (a, b, c, d))
    return max(F(), F(25, 6) - 15 * (u + v) - F(41, 4) * (w + z))


def near_optimal(upper, marginal_errors=(F(), F(), F())):
    """Return simultaneous TV-distance bounds, or None outside the test."""
    check(
        len(marginal_errors) == 3
        and all(type(x) in (int, F) and x >= 0 for x in marginal_errors)
        and type(upper) in (int, F),
        "three errors and one rational bound",
    )
    delta = upper + F(1, 2) * sum(marginal_errors) - MINIMUM
    check(delta >= 0, "impossible marginal and contact data")
    eta = 72 * delta
    if eta >= F(1, 4):
        return None
    return tuple(min(1, e + eta) for e in marginal_errors)


def from_word(word):
    check(len(word) == 12 and sum(map(int, word)) == 12, "mod-12 vector")
    return matrix(
        [
            [
                F(
                    int(word[next(i for i in range(12) if i % 4 == a and i % 3 == b)]),
                    12,
                )
                for b in range(3)
            ]
            for a in range(4)
        ]
    )


def demo():
    X = list(
        map(from_word, ("123321000000", "000000123321", "000123321000", "321000000123"))
    )

    def test(tables):
        a, b, c, d = tables
        u, v = [inner(a, b) + inner(a, x) + inner(b, x) for x in (c, d)]
        val = inner(c, d)
        check(val == implied_pair(u, v), "attained slope")
        cost = sum(
            (30 if i == 0 and j == 1 else 11 if i == 2 and j == 3 else 15)
            * inner(tables[i], tables[j])
            for i, j in combinations(range(4), 2)
        )
        check(weighted_cut(*map(margins, tables)) == cost == F(25, 6), "weighted form")
        print("Triangle totals", u, v, "fourth edge", val, "weighted contact", cost)

    test(X)
    tri = [matrix([[F(x, 12) for x in r] for r in law]) for law in family(3)]
    test(tri + [tri[-1]])
    check(near_optimal(MINIMUM + F(1, 720)) == (F(1, 10),) * 3, "stability")
    print("PASS sharp constants, compatible input labels and simultaneous TV bound")


if __name__ == "__main__":
    demo()
