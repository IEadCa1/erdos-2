"""Finite rational examples for first powers, suffix rates and charges on a tree."""

from fractions import Fraction as F
from itertools import product

from conditional_tests import check, interpolate
from full_inheritance import marked_load, trit_profile
from initial import Initial
from mixed_axes import DEN
from prefix import SupportTree


class Profile:
    full_first_power = True


def tests():
    rates = [F(x, 1000) for x in trit_profile(Profile)]
    states = edges = strict = 0
    for m in (F(1, 3), F(1, 2), F(1, 5)):
        # Input grid with two possible suffixes. The shallow group is
        # subdivided into odd and even first assignments.
        unit = m / 4
        for i, j, k, l in product(range(5), repeat=4):
            s = (i + j) * unit
            b = (k + l) * unit / 2
            if s + b > m:
                continue
            for a0 in range(1 + int((1 - s - b) / unit)):
                a = a0 * unit
                for v in (k, l):
                    d = interpolate(a + s, b, v * unit)
                    for u in sorted(set(rates)):
                        alpha = 1 - u * m
                        beta = u * (1 - m)
                        z = s + u * d
                        check(
                            a + z <= 1 and z <= u * m * (1 - a) + alpha * s + beta * b,
                            "absolute bound",
                        )
                        check(z >= i * unit + u * (j * unit + d), "old offer")
                        strict += j > 0 and u < 1
                        states += 1
                        if m != F(1, 3):
                            continue
                        for code in range(4):
                            drop = ((a0, i + j, k, l)[code] > 0) * unit
                            if not drop:
                                continue
                            t = a + s - (drop if code < 2 else 0)
                            b1 = b - (drop / 2 if code >= 2 else 0)
                            w = v * unit
                            if code >= 2 and v == (k, l)[code - 2]:
                                # If equal, use the suffix from which we delete.
                                w -= drop
                            x = t + u * interpolate(t, b1, w)
                            check(
                                a + z - x >= alpha * (a + s - t),
                                "release under deletion",
                            )
                            edges += 1
    print("First-power tests", states, "strict gains", strict, "edge tests", edges)
    block = Initial(43)
    tree = SupportTree(block, 1)
    tree.check(block)
    checks = 0
    for t in range(4096):
        u = rates[t & 3]
        children = list(tree.out(2 * t))
        for v, bit, a in children:
            w = rates[(v // 2) & 3]
            check(0 <= w <= u and a > 0, "rates decrease")
            checks += 1
        val = F(74, 100) - (F() if t & 3 else F(1, 5))
        check(marked_load(t, Profile) == DEN * val, "seventh slope")
    print("Profile edges", checks, "marked masks", 4096)
    print("PASS first-power debit, suffix release and marked coefficients")


if __name__ == "__main__":
    tests()
