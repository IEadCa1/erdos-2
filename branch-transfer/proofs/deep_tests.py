"""A pointwise audit of the real, unused pairs in DEEP.md."""

from math import isqrt
from random import Random
from fractions import Fraction as F
from baseline import require
from propagate import DEN


def verify_models():
    rng = Random(721903)
    counts = []
    for p, m in [(5, F(3, 2)), (7, F(15, 8))]:
        total = billed = strict = neg = 0
        for _ in range(120):
            d = rng.randint(1, 3)
            level = d + 1 + rng.randrange(2)
            size = 1 << (level + 1)
            cap = F(rng.randint(1, 22), 500)
            slope = F(rng.randint(3, 9), 10)
            lip = DEN if p == 5 else isqrt(int(4 * cap * slope * DEN**2)) + 1
            need = [F(0)] * size
            light = [F(0)] * size
            unused = [F(0)] * size
            left = [F(0)] * size
            for j in range(50):
                e = rng.randint(1, level + 1)
                cell = rng.randrange(1 << e)
                g = rng.randint(0, 3 * DEN)
                price = 0 if j % 4 == 0 else rng.randint(0, 2 * DEN)
                effect = rng.randint(1, 9)
                if e <= d:
                    saved = 0
                elif p == 5:
                    saved = min(g, 2 * price)
                else:
                    saved = min(g, 8 * price * DEN // (15 * lip))
                scale = (3 if p == 5 else 1) * DEN
                require(0 <= saved <= g and m * lip * saved <= price * scale, "removal cost")
                for x in range(cell, size, 1 << e):
                    mass = F(effect << e, 300)
                    need[x] += mass * g / scale
                    light[x] += mass * (g - saved) / scale
                    if e > d:
                        unused[x] += mass * price / DEN
                    else:
                        left[x] += mass * price / DEN

            def bound(z):
                if p == 5:
                    return min(cap, max(F(0), slope - z))
                return min(cap, slope * max(F(0), 1 - z) ** 2)

            for x in range(size):
                # Actual increments, not upper prices. Both gains are
                # constant on the later cell, including for an old suffix.
                j = x % (1 << level)
                vt = F((7 * j + 1) % 23, 3)
                v = vt / (p - 1) + F((13 * j + 2) % 11, 9)
                z = v - vt / (p - 1)
                prior = (1 - left[x] - unused[x]) * v - m * bound(need[x]) * z
                after = (1 - left[x]) * v - m * bound(light[x]) * z
                require(prior <= after and light[x] <= need[x], "pointwise recovery")
                total += 1
                billed += int(unused[x] > 0)
                strict += int(bound(light[x]) > bound(need[x]) and z > 0)
                neg += int(left[x] + unused[x] > 1)
        require(min(billed, strict, neg) > 0, "nontrivial profiles")
        print(
            "Prime",
            p,
            "cells",
            total,
            "unused charge",
            billed,
            "strict profile",
            strict,
            "negative initial bracket",
            neg,
        )
        counts.append(total)
    print("PASS omitted pairs on", sum(counts), "conditional points")


if __name__ == "__main__":
    verify_models()
