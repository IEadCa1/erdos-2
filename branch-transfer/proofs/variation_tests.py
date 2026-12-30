"""Small exact checks for the interaction of the rank and absence terms."""

from fractions import Fraction as F
from random import Random

from baseline import S, require
from occupancy import loss_at
from variation_rebate import FACTOR, RATE, price, rates


def run():
    rng = Random(12964)
    verified = 0
    strict = 0
    for _ in range(620):
        n = rng.randrange(2, 16)
        q = [rng.randrange(0, S // n) for _ in range(n)]
        y = [F(rng.randrange(128), 127) for _ in range(n)]
        h = sum(v * u / S for v, u in zip(q, y))
        cap = RATE * h + (1 - RATE * h) * F(rng.randrange(1, 20), 20)
        b, c = rates(cap, q)
        gift = sum((t * v - p * v * v) / S for t, p, v in zip(b, c, y))
        true = FACTOR * (cap**2 - (cap - RATE * h) ** 2)
        require(gift <= true, "rank credit")
        # Compare the joint debit to separately maximized quadratics.
        cols = [[] for _ in range(5)]
        score = 0
        old = 0
        for w, v, L, B in zip(q, y, b, c):
            d = rng.randrange(w + 1)
            u = rng.randrange(w + 1)
            r = rng.randrange(u + 1)
            p = rng.randrange(w + 1)
            s = rng.randrange(-w, w + 1)
            for col, x in zip(cols, (s, d, u, r, p)):
                col.append(x)

            def choices(t, e, s=s, d=d, u=u, r=r, p=p):
                a = -s - d - t
                b = u - d - e
                Z = [F(0), F(1)]
                if p < r:
                    x = F(a * r - 2 * b * p, r * (r - p))
                    if 0 < x < 1:
                        Z.append(x)
                return min((loss_at(a, b, r, p, x), x) for x in Z)

            val, share = choices(L, B)
            old += choices(0, 0)[0]
            score += (
                share * p * (1 - v)
                - (s + share * r) * v
                - d * v * (1 - v)
                - (u - share * r) * v * v
            )
            require(score.denominator > 0 and val >= 0, "rational accounting")
            verified += 1
        debit = price(cap, q, *cols)
        require(score - S * true <= debit, "combined inequality")
        strict += int(debit < old)
    for M, w in ((F(-1), [1]), (F(1, 2), [S, 1]), (F(1, 3), [-1, 1])):
        try:
            rates(M, w)
        except (ValueError, ArithmeticError):
            continue
        raise ValueError("bad variation input")
    require(strict > 10, "strict comparisons")
    print("Retained deficits", verified, "instances", 620, "strict", strict)
    print("PASS correlated rank and absence estimates, three input rejections")


if __name__ == "__main__":
    run()
