"""Stress the sign transfer and averaged capacity bounds on true CRT data."""

from fractions import Fraction as F
from random import Random
from types import SimpleNamespace
from baseline import require
from transport_tests import ODD, ALL, N, WIDTH, mask_product, instance
from prefix import SupportTree


def test(
    Q,
    W,
    prob,
    old,
    first,
    later,
    value,
    base,
    Y,
    survival,
    odd_bound,
    true_sum,
    restricted,
    real_avoid,
    tertiary,
):
    block = SimpleNamespace(odd=ODD)
    t2 = SupportTree(block)
    t3 = SupportTree(block, 1)
    t2.check(block)
    t3.check(block)

    def L(v, t, tree=t2):
        return v[t] - sum(c * (v[u] - v[t]) for u, bit, c in tree.out(t))

    # Ternary correction using every larger miss. In these models each
    # larger axis is only one digit, so the true price is computed directly.
    B = [Q[2 * (ALL ^ (t | 1)) + 1] for t in range(N)]
    tern = F(0)
    for t in range(0, N, 2):
        clip = F(0)
        for e in range(4):
            u = F(0)
            for d, b, s, a in old:
                if d <= e and s and not (s & (t | 1)):
                    u += (1 + sum(c for _, bit, c in t3.out(t) if s & bit)) / F(mask_product(s))
            clip += max(u - 1, F(0)) / 2 ** min(e + 1, 3)
        price = prob[t | 1] * (base[t | 1] - base[t])
        tern += price * (B[t] - L(B, t, t3) - clip)
    require(
        true_sum <= restricted + real_avoid * (odd_bound - max(0, tern)) / Q[-1],
        "all higher ternary misses",
    )
    allowance = [L(W, t) for t in range(N)]
    require(min(allowance) > 0, "survival price")

    def assigned(t, x, e):
        return sum(
            (
                group[0] / (1 << max(0, d - e))
                for (d, b, s, a), group in zip(old, first)
                if d and not s & t and b % (1 << min(d, e)) == x % (1 << min(d, e))
            ),
            F(0),
        )

    real = bounded = direct = F(0)
    cuts = active = neg = 0
    for e in range(1, 4):
        for b in range(1 << e):
            # Compute actual increments by counting all active columns.
            V = []
            for t in range(N):
                n = sum(d < e and not (s & ~t) and b % (1 << d) == word for d, word, s, a in later)
                m = sum(d == e and not (s & ~t) and b == word for d, word, s, a in later)
                V.append(prob[t] * (value(n + m) - value(n)))
                require(0 <= V[t] <= Y[e][t][b], "actual marginal bound")
            for t, v in enumerate(V):
                for u, bit, c in t2.out(t):
                    require(v <= (ODD[bit.bit_length() - 1] - 1) * V[u], "true marginal link")
            S = [sum(row[t] for row in survival[b :: 1 << e]) / (WIDTH >> e) for t in range(N)]
            used = [assigned(t, b, e) for t in range(N)]
            for t in range(N):
                exact = sum(assigned(t, x, 3) for x in range(b, WIDTH, 1 << e)) / (WIDTH >> e)
                require(used[t] == exact and S[t] <= W[t] - exact, "conditional assignment")
            x0 = sum(L(S, t) * v for t, v in enumerate(V))
            x1 = sum((allowance[t] - L(used, t)) * v for t, v in enumerate(V))
            require(x0 <= x1, "support cancellation on actual marginals")
            x2 = F(0)
            for t in range(N):
                total = F(0)
                for d, word, s, a in old:
                    if d and not (s & t):
                        amp = 1 + sum(c for u, bit, c in t2.out(t) if bit & s)
                        total += amp * W[s] / ((1 << max(0, d - e)) * mask_product(s))
                scale = min(1, allowance[t] / total) if total else F(1)
                require(0 <= L(used, t) <= total, "depth-specific incidence")
                coef = allowance[t] - scale * L(used, t)
                require(coef >= 0, "upper price sign")
                x2 += coef * Y[e][t][b]
                cuts += int(scale < 1)
                active += int(v > 0)
                neg += int(allowance[t] < L(used, t))
            require(x1 <= x2, "replacement by ordered prices")
            real += x0 / (1 << e)
            direct += x1 / (1 << e)
            bounded += x2 / (1 << e)
    require(real * WIDTH == restricted and real <= direct <= bounded, "summed prefix test")
    require(
        true_sum <= WIDTH * bounded + real_avoid * (odd_bound - max(0, tern)) / Q[-1],
        "combined real comparison",
    )
    return cuts, neg, int(tern > tertiary), int(tern > 0), int(direct > real)


if __name__ == "__main__":
    rng = Random(824721)
    trials = [instance(k, rng, i % 3 == 0, test) for k in (10, 13, 19, 25) for i in range(28)]
    c, n, t, e, r = map(sum, zip(*trials))
    require(min(c, t, e, r) > 0, "strict cases")
    print(
        "Models",
        len(trials),
        "prefix comparisons",
        len(trials) * 14,
        "support prices",
        len(trials) * 14 * N,
    )
    print("Clipped coefficients", c, "negative before clipping", n, "strict cancellations", r)
    print("Positive ternary deductions", e, "stronger than the single 5-miss", t)
    print("PASS prefix tests on finite models")
