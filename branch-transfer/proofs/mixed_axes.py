"""A two-stage support expansion with both binary and ternary digits real.

See MIXED.md. The price of the odd-only part is recomputed on the same
assignments as the even part. It also changes the contrast weights.
"""

from baseline import F, S, fmt, require, sub
from propagate import DEN
from prefix import SupportTree


def up(x):
    return -(-x // 1)


def coefficients(block, W, shallow, detail=True):
    """Upper weights K_t and two arrays of old-row penalties.

    Each entry is (normal depth, depth exceeding D). An old support must
    be disjoint from t. Penalties have denominator DEN.
    """
    n = block.size
    tree = SupportTree(block, 1)
    tree.check(block)
    require(block.odd[0] == 3, "block must begin with 2 and 3")
    caps = block.zeta(shallow)[::-1]
    K = [F(0)] * n
    B = [{} for _ in K]
    deep = []
    for t in range(0, n, 2):
        h = t | 1
        rows = list(tree.out(t))
        # The expansion on the primes >3 is applied on both sides of 3.
        both = W[h] - sum(a * (W[u | 1] - W[h]) for u, bit, a in rows)
        without = W[t] - sum(a * (W[u] - W[t]) for u, bit, a in rows)
        K[h] = both
        K[t] = (3 * without - both) / 2
        # The ternary price needs a nonnegative coefficient before the
        # averaging by binary depth. Use the global first-hit bound W[0].
        top = caps[h] + sum(a * (caps[h] - caps[u | 1]) for u, bit, a in rows)
        require(top >= caps[h] >= 0 and caps[h] < W[0], "ternary shallow cap")
        scale = min(DEN, int(both * DEN / top)) if top else DEN
        excess = both - top
        alpha = min(DEN, max(0, int(excess * DEN / (W[0] - caps[h]))))
        require(
            0 <= alpha <= scale <= DEN and scale * top + alpha * (W[0] - caps[h]) <= both * DEN,
            "ternary price cap",
        )
        deep.append(alpha)
        prices = [(bit, int(a * DEN)) for u, bit, a in rows]
        for s in sub(block.full ^ t):
            k = DEN + sum(v for bit, v in prices if bit & s)
            if not s & 1:
                v = k * scale // DEN
                B[h][s] = (v, alpha)
                B[t][s] = ((3 * k - v) // 2, (3 * k - alpha) // 2)
            else:
                B[t][s] = (3 * k // 2, 3 * k // 2)
    require(0 < min(K) <= max(K) <= 1, "mixed mass coefficients")
    if detail:
        print(
            "Minimum binary mass coefficient lower",
            fmt(min(K), False),
            "minimum deep ternary fraction",
            fmt(F(min(deep), DEN), False),
        )
    return K, B


class Mixed:
    def __init__(self, k, depth, tables, block, q, f, detail=True):
        n = self.size = block.size
        self.depth = depth
        m = block.masses(k, depth)
        Q = block.law(k)[0]
        W = Q[::2][::-1]
        shallow = [W[i] * sum((1 << d) * m[d][i] for d in range(1, depth + 1)) for i in range(n)]
        K, B = coefficients(block, W, shallow, detail)
        self.K = K
        self.B = B
        exact_up = [[up(S * W[i] * row[i]) for i in range(n)] for row in m[1:]]
        require(
            len(q) == len(f) == (depth + 1) * n
            and all(
                0 <= v - q[d * n + i] <= 1 for d, row in enumerate(exact_up) for i, v in enumerate(row)
            ),
            "old weight bound",
        )
        self.grid = []
        for e in range(1, depth + 2):
            A = [sum((1 << min(e, d + 1)) * exact_up[d][i] for d in range(depth)) for i in range(n)]
            rates = []
            for t in range(n):
                if t & 1:
                    # The coefficient was already made positive pointwise.
                    rates.append((DEN, DEN))
                    continue
                room = int(DEN * DEN * S * K[t])
                a = sum(x * A[s] for s, (x, y) in B[t].items())
                b = (sum(y * exact_up[-1][s] for s, (x, y) in B[t].items()) << e) if e <= depth else 0
                first = min(DEN, room // a) if a else DEN
                last = min(DEN, (room - first * a) // b) if b else DEN
                require(
                    0 <= first <= DEN and 0 <= last <= DEN and first * a + last * b <= room,
                    "mixed prefix budget",
                )
                rates.append((first, last))
            self.grid.append(rates)
            if detail:
                print("Later group", e, "restricted supports", sum(min(z) < DEN for z in rates), "of", n)
        # Recompute both the gap and the balance directly. The actual
        # odd-only base contributes A_t per support, with the same B[t].
        _, bounds, top, bottom, tail = tables
        (_, unit, slope, e, _), hi = top
        raw = bottom[1]
        means = block.moments()
        lo = [F(x[0], unit) for x in raw]
        high = [(v * slope - x[e + 1]) / unit for v, x in zip(means, hi)]
        require(all(0 <= x <= y for x, y in zip(lo, high)), "base costs")
        gl = [0] * (2 * n)
        gh = [0] * (2 * n)
        for t in range(n):
            lower = int(lo[t] * S)
            upper = up(high[t] * S)
            for i, (x, y) in B[t].items():
                gl[i] += lower * x
                gh[i] += upper * x
                gl[n + i] += lower * y
                gh[n + i] += upper * y
        l = [x // DEN for x in gl]
        h = [-(-x // DEN) for x in gh]
        lower = l[:n] * depth + l[n:]
        upper = h[:n] * depth + h[n:]
        self.ceiling = [S - up(S * tail / Q[-1]) - v for v in upper]
        require(
            min(self.ceiling) >= S * tail / Q[-1]
            and all(0 <= x <= y <= S for x, y in zip(lower, upper)),
            "mixed deficit",
        )
        p = [bounds[t] + bounds[n + t] for t in range(n)]
        require(min(p) >= 0, "later price bounds")
        later = sum(x * y for x, y in zip(K, p))
        base = sum(x * y for x, y in zip(K, high)) - F(sum(x * y for x, y in zip(q, lower)), S * S)
        # Sum the increments by parts *before* enclosing the root terms.
        # F_{t,0} occurs in both ledgers, with opposite signs. Keep its
        # net coefficient, rounding the subtracted old masses down.
        shallow_q = [sum(q[d * n + i] for d in range(depth)) for i in range(n)]
        deep_q = q[depth * n :]
        combined = post = F(0)
        for t in range(n):
            amount = sum(shallow_q[i] * x + deep_q[i] * y for i, (x, y) in B[t].items())
            coefficient = K[t] / 2 - F(amount, S * DEN)
            # Positive geometric exponents 1..e and a first-moment tail.
            positive = sum(
                ((r + 1) * means[t] * slope - hi[t][e + 1 + r]) / (unit * (2 << r))
                for r in range(1, e + 1)
            ) + means[t] * slope * (e + 3) / (unit * (2 << e))
            combined += coefficient * (high[t] if coefficient >= 0 else lo[t]) + K[t] * positive
            post += K[t] * (positive - lo[t] / 2)
        finite = min(combined, base + later)
        self.gap = finite + tail - Q[-1]
        weights = [int(K[i % n] * v) for i, v in enumerate(f)]
        missed = min(later, post) - F(sum(weights), S)
        require(missed >= 0, "discarded price")
        err = F(sum(v * (b - a) for v, a, b in zip(q, lower, upper)), S * S) + F(2 * len(q), S)
        self.z = [(S - a) * v // S for a, v in zip(lower, q)] + weights
        self.cap = self.gap + tail + missed + err
        require(self.cap >= 0 and min(self.z) >= 0, "balance")
        if detail:
            print("Mixed odd base upper", fmt(base), "mixed later upper", fmt(later))
            print(
                "Combined finite upper",
                fmt(finite),
                "interval saving lower",
                fmt(base + later - finite, False),
            )
            print("Minimum local coefficient lower", fmt(F(min(self.ceiling), S), False))
            print("Mixed gap upper", fmt(self.gap))
            print("Discarded later weight upper", fmt(missed), "contrast rounding upper", fmt(err))
            print("Refined balance upper", fmt(self.cap))

    def price(self, i, j, amount):
        d, s = divmod(i, self.size)
        e, t = divmod(j, self.size)
        high = d == self.depth
        require(not high or e < self.depth, "ineligible mixed price")
        return amount * self.B[t][s][high] * self.grid[e][t][high] // (DEN * DEN)
