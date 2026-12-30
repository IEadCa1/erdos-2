"""Compare the tail after suppressing all powers of two higher than CAP.

Only used with exact restricted mask weights. No weight or multiplier
is read from the unrestricted tables.
"""

from collections import defaultdict
from baseline import F, require, fmt
from scalar import initial, up, S
from extended import finish_tail


def small_law(base, weights, cap):
    require(1 <= cap <= 25 and base[0] == 2 and len(weights) == 1 << len(base), "initial cap")
    require(min(weights) >= 0, "restricted initial weights")
    first = defaultdict(int)
    mean = cubic = 0
    for b in (0, 1):
        # The odd law includes the weight in the specified binary state
        # but not the geometric probability of that state.
        m, v, law = initial(base[1:], weights[b::2])
        for j in [0] if not b else range(1, cap + 1):
            div = 1 << (j + int(j < cap))
            h = j + 1
            mean += up(m * h, div)
            cubic += up(v * h**3, div)
            for u, z in law.items():
                first[h * u] += z // div
    require(sum(first.values()) <= S and min(first.values()) >= 0, "initial sublaw")
    return mean, cubic, first


def bounded_tail(params, rows, weights, cap):
    mean, cubic, first = small_law(params["P0"], weights, cap)
    mul = {1: S}
    for p, a, b in rows:
        if p > params["P_R"]:
            break
        k = b - a
        mean += up(mean * b, k * (p - 1))
        cubic += up(cubic * b * (7 * p * p - 2 * p + 1), k * (p - 1) ** 3)
        nxt = defaultdict(int)
        for h, z in mul.items():
            v = z - up(z * b, k * p)
            if v:
                nxt[h] += v
            term = z * b * (p - 1) // (k * p * p)
            for j in range(2, 7):
                if not term:
                    break
                nxt[h * j] += term
                term //= p
        mul = nxt
    Y = defaultdict(int)
    for h, z in mul.items():
        for k, u in first.items():
            w = z * u // S
            if w:
                Y[h * k] += w
    savings = []
    old = finish_tail(params, rows, params["P_R"], mean, cubic, Y, savings)
    require(len(savings) == 1 and 0 <= savings[0] <= old, "tail credit")
    value = old - savings[0]
    print("Restricted scalar tail upper", fmt(value), flush=True)
    return value


def tests():
    for d in range(1, 9):
        for a, b in [(F(1), F(1)), (F(1, 5), F(3, 7)), (F(0), F(2, 3))]:
            m, v, law = small_law([2], [a, b], d)
            true = {1: a / 2}
            for j in range(1, d + 1):
                true[j + 1] = b / (1 << (j + int(j < d)))
            require(sum(true.values()) == (a + b) / 2, "binary mass")
            for k, t in true.items():
                require(t - 2 * F(1, S) <= F(law[k], S) <= t, "lower binary atom")
            for j, x in [(1, m), (3, v)]:
                target = sum(k**j * t for k, t in true.items())
                require(target <= F(x, S) < target + F(20000, S), "binary moment")
    print("PASS 24 restricted binary laws, moments and retained atoms")


if __name__ == "__main__":
    tests()
