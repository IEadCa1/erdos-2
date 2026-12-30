"""An exact denominator threshold for a symmetric mod-four obstruction.

For k >= 3 there are k ordinary leaves, a special leaf and a root.
The table is impossible, but each single omission has its own joint law.
See SHARP.md for the lower bound, the polynomial identities and the
two-moment construction. Only integer and rational operations are used.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from itertools import combinations, product
import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "examples" / "sharp-four.json"
START = 18
CASES = ("z1", "z2", "u1", "u2", "zu1", "zu2", "uv1", "uv2")


def need(x, message):
    if not x:
        raise ArithmeticError(message)


def table(k, index=0):
    if k < START:
        need(index == 0, "select index zero for small tables")
        den, *data = small()[str(k)]["table"]
        need(
            den == threshold(k)
            and len(data) == 8
            and all(type(x) is int for x in data)
            and all(0 <= b <= a <= den for a, b in zip(data[:4], data[4:])),
            "finite table",
        )
        return den, data[:4], data[4:]
    d = (k - 1) % 2
    den = 5 * k // 2
    A = [k - 2, k + 1, (3 * k + 1 + d) // 2, (3 * k - 5 + 3 * d) // 2]
    B = [k - 2, k + 1, k, k - 2 + d]
    A[-1] -= 4 * index
    B[-1] -= 3 * index
    need(all(0 <= b <= a <= den for a, b in zip(A, B)), "table range")
    return den, A, B


def size(case):
    # Always keep the special leaf, plus the ordinary leaves of the pair.
    return {"z": 1, "u": 2, "zu": 2, "uv": 3}[case[:-1]]


def feature(y, H, v):
    return (
        [F(1)]
        + [x * x for x in y]
        + [s * s * t * t for s, t in combinations(y, 2)]
        + [s * t for s, t in combinations(y, 2)]
        + [v, v * v]
        + [v * x * x for x in y]
        + [H * x for x in y]
    )


@lru_cache(None)
def bank(a):
    rows = []
    for y in product((0, 1, -1), repeat=a):
        if next((x for x in y if x), 1) < 0:
            continue
        for H in [0, -y[0]] if y[0] else [0]:
            for j in range(5):
                rows.append((y, H, F(j, 4)))
    return tuple(rows)


def moments(k, d, t, second=False):
    """Required nonexceptional moments, scaled by Q = 2*denominator.

    Keep d formal here. This lets five evaluations certify the polynomial
    identities for every k, without a parity restriction on these probes.
    """
    a = size(t)
    P = 3 * k - 3 + d
    R = 2 * k + 1 + d
    U = 2 * k - 5 + 2 * d - (F(k, 14) if second else 0)
    X = [3 * k + 3 + d] + [P] * (a - 1)
    joint = [R if i == 0 else U for i, j in combinations(range(a), 2)]
    signs = [-d - 1 if i == 0 else -3 for i, j in combinations(range(a), 2)]
    cross = [R] + [U] * (a - 1)
    total = [-(d + 1) * k] + [d] * (a - 1)
    exc = F(0)
    scale = 1
    if t == "z1":
        exc = F(1)
        X[0] -= 2
        cross[0] -= 1
        total[0] += k
    elif t == "z2":
        exc = F(1, 2)
        total[0] += k
    elif t == "u1":
        scale = 2 * k - 3
        exc = F(k, scale)
        X[1] -= 2 * exc
        joint[0] -= exc
        signs[0] += exc
        cross[1] -= exc
        total[0] += exc
        total[1] += (k - 3) * exc
    elif t == "u2":
        scale = 2 * (2 * k - 1)
        exc = F(k, scale)
        signs[0] += 2 * exc
        total[0] += 2 * exc
        total[1] += 2 * (k - 1) * exc
    elif t.startswith("zu"):
        if t == "zu1":
            joint[0] -= k
        signs[0] += k
        total[0] += k
    else:
        need(t in ("uv1", "uv2"), "pair type")
        if t == "uv1":
            joint[-1] -= F(k, 2)
        signs[-1] += F(k, 2)
        total[1] += F(k, 2)
        total[2] += F(k, 2)
    M = 5 * k - 1 + d - exc
    return list(map(F, [M] + X + joint + signs + [P, U] + cross + total)), scale, exc


def polynomial(k, d, t, second=False):
    """Transform theta = (4+(h-6)v)/h, and clear all denominators in k."""
    a = size(t)
    h = k + 1 - a
    z, scale, exc = moments(k, d, t, second)
    j = 1 + a * a
    P, U = z[j : j + 2]
    M = z[0]
    z[j] = (h * P - 4 * M) / (h - 6)
    z[j + 1] = (h * h * U - 8 * h * P + 16 * M) / (h - 6) ** 2
    for i in range(a):
        z[j + 2 + i] = (h * z[j + 2 + i] - 4 * z[1 + i]) / (h - 6)
    return [v * (h - 6) ** 2 * scale for v in z]


def decode(a, block):
    den, *entries = block
    need(type(den) is int and den > 0, "common denominator")
    out = Counter()
    for i, new in entries:
        need(
            type(i) is int and 0 <= i < len(bank(a)) and type(new) is int and new > 0,
            "atom",
        )
        out[bank(a)[i]] += F(new, den)
    return out


def weights(data, k, d, t, base=START):
    a = size(t)
    coeff = data[str(d) + t]
    need(len(coeff) == (5 if t.startswith("u") and len(t) == 2 else 4), "degree")
    out = Counter()
    for j, block in enumerate(coeff):
        for entry, w in decode(a, block).items():
            out[entry] += w * (k - base) ** j
    return out


def identities(data, base=START):
    """Five rational values determine each polynomial of degree at most four."""
    count = 0
    for d in [0, 1]:
        for t in CASES:
            if t == "zu1":
                continue
            for k in range(base, base + 5):
                target = polynomial(k, d, t, base == 48)
                actual = [F(0)] * len(target)
                for point, w in weights(data, k, d, t, base).items():
                    for i, q in enumerate(feature(*point)):
                        actual[i] += w * q
                need(actual == target, "control polynomial " + str((d, t, k)))
                count += 1
    need(len(data) == 14 and count == 70, "all control polynomials")
    return count


def mix(first, second, r):
    need(0 <= r <= 1, "mixing probability")
    out = Counter()
    for dist, v in [(first, 1 - r), (second, r)]:
        for state, m in dist.items():
            if v * m:
                out[state] += v * m
    return out


def two_points(low, high, mean, far):
    """Probability law on a grid of spacing two."""
    need(low <= mean <= high and (high - low) % 2 == 0, "integer support")
    if not far:
        low = low + 2 * ((mean - low) // 2)
        high = min(high, low + 2)
    if mean == low:
        return {low: F(1)}
    if mean == high:
        return {high: F(1)}
    return {low: (high - mean) / (high - low), high: (mean - low) / (high - low)}


def state(y, H, N, h):
    """An exchangeable word. Only the k-r free positions are permuted."""
    delta = H - sum(y[1:])
    need(abs(delta) <= N <= h and (N - delta) % 2 == 0, "integer multiplicities")
    return tuple(x % 4 for x in y), (N + delta) // 2, (N - delta) // 2


def lift_point(point, h):
    y, H, v = point
    mean = 4 + (h - 6) * v
    delta = abs(H - sum(y[1:]))
    goal = mean * (1 - mean / h)
    limits = delta, h - (h - delta) % 2
    near, far = (two_points(*limits, mean, flag) for flag in (False, True))
    a, b = [sum((i - mean) ** 2 * w for i, w in law.items()) for law in (near, far)]
    need(a <= goal <= b and b > a, "variance sandwich")
    return {
        state(y, H, i, h): w for i, w in mix(near, far, (goal - a) / (b - a)).items()
    }


def marked_first(k):
    """The exceptional first signed entry between special and ordinary leaves.

    K counts all odd ordinary leaves. Each row below keeps the total
    ordinary sign H equal to zero or opposite to the special sign.
    """
    d = (k - 1) % 2
    h = k - 1
    dist = Counter()

    def both(K, H, s, amt):
        dist[state((1, s), H, K - 1, h)] += F(amt)

    if d == 0:
        both(k - 1, 0, -1, 1)
        both(k - 1, 0, 1, (k + 3) // 2)
        both(k - 3, 0, 1, (k - 3) // 2)
    else:
        both(k - 1, -1, -1, 1)
        both(k, 0, -1, 1)
        both(k, 0, 1, (k + 2) // 2)
        both(k - 2, 0, 1, (k - 2) // 2)
    law = []
    penalty = []
    for far in (False, True):
        out = dist.copy()
        classes = []
        zmean = F((k - 1) * (k + 2 - d), 2 * k + 2)
        if d == 0:
            classes.append((1, 0, 0, 2 * k + 2, zmean))
        else:
            classes.extend(((1, 0, -1, k - 1, zmean), (1, 0, 0, k + 3, zmean)))
        classes.append((0, 1, 0, 2 * k - 4, F(k * (k - 3), 2 * k - 4)))
        for z, s, H, amount, mean in classes:
            low = abs(H - s) + s
            high = k - 1 + s
            high -= (high - low) % 2
            for K, w in two_points(low, high, mean, far).items():
                out[state((z, s), H, K - s, h)] += amount * w
        law.append(out)
        penalty.append(
            sum(
                v * (2 * (plus + minus + (s != 0)) - k * ((z != 0) + (s != 0))) ** 2
                for ((z, s), plus, minus), v in out.items()
            )
        )
    a, b = penalty
    need(a <= 2 * k * k <= b and a < b, "special variance sandwich")
    return mix(*law, F(2 * k * k - a, b - a))


@lru_cache(None)
def range_data():
    return json.loads(DATA.with_name("sharp-range.json").read_text(encoding="ascii"))


def nearest(mass, first, odd):
    """Minimize the second moment of an integer with the specified parity masses."""
    s = first // mass
    for a in (s, s + 1):
        other = odd if a % 2 == 0 else mass - odd
        delta = first - a * mass
        if abs(delta) <= other:
            return {
                k: w
                for k, w in [
                    (a - 1, F(other - delta, 2)),
                    (a, F(mass - other)),
                    (a + 1, F(other + delta, 2)),
                ]
                if w
            }
    raise ArithmeticError("unreachable mean")


def minimum(k, j):
    """Three integral choices suffice for the possible split of odd counts."""
    d = (k - 1) % 2
    l = 2 - d + 4 * j
    ma, mb, mc = k + 1 + d, 2 * k + 2, 2 * k - 4
    sa, sb, sc = k * ma - (k - 1) * l, (k - 1) * (k + l), k * (k - 3)
    options = []
    for e in (1, 2, 3) if d else (0,):
        A = nearest(ma, sa, e)
        B = nearest(mb, sb, k * d - e)
        C = nearest(mc, sc, 0)
        cost = sum(
            q * (2 * K - v) ** 2
            for law, v in ((A, 2 * k), (B, k), (C, k))
            for K, q in law.items()
        )
        options.append((cost, e, A, B, C))
    return min(options, key=lambda z: z[:2])


def lower_energy(k, j):
    """Lower bound from the nearest lattices in each of the three classes."""
    t = k % 4
    return (
        (96 * k + (-352, -288, -352, -288)[t]) * j * j
        + ((16, 64, 16, 64)[t] * k + (-80, -256, -80, -192)[t]) * j
        + (20, 28, 20, 36)[t] * k
        + (0, -26, -48, -42)[t]
    )


def last_index(k):
    """The sharp tables are indexed from zero to this integer, inclusive."""
    need(k >= START, "range theorem starts at eighteen")
    return (isqrt(3 * k - (41 if k % 4 == 3 else 23)) - (4 if k % 2 else 1)) // 12


def allowed(k, j):
    need(k >= START and j >= 0, "index domain")
    if j == 0:
        return True
    ok = j <= last_index(k)
    need(ok == (lower_energy(k, j) <= 2 * k * k), "closed threshold")
    if ok:
        d = (k - 1) % 2
        need(
            k >= 56 and 8 * (2 - d + 4 * j) <= k and 56 * j <= k,
            "secondary moment range",
        )
        need(minimum(k, j)[0] == lower_energy(k, j), "the moment bound is attained")
    return ok


def marked_range(k, j):
    """Realize a nonzero index in the first-contrast repair on z,u."""
    d = (k - 1) % 2
    cost, e, A, B, C = minimum(k, j)
    need(j > 0 and allowed(k, j), "unavailable index")
    h = k - 1
    check = Counter()
    for K, w in A.items():
        need(3 <= K <= k - 1, "first class support")
        if K % 2:
            rate = F(e + d, 2 * e)
        else:
            rate = F(2 + d - e, 2 * (k + 1 + d - e))
        need(0 <= rate <= 1, "opposite sign proportion")
        for s, m in ((-1, rate), (1, 1 - rate)):
            if m:
                check[state((1, s), -(K % 2), K - 1, h)] += w * m
    for K, w in C.items():
        check[state((0, 1), 0, K - 1, h)] += w
    near = check.copy()
    for K, w in B.items():
        near[state((1, 0), -(K % 2), K, h)] += w
    far = check.copy()
    mass = 2 * k + 2
    mean = F((k - 1) * (k + 2 - d + 4 * j), mass)
    for bit, who in ((1, k * d - e), (0, mass - k * d + e)):
        if who:
            hi = h - (h - bit) % 2
            for K, w in two_points(bit, hi, mean, True).items():
                far[state((1, 0), -bit, K, h)] += who * w

    def energy(law):
        return sum(
            w
            * (2 * (plus + minus + int(s != 0)) - k * (int(z != 0) + int(s != 0))) ** 2
            for ((z, s), plus, minus), w in law.items()
        )

    high = energy(far)
    need(energy(near) == cost <= 2 * k * k < high, "range energy interpolation")
    return mix(near, far, F(2 * k * k - cost, high - cost))


@lru_cache(None)
def small():
    return json.loads(DATA.with_name("sharp-small.json").read_text(encoding="ascii"))


def signed_law(data, k, t, index=0):
    if k < START:
        dist = Counter()
        for amt, fixed, counts in small()[str(k)]["laws"][t]:
            need(
                type(amt) is int
                and amt > 0
                and len(fixed) == size(t)
                and all(type(x) is int and x in range(4) for x in fixed)
                and len(counts) == 4
                and all(type(x) is int and x >= 0 for x in counts)
                and sum(counts) == k + 1 - len(fixed)
                and counts[2] == 0,
                "small orbit",
            )
            dist[tuple(fixed), counts[1], counts[3]] += amt
        den = table(k)[0]
        return {atom: F(2 * den * w, sum(dist.values())) for atom, w in dist.items()}
    if t == "zu1":
        return marked_range(k, index) if index else marked_first(k)
    if index:
        return mix(
            control_law(data, k, t, START),
            control_law(range_data(), k, t, 48),
            F(56 * index, k),
        )
    return control_law(data, k, t, START)


def control_law(data, k, t, base):
    d = (k - 1) % 2
    a = size(t)
    h = k + 1 - a
    out = Counter()
    _, scale, exc = moments(k, d, t, base == 48)
    for point, v in weights(data, k, d, t, base).items():
        if v:
            for key, w in lift_point(point, h).items():
                out[key] += v * w / (scale * (h - 6) ** 2)
    if exc:
        out[((0,) * (a - 1) + (2,), 0, 0)] += exc
    return out


def agreements(law, k):
    """Direct evaluation of both rows by sampling without replacement."""
    totals = Counter()
    need(law and min(law.values()) > 0 and sum(law.values()) == 2 * table(k)[0], "mass")
    for (fixed, plus, minus), w in law.items():
        h = k + 1 - len(fixed)
        free = [h - plus - minus, plus, 0, minus]
        need(min(free) >= 0 and all(u in range(4) for u in fixed), "residue counts")
        labels = (0,) + fixed
        a = len(labels)
        for layer in (2, 4):
            for i, j in combinations(range(a), 2):
                totals[layer, i, j] += w * int((labels[i] - labels[j]) % layer == 0)
            counts = [sum(free[x::layer]) for x in range(layer)]
            for i, t in enumerate(labels):
                totals[layer, i, a] += w * F(counts[t % layer], h)
            if h > 1:
                totals[layer, a, a + 1] += w * F(
                    sum(x * (x - 1) for x in counts), h * (h - 1)
                )
    return totals


def direct_check(law, k, edge, index):
    actual = agreements(law, k)
    _, A, B = table(k, index)
    errors = []
    for (level, i, j), x in actual.items():
        r = int(i > 0) * 2 + int((j > 1) if not i else (i > 1))
        value = x - 2 * (A if level == 2 else B)[r]
        need(not value or (i, j) == edge, "unexpected change on a fixed pair")
        if (i, j) == edge:
            errors.append((level, value))
    need(len(errors) == 2, "both observations")
    return dict(errors)


def repair(data, k, name, kind, which, index=0):
    need(k >= 3 and kind in ("agreement", "signed") and which in (1, 2), "entry")
    need(index == 0 or allowed(k, index), "unavailable extremal table")
    edge = {"z": (0, 1), "u": (0, 2), "zu": (1, 2), "uv": (2, 3)}[name]
    law = signed_law(data, k, name + str(which), index)
    diff = direct_check(law, k, edge, index)
    if which == 2:
        need(not diff[2] and diff[4], "second observation")
        return law
    need(diff[2] and 2 * diff[4] == diff[2], "first contrast")
    if kind == "signed":
        return law
    other = signed_law(data, k, name + "2", index)
    e = direct_check(other, k, edge, index)
    out = mix(law, other, diff[4] / (diff[4] - e[4]))
    chk = direct_check(out, k, edge, index)
    need(chk[2] and not chk[4], "first agreement")
    return out


def threshold(k):
    extra = {3: 4, 5: 2, 6: 1, 7: 2, 8: 1, 9: 1, 11: 1, 15: 1}
    return (5 * k) // 2 + extra.get(k, 0)


def candidates(k, T):
    """Necessary integer conditions before using any extra cut."""
    Q = 2 * T
    for g in range(1, Q // (5 * k - 5) + 1):
        for d in range(Q - (5 * k - 5) * g + 1):
            b = -g - d
            for P in range(0, Q + 1, 2):
                a, rem = divmod(d - P, k - 1)
                if rem:
                    continue
                for Z in range(0, Q + 1, 2):
                    for R in range((2 * k - 1) * g + d, min(P, Z) + 1):
                        if (3 * R + b) % 4 or P + Z > Q + R - k * g:
                            continue
                        S = P + Z - 2 * R - 2 * k * g + 4 * g
                        if (P - Z) ** 2 > Q * S:
                            continue
                        for U in range(max(0, 2 * P - Q), P - k * g + 1):
                            if (3 * U + a) % 4 or k * P * P > Q * (P + (k - 1) * U):
                                continue
                            for mu in range(0, Q - P + 1, 2):
                                for mz in range(0, Q - Z + 1, 2):
                                    row = [
                                        Q,
                                        Q - Z,
                                        Q - P,
                                        Q - Z - P + 2 * R,
                                        Q - 2 * P + 2 * U,
                                        Q - Z - mz,
                                        Q - P - mu,
                                        Q - Z - P + (3 * R + b) // 2 - mz - mu,
                                        Q - 2 * P + (3 * U + a) // 2 - 2 * mu,
                                    ]
                                    if min(row) < 0 or any(
                                        w > v for v, w in zip(row[1:5], row[5:])
                                    ):
                                        continue
                                    need(all(x % 2 == 0 for x in row), "scaled entries")
                                    yield [z // 2 for z in row]


def certify_cut(k, t, price):
    """Use explicit multiplicities to test every assignment at a small k."""
    a = size(t)
    h = k + 1 - a
    rows = []
    for layer in (2, 4):
        for i, j in combinations(range(a + 1), 2):
            rows.append((layer, i, j, 1, 2 * int(i > 0) + int(i > 1 if i else j > 1)))
        for i in range(a + 1):
            rows.append((layer, i, a + 1, h, 1 + int(i > 0) + int(i > 1)))
        if h >= 2:
            rows.append((layer, a + 1, a + 2, h * (h - 1) // 2, 3))
    need(
        len(price) == len(rows) + 1 and all(type(z) is int for z in price),
        "price length",
    )
    c = price[0]
    terms = [(*row, p) for row, p in zip(rows, price[1:])]
    i0, j0 = {"z": (0, 1), "u": (0, 2), "zu": (1, 2), "uv": (2, 3)}[t[:-1]]
    u, v = [p for layer, i, j, z, r, p in terms if (i, j) == (i0, j0)]
    need((2 * u + v if t.endswith("1") else v) == 0, "unpriced observation")
    cut = [c] + [0] * 8
    for layer, i, j, z, r, p in terms:
        cut[1 + 4 * int(layer == 4) + r] += z * p
    for fixed in product(range(4), repeat=a):
        w = (0,) + fixed
        for l1, l2, l3 in combinations(range(h + 3), 3):
            free = (l1, l2 - l1 - 1, l3 - l2 - 1, h + 2 - l3)
            f = {2: (free[0] + free[2], free[1] + free[3]), 4: free}
            score = c
            for layer, i, j, z, r, p in terms:
                if j <= a:
                    score += p * int((w[i] - w[j]) % layer == 0)
                elif i <= a:
                    score += p * f[layer][w[i] % layer]
                else:
                    score += p * sum(x * (x - 1) // 2 for x in f[layer])
            need(score >= 0, "invalid cut")
    return cut


def small_lower():
    cuts = json.loads(DATA.with_name("sharp-lower.json").read_text(encoding="ascii"))
    checked = 0
    count = 0
    for k in range(3, START):
        valid = [certify_cut(k, t, p) for t, p in cuts.get(str(k), [])]
        checked += len(valid)
        for T in range(1, threshold(k)):
            for row in candidates(k, T):
                count += 1
                need(
                    any(sum(p * v for p, v in zip(z, row)) < 0 for z in valid),
                    "surviving short-denominator table",
                )
    return checked, count


def tests(data):
    print("Small denominator exclusions", small_lower())
    print(
        "Polynomial vector evaluations", identities(data) + identities(range_data(), 48)
    )
    need(
        all(lower_energy(k, 1) > 2 * k * k for k in range(18, 56)),
        "small positive indices",
    )
    for k in range(18, 550):
        end = last_index(k)
        need(
            all(allowed(k, j) == (j <= end) for j in range(end + 4)),
            "consecutive indices",
        )
    print(
        "Extremal counts",
        [(k, 1 + last_index(k)) for k in (18, 60, 100, 1000, 1000000)],
    )
    cases = 0
    for k in [*range(3, 31), 51, 100, 1001, 1000000007, 1000000008]:
        den, A, B = table(k)
        p = 1 - F(A[1], den)

        def pair(i, j, e):
            a, b, c = (F(A[r], den) for r in (i, j, e))
            return (
                1
                + 2 * F(B[e], den)
                - c
                - (2 * F(B[i], den) - a)
                - (2 * F(B[j], den) - b)
                - (1 - a - b + c) / 2
            )

        gap = -k * (p + pair(0, 1, 2) + (k - 1) * pair(1, 1, 3))
        need(gap == F(k, 2 * den), "violating table")
        for name in ["z", "u", "zu", "uv"]:
            for kind in ["agreement", "signed"]:
                for which in (1, 2):
                    repair(data, k, name, kind, which)
                    cases += 1
    for k in [58, 60, 87, 89, 100, 103, 1000, 12345, 1000000007, 1000000008]:
        index = last_index(k)
        if index:
            for name in ["z", "u", "zu", "uv"]:
                for kind in ["agreement", "signed"]:
                    for which in (1, 2):
                        repair(data, k, name, kind, which, index)
                        cases += 1
    print("Concrete orbit-law checks", cases)
    print("PASS sharp mod-four denominator, classification and all single deletions")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument(
        "--ordinary", type=int, help="number k of exchangeable leaves, at least 18"
    )
    ap.add_argument(
        "--index", type=int, default=0, help="extremal table index starting at zero"
    )
    ap.add_argument("--omit", nargs=4, metavar=("KIND", "LEVEL", "I", "J"))
    args = ap.parse_args()
    data = json.loads(DATA.read_text(encoding="ascii"))
    k = args.ordinary
    if k is None:
        need(not args.omit, "supply --ordinary")
        tests(data)
    else:
        need(k >= 3, "at least three ordinary leaves")
        last = last_index(k) if k >= START else 0
        need(0 <= args.index <= last, "index outside the available range")
        den, A, B = table(k, args.index)
        answer = {
            "ordinary": k,
            "index": args.index,
            "pair_types": ["0z", "0u", "zu", "uv"],
            "denominator": den,
            "mod2": A,
            "mod4": B,
            "violation": str(F(-k, 2 * den)),
        }
        if k >= START:
            answer["number_of_extremal_tables"] = last + 1
        if args.omit:
            kind = args.omit[0]
            level, i, j = map(int, args.omit[1:])
            need(0 <= i < j <= k + 1, "label indices")
            name = ("z" if j == 1 else "u") if i == 0 else ("zu" if i == 1 else "uv")
            law = repair(data, k, name, kind, level, args.index)
            answer["fixed_indices"] = [1] + [t for t in [i, j] if t >= 2]
            answer["omission"] = args.omit
            answer["law"] = [
                [str(w / (2 * den)), *state] for state, w in sorted(law.items())
            ]
        print(json.dumps(answer))
