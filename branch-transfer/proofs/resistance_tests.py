"""Exact checks of the fixed-denominator construction in RESISTANCE.md.

Default checks local distributions, signed changes of the moments,
finite routes and example repairs. With --all-pairs check both
one-coordinate systems on every pair of one 347-word example.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, gcd

from resistance import (
    ACTIVE,
    HIGH,
    LOW,
    FLOW,
    START,
    Network,
    centered,
    counts,
    need,
    r_weights,
    signed,
    sizes,
    small_table,
    small_law,
    tilt,
)
from sample_repair import cell_probability, latent, phase, local_measures


def ledger():
    s = F(688, 687)
    need(F(376) * s + 2 * 28 / ACTIVE["flow"] < FLOW, "flow bound")
    need((75 * s + F(16, 3)) / 2 + 4 * 38 * s + 2 * F(88, 3) < HIGH, "high bound")
    need(F(3, 2) * (56 * s + 16) + 64 * s < LOW, "low bound")
    need(F(2) + F(2, START) < 985 - (FLOW + LOW + HIGH), "empty mass")
    need(F(8, 3) + F(1, 24) * F(5, 4) < F(25, 9), "elementary bound for e")
    print("Signed density bounds", FLOW, HIGH, LOW, "all strict")


def within(cell, h, xi):
    """Enumerate actual signs. Average the two symmetric roles of unmarked sites."""
    b = len(cell)
    p = sizes(b, h)
    mu = b * ACTIVE["flow"]
    nu = {7: F(51, 2), 8: F(239, 7)}[b]
    first, squares, signs = Counter(), Counter(), Counter()
    total = 0
    samples = 0
    for k, pk in p.items():
        need(abs(h) <= k <= b and (h + k) % 2 == 0, "allowed number of signs")
        n = (h + k) // 2
        weight = pk / (comb(b, k) * comb(k, n))
        for chosen in combinations(cell, k):
            selected = set(chosen)
            m = tilt(b, h, k) * xi
            for plus in combinations(chosen, n):
                w = tuple(1 if i in plus else -int(i in selected) for i in cell[:3])
                ratio = 1 + m * (w[0] - F(h, k)) if w[0] else F(1)
                need(0 <= ratio <= 2, "sign tilt")
                amount = weight * ratio
                total += amount
                samples += 1
                for t in (0, 1):
                    first[t] += w[t] * amount
                    squares[t] += w[t] ** 2 * amount
                for t in (0, 1):
                    key = (t, t + 1)
                    sign = w[t] * w[t + 1]
                    squares[key] += sign**2 * amount
                    signs[key] += sign * amount
    need(total == 1, "sign law")
    for t in (0, 1):
        single = F(h, b) + F(xi, 4) * (int(t == 0) - F(1, b))
        need(first[t] == single and squares[t] == mu / b, "marked and unmarked means")
        need(squares[t, t + 1] == nu / (b * (b - 1)), "marked co-occupancy")
        d = h * single - squares[t]
        need(
            signs[0, 1] * (1 if t else b - 1) + t * (b - 2) * signs[1, 2] == d,
            "conditional row sum",
        )
    return samples


def cells():
    samples = 0
    for b, h, xi in product((7, 8), range(-4, 5), (-1, 0, 1)):
        samples += within(tuple(range(b)), h, xi)
    print("Enumerated conditional sign allocations", samples)


def aggregate():
    """Compute the two rows from the component probabilities, not from entry()."""
    a = {}
    for b in (7, 8):
        for comp, mass in (("high", HIGH), ("low", LOW)):
            law = counts(comp, b)
            need(sum(law.values()) == 1 and min(law.values()) > 0, "probabilities")
            need(sum(k * v for k, v in law.items()) == b * ACTIVE[comp], "common mean")
        for d in [4] if b == 7 else [2, 4]:
            x, r, hp = 0, 0, 0
            for comp, mass in (("high", HIGH), ("low", LOW), ("flow", FLOW)):
                law = counts(comp, b) if comp != "flow" else sizes(b, 0)
                x += mass * sum(k * v for k, v in law.items()) / b
                r += mass * sum(k * (k - 1) * v for k, v in law.items()) / (b * (b - 1))
                if comp == "flow":
                    hp += mass * d / 2
            p = (hp - b * x) / (b * (b - 1))
            need(x == 497, "occupation count")
            need(r == ({7: F(641, 2), 8: 319}[b]), "within count")
            need(p == (-F(123, 2) if b == 7 else 4 * d - 71), "within signs")
            a[b, d] = (1000 - 2 * x + 2 * r, 1000 - 2 * x + (3 * r + p) / 2)
    need(
        sum(
            w * ACTIVE[g] ** 2
            for g, w in (("high", HIGH), ("low", LOW), ("flow", FLOW))
        )
        == 324,
        "independent cells",
    )
    need(FLOW / (2 * 7 * 8) == 4, "crossing edge")
    net = Network(START)
    deg = Counter()
    edges = Counter()
    for i, j in net.edges():
        deg[i] += 1
        deg[j] += 1
        edges[min(i, j), max(i, j)] += 1
    signs = Counter()
    f = 0
    types = set()
    for i, j in combinations(range(START + 2), 2):
        A, B = net.entry(i, j)
        need(0 <= B <= A <= 1000, "agreement bounds")
        if not i:
            need(A == B == 503, "root")
            if j >= 2:
                f += 497
                signs[j] += 497
            continue
        u, v = net.cell(i), net.cell(j)
        m = edges[min(u, v), max(u, v)]
        if u == v:
            expected = a[len(net.words(u)), deg[u]]
        else:
            expected = (654, 492 - 2 * m - int((i, j) == (1, 2)))
        need((A, B) == expected, "table from component moments")
        types.add(expected)
        r = F(1000 - 2 * 503 + A, 2)
        p = 2 * (B + 1000 - 2 * 503) - 3 * r
        if i == 1:
            f += p
        else:
            f += 2 * p
            signs[i] += p
            signs[j] += p
    need(f == -2 and all(x == 0 for x in signs.values()), "unbalanced facet and S")
    need(gcd(497, 346) == 1, "exact padded denominator")
    print(
        "Reconstructed table",
        START + 2,
        "words,",
        len(types),
        "nonroot pair types, 1000F =",
        f,
    )


def occupation_moments(law, cell):
    """Evaluate balanced local product atoms conditionally without replacement."""
    x, r, p = Counter(), Counter(), Counter()
    for key, w in law.items():
        n = len(key)
        need(n in (0, 2, 4) and set(key) <= set(cell), "balanced product atom")
        for t in key:
            x[t] += w
        for edge in combinations(key, 2):
            r[edge] += w
            p[edge] -= w / (n - 1)
    return x, r, p


def atom_limits():
    for b in (7, 8):
        cell = range(2, 2 + b)
        hi, lo = ("high", "low")
        for comp, bound in ((lo, 56), (hi, 75)):
            for k in (0, 2):
                need(
                    1 / cell_probability(comp, cell, tuple(cell[:k])) <= bound,
                    "opposite pair",
                )
        for i in cell:
            m = centered(cell, i)
            x, r, p = occupation_moments(m, cell)
            need(
                not sum(m.values()) and all(x[t] == int(t == i) for t in cell),
                "isolated first moment",
            )
            for comp, cap in (("high", 11), ("low", 8)):
                need(
                    all(
                        abs(w) <= cap * cell_probability(comp, cell, t)
                        for t, w in m.items()
                    ),
                    "centered ratio",
                )
        for i, j in combinations(cell, 2):
            law = r_weights(cell, i, j)
            need(sum(law.values()) == 0, "zero local mass")
            need(
                all(
                    abs(w) <= 38 * cell_probability("high", cell, t)
                    for t, w in law.items()
                ),
                "co-occupancy ratio",
            )
            x, r, p = occupation_moments(law, cell)
            need(
                all(not v for v in x.values()) and all(not v for v in p.values()),
                "only occupancy",
            )
            need(
                all(r[e] == int(e == (i, j)) for e in combinations(cell, 2)),
                "single second moment",
            )
    net = Network(400)
    for i, j in ((2, 3), (2, 9), (2, 170), (170, 171), (170, 178)):
        w = local_measures(net, i, j)
        s = 0
        for a, terms in w.items():
            need(sum(terms.values()) == 0, "change preserves mass")
            x, r, p = occupation_moments(terms, net.words(a))
            for t in net.words(a):
                need(x[t] == -int(t in (i, j)), "diagonal of dipole")
            s += sum(abs(v) for v in r.values())
        need(s <= 3, "sum of absolute values")
        for comp, cap in (("high", 75), ("low", 56)):
            ratio = sum(
                max(
                    abs(v) / cell_probability(comp, net.words(a), t)
                    for t, v in terms.items()
                )
                for a, terms in w.items()
            )
            need(ratio <= cap, "product density of local sign change")
    need(F(3, 2) * ACTIVE["low"] == ACTIVE["high"] / 2, "cancellation")
    print("Local product corrections checked on both cell sizes")


def phases():
    """Evaluate all latent variables on three test edges with mixed signs."""
    y = (F(-2, 3), F(3, 2), F(2, 5))
    d = 3
    n = 2 ** (2 * d + 2)
    p = ACTIVE["flow"]
    signlaws = [(0, 1 - p), (-1, p / 2), (1, p / 2)]
    total = 0
    shift = Counter()
    removal = Counter()
    for bits in product((-1, 1), repeat=2 * d + 2):
        u, v = bits[:d], bits[d : 2 * d]
        a, b = bits[-2:]
        f, g = phase(y, u), phase(y, v)
        x = tuple(F(r + s, 2) for r, s in zip(u, v)) + (a, b)
        for z, t in signlaws:
            w = t / n
            h = latent("route", f, g, a, b, z)
            q = latent("transport", f, g, a, b, z)
            need(abs(h) <= 376 and abs(q) <= 28 / p, "latent bounds")
            total += w
            for name, rate, ledger in (("route", h, removal), ("transport", q, shift)):
                ledger["mass"] += w * rate
                ledger["z2"] += w * rate * z * z
                for i, xx in enumerate(x):
                    ledger["z", i] += w * rate * z * xx
                    for j, yy in enumerate(x):
                        ledger[i, j] += w * rate * xx * yy
    need(
        total == 1 and all(not k[s] for k in (shift, removal) for s in ("mass", "z2")),
        "latent total",
    )
    # The last two variables are different single Rademachers. Their
    # squares do not change and are unused in the conditional reconstruction.
    target = (*y, 4, -4)
    for i, a in enumerate(target):
        need(shift["z", i] == a and not removal["z", i], "z change")
        for j, b in enumerate(target):
            want = 0 if i == j and i >= d else -a * b
            need(
                not shift[i, j] and removal[i, j] == want, "edge and marked covariance"
            )
    print("Latent phase tests", n * len(signlaws), "joint assignments")


def routes():
    for k in range(START, START + 600):
        net = Network(k)
        need(0 <= net.merged <= net.n, "merge count")
    seen = 0
    largest = F(0)
    for k in (START, 400, 997):
        net = Network(k)
        n = net.n + net.m
        for a, b in combinations(range(n), 2):
            if k != START and (a * n + b) % 41:
                continue
            y = net.route(a, b)
            e = sum(v * v for v in y)
            if e > largest:
                largest = e
            seen += 1
    print("Exact unit flows", seen, "maximum tested squared norm", largest)


def checks(all_pairs):
    for k in range(3, START):
        small_table(k, 985)
    for k in (3, 17, 18, 141, 344):
        for a, b in ((0, 1), (0, 2), (1, 3), (2, 3)):
            for t in (1, 2):
                small_law(k, 985, "signed", t, a, b)
                small_law(k, 1000, "agreement", t, a, b)
    n = 0
    net = Network(START)
    if all_pairs:
        rows = combinations(range(START + 2), 2)
    else:
        q = net.words(net.n).start
        rows = [
            (0, 1),
            (0, 2),
            (0, q),
            (0, START + 1),
            (1, 2),
            (1, q),
            (2, 3),
            (3, 9),
            (4, q),
            (q, q + 1),
            (q, START + 1),
        ]
    for i, j in rows:
        _, (a, b) = signed(net, 985, 1, i, j)
        _, (c, d) = signed(net, 985, 2, i, j)
        need(a and b * d < 0 and not c, "both agreement omissions")
        t = d / (d - b)
        need(0 < t < 1 and t * b + (1 - t) * d == 0 and t * a, "positive combination")
        n += 1
        if n % 10000 == 0:
            print("Word pairs checked", n, flush=True)
    print("Graph repairs", 4 * n, "single omissions in the two coordinate systems")
    if all_pairs:
        need(n == comb(START + 2, 2), "all graph pairs")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--all-pairs", action="store_true")
    args = ap.parse_args()
    ledger()
    cells()
    aggregate()
    atom_limits()
    phases()
    routes()
    checks(args.all_pairs)
    print("PASS fixed-denominator mod-four checks and flow identities")
