"""Draw genuine residue tuples from a one-entry repair in RESISTANCE.md.

All probability comparisons use rational weights. A seeded pseudorandom
generator makes the examples repeatable. Sampling is optional and does
not certify the moments. The proof uses the exact densities instead.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import comb, lcm
from random import Random

from resistance import (
    ACTIVE,
    START,
    Network,
    centered,
    correction,
    counts,
    need,
    r_weights,
    recipe,
    sizes,
    small_law,
    tilt,
)


def pick(rng, weighted):
    """Pick an atom from a list of (nonnegative weight, object) pairs."""
    vals = list(weighted)
    denominator = lcm(*(w.denominator for w, _ in vals))
    weights = [w.numerator * (denominator // w.denominator) for w, _ in vals]
    need(min(weights) >= 0 and sum(weights) > 0, "probability")
    draw = rng.randrange(sum(weights))
    for w, (_, value) in zip(weights, vals):
        draw -= w
        if draw < 0:
            return value
    raise ArithmeticError("selection")


def bernoulli(rng, p):
    need(0 <= p <= 1, "acceptance probability")
    return rng.randrange(p.denominator) < p.numerator


def phase(y, signs, radius=6):
    """Return the imaginary part times radius, using Gaussian rationals."""
    a, b = F(1), F(0)
    for t, s in zip(y, signs, strict=True):
        h = F(t * s, radius)
        a, b = a - b * h, b + a * h
    return radius * b


def latent(name, f, g, xi, xj, z):
    if name == "route":
        return -(2 * f * g + 4 * (xi - xj) * (f + g) - 16 * xi * xj)
    if name == "transport":
        return z * (f + g + 4 * (xi - xj)) / ACTIVE["flow"]
    need(name == "base", "flow action")
    return F(0)


def fair_sign(rng):
    return 1 if rng.getrandbits(1) else -1


def accept(rng, action, density):
    """Proposal law is the unperturbed component, lifted when needed."""
    need(abs(density) <= action.bound, "density budget")
    if action.name == "base":
        return True
    sign = 1 if action.coefficient > 0 else -1
    return bernoulli(rng, (1 + sign * F(density, action.bound)) / 2)


def draw_flow(rng, net, action):
    # For a same-cell change of the z-row, use the two single-position
    # perturbations by selecting a mark uniformly with the correct sign.
    marks = {}
    y = None
    same = False
    if action.name != "base":
        i, j = action.labels
        a, b = net.cell(i), net.cell(j)
        same = a == b
        if not same:
            y = net.route(a, b)
    edges = tuple(net.edges())
    while True:
        u = [fair_sign(rng) for _ in edges]
        v = [fair_sign(rng) for _ in edges]
        z = fair_sign(rng) if bernoulli(rng, ACTIVE["flow"]) else 0
        if same:
            need(action.name == "transport", "single cell flow correction")
            direction = fair_sign(rng)
            xi = fair_sign(rng)
            marks[a] = (i if direction == 1 else j, xi)
            density = z * 8 * direction * xi / ACTIVE["flow"]
        elif y is not None:
            xi, xj = fair_sign(rng), fair_sign(rng)
            marks[a], marks[b] = (i, xi), (j, xj)
            density = latent(action.name, phase(y, u), phase(y, v), xi, xj, z)
        else:
            density = F(0)
        if accept(rng, action, density):
            break

    imbalance = [0] * (net.n + net.m)
    for (s, t), r, w in zip(edges, u, v, strict=True):
        h = (r + w) // 2
        imbalance[s] += h
        imbalance[t] -= h
    labels = [0, z % 4] + [0] * net.k
    for a, h in enumerate(imbalance):
        cell = net.words(a)
        k = pick(rng, ((p, t) for t, p in sizes(len(cell), h).items()))
        selected = rng.sample(cell, k)
        mark, xi = marks.get(a, (None, 0))
        # The bias is conditional on this very set. Resample only signs.
        while True:
            positive = set(rng.sample(selected, (k + h) // 2))
            if mark not in selected:
                break
            sign = 1 if mark in positive else -1
            bias = tilt(len(cell), h, k) * xi * (sign - F(h, k))
            if bernoulli(rng, (1 + bias) / 2):
                break
        for t in selected:
            labels[t] = 1 if t in positive else 3
    return labels


def local_measures(net, i, j):
    """Signed measures on at most two cells, keyed by the active set."""
    changes = {}
    for edge, v in correction(net, i, j).items():
        cell = net.cell(edge[0])
        law = changes.setdefault(cell, Counter())
        law[edge] += v
        law[()] -= v
    return changes


def cell_probability(pool, words, key):
    if len(words) == 1:
        return ACTIVE[pool] if key else 1 - ACTIVE[pool]
    k = len(key)
    return counts(pool, len(words)).get(k, F(0)) / comb(len(words), k)


def product_terms(net, action):
    if action.name == "base":
        return {}
    if action.name == "activation":
        return {-1: centered(net.words(-1), 1)}
    i, j = action.labels
    a, b = net.cell(i), net.cell(j)
    if action.name == "local":
        return local_measures(net, i, j)
    need(action.name == "joint", "product action")
    if a == b:
        return {a: r_weights(net.words(a), i, j)}
    return {a: centered(net.words(a), i), b: centered(net.words(b), j)}


def draw_set(rng, pool, cell):
    if len(cell) == 1:
        return (1,) if bernoulli(rng, ACTIVE[pool]) else ()
    k = pick(rng, ((v, q) for q, v in counts(pool, len(cell)).items()))
    return tuple(sorted(rng.sample(cell, k)))


def draw_product(rng, net, action):
    changes = product_terms(net, action)
    pool = action.pool
    while True:
        chosen = {}
        parts = []
        for a, terms in changes.items():
            cell = net.words(a)
            key = draw_set(rng, pool, cell)
            chosen[a] = key
            parts.append(terms.get(key, F(0)) / cell_probability(pool, cell, key))
        density = (
            parts[0] * parts[1]
            if len(parts) == 2 and action.name == "joint"
            else sum(parts)
        )
        if accept(rng, action, density):
            break
    labels = [0] * (net.k + 2)
    for a in range(-1, net.n + net.m):
        key = chosen[a] if a in chosen else draw_set(rng, pool, net.words(a))
        if a == -1:
            if key:
                labels[1] = fair_sign(rng) % 4
        elif key:
            pos = set(rng.sample(key, len(key) // 2))
            for t in key:
                labels[t] = 1 if t in pos else 3
    return labels


def draw_action(rng, net, action):
    if action.pool == "flow":
        return draw_flow(rng, net, action)
    if action.pool in ("low", "high"):
        return draw_product(rng, net, action)
    need(action.pool == "blank", "component")
    labels = [0] * (net.k + 2)
    if action.name == "two":
        labels[action.labels[0]] = 2
    elif action.name == "singleton":
        labels[1] = 1
        labels[action.labels[0]] = 3
    else:
        need(action.name == "base", "blank action")
    return labels


def draws(rng, k, den, kind, level, i, j, count):
    need(0 <= i < j <= k + 1 and den >= 985 and k >= 3, "parameters")
    if k < START:
        fixed, law = small_law(k, den, kind, level, i, j)
        active = set(fixed)
        for _ in range(count):
            values, plus, minus = pick(rng, ((w, a) for w, *a in law))
            free = [1] * plus + [3] * minus + [0] * (k + 1 - len(active) - plus - minus)
            rng.shuffle(free)
            out = [0] * (k + 2)
            for x, y in zip(fixed, values, strict=True):
                out[x] = y
            for x in range(1, k + 2):
                if x not in active:
                    out[x] = free.pop()
            yield out
        return
    net = Network(k)
    plan = recipe(net, den, kind, level, i, j)
    options = [(p * a.price, a) for p, terms, _ in plan for a in terms]
    need(sum(w for w, _ in options) == den, "mixture mass")
    for _ in range(count):
        yield draw_action(rng, net, pick(rng, options))


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--ordinary", type=int, default=400)
    ap.add_argument("--denominator", type=int, default=1000)
    ap.add_argument(
        "--omit", nargs=4, required=True, metavar=("KIND", "LEVEL", "I", "J")
    )
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--count", type=int, default=1)
    args = ap.parse_args()
    for values in draws(
        Random(args.seed),
        args.ordinary,
        args.denominator,
        args.omit[0],
        *map(int, args.omit[1:]),
        args.count,
    ):
        print("".join(map(str, values)))
