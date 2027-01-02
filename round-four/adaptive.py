"""Optimal capped distortions on several levels of a real residue tree.

Certificates are evaluated with fractions. Only the optional optimizer
imports the small rational simplex of branch-transfer.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path
import sys


def require(ok, why):
    if not ok:
        raise ValueError(why)


def exact(x):
    require(type(x) in (int, F), "use integers or fractions")
    return F(x)


def sum_prices(weights, choices):
    return sum((weights[i] for i in choices), F())


@dataclass(frozen=True)
class Bundle:
    weight: F
    choices: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class Problem:
    axes: tuple[int, ...]  # first axis selects initial fibres
    caps: tuple[F, ...]  # one per subsequent stage
    children: dict[tuple[int, ...], tuple[int, ...]]
    leaves: tuple[tuple[int, ...], ...]
    bundles: tuple[Bundle, ...]
    weights: tuple[F, ...] = ()  # empty allows all probability vectors


@dataclass(frozen=True)
class Strategy:
    root: tuple[F, ...]
    rates: dict[tuple[int, ...], F]


@dataclass(frozen=True)
class Certificate:
    value: F
    control: Strategy
    adversary: tuple[tuple[F, ...], ...]


def tree(axes, caps, rows, offers, weights=()):
    """Construct the *actual* tree, with one integer block per axis.

    A row (m,a) is an assigned pure congruence. A pair (m,w) in offers
    distributes a nonnegative full-predecessor price w on one congruence
    of modulus m. Its position may be any label.
    """
    axes = tuple(axes)
    require(
        len(axes) >= 2
        and all(
            type(n) == int and n >= 2 and gcd(n, prod(axes[:i])) == 1
            for i, n in enumerate(axes)
        ),
        "coprime axes",
    )
    n = prod(axes)

    def projection(m):
        require(type(m) == int and m >= 1 and n % m == 0, "projection divisor")
        return tuple(gcd(m, d) for d in axes)

    by_stage = [[] for _ in axes]
    for m, a in rows:
        q = projection(m)
        require(
            type(a) == int and any(z > 1 for z in q[1:]), "initial axis must survive"
        )
        end = max(i for i, z in enumerate(q) if z > 1)
        by_stage[end].append((q, a))
    points = [(i,) for i in range(axes[0])]
    children = {}
    for depth, d in enumerate(axes[1:], 1):
        layer = []
        for v in points:
            live = set(range(d))
            for q, a in by_stage[depth]:
                if all((t - a) % k == 0 for t, k in zip(v, q)):
                    live.difference_update(range(a % q[depth], d, q[depth]))
            children[v] = tuple(sorted(live))
            layer.extend(v + (x,) for x in children[v])
        points = layer
    bundles = []
    for m, w in offers:
        if not w:
            continue
        q = projection(m)
        groups = {}
        for i, x in enumerate(points):
            key = tuple(r % k for r, k in zip(x, q, strict=True))
            groups.setdefault(key, []).append(i)
        # Empty placements have value zero, so a nonempty one dominates.
        choices = tuple(tuple(x) for x in groups.values()) or ((),)
        bundles.append(Bundle(exact(w), choices))
    out = Problem(
        axes,
        tuple(map(exact, caps)),
        children,
        tuple(points),
        tuple(bundles),
        tuple(map(exact, weights)),
    )
    validate(out)
    return out


def validate(p):
    require(len(p.axes) >= 2 and len(p.axes) == len(p.caps) + 1, "stage count")
    require(all(type(d) == int and d >= 2 for d in p.axes), "axes")
    require(
        all(1 <= exact(c) < d for c, d in zip(p.caps, p.axes[1:], strict=True)),
        "stage caps",
    )
    if p.weights:
        probabilities(p.weights, p.axes[0])
    points = [(i,) for i in range(p.axes[0])]
    used = set()
    for d in p.axes[1:]:
        following = []
        for v in points:
            require(v in p.children and v not in used, "history")
            used.add(v)
            z = p.children[v]
            require(
                z == tuple(sorted(set(z)))
                and all(type(t) == int and 0 <= t < d for t in z),
                "live digits",
            )
            following.extend(v + (t,) for t in z)
        points = following
    require(used == set(p.children) and tuple(points) == p.leaves, "terminal histories")
    for b in p.bundles:
        require(exact(b.weight) > 0 and b.choices, "positive offer")
        for a in b.choices:
            require(
                len(set(a)) == len(a)
                and all(type(i) == int and 0 <= i < len(points) for i in a),
                "offer labels",
            )
    return p


def probabilities(row, n):
    require(
        len(row) == n and all(exact(x) >= 0 for x in row) and sum(row) == 1,
        "probability simplex",
    )


def height(p, v):
    g = len(p.children[v])
    return min(p.caps[len(v) - 1], F(p.axes[len(v)], g)) if g else F(1)


def order(p):
    return sorted(p.children, key=lambda x: (len(x), x))


def forward(p, control):
    validate(p)
    probabilities(control.root, p.axes[0])
    require(not p.weights or p.weights == control.root, "prescribed root")
    require(set(control.rates) == set(p.children), "list of controls")
    m = {(i,): t for i, t in enumerate(control.root)}
    stopped = F()
    for v in order(p):
        r = exact(control.rates[v])
        require(1 <= r <= height(p, v), "rate or density cap")
        z = m[v] * r / p.axes[len(v)]
        for x in p.children[v]:
            m[v + (x,)] = z
        stopped += m[v] - z * len(p.children[v])
    weights = tuple(m[v] for v in p.leaves)
    require(stopped >= 0 and stopped + sum(weights) == 1, "mass conservation")
    return stopped, weights


def primal(p, control):
    stopped, w = forward(p, control)
    return stopped + sum(
        b.weight * max(sum_prices(w, a) for a in b.choices) for b in p.bundles
    )


def leaf_costs(p, adversary):
    validate(p)
    require(len(adversary) == len(p.bundles), "opposing distributions")
    values = [F() for _ in p.leaves]
    for b, row in zip(p.bundles, adversary, strict=True):
        probabilities(row, len(b.choices))
        for a, y in zip(b.choices, row, strict=True):
            for i in a:
                values[i] += b.weight * y
    return values


def response(p, values, common=None):
    """Best response to fixed placement marginals by backward induction."""
    common = common or {}
    cost = dict(zip(p.leaves, values, strict=True))
    rates = {}
    for v in reversed(order(p)):
        d = len(v)
        total = sum((cost[v + (x,)] - 1 for x in p.children[v]), F())
        r = height(p, v) if total < 0 else F(1)
        if d in common:
            r = min(height(p, v), common[d])
        rates[v] = r
        cost[v] = 1 + r * total / p.axes[d]
    roots = tuple(cost[i,] for i in range(p.axes[0]))
    w = p.weights or tuple(F(j == roots.index(min(roots))) for j in range(len(roots)))
    return sum(x * y for x, y in zip(w, roots, strict=True)), Strategy(w, rates)


def dual(p, adversary, shared=()):
    """Lower bound, optionally requiring shared caps on given stage indices.

    For each such index all rates are min(c, H_v). A multi-affine
    minimum over a box of c's occurs at a vertex. Break at every H_v.
    """
    costs = leaf_costs(p, adversary)
    shared = tuple(shared)
    require(
        len(set(shared)) == len(shared) and all(1 <= d < len(p.axes) for d in shared),
        "shared stages",
    )
    grids = [
        sorted(
            {F(1), p.caps[d - 1]} | {height(p, v) for v in p.children if len(v) == d}
        )
        for d in shared
    ]
    return min(
        response(p, costs, dict(zip(shared, row, strict=True)))[0]
        for row in product(*grids)
    )


def verify(p, cert):
    require(
        primal(p, cert.control) == exact(cert.value) == dual(p, cert.adversary),
        "primal-dual equality",
    )
    return cert.value


def optimizer():
    lib = Path(__file__).resolve().parents[1] / "branch-transfer" / "proofs"
    if str(lib) not in sys.path:
        sys.path.insert(0, str(lib))
    from control_lp import solve_max

    return solve_max


def optimize(p):
    validate(p)
    # Mass at a child equals mass at its parent divided by the branching
    # factor, plus one common nonnegative increment at the parent.
    boost = 1 + sum(b.weight for b in p.bundles)
    objective = [F(boost)] * (1 if p.weights else p.axes[0])
    constraints = [({i: F(1) for i in range(len(objective))}, F(1))]
    m = {
        (i,): ({0: exact(p.weights[i])} if p.weights else {i: F(1)})
        for i in range(p.axes[0])
    }
    offsets = {}
    for v in order(p):
        h, d = height(p, v), p.axes[len(v)]
        body = {i: a / d for i, a in m[v].items()}
        if h > 1:
            j = len(objective)
            objective.append(F())
            offsets[v] = j
            row = {i: -(h - 1) * a for i, a in body.items()}
            row[j] = F(1)
            constraints.append((row, F()))
            body[j] = F(1)
        for x in p.children[v]:
            m[v + (x,)] = body
    for v in p.leaves:
        for i, a in m[v].items():
            objective[i] += a
    slots = []
    for b in p.bundles:
        t = len(objective)
        objective.append(-b.weight)
        slots.append(len(constraints))
        for a in b.choices:
            row = {t: F(-1)}
            for l in a:
                for i, z in m[p.leaves[l]].items():
                    row[i] = row.get(i, F()) + z
            constraints.append((row, F()))
    value, x, prices = optimizer()(objective, constraints)

    def mass(v):
        return sum((x[i] * a for i, a in m[v].items()), F())

    w = tuple(mass((i,)) for i in range(p.axes[0]))
    rates = {
        v: 1 + p.axes[len(v)] * x[offsets[v]] / mass(v)
        if v in offsets and mass(v)
        else F(1)
        for v in p.children
    }
    adversary = []
    for offset, b in zip(slots, p.bundles, strict=True):
        row = [y / b.weight for y in prices[offset : offset + len(b.choices)]]
        require(sum(row) <= 1, "placement price")
        row[0] += 1 - sum(row)
        adversary.append(tuple(row))
    cert = Certificate(1 + boost - value, Strategy(w, rates), tuple(adversary))
    verify(p, cert)
    return cert
