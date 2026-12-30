"""A deterministic joint completion for principal divisibility ideals.

No C90 data, nonstandard libraries, or optimizer required. The weights
in an input example are illustrative integers. See COMPLETION.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path


def require(b, detail):
    if not b:
        raise ValueError(detail)


def divisors(q):
    for d in range(1, isqrt(q) + 1):
        if q % d == 0:
            yield d
            if d * d != q:
                yield q // d


def check_events(groups):
    """Return the center map and the set of all nonminimal elements.

    Each group is a principal lower set in the induced divisibility order.
    A parent of a nonminimal row is shared by every group containing it.
    """
    union = {v for members, _ in groups for v in members}
    require(all(type(x) is int and x > 0 for x in union), "positive moduli")
    parent = {}
    for i in union:
        small = [k for k in divisors(i) if k in union and k != i]
        if small:
            parent[i] = max(small)
    events = {}
    for row, w in groups:
        require(type(w) is int and w > 0 and len(row) > 1, "positive split cost")
        n = max(row)
        require(n not in events and len(row) == len(set(row)), "repeated row or center")
        require(
            {k for k in divisors(n) if k in union} == set(row), "not a principal ideal"
        )
        events[n] = (tuple(sorted(row)), w)
    return events, parent, union


def assignment(groups, original, b):
    """Choose one label for each missing row and certify three lower bounds."""
    events, parent, union = check_events(groups)
    require(type(b) is int and b >= 2, "at least two labels")
    require(
        set(original) <= union
        and all(type(t) is int and 0 <= t < b for t in original.values()),
        "record",
    )
    minimal = union - set(parent)
    waiting = sorted(minimal - set(original))
    assigned = dict(original)
    total = sum(w for row, w in events.values())
    survival = F()
    lower = F()
    witnesses = []
    pending = {}
    incidents = {x: [] for x in waiting}
    for center, (row, w) in events.items():
        labels = {original[d] for d in row if d in original}
        inside = [d for d in row if d in parent]
        r = sum(
            d != center and d in original and original[d] == original.get(center)
            for d in row
        )
        k = len(row) - 1
        lower += w * (1 - F(1, b**k)) * (1 - F(r, k))
        if not set(inside) <= original.keys() or len(labels) != 1:
            continue
        missing = set(row) - original.keys()
        probability = F(1, b ** len(missing))
        survival += w * probability
        if missing:
            pending[center] = [original[center], w * probability]
            for d in missing:
                incidents[d].append(center)
    expected = total - survival
    for x in waiting:
        fee = [F()] * b
        for z in incidents[x]:
            color, value = pending[z]
            fee[color] += b * value
        chosen = min(range(b), key=fee.__getitem__)
        require(b * fee[chosen] <= sum(fee), "conditional expectation")
        assigned[x] = chosen
        witnesses.append((x, chosen, tuple(map(str, fee))))
        for z in incidents[x]:
            color, value = pending[z]
            pending[z][1] = b * value if color == chosen else F()
    for x in sorted(set(parent) - set(original)):
        assigned[x] = (assigned[parent[x]] + 1) % b
    split = 0
    unsplit = []
    for center, (row, w) in events.items():
        if len({assigned[x] for x in row}) == 1:
            require(all(x in original for x in row if x in parent), "missing interior")
            unsplit.append(center)
        else:
            split += w
    require(0 <= lower <= expected <= split <= total, "certificate inequality")
    require(
        set(assigned) == union and all(assigned[x] == t for x, t in original.items()),
        "extension",
    )
    return dict(
        labels=dict(sorted(assigned.items())),
        fee_steps=witnesses,
        unsplit_centers=unsplit,
        chord_lower=str(lower),
        expected_split=str(expected),
        attained_split=split,
        total=total,
    )


def parse(data):
    base, lower, b = (data[k] for k in ("base", "minimum", "colors"))
    require(
        type(b) is int
        and b >= 2
        and type(base) is int
        and base > 0
        and base % b == 0
        and type(lower) is int
        and lower > 0,
        "base",
    )
    edges = []
    for n, w in data["centers"]:
        require(type(n) is int and n >= lower and n % base == 0, "center")
        edges.append(
            (sorted(base * d for d in divisors(n // base) if base * d >= lower), w)
        )
    known = {int(k): v for k, v in data["present"].items()}
    return edges, known, b


def tests():
    groups = [
        ([2, 4], 3),
        ([2, 3, 6], 5),
        ([2, 3, 4, 6, 12], 7),
        ([2, 3, 6, 9, 18], 11),
    ]
    _, parent, vertices = check_events(groups)
    count = strict = 0
    for b in (2, 3):
        for labels in product(range(-1, b), repeat=len(vertices)):
            given = {i: x for i, x in zip(sorted(vertices), labels) if x >= 0}
            result = assignment(groups, given, b)
            free = sorted(vertices - set(given) - set(parent))
            summed = 0
            for pattern in product(range(b), repeat=len(free)):
                colored = {**given, **dict(zip(free, pattern))}
                for i in sorted(set(parent) - set(given)):
                    colored[i] = (colored[parent[i]] + 1) % b
                summed += sum(
                    w for row, w in groups if len({colored[i] for i in row}) > 1
                )
            average = F(summed, b ** len(free))
            require(average == F(result["expected_split"]), "enumerated expectation")
            strict += int(result["attained_split"] > average)
            count += 1
    try:
        check_events([([2, 4], 1), ([4, 8], 1)])
    except ValueError:
        pass
    else:
        raise ArithmeticError("accepted an omitted common predecessor")
    require(strict > 0, "strict derandomization")
    print("Partial assignments", count, "strict improvement", strict)
    demo = Path(__file__).resolve().parents[1] / "examples" / "interior.json"
    out = assignment(*parse(json.loads(demo.read_text())))
    require(out["attained_split"] == out["total"], "demonstration")
    print("PASS conditional expectation and shared principal ideals")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("example", nargs="?", type=Path)
    args = ap.parse_args()
    if args.example:
        record = json.loads(args.example.read_text())
        print(json.dumps(assignment(*parse(record)), indent=2))
    else:
        tests()
