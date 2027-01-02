"""An explicit population in a fractional binary-law relaxation.

The relaxation and the scope of its obstruction are defined in LAWS.md.
No integrality, full trit law, or implication of coverage is assumed.
"""

import json
from fractions import Fraction as F
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory

import observe
from observe import require, S
from diagonals import show
from capture import capture, TRANSFER

M = 8192
UNIT = 10**6


def labels(older, later, z):
    require(len(older) == len(later) == 2047 and len(z) == 2 * M, "mask dimensions")
    tags = [s & 1 for s in older + [8191]] * 4 + [s & 1 for s in later + [8191]] * 4
    mass = sum(v for i, v in enumerate(z) if i >= M and tags[i])
    not3 = sum(v for i, v in enumerate(z) if i >= M and not tags[i])
    old = sum(v for i, v in enumerate(z) if i < M and tags[i])
    require(mass > 0 and 0 <= not3 - old <= mass, "parity cancellation")
    # Delay division. The signs have means y[i]/den.
    den = mass
    y = [(den * a if i < M else not3 - old if a else -den) for i, a in enumerate(tags)]
    y.extend([not3 - old] * 2048)
    require(len(y) == 18432 and abs(max(y, key=abs)) <= den, "parity ranges")
    return den, y


def dot(z, y, den):
    return F(sum(v * y[i] for i, v in enumerate(z)), S * den)


def admissible(y, den, links, marks):
    require(
        len(y) == 18432 and den > 0 and all(-den <= v <= den for v in y),
        "published laws",
    )
    for i, j, t in links:
        require(M <= i < 2 * M and M <= j < 2 * M and 0 < t < UNIT, "link")
        require(abs(UNIT * y[j] - t * y[i]) <= (UNIT - t) * den, "residual link mass")
    for rows in marks:
        for (terms, size), cost in rows:
            require(size > 0 and sum(c for i, c in terms) == size and cost >= 0, "mark")
            require(all(M <= i < len(y) for i, c in terms), "mark dimension")
            require(
                abs(sum(c * y[i] for i, c in terms)) <= size * den,
                "marked residual mass",
            )


def read_initial(folder, info, y, den):
    amounts = [0, 0, 0]
    vanished = [0, 0, 0]
    rows = [0, 0, 0]
    with (folder / "contacts.txt").open("rb") as f:
        for line in f:
            t, i, j, h = map(int, line.split())
            require(
                0 <= t < 3 and 0 <= i < j < 2 * M and i < M and h > 0, "active contact"
            )
            amounts[t] += 2 * h
            rows[t] += 1
            if y[i] != 0:
                require(y[i] == den and y[j] in (0, -den), "disjoint support")
                if y[j] == -den:
                    vanished[t] += 2 * h
    require(amounts == info["by_depth"], "active amounts")
    require(
        all(0 <= v <= w for v, w in zip(amounts, info["unthinned"], strict=True)),
        "restored capacities",
    )
    print("Base contacts by depth", *rows)
    print(
        "Mandatory reduction of the gross offer on this law", show(F(sum(vanished), S))
    )
    return sum(vanished)


def analyze(folder, alt):
    name = "alternate" if alt else "direct"
    x = observe.load(folder)
    require(x["route_code"] == int(alt), "profile")
    require(
        (folder / "confirmed.log").read_text()
        == (TRANSFER / "logs" / (name + ".log")).read_text(),
        "record",
    )
    older, later, q, z, first, links, layers, bonus, terms, marks, _, _ = json.loads(
        (folder / "laws.json").read_text()
    )
    den, y = labels(older, later, z)
    admissible(y, den, links, marks)
    require(
        len(q) == M
        and len(z) == len(first) == 2 * M
        and sum(z) == x["B"]
        and sum(first) == x["B_adjusted"],
        "balance inputs",
    )
    require(dot(z, y, den) == 0, "raw parity cancellation")
    z1 = abs(dot(first, y, den))
    require(z1 <= x["adjusted"] <= x["first_cap"] <= x["cap"], "adjusted parity")
    print("Mean at later supports containing 3", show(F(y[-1], den)))
    print("Parity constraints, raw 0, adjusted absolute upper", show(z1, True))
    print(
        "Ordinary links",
        len(links),
        "charged marked laws by interval",
        *map(len, marks),
    )
    lost = read_initial(folder, x, y, den)
    require(
        sum(bonus) + 2 * sum(h for i, j, h in terms) == x["extra_labels"],
        "extra parity",
    )
    require(all(h >= 0 for h in bonus), "supplement")

    def on_law(edges):
        w = z2 = 0
        for i, j, h in edges:
            if h > 0:
                w += 2 * h
                z2 += 2 * h * y[i] * y[j]
        return F(w, S) + F(z2, S * den * den)

    add = (
        F(sum(bonus), S)
        + on_law([(i, 2 * M + j, h) for i, j, h in terms])
        + sum(map(on_law, layers))
    )
    require(
        [2 * sum(max(h, 0) for i, j, h in row) for row in layers] == x["pos_delta"],
        "increments",
    )
    # Even give the entire large-loss alternative unconditionally.
    extras = (
        x["extra"] + x["replacement"] + x["emergency"] - min(x["emergency"], x["trit"])
    )
    require(x["emergency"] >= 0 and x["replacement"] >= 0, "scalar allowances")
    fixed = 1 + x["gap"] - extras
    print("Other allowances upper including large-loss alternative", show(extras, True))
    out = []
    for key in ("by_depth", "unthinned"):
        basic = F(sum(x[key]) - lost, S)
        up = basic + add
        bound = fixed - up
        require(
            0 < up and bound > 1 and up + z1 < x["cap"], "contact budget and pressure"
        )
        print(
            "Ledger",
            key,
            "binary allowance upper",
            show(up, True),
            "relaxed endpoint lower",
            show(bound),
        )
        out.append(bound)
    print("PASS", name, "binary-law obstruction in the stated relaxation only")
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--reuse", type=Path)
    p.add_argument("--alternate", action="store_true")
    opt = p.parse_args()
    with TemporaryDirectory(prefix="c90-binary-") as d:
        analyze(opt.reuse or capture(Path(d) / "new", opt.alternate), opt.alternate)
