"""Verify the numerical fields for the final appendices before typesetting."""

import re
from fractions import Fraction as F
from pathlib import Path

HOME = Path(__file__).resolve().parent
LOG = HOME.parent / "logs"
DEC = r"([0-9]+\.[0-9]{16})"


def need(flag, msg):
    if not flag:
        raise ValueError(msg)


def load(name):
    s = (LOG / (name + ".log")).read_text().strip()
    need(s.splitlines()[-1].startswith("PASS "), name)
    return s


def value(s, what):
    match = re.search(what + DEC, s)
    need(match, what)
    return match[1]


def quad(stem, kind, *, tsize=8339, firstsize=16384):
    out = []
    num = 3 if kind in ("old", "split", "omitted") else 6
    dim = 8192 if kind == "omitted" else 16384
    for mode in ("", "-alt"):
        reports = []
        for suffix in (
            (
                "-panel"
                if stem in ("parity12398", "reverse12397", "coherent12394")
                else ""
            ),
            "-dense",
        ):
            label = stem + mode + suffix
            s = load(label)
            need(
                s.count(f"positive integer lower pivots {dim},")
                == num - int(firstsize != 16384)
                and (
                    firstsize == 16384
                    or s.count(f"positive integer lower pivots {firstsize},") == 1
                ),
                label + " binary checks",
            )
            need(
                s.count(f"positive integer lower pivots {tsize},")
                == {"split": 2, "omitted": 0}.get(kind, 1),
                label + " colors",
            )
            if kind == "split":
                need(
                    "Identical binary and color matrix files" in s,
                    label + " file equality",
                )
                for first, c in [(12401, 600), (12428, 47)]:
                    need(
                        F(value(s, f"Split budget at {first} upper ")) < F(c, 10**6),
                        label,
                    )
            else:
                e = F(value(s, "Final endpoint upper "))
                gap = F(value(s, "Charged (?:comparison )?gap upper "))
                l = F(
                    value(
                        s,
                        "Final deduction lower "
                        if kind in ("omitted", "old")
                        else "Charged (?:comparison )?gap upper [0-9.]+ deduction lower ",
                    )
                )
                need(
                    0 < 1 - e == F(value(s, "Final separation lower "))
                    and 0 <= 1 + gap - l - e <= F(2, 10**16),
                    label + " endpoint check",
                )
            reports.append(s)
        key = (
            "Split budget at 12401 upper "
            if kind == "split"
            else "Final endpoint upper "
        )
        need(
            value(reports[0], key) == value(reports[1], key),
            "mismatched matrix replays",
        )
        out.append(reports[0])
    return out


def format_rows(labels, logs, k):
    return "\n".join(
        " & ".join([names[k]] + [value(s, names[2]) for s in logs]) + r"\\"
        for names in labels
    )


def generate(exact=True):
    total = quad("total12431", "old")
    sharp = quad("sharp12428", "caps")
    winner = quad("exact12427", "caps") if exact else sharp
    last = quad("rank-contrast", "caps")
    split = quad("split-budget", "split")
    erase = quad("prime-pair", "omitted")
    cuts = [load("count-cuts" + s) for s in ("", "-alt")]
    raw = load("incidence-iter")
    need(
        all(
            "Through 400000 different primes 619 above 100 594 above 600 510 last at least 4567"
            in s
            and "5407e1953" in s
            for s in last
        ),
        "prime product",
    )
    for log in [load("even-branches" + s) for s in ("", "-alt")]:
        for n in [72, 74, 76, 78]:
            m = re.search("Original multiple " + str(n) + r" rows (\d+)", log)
            need(m and int(m[1]) >= 220, "even input")
    for s in erase:
        need("budget 0.0008830000000000" in s, "omitted allowance")
    field = {
        "ResultUpper": r"12\,426" if exact else r"12\,427",
        "ResultFirst": r"12\,427" if exact else r"12\,428",
    }
    for name, logs in (("Total", total), ("Result", winner), ("Omit", erase)):
        for report, k in zip(logs, ("Direct", "Alt")):
            field[name + k] = value(report, "Final endpoint upper ")
    for s, t in zip(split, ("Direct", "Alt")):
        field["Split" + t] = value(s, "Split budget at 12401 upper ")
    for name, logs in (("Sharp", sharp), ("FinalWindow", last), ("Full", winner)):
        labels = [
            ("Net trit price, lower", "三色净扣减下界", "Net ternary gain lower "),
            ("Revised rank cost, upper", "平衡费用上界", "Improved rank charge upper "),
            ("Reserve cost, upper", "亏量调整上界", "Deficit adjustment upper "),
            ("Charged gap, upper", "缺口上界", "Charged (?:comparison )?gap upper "),
            (
                "Deduction, lower",
                "总扣减下界",
                "Charged (?:comparison )?gap upper [0-9.]+ deduction lower ",
            ),
            ("Endpoint, upper", "终值上界", "Final endpoint upper "),
            ("Separation, lower", "余量下界", "Final separation lower "),
        ]
        for k, tag in enumerate(("", "Zh")):
            field[tag + name + "Data"] = format_rows(labels, logs, k)
    req = []
    for p, n, h, t in re.findall(
        r"Prime (\d+) hypothesis (\d+) tightened cylinders \d+ upper "
        + DEC
        + " needed "
        + DEC,
        raw,
    ):
        need(F(h) < F(t) and int(n) >= 219, "cylinder count")
        req.append(f"{p} & {t[:8]} & {n} & {h}" + r"\\")
    need(len(req) == 10, "ten primes")
    field["IncidenceTable"] = "\n".join(req)
    rows = []
    for modulus in [2, 4, 8, 16, 32]:
        pattern = (
            f"K 12401 prefix {modulus} "
            + r"groups \d+ weight lower [0-9.]+ present \d+ complete (\d+) divisor pairs (\d+) same residue subset (\d+)"
        )
        vals = [tuple(map(int, re.search(pattern, s).groups())) for s in cuts]
        a, b, c = map(min, zip(*vals))

        def count(x):
            return f"{x:,}".replace(",", r"\,") if x else r"---"

        rows.append(f"{modulus} & {count(a)} & {count(b)} & {count(c)}" + r"\\")
    field["CutResults"] = "\n".join(rows)
    import ast

    trials = []
    for suffix in ("", "-alt"):
        log = load("core-cuts" + suffix)
        data = []
        for b in (2, 4):
            lines = log.split(f"Modulus {b} events ", 1)[1].splitlines()
            pairs = int(lines[0].split("proper pairs ")[1])
            counts = []
            for line, key, length in zip(
                lines[1:4], ("core", "chain", "doubling"), (10, 4, 3)
            ):
                need(line.startswith("Size " + key), "chain rows")
                table = dict(ast.literal_eval(line.split("at least ", 1)[1]))
                counts.append(table[length])
            data.append([pairs, *counts])
        trials.append(data)
    common = [[min(x, y) for x, y in zip(left, right)] for left, right in zip(*trials)]
    need(
        common == [[704948, 25101, 19742, 7194], [37372, 322, 338, 80]],
        "interior tests",
    )
    field["InteriorRows"] = "\n".join(
        label + f" & {a} & {b}" + r"\\"
        for label, (a, b) in zip(
            (
                "Distinct divisibility pairs",
                "Ten interior members",
                "Four-term divisibility chain",
                "Three-term doubling chain",
            ),
            zip(*common),
        )
    )
    return field
