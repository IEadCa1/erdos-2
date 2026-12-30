"""Regenerate printed data from two completed replays of each certificate.

This script has no role in the proof. In particular verify_all.py does not
read the printed values when it recomputes a bound.
"""

import gzip
import re
import sys
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "proofs"))
from alphabet import consequences, leading, primes


def need(flag, what):
    if not flag:
        raise ValueError(what)


def group(x):
    return f"{int(x):,}".replace(",", r"\,")


def size(x):
    v, e = leading(x)
    return f"{v // 1000}.{v % 1000:03d}" + r"\cdot10^{" + str(e + 3) + "}"


DEC = r"([0-9]+\.[0-9]{16})"


def field(text, pattern, k=1):
    m = re.search(pattern, text)
    need(m, pattern)
    return m[k]


def collect(prefix, n, required):
    rows = []
    for tag in ("", "-alt"):
        s = (BASE / "logs" / f"{prefix}{n}{tag}.log").read_text()
        need(required in s, "unverified log")
        total = (
            "Charged comparison gap upper "
            if "Charged comparison gap upper " in s
            else "Mixed gap upper "
        )
        g, c, e = [
            F(field(s, label + DEC))
            for label in (total, "Deduction lower ", "Endpoint upper ")
        ]
        need(
            g < c and e < 1 and 0 <= 1 + g - c - e <= F(2, 10**16),
            "endpoint consistency",
        )
        need(s.count("positive integer lower pivots") == 3, "three matrices")
        rows.append(s)
    return rows


def table(rows, spec):
    out = []
    for label, key in spec:
        line = " & ".join([label] + [field(s, key + DEC) for s in rows]) + r"\\"
        if "deduction" in label.lower():
            line += r"\midrule"
        out.append(line)
    return "\n".join(out)


def main_values(k):
    probe = (BASE / "logs" / f"haar{k}.log").read_text()
    first = (
        int(field(probe, r"First allowed modulus (\d+)"))
        if "First allowed modulus" in probe
        else k
    )
    logs = collect("haar", k, f"PASS under the analytic reduction, C90 <= {first - 1}")
    upper, alt = logs
    if first < k:
        need(
            all(int(field(s, r"First allowed modulus (\d+)")) == first for s in logs),
            "interval replay",
        )
        need(
            field(upper, "additional upper " + DEC)
            == field(alt, "additional upper " + DEC),
            "interval amount",
        )
    total = (
        "Charged comparison gap upper "
        if "Charged comparison gap upper " in upper
        else "Mixed gap upper "
    )
    h = int(field(upper, r"small primes (\d+)"))
    with gzip.open(BASE / "proofs" / f"haar{k}.txt.gz", "rt", encoding="ascii") as f:
        version, threshold, d = f.readline().split()
        need(int(threshold) == k and int(d) == 3, "certificate")
        f.readline()
        exps = list(map(int, f.readline().split()))
    need(
        all(
            "Parity-only cross amount" in item
            and "Deep old and later payments applied at 5" in item
            and "7-miss transfer" in item
            for item in logs
        ),
        "selected proof",
    )
    vals = {
        "MainK": group(k),
        "MainFirst": group(first),
        "MainUpper": group(first - 1),
        "ExtraBound": field(upper, "additional upper " + DEC) if first < k else "0",
        "DirectEndpoint": field(upper, "Endpoint upper " + DEC),
        "AltEndpoint": field(alt, "Endpoint upper " + DEC),
        "LastOld": primes(100)[h - 1],
        "FirstLate": primes(100)[h],
        "MainStages": group(field(upper, r"extended stages (\d+)")),
        "Balance": field(upper, "Refined balance upper " + DEC),
        "FirstCap": field(upper, "first contrast cap upper " + DEC)
        if "first contrast cap upper" in upper
        else field(upper, "Refined balance upper " + DEC),
        "LinearFee": field(upper, "Linear reserve cost upper " + DEC)
        if "Linear reserve cost upper" in upper
        else field(upper, "Deficit adjustment upper " + DEC),
        "QuadraticFee": field(upper, "quadratic reserve cost upper " + DEC)
        if "quadratic reserve cost upper" in upper
        else field(upper, "Deficit adjustment upper " + DEC),
        "MissingWeight": field(upper, "Discarded later weight upper " + DEC),
        "MainConstant": field(upper, "Constant lower " + DEC),
        "SibCount": group(field(upper, r"Sibling inequalities (\d+)")),
        "SibFee": field(upper, r"Sibling inequalities \d+ shared fee upper " + DEC),
        "RankFee": field(upper, "balance charge upper " + DEC),
        "ReserveFee": field(upper, "Deficit adjustment upper " + DEC),
        "MinLocal": field(upper, "Minimum local coefficient lower " + DEC),
        "FiveValue": field(upper, "5-miss extra deduction lower " + DEC),
        "SevenValue": field(upper, "7-miss extra deduction lower " + DEC),
        "ActiveRank": "(" + ",".join(str(F(1, 2**a)) for a in exps) + ")",
        "Version": version,
        "FivePlan": (
            "the assignment terms of Section 9j"
            if "supports repriced" in upper
            else "the scalar of Section 9i"
        ),
    }
    for key, label in [("Tree", "Three-level"), ("Quad", "Four-word")]:
        pat = label + r" inequalities (\d+) shared fee upper " + DEC
        vals[key + "Count"] = group(field(upper, pat)) if label in upper else "0"
        vals[key + "Fee"] = field(upper, pat, 2) if label in upper else "0"
    ed = field(upper, r"active prices \[([0-9, ]+)\]").split(", ")
    lines = []
    for j, m in enumerate(ed, 1):
        pattern = rf"Digit {j} signed triples (\d+) fee upper " + DEC
        lines.append(
            r"Modulo $"
            + str(2**j)
            + "$ & "
            + group(m)
            + " & "
            + group(field(upper, pattern))
            + " & "
            + field(upper, pattern, 2)
            + r"\\"
        )
    vals["EdgeData"] = "\n".join(lines)
    for label, key in (
        ("HigherValue", "Higher total deduction lower "),
        ("TailValue", "tail credit lower "),
    ):
        vals[label] = field(upper, key + DEC) if key in upper else "0"
    extra_rows = []
    if all("Higher total deduction lower " in s for s in logs):
        extra_rows.append(("Above 7, lower", "Higher total deduction lower "))
    if all("tail credit lower " in s for s in logs):
        extra_rows.append(("Last tail saving, lower", "tail credit lower "))
    vals["ResultsData"] = table(
        logs,
        [
            ("$Q$ lower", "Q lower "),
            (r"$Z_*+\sum K_Jp_J$ upper", "Combined finite upper "),
            (r"$U_\infty$ upper", "Remainder upper "),
            ("Charged excess, upper", total),
            ("Saving at 5, lower", "5-miss extra deduction lower "),
            ("Saving at 7, lower", "7-miss extra deduction lower "),
            *extra_rows,
            ("Total deduction lower", "Deduction lower "),
            ("Endpoint upper", "Endpoint upper "),
        ],
    )
    labels = ["其余奇素数的扣减", "无穷尾项的改进"]
    vals["ChineseData"] = table(
        logs,
        [
            ("初始生存量下界", "Q lower "),
            ("有限比较上界", "Combined finite upper "),
            ("原尾项上界", "Remainder upper "),
            ("含补偿的缺口上界", total),
            ("在 5 的扣减", "5-miss extra deduction lower "),
            ("在 7 的扣减", "7-miss extra deduction lower "),
            *((title, key) for title, (_, key) in zip(labels, extra_rows)),
            ("总扣减下界", "Deduction lower "),
            ("终值上界", "Endpoint upper "),
        ],
    )
    return vals


def rank_values(last):
    logs = collect(
        "rank",
        last,
        f"PASS under the analytic reduction, largest prime must exceed {last}",
    )
    with redirect_stdout(StringIO()):
        count, p, lower = consequences(last)
    rows = logs[0]
    h = int(field(rows, r"small primes (\d+)"))
    large = count - 25
    need(
        all(
            "7-miss transfer" in item
            and "Parity-only cross amount" in item
            and "Deep old and later payments applied at 5" in item
            for item in logs
        ),
        "rank method",
    )
    return {
        "RankFew": large - 1,
        "RankMany": large,
        "RankCount": count,
        "RankNext": p,
        "RankLast": last,
        "RankOld": primes(100)[h - 1],
        "RankFirst": primes(100)[h],
        "RankSix": count - 109,
        "RankStages": count - 1 - h,
        "RankSize": group(field(rows, r"Depth 3 vertices (\d+)")),
        "RankProduct": size(prod(q for q in primes(p) if q > 100)),
        "RankLCM": size(lower),
        "RankStrong": size(2 * lower),
        "RankDirect": field(rows, "Endpoint upper " + DEC),
        "RankAlt": field(logs[1], "Endpoint upper " + DEC),
        "RankData": table(
            logs,
            [
                ("Excess upper", "Mixed gap upper "),
                ("Deduction lower", "Deduction lower "),
                ("Endpoint upper", "Endpoint upper "),
            ],
        ),
    }


def height_values():
    items = []
    for suffix in ("", "-dense"):
        s = (BASE / "logs" / ("height128" + suffix + ".log")).read_text()
        need(
            "PASS under the analytic reduction, restrictions on original rows divisible by 128"
            in s,
            "height replay",
        )
        need(s.count("positive integer lower pivots 8192") == 3, "height dimension")
        loss = F(field(s, r"permitted scaled uncovered mass (\S+)"))
        need(loss > 0, "height gap")
        row = {
            "HeightLoss": r"\frac{"
            + str(loss.numerator)
            + "}{"
            + str(loss.denominator)
            + "}",
            "HeightQ": field(s, "Q lower " + DEC),
            "HeightSave": field(s, "Restricted tail saving lower " + DEC),
            "HeightGap": field(s, "required excess upper " + DEC),
            "HeightScore": field(s, "Deduction lower " + DEC),
            "HeightEnd": field(s, "Endpoint upper " + DEC),
            "HeightPairs": field(s, r"bit 7 lower (\d+)"),
            "HeightParts": field(s, r"128-multiples lower (\d+)"),
            "HeightRows": field(s, r"At least (\d+) original moduli divisible by 128"),
        }
        x, y, z = (F(row[h]) for h in ("HeightGap", "HeightScore", "HeightEnd"))
        need(x < y and z < 1 and 0 <= 1 + x - y - z <= F(2, 10**16), "height endpoints")
        items.append(row)
    need(items[0] == items[1], "two matrix tests on the same data")
    return items[0]


def continuation_values():
    """Read all four completed replays. Printed comparisons are sanity checks."""
    logs = []
    for tag, grid in (("", 512), ("-alt", 256)):
        pair = []
        for suf in ("", "-dense"):
            s = (BASE / "logs" / f"advance12463{tag}{suf}.log").read_text()
            need(
                "PASS under the continuation reduction, C90 <= 12462" in s,
                "final replay",
            )
            need(
                "First allowed after continuation 12463" in s
                and "First allowed modulus 12464" in s,
                "two additional moduli",
            )
            need(f"octave grid {grid}" in s, "continuation precision")
            need(
                s.count("positive integer lower pivots 16384") == 3,
                "all three matrix tests",
            )
            previous = (BASE / "logs" / f"haar12465{tag}{suf}.log").read_text()
            need(previous.strip() in s, "matching previous calculation")

            def value(label):
                return F(field(s, label + DEC))

            price = value("New total charge upper ")
            parts = sum(
                value(v)
                for v in (
                    "Modulus 12463 contribution upper ",
                    "Horizon change upper ",
                    "Remainder beyond two billion upper ",
                )
            )
            need(
                price <= parts <= price + F(3, 10**16) and price < F(1, 6000),
                "aggregate price",
            )
            endpoint = value("Final endpoint upper ")
            need(
                0 < 1 - endpoint and value("Final separation lower ") == 1 - endpoint,
                "final sign",
            )
            g = value("Charged comparison gap upper ")
            score = value("Final deduction lower ")
            need(0 <= 1 + g - score - endpoint <= F(2, 10**16), "final comparison")
            need(
                abs(
                    value("Endpoint upper ")
                    + value("tail credit lower ")
                    - value("Remainder upper ")
                    + F(1, 6000)
                    - endpoint
                )
                <= F(3, 10**16),
                "replace just one credit",
            )
            pair.append(s)
        for label in (
            "Final endpoint upper ",
            "Final deduction lower ",
            "New total charge upper ",
        ):
            need(
                field(pair[0], label + DEC) == field(pair[1], label + DEC),
                "two factorizations",
            )
        logs.append(pair[0])
    fields = [
        "Modulus 12463 contribution upper ",
        "Horizon change upper ",
        "Remainder beyond two billion upper ",
        "New total charge upper ",
        "Original tail less common cap, lower ",
        "Final deduction lower ",
        "Final endpoint upper ",
    ]
    en = [
        "New column $Y$, upper",
        "Extended range $X$, upper",
        "Remainder $Z$, upper",
        "Combined charge, upper",
        "Replacement saving, lower",
        "Final deduction, lower",
        "Final endpoint, upper",
    ]
    zh = [
        "新增模数费用 $Y$",
        "延长递推费用 $X$",
        "无穷余项 $Z$",
        "三项之和的上界",
        "替换后的尾项扣减",
        "总扣减下界",
        "最终端点上界",
    ]
    return {
        "FinalUpper": group(12462),
        "FinalFirst": group(12463),
        "FinalDirect": field(logs[0], "Final endpoint upper " + DEC),
        "FinalAlternate": field(logs[1], "Final endpoint upper " + DEC),
        "FinalData": table(logs, list(zip(en, fields))),
        "ZhFinalData": table(logs, list(zip(zh, fields))),
    }


def partner_values():
    names = ["height-more.log", "height-more-dense.log"]
    checks = []
    for name in names:
        s = (BASE / "logs" / name).read_text()
        need(
            "PASS under the continuation reduction, at least 28 original moduli divisible by 128"
            in s,
            "partner flow",
        )
        need(
            "permitted scaled uncovered mass 163/100000" in s
            and s.count("positive integer lower pivots 8192") == 3,
            "capped matrix",
        )
        need(
            F(field(s, "Restricted total charge upper " + DEC)) < F(1043, 10**6),
            "new cap",
        )
        xs = []
        for i in range(9, 14):
            price = field(s, rf"Side sizes {i} {27 - i} [^\n]* upper " + DEC)
            need(F(price) < F(163, 200000), "small partner count")
            xs.append(str(i) + " & " + str(27 - i) + " & " + price + r"\\")
        vals = [
            field(s, v + DEC)
            for v in ("Deduction lower ", "required excess upper ", "Endpoint upper ")
        ]
        a, b, v = map(F, vals)
        need(v < 1 and 0 <= 1 + b - a - v <= F(2, 10**16), "new restricted comparison")
        checks.append(
            dict(
                PartnerCost=vals[0],
                PartnerGap=vals[1],
                PartnerEnd=vals[2],
                PartnerRows=28,
                PartnerData="\n".join(xs),
            )
        )
    need(checks[0] == checks[1], "partner calculations agree")
    return checks[0]


def color_replays(stem, mark, matrix=True, windows=False):
    """Check the four outputs, not just intermediate PASS markers."""
    result = []
    for alt in ("", "-alt"):
        stage = []
        for mode in ("", "-dense"):
            name = f"{stem}{alt}{mode}.log"
            s = (BASE / "logs" / name).read_text().strip()
            need(s.endswith(mark), "missing final mark " + name)
            need(s.count("positive integer lower pivots 16384,") == 3, "binary pivots")
            need(
                s.count("positive integer lower pivots 8339,") == int(matrix),
                "color pivots",
            )
            head = "Charged window comparison" if windows else "Charged comparison"
            gap, lower, endpoint, margin = (
                F(field(s, f + DEC))
                for f in (
                    head + " gap upper ",
                    "Final deduction lower ",
                    "Final endpoint upper ",
                    "Final separation lower ",
                )
            )
            need(
                0 < 1 - endpoint == margin
                and 0 <= 1 + gap - lower - endpoint <= F(2, 10**16),
                "charged endpoint " + name,
            )
            need(F(field(s, "Net ternary gain lower " + DEC)) > 0, "positive net")
            if not windows:
                first, amount = (12442, 378) if matrix else (12457, 102)
                need(f"First allowed with ternary test {first}" in s, "first modulus")
                key = "Additional column" if matrix else "Six further column"
                need(
                    F(field(s, key + " charges upper " + DEC)) < F(amount, 10**6),
                    "extra columns",
                )
                need(
                    F(field(s, "New total charge upper " + DEC)) < F(1, 6000),
                    "extension",
                )
            stage.append(s)
        for f in (
            "Final deduction lower ",
            "Final endpoint upper ",
            "Net ternary gain lower ",
        ):
            need(
                field(stage[0], f + DEC) == field(stage[1], f + DEC), "same conclusions"
            )
        result.append(stage[0])
    return result


def color_values():
    logs = color_replays(
        "joint12442", "PASS under the three-color matrix comparison, C90 <= 12441"
    )
    old = color_replays(
        "triadic12457",
        "PASS under the first ternary digit reduction, C90 <= 12456",
        matrix=False,
    )
    output = {
        "JointFirst": group(12442),
        "JointUpper": group(12441),
        "JointDirect": field(logs[0], "Final endpoint upper " + DEC),
        "JointAlt": field(logs[1], "Final endpoint upper " + DEC),
        "YieldDirect": field(logs[0], "Net ternary gain lower " + DEC),
        "PriceDirect": field(
            logs[0], "Ternary matrix lower conditional on pivots " + DEC
        ),
        "ProductDirect": field(old[0], "Final endpoint upper " + DEC),
        "ProductAlt": field(old[1], "Final endpoint upper " + DEC),
    }
    layers = [
        ("Edge total, lower", "边价格之和下界", "Ternary price lower "),
        ("Diagonal fee, upper", "对角费用上界", "diagonal upper "),
        ("Local fees, upper", "局部费用上界", "pair and triangle fee upper "),
        ("Vacancy fees, upper", "空缺费用上界", "Missing mass fee upper "),
        ("Balance fee, upper", "平衡费用上界", "ternary balance fee upper "),
        (
            "Matrix price, lower",
            "三色矩阵下界",
            "Ternary matrix lower conditional on pivots ",
        ),
        (
            "Transfers lost, upper",
            "退回标量上界",
            "Nominal transfers less protected transfers upper ",
        ),
        ("Hit correction, upper", "命中边补偿上界", "Fifth overlay replacement upper "),
        ("Net gain, lower", "净扣减下界", "Net ternary gain lower "),
    ]
    final = [
        (
            "New 21 columns, upper",
            "新增 21 列费用上界",
            "Additional column charges upper ",
        ),
        ("Excess charged, upper", "含补偿的缺口上界", "Charged comparison gap upper "),
        ("First cap, upper", "第一位误差上界", "first contrast cap upper "),
        ("Balance cost, upper", "二进制平衡费用上界", "balance charge upper "),
        ("Reserve cost, upper", "亏量调整上界", "Deficit adjustment upper "),
        ("Total deduction, lower", "总扣减下界", "Final deduction lower "),
        ("Endpoint, upper", "终值上界", "Final endpoint upper "),
        ("Margin, lower", "余量下界", "Final separation lower "),
    ]
    for i, prefix in enumerate(("", "Zh")):
        output[prefix + "PaletteData"] = table(logs, [(r[i], r[2]) for r in layers])
        output[prefix + "JointData"] = table(logs, [(r[i], r[2]) for r in final])
    return output


def window_values():
    logs = color_replays(
        "windows",
        "PASS under the window comparison, at least 616 LCM primes through 400000",
        windows=True,
    )

    def windows(s):
        found = re.findall(r"Omitted interval (\d+) (\d+) total upper " + DEC, s)
        return [(int(a), int(b), x) for a, b, x in found]

    first, second = map(windows, logs)
    need(len(first) == len(second) == 6, "window count")
    rows, amounts = [], []
    for i, ((a, b, x), (u, v, y)) in enumerate(zip(first, second)):
        need(a == u and b == v and 0 < max(F(x), F(y)) < F(4, 10000), "window cap")
        with redirect_stdout(StringIO()):
            n, q, bound = consequences(a)
        need(n == 611 + i and q <= b, "window projection")
        for log in logs:
            need(
                f"Through {b} different primes {n} above 100 {n - 25} above 600 {n - 109} last at least {q}"
                in log,
                "consequence of interval",
            )
        rows.append(
            f"{group(b)} & {n - 25} & {n} & {n - 109} & {q} & "
            + "$"
            + size(2 * bound)
            + r"$\\"
        )
        amounts.append(f"{a} & {group(b)} & {x} & {y}" + r"\\")
    need(a == 4523 and b == 400000, "longest window")
    data = [
        ("Net color gain, lower", "三色净收益下界", "Net ternary gain lower "),
        ("Excess, upper", "缺口上界", "Charged window comparison gap upper "),
        ("Total deduction, lower", "总扣减下界", "Final deduction lower "),
        ("Endpoint, upper", "终值上界", "Final endpoint upper "),
    ]
    return {
        "WindowBound": size(2 * bound),
        "WindowCount": n,
        "WindowAbove": n - 25,
        "WindowTable": "\n".join(rows),
        "WindowCharges": "\n".join(amounts),
        "WindowData": table(logs, [(r[0], r[2]) for r in data]),
        "ZhWindowData": table(logs, [(r[1], r[2]) for r in data]),
    }


def save(path, vals):
    path.write_text(
        "\n".join(
            r"\newcommand{" + chr(92) + key + "}{" + str(v) + "}"
            for key, v in vals.items()
        )
        + "\n"
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cutoff", type=int, required=True)
    p.add_argument("--last", type=int, required=True)
    p.add_argument("--out", type=Path, default=HERE / "values.tex")
    args = p.parse_args()
    from latest import generate
    from new_fields import report
    from profile_fields import results, two_intervals, active_numbers
    from recent import joint_results, counts, configurations

    save(
        args.out,
        main_values(args.cutoff)
        | rank_values(args.last)
        | height_values()
        | continuation_values()
        | partner_values()
        | color_values()
        | window_values()
        | generate()
        | report()
        | results()
        | two_intervals()
        | active_numbers()
        | joint_results()
        | counts()
        | configurations(),
    )
