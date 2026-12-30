"""Extract the four-way threshold checks and the expanded count."""

import re
from fractions import Fraction as F

from latest import format_rows, load, need, value
from profile_fields import BASE_ROWS, TRIT

PRICES = [
    ("Weighted", "weighted", 12389),
    ("Stair", "weighted", 12385),
    ("Renewed", "full", 12384),
    ("FirstPower", "first", 12377),
    ("Deficit", "variation", 12376),
]


def joint_results(*, preview=False):
    fields = {}
    for title, kind, k in PRICES:
        name = kind + str(k)
        reports = []
        for alt in ("", "-alt"):
            pair = []
            for algo in ("-panel",) if preview else ("-panel", "-dense"):
                ref = name + alt + algo
                log = load(ref)
                need(log.splitlines()[-1].endswith("C90 <= " + str(k - 1)), ref)
                need(f"Cutoff {k} small primes 14 extended stages 114141" in log, ref)
                need(
                    [
                        int(x)
                        for x in re.findall(
                            r"positive integer lower pivots (\d+),", log
                        )
                    ]
                    == [15330, 16384, 18433, 16384, 16384, 18433],
                    ref + " six forms",
                )
                need(
                    "form " + ("discount" if alt else "direct") in log,
                    "table direction",
                )
                need(
                    "Sieve prime count 98222287" in log
                    and "Horizon and remainder upper" in log,
                    ref + " prime tail",
                )
                need(
                    log.count("Paid marked signs ")
                    == log.count("Pressure contacts ")
                    == 2,
                    "separate interval payments",
                )
                need(
                    "Combined coefficients through prime 43 upper 1.0000000000000000"
                    in log,
                    "common charge",
                )
                if kind in ("full", "first", "variation"):
                    upper = F(value(log, "Third power coefficient upper "))
                    need(0 < upper <= F(5, 10**9), ref + " cubic moment")
                    need(
                        "Later capacities checked 10373" in log
                        and "Inherited links 57116 maximum three 1137" in log,
                        "full inheritance",
                    )
                    spill = F(value(log, "Excess fee upper "))
                    if k == 12384:
                        need(
                            "possible excesses 0" in log and spill == 0,
                            "capacity slack",
                        )
                    else:
                        need(
                            "possible excesses 88" in log and 0 < spill < F(57, 10**9),
                            "charge for possibly clipped vertices",
                        )
                    if k == 12376:
                        before = F(value(log, "quadratic reserve cost upper "))
                        after = F(value(log, "Variation and reserve joint loss upper "))
                        need(
                            0 < after < before and before - after > F(43, 10**7),
                            "reserve improvement",
                        )
                        need("Sibling inequalities 571856 " in log, "sibling count")
                    need(
                        log.count("Separate parity charges ") == 2
                        and "Common portion of interval fees" in log,
                        ref + " parity price variation",
                    )
                g = F(value(log, BASE_ROWS[0][2]))
                p = F(value(log, BASE_ROWS[1][2]))
                e = F(value(log, "Final endpoint upper "))
                need(
                    0 < 1 - e == F(value(log, "Final separation lower "))
                    and 0 <= 1 + g - p - e <= F(2, 10**16),
                    ref + " final comparison",
                )
                pair.append((g, p, e, log))
            need(pair[0][:3] == pair[-1][:3], name + " interval and dense agreement")
            reports.append(pair[0][-1])
        listed = [
            (
                "Eight types, lower",
                "八类价格下界",
                "Inherited color price before pivots lower ",
            ),
            TRIT,
            ("Further primes, lower", "后续素数下界", "Further odd total "),
            *(
                [
                    (
                        "Joint loss, upper",
                        "联合损失上界",
                        "Variation and reserve joint loss upper ",
                    )
                ]
                if k == 12376
                else []
            ),
            *BASE_ROWS,
        ]
        for i, key in enumerate(("", "Zh")):
            fields[key + title + "Data"] = format_rows(listed, reports, i)
        fields[title + "First"] = f"{k:,}".replace(",", r"\,")
        fields[title + "Upper"] = f"{k - 1:,}".replace(",", r"\,")
        fields[title + "Direct"] = value(reports[0], "Final endpoint upper ")
        fields[title + "Alt"] = value(reports[1], "Final endpoint upper ")
    for t in ("First", "Upper", "Direct", "Alt"):
        fields["Result" + t] = fields[PRICES[-1][0] + t]
    return fields


def counts(*, preview=False):
    cases = load("one-square")
    if not preview:
        need(cases == load("one-square-clang"), "second compiler for the new count")
    need(
        re.findall(r"positive integer lower pivots (\d+),", cases) == ["8192"] * 3,
        "three actual forms",
    )
    need(
        "Cutoff 10001 small primes 11" in cases
        and "Smooth roots 4326835 divisor counts 809" in cases
        and "Layers 60227 end 749993 bands 1126" in cases,
        "range and cutoff",
    )
    fields = {
        "SquareBalance": value(
            cases, "Active weighted gap lower -[0-9.]+ upper before credits "
        ),
        "SquareEndpoint": value(cases, "Endpoint at twenty trillion upper "),
    }
    total = 0
    channel = [0, 0]
    income = {}
    allrows = re.findall(
        r"Degree (\d+) squarefree (\d+) one square (\d+) total through degree (\d+)",
        cases,
    )
    need(len(allrows) == 17, "expected 17 degrees")
    for d, (r, x, y, z) in zip(range(19, 2, -1), allrows, strict=True):
        channel[0] += int(x)
        channel[1] += int(y)
        total += int(x) + int(y)
        need(
            int(r) == d and total == int(z) and total == sum(channel), "row aggregation"
        )
        income[d] = tuple(channel)
    for key, d in [("Three", 3), ("Four", 4)]:
        s = re.search(
            rf"Net saving for degree {d} integer (\d+) lower ([0-9.]+)", cases
        )
        r = re.search(rf"Actual count from degree {d} through 19 at least (\d+)", cases)
        need(s and r, "new integer test")
        av, bv = income[d]
        pc = F(int(s[1]), 1 << 60)
        need(F(s[2]) <= pc < F(s[2]) + F(1, 10**16), "saving direction")
        num = int(r[1])
        witness = (pc + F(av + bv, 1 << 60) - F(fields["SquareBalance"])) * (1 << 51)
        # The printed upper allowance was rounded toward +infinity.
        need(
            num - 1 < witness <= num and 0 < pc < 1, "integer count using printed data"
        )
        fields["SquareOrdinary" + key] = str(av)
        fields["SquareRepeat" + key] = str(bv)
        fields["SquareGain" + key] = s[1]
        fields["SquareCount" + key] = f"{num:,}".replace(",", r"\,")
    need(
        F(fields["SquareEndpoint"]) < 1 and "21481338489117" in cases, "twenty trillion"
    )
    return fields


def configurations():
    """Check the counts and endpoints used in A22–A24."""
    records = {}
    for key in (
        "joint-count",
        "joint-groups",
        "divisor-packets",
        "terminal-shapes",
        "shared-products",
        "residue-products",
        "full-rows",
    ):
        base = load(key)
        need(base == load(key + "-clang"), key + " second compiler")
        records[key] = base
    c = records["joint-count"]
    d = records["full-rows"]
    gap = 81450123175714708
    S = 1 << 60
    need("integer ceiling " + str(gap) in d, "allowance ceiling")
    need(
        re.findall(r"positive integer lower pivots (\d+),", c) == ["8192"] * 3,
        "active forms",
    )
    m = re.search(
        r"Extended range minimum degree 3 four times exponent 210 numerator (\d+) required (\d+)",
        c,
    )
    need(m, "joint-count lower bound")
    total, count = map(int, m.groups())
    need(
        (count - 1) ** 4 * S**4 < (total - gap) ** 4 * 2**210 <= count**4 * S**4
        and total > gap,
        "fourth powers",
    )
    need(
        "total by channel 83948500231755346 5218499404666429" in c
        and 83948500231755346 + 5218499404666429 == total,
        "rough channels",
    )
    need(count == 42630122460507, "size")
    need(
        "Degree 3 square 1 rows 8 columns 157145188 strict units "
        in records["shared-products"],
        "common factors",
    )
    need(
        "Uniform modulus 4 rows 4 columns 1120 strict units "
        in records["residue-products"],
        "common low bits",
    )
    need(
        "Divisor 1 lower 2 copies 10200000 families 1 " in d
        and "Divisor 1 lower 2 copies 1000000 families 16 " in d,
        "common residue modulo d",
    )
    need(
        "members 56992134 pairs 118544216109325" in load("family-totals"),
        "family counts",
    )
    end = value(c, "Extended range at 42000000000000 endpoint upper ")
    need(
        F(end) < 1
        and (F(end) - 1 + F(total - gap, S)) ** 4 * 2**210 >= 42000000000000**4
        and F(end) > 1 - F(total - gap, S),
        "endpoint at 42 trillion",
    )
    return {
        "JointRowCount": f"{count:,}".replace(",", r"\,"),
        "JointRowEndpoint": end,
        "JointRowGross": str(total),
        "JointRowLimit": str(gap),
    }
