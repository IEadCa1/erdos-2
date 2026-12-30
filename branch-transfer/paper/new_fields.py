"""Verify the auxiliary results against the final transcripts."""

import re
from fractions import Fraction as F
from latest import load, need, value, DEC


def wide(n):
    return f"{n:,}".replace(",", r"\,")


def counts():
    raw = load("repeated-count")
    common = load("old-packets")
    fee = value(common, "Binary payment lower ")
    need(fee == value(raw, "Binary payment lower "), "old packet values")
    gap = F(value(raw, "Recomputed gap upper "))
    records = re.findall(
        r"Test (parts|rows) degree (\d) full price lower "
        + DEC
        + r"\nSmooth roots, stages, last prime and suffix classes [^\n]+\nNet gain units (\d+) lower "
        + DEC
        + r"\nRequired (?:rows|parts) at degree \d at least (\d+)",
        raw,
    )
    need(len(records) == 4, "four marked counts")
    fields = {"PacketLower": fee}
    table = []
    for name, j, price, units, extra, num in records:
        bit = 49 if name == "rows" else 38
        need(
            F(extra) <= F(int(units), 1 << 60) < F(extra) + F(1, 10**16),
            "outward saving",
        )
        x = (F(price) + F(extra) + F(fee) - gap) * (1 << bit)
        need(0 <= int(num) - x < F(6, 5), "integer conversion")
        fields[
            ("NewRows" if name == "rows" else "NewParts")
            + ("Three" if j == "3" else "Four")
        ] = wide(int(num))
        table.append((name, j, extra, num))
    need(len(fields) == 5, "all ranges")
    fields["SevenEndpoint"] = value(raw, "Endpoint upper at seven trillion ")
    need(
        F(fields["SevenEndpoint"]) < 1
        and fields["NewRowsThree"] == wide(7042787151964)
        and fields["NewRowsFour"] == wide(5350637378454)
        and fields["NewPartsThree"] == wide(3487086881)
        and fields["NewPartsFour"] == wide(3186353316),
        "conditional conclusions",
    )
    for prefix, titles in (
        ("", {"parts": "Rough parts", "rows": "Moduli"}),
        ("Zh", {"parts": "不同剩余部分", "rows": "原始行"}),
    ):
        fields[prefix + "MainCounts"] = "\n".join(
            f"{titles[name]} & {j} & {extra} & " + "$" + wide(int(num)) + "$" + r"\\"
            for name, j, extra, num in table
        )
    return fields


def reciprocal():
    fields = {}
    for name, stem in (("One", "repeated-density"), ("Two", "density-refined")):
        s = load(stem)
        p = F(value(s, "Binary payment lower "))
        r = F(value(s, "Old reciprocal credit lower "))
        gap = F(value(s, "Scalar gap upper "))
        hit = re.search(r"totals (\d+) (\d+) (\d+)", s)
        gain = re.search(r"saving (\d+) (\d+)", s)
        need(hit and gain and int(hit[3]) == int(gain[2]) == 1 << 60, "offer scaling")
        for j, which in ((1, "Restricted"), (2, "Total")):
            number = value(s, which + " reciprocal sum lower ")
            bound = (
                F(int(hit[j]) + int(gain[1]), 1 << 60) + p + (r if j == 2 else 0) - gap
            ) / F(33, 500)
            need(
                0 <= F(number) - bound + F(1, 10**16) < F(6, 10**15), "reciprocal check"
            )
            fields[name + which] = number
        fields[name + "Savings"] = value(s, "Net joint improvement lower ")
    need(
        F(fields["TwoTotal"]) > F(30188, 10000)
        and F(fields["TwoRestricted"]) > F(27026, 10000),
        "sums",
    )
    return fields


def incidence():
    raw = load("shared-incidence")
    counts = {}
    shared = []
    for p, count, t, u in re.findall(
        r"Shared price prime (\d+) rows required (\d+) transfers \d+ upper "
        + DEC
        + r" target "
        + DEC,
        raw,
    ):
        need(F(t) < F(u), "shared transfer")
        counts[int(p)] = int(count)
        shared.append(f"{p} & {u[:8]} & {count} & {t}" + r"\\")
    need(len(counts) == 10, "ten primes")
    result = {"SharedRows": "\n".join(shared)}
    prices = []
    for mode in ("", "-alt"):
        old = load("omitted-extension" + mode)
        need(
            F(value(old, "Old aggregate lower "))
            > F(value(old, "new aggregate upper ")),
            "omission",
        )
        selected = counts.copy()
        for p, num in re.findall(r"Multiple (\d+) rows (\d+)", load("chains" + mode)):
            selected[int(p)] = int(num)
        for suf in ("", "-dense"):
            branches = load("even-branches" + mode + suf)
            for p, num in re.findall(r"Original multiple (\d+) rows (\d+)", branches):
                if int(p) != 74:
                    selected[int(p)] = int(num)
            raw = load("even-digits" + mode + suf)
            need(
                raw.count("positive integer lower pivots") == 6,
                "two groups of three forms",
            )
            rows = re.findall(
                r"Final deduction lower [0-9.]+ allowance [0-9.]+ separation lower "
                + DEC,
                raw,
            )
            need(len(rows) == 2 and min(map(F, rows)) > 0, "two positive margins")
            if not suf:
                prices.append(rows)
            else:
                need(rows == prices[-1], "same dense sums")
            for p, num in re.findall(r"Multiple (\d+) count (\d+)", raw):
                selected[int(p)] = int(num)
            need(
                selected[70] >= 379
                and selected[74] >= 250
                and min(selected[p] for p in range(39, 79)) == 250,
                "uniform 250",
            )
            for d in range(2, 39):
                j = 39 + (-39) % d
                need(
                    j <= 76 and j % d == 0 and selected[j] >= 250,
                    "lift to smaller indices",
                )
    result["EvenPriceRows"] = "\n".join(
        f"{label} & {x} & {y} & {amount}" + r"\\"
        for label, x, y, amount in zip((70, 74), prices[0], prices[1], (379, 250))
    )
    return result


def report():
    return counts() | reciprocal() | incidence()


if __name__ == "__main__":
    info = report()
    print("Validated fields", len(info))
    print(info["NewRowsThree"], info["TwoTotal"], info["TwoRestricted"])
