"""Check the arithmetic of archived receipts, separately from a full replay."""

from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
import json
import re
from common import check, text

HERE = Path(__file__).resolve().parent
LOG = HERE / "logs"
R = 10**16
S = 1 << 60


def one(pattern, s):
    values = re.findall(pattern, s, flags=re.MULTILINE)
    check(len(values) == 1, "unique match: " + pattern)
    return values[0]


def log(file):
    s = (LOG / file).read_text()
    check(
        "Traceback (most recent call last)" not in s and len(s) > 20,
        "complete receipt " + file,
    )
    return s


def prices():
    manifest = (HERE / "prices.sha256").read_text().splitlines()
    expected = {
        i.name
        for i in (HERE / "prices").iterdir()
        if i.is_file() and i.name.endswith(("gz", "hgz"))
    }
    check(
        expected
        == {
            "direct.gz",
            "alternate.gz",
            "coupled-right.gz",
            "coupled-right.hgz",
            "coupled-marks.gz",
        },
        "price files",
    )
    for line in manifest:
        h, name = line.split("  ")
        check(
            name in expected
            and sha256((HERE / "prices" / name).read_bytes()).hexdigest() == h,
            "price digest " + name,
        )
        expected.remove(name)
    check(not expected, "price manifest complete")


def pivots(s, sizes):
    rows = re.findall(r"positive integer lower pivots (\d+), smallest (\d+),", s)
    check(
        [int(i) for i, x in rows] == sizes and all(int(x) > 0 for i, x in rows),
        "pivot census",
    )
    return [int(x) for _, x in rows]


def endpoint(name, kind):
    s = log(name)
    top = one(r"^Final endpoint upper (\d+\.\d+)$", s)
    if kind == 12370:
        g, p = one(r"^Charged gap upper (\S+) deduction lower (\S+)$", s)
        original, benefit = one(
            r"^Original endpoint upper (\S+) uniform extra deduction lower (\S+)$", s
        )
        check(
            F(benefit) == F(3) * F(".00426407") * F(".145") * F(".00154"),
            "adaptive improvement",
        )
        check(F(original) - F(top) == F(benefit), "branch total")
        check("candidate C90 <= 12369" in s and F(top) < 1, "strict frontier")
        check(F(top) + F(one(r"^Final separation lower (\S+)$", s)) == 1, "separation")
    else:
        g = one(r"^Mixed excess upper (\S+)$", s)
        p = one(r"^Combined deduction lower (\S+)$", s)
        check(
            "PASS integer transfer at K=10001" in s
            and "Strictly below one NO" in s
            and F(top) > 1,
            "open target",
        )
        check(F(top) - 1 == F(one(r"^Remaining excess upper (\S+)$", s)), "excess")
    check(0 <= 1 + F(g) - F(p) - F(top) <= F(1, R), "endpoint rounding")
    orders = [16163 if kind == 12370 else 15330, 16384, 18433, 16384, 16384, 18433]
    pivots(s, orders)
    return dict(
        endpoint_upper=top, gap_upper=g, deduction_lower=p, orders=orders, log=name
    )


def counts(name, step, precise):
    s = log(name)
    check("PASS" in s, "count status")
    pivots(s, [8192] * 3)
    if step == 4:
        prices = {}
        for scope, j, k, x, n in re.findall(
            r"^(Original|Extended) range minimum degree (\d+) four times exponent (\d+) numerator (\d+) required (\d+)$",
            s,
            re.MULTILINE,
        ):
            prices[int(scope == "Extended"), int(j), int(k)] = int(x), int(n)
        chosen = [
            tuple(map(int, row))
            for row in re.findall(
                r"^Chosen (\d+) (\d+) (\d+) count (\d+)$", s, re.MULTILINE
            )
        ]
        records = re.findall(
            r"^(?:Original|Extended) range at (\d+) endpoint upper (\S+)$",
            s,
            re.MULTILINE,
        )
        check(len(prices) == 20, "quarter power rows")
    else:
        prices = {}
        for scope, j, k, x, n in re.findall(
            r"^Test (\d+) (\d+) (\d+) numerator (\d+) rows (\d+)$", s, re.MULTILINE
        ):
            prices[int(scope), int(j), int(k)] = int(x), int(n)
        chosen = []
        for scope, j, k, x, y, n in re.findall(
            r"^Chosen (\d+) (\d+) (\d+) ordinary (\d+) marked (\d+) count (\d+)$",
            s,
            re.MULTILINE,
        ):
            key = int(scope), int(j), int(k)
            check(prices[key] == (int(x) + int(y), int(n)), "split numerator")
            chosen.append((*key, int(n)))
        records = re.findall(r"^At (\d+) endpoint upper (\S+)$", s, re.MULTILINE)
        lines = log("count-step" + str(step) + ".txt").splitlines()
        check("\n".join(lines[:2]) in s, "source census")
        raw = {}
        for line in lines[2:]:
            scope, k, j, u, v, x = map(int, line.split())
            check(
                min(u, v) >= 0 and u + v + raw.get((scope, j + 1, k), 0) == x,
                "cumulative score",
            )
            raw[scope, j, k] = x
        check(
            len(prices) == (12 if step == 8 else 8)
            and len(raw) * 2 == 17 * len(prices),
            "fine price rows",
        )
        check(
            all(raw[key] == x for key, (x, n) in prices.items()),
            "transcribed numerator",
        )
    check(len(chosen) == 4 and len(records) == 2, "count cases")
    lo, hi = precise
    for key, (x, n) in prices.items():
        k = key[2]
        a, b = F(x, S) - hi, F(x, S) - lo
        check(
            a > 0
            and (n - 1) ** step < a**step * (1 << k)
            and b**step * (1 << k) <= n**step,
            "directed count ceiling",
        )
    out = {}
    for scope, j, k, n in chosen:
        value, n0 = prices[scope, j, k]
        check(
            n0
            == n
            == max(
                v for (g, d, m), (score, v) in prices.items() if (g, d) == (scope, j)
            ),
            "maximum",
        )
        item = dict(minimum_rows=n, numerator=str(value), k=k, denominator=step)
        if j == 3:
            limit, at = records[scope]
            z = int(limit)
            check(z < n and F(at) < 1, "rounded milestone")
            x = F(value, S) - hi + F(at) - 1
            check(x > 0 and x**step * (1 << k) >= z**step, "outward row endpoint")
            item.update(row_limit=z, endpoint_upper=at)
        out[("full" if scope else "short") + "_" + str(j)] = item
    return out


def read():
    prices()
    for a, b in (
        ("new-direct.log", "12370-offline.log"),
        ("repriced-alt.log", "10001-recorded.log"),
        ("fine.log", "fine-check.log"),
    ):
        check(log(a) == log(b), "independent replay " + a)
    check(
        log("rounding-replay.log").endswith(log("rounded-B.log")),
        "whole-label transcript",
    )
    result = {
        "problem": "Erdos 2 / C90",
        "base": "64947a42ae31d60a906257fa3a0606590f4f009f",
        "candidate_upper": 12369,
        "independent_mathematical_review": False,
        "K12370": {},
        "K10001": {},
        "intermediate_K10001": {},
    }
    for route in ("direct", "alt"):
        a = endpoint("new-" + route + ".log", 12370)
        b = endpoint("repriced-" + route + ".log", 10001)
        c = endpoint("transfer-" + route + ".log", 10001)
        check(F(b["endpoint_upper"]) < F(c["endpoint_upper"]), "improvement")
        pivots(log(f"12370-{route}-dense.log"), a["orders"])
        pivots(log(f"10001-{route}-upper-dense.log"), [18433])
        for prefix, l in (("12370-" + route, 6), ("10001-" + route + "-upper", 1)):
            check(
                len(
                    re.findall(
                        r"^[0-9a-f]{64}  [a-zA-Z0-9./-]+$",
                        log(prefix + ".sha256"),
                        re.MULTILINE,
                    )
                )
                == l,
                "matrix hash count",
            )
        key = "alternate" if route == "alt" else route
        result["K12370"][key] = a
        result["K10001"][key] = b
        result["intermediate_K10001"][key] = c
    result["K10001"]["excess_upper"] = text(
        min(F(z["endpoint_upper"]) for z in result["K10001"].values()) - 1, True
    )
    check(
        log("count.log") == log("count-second.log"), "single-worker and parallel logs"
    )
    precise = tuple(map(F, one(r"^Gap enclosure (\S+) (\S+)$", log("gap-precise.log"))))
    check(
        0 < precise[0] <= precise[1] <= F(".0706467203970575")
        and precise[1] - precise[0] <= F(1, 10**40),
        "gap accuracy",
    )
    result["count_inputs"] = {
        "weight_scale": str(S),
        "gap_lower": text(precise[0], False, 40),
        "gap_upper": text(precise[1], True, 40),
        "census_sha256": one(
            r"^Census input SHA256 ([0-9a-f]{64})$", log("gap-precise.log")
        ),
        "smooth_prime_cutoff": 31,
        "smooth_limit": 10**13,
        "short_prime_limit": 749993,
        "full_prime_limit": 1499977,
        "rough_prime_minimum": 37,
        "max_rough_degree": 19,
        "rough_pattern": "squarefree or one nonlargest prime squared",
    }
    result["conditional_counts"] = {}
    for step, path in [(4, "count.log"), (8, "fine.log"), (16, "fine16.log")]:
        result["conditional_counts"][str(step)] = counts(path, step, precise)
    minima = one(
        r"^Balanced contact minima for k=2..8 (.*)$", log("collision.log")
    ).split()
    check(
        minima == ["0", "1/16", "1/4", "13/24", "7/8", "21/16", "11/6"],
        "balanced score",
    )
    result["contact_minima"] = {str(k): z for k, z in enumerate(minima, 2)}
    result["old_even_deficit_lower"] = {
        str(k): one(
            r"^Minimum .* forced even deficit lower (\S+)$", log(f"depth{k}.log")
        )
        for k in (10001, 12370)
    }
    joint = log("joint-atoms.log")
    x, y = one(r"^Separate prefix relaxation minimum (\S+) (\S+)$", joint)
    z, w = one(r"^With only the shared mod 12 change (\S+) (\S+)$", joint)
    check(F(x) <= F(y) < F(6, 89) < F(z) <= F(w), "joint gap")
    result["conditional_marker_test"] = {
        "depth": 7,
        "dyadic_ceiling": "341/64 except exact v2=2",
        "separate": [x, y],
        "joint": [z, w],
        "preliminary_limit": "6/89",
    }
    result["whole_label_fixed_ledger_lower"] = one(
        r"^Relaxed endpoint lower with one label per old modulus (\S+)$",
        log("rounded-B.log"),
    )

    check(
        "PASS shared-pair inequality and sharp slope 15/11" in log("balanced.log"),
        "four-law cut",
    )
    result["shared_pair"] = {
        "intercept": "5/24",
        "slope": "15/11",
        "assignment_checks": 21678336,
        "triple_gap": "1/72",
        "five_law_checks": 75287520,
    }
    result["scope"] = (
        "Count bounds require distinct original rows. The unrestricted target K=10001 remains open in this method."
    )
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--json", action="store_true", help="print the computed summary")
    opt = p.parse_args()
    r = read()
    if opt.json:
        print(json.dumps(r, ensure_ascii=False, indent=2))
    else:
        check(
            r == json.loads((HERE / "results.json").read_text()),
            "machine-readable summary",
        )
        print(
            "PASS archived arithmetic, dimensions, integer price hashes and count ceilings"
        )
        print("The full matrix and prime computations have separate replay commands.")
