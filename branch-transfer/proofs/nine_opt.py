"""Exact minimum in the symmetric modulus-nine problem of NINE.md.

The finite search uses C++17. Every claimed positive completion is then
checked by direct summation on actual integer tuples with Python.
"""

from argparse import ArgumentParser
from math import lcm
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
import json, os
from nine import (
    DATA,
    EDGES,
    complete_check,
    coefficients,
    kind,
    evaluate,
    ensure,
    samples,
)


def survivors():
    with TemporaryDirectory(prefix="c90-nine-") as tmp:
        prog = Path(tmp) / "count"
        source = Path(__file__).resolve().with_name("nine_count.cpp")
        check_output(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-ftrapv",
                str(source),
                "-o",
                str(prog),
            ],
            cwd=tmp,
        )
        vals = check_output(
            [str(prog), str(DATA.with_name("nine-prices.txt"))], cwd=tmp, text=True
        )
    print(vals, end="")
    ensure("Exhausted all eight denominators" in vals)
    return sorted(
        tuple(map(int, s.split()[1:]))
        for s in vals.splitlines()
        if s.startswith("Table ")
    )


def verify_table(q, selected=None):
    D, *v = q["table"]
    ensure(D == 8 and len(v) == 14 and all(type(x) is int and 0 <= x <= 8 for x in v))
    obs = [v[j + kind(i, l)] for j in (0, 7) for i, l in EDGES]
    ensure(evaluate(obs, D) < 0)
    tests = 0
    for mode in ["signed", "agreement"]:
        for d in (1, 2):
            for ix, (i, j) in enumerate(EDGES):
                if selected and (mode, d, i, j) != selected:
                    continue
                signal = d if d == 2 or mode == "signed" else 0
                law = samples(q["laws"], signal, i, j)
                den = lcm(*(z.denominator for z in law.values()))
                rows = sorted((int(z * den), w) for w, z in law.items())
                ensure(min(n for n, w in rows) > 0 and sum(n for n, w in rows) == den)
                values = [
                    sum(n for n, w in rows if (w[x] - w[y]) % m == 0)
                    for m in (3, 9)
                    for x, y in EDGES
                ]
                ensure(evaluate(values, den) >= 0)
                delta = [D * x - den * y for x, y in zip(values, obs)]
                if mode == "signed":
                    delta = [3 * x for x in delta[:28]] + [
                        3 * y - x for x, y in zip(delta[:28], delta[28:])
                    ]
                ensure([i for i, v in enumerate(delta) if v] == [28 * (d - 1) + ix])
                if selected:
                    return {
                        "table": q["table"],
                        "omission": selected,
                        "denominator": den,
                        "samples": rows,
                    }
                tests += 1
    ensure(tests == 112)
    return tests


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--table", type=int, choices=range(1, 5), default=1)
    ap.add_argument("--omit", nargs=4, metavar=("KIND", "LEVEL", "I", "J"))
    args = ap.parse_args()
    supplied = json.loads(DATA.with_name("nine-short.json").read_text(encoding="ascii"))
    if args.omit:
        req = (args.omit[0], *map(int, args.omit[1:]))
        print(json.dumps(verify_table(supplied[args.table - 1], req)))
    else:
        ensure(complete_check() == 104247)
        weights = coefficients()
        ensure(all((3 * x + y) * y < 0 for x, y in zip(weights, weights[28:])))
        partial = survivors()
        ensure(
            len(partial) == 4
            and len(set(partial)) == 4
            and partial == sorted(tuple(case["table"]) for case in supplied)
        )
        total = sum(verify_table(q) for q in supplied)
        ensure(total == 448)
        print(
            "PASS denominator eight, four symmetric tables and all 448 single omissions"
        )
