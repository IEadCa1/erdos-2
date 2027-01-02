"""All-rate obstructions and the allowance for fully adaptive layers.

Default: build both graphs from the original coefficients and check them.
--archived: summarize the stored integer tables without re-creating them.
"""

from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
import gzip
import os
import subprocess
from math import isqrt
from io import StringIO

from supports import cases, write_inputs, UNIT
from observe import require

HERE = Path(__file__).resolve().parent
INPUT = HERE / "witness"
BASE = HERE / "obstruction" / "controls.cpp"


def show(x):
    a = F(x) * 10**16
    t = a.numerator // a.denominator
    q, r = divmod(abs(t), 10**16)
    return ("-" if t < 0 else "") + str(q) + "." + str(r).zfill(16)


def primes():
    sieve = bytearray(180001)
    for j in range(2, isqrt(180000) + 1):
        if not sieve[j]:
            sieve[j * j :: j] = b"\x01" * ((180000 - j * j) // j + 1)
    return [p for p in range(47, 180001) if not sieve[p]]


@dataclass(frozen=True)
class Lower:
    base: F
    losses: dict[int, F]

    def residual(self, special=(), tail=180000, worst=0):
        require(
            set(special) <= self.losses.keys() and tail >= 47 and worst >= 0,
            "selection",
        )
        free = set(special) | {p for p in self.losses if p >= tail}
        extra = sorted(
            (v for p, v in self.losses.items() if p not in free), reverse=True
        )[:worst]
        return self.base - sum(self.losses[p] for p in free) - sum(extra)

    def first_suffix(self, cost=F(), worst=0):
        """Smallest prime p such that releasing [p,180000] still works."""
        require(worst in (0, 1), "at most one extra layer in suffix search")
        prefix = []
        top = 0
        for v in self.losses.values():
            prefix.append(top)
            top = max(top, v)
        v = self.base - cost
        if v <= worst * top:
            return None
        ans = 180000
        for (p, x), b in zip(
            reversed(self.losses.items()), reversed(prefix), strict=True
        ):
            v -= x
            if v > worst * b:
                ans = p
        return ans


def parse(data, threshold):
    lines = StringIO(data)
    h, x = lines.readline().split()
    require(h == "base", "table header")
    total = individual = ref = int(x)
    savings = {}
    for p in primes():
        prime, idx, a, b, r = map(int, lines.readline().split())
        require(p == prime and 0 <= idx < 16384 and b <= a, "stage costs")
        savings[p] = F(a - b, UNIT)
        total += a
        individual += b
        ref += r
    h, *values = lines.readline().split()
    require(
        h == "total"
        and list(map(int, values)) == [total, individual, ref]
        and not lines.read().strip(),
        "summary line",
    )
    return Lower(F(total, UNIT) - threshold, savings)


def build(binary):
    subprocess.run(
        [
            os.environ.get("CXX", "g++"),
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-ftrapv",
            str(BASE),
            "-o",
            str(binary),
        ],
        check=True,
    )


def summarize(bounds, custom, tail, worst, width):
    def result(*args, **kw):
        return min(b.residual(*args, **kw) for b in bounds)

    baseline = result()
    print("Width in millionths", width, "residual lower", show(baseline))
    print("  With any one free prime", show(result(worst=1)))
    for prime in (20000, 50000, 100000):
        print("  From", prime, "all primes free", show(result(tail=prime)))
    for count in (0, 1):
        a = [b.first_suffix(worst=count) for b in bounds]
        print(
            "  First certified free suffix, additional arbitrary layers",
            count,
            "start",
            max(a) if all(a) else "not reached",
        )
    special = result(custom, tail, worst)
    print(
        "  Requested residual lower",
        show(special),
        "obstruction",
        ("YES" if special > 0 else "NO"),
    )
    return special


def archive(target, raw):
    with (
        target.open("xb") as f,
        gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
    ):
        z.write(raw.encode("ascii"))


def run(args):
    require(
        1 <= args.levels <= 13
        and len(set(args.width_ppm)) == len(args.width_ppm)
        and all(0 <= k <= 1000000 for k in args.width_ppm),
        "arguments",
    )
    require(not (args.archived and args.record), "one data source")
    if args.record:
        args.record.mkdir(exist_ok=True, parents=True)
    values = {w: [] for w in args.width_ppm}
    with TemporaryDirectory(prefix="c90-allrates-") as d:
        tmp = Path(d)
        exe = tmp / "controls"
        if not args.archived:
            build(exe)
        else:
            print(
                "Archived integers only. This skips the forward and dual calculations."
            )
        for i, (bias, lam, threshold, rows) in enumerate(cases(args.levels)):
            print("Case", i + 1, "bias", bias, "multiplier", lam, flush=True)
            root = tmp / str(i)
            root.mkdir()
            if not args.archived:
                write_inputs(root, rows)
                subprocess.run(
                    [str(exe), *map(str, args.width_ppm)], cwd=root, check=True
                )
            for w in args.width_ppm:
                name = f"control-{args.levels}-{w}-{i + 1}.gz"
                if args.archived:
                    with gzip.open(INPUT / name, "rt", encoding="ascii") as f:
                        raw = f.read()
                else:
                    raw = (root / f"bound-{w}.tsv").read_text(encoding="ascii")
                x = parse(raw, threshold)
                values[w].append(x)
                print(
                    "  Width",
                    w,
                    "price lower",
                    show(x.base + threshold),
                    "deducted residual lower",
                    show(x.base),
                    flush=True,
                )
                if args.record:
                    archive(args.record / name, raw)
    for w, checks in values.items():
        require(len(checks) == 2, "two separate bias cases")
        lo = summarize(checks, args.exception, args.tail, args.worst, w)
        if args.strict:
            require(lo > 0, "no positive lower endpoint for this selection")
    print(
        "PASS comparison arithmetic only. No lower bound on the minimum-modulus constant follows."
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--levels", type=int, default=13, help="number of marker digits")
    p.add_argument(
        "--width-ppm",
        type=int,
        nargs="+",
        default=[0, 10000],
        help="maximum relative rate spread per ordinary prime, in millionths",
    )
    p.add_argument(
        "--exception",
        type=int,
        nargs="*",
        default=[],
        help="specified free primes between 47 and 179999",
    )
    p.add_argument(
        "--worst", type=int, default=0, help="number of further arbitrary free primes"
    )
    p.add_argument(
        "--tail",
        type=int,
        default=180000,
        help="release this prime and all larger primes",
    )
    p.add_argument(
        "--strict",
        action="store_true",
        help="require a positive lower residual for the chosen set",
    )
    p.add_argument(
        "--record", type=Path, help="write compressed tables into this folder"
    )
    p.add_argument("--archived", action="store_true", help="read archived tables only")
    run(p.parse_args())
