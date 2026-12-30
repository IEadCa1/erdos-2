"""Exclude an initial segment of prime factors when every modulus exceeds 10000.

The last prime is a finite horizon. A cover using only those primes would
have no tail. See COMPRESSION.md for the projection to arbitrary systems.
"""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, UPSTREAM, S, F, build, prod, require, fmt
from alphabet import primes, consequences
from initial import Initial
from extended import change
from haar import forms, pivots, read, build_checker
import tilted

LAST = 4493
K = 10001
PROFILES = {4493: (43, "all-odd")}


def table(tmp, alternate, last, block, rates_path):
    small = list(block.primes)
    size = block.size
    ps = primes(last)
    n = len(small)
    require(3900 <= last <= 7000 and ps[:n] == small and ps[-1] == last, "finite prime list")
    first = ps[n]
    stages = len(ps) - n
    rates = list(map(int, rates_path.read_text(encoding="ascii").split()))
    require(
        len(rates) == stages
        and all(0 < a <= 700000 for a in rates)
        and max(a * (p - 1) for a, p in zip(rates, ps[n:])) < 196608 * 10**6,
        "finite rates",
    )
    # Bound the direct exclusion allowance by integrating x^-2+x^-4.
    require(F(10, 3) * K * (F(1, 36) + F(1, 3 * 36**3)) < 1024, "linear offset")
    (tmp / "deltas.txt").write_text(" ".join(map(str, rates)), encoding="ascii")
    if alternate:
        require(
            tilted.all_primes(last + 1) == ps and tilted.old_block(K, small) == block.law(K),
            "alternate initial law",
        )
        (tmp / "density.txt").write_text(str(int(S * prod(F(p - 1, p) for p in small[1:]))))
        core = change(
            (UPSTREAM / "discount.cpp").read_text(),
            [
                ("R=239999", f"R={last}", 1),
                ("P.size()==21210", f"P.size()=={stages}", 1),
                ("v<500000", "v<=700000", 1),
                ("p<37", f"p<{first}", 1),
            ],
        )
        interface = change(
            (HERE / "alternate.cpp").read_text(),
            [("[1024]", f"[{size}]", 2), ("j<11", f"j<{n}", 1), ("i<1024", f"i<{size}", 1)],
        )
        source = change(interface, [('#include "../../dyadic/proofs/discount.cpp"', core, 1)])
    else:
        source = change(
            (UPSTREAM / "tower.cpp").read_text(),
            [
                ("BOUND=239999", f"BOUND={last}", 1),
                ("listp.size()==21210", f"listp.size()=={stages}", 1),
                ("2*a<W", "10*a<=7*W", 1),
                ("if(i>=37)", f"if(i>={first})", 1),
                ("[E+1][1024]", f"[E+1][{size}]", 2),
                ("p<=31)density", f"p<={block.last})density", 1),
                ("odd(10,1,1", f"odd({n - 1},1,1", 1),
                ("int m=0;m<1024", f"int m=0;m<{size}", 1),
            ],
        )
    src = tmp / "rank.cpp"
    src.write_text(source)

    def layer(upper):
        if alternate:
            flags = ["-Wno-return-type"] + (["-DUPPER_PRICE"] if upper else [])
        else:
            flags = [] if upper else ["-DLOWER"]
        prog = build(tmp, "top" if upper else "bottom", src, flags)
        head, *rows = [
            list(map(int, line.split()))
            for line in check_output([str(prog), str(K)], cwd=tmp, text=True).splitlines()
        ]
        if alternate:
            require(head.pop() > 0, "alternate states")
        return head, rows

    print(
        "Rank horizon",
        last,
        "cutoff",
        K,
        "discount" if alternate else "direct",
        "small primes",
        n,
        "later primes",
        stages,
        flush=True,
    )
    with ThreadPoolExecutor(2) as jobs:
        a = jobs.submit(layer, True)
        b = jobs.submit(layer, False)
        return block.tables(K, a.result(), b.result(), F(0))


def main(tmp, args):
    last = args.last
    lastold, rule = PROFILES.get(last, (41, "mixed"))
    lastold = args.old_prime or lastold
    rule = args.transport or rule
    selection = (args.support_map or HERE / f"support{lastold}.txt") if lastold >= 41 else None
    block = Initial(lastold, selection)
    cert = read(args.certificate or HERE / f"rank{last}.txt.gz", block)
    require(cert[0] == K, "threshold")
    data = table(tmp, args.alternate, last, block, args.rates or HERE / f"rank{last}.txt")
    lower, gap = forms(
        tmp,
        data,
        cert,
        compatible=args.alternate,
        transport=rule,
        block=block,
        equilibrate=(args.equilibrate or last == 4493) and not args.dense,
    )
    depth = cert[1]
    del cert
    pivots(tmp, build_checker(tmp, block, args.dense), depth, block)
    print("Deduction lower", fmt(lower, False))
    print("Endpoint upper", fmt(1 + gap - lower))
    print("Separation lower", fmt(lower - gap, False))
    require(lower > gap, "finite rank exclusion")
    print("PASS under the analytic reduction, largest prime must exceed", last)
    consequences(last)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    ap.add_argument("--equilibrate", action="store_true")
    ap.add_argument("--dense", action="store_true")
    ap.add_argument("--last", type=int, default=LAST)
    ap.add_argument("--old-prime", type=int, choices=(31, 37, 41, 43, 47))
    ap.add_argument("--certificate", type=Path)
    ap.add_argument("--rates", type=Path)
    ap.add_argument("--support-map", type=Path)
    ap.add_argument(
        "--transport",
        choices=(
            "mixed",
            "balanced",
            "five",
            "five-edges",
            "seven",
            "seven-deep",
            "allocated",
            "all-odd",
        ),
    )
    args = ap.parse_args()
    with TemporaryDirectory(prefix="c90-rank-") as wd:
        main(Path(wd), args)
