"""Price one earlier squared hit in the two marked reciprocal-sum tests.

The scalar integral and the first offer ledger are recomputed. The
receipts at the earlier primes are replaced by a single stronger proof.
See POWER_DENSITY.md and OLD_PACKETS.md.
"""

from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, S, F, c, schedule, elementary_checks, build, fmt, require
from count_base import mass_table, scalar
from density import write, Z, DEN
from old_packets import certificate, FLOOR, FEE


def joint_saving(tmp, rows, *, refined=False):
    early = [(p, a) for p, a, b in rows if p <= 30000 and b == DEN]
    require(len(early) == 3234 and early[-1][0] == 29989, "marked suffix")
    with (tmp / "joint-primes.txt").open("w", encoding="ascii") as out:
        print(len(early), file=out)
        for p, a in early:
            print(p, a, file=out)
    exe = build(
        tmp,
        "powers",
        HERE / ("density_sorted.cpp" if refined else "density_powers.cpp"),
    )
    trace = check_output([str(exe)], cwd=tmp, text=True).strip()
    print(trace, flush=True)
    head, row = trace.splitlines()
    require(
        head
        == "Joint price on 48366 smooth roots and 3234 primes, suffix classes 6198 unrestricted 492",
        "marked suffix counts",
    )
    label, v, unit = row.split()
    require(label == "saving" and int(unit) == S and 0 < int(v) < S, "joint payment")
    return F(int(v), S)


def run(tmp, *, refined=False):
    rows = list(schedule(c))
    elementary_checks(rows)
    Q, _, weights, _ = mass_table()
    require(Z == FEE == F(33, 500), "reciprocal price")
    gap = scalar(tmp, c, rows, Q, weights, deficit_floor=FLOOR) - Q[-1]
    print("Scalar gap upper", fmt(gap))
    old, credit = certificate()
    write(tmp, rows, weights)
    if refined:
        from short_history import write_extra

        groups = write_extra(tmp / "short.txt", rows)
        require(groups == 7476, "two leading exclusions")
        print("Early hit classes with two leading exclusions", groups, flush=True)
    exe = build(
        tmp, "density", HERE / ("density_short.cpp" if refined else "density.cpp")
    )
    terms = check_output([str(exe)], cwd=tmp, text=True).strip()
    print(terms, flush=True)
    label, v, u, den = terms.splitlines()[-1].split()
    require(
        label == "totals" and int(den) == S and 0 < int(v) <= int(u) < S, "offer totals"
    )
    extra = joint_saving(tmp, rows, refined=refined)
    print("Net joint improvement lower", fmt(extra, False))
    small = (F(int(v), S) + old + extra - gap) / Z
    large = (F(int(u), S) + old + credit + extra - gap) / Z
    print("Restricted reciprocal sum lower", fmt(small, False))
    print("Total reciprocal sum lower", fmt(large, False))
    require(small > F(2634, 1000) and large > F(2948, 1000), "reciprocal bounds")
    if refined:
        require(
            small > F(27, 10) and large > F(3018, 1000), "sharpened reciprocal bounds"
        )
        print("PASS early exclusions and repeated marks at 10001")
    else:
        print("PASS old binary packets and repeated marked hits at 10001")


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-repeated-density-") as folder:
        run(Path(folder), refined=args.refined)
