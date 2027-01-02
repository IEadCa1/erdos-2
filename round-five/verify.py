"""Reconstruct the 12370 test from the archived integer prices."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
from importlib.util import spec_from_file_location, module_from_spec
from shutil import copyfile
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PAST = HERE.parent / "round-four" / "experiments" / "k12370" / "patch"


def patch(file, src, new):
    x = file.read_text()
    if x.count(src) != 1:
        raise ValueError(f"Unexpected source at {file.name}: {src!r}")
    file.write_text(x.replace(src, new))


def stage(folder, original=False):
    spec = spec_from_file_location("k12370_archive", PAST / "check.py")
    old = module_from_spec(spec)
    spec.loader.exec_module(old)
    root = old.stage(folder, 12370)
    if original:
        return root
    copyfile(HERE / "trit_reserve.py", root / "trit_reserve.py")
    patch(
        root / "deeper.py",
        "        return min(value, large) + missing, reserved",
        """        require(boosted and self.pairs and layered and p.k==12370, "feedback scope")
        from trit_reserve import color_rule
        self.feedback = color_rule(Q_A=W[1], old=old, small=small, limit=p.limit, floor=p.floor,
                          surplus=p.surplus, miss=p.vacancy, cap=cap, value=value, large=large,
                          even_at_zero=allowed+h*max(q0), even_max=max(q0), prior=h)
        return min(value, large) + missing, reserved""",
    )
    patch(
        root / "haar.py",
        "    return F(main - fee - loss, S) - Rcost + extra, gap",
        """    require(K==12370 and palette.pairs and contrast_proof.first_only and not uncovered,
            "feedback on the full paired proof")
    from trit_reserve import reserve_shift,settle
    from ordered_bound import HORIZON
    before=F(main - fee - loss, S) - Rcost + extra
    cost=reserve_shift(variation_price,cap,q,slack,diagonal,room,raises,incident,loss)
    credit=settle(Q=block.law(K)[0],q=q,cost=cost,profile=palette.feedback,
              defect=gap-before-(tables[-1]-HORIZON))
    return before + credit, gap""",
    )
    patch(
        root / "frontier_bound.py",
        "PASS paired old assignments, cutoff",
        "PASS signed reserve and adaptive trit demand, cutoff",
    )
    return root


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--direct", action="store_true")
    cli.add_argument(
        "--original",
        action="store_true",
        help="replay the original prices without the new deficit argument",
    )
    cli.add_argument("--dense", action="store_true")
    cli.add_argument("--quick", action="store_true")
    cli.add_argument("--sources", type=Path)
    cli.add_argument("--keep", type=Path)
    opt = cli.parse_args()
    with TemporaryDirectory(prefix="fifth-") as d:
        if opt.sources:
            opt.sources.mkdir(parents=True, exist_ok=False)
        root = stage(opt.sources or Path(d), opt.original)
        if opt.quick or opt.sources:
            print("PASS inputs and source assembly only")
            return
        cmd = [sys.executable, "-B", str(root / "frontier_bound.py")]
        if not opt.direct:
            cmd.append("--alternate")
        if opt.dense:
            cmd.append("--dense")
        if opt.keep:
            cmd += ["--keep", str(opt.keep.resolve())]
        subprocess.run(cmd, cwd=root, check=True)


if __name__ == "__main__":
    main()
