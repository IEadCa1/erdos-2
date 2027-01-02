"""Unverified checkpoint. Inspect the data by default, run the full candidate only on request."""

from pathlib import Path
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import subprocess
import sys

HOME = Path(__file__).resolve().parent
STABLE=HOME.parents[2]/"frontier"
TRANSFER = HOME.parents[3] / "transfer-10001"

def source_file(name):
    p=HOME/name
    return p if p.is_file() else STABLE/name
sys.path.insert(0, str(TRANSFER))
import verify as v3

OLD = (
    "carried",
    "carry_seven",
    "contrast_budget",
    "extended",
    "fifth",
    "joint_mark",
    "layered_prefix",
    "seven",
    "total_demand",
    "triadic",
    "two_tables",
)
CORE = (
    "deeper",
    "haar",
    "inheritance",
    "pressure",
    "paired_even",
    "frontier_bound",
    "redirect",
)
PRICES = (
    "coupled-extra-edges.gz",
    "coupled-intervals.gz",
    "coupled-joint.gz",
    "coupled-left.gz",
    "coupled-left.hgz",
    "coupled-links.gz",
    "coupled-marks.gz",
    "coupled-right.gz",
    "coupled-right.hgz",
    "coupled-sibling-updates.txt.gz",
    "coupled-signs.hgz",
    "fused-colors.gz",
    "fused-pairs.gz",
    "moves.gz",
    "revised.gz",
)


def inputs():
    names = [*(f"core/{x}.py" for x in CORE), *(f"prices/{x}" for x in PRICES)]
    lines = (HOME / "inputs.sha256").read_text(encoding="ascii").splitlines()
    seen = set()
    for line in lines:
        digest, name = line.split("  ")
        v3.check(name in names and name not in seen, "manifest")
        seen.add(name)
        v3.checked(source_file(name), digest)
    v3.check(len(seen) == len(names), "incomplete manifest")
    return names


def stage(root, cutoff=12370):
    v3.check(cutoff==12370, "experimental cutoff selection")
    names = v3.inputs()
    for name, digest in names.items():
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(v3.checked(v3.BASE / name, digest))
    out = root / "branch-transfer" / "proofs"
    for stem in OLD:
        path = out / (stem + ".py")
        source = path.read_text()
        v3.check("12376" in source, "cutoff switch")
        path.write_text(source.replace("12376", str(cutoff)))
    for name in inputs():
        src = source_file(name)
        if src.suffix == ".py":
            (out / src.name).write_text(src.read_text().replace("12375", str(cutoff)))
        else:
            (out / src.name).write_bytes(src.read_bytes())
    print(
        "Verified base inputs",
        len(names),
        "core modules",
        len(CORE),
        "pricing files",
        len(PRICES),
        flush=True,
    )
    return out


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--run",action="store_true",help="start the unverified calculation")
    cli.add_argument("--alternate", action="store_true")
    cli.add_argument("--dense", action="store_true")
    cli.add_argument("--quick", action="store_true", help="input integrity only")
    cli.add_argument("--sources", type=Path, help="write the isolated sources and exit")
    cli.add_argument(
        "--keep", type=Path, help="keep the freshly generated proof matrices"
    )
    opt = cli.parse_args()
    with TemporaryDirectory(prefix="c90-old-src-") as base:
        if opt.sources:
            opt.sources.mkdir(parents=True, exist_ok=False)
        src = stage(opt.sources or Path(base),12370)
        print("Experimental 12370 inputs only. No confirmed exclusion in this archive.",flush=True)
        if opt.run and not opt.sources and not opt.quick:
            cmd = [sys.executable, "-B", str(src / "frontier_bound.py")]
            if opt.alternate:
                cmd.append("--alternate")
            if opt.dense:
                cmd.append("--dense")
            if opt.keep:
                cmd.extend(["--keep", str(opt.keep.resolve())])
            subprocess.run(cmd, check=True, cwd=src)
