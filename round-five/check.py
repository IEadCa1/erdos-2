"""Replay local examples, verify archived arithmetic and optionally check larger tests."""

from argparse import ArgumentParser
from pathlib import Path
import sys, subprocess
from tempfile import TemporaryDirectory
from common import check

HERE = Path(__file__).resolve().parent


def run(cmd, record=None):
    print("Checking", " ".join(cmd[1:]), flush=True)
    data = subprocess.check_output(cmd, cwd=HERE, text=True)
    if record:
        expected = (HERE / "logs" / record).read_text()
        check(data == expected, "changed local result " + record)
    return data


def py(name, *args, record=None):
    return run([sys.executable, "-B", name, *args], record)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--extended",
        action="store_true",
        help="run the heavy prefix and support-partition tests",
    )
    cli.add_argument(
        "--lean", action="store_true", help="also check the four rational Lean files"
    )
    cli.add_argument(
        "--node", action="store_true", help="test the offline grid controls in Node"
    )
    cli.add_argument(
        "--sources",
        action="store_true",
        help="assemble the large inputs (full package)",
    )
    cli.add_argument(
        "--cpp",
        action="store_true",
        help="cross-check small forced experiments in C++17 and Python",
    )
    cfg = cli.parse_args()
    if cfg.cpp:
        from os import environ

        py("tests/forced.py", record="forced.log")
        with TemporaryDirectory(prefix="cross-law-") as td:
            exe = Path(td) / "balanced"
            subprocess.run(
                [
                    environ.get("CXX", "c++"),
                    "-std=c++17",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-O3",
                    "-ftrapv",
                    str(HERE / "tests" / "balanced.cpp"),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
            run([str(exe)], record="balanced.log")
    py("receipts.py")
    for name, log in (
        ("twelve.py", "twelve"),
        ("global_block.py", "grid"),
        ("collision.py", "collision"),
        ("shared_pair.py", "shared-pair"),
        ("tests/local.py", "local"),
        ("tests/contacts.py", "contacts"),
        ("tests/combinatorics.py", "combinatorics"),
    ):
        py(name, record=log + ".log")
    py("ferrers.py", "--budgets", "4/5", "7/5", "3/5", record="ferrers.log")
    if cfg.node:
        run(["node", "tests/demo.cjs"], "demo.log")
    if cfg.lean:
        files = sorted((HERE / "lean").glob("*.lean"))
        check(len(files) == 4, "Lean file count")
        for q in files:
            run(["lean", "-DwarningAsError=true", "lean/" + q.name])
    if cfg.extended:
        py("joint_atoms.py", record="joint-atoms.log")
        for k in (4, 5, 6, 8):
            py("atoms.py", "--bits", str(k), record="atoms" + str(k) + ".log")
        py("atoms.py", "--bits", "3", "--retained", record="visible.log")
        py("concentration.py", record="density9.log")
        py("partition_bound.py", record="partitions.log")
        py("depth_partitions.py", record="depth10001.log")
        py("depth_partitions.py", "--minimum", "12370", record="depth12370.log")
        py("rounding.py", "--moments")
    if cfg.sources:
        with TemporaryDirectory(prefix="audit-") as d:
            py("verify.py", "--quick")
            py("verify.py", "--original", "--quick")
            py("transfer.py", "--sources", str(Path(d) / "trit"))
            for route in ("direct", "alternate"):
                folder = Path(d) / route
                py(
                    "reprice.py",
                    "--sources",
                    str(folder),
                    "--record",
                    *(["--direct"] if route == "direct" else []),
                )
                for q in (folder / "branch-transfer" / "proofs").glob("*.py"):
                    compile(q.read_bytes(), q.name, "exec")
    print(
        "PASS local examples, requested checks and consistency of the archived results"
    )
    print("For a full recomputation of the prime tables and pivots see TOOLS.md.")


if __name__ == "__main__":
    main()
