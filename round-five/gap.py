"""Recompute the directed, high-precision gap for checking the row-count arithmetic.

This isolates the finite tables, the three matrix tests and the input
to the candidate sweep. It does not compute or certify the sweep.
"""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from count import base
from common import text


def main():
    with TemporaryDirectory(prefix="row-gap-") as d:
        folder = Path(d)
        params, rows = base.profile()
        source = folder / "control.txt"
        source.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
        tables = base.evaluate_extended(folder, 10001, False, base.STANDARD, source)
        p, eps, b, w = base.issue(folder, tables)
        base.check_matrix(folder)
        g = base.upper(tables, w) - base.lower(p, eps, b)
        n, last = base.prepare(folder, rows, [min(base.F(1), v) for v in w], base.LIMIT)
        base.require((n, last) == (base.COUNT, 1499977), "count horizon")
        print("Gap enclosure", text(g, False, 40), text(g, True, 40))
        print(
            "Census input SHA256",
            sha256((folder / "census.txt").read_bytes()).hexdigest(),
        )
        print("PASS direct gap and sweep input only")


if __name__ == "__main__":
    main()
