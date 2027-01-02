"""Optional candidate search for the auxiliary floor, using v3's numerical proposer."""

from pathlib import Path
from argparse import ArgumentParser
import gzip
import sys

import observe

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "transfer-10001"
sys.path.insert(0, str(SRC))
import fit_diagonal as fit
from scipy.sparse import diags
import numpy as np


def run(folder, dest, r, steps):
    x = observe.load(folder)
    route = "alternate" if x["route_code"] else "direct"
    floor = np.array(x["aux_floor"], dtype=float) / observe.S
    with gzip.open(SRC / "prices" / (route + ".txt.gz"), "rt") as f:
        paid = np.array(list(map(int, f.readlines()[5].split())), dtype=np.int64)
    read = fit.load_form

    def load(base, i):
        if i != 4:
            raise ValueError("auxiliary only")
        a, u, v, old, unused = read(base, i)
        paid_f = paid / observe.S
        return (a + diags(floor + old - paid_f)).tocsr(), u, v, paid_f, floor

    dest.mkdir(exist_ok=True, parents=True)
    try:
        fit.load_form = load
        fit.transfer(folder, 4, r, steps, dest)
    finally:
        fit.load_form = read


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("capture", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--rank", type=int, default=32)
    ap.add_argument("--steps", type=int, default=900)
    args = ap.parse_args()
    run(args.capture, args.output, args.rank, args.steps)
