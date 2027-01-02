"""Check the selected early entries against the last archived policy sweep."""

from pathlib import Path

root = Path(__file__).resolve().parent
data = [
    tuple(z.split()) for z in (root.parent / "final-sweep.tsv").read_text().splitlines()
]
use = [int(y[2]) for y in reversed(data) if int(y[0]) <= 4999]
selected = list(map(int, (root.parents[1] / "tuned" / "early.txt").read_text().split()))
initial = list(map(int, (root / "reference.txt").read_text().split()))
if not (len(data) == len(initial) == 16328 and len(use) == 655 and selected == use):
    raise ValueError("early policy handoff")
changes = sum(x != y for x, y in zip(initial, selected))
if changes != 433:
    raise ValueError("unexpected change count")
print("PASS 655 early entries, 433 changes")
