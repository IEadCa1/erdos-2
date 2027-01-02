"""Check the arithmetic in the displayed K=10001 record, independently of the program's final total.

This checks transcription and summation only. Use verify.py for the actual proof inputs.
"""

import re
from fractions import Fraction as F
from pathlib import Path

from verify import check, inspect_transcript

UNIT = F(1, 10**16)
DEC = r"(-?\d+\.\d{16})"


def check_fields(rows):
    def get(pattern):
        items = [re.findall(DEC, s) for s in rows if re.match(pattern, s)]
        if len(items) != 1:
            raise ValueError("missing or repeated row " + pattern)
        return [F(x) for x in items[0]]

    def first(label):
        return get(label)[0]

    # Bounds generated from unrounded sums are printed independently.
    def agree(x, token, error):
        check(abs(x - first(token)) <= UNIT * error, token)

    finite = get("Finite interval")[1]
    tail = first("Remainder upper ")
    survival = first("Q lower ")
    mixed = first("Combined finite upper ")
    agree(1 + finite + tail - survival, "Basic endpoint upper ", 4)
    agree(mixed + tail - survival, "Mixed excess upper ", 4)
    agree(1 + first("Mixed excess upper "), "Mixed endpoint upper ", 0)
    check(
        first("Minimum unpooled coefficient lower ") >= F(89, 100),
        "deficit coefficient",
    )
    check(first("Mixed gap upper ") <= F(6, 100), "preliminary budget")
    check(tail / survival < F(3, 10**4), "variation coefficient")
    check(
        first("Clipping loss per color upper ") >= 0
        and get("Clipping loss per color upper ")[1] >= F(2118, 10000),
        "trit floor",
    )
    check(first("Total after capacity cuts lower ") >= F(64205, 100000), "trit total")
    check(
        first("Old even normalization lower ") >= F(32, 1000), "normalization reserve"
    )
    check(
        first("Base payment on the combined demand lower ") == 0,
        "no credit on negative comparison",
    )
    check(first("Raw combined correction lower ") <= 0, "raw correction")
    trit = min(
        first("Inherited color price before pivots lower "),
        first("New large-loss lower "),
    )
    trit += first("Joint column payment lower ") + first("Seventh mark before changes")
    trit -= get("Extra parity requests")[1] + first("Nominal transfers less protected")
    trit -= first("Fifth overlay replacement upper ")
    agree(trit, "Net ternary gain lower ", 9)
    # Includes the original 5 and 7 components once. The net ternary term
    # includes their change to the actually protected amounts.
    extra = sum(
        first(k)
        for k in (
            "5-miss extra deduction",
            "7-miss extra deduction",
            "Net ternary gain",
            "Further odd total",
        )
    )
    gross = first("Constant lower ") + sum(get("Prefix constant changes"))
    gross += sum(get("Early marked base lower")[:2])
    gross += first("Extra parity requests") + first("Deep binary-free price")
    base_fees = sum(
        first(k)
        for k in (
            "Sibling inequalities",
            "Three-level inequalities",
            "Four-word inequalities",
            "Additional word terms",
            "Digit 1 signed triples",
            "Digit 2 signed triples",
            "Digit 3 signed triples",
            "New parity vertices",
            "Deficit adjustment upper",
        )
    )
    # Undo the purely algebraic transfer of the smaller common interval fee.
    # Use the larger complete interval charge plus the remaining rank terms.
    contrast = first("New simultaneous contrast caps upper ")
    rank = get("Common signed measure,")[1] - F(81, 64) * contrast**2
    cases = max(get("Interval 1 endpoints")[2], get("Interval 2 endpoints")[2])
    agree(cases, "Case split, first charge", 0)
    before = extra + gross - base_fees - rank - cases
    agree(before, "Charges before horizon replacement lower ", 27)
    replacement = tail - get("Horizon and remainder upper ")[1]
    agree(replacement, "Horizon replacement lower ", 2)
    agree(
        1 + mixed + tail - survival - before - replacement, "Final endpoint upper ", 34
    )
    return before, first("Remaining excess upper ")


def show(path):
    rows = Path(path).read_text().splitlines()
    inspect_transcript(rows)
    before, residual = check_fields(rows)
    print(
        path.name,
        "reconstructed before horizon",
        float(before),
        "remaining",
        float(residual),
    )


if __name__ == "__main__":
    import sys

    for path in sys.argv[1:]:
        show(Path(path))
