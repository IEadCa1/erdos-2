"""A weighted extension by eight primes before the omitted interval.

For a cover with minimum 10001, allow every prime above the far endpoint.
Use two finite tables and the auxiliary first-digit forms.
"""

from argparse import ArgumentParser
from dataclasses import replace
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from alphabet import consequences, leading, primes
from baseline import HERE, F, build, fmt, require
from continuation import check_coefficients, parse
from contrast_budget import Contrast
from extended import change
from haar import build_checker, forms, pivots, read
from initial import Initial
from rank import LAST, K, table
from total_demand import WINDOW, Total

THROUGH = 4561
END = 400000
FINAL = F(12, 10**6)
PROFILE = replace(
    WINDOW, enlargement=F(62, 100000), extension=F(632, 1000000), floor=F(21635, 100000)
)


# The complementary enclosure has a wider interval at 4493. Its extra
# allowance enters all preliminary estimates and cancels only in the
# final integrated replacement.
ALTERNATE = replace(
    PROFILE, enlargement=F(624, 1000000), extension=F(636, 1000000), floor=F(21634, 100000)
)


def suffix(tmp, block, alt, path, profile):
    require(
        LAST == 4493 and THROUGH == 4561 and K == 10001 and END == 400000,
        "prime endpoints",
    )
    require(
        tuple(primes(THROUGH)[610:])
        == (4507, 4513, 4517, 4519, 4523, 4547, 4549, 4561),
        "added primes",
    )
    check_coefficients(block, cutoff=K)
    src = change(
        (HERE / "suffix.cpp").read_text(encoding="ascii"),
        [
            ("CUT = 4493", "CUT = 4561", 1),
            ("rates == 596", "rates == 604", 1),
            ("through == 596", "through == 604", 1),
        ],
    )
    source = tmp / "extra.cpp"
    source.write_text(src, encoding="ascii")
    exe = build(tmp, "extension", source, ["-DPRIME_WINDOWS"])
    width, base = (1024, 256) if alt else (2048, 512)
    output = check_output(
        [str(exe), str(path), str(width), str(base), str(THROUGH), str(END)], text=True
    )
    X, Z, arr = parse(output, height=True)
    print(
        "Omitted interval", THROUGH, END, "remaining cost upper", fmt(X + Z), flush=True
    )
    require(
        not arr
        and 0 < X
        and 0 < Z
        and X + Z < FINAL
        and profile.extension == profile.enlargement + FINAL,
        "horizon",
    )


def run(tmp, alt, dense):
    block = Initial(43, HERE / "support43.txt")
    rates = HERE / "rank4493.txt"
    extra = tmp / "extended-rates.txt"
    seq = rates.read_text(encoding="ascii").split()
    require(len(seq) == 596, "initial rates")
    extra.write_text(" ".join(seq + ["570000"] * 8), encoding="ascii")
    profile = ALTERNATE if alt else PROFILE
    suffix(tmp, block, alt, extra, profile)
    data = table(tmp, alt, LAST, block, rates)
    top = table(tmp, alt, THROUGH, block, extra)[2]
    cert = read(HERE / "rank4493.txt.gz", block)
    require(cert[:2] == (K, 3), "price profile")
    check = build_checker(tmp, block, dense, True)
    colors = Total(tmp, check, dense, profile, top)
    bundle = Contrast(tmp, check, dense, "contrast-rank.txt.gz")
    score, gap = forms(
        tmp,
        data,
        cert,
        compatible=alt,
        block=block,
        transport="all-odd",
        equilibrate=not dense,
        uncovered=profile.extension,
        first_three=True,
        palette=colors,
        contrast_proof=bundle,
    )
    require(colors.valid and bundle.done, "payments")
    score += colors.recovery
    del cert
    print(
        "Charged comparison gap upper",
        fmt(gap),
        "deduction lower",
        fmt(score, False),
        flush=True,
    )
    bundle.validate(block)
    print("Checking the three main binary forms", flush=True)
    pivots(tmp, check, 3, block)
    print("Final endpoint upper", fmt(1 + gap - score))
    print("Final separation lower", fmt(score - gap, False))
    require(score > gap, "prime comparison")
    count, bound, size = consequences(THROUGH)
    require(count == 619 and THROUGH < bound <= END, "window consequence")
    factor, exponent = leading(2 * size)
    print(
        "Through",
        END,
        "different primes",
        count,
        "above 100",
        count - 25,
        "above 600",
        count - 109,
        "last at least",
        bound,
        "product with seventh bit above",
        f"{factor}e{exponent}",
    )
    print("PASS under the window comparison with simultaneous contrast bounds")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="c90-longer-") as folder:
        run(Path(folder), args.alternate, args.dense)
