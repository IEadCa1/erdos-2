"""Smallest self-contained entry point to the two exact solvers."""

from pathlib import Path
import sys
from fractions import Fraction as F

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import adaptive
import counts
import block_demo


def main():
    # Actual labels at the marked primes. A bundle uses one common
    # congruence on its projected modulus and a full-predecessor price.
    p = adaptive.tree(
        (4, 3, 5, 7),
        (1, F(5, 2), F(7, 3)),
        block_demo.instance(),
        [(7, F(32, 13)), (420, F(7, 13))],
    )
    answer = adaptive.optimize(p)
    print("Binary root distribution", *answer.control.root)
    print(
        "First live node on each layer",
        *[answer.control.rates[(0,) * i] for i in (1, 2, 3)],
    )
    print("Real-label game", adaptive.verify(p, answer))
    print(
        "One common cap at 5, lower",
        adaptive.dual(p, block_demo.opposing(p, True), (2,)),
    )
    print(
        "One common cap at 7, lower",
        adaptive.dual(p, block_demo.opposing(p, True), (3,)),
    )
    # Keep only the two types of per-cell budgets and their multiplicities.
    game = counts.example((2, 2, 1, 1), True)
    proof = counts.solve(game)
    print(
        "Count-only upper", counts.verify(game, proof), "active cuts", len(proof.cuts)
    )
    if proof.value != answer.value or answer.value != F(773, 780):
        raise ValueError("two descriptions of the example")


if __name__ == "__main__":
    main()
