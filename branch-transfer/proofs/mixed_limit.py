"""A biased assignment bound on the entire mixed prefix price method.

Use the initial block through 41 or 43, cutoff 10001 and all later primes through
179999. All controls are allowed in [1,p) but must be common within a prime.
This script gives a lower bound on a proof functional, not on C90.
"""

from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path
from baseline import HERE, build, F, fmt, require
from initial import Initial
from obstruction import lower
from prefix import SupportTree


def setup(block):
    k = 10001
    n = block.size
    Q = block.law(k)[0]
    W = Q[::2][::-1]
    u = block.masses(k, 0)[1]
    q = [x * y for x, y in zip(W, u)]
    old = block.zeta(q)[::-1]
    old3 = block.zeta([x if s & 1 else F(0) for s, x in enumerate(q)])[::-1]
    edge = sum(m * v for m, v in zip(u, block.zeta(u)[::-1])) / 2
    tree = SupportTree(block, 1)
    tree.check(block)

    def transform(x):
        # Expand first on primes above 3, then take the ternary hit and miss.
        a = [x[t] + sum(c * (x[t] - x[p]) for p, bit, c in tree.out(t)) for t in range(n)]
        for t in range(0, n, 2):
            a[t] = (3 * a[t] - a[t + 1]) / 2
        return a

    K = transform(W)
    R = transform([v - y for v, y in zip(W, old)])
    H = transform(old3)
    require(min(R) > 0 and all(K[t] >= R[t] + H[t] and H[t] >= 0 for t in range(n)), "effective mass")
    require(all(K[t] <= K[t + 1] and H[t + 1] == 0 for t in range(0, n, 2)), "ternary mass or incidence")
    return n, Q, W, q, old, edge, K, R, H


def weights(block, adjusted=False, five=False):
    n, Q, W, q, old, edge, K, R, H = setup(block)
    # P_1 >= (5/9)(P_0+P_1) >= (5/18)(Q+D_2) after the integer test
    # below. All old mass meeting 3 can therefore be counterbalanced.
    require(sum(q[1::2]) < F(5, 18) * (Q[-1] + edge), "old bias range")
    bias = F(6, 13) if adjusted else F(1, 2)
    if adjusted:
        # The largest admissible parity correction on the supports
        # containing 3 leaves at least R_H of the full coefficient K_H.
        require(all(9 * R[t] >= 8 * K[t] for t in range(1, n, 2)), "remaining ternary mass")
        require(F(9, 10) * bias + F(2, 5) * (1 + bias) <= 1, "minority digit")
        require(
            sum(q[1::2]) < F(2, 3) * F(8, 9) * F(5, 18) * (Q[-1] + edge)
            and F(1, 3) >= F(2, 5) * (1 - bias),
            "opposite digit",
        )
    else:
        require(sum(q[1::2]) < F(5, 36) * (Q[-1] + edge), "opposite digit")
    coeff = [R[i // 2] + bias * H[i // 2] * (1 if i & 1 else -1) for i in range(2 * n)]
    print("Bias magnitude", bias, "adjusted parity allowed", adjusted)
    if five:
        require(block.odd[:2] == (3, 5), "5 transfer order")
        later = SupportTree(block, 2)
        later.check(block)
        for t in range(0, n, 4):
            j = t | 2
            gain = sum((a * (W[u | 2] - W[j]) for u, bit, a in later.out(t)), F(0))
            require(gain >= 0, "5 transfer allowance")
            for parity in (0, 1):
                coeff[2 * t + parity] += 3 * gain / 8
                coeff[2 * j + parity] -= 3 * gain / 2
        print("Full 5 transfer at all depths allowed")
    require(min(coeff) > 0, "positive starting weights")
    print("Old even mass meeting 3 upper", fmt(sum(q[1::2])))
    print("Minimum effective weight lower", fmt(min(coeff), False))
    return Q[-1], edge, coeff


def complete_weights(block):
    """Two witnesses covering complementary cases of the bias condition.

    Permit the full support-dependent 5 payment and even analogous
    allowances for every prime above 5. See Section 11 of LIMIT.md.
    """
    n, Q, W, q, old, edge, K, R, H = setup(block)
    total = sum(q[1::2])
    # In the wider block it suffices that z > -4/5. Since
    # P_1 >= 5/18*(Q+D_2), the mass limit is then 2/9*(Q+D_2).
    bound = F(2, 9) if block.last == 43 else F(5, 36)
    require(total < bound * (Q[-1] + edge), "both bias cases")
    adjusted = R.copy()
    scale = F(3, 2)
    for j, p in enumerate(block.odd[1:], 1):
        tree = SupportTree(block, j + 1)
        tree.check(block)
        v = 1 << j
        for t in range(0, n, 2 * v):
            hit = t | v
            gain = scale * sum(
                (a * (W[u | v] - W[hit] + old[hit] - old[u | v]) for u, bit, a in tree.out(t)), F(0)
            )
            require(gain >= 0, "support allowance")
            adjusted[t] += gain / (p - 1)
            adjusted[hit] -= gain
        scale *= F(p, p - 1)

    cases = []
    for bias, multiplier in ((F(1), F(0)), (F(1, 2), F(1, 10))):
        coefficients = []
        for j in range(n):
            base = adjusted[j] - multiplier * H[j]
            price = adjusted[j] + bias * H[j] + multiplier * K[j] * (F(1, 5) if j & 1 else -1)
            # base*A + price*p has these weights on a binary miss and hit.
            coefficients.extend((2 * base - price, price))
        require(min(coefficients) > 0, "positive universal starting weights")
        cases.append((bias, multiplier, coefficients, multiplier * total))
    print("Full scalar and assignment-dependent allowances at all primes from 5")
    print("Old mass meeting 3 lower", fmt(total, False))
    return Q[-1], edge, cases


def run(serial, adjusted=False, five=False, full=False, include43=False):
    require(not include43 or full, "use --include-43 only with --full")
    block = Initial(43 if include43 else 41)
    if full:
        q, edge, cases = complete_weights(block)
    else:
        q, edge, coeff = weights(block, adjusted, five)
        cases = [(None, None, coeff, F(0))]
    print("Mixed comparison, initial primes", block.primes, "Q upper", fmt(q), flush=True)
    margins = []
    with TemporaryDirectory(prefix="c90-mixed-limit-") as folder:
        tmp = Path(folder)
        ref = (HERE / "reference41.txt").read_text(encoding="ascii")
        require(len(ref.split()) == 16329, "reference size")
        if include43:
            ref = " ".join(ref.split()[1:]) + "\n"
        (tmp / "reference.txt").write_text(ref, encoding="ascii")
        flags = ["-DINCLUDE_41"] + ([] if serial else ["-fopenmp"])
        if include43:
            flags.append("-DINCLUDE_43")
        exe = build(tmp, "lower", HERE / "reciprocal.cpp", flags)
        for bias, multiplier, coeff, offset in cases:
            if full:
                print(
                    "Bias",
                    bias,
                    "multiplier",
                    multiplier,
                    "constant lower",
                    fmt(offset, False),
                    flush=True,
                )
            price = lower(tmp, exe, coeff, block)
            margins.append(price + offset - q - edge)
            print("Adjusted weighted comparison lower", fmt(price, False))
            print("Case residual lower", fmt(margins[-1], False))
    residual = min(margins)
    print("Old-old allowance upper", fmt(edge))
    print("Residual lower", fmt(residual, False))
    require(residual > F(4 if full and not include43 else 0, 1000), "no obstruction certified")
    print("PASS for the stated mixed comparison only. No lower bound on C90 follows.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--serial", action="store_true")
    p.add_argument("--adjusted", action="store_true", help="allow an adjusted parity comparison")
    p.add_argument("--five", action="store_true", help="allow the 5 transfer and adjusted parity")
    p.add_argument(
        "--all-contrasts",
        action="store_true",
        help="test unchanged contrast caps simultaneously, with the 5 transfer",
    )
    p.add_argument(
        "--full",
        action="store_true",
        help="include support-dependent allowances at all odd primes after 3",
    )
    p.add_argument(
        "--include-43", action="store_true", help="run the two full tests with 43 in the initial block"
    )
    args = p.parse_args()
    require(not args.full or not (args.five or args.adjusted or args.all_contrasts), "select one test")
    require(not (args.all_contrasts and (args.adjusted or args.five)), "select one test")
    run(
        args.serial,
        args.adjusted or args.five,
        args.five or args.all_contrasts,
        args.full,
        args.include_43,
    )
