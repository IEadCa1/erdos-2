"""Reuse an interval calculation on both sides of a change of cutoff.
The table behind the binary prices stays at 12465. Only an upper
calculation is needed at the new starting modulus. See REUSE.md.
"""

from fractions import Fraction as F
from subprocess import check_output

from baseline import S, c, elementary_checks, fmt, prod, require, schedule
from continuation import STANDARD_RATES, K, check_coefficients, parse
from extended import COUNT, LIMIT, change, compile_grid
from mixed_axes import DEN
from prefix import SupportTree
from triadic import root_intervals

FIRST = 12433
ENLARGEMENT = F(410, 10**6)
HORIZON = F(145, 10**6)


def delete(block, first=FIRST):
    """Only moduli supported in the initial primes have to be removed."""
    w = block.law(K)[0][::2][::-1]
    removed = {}
    for m in range(first, K):
        rest = m
        bits = 0
        for i, p in enumerate(block.primes):
            if rest % p == 0:
                bits |= 1 << i
                while rest % p == 0:
                    rest //= p
        if rest == 1:
            removed[m] = w[bits >> 1] / m
    require(
        first in (12401, 12428, 12431, 12432, 12433) and block.last == 43, "test region"
    )
    expected = {12441, 12464}
    if first <= 12432:
        expected.add(12432)
    if first == 12401:
        expected.update((12420, 12427))
    require(set(removed) == expected, "initial deletions")
    print(
        "Possible initial deletions", list(removed), "upper", fmt(sum(removed.values()))
    )
    return sum(removed.values())


def new_table(tmp, alternate, block, first=FIRST, *, marked=False):
    params = dict(
        c, deltas_num=list(map(int, STANDARD_RATES.read_text(encoding="ascii").split()))
    )
    rows = list(schedule(params))
    elementary_checks(rows)
    require(
        len(block.primes) == 14 and block.last == 43 and 10001 <= first < K == 12465,
        "profile",
    )
    require(
        sum(p <= LIMIT for p, _, _ in rows) == COUNT and rows[3][0] == 47,
        "later profile",
    )
    require(
        all(10**6 % b == 0 and 0 < 2 * a < b for p, a, b in rows[:COUNT]), "rate scale"
    )
    data = [a * (10**6 // b) for p, a, b in rows[3:COUNT]]
    require(
        (tmp / "deltas.txt").read_text() == " ".join(map(str, data)),
        "same schedule at the second cutoff",
    )
    density = int(S * prod(F(p - 1, p) for p in block.odd))
    require((tmp / "density.txt").read_text() == str(density), "same root density")
    if marked:
        (tmp / "targets.txt").write_text("15", encoding="ascii")
    prog = compile_grid(tmp, alternate, True, block, marked=marked)
    raw = check_output([str(prog), str(first)], cwd=tmp, text=True)
    header, *hi = [list(map(int, line.split())) for line in raw.splitlines()]
    if alternate:
        require(header.pop() > 0, "nested states")
    if marked:
        n = block.size
        require(
            len(hi) == 2 * n + 1
            and hi[n] == [15]
            and len(header) == 5
            and header[1] == 10**11
            and header[3:] == [28, 0],
            "restricted table",
        )
        full, delta = hi[:n], hi[n + 1 :]
        require(
            all(len(r) == 29 and min(r) >= 0 for r in delta), "additional discounts"
        )
        print(
            "Additional root discounts at 15", sum(sum(x > 0 for x in r) for r in delta)
        )
        return (header, full), delta
    return header, hi


def compare(tables, block, top, model, allowance=ENLARGEMENT, threshold=K):
    head, hi = top
    ref = tables[2][0]
    require(
        head[0] > 0 and head[1] == ref[1] and head[3:] == ref[3:],
        "root table conventions",
    )
    if threshold in (K, 12421):
        require(head[2] == ref[2], "common linear slope")
    else:
        require(
            threshold == 10001 and head[2] >= ref[2] and not tables[-1],
            "longer finite window",
        )
    require(
        len(hi) == block.size and all(len(row) == 58 and min(row) >= 0 for row in hi),
        "second table shape",
    )
    lower, _ = root_intervals(tables, block)
    _, new = root_intervals(tables[:2] + (top,) + tables[3:], block)
    require(all(a <= b for a, b in zip(lower, new)), "nonempty difference interval")
    crude = sum(new) - sum(lower)
    require(0 < crude <= allowance, "price of the enlarged finite list")

    # The enlargement of the scalar miss coefficient is bounded as in
    # CONTINUATION.md. Its term alone must pay the old interval width.
    Q = block.law(threshold)[0]
    W = Q[::2][::-1]
    gamma = [F(0)] * block.size
    for idx, bit, rate in ((2, 2, F(3, 8)), (3, 4, F(5, 16))):
        tree = SupportTree(block, idx)
        tree.check(block)
        for t in range(0, block.size, 2 * bit):
            gamma[t] += rate * sum(
                (a * (W[u | bit] - W[t | bit]) for u, _, a in tree.out(t)), F(0)
            )
    require(
        all(0 < k <= k + g <= w <= 1 for k, g, w in zip(model.K, gamma, W)),
        "coefficient interval",
    )
    miss = sum(g * (v - u) for g, v, u in zip(gamma, new, lower))
    plus = sum(k * v for k, v in zip(model.K, new))

    # Discard the change of the assigned part of the odd base. Its old
    # value is still paid before enclosing K times the new integral.
    allowances = block.masses(threshold, 3)[1:]
    q = [[int(S * w * x) for w, x in zip(W, row)] for row in allowances]
    shallow = list(map(sum, zip(*q[:-1])))
    deep = q[-1]
    unit = head[1]
    base = 0
    for row, items in zip(tables[3][1], model.B):
        total = sum(shallow[i] * x + deep[i] * y for i, (x, y) in items.items())
        base += row[0] * total
    payment = F(base, unit * DEN * S)
    gap = plus - payment + miss + tables[-1] - Q[-1]
    increase = gap - model.gap
    require(0 < increase < allowance, "integrated cost")
    print("Unweighted increase upper", fmt(crude), "nominal", fmt(allowance))
    print("New weighted total upper", fmt(plus), "old assignments lower", fmt(payment))
    print("Miss correction upper", fmt(miss), "new finite excess upper", fmt(gap))
    print("Integrated replacement increase upper", fmt(increase), flush=True)
    return allowance - increase


def extend(tmp, block, alternate, limit=HORIZON, cutoff=K):
    from baseline import HERE, build

    check_coefficients(block, cutoff=cutoff)
    # Select the second sufficient low-branch test without changing
    # the original calculations at 12463 and 12442.
    source = change(
        (HERE / "suffix.cpp").read_text(encoding="ascii"),
        [
            (
                "constexpr bool EXTRA_TEST = CAPPED;",
                "constexpr bool EXTRA_TEST = true;",
                1,
            ),
            ("if (!CAPPED) run(sel,true);", "", 1),
        ],
    )
    if cutoff in (12376, 12377, 12384):
        source = change(source, [("if (CAPPED && p == OLD)", "if (p == OLD)", 1)])
    file = tmp / "horizon.cpp"
    file.write_text(source, encoding="ascii")
    exe = build(tmp, "residual", file)
    width, grid = (2048, 256) if alternate else (4096, 512)
    output = check_output(
        [str(exe), str(STANDARD_RATES), str(width), str(grid)], cwd=tmp, text=True
    )
    if cutoff in (12376, 12377, 12384):
        from full_inheritance import suffix_rows

        output = suffix_rows(output)
    X, Z, table = parse(output, height=True)
    require(not table and 0 < X + Z < limit, "horizon charge")
    print("Horizon and remainder upper", fmt(X + Z), "cap", fmt(limit))
    return limit
