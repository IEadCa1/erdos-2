"""Instantiate two finite comparison recurrences through 1,500,000.

The settings choose the initial block, horizon, prime count and grid in
the two upstream programs. All substitutions take place in a fresh directory.
"""

from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from subprocess import check_output

import tilted
from baseline import (
    HERE,
    UPSTREAM,
    F,
    build,
    c,
    elementary_checks,
    fmt,
    prod,
    require,
    schedule,
)
from initial import STANDARD
from scalar import S, envelope, middle_law, up

LIMIT = 1500000
COUNT = 114144


def change(text, changes):
    for a, b, n in changes:
        require(text.count(a) == n, "unexpected source or configuration: " + a)
        text = text.replace(a, b)
    return text


def compile_grid(
    tmp, alternate, upper, block=STANDARD, scalar=False, marked=False, families=False
):
    total = len(block.primes)
    count = COUNT - (total - 11)
    first = {31: 37, 37: 41, 41: 43, 43: 47, 47: 53}[block.last]
    if alternate:
        core = change(
            (UPSTREAM / "discount.cpp").read_text(),
            [
                ("R=239999", "R=1500000", 1),
                ("P.size()==21210", "P.size()==114144", 1),
                ("MAXH=BASE*128", "MAXH=BASE*512", 1),
                ("v<=64;v*=2", "v<=256;v*=2", 1),
            ],
        )
        interface = (HERE / "alternate.cpp").read_text()
        if block.pool:
            # Finer independent interval arithmetic for the larger roots.
            # 2304 * 512 > (p-1)*delta for every retained stage.
            core = change(
                core, [("S=L(1)<<39", "S=L(1)<<42", 1), ("BASE=1536", "BASE=2304", 1)]
            )
            interface = change(
                interface,
                [("ROOT_BOUND=250000000000000LL", "ROOT_BOUND=2000000000000000LL", 1)],
            )
        if total > 11:
            core = change(
                core,
                [
                    ("p<37", f"p<{first}", 1),
                    ("P.size()==114144", f"P.size()=={count}", 1),
                ],
            )
            interface = change(
                interface,
                [
                    ("[1024]", f"[{block.size}]", 2),
                    ("j<11", f"j<{total}", 1),
                    ("i<1024", f"i<{block.size}", 1),
                ],
            )
        src = change(
            interface, [('#include "../../dyadic/proofs/discount.cpp"', core, 1)]
        )
        flags = ["-Wno-return-type"] + (["-DUPPER_PRICE"] if upper else [])
    else:
        src = change(
            (UPSTREAM / "tower.cpp").read_text(),
            [
                ("BOUND=239999", "BOUND=1500000", 1),
                ("listp.size()==21210", "listp.size()==114144", 1),
                ("gap<=128", "gap<=512", 1),
                ("262144", "1048576", 2),
            ],
        )
        if total > 11:
            src = change(
                src,
                [
                    ("if(i>=37)", f"if(i>={first})", 1),
                    ("listp.size()==114144", f"listp.size()=={count}", 1),
                    ("[E+1][1024]", f"[E+1][{block.size}]", 2),
                    ("p<=31)density", f"p<={block.last})density", 1),
                    ("odd(10,1,1", f"odd({total - 1},1,1", 1),
                    ("int m=0;m<1024", f"int m=0;m<{block.size}", 1),
                ],
            )
        flags = [] if upper else ["-DLOWER"]
    if scalar:
        require(upper and not alternate, "scalar upper mode")
        flags.append("-DSCALAR")
    if marked:
        require(upper and block.last == 43 and not scalar, "joint restriction profile")
        from mark_table import add_columns

        src = add_columns(src, alternate)
        if alternate:
            flags.append("-DCHAIN_ALTERNATE")
    if families:
        require(
            marked == upper and not scalar and block.last == 43, "full joint inventory"
        )
        from ideal_tables import insert

        src = insert(src, alternate, upper)
        if alternate and not upper:
            flags.append("-DCHAIN_ALTERNATE")
    name = "high" if upper else "low"
    path = tmp / (name + ".cpp")
    path.write_text(src, encoding="utf-8")
    return build(tmp, name, path, flags)


def direct_tail(params, w, rows, savings=None, extend=False):
    # Same lower sublaw as dyadic/proofs/scalar.py. Propagate it through
    # the entire middle range but charge only primes beyond LIMIT.
    mean, cubic, Y, _ = middle_law(params, w, rows)
    return finish_tail(params, rows, LIMIT, mean, cubic, Y, savings, extend)


def finish_tail(params, rows, horizon, mean, cubic, Y, savings=None, extend=False):
    """Propagate any certified first/third moments and lower multiplier law."""
    require(horizon >= params["P_R"] and min(mean, cubic) >= 0, "tail horizon")
    pairs = sorted(Y.items())
    keys = [x for x, m in pairs]
    masses = [0]
    moments = [0]
    for x, m in pairs:
        masses.append(masses[-1] + m)
        moments.append(moments[-1] + x * m)
    z = [[S] + [0] * 15, [0] * 16]
    first = third = S
    mid = 0
    for p, a, b in rows:
        if p <= params["P_R"]:
            continue
        if p > horizon:
            subtotal = 0
            for j, vec in enumerate(z):
                for i, prob in enumerate(vec):
                    x = a * (p - 1)
                    vb = (1 + 2 * j) * b << i
                    k = bisect_right(keys, x // vb)
                    subtotal += prob * (vb * moments[k] + x * (masses[-1] - masses[k]))
            mid += up(first * b * mean - subtotal, (b - a) * (p - 1) * S)
        first += up(first * b, (b - a) * (p - 1))
        third += up(third * b * (7 * p * p - 2 * p + 1), (b - a) * (p - 1) ** 3)
        den = (b - a) * p**3
        u1, u2, u3 = den - b * p * p, b * p * (p - 1), b * (p - 1)
        for j in (1, 0):
            row = z[j]
            for i in reversed(range(16)):
                row[i] = (
                    u1 * row[i]
                    + (u2 * row[i - 1] if i else 0)
                    + (u3 * z[0][i] if j else 0)
                ) // den
    end = defaultdict(int)
    for j, vec in enumerate(z):
        for i, prob in enumerate(vec):
            v = (1 + 2 * j) << i
            for y, m in pairs:
                count = prob * m // S
                if count:
                    end[v * y] += count
    local = envelope(up(cubic * third, S), sorted(end.items()))
    delta = F(params["delta_tail_num"], params["delta_tail_den"])
    cc = 1 / (1 - delta)
    tail = (
        4
        * cc
        * F(local, S)
        / (27 * delta**2 * 169 * (26 - F(7001, 1000) * cc) * params["pi_P1"] ** 2)
    )
    if savings is not None:
        from tail import sharpen

        savings.append(sharpen(tail, cc, extend=extend))
    return F(mid, S) + tail


def alternate_tail(params, rows, q, w, block, savings=None, extend=False):
    P = list(block.primes)
    count = COUNT - (len(P) - 11)
    ps = tilted.all_primes(10**7)
    require(
        ps[: len(P)] == P and ps[len(P) :] == [p for p, a, b in rows], "second sieve"
    )
    require((q, w) == tilted.old_block(params["K"], P), "independent initial law")
    total, m1, m3, old = tilted.biased_initial(P, w)
    require(total == q[-1], "weight identity")
    # The first size-biased product extends to the new horizon. Its
    # omitted multiplier tail is charged in full by the upper first moment.
    middle = tilted.mid(m1, rows[:count], rows[count:], old)
    coeff = tilted.cubic(m3, rows)
    delta = F(params["delta_tail_num"], params["delta_tail_den"])
    cc = 1 / (1 - delta)
    value = (
        4
        * cc
        * coeff
        / (27 * delta**2 * 169 * (26 - F(7001, 1000) * cc) * len(ps) ** 2)
    )
    if savings is not None:
        from tail import sharpen

        savings.append(sharpen(value, cc, extend=extend))
    return middle + value


def evaluate_extended(
    tmp,
    k,
    alternate=False,
    block=STANDARD,
    rate_path=None,
    *,
    savings=None,
    extend=False,
    joint_tables=False,
    families=False,
):
    skip = len(block.primes) - 11
    count = COUNT - skip
    params = c.copy()
    params["K"] = k
    require(10001 <= k <= 13000, "extended threshold")
    if rate_path is None:
        rate_path = HERE / f"schedule{k}.txt"
    rates = list(map(int, rate_path.read_text(encoding="ascii").split()))
    require(len(rates) == 21210 and all(0 < x < 500000 for x in rates), "rates")
    params["deltas_num"] = rates
    rows = list(schedule(params))
    elementary_checks(rows)
    require(sum(p <= LIMIT for p, _, _ in rows) == COUNT, "extended prime count")
    require(
        all(10**6 % b == 0 and 0 < 2 * a < b for p, a, b in rows[:COUNT]),
        "profile scale",
    )
    params["P0"] = list(block.primes)
    rows = rows[skip:]
    data = [a * (10**6 // b) for p, a, b in rows[:count]]
    (tmp / "deltas.txt").write_text(" ".join(map(str, data)), encoding="ascii")
    (tmp / "density.txt").write_text(
        str(int((1 << 60) * prod(F(p - 1, p) for p in block.odd)))
    )
    q, w = block.law(k)

    if joint_tables:
        require(
            block.last == 43
            and k in (12376, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398),
            "marked continuation",
        )
        (tmp / "targets.txt").write_text("15 21", encoding="ascii")

    def table(upper):
        program = compile_grid(
            tmp,
            alternate,
            upper,
            block,
            marked=joint_tables and upper,
            families=families,
        )
        lines = check_output([str(program), str(k)], cwd=tmp, text=True).splitlines()
        head, *values = [list(map(int, line.split())) for line in lines]
        if alternate:
            require(head.pop() > 0, "states")
        return head, values

    print(
        "Cutoff",
        k,
        "small primes",
        len(block.primes),
        "extended stages",
        count,
        "form",
        "discount" if alternate else "direct",
        flush=True,
    )
    from os import environ

    jobs = int(environ.get("C90_GRID_JOBS", "2"))
    require(jobs in (1, 2), "grid concurrency")
    with ThreadPoolExecutor(jobs) as pool:
        hi = pool.submit(table, True)
        lo = pool.submit(table, False)
        tail = (
            alternate_tail(params, rows, q, w, block, savings, extend)
            if alternate
            else direct_tail(params, w, rows, savings, extend)
        )
        print("Remainder upper", fmt(tail), flush=True)
        top, bot = hi.result(), lo.result()
    if families:
        from ideal_tables import read

        top, bot, d15, d21, restricted, one = read(top, bot, block)
        return block.tables(k, top, bot, tail), d15, d21, restricted, one
    if joint_tables:
        from mark_table import split

        top, d15, d21 = split(top, block)
        return block.tables(k, top, bot, tail), d15, d21
    return block.tables(k, top, bot, tail)
