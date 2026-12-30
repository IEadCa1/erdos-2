"""Replace a down-set of divisors by one chain of the same cardinality.

The proxy is used only on an individual completed root. It need not be
a coordinate projection of an actual cover. See CHAINS.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from axis_prices import END, SCALE, TAIL, K, least, setup
from baseline import HERE, UPSTREAM, build, fmt, require, sub
from extended import change
from initial import STANDARD
from spread import mask, old_multiples


def avoidance(b):
    """Remove every old multiple of b before forming any ratio."""
    require(2 <= b <= 1000 and mask(b) is not None, "initial group")
    odd, even = STANDARD.masses(K, 0)
    w = [
        x - y
        for x, y in zip((v for pair in zip(odd, even) for v in pair), old_multiples(b))
    ]
    require(len(w) == 2048 and min(w) >= 0, "old allowances")
    q = [F(1)] * 2048
    for s in range(1, 2048):
        bit = s & -s
        a = s ^ bit
        q[s] = q[a] - sum(w[v | bit] * q[a ^ v] for v in sub(a))
    require(min(q) > 0, "avoidance")
    W = []
    for t in range(2048):
        u = 2047 ^ t
        value = q[u]
        miss = F(1)
        for j, p in enumerate(STANDARD.primes):
            if t >> j & 1:
                break
            miss *= F(p - 1, p)
            value -= (q[u ^ (1 << j)] - q[u]) / (p * miss)
        W.append(value)
    require(min(W) > 0 and max(W) <= 1, "chain weights")
    return q, W


def sources(enlarged):
    direct = (UPSTREAM / "tower.cpp").read_text()
    discount = (UPSTREAM / "discount.cpp").read_text()
    interface = (HERE / "alternate.cpp").read_text()
    if enlarged:
        direct = change(
            direct,
            [
                ("if(i>=37)", "if(i>=41)", 1),
                ("listp.size()==21210", "listp.size()==21209", 1),
                ("[E+1][1024]", "[E+1][2048]", 2),
                ("p<=31)density", "p<=37)density", 1),
                ("odd(10,1,1", "odd(11,1,1", 1),
                ("int m=0;m<1024", "int m=0;m<2048", 1),
            ],
        )
        discount = change(
            discount, [("p<37", "p<41", 1), ("P.size()==21210", "P.size()==21209", 1)]
        )
        interface = change(
            interface,
            [("[1024]", "[2048]", 2), ("j<11", "j<12", 1), ("i<1024", "i<2048", 1)],
        )
    return direct, discount, interface


def compiled(folder, alternate, enlarged=False):
    direct, discount, interface = sources(enlarged)
    extra = (HERE / "chain.hpp").read_text(encoding="ascii")
    if enlarged:
        extra = change(
            extra,
            [
                ("1024", "2048", 2),
                ("p<=31", "p<=37", 1),
                ("23,29,31}", "23,29,31,37}", 1),
            ],
        )
    if alternate:
        source = change(
            interface,
            [
                (
                    '#include "../../dyadic/proofs/discount.cpp"',
                    discount,
                    1,
                ),
                ("void tabulate(", extra + "\nvoid tabulate(", 1),
                ("L mass=density/n;", "L mass=density/n; array<I,29> prior{};", 1),
                (
                    "if(below)sub[supp][e]+=(linear-value)*mass;",
                    "prior[e]=linear-value; if(below)sub[supp][e]+=prior[e]*mass;",
                    1,
                ),
                (
                    "for(int j=start;j<" + ("12" if enlarged else "11") + ";++j){",
                    "chain::collect(n,h,supp,oldmask,ds,mass,prior); for(int j=start;j<"
                    + ("12" if enlarged else "11")
                    + ";++j){",
                    1,
                ),
                (
                    "void run(){\n    init();cutoffs();",
                    "void run(){\n    init();cutoffs();chain::begin_groups();",
                    1,
                ),
                (
                    "comparison::run();",
                    "comparison::run();comparison::chain::finish();",
                    1,
                ),
            ],
        )
        flags = ["-DUPPER_PRICE", "-DCHAIN_ALTERNATE", "-Wno-return-type"]
    else:
        source = change(
            direct,
            [
                ("int visited=0;", extra + "\nint visited=0;", 1),
                ("L m=density/n;", "L m=density/n;array<I,29> prior{};", 1),
                (
                    "if(!lo)pay[e][supp]+=m*max(I(0),I(M.slope)*h-value);",
                    "prior[e]=max(I(0),I(M.slope)*h-value); if(!lo)pay[e][supp]+=m*prior[e];",
                    1,
                ),
                (
                    "for(int i=start;i>=1;i--){",
                    "chain::collect(n,t,supp,word,divs,m,prior); for(int i=start;i>=1;i--){",
                    1,
                ),
                ("setup();cutoffs();", "setup();cutoffs();chain::begin_groups();", 1),
                (
                    'cout<<"\\n";\n    }\n}',
                    'cout<<"\\n";\n    }\n    chain::finish();\n}',
                    1,
                ),
            ],
        )
        flags = []
    code = folder / "chain.cpp"
    code.write_text(source, encoding="utf-8")
    return build(folder, "chains", code, flags)


def corrections(folder, alternate, targets, block=STANDARD):
    require(block.last in (31, 37), "chain block")
    require(
        len(set(targets)) == len(targets) and 0 < len(targets) <= 100,
        "requested groups",
    )
    (folder / "targets.txt").write_text(" ".join(map(str, targets)), encoding="ascii")
    exe = compiled(folder, alternate, block.last == 37)
    output = check_output([str(exe), str(K)], cwd=folder, text=True)
    lines = iter(output.splitlines())
    header = list(map(int, next(lines).split()))
    if alternate:
        require(header.pop() > 0, "complementary states")
    count, unit, slope, d, flag = header
    require(
        0 < count and unit == 10**11 and d == 28 and flag == 0 and slope > 0,
        "table header",
    )
    print("Nested old roots", count, "slope", slope, "groups", len(targets), flush=True)

    def rows(cols):
        a = [list(map(int, next(lines).split())) for _ in range(block.size)]
        require(all(len(row) == cols and min(row) >= 0 for row in a), "chain discounts")
        return a

    data = [row[29:] for row in rows(58)]
    moments = block.moments()
    for b in targets:
        require(int(next(lines)) == b, "chain index")
        out = []
        for mean, raw, delta in zip(moments, data, rows(29)):
            discount = [a + z for a, z in zip(raw, delta)]
            m0 = (mean * slope - discount[0]) / (2 * unit)
            m1 = (
                3 * mean * slope / 2
                - sum(F(y, 2 << j) for j, y in enumerate(discount) if j)
            ) / unit
            require(m0 >= 0 and m1 >= 0, "charge directions")
            out.extend((m0, m1))
        yield b, out
    require(next(lines, None) is None, "extra groups")


def cofactor_prices(rows):
    """Prices of t=m/b before multiplying by the off-support survival."""
    rate = {q: F(d, d - a) for q, a, d in rows if q <= END}
    simple = [F(1, t) for t in range(1, END + 1)]
    for p, cost in rate.items():
        for x in range(p, END + 1, p):
            simple[x - 1] *= cost
    masks = [0] * (END + 1)
    for j, p in enumerate(STANDARD.primes):
        for t in range(p, END + 1, p):
            masks[t] |= 1 << j
    last = max(F(21, 10) ** 2 / END, F(21, 10) ** 3 / (37 * 41 * 43))
    return simple, masks, -(-last * SCALE // 1)


def count(b, q, gap, raw):
    prices, masks, limit = raw
    bits = mask(b)
    w = [
        -(-prices[t - 1] * SCALE * q[2047 ^ (bits | masks[t])] // 1)
        for t in range((K - 1) // b + 1, END + 1)
    ]
    total = least(w, limit, b * gap)
    lift = least(w, limit, b * gap / 3) if b == 81 else None
    return total, lift


def compute(folder, alt, targets):
    Q, _, rows = setup(folder)
    raw = cofactor_prices(rows)
    ans = {}
    for b, costs in corrections(folder, alt, targets):
        q, W = avoidance(b)
        require(q[-1] >= Q[-1], "monotone avoidance")
        finite = sum(x * y for x, y in zip(costs, W))
        tail = TAIL * q[-1] / Q[-1]
        gap = q[-1] - finite - tail
        print(
            "Group",
            b,
            "survival",
            fmt(q[-1], False),
            "joint upper",
            fmt(finite),
            "residual lower",
            fmt(gap, False),
            flush=True,
        )
        total, lift = count(b, q, gap, raw)
        print("Multiple", b, "rows", total, flush=True)
        if b == 81:
            require(total >= 223 and lift >= 52, "fourth ternary digit")
            print("Ternary pairs", lift, "disjoint triples", (lift + 2) // 3)
        ans[b] = total
    return ans


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--alternate", action="store_true")
    flags = ap.parse_args()
    essential = [b for b in range(39, 79) if mask(b) is not None]
    extras = [80, 81, 84, 85, 87, 88, 91, 92, 93, 95, 98, 99, 100, 104]
    with TemporaryDirectory(prefix="c90-chain-") as td:
        result = compute(Path(td), flags.alternate, essential + extras)
        require(all(result[b] >= 140 for b in essential), "main smooth interval")
        require(all(result[b] > 0 for b in extras), "additional smooth groups")
        print("PASS under the divisor-chain comparison for initial multiples")
