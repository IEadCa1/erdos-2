"""Add upper tables omitting all multiples of 15 or 21 individually.

The down-set is evaluated using the same finite continuation as the
unmodified table. The input weights are always the original root masses.
"""

from baseline import HERE
from extended import change


def add_columns(source, alternate):
    ext = change(
        (HERE / "chain.hpp").read_text(encoding="ascii"),
        [
            ("1024", "8192", 2),
            ("p<=31", "p<=43", 1),
            ("23,29,31}", "23,29,31,37,41,43}", 1),
            ("100000000000LL", "10000000000000LL", 1),
            ("constexpr int limit_e = 18;", "constexpr int limit_e = 24;", 1),
        ],
    )
    if alternate:
        return change(
            source,
            [
                ("void tabulate(", ext + "\nvoid tabulate(", 1),
                ("L mass=density/n;", "L mass=density/n; array<I,29> prior{};", 1),
                (
                    "if(below)sub[supp][e]+=(linear-value)*mass;",
                    "prior[e]=linear-value; if(below)sub[supp][e]+=prior[e]*mass;",
                    1,
                ),
                (
                    "for(int j=start;j<14;++j){",
                    "chain::collect(n,h,supp,oldmask,ds,mass,prior); for(int j=start;j<14;++j){",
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
    return change(
        source,
        [
            ("int visited=0;", ext + "\nint visited=0;", 1),
            ("L m=density/n;", "L m=density/n; array<I,29> prior{};", 1),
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


def split(top, block):
    from baseline import require

    head, rows = top
    n = block.size
    require(
        len(head) == 5
        and head[1] == 10**11
        and head[3:] == [28, 0]
        and len(rows) == 3 * n + 2
        and rows[n] == [15]
        and rows[2 * n + 1] == [21],
        "two omitted divisor classes",
    )
    first, second = rows[n + 1 : 2 * n + 1], rows[2 * n + 2 :]
    for b, d in [(15, first), (21, second)]:
        require(all(len(a) == 29 and min(a) >= 0 for a in d), "chain discounts")
        need = 3 if b == 15 else 5
        require(
            all(not any(a) for i, a in enumerate(d) if i & need != need),
            "no discount without both primes",
        )
        print("Additional root discounts at", b, sum(sum(x > 0 for x in r) for r in d))
    return (head, rows[:n]), first, second
