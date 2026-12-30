"""Add two divisor families to a freshly instantiated joint grid.

The top run prints two extra discounts in addition to the earlier
one-dimensional chain comparison. The bottom run prints two lower costs
and a slice at ternary exponent one. See IDEAL_TABLES.md.
"""

from baseline import HERE, require
from extended import change
from mark_table import split


def insert(src, alternate, upper):
    header = (HERE / "ideal_lattice.hpp").read_text(encoding="ascii")
    lead = "#include <unordered_map>\n"
    if alternate:
        suffix = "comparison::chain::finish();" if upper else "comparison::run();"
        return lead + change(
            src,
            [
                ("void tabulate(", header + "\nvoid tabulate(", 1),
                ("L mass=density/n;", "L mass=density/n;array<I,29> full{};", 1),
                (
                    "gain[supp][e]+=value*mass;",
                    "full[e]=value;gain[supp][e]+=value*mass;",
                    1,
                ),
                (
                    "for(int j=start;j<14;++j){",
                    "ideals::collect(n,h,supp,oldmask,ds,mass,full);for(int j=start;j<14;++j){",
                    1,
                ),
                (
                    "void run(){\n    init();cutoffs();",
                    "void run(){\n    init();cutoffs();ideals::init_ideal();",
                    1,
                ),
                (
                    'grid.step(q);\n    }\n    ifstream f("density.txt");',
                    'grid.step(q);ideals::remember(i);\n    }\n    ifstream f("density.txt");',
                    1,
                ),
                (suffix, suffix + "comparison::ideals::finish();", 1),
            ],
        )
    suffix = "chain::finish();" if upper else 'cout<<"\\n";\n    }\n}'
    modified = (
        suffix + "ideals::finish();"
        if upper
        else 'cout<<"\\n";\n    }\n    ideals::finish();\n}'
    )
    return lead + change(
        src,
        [
            ("int visited=0;", header + "\nint visited=0;", 1),
            ("L m=density/n;", "L m=density/n;array<I,29> full{};", 1),
            ("sums[e][supp]+=m*value;", "full[e]=value;sums[e][supp]+=m*value;", 1),
            (
                "for(int i=start;i>=1;i--){",
                "ideals::collect(n,t,supp,word,divs,m,full);for(int i=start;i>=1;i--){",
                1,
            ),
            ("setup();cutoffs();", "setup();cutoffs();ideals::init_ideal();", 1),
            ("        M.prepend(q);", "        M.prepend(q);ideals::remember(i);", 1),
            (suffix, modified, 1),
        ],
    )


def read(top, bottom, block):
    n = block.size
    th, upper = top
    bh, lower = bottom
    require(
        n == 8192
        and block.last == 43
        and len(upper) == 5 * n + 4
        and len(lower) == 4 * n + 3,
        "joint families",
    )
    top, a, b = split((th, upper[: 3 * n + 2]), block)
    extra = []
    for side, data in enumerate((upper[3 * n + 2 :], lower[n:])):
        for j, mark in enumerate((15, 21, 3)[: 2 + side]):
            first = j * (n + 1)
            require(data[first] == [mark], "family index")
            lines = data[first + 1 : first + 1 + n]
            bits = {3: 1, 15: 3, 21: 5}[mark]
            require(
                all(
                    len(row) == 29
                    and min(row) >= 0
                    and (k & bits == bits or not any(row))
                    for k, row in enumerate(lines)
                ),
                "divisor support",
            )
            extra.append(lines)
    c, d, r, s, one = extra

    def tighten(p, q):
        return [[max(x, y) for x, y in zip(f, g)] for f, g in zip(p, q)]

    print(
        "Restricted output tables",
        n,
        "masks, two joint omissions and the first trit",
        flush=True,
    )
    return top, (bh, lower[:n]), tighten(a, c), tighten(b, d), (r, s), (bh, one)
