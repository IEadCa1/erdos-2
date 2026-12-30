"""Read back the additional scans, column bounds, and full seven-form tests."""

import re
from fractions import Fraction as F

from latest import format_rows, load, need, quad, value

BASE_ROWS = [
    ("Charged gap, upper", "缺口上界", "Charged gap upper "),
    ("Deductions, lower", "总扣减下界", "Charged gap upper [0-9.]+ deduction lower "),
    ("Endpoint, upper", "终值上界", "Final endpoint upper "),
    ("Separation, lower", "余量下界", "Final separation lower "),
]
MARK = [
    ("Payment at 15", "含 3 和 5 的联合价格", "Joint column payment lower "),
    (
        "Payment at 21",
        "含 3 和 7 的联合价格",
        "Seventh mark before changes at 5 and 7 ",
    ),
]
TRIT = ("Net trit term, lower", "三色项净扣减下界", "Net ternary gain lower ")
RANK = ("Rank fee, upper", "平衡费用上界", "Improved rank charge upper ")
DEEP = ("Reversal, lower", "倒序扣减下界", "Deep binary-free price lower ")

SPECS = [
    ("Families", "families12421", 12420, 16384, [TRIT, RANK]),
    ("Levels", "levels12414", 12413, 16384, [TRIT, RANK]),
    ("Bridge", "joint15-12401", 12400, 16384, [MARK[0], TRIT, RANK]),
    ("Parity", "parity12398", 12397, 18432, MARK + [TRIT, RANK]),
    ("Reverse", "reverse12397", 12396, 18432, [DEEP, TRIT, RANK]),
    (
        "Current",
        "coherent12394",
        12393,
        18433,
        MARK
        + [
            DEEP,
            TRIT,
            ("Shared rank, upper", "共同平衡费上界", "combined rank upper "),
        ],
    ),
]


def budgets():
    data = [load("margin-band" + s) for s in ("", "-alt")]
    out = []
    for m, p in ((12396, 1033), (12395, 67), (12394, 6197)):
        a = [value(log, f"Boundary {m} insert upper ") for log in data]
        out.append(f"{m} & {p} & {a[0]} & {a[1]}" + r"\\")
    for s in data:
        need("excess upper -0.0000091433242200" in s, "column interval")
    scans = [load("box-prices" + s) for s in ("", "-alt")]
    rows = []
    for first, budget in [
        (12394, 35),
        (12391, 128),
        (12385, 245),
        (12377, 412),
        (12372, 612),
        (12362, 1060),
    ]:
        sets = []
        for log in scans:
            bs = re.search(r"Divisor boxes ([0-9 ]+)", log)
            s = re.search(
                f"Minimum {first} agreement 4 pairs " + r"(\d+) boxes ([0-9 ]+)", log
            )
            need(bs and s, "divisor row")
            table = dict(
                zip(map(int, bs[1].split()), map(int, s[2].split()), strict=True)
            )
            sets.append((int(s[1]), table[4], table[6], table[60]))
        common = list(map(min, zip(*sets)))
        need(
            first != 12391 or common == [3303469, 58269, 33421, 310], "interior counts"
        )
        for log in data:
            residual = re.search(
                f"Boundary {first} (?:insert|delete) upper [0-9.]+ cumulative [0-9.]+ residual ([0-9.]+)",
                log,
            )
            need(residual and F(residual[1]) < F(budget, 10**6), "budget")
        rows.append(
            " & ".join(
                [str(first), str(budget)]
                + [f"{v:,}".replace(",", r"\,") for v in common]
            )
            + r"\\"
        )
    return {"InsertionData":"\n".join(out),"BoxData":"\n".join(rows)}


def results():
    fields = budgets()
    for name, stem, bound, dim, extra in SPECS:
        records = quad(stem, "caps", tsize=10158, firstsize=dim)
        for log, suffix in zip(records, ("Direct", "Alt")):
            need(log.splitlines()[-1].endswith("C90 <= " + str(bound)), "cutoff")
            fields[name + suffix] = value(log, "Final endpoint upper ")
            if name == "Reverse":
                need(
                    F(value(log, "Final separation lower ")) >= F(14, 10**6),
                    "starting margin",
                )
                need(
                    F(value(log, "Improved rank charge upper ")) >= F(69, 10**6),
                    "rank baseline",
                )
                need(
                    F(value(log, "Refined balance upper ")) <= F(1134, 10**5),
                    "unadjusted",
                )
                need(
                    F(value(log, "largest reserve ")) <= F(1, 100), "withheld transfer"
                )
                for i, v in enumerate([5730, 679, 1720], 1):
                    price = value(
                        log, f"Auxiliary contrast {i} .* net before rank lower "
                    )
                    need(F(price) >= F(v, 10**6), "surviving contrast")
            if name == "Current":
                fields["Result" + suffix] = fields[name + suffix]
                fields["ResultUpper"] = f"{bound:,}".replace(",", r"\,")
                fields["ResultFirst"] = f"{bound + 1:,}".replace(",", r"\,")
                need(
                    "Shared first matrix, order 18433" in log
                    and "raw parity multiplier 1/4" in log,
                    "new positive border",
                )
        for k, tag in enumerate(("", "Zh")):
            fields[tag + name + "Data"] = format_rows(extra + BASE_ROWS, records, k)
    return fields


def two_intervals(stem="intervals12391", minimum=12391, *, preview=False):
    """Require both recurrences and both eliminations for the two-interval test."""
    out = []
    for alt in ("", "-alt"):
        paths = (stem + alt + "-panel", stem + alt + "-dense")
        runs = [load(t) for t in (paths[:1] if preview else paths)]
        record = None
        for log in runs:
            need(log.splitlines()[-1].endswith("C90 <= " + str(minimum - 1)), "intervals cutoff")
            pivots = [int(t) for t in re.findall(r"positive integer lower pivots (\d+),", log)]
            need(pivots == [10158,16384,18433,16384,16384,18433], "interval forms")
            need(log.count("Pressure contacts ") == 2, "retained prices")
            line = re.search(r"Four possible cutoffs (\d+) full (\d+) moved (\d+)", log)
            need(line and 0<int(line[3])<=int(line[2])==int(line[1]), "cost of extensions")
            p=value(log,"Interval 1 endpoints 0.0000000000000000 ")
            q=value(log,"Interval 2 endpoints "+re.escape(p)+" ")
            need(F(p)==F(17,4000) and F(q)==F(value(log,"New simultaneous contrast caps upper ")), "endpoints")
            g=F(value(log,"Charged gap upper "))
            a=F(value(log,"Charged gap upper [0-9.]+ deduction lower "))
            b=F(value(log,"Final endpoint upper "))
            need(0<1-b==F(value(log,"Final separation lower ")) and 0<=1+g-a-b<=F(2,10**16),"separation")
            if record is None:
                record=(g,a,b,q)
            else:
                need(record==(g,a,b,q),"interval panels and full ranks")
        out.append(runs[0])
    labels=[DEEP,TRIT,("Parity cap", "奇偶差上界","New simultaneous contrast caps upper "),*BASE_ROWS]
    fields={"ResultDirect":value(out[0],"Final endpoint upper "),"ResultAlt":value(out[1],"Final endpoint upper "),
            "ResultUpper":f"{minimum-1:,}".replace(",",r"\,"),"ResultFirst":f"{minimum:,}".replace(",",r"\,")}
    for k,tag in enumerate(("","Zh")):
        fields[tag+"IntervalData"]=format_rows(labels,out,k)
    return fields


def active_numbers():
    """Read two distinct row tests and verify integer endpoints from the printed bounds."""
    log = load("active-count")
    need(log == load("active-count-clang"), "cross-compiler row tests")
    need("Cutoff 10001 small primes 11" in log, "row threshold")
    need("Active labels 8192 contacts [607712, 308069, 88550] clipped 0" in log, "row prices")
    need(re.findall(r"positive integer lower pivots (\d+),", log)==["8192"]*3, "row forms")
    need("Smooth roots 4326835 divisor counts 809" in log and "Layers 60227 end 749993" in log, "row range")
    rows=re.findall(r"Rough degree (\d+) integer (\d+) cumulative (\d+)",log)
    need(len(rows)==17,"degree count")
    subtotal=0
    costs={}
    for i,(d,x,y) in enumerate(rows):
        subtotal+=int(x)
        need(int(d)==19-i and int(y)==subtotal,"subtotals")
        costs[int(d)]=subtotal
    gain=re.findall(r"Net active saving units (\d+) lower ([0-9.]+)",log)
    counts=re.findall(r"Actual row condition at degree (\d+) price lower ([0-9.]+) required moduli at least (\d+)",log)
    need(len(counts)==len(gain)==2,"row columns")
    fields={"ActiveBalance":value(log,"remaining upper "),
            "ActiveEndpoint":value(log,"Endpoint upper at ten trillion "),
            "ActiveScalar":value(log,"Active scalar upper "),
            "ActiveInflation":value(log,"error upper [0-9.]+ scale ")}
    for name,(d,v,n),(s,w) in zip(("Three","Four"),counts,gain,strict=True):
        price=costs[int(d)]
        margin=F(price+int(s),1<<60)-F(fields["ActiveBalance"])
        a=int(n)
        need((a-1)**2<margin**2*(1<<101)<=a**2 and margin>0,"row square roots")
        need(F(v)<=F(price,1<<60)<F(v)+F(1,10**16) and F(w)<=F(int(s),1<<60)<F(w)+F(1,10**16),"directed display")
        fields["ActiveRows"+name]=f"{a:,}".replace(",", r"\,")
        fields["ActiveCharge"+name]=str(price)
        fields["ActiveSaving"+name]=s
    need(int(counts[0][2])>12*10**12 and F(fields["ActiveEndpoint"])<1,"twelve trillion")
    return fields
