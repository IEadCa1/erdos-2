"""Force simultaneous membership of every modulus in m times the divisors of B."""

from fractions import Fraction as F
from math import gcd, prod
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, P, S, build, fmt, require
from census import profile
from extended import LIMIT, change, evaluate_extended
from initial import STANDARD
from joint_count import upper
from three_active import check_matrix, issue, lower

FORMS = ((5, 1, 0), (2, 2, 0), (3, 2, 1), (2, 3, 1), (3, 1, 2), (1, 1, 3), (1, 4, 1))
START = 10001
STOP = 120000


def add_packets(core):
    # Only the temporary copy is extended. The original upper table is
    # also printed and compared with the independent preceding call.
    header = (HERE / "divisor_packets.hpp").read_text(encoding="ascii")
    source = change(
        core,
        [
            (
                "int main(int argc,char**argv){",
                header + "\nint main(int argc,char**argv){",
                1,
            ),
            ("setup();cutoffs();", "setup();cutoffs();packets::setup0();", 1),
            ("        M.prepend(q);", "        M.prepend(q);packets::remember(i);", 1),
        ],
    )
    require(source.rstrip().endswith('cout<<"\\n";\n    }\n}'), "upper table ending")
    return (
        "#include <unordered_map>\n"
        + source.rstrip()[:-1]
        + "    packets::finish();\n}\n"
    )


def full_costs(rows):
    # The envelope on a base is the product of the rough prime rates divided
    # by the base. Each prime is used only once even at higher exponents.
    w = [F(1)] * STOP
    present = [False] * STOP
    first = []
    for p, a, b in rows:
        if p > LIMIT:
            break
        require(0 < 2 * a < b and p >= 37, "rough rate")
        if len(first) < 4:
            first.append(p)
        if p >= STOP:
            continue
        c = F(b, b - a)
        for m in range(p, STOP, p):
            w[m] *= c
            present[m] = True
    require(first == [37, 41, 43, 47], "tail product")
    # With four or more different rough primes, adding a further prime
    # reduces the product x 2 / modulus.
    tail = max(F(8, STOP), F(16, prod(first)))
    charges = [
        (w[m] / m, m) for m in range(START, STOP) if present[m] and w[m] > tail * m
    ]
    charges.sort(reverse=True)
    return charges, tail


def count(total, charges, tail, modulus):
    if total <= 0:
        return 0
    acc = F()
    n = 0
    for cost, m in charges:
        if gcd(m, modulus) != 1:
            continue
        acc += cost
        n += 1
        if acc >= total:
            return n
    return n + int(-(-(total - acc) // tail))


def show(rows, proof, base):
    charges, tail = full_costs(rows)
    print("Listed base prices", len(charges), "remaining bound", fmt(tail))
    require(len(proof) == len(FORMS), "all shapes")
    for (x, y, z), row in zip(FORMS, proof, strict=True):
        i, j, k, v = map(int, row.split())
        require((i, j, k) == (x, y, z) and 0 < v < S, "shape specification")
        lengths = [x, y, max(1, z)]
        count_inside = prod(lengths)
        D = prod(p ** (t - 1) for p, t in zip((2, 3, 5), lengths))
        coprime = D if not z else 1
        fac = (
            F(1)
            if not z
            else prod(
                F((p - 1) * p ** (t - 1), p**t - 1) for p, t in zip((2, 3, 5), lengths)
            )
        )
        require(D >= 4 and count_inside >= 3 and 0 < fac <= 1, "divisor box")
        delta = F(v, S) - base
        require(delta > 0, "exclusion has positive separation")
        need = delta * D / fac
        num = count(need, charges, tail, coprime)
        require(num > 0, "positive packets")
        pack = num if not z else (num + count_inside - 1) // count_inside
        print(
            "Divisor set",
            D,
            "coprime to",
            coprime,
            "credit units",
            v,
            "margin lower",
            fmt(delta, False),
            "base mass lower",
            fmt(need, False),
            "bases",
            num,
            "disjoint",
            pack,
            flush=True,
        )
    print("PASS divisor packets in the original list at minimum 10001")


def run(folder):
    params, rows = profile()
    path = folder / "control.txt"
    path.write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    t = evaluate_extended(folder, START, False, STANDARD, path)
    p, eps, e, w = issue(folder, t)
    check_matrix(folder)
    base = upper(t, w) - lower(p, eps, e)
    print("Joint allowance upper", fmt(base), flush=True)
    eta = prod(F(r - 1, r) for r in P)
    require(len(w) == 5120 and min(w) > 0, "weights")
    (folder / "packet-weights.txt").write_text(
        " ".join(str(int(S * eta * min(v, 1))) for v in w), encoding="ascii"
    )
    core = (folder / "high.cpp").read_text()
    source = folder / "packets.cpp"
    source.write_text(add_packets(core))
    prog = build(folder, "packets", source)
    text = check_output([str(prog), str(START)], cwd=folder, text=True).splitlines()
    top0, top1 = t[2]
    require(
        list(map(int, text[0].split())) == list(top0)
        and [list(map(int, l.split())) for l in text[1 : 1 + len(top1)]] == list(top1),
        "unchanged complete upper",
    )
    last = text[1 + len(top1) :]
    require(last[0] == "Packets 118599 1218 7", "short lists and shapes")
    print(last[0])
    show(rows, last[1:], base)


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-divisor-packets-") as temp:
        run(Path(temp))
