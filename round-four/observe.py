"""Read-only observations on the audited 10001 transfer.

All edits are confined to the per-run copy built by verify.stage. In particular
no PSD tests, source scores, price changes or charges are replaced.
"""

from fractions import Fraction as F
from pathlib import Path
import json

S = 1 << 60
TRACK = {}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def at_trit(value, large):
    TRACK["trit"] = value
    TRACK["emergency"] = large


def at_aux(t, simple, used, available, d, total, loss):
    require(
        t == 1 and simple and len(d) == 2 * len(used) == 16384, "first auxiliary mode"
    )
    floor = [max(0, u - a) for u, a in zip(used, available, strict=True)]
    require(sum(max(0, f - x) for f, x in zip(floor, d)) == loss, "auxiliary floor")
    TRACK["aux_floor"] = floor + [0] * len(floor)
    TRACK["aux_total"] = total
    TRACK["aux_loss"] = loss


def at_floor(floors, vacancy):
    # The v3 wrapper requests max(1, ceil(f_i)) in the price fit.
    TRACK["trit_floor"] = [x - 1 for x in floors]
    TRACK["trit_loss"] = vacancy


def at_binary(**kw):
    from ordered_bound import HORIZON

    for key in (
        "main",
        "fee",
        "loss",
        "extra",
        "gap",
        "cap",
        "first_cap",
        "Rcost",
        "unthinned",
        "by_depth",
        "price_three",
    ):
        TRACK[key] = kw[key]
    sec = kw["secants"]
    aux = kw["contrast_proof"]
    palette = kw["palette"]
    require(
        aux.done and aux.first_only and palette.valid and palette.inside == "coupled",
        "profile",
    )
    require(
        kw["first_rate"] == F(9, 8)
        and kw["other_rate"] == 1
        and kw["exps"] == [0, 3, 5],
        "rank rule",
    )
    require(kw["K"] == 10001 and kw["uncovered"] == 0, "threshold")
    require(
        len(sec.fees) == 2 and all(a > 0 and b >= 0 for a, b in sec.weights),
        "intervals",
    )
    TRACK["pressure_fees"] = sec.fees
    TRACK["pressure_weights"] = sec.weights
    TRACK["cut"] = sec.cut
    TRACK["adjusted"] = aux.adjusted_bound
    TRACK["common"] = sum(sec.common)
    TRACK["replacement"] = kw["tables"][-1] - HORIZON
    TRACK["extra_labels"] = sum(palette.parity[0]) + 2 * sum(
        h for i, j, h in palette.parity[1]
    )
    TRACK["pos_delta"] = [
        2 * sum(max(h, 0) for i, j, h in row) for row in palette.layers
    ]
    TRACK["net_delta"] = [2 * sum(h for i, j, h in row) for row in palette.layers]
    TRACK["B"] = kw["B"]
    TRACK["B_adjusted"] = kw["B_adjusted"]


def at_laws(
    folder,
    block,
    q,
    z,
    z_first,
    links,
    a,
    layers,
    amounts,
    cuts,
    marks,
    capacity,
    limits,
):
    # Record the original contact coefficients only; a positive price
    # enters the full comparison at its minimum depth exactly once.
    rows = [
        block.pool.old,
        block.pool.later,
        q,
        z,
        z_first,
        links,
        layers,
        amounts,
        cuts,
        marks,
        capacity,
        limits,
    ]
    with (folder / "laws.json").open("w") as fp:
        json.dump(rows, fp, separators=(",", ":"))
    with (folder / "contacts.txt").open("w") as fp:
        for t, line in enumerate(a):
            for (i, j), h in line.items():
                fp.write(f"{t} {i} {j} {h}\n")


def store(folder):
    def encode(q):
        if isinstance(q, (list, tuple)):
            return [encode(x) for x in q]
        if isinstance(q, dict):
            return {k: encode(x) for k, x in q.items()}
        if isinstance(q, F):
            return ["rat", format(q.numerator, "x"), format(q.denominator, "x")]
        require(isinstance(q, int), "integer or rational expected")
        return q

    (folder / "record.json").write_text(
        json.dumps(encode(TRACK), sort_keys=True, separators=(",", ":")) + "\n",
        encoding="ascii",
    )


def load(folder):
    def decode(k):
        if isinstance(k, list):
            if k and k[0] == "rat":
                return F(int(k[1], 16), int(k[2], 16))
            return [decode(x) for x in k]
        if isinstance(k, dict):
            return {a: decode(b) for a, b in k.items()}
        require(isinstance(k, int), "unexpected value")
        return k

    return decode(json.loads((folder / "record.json").read_text(encoding="ascii")))


def replace(path, old, new):
    raw = path.read_text()
    require(raw.count(old) == 1, f"Unexpected v3 text in {path.name} at {old}")
    path.write_text(raw.replace(old, new))


def install(d):
    replace(
        d / "inheritance.py",
        "    return deduction, cap, actualdiag, matrix",
        """    from observe import at_floor
    at_floor(floor_diag, vacancy)
    return deduction, cap, actualdiag, matrix""",
    )
    replace(
        d / "deeper.py",
        "        return min(value, large) + missing, reserved",
        """        from observe import at_trit
        at_trit(value, large)
        return min(value, large) + missing, reserved""",
    )
    replace(
        d / "contrast_budget.py",
        "    net = F(total - sum(d) - loss, S)",
        """    from observe import at_aux
    at_aux(t, simple, used, available, d, total, loss)
    net = F(total - sum(d) - loss, S)""",
    )
    replace(
        d / "haar.py",
        "    for t, i, j, h in prices:\n        if t:",
        """    unthinned = [0]*D
    for t, i, j, h in prices:
        unthinned[t] += 2*h
        if t:""",
    )
    replace(
        d / "haar.py",
        "    main = 2 * sum(sum(v.values()) for v in a)",
        """    by_depth = [2*sum(v.values()) for v in a]
    price_three = sum(2*h for (i,j),h in a[0].items() if j>=M)
    main = 2 * sum(sum(v.values()) for v in a)""",
    )
    replace(
        d / "haar.py",
        "    return F(main - fee - loss, S) - Rcost + extra, gap",
        """    from observe import at_binary, at_laws
    at_laws(tmp,block,q,z,z_first,links,a,palette.layers, palette.parity[0], palette.parity[1],
            secants.payments.marked.bills, budget, limits)
    at_binary(main=main, fee=fee, loss=loss, extra=extra, gap=gap, cap=cap,
              Rcost=Rcost, first_cap=first_cap, secants=secants, contrast_proof=contrast_proof,
              palette=palette, first_rate=first_rate, other_rate=other_rate, exps=exps,
              K=K, uncovered=uncovered, tables=tables, unthinned=unthinned, by_depth=by_depth,
              price_three=price_three, B=sum(z), B_adjusted=sum(z_first))
    return F(main - fee - loss, S) - Rcost + extra, gap""",
    )
