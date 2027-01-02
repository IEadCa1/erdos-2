"""Depth-independent verifier for the signed prefix forms.

The prefix lengths t=1,...,D use a common price for every retained edge.
All arithmetic is exact or one-sided. No optimizer executes on replay.
"""

import gzip
import os
import subprocess
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline import HERE, UPSTREAM, S, T, build, fmt, prod, require, sub
from contrast import refine
from initial import LARGER, STANDARD


def group_tables(K, D, tables, block=STANDARD):
    N, O = block.size, block.odd
    (gap, base, _, tab), bounds, top, bottom, _ = tables
    Q = block.law(K)[0]
    W = Q[::2][::-1]
    ceiling = int(F(int((1 - base / Q[-1]) * 10000), 10000) * S)
    require(0 < F(ceiling, S) <= 1 - base / Q[-1], "coefficient")
    masses = block.masses(K, D)[1:]
    u = [int(x * S) for row in masses for x in row]
    q = [int(x * y * S) for row in masses for x, y in zip(row, W)]
    require(0 <= Q[-2] - Q[-1] - F(sum(q), S) < F(len(q), S), "old mass")
    (_, s, slope, e, _), hi = top
    lo = bottom[1]
    low = [[F(row[d], 10**12 << d) for row in tab] for d in range(1, D + 1)]
    low.append(
        [max(F(0), F(tab[i][0], 10**12) - sum(r[i] for r in low)) for i in range(N)]
    )
    high = [[] for _ in range(D + 1)]
    for i in range(N):
        m = prod(
            (
                F(2 * p - 1, p * (p - 1)) if i >> j & 1 else F(p - 1, p)
                for j, p in enumerate(O)
            ),
            start=F(1),
        )
        for d in range(1, D + 1):
            high[d - 1].append(
                (slope * m * (d + 1) - hi[i][e + 1 + d] - lo[i][d - 1]) / (s << d)
            )
        high[-1].append(bounds[N + i] - sum(x[i] for x in low[1:D]))
    a, b = [x for row in low for x in row], [x for row in high for x in row]
    M = len(q)
    require(
        len(a) == len(b) == M and all(0 <= x <= y for x, y in zip(a, b)), "group prices"
    )
    links = []
    for i, x in enumerate(a):
        for j, p in enumerate(O):
            if i >> j & 1:
                continue
            index = i | (1 << j)
            if x and a[index]:
                r = int(x * T / ((p - 1) * b[index]))
                require(0 <= r <= T, "link order")
                if 0 < r < T:
                    links.append((M + i, M + index, r))
    f = [int(x * S) for x in a]
    later = [int(x * W[i % N]) for i, x in enumerate(f)]
    return ceiling, u, q, f, later, links, gap


def old_entry(i, j, same, ceiling, u, q, budget, local):
    if local is not None:
        left = q[i] * u[j] * (local.ceiling[j] - budget[j])
        if same:
            left = max(left, q[j] * u[i] * (local.ceiling[i] - budget[i]))
        return left // (2 * S * S)
    if same:
        return (
            q[i] * u[j] * (ceiling - budget[j]) + q[j] * u[i] * (ceiling - budget[i])
        ) // (4 * S * S)
    return q[i] * u[j] * (ceiling - budget[j]) // (2 * S * S)


def capacities(D, ceiling, u, q, f, budget, block=STANDARD, transfer=None, local=None):
    """Emit (level, left, right, off-diagonal cap) with levels starting at 0."""
    N, Z = block.size, block.full
    M = (D + 1) * N
    limits = local.ceiling if local else [ceiling] * M
    require(
        len(budget) == len(limits) == M
        and all(0 <= v <= a for v, a in zip(budget, limits)),
        "reserves",
    )
    for t in range(D):
        for i in range(t * N, (t + 1) * N):
            for j in sub(Z ^ (i & Z)):
                for k in range(t * N + j, M, N):
                    if i >= k:
                        continue
                    v = old_entry(i, k, k // N == t, ceiling, u, q, budget, local)
                    if v:
                        yield t, i, k, v
                for k in range(t * N + j, M, N):
                    v = q[i] * f[k] // (2 * S)
                    if transfer is not None:
                        v = transfer.price(i, k, v)
                    if v:
                        yield t, i, M + k, v
                for k in range((t + 1) * N + j, M, N):
                    v = q[k] * f[i] // (2 * S)
                    if transfer is not None:
                        v = transfer.price(k, i, v)
                    if v:
                        yield t, k, M + i, v


def read(path, block=STANDARD):
    N = block.width
    with gzip.open(path, "rt", encoding="ascii") as fp:
        header = fp.readline().split()
        require(
            len(header) == 3
            and header[0] in ("C90-Haar-1", "C90-Haar-2", "C90-Haar-3", "C90-Haar-4"),
            "format",
        )
        K, D = map(int, header[1:])
        require(10001 <= K <= 13000 and 1 <= D <= 7, "domain")
        M = (D + 1) * N
        n = 2 * M
        require(n <= (20480 if block.pool else 16384), "matrix size")

        def row(length=None):
            v = list(map(int, fp.readline().split()))
            require(length is None or len(v) == length, "record length")
            return v

        def count():
            (a,) = row(1)
            require(0 <= a <= 8000000, "count")
            return a

        budget = row(M)
        exps = row(D)
        require(all(0 <= x <= 16 for x in exps), "balance multiplier")
        retain = [{} for _ in range(D)]
        for t in range(1, D):
            for _ in range(count()):
                i, j, h = row(3)
                require(
                    0 <= i < j < n and 0 < h < S and (i, j) not in retain[t],
                    "retained entry",
                )
                retain[t][i, j] = h
        proofs = []
        for _ in range(D):
            d = row()
            require(
                n <= len(d) <= n + len(block.odd) * M // 2
                and all(0 <= v < S for v in d),
                "auxiliary prices",
            )
            cuts = []
            for _ in range(count()):
                i, j, k, x, y, h = row(6)
                require(
                    0 <= i < j < k < len(d) and abs(x) == abs(y) == 1 and 0 < h < S,
                    "triple",
                )
                cuts.append((i, j, k, x, y, h))
            proofs.append((d, cuts))
        siblings = []
        if header[0] in ("C90-Haar-2", "C90-Haar-3", "C90-Haar-4"):
            for _ in range(count()):
                i, j, t, s, h = row(5)
                require(
                    0 <= i <= j < len(proofs[0][0])
                    and (
                        i < j or (header[0] in ("C90-Haar-3", "C90-Haar-4") and s == -1)
                    )
                    and 1 <= t < D
                    and abs(s) == 1
                    and 0 < h < S,
                    "sibling record",
                )
                siblings.append((i, j, t, s, h))
        if header[0] in ("C90-Haar-3", "C90-Haar-4"):
            for _ in range(count()):
                i, j, k, edge, x, y, h = row(7)
                require(
                    D >= 3
                    and 0 <= i < j < k < len(proofs[0][0])
                    and 0 <= edge < 3
                    and abs(x) == abs(y) == 1
                    and 0 < h < S,
                    "three-level record",
                )
                siblings.append((i, j, k, edge, x, y, h))
        if header[0] == "C90-Haar-4":
            from quadruples import four_cuts

            patterns = four_cuts()
            for _ in range(count()):
                i, j, k, m, l, r, p, h = row(8)
                require(
                    0 <= i < j < k < m < len(proofs[0][0])
                    and 0 <= l < r < D
                    and 0 <= p < len(patterns)
                    and 0 < h < S,
                    "four-word record",
                )
                siblings.append((i, j, k, m, l, r, p, h))
        require(not fp.read().strip(), "trailing data")
    return K, D, budget, exps, retain, proofs, siblings


def outer(matrix, diag, h, xi, xj, paired):
    """Add h*x*x^T, or h*(x*y^T+y*x^T), rounding down in PSD order."""
    a, d = xi
    b, e = xj
    den = d * e
    require(den > 0, "singular residual")
    for i, v in a:
        for j, w in b:
            if i == j:
                diag[i] += ((2 if paired else 1) * h * v * w) // den
            elif paired or i < j:
                z, r = divmod(h * v * w, den)
                matrix[min(i, j), max(i, j)] += z
                if r:
                    diag[i] -= 1
                    diag[j] -= 1


def geometry(
    K,
    D,
    tables,
    budget,
    block=STANDARD,
    transport=None,
    with_three=False,
    trim=False,
    retained=None,
    uncovered=F(0),
    first_three=False,
    palette=None,
):
    """Construct the full price capacities before selecting the eligible edges.
    A search may propose clipped reserves. Verification always uses exactly
    the submitted reserves and checks them before its first pair is yielded.
    """
    N = block.size
    ceiling, u, q, f, y, links, gap = group_tables(K, D, tables, block)
    M = len(q)
    transfer = local = None
    extra = F(0)
    if transport in (
        "mixed",
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        from mixed_axes import Mixed

        require(
            not with_three, "mixed pricing already contains the ternary contribution"
        )
        if transport in ("five-edges", "seven", "seven-deep", "allocated", "all-odd"):
            from fifth import FiveEdges, five_credit

            transfer = local = FiveEdges(K, D, tables, block, q, f)
            deep = transport in ("seven-deep", "allocated", "all-odd")
            spare = None
            if transport in ("allocated", "all-odd") and retained is not None:
                from allocation import Unused

                spare = Unused(block, D, q, f, retained)
            extra = five_credit(K, tables, block, local, old=q, deep=deep, spare=spare)
            if transport in ("seven", "seven-deep", "allocated", "all-odd"):
                from seven import seven_credit

                extra += seven_credit(K, tables, block, local, deep=deep, spare=spare)
        else:
            transfer = local = Mixed(K, D, tables, block, q, f)
            if transport == "five":
                from fifth import five_credit

                extra = five_credit(K, tables, block, local)
        if first_three:
            from triadic import improve

            require(transport == "all-odd" and retained is not None, "ternary scope")
            extra += improve(
                K, tables, block, local, q, f, spare, extra, palette, budget
            )
        if transport == "all-odd":
            if K in (12375, 12377, 12384, 12385, 12389):
                from many import charge
            else:
                from higher import charge

            extra += charge(K, tables, block, local, q, uncovered=uncovered)
        gap = local.gap
    elif transport is not None:
        from propagate import Transfer, plain

        if transport == "prefix":
            from prefix import PrefixPrices, ternary_tree
            from propagate import LocalRates

            keep = [F(0)] * N
            if with_three:
                extra, keep = ternary_tree(K, tables, block)
            local = LocalRates(K, D, tables, block, fractions=keep)
            transfer = PrefixPrices(K, D, tables, block)
            extra += transfer.credit - local.cost
        elif transport == "plain":
            extra = plain(K, tables, block)
        else:
            if transport == "ordered":
                from propagate import LocalRates

                local = LocalRates(K, D, tables, block)
                extra -= local.cost
            transfer = Transfer(K, D, tables, block, penalty=0 if local else transport)
            extra += transfer.credit
    if with_three and transport != "prefix":
        from propagate import ternary

        extra += ternary(K, tables, block)
    if budget is None:
        all_y = block.zeta([sum(f[i::N]) for i in range(N)])[::-1]
        first = block.zeta(f[:N])[::-1]
        budget = all_y + [(3 * x + y0) // 4 for x, y0 in zip(first, all_y)] * D
        if block.pool:
            budget = block.pool.reduce(budget)
    if trim:
        limits = local.ceiling if local else [ceiling] * M
        if block.pool:
            limits = block.pool.reduce(limits)
        require(len(limits) == len(budget), "initial reserves")
        budget = [min(lim, x) for lim, x in zip(limits, budget)]
    if K == 12370:
        from redirect import release

        budget = release(budget)
    full = block.pool.expand(budget, D) if block.pool else budget
    if transport in (
        "mixed",
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        z, cap = local.z, local.cap
    else:
        _, _, _, z, _, cap, _, _, _ = refine(
            K,
            tables,
            (None, None, None, [0] * M + y, links, None, q, full, gap),
            block=block,
        )
    # The iterator uses original masks. Only the displayed matrices use
    # pooled coordinates. Preserve the full local coefficients for it.
    prices = capacities(D, ceiling, u, q, f, full, block, transfer, local)
    if block.pool:
        from types import SimpleNamespace

        N = block.width
        links, z, prices = block.pool.assemble(D, links, z, prices)
        u = block.pool.reduce(u)
        q = block.pool.reduce(q)
        if local is not None:
            local = SimpleNamespace(ceiling=block.pool.reduce(local.ceiling))
        print("Priced masks per depth", N - 1, "plus one pooled cell per side")
    return ceiling, local, u, q, budget, links, z, cap, extra, gap, prices


def parity_vector(k, block, tables, local, q, z, table, detail=True):
    """Remove the two marginal contributions of every parity-only price."""
    M = len(q)
    require(len(z) == 2 * M, "parity dimensions")
    removed = [0] * len(z)
    for (i, j), w in table.items():
        if j >= M:
            require(i < M, "parity cross price")
            removed[i] += 2 * w
            removed[j] += 2 * w
    tail = tables[-1] / block.law(k)[0][-1]
    for i in range(M):
        # The assignment need not have mass one. Its missing mass is
        # already charged by this vertex's available deficit coefficient.
        require(
            removed[i] <= q[i] * (F(local.ceiling[i], S) - tail),
            "parity correction exceeds deficit coefficient",
        )
    projected = [x - y for x, y in zip(z, removed)]
    require(min(projected) >= 0, "parity adjustment")
    if detail:
        print("Parity-only cross amount", fmt(F(sum(removed[:M]), S), False))
    return projected


def targeted_loss(miss, raised, lost):
    """Worst loss after interpolating between the old and the raised reserve.
    Each lost edge price is multiplied by the owner's presence probability.
    Round the maximum of the two endpoint costs up for every owner."""
    fee = 0
    for m, b, p in zip(miss, raised, lost):
        require(m >= 0 and b >= 0 and p >= 0, "targeted loss")
        if m >= b + p:
            fee += m - b
        else:
            fee += (m * p + b + p - 1) // (b + p)
    return fee


def powers_of_two(diag, balance, exponent):
    """Optional positive diagonal congruence on the integer lower form.

    Applied after computing every fee. Both the sparse entries and the
    rank-one vector refer to the same rescaled coordinates.
    """
    den = S << exponent
    result = []
    for entry, u in zip(diag, balance):
        z = entry + (u * u + den - 1) // den
        require(z > 0 and 0 <= u < S, "congruence range")
        r = 1
        while r < 1 << 18 and z <= 1 << 44 and r * u < S // 2:
            r *= 2
            z *= 4
        result.append(r)
    return result


def forms(
    tmp,
    tables,
    cert,
    *,
    compatible=False,
    block=STANDARD,
    transport=None,
    with_three=False,
    word_prices=None,
    uncovered=F(0),
    equilibrate=False,
    first_three=False,
    palette=None,
    contrast_proof=None,
    additional=None,
):
    K, D, budget, exps, retain, proofs, cross = cert
    secants = None
    if K in (12375, 12377, 12384, 12385, 12389, 12391) and additional is not None:
        from secant_profiles import Secants

        if K in (12375, 12377, 12384, 12385, 12389):
            from mark_rows import Payments

            secants = Secants(palette.intervals)
            secants.payments = Payments(
                palette.link_prices, block, tables, palette.mark, palette.restricted[0]
            )
        else:
            secants = Secants("two-intervals.gz")
        secants.set_prices(proofs, additional)
        palette.secants = secants
    siblings = [v for v in cross if len(v) == 5]
    third = [v for v in cross if len(v) == 7]
    quads = [v for v in cross if len(v) == 8]
    require(len(siblings) + len(third) + len(quads) == len(cross), "joint record")
    N = block.width
    ceiling, local, u, q, budget, links, z, cap, extra, gap, prices = geometry(
        K,
        D,
        tables,
        budget,
        block,
        transport,
        with_three,
        retained=retain,
        uncovered=uncovered,
        first_three=first_three,
        palette=palette,
    )
    # A restricted test may allow a nonnegative uncovered submeasure.
    # It costs its total on the integrated comparison and twice this
    # amount on each signed contrast. It does not depend on h.
    require(0 <= uncovered < 1, "uncovered budget")
    gap += uncovered
    cap += 2 * uncovered
    M = len(q)
    n = 2 * M
    a = [{} for _ in range(D)]
    used = 0
    slack = [v * b // S for v, b in zip(q, budget)]
    for t, i, j, h in prices:
        if t:
            v = retain[t].get((i, j), 0)
            if not v:
                continue
            used += 1
            require(compatible or v <= h, "edge overdraw")
            h = min(v, h)
        a[t][i, j] = h
        slack[i] -= 2 * h
        if j < M:
            slack[j] -= 2 * h
    require(used == sum(map(len, retain)), "missing or ineligible edge")
    z_first = (
        parity_vector(K, block, tables, local, q, z, a[0])
        if transport
        in (
            "balanced",
            "five",
            "five-edges",
            "seven",
            "seven-deep",
            "allocated",
            "all-odd",
        )
        else z
    )
    first_cap = cap
    if transport in (
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        from neighbors import credit

        amount = credit(K, block, tables, local, q, z, z_first, a[0], cap)
        first_cap = max(F(0), cap - amount)
    Rcost = sum(
        F(1 << t, 1 << r) * (cap if t else first_cap) ** 2 for t, r in enumerate(exps)
    )
    main = 2 * sum(sum(v.values()) for v in a)
    fee = 2 * sum(row[-1] for row in siblings)
    if siblings:
        print("Sibling inequalities", len(siblings), "shared fee upper", fmt(F(fee, S)))
    print("Depth", D, "vertices", n, "active prices", list(map(len, a)))
    print("Constant lower", fmt(F(main, S), False), "balance charge upper", fmt(Rcost))
    if third:
        cost = 10 * sum(row[-1] for row in third)
        print(
            "Three-level inequalities", len(third), "shared fee upper", fmt(F(cost, S))
        )
        fee += cost
    if quads:
        from quadruples import EDGES, four_cuts

        patterns = four_cuts()
        cost = sum((2 << r) * h * patterns[p][0] for i, j, k, m, l, r, p, h in quads)
        print("Four-word inequalities", len(quads), "shared fee upper", fmt(F(cost, S)))
        fee += cost
    aux = [([(i, 1)], 1) for i in range(n)]
    for i, j, r in links:
        aux.append(([(i, -r), (j, T)], T - r))
    if secants is not None and getattr(palette, "inside", None):
        from interval_rows import Within

        require(secants.payments is not None, "marked laws before parity split")
        secants.payments = Within(secants.payments, aux, palette.inside)
    more = [[] for _ in range(D)]
    if word_prices is not None:
        from linear_prices import from_file

        cost, more = from_file(word_prices, D, len(aux))
        fee += cost
        print(
            "Additional word terms", list(map(len, more)), "fee upper", fmt(F(cost, S))
        )
    mat = Counter()
    for t in reversed(range(D)):
        mat.update(a[t])
        form = mat.copy()
        if K in (12375, 12377, 12384, 12385, 12389, 12391) and additional is not None:
            # Include each changed contact at exactly the levels 1..min.
            # The earlier balance proof still uses the original pair costs.
            for first in range(t, D):
                for i, j, delta in palette.layers[first]:
                    form[i, j] += delta
                    if t == first:
                        main += 2 * delta
                        slack[i] -= 2 * delta
        d, cuts = proofs[t]
        require(len(d) == len(aux), "number of links")
        diag = d[:n]
        for i in range(M):
            slack[i] += d[i] << t
        for i in range(n, len(d)):
            if d[i]:
                outer(form, diag, d[i], aux[i], aux[i], False)
        for i, j, k, x, y0, h in cuts:
            outer(form, diag, -x * h, aux[i], aux[j], True)
            outer(form, diag, -y0 * h, aux[i], aux[k], True)
            outer(form, diag, -x * y0 * h, aux[j], aux[k], True)
        # For two label laws: 1 + sum of all earlier contrast products
        # plus or minus the last one is nonnegative. Charge its constant
        # only once, no matter how many earlier matrices are affected.
        for i, j, last, sign, h in siblings:
            if t <= last:
                outer(form, diag, -h * (sign if t == last else 1), aux[i], aux[j], True)
        # Three words can enter the all-distinct state only once.
        # This multiplies (4) in TRIPLES.md by 2*h. Factor 2**t is
        # already present outside the matrix at level t (zero-based).
        if t < 3:
            for i, j, k, edge, x, y, h in third:
                for pair_index, (left, right) in enumerate(((i, j), (i, k), (j, k))):
                    sign = -1 if pair_index == edge else 1
                    mult = (sign, -sign, (x, y, x * y)[pair_index])[t]
                    outer(form, diag, -mult * h, aux[left], aux[right], True)
        for i, j, k, m, l, r, p, h in quads:
            if t != l and t != r:
                continue
            ids = (i, j, k, m)
            row = patterns[p]
            offset = 1 if t == l else 7
            for e0, (a0, b0) in enumerate(EDGES):
                v = row[offset + e0]
                if v:
                    outer(
                        form,
                        diag,
                        -v * (h << (r - t)),
                        aux[ids[a0]],
                        aux[ids[b0]],
                        True,
                    )
        for i, j, h in more[t]:
            outer(form, diag, h, aux[i], aux[j], True)
        price = sum(d) + 2 * sum(v[-1] for v in cuts)
        fee += price << t
        print(
            "Digit",
            t + 1,
            "signed triples",
            len(cuts),
            "fee upper",
            fmt(F(price << t, S)),
        )
        w = [x if (i % M) // N >= t else 0 for i, x in enumerate(z)] if t else z_first
        order = n
        if t == 0 and additional is not None:
            require(
                first_three
                and K in (12375, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398)
                and n == 16384
                and len(additional) == 2048
                and all(0 < d0 < 1 << 49 for d0 in additional),
                "extended first form",
            )
            bonus, entries = palette.parity
            require(len(bonus) == M and min(bonus) >= 0, "early additional assignments")
            fee += sum(additional)
            order += len(additional)
            diag.extend(additional)
            w = w + [0] * len(additional)
            for i, v0 in enumerate(bonus):
                main += v0
                slack[i] -= v0
            if K in (12375, 12377, 12384, 12385, 12389, 12391, 12394):
                require(
                    len(palette.penalty) == M and min(palette.penalty) >= 0,
                    "additional deep absence cost",
                )
                for i, payment in enumerate(palette.penalty):
                    slack[i] -= payment
            for i, j, v0 in entries:
                require(
                    0 <= i < M and 0 <= j < len(additional) and 0 < v0 < S,
                    "joint binary edge",
                )
                form[i, n + j] += v0
                main += 2 * v0
                slack[i] -= 2 * v0
            print(
                "New parity vertices",
                len(additional),
                "extra diagonals",
                fmt(F(sum(additional), S)),
                flush=True,
            )
        rank_exponent = exps[t]
        if (
            K in (12375, 12377, 12384, 12385, 12389, 12391, 12394)
            and additional is not None
        ):
            from common_error import augment, scaled

            require(
                first_three
                and D == 3
                and exps == [0, 3, 5]
                and not uncovered
                and contrast_proof is not None
                and not with_three,
                "common binary error premises",
            )
            first_rate = F(9, 8)
            other_rate = F(1)
            if t == 0:
                diag, w = augment(form, diag, w, z, other_rate)
                order += 1
                print(
                    "Shared first matrix, order",
                    order,
                    "original parity coordinates",
                    len(z),
                )
                if getattr(palette, "pairs", None):
                    require(K == 12375 and secants is not None, "cross parity")
                    fee += palette.pairs.arrange(block, q, form)
                if secants is not None:
                    secants.write(
                        tmp,
                        form,
                        diag,
                        w,
                        a[0],
                        q,
                        u,
                        local.ceiling,
                        z,
                        z_first,
                        equilibrate,
                    )
                    continue
            w, rank_exponent = scaled(
                w, rank_exponent, first_rate if not t else other_rate
            )
        scaling = powers_of_two(diag, w, rank_exponent) if equilibrate else None
        if scaling:
            require(
                len(scaling) == len(diag) == len(w) == order, "congruence dimensions"
            )
            diag = [d0 * r * r for d0, r in zip(diag, scaling)]
            w = [v * r for v, r in zip(w, scaling)]
            print("Digit", t + 1, "maximum integer scale", max(scaling))
        with (tmp / f"digit{t + 1}.txt").open("w", encoding="ascii") as out:
            require(all(0 < v < 1 << 49 for v in diag), "diagonal range")
            print(order, sum(h != 0 for h in form.values()), rank_exponent, file=out)
            print(*diag, file=out)
            print(*w, file=out)
            for (i, j), v in form.items():
                if scaling and v:
                    v *= scaling[i] * scaling[j]
                require(0 <= i < j < order and abs(v) < 1 << 49, "matrix entry")
                if v:
                    print(i, j, v, file=out)
    # Optional top-up of a reserve. The full value of every price lost in
    # this change is explicitly paid, even if the labels would never agree.
    if transport in (
        "mixed",
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        # In a sibling inequality the initial constant may be the product
        # of the actual masses. Assign its saving to one old endpoint.
        saved = 0
        for i, j, last, sign, h in siblings:
            if i < M:
                owner = j if j < M and slack[j] < slack[i] else i
                saved += min(2 * h, max(0, -slack[owner]))
                slack[owner] += 2 * h
        print("Sibling reduction of initial shortfall", fmt(F(saved, S), False))
    miss = [max(0, -x) for x in slack]
    limits = local.ceiling if local else [ceiling] * M
    new = [
        min(a, b + (r * S + v - 1) // v) if v else b
        for a, b, v, r in zip(limits, budget, q, miss)
    ]
    if first_three:
        # Preserve at least seven tenths of each old coefficient on targets
        # meeting 3. Pooled-away targets have zero reserve throughout.
        require(
            block.pool and block.last == 43 and transport == "all-odd", "extra ledger"
        )
        checked = 0
        for i in range(M):
            s = i % N
            if s != N - 1 and block.pool.old[s] & 1:
                need = (
                    (7 * S + 9) // 10
                    if palette is None
                    else palette.shield[block.pool.old[s] >> 1]
                    if i >= N and getattr(palette, "shield", None)
                    else palette.guard[block.pool.old[s] >> 1]
                )
                new[i] = min(new[i], limits[i] - need)
                require(
                    budget[i] <= new[i] and limits[i] - new[i] >= need,
                    "odd-overlap reserve",
                )
                checked += 1
        print("Ternary target reserves checked", checked)
    raises = [v * w // S - v * b // S for v, w, b in zip(q, new, budget)]
    loss = sum(max(0, r - x) for x, r in zip(raises, miss))
    incident = [0] * M
    # Rebuild old-old capacities for all retained pairs, including entries
    # whose new capacity is zero.
    for t, table in enumerate(a):
        for (i, j), v in table.items():
            if j >= M:
                continue
            fresh = old_entry(i, j, i // N == j // N, ceiling, u, q, new, local)
            loss += max(0, v - fresh) << (t + 2)
            if local:
                # At the original reserve choose one direction which can
                # pay for this price. Its coefficient is affine in the
                # target's reserve. The final order realizes at least this
                # direction at the interpolated reserve.
                x, y = i, j
                source = q[x] * u[y] * (limits[y] - budget[y])
                if i // N == j // N and q[j] * u[i] * (limits[i] - budget[i]) > source:
                    x, y = j, i
                require(
                    q[x] * u[y] * (limits[y] - budget[y]) >= 2 * S * S * v,
                    "directional capacity",
                )
                after = q[x] * u[y] * (limits[y] - new[y]) // (2 * S * S)
                incident[y] += max(0, v - after) << (t + 2)
    loss = min(loss, sum(miss))
    if local:
        loss = min(loss, targeted_loss(miss, raises, incident))
    if transport in (
        "mixed",
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        from occupancy import total

        room = [v * c // S - v * b // S for v, c, b in zip(q, limits, budget)]
        diagonal = [sum(proofs[t][0][i] << t for t in range(D)) for i in range(M)]
        quadratic = total(slack, diagonal, room, raises, incident)
        print(
            "Linear reserve cost upper",
            fmt(F(loss, S)),
            "quadratic reserve cost upper",
            fmt(F(quadratic, S)),
        )
        loss = min(loss, quadratic)
        if K == 12375:
            from variation_rebate import price as variation_price

            require(
                first_three
                and palette.full_minimum * 1000 >= 895 * S
                and not uncovered
                and transport == "all-odd"
                and D == 3
                and exps == [0, 3, 5]
                and additional is not None
                and contrast_proof is not None
                and other_rate == 1
                and tables[-1] * 10000 < 3 * block.law(K)[0][-1],
                "common variation and old deficit",
            )
            if getattr(palette, "pairs", None):
                slack = palette.pairs.adjust(q, slack)
            linked = variation_price(cap, q, slack, diagonal, room, raises, incident)
            print("Variation and reserve joint loss upper", fmt(F(linked, S)))
            loss = linked if getattr(palette, "pairs", None) else min(loss, linked)
    print("Deficit adjustment upper", fmt(F(loss, S)))
    if contrast_proof is not None:
        require(transport == "all-odd" and D == 3 and first_three, "contrast profile")
        tighter = contrast_proof.check(
            K,
            tables,
            block,
            u,
            q,
            limits,
            budget,
            new,
            z,
            z_first,
            a[0],
            cap,
            first_cap,
            exps,
        )
        if (
            K in (12375, 12377, 12384, 12385, 12389, 12391, 12394)
            and additional is not None
        ):
            from common_error import cost as common_cost

            require(
                palette.full_minimum * 1000 >= 895 * S and not uncovered,
                "uniform preliminary deficit",
            )
            tighter = common_cost(
                cap,
                gap,
                tables[-1],
                block.law(K)[0][-1],
                contrast_proof.adjusted_bound,
                len(z),
                first_rate,
                other_rate,
            )
        if secants is not None:
            b1 = contrast_proof.adjusted_bound
            tighter += secants.bound(cap, b1) - (first_rate * b1) ** 2
            if getattr(palette, "inside", None):
                # Each interval has already paid its whole list of ordinary
                # links and signed word tests in Secants.bound(). Move their
                # smaller fee back to the common account before comparing
                # the two bounds on the rank charge. The total is unchanged.
                fixed = secants.payments.fixed
                require(
                    len(fixed) == 2 and min(fixed) >= 0, "accounting for both intervals"
                )
                debit = min(fixed)
                fee += debit
                tighter -= F(debit, S)
                print("Common portion of interval fees", fmt(F(debit, S)))
            require(tighter <= Rcost, "interval improvement")
        else:
            require(0 <= tighter <= Rcost, "contrast improvement")
        print("Rank charge reduction lower", fmt(Rcost - tighter, False), flush=True)
        Rcost = tighter
    return F(main - fee - loss, S) - Rcost + extra, gap


def pivots(tmp, checker, D, block=STANDARD, first_extra=0):
    N = block.width

    def test(j):
        label = f"digit{j + 1}"
        text = subprocess.check_output(
            [str(checker), str(tmp / (label + ".txt"))], cwd=tmp, text=True
        )
        require(
            "positive integer lower pivots "
            + str(2 * N * (D + 1) + (first_extra if j == 0 else 0))
            + ","
            in text,
            "PSD check",
        )
        return label + " " + text.strip()

    workers = int(os.environ.get("C90_MATRIX_JOBS", "2"))
    require(1 <= workers <= 3, "choose one, two or three matrix workers")
    with ThreadPoolExecutor(workers) as pool:
        for line in pool.map(test, range(D)):
            print(line, flush=True)


def verify(
    tmp,
    tables,
    cert,
    checker,
    compatible=False,
    block=STANDARD,
    transport=None,
    with_three=False,
    word_prices=None,
    tail_credit=F(0),
    equilibrate=False,
    start=None,
    rates=None,
    release=False,
):
    from allowance import allowance

    if start is None:
        start = cert[0]
    require(
        start == cert[0] or (rates is not None and transport == "all-odd"),
        "supported treatment of extra rows",
    )
    uncovered = allowance(cert[0], start, block, rates)
    score, gap = forms(
        tmp,
        tables,
        cert,
        compatible=compatible,
        block=block,
        transport=transport,
        with_three=with_three,
        word_prices=word_prices,
        equilibrate=equilibrate,
        uncovered=uncovered,
    )
    # Keep all preceding prices computed with the coarser tail.
    # The new uniform saving is used only at the final comparison.
    require(0 <= tail_credit <= tables[-1], "tail interval")
    score += tail_credit
    print("Charged comparison gap upper", fmt(gap))
    if release:
        # On the command line the large edge lists have no further use.
        # Keep them intact when called from a search experiment.
        for part in cert[4:]:
            part.clear()
    pivots(tmp, checker, cert[1], block)
    print("Deduction lower", fmt(score, False))
    print("Endpoint upper", fmt(1 + gap - score))
    print("Separation lower", fmt(score - gap, False))
    require(score > gap, "no separation")
    print("PASS under the analytic reduction, C90 <=", start - 1)
    return score, gap


def build_checker(tmp, block, dense=False, scale_border=False):
    """Build the dense congruence test or adapt the bordered integer test."""
    from extended import change

    if dense:
        return build(tmp, "test", HERE / "dense.cpp")
    program = "sparse.cpp"
    if block.size == 1024:
        return build(tmp, "test", program)
    text = (UPSTREAM / program).read_text()
    if block.pool:
        text = change(text, [("n<=16384", "n<=20480", 1)])
    # Permute by the number of odd primes in the support.
    text = change(text, [("%1024", "%2048", 5)])
    if block.pool:
        # Scale the entire bordered matrix by eight. The border is
        # now u/2**11 and its pivot is -2**(35+r). In the Schur
        # complement this gives exactly 8*u*u^T/2**(60+r).
        text = change(
            text,
            [
                ("H=L(1)<<49", "H=L(1)<<52", 1),
                ("B=1<<14", "B=1<<11", 1),
                ("=d-(n+1);", "=8*d-(n+1);", 1),
                ("<<(32+r)", "<<(35+r)", 1),
                ("A[j][i]=x;", "A[j][i]=8*x;", 1),
                (">>49", ">>52", 1),
                (
                    "auto pop=[](int i){return __builtin_popcount(unsigned(i)%2048);};",
                    block.pool.ordering(),
                    1,
                ),
                (
                    "if(i%2048!=j%2048)return (i%2048)<(j%2048);",
                    "if(mask(i)!=mask(j))return mask(i)<mask(j);",
                    1,
                ),
            ],
        )
    if block.pool and scale_border:
        # A positive congruence on the border coordinate only.  At
        # exponents 1,3,5 this makes the negative diagonal -2^48
        # before the common rounding allowance, with unchanged Schur
        # complement.  Keep the neighbor entries rounded down.
        text = change(
            text,
            [
                ("=u/B;", "=u/(B>>max(0,(14-r)/2));", 1),
                ("<<(35+r)", "<<(35+r+2*max(0,(14-r)/2))", 1),
                ("A[0][0]<-H/1024", "A[0][0]<-H/4", 1),
            ],
        )
    src = tmp / "checker.cpp"
    src.write_text(text, encoding="utf-8")
    return build(tmp, "test", src)


# Last old prime, transport, separate ternary insertion.
PROFILES = {
    12465: (43, "all-odd", False),
    12651: (37, "plain", False),
}


def options(parser, search=False):
    parser.add_argument("--cutoff", type=int, default=12465)
    parser.add_argument(
        "--rates", type=Path, help="21210 integer rates, beginning at 37"
    )
    parser.add_argument(
        "--old-prime", type=int, choices=(31, 37, 41, 43, 47), help="largest old prime"
    )
    parser.add_argument(
        "--support-map", type=Path, help="two lists of 2047 retained support masks"
    )
    parser.add_argument(
        "--transport",
        choices=(
            "none",
            "plain",
            "weighted",
            "ordered",
            "prefix",
            "mixed",
            "balanced",
            "five",
            "five-edges",
            "seven",
            "seven-deep",
            "allocated",
            "all-odd",
        ),
    )
    parser.add_argument(
        "--penalty", type=int, default=0, help="weighted clipping penalty in billionths"
    )
    parser.add_argument(
        "--ternary", action="store_true", help="also use the ternary insertion"
    )
    if not search:
        parser.add_argument(
            "--certificate", type=Path, help="path of a proposed .txt.gz price file"
        )
        parser.add_argument(
            "--word-prices",
            type=Path,
            help="additional linear word inequalities and integer multipliers",
        )
        parser.add_argument(
            "--long-sieve",
            action="store_true",
            help="improve only the cubic term beyond 10^7",
        )
        parser.add_argument(
            "--equilibrate",
            action="store_true",
            help="rescale sparse coordinates by powers of two",
        )
        parser.add_argument("--dense", action="store_true")
        parser.add_argument(
            "--admit-from",
            type=int,
            help="pay for an interval below the cutoff (default 12464 in A, else the cutoff)",
        )
        parser.add_argument(
            "--extended-sieve",
            action="store_true",
            help="propagate cubic moments through four hundred million",
        )
        parser.add_argument("--alternate", action="store_true")


def profile(args):
    k = args.cutoff
    require(10001 <= k <= 13000, "cutoff")
    old, rule, ternary = PROFILES.get(k, (37, None, False))
    last = args.old_prime or old
    if last >= 41:
        from initial import Initial

        support = getattr(args, "support_map", None) or HERE / f"support{last}.txt"
        require(support.is_file(), "provide the mask lists with --support-map")
        block = Initial(last, support)
    else:
        require(
            getattr(args, "support_map", None) is None,
            "supports are pooled only above 37",
        )
        block = LARGER if last == 37 else STANDARD
    if args.transport is not None:
        rule = {
            "none": None,
            "plain": "plain",
            "weighted": args.penalty,
            "ordered": "ordered",
            "prefix": "prefix",
            "mixed": "mixed",
            "balanced": "balanced",
            "five": "five",
            "five-edges": "five-edges",
            "seven": "seven",
            "seven-deep": "seven-deep",
            "allocated": "allocated",
            "all-odd": "all-odd",
        }[args.transport]
    rates = args.rates or HERE / f"schedule{k}.txt"
    require(rates.is_file(), "pass --rates for a custom cutoff")
    if rule in (
        "mixed",
        "balanced",
        "five",
        "five-edges",
        "seven",
        "seven-deep",
        "allocated",
        "all-odd",
    ):
        require(not args.ternary, "mixed pricing includes the ternary axis")
        ternary = False
    return block, rule, ternary or args.ternary, rates


if __name__ == "__main__":
    from extended import evaluate_extended

    parser = ArgumentParser(description=__doc__)
    options(parser)
    args = parser.parse_args()
    k = args.cutoff
    block, rule, ternary, rates = profile(args)
    # A restores one possible old modulus below the comparison cutoff.
    # Supply --admit-from 12465 to check the uncharged comparison alone.
    if k == 12465:
        args.equilibrate = True
        args.extended_sieve = True
        if args.admit_from is None and rule == "all-odd":
            args.admit_from = 12464
    cert = read(args.certificate or HERE / f"haar{k}.txt.gz", block)
    require(cert[0] == k, "threshold mismatch")
    with TemporaryDirectory(prefix="c90-haar-") as path:
        tmp = Path(path)
        prog = build_checker(tmp, block, args.dense, args.equilibrate)
        savings = [] if args.extended_sieve or args.long_sieve else None
        tables = evaluate_extended(
            tmp,
            k,
            args.alternate,
            block,
            rates,
            savings=savings,
            extend=args.extended_sieve,
        )
        if savings is not None:
            require(len(savings) == 1, "cubic allowance")
        verify(
            tmp,
            tables,
            cert,
            prog,
            args.alternate,
            block,
            rule,
            ternary,
            args.word_prices,
            savings[0] if savings else F(0),
            args.equilibrate and not args.dense,
            args.admit_from,
            rates,
            release=True,
        )
