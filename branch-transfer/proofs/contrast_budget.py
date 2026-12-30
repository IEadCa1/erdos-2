"""Auxiliary lower bounds on the overlap available before testing a contrast.

This verifier issues three auxiliary forms. All of them concern the FIRST
digit. The index distinguishes which contacts have mean zero against the
contrast being bounded. See CONTRAST_BUDGET.md.
"""

import gzip
from fractions import Fraction as F
from pathlib import Path

from baseline import HERE, S, fmt, require
from haar import pivots, powers_of_two
from mixed_axes import DEN, coefficients

RATE = 10**9
POWER = 2
MARGIN = F(3, 10**4)
ORDER = F(1, 10**7)


def read(path, n):
    with gzip.open(path, "rt", encoding="ascii") as handle:
        require(handle.readline().strip() == "C90-branches-1", "auxiliary price file")
        out = []
        for _ in range(3):
            b, eta, d = [list(map(int, handle.readline().split())) for _ in range(3)]
            require(len(b) == len(eta) == n and len(d) == 2 * n, "auxiliary dimensions")
            require(
                all(0 <= x <= RATE for x in b + eta)
                and all(0 < x < 1 << 49 for x in d),
                "auxiliary ranges",
            )
            out.append((b, eta, d))
        require(not handle.read().strip(), "trailing data in auxiliary file")
    return out


def early(block, tables, k):
    W = block.law(k)[0][::2][::-1]
    m = block.masses(k, 3)
    shallow = [
        sum((1 << d) * m[d][s] for d in range(1, 4)) * v for s, v in enumerate(W)
    ]
    weights, B = coefficients(block, W, shallow, False)
    bound = [-int(-S * v * (2 * m[1][i] + 4 * m[2][i]) // 1) for i, v in enumerate(W)]
    room = []
    for t, row in enumerate(B):
        spent = sum(x * bound[s] for s, (x, y) in row.items())
        room.append(weights[t] - F(spent, DEN * S))
    require(min(room) > 0, "pointwise early-cell sign")
    tab = tables[0][3]
    # The retained labels of the comparison use these group prices.
    f = [
        int(F(S * tab[t][e], 10**12 << e))
        for e in (1, 2)
        for t in block.pool.later + [block.full]
    ]
    print("Early-cell sign room lower", fmt(min(room), False))
    return W, B, f


def issue(
    tmp,
    t,
    table,
    prices,
    pieces,
    block,
    u,
    q,
    limits,
    budget,
    new,
    z,
    z1,
    dense,
    simple=False,
):
    """Write an exact form. The ordering check does not depend on a
    choice of the interpolation parameters in the main comparison.
    """
    b, eta, d = table
    W, B, f = pieces
    N = block.width
    M = len(q)
    older = block.pool.old
    later = block.pool.later
    require(len(older) == len(later) == N - 1 and M == 4 * N, "unpooled coordinates")
    lo = [F()] * N
    hi = [F()] * N
    for i, s in enumerate(older):
        lo[i] = F(limits[i] - new[i], S) / W[s]
        hi[i] = F(limits[i] - budget[i], S) / W[s]
        require(lo[i] <= hi[i], "endpoint ordering")
    # Compare indices, keeping every indeterminate orientation conservative.
    # Rounding here only increases the width of an indeterminate interval.
    lo = [int(x * 10**12) for x in lo]
    hi = [-(-x * 10**12 // 1) for x in hi]
    pad = int(ORDER * 10**12)
    available = []
    for x, v, rate in zip(limits, q, b):
        if not v:
            available.append(0)
        else:
            a = F(x, S) - MARGIN - F(rate, RATE)
            require(a >= 0, "coefficient after paying auxiliary targets")
            available.append(int(a * v))
    # In the second auxiliary calculation we prove the stronger
    # rank-free assertion. No unpriced coordinates enter its border.
    if t == 2:
        z1 = [0] * (2 * M)
    scales = [1] * (2 * M) if dense else powers_of_two(d, z1, POWER)
    diag = [v * s * s for v, s in zip(d, scales)]
    rank = [v * s for v, s in zip(z1, scales)]
    require(
        0 < min(diag) <= max(diag) < 1 << 49 and 0 <= min(rank) <= max(rank) < S,
        "auxiliary scaling",
    )
    used = [0] * M
    total = edges = 0
    path = Path(tmp) / f"digit{t}.txt"
    with path.open("w", encoding="ascii") as stream:
        stream.write(f"{2 * M} {0:15} {POWER}\n")
        print(*diag, file=stream)
        print(*rank, file=stream)
        for (i, j), v in prices.items():
            if j < M:
                # One endpoint has depth one. At equal depths choose the
                # true later endpoint only when its order is guaranteed.
                if j >= N or (not simple and lo[j] > hi[i] + pad):
                    price = q[i] * u[j] * b[j]
                elif not simple and lo[i] > hi[j] + pad:
                    price = q[j] * u[i] * b[i]
                else:
                    price = min(q[i] * u[j] * b[j], q[j] * u[i] * b[i])
                h = price // (2 * S * RATE)
                used[j] += 2 * h
            elif t == 1:
                h = v * eta[i] // RATE
            elif max(i, j - M) < (t - 1) * N:
                # All such endpoints are unpooled, disjoint, of depths
                # at most two, with lesser depth one.
                s = older[i % N]
                r = later[j % N]
                h = (q[i] * f[j - M] * B[r][s][0] * eta[i]) // (2 * S * DEN * RATE)
            else:
                continue
            if h:
                used[i] += 2 * h
                total += 2 * h
                x = h * scales[i] * scales[j]
                require(0 < x < 1 << 49 and i < j, "early price range")
                stream.write(f"{i} {j} {x}\n")
                edges += 1
        stream.seek(0)
        stream.write(f"{2 * M} {edges:15} {POWER}\n")
    if t == 1:
        for i in range(M):
            # The full, unthinned cross transfer was used to form z1.
            incident = z[i] - z1[i]
            require(0 <= incident, "transfer orientation")
            used[i] += incident
    loss = sum(max(0, v - c - k) for v, c, k in zip(used, available, d[:M]))
    net = F(total - sum(d) - loss, S)
    print(
        "Auxiliary contrast",
        t,
        "edges",
        edges,
        "gross lower",
        fmt(F(total, S), False),
        "ordinary diagonal upper",
        fmt(F(sum(d), S)),
        "absence correction upper",
        fmt(F(loss, S)),
        "net before rank lower",
        fmt(net, False),
        flush=True,
    )
    return net


class Contrast:
    def __init__(self, tmp, exe, dense, filename="contrast12428.txt.gz"):
        self.folder = Path(tmp) / "contrast"
        self.exe = exe
        self.dense = dense
        self.filename = filename
        self.replacement = None
        self.done = False

    def check(
        self,
        k,
        tables,
        block,
        u,
        q,
        limits,
        budget,
        new,
        z,
        adjusted,
        prices,
        cap,
        first,
        exps,
    ):
        require(
            (k in (12465, 10001) or 12376 <= k <= 12427)
            and block.last == 43
            and len(exps) == 3
            and 0 <= tables[-1] / block.law(k)[0][-1] < MARGIN,
            "auxiliary parameters",
        )
        self.folder.mkdir()
        trials = read(HERE / self.filename, len(q))
        if self.replacement is not None:
            require(
                k in (12376, 12377, 12384, 12385, 12389, 12391, 12394, 12397, 12398)
                and len(self.replacement) == len(trials),
                "fixed alternate diagonals",
            )
            trials = [(b, eta, d) for (b, eta, _), d in zip(trials, self.replacement)]
            require(
                all(
                    len(d) == 2 * len(q) and all(0 < x < 1 << 49 for x in d)
                    for b, eta, d in trials
                ),
                "auxiliary diagonal range",
            )
        self.first_only = k in (12376, 12377, 12384, 12385, 12389, 12391)
        if self.first_only:
            trials = trials[:1]
        info = early(block, tables, k)
        bounds = [
            issue(
                self.folder,
                t,
                table,
                prices,
                info,
                block,
                u,
                q,
                limits,
                budget,
                new,
                z,
                adjusted,
                self.dense,
                simple=12376 <= k < 12427,
            )
            for t, table in enumerate(trials, 1)
        ]
        tight = first
        for _ in range(4):
            tight = max(F(), min(tight, cap - bounds[0] + tight * tight / (1 << POWER)))
        if self.first_only:
            require(len(bounds) == 1, "only the necessary first auxiliary form")
            bounds.extend([F(), F()])
        revised = [tight] + [
            max(F(), min(cap, cap - bounds[1])),
            max(F(), min(cap, cap - bounds[2] + tight * tight / (1 << POWER))),
        ]
        print("New simultaneous contrast caps upper", *[fmt(x) for x in revised])
        self.done = True
        result = sum(
            F(1 << t, 1 << r) * x * x for t, (r, x) in enumerate(zip(exps, revised))
        )
        self.statistics = cap, bounds, result
        self.adjusted_bound = revised[0]
        print("Improved rank charge upper", fmt(result), flush=True)
        return result

    def validate(self, block):
        require(self.done, "missing lower bounds")
        if self.first_only:
            from subprocess import check_output

            print("Checking the auxiliary first-digit form", flush=True)
            text = check_output(
                [str(self.exe), str(self.folder / "digit1.txt")], text=True
            ).strip()
            require(
                "positive integer lower pivots 16384," in text, "first contrast only"
            )
            print("auxiliary parity", text, flush=True)
            return
        print("Checking the three auxiliary first-digit forms", flush=True)
        pivots(self.folder, self.exe, 3, block)
