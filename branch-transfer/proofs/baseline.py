"""Regenerate the finite tables in dyadic. Logs and optimizer caches are not inputs."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys
import os
import subprocess
from functools import lru_cache

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parents[1] / "dyadic" / "proofs"
sys.path.insert(1, str(UPSTREAM))

from base import elementary_checks, require
from replay import build as upstream_build, finite
from roots import O, Z as Z, law, root_mass as root_mass, sub as sub
from scalar import P, c, mid_tail, schedule
from labels import T

N = 1 << len(O)
S = 1 << 60


@lru_cache(None)
def compiler(cxx):
    return subprocess.check_output([cxx, "--version"], text=True, errors="replace").lower()


def build(tmp, name, source, extra=()):
    # Apple Clang warns about unqualified calls to std::move in the archived
    # C++ sources. Suppress only that style diagnostic. Keep -Werror,
    # checked products, overflow traps and all arithmetic settings.
    flags = list(extra)
    if "clang" in compiler(os.environ.get("CXX", "g++")):
        flags.append("-Wno-unqualified-std-cast-call")
    return upstream_build(tmp, name, source, flags)


def tower(tmp, k, lower):
    exe = build(tmp, "lower" if lower else "upper", "tower.cpp", ["-DLOWER"] if lower else [])
    text = subprocess.check_output([str(exe), str(k)], cwd=tmp, text=True)
    header, *data = [list(map(int, row.split())) for row in text.splitlines()]
    return header, data


def fmt(x, upper=True):
    n = -(-x * 10**16 // 1) if upper else x * 10**16 // 1
    return ("-" if n < 0 else "") + ("%d.%016d" % divmod(abs(n), 10**16))


def evaluate(tmp, cutoff, new_rates=None):
    params = c.copy()
    if new_rates is not None:
        rates = list(map(int, new_rates.read_text(encoding="ascii").split()))
        require(
            len(rates) == len(c["deltas_num"]) and all(0 < a < 500000 for a in rates),
            "invalid replacement schedule",
        )
        params["deltas_num"] = rates
    require(P == [2] + O and N == 1024 and T == 10**6, "prime or scale mismatch")
    require(10001 <= cutoff <= 13000, "cutoff outside proven range")
    rows = list(schedule(params))
    elementary_checks(rows)
    q, weights = law(cutoff)
    print("Assumed lower cutoff", cutoff, flush=True)
    (tmp / "deltas.txt").write_text(" ".join(map(str, params["deltas_num"])), encoding="ascii")
    with ThreadPoolExecutor(2) as pool:
        upper = pool.submit(tower, tmp, cutoff, False)
        lower = pool.submit(tower, tmp, cutoff, True)
        _, mid, tail = mid_tail(params, weights, rows)
        hi, lo = upper.result(), lower.result()
    bounds = []
    data = finite(cutoff, q, weights, mid + tail, hi, lo, bounds)
    return data, bounds, hi, lo, mid + tail


def prices(tables):
    """Per-support unweighted increments at depth 1, depth 2 and depths >=3."""
    (gap, base, lower, tab), bounds, top, bottom, _ = tables
    (_, scale, slope, depth, _), hi = top
    lo = bottom[1]
    low = [[F(t[i], 10**12 * 2**i) for t in tab] for i in (1, 2)]
    # Each summand in t[0] was floored separately. Subtracting the
    # *unfloored* first two lower summands leaves a valid lower bound.
    low.append([max(F(0), F(t[0], 10**12) - first - second) for t, first, second in zip(tab, *low)])
    up = [bounds[:N], [], []]
    for mask, (a, b) in enumerate(zip(hi, lo)):
        mean = prod(F(2 * p - 1, p * (p - 1)) if mask >> j & 1 else F(p - 1, p) for j, p in enumerate(O))
        up[1].append((3 * slope * mean - a[depth + 3] - b[1]) / (4 * scale))
        up[2].append(bounds[N + mask] - low[1][mask])
    left, right = sum(low, []), sum(up, [])
    require(
        len(left) == len(right) == 3 * N and all(0 <= a <= b for a, b in zip(left, right)),
        "bad price interval",
    )
    return left, right


def links(low, high):
    out = []
    for i, v in enumerate(low):
        for k, p in enumerate(O):
            if i >> k & 1:
                continue
            j = i | (1 << k)
            if v and low[j]:
                r = int(v * T / ((p - 1) * high[j]))
                require(0 <= r <= T, "link coefficient")
                if r:
                    out.append((3 * N + i, 3 * N + j, r))
    return out
