"""Additive prices for unions of three support masks. See TRIADIC.md.

All pairwise products of measures used here are from a new product
probability space after projection. The input capacities are upper
integers in units of 1/S. The costs per union are lower integers.
"""

from baseline import HERE, F, S, fmt, require


def grouped(capacity, bins):
    """A coefficient per total bin and exact union of three masks."""
    from triadic import subset_sum

    size = len(capacity)
    require(
        len(bins) == size
        and not size & (size - 1)
        and min(bins) >= 0
        and max(bins) <= 32
        and min(capacity) >= 0,
        "histogram input",
    )
    m = max(bins)
    z = [
        subset_sum([c if b == t else 0 for c, b in zip(capacity, bins)])
        for t in range(m + 1)
    ]
    # First cube the generating polynomial on each subset, then invert.
    cube = [[0] * size for t in range(3 * m + 1)]
    for i in range(size):
        row = [(t, y[i]) for t, y in enumerate(z) if y[i]]
        for a, (r, u) in enumerate(row):
            for b, (s, v) in enumerate(row[: a + 1]):
                for j, (t, w) in enumerate(row[: b + 1]):
                    mult = 1 if a == j else 3 if a == b or b == j else 6
                    cube[r + s + t][i] += mult * u * v * w
    for h in cube:
        d = 1
        while d < size:
            for start in range(0, size, 2 * d):
                for i in range(start, start + d):
                    h[i + d] -= h[i]
            d *= 2
        require(min(h) >= 0, "union inversion")
    require(sum(map(sum, cube)) == sum(capacity) ** 3, "complete product mass")
    return cube


def cheapest(capacity, bins, t):
    """Lower price integral for a nonnegative measure of mass at least t."""
    remaining = int(t * S)
    require(remaining >= 0, "integral mass")
    total = 0
    for b, c in sorted(zip(bins, capacity)):
        x = min(remaining, c)
        total += b * x
        remaining -= x
        if not remaining:
            break
    require(not remaining, "capacity")
    return F(total, S)


def protected_value(capacity, weight, L, M, bins, step):
    require(
        0 < M <= L and step > 0 and len(bins) == len(capacity) == len(weight),
        "three demands",
    )
    lower = L * M * cheapest(capacity, bins, 2 * L + M) + L * (L - M) * cheapest(
        capacity, bins, M
    )
    cube = grouped(capacity, bins)
    loss = 0
    for t, h in enumerate(cube):
        loss += sum(
            max(0, t * step.numerator * S - g * step.denominator) * x
            for g, x in zip(weight, h)
        )
    return lower * step, F(loss, 6 * S**4 * step.denominator)


def gain(capacity, weight, L, M):
    bins = list(map(int, (HERE / "unions.txt").read_text(encoding="ascii").split()))
    require(len(bins) == 4096, "complete price table")
    subtotal, loss = protected_value(capacity, weight, L, M, bins, F(1, 500))
    print(
        "Additive triple price lower",
        fmt(subtotal, False),
        "upper loss over ordered triples",
        fmt(loss),
        "net lower",
        fmt(subtotal - loss, False),
        flush=True,
    )
    return subtotal - loss
