"""Charge the actual unused part of an old-later price. See DEEP.md.

The graph and all its matrix fees are fixed before this operation. At
5-hit supports, leave the extra fifth-prime term untouched. At 7-hit
supports there is no change of pair price in the base certificate.
"""

from baseline import S, F, require
from mixed_axes import DEN


class Unused:
    def __init__(self, block, depth, q, f, retain):
        self.block = block
        self.D = depth
        self.q = q
        self.f = f
        self.retain = retain
        n = block.size
        require(len(q) == len(f) == n * (depth + 1) and len(retain) == depth, "allocation dimensions")

    def keep(self, i, j, r, e, cap):
        """Return a sufficient ordinary coefficient on the DEN**2 grid.
        r and e index depth groups starting at zero, D is the deep group.
        """
        block = self.block
        n, w, D = block.size, block.width, self.D
        if not cap or min(r, e) == D:
            return 0
        if block.pool:
            a, b = block.pool.address[0][i], block.pool.address[1][j]
            if a == w - 1 or b == w - 1:
                return 0
        else:
            a, b = i, j
        t = min(r, e)
        if not t:
            # Every eligible first-level edge is used in full.
            return cap
        h = self.retain[t].get((w * r + a, w * (D + 1 + e) + b), 0)
        if not h:
            return 0
        scale = self.q[n * r + i] * self.f[n * e + j] // (2 * S)
        if not scale:
            # A nonzero entry in this case will fail the independent
            # edge-presence test. No nonzero capacity is claimed here.
            return 0
        paid = min(cap, -(-(h * DEN**2) // scale))
        require(0 <= paid <= cap and (paid == cap or scale * paid >= h * DEN**2), "retained price")
        return paid

    def loads(self, model, j, qp, qg, weights, v, prime, lip=0):
        """Return (reduced load by old depth, newly free sign capacity)
        for each later depth group, prior to the uniform mean estimate.
        """
        D = self.D
        require(
            (prime == 5 and j & 7 == 2) or (prime == 7 and j & 15 == 4 and lip > 0),
            "disjoint hit supports",
        )
        need = self.keep
        result = {}
        for e in range(1, D + 1):
            scales = model.grid[e][j]
            restored = 0
            reduced = v.copy()
            for i, prices in model.B[j].items():
                w = weights[i]
                for r in range(D + 1):
                    mass = qg[r][i]
                    if not mass:
                        continue
                    k = int(r == D)
                    raw = prices[k] * DEN
                    cap = 0 if r == D == e else prices[k] * scales[k]
                    paid = need(i, j, r, e, cap)
                    require(0 <= paid <= cap <= raw, "conditional price bound")
                    if cap > paid:
                        restored += (mass << (min(e, r) + 1)) * (cap - paid)
                    available = raw - paid
                    if not available:
                        continue
                    if prime == 5:
                        cut = min(w[k], 2 * available // DEN)
                        require(cut * DEN <= 2 * available, "affine cost")
                    else:
                        cut = min(w[k], 8 * available // (15 * lip))
                        require(15 * lip * cut <= 8 * available, "quadratic cost")
                    if r < D:
                        reduced[r] -= mass * cut
                    else:
                        for a in range(D, len(reduced)):
                            reduced[a] -= qp[a][i] * cut
            require(min(reduced) >= 0, "reduced load")
            result[e] = (reduced, F(restored, S * DEN**2))
        return result
