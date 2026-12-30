"""Use old contacts as a price in two intervals for one parity contrast.

The old tie order must be the same whichever interval contains the
actual contrast. Use the minimum ordinary diagonal allowance at every
vertex in the choice of reserves. Charge each actual diagonal in full.
"""

import gzip
from fractions import Fraction as F
from subprocess import check_output

from baseline import HERE, S, fmt, require
from common_error import scaled
from contrast_budget import MARGIN, RATE

N = 16384
WIDE = 18432
M = N // 2
STEP = M // 4


def vector(stream, n, lo, hi):
    a = list(map(int, stream.readline().split()))
    require(len(a) == n and min(a) >= lo and max(a) <= hi, "interval profile")
    return a


def aux_price(i, j, h, q, u, beta, eta):
    if j >= M:
        return h * eta[i] // RATE
    require(i < STEP, "first depth")
    z = q[i] * u[j] * beta[j]
    if j < STEP:
        z = min(z, q[j] * u[i] * beta[i])
    return z // (2 * S * RATE)


class Secants:
    def __init__(self, filename):
        with gzip.open(HERE / filename, "rt", encoding="ascii") as stream:
            version, right = stream.readline().split()
            require(version == "C90-secant-1", "interval header")
            self.cut = F(right)
            require(0 < self.cut < F(1, 100), "split threshold")
            self.beta = vector(stream, M, 0, RATE)
            self.eta = vector(stream, M, 0, RATE)
            self.deep = [vector(stream, N, 1, (1 << 49) - 1) for _ in range(2)]
            self.weights = []
            self.replacements = []
            for j in range(2):
                a, rho = map(F, stream.readline().split())
                require(0 < a <= 2 and 0 <= rho <= F(1, 4), "interval weights")
                self.weights.append((a, rho))
                self.replacements.append(vector(stream, WIDE, 1, (1 << 49) - 1))
            require(not stream.read().strip(), "excess prices")
        self.common = list(map(min, zip(*self.replacements)))
        self.fees = []
        self.payments = None

    def set_prices(self, proofs, add):
        for (items, cuts), row in zip(
            proofs, [self.common[:N]] + self.deep, strict=True
        ):
            require(len(items) >= N, "ordinary coordinates")
            items[:N] = row
        require(len(add) == WIDE - N, "marked coordinates")
        add[:] = self.common[N:]

    def bound(self, cap, B):
        require(len(self.fees) == 2 and self.cut <= B <= cap, "two cases")
        prices = []
        for j, ((a, rho), fee) in enumerate(zip(self.weights, self.fees)):
            lhs, rhs = (F(), self.cut) if j == 0 else (self.cut, B)

            def endpoint(x, a=a, rho=rho):
                return (a * x) ** 2 + rho * (cap - x)

            value = fee + max(endpoint(lhs), endpoint(rhs))
            print(
                "Interval",
                j + 1,
                "endpoints",
                fmt(lhs, False),
                fmt(rhs),
                "total relative to common diagonal upper",
                fmt(value),
            )
            prices.append(value)
        print(
            "Case split, first charge after pressure upper",
            fmt(max(prices)),
            flush=True,
        )
        return max(prices)

    def write(self, tmp, form, diag, w, prices, q, u, limits, z, z1, equilibrate):
        from haar import powers_of_two

        require(
            len(diag) == len(w) == WIDE + 1
            and len(q) == len(u) == M
            and len(z) == len(z1) == N,
            "price dimensions",
        )
        left = []
        for beta, c, v, before, after in zip(self.beta, limits, q, z, z1):
            # Pooled-away old groups have zero incident exposure.
            r = F(c, S) - MARGIN - F(beta, RATE)
            require(
                0 <= after <= before and (not v or r >= 0), "old pressure allowance"
            )
            left.append(int(v * r) - (before - after))
        previous = F()
        for j, ((a, rho), values) in enumerate(zip(self.weights, self.replacements)):
            lengths = [x - y for x, y in zip(values, self.common)]
            require(min(lengths) >= 0, "common allowance")
            newdiag = [x + y for x, y in zip(diag, lengths + [0], strict=True)]
            balance, exponent = scaled(w, 0, a)
            gains = [0] * M
            total = active = 0
            p1, q1 = rho.numerator, rho.denominator
            p2, q2 = previous.numerator, previous.denominator
            for (i, k), h in prices.items():
                require(0 <= i < M and i < k < N and h > 0, "original early pair")
                v = aux_price(i, k, h, q, u, self.beta, self.eta)
                new = v * p1 // q1
                change = new - v * p2 // q2
                if change:
                    form[i, k] += change
                if not new:
                    continue
                active += 1
                gains[i] += 2 * new
                if k < M:
                    gains[k] += 2 * new
                total += 2 * new
            previous = rho
            err = sum(max(F(), F(g) - rho * s) for g, s in zip(gains, left))
            self.fees.append((sum(lengths) + err - total) / S)
            print(
                "Pressure contacts",
                j + 1,
                active,
                "gross lower",
                fmt(F(total, S), False),
                "deficit correction upper",
                fmt(err / S),
                "additional diagonal upper",
                fmt(F(sum(lengths), S)),
                flush=True,
            )
            if self.payments is not None:
                # This is an alternative interval. Its link prices need
                # not agree with those of the other interval.
                terms, fee = self.payments.insert(j, newdiag)
                self.fees[-1] += fee
                for address, amount in terms.items():
                    form[address] += amount
            scales = (
                powers_of_two(newdiag, balance, exponent)
                if equilibrate
                else [1] * (WIDE + 1)
            )
            path = tmp / ("digit1.txt" if not j else "upper.txt")
            with path.open("w", encoding="ascii") as stream:
                newdiag = [x * s * s for x, s in zip(newdiag, scales, strict=True)]
                balance = [x * s for x, s in zip(balance, scales, strict=True)]
                require(
                    0 < min(newdiag) <= max(newdiag) < 1 << 49
                    and 0 <= min(balance) <= max(balance) < S,
                    "interval congruence",
                )
                print(
                    WIDE + 1, sum(h != 0 for h in form.values()), exponent, file=stream
                )
                print(*newdiag, file=stream)
                print(*balance, file=stream)
                for (i, k), h in form.items():
                    v = h * scales[i] * scales[k]
                    require(0 <= i < k <= WIDE and abs(v) < 1 << 49, "interval entry")
                    if v:
                        print(i, k, v, file=stream)
            if self.payments is not None:
                for address, amount in terms.items():
                    form[address] -= amount

    def verify_other(self, tmp, exe):
        text = check_output([str(exe), str(tmp / "upper.txt")], text=True).strip()
        require("positive integer lower pivots 18433," in text, "second first matrix")
        print("upper parity interval", text, flush=True)
