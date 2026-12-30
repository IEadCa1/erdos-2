"""Prime and prime-power consequences of excluding a fixed largest prime."""

from math import isqrt, prod
from itertools import product


def require(valid, msg):
    if not valid:
        raise ArithmeticError(msg)


def primes(n):
    return [p for p in range(2, n + 1) if all(p % j for j in range(2, isqrt(p) + 1))]


def fold_cost(N, p, a):
    """Number of symbols needed per digit, including possible removals."""
    return p ** (2 * a + 1) + N // p ** (a + 1) - N // p ** (2 * a + 2)


def leading(x):
    # Return a strict four-significant-figure bound without logarithms.
    e = max(0, len(str(x)) - 4)
    a = (x - 1) // (10**e)
    require(a * 10**e < x <= (a + 1) * 10**e, "decimal lower endpoint")
    return a, e


def consequences(last=4493):
    require(3900 <= last <= 7000, "supported horizon")
    above = primes(last + 256)
    further = [p for p in above if p > last]
    require(last in above and further, "prime horizon")
    bound = further[0]
    small = primes(bound)
    count = len(small)
    large = [p for p in small if p > 100]
    require(len(large) == count - 25 and small[-2:] == [last, bound], "prime counts")
    require(isqrt(10000) == 100 and sum(p > 600 for p in large) == count - 109, "rank")
    raw = prod(large)
    first, first_exp = leading(raw)
    print("If the largest prime is forced above", last, "the first projection yields")
    print(
        "  at least",
        count - 25,
        "distinct primes above 100, including at least",
        count - 109,
        "above 600",
    )
    print("  largest prime at least", bound, "and large-prime product above", f"{first}e{first_exp}")
    powers = {}
    for p in small:
        if p > 100:
            powers[p] = 1
            continue
        a = 0
        while fold_cost(10000, p, a) <= bound and p ** (2 * a + 1) < bound:
            a += 1
        require(a > 0, "missing factor")
        powers[p] = a
    extra = {p: e for p, e in powers.items() if e > 1}
    lower = prod(p**e for p, e in powers.items())
    factor, exp = leading(lower)
    require(
        len(primes(100)) == 25 and max(p ** powers[p] for p in primes(100)) < bound,
        "large primes outweigh deficient small factors",
    )
    print("Target exponents beyond the first power", extra)
    print("At least", count - 25, "plus the number of deficient small primes exceed 100")
    print("At least", count, "distinct prime factors in all")
    print("Consequent lower bound for the LCM of every such system >", f"{factor}e{exp}")
    return count, bound, lower


def examples():
    # Check the floor argument independently at small thresholds. Also test
    # the encoding by expanding words rather than relying on exponent algebra.
    n = 0
    for N in range(1, 301):
        for p in range(isqrt(N) + 1, 30):
            for q in range(p, 37):
                require(N // p - N // q <= q - p, "alphabet width")
                n += 1
    words = 0
    for N, p, q, a in [(10, 2, 11, 1), (44, 2, 47, 2), (20, 3, 31, 1), (12, 5, 13, 0)]:
        L = 2 * a + 1
        require(fold_cost(N, p, a) <= q, "example")
        alphabet = []
        seen = set()
        for e in range(1, 3):
            forbidden = []
            for f in range(a + 1):
                h = (a + 1) * e + f
                require(h not in seen and a < h <= e * L, "length")
                seen.add(h)
                forbidden.extend(
                    (d, e, f) for d in range(1, N // p**h + 1) if d % p and d % q and d * q**e * p**f > N
                )
            # Give the forbidden rows distinct last digits, the worst case
            # for the sizing bound. A repeat can only save symbols.
            require(len(forbidden) + p**L <= q, "room")
            alphabet.append(list(range(len(forbidden), len(forbidden) + p**L)))
        for v in product(range(p), repeat=2 * L):
            old = []
            for i in range(2):
                index = sum(v[i * L + j] * p**j for j in range(L))
                old.append(alphabet[i][index])
            recovered = []
            for e, digit in enumerate(old, 1):
                z = alphabet[e - 1].index(digit)
                recovered += list((z // p**j) % p for j in range(L))
                for f in range(a + 1):
                    h = e * (a + 1) + f
                    require(tuple(recovered[:h]) == v[:h], "code truncation")
                    words += 1
    print("Small floor tests", n, "prefix encodings", words)


if __name__ == "__main__":
    examples()
    consequences()
    print("PASS arithmetic of the prime projection and coding")
