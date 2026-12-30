"""Reference tests for the root substitution and the incidence counts.

Capture intermediate data from chain.hpp and compare with plain lists of
divisors. The production programs compile their own uninstrumented copy.
"""

from fractions import Fraction as F
from math import gcd
from pathlib import Path
from random import Random
from subprocess import check_output
from tempfile import TemporaryDirectory

from baseline import HERE, build, require
from initial import STANDARD
from prime_pair import trials

PRIMES = tuple(STANDARD.primes)


def divisors(x, primes):
    out = [1]
    for p in primes:
        power = 1
        original = out[:]
        while x % p == 0:
            power *= p
            x //= p
            out.extend(t * power for t in original)
    require(x == 1, "test uses an initial product")
    return sorted(out)


def short_signature(limit, primes):
    bits = {}
    for p in primes:
        v = p
        while v <= limit:
            bits[v] = 1 << len(bits)
            v *= p
    return bits


def probe(folder, alternate):
    code = (HERE / "chain.hpp").read_text(encoding="ascii")
    left, rest = code.split("            I linear,upper;")
    _, right = rest.split("        }\n    }\n};\n\nstatic vector<Group>")
    require("begin_groups" in right, "expected collector")
    # Keep the data preparation verbatim. In place of the value function,
    # read out the surrogate signature and a short-divisor checksum.
    capture = r"""
            cout<<e<<" "<<q<<" "<<t<<" "<<signature<<" "<<(long long)correction<<"\n";
        }
        (void)support; (void)mass; (void)prior;
    }
};
}
"""
    driver = r"""
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t; using L=int64_t; using I=__int128_t;
#ifdef CHAIN_ALTERNATE
const int B=360;
#else
const int B=351;
#endif
U bit[400], bits[50][10];
L price[400],coef[400];
"""
    run = r"""
int main(){
    static_assert(chain::limit_n == 100000000000LL, "root threshold");
    int offset=0;
    for (int p:{2,3,5,7,11,13,17,19,23,29,31}){
        int e=0;
        for(int v=p;v<=B;v*=p)bit[v]=bits[p][++e]=U(1)<<offset++;
    }
    for(int d=1;d<=B;++d)price[d]=coef[d]=1+d*(d+3);
    int b,height;
    L n;
    while(cin>>b>>n>>height){
        U word=0;
        vector<int>ds;
        for(int i=1;i<=B;++i)if(n%i==0){ds.push_back(i);word|=bit[i];}
        chain::Group g(b);
        g.charge(n,height,0,word,ds,1,{});
        cout<<"end\n";
    }
}
"""
    source = folder / "probe.cpp"
    source.write_text(driver + left + capture + run, encoding="ascii")
    return build(folder, "probe", source, ["-DCHAIN_ALTERNATE"] if alternate else [])


def roots(folder, alternate):
    rng = Random(4182)
    limit = 360 if alternate else 351
    bits = short_signature(limit, PRIMES)
    tests = []
    for b in (
        3,
        4,
        8,
        12,
        15,
        25,
        27,
        39,
        49,
        56,
        66,
        69,
        76,
        77,
        78,
        80,
        81,
        91,
        96,
        100,
        104,
    ):
        core = b // (b & -b)
        for i in range(10):
            n = core
            if i == 0:
                n = 1
            elif i == 1:
                n *= core**2
            else:
                for _ in range(5):
                    n *= rng.choice(PRIMES[1:7])
            tests.append((b, n, len(divisors(n, PRIMES))))
    lines = iter(
        check_output(
            [str(probe(folder, alternate))],
            input="".join(f"{b} {n} {t}\n" for b, n, t in tests),
            text=True,
            cwd=folder,
        ).splitlines()
    )
    checks = 0
    changes = 0
    for b, n, _ in tests:
        for e in range(19):
            R = n * 2**e
            if R % b:
                continue
            stage, q, h, mask, cost = map(int, next(lines).split())
            require(stage == e, "binary depth")
            actual = [d for d in divisors(R, PRIMES) if d % b]
            group = [p for p in PRIMES if b % p == 0]
            outside = R
            for p in group:
                while outside % p == 0:
                    outside //= p
            active = [d for d in divisors(R // outside, group) if d % b]
            require(
                outside % q != 0 and h == len(actual),
                "fresh alphabet and divisor count",
            )
            changes += int(q < max(group))
            other = divisors(outside, PRIMES)
            small = sorted(
                d * q**i
                for i in range(min(len(active), 10))
                for d in other
                if d * q**i <= limit
            )
            require(all(a <= v for a, v in zip(actual, small)), "no new short failure")
            require(
                mask == sum(bits.get(d, 0) for d in small),
                "prime powers through cutoff",
            )
            require(cost == sum(1 + d * (d + 3) for d in small), "all small divisors")
            checks += 1
        require(next(lines) == "end", "root synchronization")
    require(changes > 0 and next(lines, None) is None, "smaller chain used")
    print("Divisor threshold", limit, "cases", checks, "smaller bases", changes)


def incidences():
    count = 0

    def remove(t, p):
        while not t % p:
            t //= p
        return t

    # Repeated p powers in both indices are included.
    for p in (3, 5, 7, 11, 67, 71):
        for index in range(6, 116):
            d = remove(index, p)
            for other in range(6, 121):
                if index == other:
                    continue
                z = remove(other, p)
                g = gcd(d, z)
                a = other // g
                require(
                    gcd(d // g, a) == 1
                    and index * a == d * z // g * (index // d) * (other // z),
                    "incidence denominator",
                )
                count += 1
    # The most expensive j partners can occupy at most j other colors.
    rng = Random(71)
    deletions = 0
    for p in (3, 5, 7):
        for _ in range(48):
            shares = []
            for _ in range(p - 1):
                law = [rng.randint(0, 17) for _ in range(5)]
                shares.extend(F(x, sum(law)) for x in law)
            shares.sort(reverse=True)
            for j in range(p - 1):
                require(sum(shares[j:]) >= p - 1 - j, "deleting partners")
                deletions += 1
    print("Pair identities", count, "partner deletions", deletions)


def projection():
    for p in (67, 71):
        observed = []
        for n in range(10001, 30001):
            if n % p == 0 or n % 73:
                continue
            a = n
            while a % 73 == 0:
                a = a // 73 * p
            if a <= 10000:
                observed.append(a)
        require(sorted(observed) == sorted(trials(p)), "projected rows")
    # Conditioning a later product on a binary interval gives a final segment.
    hits = 0
    for e in range(12):
        for cut in range(e + 2):
            s = list(range(cut, e + 1))
            for j in range(1, 8):
                require(
                    sum(i < j for i in s) * (e + 1) <= min(e + 1, j) * len(s), "chord"
                )
                hits += 1
    print("Checked both prime projections and", hits, "binary segments")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-chains-test-") as name:
        for alternate in (False, True):
            roots(Path(name), alternate)
    incidences()
    projection()
    print("PASS two chain encodings and independent incidence checks")
