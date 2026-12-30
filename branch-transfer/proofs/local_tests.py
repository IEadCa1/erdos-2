"""Small exact models and deliberate rejection tests. No reference logs required."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import gzip
import json
import io
import subprocess

from baseline import S, HERE, build, require
from initial import Initial, STANDARD, LARGER
from haar import targeted_loss, read, outer, group_tables, capacities, forms, build_checker
from census import grid

rng = Random(31137)


def fails(f, label):
    try:
        f()
    except ArithmeticError as e:
        require(label in str(e), f"unexpected failure: {e}")
        return
    raise ArithmeticError("expected failure: " + label)


def contrast(m, t):
    h = 1 << (t - 1)
    return [sum(m[i :: 2 * h]) - sum(m[i + h :: 2 * h]) for i in range(h)]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def random_law(d, complete=False):
    a = [rng.randrange(12) for _ in range(2**d)]
    a[0] += 1
    den = sum(a) + (0 if complete else rng.randrange(20))
    return [F(x, den) for x in a]


def prefixes():
    tested = 0
    for d in range(1, 9):
        for _ in range(28):
            a, b, c = random_law(d), random_law(d, True), random_law(d, True)
            r = F(rng.randint(0, 99), 100)
            high = [r * u + (1 - r) * v for u, v in zip(b, c)]
            previous = sum(a) * sum(c)
            for t in range(1, d + 1):
                x, y, z, w = [contrast(m, t) for m in (a, b, c, high)]
                require([(u - r * v) / (1 - r) for u, v in zip(w, y)] == z, "residual")
                require(sum(map(abs, x)) <= sum(a) <= 1 and sum(map(abs, z)) <= 1, "unit ball")
                for s, h in product((-1, 1), repeat=2):
                    require(1 + s * dot(x, y) + h * dot(x, z) + s * h * dot(y, z) >= 0, "triple")
                delta = (1 << (t - 1)) * dot(x, z)
                exact = (1 << t) * sum(sum(a[i :: 1 << t]) * sum(c[i :: 1 << t]) for i in range(1 << t))
                require(previous + delta == exact and previous >= abs(delta), "prefix and sibling")
                previous = exact
                tested += 1
    print("Prefix identities, sibling tests and signed triples", tested, "through depth 8")


def rounding():
    # At one endpoint a residual can share an index with the other vector.
    count = 0
    for _ in range(144):
        d = rng.randrange(2, 30)
        e = rng.randrange(2, 30)
        a = ([(0, 1 - d), (2, d)], 1)
        b = ([(1, -1), (2, e)], e - 1)
        if rng.randrange(2):
            a = ([(1, -1), (2, d)], d - 1)
        for paired, h in product((False, True), (-47, 1, 17)):
            c = b if paired else a
            A = Counter()
            diag = [0] * 3
            outer(A, diag, h, a, c, paired)
            for v in product(range(-2, 3), repeat=3):

                def val(x):
                    return F(sum(v[i] * w for i, w in x[0]), x[1])

                left = sum(t * t * r for t, r in zip(v, diag)) + 2 * sum(
                    w * v[i] * v[j] for (i, j), w in A.items()
                )
                right = h * val(a) * val(c) * (2 if paired else 1)
                require(left <= right, "outer product rounding")
                count += 1
    print("Rounded quadratic forms on integer vectors", count)


def interpolation():
    count = 0
    for m, b, p in product(range(10), repeat=3):
        shift = min(F(1), F(m, b + p)) if b + p else F(1)
        fee = targeted_loss([m], [b], [p])
        for k in range(21):
            x = F(k, 20)
            value = (1 - x) * (m - shift * b) + x * shift * p
            require(fee >= value, "reserve interpolation")
            count += 1
    print("Interpolated reserve costs", count)


def certificates(tmp):
    # Dummy block containing 2 only. The artificial positive prices test the
    # certificate parser and accounting, without invoking a covering theorem.
    block = Initial(37)
    block.odd = ()
    block.primes = (2,)
    block.size, block.full = 1, 0
    unit = 10**11
    slope = 8 * unit // 10
    v = [unit // 5] + [unit * (124 + 30 * i) // 100 for i in range(1, 29)]
    top = ([1, unit, slope, 28, 0], [v + [slope * (i + 1) - x for i, x in enumerate(v)]])
    bot = ([1, unit, slope, 28, 1], [v])
    with redirect_stdout(io.StringIO()):
        data = block.tables(10001, top, bot, F(0))
    c, u, q, f, y, ls, gap = group_tables(10001, 3, data, block)
    budget = [0] * 4
    eligible = list(capacities(3, c, u, q, f, budget, block))
    require(eligible and not ls, "binary only")
    t, i, j, w = next(e for e in eligible if e[0] == 1)
    source = ["C90-Haar-1 10001 3", "0 0 0 0", "1 1 1", "1", f"{i} {j} {w}", "0"]
    source += [" ".join(["1000000"] * 8), "0"] * 3
    path = tmp / "dummy.gz"

    def load(lines):
        path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode("ascii"), mtime=0))
        return read(path, block)

    def trial(lines):
        with redirect_stdout(io.StringIO()):
            return forms(tmp, data, load(lines), block=block)

    trial(source)
    cases = [
        (0, "C90-Haar-1 10001 0", "domain"),
        (0, "C90-Haar-1 1 3", "domain"),
        (1, "0 0 0", "record length"),
        (1, "-1 0 0 0", "reserves"),
        (2, "0 0 17", "balance multiplier"),
        (3, "-1", "count"),
        (4, f"{i} {j} {w + 1}", "edge overdraw"),
        (4, "0 1 1", "ineligible"),
        (6, "-1 " + "1 " * 7, "auxiliary prices"),
        (6, "1000000 " * 7, "auxiliary prices"),
        (7, "1\n0 0 2 1 1 3", "triple"),
        (7, "1\n0 1 2 1 0 3", "triple"),
        (7, "1\n0 1 8 1 1 3", "triple"),
        (11, "0\n9", "trailing data"),
    ]
    for k, s, msg in cases:
        bad = source.copy()
        bad[k] = s
        fails(lambda: trial(bad), msg)
    dup = source[:3] + ["2", source[4]] + source[4:]
    fails(lambda: trial(dup), "retained entry")
    fails(lambda: outer(Counter(), [0], 1, ([(0, 1)], 0), ([(0, 1)], 1), True), "singular")
    v2 = source.copy()
    v2[0] = v2[0].replace("Haar-1", "Haar-2")
    trial(v2 + ["1", "0 2 1 -1 3"])
    invalid = ["1 1 1 1 1", "0 8 1 1 1", "0 1 1 2 1", "0 1 3 1 1", "0 1 1 1 -1"]
    for row in invalid:
        fails(lambda: trial(v2 + ["1", row]), "sibling record")
    v3 = source.copy()
    v3[0] = v3[0].replace("Haar-1", "Haar-3")
    trial(v3 + ["1", "0 0 1 -1 3", "1", "0 1 2 0 -1 1 4"])
    bad3 = ["0 1 2 3 1 1 1", "0 1 1 0 1 1 1", "0 1 2 1 2 1 1", "0 1 2 1 -1 1 -1", "0 1 8 0 1 1 1"]
    for row in bad3:
        fails(lambda: trial(v3 + ["0", "1", row]), "three-level record")
    v4 = source.copy()
    v4[0] = v4[0].replace("Haar-1", "Haar-4")
    v4 += ["0", "0", "1"]
    compact = trial(v4 + ["0 1 2 3 0 2 270 8"])
    # A direct matrix-by-matrix comparison between a compact record and
    # its general signed-polynomial representation on nonadjacent levels.
    from quadruples import four_cuts, EDGES

    vector = four_cuts()[270]
    record = {
        "levels": [1, 3],
        "variables": [0, 1, 2, 3],
        "constant": vector[0],
        "units": 64,
        "terms": [[x, z, vector[1 + k], vector[7 + k]] for k, (x, z) in enumerate(EDGES)],
    }
    extra = tmp / "linear.json"

    def matrices():
        return [(tmp / f"digit{j}.txt").read_bytes() for j in (1, 2, 3)]

    actual = matrices()

    def apply_inequality(entry):
        extra.write_text(json.dumps([entry]))
        with redirect_stdout(io.StringIO()):
            return forms(tmp, data, load(source), block=block, word_prices=extra)

    require(apply_inequality(record) == compact and matrices() == actual, "generic word prices differ")
    fails(lambda: apply_inequality(dict(record, levels=[1, 4])), "digits")
    fails(lambda: apply_inequality(dict(record, variables=[1, 2, 3, 8])), "law index")
    fails(lambda: apply_inequality(dict(record, units=1)), "nonintegral pair price")
    print("Identical three input matrices for general and compact word inequalities")
    bad4 = [
        "0 1 2 2 0 1 0 1",
        "0 1 2 3 1 1 0 1",
        "0 1 2 3 0 2 272 1",
        "0 1 3 4 0 1 -1 1",
        "0 1 2 3 0 1 0 0",
    ]
    for row in bad4:
        fails(lambda: trial(v4 + [row]), "four-word record")
    print(
        "Four tiny price files accepted, malformed controls rejected",
        len(cases) + 2 + len(invalid) + len(bad3) + len(bad4),
    )


def matrices(tmp):
    # Check a negative determinant and an input containing a duplicate edge.
    # The scaled direct test and the two support orderings read the same file.
    test = tmp / "pair.txt"
    pooled = Initial(43, HERE / "support43.txt")
    configs = (STANDARD, LARGER, pooled)
    for b, dense in product(configs, (False, True)):
        program = build_checker(tmp, b, dense, b is pooled)
        for edges, ok in (([10**7], True), ([10**9], False), ([10, 11], False)):
            txt = f"2 {len(edges)} 3\n100000000 100000000\n0 0\n"
            test.write_text(txt + "".join(f"0 1 {w}\n" for w in edges), encoding="ascii")
            result = subprocess.run([str(program), str(test)], cwd=tmp, capture_output=True)
            require(
                (result.returncode == 0) == ok
                and (b"positive integer lower pivots 2" in result.stdout) == ok,
                "elimination",
            )
        # The off-diagonal alone has a negative eigenvalue on (1,1).
        # The outer product with power 3 and u_i = 2^45 adds 2^28
        # on that line and leaves the other eigenvalue unchanged.
        for u, ok in ((0, False), (2**45, True)):
            test.write_text(
                f"2 1 3\n100000000 100000000\n{u} {u}\n0 1 -150000000\n",
                encoding="ascii",
            )
            result = subprocess.run([str(program), str(test)], cwd=tmp, capture_output=True)
            require(
                (result.returncode == 0) == ok
                and (b"positive integer lower pivots 2" in result.stdout) == ok,
                "outer product on the negative eigenvector",
            )
    print("Six integer elimination configurations accepted two positive examples and rejected three controls")


def driver(tmp, source, code):
    src = tmp / "unit.cpp"
    src.write_text(
        '#define main unused_program\n#include "'
        + (HERE / source).as_posix()
        + '"\n#undef main\n'
        + code,
        encoding="ascii",
    )
    return build(tmp, "unit", src, ["-Wno-return-type"])


def potential(tmp):
    program = driver(
        tmp,
        "reciprocal.cpp",
        r"""
using namespace reciprocal;
int main(){
    Z y,a,m,n,l,e;
    while(cin>>y>>a>>m>>n>>l>>e){
        Active r{m,n,l};
        cout<<num(phi(y,a,r,int(e)))<<' ';
        int left=int(m%900),right=1100+int(l%900);
        Curve c;
        c.chord(left,right,y,a);
        for(int j=left;j<right;j+=77)
            cout<<num(c.diff[left].A+floor_div(c.diff[left].B,GRID-j))<<' ';
        cout<<'\n';
    }
}
""",
    )
    cases = []
    for _ in range(1400):
        y, a = (rng.randint(-20000, 50000) for k in range(2))
        n = rng.randint(1, 10000)
        cases.append((y, a, n, rng.randint(0, n), rng.randint(n, 30000), rng.randint(0, 18)))
    rows = subprocess.check_output(
        [str(program)], input="".join(" ".join(map(str, r)) + "\n" for r in cases), text=True, cwd=tmp
    ).splitlines()
    require(len(cases) == len(rows), "control count")
    chords = 0
    for r, line in zip(cases, rows):
        y, a, n, lo, hi, e = r
        lower = max(F(lo, n), F(1, 1 << (5 + e)))
        upper = F(hi, n)
        z, *prices = map(int, line.split())
        for t in (lower, upper):
            require(z <= t * y + a / t, "ratio endpoint")
        if y > 0 and a > 0 and lower**2 <= F(a, y) <= upper**2:
            require(z <= 0 or z * z <= 4 * a * y, "ratio interior")
        l = n % 900
        h = 1100 + hi % 900
        val = lambda i: F(2048, 2048 - i)
        js = range(l, h, 77)
        require(len(js) == len(prices), "sample grid")
        for j, v in zip(js, prices):
            f = (val(j) - val(l)) / (val(h) - val(l))
            exact = (1 - f) * y + f * a
            require(0 <= exact - v < 3, "directed chord")
            chords += 1
    print("Reciprocal minima", len(rows), "independent rational chord evaluations", chords)


def count_test(tmp):
    # Artificial, small conditional law. Compare the actual directed C++ loops
    # to exhaustive summation over both the activated set and its marked subset.
    primes = [37, 47, 59, 71, 101, 131, 181]
    rates = [87500, 120000, 135000, 147000, 167000, 180000, 215000]
    sig = []
    for p, a in zip(primes, rates):
        w = F(p * (10**6 - a), 10**6)
        m = w**128
        b = (m.numerator // m.denominator).bit_length() - 1
        sig.append((1 / w, b))
    ts = [1, 3, 5, 9, 18, 64]
    data = [1, 6, 6, 2, 1, 0]
    m = [F(v, 16) for v in data]
    v0 = 436
    low = F(213, 4)
    high = F(267, 4)
    supplied = [str(grid(i, 128)) for i in range(129)]
    program = driver(
        tmp,
        "census.cpp",
        r"""
int main(){
    for(auto& x:expgrid)cin>>x;
    log_factor=expgrid[R-1]/2;
    int t,n,b;
    cin>>n;
    mass.resize(n+1);inv_mass.resize(n+1);
    fill(leftmost,leftmost+INDEX,V+1);
    fill(rightmost,rightmost+INDEX,-1);
    leftmost[0]=rightmost[0]=436;
    for(int i=1;i<=n;i++){
        cin>>t>>b;
        index_t[t]=i;counts.push_back(t);
        for(int h=0;h<TYPES;++h){
            int factor2=t%2==0?2:1,factor3=t%3==0?3:1;
            int u=t;
            if(h&1)u=u/factor2*(factor2+1);
            if(h&2)u=u/factor3*(factor3+1);
            fresh[h][u]+=(A/16)*b;
        }
    }
    for(int z=1;z<=n;z++)for(int k=z;k<=n;k++){
        L w=fresh[0][counts[k-1]]/4;
        mass[z].a[436]+=w;
        inv_mass[z].a[436]+=ceildiv(w,counts[k-1]);
    }
    for(int f=0;f<TYPES;++f)for(int i=HEIGHT;i>0;i--){
        mass_tail[f][i]=mass_tail[f][i+1]+fresh[f][i];
        reciprocal_tail[f][i]=reciprocal_tail[f][i+1]+fresh[f][i]/i;
    }
    for(auto& v:ceiling_u)v=4;
    for(int l=0;l<=H;l++)for(int j=0;j<=l;j++){
        binom[l][j]=(!j||j==l)?1:binom[l-1][j]+binom[l-1][j-1];
        pref[l][j]=binom[l][j]+(j?pref[l][j-1]:0);
    }
    pr[0][0][0]=A;rough[0]=A;
    int p,a;
    while(cin>>p>>a>>b)step(p,a,b);
    close_group(53250000,66750000,37);
    for(int j=2;j<=6;++j){
        cout<<charges[0][j]<<' '<<fees[j];
        for(int f=1;f<TYPES;f++)cout<<' '<<charges[f*(U+1)][j];
        cout<<'\n';
    }
}
""",
    )
    supplied.append(str(len(ts)))
    supplied.extend(f"{t} {a}" for t, a in zip(ts, data))
    supplied.extend(f"{p} {a} {b}" for p, a, (_, b) in zip(primes, rates, sig))
    rows = subprocess.check_output([str(program)], input="\n".join(supplied) + "\n", cwd=tmp, text=True)
    out = [list(map(int, r.split())) for r in rows.splitlines()]

    def frac(l, j, t, x):
        s = sum(comb(l, i) for i in range(j + 1))
        return max(0, min(1, (s - x / t) / comb(l, j)))

    def succ(x):
        return prod(w if bit else 1 - w for bit, (w, b) in zip(x, sig))

    for j in range(2, 7):
        u = sum(
            succ(x) * sum(v * frac(sum(x) + j, j, 4 * t, low) for t, v in zip(ts, m))
            for x in product((0, 1), repeat=len(sig))
        )
        u = max(u, F(1, 16))
        actual = F(out[j - 2][0], S)
        require(u <= actual <= u + F(1, 10**13), "conditional cap")
        for group in (1, 2, 3):

            def extra(t):
                r = F(4 * t)
                if group & 1:
                    r *= F(3, 4) if t % 2 == 0 else 1
                if group & 2:
                    r *= F(2, 3) if t % 3 == 0 else 1
                return r

            exact = sum(
                succ(x) * sum(v * frac(sum(x) + j, j, extra(t), low) for t, v in zip(ts, m))
                for x in product((0, 1), repeat=len(sig))
            )
            exact = max(exact, F(1, 16))
            require(exact <= F(out[j - 2][group + 1], S) <= exact + F(1, 10**13), "2 and 3 cofactor cap")
        ideal = F(0)
        for k, (w, b) in enumerate(sig):
            # 0 is a miss, 1 an unused hit, 2 a selected one.
            for x in product(range(3), repeat=k):
                if x.count(2) != j:
                    continue
                l = k - x.count(0)
                g = b + sum(r for z, (_, r) in zip(x, sig) if z == 2)
                weight = succ(x) * w
                power = 4 * v0 + g - 6272
                e, r = divmod(power, 128)
                cap = min(1 - F(1, 1 << (j - 1)), F(grid(r, 128, True), S) * F(2) ** e / u)
                ideal += weight * cap * sum(v * frac(l, j, t, high) / 4 for t, v in zip(ts, m))
        debit = F(out[j - 2][1], S)
        require(0 <= ideal - debit < F(1, 10**13) and debit > 0, "row debit")
    print("Seven primes, four cofactor types and all five retained degrees verified")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="c90-unit-") as folder:
        tmp = Path(folder)
        prefixes()
        rounding()
        interpolation()
        certificates(tmp)
        matrices(tmp)
        potential(tmp)
        count_test(tmp)
        print("PASS small exact tests and negative controls")
