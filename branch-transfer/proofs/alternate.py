"""A second finite calculation, a size-biased tail and the same residue proof."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from subprocess import check_output
from baseline import HERE, F, S, Path, P, prod, require, law, fmt, build, finite
import tilted
from coupled import read_certificate, verify
from triangles import graph


def run(tmp, k):
    rates = list(map(int, (HERE / f"schedule{k}.txt").read_text().split()))
    require(len(rates) == 21210 and all(0 < x < 500000 for x in rates), "rate domain")
    (tmp / "deltas.txt").write_text(" ".join(map(str, rates)))
    (tmp / "density.txt").write_text(str(int(S * prod(F(p - 1, p) for p in P[1:]))))

    def table(up):
        exe = build(
            tmp,
            "second" + str(int(up)),
            HERE / "alternate.cpp",
            ["-Wno-return-type"] + (["-DUPPER_PRICE"] if up else []),
        )
        lines = check_output([str(exe), str(k)], cwd=tmp, text=True).splitlines()
        nums = [list(map(int, line.split())) for line in lines]
        return nums[0][:-1], nums[1:], nums[0][-1]

    with ThreadPoolExecutor(2) as pool:
        up = pool.submit(table, True)
        down = pool.submit(table, False)
        ps = tilted.all_primes(10**7)
        require(
            ps[:11] == P
            and len(ps) == 664579
            and ps[21220] == 239999
            and sum(p.bit_length() - 1 for p in ps) == 14094680,
            "sieve",
        )
        q, w = tilted.old_block(k, P)
        require((q, w) == law(k), "old table check")
        mass, mean, third, old = tilted.biased_initial(P, w)
        require(mass == q[-1], "normalization")
        early = list(zip(ps[11:21221], rates, [10**6] * 21210))
        later = [
            (p, 4500 if p <= 500000 else 4288 if p <= 1500000 else 4713 if p <= 4000000 else 4388, 10000)
            for p in ps[21221:]
        ]
        mid = tilted.mid(mean, early, later, old)
        cubic = tilted.cubic(third, early + later)
        d = F(511, 1000)
        c1 = 1 / (1 - d)
        tail = 4 * c1 * cubic / (27 * d**2 * 169 * (26 - F(7001, 1000) * c1) * len(ps) ** 2)
        print("Tilted remainder upper", fmt(mid + tail), flush=True)
        a, b = up.result(), down.result()
    require(a[2] == b[2] and a[2] > 0, "state counts")
    print("Discount state count", a[2], flush=True)
    extra = []
    cost = finite(k, q, w, mid + tail, a[:2], b[:2], extra)
    return cost, extra, a[:2], b[:2], mid + tail


if __name__ == "__main__":
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("--cutoff", type=int, default=12780)
    arg.add_argument("--dense", action="store_true")
    args = arg.parse_args()
    k = args.cutoff
    with TemporaryDirectory(prefix="c90-alternate-") as path:
        folder = Path(path)
        print("Alternative recurrence at", k, flush=True)
        t = run(folder, k)
        cert = read_certificate(HERE / f"coupled{k}.txt.gz")
        require(cert[0] == k, "witness cutoff")
        # The tighter comparison may permit a larger weight than this
        # enclosure. Rebuild and check the forms using the smaller weights.
        edges, raw, later, _, _, _, _, _, _ = graph(k, t, cert[3])
        proposed = cert[8]
        retained = {
            ij: min(h, (raw if ij[1] < 3072 else later).get(ij, 0) // 8) for ij, h in proposed.items()
        }
        print("Capped prices", sum(proposed[ij] != h for ij, h in retained.items()))
        cert = cert[:8] + ({ij: h for ij, h in retained.items() if h}, cert[9])
        checker = build(folder, "matrix", "psd.cpp" if args.dense else "sparse.cpp")
        verify(folder, t, cert, checker)
