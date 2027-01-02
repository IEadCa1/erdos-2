"""Verify the updated parity tables, signed pressure and two-endpoint trit rule."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
import transfer
from transfer import HERE, retune, replace


def install(src, route, prices=HERE / "prices", record=False):
    transfer.install(src)
    for name in ("coupled-marks.gz", "coupled-right.gz", "coupled-right.hgz"):
        copyfile(prices / name, src / name)
    copyfile(prices / (route + ".gz"), src / "parity-five.gz")
    for name in ("trit_hull.py", "trit_reserve.py", "joint_pressure.py"):
        copyfile(HERE / name, src / name)
    if record:
        # The path is the per-run output directory. These records are
        # outputs only and are never read back as verification inputs.
        replace(
            src / "secant_profiles.py",
            "        left = []",
            """        import json
        with (tmp/"laws.json").open("x",encoding="ascii") as out:
            json.dump([self.payments.laws, self.payments.marked.bills[1]],out,
                      separators=(",",":"))
        left = []""",
        )
    replace(
        src / "deeper.py",
        "                    value=value,large=large)",
        "                    value=value,large=large,tighten=True)",
    )
    replace(
        src / "retuned_driver.py",
        "secants.weights[1]=(F('31/64'),F(13,1024))",
        """secants.weights[1]=(F(123,256),F(1,64))
        demand(secants.cut==F(425,100000), "archived split")
        secants.cut=F(18,1000)
        demand(0<secants.cut<F(1,50), "new split")
        demand(not self.preparing,"fifth round replay only")
        with gzip.open(Path(__file__).with_name("parity-five.gz"),"rt",encoding="ascii") as stream:
            demand(stream.readline().split()==["C90-parity-five",self.route],"parity price route")
            high=list(map(int,stream.readline().split()))
            demand(len(high)==18432 and 0<min(high)<=max(high)<1<<49 and
                   not stream.read().strip(),"upper interval price")
            self.active[3]=high
        print("Upper interval rank",secants.weights[1][0],"pressure",secants.weights[1][1],
              "split",secants.cut,flush=True)""",
    )
    replace(
        src / "secant_profiles.py",
        "            err = sum(max(F(), F(g) - rho * s) for g, s in zip(gains, left))",
        """            from joint_pressure import collect
            err=collect(self,rho,gains,left,lengths,q)""",
    )
    replace(
        src / "haar.py",
        "            linked = variation_price(cap, q, slack, diagonal, room, raises, incident)",
        """            from joint_pressure import reconcile
            require(secants is not None and K==10001,"pressure ownership")
            linked=reconcile(secants,block,cap,q,slack,diagonal,room,raises,incident)""",
    )
    replace(
        src / "haar.py",
        "            loss = min(loss, linked)",
        """            # The two provisional losses ignore the signed
            # pressure corrections and are diagnostic only.
            loss=linked""",
    )


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--direct", action="store_true")
    cli.add_argument("--dense", action="store_true")
    cli.add_argument("--keep", type=Path)
    cli.add_argument("--sources", type=Path)
    cli.add_argument(
        "--prices",
        type=Path,
        default=HERE / "prices",
        help="directory of alternative integer proposals",
    )
    cli.add_argument(
        "--record",
        action="store_true",
        help="also retain the residual laws in the --keep folder",
    )
    opt = cli.parse_args()
    if opt.record and not opt.keep and not opt.sources:
        cli.error("--record requires --keep or --sources")
    route = "direct" if opt.direct else "alternate"
    if opt.sources:
        opt.sources.mkdir(parents=True, exist_ok=False)
        src, _ = retune.install(opt.sources, False)
        install(src, route, opt.prices.resolve(), opt.record)
        print("PASS prices and source assembly only")
        return
    with TemporaryDirectory(prefix="repriced-") as d:
        retune.replay(
            opt.keep or Path(d) / "output",
            not opt.direct,
            False,
            opt.dense,
            lambda src: install(src, route, opt.prices.resolve(), opt.record),
        )
    print("PASS repriced upper interval and signed deficits, K=10001")


if __name__ == "__main__":
    main()
