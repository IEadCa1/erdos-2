"""Regenerate the 10001 matrices, their primal checks and fixed price ledger."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import os
import observe

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parent / "transfer-10001"
sys.path.insert(0, str(TRANSFER))
import verify
import driver


class Copy:
    def __init__(self, stream):
        self.stream = stream
        self.rows = []

    def write(self, text):
        self.stream.write(text)
        self.rows.append(text)
        return len(text)

    def flush(self):
        self.stream.flush()


def capture(output, alt, more=None):
    route = "alternate" if alt else "direct"
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sink = Copy(sys.stdout)
    with TemporaryDirectory(prefix="c90-collect-") as names:
        with redirect_stdout(sink):
            src = verify.stage(Path(names))
            verify.checked(
                TRANSFER / "prices" / (route + ".txt.gz"), verify.COSTS[route]
            )
            observe.install(src)
            if more:
                more(src)
            os.environ.setdefault("C90_MATRIX_JOBS", "1")
            keep = sys.argv[:]
            try:
                sys.argv = ["driver.py", str(src), str(output)] + (
                    ["--alternate"] if alt else []
                )
                driver.main()
            finally:
                sys.argv = keep
    result = "".join(sink.rows)
    verify.inspect_transcript(result.splitlines())
    verify.check(
        result == (TRANSFER / "logs" / (route + ".log")).read_text(),
        "v3 replay transcript mismatch",
    )
    (output / "confirmed.log").write_text(result)
    observe.TRACK["route_code"] = int(alt)
    observe.store(output)
    print(
        "PASS new",
        route,
        "construction matches the entire v3 transfer record",
        flush=True,
    )
    return output


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--alternate", action="store_true")
    opts = cli.parse_args()
    capture(opts.output, opts.alternate)
