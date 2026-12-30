"""Build a smaller archive for the two 12376 replays from a checked tree."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TITLE = "C90-12375-replay"
PRICES = {
    "haar12465.txt.gz",
    "aligned-grouped.txt.gz",
    "coherent.txt.gz",
    "conditional-colors.gz",
    "early.txt.gz",
    "prefix-shares.gz",
}


def keep(relative):
    p = Path(relative)
    if p.parts[0] == "dyadic":
        return p.parts[1] == "proofs"
    if p.parts[:2] in (("branch-transfer", "lean"), ("branch-transfer", "examples")):
        return True
    if p.parts[:2] == ("branch-transfer", "proofs"):
        return (
            p.suffix not in (".gz", ".hgz")
            or p.name in PRICES
            or p.name.startswith("coupled-")
        )
    if p.parts[:2] == ("branch-transfer", "logs"):
        return p.name.startswith("variation12376")
    return relative == "branch-transfer/output/pdf/Residue-contrasts.pdf"


def write(z, name, data):
    info = ZipInfo(TITLE + "/" + name, (2026, 12, 30, 0, 0, 0))
    info.external_attr = 0o100644 << 16
    mode = ZIP_STORED if name.endswith((".gz", ".hgz", ".pdf")) else ZIP_DEFLATED
    z.writestr(info, data, compress_type=mode, compresslevel=6)
    return sha256(data).hexdigest()


def pack(dest):
    files = {}
    manifest = HERE.parent / "SHA256SUMS"
    for row in manifest.read_text(encoding="ascii").splitlines():
        expected, name = row.split("  ", 1)
        if not keep(name) and name not in (
            "branch-transfer/replay/README.md",
            "branch-transfer/replay/verify.py",
        ):
            continue
        src = ROOT / name
        if (
            src.is_symlink()
            or not src.resolve().is_relative_to(ROOT)
            or not src.is_file()
        ):
            raise ValueError(name)
        if src.parent == HERE:
            name = src.name
        if name in files:
            raise ValueError("duplicate: " + name)
        files[name] = (src, expected)
    for path in (
        "README.md",
        "verify.py",
        "branch-transfer/proofs/joint_renewal.py",
        "branch-transfer/logs/variation12376-panel.log",
        "branch-transfer/logs/variation12376-alt-panel.log",
        "branch-transfer/output/pdf/Residue-contrasts.pdf",
    ):
        if path not in files:
            raise ValueError(path)
    if not PRICES.issubset({Path(p).name for p in files}):
        raise ValueError("missing fixed prices")
    if (
        sum(
            Path(p).name.startswith("coupled-") and p.endswith((".gz", ".hgz"))
            for p in files
        )
        != 11
    ):
        raise ValueError("missing coupled prices")
    rows = []
    with ZipFile(dest, "x") as z:
        for name, (path, digest) in sorted(files.items()):
            data = path.read_bytes()
            if sha256(data).hexdigest() != digest:
                raise ValueError("content mismatch: " + name)
            rows.append(write(z, name, data) + "  " + name + "\n")
        write(z, "SHA256SUMS", "".join(rows).encode("ascii"))
    with ZipFile(dest) as z:
        if z.testzip() is not None:
            raise ValueError("damaged archive")
    print(sha256(dest.read_bytes()).hexdigest() + "  " + dest.name)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    pack(parser.parse_args().output)
