"""Offline replay. Every numerical check rebuilds its tables from the inputs.

Typical commands
    python3 -B verify_all.py words
    python3 -B verify_all.py main
    python3 -B verify_all.py all --no-openmp
Use --list for the ordered groups. Lean checks are optional and separate.
"""

import os
import sys
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from shutil import which
from subprocess import PIPE, STDOUT, Popen
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COMMANDS = {
    "words": [
        ("poset-completion", "poset_completion.py"),
        ("signed-trees", "signed_tests.py"),
        ("alphabet-ray", "alphabet_ray.py"),
        ("contrast-space", "contrast_space.py"),
        ("divisor-repair", "divisor_repair.py"),
        ("sharp-divisors", "sharp_divisors.py"),
        ("sign-oracle", "sign_oracle.py"),
        ("pair-repair", "pair_repair.py"),
        ("repair-tests", "repair_tests.py"),
        ("ordered-labels", "ordered_labels.py"),
        ("four-packets", "four_packets.py"),
        ("ordered-price", "ordered_price.py"),
        ("ordered-mixed", "ordered_mixed.py"),
        ("triple-tree", "triple_tree.py"),
        ("triple-facets", "triple_facets.py"),
        ("wide", "wide.py"),
        ("word-oracle", "word_oracle.py"),
        ("linear-prices", "linear_prices.py"),
        ("quadruples", "quadruples.py"),
        ("four-samples", "four_samples.py"),
        ("anchor", "anchor.py"),
        ("branch-cone", "branch_cone.py"),
        ("full-levels", "full_levels.py"),
        ("ten-words", "ten_words.py"),
        ("nine", "nine.py"),
        ("sharp-four", "sharp_four.py"),
        ("resistance", "resistance_tests.py"),
        ("cliques", "clique_tests.py"),
        ("divisor-face", "divisor_face.py"),
        ("root-lifts", "root_lifts.py"),
        ("separate-lifts", "separate_lifts.py"),
        ("prefix-lp", "prefix_lp.py"),
        ("product-lp", "product_lp.py"),
        ("feedback", "feedback.py"),
        ("feedback-lp", "control_lp.py"),
    ],
    "local": [
        ("cut-tests", "cut_tests.py"),
        ("marked-tests", "marked_tests.py"),
        ("paired-tests", "paired_tests.py"),
        ("variable-tests", "variable_tests.py"),
        ("interval-tests", "interval_tests.py"),
        ("active-tests", "active_tests.py"),
        ("square-tests", "square_tests.py"),
        ("joint-count-tests", "joint_count_tests.py"),
        ("pattern-tests", "pattern_tests.py"),
        ("terminal-tests", "terminal_tests.py"),
        ("shared-products-tests", "shared_products_tests.py"),
        ("residue-product-tests", "residue_product_tests.py"),
        ("full-rows-tests", "full_rows_tests.py"),
        ("family-totals", "family_totals.py"),
        ("weighted-tests", "weighted_tests.py"),
        ("weighted-twelve", "weighted_twelve.py"),
        ("path-prices", "path_prices.py"),
        ("prefix-closure", "prefix_closure.py"),
        ("order-gaps", "order_gaps.py"),
        ("rectangle-prices", "rectangle_prices.py"),
        ("trit-pruning", "trit_pruning.py"),
        ("tree-digit", "tree_digit.py"),
        ("trit-ratio", "trit_ratio.py"),
        ("unfinished-sorts", "unfinished_sorts.py"),
        ("partition-rows", "partition_rows.py"),
        ("trit-cone", "trit_cone.py"),
        ("trit-layers", "trit_layers.py"),
        ("suffix-couplings", "suffix_couplings.py"),
        ("conditional-tests", "conditional_tests.py"),
        ("first-power-tests", "first_power_tests.py"),
        ("variation-tests", "variation_tests.py"),
        ("swap-tests", "swap_tests.py"),
        ("layer-tests", "layer_tests.py"),
        ("ideal-tests", "ideal_tests.py"),
        ("common-error", "common_error.py"),
        ("panel-tests", "panel_tests.py"),
        ("reverse-tests", "reverse_tests.py"),
        ("box-tests", "box_tests.py"),
        ("loss-profiles", "loss_profiles.py"),
        ("chain-and-trit", "chain_and_trit.py"),
        ("ideal-system", "ideal_system.py"),
        ("grid-rays", "grid_rays.py"),
        ("four-flags", "four_flags.py"),
        ("flag-rays", "flag_rays.py", "--enumerate"),
        ("repeat-tests", "repeat_tests.py"),
        ("old-packets", "old_packets.py"),
        ("shared-cuts", "shared_cuts.py"),
        ("core-tests", "core_tests.py"),
        ("contact-tests", "contact_tests.py"),
        ("mixed-tests", "mixed_tests.py"),
        ("joint-labels", "joint_labels.py"),
        ("projection", "projection.py"),
        ("seven-tests", "seven_tests.py"),
        ("color-tests", "color_tests.py"),
        ("stress-tests", "stress_tests.py"),
        ("inheritance-tests", "inheritance_tests.py"),
        ("chain-tests", "chain_tests.py"),
        ("higher", "higher.py"),
        ("deep-tests", "deep_tests.py"),
        ("density-tests", "density_tests.py"),
        ("reveal-tests", "reveal_tests.py"),
        ("signed-prices", "signed_prices.py"),
        ("spread-tests", "spread_tests.py"),
        ("prime-test", "tail.py"),
        ("binary-tail", "binary_tail.py"),
        ("allowance", "allowance.py"),
        ("continuation-tests", "continuation_tests.py"),
        ("partners", "partners.py"),
        ("branch-tests", "branch_tests.py"),
        ("shifts", "shifts.py"),
        ("allocation-tests", "allocation_tests.py"),
        ("residual-tests", "residual_tests.py"),
        ("occupancy", "occupancy.py"),
        ("neighbors", "neighbors.py"),
        ("transport-tests", "transport_tests.py"),
        ("prefix-tests", "prefix_tests.py"),
        ("product", "product_tests.py"),
        ("compression", "alphabet.py"),
        ("local-tests", "local_tests.py"),
    ],
    "incidence": [("incidence", "incidence.py")],
    "cylinders": [("incidence-iter", "incidence_iter.py")],
    "shared": [("shared-incidence", "shared_incidence.py")],
    "omit-tail": [
        ("omitted-extension", "omitted_extension.py"),
        ("omitted-extension-alt", "omitted_extension.py", "--alternate"),
    ],
    "digits": [
        ("even-digits", "even_digits.py"),
        ("even-digits-alt", "even_digits.py", "--alternate"),
    ],
    "digits-dense": [
        ("even-digits-dense", "even_digits.py", "--dense"),
        ("even-digits-alt-dense", "even_digits.py", "--alternate", "--dense"),
    ],
    "branches": [
        ("even-branches", "even_branches.py"),
        ("even-branches-alt", "even_branches.py", "--alternate"),
    ],
    "branches-dense": [
        ("even-branches-dense", "even_branches.py", "--dense"),
        ("even-branches-alt-dense", "even_branches.py", "--alternate", "--dense"),
    ],
    "splits": [
        ("split-budget", "split_budget.py"),
        ("split-budget-alt", "split_budget.py", "--alternate"),
    ],
    "splits-dense": [
        ("split-budget-dense", "split_budget.py", "--dense"),
        ("split-budget-alt-dense", "split_budget.py", "--alternate", "--dense"),
    ],
    "interiors": [
        ("core-cuts", "core_cuts.py"),
        ("core-cuts-alt", "core_cuts.py", "--alternate"),
    ],
    "centers": [
        ("count-cuts", "count_cuts.py"),
        ("count-cuts-alt", "count_cuts.py", "--alternate"),
    ],
    "near-window": [
        ("rank-contrast", "rank_contrast.py"),
        ("rank-contrast-alt", "rank_contrast.py", "--alternate"),
    ],
    "near-window-dense": [
        ("rank-contrast-dense", "rank_contrast.py", "--dense"),
        ("rank-contrast-alt-dense", "rank_contrast.py", "--alternate", "--dense"),
    ],
    "entries": [("entries", "entry_witness.py")],
    "network": [("network", "resistance_tests.py", "--all-pairs")],
    "nine-opt": [("nine-opt", "nine_opt.py")],
    "supplement": [
        ("supplement", "continuation.py"),
        ("supplement-coarse", "continuation.py", "--coarser"),
    ],
    "main": [("variation12376-panel", "joint_renewal.py")],
    "alternate": [("variation12376-alt-panel", "joint_renewal.py", "--alternate")],
    "dense": [("variation12376-dense", "joint_renewal.py", "--dense")],
    "alt-dense": [
        ("variation12376-alt-dense", "joint_renewal.py", "--alternate", "--dense")
    ],
    "first-power": [
        ("first12377-panel", "joint_renewal.py", "--cutoff", "12377"),
        (
            "first12377-alt-panel",
            "joint_renewal.py",
            "--cutoff",
            "12377",
            "--alternate",
        ),
    ],
    "first-power-dense": [
        ("first12377-dense", "joint_renewal.py", "--cutoff", "12377", "--dense"),
        (
            "first12377-alt-dense",
            "joint_renewal.py",
            "--cutoff",
            "12377",
            "--alternate",
            "--dense",
        ),
    ],
    "renewal": [
        ("full12384-panel", "joint_renewal.py", "--cutoff", "12384"),
        ("full12384-alt-panel", "joint_renewal.py", "--cutoff", "12384", "--alternate"),
    ],
    "renewal-dense": [
        ("full12384-dense", "joint_renewal.py", "--cutoff", "12384", "--dense"),
        (
            "full12384-alt-dense",
            "joint_renewal.py",
            "--cutoff",
            "12384",
            "--alternate",
            "--dense",
        ),
    ],
    "weighted": [
        ("weighted12385-panel", "weighted_bound.py", "--cutoff", "12385"),
        (
            "weighted12385-alt-panel",
            "weighted_bound.py",
            "--cutoff",
            "12385",
            "--alternate",
        ),
        ("weighted12389-panel", "weighted_bound.py", "--cutoff", "12389"),
        (
            "weighted12389-alt-panel",
            "weighted_bound.py",
            "--cutoff",
            "12389",
            "--alternate",
        ),
    ],
    "weighted-dense": [
        ("weighted12385-dense", "weighted_bound.py", "--cutoff", "12385", "--dense"),
        (
            "weighted12385-alt-dense",
            "weighted_bound.py",
            "--cutoff",
            "12385",
            "--alternate",
            "--dense",
        ),
        ("weighted12389-dense", "weighted_bound.py", "--cutoff", "12389", "--dense"),
        (
            "weighted12389-alt-dense",
            "weighted_bound.py",
            "--cutoff",
            "12389",
            "--alternate",
            "--dense",
        ),
    ],
    "intervals": [
        ("intervals12391-panel", "frontier.py", "--intervals", "--panel"),
        (
            "intervals12391-alt-panel",
            "frontier.py",
            "--intervals",
            "--panel",
            "--alternate",
        ),
    ],
    "intervals-dense": [
        ("intervals12391-dense", "frontier.py", "--intervals", "--dense"),
        (
            "intervals12391-alt-dense",
            "frontier.py",
            "--intervals",
            "--dense",
            "--alternate",
        ),
    ],
    "joint-error": [
        ("coherent12394-panel", "frontier.py", "--shared", "--panel"),
        (
            "coherent12394-alt-panel",
            "frontier.py",
            "--shared",
            "--panel",
            "--alternate",
        ),
    ],
    "joint-error-dense": [
        ("coherent12394-dense", "frontier.py", "--shared", "--dense"),
        (
            "coherent12394-alt-dense",
            "frontier.py",
            "--shared",
            "--dense",
            "--alternate",
        ),
    ],
    "reverse": [
        ("reverse12397-panel", "frontier.py", "--reverse", "--panel"),
        (
            "reverse12397-alt-panel",
            "frontier.py",
            "--reverse",
            "--panel",
            "--alternate",
        ),
    ],
    "reverse-dense": [
        ("reverse12397-dense", "frontier.py", "--reverse", "--dense"),
        (
            "reverse12397-alt-dense",
            "frontier.py",
            "--reverse",
            "--dense",
            "--alternate",
        ),
    ],
    "margins": [
        ("margin-band", "margin_band.py"),
        ("margin-band-alt", "margin_band.py", "--alternate"),
    ],
    "families": [
        ("families12421", "ordered_bound.py"),
        ("families12421-alt", "ordered_bound.py", "--alternate"),
    ],
    "families-dense": [
        ("families12421-dense", "ordered_bound.py", "--dense"),
        ("families12421-alt-dense", "ordered_bound.py", "--alternate", "--dense"),
    ],
    "levels": [
        ("levels12414", "coupled_levels.py"),
        ("levels12414-alt", "coupled_levels.py", "--alternate"),
    ],
    "levels-dense": [
        ("levels12414-dense", "coupled_levels.py", "--dense"),
        ("levels12414-alt-dense", "coupled_levels.py", "--alternate", "--dense"),
    ],
    "joint15": [
        ("joint15-12401", "coupled_levels.py", "--advanced"),
        ("joint15-12401-alt", "coupled_levels.py", "--advanced", "--alternate"),
    ],
    "joint15-dense": [
        ("joint15-12401-dense", "coupled_levels.py", "--advanced", "--dense"),
        (
            "joint15-12401-alt-dense",
            "coupled_levels.py",
            "--advanced",
            "--alternate",
            "--dense",
        ),
    ],
    "parity": [
        ("parity12398-panel", "frontier.py", "--panel"),
        ("parity12398-alt-panel", "frontier.py", "--panel", "--alternate"),
    ],
    "parity-dense": [
        ("parity12398-dense", "frontier.py", "--dense"),
        ("parity12398-alt-dense", "frontier.py", "--alternate", "--dense"),
    ],
    "boxes": [
        ("box-prices", "box_prices.py"),
        ("box-prices-alt", "box_prices.py", "--alternate"),
    ],
    "exact": [
        ("exact12427", "exact_cut.py"),
        ("exact12427-alt", "exact_cut.py", "--alternate"),
    ],
    "exact-dense": [
        ("exact12427-dense", "exact_cut.py", "--dense"),
        ("exact12427-alt-dense", "exact_cut.py", "--alternate", "--dense"),
    ],
    "sharp": [
        ("sharp12428", "sharpen.py"),
        ("sharp12428-alt", "sharpen.py", "--alternate"),
    ],
    "sharp-dense": [
        ("sharp12428-dense", "sharpen.py", "--dense"),
        ("sharp12428-alt-dense", "sharpen.py", "--alternate", "--dense"),
    ],
    "total": [
        ("total12431", "total_bound.py"),
        ("total12431-alt", "total_bound.py", "--alternate"),
    ],
    "total-dense": [
        ("total12431-dense", "total_bound.py", "--dense"),
        ("total12431-alt-dense", "total_bound.py", "--alternate", "--dense"),
    ],
    "linked": [
        ("linked12433", "linked_bound.py"),
        ("linked12433-alt", "linked_bound.py", "--alternate"),
    ],
    "linked-dense": [
        ("linked12433-dense", "linked_bound.py", "--dense"),
        ("linked12433-alt-dense", "linked_bound.py", "--alternate", "--dense"),
    ],
    "joint": [
        ("joint12442", "joint_bound.py"),
        ("joint12442-alt", "joint_bound.py", "--alternate"),
    ],
    "joint-dense": [
        ("joint12442-dense", "joint_bound.py", "--dense"),
        ("joint12442-alt-dense", "joint_bound.py", "--alternate", "--dense"),
    ],
    "primes": [
        ("prime-pair", "prime_pair.py"),
        ("prime-pair-alt", "prime_pair.py", "--alternate"),
    ],
    "primes-dense": [
        ("prime-pair-dense", "prime_pair.py", "--dense"),
        ("prime-pair-alt-dense", "prime_pair.py", "--alternate", "--dense"),
    ],
    "axes": [("axis", "axis_prices.py"), ("axis-alt", "axis_prices.py", "--alternate")],
    "chains": [("chains", "chains.py"), ("chains-alt", "chains.py", "--alternate")],
    "mixed74": [
        ("mixed74", "mixed74.py"),
        ("mixed74-alt", "mixed74.py", "--alternate"),
    ],
    "long-windows": [
        ("long-windows", "rank_total.py"),
        ("long-windows-alt", "rank_total.py", "--alternate"),
    ],
    "long-windows-dense": [
        ("long-windows-dense", "rank_total.py", "--dense"),
        ("long-windows-alt-dense", "rank_total.py", "--alternate", "--dense"),
    ],
    "windows": [
        ("windows", "rank_more.py"),
        ("windows-alt", "rank_more.py", "--alternate"),
    ],
    "windows-dense": [
        ("windows-dense", "rank_more.py", "--dense"),
        ("windows-alt-dense", "rank_more.py", "--alternate", "--dense"),
    ],
    "triadic": [
        ("triadic12457", "three.py"),
        ("triadic12457-alt", "three.py", "--alternate"),
    ],
    "triadic-dense": [
        ("triadic12457-dense", "three.py", "--dense"),
        ("triadic12457-alt-dense", "three.py", "--alternate", "--dense"),
    ],
    "advance": [
        ("advance12463", "advance.py"),
        ("advance12463-alt", "advance.py", "--alternate"),
    ],
    "advance-dense": [
        ("advance12463-dense", "advance.py", "--dense"),
        ("advance12463-alt-dense", "advance.py", "--alternate", "--dense"),
    ],
    "rank": [("rank", "rank.py"), ("rank-alt", "rank.py", "--alternate")],
    "rank-dense": [("rank-dense", "rank.py", "--dense")],
    "count": [("census", "census.py"), ("rough", "rough.py")],
    "density": [("density", "density.py")],
    "marked-count": [("repeated-count", "repeated_count.py")],
    "active-count": [("active-count", "active_count.py")],
    "one-square": [("one-square", "one_square.py")],
    "joint-count": [("joint-count", "joint_count.py")],
    "joint-groups": [("joint-groups", "joint_groups.py")],
    "divisor-packets": [("divisor-packets", "divisor_packets.py")],
    "terminal-shapes": [("terminal-shapes", "terminal_shapes.py")],
    "shared-products": [("shared-products", "shared_products.py")],
    "residue-products": [("residue-products", "residue_products.py")],
    "full-rows": [("full-rows", "full_rows.py")],
    "square-density": [("repeated-density", "repeated_density.py")],
    "density-refined": [("density-refined", "repeated_density.py", "--refined")],
    "spread": [("spread", "spread.py")],
    "height": [("height128", "height.py"), ("height128-dense", "height.py", "--dense")],
    "height-more": [
        ("height-more", "height_more.py"),
        ("height-more-dense", "height_more.py", "--dense"),
    ],
    "limits": [
        ("mixed-limit", "mixed_limit.py"),
        ("adjusted-limit", "mixed_limit.py", "--adjusted"),
        ("five-limit", "mixed_limit.py", "--five"),
        ("all-contrasts", "mixed_limit.py", "--all-contrasts"),
        ("full-limit", "mixed_limit.py", "--full"),
        ("full-limit43", "mixed_limit.py", "--full", "--include-43"),
    ],
    "earlier-limits": [
        ("obstruction", "obstruction.py"),
        ("pooled", "obstruction.py", "--pooled"),
        ("obstruction37", "obstruction.py", "--include-37"),
        ("remaining31", "remaining.py"),
        ("remaining37", "remaining.py", "--include-37"),
    ],
    "practice": [
        ("coupled12780", "coupled.py"),
        ("alternate12780", "alternate.py"),
        ("haar12651", "haar.py", "--cutoff", "12651"),
        ("haar12651-alt", "haar.py", "--cutoff", "12651", "--alternate"),
    ],
}
GROUPS = {
    "quick": ("words", "local", "incidence"),
    "panels": ("main", "alternate"),
    "reverse-panel": ("reverse",),
    "multiples": (
        "axes",
        "incidence",
        "cylinders",
        "omit-tail",
        "shared",
        "digits",
        "chains",
        "mixed74",
        "branches",
        "primes",
    ),
    "results": (
        "main",
        "alternate",
        "first-power",
        "renewal",
        "weighted",
        "intervals",
        "joint-error",
        "reverse",
        "margins",
        "boxes",
        "parity",
        "joint15",
        "levels",
        "families",
        "exact",
        "sharp",
        "near-window",
        "long-windows",
        "splits",
        "centers",
        "interiors",
        "cylinders",
        "omit-tail",
        "shared",
        "digits",
        "branches",
        "axes",
        "incidence",
        "chains",
        "mixed74",
        "primes",
        "windows",
        "rank",
        "marked-count",
        "active-count",
        "one-square",
        "joint-count",
        "joint-groups",
        "divisor-packets",
        "terminal-shapes",
        "shared-products",
        "residue-products",
        "full-rows",
        "density-refined",
        "spread",
        "height",
        "height-more",
    ),
    "all": tuple(COMMANDS),
}


def digest(path):
    value = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def integrity():
    """The manifest is independent of Python imports from either tree."""
    manifest = HERE / "SHA256SUMS"
    entries = manifest.read_text(encoding="ascii").splitlines()
    checked = set()
    for row in entries:
        h, r = row.split("  ", 1)
        file = ROOT / r
        if (
            not r.startswith(("branch-transfer/", "dyadic/"))
            or r in checked
            or not file.resolve().is_relative_to(ROOT)
            or ".." in Path(r).parts
            or not file.is_file()
            or file.is_symlink()
        ):
            raise ValueError("bad manifest entry " + r)
        if digest(file) != h:
            raise ValueError("file differs from the release " + r)
        checked.add(r)
    # All Python modules and C++ translation units in the verifier and
    # upstream proof folders must be accounted for.
    for folder in (HERE / "proofs", ROOT / "dyadic" / "proofs"):
        for file in folder.iterdir():
            if (
                file.suffix in (".py", ".cpp", ".hpp")
                and file.relative_to(ROOT).as_posix() not in checked
            ):
                raise ValueError("unlisted proof source " + str(file))
    if not checked or "branch-transfer/verify_all.py" not in checked:
        raise ValueError("manifest is incomplete")
    print("PASS file integrity", len(checked), flush=True)


def run(label, command, save, lean=False):
    print("\n[{}] {}".format(label, " ".join(command)), flush=True)
    start = monotonic()
    out = (
        None if save is None else (save / (label + ".log")).open("x", encoding="utf-8")
    )
    mark = False
    bad = False
    try:
        with Popen(
            command,
            cwd=HERE,
            text=True,
            encoding="utf-8",
            errors="replace",
            stdout=PIPE,
            stderr=STDOUT,
            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        ) as p:
            try:
                for line in p.stdout:
                    print(line, end="", flush=True)
                    if out is not None:
                        out.write(line)
                        out.flush()
                    if lean:
                        mark |= "axioms" in line
                        bad |= "sorryAx" in line
                    else:
                        mark |= line.startswith("PASS ")
            except BaseException:
                p.terminate()
                raise
        if p.returncode or not mark or bad:
            raise RuntimeError(f"{label} did not pass, exit code {p.returncode}")
    finally:
        if out is not None:
            out.close()
    print(
        "Completed", label, "in", round(monotonic() - start, 1), "seconds", flush=True
    )


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument(
        "checks", nargs="*", metavar="GROUP", help="one or more groups, default quick"
    )
    ap.add_argument("--save", type=Path, help="write new logs in a fresh directory")
    ap.add_argument("--list", action="store_true")
    ap.add_argument(
        "--no-openmp",
        action="store_true",
        help="use serial versions of the limit programs",
    )
    args = ap.parse_args()
    if args.list:
        for name, rows in COMMANDS.items():
            print(name, " ".join(x[0] for x in rows))
        for name, children in GROUPS.items():
            print(name, " ".join(children))
        print("integrity   verify the release manifest")
        print("lean        check the separate local lemmas with Lean")
        return
    if sys.version_info < (3, 10):
        ap.error("Python 3.10 or later is required")
    checks = []
    for name in args.checks or ["quick"]:
        for group in GROUPS.get(name, [name]):
            if group not in COMMANDS and group not in ("integrity", "lean"):
                ap.error("unknown group " + group + ", see --list")
            if group not in checks:
                checks.append(group)
    if "integrity" in checks:
        integrity()
    if args.save is not None:
        args.save = args.save.resolve()
        args.save.mkdir(parents=True, exist_ok=False)
    for group in checks:
        if group == "integrity":
            continue
        if group == "lean":
            if which("lean") is None:
                ap.error("install Lean to run the optional lean group")
            for p in sorted((HERE / "lean").glob("*.lean")):
                run(
                    p.stem.lower() + "-lean",
                    ["lean", "-DwarningAsError=true", "lean/" + p.name],
                    args.save,
                    True,
                )
        else:
            for label, source, *options in COMMANDS[group]:
                if args.no_openmp and group in ("limits", "earlier-limits"):
                    options.append("--serial")
                run(
                    label,
                    [sys.executable, "-B", "proofs/" + source, *options],
                    args.save,
                )
    print("\nPASS requested groups", " ".join(checks))


if __name__ == "__main__":
    main()
