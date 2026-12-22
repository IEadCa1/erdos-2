# Dyadic balance in distinct covering systems

**Taiheng Zhou (周泰亨), 22 December 2026.** Computer-assisted research draft. OpenAI Codex assisted with the mathematics, implementation, numerical checks and writing.

The proposed result is **$C_{90}\le12899$**. All moduli of a hypothetical cover are assumed to be at least $12900$ at once. There is no sweep through candidate minimum moduli. The comparison uses the frozen distortion schedule of [Sonny](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/tree/1114c5b51b0cd78d1145a5005fed5047445457e1).

* The [paper](paper/dyadic.pdf) contains the proof and the numerical reduction. The [Chinese guide](paper/guide.pdf) explains the construction and its limitations.
* [Review guide](REVIEW.md) lists the assumptions, the two obstruction models and the extra divisibility results.
* [Second finite computation](CROSSCHECK.md) explains a cross-check with the same analytic reduction.
* [Extensions](EXTENSIONS.md) includes a prime-power generalization, a dual test for prescribed labels and the details of the extra comparison across odd roots.
* [The certificate notes](CERTIFICATE.md) describe the arithmetic, files and how to regenerate the witnesses.
* The context is [optimization constant 90a](https://teorth.github.io/optimizationproblems/constants/90a.html). This continues the [earlier mod-four note](https://github.com/IEadCa1/covering-systems-c90/tree/0b278c19dd8651c9c7f03477550ddcc59ac0fc71).

## What changes mathematically

Every binary cylinder must be covered. We keep its demand while the odd coordinates are rearranged. Assigning points to the first old row that hits them gives a family of inequalities for compatible labels at any depth. A path on $2^{k-1}+1$ positions turns the depth-$k$ comparison into parity charges and an explicitly accounted negative constant. The same old edge can appear in several paths only up to its total allowance.

The extended check uses a second observation. When a binary label contributes at an odd root, it retains that label at larger roots under divisibility. Averaging increment orders within each bundle makes its price monotone there.

## Run all checks

From this directory use `python -B verify_all.py`. It verifies the archive hashes, runs the small controls and rebuilds the numerical comparisons. The run shares fresh tables in memory. To check just the proposed upper bound, the shorter command `python -B proofs/replay.py --short` suffices.

## Reproduction

Use Python 3.10+ and a C++17 compiler with signed 128-bit integer support and GNU-style flags. The default is `g++`, or set `CXX` to the compiler path. Run from the extracted directory. No network or third-party Python library is required for proof replay. Compilation and temporary inputs are confined to a temporary directory.

```sh
python proofs/tests.py
python proofs/tree.py
python proofs/split_tests.py
python proofs/mixed_tests.py
python proofs/filter_tests.py
python proofs/replay.py --short
python proofs/replay.py --profile
python proofs/replay.py --study --profile
python proofs/labels.py
python proofs/labels.py --study
python proofs/crosscheck.py
python proofs/dispersion.py
python proofs/mixed.py
python proofs/realbranches.py
python proofs/axes.py
python proofs/multiples.py
```

The short route is sufficient for the proposed bound. With no flags `replay.py` checks the depth-four witness at 12900. Use `--depth 2` or `--depth 3` to stop at modulus 4 or 8. The profile includes all four cumulative depths, holding the underlying pricing rule fixed. The separate labels check adds the constraints in Section 16. The main and linked-label replay programs accept `--dense` for direct matrix elimination. Expect several minutes for a full run, depending on hardware.

## Outward-rounded results

The endpoint is $1+G^+$ minus the certified conditional credit, evaluated before display rounding. Coverage requires an endpoint at least one. Each row gives a separate certificate. Do not add the rows.

| Calculation | Upper endpoint at 12900 | Upper endpoint at 10001 |
|---|---:|---:|
| Parity in the four-depth comparison | 0.9997655979238469 | 1.0574193942438379 |
| Through modulus 4 | 0.9996193895697603 | 1.0572197854546252 |
| Through modulus 8 | 0.9995877805970086 | 1.0571830571361892 |
| Through modulus 16 | 0.9995858460953369 | 1.0571805358070645 |
| Through modulus 16, linking labels across odd roots | 0.9993969419798697 | 1.0569583381808958 |

At 10001 the estimates remain insufficient. Section 13 shows why allowing arbitrary fractional splitting can defeat all depths of the basic test. Sections 14–15 instead constrain actual residues. For example, a hypothetical cover at 10001 must have some class modulo four all of whose four lifts modulo sixteen are represented by at least 15 eligible rows each. One can select seven from each lift with all 28 odd parts distinct. This is a necessary condition, and it does not resolve the unrestricted bound 10000.

## Further restrictions at 10001

The least common multiple of a hypothetical cover at this cutoff must be divisible by **2021649740510400**. Each integer from 2 through 36 must divide at least 207 eligible later moduli. See [the proofs and qualifications](paper/obstruction.pdf), Sections 13–15, and the full [divisibility ledger](logs/multiples.log).

The [mixed test](logs/mixed.log) leaves two real coordinates in the comparison. It forces simultaneous binary and ternary concentration at eight or more largest prime factors. It uses a separate scalar comparison. The later-row tests also give at least 628 eligible later moduli for every residue at 3. These restrictions are necessary conditions. Their simultaneous use has not excluded all possible covers at this cutoff.

## Status

The integer checks certify the stated numerical inequalities conditional on the analytic argument. Independent mathematical review and formalization remain open. No result in this archive is represented as an accepted change to the optimization table.

The supplied schedule is accompanied by its [upstream MIT license](proofs/SONNY-LICENSE.txt). The paper lists the sources for the distortion method, earlier bounds, first-digit ideas and prime-tail estimates.

## Two further notes at the target 10000

The [integral obstruction](paper/obstruction.pdf) uses genuine first-hit assignments and one binary residue per column. It shows a limitation of the fixed-order additive tests even with integral labels. A finite noncover passes the specified tests. The proof uses an expectation bound, with no sampling assumption. A second construction passes the fixed scalar comparison even on each true binary fibre. Its failure is visible on the units modulo three.

The [nonlinear comparison](paper/dispersion.pdf) detects that noncover. In any hypothetical cover at 10001 at least 23 distinct primes must exhibit the parity concentration in its Theorem A. A whole binary word must also meet the concentration test in Theorem B. Both criteria count missing candidates against concentration. They concern a scalar comparison and must be applied separately from the joint credits. The unrestricted target remains open in this work.

Run `python proofs/dispersion.py` for the two concentration estimates and `python proofs/split_tests.py` for direct checks on finite examples. The integral obstruction and transversal counts run automatically with `--study`. All three papers and the Chinese guide have TeX sources, and `paper/build.py` rebuilds their PDFs.

For a file-by-file integrity test use `python check_files.py`. The embedded checksums detect changes to this distribution. The numerical proof is rerun separately by the commands above.
