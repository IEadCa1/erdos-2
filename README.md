# Distinct covering systems and the minimum modulus

**Taiheng Zhou** · [IEadCa1](https://github.com/IEadCa1) · Research drafts

## Dyadic balance in distinct covering systems

**22 December 2026 · Proposed upper bound of 12899 for [constant 90a](https://teorth.github.io/optimizationproblems/constants/90a.html)**

[English paper](dyadic/paper/dyadic.pdf) · [中文导读](dyadic/paper/guide.pdf) · [Code and certificates](dyadic/) · [Review guide](dyadic/REVIEW.md) · [Download the full archive](archive/C90-dyadic-research-12899.zip)

Assume every modulus is at least 12900. A covering must cover both parity classes and every finer binary cylinder. Assigning each old point to the first row that covers it gives a bound on the cost of coincident low bits. The argument combines this cost with the demand on each branch, then links the same column's residue across odd roots. The proof uses one cutoff and Sonny's fixed parameter table.

| Check | Upper endpoint |
| --- | ---: |
| [Short parity proof](dyadic/logs/short.log) | 0.9997992356983513 |
| [Paths through modulus 16](dyadic/logs/12900.log) | 0.9995858460953369 |
| [Linked labels](dyadic/logs/labels12900.log) | 0.9993969419798697 |
| [Second finite recurrence and tilted tail](dyadic/logs/crosscheck.log) | 0.9999190130266968 |

Coverage would require an endpoint of at least one. Each row is a separate check of the proposed bound. The checks share mathematical reductions and do not constitute independent external verification.

For the shortest replay, use Python 3.10 or later and a GNU-compatible C++17 compiler with signed 128-bit integers.

~~~sh
cd dyadic
python -B check_files.py
python -B proofs/replay.py --short
~~~

For all checks, run `python -B verify_all.py` in that same directory. See the [full replay log](archive/C90-dyadic-replay.txt), [arithmetic notes](dyadic/CERTIFICATE.md) and [cross-check](dyadic/CROSSCHECK.md).

The unrestricted target of 10000 remains open in this work. The companion papers [on obstructions and divisibility](dyadic/paper/obstruction.pdf) and [on binary and ternary concentration](dyadic/paper/dispersion.pdf) give necessary conditions on a hypothetical cover at 10001.

OpenAI Codex assisted with the mathematical derivations, code, numerical checks, writing and preparation of the submission. Independent review is welcome.

## Earlier work · A mod-four correction for distinct covering systems

**Taiheng Zhou** · [IEadCa1](https://github.com/IEadCa1) · Research draft · 20 December 2026

[English paper (PDF)](paper/mod-four.pdf) · [Full proof](proofs/UPPER.md) · [Replay guide](REPRODUCE.md) · [Research notes in Chinese](notes/) · [中文复算说明](proofs/README.md)

### Main claim

Every finite covering of the integers by residue classes with pairwise distinct moduli greater than one has a modulus at most **12999**. This is a proposed computer-assisted upper bound for [entry 90a of Optimization Constants in Mathematics](https://teorth.github.io/optimizationproblems/constants/90a.html). The proof and software await independent mathematical review. No formal verification is claimed.

The comparison treats all moduli at least 13000 in one calculation. A signed residual recursion gives an uncorrected upper endpoint of 1.0008322393141962. Conditioning the initial rows on their residues modulo four and retaining the first binary marginal produce a deduction of at least 89974694699633 / 10¹⁷. The resulting upper endpoint is **0.9999324923671998**, strictly below the value 1 required by a covering.

### Reproduce the bound

From the repository root with Python 3.10+ and a C++17 compiler supporting signed 128-bit integers, run

~~~sh
python proofs/replay.py hashes
python proofs/replay.py tests
python proofs/replay.py main
~~~

The supplied verifiers need no network access or third-party Python packages. The numerical inputs and technical assumptions are documented in [REPRODUCE.md](REPRODUCE.md). Logs record earlier runs. The numerical programs recompute the claim from the parameter data.

| Route | Upper endpoint | What changes |
| --- | ---: | --- |
| main | 0.9999324923671998 | Signed residual, integer lower bounds on binary marginals |
| alternate | 0.9999134814627197 | A different finite recursion for the joint value plus the expected exclusions |
| cross | 0.9999227252804424 | Alternative finite recursion, initial weights, middle range, tail and binary marginals |

The runs share the frozen input and a logical audit of the graph packing. They do not constitute independent external confirmations.

### Research beyond the main bound

The unrestricted target **10000 remains open in this work**. The numerical benchmark in the last row below cannot be used by itself to exclude a cover.

| Topic | English analysis | Chinese PDF |
| --- | --- | --- |
| Lower bounds on a class of comparison methods and adaptive alternatives | [Barrier](proofs/BARRIER.md) | [01 · 方法障碍与自适应比较](notes/C90-01-method-barrier.pdf) |
| The proposed uniform upper bound of 12999 | [Upper bound](proofs/UPPER.md) | [02 · 模四相容性](notes/C90-02-upper-12999.pdf) |
| The 10000 bound for systems with at most ten million rows | [Structure](proofs/STRUCTURE.md) | [03 · 规模和大素因子](notes/C90-03-structure.pdf) |
| The 10000 bound for reciprocal sum at most 2.15 | [Linear pricing](proofs/FLOW.md) | [04 · 网络流与倒数和](notes/C90-04-flow.pdf) |
| Signed rearrangement errors and an explicit counterexample to naive transfer | [Transfer](proofs/TRANSFER.md) | [05 · 重排误差](notes/C90-05-transfer.pdf) |

The five PDF notes in the notes directory carry Taiheng Zhou’s byline. The original [prepublication replay archive](archive/initial-replay.zip) is preserved byte for byte. Its extracted contents are in [proofs/](proofs/). The historical README inside that snapshot describes the status when it was assembled.

### Attribution

This project was completed with assistance from **OpenAI Codex** in the derivations, implementation, computational checks, writing and preparation of the research materials. The tree includes Sonny's [frozen parameter table](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/tree/1114c5b51b0cd78d1145a5005fed5047445457e1) with its [MIT notice](proofs/upper/SONNY-LICENSE.txt). The earlier numerical conclusion of that project is not used as an input.

The method builds on the work cited in the paper, including the distortion method, the joint comparison of Iqbal, Sonny's weighted initial block and [Zhao's first-digit overlap argument](https://github.com/Naszt/covering-system-papers/tree/a400a251241c12bc09172419343730076f8cb58a/papers/polynomial-ring-nonexistence). See the paper and proof supplement for individual attributions and pinned sources.
