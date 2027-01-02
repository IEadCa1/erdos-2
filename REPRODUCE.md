# Reproduction guide

## Proposed bound 12369 and counts at 10001, round five

Use a full checkout or the [offline replay package](https://github.com/IEadCa1/erdos-2/releases/download/c90-v5/C90-round-five-full.zip). Keep the sibling directories together. Use Python 3.10 or later and a C++17 compiler supporting signed 128-bit integers. Set `CXX` to choose Clang or GCC. No third-party Python package or network access is required for the numerical replays.

Run from the root of the checkout or extracted package.

~~~sh
python3 -B round-five/check.py --cpp --sources
python3 -B round-five/verify.py --direct
python3 -B round-five/verify.py
~~~

The first command checks local examples, submitted inputs, source assembly and recorded arithmetic. The next two regenerate the prime tables and six integer matrix tests for each route at 12370. Expect upper endpoints **0.9999987669318207** and **0.9999955941511279**. See [the proof changes](round-five/DEFICIT.md) and [the earlier joint assignment argument](round-four/frontier/JOINT-DEFICITS.md).

### Separate tests of the target of 10000

~~~sh
python3 -B round-five/reprice.py --direct
python3 -B round-five/reprice.py
python3 -B round-five/gap.py
C90_COUNT_JOBS=3 python3 -B round-five/fine_count.py --step 16
~~~

The first two runs verify the [unrestricted estimate](round-five/PARITY.md). Both upper endpoints still exceed one. The third rebuilds the 40-decimal interval used to check the count arithmetic. The last verifies the [bound on original rows](round-five/PAIRED_COUNT.md). At 47 trillion rows its endpoint is **0.9999511912924648**.

Large runs can take tens of minutes or longer and require several GB of memory and scratch space. Run them one at a time. Use `C90_GRID_JOBS=1`, `C90_MATRIX_JOBS=1` and `C90_COUNT_JOBS=1` for serial replays. The optional command `python3 -B round-five/check.py --lean --node` uses Lean 4.37.1 with Std and Node.js for additional local checks. See [all tools](round-five/TOOLS.md) and [the scope of verification](round-five/REVIEW.md).

The root `SHA256SUMS` includes a [manifest of the published source and data](archive/c90-v5-contents.sha256) and a [manifest of release downloads](archive/c90-v5-downloads.sha256). Check the former from the repository root. Check the latter in the directory containing the two downloaded ZIP files and the methods paper.

## Earlier proposed bound 12375, 30 December 2026

The new material is under [branch-transfer](branch-transfer/). Its [English proof map](branch-transfer/RESULT.md) explains what each program checks and where the analytical inputs enter. The adjacent [dyadic](dyadic/) directory supplies earlier source files. From the root of a complete checkout run

~~~sh
python3 -B branch-transfer/verify_all.py integrity
python3 -B branch-transfer/verify_all.py quick
python3 -B branch-transfer/verify_all.py main
python3 -B branch-transfer/verify_all.py alternate
~~~

The quick tests are optional. Only the last two commands above compute the new upper bound. They each check six integer matrices, recompute all price capacities at 12376, and require a strictly positive rational separation. Expect final upper endpoints **0.9999977883760346** and **0.9999946244955295**, respectively. The two slower matrix checks use `dense` and `alt-dense`. The separate `lean` group checks local lemmas with Lean 4.37.1.

Use Python 3.10+ and a 64-bit C++17 compiler supporting signed 128-bit integers, such as GCC or Clang. No third-party Python packages or network access are needed for this numerical replay. Set `CXX` to select a compiler. Allow several GB of memory and temporary disk space. The full calculations can take hours on slower machines. To run the large steps serially, set environment variables `C90_GRID_JOBS=1` and `C90_MATRIX_JOBS=1`.

The [smaller replay archive](https://github.com/IEadCa1/erdos-2/releases/download/c90-v3/C90-12375-replay.zip) contains both recurrence checks for this bound and the paper. Run `python3 -B verify.py` from its extracted directory. See the [archive instructions](branch-transfer/replay/README.md) to build or use it.

For the stronger size condition at minimum modulus 10001, the independent command in the full checkout is `python3 -B branch-transfer/verify_all.py joint-count`. For complete rectangles and shared residues use `shared-products residue-products full-rows`. These results are separate from the general bound. Check the [full index](branch-transfer/REVIEW.md) for optional groups and the older numerical cutoffs.

The original calculation files of the two earlier papers remain in place. Their historical Git revisions are [0b278c19dd86](https://github.com/IEadCa1/erdos-2/tree/0b278c19dd8651c9c7f03477550ddcc59ac0fc71) and [52f907582de7](https://github.com/IEadCa1/erdos-2/tree/52f907582de7ee0c6eed0a1bc4497803ee452b6e).

## Proposed bound 12899, 22 December 2026

Use the [dyadic balance archive](dyadic/). Its checksums preserve the exact file bytes. From the repository root run

~~~sh
cd dyadic
python -B check_files.py
python -B proofs/replay.py --short
~~~

The [main proof](dyadic/paper/dyadic.pdf) uses the finite joint comparison and binary branch inequalities. The optional [second calculation](dyadic/CROSSCHECK.md) uses a different recursion and a tilted prime tail. Run **python -B verify_all.py** from the dyadic directory for the full suite, including the separate study at 10001. The numerical checks need only Python 3.10+ and a C++17 compiler with signed 128-bit integers. The PDF build and optional numerical searches have additional dependencies.

## Earlier bound 12999, 20 December 2026

A complete checkout contains all numerical inputs. The English [paper](paper/mod-four.pdf) is a short account. The longer [proof supplement](proofs/UPPER.md) gives the mathematical reductions, recurrences, rounding directions and prime tail.

### Environment

The archived calculation was replayed locally with CPython 3.14.6 and 64-bit GCC 13.2.0 on Windows. Use Python 3.10 or later and a C++17 compiler with signed 128-bit integer support. The default compiler is g++. The CXX environment variable can specify an alternative compiler executable. OpenMP is used for some method-obstruction tasks and can be disabled with --serial.

The verifier builds in temporary directories. Do not convert line endings inside proofs/. Its manifest checks the exact original bytes. The Git attributes preserve them on checkout.

### Audit in order

1. Run the integrity and small-example checks.
2. Run the main estimate. Inspect the two independent parts of the argument below.
3. Optionally recompute the finite recursion or the additional components.
4. Run the supplementary investigations if desired. They are separate from the upper-bound proof.

~~~sh
python proofs/replay.py hashes
python proofs/replay.py tests
python proofs/replay.py main
python proofs/replay.py alternate
python proofs/replay.py cross
~~~

A single command runs the entire suite, including the local examples, 10001 studies, method barriers and a floating-point diagnostic for comparison with the integer certificate.

~~~sh
python proofs/replay.py full
~~~

The full run can take tens of minutes or more. To avoid OpenMP, use the same command with --serial appended. The diagnostic samples a continuum and is not used to establish any certified inequality.

### A. Upper calculation

The finite recursion in [residual.cpp](proofs/upper/residual.cpp) returns a lower deduction of 979253092299569627 / 2⁶⁰ after 152171535 states and 2309712 initial smooth roots. The scalar calculations are in [scalar.py](proofs/upper/scalar.py). Combining them gives the pre-correction upper bound 1.0008322393141962. The alternative computation uses [alternative.cpp](proofs/upper/alternative.cpp).

### B. The mod-four correction

[binary.cpp](proofs/upper/binary.cpp) computes lower marginal contributions. [generator.py](proofs/upper/generator.py) proposes a packing. [audit.py](proofs/upper/audit.py) checks the local digit assignments, incompatible events, capacity sums and the large-overlap alternative. For the main run this gives 269218 witnesses worth at least 89974694699633 / 10¹⁷. [verify.py](proofs/upper/verify.py) compares the final rational quantity with 1 before formatting it. See the [main log](proofs/logs/main.log), [alternate log](proofs/logs/alternate.log) and [cross log](proofs/logs/cross.log).

The result of a successful run is conditional on the mathematical argument. In particular, the program cannot validate the passage from a real covering to the joint comparison, the initial weighting argument, or the analytic mass accounting. Those are the main points to review.

### Data provenance

The input [cert_90a_ub.json](proofs/upper/cert_90a_ub.json) is taken unchanged from [Sonny, revision 1114c5b](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/tree/1114c5b51b0cd78d1145a5005fed5047445457e1). The file's original claim of 13099 is historical metadata. The new cutoff of 13000 is set in the verifier. The SHA-256 of the file is

~~~text
5d5b71771a6b115f152cc7798a1fefd3faf9951d9c733213e4e5c11049bfe707
~~~

The SHA-256 of [archive/initial-replay.zip](archive/initial-replay.zip) is

~~~text
df09dbe81d862c9826fe7dc7a782f543a5db59e69c5a7e132c013ee510d3a5f9
~~~

The first Git revision of the preserved data is 7b919280025a0b1f23c7a2614328135f41f2344b. Use a commit permalink when citing the work.

### Other results and limits

See [the full task list](proofs/README.md) for the auxiliary scripts. The size task uses the Python standard library alone. The study task prints an unrestricted endpoint greater than 1 at 10001. The pointwise task calculates an artificial benchmark and is paired with [a counterexample](proofs/local/counterexample.py). Neither is a proof of a general upper bound of 10000.

### Typesetting the paper

The mathematical sources are in [paper/mod-four.tex](paper/mod-four.tex). Run XeLaTeX twice with TeX Gyre Pagella, TeX Gyre Heros, Latin Modern Mono and Fandol Hei available. To reproduce the decorated version, install ReportLab and pypdf for the build environment and run

~~~sh
python paper/build.py
~~~

This build adds running heads and the witness diagram. For the Chinese notes, use the original build in [proofs/tex/](proofs/tex/) and then [notes/byline.py](notes/byline.py) on the resulting PDFs to add the author line and Codex credit. The archived replay files retain their original bytes. The numerical verifiers do not depend on any PDF package. The project was developed with assistance from OpenAI Codex. The artefacts have not been formally verified or independently reviewed.
