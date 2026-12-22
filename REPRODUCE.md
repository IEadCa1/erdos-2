# Reproduction guide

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
