# Reviewing and rebuilding the certificates

## Inputs and trust boundaries

The only external numerical input is `proofs/cert_90a_ub.json`, SHA-256 `5d5b71771a6b115f152cc7798a1fefd3faf9951d9c733213e4e5c11049bfe707`. The file of [Sonny](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/tree/1114c5b51b0cd78d1145a5005fed5047445457e1) supplies the distortion schedule. The program independently computes the masses, continuations, tails and edge capacities at each cutoff. Its assertions and exceptions stop a failed replay. Logs never enter a numerical calculation.

The working blocks are the first eleven primes, the primes from 37 through 239999, those from 240000 through ten million, and the remaining prime tail. The finite comparison is joint. The last two blocks use scalar upper bounds. Thus no subtraction of two infinite tails is required to price a binary increment.

## Rounding and the table

* `scalar.py` and `base.py` compute the Shearer polynomials with exact fractions, check the prime count, schedule and elementary logarithmic bounds, and upper bound the prime tail. The retained scalar distributions use units of $2^{-118}$.
* `tower.cpp` is compiled twice. Its grid for $Y=V+E$ and the no-exclusion comparison uses units of $10^{-11}$. Define $l_{Sj},r_{Sj}$ to be the lower and upper sums over the same retained weighted roots of odd support $S$ and binary exponent $j$. The uniform upper sums for the whole law are calculated by subtracting a lower saving from a linear majorant. Root weights are rounded down to units of $2^{-60}$ for both subtractions. For the binary increment the usable lower bound is $(l_{Sj}-r_{S,j-1})_+$. This avoids subtracting an upper estimate for a different root distribution. The code verifies that all interval comparisons have the correct order.
* `replay.py` keeps the unweighted binary increments in units of $10^{-12}$. The aggregate is the sum of the individual weighted increments rounded down. Binary depth 28 belongs to this finite table. The powers beyond 28 receive a linear upper bound in the total comparison and no credit from the increment table.
* `roots.py` uses one bit for each odd prime through 31. In the full initial table bit zero is the prime 2. The odd cofactor $W_S$ is therefore entry $2(1023\mathbin{\mathrm{xor}} S)$. For depth $d$ the mass of a support before imposing the cutoff is $2^{-d}\prod_{p\in S}(p-1)^{-1}$. The combined mass for all depths larger than $k$ uses $2^{-k}$ in place of $2^{-d}$. Subtracting the terms smaller than $K$ is an exact evaluation of a fixed lower cutoff.

## The four depths

There are 1024 supports in each type. The order of types is old depths 1, 2, 3, 4 and the deeper tail, then the first and the combined higher future group. The short proof groups all old depths above one together.

For the longer proof `circuit.py` chooses reserves and makes lists. In `initial` start with the half-sum of the allowed future prices per unit of old capacity, capped at $c$. Form extra reserves using half of the incident preliminary parity prices and one quarter of the incident preliminary higher-digit offers. Divide by the old capacity and cap the combined reserve at $c$. These are convenient choices. Any nonnegative reserves at most $c$ work with the shortfall term in (11).

The raw budgets use (7) and units of $2^{-60}$. Capacities, smooth masses and the reserve scale are all rounded down. The lower reserve price in integer units is precisely the chosen $b_i$. When paying a later edge use $\lfloor 2^{60}c\rfloor-2^{60}b_i$ in the integer coefficient. It is no larger than the admissible amount. The checker `check` reconstructs each edge on dyadic spacings and counts occurrences, including repeated edges, without relying on the optimizer's internal balance. It also checks the disjoint supports, depths and closing edge. The running ledger is compared with the original capacities. Repeated vertices denote the same auxiliary draw. Sort the different vertices of each witness by increasing reserve to define the parity cycle. The cycle is independent of the raw path and need not have disjoint supports.

In `branch.py` each parity agreement of price $w$ adds $w/4$ to the two symmetric off-diagonal entries, rounded down. A cycle of weight $v$ contributes $v/8$ per matrix entry and its full signed constant $v(1-|C|/2)$. Rounding the positive prices down is safe before expanding the probabilities. The linear shortfall uses the very same rounded entries. For the balance contrast the rounding allowance is $2n/2^{60}$ for $n=7168$ vertices. The shorter route uses one rounding per coordinate and charges $n/2^{60}$ with $n=4096$.

## The two matrix checks

The files `h-K-d.txt` hold $2^{60}$ times the diagonal entries. In `diagonalK.txt` the order is old depth one, old deeper rows and the two future groups. For `labelsK.txt` the first 7168 entries are diagonal prices. The rest are the multipliers of (14), ordered by future group, source mask and newly adjoined prime. The signed-comparison matrix uses one $-\lambda r$ off-diagonal entry per pair. Its magnitude is rounded down. Subtraction of one extra unit at each of its two diagonals dominates the off-diagonal rounding error. The $r^2$ diagonal contribution is rounded down as well. The charge $\lambda(1-r)^2$ is evaluated exactly.

The default program `sparse.cpp` checks the bordered form in Section 12. With integer scale $S=2^{60}$ the diagonal of the border is $-2^{32}/\tau$ and its off-diagonal entries are truncated scaled balance weights divided by $2^{14}$. An order by support cardinality reduces fill. The test can remove the negative border at any step at which the code still has that pivot. Positive pivots contribute no negative eigenvalues. A lower matrix in the sense of quadratic forms can only have more negative eigenvalues. Thus one negative pivot and positive lower pivots elsewhere suffice. No assumption is made about the signs of off-diagonal entries.

The alternate `psd.cpp` forms the rank-one update immediately, paying one unit per entry for rounding. It checks strict positivity of lower pivots after successive Schur complements. In both algorithms a product update at a positive pivot has entry error less than two integer units. A symmetric error bounded in magnitude by $b$ on a block of size $m$ is at most $mbI$ since $(\sum |x_i|)^2\le m\sum x_i^2$. The programs enforce range bounds before narrowing, require signed arithmetic shifts and use overflow traps.

## Independent checks and search

`tests.py` checks all branches of small synthetic examples, including the average over tied first-hit orders, direct conditional costs for a convex function, a complete common-parity enumeration of witness shapes and two positive and two negative matrix controls. `tree.py` checks the dual tests of [the extension note](EXTENSIONS.md). Neither program replaces the proof.

The optional search scripts need NumPy and SciPy. They run independently of the proof path. For example, from the extracted root use

```sh
python proofs/search.py --depth 4 --save candidate.txt
python proofs/find_labels.py --save candidate-with-labels.txt
```

The destinations must be new files. The programs propose prices by minimizing a low-rank factorization of a semidefinite relaxation. The second one uses an augmented Lagrangian for the support constraints. Floating-point differences can change the found witness. Each proposed diagonal is tested by the exact check before being saved. No property of the numerical minimizer is assumed in the proof. The supplied witnesses are sufficient to replay without these libraries.

The PDF sources can be compiled with XeLaTeX. To include the vector diagram and running heads run `python paper/build.py` with the TeX Gyre and Fandol fonts, ReportLab and pypdf available. The mathematical text and the sampled residues are also given independently of the drawing in the accompanying notes.

OpenAI Codex assisted with the derivations, code, numerical checks and writing. This work is a computer-assisted proof draft.

## Additional tests at the cutoff 10001

The file `integral.py` computes an upper bound for the expectation in the integral-label obstruction and a lower bound for the available excess before adding the prime tail. The square root is rounded upward by the integer square root plus one unit. The old moduli are finite in the construction. The limiting probability is used solely to select a sufficiently large auxiliary cutoff. With positive probability the same assignment meets the lower requirements on every one of the 126 nodes through depth six.

The file `quotas.py` evaluates all positive cases of (13) of the main note through depth six. The support size in the eligibility test counts distinct prime factors above 31. Its ceiling calculation first bounds the sum of minima and then one parent with a lower bound on every child. The odd-part selection uses a floor on the corresponding real-valued lower estimate, as required by the matching argument.

The command `python proofs/dispersion.py` builds `tower.cpp` with `-DSCALAR` for the positive-part comparison, plus `difference.cpp` and `words.cpp`. The latter two use the same 116780 odd smooth roots and substochastic product law. Each proof gives its own lower defect. The count of exceptional primes is checked by subtracting the largest available contributions first. This discards proof terms for a hypothetical set of exceptions, without assuming which primes are exceptional. There is no induction over minimum moduli. `split_tests.py` checks the first-bit inequality, all the affine word bounds and the exact telescope at the same time, with individual congruences allowed to be absent.

The optional script `find_labels.py` first builds the ordinary factor solution and reads its diagonal, then searches for the comparison multipliers and an improved diagonal. As with `search.py` the output must pass the integer verification before being saved. The checked-in multipliers are independent input witnesses for `labels.py`.

## Further implementation notes

* The mixed calculation `mixed.py` uses `mixed.cpp` to retain the real labels at 2 and 3. In the state grid $s=2^i3^j\le4096$ the probability at $s$ is $1/(3s)$. State arrays use cumulative sums in the two exponents. All omitted state masses are charged the worst positive shift in the interpolation. A negative shift uses the lower estimate for the hinge input when bounding the saving. A positive shift uses the upper one. The two lower estimates are combined by a pointwise maximum. The check `mixed_tests.py` directly enumerates a small product.
* `realbranches.py` contains the finite rule for the old labels in the second obstruction. `centres.txt` contains one depth and one centre per prime in increasing order through 239999, starting at 37. The prime order is fixed. `realbranches.cpp` checks all 64 ordinary binary branches and bounds the high final powers. Run `python proofs/realbranches.py --find new-centres.txt` to try the optional search. It uses the same price table and a deterministic exponential penalty on deficits in `placement.cpp`. The standard replay uses no such optimization.
* `axes.py` omits one prime coordinate before the upper calculation for the remaining columns. In full-support indexing, the weights for the missing prime $r$ are zero at masks containing $r$, and are multiplied by $r/(r-1)$ elsewhere. Reversing the array for the positive binary depths implements the complement in `value`. Both scalar and joint prices are checked.
* `multiples.py` uses the [discount recurrence](CROSSCHECK.md) at $K=10001$ with `--filters`. The positive contribution in (E) uses downward rounding before multiplication by the numerator of the divisor fraction. The negative contribution uses the next higher unit of the initial weight, the full sum of a geometric series of preimages, and upward rounding. This run uses the original scalar tail routine. The smaller support graph omits masks meeting either of the last two initial odd primes. The calculated excess is adjusted by its credit only for the filters specified in the paper. The tests in `filter_tests.py` include small divisor lattices, first-bit repair cylinders and unit intersections.

For release checks the complete labelled path was regenerated by `find_labels.py`, the ordinary path by `search.py`, and the binary centre file by `placement.cpp`. The floating-point search need not be bit-reproducible on a different machine. The integer validation is authoritative for each candidate. The supplied logs are examples and contain no credentials or required local paths.
