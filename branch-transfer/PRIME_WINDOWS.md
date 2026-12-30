# Many of the primes must already be in a bounded interval

The claim concerns the original least common multiple $M$ of a distinct cover whose least modulus is greater than 10,000. For $b\ge2$ define
$$
 s_b=\#\{p\mid M:100<p\le b\},\quad
 r_b=\#\{p\mid M:p\le b\},\quad M_{\le b}=\prod_{p\le b}p^{v_p(M)}.
$$
For a prime $p\le100$ let its target exponent be 7 at 2, 4 at 3, 3 at 5, 2 at $7,11,13$, and 1 elsewhere. Let $d$ count the primes at which the target is missed, including absent primes. Here the seventh-bit result of [HEIGHT.md](HEIGHT.md) is used. Thus 2 is never deficient.

**Claim under the computer-assisted comparison.** All six rows of the following table hold simultaneously. No restriction is imposed on the number or magnitude of primes above the right endpoint $b$.

| $b$ | $s_b$ at least | $r_b$ at least | Number in $(600,b]$ at least | A prime in $[q,b]$ with $q=$ | Strict lower bound for $M_{\le b}$ |
|---:|---:|---:|---:|---:|---:|
| 75,000 | $586+d$ | 611 | 502 | 4507 | $3.011\cdot10^{1927}$ |
| 85,000 | $587+d$ | 612 | 503 | 4513 | $1.359\cdot10^{1931}$ |
| 100,000 | $588+d$ | 613 | 504 | 4517 | $6.139\cdot10^{1934}$ |
| 120,000 | $589+d$ | 614 | 505 | 4519 | $2.774\cdot10^{1938}$ |
| 160,000 | $590+d$ | 615 | 506 | 4523 | $1.254\cdot10^{1942}$ |
| 400,000 | $591+d$ | 616 | 507 | 4547 | $5.706\cdot10^{1945}$ |

The assertion about a prime in an interval does not require the endpoint itself to divide $M$. The product is a bound for the indicated **part** of the LCM. In particular, taking arbitrarily many much larger primes cannot circumvent these tests.

## 1. An interval excluded by a single set of matrices

Take the old block through 43, table cutoff $K=10001$ and initial horizon 4493 of [COMPRESSION.md](COMPRESSION.md). The inputs [rates](proofs/rank4493.txt) and [binary prices](proofs/rank4493.txt.gz) are unchanged. The new [color certificate](proofs/prime-colors.txt.gz) uses [COLORS.md](COLORS.md) at the same cutoff. For each row consider the hypothesis that no prime factor of $M$ belongs to $(a,b]$.

| $a$ | $b$ | Further primes allowed up to $a$ | Direct upper cost of the new range and infinite tail |
|---:|---:|---:|---:|
| 4493 | 75,000 | 0 | 0.0003735159423143 |
| 4507 | 85,000 | 1 | 0.0003680769476284 |
| 4513 | 100,000 | 2 | 0.0003632812549392 |
| 4517 | 120,000 | 3 | 0.0003756973147561 |
| 4519 | 160,000 | 4 | 0.0003876725281213 |
| 4523 | 400,000 | 5 | 0.0003967342116584 |

Use all the primes up to $a$, then all the primes above $b$ through two billion in the enlarged joint comparison. In the omitted interval skip the coordinates altogether. This enlarged list contains all actual later columns up to its horizon under the stated hypothesis. The omitted primes have no entry in the product of upper rates, in the successive geometric multipliers, or in the third moment. They still count when bounding the index of a prime **among all primes** beyond two billion.

The original 596 later rates are used from 47 through 4493. At the added primes through $a$ set $\delta=1/2$. From above $b$ through two billion use $\delta=0.48$. Use $0.511$ thereafter. These changes only occur at new stages.

## 2. Bounding the extension

The finite increase satisfies Sections 2, 3 and 5–6 of [CONTINUATION.md](CONTINUATION.md). The old root is unrestricted, so its starting height is the divisor count on all the old primes. Nothing is inserted below the original cutoff. The change through the original 596 steps is the cost of extending the horizon, with zero local charges in the recursion for the change. All later allowed steps use the upper hinge charge. The comparison of coefficients in (4) of that note is checked anew at $K=10001$.

We also use (2) of [PARTNERS.md](PARTNERS.md) for the low branch. For a block beginning at $p$, take a full scalar upper array $U_0$ and linear upper slope $\Lambda$ immediately after the block if it is a singleton, or at the beginning of the block otherwise. At height $h$ the upper test for the future increment is
$$
            U_0(2h)/p+\Lambda h(3+1/(p-1))/p^2 .
$$
This follows by keeping the first hit explicitly, bounding the higher powers by the linear conditional mean and dropping the miss. It applies without any binary truncation. The second scalar calculation pays the full hinge at every later prime, including those through 4493. One may take either sufficient low-branch test, always using a rate at least as large as the exact one needed on that history.

In the segmented sieve used by [suffix.cpp](proofs/suffix.cpp) with `PRIME_WINDOWS`, a retained prime is tested against both boundaries before it joins a block. The primes through 239999 occupy singleton blocks. When $b$ exceeds this value the first prime after the gap starts a new block, since the preceding retained prime is at most 4523. The interval does not create an artificial multiplier for a prime that is absent. The grid, linear cap, conditional tail calculation and upward integer rounding are unchanged. The second replay uses a different grid as well as a complementary finite recurrence.

For the remainder beyond two billion we can drop the survivor indicator and use $\lambda\le1$. The scalar upper comparison is applied unweighted, over all initial points and with the full kernel rates on the allowed primes. In more detail, each actual old divisor contributes at most one later column at a fixed remaining modulus. Ordered insertion and the geometric multiplier rule dominate the real counts by the scalar completed counts for the purpose of summing tail hinges. At old primes the multipliers have rate one. At the omitted coordinates there is no multiplication. The resulting third moment is bounded by the same sieve and formula of Section 7 of the continuation note. This uses no tail coefficient from the finite rank test, which had zero tail.

The combined nonnegative addition has total at most $4/10000$ on every row. As in [ALLOWANCE.md](ALLOWANCE.md), increase the required integrated cost by this amount and the unadjusted contrast allowance by twice this amount. The nonnegative addition includes the enlarged binary ordered increments as well as the true tail, so the same bound holds on restricting to one parity. These are six separate hypotheses with a common upper estimate. The six costs are never added.

## 3. Requiring all ternary labels

Use [TRIADIC.md](TRIADIC.md) Sections 1–3 and 5 with no old deletion. In (6) the last two subtractions become just $4/10000$. At the smaller normalization loss the tested per-color lower bound before deducting old assignments exceeds $0.21575$. At the larger loss the direct credit exceeds $0.000451$. Use the second matrix in [COLORS.md](COLORS.md). This rule has the same derivation on the enlarged list because it works with the true increments at three before either that coordinate or the binary one is rearranged.

In the direct calculation (6) of the color note gives at least $0.0004287653766730$. Recomputing the two protected transfers, charging the decrease of the 5-hit edges and keeping the existing reserve coefficients gives a net gain of at least $0.0004217499358451$. All the other components of the binary check are rerun, including the adjusted first weight, the preliminary deficit used at the higher primes, and the reserve interpolation. The resulting charged gap is at most $0.0115507002449063$. The check of the four integer matrices and of the strict inequality rules out the specified gap in the prime list.

## 4. Localizing the projection and folds

For a fixed row, suppose there were at most $\pi(a)-25$ primes of $M$ in $(100,b]$. Apply the rank projection of [COMPRESSION.md](COMPRESSION.md) **only** to those primes. Leave every larger prime in place. Each target prime is at most $a$, so all the renamed axes and the retained large ones have distinct names. A row with two factors above 100, counted with multiplicity, stays above the cutoff. An offending row with one such prime has only a small cofactor. The same first-digit deletions therefore give a distinct cover with no primes in $(a,b]$. This contradicts Section 3. It proves $s_b\ge \pi(a)-24$.

For each deficient small prime, fold onto it the largest current prime in $(100,b]$. Before each fold the preceding lower bound still holds since the transformed system is a distinct cover at the original cutoff. Thus the prime being folded is at least the next prime $q$ after $a$. The digit-capacity inequality in Section 2 of the compression note holds at 4507 and hence at every larger $q$. The target at two needs no fold. No new prime in $(100,b]$ is created. After all $d$ folds the lower bound on $s_b$ still holds. This proves the additive $d$ term on the original list.

The first $\pi(a)-24$ possible primes above 100 end at $q$. The additional $d$ are at least $q$ and can pay for the missing small target powers one at a time. All these primes lie below $b$. The power $2^7$ is supplied by [HEIGHT.md](HEIGHT.md). Hence
$$
              M_{\le b}\ge 2^6 3^3 5^2\cdot7\cdot11\cdot13
                                       \prod_{p\le q}p .
$$
The numerical value is computed as an integer before the strict lower bound is printed.

## 5. Reproduction

~~~sh
python3 -B proofs/rank_more.py --only-cost
python3 -B proofs/rank_more.py
python3 -B proofs/rank_more.py --alternate
python3 -B proofs/rank_more.py --dense
~~~

The first command checks the six extension costs alone. It cannot prove the conclusions about divisibility. The full commands also check the original two-sided root estimates, the protected color and binary payments and all pivots. The last power in the product uses a separate height calculation.


## 6. A second finite table before the gap

Sections 1–5 give six intermediate tests. The two additional tests of [DEMAND.md](DEMAND.md) Section 4 give 617 through 250000 and 618 through 2000000. We now give the strongest interval result. The conclusion for 400000 becomes
$$
       s_{400000}\ge594+d,\qquad r_{400000}\ge619,\qquad
       M_{\le400000}>5.407\cdot10^{1956}.
$$
At least 510 of those prime factors exceed 600 and one is at least 4567. As before, all primes above the interval are permitted.

**Finite part.** Start at $K=10001$ with the same 596 steps through 4493 as in Section 1. Retain the price requests on this table. Construct a second finite table appending the eight stages
$$
             4507,\ 4513,\ 4517,\ 4519,\ 4523,\ 4547,\ 4549,\ 4561
$$
at $\delta=.57$ each. The new horizon has a different linear slope. Its 28-depth tail is computed with its own slope. The derivation of (4) in [REUSE.md](REUSE.md) requires agreement of the old support coefficients but makes no equality assumption about the slopes of two different horizons. Extending the terminal value from zero by a nonnegative increasing continuation gives the needed monotone comparison by Section 2 of [CONTINUATION.md](CONTINUATION.md). The direct perturbation bound $P$ on the unweighted difference is checked separately.

**After the gap.** Suppose no prime divisor belongs to $(4561,400000]$. Skip the interval as in Section 2 and resume the full comparison above 400000. Set $\delta=.48$ through two billion and use $.511$ in the analytical tail. The first 604 steps have no local charge in the computation of the extension. Include them in the hit kernels. The height argument and the third moment apply with the changed list. The terminal remainder in each run is below $3\cdot10^{-9}$. For the real trit test the scaling increment on that remainder is smaller than the slack in the $12\cdot10^{-6}$ cap because $h/Q<1$.

**Payments.** The trit parameters are those of the $10001$ row of [DEMAND.md](DEMAND.md) except for the indicated $L_0$ and $E^*$. Apply the three auxiliary tests of [CONTRAST_BUDGET.md](CONTRAST_BUDGET.md) to the first table at this threshold. Their inputs are [contrast-rank.txt.gz](proofs/contrast-rank.txt.gz). Charge $E^*=P+.000012$ in all the preliminary comparisons, including twice the charge in the signed allowance. The entire new tail is in this amount. The original finite problem had no tail. In the last integrated estimate replace $P$ by the checked increase as in [REUSE.md](REUSE.md), retaining the $0.000012$ outside it.

| Quantity | Direct | Complementary |
|---|---:|---:|
| Increase of the unweighted table, upper | .0006118809401233 | .0006212737291492 |
| $P$ | .000620 | .000624 |
| Upper cost beyond 4561 with gap | .0000109113528523 | .0000109272336974 |
| $L_0$ | .21635 | .21634 |
| $E^*$ | .000632 | .000636 |
| Integrated replacement increase, upper | .0005956142695390 | .0005956898909565 |
| Charged gap, upper | .0117827002449063 | .0117874924708122 |
| Deduction with replacement, lower | .0117873224075685 | .0117909137900236 |

An allowance of $.000620$ would not suffice for the unweighted complementary test. Its interval at 4493 is wider. The extra $.000004$ is carried through every preliminary estimate of that run.

The program [rank_contrast.py](proofs/rank_contrast.py) verifies the two finite tables, the extended horizon, the seven forms and the inequalities. Apply Section 4 to $a=4561$, $b=400000$. There are 618 primes through $a$ and the next one is 4567. The last product includes the seventh bit from the separate height proof. The projection and folds are used for the prime count alone.

~~~sh
python3 -B verify_all.py near-window near-window-dense
~~~
