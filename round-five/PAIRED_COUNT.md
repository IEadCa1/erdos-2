# A local change of prices on the same original moduli

This is the row-count application at $K=10001$. It uses the initial
block through **31** and the actual-list comparison in
[ACTIVE_PRICES](../branch-transfer/ACTIVE_PRICES.md). The separate
unrestricted calculations in this release use 43 and their own prices.

## 1. The earlier inequality and the row family

Write a modulus $m=dq\prod_{p\in J}p^{e_p}$ with $d$ the complete part
on primes at most 31. Use $d\le10^{13}$ and $37\le p<q\le1499977$.
The largest prime $q$ always has exponent one. Require
$2\le j=|J|\le18$. Use either all $e_p=1$ or exactly one $e_p=2$
with the rest one. Count each original modulus once. No bound on rows
outside this class enters the proof. Restricting to $j\ge3$ is also
tested, separately.

The complete proof of the basic allocation, the conditional experiment
and the shared history kernel is
[JOINT_DIFFERENCE, §§1–9](../branch-transfer/JOINT_DIFFERENCE.md).
At a node the comparison difference is at least the immediate hinge
difference plus one positive transition kernel applied to the next
differences. The same kernel is used for all local lists. One may issue
prices on missing candidates that fit inside the hinge difference.
Let $V$ be a lower bound on the integrated price of all candidates,
including those actually present. If the price of each present row
is at most $\lambda$, the required count is at least
$$
                n\ge\left\lceil (V-G_0)/\lambda\right\rceil,\qquad
                G_0=J^++U_\infty-Q-g_0.                              \tag{1}
$$
Here $g_0$ is the active-label lower bound, and $J^+$ uses the full
positive weights. Prices use the weights capped at one. The direct
calculation gives $G_0\le .0706467203970575$ after recomputing
three 8192-dimensional integer tests. Every integer ceiling below is
calculated from the unrounded fractions.

## 2. Pair the smooth divisors of each root

At a smooth root $N$ use all its divisors $d$. At a fixed history of
earlier rough exponents with $\ell$ distinct hits, fix a selected
rough set and, when relevant, its one designated square. The candidates
$d$ and $N/d$ can be priced together because they use the **same** rough
choice and the same terminal prime. Both products exceed 10000 already
from the three distinct rough primes. They are different rows unless
$d^2=N$. The involution preserves the classification by square and
degree.

In units $c_q/q$ let $\theta$ be the common unthinned share of the
earlier allocation. Write $C_{\ell j}=\binom{\ell}j$ and
$S_{\ell j}=\sum_{i=0}^j C_{\ell i}$. With $t$ the smooth divisor
count, or a common lower bound in the forward calculation, put
$$
 \theta=\left[\frac{s-T/t}{a}\right]_0^1,\qquad
 (s,a)=
 \begin{cases}
  (S_{\ell j},C_{\ell j})&\text{ordinary},\\
  (2^\ell+S_{\ell-1,j-1},C_{\ell-1,j-1})&\text{one designated square}.
 \end{cases}
$$
$T$ is the upper threshold of the current band. Use
$$
            \theta_+=\min(1,2\theta),\qquad
            \theta_-=\max(0,2\theta-1).                              \tag{2}
$$
Assign the larger share to the larger divisor and the smaller share
to the smaller divisor whenever the larger divisor is at least 32.
For a tie or two small divisors keep $\theta$ on each.
For degrees where the lower rough multiplier already saturates
every tested price, leave the original allocation unchanged.

Three properties are essential. First, $\theta_-+\theta_+=2\theta$
so each pair spends exactly its earlier total. Second, both prices
are in $[0,1]$. The sum on **any** missing subset is therefore still
bounded both by the available full hinge and by $c_q$ times the missing
load. Their minimum is the hinge difference. Third, both functions in
(2) are nondecreasing in the original share, so groupwise lower
heights and the upper threshold can still be used in the forward price.

This sends more of the useful capacity to rows on which the individual
price cap is less restrictive. It does require a new ceiling in the
forced experiment.

## 3. Keep the single-row bound

For a fixed original modulus use the same forced experiment as in
the earlier proof. Its fresh smooth root is $N_0$, with $N=dN_0$;
at the selected earlier primes require the indicated exponents and
sample the excess. Nonselected primes use the common history-dependent
transition law. The actual path factor is
$$
             L=\frac d{\omega_*(N)}\,\frac q{c_q}
                     \prod_{p\in J} \frac{p^{e_p}}{u_p}.
$$
Use the new unthinned share $\alpha$ from §2 and charge
$\alpha\min(1,\lambda L/U)$ in units $c_q/q$. As in the source
argument, retaining only the second term inside the minimum changes
the weighted expectation to $\lambda\,\mathbb E_{\rm forced}\alpha/U$.

For **every** appearance of $d<32$ one has $\alpha\le\theta$.
For all other $d$ use $\alpha\le\theta_+$. The upper envelope in the
latter case is
$$
                 \theta_+=\left[\frac{2s-2T/t}{a}\right]_0^1 .
$$
Compute the original upper bound on the forced mean with $s$ doubled
at every count and the lower threshold doubled as well. Keep $a$
unchanged. The drops of the complementary price are nonnegative
since the original share is nondecreasing in the hit count and
$\min(1,2x)$ is nondecreasing. Equations (7) and (8) of the original
source calculation thus still apply with the same dominating count
process, the same smooth cofactor laws and the new two clipping
transitions. In particular a different earlier rate is never selected
according to which complementary divisor was favored. Taking the
maximum of the two separately certified upper bounds is safe for
both. This proves the required $\lambda$ cap in (1) for each row.

## 4. Integer implementation

[The C++ verifier](counting/joint_count.cpp) retains the original
three states, prime-band transitions, cofactor ceilings and
one-sided integer products at scale $2^{60}$. It interpolates in
the multiplier, not the logarithm. For the concave increasing billing
function, a mixture whose mean multiplier is at most the true value
gives a lower bill. If $d\ge32$, each reachable smooth bin is at least
$5R$ where $R$ is the number of subdivisions of a doubling. The program
checks this. Use the smaller ceiling only at indices below $5R$.
For $d<32$ a bin at or above that transition uses at most the price
with the ordinary ceiling. Thus the bin test can only weaken the
concave interpolation with the correct fixed ceiling for the row.

The smooth histogram has a total channel and a high-side channel.
At a tie or a pair entirely below 32 the high-side mass in a bin is
half, rounded down. Set $m=\min(\theta,1-\theta)$. The price on all
mass has factor $\theta-m$ and the extra price on the high side has
factor $2m$. Both coefficients are nonnegative. Consequently all
rounding in the two lower histograms is in the required direction.
A high-side rounding error never increases the price. For saturated
degrees the first factor is $\theta$ and the extra factor is zero.

Each parallel worker starts each smooth group with its own empty
histograms, using the immutable source ceilings. Only exact integer
scores are summed after joining workers. The number of completed
groups is checked. Compiler overflow traps are retained. Candidate
counts and the endpoint at a chosen row limit use exact integer roots
and adjacent-power tests.

## 5. A sharper common threshold, using the extra terminal powers

For a terminal prime $q$ let $h$ be the full number of earlier
divisors and $k=\lfloor10000/q\rfloor$. If every terminal power
is retained, the full pure load in units $1/q$ is at least
$$
             \frac{qh}{q-1}-k-\frac{\lfloor k/q\rfloor}{q}.
$$
Indeed there are at most $k$ first-power exclusions, at most
$\lfloor k/q\rfloor$ second-power exclusions and no third-power
exclusion since $37^3>10000$. The full hinge in units $c_q/q$ is at
least $[qh/(q-1)-z]_+$ with $z=q\delta_q+k+\lfloor k/q\rfloor/q$.
It therefore dominates $[h-T]_+$ at
$$
             T=\left\lceil\frac{q-1}{q}z\right\rceil_{10^{-6}} .
$$
This uses only the **full** hinge. Every billed candidate still has
terminal exponent one. The other upper limit, one unit per candidate,
continues to pay for the missing load difference. The same telescoping
and repeated-hit allocation therefore goes through. Use the maximum
chosen threshold in a band for the forward prices and the minimum for
the forced ceiling. This change and (2) have local checks in
[Prices.lean](lean/Prices.lean) and [combinatorics.py](tests/combinatorics.py).

## 6. Replays

The base calculation keeps the earlier threshold and uses four
subdivisions per doubling. The [first transcript](logs/count.log) and
[threaded replay](logs/count-second.log) agree. With the extended
range, $\lambda=2^{-52.5}$ gives numerator 89582280247151738 and
at least 44924245397557 original rows. This raises the earlier
42630122460507 using the same underlying comparison.

The [eight-subdivision calculation](logs/fine.log) uses §5, 1871
bands and 5404370 smooth price cells. At the same $\lambda$ the
ordinary numerator is 84650101996998445 and the square numerator
5239740685248633. Their sum is 89889842682247078, divided by $2^{60}$.
It forces 46623303862355 rows, and at 46000000000000 rows the
endpoint upper is .9999021355306249. For the subfamily with
four through nineteen distinct rough primes, a separate test at
$2^{-419/8}$ forces 36875507090293 rows. No two calculations are added.

The [sixteen-subdivision calculation](logs/fine16.log) uses 3525
bands and 9233004 smooth price cells. The largest result here is for
the extended range, $2^{-840/16}=2^{-52.5}$, with numerator
$84768991603495680+5245312971985000=90014304575480680$.
It gives **47,310,865,180,362** necessary original rows. At
47,000,000,000,000 rows the endpoint upper is .9999511912924648.
For the four-through-nineteen subfamily the $2^{-836/16}$ test gives
at least 37,477,741,172,193 rows. This is a subfamily of the original
rows and cannot be added to the first number.

An independent [gap replay](logs/gap-precise.log) retains forty
decimal places. For $\lambda=2^{-k/R}$, use the two enclosing
values $G_-\le G_0\le G_+$ to check the adjacent integers by
$$
 (n-1)^R < 2^k (V-G_+)^R\le2^k(V-G_-)^R\le n^R .
$$
The checks in [receipts.py](receipts.py) perform this test for
every recorded candidate. The sixteen-place display of $G_0$ alone
may lose an integer. The [8](logs/count-step8.txt) and
[16](logs/count-step16.txt) price tables are direct integer records
of the degree subtotals. Replaying the candidate sweep is still needed
to audit how those subtotals are obtained.

The coarser and finer sweeps can be requested with
~~~sh
python3 -B round-five/count.py
C90_COUNT_JOBS=3 python3 -B round-five/fine_count.py --step 8
C90_COUNT_JOBS=3 python3 -B round-five/fine_count.py --step 16
~~~

No count upper bound for arbitrary covers is used or obtained.

