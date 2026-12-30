# Pricing a repeated rough prime on the original list

Throughout this note assume a cover with pairwise distinct moduli and minimum at least $10001$. The initial primes go through 31. Write an original modulus as $dr$ with $d$ supported on these initial primes and $r$ supported on larger primes. We keep the active three-level comparison of [ACTIVE_PRICES.md](ACTIVE_PRICES.md) but change the prices used to count missing moduli.

A first calculation counts only squarefree rough parts. There can already be additional capacity at the same terminal prime. At a history containing an earlier square, the extra capacity can pay for divisors that use this square. They can be counted together with the squarefree terms if both the local hinge and the later savings are checked again.

## 1. What receives a price

Use the stage order and rates of [COUNTING.md](COUNTING.md), with final comparison through $1,500,000$. At a prime $q\le749993$, let $N$ be the current smooth root before any rough prime is exposed. Let $t=\tau(N)$. Among the rough primes strictly less than $q$ let $\ell$ be the number of positive exponents. The terminal prime is always used to the first power. Fix $j_0=2$ or $3$ and use $j_0\le j\le18$ previous distinct primes.

* The first list chooses $j$ of the $\ell$ primes and uses them once each. It gives the old squarefree rough parts.
* The second list requires $q>270$ and exactly one of the $\ell$ earlier exponents to be at least two. Call that prime $r_0$. Select it to exponent exactly two. Choose $j-1$ of the other $\ell-1$ primes, each to the first power. The exponent of $r_0$ in the history may exceed two.

Use each $d\mid N$ and restrict the pricing to $N\le10^{13}$. This implies the same upper bound on $d$. For the second list one may omit all histories with $\ell>18$. Every candidate is allowed, since it has at least three distinct rough primes. Each original modulus gets a price in just one of the two lists at its unique terminal prime. In particular the later count can be larger than the squarefree-only count without implying a lower bound on the number of nonsquarefree rough parts by subtraction.

## 2. Two consecutive allocations in one hinge

Use the terminal prime's band threshold $T=T_+$ of the counting note in units of $c_q/q$. It dominates $q\delta_q+\lfloor10000/q\rfloor+\mathbf1_{q\le100}$. Put
$$
 B_{\ell j}=\binom{\ell}{j},\quad S_{\ell j}=\sum_{i=0}^jB_{\ell i},
 \quad h=t2^\ell,\qquad [z]_+=\max(0,z).
$$
Interpret sums through $-1$ as zero. The squarefree unthinned total at degree $j$ is
$$
     \Theta_{\ell j}=[t S_{\ell j}-T]_+-[t S_{\ell,j-1}-T]_+ .
$$
When the second list applies, give it
$$
     R_{\ell j}=[h+t S_{\ell-1,j-1}-T]_+
                       -[h+t S_{\ell-1,j-2}-T]_+.                     \tag{1}
$$
Each total is divided equally over the eligible choices of smooth divisor and subset in that list, before applying the fixed per-modulus thinning. The denominators are $tB_{\ell j}$ and $tB_{\ell-1,j-1}$. Both fractions lie in $[0,1]$.

Indeed, taking all degrees including the omitted ones, the first totals sum to $[h-T]_+$ and the second to $[3h/2-T]_+-[h-T]_+$. A history with a repeated prime has at least $3h/2$ divisors. In units of the first power of $q$, the first powers alone, less excluded small moduli, suffice for the resulting total. The two kinds of candidates are disjoint. Therefore the sum of any missing-subset charges is bounded by the completed hinge and by the missing load. The lesser of these two quantities is the difference of the completed and actual hinges. This is the local hypothesis for [RESIDUAL.md](RESIDUAL.md) Section 1.

## 3. Price cap for a specific original modulus

Let $\lambda=2^{-51}$. The probability of activation, times the terminal rate $c_q/q$, equals $1/D$ with
$$
           D=d\,\frac{q}{c_q}
                 \prod_{p\mid r,\ p<q}\frac{p^{\nu_p(r)}}{c_p}.
$$
For the second list this is an upper bound, since the requirement on all other earlier exponents can be discarded. The factor for the square is $r_0^2/c_{r_0}$, with the rate present just once.

Each of the unthinned per-choice fractions is nondecreasing in $t$ and in $\ell$ on its possible range. For the second one the expression between clipping limits is
$$
       1-\frac{T/t-2^\ell-S_{\ell-1,j-2}}{B_{\ell-1,j-1}} .             \tag{2}
$$
Until saturation, the numerator of the shortfall is decreasing and its denominator is nondecreasing. Omitting histories above 18 can be ignored for an upper estimate.

Condition on the chosen factors being active. The extra rough hits are dominated by an independent fresh count through the end of the current band. For the smooth cofactor use exactly the four laws in Section 3 of the counting note, including the corrections for sharing powers of 2 and 3. This gives an upper bound $U$ for the conditional mean of the applicable fraction, using the lower band threshold. For $q\le2000$ raise $U$ to at least $1/16$. The same requirement is imposed on any band beginning at or below 2000.

Take lower binary logarithmic bins as in the individual-row comparison, now saturating at $51\cdot128=6528$. For the squared prime use the bin for $r_0^2/c_{r_0}$. With $D_-\le D$ from these bins, the additional thinning is $\min(1,\lambda D_-/U)$. Retain the extra early caps for the squarefree list through 270. This bounds the integrated price of every modulus by $\lambda$ before the old multiplier, hence also with $\min(1,\omega)$ from the active note. This proof is about one original row even though the row is priced at many histories.

## 4. Why the marked continuation is still increasing

Keep the net scalar continuation $U_q$ of the residual note after paying the charges on missing candidates of both lists. For a prime $p<q$, compare two histories differing by adding a positive power of $p$. Here $\ell$ and $h=t2^\ell$ refer to the history without $p$. In this section all changes at $q$ are measured in units $c_q/q$.

For $q\le270$ the original argument is unchanged. At $q>270$ no newly introduced divisor is excluded at the first power, since $37\cdot271>10000$. If the earlier hinge vanishes, the whole new charge fits the new hinge. Otherwise the old squarefree charge increases by at most $h$, and the following comparisons apply.

1. With no earlier repeat, adding a first power creates no repeated charge. Adding a higher power can create at most $h$ such charges, while the load increases by at least $2h$.
2. With exactly one earlier repeat, adding the first power of $p$ keeps the same repeated prime. Every old candidate has a nondecreasing unthinned fraction by (2). Thus the change in missing charges is bounded by the change for all unthinned choices, including the omitted degrees. The latter assertion applies to the **combined** lists. By telescoping it is at most
$$
                 [3h-T]_+-[3h/2-T]_+\le3h/2.
$$
The full load has increased by at least $3h/2$. If the second list is cut off at 18 earlier hits, a drop at the cutoff can only help.
3. Adding a second distinct repeated prime removes the entire second list. With several repeated primes it stays empty. In both cases the old bound suffices.

The increase of the net local cost is nonnegative in all histories. Coupling the independent later prime laws proves nonnegativity of the net scalar increase. This justifies dropping all uncomputed marked increments. It does not justify using the full numerical saving for squarefree tickets unchanged.

## 5. Quantifying the retained saving

Use the marked calculation of [MARKED_SAVINGS.md](MARKED_SAVINGS.md) with the same two states for earlier repetitions. Its basic increase bound $I$, its ordinary missing-cost allowance $P$ and its fractional bound $\sigma$ still give a gross lower bound $\max\{I-P,(1-\sigma)I\}$ before paying the second list. From this bound subtract the following upper charges, then take the positive part.

* In the state with no earlier repeats, for a distinguished higher power at $p$, subtract an upper bound on the entire new second-list price $\sum_{j\ge j_0} R_{\ell+1,j}$. Every one of its candidates uses the distinguished prime squared.
* In the state with an earlier repeat, for a distinguished first power, subtract an upper bound using $\sum_{j\ge j_0}(R_{\ell+1,j}-R_{\ell j})$. The largest change comes from at most one prior repeated prime. Nonnegativity of every individual unthinned change ensures the same bound on the missing-subset increase. If there are already several repeats the second-list change is zero.
* In the two other cases the added debit is zero. Also use zero outside $270<q\le749993$.

For $q>2000$ use the displayed totals without thinning. Since this recursion needs only $\ell\le9$, the upper degree cutoff never intervenes in these increments. The complete sum from $j_0$ equals
$$
 [3h/2-T]_+-[h+tS_{\ell-1,j_0-2}-T]_+,
$$
with zero when $\ell<j_0$.

For $q\le2000$ an upper thinning bound is the mean over $d\mid N$ of $\min(1,16\lambda d D^+)$, where $D^+$ bounds the nonsmooth factors in $D$. For the distinguished higher power use $q/c_q$, the largest $p/c_p$ in the specified range, the range's upper bound on $p$, and the product of the $j-1$ largest previous rates $s/c_s$. For an earlier repeat use $q/c_q$, another factor $q$ bounding the repeated prime, and the product of the $j$ largest previous $s/c_s$. All these replacements increase the upper price. The factors are rounded upwards in the multiplicative recurrence. The mean uses a divisor prefix sum up to saturation, followed by the number of remaining divisors.

This changes only the immediate lower gain in the recurrence for the distinguished prime. The coupling of continuations, the two caps on the history of a square and the final recursion for the saving all remain as in that note. Write $D_{\rm net}$ for the resulting integrated saving and $V_0,V_1$ for the two credits including all candidates. Since $D_{\rm net}$ is nonnegative and does not use the individual-row cap, it can use the full weight $\omega$, even where it exceeds one. Only $V_0,V_1$ use $\min(1,\omega)$.

The result is
$$
      n\ge\left\lceil 2^{51}
       \bigl(V_0+V_1+D_{\rm net}-(J_\omega+U_\infty-Q-g_{\rm lower})\bigr)
                 \right\rceil .                                      \tag{3}
$$
The derivation of $g_{\rm lower}$ from the variable-occupancy binary comparison in [ACTIVE_PRICES.md](ACTIVE_PRICES.md) is unchanged.


## 6. Exact arithmetic and bounds

The [calculation](logs/one-square.log) checks the three 8,192-dimensional forms, then computes both channels of the credit table on the same 4,326,835 smooth roots. In the table below all credit and saving entries are integer numerators in units $2^{-60}$. Counts have been rounded **up** only after applying the exact rational comparison (3).

| Distinct rough primes | Squarefree credit | Credit with one square | Net saving | Original moduli required |
|---|---:|---:|---:|---:|
| 3 through 19 | 106195261319706900 | 6186889217436121 | 13563017985695894 | **21,481,338,489,117** |
| 4 through 19 | 104022474088197746 | 5914688421107905 | 13732626964215064 | **17,037,238,783,418** |

The initial comparison before these credits has upper bound $0.0997003896250583$. At twenty trillion rows the first normalized endpoint is at most $0.9993421535608476$. Thus up to that many original rows suffice to guarantee least modulus at most $10000$. The argument gives no upper bound on the number of rows in a general covering.

The [driver](proofs/one_square.py) calls the original [active comparison](proofs/three_active.py), the [two-channel table](proofs/square_census.cpp) and the [reduced saving](proofs/square_savings.cpp). In the second channel the transition on a new prime $p$ uses exact-one mass $c_p(p-1)/p^2$, repeated mass $c_p/p^2$, and miss mass $1-c_p/p$. All are rounded down. An ordinary hit in that channel can be selected or omitted. The one repeated hit must be selected, at the squared-prime logarithm. A further repeat contributes nothing to this channel. The squarefree channel is separate and uses the full hit mass $c_p/p$ even when the exponent in the history is larger. Both channels charge $c_q/q$ at the terminal stage. Omitting entire bands that begin at most at 270 in the second channel is a lower bound.

The [local tests](proofs/square_tests.py) check unthinned charges, increases for arbitrary missing subsets, and exact small distributions against direct enumeration. [OneSquare.lean](lean/OneSquare.lean) checks local rational inequalities and the count conversion. The derivation and large integer calculations are external to that formalization.

~~~sh
python3 -B proofs/square_tests.py
python3 -B proofs/one_square.py
lean -DwarningAsError=true lean/OneSquare.lean
~~~
