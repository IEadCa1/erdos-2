# Reusing a finite residue certificate after adding later columns

The main comparison is built at $K=12465$ with the old primes through 43 and finite horizon $L=1500000$. We show how to change the list of later moduli and extend the horizon without changing the three residue matrices. There is one additional early modulus, $12463=11^2\cdot103$. The new horizon is $M=2000000000$.

The numerical conclusion is conditional on the reductions of the main paper, including the mixed transfers and their arithmetic checks. This note explains the additional reduction. Its two programs are [advance.py](proofs/advance.py) for a complete replay and [continuation.py](proofs/continuation.py) for the new estimates alone. The latter compiles [suffix.cpp](proofs/suffix.cpp) in a temporary directory.

## 1. Three finite comparisons

Suppose all original moduli are at least 12463. Remove the possible old row with modulus $12464=2^4\cdot19\cdot41$. The charge $E$ of [ALLOWANCE.md](ALLOWANCE.md) is unchanged. All old probabilities and first assignments use the retained list. There is no other possible new old modulus. Use the original distortion rates through $L$ and set $\delta=511/1000$, $c=1000/489$ thereafter.

At a fixed old root, meaning a product of powers of the old primes used by ordered insertion, write $F$, $F^1$, $F^+$ for the following completed comparisons. All use the joint recursion (3) of the main paper.

| Value | Later moduli admitted | Last prime |
|---|---|---:|
| $F$ | At least 12465 | $L$ |
| $F^1$ | The same, with the column of modulus 12463 also allowed | $L$ |
| $F^+$ | The enlarged list, completed through $M$ | $M$ |

Only the row $12464$ is handled by a bound on uncovered mass. In particular $12463$ does not incur two charges. Completing the enlarged list retains every actual later row in the allowed range. If a virtual column needs a label, supply any consistent digits, keeping the same label wherever the column is used.

Let $n$ have independent geometric exponents on the old primes, with $\Pr(p^e\mid n)=p^{-e}$. We will bound
$$
       Y=\mathbb E(F^1(n)-F(n)),\qquad
       X=\mathbb E(F^+(n)-F^1(n)).                                 \tag{1}
$$
These are unweighted means. For primes beyond $M$ let $Z$ bound the unweighted scalar expectation of the tail. We use a single price
$$
                            X+Y+Z\le 1/6000.                          \tag{2}
$$
The original unrefined tail price $U$ already used in the numerical tables exceeds $1/6000$ in each recurrence. We keep the allowance $Uh/Q$ for the old deficit $h$. Only the constant $U$ in the final integrated bound is replaced. Here $Q$ is the original avoidance polynomial of Section 4.

## 2. A monotonicity principle for continuing a joint recursion

It is helpful to work on finite lists before passing to the completed comparison. The same extra columns are available at every old point where their original prefixes are active. Write $V,V^+$ for two continuation functions, the larger incorporating the new final stages. Extend the domain of the smaller one by ignoring coordinates with prime factors past its horizon. Both functions are increasing and have increasing differences.

**Lemma.** Adding final stages makes the value increase by a nonnegative function that is increasing in all column counts, including the new counts. Adding a specified set of inputs to the original comparison has the same property as a function of the common inputs.

For the second assertion use increasing differences. For the first, at the old terminal stage the difference is just the new continuation. Argue backwards. Write $W=V^+-V$ and suppose it is nonnegative and increasing. In the common range of stages the pure load $a$ in this comparison is identical on the two sides, since the extra coordinates still have a factor beyond the old horizon. Put
$$
  \phi_c(a,B)=\max\{g_c(a)+\kappa_c(a)B,\ 1+c(a+B-1)\}.
$$
The joint recursion is $V_0+\phi_c(a,B_p(V))$. Both $B_p(V)$ and $B_p(V^+)$ are increasing in the input. Also $B_p(W)\ge0$. The right slope of $\phi$ in $B$ is $\kappa_c(a)$ when $a<1-1/c$ and $a+B<1$, and $c$ otherwise. This slope is nondecreasing in both variables.

Average the slope over $B=(1-t)B_p(V)+tB_p(V^+)$ for $0\le t\le1$. The resulting rate $r$ is increasing in the input and lies between one and $c$. The difference at the current stage is exactly
$$
             W_0+rB_p(W)=K_r W .
$$
For fixed $r$, this is a nonnegative average of the $W_e$ with probabilities $1-r/p$ at zero and $r(p-1)/p^{e+1}$ at $e\ge1$. It is also increasing in $r$ because $B_p(W)\ge0$. This proves the induction. The same argument works at ties by integrating the right slope. The completed lists follow by monotone limits and the linear estimate of Section 12.

There is a purely algebraic proof too. Write $r_0=\kappa_c(a)$ and $B=B_p(V)$. Substitution gives the increase exactly as
$$
  \max\{K_{r_0}W,\ K_cW-(c-r_0)(1-a-B)_+\}.
$$
The first term increases because the no-hit and conditional hit means of $W$ both increase and the higher rate puts more weight on the larger value. In the second term the subtracted product of nonnegative factors decreases. [Continuation.lean](lean/Continuation.lean) checks this version and the elementary block inequality on rational data. [continuation_tests.py](proofs/continuation_tests.py) checks small finite recursions and independently enumerates the 70,452 retained individual histories for the column at 103.

**Why the order of operations matters.** The difference need not have increasing differences. For $c=2$ and $B$ increasing from 0 to $1/5$, the three increases in $\phi_c(a,B)$ at $a=2/5,3/5,4/5$ are $1/3,2/5,2/5$. The successive differences decrease. The argument below rearranges the larger function first and uses monotonicity only to compare its ordered increments with the old ones.

## 3. Why the original matrices still apply

Apply the proof of Sections 2–9j.7 of the main paper to the larger finite list. It uses increasing differences of the full functions. We compare its estimates with those for $F$ on the common columns, holding all old assignments fixed. At every occurrence use the same order on common columns. Extra columns may be interleaved as long as the order by depth is respected.

**Comparison of ordered prices.** At each nested root the before and after inputs of a common column have increased by the same extra columns. The lemma and increasing differences imply that the full-predecessor price of that column cannot decrease. Extra columns themselves have nonnegative prices. The labels of the common columns are the same. Consequently the difference of the two *ordered* insertion densities on any binary cell is nonnegative. This includes sums inside ties, where each column of a given length is inserted separately. The same assertion holds for differences in the odd-only bases.

For each support $J$ write $A_J$ for the odd base and $\Pi_{J,e}(x)$ for the upper ordered density at positive binary depth $e$ in the notation of [MIXED.md](MIXED.md). The support probability is already included. Use a superscript $+$ for the corresponding quantities on the enlarged list. By telescoping on each nested binary chain,
$$
 \sum_J\left[A_J^+-A_J+
       \sum_{e\ge1}\int(\Pi_{J,e}^+-\Pi_{J,e})\,dx\right]=X+Y.       \tag{3}
$$
Indeed a column of depth $e$ contributes on a proportion $2^{-e}$ of the binary line. Its ordered increment at a nested root occurs exactly when the geometric exponent is at least $e$. All differences in (3) are nonnegative. No increasing-differences assertion about their sum as a function of the input is needed.

**Pointwise and parity tests.** For the unrestricted contrasts keep the base exact and drop all subtractions on positive-depth increments, as in (7) of the mixed note. The coefficient on an odd base is at most $K_J\le1$ and all the other coefficients are $K_J$. Hence a nonnegative extra measure consisting of the integrands in (3), including the constant base terms, suffices. For the adjusted first contrast one can use the stronger integrated comparison separately on each parity. Every positive-depth averaging cell lies within a parity. In this version use the old first-level payments on the common prices. The signs needed for the transfer are checked next.

**Integrated test.** Use the simultaneous supplies at 5 and 7 on the enlarged list. In particular the real increments, the unweighted rearrangement losses and the sign checks of [FIFTH.md](FIFTH.md) and [SEVEN.md](SEVEN.md) apply to that full list. The choices of clipped coefficients, including all amounts freed by [DEEP.md](DEEP.md), may be made with the old submitted prices and old lower masses. They remain legal because the paid amount of each old edge fits the same retained lower masses. Use the same eligible columns of $F$ in the markings of [HIGHER.md](HIGHER.md). Their marginal costs can only increase by the lemma. Keep their old lower prices.

For the odd base at 5 or 7 the additional subtraction multiplies a nonnegative coefficient by a hit-minus-miss difference, $A_J-A_T/(q-1)$ for $J=T+q$. The change of this difference is nonnegative by the lemma applied as the $q$-columns are inserted, including the support probability ratio $1/(q-1)$. This argument applies to the assignment terms at the base as well. It is enough to keep the old payments there. The remaining base coefficient is at most $K_J$.

For positive depths, after using the mean bounds and assignment terms, the coefficient on each actual increment has nonnegative average on its own binary cells. This is the sign check in (7) of the main paper, with the reductions in Sections 9i–9j.6. It justifies substituting the upper ordered densities of the **larger** comparison. The coefficient may now be applied to the old ordered density and to its nonnegative increase separately.

We need an upper bound on this coefficient. The old-later pair terms subtract nonnegative amounts, even at a miss after the adjustment (7) in the fifth note. The scalar changes decrease a hit coefficient and may increase the corresponding miss. For $q=5,7$ put
$$
 d_q(T)=\sum_{\substack{p>q,\ p<\min T\\p\in O}}
    \frac{W_{T+q+p}-W_{T+q}}
         {p\prod_{q<r\le p,\ r\in O}(1-1/r)}
$$
when $T$ has no prime at most $q$, and zero otherwise. Here $O$ contains the odd primes through 43. The retained scalar at a given depth is at most $d_q(T)$, before its prefactor, even with the allocation of unused prices. The two miss increases have prefactors $(3/2)/4$ and $(15/8)/6$. Thus every resulting coefficient is at most
$$
              K_T+\tfrac38 d_5(T)+\tfrac5{16}d_7(T)
                         \le W_T\le1 .                              \tag{4}
$$
The last two inequalities are checked on all 8192 supports using the actual rational weights. In particular it is unnecessary to assume that a particular depth's hit-minus-miss **increment** increases on extending the list.

The contribution from the old ordered densities now gives exactly the previous comparison, with its old prices, inheritance identities, balance vector and deficit coefficients. The extra contribution is bounded by (3). The same bound works on a parity by restricting the measure in (3). It is important that this argument first carries out the sign checks with the actual larger function.

**Closing the comparison.** Beyond $M$ the usual initial comparison bounds the true scaled tail by $(1+h/Q)Z$, since the scalar support weights are at most one. Therefore the new nonnegative addition is at most $X+Y+Z+hZ/Q$. Keep the larger coefficient $U/Q$ of $h$. Once (2) is proved, all the preliminary slack estimates, including the adjusted first contrast and the preliminary deficit bound in the higher-prime payment, are valid with their original $U$. At the final integration take the constant saving $U-1/6000$. This step does not change the old missing-row charge $E$ or any matrix.

## 4. One extra column, at its actual prime

Compare $F^1$ with $F$, both through $L$. Before 103 both pure loads agree in the two recursions. The lemma bounds their difference by propagating it with the kernels $K_c$. Thus for this estimate we may take independent multipliers on primes 47 through 101, with the rate of each such prime from the schedule. The old primes remain uniform.

The only relevant histories have $121\mid n$, where $n$ now includes the earlier multipliers. At 103 exactly one more pure column is present, and the later continuation is identical. Put $p=103$, $h=\tau(n)$, $D=\#\{s\mid n:s\le120\}$. The old load and the extra cost at this step are
$$
  a=\frac h{p-1}-\frac{D+1}p-\frac1{p^2},\qquad
  \phi_c(a+1/p,B)-\phi_c(a,B).                                     \tag{5}
$$
The loss of the divisor 121 is the only change because $12463=121p$, while $p^2$ excludes just divisor one. The increment is increasing in $B$ by the slope rule in Section 2 and at most $c/p$ by the slope in $a$. To see the latter directly, on the low branch $B/(1-a)^2\le1/(1-a)\le c$.

For $h\le54$ use a scalar comparison with all exclusions suppressed from 107 through $L$. Let $U_0(v)$ bound its value at height $v$, and $\Lambda v$ be a valid linear upper estimate. Dropping the nonnegative miss value in $B$ gives
$$
 B\le\frac{p-1}{p^2}U_0(2h)+
                    \frac{\Lambda h}{p^2}\left(3+\frac1{p-1}\right).
$$
This uses the first power explicitly. Conditional on reaching the second power the mean multiplier is $3+1/(p-1)$. Section 6 supplies the scalar upper values.

Enumerate the 11-exponent $d-1\ge2$ with probability $10/11^d$. On every other earlier prime $q$ use exponent zero with probability $1-c_q/q$, then exponent $e\ge1$ with probability $c_q(q-1)/q^{e+1}$, using rate one on old primes. Retain only $h\le54$ and maintain the exact divisor list through 120. Group by $(h,D)$, obtaining 329 groups. The unenumerated probability is exactly $1/121$ minus the retained mass. Charge that part $c_{103}/103$. The program uses rational arithmetic in (5).

## 5. A rate choice that bounds only the increase

Compare $F^+$ with $F^1$ at the same cutoff on the common columns. For an old nested root and any successive nested choices let $h$ be the current number of divisors. A nested depth $e$ at a new prime changes $h$ to $(e+1)h$. Each remaining column count is at most $h$ and increases by at most $eh$ under this change. Let
$$
     1+\Lambda=\prod_{p<q\le M}\left(1+\frac{c_q}{q-1}\right).
$$
The pure load at $p$ is at most $h/(p-1)$. We also have
$$
          B_p(V^+)\le\frac{\Lambda h}{p-1}.                           \tag{6}
$$
Indeed by increasing differences each increment relative to depth zero is at most the one with all starting counts equal to $h$ and all increments equal to $eh$. On constant counts the continuation is increasing and convex by (3) of the main paper. It vanishes at zero and is bounded by $\Lambda h$ for every height by the scalar linear bound. A secant slope above $\Lambda$ would violate this bound at sufficiently large heights. Thus the increment is at most $eh\Lambda$, proving (6). The argument holds by finite approximation for the full set of prime powers.

When
$$
     (1+\Lambda)h\le p-1,\qquad h<\delta_p(p-1),                       \tag{7}
$$
the larger value uses the first branch of the maximum. For $p\le L$ the increase is at most $K_{\kappa_c(a)}$ applied to the next increase. For $p>L$ the entire value is bounded by the local scalar charge plus the same kernel on the next value. In (7) the rate is at most $(p-1)/(p-1-h)$. Otherwise the rate $c_p$ suffices. This choice of an upper rate is nondecreasing in $h$.

Starting from zero at $M$, use these upper kernels, charging
$$
      \mathbf1_{p>L}\,c_p\left(\frac h{p-1}-\delta_p\right)_+
$$
at the current stage. The resulting upper function of $h$ is nonnegative and nondecreasing by backwards induction. Thus replacing a smaller rate by the upper rate is legitimate, since the hit makes the argument larger. On old primes attach the uniform kernels with no charge. The resulting value at height one bounds $X$ in (1).

This estimate uses no choice of a distortion parameter on a fictitious sorted history. The true rates in the covering problem were fixed in advance. The variable upper rate bounds a difference of comparisons after a legitimate joint recursion.

## 6. A finite block calculation

Use a block of $N$ primes with smallest prime $p$ and common rate $c$. The program uses one-prime blocks through 239999. Later it stops a block before any rate or charging rule changes, and limits the relative prime width. Let $A(h)$ denote the true upper recursion at the beginning of this block and $D(h)$ its value just after it.

Before the first positive exponent the height stays $h$. The per-step local charge is at most $g(h)$, its value at the first prime. For (7) one may use an upper product through the entire block and replace the prime by $p$. When that stronger test succeeds its rate dominates all eligible rates in the block. Otherwise use $c$. Denote the rate bound by $r$. The chance of a first hit anywhere in the block is at most $Nr/p<1$.

Conditional on a hit at a prime $q\ge p$ the multiplier $d=1+e$ has tail $\Pr(d\ge v)=q^{2-v}$ for $v\ge2$. Bound it by the conditional law at $p$. After that first hit we can restart the whole block at $dh$, since all the preceding stages have nonnegative costs and nondecreasing arguments. If $N=1$ simply use $D(dh)$. Thus with $\widehat V=A$ for multiple-prime blocks and $\widehat V=D$ for singletons,
$$
 A(h)\le Ng(h)+D(h)+\frac{Nr}{p}
           \left(\mathbb E_{d\mid{\rm hit}}\widehat V(dh)-D(h)\right)_+. \tag{8}
$$
The right side is nondecreasing in each of the two value bounds independently. In particular replacing the subtracted $D(h)$ in the difference together with its other occurrence by the same upper estimate is safe.

Compute (8) in decreasing order of height. All hit arguments are strictly larger than the current one. Use exact integer heights to $2a-1$, followed by multiples of $2^i$ with mantissa in $[a,2a)$ through the last knot below $2^{31}$. Round a hit height up to a knot. Beyond the last knot use the linear bound. For the conditional sum at depth cutoff $l$ the remaining mean is $l+1/(p-1)$. Multiply by the appropriate slope and height, then for $v=l-1,\ldots,2$ replace the current bound $H$ by
$$
       \widehat V(vh)+\frac{(H-\widehat V(vh))_+}{p}.
$$
Use $l=88,11,8,6,5,4$ on the successive ranges ending at $43,101,1000,5000,50000,M$. The scalar comparison of Section 4 uses the same procedure from 107 to $L$, paying the hinge at every step and using the fixed full rate.

The linear bound can also cap every stored result. A factor $1+x$ on the slope plus one uses the exact single-prime update. For a larger block with all factor increases at most $x$ use $(1+x)^N\le1/(1-Nx)$ with $Nx<1$, from the binomial expansion. The code uses the same rule for the third moment below. Round every division upwards in units $2^{-54}$. Before multiplying by a ratio split off the quotient of the numerator by the denominator. The checked residual product is below $2^{124}$. Integer overflow traps are enabled.

## 7. The infinite remainder

Compute an upper bound $B_3$ for the third moment of the product through $M$ with the full rates, including rate one at each old prime. Use the factor
$$
 1+c_p\frac{7p^2-2p+1}{(p-1)^3}
          \le 1+\frac{7.001c_p}{p-1}\quad(p\ge13000).
$$
Use the exact factor below 13000. The segmented sieve checks
$$
       n_0=\pi(M)=98222287,\qquad
       \sum_{p\le M}\lfloor\log_2p\rfloor=2833551430 .
$$
Thus $0.693\cdot2833551430>1.11(17n_0+1)$. Each further prime adds at least $30\cdot0.693>17\cdot1.11$ to the logarithm bound. By the factorial estimate of Section 14 in the main paper, $p_i-1\ge17i$ for $i>n_0$. The cubic hinge estimate and the decreasing integral of [TAIL.md](TAIL.md) give
$$
         Z\le\frac{4c B_3}{27\delta^2\,17^2(34-7.001c)n_0^2},
           \qquad c=1000/489,\quad\delta=511/1000 .
$$

## 8. Two grid checks

| Bound | Width $1/4096$, mantissa 512 | Width $1/2048$, mantissa 256 |
|---|---:|---:|
| $Y$ at 103 | 0.0000204079450618 | 0.0000204080002937 |
| $X$ for the extra horizon | 0.0001457195490447 | 0.0001458502828493 |
| $Z$ beyond two billion | 0.0000003571197722 | 0.0000003577316863 |
| Total upper bound | 0.0001664846138786 | 0.0001666160148293 |

Each total is strictly below $1/6000$. The first grid is used with the direct finite comparison and the second with the complementary one. The two grids use the same mathematics and implementation. Run the first two commands for the supplementary checks alone. The last four rebuild the entire price list and verify every matrix.

~~~sh
python3 -B proofs/continuation.py
python3 -B proofs/continuation.py --coarser
python3 -B proofs/advance.py
python3 -B proofs/advance.py --alternate
python3 -B proofs/advance.py --dense
python3 -B proofs/advance.py --alternate --dense
~~~

The complete replay prints an intermediate conclusion, with the original $U$ and the last-term credit of [TAIL.md](TAIL.md). It then removes that credit and uses $U-1/6000$ once. The final endpoint uses only the latter saving.
