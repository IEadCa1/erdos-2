# A parity comparison for an upper table on a restricted divisor family

Suppose all moduli of a distinct cover are at least 10,001, and remove every multiple of an even integer $b$. In [CHAINS.md](CHAINS.md) a root-dependent comparison gives an upper bound on the price of the remaining list. The proxy divisors can be different at different roots. In particular it would be unsafe to take the labels or the increments of those proxy lists as if they came from the actual columns.

This note shows how to get a useful parity bound while using just that upper table and two prices from the ordinary, unrestricted computation. The label law used in the parity bound always comes from the actual restricted list followed by a nonnegative enlargement.

## 1. Allowances and the unaffected base

Take the initial block through 31, or through 37 when $b=74$. All prime factors of $b$ are in the block. Let $Q'$ be the new avoidance polynomial on the whole block, $W_T$ the odd avoidance weights and $q_i$ the remaining old even allowances. Deletion of even moduli does not change the odd-only old list, its avoidance polynomial or the odd-only later columns.

For the block through 31, compute the density of old multiples of $\operatorname{lcm}(b,2^t)$ at each odd support as in the chain note. The difference from the corresponding quantity for $t+1$ gives the density to remove at exact depth $t$. Use the whole density at $t=4$ for the remaining depths. For 74 just remove the even entries with 37 in their support. Check
$$
               \sum_i q_i=W_\varnothing-Q'.
$$
Use the uniform comparison at these primes and the mixed normalization $\lambda=Q_O/s_O$. Take the upper tail $U$ from the ordinary chain proof with the factor $Q'/Q_P$ for the smaller block. In fact the original old allowance table is also an upper table for the restricted list. At scale $Q_P/s_P$ it gives the original ordinary estimate, so at scale $Q'/s_P$ it gives the stated multiple. For the larger block use the estimate of [INCIDENCE.md](INCIDENCE.md), Section 4. At mixed scale the tail may cost $(1+h/Q')U$, with $h$ the sum of actual old even deficits.

At odd support $J$ let $V_J$ be the actual fully nested later integral, $\bar V_J$ the upper bound from the chain substitution, and $A_J$ the true base at binary exponent zero. Use $A_J^-\le A_J$ from the unrestricted lower table. The two binary laws used in this proof will have masses
$$
               f_J,\qquad \bar V_J-A_J^- - f_J .                  \tag{1}
$$

### The genuine first-depth mass

Let $F_J(1)$ be the nested cost at binary exponent one with the odd support probability included, and similarly for the base. In the unrestricted computation take the positive part of the difference of the lower endpoint at one and the upper endpoint at zero, divided by two. This bounds the genuine first-depth ordered mass from below.

If $4\mid b$, this bound works unchanged. It also works when $J$ misses a prime of the odd part of $b$. In the remaining case, for any odd $p\mid b$ use the first-depth lower bound at $J-p$, divided by $p-1$. Indeed even after the restriction, every column present on the smaller support at depths zero or one is still available on the larger support. For each positive exponent of $p$ both the base and the added vector have increased coordinatewise. Apply increasing differences, then the ratio of support probabilities. Take the largest of these valid lower bounds. This defines $f_J$ and proves that the second mass of (1) is nonnegative.

## 2. Complete the prices on the two parities

Form $K_J,B_{Ji}$ from [MIXED.md](MIXED.md), using the new shallow old masses. Set $B_{Ji}=0$ on ineligible pairs. The verifier checks, separately on every full mask,
$$
             K_J\ge2\sum_i q_i B_{Ji}.                            \tag{2}
$$
Write $x_{i,a}$ for the assigned mass of old group $i$ on parity $a$, and $x_i=\sum_a x_{i,a}$. Conditional mean assignment density on that parity is $2x_{i,a}$. Apply the mixed inequality at that parity with the following choices.

* Keep the base $A_J^-$ exactly, using all its old subtractions. Put $g_i^-=\sum_J B_{Ji} A_J^-$.
* On the true first binary increment, which is constant on its parity, retain all old subtractions. By (2) its coefficient is nonnegative after averaging. Use its ordered upper law. Keep a submeasure of the stated mass $f_J$ for these all-depth contacts. On the rest discard all subtractions from old depths greater than one.
* On the true gains at subsequent depths retain only old depth one. These subtractions are constant on each parity. By (2) the ordered substitution is again valid.
* Treat the unused base $A_J-A_J^-$ as uniform mass on the two parities, dropping its old subtractions except those of depth one. What is now left on the second law has total $V_J-A_J^- - f_J$. Fill it up to the second mass of (1) with an arbitrary distribution on the two parities. This can only raise the upper bound by (2).

The first law on later columns therefore meets all eligible old groups through parity. The second meets only old groups of depth one. The vertices may be drawn independently when pricing contacts, since the contact coefficients come from products of their actual masses. There is no need for inheritance across different supports of the added filler.

## 3. One upper budget and one auxiliary form

Use three types of old vertices, of depth one, of depths two and three together, and of depths at least four. Their shallow and deep coefficients match the grouping just described. Write
$$
 G=\sum_J K_J\bar V_J-\sum_i g_i^- q_i+U-Q',
              \qquad c_i=1-g_i^--U/Q' .
$$
For the old vertices let $a_i=x_i/q_i$, $y_i=1-a_i$ and $s_i$ its signed parity mean, including missing mass. A zero-allowance group can be ignored. Later vertices have full mass. Use $m_{ij}$ for the retained parity coefficients, with each $m_{ij}$ rounded down from $q_i B_{Ji}$ times the corresponding later mass in (1). Retain just the pairs used by the proof. If the scaled missed mass is at most $H$, the integrated inequality is
$$
       G+H\ge\sum_i c_i q_i y_i+\sum_{ij}m_{ij}(a_i+s_i s_j).
 \tag{3}
$$
There is no need to subtract a high-depth price from an unrelated upper table. The use of $g_i^-$ follows by keeping $-g_i^-x_i$ in full.

The unadjusted first weights are $(1-g_i^-)q_i$ on old vertices and $K_J$ times the corresponding mass on later ones. Discard omitted vertices, round down selected weights, and let $e$ be the total lost weight. Subtract the sum of incident cross payments at each end. The resulting adjusted weights $w$ are checked nonnegative. Checking $\sum_jm_{ij}\le q_i(c_i-U/Q')$ pays the rounding of missing labels as in the first contrast of the mixed note. Consequently
$$
                    |w^\mathsf T s|\le G+2H+U+e=R.             \tag{4}
$$
The second $H$ and $U$ cover the signed contributions of missed points and the tail. The term involving $hU/Q'$ has already been allowed in the coefficient test.

Choose target rates $\rho_i$ in $[0,c_i]$ for old contacts. Only use pairs in which at least one row has depth one. If $j$ is the deeper target and $u_j$ is its group reciprocal sum, the coefficient of $a_i a_j+s_i s_j$ is $\rho_j q_i u_j$. Floor using the two lower masses. At equal depth one order the groups by increasing $\rho_i/W_{S_i}$ and take the greater of the two floored capacities. This order is available here since there is just one set of target rates, fixed before taking any assignments. The selected earlier rows are paid out of the first term of (3).

Combine these coefficients with the $m_{ij}$ into $h_{ij}$ on unordered edges. Put $A_{ij}=h_{ij}/2$ and write $H_i$ for the incident sum. Check
$$
                 A+\operatorname{diag}(d)+ww^\mathsf T/16\succeq0.
$$
Equation (4), the pair inequality $a_i a_j\ge1-y_i-y_j$ and $s_i^2\le1-y_i$ now show that the right side of (3) is at least
$$
 \sum h_{ij}-\sum_i d_i-
       \sum_{i\ \mathrm{old}}\left(H_i-d_i-(c_i-\rho_i)q_i\right)_+
                   - R^2/16.
$$
The verifier requires this to exceed $G+H$, proving that the scaled mass missed is strictly larger than $H$. The individual charges for the deleted rows, including the small old support weights, then give the actual count by the same descending list of upper prices as in the chain argument.

## 4. Finite inputs

[even_branches.py](proofs/even_branches.py) uses the selection, target rates and diagonals in [even-branches.txt.gz](proofs/even-branches.txt.gz). For each group the three lines after its header contain the selected indices in increasing order, rates in billionths, and ordinary diagonal charges in units of $2^{-60}$. Within each of the five types the index is the odd support mask. Selection is arbitrary. The omission cost in (4), the signs and all fees are recomputed.

The following are test parameters. The last column gives the count required by the verifier after establishing (3)–(4) and the integer pivots.

| $b$ | $H$ | Minimum requested count |
|---:|---:|---:|
| 72 | .01640 | 253 |
| 74 | .01440 | 220 |
| 76 | .01810 | 305 |
| 78 | .01590 | 250 |
| 84 | .00623 | 70 |
| 90 | .00155 | 15 |
| 96 | .00216 | 21 |
| 102 | .00155 | 14 |

The prime 37 is included among the initial primes only for 74. For every other row the initial primes end at 31.

~~~sh
python3 -B proofs/even_branches.py
python3 -B proofs/even_branches.py --alternate
python3 -B proofs/even_branches.py --dense
python3 -B proofs/even_branches.py --alternate --dense
~~~
