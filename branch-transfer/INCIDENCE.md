# One missed set must be covered on every digit

Assume a finite distinct covering system with every modulus at least 10,001. We give lower bounds on counts of **original** moduli. The argument has a separate probability law for each deletion. No probabilities from different deletions are added.

## 1. Cylinders and the top-price rule

Use [AXES.md](AXES.md) to delete all multiples of $p$. Write $F$ for the set missed by the retained system on the other coordinates, with scaled law $\mu$. When $p=71$, take the restriction of Section 6 of that note, removing the projected exceptions from the missed set. The 71-axis in this law represents the original 73. Use an independent auxiliary coordinate for the original 71. The following inputs are strict lower bounds on $\mu(F)$.

| $p$ | Lower input $\beta$ | Number of original multiples forced by Section 2 |
|---:|---:|---:|
| 37 | .04220 | 920 |
| 41 | .03320 | 900 |
| 43 | .02900 | 850 |
| 47 | .02180 | 780 |
| 53 | .01280 | 640 |
| 59 | .00542 | 460 |
| 61 | .00319 | 380 |
| 67 | .00110 | 250 |
| 71 | .000645 | 220 |
| 73 | .00085 | 250 |

Rescale $\mu$ down, if necessary, to have $\mu(F)=\beta$. Every previous upper bound on a cylinder still applies. An original multiple has the form
$$
             p^{r+1}d,\qquad p\nmid d .
$$
After the projection write $d'$ for the cofactor on the retained coordinates. It equals $d$ except that a factor $73^a$ is replaced by $71^a$ at the projected test for 71. An empty inverse image is ignored.

For a fixed first digit $b$ of the omitted coordinate and every point of $F$, the remaining omitted-coordinate powers have to cover the entire fibre. Averaging over those higher digits gives
$$
     \sum_{i:\,b_i=b}p^{-r_i}\mathbf1_{A_i}\ge1\quad\text{on }F,
 \tag{1}
$$
where $A_i$ is one cylinder of modulus $d'_i$. Averaging over the independent auxiliary coordinate is valid regardless of any dependence of the other coordinates.

Apply (1) on an arbitrary set $E\subseteq F$. If there are at most $N$ deleted rows and their integral prices have decreasing upper order statistics $w_1,\ldots,w_N$, then
$$
                 \mu(E)\le\min_{0\le j<p}
                      \frac{\sum_{s=j+1}^N w_s}{p-j}.                 \tag{2}
$$
Indeed discarding the $j$ heaviest actual contacts leaves at least $p-j$ first digits unaffected. Apply (1) on every unaffected digit. The upper list may contain unused or fictitious prices if it dominates the actual order statistics. We use (2) repeatedly for the same omitted prime.

## 2. Iterate on the modulus of a cylinder

Let $p_*=p$ except that $p_*=73$ in the projected test at 71. For $D$ prime to $p_*$ keep an upper bound $C_D$ on
$$
       \max_{a\bmod D}\mu(F\cap\{x\equiv a\bmod D\}).
$$
Take
$$
      w(D)=\frac1D\prod_{\substack{q\mid D\\q>31,\ q\ne p_*}}c_q,
           \qquad C_D=\min(\beta,w(D))
$$
initially. This discards the additional savings from old avoidance. It follows from the conditional density bounds, and $w(uv)\le w(u)w(v)$. The computation verifies $c_q\le2.1$ and $c_q/q\le1/32$ throughout the finite price list. The remaining primes satisfy the latter by the former.

Fix one cylinder of modulus $D$. A contact of positive $r$ has mass at most $C_D/p$. For $r=0$ write $g=\gcd(d',D)$ and $a=d'/g$. Its price on this cylinder is at most
$$
               \min\{C_{Da},w(D)w(a)\}.                              \tag{3}
$$
Incompatibility simply gives zero. For a fixed $a$ there are at most
$$
           \#\{g\mid D:\ ga\ge t,\ \gcd(D/g,a)=1\},
           \qquad t=\lfloor10000/p\rfloor+1                       \tag{4}
$$
such contacts, by distinctness of the $r=0$ cofactors. For 71 the map replacing powers of 73 is injective on cofactors prime to 71. In this case $t=141$. A first power of 73 crossing to 71 has cofactor at least two since $73<141$, and $2\cdot71\ge141$. A higher power is already large enough. Thus (4) uses the same lower endpoint after projection.

For $a>A$ use
$$
           w(a)\le\max(2.1/A,1/32^2),
$$
by separating cases with at most one later prime from those with at least two. This estimate, multiplied by $w(D)$, and $C_D/p$ give a common price which may be repeated without limit. Generate items above that price by (3)–(4). Use (2), keeping the smaller of its output and the previous $C_D$. The term $a=1$ is evaluated at the previous bound. A descending pass in $D$ can use every already computed improvement at a proper multiple. A skipped update always leaves a valid bound.

At $D=1$ use the full resulting list $C_d$, $t\le d\le T$, with one copy per cofactor. For the rest allow unlimited copies of
$$
           \max\{\beta/p,\,2.1^2/T,\,1/32^3\}.
$$
Apply (2) one last time. The assumption $N$ equal to one less than the proposed row quota gives a value **strictly below $\beta$**, a contradiction. Only positive averages of masses enter this reasoning. There is no independence assumption concerning two rows meeting $F$.

[incidence_iter.py](proofs/incidence_iter.py) uses $T=30000,A=600$ through 61, then $T=60000,A=888$ at 67 and 73. At 71 it uses $T=105000,A=1200$. The prices are rounded upwards to multiples of $10^{-14}$. The loops stop reading a decreasing list only when its remaining upper prices cannot affect any of the selected order statistics. The [log](logs/incidence-iter.log) reports the normalization and the final upper bound for each prime.

## 3. Shorter checks using pairs and singletons

There are also independent shorter tests for 140 rows. For $p=59,61,67$ start with one actual index $k=m/p=p^r d$. Other digits have to cover $F\cap A_k$. A partner $l=p^s d'$ has pair price, after multiplication by $p^{-r}$, at most
$$
       w(k)w(\alpha),\qquad
       \alpha=\frac{l}{\gcd(d,d')}.
$$
In fact $p^{r+s}\operatorname{lcm}(d,d')=k\alpha$. Use (4) with $D=d$ and remove the self index at $\alpha=k/d$, $g=d$. Apply the top-price rule with $p-1$ groups and 138 other rows, and also retain the original cap $w(k)$. For $\alpha>256$ bound $w(\alpha)$ by the larger of $2.1/256$ and $2.1^2/(37\cdot41)$. For $k>30000$ use the larger of $2.1^2/30000$ and $2.1^3/(37\cdot41\cdot43)$. The sums of the largest 139 resulting prices are strictly below $p\beta$ in the three cases.

For $p=71,73$, at most 139 rows would leave at least three digits with just one row, since every digit is needed. Such a row has $r=0$ and its cylinder contains all of $F$. Before any projection these three distinct cofactors constrain the missed set to a single cylinder of modulus $D$ equal to their least common multiple. For 71, if $73\mid D$ choose an injection omitting that first 73-digit. Charging **all four** exceptions still leaves positive missed mass, an impossibility. Consequently $73\nmid D$ and the usual projection preserves this common cylinder.

In both cases $\mu(F)>.0006$ before the optional rescaling. The outer bound implies $D\le30000$. Also $D$ has at least three divisors $\ge t$. On each remaining digit apply (1) to the common cylinder. For a row with $\alpha=p^r d'/\gcd(d',D)$, the price is at most $w(D)/\alpha$ for $\alpha<32$ and $w(D)/32$ otherwise. At $\alpha<32$ no omitted or projected factor occurs in the cofactor, since $D$ is coprime to those primes. Use (4) and subtract the three used choices at $\alpha=1$. Across the remaining $p-3$ digits at most 136 prices are available. The largest resulting upper bounds on $\mu(F)$ are $0.0004729476751115$ and $0.0005319347403906$ respectively.

[incidence.py](proofs/incidence.py) runs the shorter checks at scale $10^{12}$. The inputs for 71 in these computations are obtained by applying the projections to the **prime-free** part of the cover, without identifying the two distinct 71-axes in the lift.

## 4. An even restriction with 37 in the initial block

For the separate test at 74 use all primes through 37 as old, and the adjusted rates after 37. Delete the old even allowances whose support includes 37. Call the resulting full avoidance polynomial $Q'$. The odd old list is unchanged. Recompute the ternary coefficients $K_J,B_{Ji}$ of [MIXED.md](MIXED.md) with the smaller set of shallow old rows. The odd-only later base is also unchanged since the deleted moduli are all even. Use lower endpoints $A_J^-$ from the ordinary odd base and use the upper integrals $V_J^+$ of the restricted list from [CHAINS.md](CHAINS.md).

Let $g_i^-=\sum_{J\perp i}B_{Ji}A_J^-$. Keeping the base payment and dropping the subtractions on nonnegative increments gives a lower bound on the scaled missed mass
$$
       Q'+\sum_i q_i g_i^--\sum_J K_J V_J^+-U_\infty.
$$
In this argument use the lower base **on the actual assigned part**. Indeed $-x_i g_i\le -x_i g_i^-=-q_i g_i^-+\ell_i g_i^-$, and the program checks $g_i^-+U_\infty/Q'\le1$ before dropping the remaining deficit. The normalization is that of the mixed calculation. The scalar tail with the restricted old weights is at most $.001324$.

The positive lower bounds [direct](logs/mixed74.log) and [complementary](logs/mixed74-alt.log) both exceed $0.011195$. The largest-price calculation with the 37-factor in the old support yields at least 153 original multiples of 74. See [mixed74.py](proofs/mixed74.py).


## 5. Putting the tests on the original moduli

The prime conditions of Section 2 and the restrictions of [EVEN_BRANCHES.md](EVEN_BRANCHES.md) use different comparisons. Their conclusions concern the same original list. In particular the latter calculation keeps a genuine first-depth increment even though some further contributions use upper tables at proxy roots.

For the consecutive range $39\le b\le78$, the following checks cover every case.

* For $b$ supported through 31 use the ordinary chain estimate, with 72, 76 and 78 treated by the parity version. Every other entry in that range has at least 220 original multiples on the two chain tables.
* For primes $b$ from 41 to 73 use Section 2.
* The sole remaining composite is $74$. Move 37 into the initial block as in Section 4 and retain the two parity measures. This is the larger-block case in the parity note.

For $2\le d<39$ take the least multiple of $d$ at least 39. It is at most $38+d\le76$. Each original multiple counted there is a multiple of $d$. Thus, under the comparisons, **every $2\le d\le78$ divides at least 220 different original moduli**. The lists can overlap, so this argument does not add their cardinalities.

The separate fourth-trit and seventh-bit tests imply in particular that the LCM is a multiple of
$$
        \operatorname{lcm}(1,\ldots,78,81,128)
          =2463331082642580980629577643465600 .
$$
This is an explicit divisor of the LCM, distinct from the much larger size bound obtained by counting primes.


## 6. A uniform lower bound of 250

Assume a distinct finite covering with minimum at least 10001. Keep the reduction from $[2,38]$ to $[39,78]$ in Section 5. The following table gives a partition of the latter interval. The counts refer to different original moduli for a **fixed** divisor.

| Divisors | Common lower bound on the count | Calculation |
|---|---:|---|
| Primes from 41 to 73 | 270 | [Shared prices on the missing set](JOINT_INCIDENCE.md), Sections 4–5 |
| 70 and 74 | 379 and 250 | [Three binary levels](EVEN_DIGITS.md), Section 5 |
| 72, 76 and 78 | 258, 321 and 259 | [Parity restriction](EVEN_BRANCHES.md) |
| Remaining composites from 39 to 78 | 251 | [Initial chains](CHAINS.md), [direct](logs/chains.log) and [complementary](logs/chains-alt.log) |

All the last composites have prime factors at most 31. Indeed a composite in this interval with a prime factor above 31 would have to be 74. The smallest two counts in the last row are 251 for 77 and 252 for 60. The smallest overall entry is 250 for 74. Consequently **every integer from 2 through 78 divides at least 250 original moduli**. The original system is kept fixed throughout the implication. Its different sublists may overlap.

~~~sh
python3 -B verify_all.py multiples
python3 -B verify_all.py branches-dense digits-dense primes-dense
~~~
