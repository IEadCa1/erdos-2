# Keep three binary levels when only the total upper table is reliable

Deleting all multiples of 70 or 74 leaves a down-set of divisors at an initial root. The efficient comparison of [CHAINS.md](CHAINS.md) can use a different surrogate at every root. A surrogate need not preserve the residue of even one original column. We show how to use a single **total** upper bound from that calculation and still retain contacts through three genuine binary digits.

This gives a concrete use of the signed cliques of [SIGNED.md](SIGNED.md) in a covering argument. In particular the four- and six-row inequalities can compare two different levels. The count uses the original moduli. It is conditional on minimum at least 10001.

## 1. A general rule for filling shorter words

Let the ordered increment at depth $e$ put nonnegative mass on words of length $e$. This describes its actual binary distribution after ordering the preceding columns. Consider a row reading $d$ bits, with assigned mass $x$ and word $u$. On a word $v$ of the increment, the relative intersection is
$$
              2^{\min(e,d)}\mathbf1_{\{u,v\ \text{agree through }\min(e,d)\}} .
$$
For all $d\le D$ at once there is an equivalent formula. Shorten $v$ to $D$ digits if longer and give it independent uniform additional digits if shorter. With $V$ the resulting random word the above expression is exactly
$$
                         2^d\Pr(V\bmod 2^d=u).
$$
If $e<d$ the extra matching probability is $2^{e-d}$. Thus an arbitrary mixture of increments at different depths can be represented by **one** measure on $D$ digits for these payments. This elementary identity also preserves every signed contrast up to depth $D$.

A total upper bound can enlarge the measure arbitrarily provided the whole upper integrand is nonnegative on each $D$-cell. A second law of known shorter depth can be kept aside to pay extra contacts with still deeper rows. These are the two ingredients of the calculation.

## 2. The two masses

Use the assumptions, initial tables, scaling, and notation of [EVEN_BRANCHES.md](EVEN_BRANCHES.md). Put $D=3$. Use all initial primes through 31 for 70, and through 37 for 74. The finite comparison ends at 239999. On each odd support $J$ keep the old four groups of depths $1,2,3,\ge4$ with the new restricted allowances. Let $A^-_J$ be the lower endpoint for the odd base, $\bar V_J$ the chain upper bound on the total, and $f_J$ the lower bound on the genuine first-depth mass from Section 1 of the parity note. Use two later groups of sizes
$$
                   f_J,\qquad \bar V_J-A^-_J-f_J .
$$
The first is obtained by scaling down the actual ordered increment of depth one. It pays parity contacts with old rows of **every** depth. On the remainder use Section 1 above. It consists of the leftover first increment, all later increments and the nonnegative unused odd base. Use their genuine distributions, taking a uniform distribution on the unused base. Add any further mass needed to reach the second size. This second law pays contacts with old depths **one, two and three**. Earlier work retained only depth one on this remainder.

Let $B_{Ji}$ be the nominal nonnegative coefficient of the old assignment in the mixed bound. Two sufficient cell tests are
$$
 \begin{aligned}
   2\sum_i B_{Ji}q_i&\le K_J,\\
   \sum_{d_i\le3}2^{d_i}B_{Ji}q_i&\le K_J .
 \end{aligned}                                                        \tag{1}
$$
The first applies on a parity, the second pointwise. To justify the operation on the genuine first increment, average the full coefficient on each parity and substitute the ordered upper density there. Retain just $f_J$ with this coefficient and drop the deeper subtractions on the remainder. For the other increments drop deep subtractions first. The resulting coefficient is constant on three-bit cells, nonnegative by the second test. This allows the extra filling and the averaging of Section 1. No assumption about the positions of the missing mass of the upper table has been made.

## 3. The three forms

Use the smaller odd base exactly, with the same assignment subtractions as in the parity test. Set
$$
 g_i=\sum_J B_{Ji}A^-_J,\quad
 c_i=1-g_i-U/Q',\qquad G=\sum_J K_J\bar V_J-\sum_i q_i g_i+U-Q' .
$$
Here the tested missed mass is $H$, and $U$ covers the tail as specified below. Law $i$ has occupied fraction $a_i$ and signed sibling means $v_{i,t}$ at depth $t$, **without** the square-root multiplier. Put $y_i=1-a_i$ at the old vertices and $y_i=0$ at the later ones. The group of old depth at least four only needs its first three digits. Fill inactive levels and missing mass uniformly when drawing words for a signed inequality. Thus short laws have zero means at every deeper level, and $\|v_{i,t}\|_2^2\le a_i^2\le1-y_i$.

Use old-old contacts of disjoint odd supports with the shallower endpoint of depth at most three. Earlier groups at a given depth are those with smaller ratio of target rate $\rho_i$ to $W_{S_i}$. Use the true ratios to order the groups. Either order gives the maximum at an exact tie. The nominal coefficient from $i$ to $j$ is $q_i u_j\rho_j$ with $u_j$ the group reciprocal sum. Taking the larger of the two floored directional capacities at equal depths gives a valid lower amount for that order. The price on an old-later pair is $q_i B_{Ji}$ times its later group mass.

For each retained pair write $h_{ij}$ for the resulting nonnegative coefficient, $d_{ij}$ for the depth through which to match, and $h_i=\sum_j h_{ij}$. Its payment is
$$
 h_{ij}\left[a_i a_j+\sum_{t\le d_{ij}}2^{t-1}
                             \langle v_{i,t},v_{j,t}\rangle\right].
$$
Reserve $(c_i-\rho_i)q_i y_i$ on each old row. The balance weights before adjustment are $(1-g_i)q_i$ and $K_J$ times each later mass. Start with the argument of Section 3 of the parity note, which keeps only the smaller odd base exact. At level one adjust the two incident weights on every retained old-later contact with $d_{ij}=1$. This includes all payments on the first law and the payments of old depth one on the second. The verification bounds their sum at each old endpoint by $(c_i-U/Q')q_i$. Levels two and three use the original weights, dropping the appropriate shorter words. For $w_t$ the resulting vector on active coordinates, each sum of absolute sibling contrasts is bounded above by
$$
             R=G+2H+U+e,
$$
where $e$ is the full omitted and rounded-down weight before adjustment. The second and third levels follow by testing all choices of signs on the parents, dropping all positive-increment assignment payments before the test. The more precise parity adjustment is used separately. The $\ell^2$ norm is bounded by the same quantity.

Let $A_t$ have off-diagonals $h_{ij}/2$ on the pairs with $d_{ij}\ge t$, and zero otherwise. Write the signed tests as $b_e+\sum_t\langle P_{et},V_tV_t^\mathsf T\rangle\ge0$ with rows of $V_t$ equal to $v_{i,t}$. Use nonnegative multipliers $m_e$. Check
$$
 A_t+\operatorname{diag}(D_t)+2^{-r_t} w_tw_t^\mathsf T
          -2^{1-t}\sum_e m_e P_{et}\succeq0,\qquad (r_1,r_2,r_3)=(4,5,6).
$$
An inactive row can be dropped at its level, since its vector is zero. Using $a_i a_j\ge1-y_i-y_j$, the three tests and the reserved terms give a lower bound
$$
 \sum_{i<j}h_{ij}-\sum_e m_e b_e-\sum_i D_i
 -\sum_{i\text{ old}}\left(h_i-D_i-(c_i-\rho_i)q_i\right)_+
        -R^2\sum_t2^{t-1-r_t},\qquad
 D_i=\sum_t2^{t-1}D_{t,i}.
$$
A value strictly exceeding $G+H$ forces more than $H$ of the original scaled mass to be missed. Use the original distinct-row price sorting of the initial chain proof to get a count. The separate calculations for the different deletions do not add the missed masses.

## 4. Tail and arithmetic

At 70 keep the original tail from the restricted comparison. At 74 extend the list of actual retained columns through two billion with $\delta=.511$ on all primes above 239999. Use the same rate in the infinite remainder. In [CONTINUATION.md](CONTINUATION.md) Sections 2–3 the change of horizon increases every ordered insertion density by a nonnegative amount. The count at a root of height $h$ is at most $h$ even with the restriction. Its increase at a hit of exponent $e$ is at most $eh$. The unrestricted height calculation for this change therefore suffices. Regard 37 as old with rate one, retain all later stages from 41, and apply the full scalar low-branch test as in [PRIME_WINDOWS.md](PRIME_WINDOWS.md). Use $U=.001170$ to cover the increase and the infinite third moment.

In particular the genuine lower submeasure still fits. The change of the positive term is bounded using $K_J\le1$ and dropping every old subtraction on that change. The whole increase is a nonnegative budget in every signed test as well. The deficit multiplier $U/Q'$ covers the one on the true tail. There is no extra payment from any $5$- or $7$-overlay in this calculation. Pricing a deleted modulus uses the actual rates through 30000 and a common bound $2.1$ on every higher rate. This includes $1/(1-.511)$.

[even_digits.py](proofs/even_digits.py) uses exact rational values or integers until display. The first lines of each input give indices on the six groups, target rates in billionths, and three lists of ordinary diagonal prices. The remaining signed prices use [signed_prices.py](proofs/signed_prices.py). A row specifies the bit mask of the selected levels, sign masks for all but the last and for the last, an integer multiplier in units $8/2^{60}$, and the list of law indices. Section 1 of [SIGNED.md](SIGNED.md) supplies the constant and coefficients. Each paid term is sent to all its selected levels and charged once. The **same filled words** can be drawn throughout. This includes the signed six-row inequalities at the first two levels.

~~~sh
python3 -B proofs/even_digits.py
python3 -B proofs/even_digits.py --alternate --dense
~~~

## 5. Numerical checks

The inspected margins are positive **after** charging the indicated allowance $H$. All numbers in the margin columns are lower endpoints. Both arithmetic variants use exactly the same submitted prices, each clipped where necessary by its own available amounts.

| Deleted divisor | $H$ | Direct margin | Complementary margin | Dimensions for levels 1, 2, 3 | Required original rows |
|---:|---:|---:|---:|---|---:|
| 70 | .021100 | .0003342397848394 | .0003318582526400 | 3731, 2280, 1819 | 379 |
| 74 | .015620 | .0000254338797867 | .0000217630704678 | 6118, 3694, 3027 | 250 |

See the [direct](logs/even-digits.log), [complementary](logs/even-digits-alt.log), [direct dense](logs/even-digits-dense.log) and [complementary dense](logs/even-digits-alt-dense.log) transcripts. For instance, at 74 the file charges 5362 signed six-row tests on the first two binary levels. The matrix check on level two contains their contributions even though the constant of each of those inequalities has been paid only once. The integer argument for the whole interval is in [INCIDENCE.md](INCIDENCE.md), Section 6.
