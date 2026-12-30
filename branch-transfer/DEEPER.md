# The common ternary digit can be on either row

An old modulus with many factors of three can still be tested at a single trit. For example, take the two old moduli
$$
          3^4\cdot 5^2\cdot 7=14175,\qquad
          2\cdot 3\cdot 11\cdot 13\cdot 17=14586.
$$
Their gcd is exactly three. If they agree there, writing the digits of the second row preserves every point assigned to the first. The second row never reads the extra trits of the first.

This observation gives a further price, alongside the three-color prices of [DEMAND.md](DEMAND.md). It also matters how much of the loss in old odd assignments can be spent. We derive part of that allowance from projection onto **even** target rows. Both changes take place on the same assignments as the binary calculation.

## 1. A disjoint sum at an even target

Use the one-cutoff construction of [SINGLE_TABLE.md](SINGLE_TABLE.md), at the cutoff under test. Keep the order and notation of [TRIADIC.md](TRIADIC.md). In particular $A$ is the set of initial primes above three, $O=A\cup\{3\}$, and $\theta=\lambda s_A/Q_A$. Split the old rows divisible by three into four types. The later increments provide the remaining type.

| Index | Rows or amounts | Mask |
|---:|---|---|
| 0 | Old odd, exactly one factor 3 | Odd support with 3 removed |
| 1 | Later real trit increment with multiplier $k_T$ | $T$ |
| 2 | Old odd, at least two factors 3 | Odd support with 3 removed |
| 3 | Old even, exactly one factor 3 | Odd support with 3 removed |
| 4 | Old even, at least two factors 3 | Odd support with 3 removed |

Assign old odd rows involving 3 in increasing ternary depth, before all even rows. For an old even target $j$ in type 3 or 4 let $S_j$ be its full odd support, $W_j=W_{S_j}$, $y_j=1-x_j/q_j$, and let $H_j$ be the earlier disjoint-odd-support **even** charge of [OCCUPANCY.md](OCCUPANCY.md). Include every earlier odd $i$ of type 0, and also every earlier odd $i$ of type 2 when $j$ is of type 3, provided the masks do not intersect and the first trits agree. Denote this set by $I_j$. For each present target,
$$
 y_j\ \ge\ (1-\theta)+H_j+\frac1{W_j}\sum_{i\in I_j}x_i.                 \tag{1}
$$

Indeed, apply Section 2 of [PROJECTION.md](PROJECTION.md) with the whole divisor set. The old scaling satisfies
$\lambda s_{O\setminus S_j}\le\theta W_j$
by the avoidance ratio within $A$. Conditional on the target's binary word the odd assignments have their unconditional masses. Every assignment counted on the right is inside the original avoidance event and remains an earlier hit after overwriting the odd part of the target. If $i$ reads more trits than $j$, the unaltered higher trits remain correct. The sets on the **input** side are disjoint, also between the two kinds of preceding rows. There is no extra factor three in (1).

Write $u_j$ for the final deficit rate after the binary reserve and $\beta_j$ for that reserve. Multiplying (1) by $u_j x_j$, the identity
$$
 (u_j+\beta_j) q_j y_j
    =u_j x_j y_j+\beta_j q_j y_j+u_j q_j y_j^2
$$
keeps both the earlier even prices and the full square term. For an absent row the terms multiplied by $x_j$ vanish and the equality still holds. In particular the following two quantities are available together, after those binary payments,
$$
 (1-\theta)\sum_{j\text{ of type }3,4}u_jx_j,\qquad
 \sum_{j\text{ of type }3,4}\frac{u_jx_j}{W_j}\sum_{i\in I_j}x_i .       \tag{2}
$$

## 2. A second source of the normalization payment

Before using any deficit, the mixed gap is at most $11/1000$ and the verified even deficit coefficients are at least $895/1000$. This test uses the one-cutoff table and the original crude tail. Hence the sum of even deficits is at most $11/895$. Let $E$ be the sum of full allowances of types 3 and 4. On every such target the program enforces $u_j/W_j\ge .8$ and verifies $W_j\ge .96$. This includes all pooled masks, where the binary reserve is zero. Consequently
$$
 \sum_{j\text{ of type }3,4}u_jx_j
    \ge .8\cdot .96\,(E-11/895)\ge .064=:\Delta .                     \tag{3}
$$
Only the inequality on the total deficit is imported from the preliminary comparison. The positive term in (2) comes from the final calculation.

Together with the normalization term on the real trit increment, (2) gives at least
$$
       \min(1-\theta,\epsilon_0)
                     \left(\Delta+\sum_{T,c} k_T M_{T,c}\right).
$$
In the large-loss case add $\epsilon_0\Delta$ to the earlier large-loss bound. In the small-loss case the reduced color total is $3L_0+\eta$. With $U_o$ the total old allowance over the four old types, verify
$$
             3L_0+\eta-U_o+\Delta\ \ge\ .59 Q_A.                     \tag{4}
$$
By the old odd assignment identity this pays $.59$ times the sum of the deficits of types 0 and 2. This statement uses only lower bounds forced by covering, without assuming that the price on the color graph is positive.

## 3. Which pairs can share this price?

Reserve $\rho_0=.152$ on type 0 and $\rho_2=.055$ on type 2 for missing mass in the color matrix. Let $W(t)=W_{t+3}$ for a mask $t$ on $A$. The bound on an earlier odd pair at an odd target $j$ in (8) of the ternary note has the more precise form
$$
                \ell_j\ge \frac{3x_j}{W_j}\sum_i x_i.
$$
Indeed the proof gives $3\sum_i x_i\le m_j\ell_j$, and $x_j/W_j\le1/m_j$. Only earlier type 0 assignments with disjoint masks and the same first trit enter. Use the unreserved share of (4) at that target.

Let $\gamma_t$ be the verified common lower rate on all the even targets in mask $t$. It is checked before computing the trit form and protected against every binary reserve adjustment. The actual pair rates on mass products, before the factor $1/3$ from regular triangle coordinates, may now be taken as follows. Use only unordered pairs of disjoint masks.

| Types | Coefficient |
|---|---:|
| $0_s,0_t$ | $3(.59-\rho_0)/\max(W(s),W(t))$ |
| $0_s,1_t$ | $k_{ti}/k_t$ as in the inheritance inequality |
| $0_s,2_t$ | $3(.59-\rho_2)/W(t)$ |
| $0_s,3_t$ and $0_s,4_t$ | $\gamma_t$ |
| $2_s,3_t$ | $\gamma_t$ |

The first row works for either tie order. The final row is exactly the new case of (1). There is no payment for $2_s,4_t$. Agreement of the first trit would not suffice for such a pair. The price against later increments is still used only for type 0. Thus the bounds protecting the transfers at 5 and 7 require no larger odd assignment sum. They do use the current $\epsilon_0$.

## 4. Verification

Use the reductions, largest-three test, surplus and triangle inequalities of [INHERITANCE.md](INHERITANCE.md) and [DEMAND.md](DEMAND.md). At a vertex $i$ of type $a\in\{0,2\}$ with nominal allowance $d_i$, allocated mass $v_i$, certificate capacity $c_i$ and vacancy $t_i$, the available deficit pays at least
$$
                  \rho_a(c_i t_i-(c_i-d_i)_+).
$$
The old reductions are just trimming to $c_i$. The later color scaling does not change those old amounts. Apply this to both types with their own rates in the positive-part test. The formula works at a discarded vertex as well by taking $c_i=0$.

The program [deeper.py](proofs/deeper.py) first computes the exact reciprocal sum on type 3. Before the cutoff, this sum at mask $t$ is
$\frac13\prod_{p\in t}1/(p-1)$ because $\sum_{d\ge1}2^{-d}=1$. Subtract the actual allowed-list candidates below the cutoff before multiplying by $W(t)$. Form types 2 and 4 by subtraction. Check all signs. For $\gamma_t$ use a downward rate in thousandths, and check its product with $W(t)$ with upward rounding against **every** actual group ceiling less its current reserve. The later reserve guard uses that same upward endpoint. The two old odd rates are floored before multiplication by the masses. The input file contains requests only. The verifier reconstructs the six kinds of unordered edges, all vacancies, and the integer form from the same mask list.

## 5. Using the five types at minimum 12421

Keep all smooth old rows allowed at this cutoff. Use a single cutoff for the finite recurrence. Take the horizon limit $1436/10^7$, the extension allowance $.000145$ for the trit calculation, $\epsilon_0=.0016$, $L_0=.21892$, $\eta=.0059$, $\ell=.0038$ and the imbalance multiplier $1/4$. Use the larger of the two directional prices on equal-depth old pairs in the main binary comparison, justified by ordering the targets by their final rates divided by $W$. For the auxiliary tests alone take the smaller directed rate for each tie. This avoids any dependence on how a reserve interpolation changes the order.

In [ordered_bound.py](proofs/ordered_bound.py) the original request graph is repriced at the new cutoff. The file [signs.txt.gz](proofs/signs.txt.gz) gives new diagonals and signed triples. Keep the common two-row and three-level lists and the four-word inequalities. Use another 16183 five-row inequalities on single levels from [pentads.json.gz](proofs/pentads.json.gz). For five independent occurrences at a fixed digit, the sum of five signs is odd. Its square is at least one. For sibling contrasts at a deeper level, use independent fair signs on the different preceding prefixes, so products from different prefixes have expectation zero. These arguments give the one-level case of (3) in [SIGNED.md](SIGNED.md), including repeated laws. There is never a claim of independence between the actual assignments of different original rows. We sample independently from the laws once the assignments are fixed.

| Checked quantity | [Direct](logs/families12421.log) | [Complementary](logs/families12421-alt.log) |
|---|---:|---:|
| Five-type price before protection, lower | .0005720936580757 | .0005720924435158 |
| Net gain at 3, lower | .0005658590175770 | .0005658578195444 |
| Revised balance cost, upper | .0000626866225086 | .0000629094720387 |
| Gap, upper | .0106216153073188 | .0106282592851660 |
| Deductions, lower | .0106606994324568 | .0106705617013222 |
| Endpoint, upper | .9999609158748619 | .9999576975838437 |
| Separation, lower | .0000390841251381 | .0000423024161563 |

The form for the five types has 10158 vertices. The remaining six forms have 16384 vertices each. This proves the intermediate estimate $C_{90}\le12420$ subject to the comparison lemmas. No old numerical exclusion is required.

~~~sh
python3 -B proofs/ordered_bound.py
python3 -B proofs/ordered_bound.py --alternate
python3 -B proofs/ordered_bound.py --dense
python3 -B proofs/ordered_bound.py --alternate --dense
~~~
