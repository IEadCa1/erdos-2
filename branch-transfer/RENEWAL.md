# Full parent fractions and separate parity prices

This note specifies the comparison at minimum 12,384. The [one-cutoff calculation](proofs/joint_renewal.py) retains the binary inequalities of [WEIGHTED_PRICES.md](WEIGHTED_PRICES.md) with the changes below. The old cutoff for every new price calculation is 12,384. The first 14 primes form the initial block. This requires a new avoidance polynomial, even though the immediately preceding test began at 12,385. The extra smooth candidate is $2^5\cdot3^2\cdot43$.

## 1. The trit calculation

Take the small-loss limit $\epsilon_0=.00154$, individual floor $.21905$, surplus $.00672$, and unchanged odd coefficient $.601$, reservations $.152,.055$, vacancy multiplier $.0038$ and squared imbalance price $1/4$. For the preliminary deficit use $G_*\le.0114$ and a minimum coefficient $.895$. The per-color and combined demands are checked after clipping to the submitted vertices. In the two binary groups and the two trit batches compute all nominal upper bounds as in [LAYERED_TRIT.md](LAYERED_TRIT.md). Use [FULL_INHERITANCE.md](FULL_INHERITANCE.md) before testing any enhanced fractions.

At every selected later vertex keep the full mass before the common final scaling. This is valid because of the additional per-vertex bound. Both grids check the third-power estimate at every knot before treating the initial primes. The largest finite ratio occurs at height 79, below $.000000004637$ in the direct grid and $.000000004642$ in the other grid. The certified common bound is $5\cdot10^{-9}$. There are 10,373 selected later vertices. In the direct grid the least excess of the supplied capacity over the enlarged upper bound is at least $.0000000100112552$. The corresponding number in the other grid is $.0000000100348305$. There is therefore no excess fee at this cutoff.

The test uses 57,116 links. At a child the largest three fractions can now sum to $1.137$. All individual fractions still satisfy the actual dominance inequalities. The program retains the general signed excess check of the full-inheritance note, so an overhang on another grid would have to be charged before accepting a price.

## 2. Removing the restriction on deep suffix rates

Use (1) of [SUFFIX_INTERPOLATION.md](SUFFIX_INTERPOLATION.md) at $m=1/3$, with
$$
 \sigma_T=
 \begin{cases}
 .30,&5\in T,\\
 .48,&5\notin T,\ 7\in T,\\
 1,&5,7\notin T.
 \end{cases}
$$
The rates decrease weakly when a prime is added. The proof of eligibility and the nonnegative transposes in the layered-trit note are unchanged. Use $r_T$ for the charge for reversing the order, **including** the vacancy price on $(k_T-K_T)_+$. In the trit increases with a real suffix use (4) of the interpolation note with $\alpha_T=1-\sigma_T/3,\ \beta_T=2\sigma_T/3$. The two color graphs, the ordinary one and the marked one on binary words, still use the same initial first assignments.

On each support $J=T+5$ let $U=J+3$, with $T$ containing no 3 or 5. In the terminology of the earlier price sheet let $Z^{\rm abs}$ be the constant in (4) of the interpolation note, and put
$$
               Z^{\rm room}=\max(r_J,Z^{\rm abs}-.10 W_\varnothing).
$$
Here and below $W_\varnothing$ is the odd avoidance polynomial. Subtract $Z^{\rm room}$ instead of the full constant in the **uniform** allowance for the 15 mark. To check this, let $A$ be the sum of old even assignment densities eligible at $U$ and $E$ the sum of those using 3 that are otherwise eligible here. The cumulative and incoming old exposures on the current support are at most $.90 P$, where $P$ is a sum over assignments disjoint from both groups. Then $A+E+P\le W_\varnothing$ and
$$
 B-Z-.90P\ge W_U-Z^{\rm abs}-.90(A+P)-.20 E
              \ge W_U-Z^{\rm room}- W_\varnothing.
$$
This bound applies before the original potential $\eta_T$ and all outgoing costs are subtracted. In the propagated and direct prices on each edge use the coefficient $.90$, retaining the original upward tests with coefficient one. Propagate the full first binary depth only. Section 7 of the layered-trit note then supplies exactly the change of potential and the permitted direct remainder. All fractions through depth three have to be one. Each outgoing coefficient is also checked against the bound $.061$ needed by the later prime transfers. The room test leaves the required $r_J$ at the trit hit since $Z^{\rm room}\ge r_J$.

## 3. A protected intercept at 5

The last uniform estimate cannot replace the absolute intercept when charging individual binary cells. Use $H=T+3$ and $B=R_U^*$ as in the earlier price sheet. Let $m_T$ be the original outgoing potential cap. Let $r$ denote the whole reverse-order charge at $H$ including the older prefix reserve. Define
$$
 \begin{split}
 s^{\rm free}
 &=\min\{W_J-W_U/3-2(m_T+r_J)/3,\quad
               2(K_H-r)/3-W_U+W_J\},\\
 P_T^*&= Z^{\rm room}+\eta_T+m_T+.10W_\varnothing,\\
 s_T&=\min\left\{s^{\rm free}-D_5^+/\theta,\quad
                             \tfrac23(W_U-P_T^*)\right\}.
 \end{split}                                                        \tag{1}
$$
Here $\theta=17/20$ denotes just the unreserved share and $D_5^+$ is the full upper price at 5 including its shallow assignment terms. The ordinary payment still uses $s^{\rm free}$ before the price at 5 has been charged. The quantity $s_T$ is only for the fraction left for 7.

To check (1), use the protected estimate of Section 6 of the [weighted ordering note](WEIGHTED_REARRANGEMENT.md). Write $l$ for the full potential cap including the extra cumulative term and $z$ for the direct incoming exposure. Let $P_T$ be the actual cumulative potential. To reserve the price $a$ at 7 one needs both
$$
 \begin{aligned}
 (2/3)a&\le (2/3)b-B+R_J-D_5^+/\theta,\\
 a&\le B-Z-\eta_T-P_T-z-l ,
 \end{aligned}
$$
using the ordinary larger ceiling $b$ of Section 3 of [WEIGHTED_PRICES.md](WEIGHTED_PRICES.md). The first inequality implies $a\le b$ since $B\ge R_J$. If the right side is negative no positive reservation is made. The first right side has the lower affine estimate already proved there. For the second, $P_T^*\ge Z^{\rm abs}+\eta_T+m_T$. Thus the constant part of its estimate after multiplication by $2/3$ is at least the second entry of (1). The new slope on $A$ in that second estimate is $2(.90)/3$ and on $E$ it is $2(.20)/3$.

Take the ordinary load for both affine estimates. It has coefficient at least $2/3$ on an eligible mask avoiding 3 and 5, and one on a mask meeting 3 but avoiding 5. These dominate the two slopes just computed. The incoming, outgoing and cumulative charges still use their full upper amounts in the load. At a shallow outgoing mask the ordinary coefficient at $H$ was checked to cover $1+\sum_{p\in S_i} a_p$. An already propagated mask receives the additional factor $1+\sum_p a_p$ in the upper load. At the pair $T,T+7$ use the larger normalized coefficient on the common masks. The exposure newly arriving at $T+7$ uses rows avoiding $T,3,5$ and meeting 7, already charged at rate at least $2/3$ before normalization on $T$. The cumulative contribution from rows already meeting $T$ is in the first load. Thus it suffices to add only the positive increase in the inverse intercept at the child. This is the correction in the routine at_pair in [carried.py](proofs/carried.py). The transfers at 5 and 7 use the same slope refunds and restored sign bounds as in the earlier proof.

## 4. The mark at 7 and the first matrix

For $J=T+7$ in the comparison at 7, use the full $Z^{\rm abs}$ in the marked affine constant. The coefficient of an eligible even assignment in this marked load is $.32$ if it meets 3. For a mask avoiding 3 it is $.84$ if it meets 5 and $.84-.20=.64$ otherwise. These are $\beta_J,\alpha_J$ from the interpolation note, with the last subtraction from the negative fifth-prime term in the marked profile. In the ordinary transfer keep the separate, unprotected last intercept. The rational thresholds and the positive parts are checked in [full_inheritance.py](proofs/full_inheritance.py), [carry_seven.py](proofs/carry_seven.py) and [seven.py](proofs/seven.py).

Use the two intervals of [SECANTS.md](SECANTS.md). Fix all graph contacts, the nomination of the two intervals, the ordinary diagonal minimum used for vacancy rebates, the assignment reserves, and the list of allowed inequalities before choosing the actual labels. For each of the two intervals the **multipliers** of residual parity norms and of signed sums using only the first level may be different. They enter neither the old assignment order nor the common vacancy rebates. After fixing the order we know the actual contrast and use the matrix for an interval containing it. Functions of several signed levels remain common to both intervals. No arithmetic mean of the two upper bounds is taken.

For a precise check write $f_j$ for the sum of the ordinary residual-norm charges and the first-level signed multipliers times their constants in interval $j$. The routine in [interval_rows.py](proofs/interval_rows.py) compiles the full signed rows, verifies that they have no terms at either higher level and adds them and the ordinary links to the proposed matrix. It also adds $f_j$ to that interval's bound. The 15-mark norm charges enter in the same interval as their matrix entries.

The part $\min_j f_j$ is moved from the resulting maximum into the common fee before comparing the remaining rank charge with the earlier bound. For arbitrary other costs $g_j$,
$$
             \max_j(g_j+f_j)=f_*+\max_j(g_j+f_j-f_*),\qquad
                      f_*=\min_j f_j.
$$
This accounting identity changes no endpoint. In particular the ordinary link prices receive no second diagonal rebate. The method requires positive integer lower pivots for the full color form, one auxiliary first-level form, both higher-level forms and **both** interval forms.
