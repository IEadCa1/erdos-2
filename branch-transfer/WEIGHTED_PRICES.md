# From the weighted ordering lemma to the integer prices

This note specifies the arithmetic choices in [weighted_bound.py](proofs/weighted_bound.py). The mathematical inputs are [WEIGHTED_REARRANGEMENT.md](WEIGHTED_REARRANGEMENT.md), [LAYERED_TRIT.md](LAYERED_TRIT.md), [MARK_LINKS.md](MARK_LINKS.md) and [IDEAL_TABLES.md](IDEAL_TABLES.md), together with the common binary argument through [SECANTS.md](SECANTS.md). Prices in this note are in physical units. The integer units for masses and rates are $S=2^{60}$ and $D=10^9$.

The default test starts at 12,385 and uses `stair.gz`. To replay the earlier 12,389 test choose `--cutoff 12389`, which selects `multi.gz`. Only the selected request file is used in each run. Both check all rates, labels, capacities and six integer matrices on their own grid.

## 1. Fixed commitments at 3, 5 and 7

Use the four layers of the later ternary mass with the four old types. Take the odd deficit coefficient $.601$ with reservations $.152$ and $.055$ on the two odd types. The shallow odd tie order is increasing in the remaining rate divided by the support weight, so the larger of the two rates on an equal-depth pair is permitted. Use the earlier even price checks on every depth of every old mask, including those later pooled. In the preliminary comparison check $G_*\le .0113$ and $c_i\ge .895$. Recheck the two pressure bounds, clipping, three-parent requirements and all pair capacities using the actual threshold.

For a mask $T$ above 3 take $\sigma_T=.048$ when 5 is present, $.20$ when 7 is present and 5 absent, and $.65$ otherwise. Use the first interpolation in Section 1 of the layered-trit note. At 5, the debit for the deep assignments is at most $.048/3$, and the coefficient on the eligible shallow even assignments is $.048$. These even assignments can be included in the sum bounded by $W_\varnothing$ for the pointwise protection check. They are disjoint from the assignments on the mask edges, which avoid 3 and 5. In the affine estimates the extra coefficient must be retained. At a support above 5 the added load on an even mask meeting 3 and avoiding 5 is at most $2(.048)/3$ in addition to the earlier unit rate. The analogous debit in the marked comparison at 7 is $.20$ before the factor accounting for its particular profile.

Use the propagation in Section 7 of the layered-trit note with $\gamma=1$ on binary depth one and zero elsewhere. For (4) of that note the available fraction at 5 is $1-.048/2=.976$. For an upper budget on the incoming and outgoing terms it is safe to use the full fraction one. The payments themselves use only $.976$ with the direct or propagated edge factors. Compute the full lower base price by adding the contributions through depth 16. Protect absence at a pooled deep vertex as in T49. At first and higher binary depths use the two marked parity vertices per support and the nominal labels of the mark-link note. For each interval add the full sum of its proposed nonnegative prices on the residual laws of that note. The common old vacancy rebates use only the original common diagonal. Thus these additional terms do not enter the choice of the first-assignment order.

## 2. Three reserves on an odd mask pair

Let $r_T$ include (6) of the layered-trit note and the additional vacancy coefficient at the end of its Section 5. All three parts of the total two-axis loss must be financed. On masks missing 5 subtract $r_T$ from the availability at each end in T56 before moving the parameter $u$. The pointwise cost returned by the movement is at least $u(W_\varnothing-U^+)$. In the affine bounds it suffices to use the original sign coefficient less the **total** reserve. Where there is no request at positive depth the same calculation may move a coefficient to restore it, with the active fractions set to zero. For supports meeting 7 the unmarked seventh-prime deduction is capped by $(15/8)d_7(T-7)$ as in T42. Subtract this cap from the room on the miss before choosing the reserve. The change on a support missing 5 can only raise the sign coefficient from the fifth-prime transfer.

At a mask $J$ containing 5 let $U=J+3$ and $T=J-5$. The coefficient at $U$ before the marked payment is $B=R_U^*$. Write $m$ for the outgoing cap of the original potential $\eta$, $P$ for the cumulative part and $g$ for all old outgoing prices (propagated and direct). With $a_0=\sum_{T\to T+p}a_p$, there are two caps
$$
 \ell=m+g+a_0P_T,\qquad L_0=m+g .
$$
The first is needed in the proof on the support tree. The actual coefficient of the marked difference at $T$ after summing the tree inequalities is $(D\eta)_T+g\le L_0$. Thus only $L_0$ is needed at the subsequent trit and binary ordering. The pointwise room test gives
$$
       \ell\le .061,\qquad B-Z^*-\eta-P_T-z-\ell\ge0 .
$$
Here $z$ is the direct incoming part. At $U$ there is room for $L_0+r_J$ since $r_J$ fits the protected allowance before the mark. On $J$ itself subtract $r_J$ from the retained ordinary room before charging a fifth-prime shift. A support containing both 5 and 7 has no such shift and the room is checked separately.

### The additional term on a propagated path

The difference between $\ell$ and $L_0$ matters in the unmarked calculation. Suppress the support index. Write $w=\min(Dd,\ell)$, using the notation of the two-prime argument. In addition to the incoming and potential charges already paid from $\xi G$, use $(w-d)_+G$. This is at most the former request $(\ell-d)_+G$. Since $(V-V_0)+E=G+E_0$ and $E\le G+E_0$, one has
$$
 w(V-V_0)+d E+(w-d)_+G
       \ge wG+(d-w)_+E+\min(w,d)E_0 .
$$
For $d\ge w$ this is equality. For $d<w$ it follows by subtracting $(w-d)E$ from the equality at $w$ and adding $(w-d)G$. Use $wG\ge wA$ for the marked comparison. Its remaining proof and all edge transfers are unchanged. Keep the last two terms for the ordinary comparison. In particular $(d-w)_+\ge(d-\ell)_+$, so the allowance at 5 for the higher primes still fits.

## 3. How the losses are divided

Set $\rho=3/20$ and $\theta=1-\rho$ in this section only. For the new primes above 7 reserve the amounts of Section 4 of the weighted-rearrangement note. They require at most the fraction $\rho$ of the raw errors at 7 and above, of $(d-\ell)_+E$ at 5, and of the trit error coefficients left on the relevant supports after Section 2. The new supports for the trit error are missing both 5 and 7. The first and last terms at each ordinary step in (1) of [SEVEN.md](SEVEN.md) are separate supplies.

For the remaining calculation use the fraction $\theta$ of the two errors in Section 6 of the weighted note. At 5 use
$$
 b=\min\{C_{T+3}'-r,\ B-L_0-r_J\}
$$
with the appropriate total reserve $r$ at $T+3$. The smaller, fully protected ceiling on $a$ at 7 is sufficient. Indeed put $d'=(d-w)_+$. The remaining coefficient on $G$ covers $(a-d')_+$ since $w\le\ell$ and the protected estimate allowed for $\ell$. In (6) of the weighted note add back $\min(w,d)E_0$ from Section 2 above. The sum includes the factor
$$
             \min(b,(d-w)_+)+\min(w,d)\ge\min(b,d).
$$
Apply the chord $\min(b,d)\ge bd/B$ and add $(R_J-\bar d)E_0$, with the zero case treated separately. The result after reserving $a$ is at least $\theta(2(b-a)/3-B+R_J)$. The first affine intercept on $B$ therefore withholds $m+r_J$ and its second intercept withholds $r$ on the other trit hit. The outgoing price $g$ must still be included. On shallow sources its load fits the earlier coefficient at the fifth-prime miss. The deep sources have their own additional loads in the unmarked estimate. The term $a_0P_T$ still enters the **protected** ceiling used for $a$.

Let $D_5^+$ denote the full upper price at 5 including all permitted early assignment terms. In forming the two earlier profile intercepts for 7, withhold $D_5^+/\theta$. This suffices because the reserve at 7 is now $\theta$ times the previous reserve. Use the fully protected profiles of T47 for these two intercepts. For the ordinary transfer at 7 the new last intercept is
$$
                  z=W_J-W_{J+3}/3-2W_{J+3+5}/15 ,
$$
with $J=T+7$ here. The marked transfer has the separate ceiling
$$
                  y=W_{J+3}-W_{J+3+5}/5-Z_J^*-\delta_J
$$
on its constant parts. Include the corresponding linear loads in each case. In particular the normalized numerator for $y$ uses the coefficient $.20$ on an eligible old even mask meeting 3, one on a mask avoiding 3 but meeting 5 and $4/5$ on one avoiding both.

If $s_1,s_2$ are the two protected intercepts put $g=3\theta\min(s_1,s_2)z/(2W_{J+3+5})$. For the ordinary part use $\min(d_7,g(1-L)_+^2)$, where $L$ uses the largest normalized coefficient from the three profiles. For the mark also include $y$ in the maximum load and choose $0<\lambda\le1$ with $(1-\lambda)^2g\ge d_7$. By (6) of the weighted note the following coefficient remains available for the mark of source strength $f$,
$$
 \min\Big(f,\ \min\{3g\lambda^2/2,\ gy/z\}
                                  (1-L/\lambda)_+^2\Big).
$$
Indeed $(1-L)^2-(1-\lambda)^2\ge(\lambda-L)^2$ for $0\le L\le\lambda$. This pays the ordinary cap before using the surplus. The second entry of the inner minimum ensures the marked ceiling. All these coefficients are pointwise before the final binary insertion.

## 4. The candidate slopes

The following elementary rule applies after all indicators and assignment densities have been fixed. A quadratic lower payment $\min(d,g(1-L)_+^2)$ admits, for each $u>0$, the weaker expression
$$
          \min\{d,\,(1-L-1/(4gu))_+/u\}.                            \tag{1}
$$
Indeed $g x^2-x/u+1/(4gu^2)$ is a square. For an affine profile $\min(d,(s-L)_+)$ use $\min(d,(s-L)_+/u)$ for $u\ge1$. When the entire affine profile is multiplied by $\theta$, replace $d$ by $d/\theta$ inside the comparison and multiply back. Keep this distinction when applying (1).

At an old mask $i$ let the coefficient of its density in $L$ be $c_i$. Lower it by $\gamma_i\in[0,c_i]$. Expression (1) increases by at most $\gamma_i X_i/u$. If the transfer uses $P(Y_J-Y_T/(q-1))$, a sufficient unspent price on $X_iY_J$ is $P\gamma_i/u$, by nonnegativity of both densities. The same reasoning applies to $P(Y_U-Y_U^0)$ because the marked ordered difference is between zero and $Y_U$. This is why payments on the first two trit marks and on unmarked differences can use the same kind of slope estimate. Their paying supports are different.

On each depth and support, compute the sufficient retained price as in [DEEP.md](DEEP.md) and [allocation.py](proofs/allocation.py). In particular use the full nominal fraction on a live pair at lesser depth one. Cap all decreases by the old loads and round downward. At 5 the affine load is in units of $1/(3D)$, so a spare rate $v$ permits a decrease by at most $2u vD$ in integer units. At 7 use $8u vD/15$ with normalized loads in units of $1/D$. For the 21 mark use $4u v D/5$. The two upper coefficients and the older sign test must use the same retained prices. Restoring a paid part to the free room a second time would be invalid. The eligible mean is also capped by the room after every other payment on this support.

Use the conditional mean lemma from the fifth-prime calculation with the decreased loads. Each candidate has its own pointwise proof on the same labels. Use the greatest verified lower conditional bound at each depth. This selection does not depend on knowing any of the actual labels. For the 21 mark let $h_e$ be the resulting coefficients at depths $0,\ldots,16$, with $h_{17}=0$. Sum by parts using $(h_e-h_{e+1}/2)/2^e$, choosing the lower or upper marked endpoint according to its sign. The marked cumulative value can increase on extending the horizon by at most the whole increase at that root. Thus the possible decrease in this estimate is bounded by
$$
     \frac54\max_e(h_{e+1}-2h_e)_+ \cdot .000145 .
$$
Take the maximum over all supports before multiplying by the common horizon allowance. The identities in [MARK_LINKS.md](MARK_LINKS.md) account separately for the positive-depth parity tests at 15.

## 5. A common intercept for each further prime

Use the notation in Section 5 of the weighted note and write $\pi=\prod_{3\le r<q}(1-1/r)$. For each pair $(q,T)$ use the constant part $d=d_q(T)$ of $(D_{>q}R)_J$. A positive value requires the next prime to be absent. The two trit hit coefficients with $T$ and $J$ before adding 3 are bounded below by
$$
  a_I-\sum_{i\perp I+3} B_{I+3,i} X_i,\qquad
  a_I=K_{I+3}-r_I,\quad I=T,J .
$$
Here $r_I$ is the whole reserve including the earlier cutoff prices. For a negative lower estimate use zero. These lower estimates remain valid with a movement on the trit hit, by (T36) of the interval calculation. Thus the coefficient $C$ in the weighted lemma can be taken at least $\min(a_T,a_J)(1-L_*)_+$ where $L_*$ dominates both normalized loads. Each $a_I$ is at most one.

To include the third profile $Z$ from that note put $U=J\cup A_q$ and use
$$
 z=W_J-(1-\pi)W_U-
       \sum_{\substack{i\text{ old odd}\\q\mid m_i,\ i\perp T}}\pi_i/m_i
                 -\frac{8}{15}\cdot .061.
$$
The constants $a_T,a_J,z$ are checked positive. For the remaining **even** loads use the following numerators before dividing by $z$.

| Eligible group | Multiplier | Density used |
|---|---:|---|
| Mask avoids $J$ but meets $A_q$ | $1$ | Actual first assignment |
| Mask avoids $U$ | $\pi$ | Actual first assignment |
| Mask avoids $T$ but contains $q$ | $\pi_i/W_{S_i}$ | Full allowance on its cylinder |

The last row uses nominal mass, including absences if desired. Every other load is applied to actual assigned mass. Take the maximum of the applicable normalized coefficients in the three estimates on each mask and depth. When the third row of the table applies, one may increase the actual assignment density to the nominal one for any other terms of this maximum. This gives a common load $L_*$ and a lower transfer
$$
         \min\{d,\ \beta_{q,T}\min(a_T,a_J)z(1-L_*)_+^2\}.
$$

For $q=11,13,17,19$ use weight $b_q=220,154,105,105$ respectively, and 30 thereafter. Write $d_q^*$ for the largest $d_q(T)$ on the relevant supports. Set
$$
   \beta_{q,T}=\rho\,\frac{15\pi}{8}\cdot
           \frac{b_q d_q(T)}{\sum_{p>7} b_p d_p^*}.
$$
The factor $15\pi/8$ is $\pi_{5,q}$. The choice therefore meets the earlier budget test, which is also checked on individual supports. A zero multiplier needs no profile. All payments here replace the smaller copy estimates at these primes.

## 6. Unused prices and the horizon

At $J$ the third row in the table cannot pay for a decrease in $L_*$, since its old mask intersects $J$. On the first two rows use (1) with $P=1/\pi$. Where the trit coefficient was shifted by $u$, that change adds $u/2$ to the ordinary rate on the miss. This covers its own restoration. In addition hold back one half of the offered positive-depth increase, multiplied by its requested fraction at that depth. The previous paid price plus this additional amount is a sufficient upper budget for the unshifted part of the actual payment before recovery. At greater later depths no such positive change occurs. Subtract $5r_J/4$ from the available sign room to allow for all the conditional sign checks of the earlier movement.

The horizon check in [CONTINUATION.md](CONTINUATION.md) now includes all unmarked transfers. At every odd support $T$ verify
$$
 K_T+\sum_{\substack{5\le q<\min T\\ q\text{ old prime}}}
                    \frac{d_q(T)}{(q-1)\prod_{3\le r<q}(1-1/r)}
               \le 1 .                                               \tag{2}
$$
A term vanishes if the next old prime belongs to $T$. Each retained price is at most $d_q(T)$ before its prefactor. At a hit the scalar price decreases the upper coefficient. The ordinary pair adjustments at the fifth-prime miss retain their mandated sign. The other price changes at a miss are covered by (2), so the total extension in the binary comparison is bounded by the original unweighted allowance.

The sign checks, the allocation of coefficients and the arithmetic above are implemented in [many.py](proofs/many.py), [slopes.py](proofs/slopes.py), [carried.py](proofs/carried.py), [carry_seven.py](proofs/carry_seven.py) and [layered_prefix.py](proofs/layered_prefix.py). The baseline price matrices are checked again after the new fifth-prime shifts. The trit matrix is checked separately and the two parity matrices are alternatives on the same orders.
