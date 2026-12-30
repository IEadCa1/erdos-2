# Charge the first power before interpolating the suffix

This is the additional argument at minimum 12,377. The integrated comparison, two intervals and the terminology for the backward ordering are from [RENEWAL.md](RENEWAL.md). The change concerns an old even modulus that reads exactly one digit of 3. This class contributes on **every** later trit increment with the binary columns absent. Its price can be kept in full even where deeper rows receive a lower rate.

## 1. Separating the part which needs a suffix

Use the hypotheses and the function $D$ of [SUFFIX_INTERPOLATION.md](SUFFIX_INTERPOLATION.md). Write $m$ for the probability of the prescribed first digit. Fix the exterior variables before any averaging. Write $a$ for the assigned probability of the eligible even rows avoiding the digit. Combine both kinds of rows that require this first digit and no more digits at its prime, with assigned probabilities $s_o,s_e$ and $s=s_o+s_e$. Use $u=a+s$. Let $b$ and $r$ denote the unconditional and suffix-conditioned probabilities for the deeper rows with that first digit. All probabilities here precede scaling. In particular
$$
 0\le r\le m,\qquad \mathbb E r=b,\qquad a+s+b\le1.
$$
For any $\sigma\in[0,1]$ use
$$
 Z=s_o+s_e+\sigma D(a+s,b,r),\qquad
 \alpha=1-m\sigma,\qquad \beta=(1-m)\sigma .
$$
Then
$$
 \begin{aligned}
 a+Z&\le1,\\
 Z&\le m\sigma(1-a)+\alpha(s_o+s_e)+\beta b,\\
 (a+Z)-(a'+Z')&\ge\alpha[(a-a')+(s-s')].
 \end{aligned}                                                       \tag{1}
$$
Here the primed variables refer to deleting any of the eligibility classes, using the same first assignments, and $0\le\sigma'\le\sigma$. The last inequality follows from the one-sided change bound on $D$. The first two follow from the two pointwise bounds on $D$. A positive left-hand mass still forces an actual hit after overwriting the first digit. There is no need to diminish $s_e$ when the rate on the suffix is less than one.

For any nonnegative increment depending only on the first digit, the weighted mean of the deep payment uses $\sigma b$. For the rest one may discard the deep part. The shallow terms are constant over the suffix and apply in full to both increments. These assertions are local in the exterior variables. They require no uniformity of a first assignment on the higher digits it has not read.

The coefficients in (1) are sharp under just these hypotheses. With $u=1-b$ the upper bound $a+s+D\le1$ and the mean force $D=b$ almost surely. This gives equality in the affine bound for every admissible $s$. For the edge take $s=0$, $u=1-b$ and reduce $a$ to zero, with $r=m$ on a set of probability $b/m$ and zero elsewhere. On that set the limiting release per unit of dropped $a$ is $1-m\sigma$ as $b$ decreases to zero. Transferring the same example to a drop of $s$ would disregard the bound $s+b\le m$. Instead fix $0<s<m$, $a=0$, and again let $b$ decrease to zero with the same $r$. The drop of $s$ to zero has the identical limiting ratio by the explicit formula. The estimates are for conditional probabilities. These equality tests do not require an extremal covering system.

## 2. Rates on old and later contacts

At $m=1/3$ the profile used by [the program](proofs/full_inheritance.py) is
$$
 \sigma_T=\begin{cases}
     3/5 & 5\in T,\\
     39/50 & 5\notin T,\ 7\in T,\\
     1 & 5,7\notin T .
 \end{cases}                                                       \tag{2}
$$
It is nonincreasing along every edge of the tree above 3. Let $A$ be the scaled eligible even assignments avoiding 3, and $E$ those involving 3. Sum (1) using the later support $T$ and its prescribed first digit. Include the normalization loss $\epsilon W_{T+3}$. With $Q_0,Q_2$ the two upper allowances for eligible old odd rows, the resulting debit satisfies
$$
 \mathcal Z_T\le Z_T^{\rm abs}-\sigma_T A/3+\alpha_T E,\qquad
 Z_T^{\rm abs}=\epsilon_0+\alpha_T Q_0+\beta_T Q_2+\sigma_T/3.       \tag{3}
$$
Here $\alpha_T\ge\beta_T$ allows the same coefficient on both even groups. The amount $\mathcal Z_T$ is the scaled average of $Z$ plus the normalization term. It is used in the survival comparison with the same first assignments as the binary calculation.

Use the eight indices and the support transpose of [LAYERED_TRIT.md](LAYERED_TRIT.md). For an eligible old mask $S$, and $k_T=K_{T+3}$, put
$$
 k_{T,S}=1+\sum_{T\to T+p,\ p\in S} a_p,\qquad
 k^\sigma_{T,S}=\sigma_T+
 \sum_{T\to T+p}a_p(\sigma_T-\mathbf1_{p\notin S}\sigma_{T+p}).
$$
For ineligible masks both rates are zero. Only the old-later row of type 3 changes formula. The rates below multiply mass products on agreement, prior to the conversion to triangle coordinates.

| Old type | Later types | Coefficient |
|---|---|---|
| 0, odd with one trit | 1, 5, 6, 7 | $k_{T,S}/k_T$ |
| 2, odd with deeper trits | 5, 7 | $k^\sigma_{T,S}/k_T$ |
| 3, even with one trit | 1, 5 | $2k_{T,S}/k_T$ |
| 4, even with deeper trits | 5 | $2k^\sigma_{T,S}/k_T$ |

To justify the third row first apply the support transpose to the whole shallow even source. Every resulting coefficient is nonnegative. In the trit increment delete all binary columns by increasing differences, then integrate the old binary density. The factor two removes the probability of the zero binary exponent in later groups 1 and 5. No reassignment on the ternary label has taken place. The two odd groups continue to pay their own reversal cost. [branch_cards.py](proofs/branch_cards.py) recomputes both coefficient lists on each support tree.

## 3. Checking the other charges at 5 and 7

At a 5-hit we have $\alpha=4/5$. For additional exposure $\alpha P$ on disjoint even assignments, $A+E+P\le W_\varnothing$. With $U=T+3+5$, (3) therefore gives
$$
 W_U-A-\mathcal Z_{T+5}-\alpha P
 \ge W_U-Z_{T+5}^{\rm abs}-\alpha W_\varnothing .
$$
Consequently use $Z^{\rm room}=\max(r_{T+5},Z_{T+5}^{\rm abs}-W_\varnothing/5)$ in the uniform allowance. Restore the full $W_\varnothing/5$ in the protected intercept (1) of the renewal note. The slope $2\alpha/3=8/15$ for both $A,E$ fits the earlier ordinary slopes, at least $2/3$ on the former and one on the latter. All original pointwise inequalities with a common assignment remain valid. At a 7-hit missing 5 the marked slope for masks meeting 3 is now $.74$. It is also $.74$ for a mask missing 3 but meeting 5, and $.54$ if the mask misses both. This is $\alpha=1-.78/3$ with the subtraction of $1/5$ exactly in the last case.

For clarity, the **uniform** test of the outgoing allowance in [carried.py](proofs/carried.py) uses the factor $4/5$ on all parts. At a fixed support $S$ above 5 and a fixed binary depth let $x$ bound the density of previous rows avoiding 3 and 5 that meet $S$. Let $h_p$ bound those avoiding $S,3,5$ that meet the outgoing prime $p$. Set $a_0=\sum_p a_p$. For a propagated share $\gamma$ at that depth the needed outgoing allowance besides the original potential is at most
$$
 \alpha\left[(1-\gamma)\sum_p h_p/(p-1)
               +\gamma\left(\sum_p a_p h_p + a_0x\right)\right].      \tag{4}
$$
The first sum accounts for the direct edges. In the second, the child potential includes the inherited density and the newly ineligible density, both with the factor $\alpha$ by (1). Its part already present at the current support is included in $\alpha P$ above, together with the direct incoming exposure. The two exposures for a given assignment have total share at most one. This is the propagated rule of Sections 6–7 of the layered note with the improved slope. Use $\gamma=1$ at binary depth one and zero at other depths. Require full outgoing shares through depth three and use decreasing shares thereafter through depth 16. In the separate upper loads for affine estimates one may omit the factor $\alpha$ by nonnegativity. The actual lower payments use (4) with $\alpha$ retained. The pointwise upper cap $.061$ on the outgoing allowance is checked again.

## 4. Integer choice and endpoints

Keep $\epsilon_0=.00154$, take $L_0=.21904$ and $\eta=.00665$, and allow $G_*\le.0115$ for the preliminary deficit test. The three-color comparison uses the robust version of [FULL_INHERITANCE.md](FULL_INHERITANCE.md), Section 4. Both grids find 88 of the 10,373 later vertices for which the verification cannot certify zero excess by the cubic test alone. On each charge the error of the child, using $4\epsilon_i$ for the squared norm and $3\epsilon_i$ for a residual pair. The printed fees are upper bounds. These vertices need not actually overflow.

| Direction of estimate | [Direct](logs/first12377-panel.log) | [Complementary](logs/first12377-alt-panel.log) |
|---|---:|---:|
| Single-color requirement after cutting, lower | .2190804608903195 | .2190835505355004 |
| Total requirement after cutting, lower | .6639124616888389 | .6639163119942134 |
| Fee for possibly excessive later masses, upper | .0000000560888580 | .0000000563930645 |
| Color price, lower | .0007018987019937 | .0007018958261940 |
| Net ternary gain, lower | .0009381388348757 | .0009381351922875 |
| Full preliminary gap, upper | .0114017015609655 | .0114083456357173 |
| Final deduction, lower | .0114226542050583 | .0114325887855084 |
| Endpoint, upper | **.9999790473559072** | **.9999757568502089** |

The smaller threshold adds seven possible later moduli, from 12,377 through 12,383. None is supported on the old primes alone. Rebuild every nominal price and test every matrix. The auxiliary first form and the two interval forms on the first digit have different purposes. Both grids require all six tests, including the split-trit form. The additional certificates have prefix **conditional-** in [proofs](proofs). Run [joint_renewal.py](proofs/joint_renewal.py) with `--cutoff 12377` for this calculation. The earlier variant uses the option --cutoff 12384 when its historical price files are available.
