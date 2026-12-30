# Use a second upper table only where the list changes

The proofs at 12462 and 12441 upper-bound each new later column at the prime where it is inserted. Another way to charge an interval of new moduli is to recompute the completely nested table at the lower cutoff. The two tables can be combined **before** enclosing the main positive term. This is useful when a naive difference of interval endpoints spends too much of the available margin.

This note continues [CONTINUATION.md](CONTINUATION.md), especially Sections 2 and 3. The new color price is given in [INHERITANCE.md](INHERITANCE.md). The earlier proof is helpful to check the positive coefficient in Section 2 below. The earlier numerical endpoints are not premises of the new proof.

## 1. Keep the old row list fixed

Suppose all original moduli are at least $12433$. Keep the original initial primes up to 43 and the original table cutoff $K=12465$. Of the 32 possible moduli in the additional interval, exactly two have no prime above 43,
$$
                 12464=2^4\cdot19\cdot41,\qquad 12441=3\cdot11\cdot13\cdot29 .
$$
Delete these two if present. Section 1 of [ALLOWANCE.md](ALLOWANCE.md) bounds the total scaled uncovered mass by
$$
        E=\frac{W_{\{19,41\}}}{12464}+
                  \frac{W_{\{3,11,13,29\}}}{12441}.                    \tag{1}
$$
There is no parity restriction on this argument. In particular the second row is absent from the early odd assignment as well as the support tables for those assignments. No other rows are removed.

Use the original later rates up to $L=1\,500\,000$. Complete the later lists at both cutoffs through $L$ and nest them. On old odd support $J$ let $V_J$ be the original unweighted integral, including its support probability and the geometric law at two. Let $V'_J$ be that for the larger list. These use the same old root law. The threshold test is on the full modulus at its final prime. Since a later modulus must contain a later prime, the two old deletions never enter the new table.

Use computed intervals $V_J^-\le V_J\le V_J^+$ and an extra upper table $V_J^{\prime+}\ge V'_J$. Each uses the recurrence and geometric summation of Sections 12–14 of the paper. On the changed table keep the same rates, arithmetic precision, support code and bounds on the linear slope. The only change in the recurrence is the cutoff argument to the finite program. All allowances $q_i$, old deficit coefficients, assignment terms, binary word labels and submitted prices refer to the **original** table.

The weighted support and assignment comparisons are made on the enlarged list through two billion. The change from $L$ to that horizon is bounded separately in Section 4. At the old horizon the monotonicity and ordered-insertion arguments of Section 3 of the continuation note give nonnegative increments and
$$
                  \sum_J(V'_J-V_J)\le
        \sum_J(V_J^{\prime+}-V_J^-)\le P=0.000410 .                    \tag{2}
$$
In every preliminary comparison use $E+P$ as the additional allowance, in particular twice this amount in the unadjusted contrast cap. This suffices on every parity and every signed contrast because the differences of the ordered densities are nonnegative. Keep the original crude tail in the preliminary comparison.

## 2. Change the cost in the integrated bound

Here is the key distinction between the preliminary and final calculations. Let $G_*$ be the **enclosed** mixed gap used by the binary verifier before any supplemental charge. It has the form $\widehat J+U_\infty-Q$ with $U_\infty$ the original crude tail. Put $A_J$ equal to the old odd base at support $J$, $g_i=\sum_J B_{Ji} A_J$ with $B_{Ji}=0$ on ineligible pairs, and use the positive coefficients $K_J$ of [MIXED.md](MIXED.md). Before interval arithmetic the quantity enclosed by $\widehat J$ is
$$
                              J_0=\sum_J K_J V_J-\sum_i q_i g_i .       \tag{3}
$$
This follows by adding the odd base and all ordered binary increments at the same support before substituting endpoints. In the old-row term the identity $x_i=q_i-\ell_i$ accounts for the separate deficit coefficient. All the scalar, assignment and quadratic deductions used by the verifier are taken after (3). The term $g_i$ here is the nominal mixed one, before the transfer at five. The positive and deficit parts of that later transfer have their own ledger.

Carry out the integrated proof first on the larger list. Take the price on real ternary increments and apply the reduced transfers of [TRIADIC.md](TRIADIC.md). Make the sign checks for binary increments on the full list. After replacing them by their ordered upper prices we can separate the common prices and the nonnegative increases, using Section 3 of the continuation note. Keep the original numerical lower estimates on all common payments. In particular a hit-minus-miss difference of the odd base has nonnegative increase. The lower bounds on the marked copies use the old prices. The common binary prices together with (3) give the original expression with the same deficit coefficients.

Write $\Gamma_J=\tfrac38 d_5(J)+\tfrac5{16}d_7(J)$, as defined in (4) of the continuation note, taking zero on ineligible supports. The coefficient on each additional unit of ordered price is at most $K_J+\Gamma_J\le1$. On an odd base $K_J$ alone suffices. The upper bound on the positive-depth coefficient holds even after clipping the allowances at 5 and 7, since $\Gamma_J$ uses the scalar coefficients before either reduction. Any decrease needed on a nominally priced 5-hit edge is paid by (17) of the ternary note as before.

Consequently the part corresponding to the old (3), after all increases through $L$, is at most
$$
 \begin{split}
  J_0+\sum_J(K_J+\Gamma_J)(V'_J-V_J)
     &=\sum_J K_J V'_J-\sum_i q_i g_i
                                  +\sum_J\Gamma_J(V'_J-V_J)\\
     &\le \sum_J K_J V_J^{\prime+}-\sum_i q_i^- g_i^-
                          +\sum_J\Gamma_J(V_J^{\prime+}-V_J^-)
                            =:J_1^+.                                \tag{4}
 \end{split}
$$
Use the exact $K_J$ on both occurrences of $V_J$. The cancellation would not be valid after rounding those two occurrences in different directions. The numerical upper sum in (4) has just the small $\Gamma_J$ term multiplying the old interval width. In the second term use the rounded lower old allowance on each full depth group and the original lower endpoint for $A_J$ with the verified, rounded $B_{Ji}$.

The normalization of the old coefficient has not changed. Indeed the true subtracted term on $x_i$ is $-g_i q_i + g_i\ell_i$. The lower endpoints in (4) are used only on the first summand. The positive summand still uses the original upper $g_i$ in the deficit coefficient. Likewise when the transfer at five changes that coefficient, we keep the same conservative nominal decrease. The checked payments and the lower enclosure of $J_1^+$'s subtractions are compatible without equality of any rounded numbers.

## 3. Why the two comparisons can be used together

The integrated bound now uses an increase of
$$
                   D=J_1^++U_\infty-Q-G_*                            \tag{5}
$$
in place of $P$. This is a change of an **upper expression**. We do not claim that $D$ bounds the true change of the unweighted functions, nor do we use it as such. The improved estimate does not have to work on each parity. Use (2) for every argument requiring a positive measure, including the common-neighbor test and the preliminary deficit estimate.

The verifier begins with the gap $G_*+E+P$. At the last comparison add $P-D$ to the certified deduction. This simply substitutes the right side of (4) for $\widehat J+P$. The program checks $0<D<P$ for this particular cutoff. The comparison at two billion and the uncovered old rows still enter once each. There is no separate insertion price for the individual columns in this version.

## 4. Extending the larger list

The remaining unweighted increase $X$ is estimated on the enlarged list, from $L$ to two billion, with $\delta=0.511$ on new steps. Every remaining count at height $h$ is at most $h$ and grows by at most $eh$ on a nested hit of exponent $e$. This holds at either cutoff by distinctness. Thus the slope estimate and the proof of Sections 5–7 of the continuation note apply unchanged.

Use also the second sufficient test of Section 2 of [PRIME_WINDOWS.md](PRIME_WINDOWS.md). With a full scalar envelope $U_0$ at the end of a singleton or at the start of a longer block and the matching linear bound $\Lambda$, use the first hit explicitly, drop the miss, and price the higher powers by their conditional mean. This gives an upper bound
$$
                     U_0(2h)/p+\Lambda h(3+1/(p-1))/p^2
$$
on the continuation increment throughout the block beginning at $p$. Add $h/(p-1)$ and test against one. A successful test below the pure threshold permits the lower rate. The comparison uses the underlying monotone scalar envelope. At any rounded test failure we can still use the full rate. No monotonicity of a rounding error is assumed.

The two grids check $X+Z<0.000145$, where $Z$ is the cubic tail beyond two billion. Keep the original $U_\infty/Q$ in the deficit coefficient. In the last estimate replace the constant tail by $0.000145$ with no other tail credits. For the real color demand one may take $E^*=0.00056$ since $P+0.000145+10^{-6}<E^*$, and the additional factor on $Z$ is covered by $h_{\rm def}/Q<1$ and $Z<10^{-6}$.
