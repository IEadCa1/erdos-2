# Paying for a loss at 5 with the remaining comparison at 3

This note extends the two-coordinate inequality in [MIXED.md](MIXED.md). The old prime 5 is now kept real one step longer. A loss created by arranging its columns is paid with part of the subsequent rearrangement at 3. The final calculation needs a scalar per odd support and binary depth. It leaves the earlier agreement prices and the parity bound unchanged.

All probabilities below are finite averages initially. The extension to completed lists is by the same finite truncation and first-moment argument as in the mixed calculation. The digit prefixes are read from the least significant digit.

## 1. The additional inequality

Keep the actual binary point $x$ fixed throughout Sections 1–3. The coordinates at 3 and 5 are $y$ and $z$. Let $T$ be a support of primes above 5 in the initial block. Use the abbreviations
$$
 H=T\cup\{3\},\qquad J=T\cup\{5\},\qquad U=T\cup\{3,5\}.
$$
The operator $L$ in this note uses only the ordered primes above 5. For each child $T'=T\cup\{p\}$, the edge factor is $a_p=1/(p\prod_{5<q\le p}(1-1/q))$. On arrays indexed by $J$ or $H$ adjoin the same $p$ as on the corresponding $T$.

Write $R_I=W_I-\sum_{i:S_i\cap I=\varnothing}X_i(x)$ for the upper mass $R_I^*$ of the mixed note. Let
$$
 C_I=K_I-\sum_{i:S_i\cap I=\varnothing} B_{Ii} X_i(x).
$$
The ternary sign check gives $C_H\ge0$ and $C_U=R_U\ge R_J\ge0$. The equality at $U$ holds because 5 was the first prime in the larger tree of the mixed note, so $U$ has no child there. The multipliers at $U$ are all one.

Put
$$
 B=R_U,\quad R=R_J,\quad D_T=R_J-(LR)_J,\qquad
 h_T(x)=\min\{D_T,\ \min(B,C_H)(R/B-1/3)_+\}.\tag{1}
$$
Use $h_T=0$ if $B=0$. The notation $(LR)_J$ means that $L$ acts on the array of the $R_J$. Each difference $R_{J\cup\{p\}}-R_J$ is nonnegative.

**Claim.** The upper bound (4) of the mixed note may be reduced by the following nonnegative expression, at this binary point:
$$
           \sum_T h_T(x)\,\frac32\left(F_J(x)-\frac14F_T(x)\right).\tag{2}
$$
Here $F_I(x)$ is the weighted cost at the full odd support $I$, with all odd axes nested, the binary labels real and the probability of the support included.

## 2. Retaining the actual 5-increase

Use the larger nested axes above 5 with support $T$ and include their support probability. Denote the cost before rearranging at 5 and 3 by $f(y,z)$. Suppress $T$ on these quantities. Let $f_0(y)$ delete the columns involving 5. Set
$$
 V(y)=\mathbb E_z f(y,z)-f_0(y),\qquad
 Y(y)=\mathbb E_{\mathrm{nested}\ 5} f(y,z)-f_0(y).
$$
Use $V_0,Y_0$ for the corresponding increases with all ternary columns deleted. These zero subscripts refer to deletion. By ordered insertion $0\le V\le Y$ and $0\le V_0\le Y_0$. By increasing differences $V\ge V_0$ and $Y\ge Y_0$. In particular
$$
 G(y)=Y(y)-Y_0\ge0,\quad E=Y_0-V_0\ge0,\quad
 0\le V(y)-V_0\le G(y)+E.
$$
The hit-to-miss ratio on 5 is $1/4$, and deleting 3 removes its miss probability $2/3$. Thus $Y_0=3(F_J-F_T/4)/2$.

Let $s_T(y)$ denote the scaled survival mass after deleting $T$, conditioned on $x,y$. Let $d_T(y)$ denote that after deleting $J$. Applying the descending comparison above 5 and separating the actual 5-increase gives an upper bound
$$
        \sum_T\mathbb E_y\left[(Ls)_T f_0(y)+(Ld)_T V(y)\right].\tag{3}
$$
Indeed before integrating $z$, the cost increase at a fixed $z$ satisfies the support inequality of [PREFIX.md](PREFIX.md). The survivor mass can be increased to the one with 5 deleted. The base term is independent of $z$. The identity for the coefficient of a child is the same as in Section 1 of the mixed note.

Split $f_0$ into its value with 3 deleted and its actual marginal on 3. These two arrays have the support monotonicity used by $L$. On the first replace the average of $s_T$ by $R_T$, and on the second use $s_T(y)\le R_H$. The latter coefficient $(LR)_H$ is at most
$$
                 A=\tfrac45 C_H+\tfrac15 B .
$$
To check this last relation, expand the mixed coefficient on the longer list starting at 5. Before clipping it is $5(LR)_H/4-R_U/4$. Clipping only raises that coefficient.

In the second term of (3), split $V=V_0+(V-V_0)$. The actual $V_0$ has support monotonicity, so we may replace $\mathbb E_y d_T$ by $R_J$ in the part with $V_0$. Keep $l(y)=(Ld)_T$ on the difference $V-V_0$. There is no need for support monotonicity of this difference. The actual differences of survival are nonnegative, so
$$
              l(y)\le d_T(y)\le B,\qquad \mathbb E_y d_T(y)\le R.
$$

## 3. A separate allowance for the ternary rearrangement

In the upper bound of the mixed note the coefficient on the 5-increase without 3 is $R$, and on its further ternary increase it is $B$. The ternary increase of $f_0$ has coefficient $A$. This is obtained by expanding $C_T,C_H,C_J,C_U$ before the downward roundings on the supports omitting 3. The 3-deleted term of $f_0$ has coefficient $(LR)_T$. Rounding the penalties down after these steps only raises the final bound.

For the last step, the gain of replacing real $y$ by nested 3 in the upper comparison is a sum $S$ of two nonnegative rearrangement losses with coefficients $4C_H/5$ and $B/5$, respectively on a miss at 5 and on the conditional hit at 5. In fact the conditional hit cost is $f_0+5Y$, and the resulting coefficient on the ternary increase of $f_0$ is exactly $A$. For any $0\le\delta\le\min(B,C_H)$ we therefore have
$$
  S\ge\delta\left(M-\mathbb E_y(f_0+Y)\right),
$$
where $M$ is the cost with both primes nested, including the larger support probability. The two unweighted rearrangements can be performed in either order. Arrange at 3 first, then at 5. On the ternary miss the loss from arranging at 5 is precisely $E$. All other losses are nonnegative. This proves
$$
       S+\delta\mathbb E_y(Y-V)\ge\tfrac23\delta E.\tag{4}
$$

Subtract the contribution bounded in (3) from the mixed bound, after the replacements of Section 2. At support $T$ the remaining saving is at least
$$
 D_TY_0+(R-D_T)E+S+\mathbb E_y[B G-l(V-V_0)] .
$$
For clarity, the first two terms equal $R Y_0-(LR)_J V_0$. Use
$$
 (B-\delta)G-(l-\delta)(V-V_0)\ge -(l-\delta)_+ E,
$$
which follows from $l\le B$ and $0\le V-V_0\le G+E$. Subtracting $\delta(Y-V)$ inside the last expectation and using (4) leaves at least
$$
 D_TY_0+\left[R-D_T-\tfrac13\delta-\mathbb E_y(l-\delta)_+\right]E .
$$
For $B>0$ the expectation is at most $(1-\delta/B)R$ by the chord over $[0,B]$ applied to $d_T(y)$. Since $0\le E\le Y_0$, the result is at least
$$
       \min\{D_T,\delta(R/B-1/3)\}\,Y_0.
$$
Take $\delta=\min(B,C_H)$ when $R\ge B/3$, zero otherwise. If $B=0$, take $\delta=0$ and use $l\le0$. This proves (2). The use of the opposite rearrangement order in (4) is on the unweighted remainder only.

## 4. A scalar per binary depth

Let
$$
 d_0=\sum_{T\to T'} a_p(W_{J\cup\{p\}}-W_J),\qquad
 b_0=\min\{W_J-W_U/3,\ 2K_H/3-W_U+W_J\}.
$$
Then $D_T\ge d_0$. Also
$$
 \min(B,C_H)(R/B-1/3)\ \ge\ (2/3)\min(B,C_H)-(B-R).
$$
Here $B-R=W_U-W_J$ plus precisely the assignments disjoint from $J$ and touching 3. For the maximum of the two resulting load sums use the sum of the maxima of their nonnegative coefficients. Denote the resulting load by $L(x)$. Explicitly the coefficient of $X_i$ is
$$
 \mathbf1_{S_i\cap J=\varnothing,\ 3\in S_i}+
 \tfrac23\max\{\mathbf1_{S_i\cap U=\varnothing},
        \mathbf1_{S_i\cap H=\varnothing}B_{Hi}\}.
$$
We have $h_T(x)\ge\min(d_0,(b_0-L(x))_+)$. This statement also holds at $B=0$ because the affine lower estimate there is nonpositive.

For a binary cell of depth $e\ge0$ let $v_l$ be an upper bound on the total mean of the terms of $L$ with exact depth $l$. Use the old allowances $q_i$ in place of the assignments. Through depth $r\ge e$, the load is everywhere at most $H_r=\sum_{l\le r}2^l v_l$. The conditional mean of the rest is at most $2^e\sum_{l>r}v_l$. Put $d=\min(d_0,b_0)$ for positive $b_0$. For $0\le u\le b_0-d$,
$$
 d-\min(d,(b_0-L)_+)\le\frac{d}{b_0-u}(L-u)_+.
$$
For $r=e$ use $u=\min(H_e,b_0-d)$ and bound the conditional mean of the positive part by $H_e-u+2^e\sum_{l>e}v_l$. Also try $r>e$ with $H_r\le b_0-d$, using $u=H_r$ and only the tail. The best lower bound is the number $c_{T,e}$ in [fifth.py](proofs/fifth.py), zero if $b_0\le0$ or all bounds are negative. The computation charges the unbounded tail above depth 16 at its full mean.

The term $Y_0$ is the sum of its base and its increments at successive binary depths. Each increment is nonnegative by increasing differences on adding a power of 5. It is constant on the cells of its depth. Thus the test may subtract $3c_{T,e}/2$ times the difference of the two increments at $J,T$, with the $T$ term divided by four. Keep the base and depths $1$ through $D$, dropping larger depths.

The coefficient on $J$ has now decreased. For each priced positive depth the program rechecks (6) of [MIXED.md](MIXED.md) at $J$ and decreases $c_{T,e}$ if necessary. The coefficient on $T$ only increases. Consequently all binary agreement prices remain valid. For the scalar amount use the lower endpoint of the full unweighted price at $J$ and the upper endpoint at $T$, with zero a valid lower bound for the difference. The base uses the corresponding odd-only endpoints. The contrast test still uses the original, weaker comparison. The total scalar deduction is added once to the matrix deduction.

Run the verifier with the transport rule `five` to combine this lemma, the two-coordinate comparison and the adjusted parity calculation. The real-product checks in [mixed_tests.py](proofs/mixed_tests.py) include cases in which (1) returns only a partial saving.

## 5. The additional amount can depend on the old rows

The option `--transport five-edges` uses the rest of $D_T$ in (1). This is useful because the old assignments are far from constant on binary cylinders. Write $i$ for an old row, $d_i$ for its binary depth, and $D$ for the last depth kept separately. Continue with the same $T,H,J,U$ as in (1).

Expanding the difference of two upper masses gives
$$
 D_T(x)=d_0+\sum_{i\perp J}\omega_{Ti}X_i(x),\qquad
 \omega_{Ti}=\sum_{T\to T',\ p\in S_i}a_p .
$$
Here $i\perp J$ means $S_i\cap J=\varnothing$, and $p$ is the prime added at the edge. Keep only $d_i\le D$ in the sum and round any $\omega_{Ti}$ down to a nonnegative number $w_{Ti}$. Let $V(x)$ be this reduced sum, and take the upper bound $M=\sum_{i\perp J,\,d_i\le D}2^{d_i}q_iw_{Ti}$, rounded up if needed. This $V$ denotes a sum of assignment densities, distinct from the actual 5-increase in Section 2.

Put $z=b_0-L(x)$. At $M>0$, Section 4 and the following elementary inequality imply
$$
 \begin{aligned}
 h_T(x)&\ge\min(d_0+V(x),z_+)\\
       &=\min(d_0,z_+)+\min(V(x),(z-d_0)_+)\\
       &\ge\min(d_0,z_+)+V(x)\,\theta(x),\qquad
 \theta(x)=\frac{\min(M,(z-d_0)_+)}{M}.
 \end{aligned}\tag{5}
$$
The last step uses $0\le V\le M$. At $M=0$ omit the second term. Thus arranging an additional payment preserves the original scalar.

### 5.1. Two different depths enter the same pair

Let $\beta_r$ be any common lower bound on the mean of $\theta$ on every cell of depth $r$. Section 4 supplies one by using $M$ in place of $d_0$, $b_0-d_0$ in place of $b_0$, and dividing by $M$. For a later nonnegative increment $v$ constant on cells of depth $e$, increase the resolution for that one pair to $r=\max(d_i,e)$. Both $v$ and $X_i$ are now constant on those cells, so
$$
 \int \theta X_i v \ \ge\ \beta_{\max(d_i,e)}\int X_i v .\tag{6}
$$
After this estimate the integral on the right uses only $\min(d_i,e)$ binary digits for the agreement, as in Section 7b of the paper. These two depths have different roles. For example, a row modulo 4 and an increment modulo 8 call for checking the mean at depth three and matching the first two digits. A bound on the mean at depth two need not persist on its two children.

In (6) use $v=v_{J,e}-v_{T,e}/4$, nonnegative by increasing differences. Take
$0\le y_{Tie}\le w_{Ti}\beta_{\max(d_i,e)}$.
Write $B'_{Iie}$ for the previously usable pair coefficient at $I$. For $1\le e\le D$ make the changes
$$
 \begin{aligned}
 K_J&\mapsto K_J-3c_{T,e}/2,&
 B'_{Jie}&\mapsto B'_{Jie}+3y_{Tie}/2,\\
 K_T&\mapsto K_T+3c_{T,e}/8,&
 B'_{Tie}&\mapsto B'_{Tie}-3y_{Tie}/8 .
 \end{aligned}\tag{7}
$$
Here $y_{Tie}=0$ unless $i\perp J$ and $d_i\le D$. Both changes use **one** price on the same two groups of old and later depths. Only the masks differ between the two later groups. The program first bounds $c_{T,e}$ as in Section 4 and then scales the $y_{Tie}$ down at this $T,e$ to ensure (7) of the paper at $J$. It checks nonnegativity at $T$, whose budget can only become easier. The identity in (7) holds for the true increments before replacing either by a full-predecessor price. At $D<e\le16$ keep only the scalar, rechecking the capacity with the old depths through $D$. At larger depths omit the change entirely.

### 5.2. The base is paid separately

For the base $e=0$ with no binary label, choose a lower bound $s_i$ on
$$
 \sum_{T:i\perp J} \tfrac32 w_{Ti}\beta_{d_i}(A_J-A_T/4)
$$
at each shallow old group. Use zero at deeper groups. The saving is at least $\sum_i s_i x_i$, where $x_i=q_i-\ell_i$. Add $\sum_i s_iq_i^-$ to the scalar credit and decrease the coefficient of $\ell_i$ by $s_i$ before choosing the reserves. This second change is important even though the base is constant on binary branches.

The original balance cap and vector before parity adjustment are still valid. To see why the new parity adjustment also works, use (5) only on the positive binary increments. Their integrals in (6) can be restricted to either parity, since $e\ge1$. The base is unchanged in this calculation. All other scalar improvements may be dropped after verifying the new capacities. The excess measure on each parity therefore dominates its payments using (7). The check of the error at a missing old label uses the reduced deficit coefficient, so the earlier error allowance suffices.

### 5.3. Verification

All old support sums precede pooling. The floors for $w_{Ti}$ and the fractions $\beta_r$ use denominator $10^9$ each. The integer in the final pair price uses the denominator $8\cdot10^{18}$, keeping both signs of (7) consistent. The real-cell tests in [mixed_tests.py](proofs/mixed_tests.py) choose an alternative capacity from the actual cells and directly compare the repriced integral with the true cost. They also check (6) at all pairs of tested depths. The old term and the later term are separately nonzero in these tests. [Fifth.lean](lean/Fifth.lean) proves the pointwise splitting, multiplication, repricing and deficit identities together with the local inequalities in the preceding sections.
