# A third odd prime without dropping the first two

This note proves the option `--transport seven`. It uses the full comparison of [FIFTH.md](FIFTH.md), including the prices that depend on the old assignments. Its additional payment at 7 changes no matrix entry. The key is to keep the loss of each rearrangement separate from the cost of replacing a conditional survival probability by an upper bound.

We fix the actual binary point $x$ until Section 7. Use $R_I=R_I^*(x)$ of [MIXED.md](MIXED.md). The coordinates at 3 and 5 are $y,z$. A superscript $+p$ on a support below means adjoining $p$. Use the same complete finite-horizon cost and the same first assignments throughout. All inequalities hold at finite truncations that include the old rows under discussion and then in the limit by the first-moment bounds of the paper.

## 1. What is still available after each prime

For an odd initial prime $q$, write $L_{>q}$ for the support operator on the primes strictly above $q$, with coefficients $a_p^{>q}$ as in [PREFIX.md](PREFIX.md). Let $T$ be a subset of these larger primes and $J=T\cup\{q\}$. Use the following quantities, suppressing the smaller real coordinates.
* $w_T$ is scaled survival after deleting $T$, conditioned on all real coordinates through $q$, including $x$.
* $f_T$ is the cost with the larger primes nested, including the probability of support $T$ on those primes. It still uses the real coordinates through $q$.
* $b$ denotes $f_T$ with the $q$-columns deleted. Write $v=f_T-b$, $V=\mathbb E_q v$ and $Y=\mathbb E_{\mathrm{nested}\ q} f_T-b$. Then $0\le V\le Y$.
* $s_T=\mathbb E_q w_T$ and $d_T$ is scaled survival after deleting $J$, conditioned only on the remaining smaller coordinates. Thus $w_T\le d_T$.

For $L=L_{>q}$ define its transpose on a vector of increments by
$$
   (L^\top v)_T=\left(1+\sum_{T\to T+p}a_p^{>q}\right)v_T
     -\mathbf1_{T\ne\varnothing}a_{\min T}^{>q}v_{T-\min T}.
$$
This is nonnegative on each actual increment by the positive expansion. Here $v_T$ is $v$ at support $T$. Let $D=1-L$ denote the difference operator, so $(Dd)_T=\sum_{T\to T+p} a_p^{>q}(d_{T+p}-d_T)\ge0$.

**Exact decomposition.** Consider the upper expression $\sum_T(Lw)_T f_T$ averaged in $q$, before any replacement of $w$. The ordinary next expression, using $L_{\ge q}$ and $q$ nested, is larger by exactly
$$
 \sum_T\left[
   \mathbb E_q (d_T-w_T)(L^\top v)_T
     +d_T(Y-V)+(Dd)_T V
       \right].                                                   \tag{1}
$$
Each term is nonnegative. To check the identity the part with $b$ retains $(Ls)_T$. The two support costs at $T,J$ after nesting are $(q-1)b/q$ and $b/q+Y$. Their new survival coefficients are $q(Ls)_T/(q-1)-d_T/(q-1)$ and $d_T$. Thus the increase on the $q$-columns is $d_TY$ in place of $\mathbb E_q (Lw)_T v_T$, summed over supports. Insert $(Ld)_T V$ between them.

The first term of (1) results from increasing the survival on a real increment. We will use it at $q=5$ with a nonempty support of minimum 7. The other two terms at 5 have already been used in the proof at 5. At $q=3$ we stop before the ordinary next expression and use the mixed proof. There the three available nonnegative differences are
$$
 \begin{aligned}
 &(R_T-s_T)(L_{>3}^\top b)_T,\\
 &\mathbb E_y (R_{T+3}-w_T)(L_{>3}^\top v)_T,\\
 &C_{T+3}(Y-V).
 \end{aligned}                                                    \tag{2}
$$
These follow by raising the two survival arrays and then using the nonnegative clipped coefficient. Any additional loss from clipping or downward rounding can be ignored. The descending argument starts with the true conditional integral, or an upper bound for it by the later comparison. Thus the listed differences at successive stages can be used simultaneously.

## 2. How a larger increment appears in a smaller step

Fix $q>3$, $T$ and $J=T+q$ as above. A subscript $0$ on $V,Y$ now means deletion of all odd axes below $q$. A subscript $r<q$ will mean allowing the actual odd coordinates through $r$ and deleting those strictly between $r$ and $q$. Define $E_r=Y_r-V_r$. Put $G_r=Y_r-Y_{r^-}$, where $r^-$ denotes the preceding odd prime, with $3^-=0$. We have
$$
 0\le E_r\le G_r+E_{r^-},\qquad G_r\ge0.
$$
Indeed the real and nested increases are each nondecreasing on allowing extra columns.

At the smaller step $r$, evaluate its transpose in (1) or (2) at the support $J$, of minimum $q$. It gives **exactly $G_r$** for the $r$-increment, while the corresponding base at 3 gives $Y_0$. In fact the transpose is the difference of the costs at $J$ and $T$ divided respectively by $1$ and $q-1$, multiplied by $(q-1)a_q^{>r}$. The difference before multiplication is the $q$-gain times $\prod_{r<p<q}(1-1/p)$, from missing the intervening axes. The factors cancel. This also proves that the base and increment differences (2) used for $q=5$ cannot be the ones used for $q=7$. Their support minima differ.

Let $\bar d_T$ average $d_T$ over all smaller odd coordinates. The last term of (1) integrated over those coordinates pays at least $(D\bar d)_T V_0$, by $V\ge V_0$. The base line in (2) at $J$ pays $(R_J-\bar d_T)Y_0$. Together, **after summing over $T$**, these pay at least
$$
       \sum_T\left[(DR)_J V_0+(R_J-\bar d_T)E_0\right].              \tag{3}
$$
Here $D$ acts on the array indexed by $J=T+q$, adjoining primes above $q$. The difference is $\sum_T (L(R-\bar d))_J V_0\ge0$ by the positive expansion for the actual increment $V_0$. This step does not assert an individual inequality at each support.

We also need an unweighted fact. Let $S_r$ be the rearrangement loss at $r$ in the cost with $q$ nested, including the probability of $T$ above $q$ and with the intervening primes deleted. Write $H_r$ for the real $q$ error $E_r$. Then
$$
                   S_r+\mathbb E_r H_r\ \ge\ (1-1/r)H_{r^-}.       \tag{4}
$$
The left side is the total loss from arranging $q$ and then $r$. Arrange $r$ first instead. The same fully nested value results, and a miss on $r$ gives the indicated loss at $q$. This use of the opposite order is entirely unweighted.

## 3. Reserve a common amount at 5 and 3

Use $S\subseteq\{p>5\}$ in this section. Put
$$
 B_S=R_{S+3+5},\quad R=R_{S+5},\quad
 C=C_{S+3},\quad c=\min(B_S,C),\quad D_S=(D_{>5} R)_{S+5}.
$$
The available headroom in [FIFTH.md](FIFTH.md) is bounded below by
$$
                 e_S=\tfrac23 c-(B_S-R).
$$
Let $a\ge0$ be an amount to reserve on the **unweighted** rearrangement at 5 and on the subsequent unweighted rearrangement at 3. We may keep an amount $h_S Y_0$ at 5 and those two reserves if
$$
       h_S\le D_S,\qquad h_S+2a/3\le e_S,\qquad h_S,a\ge0.          \tag{5}
$$
Where $a=0$, the original fifth-prime rule with $(e_S)_+$ remains available, even if $e_S<0$.

Here and below the unweighted rearrangement at 3 after nesting 5 is the sum on the two 5 supports, with their probabilities included. Its coefficient is at least $c$ by (2) since $C_{S+3+5}=B_S$. For a direct proof of (5), take the expression in [FIFTH.md, Section 3](FIFTH.md) before choosing $\delta$. Keep $a$ times the unweighted ternary loss aside, apply (4) with multiplier $c-a$, and also keep $a(Y-V)$ aside at 5. The total multiplier of $Y-V$ in the subtraction is now $c$. The same chord bound $\mathbb E(l-c)_+\le(1-c/B_S)R$ gives the remaining lower bound
$$
   D_SY_0+\left[c(R/B_S-1/3)-2a/3-D_S\right] E_0.
$$
Use $0\le E_0\le Y_0$ and $c(R/B_S-1/3)\ge e_S$. Condition (5) implies $a\le c$. At $B_S=0$ the positive reserve case does not arise.

More explicitly, the implementation at 5 uses $d_S$ for the constant part of $D_S$ and a reduced assignment term bounded above by $M_S$. Let $b_S-L_S(x)\le e_S$ be the affine estimate from Section 4 of the fifth note. Its actual retained coefficient, before binary averaging, is at most each of $D_S$, $d_S+M_S$ and $(b_S-L_S(x))_+$. Thus in a pair of supports $T,J=T+7$ we may choose the **same**
$$
       a=\tfrac32\left(\min_{S\in\{T,J\}}
                    (b_S-L_S(x)-d_S-M_S)\right)_+.                \tag{6}
$$
This changes none of the retained fifth-prime prices. In particular $d_J=M_J=0$ because $J$ has minimum 7. Each support occurs in just one such pair.

## 4. Move the error at 7 through 5

Take $q=7$, $T\subseteq\{p>7\}$ and $J=T+7$. Define
$$
 \begin{aligned}
 d(y,z)&=\lambda\Pr(R_{P\setminus J}\mid x,y,z),&
 r(y)&=\mathbb E_z d(y,z),\\
 D(y)&=\lambda\Pr(R_{P\setminus (J+5)}\mid x,y),&
 B&=R_{J+3+5},\quad H=R_{J+3}.
 \end{aligned}
$$
Here $R_{P\setminus J}$ inside a probability denotes actual avoidance. The undecorated $R_J$ outside a probability is the upper mass. We have
$$
     d\le D\le B,\qquad r\le H\le B,\qquad \bar d=\mathbb E_y r\le R_J.
$$
For $B=0$ use zero additional payment. Otherwise put $c_0=a/B\in[0,1]$ and $\delta(y)=\min(a,D(y))$.

At fixed $y$, (1) at 7 supplies $\mathbb E_z dE_5$. The first term of (1) at 5 on support $J$ supplies $\mathbb E_z (D-d)G_5$ by Section 2. The two reserves at 5, summed over $T,J$, give $aS_5$ since the two 7 supports make up the nested cost. Use
$$
 dE_5+(D-d)G_5\ge\delta E_5-(\delta-d)_+ E_3
$$
by $E_5\le G_5+E_3$ and $\delta\le D$. When $D>0$ the chord gives $\mathbb E_z(\delta-d)_+\le\delta(1-r/D)$. Applying (4) at 5 proves that we have paid at least $h(y)E_3(y)$, where
$$
               h(y)=c_0(r(y)-B/5)_+ .                             \tag{7}
$$
Indeed $\delta(r/D-1/5)\ge c_0(r-B/5)$ when $r\ge B/5$, since $\delta/D\ge a/B$ and $D\le B$. Use nonnegativity otherwise. This includes $D=0$.

## 5. Move the remaining error through 3

The second term of (2) on support $J$ pays $\mathbb E_y (H-r)G_3$. In the ternary reserves for $T,J$ keep the losses on the 5-miss alone. These supply $4a S_3/5$ by removing that miss probability. Set $b=c_0(H-B/5)_+\le4a/5$. We have $0\le b-h\le c_0(H-r)\le H-r$. Therefore
$$
 h E_3+(H-r)G_3\ \ge\ b E_3-(b-h)E_0 .
$$
Using (4) now at 3 gives at least
$$
    (2b/3-c_0(H-\bar d))E_0
       \ \ge\ c_0(\bar d-H/3-2B/15)E_0 .
$$
Add the second term in (3). Since $c_0\le1$ and $\bar d\le R_J$, this pays at least $c_0(R_J-H/3-2B/15)E_0$. Use zero instead if this is negative, by omitting the two error estimates at this pair while retaining the nonnegative second term of (3). The first term of (3) pays $(D_{>7}R)_J V_0$. We have proved the following additional deduction from the mixed upper bound **simultaneously with the fifth-prime prices**:
$$
 \boxed{\displaystyle
 \sum_{T\subseteq\{p>7\}} h_{7,T}(x)\,
       \frac{15}{8}\left(F_{T+7}(x)-\frac{F_T(x)}6\right),\qquad
 h_{7,T}=\min\!\left((D_{>7}R)_J,\frac{a}{B}
       (R_J-H/3-2B/15)_+\right).}                                 \tag{8}
$$
The minimum uses $Y_0=V_0+E_0$. Its normalization removes the joint miss probability $8/15$ of 3 and 5. A zero $B$ gives zero. No binary labels have yet been rearranged.

Each term of (1) or (2) has a unique use. The differences at 3 meeting a support of minimum 5 fund the calculation at 5. Those of minimum 7 fund (3) and Section 5 here. At 5 only the first term of (1) at a support of minimum 7 enters Section 4. The remaining terms of (1) at 5 are the sources of (5). The reserves from (5) are each split across a single pair. This proof grants no additional use of these same differences for another payment.


## 6. A squared lower profile from the old masses

Write $d=(D_{>7}W)_J$, $s_S=b_S-d_S-M_S$ and $Z=W_J-W_{J+3}/3-2W_{J+3+5}/15$. We may ignore nonpositive $s_T,s_J,Z$ and zero $d$. A nonzero $d$ requires a miss at 11 in $T$. The program omits all supports meeting 11. The expression in the last positive part of (8) is $Z-L_Z(x)$, where on $i\perp J$ the coefficient of $X_i$ in $L_Z$ is
$$
           1-\tfrac13\mathbf1_{3\notin S_i}
                -\tfrac{2}{15}\mathbf1_{S_i\cap\{3,5\}=\varnothing}.
$$
Outside that set the coefficient is zero. Form a common load $L_*(x)$ by taking the coefficientwise maximum of $L_T/s_T$, $L_J/s_J$ and $L_Z/Z$. This uses the coefficients of the actual old assignment densities and rounds the maxima up at scale $10^9$. Consequently (6), (8), $B\le W_{J+3+5}$ and $(D_{>7}R)_J\ge d$ give
$$
 h_{7,T}(x)\ \ge\ \min\{d,g(1-L_*(x))_+^2\},
 \qquad g=\frac{3\min(s_T,s_J)Z}{2W_{J+3+5}}.                     \tag{9}
$$
If $B=0$ then $Z-L_Z=0$ and the lower bound vanishes.

For each binary depth $l$ bound the total mean load by $v_l$ using upper allowances. On a cell of depth $e$ the load through $r\ge e$ is at most $H_r=\sum_{l\le r}2^l v_l$ and the mean of the rest is at most $2^e\sum_{l>r}v_l$. Try all such $r$ through at least 16, with the entire deeper tail in the latter sum. Put $u=1-H_r$. If $u>0$ and $u^2\ge d/g$, the fractional loss in (9) satisfies
$$
 1-\min(1,g(1-L_*)_+^2/d)
 \ \le\ \frac{2(L_*-H_r)_+}{u+\sqrt{u^2-d/g}} .                   \tag{10}
$$
For $L_*\le H_r$ this follows from $u^2\ge d/g$. On $H_r<L_*<1$ set $v=1-L_*$ and $a=u-\sqrt{u^2-d/g}$. After multiplying by $d/g=a(2u-a)$ the assertion reduces to $(v-a)^2\ge0$. For $L_*\ge1$ the right side is at least one. Use the smallest of one and these bounds after taking the conditional mean. The function `loss_factor` rounds the square root down by integer square root in units of $(2^{60}10^9)^{-1}$. It returns a lower fraction of the payment, with zero allowed if there is no admissible $r$.

## 7. Combining the new payment with the same graph

The base and every actual binary increment of $F_J-F_T/6$ are nonnegative by increasing differences. They are constant on binary cells of their respective depths. Use (9)–(10) for the base and each depth through 16. In (7) of the main paper, recheck the sign at $J$ on the full mask after lowering $K_J$ by $15/8$ times the retained mean at that depth. Decrease that retained mean if necessary. The support $J$ has no fifth-prime price, since it contains 7 and omits 5. At $T$ the coefficient only rises. Thus ordered insertion at 2 remains valid, with unchanged pair prices, including the fifth-prime adjustments. Each resulting difference of integrated prices has a lower bound from the lower endpoint at $J$ minus $1/6$ of the upper endpoint at $T$, or zero if that difference is negative.

The unaltered mixed inequality is still available for the balance constraints. The new payment is used once, in the integrated comparison. The code in [seven.py](proofs/seven.py) requires the fifth-prime price object before evaluating (6). The support counts and old allowances are recomputed before pooling.

The tests in [seven_tests.py](proofs/seven_tests.py) check the individual sources of (1)–(4), their allocation, (8) and the profile estimate on small finite products. [Seven.lean](lean/Seven.lean) proves local scalar inequalities. The passage from covers to the comparison and the support identities remain mathematical arguments.
