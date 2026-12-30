# A price on a joint residue in the two-coordinate comparison

A match here tests **one later column against one old row at two primes at once**. For depths 2 and 1 this is agreement modulo 12. For depths 2 and 2 it is agreement modulo 36. Independent resampling of the two digits can change the answer.

The results below are additional inequalities for the proof in [MIXED.md](MIXED.md). Section 5 gives the version compatible with [FIFTH.md](FIFTH.md). The final bound uses the overwrite argument of Sections 1–2 with only first-power odd anchors, as in [TRIADIC.md](TRIADIC.md). The full two-label savings below remain separate. [PRODUCT.md](PRODUCT.md) gives a different comparison starting from a different baseline.

## 1. One first assignment on a product

Use the assumptions of Sections 2–7 of *Residue contrasts in distinct covering systems*. Let $P=\{2,3\}\cup A$, with the primes of $A$ above 3. Write $O=\{3\}\cup A$ and $W_J=Q_{O\setminus J}$. Use the same scaling $\lambda=Q_O/s_O$, with $s_I$ the probability of avoiding the old rows supported on $I$. Put
$$
   \theta=\lambda s_A/Q_A,\qquad 0<\theta\le1 .
$$
All masses below are scaled by $\lambda$ unless specified. At points avoiding the old $A$-only rows, assign first to the old odd rows involving 3, in increasing ternary depth, then to the usual old even rows, in the order of the mixed proof. The even assignments are unchanged. Complete the list of old rows by assigning zero to absent moduli.

Use $d_i,f_i$ for the two depths, $C_i$ for the binary cylinder, $\beta_i$ for the ternary label and $S_i\subseteq O$ for the odd support. Set $x_i$ equal to the scaled mass assigned, $q_i=W_{S_i}/m_i$ and
$$
       X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x).
$$
At $d_i=0$ this is constant. It is the true conditional mass given the binary coordinate $x$, by the assignment order. In particular $x_i\le q_i$. For the odd assignments alone,
$$
  \sum_{d_i=0}(q_i-x_i)
     = Q_A-Q_O-\lambda(s_A-s_O)=(1-\theta)Q_A.        \tag{1}
$$
The first difference uses the recurrence at 3. In sums over assignments we exclude the $A$-only rows.

## 2. An upper bound on each ternary cell

For $T\subseteq A$ put $H=T\cup\{3\}$. Let $\bar w_T(x,b)$ be the conditional mass avoiding all old rows disjoint from $T$, given $x$ and $y\equiv b\bmod 3^f$, with $f\ge1$. Here $y$ is the real ternary coordinate. Write $i\perp T$ if $S_i\cap T=\varnothing$. Then
$$
 \boxed{\quad
  \bar w_T(x,b)+
  \sum_{\substack{i\perp T,\ f_i>0\\ \beta_i\equiv b\bmod 3^{\min(f_i,f)}}}X_i(x)
  \ \le\ \theta W_H-\sum_{j\perp H,\ d_j>0}X_j(x).
  \quad}                                                   \tag{2}
$$
There is no assertion of uniformity of an even assignment on its ternary cylinder.

**Proof.** Keep $x$ fixed. Let $B$ be avoidance of the old rows supported in $A\setminus T$. It is independent of $y$ and has scaled mass $\lambda s_{A\setminus T}\le\theta W_H$. Replace only the first $f$ digits of $y$ by $b$, leaving every higher digit and every other coordinate in place. This preserves $B$ and sends the uniform input to the required conditional distribution. Every assignment in either sum in (2) lies in $B$ before the change. Every one is still hit by its assigned row after the change, since that row either avoids 3 or agrees through the lesser ternary depth. The original assignments are disjoint and all lie in the preimage of the nonsurvivors inside $B$. This proves (2). See [PROJECTION.md](PROJECTION.md) for the version on a whole divisor lattice.

The earlier, more restrictive selection $f_i\ge f$ could also be proved by keeping just assignments supported in the specified ternary cell. The substitution above works even when the old ternary label is shorter. It justifies coefficient one on $X_i$ regardless of either length.

## 3. Keep the extra term on the actual increment

Split $v_T(x,y)$ of [MIXED.md, Section 2](MIXED.md) into the increments $v_{T,f}(x,y)$ from adding the ternary columns of exact depth $f$ after all smaller depths. Each is constant on that ternary cell at fixed $x$. It satisfies the support inequality for $L=L_A$ on the cell. Indeed adding a positive power of a larger prime increases both the preceding input and the added vector, and multiplies the support probability by $1/(p-1)$.

In the sum with $Lw$ on this increment, average $w$ on the cell before using the positive expansion of [PREFIX.md](PREFIX.md). Substitute (2). With $K_H=(LW)_H$ and $k_{Ti}=1+\sum_{T\to T+p,\ p\in S_i}a_p$ the resulting coefficient is
$$
   (LR^*)_H-D_{T,f}(x,y),\qquad
   D_{T,f}=(1-\theta)K_H+
   \sum_{\substack{i\perp T,\ f_i>0\\
                     \beta_i\equiv y\bmod 3^{\min(f_i,f)}}} k_{Ti} X_i(x).       \tag{3}
$$
Here $R^*$ uses the usual even assignments. Assume $K_H\ge0$ as in the mixed calculation. Raise $(LR^*)_H$ to its nonnegative clipped upper bound $C_H$ and apply ordered insertion to the part with $C_H$ only. This proves that the right side of (4) in the mixed note can be decreased by
$$
                \sum_{T,f}\mathbb E_y D_{T,f}\,v_{T,f}.              \tag{4}
$$
This is a pointwise statement at $x$. Later binary clipping and the original balance constraints are unchanged. In particular no upper price has been substituted in the negative term.

## 4. An explicit price and its marginal laws

Let $N$ be the product of the geometric root powers in $A$. At $N$ form the input $B_N$ from all later columns $dm$ with $d\mid N$, $dm\ge K$, and remaining modulus $m>1$ supported on the later primes in the finite horizon. These columns avoid both 2 and 3. Write $\Phi$ for the continuation, with $\Phi(0)=0$. In a common order of remaining moduli, averaging permutations within each bundle, give each such column its insertion price $\rho_{d,m}(N)$. The prices are nonnegative and total $\Phi(B_N)$.

Mark the copies $2^e3^fdm$ for $e\ge0$, $f\ge1$. Each is allowed and has its own two labels, fixed once for all roots. In a completed list assign any fixed labels to the missing columns. For given $x,y$, on activating a marked copy its increment is at least $\rho_{d,m}(N)$. Indeed the whole vector $B_N$ is already present before the ternary step $f$. This gives a lower bound for **all** active marked copies in that step, since their preceding inputs can only increase. Extra columns, including those with $dm<K$, can be dropped from this lower bound.

Define $b_T=\mathbb E[\mathbf1_{\mathrm{supp}\,N=T}\Phi(B_N)]=3A_T/2$, where $A_T$ in the paper includes a miss at 3. Define the measure $b_T\nu_{T,e,f}$ by averaging the same prices on the two labels of the marked copies with the same support restriction. Use any probability law at zero mass. Denote by $E_i(e,f)$ agreement with row $i$ through $\min(e,d_i)$ binary digits and $\min(f,f_i)$ ternary digits. Integration of (4) gives the following **additional** term on the right of $G_*\ge\sum c_i\ell_i+\mathcal E_*$:
$$
 \boxed{\displaystyle
 \sum_{T\subseteq A}\ \sum_{e\ge0,\ f\ge1}
  \frac{b_T}{2^e3^f}\left[(1-\theta)K_H+
    \sum_{\substack{i\perp T\\ f_i>0}}
      k_{Ti}x_i\,2^{\min(e,d_i)}\nu_{T,e,f}\big(E_i(e,f)\big)\right].} \tag{5}
$$
The factor $2^{\min(e,d_i)}$ is the relative binary intersection. The ternary cell has measure $3^{-f}$, already outside the bracket. In the complete limit the sum of $2^{-e}3^{-f}$ over these depths is one. One may keep any finite selection of the nonnegative terms. To justify the infinite statement first truncate the base and the marked depths, completing every copy used. Pass to the limit with the first-moment bound of the paper. At a fixed finite root the base prices agree with those from a sufficiently large truncation.

**Links to the one-coordinate laws.** Also define $\nu_{T,e,0}$ on the corresponding copies without a factor of 3. Write superscripts 2 and 3 on a law for its two projections. Let $\mu^2_{J,e}$ be the full unweighted binary price measure of the paper at exact depth $e\ge1$, including support probability and $2^{-e}$. Let $\mu^3_{T,f}$ be its ternary analogue with all of $A$ and the binary powers nested, summing over binary supports. Then as measures
$$
 \begin{aligned}
 \mu^2_{T,e}&\ge 2^{-e}b_T\,\tfrac23\nu^2_{T,e,0},\\
 \mu^2_{H,e}&\ge 2^{-e}b_T\left(\tfrac13\nu^2_{T,e,0}
                   +\sum_{f\ge1}3^{-f}\nu^2_{T,e,f}\right),\\
 \mu^3_{T,f}&\ge 3^{-f}b_T\sum_{e\ge0}2^{-e}\nu^3_{T,e,f}.
 \end{aligned}                                                        \tag{6}
$$
The first two use a miss and a hit at 3. Conditional on any contributing root the whole base precedes these insertions. The factors $3^{-f},2^{-e}$ in the sums are unconditional divisibility probabilities. This works with any tie order for the marginal insertion. Further, for $p\in A\setminus T$,
$$
    b_{T+p}\nu_{T+p,e,f}\ \ge\ b_T\nu_{T,e,f}/(p-1).                 \tag{7}
$$
Couple by adjoining a positive $p$-power. A surviving base column has nondecreasing average price because both preceding bundles and its own bundle can only grow. The copied labels are identical. These are joint-law links to which [ORACLE.md](ORACLE.md) applies.

## 5. Which terms survive the comparison at 5

There is a simultaneous version. In (3) of [FIFTH.md](FIFTH.md) keep the term $(Ls)_T f_0(y)$ separate. It contains no later column with a factor 5. On its ternary increment apply (2) and (3) here, now using $L'=L_{A\setminus\{5\}}$ and $T\subseteq A\setminus\{5\}$. Neither the term with $V$ in that proof nor the rearrangement loss $S$ is spent. The coefficient $(L'R^*)_H$ may still be increased to $4C_H/5+R_{H+5}^*/5$ as there. Leave the extra negative term on the actual ternary increment of $f_0$.

Consequently (5) may be used **together** with the transfer at 5 after making all of the following changes:
* Retain only $T$ missing 5.
* Use $k'_{Ti}$ and $K'_H=(L'W)_H$ from the shorter tree. The identity $K'_H=4K_H/5+W_{H+5}/5$ gives nonnegativity.
* Use $5b_T/4$ in place of $b_T$ for this payment. The factor removes the probability of a miss at 5 in the old notation. Keep the original $b_T$ in (6) and (7).

The normalization follows since $f_0$ and its marked base are independent of the root power at 5. Old assignments in (2) can still involve 5. In the presence of the seventh-prime payment of [SEVEN.md](SEVEN.md), restrict this simultaneous rule further to supports $T$ also missing 7. To see this, express the debit (2) as a reduction of the remaining ternary survival difference. On the tree above 5 the differences at supports with minimum 7 are used for Section 5 of that note. Keep those supports at their original values in the substitution. In the other support coordinates (2) is still available. The transpose at the retained coordinates is nonnegative. When re-expanding the reduction, the terms for a removed child of minimum 7 have negative sign, so omitting those terms only increases the reduction at the retained parent. No unrestricted addition of the separate prime payments is used.

## 6. Small exact separation

Use the allowed set with old row $0\bmod 12$ and later moduli 13 and 156. At 13 use the linear cost $u_{13}/13$. A label on 156 determines a tag modulo 12. The mixed comparison gives $1/13$ for all three tags below. Here $\theta=1$, $x_i=1/12$, $b_\varnothing=1/13$ and the copy has $(e,f)=(2,1)$.

| tag | match mod 4 | match mod 3 | actual | extra (5) |
|---:|:---:|:---:|---:|---:|
| 0 | yes | yes | $11/156$ | $1/468$ |
| 4 | yes | no | $1/13$ | $0$ |
| 6 | no | yes | $1/13$ | $0$ |

This is a local comparison with a finite list closed under the one marked copy in use. It is not a covering. A test of either residue alone cannot justify charging the displayed positive amount on a match.

[The exact test](proofs/joint_labels.py) computes the actual CRT survivors and both sides independently on small boxes. It includes later hits by older rows outside the selected assignment, two different remaining moduli, a nonlinear continuation, and checks of the measure inequalities. [Joint.lean](lean/Joint.lean) checks local inequalities over rational masses. These checks are separate from the mathematical argument and the numerical certificate.


## 7. A larger family of marked columns

Here is a strengthening of (5) for the two-coordinate comparison in Sections 1–4. The prices below are additional to those equations only in the amount explicitly indicated. We make no simultaneous use of this strengthening with the reserve of Section 5.

Take the common coefficient $\alpha_H$ on deep rows in the nonnegative clipping test of [MIXED.md, Section 3](MIXED.md), before any later binary averaging. On the old even rows meeting 3 use $\alpha_i=\alpha_H$, and on the old odd rows use $\alpha_i=0$. For fixed $x,y,T,f$ let $D^+$ be the sum in (3) with $k_{Ti}$ replaced by $\alpha_i$, without the $(1-\theta)$ term. Then $0\le D^+\le D_{T,f}$ and
$$
                         C_H-D^+\ge0 .
$$
Indeed the new rows are disjoint from the ones in the clipping test, and their masses together with those in that test sum to at most $W_\varnothing$ at every $x$. Give all the new rows the deep coefficient, regardless of depth. The same shallow allowance and the same inequality for $\alpha_H$ suffice.

Substitute the upper ordered price at 3 on the coefficient $C_H-D^+$. Leave $D_{T,f}-D^+$ on the real increment. The new term with $D^+$ now multiplies the ordered price. At ternary depth $f$ put every active column without a factor 2 first. Their prices at a root $N$ dominate the ordinary odd prices for adding the columns $3^fdm\ge K$ with $d\mid N$ after all smaller ternary depths, using the same common bundle order. For columns at binary depth $e>0$ with the same $f,d,m$, the preceding vector now contains this entire odd bundle. Thus **each** activated copy has at least the corresponding odd price, even if $dm<K$.

Write $P_{T,f}$ for the average total odd price at this step including the probability of $T$, with $\eta_{T,e,f}$ the joint probability law on labels of the copies, weighted by those prices. Thus
$$
   P_{T,f}=\mathbb E[\mathbf1_{\mathrm{supp}\,N=T}
                   (F(3^f N)-F(3^{f-1}N))],\qquad
   \sum_{f\ge1}3^{-f}P_{T,f}=A_H-A_T/2 .
$$
Here $F$ is the complete-root cost in Section 3 of the main paper. For these terms do not multiply the total by $b_T$. The precise increase to the right side of (5) is
$$
   \sum_{T,e,f}\ \sum_{\substack{i\perp T\\ f_i>0}}
      \frac{\alpha_i x_i 2^{\min(e,d_i)}}{2^e3^f}
      \left(P_{T,f}\eta_{T,e,f}(E_i(e,f))
                         -b_T\nu_{T,e,f}(E_i(e,f))\right).
$$
It is nonnegative termwise. Every original copy remains, with the same labels and at least its original price since $B_N$ precedes this step. The larger measures also have (7) and satisfy
$$
 \mu^2_{H,e}\ge 2^{-e}\sum_{f\ge1}3^{-f}P_{T,f}\eta^2_{T,e,f},
 \qquad
 \mu^3_{T,f}\ge 3^{-f}P_{T,f}\sum_{e\ge0}2^{-e}\eta^3_{T,e,f}.
$$
Use $e\ge1$ on the first inequality and the stated odd-first order on the second. These follow by the same inclusion of preceding inputs. The tests use actual ordered prices with the binary coordinate fixed and independently recompute the stronger lower price. The 72 models include 52 with a positive contribution from a longer later ternary label and 65 with a strict increase from the odd price.
