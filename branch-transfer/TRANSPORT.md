# Carrying the loss at an odd miss to the binary comparison

This is an additional deduction in the main comparison. The point of keeping the actual binary label through the old-axis rearrangement is that the same label also occurs in larger odd histories. Its price there can pay an error made at a smaller history. A tree on the supports makes the cancellation possible without paying twice.

The notation of [PRACTICE.md](PRACTICE.md) and the first-hit argument of the paper apply. Equations (4) through (8) from the earlier one-coordinate calculation are restated there. All identities below are first for finite comparisons. The completed version follows by truncating column exponents, using one common order of insertion, and taking limits. The price vectors on any fixed finite set of digits are bounded by the linear first-moment estimate of Section 13. All activation sums are nonnegative before regrouping. Equivalently one may apply the inequalities at a finite truncation and pass to a convergent subsequence of the finitely many grouped masses.

## 1. Keep the unexposed digit

Let $P=\{2\}\cup O$. Write $x$ for the actual binary point, with its uniform probability measure $dx$. All masses below are densities in this measure. For $T\subseteq O$ put

$$
 s_T(x)=\lambda\Pr(R_{P\setminus T}\mid x),\quad
 W_T=Q_{O\setminus T},\quad z_T=W_T-s_T.
$$

Here the subscript of $s_T(x)$ denotes **deleted** axes. Let $x_i$ be the first-hit mass of an old even row, with odd support $S_i$, binary depth $d_i$, and cylinder $C_i$. Define

$$
 X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x),\qquad
 X_T=\sum_{S_i\cap T=\varnothing}X_i,\qquad e_T=z_T-X_T.
$$

We have $0\le X_T\le z_T\le W_T$. Indeed the indicated first hits are disjoint, avoid every odd old row, and hit a row still present after deleting $T$. Apply the ratio inequality to $R_{O\setminus T}$. In particular $e_T\ge0$. If $T\subseteq U$, then $s_U\ge s_T$, $X_U\le X_T$ and $W_U\ge W_T$.

For the later comparison let $N$ be the geometric odd root. At this root write $F(N,x)$ for the real binary cost before nesting at 2, and $F(N)$ for its base excluding the even later columns. Use

$$
 V_T(x)=\mathbb E[\mathbf1_{\operatorname{supp}N=T}(F(N,x)-F(N))].
$$

Insert the binary columns in increasing depth, with all predecessors included when pricing a column. Let $Y_T(x)$ be the resulting upper density, **without** multiplication by $W_T$. Thus $0\le V_T\le Y_T$. Its integral is the sum $p_T$ of the full unweighted later prices over all binary depths in Section 8. In the paper's notation $Y=\sum W_T Y_T\,dx$. The basic old-later charge is $\mathcal E=\int\sum X_TY_T\,dx$.

One needs the **pointwise** link
$$
             Y_{T\cup\{p\}}(x)\ge Y_T(x)/(p-1),\qquad p\notin T.\tag{1}
$$
For clarity, fix an order of the remaining moduli within each binary depth. Give the compatible columns in a bundle the same average price by averaging permutations of that bundle. Adjoining a factor $p^j$ to the odd root increases the preceding counts and the bundle size. Increments are increasing in the preceding counts, and their mean over a longer bundle is no smaller. Every already compatible column still has its original binary label. Average over $j>0$ and use the ratio $1/(p-1)$ of the support probabilities. This proves (1) separately at each depth, before thinning. The full densities are used for transport. The later quadratic calculation may thin them afterward.

## 2. The signed coefficient

For nonempty $U\subseteq O$ take $T=U\setminus\{\min U\}$ as its unique parent. Write $T\to U$ and $p=\min U$. Thus $U=T\cup\{p\}$, $p<\min T$, with the empty minimum understood as infinity. Put

$$
 a_p=\frac{1}{p\prod_{r\in O,\ r\le p}(1-1/r)}\ge\frac1{p-1},
 \qquad
 L_T=s_T-\sum_{T\to U}a_p(s_U-s_T).
$$

The conditional upper bound for the initial rearrangement, through the last odd coordinate, is
$$
                  Z(x)+\sum_T L_T(x)V_T(x).\tag{2}
$$
Here $Z(x)$ is the density in equation (4) of the practice note. In particular the signed coefficient is used on the increment, leaving the full base calculation intact.

To check (2), process the odd primes in descending order. At a coordinate $p$, conditional on the remaining smaller coordinates, write $s$ for survival in the current set of rows and $s'$ for survival after deleting $p$. A geometric hit can be charged against $s'$, and a zero depth against $s$. Equation (2) of the paper gives this weighted geometric sum **minus** $(s'-s)F_0/p$. Here $F_0$ is the cost without columns involving $p$. Lower it by deleting the dependence on smaller odd axes, that is, by deleting all columns involving any of them. Keep the binary columns on their actual labels. This lowering is valid by monotonicity and $s'\ge s$. The resulting function is independent of the remaining smaller odd coordinates. Integrate $s'-s$ on those coordinates, and record the negative term on the event of zero depths through $p$ by dividing by its probability. This gives the coefficient $a_p$ and exactly the support $T$ of larger hits. Expanding the base part into the nonnegative coefficients of equation (4) gives $Z$.

The sign of $L_T$ has no prescribed direction. Since $0\le V_T\le Y_T$, the upper price is at most $Z+\sum (L_T)_+Y_T$. Relative to the ordinary binary upper price the total available deduction is therefore

$$
 \mathcal R=\int\sum_T r_TY_T\,dx,\qquad
 r_T=W_T-(L_T)_+
 =\min\left(W_T,z_T+\sum_{T\to U}a_p(s_U-s_T)\right).\tag{3}
$$

In particular $r_T\ge z_T\ge X_T$. The coverage argument and (5) in the paper give $G\ge c_* h+\mathcal R$. These formulas are valid also on subsets of the binary coordinate. The balance bounds obtained using only $\mathcal E$ remain available. Replacing $L_T$ by a negative coefficient on $Y_T$ without the positive part would be unjustified.

## 3. A scalar deduction with unchanged pair prices

Set $\omega_{TU}=W_U-W_T$, $d_T=\sum_{T\to U}\omega_{TU}/(p-1)$, and choose $\beta\ge0$. Put $f_T=\min(d_T,\beta W_T)$. For each edge,
$$
 s_U-s_T=\omega_{TU}+z_T-z_U\ge \omega_{TU}-e_U.
$$
Use the nonnegativity of $s_U-s_T$ to decrease $a_p$ to $1/(p-1)$. The two alternatives in (3) both bound
$$
             z_T+f_T-\beta z_T-\sum_{T\to U}e_U/(p-1)\tag{4}
$$
from above when $0\le\beta\le1$. For the first alternative use $f_T\le\beta W_T$. For the second use $f_T\le d_T$.

Multiply (4) by $Y_T$ and sum. The positive terms $e_UY_U$ pay all negative terms $e_UY_T/(p-1)$ by (1), since a nonempty $U$ has exactly one parent. Also $\int\sum z_TY_T\le\mathcal R\le G$. We obtain
$$
 \boxed{G\ge c_*h+\mathcal E +\sum_T f_T p_T-\beta G.}\tag{5}
$$
The last two terms add to the ordinary quadratic deduction. The verifier uses lower bounds on $p_T$ and the upper value of $G$ in the subtraction. It checks $d_T\le W_T$ and optimizes over the exact rational knots $d_T/W_T$ and zero. The derivative between consecutive knots is the sum of $W_T p_T$ over unsaturated terms minus $G$, with the same one-sided inputs. A nonoptimal $\beta$ works too.

## 4. Trading some deep price for shallow price

Here is a second version of (5), used separately. Fix a maximum exact depth $D$. Write $X_T=X_T^{\rm sh}+X_T^{\rm deep}$ for the split at $D$. A uniform bound on the shallow part is
$$
 A_T=\sum_{i:S_i\cap T=\varnothing,\ d_i\le D}2^{d_i}q_i,
 \qquad q_i=Q_{O\setminus S_i}/m_i.
$$
In addition $X_T^{\rm sh}-X_U^{\rm sh}\le A_T-A_U$. Choose $0\le\beta\le\alpha_T\le1$ and $0\le b_{TU}\le\alpha_U/(p-1)$. Require
$$
 \sum_{T\to U} b_{TU}(\omega_{TU}+A_T-A_U)
   \le \beta W_T+(1-\alpha_T)(W_T-A_T).\tag{6}
$$
Let $d'_T=\sum b_{TU}\omega_{TU}$. This time replace (4) by the lower bound
$$
 \begin{aligned}
 r_T\ge {}&d'_T +X_T^{\rm sh}+\alpha_T(X_T^{\rm deep}+e_T)
      +\sum_{T\to U}b_{TU}(X_T^{\rm sh}-X_U^{\rm sh})\\
     &-\beta z_T-\sum_{T\to U} b_{TU}e_U .\tag{7}
 \end{aligned}
$$

For the second member of the minimum in (3), use $a_p\ge b_{TU}$, $s_U\ge s_T$, and
$s_U-s_T\ge\omega_{TU}+X_T^{\rm sh}-X_U^{\rm sh}-e_U$.
For the first member bound the right side of (7) by
$$
 (\alpha_T-\beta) W_T+(1-\alpha_T) A_T+
             \sum b_{TU}(\omega_{TU}+A_T-A_U)\le W_T.
$$
This proves (7), including at points where every survivor has disappeared.

Now $\alpha_U e_U Y_U$ covers the charge at the parent by (1). After integration there is a constant $\sum d'_T p_T-\beta G$. In the pair proof replace the old-later price for $i,T$ by that same price times
$$
 \begin{cases}
 1+\displaystyle\sum_{T\to U,\ p\in S_i}b_{TU} & d_i\le D,\\
 \alpha_T & d_i>D.
 \end{cases}
$$
Only disjoint pairs $S_i\cap T=\varnothing$ occur. Old-old prices and the contrast bound do not change. The verifier [propagate.py](proofs/propagate.py) chooses the coefficients starting at the leaves and moving to the empty set. Every rate bound and (6) are checked by integers and rational arithmetic. A common factor on one parent's outgoing rates can always be decreased to meet (6).

The improvement here is outside the constant budget in [LIMIT.md](LIMIT.md). The extra contribution is purchased with the signed miss term in (2). No additional pair is inferred merely from inspecting a solution of the quadratic relaxation.

## 5. One simultaneous ternary contribution

A second use of insertion at 3 can pay a further constant. This section explains its exact separation from (3). It can be omitted from a replay that uses only the binary transport.

Put $\gamma=Q/s_P$. Then $0<\gamma\le1$ and $\lambda/\gamma=1+h/Q$. In the calculation of this section we use $\gamma$. At the end its nonnegative saving may be multiplied by $\lambda/\gamma$ or simply left unscaled.

Let $T$ be a support of primes above 3, and let $x,y$ denote the real binary and ternary coordinates. Put
$$
 \begin{aligned}
 w_T(x,y)&=\gamma\Pr(R_{P\setminus T}\mid x,y),\\
 d_T(x)&=\gamma\Pr(R_{P\setminus(T\cup\{3\})}\mid x),\qquad
 B_T=Q_{P\setminus(T\cup\{3\})}.
 \end{aligned}
$$
We have $0\le w_T\le d_T$ and $\overline d_T=\int d_T\,dx\le B_T$. Regard the integrals as averages for the uniform digit laws. Write $v_T(x,y)$ for the real increase in later cost when the ternary columns are added, including the probability of this support of the larger nested primes. Write $Y_T^x(y)$ for its ordered-column upper price. Let $Y_T^0(y)$ mean the corresponding upper price with **all binary-dependent columns deleted**. In this subsection the superscript zero always denotes deletion, never the residue zero. Increasing differences and a common order of insertion give
$$
 0\le v_T\le Y_T^x,\qquad
 Y_T^x(y)\ge Y_T^0(y),\qquad
 P_T^3=\int Y_T^0(y)\,dy=b_{T\cup\{3\}},
$$
where the last coefficient is from (4) of the practice note. For $5\notin T$ and $U=T\cup\{5\}$ the same proof as (1) gives $4Y_U^0\ge Y_T^0$ pointwise.

**The two available errors.** Before the binary stage, the insertion at 3 was bounded by the price against $d_T$ for the increment, with the exact base left alone. The amount not used in that inequality is
$$
                  d_T Y_T^x-w_T v_T.\tag{8}
$$
This is an integrated error, written as its nonnegative density. A second error arises at the step for 5. In Section 2 of this note the cost on a miss at 5 was lowered by deleting the remaining ternary-dependent columns. When there are no larger hits at 5 itself this difference is exactly the increase $v_T$ after the larger support has been fixed. Expressing it with the probability of a miss on 5 included in $v_T$ gives the unused density
$$
                   (w_U-w_T)v_T/4.\tag{9}
$$
The factor is $(1/5)/(1-1/5)$. The binary transport in Sections 2–4 uses only the cost after these ternary-dependent columns are deleted. Equations (8) and (9) therefore refer to unused parts of the original comparison. In particular, (9) uses the actual ternary increase. It does not assume convexity of a difference of two continuation functions.

For this pair $T,U$, take (8) and (9) at $T$, and (8) alone at $U$. Put $z_T=d_T-w_T$. The first two errors give at least
$$
   \min\{d_T,z_T+(w_U-w_T)/4\}\,Y_T^0 .
$$
The error at $U$ gives at least $z_U Y_U^0\ge z_U Y_T^0/4$. Since $w_U-w_T=d_U-d_T+z_T-z_U$, their sum is at least
$$
            \min\{d_T,(d_U-d_T)/4\}Y_T^0.\tag{10}
$$
Each support above 3 belongs to exactly one such pair.

**Accounting for the base.** The allowance for replacing the actual odd-only base by $J_{\rm o}$, in the $\gamma$ normalization, includes $P_U^3(B_U-\overline d_U)$. Indeed the positive expansion in (4) of the practice note has a separate term for every support $U\cup\{3\}$. As $P_U^3\ge P_T^3/4$, this one term pays the shortfall from replacing $\overline d_U$ by $B_U$ in (10). Also $\overline d_T\le B_T$. Thus a lower bound for the extra deduction in the pair is
$$
 P_T^3\left(\frac{B_U-B_T}{4}-C_T\right)_+,\qquad
 C_T\ge\int\left(\frac{d_U-d_T}{4}-d_T\right)_+ dx.\tag{11}
$$
Use the original zero deduction if the expression in parentheses is negative. This use of the odd-only base does not involve the binary hit terms. The latter use coefficients $W_T$ from supports containing 2. The contrast inequality in the main proof still uses the original, weaker bounds.

**An upper bound for clipping.** Fix $x$. Among all possible old rows whose odd support is nonempty and disjoint from $T\cup\{3\}$, sum the conditional row probabilities $2^{d_i}/m_i$ for rows whose binary prefix is satisfied. Denote the sum by $U_T(x)$, and its sub-sum over rows involving 5 by $V_T(x)$. Absent rows may be given arbitrary labels. If a binary-only old row covers $x$, both $d_T$ and $d_U$ vanish. Otherwise $d_T\ge\gamma(1-U_T)$ and $d_U-d_T\le\gamma V_T$. Hence in (11) we may use
$$
 C_T=\mathbb E_x\left(U_T+V_T/4-1\right)_+
$$
or any upper estimate for this expectation. The scalar hinge has increasing differences, so nesting all the binary words gives such an upper estimate. Up to depth 16 the program computes the hinge directly on the nested roots. The remaining terms are allowed their full linear contribution, using the Lipschitz constant one. The last row of the mass table is their unconditional reciprocal sum.

The function `ternary` in [propagate.py](proofs/propagate.py) implements (11). The checks in [transport_tests.py](proofs/transport_tests.py) compare (2), both binary transport bounds and the **sum** with the ternary term against actual small products. They include examples where $L_T$ is negative. The analytic proof is needed outside these finite models.

## 6. Assigning the deficit by support and ordering the ties

The option `--transport ordered` is a refinement of Section 4. It makes two changes. It gives each old support its own deficit coefficient and uses a deterministic order at each binary depth. It can be combined with Section 5.

For $T\subseteq O$ let $b_T$ be the coefficient in (4) of the practice note, and $Q_T^*=Q_{P\setminus T}$. After deleting $T$ the first-hit mass $x_i^T$ of any retained row is at least $x_i$. Set $q_i^T=Q_{O\setminus(S_i\cup T)}/m_i$. The arguments for (7) of the practice note imply the following two upper bounds for the same quantity:
$$
\begin{aligned}
 \lambda s_{P\setminus T}
  &\le (1+h/Q)Q_T^*,\\
 \lambda s_{P\setminus T}
  &\le W_T-\sum_{i:S_i\cap T=\varnothing}x_i
   =Q_T^*+\sum_{i:S_i\cap T=\varnothing}
             (q_i^T-q_i+\ell_i).
\end{aligned}
$$
Here $s_I$ uses the notation of the paper, the probability of surviving rows supported in $I$. The equality is the recurrence at 2. Use the first bound with fraction $r_T\in[0,1]$ and the second with the remaining fraction. The odd-only base is at most
$$
 J_{\rm o}+\Delta_r+
 \frac hQ\sum_T r_T b_T Q_T^*
 +\sum_i\ell_i\sum_{T\cap S_i=\varnothing}(1-r_T)b_T,
 \qquad
 \Delta_r=\sum_i\sum_{T\cap S_i=\varnothing}
             (1-r_T)b_T(q_i^T-q_i).
$$
In this section $r_T$ denotes a mixing fraction, separate from the loss in (3). The mixed bound retains enough of the first inequality for the ternary payment in (11) if
$$
 r_{T\cup\{3,5\}} b_{T\cup\{3,5\}}\ge b_{T\cup\{3\}}/4
 \quad (T\cap\{3,5\}=\varnothing).
$$
Choose the upper numerator and the lower denominator to form this ratio, using one if the denominator is zero or the rounded ratio exceeds one. The latter choice is valid by (1) at the ternary step. The other mixing fractions may be zero.

In place of $c_*h$ in the original accounting we can now use $\sum_i c_i\ell_i-\Delta_r$, with
$$
 c_i=1-\frac{U_\infty+\sum_T r_T b_T Q_T^*}{Q}
          -\sum_{T\cap S_i=\varnothing}(1-r_T)b_T.
$$
The original contrast bounds are unchanged, since they use a separate necessary inequality. Round $c_i$ down and $\Delta_r$ up. This substitution is implemented in `LocalRates`.

For the second change write $v_i$ for the sum of reciprocals of the moduli in old group $i$, with $q_i=W_{S_i}v_i$. After reserving $b'_i\ell_i$ in the group, sort equal-depth groups in increasing order of $(c_i-b'_i)/W_{S_i}$. Within groups use any fixed order. If two groups have disjoint odd supports, the available price divided by the binary agreement factor is now
$$
             \max\{q_i v_j(c_j-b'_j),\ q_j v_i(c_i-b'_i)\}.
$$
Indeed it is the first quantity exactly when $i$ is ordered first, with both equal in a tie. Every simultaneously priced pair has the same correct orientation in this one total order. The first-hit argument uses only that earlier depths are no larger, so the identical tie convention works for all deletions. If the reserves are changed, choose the order using the final reserves before making any assignments. The full lost-price adjustment in the paper is still valid. Both the original proof and the adjusted proof hold for any admissible final choice of reserves.

The code may restrict these prices to a subset of the support masks. A group with no retained edges does not require any positive payment from its deficit. All its mass is still included in the contrast bound.

## 7. Interpolation when the target may be missing

Here is a smaller reserve adjustment for the ordered variant. Use units of the integer price scale. Let $m_i$ be the residual shortfall at old vertex $i$ after all diagonal payments. Choose a proposed increase in its reserve and let $B_i$ be the corresponding increase in its rounded reserve payment. For each retained old-old edge choose a direction which can pay for the price at the original reserves. Call its target the owner. Let $P_i$ be the sum of all price shortfalls on edges owned by $i$ at the new reserve. In this sum the full raw agreement price is used, including the factor for the prefix depth. The calculation is local to $i$, since the chosen direction uses only the target's reserve.

Apply just a fraction $t_i$ of the proposed increase. The directional capacity is affine, and the positive part of a shortfall is convex. Thus the loss of price for an owned edge is at most $t_i$ times its computed full shortfall. The final deterministic order at equal depths still realizes at least this price, whether or not it uses the original orientation. The reserve payment increases by at least $t_i B_i$ over its original rounded value, by interpolation between two lower bounds. The event of agreement requires that the target be present. With $a_i$ its presence probability, the combined loss is at most

$$
 (m_i-t_iB_i)(1-a_i)+t_iP_i a_i
 \le \max\{m_i-t_iB_i,t_iP_i\}.
$$

Choose $t_i=\min(1,m_i/(B_i+P_i))$ when the denominator is positive, and one otherwise. This choice does not depend on the labels. Round the resulting maximum up and sum over $i$. The program takes the least of this upper estimate, the full-price adjustment, and the unadjusted shortfall. These are three ways to prove the same inequality. The first-hit order may be chosen separately in the three arguments.
