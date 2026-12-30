# Rearrangement with variable weights and the cost of a missing branch

A local loss can have substantial size on the unmarked columns even if its coefficient is zero on some real residue classes. Taking the smallest coefficient can therefore discard the entire gain. The useful quantity turns out to be the weight **outside the heaviest single child**.

## 1. The two-function inequality

Let $I$ be finite. Let $f,g$ be supermodular functions on the subsets of $I$, with $f(A)\le g(A)$ for every $A$. In particular $D=g-f$ is nonnegative. Neither monotonicity nor supermodularity of $D$ is imposed. For a random set $X$ put $p_i=\Pr(i\in X)$. For $0\le h\le a$ on the same probability space set
$$
 H=\mathbb E h,\qquad b_i=\mathbb E(h\,\mathbf 1_{i\in X}),\qquad
 X_b(t)=\{i:b_i\ge t\}.
$$
The weight may depend arbitrarily on the outcome. Write
$$
     S_g=\int_0^1g(\{i:p_i\ge t\})\,dt-\mathbb E g(X).
$$
Then
$$
 \boxed{\,aS_g+\mathbb E[hD(X)]
       \ \ge\ \int_0^H D(X_b(t))\,dt
       \ \ge\ (H-\max_i b_i)\,D(\varnothing).\,}                     \tag{1}
$$
Use zero for the empty maximum. The term on the far right is sharp given only $H$, $\max b_i$ and $D(\varnothing)$.

**Proof.** For a measure of mass $m$ on subsets with inclusion masses $z_i$, order the indices by decreasing $z_i$. On a sampled set insert only its members in this order. Supermodularity bounds the contribution of each insertion by its increment after *all* preceding indices. Integrating gives the upper bound $\int_0^m F(\{z_i\ge t\})\,dt$ for any supermodular $F$. This holds for signed functions and at zero mass.

Split the law of $X$ into measures of weights $h$ and $a-h$. Order the first for $f$ and the second for $g$. Their inclusion masses are $b$ and $ap-b$. Replace $f$ by $g$ on the first ordered measure, recording exactly the integral of $D$ there. The sum of the resulting two measures has mass $a$ and inclusion masses $ap$. Applying the same ordering argument for $g$ bounds its cost by $a\int_0^1g(\{p_i\ge t\})\,dt$. Rearranging proves the first inequality. For $t>\max b_i$ the set in the integral is empty. All the other values of $D$ are nonnegative.

For sharpness use a single index, $g\equiv1$, $f(A)=\mathbf1_{1\in A}$. Any inclusion mass $b_1\in[0,H]$ is realized with a constant weight $H$ and inclusion probability $b_1/H$ when $H>0$. Both inequalities are equalities. The same example is realized by a convex insertion cost. Take a binary coordinate with two opposing unit columns and the hinge $(n-1)_+$. The real cost is zero and the nested cost is $1/2$. A third unit column activated by the index makes both costs one. Rescale by two.

### A mod-four example

A uniform residue modulo four has weights $(4,0,2,1)$ in order $0,1,2,3$. Suppose each index reads at least the first bit. The even branch has weight $6/4$ and the odd branch has weight $1/4$. The least pointwise weight is zero and $H-a/2$ is negative for $a=4$. Nevertheless (1) retains at least $D(\varnothing)/4$. If every index reads two bits, the largest possible $b_i$ drops to one, leaving $3D(\varnothing)/4$.

## 2. What this means for two axes

Let $q$ be an axis whose columns will be nested. Fix the other data, except for an earlier real coordinate of branching $r$. Let $I$ index the columns using this earlier coordinate. Keep the unrestricted columns in the base. For a subset $A\subseteq I$ define $f(A)$ as the mean cost with the $q$ labels real and $g(A)$ as its mean with those labels nested. Every column carries a fixed nonnegative vector, and the continuation is increasing with increasing differences. The two functions are supermodular since at each fixed $q$-outcome they are evaluated on an additive family of such vectors. Ordered insertion gives $f\le g$ at **every** subset. This last observation allows the intermediate threshold sets in (1), which need not themselves be real residue classes.

Let $E_q(x_r)$ denote the $q$ loss conditional on the real $r$ coordinate, $E_q^{(-r)}$ the same loss after deleting the columns reading $r$, and $S_r$ the loss at $r$ with $q$ already nested. Apply (1) to the set of indices active at $x_r$. Write $\mathbb E_r$ for the conditional mean. One obtains
$$
 aS_r+\mathbb E_r[hE_q(x_r)]
     \ge \left(\mathbb E_r h-
       \max_{c\bmod r}\mathbb E_r[h\mathbf1_{x_r\equiv c}]\right)
                      E_q^{(-r)}.                                    \tag{2}
$$
Every active column requires at least one low digit. Thus the maximum over all first digits bounds the mass of its activation. In particular one may always use $(\mathbb E_r h-a/r)_+$. This gives the old constant-weight rule on taking $a=h=1$. One needs the loss $S_r$ on the **whole** $q$-nested cost, including the miss at $q$.

## 3. Repeating the operation

For a nonnegative function $h$ on real digits through $r$ define
$$
  (\mathcal T_r h)(x_{<r})
   =\mathbb E_r h-\max_{c\bmod r}\mathbb E_r[h\mathbf1_{x_r\equiv c}].
$$
It is the least weight surviving deletion of one first digit, with the choice allowed to depend on the earlier coordinates. It is increasing in $h$ by its representation as the minimum of the remaining sums. If $0\le h\le a(x_{<r})$, then $0\le\mathcal T_r h\le (1-1/r)a$.

Consider the error at $q$ with all the smaller odd axes real. Delete the intervening axes in decreasing order, one at a time. If the coefficient at the current error is $h$, it suffices to have coefficient $a\ge h$ on the next error $S_r$, where $a$ is independent of the current $r$ digit. Use $\mathcal T_r h$ as coefficient on the remaining $q$ error and continue. The result is the integral of the original weight outside a sequence of one-child deletions, minimized over such choices. The surviving uniform fraction of the product is exactly
$$
             \pi=\prod_{r<q}(1-1/r)
$$
where the product is over the axes being deleted. If $h\le B$ then a lower bound for the final coefficient is
$$
                    (\mathbb E h-(1-\pi)B)_+.                          \tag{3}
$$
This argument permits repeated powers along any of the deleted axes. Further improvements are possible by retaining the actual first-child masses in (2) instead of estimating the total deleted weight.

## 4. Simultaneous use at several primes

Here is a concrete way to use (2) with the support decomposition in [SEVEN.md](SEVEN.md). The small initial primes go through 43. Fix the real binary point $x$. All statements in this section precede any use of binary upper labels. Let $q>7$ be an initial prime, $T$ a support above $q$, $J=T+q$, $A_q$ the odd initial primes below $q$ and
$$
 \pi=\prod_{r\in A_q}(1-1/r).
$$
Only $T$ missing the next prime is needed because the difference operator is zero otherwise. Use the notation $V_0,Y_0$ for the real and nested $q$ increments after deleting all smaller odd axes, with the probability of $T$ on the larger axes included. In particular
$$
       Y_0=\big(F_J(x)-F_T(x)/(q-1)\big)/\pi .
$$
The base and real-increment comparisons of (3) of the seventh-prime note supply
$$
             (D_{>q}R)_J V_0+(R_J-\bar d) (Y_0-V_0)                 \tag{4}
$$
after summing over $T$. Here $\bar d$ is the actual scaled survival after deletion of $J$, averaged over smaller odd digits but still conditional on $x$. It is at most $R_J=R_J^*(x)$.

Write $s_T$ for the scaled actual survival after deleting $T$ alone, conditional on $x$ and **all** coordinates of $A_q$.
Fix $0\le C\le1$ depending on $x,q,T$, and $0\le\beta\le1$. Start with weight $h=\beta C s_T$ on the error at $q$, using $s_T\le d_{q,T}$ from the deletion of $q$. Write
$$
              \pi_{r,q}=\prod_{r<p<q}(1-1/p)
$$
over initial primes. For each smaller odd axis $r$, apply (2) in decreasing order with all intervening axes deleted. For $r\ge5$ and $B=T,J$, let $d_{r,B}$ be the actual scaled survival after deleting $B+r$, conditional on $x$ and the smaller odd coordinates. The following allowances on earlier errors suffice.

| Axis | Coefficient on each support $B=T,J$ |
|---|---|
| $r\ge7$ | $\beta d_{r,B}/\pi_{r,q}$ |
| $r=5$ | $\beta(d_{5,B}-L)_+/\pi_{5,q}$ |
| $r=3$ | $\beta C$ |

Here $0\le L\le1$ may be used to leave a protected fraction at 5. The supports in the table have every intervening prime absent.

To check the first row, the coefficient after the one-child deletions through the intervening axes is at most $\beta C$ times the conditional mean of $s_T$ over those axes, since those deletions only remove nonnegative contributions. This mean is at most $d_{r,B}$, by then dropping all requirements at $r$ and, if applicable, $q$. This argument uses the conditional **mean** over the intervening axes. No bound at a fixed finer outcome is needed. Use $\beta C\min_B d_{r,B}$ as $a$ in (2). Each of the actual errors at $r$ carries the extra miss probability $\pi_{r,q}$, which explains the division in the table.

At 5 first reduce the coefficient $h'$ entering this step to $(h'-\beta C L)_+$. It is bounded by $\beta C\min_B(d_{5,B}-L)_+$. The two remaining one-child deletions at 5 and 3 retain exactly $8/15$ of their uniform product. Thus the final price loses at most $8\beta C L/15$. At 3 the coefficient carried from all higher axes is at most $\beta C\pi_{3,q}$, since $s_T\le1$. This proves the last row including its normalization.

For simultaneous use, at each earlier error add the demands on its support. The current $q$ demand counts too. A sufficient rule is to require
$$
       \sum_{q>7} \max_T \frac{\beta_{q,T}}{\pi_{5,q}} \le \rho\le1 .
$$
For fixed $q$ a given support can be at most one of $T,J$ in a pair. The larger-axis coefficients then use at most the fraction $\rho$ of their raw $dE$ supplies, with the prescribed reduction at 5. At 3 choose $C$ at most the remaining sign coefficients on both supports, each capped at one. Any prior use of these supplies needs to be reduced accordingly.

## 5. Accounting for a discarded cylinder

Write $W_B,X_i,R_B,\lambda$ as in [MIXED.md](MIXED.md). Set
$$
 \pi_i=\prod_{r\in A_q\setminus S_i}(1-1/r).
$$
Here $S_i$ is the odd support of a candidate old row $i$. Let $x$ be as above. Define $N_i(x)=2^{d_i}\mathbf1_{C_i}(x)/m_i$ with $d_i=0$ for an odd row. For a missing row any cylinder may be used. Put
$$
 \begin{split}
 \Lambda(x)&=\sum_{i:\,q\mid m_i,\ S_i\cap T=\varnothing}\pi_i N_i(x),\\
 Z(x)&=R_J-(1-\pi)R_{J\cup A_q}-\Lambda(x)-8L/15.
 \end{split}
$$
The allowance obtained above, together with the second term of (4), pays at least $\beta C Z(x)_+(Y_0-V_0)$.

Indeed first evaluate the mass of the surviving pruned product with $q$ deleted as well. Before pruning it is $\bar d$. On the removed part the density is at most $R_{J\cup A_q}$, by dropping every smaller odd axis. Its total loss is at most $(1-\pi)R_{J\cup A_q}$. Restoring the old rows meeting $q$ can cost at most $\Lambda$. Each unprescribed prime in $A_q$ leaves just the fraction $1-1/r$ of its own branches. A prescribed prime leaves at most its original probability. Multiplying these bounds is legitimate by backwards induction on the coordinates, since the choice deleted at a digit may depend only on the earlier coordinates. The factor $\lambda$ is at most one. The price before (4) is therefore at least $\beta C[Z(x)-(R_J-\bar d)]$. The reserve $R_J-\bar d\ge0$ covers this difference, including at $\beta C=0$. Combining with (4) proves a payment
$$
         \min\big((D_{>q}R)_J,\ \beta C Z(x)_+\big)\,Y_0 .           \tag{5}
$$
Only the supports with minimum $q$ enter the base part of (4). In particular (5) and the marked-copy bound [HIGHER.md](HIGHER.md) are alternatives on the same supports.

Local checks for the abstract inequality and the adaptive deletion rule are in [weighted_tests.py](proofs/weighted_tests.py). The [log](logs/weighted-tests.log) includes tests in which the loss function decreases when a column is added.

## 6. A protected coefficient can be used only where it is needed

There is also a way to free part of an existing budget without changing the order of the axes. All the quantities below can depend on fixed exterior coordinates. On the current real axis $r$ suppose $E$ is the loss at a second coordinate before deleting $r$ and $E_0$ the loss after deletion. Suppose $E\le E_0+G$ for a nonnegative $G$. Write $S$ for the unweighted loss at $r$ with the second coordinate already nested. Let $0\le a\le b$, and let $d$ be any nonnegative function on the real $r$ coordinate. Then
$$
 \boxed{\begin{aligned}
 bS+\mathbb E_r[d E+(a-d)_+G]
 &\ge a(S+\mathbb E_r E)\\
 &\quad+\left(\mathbb E_r\min(b,d)-a-(b-a)/r\right)E_0 .
 \end{aligned}}                                                       \tag{6}
$$
To prove it use $d E+(a-d)_+G\ge a E+(d-a)_+E-(a-d)_+E_0$. Apply (2) with budget $b-a$ and weight $(\min(b,d)-a)_+$. The difference between this weight and $(a-d)_+$ is exactly $\min(b,d)-a$. A negative final coefficient is allowed. The whole point of (6) is that the available supply of $G$ only has to reach $(a-d)_+$, even when the larger coefficient $b$ is used on the rearrangement at $r$.

### The fifth-prime instance

Use the quantities of [JOINT_PARITY.md](JOINT_PARITY.md) Sections 1–2 after making the incoming and outgoing payments on the columns marked by 15. Suppose the remaining coefficient on the loss at 5 is $d'=(d-l)_+$, with $0\le d\le B$, and $l$ independent of the real trit. Let $b$ be any simultaneous budget on the trit loss on both supports of 5, with $b\le B-l$. Use a smaller $a\le b$ for the reserve at 7, requiring that the remaining coefficient on $G$ cover $(a-d')_+$ pointwise. This is the usual protection test applied to $a$ alone.

For $B>l$ the inequality $\min(b,d')\ge b(d-l)/(B-l)$ is the chord bound. With $R\ge\bar d$, (6) at $r=3$ gives a total coefficient on $E_0$, including the $R-\bar d$ term, of at least
$$
 \frac{b(\bar d-l)}{B-l}-a-\frac{b-a}{3}+R-\bar d
                  \ge \frac23(b-a)-(B-R).
$$
At $B=l$ one can only take $a=b=0$, and the last bound is nonpositive. Thus the ceiling $b$ on the unmarked transfer need only satisfy the two rearrangement budgets, and can exceed the protected ceiling on $a$. When using only a fraction $\theta$ of these two losses multiply the last lower bound by $\theta$ and keep the remaining nonnegative part of $R-\bar d$ unused.

### The seventh-prime instance

For this use of (6), the roles change. Let $J=T+7$, $H=R^*_{J+3}$, $B=R^*_{J+3+5}$, $R=R^*_J$, with $0\le r(y)\le H\le B$ and $\mathbb E_y r\le R$. The variable $r(y)$ now denotes a survival density. In the notation of the joint-parity note, take $c_0$ to include any common reduction of the reserved coefficient divided by $B$, and suppose $0\le c_0\le1$. After paying the incoming $vG$ the terms available for (6) have
$$
 d(y)=c_0(r(y)-B/5)_+,\qquad b=c_0(H-B/5)_+ .
$$
Here $d(y)\le b$ and $b$ fits the available trit loss on the miss at 5. Choose $a=l$, the price of the joint mark, small enough for $(l-d(y))_+G$ to be available. It suffices to require
$$
 l\le c_0(H-Z_J^*-\delta_J-B/5)_+,
$$
since the remaining coefficient on $G$ is at least $(H-Z_J^*-\delta_J-r(y))_+$. In addition keep $l$ below the marked source price as in the edge argument there. The $l(S+\mathbb E E)$ portion of (6) is precisely what the joint difference needs. When $H>B/5$, the coefficient left for the ordinary seventh-prime loss, including $R-\bar r$, is at least
$$
          c_0\left(R-H/3-2B/15\right)-2l/3 .
$$
At $H\le B/5$ the expression is nonpositive since $R\le H$. Thus the term $Z_J^*+\delta_J$ can be confined to the marked ceiling. The unmarked transfer does not have to subtract it again.
