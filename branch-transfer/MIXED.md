# Two actual coordinates before the binary comparison

We retain the coordinates at 2 and 3 together until all larger old primes have been processed. The principal difference from the separate ternary correction of [PREFIX.md](PREFIX.md) is that the ternary comparison now prices **the columns involving both 2 and 3**. The odd-only base and the balance inequality are recomputed with the same coefficients. There is no additional transfer to add to this calculation.

## 1. The two conditional marginals

Use Sections 2–6 of *Residue contrasts in distinct covering systems*. The initial block is $P=\{2,3\}\cup A$, where $A$ lists the old primes above 3. Put $O=P\setminus\{2\}$. For $J\subseteq O$, use $W_J=Q_{O\setminus J}$, and let $x$ be the binary coordinate and $y$ the ternary coordinate, both with their actual labels. With $\lambda=Q_O/\Pr(R_O)$ use the following densities in the uniform law:
$$
 S_J(x)=\lambda\Pr(R_{P\setminus J}\mid x),\qquad
 w_T(x,y)=\lambda\Pr(R_{P\setminus T}\mid x,y)\quad(T\subseteq A).
$$
Write $H=T\cup\{3\}$, so $w_T\le S_H$ pointwise and $\mathbb E_y w_T=S_T$. The first-hit assignment on the old even rows is the one in the paper. Its order may be fixed arbitrarily within a binary depth. With $d_i$ the depth, $S_i$ the odd support of a row and $C_i$ its binary cylinder, put
$$
 X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x),\qquad
 R_J^*(x)=W_J-\sum_{i:S_i\cap J=\varnothing}X_i(x).
$$
A row surviving the deletion of $J$ is still a hit on its assigned set, which avoids the old odd rows. The disjointness of the assignments gives $S_J\le R_J^*$, and $\sum_i X_i\le W_\varnothing$. In these formulas $x_i$ is the integrated scaled assignment, $q_i=W_{S_i}/m_i$ its allowance, $\ell_i=q_i-x_i$ and $h=\sum_i\ell_i$. In particular $\lambda\Pr(R_P)=Q+h$.

Use the operator $L$ of [PREFIX.md, Section 1](PREFIX.md) on the list $A$ only. For an array indexed by $H$ take children $H'=H\cup\{p\}$ where $p\in A$, $p<\min T$. Thus $L$ has the same coefficients on the two copies of the support tree. In either copy
$$
 a_p=\frac{1}{p\prod_{q\in A,\ q\le p}(1-1/q)},\qquad
 (Ls)_T=s_T-\sum_{T\to U}a_p(s_U-s_T).
$$
The important property is that $\sum (Ls)_T v_T$ is increasing in each $s_U$ when $v_\varnothing\ge0$ and $(p-1)v_U\ge v_T$ on each edge. Indeed the coefficient of $s_U$, for $U\ne\varnothing$, is $a_p((p-1)v_U-v_T)$.

## 2. Rearrange at 3 with the binary labels still real

At an odd support $J$ write $F_J(x)$ for the later cost averaged on the nested odd roots in that support, including the probability of the support. The binary coordinate is still real. At a support $T\subseteq A$, let $f_T(x,y)$ use only the larger nested primes in $A$ with both $x,y$ real. Write $u_T(x)$ for the cost there after deleting all columns involving 3. Define $v_T(x,y)=f_T(x,y)-u_T(x)$. The normalizations give
$$
 u_T(x)=\tfrac32 F_T(x),\qquad
 0\le\mathbb E_y v_T(x,y)\le F_H(x)-\tfrac12 F_T(x).\tag{1}
$$
For the first identity the miss probability at 3 is $2/3$. The upper bound in the second follows by ordered insertion at 3. After nesting, the increase is the contribution on a hit minus the hit probability times the base.

Let $I(x)$ be the scaled integral on the old survivors of the conditional later bad mass through the finite horizon. Apply the descending rearrangement on $A$ only, keeping $x,y$ fixed. As in Section 2 of [TRANSPORT.md](TRANSPORT.md), each miss term may delete dependencies on the remaining smaller axes of $A$, leaving both real coordinates intact. This gives
$$
 I(x)\le \mathbb E_y\sum_{T\subseteq A}(Lw)_T(u_T+v_T).
$$
Both $u$ and $v$ satisfy the edge inequality for $L$. For $v$, adding a positive prime power at the child increases both the starting vector and the added ternary columns. Apply increasing differences, then multiply by the support probability ratio $1/(p-1)$. The argument uses the actual marginal at the given $x,y$.

For $u$ integrate $w$ over $y$, then use $S_T\le R_T^*$. For $v$ use $w_T\le S_H\le R_H^*$ before the integration. Consequently
$$
 I(x)\le\sum_{T\subseteq A}\left[
    (LR^*)_T\tfrac32 F_T(x)
      +(LR^*)_H\mathbb E_y v_T(x,y)\right].\tag{2}
$$
Only the coefficient at $H$ needs to be nonnegative to apply (1) at this point.

## 3. Making the ternary price safe

Write
$$
 k_{Ti}=1+\sum_{T\to U,\ p\in S_i}a_p,\qquad
 (LR^*)_J=(LW)_J-\sum_{i:S_i\cap J=\varnothing} k_{Ti}X_i\quad(J=T,H).
$$
For $H$ choose $0\le b_{Hi}\le k_{Ti}$ with
$$
    \sum_{i:S_i\cap H=\varnothing} b_{Hi}X_i(x)\le (LW)_H
               \quad\text{for every }x.\tag{3}
$$
Here is a way to check (3) without labels. For disjoint old rows of depth at most $D$, let $U$ be the sum of $2^{d_i}q_i$ and $V$ the sum of $k_{Ti}2^{d_i}q_i$. Here “disjoint” means disjoint from $H$. Take $b_{Hi}=r k_{Ti}$ on these shallow rows and $b_{Hi}=a$ on the remaining deeper rows, where
$$
 0\le a\le r\le1,\qquad rV+a(W_\varnothing-U)\le (LW)_H.
$$
In fact, if the shallow unweighted, shallow weighted and deep unweighted sums of the densities are $s,t,d$, then $s\le U$, $t-s\le V-U$ and $s+d\le W_\varnothing$. Hence $rt+ad\le rV+a(W_\varnothing-U)$. This also proves the claim when any final coefficient is rounded down.

Replace $(LR^*)_H$ by the nonnegative upper coefficient from (3), then apply (1). After collecting like terms we have
$$
 \boxed{
 I(x)\le\sum_{J\subseteq O}
 \left[K_J-\sum_{i:S_i\cap J=\varnothing}B_{Ji} X_i(x)\right]F_J(x).}\tag{4}
$$
The coefficients in (4) are
$$
 \begin{aligned}
 K_H&=(LW)_H,& B_{Hi}&=b_{Hi},\\
 K_T&=(3(LW)_T-K_H)/2,&
 B_{Ti}&=\big(3 k_{Ti}-\mathbf1_{3\notin S_i} b_{Hi}\big)/2.
 \end{aligned}
$$
The second line uses the **same rounded** $b_{Hi}$ as the first. Once $b$ is chosen, $k$ in the second line may be rounded down. The verifier checks the needed positive bounds on $K$. All $B$ are nonnegative. The bracket at $T$ in (4) can be negative.

## 4. Two consequences of the same assignment

Decompose $F_J(x)=A_J+\sum_{e\ge1}v_{J,e}(x)$ into the base without even columns and the actual increments at successive binary depths. Let $Y_{J,e}$ be their ordered-column upper densities and $p_J=\sum_e\int Y_{J,e}\,dx$. Introduce
$$
 \begin{aligned}
 g_i&=\sum_{J:S_i\cap J=\varnothing}B_{Ji}A_J,&
 c_i&=1-g_i-U_\infty/Q,\\
 Z_*&=\sum_J K_J A_J-\sum_i q_i g_i,&
 G_*&=Z_*+\sum_J K_J p_J+U_\infty-Q .
 \end{aligned}\tag{5}
$$
The original tail estimate is still used. Applying the full initial comparison to the tail alone, its scaled integral on old survivors is at most $(1+h/Q)U_\infty$. No assumption on its binary distribution is required.

**Agreement prices.** Integrate (4). For $J=H$ the bracket is already nonnegative. For $J=T$ first average it on each binary residue of depth $e$ and thin the $B_{Ti}$ on that increment to $B'_{Tie}\in[0,B_{Ti}]$ satisfying
$$
      \sum_{i:S_i\cap T=\varnothing}
                2^{\min(d_i,e)}q_i B'_{Tie}\le K_T.\tag{6}
$$
The exact-depth argument in [PREFIX.md, Section 3](PREFIX.md) now applies. For $H$ put $B'_{Hie}=B_{Hi}$. The groups on which both depths exceed $D$ may be omitted. The integral of the base in (4) is $Z_*+\sum_i g_i\ell_i$. Moving the integrated bound to the other side of the survivor inequality gives
$$
 G_*\ge\sum_i c_i\ell_i+\mathcal E_* .
$$
Here an old-later pair with disjoint odd supports has raw price $2^{\min(d_i,e)}q_i f_{J,E}B'_{Jie}$ on agreement through the lesser depth. In this statement $q_i$ and $f_{J,E}$ are grouped as in Section 8 of the paper, before the latter is multiplied by $K_J$. The old-old calculation, deterministic tie order and the reserve interpolation use $c_i$ as in Sections 6–7 of [TRANSPORT.md](TRANSPORT.md). The coefficient $c_i$ is constant on each old group.

**Balance.** Independently, on each binary point drop all the subtractions multiplying the nonnegative $v_{J,e}$ in (4), leaving the base exact. Thus the nonnegative excess measure is the sum of the base density $\sum K_J A_J-\sum g_i X_i$, the upper density $Y_*=\sum_{J,e} K_J Y_{J,e}$ and the true scaled tail, less the survivor density $W_\varnothing-\sum X_i$. Its total is at most $G_*-\sum c_i\ell_i$. Testing any bounded mean-zero binary contrast $f$, with $|f|\le1$, gives
$$
 \left|Y_*(f)+\sum_i(1-g_i)x_i U_i(f)\right|
     \le G_*+U_\infty\tag{7}
$$
provided $\min c_i\ge U_\infty/Q$. Here $U_i$ is uniform on the row's cylinder. Both (6) and (7) refer to the identical first-hit assignments. They supply simultaneous necessary conditions. No subtraction from (6) has been counted in (7).

## 5. Arithmetic details

The verifier [mixed_axes.py](proofs/mixed_axes.py) uses scale $S=2^{60}$ for masses and $10^9$ for the $B$ coefficients and their additional fractions in (6). It computes (3) on full masks, including all the masks later pooled. For (6) use upper values of the old masses and check the resulting integer inequality. Keep as much of the shallow price as possible, then use the remaining room for the deeper group.

Use a lower endpoint for $A_J$ from the lower root sums and an upper endpoint from the linear moment minus the complementary discount. The upper endpoint for $g_i$ gives a lower $c_i$. A first upper estimate for (5) uses the lower endpoints of $g_i$ and $q_i$ in the subtraction. It bounds $p_J$ by the sum of the two upper bounds on binary increments separated at depth one.

For a sharper estimate let $A_{J,r}$ be the support-weighted price at the root with binary exponent $r$, so $A_{J,0}=A_J$. By summation by parts,
$$
 p_J=\sum_{r\ge1}\frac{A_{J,r}-A_{J,r-1}}{2^r}
    =V_J-\tfrac12 A_J,\qquad
 V_J=\sum_{r\ge1}\frac{A_{J,r}}{2^{r+1}}.
$$
Use upper endpoints in $V_J$ through $r=28$, then the slope bound with $31/2^{29}$ times the odd first moment. Let $R_J^-=\sum_{i\perp J}q_i^- B_{Ji}$ with the full masks and rounded-down group masses. The whole finite comparison satisfies
$$
 Z_*+\sum_J K_Jp_J\ \le
 \sum_J\left[(K_J/2-R_J^-)A_J+K_JV_J\right].
$$
Use the upper or lower endpoint of $A_J$ according to the sign of its coefficient. This uses the same value of $A_J$ on both sides of the subtraction. The program prints the smaller upper bound as `Combined finite upper`. In (7) use the smaller of the separate upper bound and $\sum_J K_J(V_J^+-A_J^-/2)$ before subtracting the retained rounded weights $K_J f_{J,E}$. Use the weight $(1-g_i^-)q_i^-$ for the old law. Charge $q_i^-(g_i^+-g_i^-)$ and two units of $1/S$ per old group for the weight errors. No computed label distribution enters the verifier.

The finite comparison [mixed_tests.py](proofs/mixed_tests.py) enumerates 829,920 real CRT points across 103 models. It includes higher powers of 3 and 5, absent rows, a nonlinear continuation, negative brackets before (6), and deliberate clipping. The independent test recomputes first-hit assignments and compares (4) and the integrated bound with the actual survivor cost. The signed coefficient lemma and the algebra used in (3) are formalized in [Support.lean](lean/Support.lean). These are local checks only.

## 6. Subtract the parity agreements before testing balance

The option `--transport balanced` uses a refinement of (7) at level one. This is independent of the choice of the rank-one prices in the positive forms. Higher levels retain (7).

Use all the retained old-later prices whose lesser binary depth is exactly one. Write $m_{ij}$ for their unconditional weights, so $2m_{ij}$ multiplies agreement of the first digits. A draw at old vertex $i$ has mass $a_i$ and first contrast $z_i$ including a possible null label. The later draw at $j$ has full mass and contrast $z_j$. The two contributions to the overlap on even and odd branches are
$$
 \frac{m_{ij}}2(a_i+z_i)(1+z_j),\qquad
 \frac{m_{ij}}2(a_i-z_i)(1-z_j).
$$
This follows by multiplying the unconditional probabilities of the two labels. Taking the difference gives $m_{ij}(z_i+a_i z_j)$. This is where using one real first digit has an advantage. A sign multiplied by equality of that digit reduces to a linear expression in the two first contrasts when both labels are present.

The excess measure in the proof of (7) dominates these payments separately on each parity. Indeed the averaging for (6) only averages within a cell of depth at least one, so restricting to either parity preserves the argument. Subtract the two nonnegative payments before bounding the difference of the remaining masses by their sum. Dropping the additional nonnegative term for total agreement from this sum gives
$$
 \left|\sum_i(1-g_i)q_i z_i+\sum_j y_j z_j
             -\sum_{ij} m_{ij}(z_i+a_i z_j)\right|
 \le G_*+U_\infty - \sum_i(c_i-U_\infty/Q)\ell_i
              +\text{discarded later weight},
$$
where $y_j$ is the retained later weight and the usual small rounding errors are understood. Replacing $a_i$ in the parentheses by one costs at most $\sum_j m_{ij}(1-a_i)$ per old vertex. It is therefore sufficient that
$$
         \sum_j m_{ij}\le q_i(c_i-U_\infty/Q).
$$
Under this condition subtract the sum of the incident $m_{ij}$ from **both** endpoint weights of the first contrast, leaving the same error bound. The associated matrix has not yet used any of the payments from the agreement ledger. It uses a second necessary inequality involving the same assignments, as in (7).

The function `parity_vector` checks the condition on rounded lower allowances, including every pooled coordinate. Only unpooled pairs have retained payments. It uses $m_{ij}=2(A_1)_{ij}$, expressed on the common integer price scale, and checks that all adjusted weights are nonnegative.
