# Two smaller certificates with the ordinary balance weights

The main calculation uses the two-coordinate starting weights. Here are two shorter checks of the earlier binary comparison. The first uses two binary digits, and the second uses three and a single extra term from the odd misses. The equations numbered (4) through (8) in the older transport argument refer to this note. The notation in Sections 1–5 of *Residue contrasts in distinct covering systems* applies, with the ordinary $J,G$ of Section 4.

## 1. Leave one axis real

Use the same first-hit assignments as in Section 5 of the paper. Write $A_V$ for the contribution at odd support $V$ with no even later columns and $M=\sum A_V$. Let $b_\varnothing=F(1)$ and, for $j=\min V$ when $V$ is nonempty, put
$$
 b_V=\frac{A_V-A_{V\setminus\{j\}}/(j-1)}
              {\prod_{p\in O,\ p<j}(1-1/p)},\qquad
 Z(x)=\sum_{V\subseteq O}b_V S_V(x).\tag{4}
$$
Indeed the coefficient of survival at a hit is obtained by collecting the terms of Section 6 of the paper after processing the odd axes. The probability of a hit divided by that of a miss at $j$ is $1/(j-1)$. Divide by the joint miss probability on the unexposed smaller odd axes. Monotonicity gives $b_V\ge0$. Setting the survival masses to one gives $\sum b_V=M$. With the ordinary $Q$ bounds put $J_{\rm o}=\sum b_V Q_{P\setminus V}$.

Let $Y=\sum W_TY_{T,e}$ be the total binary price density, with $Y_{T,e}$ the ordered increments of Section 7b. Then $\int Y=J-J_{\rm o}$. To see the ordinary bound on the later cost, use the survival $S_T(x)$ for each nonnegative actual binary increase, dropping negative miss terms on that increase. Since $S_T(x)\le W_T-X_T(x)$, where $X_T$ sums the first assignments with odd support disjoint from $T$, the removed price is at least $\sum X_T Y_{T,e}$. On any union of binary cylinders the measure with density $Z+Y-W_\varnothing+\sum X_i$ plus the true tail $t$ dominates this overlap measure. Its total is at most
$$
 G-c_*h,\qquad c_*=1-(J_{\rm o}+U_\infty)/Q.\tag{5}
$$
This uses $\lambda s_{P\setminus V}\le(1+h/Q)Q_{P\setminus V}$ and the tail bound in Section 5 of the paper.

## 2. The old rows and contrasts

Order ties in binary depth by a uniform permutation of the rows, using expected assignment masses. For a present target $j$ the old-row proof in Section 9 gives
$$
 \ell_j\ge\frac1{m_j}
       \sum_{i\ne j,\,S_i\cap S_j=\varnothing,\,d_i\le d_j}
       \omega_{ij}\,2^{d_i}x_i\mathbf1_{C_i\supseteq C_j},
 \qquad
 \omega_{ij}=\begin{cases}1&d_i<d_j,\\1/2&d_i=d_j.\end{cases}\tag{6}
$$
For a tie, swapping $i$ to precede $j$ cannot reduce $i$'s assigned set. Thus the mean assigned mass on orders where $i$ is earlier is at least half its unconditional mean when integrated with the order indicator. Multiply the bound by the assigned fraction of the target to include absent rows. The resulting prices average the two orientations.

For every $V$ delete rows touching $V$, retaining the order on the rest. For $i\perp V$ the new assignment satisfies
$$
 x_i\le x_i^V\le q_i^V=Q_{O\setminus(S_i\cup V)}/m_i.
$$
The surviving odd-only mass is uniform in the binary coordinate. For a mean-zero contrast $f$ of absolute value at most one, let $\mu_i$ be the uniform probability on $C_i$ and put
$$
 g_i=\sum_{V:i\perp V} b_V,\qquad
 \Delta=\sum_i\sum_{V:i\perp V} b_V (q_i^V-q_i).
$$
Since $x_i^V-x_i\le q_i^V-q_i+\ell_i$, substitution in (4) gives
$$
               \left|Z(f)+\sum_i g_ix_i\mu_i(f)\right|\le\Delta+Mh .\tag{7}
$$
Apply (5) to the contrast and allow the true tail. If $M+U_\infty/Q\le c_*$, the coefficient of $h$ is nonpositive and
$$
       \left|Y(f)+\sum_i(1-g_i)x_i\mu_i(f)\right|
                       \le G+U_\infty+\Delta .\tag{8}
$$
The check uses outward-rounded $b_V$ and adds the weight of any discarded later price. The comparison is valid simultaneously for the sibling contrasts in all parents of any one level. The common bound is therefore on the sum of absolute differences at that level.

## 3. Numerical use

At $K=12780$ take the eleven initial primes through 31, a horizon of 239999 and $D=2$. Apply (6), (8) and the ordinary old-later prices in Section 1 above. The two forms of the paper are used with signed triples on the original vertices in the first form. A link can be written $e_j-r e_i$ instead of its normalized version by using a squared-norm allowance $(1-r)^2$. The two replays are [coupled.py](proofs/coupled.py) and [alternate.py](proofs/alternate.py).

At $K=12651$ take the primes through 37 and a horizon of 1500000. Use $D=3$, the sibling constraints, signed triples on coordinate and residual forms, and the scalar correction (5) of [TRANSPORT.md](TRANSPORT.md). It uses the constant $c_*$ and the tie average. It omits the stronger support-dependent price changes. Invoke [haar.py](proofs/haar.py) with the corresponding cutoff.

The raw overlap, the losses from reserve changes and each of the balance costs are recalculated from integer data. The optional driver command is

    python3 -B verify_all.py practice
