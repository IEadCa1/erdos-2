# A quadratic reserve from first-hit assignments

The calculation below refines the reserve adjustment in Sections 9a–9c of *Residue contrasts in distinct covering systems*. Both gains come from keeping the same real mass of a vertex in several places. They leave the candidate matrices unchanged.

## 1. A square before grouping

Use the order of old even rows from the paper. For one target row $m$ write $q_m$ for its allowance, $x_m$ for its assignment, $a_m=x_m/q_m$ and $y_m=1-a_m$. Use its actual binary cylinder when present and an arbitrary one when absent. Put
$$
 H_m=\frac1{W_{S_m}}\sum_{\substack{i\text{ preceding}\\ S_i\cap S_m=\varnothing}}
          2^{d_i}x_i\mathbf1_{C_i\supseteq C_m}.
$$
For a present row, the earlier-hit inequality of Section 9 gives $H_m\le y_m$. In detail, keep the avoidance of odd rows off $S_m$ and take the union of the preceding hits off $S_m$. Their intersection is independent of the target's odd coordinates, and contains the corresponding first assignments. Conditional on the target's binary cylinder, those assignments have the displayed masses. There is no independence assumption about an individual first assignment. For an absent row $a_m=0$, so $a_mH_m=0$.

For a present row we have
$$
            y_m-a_m H_m\ge y_m-a_m y_m=y_m^2.\tag{1}
$$
This is equality for an absent row. With available coefficient $c$ and reserve $0\le b\le c$ it gives
$$
 c q_m y_m\ \ge\
      (c-b)q_m a_m H_m + bq_m y_m +(c-b)q_m y_m^2.
$$
The first term is the entire previous payment for the directed old-old overlaps. It has the same capacity for every retained pair as in the paper.

Average in a group with weights proportional to $q_m$. The last term is bounded below by $(c-b) q y^2$, where $q$ is the total allowance and $y=1-a$ is the group deficit fraction. This is a weighted mean-square inequality. It remains valid on omitting any of the priced earlier hits. All zero-allowance groups may be ignored.

## 2. The same fraction on every diagonal

The vector of sibling differences at any level of an old group satisfies $\|z_{i,t}\|_2\le\|z_{i,t}\|_1\le a_i$. Thus its squared norm is at most $a_i^2$. If
$$
             D_i=\sum_t 2^{t-1}d_{t,i}
$$
is the certificate's total price on its ordinary coordinate diagonals, the loss there is at most $D_i(1-y_i)^2$. Relative to the cost for a full vertex this saves
$$
                 2D_i y_i-D_i y_i^2.
$$
The previous linear estimate saved $D_i y_i$. Do not count the residual-law multipliers in $D_i$. They have their separate unit bounds. At pooled vertices the verifier may ignore all improvements by using zero deficit and no incident prices in the accounting.

Use integer price units in the rest of the note. Write $B_i$ for the rounded-down reserve payment at a wholly absent vertex, $C_i$ for the rounded-down full available payment and $A_i=C_i-B_i$. These use the same rounded lower allowance and the available lower rate after any changes in [FIFTH.md](FIFTH.md). Rounding these two payments down gives a lower bound because their expression is
$$
                  B_i y_i(1-y_i)+C_i y_i^2.
$$
Let $s_i$ be the signed linear remainder in the earlier calculation after the assigned sibling savings, so
$$
   s_i=B_i-2\sum_j(M_1)_{ij}+D_i+\text{assigned sibling coefficients}.
$$
The pair-product estimate in Section 9a and both square estimates now leave
$$
                    (s_i+D_i)y_i+(A_i-D_i)y_i^2.\tag{2}
$$
When $s_i\ge0$ the two squares can only help, so no loss need be charged. This statement holds even if $A_i-D_i<0$.

## 3. Retuning the reserve with the same matrix

As in Section 9c choose a full proposed reserve increase. Write $r_i$ for the resulting increase of $B_i$ and $p_i$ for the upper loss in old-old capacities originally directed toward this vertex. For each edge this is measured in raw units on the event of agreement. In particular, an off-diagonal loss $v$ on a pair of lesser depth $d$ costs $2^{d+1}v$ before taking the probability. Include all old-old entries, also those whose new capacity vanishes.

Choose an interpolation fraction $u\in[0,1]$ separately for each vertex. The target's payment $B_i$ increases by at least $u r_i$ by interpolation of the two endpoint lower bounds. The available reserve term in (2) therefore increases by $u r_i y_i(1-y_i)$. Each old price previously owned by that target has an affine directional capacity. The positive part of the overdraw is convex, so its interpolated loss is at most $u$ times its full loss. The final tie order realizes at least this direction on each pair. Agreement requires presence of the former target, of probability $1-y_i$. Its total upper loss is at most $u p_i(1-y_i)$. These arguments use the first assignments for the **final** order throughout.

Putting $m=-s_i-D_i$ and $a=A_i-D_i$, it suffices to pay the maximum over $0\le y\le1$ of
$$
             u p_i+\big(m-u(p_i+r_i)\big)y-(a-u r_i)y^2 .\tag{3}
$$
Write $\ell=m-u(p_i+r_i)$ and $b=a-u r_i$. The maximum is the larger endpoint unless $b>0$ and $0<\ell<2b$, in which case it is $u p_i+\ell^2/(4b)$ by completing the square. Test $u=0,1$ and, if $p_i<r_i$, the value
$$
             u=\frac{m r_i-2a p_i}{r_i(r_i-p_i)}
$$
when interior. This third candidate puts the stationary point at $y=p_i/r_i$, where changing the fraction has zero first-order cost. No optimality assumption about these three choices is required. They precede the maximum over the unknown assignments. Round the smallest upper cost upwards to an integer for that vertex.

The verifier [occupancy.py](proofs/occupancy.py) sums these costs. It also retains the earlier linear comparison. Taking the smaller of two complete upper estimates is valid because each applies to every proposed cover, even if the two tie orders differ. The graph matrices and their pivot checks are common to both.

The implementation tests 23,760 rational interpolation cases and averages within 150 heterogeneous groups. [Occupancy.lean](lean/Occupancy.lean) verifies the pointwise inequalities and the quadratic maximum bounds. The improvement disappears in the full-mass counter-laws of [LIMIT.md](LIMIT.md), which remain eligible.
