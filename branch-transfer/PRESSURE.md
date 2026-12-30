# Keep the old base in both tests at three

This strengthens the input to the three-color matrix. It does not change a binary word price. The gain comes from the later columns containing neither 2 nor 3. They already contribute to the scalar comparison at every binary point, even when all other later columns are deleted.

Use the notation of [DEMAND.md](DEMAND.md). Primes through 43 form the initial block. For $T$ a support above three, let $A_T$ be the weighted base of the ordered table at the old cutoff, with no binary column and with a miss at 3. Both facts are important. It is independent of the binary point. Its definition includes the miss weight $2/3$. In one prescribed trit its contribution before the survival factor is $A_T/2$. Integrated over all trits it is $3A_T/2$. We use the lower table on the common list, which also gives lower bounds on the completed, enlarged list. Positivity statements about transposes apply to the true masses before any numerical rounding.

For the mask $S'_i$ of an even old row with 3 removed, write
$$
 g_i=\sum_{T\perp S'_i} k_{Ti} A_T^-,\qquad
 k_{Ti}=1+\sum_{T\to T+p,\;p\in S'_i} a_p ,
$$
using the tree above 3 from [MIXED.md](MIXED.md). Floor the edge summands of $k_{Ti}$ down to billionths. The program checks $0\le 3 g_i/2\le1$. These $g_i$ are local to this note. They are independent of the clipped coefficients in the binary forms.

## 1. Assign rows avoiding three first in one survivor estimate

Keep the actual cover and all its original assignments. Separately, on the points avoiding the old odd rows with no 3, measure the union of the old even rows with no 3. Let $x_i^0$ be its first assignments, using increasing binary depth. This union ignores the ternary coordinate. Put
$$
       q_i^0=W_{S_i+3}/m_i,\qquad
       J_0=\sum_{3\nmid m_i}q_i^0,\qquad
       D_0=\tfrac12\sum_{3\nmid m_i}q_i^0 g_i
$$
with only even rows in these sums. By the avoidance ratio on primes above 3, $x_i^0\le\theta q_i^0$.

Let $O_c$ be the original assigned mass of all old rows involving 3 in trit $c$. As a measure on the old product the survivor in this trit is at least
$$
         \frac{\theta Q_A-\sum_i x_i^0}{3}-O_c .                       \tag{1}
$$
A point outside the no-three union lost to a row involving 3 must actually have been assigned to one of the latter rows. Thus (1) holds regardless of priority within the original list.

For a later increment in a prescribed trit, increase the old survival array to $\theta W_{T+3}$ under the positive transpose. For the part of the later cost with 3 absent, keep the assignments $x_i^0$ in that upper bound. Indeed assignments to rows disjoint from $T$ are still hits when the support $T$ is removed. The same upper bound on survival holds on every binary point with the appropriate conditional assignment densities, even though other old hits may then be ignored. This gives a deduction of at least $\sum_i x_i^0 g_i/2$ on the part with 3 absent. To see this, expand $L$ on each eligible row. It gives the multiplier $k_{Ti}$. Drop the nonnegative assignments on all binary increments and use the true base for the rest. Equivalently the true base and the jointly remaining binary increases separately satisfy the support comparison for the transpose.

Combine this with (1). For a single row the payment from $x_i^0$ and the gain from the improved survivor test are at least
$$
       \frac{x_i^0 g_i}2+\frac{\theta q_i^0-x_i^0}3
                       \ge\frac{\theta q_i^0 g_i}2 .                 \tag{2}
$$
No such ordering is used in the final word matrices.

Put $H=\tfrac12\sum k_T V_T^+$, let $\epsilon$ denote the small-loss limit and set $t=1-\epsilon$. Write $L=L(t)$ for the earlier single-color lower bound in (2) of the demand note, before trimming to certificate capacities. Let $U_o$ be the total nominal old mass on 3. Apply the same capacity-loss bound (1) of that note. Before trimming, the weighted later trit mass in each color is at least $L-U_o$. The gain from multiplying that part of the upper expression by $\theta$ is therefore at least $(1-\theta)(L-U_o)$. On the miss base, $\theta U_T$ together with its clipping error is at most $\theta V_T^+$ plus the old increase allowance **if the clipping term has the same $\theta$**. To account for that factor, first apply the estimate to $\theta$ times the retained later mass. Then add $(1-\theta)$ times its existing lower bound $L-U_o$. This uses the estimate after clipping to $d_T$ and before trimming to smaller $c_i$. The old sum of increase and tail allowances $E^*$ still suffices, since $\theta\le1$.

It follows that each trit demand increases by at least
$$
  (\theta-t)Q_A/3+\theta D_0+(1-\theta)(J_0/3+H+L-U_o).
$$
Use the smaller endpoint at $\theta=t,1$ and add it to $L$, obtaining $L'$. As in the demand note these are bounds before the extra loss $\sum (d_i-c_i)_+$. One can apply both arguments to any simultaneous trim directly to $c_i$. To check this, extend that trim at each vertex up to the canonical cap $d_i$ wherever necessary and discard any excess over $d_i$ elsewhere. The mass added on the extension is at most $(d_i-c_i)_+$. The canonical-cap argument uses no inherited links.

## 2. Keep the original assignments in the total test

For the total demand return to the integrated calculation with the original $x_i$. First retain all old assignment payments on the actual term with 3 absent in (2) of the mixed note, before any clipping at three. As above they give the deduction
$$
                     \tfrac32\sum_i x_i g_i .
$$
The inequality preceding (4) of the demand note also retains $\sum_{3\nmid m_i}\ell_i$ on the left, with $\ell_i=q_i-x_i$. Hence the no-three targets can be credited at their full allowances. For the other targets use the preliminary bound $\sum_i\ell_i\le111/8950$ from the preliminary comparison in [DEEPER.md](DEEPER.md), with the enlarged gap ceiling $.0111$ and the same minimum coefficient $.895$. A common lower bound on the gain is
$$
                 D=\tfrac32\left(\sum_i q_i g_i-\tfrac{111}{8950}\max_i g_i\right).
                                                                    \tag{3}
$$
This uses the total on the same old list, including absent candidates with $x_i=0$.

On the 3-increment use the upper survival $\theta W_{T+3}$. We can retain $(1-\theta)\sum k_T M_T$ as an extra payment on the **raw** increments and then apply the original clipping estimate unchanged. The newly proved three individual bounds imply $\sum k_T M_T\ge3L'-U_o$. Consequently for all $t\le\theta\le1$ the combined requirement is at least
$$
             L_\Sigma(t)+D+\epsilon(3L'-U_o),                       \tag{4}
$$
since the slope in $\theta$ of $L_\Sigma(\theta)+(1-\theta)(3L'-U_o)$ is $Q_A-(3L'-U_o)\ge0$. This inequality is checked. Only after (4) subtract the total loss to certificate capacities and select the surplus as in the demand note. Use the old large-loss estimate at the new $\epsilon$.

Both (2) and (3) strengthen prerequisites for the **one** three-color matrix. Their amounts never enter the final deduction as separate credits. The main binary proof is free to keep all its original assignment payments. No joint distribution of labels of a newly ordered row with an originally assigned one is being postulated.

[pressure.py](proofs/pressure.py) computes $g_i$ by a single subset sum. For the term from an edge $T\to T+p$ add its weighted mass at $T$ and subtract it at $T+p$. Summing on subsets of the complement of $S'_i$ retains it exactly when $T$ is disjoint from that set of primes and $p$ belongs to it. The pure unit term occurs only at $T$.
