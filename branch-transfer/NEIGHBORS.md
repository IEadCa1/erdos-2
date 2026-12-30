# Two later words linked through one old vertex

The raw agreement comparison has no payment between two later words. Nevertheless, a pair of later words with a common old neighbor imposes a cost on the parity test. The construction below strengthens only the right side of the first contrast. It adds no edge to the matrix and changes no certificate price. All allowances and error terms refer to [MIXED.md, Section 6](MIXED.md).

## 1. Do not drop the total payment

Use the adjusted first weights $u_i$ on old vertices and $v_j$ on later vertices. They are nonnegative. Write $s_i$ for the signed mean of an old vertex, $a_i$ for its mass and $t_j$ for the signed mean of a later probability law. Retain only the old-later payments with lesser binary depth equal to one. Let $m_{ij}$ be half the price of such an agreement, with $L_i=\sum_jm_{ij}$. It has been subtracted at both endpoints to form $u,v$.

Take $C_i$ to be a certified lower bound on $q_i(c_i-U_\infty/Q)$, using the available coefficient after any change in [FIFTH.md](FIFTH.md). Here this lower bound is evaluated on the full allowance, before pooling unused vertices. The test of the adjusted weights gives $L_i\le C_i$. Let $R$ denote the first contrast bound including the tail, interval and thinning errors. The argument of the mixed note before dropping the total subtracted payment yields
$$
 \left|\sum_i u_i s_i+\sum_j v_j t_j\right|
 +\sum_{ij}m_{ij}(a_i+s_it_j)
 +\sum_i(C_i-L_i)(1-a_i)\ \le R.\tag{1}
$$
Indeed the signed part of a payment is $m_{ij}(s_i+a_i t_j)$ and its total is $m_{ij}(a_i+s_it_j)$. Replacing $a_i t_j$ by $t_j$ in the signed part costs at most $L_i(1-a_i)$ at vertex $i$. The remaining allowance in (1) still includes the entire total. All price reductions here are constant on the chosen groups.

Take $\eta_i=\min(1,(C_i-L_i)/L_i)$ at $L_i>0$, zero otherwise. Since $a_i+s_it_j\ge0$, (1) implies
$$
 \left|\sum_i u_i s_i+\sum_j v_j t_j\right|+P\le R,\qquad
 P=\sum_{ij}\eta_i m_{ij}(1+s_i t_j).\tag{2}
$$
The second part of (1) covers the terms with $a_i$ and the last part covers the remaining missing mass. Pooled vertices have no incident payment and use $\eta_i=0$.

## 2. Remove the sign at the common old neighbor

The elementary inequality
$$
       1-t_jt_k\le(1+s_i t_j)+(1+s_i t_k)
$$
holds throughout the unit cube. For $s_i=1$ and $-1$ it follows from $(1+t_j)(1+t_k)\ge0$ and $(1-t_j)(1-t_k)\ge0$. Interpolate for the other signs. Multiply by $\eta_i m_{ij}m_{ik}/L_i$ and sum to obtain
$$
         2P\ \ge\ \sum_{j,k}
           \left(\sum_{i:L_i>0}\eta_i \frac{m_{ij}m_{ik}}{L_i}\right)
                         (1-t_jt_k).\tag{3}
$$
This is a sum over **ordered** pairs, including $j=k$. Every summand is nonnegative.

For each old vertex $i$ choose a common lower bound $\rho_i$ on $m_{ij}/v_j$ for every individually represented later vertex $j$ of positive weight whose support is disjoint and whose lesser depth with $i$ is one. A missing price forces $\rho_i=0$. Form
$$
             \gamma_i=\eta_i\rho_i^2/L_i
$$
with zero when $L_i=0$. An old vertex of exact depth one may serve all later depths. An old vertex at greater depth may serve only two later vertices both at depth one. For an ordered pair let $\Lambda_{jk}$ be the sum of $\gamma_i$ on these eligible common neighbors, requiring disjointness from the union of the two later supports. Then the coefficient in parentheses in (3) is at least $v_jv_k\Lambda_{jk}$ for all such individually represented pairs.

## 3. One-dimensional maximization

Let $A$ be the individually represented later vertices, $W=\sum_{j\in A}v_j$, and $U$ the total weight of all other vertices including all old vertices. Given a lower bound $P_0\le P$, put $H=U+\max(0,R-P_0)$. From (2) we have $|\sum_{j\in A}v_jt_j|\le H$. For every $g\ge0$,
$$
 \boxed{2P\ \ge\ g(W^2-H^2)
          -2\sum_{j,k\in A}v_jv_k(g-\Lambda_{jk})_+.}\tag{4}
$$
Use (3), replacing the coefficient $\Lambda_{jk}$ by $g$ and paying the possible loss using $1-t_jt_k\le2$. The new main sum is $g(W^2-(\sum_{j\in A}v_jt_j)^2)$. This proves (4).

The right side is piecewise affine and concave in $g$. The program tries zero and the knots $\Lambda_{jk}$. One pass gives a new lower bound on $P$ to substitute into (2). It makes three passes starting from zero. Each step is a separate implication, with no fixed-point assumption.

To sum over ordered pairs, first add the $v$ weights within each support. The subset sums of the desired union masses are the squares of the subset sums of these weights. Invert by subtracting submask sums, one bit at a time. Do the same with just the first-depth labels. Their difference counts pairs for which at least one depth exceeds one. A second subset sum over the old $\gamma_i$ supplies the eligible coefficient at each complement. This uses $O(k2^k)$ additions for $k$ odd primes beyond the original edge list.

## 4. Integer implementation and scope

In [neighbors.py](proofs/neighbors.py), $m,L,u,v$ are integer multiples of $1/S$, $S=2^{60}$. In their integer units, with $r=\lfloor S\rho_i\rfloor$ and $b=\min(L_i,C_i-L_i)$, use $\lfloor r^2 b/L_i^2\rfloor$ as the lower numerator of $\gamma_i$ over $S$. Both the number of expected positive neighbors and the number of present payments are checked. The union sums are exact integers over $S^2$. Round $H$ upwards and round (4) down to units of $1/S$ after division by two.

The charge in Section 9a of the main paper now uses $\alpha_1\max(0,R-P_0)^2$ at level one. All higher levels use their original bound. Nothing from (3) is added directly to the agreement deduction. The program checks the method on 200 rational models, including incomplete sets of paid neighbors. The supplementary file [Neighbors.lean](lean/Neighbors.lean) verifies the sign and penalty inequalities.

In [LIMIT.md, Section 11](LIMIT.md) the two witness laws have a reserve in their adjusted-contrast constraints. Specifically the change in signed imbalance is at most the whole expected agreement payment, and the uniform comparison exceeds all those payments by at least 0.0040590878721760. Consequently the obstruction there still applies if each prescribed first contrast bound is reduced by at most 0.004. A method requiring a larger reduction or imposing a different test on the laws needs a separate argument.
