# Further consequences of the branch argument

The notation and equation numbers refer to [Dyadic balance in distinct covering systems](paper/dyadic.pdf). Sections 1 and 2 here give generalizations. Section 3 explains the extra numerical certificate in Section 16 of the paper. Section 4 records the precise limits of the fractional example. OpenAI Codex assisted with the derivations, checks and writing.

## 1. A witness at every prime power

The combinatorial part of (9) works with any alphabet of size $p\ge2$. To interpret the words as prefixes of residues at a single prime, take $p$ prime. Work at depth $k\ge2$.

* Begin with $p+1$ vertices joined by all the edges of a clique. Each edge tests agreement through digit $k$.
* For $t=k-1,k-2,\ldots,2$, take a spanning tree on all current vertices. For each tree edge $xy$ add $p-1$ fresh vertices. Join these to one another and to both $x,y$. Every new comparison is through digit $t$. The abstract edge $xy$ used for the tree needs no budget of its own.
* Keep the original clique edges and every comparison added at each step. Require eligibility of each comparison at its indicated depth. Give the new vertices at step $t$ exact depth $t$. For the initial clique one may use $p$ vertices of exact depth $k$ and one deeper vertex.

The number of positions is $1+p^{k-1}$, since each expansion takes $v-1$ to $p(v-1)$. In a no-hit labeling with a common first digit, the auxiliary vertices at step 2 must use $p-1$ distinct symbols in the second digit. Their two endpoints must use the one remaining symbol. Along the spanning tree this forces a common second digit on all vertices present before step 2. Continue through digit $k-1$. At the last digit the initial clique has $p+1$ vertices and only $p$ choices. This proves the analogue of (9), with exactly the same factor $1/2$ for failures along an auxiliary cycle. It takes two changes to go around a nonconstant cycle regardless of the alphabet. If a position is null both incident edges fail.

For a prime $p$ treated last among the old axes, the first-hit argument of Section 6 gives a factor $p^t$ in place of $2^t$. Uniformity inside each assigned cylinder is the relevant feature. In each use of the argument one must recompute the ordering, avoidance weights and the base discrepancy for that choice of axis. Credits from different choices of last axis cannot simply be added.

One representation for the quadratic step uses the vectors $v_a=e_a-\mathbf1/p$ for the $p$ available symbols. Then $\langle v_a,v_b\rangle=\mathbf1_{a=b}-1/p$. For vertex $i$ with presence probability $a_i$, let $z_i$ be its unconditioned mean vector, giving the null symbol vector zero. The agreement probability between independent draws is $a_i a_j/p+\langle z_i,z_j\rangle$, and $\|z_i\|^2\le (1-1/p)a_i^2$. A positive semidefinite certificate can now be applied coordinate by coordinate. This construction is analytic. The archived numerical checks use $p=2$.

## 2. A family of tests on the actual row labels

At a fixed depth $D$, let the leaves be the residues modulo $2^D$. A node at depth $e$ specifies a low-bit residue modulo $2^e$. A descendant agrees on those low bits. For each actual row involving $2$ with largest prime at most $L=239999$, assign the price $\pi(m)$ of Section 14 to the node of depth $\min(D,v_2(m))$ corresponding to its residue. Let $C_s$ be the total of these prices at node $s$. Include the old rows. Define

$$
B_e=q_e+v_e\quad(1\le e<D),\qquad
B_D=\sum_{e\ge D}(q_e+v_e),\qquad A=Q_O-M .
$$

For a cover there must exist nonnegative node allocations $\theta_s$ and a nonnegative tail allocation $t_b$ on each leaf with

$$
\theta_s\le C_s,\qquad \sum_{|s|=e}\theta_s\le B_e,\qquad
\sum_b t_b\le T_*,\qquad
A\le 2^D t_b+\sum_{s\preceq b}2^{|s|}\theta_s .
$$

These are exactly the mass inequalities preceding (13), with upper budgets at each level. They can be relaxed by raising the budgets or by discarding some caps. For a probability vector $\nu$ on the leaves put $\nu_s=\sum_{b\succeq s}\nu_b$. Testing against $\nu$ gives

$$
 A\le 2^D T_*\max_b\nu_b+
 \sum_{e=1}^D 2^e\min_{\lambda\ge0}
 \left(\lambda B_e+\sum_{|s|=e}C_s(\nu_s-\lambda)_+\right).
$$

The minimum at each level is the value obtained by filling nodes in decreasing order of $\nu_s$ up to their caps. This follows by exchanging mass between a less valuable occupied node and a more valuable unfilled node. Conversely these inequalities for every $\nu$ imply feasibility of the displayed allocation problem by finite minimax. Equivalently, separate the compact convex set of attainable leaf vectors from the orthant of vectors at least $A$. A separating vector must be nonnegative and can be normalized to sum to one.

The transversal in (13) is a closed-form choice of test. It leaves all but one descendant of each selected parent at weight zero. The lemma can also test a given set of moduli and labels without assuming any one of the plotted patterns. The standard-library script `proofs/tree.py` evaluates a proposed test exactly and includes small exhaustive checks. The relaxation need not describe a covering even if it is feasible.

## 3. Linking the same future labels across histories

At a given depth and a fixed remaining modulus the compatible columns contribute unit vectors in the same coordinate. Averaging their insertion order gives each the same increment per unit. Enlarging the odd root by divisibility increases the preceding input and the number of such columns. Hence the price of every already present column is nondecreasing. This proves (14) even for an arbitrary fixed subset of labels. It is important to use one common order on the remaining moduli for all roots.

Here is a minimal separation from free choice of labels. Take two root types with probabilities $2/3,1/3$. One column is available at both types, and another is available only at the second. With a linear price of one per column a rule assigning all first-type contributions to the even branch and all second-type contributions to the odd branch has balanced totals $2/3$ and $2/3$. It is impossible for those two conditional assignments to come from one label on the common column. They violate (14) with $r=1/2$.

In the code put $F_{S,j}=\mathbb E[\mathbf1_{T=S}F(2^j N)]$. The unweighted positive prices for the two future groups, before multiplication by $W_S$, are

$$
 p_S^*=\tfrac12(F_{S,1}-F_{S,0}),\qquad
 g_S^*=\sum_{j\ge2}2^{-j-1}F_{S,j}-\tfrac14F_{S,1}.
$$

The negative term in the second formula comes from shifting the summation index. The upper estimates use the upper sums on positive coefficients, the lower sums on negative coefficients and the same linear tail as in Section 10. The lower estimates in the proof are obtained first at individual depths. Within each of the two groups one may thin the entire mass proportionally to the lower total so that the normalized sign is unchanged. If $S'=S\cup\{q\}$, then $\Pr(T=S')/\Pr(T=S)=1/(q-1)$. Multiplying this ratio by the lower unconditional price at $S$ divided by the upper one at $S'$ gives an admissible coefficient for (14). The ratios are checked and rounded down.

For a depth beyond parity write $\mu_s=(\widehat Y+\eta X)(s)$ for a given prefix $s$. At fixed $t$ the sum over all prefixes of length $t-1$ of $|\mu_{s0}-\mu_{s1}|$ is bounded by $R_*$. Indeed choose the heavier child in every sibling pair. The selected union has measure $1/2$, so the calculation in (10) applies unchanged. The current numerical certificate uses this inequality only for $t=1$. Exploiting all these simultaneous constraints without allowing a single congruence to use incompatible labels is a further question.

## 4. What survives in the fractional relaxation

The example in Section 13 distributes each row over all binary labels. It satisfies the branch bounds at every depth, and (14) holds with all normalized differences zero. The fractional assignments are not possible residue choices for a distinct cover. The example is an obstruction to obtaining the target from that relaxed system alone. It gives no lower bound on the minimum modulus of an actual covering. In particular, when a lift needs 15 rows, replacing those rows by a fictitious mass spread across several lifts can erase the counting information in Section 15.

## 5. Two steps beyond fractional splitting

The [integral-label obstruction](paper/obstruction.pdf) gives a stronger limitation. Even requiring genuine residues cannot suffice in the particular fixed-order additive comparison tested there. It is essential that the pricing order be fixed before sampling the labels. No assertion is made about all orders for one common assignment.

The [concentration inequalities](paper/dispersion.pdf) in Sections 1–6 keep the positive-part function on each actual binary branch before summing over branches. They exclude the finite construction from that obstruction note. At an arbitrary depth the first method computes a nonnegative loss at each parent, and the second uses one measure for the activating set simultaneously for all depths. This pair of arguments illustrates why a fixed additive price can miss constraints that survive the nonlinear comparison. Neither argument proves that every possible labeling must exhibit a large enough loss.

## 6. Changing the set of retained coordinates

Sections 7–9 of the concentration paper keep the first two prime coordinates together. A bound on the true load of a bundle can be interpolated into the load before nesting, provided all resulting column coefficients stay nonnegative. This permits a test even when the subgroups are not linearly ordered by inclusion.

The second finite construction in the obstruction note illustrates why a different coordinate may be needed. At the fixed scalar schedule, its conditional comparisons all pass on the binary coordinate, but averaging on the units modulo 3 rules it out. The deleted-coordinate and divisibility inequalities describe how to test this issue without knowing all the labels of a hypothetical covering.
