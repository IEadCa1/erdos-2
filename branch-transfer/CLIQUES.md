# Which levels of a residue word must be compared together?

We describe all possible **totals** of pairwise agreements in a fixed clique of $n$ labels, at any number of levels and any integer branching widths. We also determine exactly which of the resulting inequalities define facets when every individual pair is kept. There is a small exception to a published facet conjecture for two levels.

The totals result gives an exact joint-law test when every pair has the same prescribed probability vector. On a general table the inequalities are necessary and can be used for any selected clique. They need not detect a failure that depends on the identity of the endpoints. Choosing the clique itself is a separate optimization problem.

The code is in [clique_levels.py](proofs/clique_levels.py) and [clique_tests.py](proofs/clique_tests.py). The optional price checker in [linear_prices.py](proofs/linear_prices.py) uses the proof to minimize uniform complete-graph prices without listing assignments.

## 1. The two-level exception in four vertices

In the two-level partition model of [Fairbrother, Letchford and Briggs, Section 3.2, p. 660](https://www.lancaster.ac.uk/staff/letchfoa/articles/2018-hierarchical-k-partition.pdf#page=8), an edge has variables $y,z$ for equality of the first digit and of both digits. With widths $k,k'$ these are equality modulo $k$ and $kk'$. The formulation also has assignment indicators $x$. Their inequalities (18), (19) and (20) concern the sums of $y$, of $z$, and of $k'z-y$ on a clique. We consider the convex hull of actual colorings under their constraints (9)–(17), and also its projection to $y,z$. There is no symmetry-breaking restriction.

Take a four-clique, $k=2,\ k'=3$. Inequality (20) is
$$
                        y(C)-3z(C)\le 3 .                            \tag{1}
$$
Conjecture 1, third item, would make it a facet since four has nonzero remainder modulo three. A tight coloring has all four vertices in one parent or splits them as three and one. A two-and-two split gives at most two on the left. In either tight case the three matching sums agree,
$$
         y_{12}+y_{34}=y_{13}+y_{24}=y_{14}+y_{23}.
$$
These supply two independent equalities beyond (1). The two-and-two partitions show they are not equations on the full hull. Thus (1) is valid and **not a facet**.

Of the $6^4=1296$ assignments, 216 are tight. Integer elimination gives dimensions 12 and 9 for the projected hull and face, respectively. With all the assignment variables kept the dimensions are 32 and 29. The loss of three dimensions has a general formula in Section 8. The [Lean check](lean/Clique.lean) verifies validity and the two extra equations on every coloring, then proves independence by evaluating the three forms on three assignments.

**Two-level conclusion.** Put $n=|C|$, and assume $k,k'\ge2$ and the respective size restrictions in that paper. The following applies to the edge hull and to the hull with assignment indicators.

| Inequality | Necessary and sufficient condition to be a facet |
|---|---|
| (18), $n>k$ | $n\bmod k\ne0$ |
| (19), $n>kk'$ | $2\le n\bmod(kk')\le kk'-2$ |
| (20), $n>k'$ | $n\bmod k'\ne0$, except $n=k'+1\ge4$ |

In particular the third item holds without the exception at $k'=2$, the mod-four case when $k=2$. We give the all-depth proof below. The comparison is to the wording of the cited conjecture. No claim of priority over other work on these polytopes is needed.

## 2. All totals on a fixed clique

Use $D$ levels with widths $b_t\ge2$ and $d_t=\prod_{j\le t} b_j$. Each word is a residue modulo $d_D$, with the low digits first. For a deterministic tuple let $Y_t$ count the unordered pairs agreeing modulo $d_t$. Set $Y_0=N=\binom n2$. We use the same notation for expectations under arbitrary joint laws. Define
$$
       s_t=Y_{t-1}-b_tY_t,\qquad
       L_q(n)=q\binom{\lfloor n/q\rfloor}{2}+(n\bmod q)\lfloor n/q\rfloor .
$$
The second quantity is the minimum number of equal pairs when the $n$ positions use $q$ symbols. Moving one item from a bin to a smaller one decreases the cost whenever the two sizes differ by at least two. Write
$$
         M_q(n)=N-qL_q(n)=\lfloor n/q\rfloor\binom q2+\binom{n\bmod q}{2}.
$$
For a nonempty subset $I$ of levels put $B_I=\prod_{i\in I}b_i$, $w_{I,i}=\prod_{j\in I,\ j<i} b_j$.

**Theorem 1.** For $n\ge2$ the attainable vectors of expected totals are exactly the solutions of
$$
 \begin{split}
              Y_t&\le Y_{t-1}\qquad(1\le t\le D),\\
       \sum_{i\in I}w_{I,i}s_i&\le M_{B_I}(n)
                        \qquad(\varnothing\ne I\subseteq[1,D]).      \tag{2}
 \end{split}
$$
Every linear objective on the totals can be optimized with $O(D^2)$ arithmetic operations, using a mixed-radix order for an attaining tuple. This bound concerns the value and the compressed description. Writing the $n$ actual words has an additional cost.

In particular, when every pair has the same prescribed probabilities $p_t$, take $Y_t=Np_t$. A realizing tuple for the expectations can be uniformly permuted among the $n$ positions. It then realizes every required pair probability. Conversely summing the prescribed entries gives the stated totals. At most $D+1$ such permutation laws suffice by linear dependence in the affine space of dimension $D$.

### A test using the first and the third digits

For $n=6$ and binary levels take the proposed equal-pair probabilities
$$
                        (2/5,2/5,1/10).
$$
The totals are $(6,6,3/2)$ and the contrasts are $(3,-6,3)$. All six consecutive-interval tests in (2) pass. Yet for $I=\{1,3\}$ the left side is $3+2\cdot3=9$ and the right side is 7. Changing the last probability to $2/15$ gives totals $(6,6,2)$, realized by a uniform permutation of $0,1,4,5,0,1$ modulo eight. By Theorem 2 below the nonconsecutive cut here defines a facet on **individual pairs**.

## 3. Why these tests are valid

Consider the first split, of width $b$, with child counts $n_1,\ldots,n_b$. Each deeper contrast in (2) is the sum of the same contrast computed inside each child. Induct on the number of levels. For an empty selection use the identity $0=M_1(n)$.

If the first digit is skipped, apply the induction hypothesis in every child with the same selected product $q$. The sum of the bounds is at most $M_q(n)$. To see this use
$$
             2M_q(n)=(q-1)n-r(q-r),\qquad r=n\bmod q .
$$
Combining residues $u,v$ below $q$ increases the bound by $uv$ when $u+v\le q$, or by $(q-u)(q-v)$ otherwise. Hence equality requires at most one nonzero remainder among the children, and this condition suffices when their own inequalities are tight.

If the first digit is selected, let $q$ be the remaining selected product. The induction bound is
$$
  N-b\sum_j\binom{n_j}{2}+b\sum_j M_q(n_j)
                 =N-bq\sum_j L_q(n_j)\le M_{bq}(n).                 \tag{3}
$$
The sum of the equal-pair counts in $b$ sets of $q$ bins is at least the minimum over all $bq$ bins. For equality, write $h=\lfloor n/(bq)\rfloor$. Each child size must lie between $hq$ and $(h+1)q$, inclusive, so its $q$ bins can all have size $h$ or $h+1$. This and tightness inside the children suffice.

These arguments prove the inequalities at deterministic tuples. They also give the equality conditions used below.

## 4. A mixed-radix construction and the converse

Choose an ordered list $\pi$ of distinct levels. For each integer from 0 through $n-1$, read mixed-radix digits in order $\pi$, least significant first, with the width belonging to each chosen level. Ignore any final quotient. Put these digits into their original positions and set every other position to zero.

**Simultaneous equality.** Every initial segment of $\pi$, regarded as a set $I$ in (2), attains its bound. Each level absent from $\pi$ has $Y_t=Y_{t-1}$. To verify the first assertion, again split the original first digit. If it has a place in the mixed-radix list, the subsequence at any given value of that digit is the initial run of integers with that place removed, allowing repetitions after a full period. The lower digits cycle first. Removing the place joins the successive cycles consecutively. Thus induction applies inside each child. If the digit is absent, only one child is populated.

If this digit is outside the initial segment, its runs have length divisible by $B_I$ before the final partial run. At most one child size fails to be divisible by $B_I$. If it belongs to the segment, in every complete run of $B_I=bq$ consecutive integers starting at a multiple of $B_I$ it occurs $q$ times at each value. The final partial run adds at most $q$ of each. Both cases satisfy Section 3.

**Decomposition of a price.** Maximize $\sum c_t Y_t$. Process the original levels from last to first, using the current coefficient $c_t$ at each step.

* If $c_t>0$, use $Y_t\le Y_{t-1}$, add $c_t$ to the preceding coefficient and freeze digit $t$.
* Otherwise substitute $Y_t=(Y_{t-1}-s_t)/b_t$, add $c_t/b_t$ to the preceding coefficient, and retain the nonnegative contrast price $a_t=-c_t/b_t$.

At level zero the contribution is constant. It remains to maximize the nonnegative linear combination $\sum a_t s_t$. For the current positive support $I$ subtract
$$
              \delta w_{I,i}\quad (i\in I),\qquad
              \delta=\min_{i\in I} a_i/w_{I,i}.
$$
The subtracted price has upper bound $\delta M_{B_I}(n)$ by (2). The new support is strictly smaller. Repeat down to the empty set. Reverse the order in which the levels disappear, breaking simultaneous ties in any order. All sets used by the procedure are initial segments of this list. The construction therefore attains all bounds at once, including the frozen digits. As a result every linear objective has the same maximum on (2) and on the actual tuples. This proves Theorem 1 by convex separation.

The bound needs at most $D$ scans of at most $D$ levels, with one multiplication per factor in an ordered scan. The supplied implementation uses sorted lists of active indices. The maximizing totals can be recovered with the same arithmetic bound, without expanding the tuple. Each initial segment gives one new contrast by a triangular system, and the other levels are frozen. This also supplies an explicit dual certificate.

## 5. Finding a violated set

In the natural order store, for each current product $p<n$, the largest partial weighted sum $V$ and a set achieving it. Skipping $i$ changes nothing. Including it takes $p,V$ to $pb_i,V+ps_i$. Once the product reaches $n$ the right side of (2) is the constant $N$. The best subsequent addition for a current product $p$ is $pH_{i+1}$, where
$$
              H_{D+1}=0,\qquad H_i=\max(H_{i+1},s_i+b_i H_{i+1}).
$$
Thus one need not keep any product at least $n$. At the end subtract $M_p(n)$ from the retained values and compare also with the earlier exits. The empty choice gives zero. A positive maximum gives a separating set. Before the threshold there are at most $n-1$ states per level. With identical radices only the number of retained digits matters for the product. The running time then takes $O(D\min(D,1+\log_b n))$ arithmetic operations. The word and clique counts are part of the input. These bounds do not cover a search over unknown cliques.

A rational realizing law can be obtained by column generation as in [ORACLE.md](ORACLE.md). Give each candidate column its agreement frequencies, using all permutations. Maximize the sum of its and the other columns' nonnegative weights, with the total at most one and upper bounds $p_t,1-p_t$ on the two outcomes at each level. At total one the specified means hold. Otherwise the dual prices give an objective to maximize by Section 4. A violation adds a new column. Theorem 1 precludes a failure to find one on feasible data. The implementation checks the resulting weights and totals directly.


## 6. From totals to individual pairs

Let $P$ be the convex hull of the $D\binom n2$ indicators of pairwise agreement at the $D$ levels. Also consider the extended hull with one indicator of each full word at each position. Only actual deterministic assignments generate these hulls. Call an inequality symmetric on the clique if it uses the same vector of pair coefficients on every edge.

**Theorem 2.** For $n\ge3$ the following is the exact list of symmetric facet directions of $P$. It is also the list of these same edge inequalities defining facets in the extended hull. In (2) take any nonempty $I$, put $Q=B_I$, and require $n>Q$.

* For $I=\{i\}$ require $n\bmod Q\ne0$. Exclude the case $i>1,\ n=Q+1\ge4$.
* For $|I|\ge2$ require $2\le n\bmod Q\le Q-2$.

In the excluded singleton case $i>1,\ n=Q+1\ge4$, the face has codimension exactly $1+(i-1)n(n-3)/2$. An inequality from this list on a specified clique is still a facet when put on that clique in a larger graph. The larger graph need not be complete.

We first give elementary linear-algebra facts used in the proof.

### Dimension

For the extended hull discard the last indicator per position, using the equation that its full set of indicators sums to one. The remaining dimension is
$$
                  n(d_D-1)+D\binom n2 .
$$
Indeed, in any affine identity take differences in two positions separately. This removes all terms except the matrix of pair costs for that edge. A matrix with all such rectangular differences zero has the form $r(a)+s(b)$. Here it is symmetric with a constant diagonal, so is constant. It is a sum of indicators of the successive prefix equalities with no constant term. It vanishes when the first digits differ. Varying the common prefix length from zero through $D$ forces every coefficient to vanish. Only one-position identities remain, and those are the discarded normalizations. The edge hull in particular has its full coordinate dimension. This proof also works on arbitrary graphs.

### An orbit calculation on edges

For an edge array $L$ put $d_i(L)=\sum_{j\ne i}L_{ij}$. Consider its orbit under vertex permutations. The following tests suffice for the orbit to span the entire edge space.

1. It has nonzero total.
2. Its degrees are not constant.
3. If $n\ge4$, some four distinct indices give $L_{ik}-L_{il}-L_{jk}+L_{jl}\ne0$.

If test 1 is omitted, a zero-total array passing the others spans the zero-total subspace. To see this, apply the two differences $1-(ij)$, $1-(kl)$ of permutation operators to $L$. A nonzero result is a scalar multiple of the alternating four-edge array, hence all its relabelings are available. An array $H$ perpendicular to all of them satisfies $H_{ij}=u_i+u_j$. Indeed $H_{ij}-H_{ik}$ is independent of the third index $i$, and the resulting differences are additive over triples by using a fourth index. For $n=3$ every edge array already has the indicated form. Orthogonality to all permutations of $L$ now says $u$ is perpendicular to all permutations of the degrees. Swapping two unequal degrees shows that $u$ is constant. A nonzero total forces this constant to be zero.

In particular the differences of a nonconstant-degree array and its relabelings span the zero-total subspace if test 3 holds. Apply the same double difference directly to the orbit and then compare the degrees.

## 7. Equality on the selected digits

Temporarily freeze all unselected digits at zero. The inequality then telescopes to $Y_{\max I}\ge L_Q(n)$ on the reduced tree. The tight assignments use $Q$ terminal symbols with sizes $q$ or $q+1$, where $n=qQ+R$.

Suppose first $n>Q$ and the remainder condition of Theorem 2 holds. We prove that any affine identity on the tight **edge** arrays of the reduced tree is a multiple of the total fine-agreement equation.

### Removing the internal levels

When there are at least two selected levels, process internal levels from deepest to shallowest. At the current level choose two sibling cells $A,B$ with $p\ge2$ terminal symbols each. Allocate the $R$ larger terminal classes preferentially to $A$ and last to $B$. The respective numbers there are
$$
                   h=\min(R,p),\qquad l=\max(0,R-Q+p).
$$
Since $2\le R\le Q-2$ and $2p\le Q$, one has $h-l\ge2$. Swap an entire larger terminal class in $A$ with a smaller one in $B$. Shallower levels stay fixed. Complete-word agreements stay fixed. Any deeper internal coefficients have already been eliminated.

The difference of agreement arrays on the current level passes the three orbit tests. Its total, up to orientation, is $h-l-1>0$. Unmoved members of the two siblings experience opposite degree changes. For test 3 take two positions from the moved large class and two from an unmoved large class in $A$. They exist since $q\ge1$ and $h\ge2$. Between the classes the agreements change, while inside them nothing changes. Both assignments and every relabeling are tight. Consequently the coefficient array at this level is zero.

### The terminal level

It remains to compare balanced partitions into the $Q$ terminal classes. Their degrees are not constant since $0<R<Q$. If $n\ge4$, an alternating four-edge difference is nonzero. Use two positions from each of two nonsingleton classes, or use a nonsingleton pair and positions from two singleton classes when that is the only nonsingleton. In the latter case the nonsingleton has size two by balance. The orbit calculation shows that differences span the entire zero-total space. Thus only a constant edge coefficient can remain. The same reasoning applies to a single selected level with $R\ne0$, which needs no internal-level step.

## 8. All skipped levels, and the exact exception

Subtract the multiple determined in Section 7 from a tight affine identity on the original tree. The residual identity is zero on the subspace where every skipped level is frozen. By the full dimension of the reduced edge hull, it is therefore a combination of the individual differences
$$
           A_{uv,t-1}-A_{uv,t}
             \qquad(t\notin I),                                     \tag{4}
$$
where here $A_{uv,0}=1$ and each $A$ is an indicator on a deterministic tuple. We can vary a single skipped level while keeping every other one frozen.

For such a level $t$, let $p$ be the product selected before it, $b$ the product selected after it, so $pb=Q$. Consider the $p$ possible selected prefixes before $t$. In a balanced assignment of the $Q$ terminal classes each prefix contains $b$ consecutive slots of sizes $q$ or $q+1$. Since $n>Q$, arrange that at least one prefix has size $m>b$. Within that prefix split off a child of size $b$ at digit $t$ and keep the remaining $m-b$ in a different child. In the first child place one position in each of the $b$ suffix slots. In the second give the same slots their remaining amounts, of sizes $q-1$ or $q$. Both populations are individually balanced. Every other prefix leaves this digit fixed.

The resulting tuple is tight. At the skipped split the first child has size divisible by $b$ and the other child is the only possible nonzero remainder. At earlier selected digits the populations before the split are unchanged from a balanced assignment. The conditions of Section 3 give equality throughout. This also works at $b=1$, after all the selected digits.

The vector (4) is one on pairs crossing that split and zero elsewhere. If $p>1$ there is an outside vertex. The degrees are nonconstant. For $n\ge4$ the alternating test uses two vertices from one side, one from the other and an outside vertex. If both sides are singletons use the single edge and two outside vertices. Thus the orbit spans every edge.

If $p=1$, this is a complete cut of sizes $Q,n-Q$. The sizes are unequal since $R\ne0$. If both sizes are at least two the three orbit tests hold. For $n=3$ only the first two tests are needed. The remaining case is $n=Q+1\ge4$. Under the allowed remainder condition this is possible only with a single selected level. In this case the split arrays are stars, whose span has dimension $n$. In every tight coloring the parent cells just before the selected digit have sizes $Q,1$ or there is only one nonempty parent, by the remainder condition for skipped digits. Thus (4) at each earlier level is always a star or zero. Every star has already been constructed separately at every earlier digit. The loss in dimension is exactly
$$
               1+(i-1)\left(\binom n2-n\right).
$$
This proves the desired positive cases and the exceptional codimension on the clique.

### Why all other cases fail

If $n\le Q$, equality forces all terminal words to be distinct. This follows either by (3) or by induction. At a selected first digit each child size is at most the remaining selected product. At a skipped digit the same bound $Q$ on child size still holds. The empty selection terminates with at most one position per cell. Thus every individual terminal agreement vanishes, giving more than one equation.

For $n>Q$ divisible by $Q$, sum the inequalities on all cliques obtained by deleting one label. Each pair appears $n-2$ times and $nM_Q(n-1)=(n-2)M_Q(n)$. The normals are not parallel. For $|I|\ge2$ split the selected list after one of its entries into nonempty parts with products $u,v$. If $n\bmod Q=1$ or $Q-1$, then
$$
                       M_{uv}(n)=M_u(n)+u M_v(n).
$$
This follows from the residue expression in Section 3. The inequality is the corresponding sum of two independent inequalities. Finally ordinary monotonicity in (2) is a sum of the individual pair inequalities. For $n\ge3$ these have more than one independent direction. Any symmetric supporting direction is a supporting direction of the projection in Theorem 1. A facet of the full pair hull can therefore only come from one of the displayed directions. Equivalently, express any valid total inequality by the dual decomposition in Section 4 and a nonnegative constant.

## 9. Assignment indicators and outside vertices

Averaging an affine identity on the tight colorings over all permutations of siblings in the tree removes the assignment terms up to a constant. These permutations act transitively on full colors and preserve all agreements. Subtract the averaged identity. We have only unary terms left.

When the selected fine classes have sizes $q,q+1$ with both sizes present, any particular position can be moved from a specified larger class to a specified smaller class keeping all other positions fixed. Choose their sizes before making this move. Consequently each unary coefficient is independent of the selected digits when the skipped digits are fixed at common values. These values were arbitrary. To vary one skipped digit, use the split of Section 8 and compare with the unsplit tuple. The selected digits have the same balanced population after the two children are recombined. Assign two arbitrary digit values at this split. The difference of the unary coefficients sums to zero on each relabeling of its nonempty proper moved subset. All these differences must therefore vanish individually. This works also for the star case. There are no further unary equations, proving the same codimensions in the extended hull.

Now allow any outside vertices. A tight clique coloring permits every choice of outside colors. Rectangular differences remove all edge terms on two outside vertices. Vary a single outside color. The resulting equation on the clique has only unary terms. Their just-proved independence forces the changes of each incident edge cost to be constant in the clique color. The rectangular-difference argument of Section 6 then removes these edges too. Outside unary terms must be constant. This proves the lifting assertion. Extra equalities in the failed cases persist when vertices are added.

## 10. Reproduction and use

~~~sh
python3 -B proofs/clique_tests.py
python3 -B proofs/clique_levels.py --labels 4 --radix 2 3 --facet 2
python3 -B proofs/clique_levels.py --labels 6 --radix 2 2 2 --agreement 2/5 2/5 1/10
python3 -B proofs/clique_levels.py --labels 6 --radix 2 2 2 --agreement 2/5 2/5 2/15
python3 -B proofs/clique_levels.py --labels 6 --radix 2 2 2 --weights 1 1 -3 --words
python3 -B proofs/clique_levels.py --labels 12 --price 1 3 4
python3 -B proofs/linear_prices.py examples/clique-12.json --depth 4
~~~

The two rational agreement calls produce a separating set or a mixture. For a mixture each row gives the weight, the digit list in order of increasing significance and the three totals. The weights example maximizes $Y_1+Y_2-3Y_3$, giving 16 with totals $(15,7,2)$. The supplied example uses a 12-word inequality on binary levels 1, 3 and 4. Its common fee is 544 integer units in the sample pricing convention. The matrix calculation still needs the legal law indices, a paid multiplier and full verification of the changed matrices.

The price checker recognizes the same coefficient vector on every pair of a complete graph, including independent flips on the last nonzero selected binary level. This is the only level flipped by that routine. Earlier comparisons are unchanged. It computes the optimum by Section 4 and verifies the returned tuple directly. The inputs follow [ORACLE.md](ORACLE.md). No new clique prices enter the proposed numerical bound.

The tests compute 250 face ranks in 62 small models using 75,279 canonical assignments. They check 992 linear objectives against enumeration, compare 300 separators with complete subset lists, verify 16 rational permutation mixtures and use one 128-level example with more than $10^{50}$ labels. The proof of the general results does not require the sample counts.
