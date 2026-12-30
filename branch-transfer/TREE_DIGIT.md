# A sharp comparison for a prefix tree against a single digit

A large binary alphabet can make the lattice of ideals much too big to enumerate. The following computation for one tree and one single digit only needs a list of subsets of the **digit alphabet** at each tree node. For a trit the list has four entries, regardless of the height or branching of the other tree.

There are two certificates. One is a packing of colors at nodes of the prefix tree. The other assigns prices to the edges of the tree and produces a nonnegative, separately **modular** witness on the entire product of ideals. They give the exact optimal coefficient when the budget is at least the largest row sum, and sometimes with a smaller budget. With no hypothesis on the budget the second certificate is an upper bound, and a scaled first certificate is a lower bound.

## 1. Model and statement

Let the first axis be a rooted prefix tree with constant branching within any one level. All leaves have the same depth, at least one. Every internal vertex has at least two children. Let $n$ be the number of leaves. The other axis consists of a single digit with $q\ge2$ possible symbols, here called colors. Both axes are uniform. Every nonroot vertex of the tree is a marker. An ideal $X$ is closed under taking nonroot ancestors. Write $P_x$ for a leaf path, $C_i$ for all markers through level $i$, and $O=(\varnothing,\varnothing)$. The second ideal is any subset $Y$ of the colors.

Let $R,N$ be real and separately supermodular on these ideals. In other words, at fixed value of either ideal, replacing two other ideals by their intersection and union never decreases the sum of the two values. Let $D=N-R$ be nonnegative on the whole product. If there are $n_i$ vertices at level $i$, put $b_i=n/n_i-n/n_{i+1}$ except at the last level where $b_i=1$, with $n_0=1$. Put $t_\varnothing=q-1,\ t_{[q]}=1$ and
$$
 L(N)=\sum_i b_i\sum_{Y=\varnothing,[q]}t_Y N(C_i,Y)
                -\sum_{x,j}N(P_x,\{j\}).
$$
Here the inner sum is over the two indicated sets. We use total units throughout. The meaning for weighted insertions and the realization of the abstract counterexamples are as in Section 2 of [the twelve-cell theorem](WEIGHTED_TWELVE.md).

For a budget $a\ge0$ and nonnegative weights $w_{xj}$, let $C_a(w)$ be the largest number for which
$$
      a L(N)+\sum_{x,j}w_{xj}D(P_x,\{j\})
                         \ge C_a(w)\,D(O)                            \tag{1}
$$
for all such functions.

**Theorem.** Let $P(w)$ be the packing number in Section 2. Then
$$
             C_a(w)\le P(w),\qquad
             C_a(w)=P(w)\quad\text{if }a\ge\max_x\sum_j w_{xj}.       \tag{2}
$$
More precisely, any feasible packing of value $c$ proves $C_a(w)\ge c$ when its own budget (5) fits. With an arbitrary budget one can always use the factor $\min(1,a/a_*)$ on the lower certificate requiring budget $a_*>0$. The upper bound in (2) holds even at zero budget. In the special case $a=0$, $C_a(w)=0$ by taking $R=0$ and $N$ the indicator of the empty pair.

For $V$ tree vertices including the root, the main linear program has $1+(2^q-q-1)V$ variables and $O(2^q V)$ inequalities. This is a size bound for the program, not a running-time assertion for a particular simplex implementation. Both rational certificates can be checked by tree traversals. For fixed $q$ the number of arithmetic operations to check them is linear in $V$.

## 2. Pack subsets of colors

Adjoin one extra outgoing edge to each leaf, with a null head outside the tree. Put $o$ for the root. For each vertex $v$ let $L_v$ be its set of descendant leaves and let $w_{vj}=\sum_{x\in L_v} w_{xj}$. Give a null head zero weight and no descendant leaves. For an edge $e=(v,u)$ write
$$
            U_{ej}=w_{vj}-w_{uj},\qquad d_e=|L_v|-|L_u|>0 .
$$
These count the weights and the leaves on paths that contain $v$ and omit $u$.

At each vertex $v$ put a nonnegative number $x_{vB}$ on each subset $B$ of at least two colors. All values at null heads are zero. On **every** edge require
$$
 y_{eB}=x_{vB}-x_{uB}\ge0,\qquad
 \sum_{B\ni j} y_{eB}\le U_{ej}\quad(j\in[q]).                        \tag{3}
$$
One can think of a unit of $y_{eB}$ as the simultaneous use of a unit of each of the indicated colors. The number of empty color sets obtained from such a unit is $|B|-1$. Write
$$
     F_v=\sum_B(|B|-1)x_{vB},\qquad
     P(w)=\max_x\min_{o\to u}(F_o-F_u).                             \tag{4}
$$
The maximum is over (3). Zero is feasible, and the variables are bounded by summing along paths to the exterior. The common value $c$ to be maximized is required to be nonnegative, with $c\le F_o-F_u$ at every root edge. A packing requires the budget
$$
 a_*=\max_{e=(v,u)}\frac{\sum_j U_{ej}-(F_v-F_u)}{d_e} .            \tag{5}
$$
Every quotient is nonnegative and is at most the largest input row sum. This test can be used on any candidate, including an optimal candidate. The budget may depend on the choice among several optimal packings.

For a trit the four entries at a vertex refer to the three distinct pairs and the whole triple. With just two colors only their pair is needed. The first axis may have varying radices. In particular the same system of inequalities works on $2^d\times3$, $3^d\times5$ and products such as $[2,3,2]\times3$.

## 3. Two orderings of a prescribed marker distribution

For an ideal include the root automatically when speaking of membership. A nonnegative list of masses $a_v$ decreasing from parent to child is the list of marker masses of a measure on ideals of total mass $a_o$. Take the ideal at threshold $t$ to contain the vertices with $a_v\ge t$, and integrate over $0<t\le a_o$. This gives a chain of ideals. In the opposite direction every measure on ideals gives such a list. These statements include the mass at the empty ideal.

**Maximum.** At fixed masses the chain measure maximizes the integral of any supermodular function on ideals. Order vertices by decreasing mass, parents first at ties. On a sampled ideal insert its members in this order. Each insertion increases the value by at most its increase after all preceding vertices, by supermodularity. Multiply by the mass of that vertex and add the initial value times the total mass. This is exactly the integral on the chain.

**Minimum when the masses come from paths.** If the prescribed masses are obtained by weighting full leaf paths, that path distribution minimizes the integral. In fact an inserted vertex $u$ of parent $v$ has marginal at least $f(P_u)-f(P_v)$, where $P_v$ now denotes the path just to $v$ and $P_o=\varnothing$. All ancestors of $u$ necessarily precede the insertion. After integration this lower bound telescopes along each weighted leaf path. This works for arbitrary signed function values. Only the distribution weights must be nonnegative.

The second comparison is why a scheme on marker counts can use actual observed paths and still complete a rearrangement at the end. Neither ordering requires integral input data.

## 4. First pass and the payment at the empty pair

Extend the list of $x_{vB}$ to all **nonempty** color sets by taking
$$
             x_{v,\{j\}}=w_{vj}-\sum_{B\ni j,\ |B|\ge2}x_{vB}.
$$
By (3) these are nonnegative and nonincreasing on the tree, including the edges out of leaves. Now set
$$
           M_v=\sum_{B\ne\varnothing}x_{vB}
                     =\sum_j w_{vj}-F_v .
$$
For each nonempty $B$ take a measure $\nu_B$ on ideals with masses $x_{vB}$, for instance the chain from Section 3.

For any one color $j$ the measure $\sum_{B\ni j}\nu_B$ has total and marker masses exactly those of the observed paths weighted by $w_{xj}$. Apply the minimum rule to $R(\cdot,\{j\})$. At a given $X$ combine the singleton colors in $B$ by intersections and unions. Since each new color is disjoint from the preceding union, this gives $B$ and $|B|-1$ copies of the empty color set. We have proved
$$
 \sum_{x,j}w_{xj}R(P_x,\{j\})
 \le\sum_{B\ne\varnothing}\int R(X,B)\,d\nu_B+
                         \int R(X,\varnothing)\,d\pi ,
$$
where $\pi=\sum_B(|B|-1)\nu_B$. Its marker masses are $F_v$. Replace it by its chain measure $\pi^*$ using the maximum rule. The mass of the empty ideal in that chain is exactly $F_o-\max_{o\to u}F_u$. Changing every $R$ to $N$ therefore increases the right side by at least $c D(O)$.

## 5. Completion with the same budget on every cell

Assume $a\ge a_*$. The numbers $r_v=a|L_v|-M_v$ decrease from parent to child and down to zero at the null heads by (5). Take a measure $\xi$ with these marker masses. For each $j$ the reserve of weight $a-w_{xj}$ on the original paths is nonnegative. Indeed the leaf edge in (5) gives $M_x\le a$ and $M_x\ge w_{xj}$. Its prescribed marker masses are exactly those of
$$
                  \xi+\sum_{B\ne\varnothing,\ j\notin B}\nu_B .
$$
Use the minimum rule again, this time on $N(\cdot,\{j\})$ with the reserve. For each copy in $\nu_B$ we now have $B$ and every complementary singleton at the **same** $X$. Sorting these produces the full color set and $q-|B|$ empty sets. For each copy in $\xi$ use all $q$ singleton colors. Do not change the previous measure $\pi^*$.

The resulting full color sets have marker masses $r_v+M_v=a|L_v|$. The empty color sets have masses
$$
       F_v+(q-1)r_v+\sum_{B\ne\varnothing}(q-|B|)x_{vB}
                                              =(q-1)a|L_v|.
$$
Finally use the maximum rule separately on the full and empty colors. This gives exactly the product of complete levels with coefficients $a b_i t_Y$. Subtract the original full sum of path values of $N$. The result is (1) with $c$ on the right. Scaling all $w,x$ by the same factor in $[0,1]$ scales both the price and (5). Increasing the observed weights afterwards only helps, since $D\ge0$.

## 6. Upper witness by pricing boundaries

Assign nonnegative prices $p_{ej}$ on the edges with one price per color. Put $\lambda_e\ge0$ on root edges with sum one and use zero on every other edge. For every ideal $X$ take the outgoing boundary $\partial X$ of the root together with $X$, including null edges. A sufficient upper certificate is
$$
 H(X,Y)=\sum_{e\in\partial X}
   \left[\sum_{j\in Y}p_{ej}-(|Y|-1)\lambda_e\right]\ge0
              \quad\text{for all }X,Y.                              \tag{6}
$$
This function is modular in each coordinate. In the tree variable the boundary indicator of $e=(v,u)$ is the difference of its two membership indicators, with the stated conventions at the root and null heads. In the color variable the summand is affine in the individual indicators. In particular $H(O)=1$, and $R=-H,N=0$ are a valid example. Their cost in (1) is
$$
                \sum_{e,j} p_{ej} U_{ej}.                           \tag{7}
$$
Thus (7) is an upper bound regardless of $a$.

**Why an upper certificate of value $P(w)$ exists.** Take the ordinary finite linear programming dual of (3)–(4), with multipliers $p_{ej}$ on the capacities, $\lambda_e$ on the root comparisons and nonnegative multipliers on $x_{uB}-x_{vB}\le0$ for non-null edges. The nonnegative variable $c$ requires $\sum\lambda_e\ge1$. Normalize the root multipliers to sum one by decreasing them proportionally. In the next argument this only increases each needed boundary sum for $|B|\ge2$.

For a fixed $B$ of size at least two, in the dual column inequalities sum the columns $x_{vB}$ for the vertices of any ideal including its root. The terms from the monotonicity constraints cancel inside, and their remaining boundary contribution is nonpositive. The remaining sum is precisely (6) at $Y=B$, so it is nonnegative. For singletons and the empty set this follows from the signs. The dual objective is exactly (7). Both programs are feasible with bounded value, so finite linear programming duality gives the desired cost. This proves (2).

One can check (6) directly, without trusting a solver. For a given $Y$ work upwards from the leaves. Given that $v$ is inside, each outgoing edge either pays its displayed cost or admits the child, in which case pay the minimum computed below that child. At a null edge only the first option exists. Sum these separate minima. The answer at the root is the smallest boundary price for $Y$. This takes $O(V)$ operations per color set after preparing the edge costs. Matching values of (4) and (7) finish the check.

## 7. A checkable fractional example modulo 24

Read the binary residues in ordinary order and use trit columns 0, 1, 2. Let
$$
 W=\begin{pmatrix}
 0&0&1\\2&2&0\\2&0&0\\0&2&1\\1&0&2\\0&1&1\\2&0&0\\0&2&0
 \end{pmatrix}.
$$
The minimum whole-cell deletion cost of [TRIT_PRUNING.md](TRIT_PRUNING.md) is three. Its two computed lower numbers are two and one. The sharp price at budget four is **$5/2$**, or $5/48$ on dividing by 24. Here are the nonzero nonsingleton stocks in order $01,02,12,012$. All omitted nodes have zero stock.

| Node | $01$ | $02$ | $12$ | $012$ |
|---|---:|---:|---:|---:|
| Root | $1/2$ | $5/2$ | $1/2$ | 0 |
| Even | 0 | 1 | 0 | 0 |
| Odd | $1/2$ | 0 | $1/2$ | 0 |
| $0\bmod 4$ | 0 | 1 | 0 | 0 |
| $1\bmod 4$ | $1/2$ | 0 | 0 | 0 |
| $1\bmod 8$ | $1/2$ | 0 | 0 | 0 |
| $4\bmod 8$ | 0 | 1 | 0 | 0 |

The two root differences of $F$ both equal $5/2$. Formula (5) requires only $7/2$. For the upper certificate put $\lambda=1/2$ on each root edge. Give the edge to even the vector $(1/2,0,1/2)$, and the edge to odd $(0,1,0)$. Give the edge from even to $0\bmod4$ the vector $(0,0,1/2)$, and both the edge from $0\bmod4$ to $0\bmod8$ and the null edge from $0\bmod8$ the vector $(1/2,0,0)$. All other prices vanish. The two root vectors cost two in total. Of the other three vectors only the edge leaving $0\bmod4$ costs anything, namely $1/2$ at residue 4. The tree minimum in Section 6 verifies nonnegativity in all eight color sets.

## 8. Computing another instance

Use Python 3.10 or later. The [solver and certificate checker](proofs/tree_digit.py) read ordinary row order. In [the example](examples/tree-twenty-four.json) the radices are written from the low digit up. Rational weights may be entered as strings. Omitting the budget chooses the largest row sum.

~~~sh
python3 -B proofs/tree_digit.py examples/tree-twenty-four.json
python3 -B proofs/tree_digit.py examples/tree-twenty-four.json --check examples/tree-twenty-four-proof.json
python3 -B proofs/tree_digit.py examples/tree-twenty-four.json --write new-proof.json
python3 -B proofs/tree_digit.py
~~~

The second command verifies [both witnesses](examples/tree-twenty-four-proof.json) without simplex pivots. Stock indices are bit masks on the colors. List vertices by level, then by numerical residue. Edges are listed by their tail, then by the numerical order of the child, with one null edge at a leaf. Each price row begins with $\lambda$.

The [small tests](logs/tree-digit.log) include all 119 priced representative rays from the twelve-cell computation at a sufficient budget, 48 independent two-column comparisons with the path formula, further mixed radices and rejection of corrupted prices. The budget condition in (2) is sufficient. It can be wasteful. The sharper twelve-cell law and path formula remain useful when some row costs more than the available budget. None of these local results alone determines a numerical bound on the least modulus.
