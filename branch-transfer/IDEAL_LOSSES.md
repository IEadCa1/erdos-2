# A finite description of the loss cone on any rectangular grid

This note continues [LOSS_PROFILES.md](LOSS_PROFILES.md). It allows several independently truncated axes, several levels on each, and arbitrary finite branching from one level to another. We prove an exact reduction to **nonnegative functions separately submodular on prefix ideals**. It leads to one additional inequality on the grid of parity, mod four and a trit. A closed formula for an arbitrary chain with one more two-position axis is given in [CHAIN_AND_TRIT.md](CHAIN_AND_TRIT.md).

The result is for a class of rearrangement arguments. It gives necessary tests for any particular continuation in that class. The realizations of arbitrary points below use the freedom to choose the cost function and supplementary columns. They need not be prices arising from a covering.

## 1. Definitions and statement

For axis $i$ take a rooted tree with depths $0,\ldots,d_i$. Each node at depth $j-1$ has $b_{ij}\ge2$ children. Write $B_{i0}=1$ and $B_{ij}=\prod_{h\le j}b_{ih}$. The $B_{ij}$ prefixes at depth $j$ are equiprobable. Our variables are the **nonroot** nodes, and their order is ancestry. A prefix ideal $U$ contains the nonroot ancestors of every member. Let $P_{i,e}$ be a single path down to depth $e$, $C_{i,e}$ the set of all nodes through $e$, and let both be empty at $e=0$.

Retain the column model and allowed functions of the preceding note. The observed axes have a grid of cutoff tuples $\mathbf e$. Other axes, with no truncation, may also be arranged. In particular we allow one auxiliary binary digit. At $\mathbf e$, delete a column if any of its requirements exceeds the corresponding cutoff. Write $L(\mathbf e)$ for the expected loss, with the nested value taken first in the difference.

**Theorem.** A table $L$ occurs if and only if there exists a function $H$ on tuples of prefix ideals such that

1. $H\ge0$ and $H$ is invariant under the independent automorphisms of the rooted trees.
2. In any one tree, fixing the other ideals, one has
$$
             H(U)+H(V)\ge H(U\cup V)+H(U\cap V).                     \tag{1}
$$
3. On the path tuples,
$$
        H(P_{1,e_1},\ldots,P_{k,e_k})=L(\mathbf e).                  \tag{2}
$$

If only some entries of the table are specified, impose (2) just there. No inequality like (1) is imposed between changes in two different axes.

This is a finite linear feasibility problem with a simple local test. In one tree let $u,v$ be two distinct minimal nodes outside an ideal $U$. Require
$$
                  H(U+u)+H(U+v)\ge H(U)+H(U+u+v).                   \tag{3}
$$
These inequalities imply (1). Move from a smaller ideal to a larger one by adding one minimal available node at a time. The increment at an unadded available node can only decrease. Apply this comparison to the successive additions from $U\cap V$ to $U$ and the same additions from $V$ to $U\cup V$.

## 2. Necessity by averaging ideals

Introduce a marker for each nonempty prefix on each observed axis. A column with several requirements contributes when all its required markers are on and its remaining tests pass. At a fixed realization of the other axes, evaluate the cost as a function of the active markers. This function is supermodular. Indeed on turning on one marker both the input already present and the nonnegative vector newly activated are nondecreasing in the other markers. Use increasing differences and monotonicity in that order.

Restrict to prefix ideals. Write $R$ for the cost after averaging the unobserved axes with real labels, $N$ after nesting those axes. We have $N\ge R$ by ordered insertion, for every fixed marker set. The expectations are separately supermodular on prefix ideals because intersection and union keep ideals. Average both functions over independent tree automorphisms. This preserves their order, their inequalities, the values on complete levels and the real mean on every path tuple.

For a single ideal $U$ put $n_j=|U\cap\mathrm{level}\ j|$ and $n_0=1$. Let $J$ have tails
$$
                   \Pr(J\ge j)= n_j/B_j .
$$
The ratios decrease because every present node has its parent present. For a tuple of ideals take $J_i$ independently with these laws and set
$$
           \overline N(\mathbf U)=
               \mathbb E\,N(C_{1,J_1},\ldots,C_{k,J_k}).
$$

**Why $\overline N\ge N$.** In one coordinate take all automorphic images of $U$ with multiplicities. Every node at level $j$ occurs in the fraction $n_j/B_j$ of the list. When two ideals in the list are incomparable, replace them by their intersection and union. The mean of $N$ cannot decrease. This process terminates since the sum of the squared cardinalities increases strictly and is bounded. The resulting list is a chain. Equal occurrence counts on each level in a chain imply that every level is taken in full or omitted in full. Thus the new law is exactly that of $C_J$. Apply this argument successively to the other coordinates, conditional on the previous choices. Only separate supermodularity was needed.

**Why the difference works.** With the other ideals fixed, $\overline N$ is a constant plus a linear combination of $n_j/B_j$, by summation on the tails of $J$. These cardinalities are modular, so
$$
                         H=\overline N-R
$$
is nonnegative and separately submodular. At a path down to $e$, the ratios are $1/B_j$ through $e$ and zero afterwards. These are precisely the tails for the run of correct digits in the nested experiment after truncation. The $R$ term on the path tuple is the real mean by the automorphism averaging above. This proves (2).

## 3. Sufficiency using only one additional digit

Take one column for every marker, requiring that prefix on its own axis. Add a pair of permanently available columns requiring opposite labels on one auxiliary binary digit. Give each column its own indicator coordinate. We now construct an allowed cost on these coordinates.

For a set $X$ of active markers, write $I_i(X)$ for its largest prefix ideal on axis $i$. It keeps a member exactly when its whole path of nonroot ancestors is present. If $y_0,y_1$ denote the two auxiliary indicators, put
$$
       F(X,y)=-H(I_1(X),\ldots,I_k(X))\mathbf1_{\{y_0\ne y_1\}}.      \tag{4}
$$
At real points exactly one auxiliary indicator is active and the surviving markers on each axis form a path. At nested points either both or neither of the auxiliary indicators are active. Thus the desired loss holds for (4). It remains to correct its first and mixed differences without changing a single loss.

Call two distinct columns compatible if some real word satisfies both tests. On the present list they are on distinct axes or lie on a common path in one axis. The expected product of their hit indicators is unchanged by nesting, at every cutoff. For incompatible pairs the following signs already hold.

* For the auxiliary pair the mixed difference of $F$ is $2H\ge0$.
* For two incomparable markers $u,v$ on one tree, the interiors after adding $u$ and $v$ separately intersect in the old interior. Their union is exactly the interior after adding both. In fact no ancestor path contains both $u$ and $v$. Thus (1) makes the mixed difference of $F$ nonnegative, including when a newly added marker activates an entire subtree of previously disconnected descendants.

Let $M=\max H$. Add $2M$ times every compatible pair product, and $2M$ times the sum of all indicators. Every first difference of (4) is at least $-M$, every mixed difference at least $-2M$. Thus the new cost is increasing and supermodular. It vanishes when all indicators vanish. As in Section 4 of the preceding note, multilinear interpolation and linear extension beyond the cube give the required increasing differences. All corrections have equal real and nested expectations, which proves sufficiency.

## 4. How large is the test?

For a regular $b$-ary tree, write $a_h$ for the number of ideal types up to automorphisms at height $h$. Then
$$
                   a_0=1,\qquad a_{h+1}=\binom{a_h+b}{b}.
$$
Each of the $b$ children can be absent or present with one of $a_h$ subtree types. Choose a multiset of these $b$ alternatives. For binary depths $1,2,3$ this gives $3,10,66$ types. Multiplying by $4$ gives the counts for a further trit. The mod-four and trit problem therefore uses at most 40 variables even before the elimination in the next note. Every local inequality is linear with integer coefficients. The construction in Section 3 gives a witness from any feasible table. Finitely many observed rows need no assumption of a formally infinite optimization procedure.
