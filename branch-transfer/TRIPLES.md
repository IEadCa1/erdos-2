# Can the pair data come from the same words?

Two finite results extend the mod-four test. Section 2 decides the three-word problem in linear time in the depth, counting rational operations. Section 5 gives the complete list of four-word inequalities at depth two. Both concern **jointly distributed words**. Neither requires independence. In the global certificate we apply these necessary conditions to independent draws from the candidate laws.

## 1. Prefix data

At each level $t=1,\ldots,D$ the alphabet has size $k_t\ge2$. Prefixes start with the least significant digit. For a pair $r$ of words let
$$
 A_{r,t}=\Pr(\text{the first }t\text{ digits agree}),\qquad
 A_{r,0}=1,\quad m_{r,t}=A_{r,t-1}-A_{r,t},\quad
 g_{r,t}=2A_{r,t}-A_{r,t-1}.
$$
In particular $m_{r,t}$ is the probability of the first disagreement at level $t$. On binary words the variable with expectation $g_{r,t}$ is $+1$ for agreement through $t$, $-1$ for a split at $t$, and zero after an earlier split. For independent draws, $g_{ij,t}$ is exactly the inner product of the unscaled contrasts $z_{i,t},z_{j,t}$ used in the paper.

An object ending at an earlier depth is continued with independent uniform digits. A missing word of a subprobability law can likewise be replaced by independent uniform digits from the start. Neither convention changes the expected products of the contrasts. In particular the initial value $A_{r,0}=1$ is consistent with the signed tests on the auxiliary laws in the paper.

## 2. A closed test on three words

Number the three pairs $12,13,23$ in that order. Set
$$
 E_t=\sum_{s=1}^t e_s,\quad E_0=0,\qquad
 e_s=\left(2\max_r m_{r,s}-\sum_r m_{r,s}\right)_+ .
$$

**Theorem.** Pair data come from some joint law of three words if and only if
$0\le A_{r,t}\le A_{r,t-1}$ and at every level
$$
       1+\sum_r\sigma_r g_{r,t}\ \ge\ E_{t-1}.\tag{1}
$$
Use the three sign patterns having a single plus and two minuses. At each binary level use the all-plus pattern as well. For data with common denominator $q$ one can realize the law by $2q$ equally weighted triples. This last statement allows repeats.

**Necessity.** At a given depth the three prefixes are either all equal (state $A$), equal on just one pair (state $B_r$), or all different (state $Z$). Only refinements are possible. A first split out of $A$ breaks at least two pairs. Thus an excess $m_r-m_s-m_u>0$ requires at least this much mass to move from $B_r$ to $Z$. Mass never leaves $Z$, giving $\Pr(Z\text{ at }t-1)\ge E_{t-1}$.

Check the left side of (1) on each deterministic refinement. If the preceding state is $Z$ it equals one. From $B_r$ the only nonzero entry is $g_r=\pm1$. From $A$ the signs of the three entries are either all positive, exactly two negative, or all negative. The last case requires at least three children. These possibilities prove (1).

**Sufficiency.** The following construction gives the joint law. Write $x$ for the mass in $A$ just before a level, $b_r=A_{r,t-1}-x$ for the masses in $B_r$, and $z=1-\sum_r A_{r,t-1}+2x$ for the mass in $Z$. Start at $x=1$. Whenever $x>0$, the construction maintains $z=E_{t-1}$. If $x=0$, simply keep $A_{r,t}$ of the old mass in each $B_r$ and send the rest to $Z$.

Suppose $x>0$ and omit the level index from $m_r$. Let $M=\sum m_r$ and
$$
 w=\min\{x,(M-e_t)/2\}.
$$
The mass left in $A$ will be $x-w$. For the pattern positive at $r$ and negative elsewhere, (1) is exactly
$$
           b_r\ge m_r-\sum_{s\ne r}m_s .\tag{2}
$$
In a binary step the all-plus condition is $\sum_r A_{r,t}\ge x$.

If $w<x$, send $e_t$ from $B_r$ to $Z$ on the unique dominant pair, whenever $e_t>0$. This is possible by (2). Denote these three amounts by $d_r$. Each $m_r-d_r$ lies in $[0,w]$ and their sum is $2w$. Move $w-(m_r-d_r)$ from $A$ into each $B_r$. These amounts sum to $w$ and give exactly the required new pair probabilities. The new $Z$ mass is $E_t$.

If $w=x$, choose the amount sent from $A$ to $B_r$ in the interval
$$
             [(x-m_r)_+,\ A_{r,t}].
$$
Each interval is nonempty because $A_{r,t-1}\ge x$. The lower endpoints sum to at most $x$. For one positive endpoint this is immediate. For two use $x\le M-\max m_r$, and for three use $2x\le M$. In a binary step the upper endpoints sum to at least $x$, so allocate exactly $x$. Otherwise allocate up to $x$ and send any remainder directly to $Z$. Fill the remaining part of $A_{r,t}$ from the old $B_r$. Its lower endpoint was chosen precisely to make this possible. All leftover old $B_r$ mass moves to $Z$.

Every transition described is a refinement into at most $k_t$ children of each parent, so actual digits realize the construction. At every step $w$ belongs to $(2q)^{-1}\mathbb Z$. The allocations can be made greedily on the same grid. Hence the construction also proves the assertion about the number of equally weighted atoms.

The file [triple_tree.py](proofs/triple_tree.py) gives the decision, a separating inequality on rejection, a compact sequence of transition flows on acceptance, and an independent check by constructing digits. An exhaustive comparison with sums of deterministic atoms on four small grids covers 12,261 candidate arrays, including mixed alphabets.

## 3. The missing mod-eight inequality

For binary alphabets $e_1=0$ whenever the first-level tests pass. Therefore the single-level signed triangles and pair consistency are complete on **three** words at depth two. At depth three one also needs, for each choice of a distinguished pair $r$,
$$
  1+\sum_u \sigma_u g_{u,3}\ge m_{r,2}-\sum_{u\ne r}m_{u,2}.\tag{3}
$$
Since $4m_{u,2}=1+g_{u,1}-2g_{u,2}$, put $s_r=-1$, $s_u=1$ otherwise. The twelve additional linear tests are
$$
 \boxed{5+\sum_u s_u g_{u,1}-2\sum_u s_u g_{u,2}
                   +4\sum_u\sigma_u g_{u,3}\ge0.}\tag{4}
$$

For example, take the following vectors in pair order $12,13,23$.

| Digit | Pair 12 | Pair 13 | Pair 23 |
|---|---:|---:|---:|
| 1 | 1 | 0 | 0 |
| 2 | 0 | 1/2 | 1/2 |
| 3 | −1/3 | −1/3 | −1/3 |

The three matrices with unit diagonal are positive semidefinite. The separate signed triangles and all pair tests hold. The second split has $e_2=1/2$ while the all-plus test at the third digit has left side zero. If the third alphabet has size three the data become feasible. This distinguishes a restriction on the number of children from an inequality on arbitrary signed vectors.

## 4. A finite test on more words

For $n$ words use the partitions of $\{1,\ldots,n\}$ by equal prefix at each level. Start at the indiscrete partition. Give a nonnegative flow of mass one to paths of partitions, with an arc from $\pi$ to $\pi'$ if each old part splits into at most $k_t$ new parts. The sum of the flows through partitions joining $i,j$ at depth $t$ must be $A_{ij,t}$.

These conditions are necessary and sufficient. Each deterministic tuple gives a path. Conversely, at each old part assign a distinct new digit to each new part, and continue recursively. Nonnegative flows decompose into paths by following positive edges and subtracting the minimum weight on the chosen path. The graph is finite and acyclic. In particular a candidate linear inequality can be priced by a shortest-path computation, without enumerating words.

There is a useful freedom when reusing binary inequalities. Select any increasing subsequence of the digit levels. At each selected level flip the bit independently with probability $1/2$ at each **true** parent, using the same flip for all words under that parent. Keep the resulting bits only at the selected levels. When a pair shared its true parent the earlier selected bits agree and the product at that level is unchanged. Otherwise the new product has expectation zero by independence of the flips at two different parents, also conditional on all earlier flips. Thus each selected $g_{ij,t}$ is preserved in expectation. In particular a two-level inequality may be imposed on levels 1 and 3 together, or on levels 2 and 3, in addition to levels 1 and 2.

## 5. The mod-four polytope on four words

Use pair order $12,13,14,23,24,34$. Write $u=g_1$, $v=g_2$. There are 36 distinct deterministic vectors $(u,v)$ from the $4^4$ assignments. The convex hull has dimension 12. It has **316 facets**. There are 16 ordinary signed triangles for $u$, 16 for $v$, and 12 inequalities $1+u_{ij}\pm 2v_{ij}\ge0$. The remaining 272 inequalities have the form
$$
                      C+a\cdot u+b\cdot v\ge0.\tag{5}
$$
The table gives all of them up to permutation of the four words and independent flips of their second digits. Such a flip multiplies $b_{ij}$ by the product of the signs chosen for $i,j$. It leaves $a$ alone.

| $C$ | $a$ | $b$ | Number |
|---:|---|---|---:|
| 4 | $(1,0,-1,-1,0,1)$ | $(-2,2,0,0,2,2)$ | 48 |
| 4 | $(-1,1,1,0,0,1)$ | $(2,-2,2,-2,2,0)$ | 96 |
| 6 | $(-1,-1,0,0,1,1)$ | $(-2,-2,-4,2,4,4)$ | 96 |
| 4 | $(1,-1,1,-1,1,-1)$ | $(-2,-2,-2,2,2,2)$ | 32 |

**How completeness is verified.** The exact ray computation is [quadruples.py](proofs/quadruples.py). Prepend a one to every vertex and consider the cone of coefficient vectors with nonnegative evaluations at every vertex. Thirteen independent evaluations are checked using a rational dual basis. Their inequalities give a pointed full-dimensional simplicial cone, with known generating rays. Intersect it with the remaining half-spaces one at a time.

A new extreme ray on a clipping hyperplane comes from a two-dimensional face spanned by a positive and a negative old ray. Indeed, at a point in the relative interior of its smallest old face, adding one independent equality reduces its local dimension by one. A ray already lying in the hyperplane needs no change. Two old rays span a two-dimensional face exactly when the earlier inequalities tight on both are tight on no third old ray. The common equalities define their smallest common face, generated by the old rays lying in it, and a pointed two-dimensional cone has just two extreme rays. Intersect an adjacent opposite pair by multiplying the positive ray by the absolute negative evaluation and the negative ray by the positive evaluation, then adding. The code divides out the integer gcd and records the new tight set. This induction proves completeness of the final list of rays. In the full-dimensional affine slice these are precisely the facets. The script checks this list against all the indicated signed patterns. The arithmetic verifier uses only validity of each inequality on all 36 deterministic vectors, so it does not rely on the completeness argument.

**Strict separation.** Take
$$
 u=(0,0,1,1,0,0),\qquad
 v=\tfrac12(1,-1,0,0,-1,-1).
$$
Every triple is feasible by Section 2 and both unit-diagonal matrices are positive semidefinite. The first row of the table evaluates to $-2$. One can see the conflict directly. Pairs 14 and 23 have identical first digits almost surely. With probability $1/2$ all four first digits agree. Only then can any of the four cross-pairs contribute to its second contrast. Each required absolute value is $1/2$, forcing the signs around the cycle $1,2,4,3,1$ to be $+,-,-,-$ on this event. Products of signs along a cycle must multiply to one.

## 6. Use in a price certificate

For a pair of coordinate or normalized residual rows put $H_{ij}=(l_i l_j^\mathsf T+l_j l_i^\mathsf T)/2$. A coefficient $b$ on $g_{ij,t}$ in an inequality with constant $C$, used with nonnegative multiplier $h$, permits subtracting $hbH_{ij}/2^{t-1}$ from the $t$th positive form of the paper. The fee is $hC$ once over all levels. A law used more than once is sampled independently at its different occurrences.

In integer price units the three-level record in [haar.py](proofs/haar.py) applies (4) with multiplier twice the stored weight. A four-word record at zero-based levels $l<r$ applies (5) with multiplier $2^{r+1}$ times the stored weight. Its index uses the lexicographically sorted 272 patterns. The matrix operations round down in positive semidefinite order as in the paper.

For the two-word sibling inequality a stronger constant is the product of the actual masses, with null words excluded from agreement. The saving over the constant one is at least $1-a_i$ for either old endpoint. Assign each such saving once to a chosen endpoint, including at a self-pair. This decreases the initial shortfall in the mixed certificate before the reserve interpolation.

The results of Sections 2 and 5 describe exact low-order projections. Compatible data on all subsets of a fixed small size need not extend to a common law on every vertex of the numerical graph. The four-word example already exhibits this issue at size three.

## 7. A rational separator for a proposed table

The tool [prefix_lp.py](proofs/prefix_lp.py) accepts JSON with a word count, a list of alphabet sizes, and one row of pairwise agreement probabilities per depth. Pairs are in lexicographic order. Use integers or strings such as `"1/3"` for exact inputs. The mixed alphabet in the second example is a sequence of successive splits of sizes $2,2,3$.

```sh
python3 -B proofs/prefix_lp.py examples/four-words.json
python3 -B proofs/prefix_lp.py examples/three-words.json
```

The first command returns a separating inequality with minimum zero on all deterministic assignments and value $-1/2$ on the supplied data. The second returns a weighted list of actual tuples. Both outcomes are checked independently of simplex pivot choices.

To make the zero flow a feasible starting point, maximize the flow leaving the source with total capacity one. At every level and pair give the joining states capacity $A_{ij,t}$ in aggregate and the separating states capacity $1-A_{ij,t}$. Conservation is a pair of opposite inequalities at each intermediate state. A unit flow saturates both aggregate capacities, which gives the required equalities. For a smaller optimum, evaluating the dual bound on a unit flow gives a linear inequality in the supplied probabilities. A separate shortest-path calculation prices its minimum over all word assignments. The implementation is intended for small groups. The number of partition states grows as a Bell number in the word count.

## 8. Every chain can pass while the mixed table fails

A chain of prime-power refinements can miss an incompatibility between incomparable moduli. Write $p_{ij}(d)=\Pr(X_i\equiv X_j\pmod d)$ for four random integers. The following table passes the full joint-law test on every three-word subset and on each of the three maximal divisor chains of 12.

| Modulus | 12 pair | 13 pair | 14 pair | 23 pair | 24 pair | 34 pair |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 3/4 | 3/4 | 3/4 | 3/4 | 1 |
| 3 | 1/2 | 0 | 0 | 0 | 0 | 1/2 |
| 4 | 1/2 | 1/2 | 0 | 0 | 1/2 | 1/2 |
| 6 | 1/2 | 0 | 0 | 0 | 0 | 1/2 |
| 12 | 0 | 0 | 0 | 0 | 0 | 0 |

Here the headers name pairs of indices. For instance the 14 pair compares the first and fourth integers.

**Why all those tests pass.** For the binary marginals take three outcomes. With probability $1/4$ all four parities agree and the mod-four pairs are $12,34$. With probability $1/2$ all parities agree and the mod-four pairs are $13,24$. With the remaining $1/4$ the parity classes are $12,34$, and they are the mod-four classes too.

In a three-word subset exactly one of the pairs $12,34$ remains. Give this pair the same ternary symbol precisely in the second outcome. All other ternary symbols within that triple can be distinct. This realizes every indicated probability on that triple, including the zeros at 12. For the chain $2,4,12$, separate every mod-four pair by its ternary digits. For the other two chains $2,6,12$ and $3,6,12$, choose just one of the pairs $12,34$ to agree modulo three, with equal probabilities. This pair agrees in parity as well. Split it with its next binary digit. These choices are legitimate on the separate chains.

**An inequality using both axes.** For any joint law one must have
$$
\begin{aligned}
 p_{13}(2)\le{}&
 (1-p_{12}(2))+(1-p_{34}(2))+
 p_{13}(4)+p_{14}(4)+p_{23}(4)\\
 &+p_{13}(3)+p_{14}(3)+p_{23}(3)+p_{24}(3)
    +p_{12}(12)+p_{34}(12).\tag{6}
\end{aligned}
$$
Indeed on the event on the left, discard the first two failure events on the right. Now all parities agree. Avoiding the next three events forces $12$ and $34$ each to agree modulo four, since a fixed parity has just two possible second digits. Among four words two ternary symbols agree. If the pair is $12$ or $34$ it agrees modulo twelve, and otherwise the agreement has already appeared on the second line. Taking the union bound proves (6). The table gives $3/4\le1/2$, a contradiction.

**An exact test on any small divisor lattice.** The script [product_lp.py](proofs/product_lp.py) enumerates one representative per partition path at each prime, then combines them by the Chinese remainder theorem. The pair indicators modulo a product are products of the corresponding prime-power indicators. Every deterministic vector occurs. In this example there are $36\cdot14=504$ distinct indicator vectors, confirmed by a second enumeration of all $12^3$ tuples after setting the first entry to zero by translation. The method of Section 7, applied to these vectors, returns either an explicit law or a separating inequality. All arithmetic is rational.

```sh
python3 -B proofs/product_lp.py
python3 -B proofs/product_lp.py examples/mod12.json
```

The linear program may return a different cut from (6). Each is checked on every deterministic vector. This example separates tests on projections of a joint law. The assignment of prices from the full covering problem to such mixed indicators is an additional step. We have not counted the discrepancy in this example as a numerical deduction.
