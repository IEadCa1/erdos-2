# A face with exponentially many facets and a linear separation test

The two rows in [BRANCHES.md](BRANCHES.md) can be lifted back to all binary digits. The intermediate rows introduce a family of new sharp inequalities. We describe exactly which facets contain the lifted face. One consequence concerns tests that omit a level or a word. The same rational input can pass **every** such test and still be inconsistent.

An explicit ten-word example with small probabilities is in Section 9. [full_levels.py](proofs/full_levels.py) generates prices, and [ten_words.py](proofs/ten_words.py) verifies all the smaller joint laws using rational arithmetic. These results concern the local consistency problem. No numerical saving in the covering bound is inferred from separation alone.

## 1. Statements

Use $n+1$ jointly distributed words $0,1,\ldots,n$ modulo $2^D$, $D\ge3$. Word 0 is distinguished. Write $A_{ij,t}$ for agreement through the lowest $t$ digits, $A_{ij,0}=1$, and $g_{ij,t}=2A_{ij,t}-A_{ij,t-1}$. Either system of coordinates determines the other by an affine isomorphism. Let $\mathcal P$ be the convex hull of all deterministic tables on all pairs and levels. For every assertion about facets or obstructions below take
$$
                        b=2^{D-1},\qquad n\ge2b+1.
$$
There is no independence condition on the words. At a deterministic assignment use the same residue for a given word at every occurrence.

**Full-dimensionality.** The dimension is $d=D\binom{n+1}2$. Independent uniform words give zero in the $g$ coordinates. Move just one pair, keeping it independent of the other uniform words, and force its first difference to be at level $s$. The pair has scores $1$ up to $s-1$, $-1$ at $s$ and zeros later. These $D$ vectors are independent. The uniform point is interior since it is a positive average of every deterministic table.

Fix two different leaves $z,w$, called light and heavy. At the pair of moduli $2,2^D$ use the mixed facet (5) of the branch note, with weights $\mathbf1+(b-1)(e_w-e_z)/b$. Let $\mathcal F$ consist of its equality points in the full polytope.

**Theorem 1.** The face $\mathcal F$ has codimension $D-1$ and is contained in exactly $2^{D-2}$ facets. Section 2 gives all their coefficients. The least of the normalized inequalities for fixed $0,z,w$ takes $O(D)$ operations once the pair sums are formed. Allowing all choices of $z,w$ at a fixed word 0 takes $O(Dn^2)$ operations including formation of the sums.

**Theorem 2.** There exist rational data outside $\mathcal P$ that become realizable after deletion of **any one scalar agreement entry**. For the same data, in signed coordinates deletion of any one word or any one level makes them realizable. When $D\ne4$ even deletion of any one scalar signed entry suffices in this construction. At $D=4$ a different choice of facet gives the single-entry property for signed coordinates. No statement about exceptional necessity is intended.

Thus the number of words and the number of levels needed for an exact test can grow simultaneously. The test on a proper projection asks for a joint law on the retained data. When a signed level is omitted, it does not also retain that level's agreement probabilities.

## 2. Explicit inequalities

Let $b_t=2^{t-1}$. Use (1) of the branch note at $A_1,A_t$ with $b_t$ children. Write $L_i^{(t)}$ for its individual terms and $U_t=\sum_i L_i^{(t)}$, with $U_1=0$. Define
$$
 Y_t=(U_t-U_{t-1})/2^{t-2}\quad(2\le t\le D).
$$
For $X_1=0$, $X_D=1$ put $\lambda_t=X_t-X_{t-1}$. The complete normalized family of nonzero supporting inequalities through $\mathcal F$ is
$$
 \boxed{\quad G_X=\sum_{t=2}^D\lambda_tY_t+
                     \frac{L_w^{(D)}-L_z^{(D)}}b\ \ge0,\qquad
      4^{t-D}\le X_t\le X_{t+1}/2\quad(2\le t<D).\quad}              \tag{1}
$$
Choose either endpoint at each step from $t=D-1$ down to 2 to get the facets. The coarse inequality divided by $b-1$ is $G_{X^0}$, where $X^0_t=(b_t-1)/(b-1)$. Every interval condition is strict at $X^0$.

For an array of leaf weights $a$ and $T=\sum_i a_i$ define
$$
\begin{aligned}
 N(a)&=(3n-1)T+\sum_i ((n-4)a_i+T)g_{0i,1}
                        -\sum_{i<j}(a_i+a_j)g_{ij,1},\\
 M(a)_{0i}&=-((n-2)a_i+T),\qquad M(a)_{ij}=a_i+a_j .
\end{aligned}
$$
The double sums here use leaf pairs. In $M(a)\cdot g_t$ use all pairs including the distinguished one. Substitution of $2^t A_t=1+\sum_{r=1}^t2^{r-1}g_r$ gives
$$
 4\sum_i a_i L_i^{(t)}
      =(b_t-1)N(a)+\sum_{r=2}^t2^r M(a)\cdot g_r,\qquad
 Y_t=N(\mathbf1)/4+M(\mathbf1)\cdot g_t.                            \tag{2}
$$
Thus the first line of (1) is linear in the signed scores, with constant $n(3n-1)/4$. Changing $X$ only changes the amounts of the array $M(\mathbf1)$ on the later layers.

To minimize (1) expand its first sum as $Y_D+\sum_{t=2}^{D-1}X_t(Y_t-Y_{t+1})$. Proceed in increasing $t$. With a nonnegative current coefficient choose the fixed lower endpoint. With a negative coefficient choose the upper endpoint and add half of this coefficient to the next one. This is exact conditional minimization since the next variable remains free within its stated interval. For variable light and heavy leaves take the largest and smallest final $L_i^{(D)}$ respectively. No enumeration of the facets is needed.

## 3. The graph on the suffixes

There are $b$ suffixes after parity. Label them by their binary strings in low-digit order. For two different suffixes $i,j$ let $r$ be the first **overall** level at which they differ, $2\le r\le D$, and give their edge the weight
$$
                    q_{ij}=\lambda_r-X_{r-1}=X_r-2X_{r-1}.
$$
Every degree is $\sum_{r=2}^D 2^{D-r}(X_r-2X_{r-1})=1$. Write
$$
 \mathcal E(c)=\sum_{i<j}q_{ij}(c_i-c_j)^2.
$$
At each split level $t$ take the sum of squares of the differences of the two child totals of $c$, over all parents. Then $\mathcal E(c)$ is the sum of these statistics with multipliers $\lambda_t$. In the expansion a pair has the same sign through level $r-1$, opposite signs at $r$, and no interaction later. Each square $c_i^2$ has coefficient one.

The weights are nonnegative by the upper interval bounds. A whole subtree with prefix through level $r$ has $s=2^{D-r}$ suffixes. The energy of its indicator is exactly $s^2 X_r$. The lower interval bounds require every such nontrivial cut to have weight at least one.

**Why subtree tests suffice.** Choose a smallest side of a minimum nontrivial cut, of size at most $b/2$. Its images under automorphisms of the binary tree have the same property. Two different images cannot intersect. Their union would be proper, and submodularity of cut capacity would give a minimum cut with strictly smaller side by intersection. The submodularity inequality follows by checking an individual nonnegative edge.

If this side is not a singleton, take the longest common prefix of its elements. The side meets both children. Every automorphism acting inside one child fixes an element in the other and must therefore preserve the side. These automorphisms are transitive within the child. Both children are full and the side is a subtree. This proves the assertion.

For an integer vector $c$, use $(c_i-c_j)^2\ge |c_i-c_j|$ and sum the capacities of the cuts between successive integer levels. We obtain
$$
                    \mathcal E(c)\ge\max_i c_i-\min_i c_i .        \tag{3}
$$

## 4. Validity on actual words

Subtract word 0 from every residue. Write $c$ for the counts on the $b$ odd suffixes, $k=\sum c_i$. Let $e$ count the nonzero even residues on their suffixes, with $e_0=0$ and $h=\sum e_i$. Put $v=e-h\mathbf e_0$. Let $h_t$ count the leaves differing from 0 but still even at modulus $2^t$, with $h_1=0$. For any vector $a$ of suffix counts let $V_t(a)$ be $b_t$ times the sum of the squared totals in the prefix classes at $t$, less $(\sum a_i)^2$. The multiplicity formula (2) of the branch note gives
$$
                  U_t=V_t(c)+V_t(v)+2b_t(k-1)h_t .
$$
Indeed the entry of the aggregated $v$ at the zero prefix equals $-h_t$. Differences of the $V$ terms divided by $2^{t-2}$ are the split statistics of Section 3. A nonzero even residue separating from zero at $r$ pays $2\lambda_r+\sum_{t>r}\lambda_t=1+q_{0j}$ in the sum of $2h_t-h_{t-1}$. Hence
$$
 \sum_t\lambda_tY_t=\mathcal E(c)+\mathcal E(v)
                   +2(k-1)\sum_{j\ne0}(1+q_{0j})e_j.                \tag{4}
$$
The special contribution to (1) is a difference of two values from the list
$$
 \frac{L_i^{(D)}}b=\begin{cases}
 c_j-k/b+h&\text{odd at suffix }j,\\
 k+h+e_j-2&\text{nonzero even at suffix }j,\\
 0&\text{zero}.
 \end{cases}                                                       \tag{5}
$$
We need the right side of (4) to dominate the range of this list.

If $h=0$, use (3) for $c$, whose mean lies between its extrema. If $k,h\ge1$, the list has range at most the range of $c$ plus $\max(h,k+h+\max e-2)$. In fact the centered odd counts and zero have range at most the range of $c$, and the other summands are nonnegative with the indicated maximum. The even part of (4) is at least $h+\max e+2(k-1)h$ by (3), which suffices.

Finally let $k=0$ and $h\ge1$. The even part of (4) equals
$$
     h(h-2)+\mathcal E(e)+2(h-1)\sum_{j\ne0}q_{0j}e_j
                       \ \ge\ h+\max e-2.
$$
Use degree one at zero, $\mathcal E(e)\ge\max e$ and $(h-1)(h-2)\ge0$ for integer $h$. This bounds (5) once again. The argument proves validity even for fewer than $2b+1$ leaves.

## 5. Necessity within the family

The two sets of interval bounds follow from actual tuples. Take all unused labels equal to zero.

* Put one odd leaf in each bin and one more in each bin of a proper full prefix subtree at level $r$. Put $z$ at a maximum and $w$ at a minimum. Then (4) is $2^{2(D-r)}X_r$, and (5) requires it to be at least one.
* Start with two leaves in each odd bin and move one from $j$ to $i$. Put $z$ at $i$ and $w$ at $j$. The energy is $2+2q_{ij}$ by the degree identity. The two special values differ by two, so $q_{ij}\ge0$.

At most $2b$ leaves are used. Every member of (1) vanishes on $\mathcal F$ since $X^0$ is strictly interior and $G_X$ is affine in $X$. More explicitly, for any permitted $X$, continue the segment from $X$ a small distance past $X^0$. Both endpoints give valid nonnegative forms, and their strict convex combination vanishes on $\mathcal F$.

## 6. Why there are no other supporting directions

Let $J$ be a nonzero valid affine form vanishing on $\mathcal F$. Its constant in signed coordinates is positive since the zero vector is interior. Average its evaluations by uniformly permuting the $b$ suffixes within each parity. Every assignment tight for the coarse facet in [BRANCHES.md](BRANCHES.md) is still tight under every such permutation. On two distinct suffixes of the same parity the expected score $g_t$ for $t\ge2$ is $-1/(b-1)$. To check this, take independent uniform suffixes first. Their expected score is zero and the diagonal score is one. The averaged later row is thus $(bA_D-A_1)/(b-1)$, independent of $t$.

This averaging leaves the constant in signed coordinates unchanged. The average is a nonzero supporting form on the coarse projection, hence proportional to its facet. Normalize $J$ so the average equals $G_{X^0}$. It follows that the difference from $G_{X^0}$ has zero constant, zero first signed row and later signed coefficients summing to zero on each pair.

It remains to control the coefficients $C^{(t)}_{ij}$ of the intermediate **agreement** rows $2\le t<D$ in $J$. They determine the difference uniquely, since an expression using only the endpoints is unchanged by the averaging. We show that for each $t$, $C^{(t)}$ is constant on leaf pairs and has the negative of $n-1$ times this constant on each pair with 0.

1. Use one nonzero even leaf $i$, all others at zero. Vary its first differing bit between $t$ and $t+1$. Both tuples are tight and only agreement row $t$ changes. Thus the sum of the coefficients incident to $i$ in this row is zero.
2. Use $b$ odd leaves in different full bins, all others at zero. Fix any four leaves $i,j,k,l$ among them and assign bins under one common prefix through $t-1$, with $i,k$ in one child and $j,l$ in the other, separated within their children at $t+1$. Apply both swaps $(ij)$ and $(kl)$ to the assigned bins. The alternating difference of the four evaluations cancels all edges except those across the two swaps, and all rows except $t$. It gives $C_{ik}^{(t)}+C_{jl}^{(t)}=C_{il}^{(t)}+C_{jk}^{(t)}$. These relations imply $C_{ij}^{(t)}=a_i^{(t)}+a_j^{(t)}$ on leaf pairs. For example the difference between two rows away from their own indices is constant. Solve on three indices first, and then use those differences to extend the values.
3. Use $b+1$ odd leaves with $z$ and an ordinary leaf occupying one double bin and $w$ a singleton. All other bins are singletons. This is a tight configuration of the mixed facet. At any intermediate level a leaf contributes its $a_i^{(t)}$ times the number of other leaves in its prefix class. Swap two singletons whose bins have common prefix with the double bin through exactly $t$ and exactly $t-1$, respectively. Only at level $t$ are their prefix-class sizes different, by one. All suffix bins are occupied, so the only imbalance comes from the double bin. Hence the two singleton coefficients are equal. By varying the ordinary leaf paired with $z$ and the singletons we see that all $a_i^{(t)}$ except possibly $a_z^{(t)}$ agree.
4. Use $2b-1$ odd leaves with $w$ in a single bin and all other bins double. This is also tight. Swap the whole double bin containing $z$ with another double bin, choosing their prefix lengths with the singleton as in step 3. Only the selected level has different class sizes. The sum of the two $a$ values in one double bin equals the sum in the other. Thus $a_z^{(t)}$ agrees with the rest as well.

The coefficients involving word 0 are now fixed by step 1. There is at most one free scalar per intermediate level. The affine family $G_X$ has exactly $D-2$ independent variations, by (2) since the later coefficients move by multiples of $M(\mathbf1)$ with sum zero. Thus every normalized $J$ belongs to that family. Section 5 then imposes exactly (1).

## 7. Facets and support

In (1) one chooses $X_{D-1},\ldots,X_2$ backwards. Every interval has positive length even at the least permitted next value. At a vertex at least $D-2$ independent conditions are tight. At most one endpoint per variable can be tight. Conversely any such list of tight endpoints is triangular and determines a unique vertex. Hence there are exactly $2^{D-2}$ vertices of this slice. They give exactly the facets of $\mathcal P$ containing $\mathcal F$ by the elementary duality between extreme supporting rays and facets. To see this directly, a supporting form whose tight span has codimension at least two admits a small perturbation in either direction by an independent form vanishing there. All other vertices have strictly positive slack. A facet form cannot split in this manner. The dimension of the supporting cone is $D-1$, giving the asserted codimension.

Choose all lower endpoints. Then $\lambda_2=4^{2-D}$ and $\lambda_t=3\cdot4^{t-D-1}$ for $t\ge3$. Let $\eta=e_w-e_z$. The signed coefficients are
$$
 c_1=\frac{\operatorname{lin}N(\mathbf1)+(1-1/b)\operatorname{lin}N(\eta)}4,
 \qquad c_t=\lambda_tM(\mathbf1)+\frac{2^{t-2}}bM(\eta)\quad(t\ge2).    \tag{6}
$$
Here $\operatorname{lin}$ takes the vector of linear coefficients. All first signed coefficients are nonzero. On each intermediate agreement row the coefficient is $2c_t-c_{t+1}=(2\lambda_t-\lambda_{t+1})M(\mathbf1)$, nonzero on every pair. The first agreement row is $2c_1-c_2$, strictly positive at the root pairs and strictly negative at all leaf pairs by (6). The last row is $2c_D$, also nonzero on every pair.

For completeness consider individual signed entries beyond the first. A zero on a leaf pair would require $2\lambda_tb/2^{t-2}=1$. The ratios are $8/b$ at $t=2$ and $3\cdot2^{t-D}$ for $t\ge3$. This occurs only at $D=4,t=2$. A zero at a root pair requires the ratio $(n-2)/(n-1)$, strictly between $3/4$ and one, which does not occur. Even at $D=4$ each row and word is represented. Choosing all upper endpoints instead gives ratios four and two and uses every signed entry at all depths.

## 8. A rational perturbation that all proper tests miss

Let $p$ be the average of the deterministic assignments on the all-lower facet, counting each tight tuple once. There are at most $M=2^{D(n+1)}$ such tuples. If one projects away coordinates on which the normal is nonzero, the projected average is interior. Otherwise a supporting form at the projection would pull back to one vanishing at every tight tuple, so it would be proportional to the facet form, which is impossible on the omitted coordinates.

Increase $g_{ij,1}$ for two ordinary leaves by
$$
                              \varepsilon=1/(2M d!) .
$$
The facet is violated since its coefficient there is negative. Every proper projection specified in Theorem 2 remains feasible. Indeed a facet in the projected space is determined by affinely independent vertices with entries in $\{0,1,-1\}$. Homogeneous minors give an integer normal with all coefficients bounded by $d!$. At the projected average its slack is at least $1/M$ whenever the projection is interior. The signed input moves by at most $\varepsilon$ in the sum of absolute changes. In agreement coordinates the changes are $\varepsilon/2^t$ on one pair and sum to less than $\varepsilon$. Thus the projections remain strictly inside. The same argument on the all-upper facet gives the separate signed assertion. This proves Theorem 2.

## 9. A ten-word test with small probabilities

Take $D=3$, $n=9$. Call $z=1,w=2$, and the other seven leaves $X$. They are exchangeable. Each entry in the $XX$ column refers to two **different** ordinary leaves.

| Signed level | $01$ | $02$ | $0X$ | $12$ | $1X$ | $2X$ | $XX$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | $-1$ | $-1$ | $-1/7$ | $1$ | $1/7$ | $1/7$ | $1/21$ |
| 2 | $0$ | $0$ | $3/7$ | $-1/3$ | $0$ | $-4/21$ | $1/7$ |
| 3 | $0$ | $0$ | $3/7$ | $-1/3$ | $0$ | $-4/21$ | $1/7$ |

Both normalized forms (1) have value $-1/3$. Yet every projection omitting one word or one signed level has an exact joint law. In [ten-labels.json](examples/ten-labels.json) each entry is a list of actual tuples and rational weights. Randomly permute the $X$ positions uniformly in each tuple, leaving the named positions fixed. When retaining only two signed levels, interpret the two bits of each supplied residue as the bits at the two retained positions and set the other bit to zero. Agreement scores on the retained positions are exactly the desired ones. The script checks all 13 projections, testing 1,350 scalar entries. The single-entry statement in Section 8 uses the separate perturbation construction.

~~~sh
python3 -B proofs/full_levels.py
python3 -B proofs/ten_words.py
python3 -B proofs/linear_prices.py examples/ten-price.json --depth 3
python3 -B proofs/full_levels.py --leaves 9 --corner 1
~~~

A corner is a string of $D-2$ bits starting at level 2. Zero selects the lower endpoint and one the upper. The price compiler reconstructs $X$ from an ordinary leaf pair, checks (1) and every signed coefficient, then checks the all-zero equality. It can handle nonconsecutive increasing selected levels by the random flips at actual parents from [TRIPLES.md](TRIPLES.md). The analytic characterization does not rely on the small rank calculations or the existence of a useful numerical multiplier.


## 10. A hand proof for the ten-word table

Here is a way to see the contradiction in Section 9 without forming the two facets. Translate word 0 to residue zero in each sample. Words 1 and 2 are always odd and have different full residues. An ordinary word, when even, always equals zero. No ordinary word can equal word 2. These assertions follow by applying $A_t=(A_{t-1}+g_t)/2$ to the indicated pairs.

There are three odd residues other than the one occupied by word 2. Let their ordinary-word counts be $x,y,z$, with $x$ at the residue of word 1, and put $K=x+y+z$. For one ordinary word the probability of being odd is $4/7$ and the probability of equality with word 1 is $1/7$. For two distinct ordinary words the probability of both being odd is $1/3$. Their full agreement is $5/21$, of which $4/21$ comes from both being even. Thus
$$
 \mathbb E K=4,\quad \mathbb E x=1,\quad
 \mathbb E K^2=4+2\cdot21/3=18,\quad
 \mathbb E(x^2+y^2+z^2)=4+2\cdot21/21=6 .
$$
It follows that the nonnegative quantity
$$
                 3(x^2+y^2+z^2)-K^2
                   =(x-y)^2+(y-z)^2+(z-x)^2
$$
has mean zero. Hence $x=y=z$ almost surely, contradicting $\mathbb E K\ne3\mathbb E x$.

[Ten.lean](lean/Ten.lean) checks the collapsed signed counts of the explicit deletion laws with kernel computation and proves the impossibility of the four displayed moments for rational mixtures of integer triples. It uses the stronger pointwise lower bound $K-3x$ for this sum of squares. The conversion of any putative full law to these moments is the elementary argument above. [FullLevels.lean](lean/FullLevels.lean) independently proves the binary cut implication by induction on subtrees, using integer weights after clearing denominators.
