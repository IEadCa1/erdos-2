# A factor-two algorithm at every binary depth with a trit

Here the binary grid has $2^d$ rows for arbitrary $d\ge1$, and the other axis is a single trit. All **three** columns may have positive weights on every row. The proof uses one pass to reduce this unrestricted array to an exactly priced one. It also gives the exact cost of reducing the joint price to zero by deleting entries.

Use the product-ideal model and the total units of [PATH_PRICES.md](PATH_PRICES.md). Denote its best universal coefficient by $C$. For the quantitative upper bounds in Sections 1–4 assume the weights are in $[0,a]$, where $a$ is the rearrangement budget. On arbitrary nonnegative inputs, applying the algorithm to the clipped array gives a valid lower bound. The zero test still works at every positive budget. An upper bound proved just for the clipped array need not bound the original price.

## 1. One deletion and two numbers

Let $w_{xj}$ be the weight on residue $x$ and trit $j$. For parity $s=0,1$ set
$$
       W_{sj}=\sum_{x\equiv s\bmod2}w_{xj},\quad
       u_j=\min(W_{0j},W_{1j}),\qquad
       A=\sum_j u_j-\max_j u_j .
$$
This is the first fixed order, binary then trit. Pick a maximizing column $\alpha$. For each of the other two columns delete its lighter parity, using either in a tie. Keep all of $\alpha$. The deleted weight is exactly $A$.

Call the price on the remaining array $P$.

* If both deletions came from one parity, that parity uses at most one color and $P=0$.
* Otherwise each parity uses $\alpha$ and one other color, with different other colors in the two parities. Use the path formula separately on both arms and take the smaller value. Zero weights on a retained column cause no problem.

The following bounds are simultaneous:
$$
                    \boxed{\max(A,P)\le C\le A+P.}                 \tag{1}
$$
In particular this gives a factor-two approximation using a linear number of additions and comparisons in the size of the grid. There is no depth-dependent constant. It also decides whether $C=0$. A fixed choice of tie rules suffices.

The distinction from trying the two orders separately is essential. By the path example there is no finite factor between the full price and even an unrestricted sum of fixed-order tests over splits of the weights. The new lower bound uses a choice of path on the retained subarray.

### The two-color calculation used by the algorithm

At a leaf of a parity subtree let $m_v$ be the smaller of its two weights. At an internal node let $m_v$ be the smaller of the two column totals on its descendants. Set
$$
   p_v=m_v\quad\text{at a leaf},\qquad
   p_v=\min(p_l+m_r,m_l+p_r)\quad\text{at a fork}.
$$
For a pair $(i,j)$ write $p_s(i,j)$ for the answer at the top of parity $s$. Equivalently take a descending path and partition the arm into the subtrees left behind and the final leaf. The path score is the sum of the lesser column total in each piece. Minimize this score over the paths.

## 2. Why the same two numbers give an upper bound

Both lower bounds in (1) follow from the fixed-order calculation and monotonicity with respect to weights. For the upper bound we need a feature of the path proof that is easy to lose when using just its numerical answer.

On the retained array there is an attaining witness of the form $N=0$, $R=-H$, where $H$ is separately modular, $H(O)=1$, and $H$ takes just the values zero and one on **all** the ideal pairs. This remains true on the unused third column. In the first deletion case above use the product of the indicators for avoiding the opposite parity and avoiding the remaining color of the selected parity. If that parity is empty, choose any color there.

For the second case select the arm $s$ with smaller price. Let $\beta$ be its retained color other than $\alpha$. In a binary ideal $X$, write $e$ for presence of the opposite parity. Let $q(X)$ be the zero-one value recorded at the last node present on the minimizing path, with zero before its first node. Choose the values along the path to charge the lighter member on each piece. They are read by a modular function, using successive differences of the recorded values as its coefficients on path markers. In the trit ideal write $u,v$ for presence of $\alpha,\beta$. Then
$$
              H=(1-e)(1-u)+ev+q(X)(u-v).                            \tag{2}
$$
If $q=0$, this is $1-u$ or $v$. If $q=1$, it is $1-v$ or $u$. This proves the required nonnegativity and upper bound even on non-path ideals. The opposite parity pays only on $\beta$, and the chosen one pays the path score on its pair. The trit outside the pair costs at most one at every leaf. See Section 6 of the path note for the path coefficients.

Restoring every deleted cell therefore increases the witness price by at most $A$. Since $L(N)=0$, the same witness proves $C\le A+P$ at any budget with all retained prices below the clipping limit.

## 3. Sharpness for this algorithm

At budget two use the four rows
$$
    \begin{pmatrix}
     0&0&0\\0&0&1\\0&2&2\\1&2&0
    \end{pmatrix}.
$$
Here $A=1$. The maximal common column is the middle one. Deleting the lighter arms leaves a path price of one. The true price is two by the [twelve-cell formula](WEIGHTED_TWELVE.md). This proves sharpness for the algorithm, even if the second ordinary order is also tried. It leaves open a better constant for other algorithms.

For every depth $d\ge2$ repeat each of the four rows on all its descendants. Equation (3) of [RECTANGLE_PRICES.md](RECTANGLE_PRICES.md) shows the true price is multiplied by $2^{d-2}$. The two computed prices scale by the same factor since the lower tree inside each repeated row has proportional totals throughout. Thus the factor two is attained at every such depth.

## 4. Exact distance to a zero support

Let $D(w)$ be the smallest total weight that must be erased, in whole cells, to leave joint price zero. This depends only on the zero criterion for the surviving support. Unlike an individual optimal price, $D(w)$ can be calculated for arbitrary raw weights without clipping. For every parity $s$ and permutation $(\alpha,\beta,\gamma)$ of the three columns take both numbers
$$
      W_{s\beta}+W_{s\gamma},\qquad
      p_s(\alpha,\beta)+W_{s\gamma}+W_{1-s,\beta}.                  \tag{3}
$$
Their minimum is **exactly** $D(w)$.

Indeed each number is the total price of a zero-one witness on the full array. For the first use the product in Section 2, retaining only $\alpha$ on arm $s$. For the second use (2). In both cases deleting every cell charged by the witness makes the price zero. This proves one direction.

Conversely, a zero support must have $A=0$. If one parity has at most one column then the first witness vanishes on the support. Otherwise each parity has at least two columns. They can have at most one common column, so they have distinct pairs. By the path formula one arm has a path with zero cost. The corresponding partition has at most one active color on each piece. Choose the absent color in each piece of that arm. The resulting witness vanishes on the surviving support, so all its charges belong to deleted cells. Optimizing the path against the original weights can only lower that total. This proves the reverse inequality.

Consequently at bounded weights one can replace the upper bound in (1) by $D(w)$, also computable in linear time. Indeed (2) and its product counterpart directly give $C\le D(w)$. Deleting the first $A$ units and then the charged cells of the retained witness gives $D(w)\le A+P$. In fact $C\le D(h)$ for the raw weights at every budget, using the raw weights in (3). Only the last, factor-two comparison in terms of clipped weights requires the budget hypothesis.

## 5. A difference between cost and deletion

The distance is an integral choice of cells, whereas the inequality may have a strictly smaller price. At budget three take
$$
              \begin{pmatrix}
               3&3&1\\2&0&1\\0&0&0\\0&2&1
              \end{pmatrix}.
$$
The deletion test gives $D=4$ and the sharp price is $7/2$. Thus identifying a cheapest support obstruction does not generally calculate the exact weighted loss.

The [program](proofs/trit_pruning.py) returns both bounds, a chosen retained pair on each parity, and a mask of cells realizing the exact deletion cost. It checks the examples at four rows, the zero criterion by the full closure test on larger inputs, and the distance against exhaustive deletion on small grids.
