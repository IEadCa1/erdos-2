# The exact worst loss from erasing whole cells

Use a binary tree of arbitrary positive depth $d$ and a single trit, with a nonnegative weight at each of the $2^d\times3$ cells. Let $D$ be the minimum weight of whole cells that must be erased to leave price zero. Let $P$ be the packing number of [TREE_DIGIT.md](TREE_DIGIT.md). At budget $a$ at least the largest row sum it is the sharp joint price.

**Theorem.** At all depths the following comparison holds.
$$
                      \boxed{\quad 3D/4\le P\le D.\quad}             \tag{1}
$$
The factor $4/3$ is sharp at every depth from two onwards, even on integer weights. One can find a packing of value at least $3D/4$ and check it using a linear number of arithmetic operations in the number of leaves. The same lower bound on the price holds whenever the constructed packing passes the particular budget test (5) of the tree note. We require the stated budget for the general assertion about the optimal price.

## 1. Three colors on the two sides

Use $U_i,V_i$ for the two parity totals in color $i$. Let $p_U(i,j)$ denote the minimum path score in the first arm on colors $i,j$. A path partitions the leaves of that arm into the subtrees left behind and the last leaf. Add up the lesser of the two color totals on each part. The recursion is given by [PATH_PRICES.md](PATH_PRICES.md). Use $p_V$ on the other arm.

Here is the relevant form of the exact erasure formula in Section 4 of [TRIT_PRUNING.md](TRIT_PRUNING.md). Take all permutations $(i,j,k)$ of the colors and both orientations of the arms. Then $D$ is the minimum among
$$
              U_i+U_j,\qquad
              U_i+\min(V_j,V_k)+p_U(j,k).                          \tag{2}
$$
The upper examples in that proof have zero reordering cost, so $P\le D$ by taking a sufficiently large budget.

A stock on a single pair $jk$ inside one arm can have value up to $p_U(j,k)$ at the top of the arm. To see this, pass an amount $u$ at a vertex to a child as $(u-m)_+$, where $m$ is the lesser $j,k$ total on the sibling. The decrease respects the capacity and the child amount fits by the path recursion. At a leaf the entire remaining amount fits the terminal edge. Conversely any path bounds the stock above by its path score. In particular a convex combination of such stock assignments is feasible, using the **same combination of the edge capacities**. Simply superposing two independent greedy routings at their full capacities could fail.

## 2. The amount guaranteed by the light colors

Write the three smaller parity totals in increasing order
$$
         x=\min(U_i,V_i)\le y=\min(U_j,V_j)\le z=\min(U_k,V_k).
$$
A root stock of $x$ on the triple and $y-x$ on the pair $jk$, with all lower stocks zero, is feasible. Its value is $x+y$. Write $h=D-x-y\ge0$. If $h=0$ this packing attains $D$. Otherwise define
$$
         \ell=(D-x-z)_+,\qquad b=\frac{\ell^2}{h+\ell},\qquad
                                    c=\frac{h^2}{h+\ell}.             \tag{3}
$$
We prove the sharper lower bound
$$
                          P\ge D-\frac{h\ell}{h+\ell}.                \tag{4}
$$

Choose the orientation $U_i=x$. Equation (2) gives $U_j,U_k\ge y+h$, so $V_j=y$ and $V_i,V_k\ge x+h$. In particular $z\ge x+h$ and
$$
  0\le\ell\le\min(h,y-x),\qquad
  b\le\ell,\qquad b+c\le h,\qquad c-b=h-\ell .
$$
The three path requirements from (2) are
$$
         p_U(j,k)\ge h,\qquad p_V(i,k)\ge h,\qquad p_V(i,j)\ge\ell .
$$
For the last one, when $\ell>0$ we necessarily have $z=V_k$ because $U_k\ge D-x$. The same formula applies when $\ell=0$ by nonnegativity.

Place the following stocks at the tops of the arms. Write $[B]$ for one unit on the color set $B$.
$$
 A=h[jk]\quad\text{on }U,\qquad
 B=b[ij]+c[ik]\quad\text{on }V.
$$
Use the first path assignment on $U$. On $V$ use the convex combination of the assignments of amounts $\ell$ and $h$ with coefficients $\ell/(h+\ell)$ and $h/(h+\ell)$ respectively. This is feasible also when $\ell=0$.

Finally put
$$
      C=x[ijk]+(y-x-b)[jk],\qquad X_{\rm root}=C+A+B.
$$
On the edge **into** the $V$ arm one spends $C+A$ using the $U$ capacities. This requires $x,y-b+h,y-b+h$ in columns $i,j,k$. On the edge into $U$ one spends $C+B$ using the $V$ capacities. Its requirements are
$$
              x+b+c,\quad y,\quad y-b+c=y+h-\ell\le z .
$$
Thus every capacity holds. The two gains are $D-b$ and $D-h+c$. The smaller equals the right side of (4). Since $h+\ell\le D-2x\le D$, the loss satisfies
$$
           \frac{h\ell}{h+\ell}\le\frac{h+\ell}{4}\le\frac D4 .
$$
This proves (1). The proof also gives a stability estimate for $h>0$,
$$
     P-\tfrac34 D
         \ge \frac{D-h-\ell}{4}+\frac{(h-\ell)^2}{4(h+\ell)}
         \ge \frac x2+\frac{(h-\ell)^2}{4D}.
$$
For equality with positive $D$ it is necessary to have $x=0$ and $y=z=D/2$.

## 3. Sharpness from modulus four up

In ordinary numerical row order take
$$
     W=\begin{pmatrix}
       0&1&2\\
       1&1&1\\
       0&1&0\\
       0&0&0
     \end{pmatrix}.
$$
Here $U=(0,2,2)$ and $V=(1,1,1)$. On the even arm the score for the last two colors is one. On the odd arm every pair has score one. Thus $D=2$, $h=\ell=1$ and the guaranteed price is $3/2$.

For the upper bound use the edge certificate of (6) in the tree note. On the edge to even put root weight $1/2$ and price vector $(0,1/2,1/2)$. On the edge to odd put $1/2$ and $(1,0,0)$. In the even arm choose the path to row zero. On the first edge of that path put half a unit on the last color, and on the edge out of row zero put half a unit on the middle color. All other prices vanish.

To check the boundary inequality, an ideal meeting both arms has zero root multiplier. At the empty ideal the total vector is $(1,1/2,1/2)$ with root multiplier one, satisfying every subset inequality. An ideal confined to the odd arm pays $(0,1/2,1/2)$, sufficient at multiplier $1/2$. An ideal confined to the even arm pays $(1,0,0)$ and at least half on the other two colors together, since the path must leave the ideal. This too suffices at multiplier $1/2$. The total cost of the two root edges is one. The first path edge is free and the terminal edge costs $1/2$. The upper value is therefore $3/2$.

Repeat these four rows on each of their descendants. Both $D$ and the first lower estimate in (1) scale by $2^{d-2}$ since the path score inside each repeated row simply sums proportional totals. For the upper witness extend the path down one such copy, using the same last color choice throughout the repeated subtree. Its total cost scales by the identical factor. This proves sharpness at every $d\ge2$.

## 4. Checking the calculation

~~~sh
python3 -B proofs/trit_ratio.py
python3 -B proofs/trit_ratio.py examples/tree-twenty-four.json
~~~

[The program](proofs/trit_ratio.py) constructs and verifies the stock decreases against the actual row sums. It also checks the resulting interval against all 4,096 supports at depth two and a sample of exact tree computations. The [log](logs/trit-ratio.log) includes further rational tests through depth seven. For smaller budgets the program scales the construction using its own sufficient budget. The earlier factor-two method of the trit pruning note remains applicable whenever each input cell is at most the budget, including cases outside the row-sum assumption here.
