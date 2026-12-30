# Which observations can force a positive loss?

The [formula for twelve cells](WEIGHTED_TWELVE.md) and the [binary path formula](PATH_PRICES.md) give optimal constants on particular grids. On an **arbitrary finite product of prefix trees**, one can decide whether the constant is strictly positive using only the support of the weights. The same test works for any prescribed tuple of prefixes. There is a direct sorting proof on the positive side and a simultaneous integer counterexample on the negative side.

## 1. The criterion

Take $k\ge1$ finite rooted trees, of possibly different depths. At each level of each tree every node has the same number of children, at least two. Coordinates are independent and their full words are uniform. Use total units, one for each tuple of leaves. A node $u$ corresponds to its path $P_u$ of nonroot markers. The root corresponds to the empty ideal. For tuples write $P_{\mathbf u}=(P_{u_i})_i$. A state is any tuple of ideals closed under taking nonroot ancestors.

Let $N\ge R$ be separately supermodular on these ideals and set $D=N-R$. Write $L(N)$ for the total cost on the product of complete levels less the total cost on the product of real paths, as in [the path note](PATH_PRICES.md). Equivalently, on each axis replace the list of its leaf paths by the chain with unchanged marker counts, then form the product of these chains. Put $a>0$ and give every full word $\mathbf x$ a nonnegative weight $h_{\mathbf x}$. We ask for a constant $c>0$ independent of the cost functions such that
$$
 aL(N)+\sum_{\mathbf x} h_{\mathbf x}D(P_{\mathbf x})
                           \ge cD(P_{\mathbf z}).                    \tag{1}
$$
The target $\mathbf z$ may be any node tuple, including all the roots.

**Test.** Start with the leaf tuples of positive weight. Whenever two recorded tuples agree in every coordinate but one, record the tuple obtained by replacing those two entries by their lowest common ancestor, keeping the other entries. In digit language take the longest common initial segment of the two words in that coordinate. Retain every previously recorded tuple. Call the final set $S$.

**Theorem.** Inequality (1) has a positive coefficient if and only if $\mathbf z\in S$.

More quantitatively, start instead with the leaves of weight at least $t$, where $0<t\le a$. Every target in that closure can use $c=t$. The test at this threshold is sufficient and may underestimate the **magnitude** of the best coefficient. At weight zero it should be applied to the positive support, not to all entries.

In the opposite direction one pair $N,R$ simultaneously makes the left side zero and $D(P_{\mathbf z})>0$ at **every** unrecorded node tuple. One may take $N=0$ and $R$ modular on each individual ideal lattice. In particular there is no linear-programming gap in the decision about positivity.

## 2. Exposing one selected copy

We prove the sufficiency assertion for unit weights on a subset and budget one. Take a derivation of a recorded tuple $\mathbf z$. Every nontrivial step takes its two input nodes from different immediate child subtrees of their common ancestor. A comparable pair could only return one of the two old nodes, so such steps can be omitted. Read the derivation backwards as a binary tree.

For each tuple $\mathbf v$ its descendant box is the product of the full leaves beneath its nodes. The two boxes below a branching step are disjoint and lie inside the parent box. Thus all the marked leaves in one derivation are distinct. We never ask for a second copy of a cell.

For an axis in a descendant box consider the list of paths to its leaves, **including** the fixed path to the box node. Sorting the list by repeated intersections and unions gives its canonical inclusion chain. The least member is precisely the path to the node, since a nonterminal node has at least two children. If the node is already a leaf, there is only one entry. The canonical list of the box is the product of the individual chains.

Here is a two-pass assertion for each subtree of a derivation.

* Use only the marked leaves in that subtree, valued at $R$. Leave one distinguished copy of its top path tuple.
* After converting all these costs to $N$, restore the other leaf tuples of the box at $N$. Complete to the canonical list of the box while **leaving the distinguished copy untouched**.

At a leaf this is immediate. For the inductive step, suppose the split is on axis $i$. Run both first passes. The distinguished copies agree on the other axes. Replace the two $i$ ideals by their intersection and union. The intersection is the parent path and becomes the new distinguished copy. Keep the union as well.

For the second pass, run the children's completions, omitting their distinguished copies. They were not used in those completions, so their prior replacement causes no obstruction. On any part of the parent box outside the two child boxes, first sort all coordinates except $i$ at each fixed $i$ leaf. Each of the two children and the remaining part now has the same canonical distribution in the coordinates other than $i$, repeated according to its own $i$-size. The sole alteration in this product is the earlier intersection and union at the common **least** tuple of the other coordinates.

At each fixed tuple of the other coordinates, sort in axis $i$. All marker counts are correct since intersection and union preserve them. If a tuple occurs several times, the list is the corresponding multiple of the same canonical chain. The distinguished parent path is contained in every $i$ ideal being sorted in that fibre and hence may be left out of the sorting and put back afterwards. This completes the induction.

At the target, the change $R\mapsto N$ increases the total by at least $D(P_{\mathbf z})$. The unmarked cells of its box can be used in the second pass. To go from this box to the entire product, enlarge it along one axis at a time. For each newly added leaf of that axis, sort the other coordinates in its fibre before sorting the enlarged axis. This gives the canonical full product. Every sorting step uses just separate supermodularity. Thus (1) holds with coefficient one on this derivation. Multiply by $t$ and drop the remaining nonnegative terms $(a-t)L(N)$ and $(h_{\mathbf x}-t)D(P_{\mathbf x})$ on used cells, along with the unused path costs.

## 3. A nonnegative extension of all the zero tests

This gives the converse with one simultaneous witness. In one axis, adjoin the root to the ideal $I$ for the following bookkeeping. For a node $v$ put
$$
       l_I(v)=\mathbf1_{v\in I\cup\{\mathrm{root}\}}
                   -\sum_{u\text{ a child of }v}\mathbf1_{u\in I}.
$$
A terminal node of this set has coefficient 1. A node with $b$ children in the ideal has coefficient $1-b$. Absent nodes contribute zero. Each $l_I(v)$ is affine in the marker indicators. On a path down to $u$ the coefficient list is exactly the point mass at $u$.

Let $n_i$ be the leaf counts and $M=\prod_i(2n_i-1)$. Define
$$
 f(\mathbf v)=
 \begin{cases}
 0,&\mathbf v\in S,\\
 M^{\sum_i\operatorname{depth}(v_i)},&\mathbf v\notin S,
 \end{cases}
 \qquad
 H(\mathbf I)=\sum_{\mathbf v} f(\mathbf v)\prod_i l_{I_i}(v_i).
                                                                    \tag{2}
$$
This is separately modular and has exactly the specified path values.

To prove nonnegativity, consider any negative summand. At least one of its coordinates branches in the corresponding ideal. In each coordinate consider all terminal descendants of the selected node within that ideal. Its path is the common part of their paths if its coefficient is nonzero. If **every** tuple in the product of these terminal lists belonged to $S$, one could take common ancestors along one coordinate at a time and deduce $\mathbf v\in S$. This contradicts the choice of a negative summand. Hence some terminal tuple is unrecorded. It contributes positively with coefficient 1 and strictly larger depth sum.

The sum of the absolute coefficients in (2) is at most $M$, since in one tree their sum is one and the positive coefficients count at most $n_i$ terminals. Take a negative summand of greatest depth sum $h$. All the negative terms together therefore have magnitude at most $M^{h+1}$. The one positive terminal contribution just exhibited is at least that large. This proves $H\ge0$. Now use $N=0$ and $R=-H$.

The construction for compatible and incompatible pairs in Section 2 of the twelve-cell note realizes the same losses by an increasing insertion cost with an auxiliary binary digit. Thus the criterion is also exact for that abstract model.

## 4. A smaller witness independent of the number of leaves

One may replace $M$ in (2) by $2k+1$ regardless of the depths or branch sizes. For one and two axes, 2 and 3, respectively, suffice. This refinement is useful when the input trees are long.

For an unrecorded tuple, fixing all coordinates but one, at most one child branch of that coordinate can contain a recorded descendant in this fibre. For a nonzero negative term, successively replace its branching coordinates by terminals under them, choosing a terminal from each permissible child branch and keeping separate copies of the choices. If $b$ children belong to the ideal, at least $b-1$ choices are available. The unchanged coordinates are already terminals. In this way the term can assign one charge of size $M^{h}$ to each of at least $\prod_{i\text{ branching}}(b_i-1)$ distinct positive terminals. Only this many charges are needed.

For a fixed terminal tuple, an ancestor tuple with a given vector of depth differences is unique. If $j$ differences are positive then the sum of all charges with those $j$ coordinates varying, relative to the terminal's contribution, is at most $(M-1)^{-j}$. Only odd $j$ occur. For $k=1,2$ this gives $k/(M-1)$. For general $k$ the bound with $M=2k+1$ is at most
$$
 \sum_{j=1}^{k}\binom{k}{j}(M-1)^{-j}
       \le\sum_{j=1}^{k}2^{-j}<1 .
$$
This proves the smaller choice in every case.

## 5. A sharp support-size obstruction

If the target has $s$ coordinates that are not leaves, every derivation of it must have at least $2^s$ distinct marked leaves. Indeed every descending branch of the derivation must split on each of the $s$ coordinates at least once. Conversely, pick two leaves from distinct immediate branches under each nonterminal coordinate and keep the specified leaf in the other coordinates. Their product has exactly $2^s$ cells and reaches the target. The proof allows the order of the coordinates to change between branches of the derivation.

At minimal size every branch has exactly $s$ splits, one in each of those coordinates. If a binary tree of derivations with leaf depth at least $s$ had any longer branch it would have more than $2^s$ leaves. This describes the equality case without requiring the chosen cells to form a Cartesian product.


At this minimal support size the all-root coefficient can be read off exactly. Suppose the trees have positive depths and the support has exactly $2^k$ elements and reaches the all-root tuple. Choose any one of its leaves $\mathbf x$ and follow its derivation path. On the one split along axis $i$, take the first digit $b_i$ of the opposite subtree. Each other leaf has at least one of these digits, since it left this derivation path at some split. Let $e_i$ indicate the first marker $b_i$ and $u_i$ the final marker of $x_i$. Then $H=\prod_i(1-e_i)$ is separately modular with $H(O)=1$. Among the positive cells only $\mathbf x$ pays its weight. If this weight exceeds $a$, use $Q=\prod_i u_i(1-e_i)$, otherwise $Q=0$. In each coordinate $u_i(1-e_i)$ is submodular and nonnegative. Also $Q\le H$, and $Q$ vanishes at every complete tuple. The functions $R=-H$, $N=-Q$ give an upper bound $\min(a,h_{\mathbf x})$. Minimizing over $\mathbf x$ proves that the least clipped positive weight is sharp.

## 6. The other extremity and a stability estimate

Assume each tree has positive depth and first branching $q_i$. Let $n$ be the number of full cells and put
$$
           m=n\prod_i(1-1/q_i),\quad w_{\mathbf x}=\min(a,h_{\mathbf x}),
           \quad d_{\mathbf x}=a-w_{\mathbf x},\quad b=\sum_{\mathbf x}d_{\mathbf x}.
$$
Write $C$ for the best all-root coefficient. Consider the boxes $B$ obtained by deleting one **fixed** first digit on each axis. Each has size $m$. Define $r=\min_B\sum_{\mathbf x\notin B}d_{\mathbf x}$. Then
$$
     \boxed{\quad \max(0,am-b+r/k)\ \le C\le am-b+r.\quad}           \tag{3}
$$

For the upper estimate choose a minimizing box. In the notation of Section 5 use $H=\prod_i(1-e_i)$, where $e_i$ checks the excluded first digit. Multiply $H$ by the indicator that the tuple of ideals contains the final markers of at least one cell in $B$ with $h_{\mathbf x}>a$. Call the result $Q$. In any one axis, fixing the others, the indicator is the test of meeting a fixed set of final markers. Multiplying it by $1-e_i$ keeps it submodular because adding the excluded first marker can only suppress increments on the selected leaves. Thus $Q$ is separately submodular, $0\le Q\le H$, and $Q$ vanishes on complete tuples. Again $N=-Q,R=-H$ charges exactly $\sum_B w=am-b+r$.

For the lower bound apply the single-axis deletion rule in any order. This retains some $m$ cells by successive one-child deletions, with later decisions allowed to depend on the remaining real coordinates. At a new step the available coefficient on the empty tuple of the previously sorted axes is the product of their empty multiplicities times $a$. This is at least the maximum possible remaining weight. Ordinary sorting on the other fibres accounts for the rest of $aL(N)$. Equivalently one can apply the two-pass argument of Section 5 of the twelve-cell note inductively. In an order with axis $i$ last, its deletion is fixed. Hence
$$
 C\ge am-b+\mu_i,\qquad
 \mu_i=\min_c\sum_{\mathbf x:\,\text{first digit on }i=c} d_{\mathbf x}.
$$
All bounds hold simultaneously. Choosing each excluded digit at its minimum gives $r\le\sum_i\mu_i\le k\max_i\mu_i$. This proves (3).

For zero-one inputs with $a=1$, the largest size of a support with zero price is $n-m$, attained precisely by complements of these boxes. More generally, if the price is zero and there are $m+s$ missing cells, then some such box has at most $ks$ missing cells outside it, and at most $(k-1)s$ present cells inside. This is a stability statement in terms of the number of missing cells. It uses no numerical lower bound on the positive entries because the zero property depends only on support.

For general weights the minimum price at a fixed total clipped weight $W$ is exactly $(W-a(n-m))_+$. Fill outside a fixed box first, then inside, using raw weights at most $a$. Inequality (3) proves the lower bound and the box witnesses give equality. When $W\ge a(n-m)$ equality holds precisely if all deficiencies are confined to one box.

## 7. Counting with a single trit

At modulus $2^d$ and a single trit there are $m_0=2^{d-1}$ leaves in each parity class. There are $A=1+3(2^{m_0}-1)$ possible zero-one inputs on a single parity class using at most one color, and $B=(2^{m_0}-1)^2$ using exactly a prescribed pair. If both classes have at least two colors and have two common colors, the ordinary sequential rule already gives a positive price. All other cases with at least two colors in each class use distinct pairs of colors. By Section 9 of the path note there are $4^{m_0}-z_{d-1}$ positive choices for each such pair on its own class. Thus the exact number of positive supports on the whole grid is
$$
        (2^{3m_0}-A)^2-6\big[B^2-(4^{m_0}-z_{d-1})^2\big].
$$
For $d=2,3$ this gives respectively $2,724$ of $4,096$ and $16,290,996$ of $16,777,216$. In the second case $6\cdot1,416=8,496$ full-grid supports have positive price despite every split of the two sequential rules giving zero.

A smallest such example uses only **six** positive cells. Take $(0,0),(0,1),(1,0),(3,0),(5,2),(7,2)$ at depth three. The four odd entries and two even entries create the empty pair by the merges in Section 2 of the path note. Conversely, needing both sequential rules to vanish implies the two color pairs are distinct, with at least one parity class using at most one positive color at each leaf. To have a positive path price that class needs two incomparable forks with opposite-color pairs. This takes four cells. The other parity class needs two cells.

## 8. Computing a witness

[The program](proofs/prefix_closure.py) evaluates the test bottom up. At a node tuple, on each axis find the best value in each child subtree along that single fibre. The second largest of those values is the best threshold using that axis. Maximize over axes. Keep also the best value below the tuple in each fibre, so that every child query has a stored answer. This gives a direct algorithm on the product of the node sets. With a bounded number of axes it takes a linear number of arithmetic operations in the size of that product.

~~~sh
python3 -B proofs/prefix_closure.py --input examples/prefix-six.json
python3 -B proofs/prefix_closure.py
~~~

[The example](examples/prefix-six.json) lists ordinary residue labels at full depth. Every output pair in its derivation is (depth, low residue). The test suite compares the decision with all 54 prices on the $4\times3$ grid for each of the 4,096 supports. A separate exhaustive comparison on a $2\times2\times3$ grid uses direct repeated closure. The program also reconstructs full two-pass completions and tests the integer extension on ideal tuples. These finite [checks](logs/prefix-closure.log) illustrate the general proofs above.
