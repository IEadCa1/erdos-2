# A path formula for weighted rearrangement at arbitrary binary depth

The first prime is 2. The other observed coordinate can be any prime power. In each parity class the weights may be supported on two different words of the second coordinate. The two pairs can differ between the parity classes. In this setting the exact answer at **every binary depth** can be computed by additions and minima on the binary tree. A proof by sorting gives a matching family of examples for sharpness. No polyhedral enumeration is needed for the theorem.

At depth two, the general theorem on [twelve cells](WEIGHTED_TWELVE.md) gives the sharp coefficient for all weights on a trit. Its comparison with the best two sequential orders has **no finite constant** at depth three. Both orders can give zero while the sharp coefficient is positive. The example in Section 2 explains what changes.

## 1. Statement

Use the prefix ideals, complete levels and full paths of [WEIGHTED_TWELVE.md](WEIGHTED_TWELVE.md). The first tree now has $2^d$ leaves, $d\ge1$, indexed by $x=0,\ldots,2^d-1$ with low digits read first. The second tree has $n$ leaves and depth at least one, with the same number of children at any given level. All leaves on each side are equiprobable. Write $P_x,Q_y$ for the full paths, $C_i,T_j$ for the complete initial levels, and $O$ for the empty pair.

Let $b_i$ be $2^d$ times the probability of exactly $i$ matching initial binary digits. Thus $b_i=2^{d-i-1}$ for $i<d$ and $b_d=1$. If the second tree has $n_j$ nodes at depth $j$ with $n_0=1$, take $t_j=n/n_j-n/n_{j+1}$ except at its last depth, where $t_j=1$. These are integer counts. Use
$$
  L(N)=\sum_{i,j} b_i t_j N(C_i,T_j)-\sum_{x,y}N(P_x,Q_y).
$$
Let $R,N$ be separately supermodular on the two ideal lattices, with $D=N-R\ge0$. For $a\ge0$ and arbitrary nonnegative weights $h_{xy}$, the question is to find the largest universal $c$ in
$$
   a L(N)+\sum_{x,y} h_{xy} D(P_x,Q_y)\ge cD(O).                       \tag{1}
$$
This is in units of total weight. Divide $c$ by $2^d n$ in the corresponding statement for averages.

Take $w_{xy}=\min(h_{xy},a)$. In each parity class $s$ assume all positive entries are in at most two columns $A_s,B_s$. The following rules are exhaustive.

* If some parity class uses no column or uses only columns sharing one first digit on the second tree, then $c=0$.
* Suppose each class uses two columns with different first digits. If the two unordered pairs coincide, then $c$ is the least of the four total weights, one total per parity class and column.
* Otherwise use the following path formula separately on each parity subtree $s$, with its own columns $A_s,B_s$. For a vertex $v$ let $X_v$ be its descendant leaves and put
$$
 U_v=\sum_{x\in X_v}w_{x,A_s},\qquad
 V_v=\sum_{x\in X_v}w_{x,B_s},\qquad m_v=\min(U_v,V_v).
$$
At a leaf put $p_v=m_v$. At a fork with children $l,r$ use
$$
 \boxed{\quad p_v=\min\{p_l+m_r,\ m_l+p_r\}.\quad}                   \tag{2}
$$
Then the best coefficient is
$$
                         \boxed{c=\min(p_{\rm even},p_{\rm odd}).}     \tag{3}
$$

The formulas include arbitrary weights above the budget, with no extra gain for their excess. They require only a linear number of operations in the size of the two binary subtrees once the support and weights are given.

## 2. An obstruction at modulus eight

Take a single trit in the second tree, budget one and the following two arrays. For clarity the rows are in **ordinary residue order**, from 0 through 7.
$$
 U=\begin{pmatrix}
 1&1&0\\1&0&0\\1&1&0\\1&0&0\\
 1&1&0\\0&0&1\\1&1&0\\0&0&1
 \end{pmatrix},\qquad
 V=\begin{pmatrix}
 1&1&0\\1&0&0\\1&1&0\\0&0&1\\
 1&1&0\\1&0&0\\1&1&0\\0&0&1
 \end{pmatrix}.                                                     \tag{4}
$$
The odd rows have the same multiset on both sides. First deleting a parity per column can leave mass only in column 0, which the trit deletion removes. First deleting a trit per row can leave mass only on the even rows, which the parity deletion removes. Both assertions continue to hold for every entrywise smaller array. Thus even a sum of such sequential tests on any split of the weights gives zero.

In $V$ the two odd rows congruent to 1 modulo four use the same trit, and the two congruent to 3 use the other trit. Both $m$ values at those two forks are zero. In $U$ each of the two odd forks has $m=1$ and $p=0$. Thus the odd price is 1 in $U$ and 0 in $V$. The even price is 4 in both cases. Formulas (2)–(3) give **exactly 1 and 0**.

The first pass in $U$ has a short explanation. Merge rows 1 and 3 at trit 0, and rows 5 and 7 at trit 2. Both intersections are the single odd marker. Merge those two occurrences at their different trits, giving the odd marker times an empty trit. At the even row 0 merge trits 0 and 1. The two binary ideals now paired with empty trits have empty intersection, as required.

The same example works at any depth $d\ge2$ with four replaced by $2^{d-1}$ even rows using both 0 and 1, and the odd rows using 0 or 2 according to their **last** binary digit. Each pair of odd leaf siblings has $m=1,p=0$. Formula (2) gives $2^{d-2}-1$ for the odd price. This is the joint total. The average coefficient tends to $1/12$ for a trit while every sequential split above still gives zero.

## 3. Two forms of the path formula

In a parity subtree choose a path to a leaf. Partition the leaves into the subtrees left behind at each turn and the final single leaf. For each part take the smaller of its two total weights. The least possible sum over the path choices is exactly (2). This follows by conditioning on the first turn.

There is a complementary description. For each internal node define
$$
                  d_v=m_v-m_l-m_r\ge0 .
$$
Cancel, at each leaf, as many pairs of different colors as possible. Move the unmatched copies upwards. At every fork again match as many opposite colors as possible. There are exactly $d_v$ new pairs there, each made of two leaves in opposite children. The remaining copies have at most one color and their number is $|U_v-V_v|$. The total number of matched pairs in the subtree is $m_v$. This construction uses integer weights for now.

For its root $s$ put
$$
             H_s=\max_{\pi}\sum_{v\in\pi,\ v\text{ internal}}d_v ,
$$
where $\pi$ runs over paths beginning at $s$. Then
$$
                             p_s=m_s-H_s.                             \tag{5}
$$
Indeed $H_v=d_v+\max(H_l,H_r)$ at a fork, and $H_v=0$ at a leaf. Equation (5) follows from (2).

## 4. Turn pairs at incomparable nodes into common ideals

Start with the marked copies valued at $R$, namely $w_{xy}$ copies of $(P_x,Q_y)$ at each cell. At a leaf each direct pair gives a copy with empty second ideal by intersection, since the two marked words differ at their first digit. There is also a copy at the union of those two words.

For the other pairs, use $H_s$ batches. Give the $d_v$ pairs matched at $v$ consecutive distinct batch numbers starting at one plus the sum of the $d_u$ on its strict ancestors in the parity subtree. A batch meets each node at most once, and its nodes are pairwise incomparable. A maximizing path uses every number, so there are exactly $H_s$ nonempty batches.

Take a batch of size $k$. Its pairs are $(x_j,A_s),(x'_j,B_s)$, $1\le j\le k$, where $x_j,x'_j$ have a common prefix down to the node of their pair. Sort the $k$ binary ideals in each color separately into a chain by repeated intersections and unions. This is valid on either coordinate by separate supermodularity. For a list of $k$ ideals sorted by inclusion, the $r$-th largest is the set of nodes occurring in at least $r$ original ideals. For every $r\ge2$ the two sorted ideals coincide. Indeed below any chosen node there is at most one path of a given color. Everywhere else the two lists have the same counts.

Merge these $k-1$ common ideals across the two colors. They produce $k-1$ copies with empty second ideal. All still have their binary ideal inside the same parity class. Including direct matches, there are exactly $m_s-H_s=p_s$ such copies. Now match the two parity classes with empty second ideals. Each time one copy of $O$ appears, since binary paths of opposite parity have no common nonroot marker. This gives the price in (3).

## 5. The second sorting pass

Replace every $R$ by $N$. The increase is at least $cD(O)$. Add the reserved $a-w_{xy}$ copies of each original pair. It remains to justify that the new list can be sorted all the way to the prescribed product of complete levels. The issue is that the first pass altered some binary ideals before matching the two colors.

At a leaf, after direct matches, at most one color had any surplus. For each surplus occurrence used in a batch there is an unused opposite-color copy of the **same leaf** in the reserve, since $\max(w_{x,A_s},w_{x,B_s})\le a$. In the second pass sort these complementary copies in the same batches, with colors exchanged. The largest ideal in each color of the original batch has an identical partner of the other color in the new batch. The remaining $k-1$ pairs in the new batch also have identical binary ideals. Merge across colors in each of these pairs. In every unused portion at a leaf, the two colors have equal counts and can be merged there as well.

Consequently each parity subtree has converted all copies of its two marked words into empty second ideals and copies of their union. Only the former have been merged between parity classes. For the union group on this subtree the binary node counts are precisely those of $a$ copies of each original binary path in the subtree. This holds batch by batch because across the two passes there are two complete lists with the same occurrence counts before merging the two colors. The other, unmarked second words each have the same binary node counts. Sort each of these groups separately in the binary direction. Their sorted binary lists are identical.

At each resulting binary ideal reassemble and sort the second coordinate. For every original leaf on the second axis there were $a$ copies per binary leaf before the first pass. The union of the two selected words contains their markers without overlap. Thus the remaining list at each binary position has the same second-coordinate marker counts as one copy of every word. It has one fewer entry, the empty second ideal already removed. Sorting therefore gives precisely the complete levels, with one fewer empty entry. Finally, sort all binary ideals at each complete second level across both parity classes, including the earlier empty entries. Their binary node counts have been preserved even by the cross-parity merges. This gives $ab_it_j$ copies at $(C_i,T_j)$, proving the lower bound. In this description equal binary positions may occur repeatedly, and may be matched in any order.

For identical column pairs on both parity classes, sort binary paths at each of the two words separately. This leaves at least the smaller parity total at that word with empty first ideal. Merge the two resulting lists at that empty ideal. This is just the ordinary sequential rule, with completion to the product as in Section 5 of the twelve-cell note. In the zero case the lower bound follows from $L(N)\ge0$.

For rational weights clear denominators. For arbitrary real weights pass to the limit in (1). All quantities on the right are finite minima, sums and differences of continuous functions of the weights on the fixed supports.


## 6. A matching upper bound on all weights up to the budget

For two distinct pairs, choose the parity subtree $s$ achieving (3). Name its columns $\alpha,\beta$ so that $\beta$ does not occur in the other parity class. Let $e(X)$ indicate presence of the **opposite** parity marker in a binary ideal $X$. Let $u(Y)$ and $v(Y)$ indicate presence of the final markers of the words $\alpha$ and $\beta$ in the second ideal $Y$.

Choose a minimizing path in $s$ as in Section 3 and denote its nodes by $z_1,\ldots,z_d$, starting with the parity marker. The part at $r<d$ is the subtree left behind at $z_r$, and the last part is the leaf $z_d$. For each part choose $a_r=1$ if the $\alpha$ total is smaller and $a_r=0$ if the $\beta$ total is smaller, with either choice at equality. Write $a_0=0$. The modular function
$$
                A(X)=\sum_{r=1}^d (a_r-a_{r-1})\mathbf1_{z_r\in X}
$$
is either zero or one at every ideal. It reads the value at the last path node present. Define
$$
 \boxed{ H(X,Y)=(1-e)(1-u)+e v+A(X)(u-v). }                         \tag{6}
$$
It is modular separately in both coordinates. If $A=0$ it is either $1-u$ or $v$. If $A=1$ it is either $1-v$ or $u$. It is nonnegative with $H(O)=1$. On an opposite-parity path its value is $v$, zero at every nonzero weight there. On a path in part $r$ the two indicated values are $a_r,1-a_r$. Thus the path sum against $w$ is exactly $p_s$.

For weights $\le a$ take $R=-H,N=0$. This gives equality. In the identical-pair case, choose the least of the four totals, with word $\alpha$ in parity class $s$. If $\beta$ is the other column use $H=(1-e)(1-v)$. In the zero case take $H=(1-e)(1-v')$, where $v'$ tests the common first digit on the class under consideration. If it is empty, take $v'=0$. These witnesses have the same properties.

## 7. A selective witness for weights above the budget

The lower bound follows by clipping since $D\ge0$. To prove sharpness for the original weights the upper example must no longer charge a marked position by its full weight if this exceeds $a$. There is an explicit way to do this without changing the chosen path.

For the distinct pairs use the same $H$. Mark a leaf $x$ in the chosen parity subtree if its charged column in (6) has weight strictly greater than $a$. For a binary ideal let $r$ be the last selected path node present, or 0 if there is none. Set $q_\alpha(X)=1$ if $r\ge1$, $a_r=1$, and $X$ contains a marked leaf in **part $r$**. Set it to zero otherwise. Use $a_r=0$ instead for $q_\beta$. The last part contains only $z_d$.

Both functions are submodular on binary ideals. Check the elementary two-addition inequality. If neither available node is the next selected path node, the index $r$ does not change and the test is either zero or the indicator of meeting a fixed set. If one is the next selected path node, the other is necessarily outside its entire descendant subtree. After adding the path node the other node has zero marginal, since the new part lies inside that subtree. Beforehand its marginal was nonnegative. This also covers the step onto the final leaf.

Define
$$
            Q(X,Y)=q_\alpha(X)u(1-v)+q_\beta(X)v(1-u).
$$
This is separately submodular. In the second coordinate the only mixed coefficient is $-(q_\alpha+q_\beta)$ on the product $uv$. At $u=1,v=0$ the value of $H$ is $A$, and at $u=0,v=1$ it is $1-A$, so $0\le Q\le H$. At every complete pair $Q=0$ because the two tested leaves have the same depth. On paths $Q$ is 1 exactly at the selected high-price cells, and 0 elsewhere. Set $R=-H$, $N=-Q$. The path term in (1) disappears at the selected cells while $aL(N)$ pays exactly $a$ for each. Hence equality holds with $D(O)=1$.

For the identical-pair case let $q(X)$ indicate that $e=0$ and that $X$ contains some chosen high-price leaf of the least-total class. Use $Q=q(X)u(1-v)$ with $\alpha$ the charged column. The indicator of hitting the set of selected leaves is nondecreasing and submodular. Requiring $e=0$ keeps submodularity since adding the opposite marker can only suppress a marginal on those leaves. Again $Q\le H$ and the same proof works. The zero case needs no correction. If $a=0$ use the same constructions with the pairs determined by the original support, or simply take $N=\mathbf1_{\{O\}},R=0$.

For application to actual insertion costs, one can use (3) of the twelve-cell note with this pair $N,R$. The sharpness assertion is for the abstract class there. It does not assert that an extremal assignment comes from a covering system.

## 8. Consequence of the formula

The number $m_s$ counts the possible opposite-column pairs ignoring the relative positions of their binary words. The loss in (5) is exactly the greatest total of the newly formed pairs on one descending path. In particular, when each leaf has only one positive color, $p_s>0$ if and only if there are two incomparable forks at which a new opposite-color pair is formed. The formula computes the amount as well as detecting its positivity.

The [evaluator and checks](proofs/path_prices.py) operate directly on the two lists of weights. The sorting tests also track the full multiset through both passes on finite examples. The [smallest example](examples/path-eight.json) uses (4). See [the log](logs/path-prices.log).


## 9. The exact additive gain and a count at modulus eight

Assume the pairs are distinct and each pair separates at the first second-axis digit. In the first sequential order only common colors can survive deleting one parity per column. There is at most one common color, which can be deleted in the second step. The opposite order gives exactly
$$
                      B=\min_{s}\sum_{x\in s}m_x
$$
with $m_x$ at leaves. Arbitrary additive splits into these two ordered rules cannot improve $B$, even with unlimited splitting budget on $w$. The first rule vanishes on every subarray, and the second is superadditive and nondecreasing.

Let $n_0=2^{d-1}$ be the number of leaves on each parity arm. For $d\ge2$ the largest possible value of $c-B$ at fixed budget $a$ is
$$
                              (n_0/2-1)a .                             \tag{7}
$$
Indeed on each arm subtract $m_x$ from both entries at each leaf. This subtracts $\sum_x m_x$ from every path score on that arm. Each leaf of the residual array has at most one positive entry. Increase all these positive entries to $a$. The path price cannot decrease. After rescaling to $a=1$ the total number of pairs is at most $n_0/2$. If it is nonzero then at least one fork supplies a pair, and a maximizing path in (5) removes at least one. Apply this estimate to an arm on which the original direct sum was $B$. The last-digit example in Section 2 attains (7). At $d=1$ the gain is zero.

For a zero-one array on one binary subtree of height $j$ with $m=2^j$ leaves, let $z_j$ be the number of assignments of the $2m$ weights for which $p=0$. The number for which even $m_{\rm root}=0$ is $u_j=2\cdot2^m-1$. By (2) a zero path price requires one child with zero path price and the other with zero smaller total. Both possibilities hold simultaneously exactly when both smaller totals vanish. Hence
$$
           z_0=3,\qquad z_{j+1}=2u_j z_j-u_j^2 .
$$
At modulus eight $j=2$, giving $z_2=77$. A positive joint price in both arms thus occurs on $179^2$ arrays. A positive sequential price occurs on $(256-3^4)^2=175^2$ arrays. Their difference is **1,416** among the $65,536$ inputs. With four leaves per arm a new pair can improve the leaf sum only when both bottom forks have a pair of opposite singleton colors. Then that arm has zero leaf sum. Thus these are exactly the strict improvements at this depth with zero-one weights and budget one.
