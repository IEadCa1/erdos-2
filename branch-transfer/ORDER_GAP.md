# Exactly when all fixed orders can miss a positive price

Use the finite uniform prefix trees and total units of [PREFIX_CLOSURE.md](PREFIX_CLOSURE.md). Every coordinate has positive depth, with at least two children at each internal node, and constant branching within each level. A positive budget $a$ is available on the whole rearrangement loss. The target is the tuple of roots. We allow the order of observed axes in a proof to depend on the branch. The question here is when that freedom can change **zero to positive**.

## 1. Classification

Let $n_i$ be the number of leaves of tree $i$, $q_i$ its first branching number, and $m_i=n_i/q_i$ the number of leaves in one first branch. A fixed order deletes one axis at a time. At each step, on each fibre, keep the total weight outside the heaviest first branch. Begin with weights clipped at $a$. The test is positive precisely when a binary derivation can be made by splitting in the reverse of that order on every branch, using two distinct first branches at every split.

Call a support exceptional if its joint price is positive but all fixed orders have price zero. Because the fixed-order rules are monotone, splitting any amount of the weights among them also gives zero in that case. A larger budget cannot remove a support obstruction.

| Number $k$ of axes | Necessary and sufficient condition for an exceptional support to exist | Least possible size when it exists |
|---|---|---:|
| 1 | Never | — |
| 2 | $m_1\ge4,\ n_2\ge3$ or $m_2\ge4,\ n_1\ge3$ | 6 |
| At least 3 | At least two axes have three or more leaves | $2^k$ |

In particular, at modulus $4\cdot3$ the two orders detect positivity between them. At $8\cdot3$ there is a six-cell exception. At $4\cdot3\cdot5$ a different mechanism gives an eight-cell exception using only two of the four binary labels. By the minimal-support result of the closure note, that last example has exact price equal to its least positive clipped weight.

For each fixed family of trees with no exceptional support there is a finite approximation factor for the best single order. Indeed for every zero-one array $u$ the best order has integral price, and positive price is at least one. A direct uniform estimate for arbitrary weights is given in Section 5 below.

## 2. Two axes

Suppose the final step of a nontrivial root derivation merges in $X$. On two different first branches of $X$ it must have produced the root of $Y$. At most one first branch of $X$ can contain a leaf with two different first digits of $Y$ on the support. Otherwise deleting $Y$ and then $X$ already works.

In the other branch, find a step creating the root of $Y$ at some node $v$ of this branch. This can be done by following any earlier $X$ merges backwards. Choose the first creation in its subderivation. Its two inputs use distinct first branches of $Y$. The node $v$ cannot be a leaf of $X$ because each leaf there sees at most one first digit of $Y$.

Each input must use at least two different leaves of $X$ below $v$. A single leaf could never generate a proper ancestor on that axis. All second coordinates in the leaves below an input are descendants of its specified $Y$ node. The two sets of $X$ leaves must therefore be disjoint. This proves $m_X\ge4$. The other first branch needs at least two further cells. If $Y$ had only two leaves, both would occur on both of the first $X$ branches and the opposite fixed order would work. Thus $n_Y\ge3$. Interchanging the axes proves necessity.

For the converse, let $v$ be a node directly below the root of $X$. Choose four leaves below $v$ in two disjoint pairs, both pairs having lowest common ancestor $v$. This is possible by the level regularity and $m_X\ge4$. If $v$ has at least four children, use four different ones. Otherwise take two leaves from each of two children and pair across them.

Choose two different two-element sets $\{\alpha,\beta\}$ and $\{\alpha,\gamma\}$ of $Y$ leaves such that the two leaves in each pair have distinct first digits. This is possible whenever $n_Y\ge3$. Give the first pair of $X$ leaves label $\alpha$, the second pair label $\beta$. On one leaf of a different first $X$ branch put both $\alpha$ and $\gamma$. The first four cells generate $(v,\mathrm{root})$, and the other two generate a second such tuple in the opposite branch. The two fixed orders both fail. One order has a row with two colors on only one first branch, the other has only one common column. This is the six-cell construction.

## 3. Three or more axes

Suppose only one axis $Y$ can have more than two leaves. Every other axis is a single binary digit. Fix one symbol on each binary axis. In any derivation of the root tuple, whenever a step merges the two leaves of a binary axis, follow only the input with its fixed symbol. At all other steps retain both inputs. After projecting away the binary axes this gives a derivation of the root of $Y$ on that particular slice. Formally one can restrict the proof tree one binary axis at a time. Above a retained merge on that axis both inputs have the same label until the step that created its root, so the pruning is consistent.

Each binary slice must thus contain two different first digits of $Y$. Delete $Y$ first and all binary axes afterwards to obtain a positive fixed order. The same proof applies when $Y$ is binary as well. In fact, in this case the full price is the minimum over the binary slices of the clipped weight outside the heaviest first branch of $Y$. The lower bound is the indicated fixed order. The upper bound is the fixed deleted box which retains just that slice and omits the heaviest digit in it.

Now let $Y,Z$ both have at least three leaves. Choose a third axis $X$ and leaves $x_0,x_1$ with distinct first symbols. Choose two pairs $A_Y,B_Y$ as in the preceding section, and likewise $A_Z,B_Z$, using $Y$ and $Z$ separately. Write $A_Y=\{y_0,y_1\}$ and $A_Z=\{z_0,z_1\}$.

* On slice $x_0$, attach the pair $A_Z$ to $y_0$ and $B_Z$ to $y_1$.
* On slice $x_1$, attach the pair $A_Y$ to $z_0$ and $B_Y$ to $z_1$.

The first slice reaches both roots by deleting $Z$ first, and the second by deleting $Y$ first. Then merge in $X$. A fixed order beginning with $Z$ fails on the second slice because at most one $Y$ leaf occurs twice there. Beginning with $Y$ fails on the first slice. Beginning with $X$ leaves the intersection of the two four-cell supports. They are distinct since their projections to $Y$ have sizes two and three. At most three cells remain, too few for the two roots.

For each remaining axis take a Cartesian product with two leaves in different first branches. The extra factors can be removed first. In any proposed fixed order an extra deletion merely removes such a factor, leaving the obstruction on the original three axes. This gives exactly $2^k$ observations. No smaller support can reach the root tuple by Section 5 of the closure note.

## 4. An eight-cell example on modulus 60

Use a pair of binary digits, one trit and one digit at 5, indexed by ordinary low residues. The complete support is

| Residue mod 4 | Residue mod 3 | Residues mod 5 |
|---:|---:|:---|
| 0 | 0 | 0, 1 |
| 0 | 1 | 0, 2 |
| 1 | 0 | 0, 1 |
| 1 | 1 | 0 |
| 1 | 2 | 1 |

At residue 0 first merge the two pairs along the 5-axis. At residue 1 first merge along the 3-axis at residues 0 and 1 modulo 5. The last merge uses the two opposite binary first digits. With all eight entries one and budget one the exact coefficient in total units is one, or $1/60$ for an average. The six fixed orders all give zero.

## 5. A quantitative converse for positive supports

Let $n=\prod n_i$, and suppose exceptional supports do not exist on these axes. For any support $S$ that fails the joint test, the integer witness in Section 4 of the closure note, with $M=2k+1$, gives a separately modular nonnegative function $H$ equal to one at the root and zero at each positive leaf. Its value on every other leaf is at most $M^D$, where $D$ is the sum of the tree depths.

Let $p$ be the best sequential total at the clipped array. If $p<a$, take the support of entries strictly greater than $p$. The fixed-order rule cannot be positive on its indicator, since scaling by the least such entry would give a price greater than $p$. By hypothesis this support fails the joint test. Apply the witness with $N=0$, $R=-H$. The raw weights on its complementary leaves are at most $p$. Thus $C\le n M^D p$. If $p\ge a$, the fixed-box upper bound $C\le na$ suffices. This proves existence of a uniform factor. It is deliberately crude. The sharp factor on $4\times3$ is two by the twelve-cell theorem.

Conversely, when an exceptional support exists, add a small positive constant to every zero weight in its unit array. The joint coefficient stays bounded below by one while all fixed orders tend to zero. Even strictly positive weights have no uniform approximation factor on that family of trees.


## 6. Two orders suffice to within a factor of two on a larger class

Here is a direct upper certificate, including arbitrary prices above the cap. Let the axes be $X,Y$. Call $A$ the price on the clipped array obtained by removing one first $X$ symbol separately at each $Y$ leaf, then one first $Y$ symbol $b$ globally. Let $B$ be the reverse price, with global $X$ symbol $a$ removed. Use choices attaining these minima. Write $r(y)$ for the $X$ symbol removed at leaf $y$ and $s(x)$ for the converse.

For each first branch of $Y$ other than $b$, suppose one can choose a descending path such that $r(y)$ is constant on each part left behind by the path and on its terminal leaf. Make the symmetric assumption on $X$ outside $a$ for $s(x)$. The paths may be different on different branches. Then
$$
                  \max(A,B)\ \le C\le A+B\le2\max(A,B).             \tag{1}
$$
The condition is automatic for two single digits of any widths and whenever each first branch contains at most two leaves. It also holds for **modulus four against modulus nine**. Among three descendants there are only two possible removed binary first digits. At least two use the same one, so the path can pass through the third.

### A certificate on ideals

Use $I,J$ for the two ideals and $x,y$ for the numbers of first markers present in them. For each present branch $v\ne b$ of $Y$, look at the last marker of its chosen path that belongs to $J$. Write $r^*_v(J)$ for the value recorded on its part. Give this branch a contribution one if the corresponding $X$ marker is absent and zero otherwise. Sum over present $v\ne b$ to obtain $U(I,J)$. Define $V(I,J)$ symmetrically.

For fixed $I$ the contribution on branch $v$ is a value chosen along a path, starting at zero before the first marker. It is modular on $J$ by telescoping successive changes on path markers. For fixed $J$ it is constant or one minus a single marker on $I$. Thus the function
$$
                     H=(x-1)(y-1)+U+V
$$
is separately modular. It equals one at the origin. With both ideals nonempty it is nonnegative. When $I$ is empty, $U$ counts the present $Y$ markers other than $b$ and $V=0$, giving $H=1-\mathbf1_{b\in J}$. The other empty case is symmetric. On paths the first term disappears and $U,V$ record exactly the two retained sets of cells.

### Selective clipping with the same paths

For each branch in $U$ and its current part, check also whether a pair of full leaves present in $I,J$ has raw weight greater than the cap, with the $Y$ leaf in this part. Keep the old zero-one contribution only if this additional test succeeds. Write $U'$ for the resulting sum and similarly $V'$. We have $0\le Q=U'+V'\le H$, including the empty cases where $Q=0$.

At fixed $J$ each term in $U'$ is a test of meeting a fixed set of full $X$ leaves, suppressed when one specified first marker is present. This is submodular. At fixed $I$ use the elementary two-addition test on $J$. If neither addition advances the selected path, the only possible changes are those of an ordinary test for meeting a fixed set. If one addition advances the path, the other lies outside the new subtree and has zero marginal afterwards. Before the advance its marginal is nonnegative. This proves separate submodularity. The proof for $V'$ interchanges the roles.

At a tuple of complete levels, the presence of a full leaf on each side forces every first marker to be present, so both tests vanish. Put $N=-Q$, $R=-H$. This pair charges each retained cell exactly its clipped weight for each retention, proving the middle inequality of (1).

### Why a path is the appropriate restriction

Suppose a selector on one branch assigns a single symbol to every ideal in that branch containing its first marker. Represent its answer by a standard basis vector and assume its components are modular. On the ideal lattice each marker then has a fixed vector increment, by removing incomparable markers one at a time in the modular identity. Two incomparable increments cannot both be nonzero. Indeed choose the ideal containing their strict predecessors and neither marker. The four answers before and after the additions must form a parallelogram of standard basis vectors. Equality of the sums of the two diagonals forces the two pairs of endpoints to coincide as multisets, so at least one increment is zero. All nonzero changes therefore lie on one path. This gives exactly the rule used above.

### Sharpness beyond the twelve cells

The factor two is attained on modulus four and a single digit of every width at least three. Use the array $U$ at the end of Section 5 of the [twelve-cell note](WEIGHTED_TWELVE.md), padding the extra columns with zeros. In the two-pass proof for the original three columns, keep the extra unmarked columns aside. Sort their binary rows into the same complete distribution, then at each complete binary ideal sort the union of the original three symbols with all additional singleton symbols. This preserves the original lower price two, and the two sequential prices remain one.

At modulus four against modulus nine, put these three columns on one representative of each first trit. Choose the three representatives together with probability $1/3$, using the other two simultaneous choices to balance the marginal. The suffix bound (3) of [RECTANGLE_PRICES.md](RECTANGLE_PRICES.md) gives the same lower price two. Thus (1) is sharp there as well.

The [order checker](proofs/order_gaps.py) constructs the obstructions in Sections 2–3 and replays the sorting proofs. The eight-cell example can be evaluated independently with the general closure checker.

~~~sh
python3 -B proofs/order_gaps.py --axes 2,2 3 5
python3 -B proofs/prefix_closure.py --input examples/order-sixty.json
~~~
