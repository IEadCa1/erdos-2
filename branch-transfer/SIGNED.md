# Signed counts on a residue tree

This note gives three results.

1. We characterize the integer weights at different depths for which the inverse transform of every deterministic assignment still has integer leaf counts. Those counts may be negative. Balancing the resulting integers gives cuts on selected, possibly nonconsecutive digits.
2. For signed unit weights of both signs we give a facet criterion at arbitrary branching and depth. A skipped digit can make the inequality lose dimension even when the final signed total has the right remainder.
3. Modulo four this gives $2^{2n-3}$ distinct facets on every even $n\ge4$. Each comes with an explicit rational array that violates just that one in the family. Every proper row restriction is realizable. Every layer separately is the correlation matrix of true signs. Except for the unsigned clique direction, even the complete list of exchangeable total tests on every subset can hold.

The single-level background is the hypermetric approach to partition inequalities. See [Chopra and Rao, Facets of the k-partition polytope](https://www.sciencedirect.com/science/article/pii/0166218X93E0175X). The two-level partition model is studied by [Fairbrother, Letchford and Briggs](https://www.lancaster.ac.uk/staff/letchfoa/articles/2018-hierarchical-k-partition.pdf). The unsigned, multi-level result used below is proved in [CLIQUES.md](CLIQUES.md). We do not claim priority for the flat inequalities. The questions here concern the **joint** coordinates for a whole tree, the loss of dimension on skipping digits, and simultaneous realizability.

## 1. The integer condition

Let each word $x_i$ have $D$ digits with arities $q_t\ge2$. A common prefix always starts at the least significant end. Write $A_t(i,j)$ for the indicator of agreement through $t$, with $A_0=1$, and use
$$
                g_t(i,j)=q_t A_t(i,j)-A_{t-1}(i,j).
$$
On the diagonal $g_t(i,i)=q_t-1$. Parent classes at this level carry independent copies of a regular simplex contrast. Throughout, an inequality in deterministic observations also holds for their expectations.

Select any nonempty ordered list of levels $I=(t_1,\ldots,t_m)$ in increasing order. First work with the reduced tree, in which these are all the levels. Set $k_l=q_{t_l}$, $P_0=1$, $P_l=k_1\cdots k_l$, $Q=P_m$. Denote the reduced contrasts by $g'_l$. Fix integer weights $a_{li}$, not necessarily of one sign. For a terminal symbol $z$ form
$$
  M_z=\frac1Q\left(B+\sum_{l=1}^m P_{l-1}\sum_i a_{li}g'_l(x_i,z)\right).       \tag{1}
$$
The sum of these numbers is $B$.

**Integer condition.** The values in (1) are integers for every word assignment and every $z$ if and only if
$$
 B\equiv\sum_i a_{1i}\pmod Q,\qquad
 a_{li}\equiv a_{l+1,i}\pmod{Q/P_l}\quad(1\le l<m,\ \text{all }i). \tag{2}
$$

**Proof.** If all words first differ from $z$ at level one the numerator equals $B-\sum_i a_{1i}$. Moving just one word's first difference from $l$ to $l+1$ changes the numerator by $P_l(a_{li}-a_{l+1,i})$. Moving from a difference on the last digit to equality changes it by $Qa_{mi}$. Every one of these changes can be made, and they generate all the possible numerators starting from the first one. This proves both implications.

The kernels at distinct levels are orthogonal in the uniform sum over $z$. At a single level,
$$
 \sum_z g'_l(x,z)g'_l(y,z)=(Q/P_{l-1})g'_l(x,y).
$$
For different parents the summands are zero. For one parent the identity is the dot product of the vectors $k_l e_u-\mathbf1$, multiplied by the number of terminal descendants. The lower bound on the square sum of $Q$ integers of total $B$ is attained precisely when they are a floor or a ceiling of $B/Q$. Indeed one can transfer a unit from the larger to the smaller whenever two entries differ by at least two. With $r=B\bmod Q$ in $\{0,\ldots,Q-1\}$ this gives
$$
 \boxed{\quad
 \sum_{l=1}^m P_{l-1}
 \left((k_l-1)\sum_i a_{li}^2+
     2\sum_{i<j}a_{li}a_{lj}g_{t_l}(i,j)\right)
                       \ \ge\ r(Q-r).\quad}                          \tag{3}
$$

To justify (3) on the original levels, at each selected digit independently permute its symbols for each **original** parent and forget all skipped digits. Two words agreeing up to the original parent have identical histories of the selected digits so far. On distinct original parents the expected next contrast is zero, even if the earlier retained digits became equal. Thus $\mathbb E g'_l=g_{t_l}$. All choices have positive probability. Equality for the original words requires equality after every such compression.

For binary digits and one selected level, (3) includes all the usual odd sums of signs. At two binary levels, $a_{1i}=b_i$ and $a_{2i}=c_i$ may be **arbitrary signs independently**. If $\sum b_i\equiv2\bmod4$, the inequality becomes
$$
       \sum_{i<j}\left(b_i b_jg_{t_1}(i,j)+2c_i c_jg_{t_2}(i,j)\right)
                     \ \ge\ 2-3n/2 .                              \tag{4}
$$
For $n=6$ the right side is $-7$. The separate squared norms would give $-9$. The two-unit difference comes from an integer remainder that neither single level records.

## 2. Which signed unit inequalities are facets?

Suppose $n\ge3$. First take $a_{li}=b_i\in\{1,-1\}$ independently of $l$, **with both signs present**. Flip all signs if necessary so that the positive group has size $u\ge v$, the size of the negative group. Let $B=u-v$, $r=B\bmod Q$. For a skipped level $t$ write $s_t=\prod_{l:t_l>t} k_l$. An empty product is one.

**Facet criterion.** In the hull of the $D\binom n2$ agreement indicators, the inequality (3) is a facet exactly under these conditions.

* For $m=1$ require $r\ne0$. For $m\ge2$ require $2\le r\le Q-2$.
* At every skipped level $t$ require $u\ge s_t$.
* Exclude the case of one selected level with a skipped predecessor, $u=Q$, $v=1$ and $Q\ge3$.

The same assertions hold if the individual word indicators are included, and after adding other vertices and edges outside the clique. If the **last selected digit is binary**, its coefficient vector may instead be any sign vector. On each row separately, flip just that binary digit when its coefficient changes sign. This gives the stated change of the last contrast. When there are higher observed digits, the map of the full pair arrays under separate flips needs care. We address this point in Section 6.

### The expression after freezing all skips

Fix every skipped digit at zero. On the selected tree (1) is the signed count of words in each terminal class. The nonconstant part of (3) telescopes to $2Q\sum_{i<j} b_i b_j A'_m(i,j)$. We call a coloring balanced when the signed terminal counts differ by at most one. Opposite signs can always be put together in one leaf, with no effect on its signed count. In particular balanced colorings exist.

The edge coordinates are affinely independent as functions together with the constant. Take rectangular differences at two words in a proposed identity. All terms but their pair cost disappear. A matrix with all rectangular differences zero is additive in the two arguments. Symmetry and constant diagonal make it constant. Different common prefix lengths then force all the coefficients to vanish.

## 3. A facet on the tree with no gaps

Here all $m$ levels are observed and selected. Suppose the first remainder condition holds. We prove uniqueness up to scaling of any affine equation satisfied by all balanced colorings.

We will use a simple fact about one-position costs. At the terminal symbols let $f_i$ be real functions such that $\sum_i f_i(x_i)$ is constant on balanced colorings. Then each $f_i$ is constant. To see this, cancel opposite signs in pairs and distribute the $B$ excess positive rows as evenly as possible. Exchanging any two excess positives shows that their functions have the same differences when there are at least two such rows. Permuting the nonconstant terminal counts shows that the common function must be constant. For one excess row vary it directly. The choice of excess positives is arbitrary. Next vary one cancelling pair together to handle the negative rows. This fact also holds if all the remaining signs are positive with nonzero remainder. It only uses the nonzero remainder, not the stronger two-sided condition.

An equivalent form which will be useful later is as follows. If $\lambda_i$ have the same sum in each of the $Q$ terminal classes of every balanced coloring, then $\lambda_i=0$ for every $i$. Apply the preceding fact to $f_i(x)=\lambda_i\mathbf1_{\{x=z\}}$ for fixed $z$. The common sum is $\sum_i\lambda_i/Q$.

**Cancellation step.** Fix an opposite pair $i,j$ and give it any one common symbol $z$. All balanced assignments on the rest extend to balanced assignments in this way. Average the putative affine equation over $z$. Its restriction to the remaining edges is an affine equation on that smaller face. Also, subtract two versions at fixed $z,z'$. This produces a one-position equation on the remaining rows. By the preceding fact it is constant in each argument separately. For a fixed remaining row $h$, the symmetric matrix giving its interaction with the cancelled pair therefore has all rectangular differences zero. As in the dimension argument, it is constant. If $L_{ih}$ denotes the vector of coefficients on edge $ih$, this proves
$$
                       L_{ih}+L_{jh}=0\qquad (h\ne i,j).           \tag{5}
$$
In applying this argument to the smaller list it suffices that there be at least one remaining positive row. The remainder condition ensures this.

**One negative, $B>Q$.** Cancellation leaves the unsigned balanced face with $B$ positive vertices. [CLIQUES.md](CLIQUES.md) Sections 6–7 give uniqueness for it. Each pair of positives avoids some choice of cancelled positive. The scalars for different choices coincide since the remaining edge sets overlap. Equation (5) determines the edges incident to the negative.

**One negative, $1\le B<Q$.** Give the negative the same symbol as just one positive. The $B$ remaining positive words may occupy any distinct terminal symbols. When $m\ge2$, we have $2\le B\le Q-2$. Fix any two of those $B$ rows. To test their cost at an internal level $l$, choose two distinct leaves in one child at this level and two distinct leaves in a sibling child. Hold all the other $B-2$ rows outside those four leaves. Use the first leaf of either child for the first varying row and the second leaf of either child for the second. The rectangular difference forces their cost for two distinct leaves with common length $l$ to equal that with common length $l-1$. This test takes place **after averaging over the cancelled pair**. Hence only the terminal coefficient can remain on a positive pair. Equation (5) removes every internal negative edge too. For $m=1$ there are no internal edges to remove.

To determine the terminal coefficients, use first a single positive at the negative's symbol, with all other positives separate. The negative edges have a common coefficient. Next put any two positives with the negative, the other positives separate. Both patterns are tight. Comparing them forces each positive pair coefficient to be the negative of the common negative-edge coefficient. This includes $B=1$.

**More negatives.** Cancel one opposite pair and apply induction to the remaining face. When $v\ge2$, $u\ge3$. Any pair of positives survives some cancellation. For $u\ge4$ the proportions on those pairs are identical by overlapping the surviving positive edges. For $u=3,v=2$ use (5) with the same negative and two different positives to see that the two positive edges at each positive vertex have equal coefficient vectors. This also proves agreement of the proportions. Now (5) determines every other edge. This proves the claim on the tree without gaps.

## 4. The skipped levels

Subtract the multiple already determined on the reduced tree. When all skipped digits are frozen the remaining equation vanishes identically on every reduced coloring. Full dimension on that tree shows that this equation has the form
$$
               \sum_{t\notin I}\sum_{i<j} d_{ij,t}
                           (A_{t-1}(i,j)-A_t(i,j))=0 .            \tag{6}
$$
We show that each coefficient array $d$ vanishes, by varying only its own skipped digit. All other skipped digits in (6) then give zero. Put $p=\prod_{t_l<t}k_l$ and $s=Q/p$.

**A skipped level with $p>1$.** In a reduced balanced coloring separate one opposite pair from the rest in its prefix of length corresponding to $p$. Give the pair the same suffix, and change its skipped digit only. The signed price stays tight because the two rows cancel. Therefore for any specified one of the $p$ prefixes in a balanced coloring of the other rows,
$$
                   \sum_{h\text{ in that prefix}}(d_{ih}+d_{jh})=0.
$$
Arbitrarily permute the $Q$ terminal classes of that coloring. The sum of the coefficients in every set of $s$ classes is zero. Since $s<Q$ every class sum is zero. By the one-position fact of Section 3 this forces (5) for $d$ as well. Symmetry now gives $d_{ij}=c b_i b_j$. Indeed for a fixed vertex all neighbors of its own sign have equal coefficients by comparison against a neighbor of opposite sign. The same relation holds at each vertex of a sign group of size at least two. The single remaining vertex, if any, is determined from that group.

To prove $c=0$ it suffices to exhibit a tight split with a nonzero product of signed totals on its two sides.

* If $B>Q$, allocate the $B$ surplus positives evenly, with at least one prefix holding $h>s$ of them. Move one positive for every possible suffix in that prefix into a different child at the skipped level. This child has signed total $s$, the other has $h-s$. Any subsequent permutation of the selected suffixes still leaves balanced totals. Keep unused opposite pairs together.
* If $B<Q$, choose $h=\min(B,s-1)$ of the surplus positives in one prefix, with the other $B-h$ in distinct slots outside. Add $s-h$ cancelling pairs in that prefix. There are enough pairs because $u\ge s$ if $B<s$, and otherwise only one is needed. Put the $s$ positive rows on one side in all different suffix slots. Put the $s-h$ negative rows on the other side in distinct slots. Their signed totals multiply to $s(h-s)\ne0$. Every compression gives zero or one in every surviving slot. For $s=1$ use $h=0$.

**A skipped level with $p=1$.** A cut isolating any opposite pair is tight. This also holds for two disjoint opposite pairs grouped together. The other vertices can always be assigned with balanced signed counts. Write $d_i=\sum_{j\ne i}d_{ij}$. Thus
$$
           2d_{ij}=d_i+d_j\quad(b_i=-b_j).
$$
Suppose $v\ge2$. Combining the cuts for two pairs shows that $d_{ik}+(d_i+d_k)/2$ is a constant on positive pairs, with its negative on negative pairs. For example with positives $i,k$ and negatives $j,l$ the additional identity is $d_{ik}+d_{jl}+d_{il}+d_{kj}=0$. Subtract the degree identities of two positive vertices to get $B(d_i-d_k)=0$. The negative degrees are likewise all equal. If $x,y,z$ are the three resulting entries on positive pairs, negative pairs and mixed pairs, respectively, the two cut identities read
$$
        (u-1)(x+z)+(v-1)(y+z)=0,\qquad x+y+2z=0.
$$
Since $u>v$, this again gives $d_{ij}=c b_i b_j$. Isolate $Q$ positives in distinct suffix slots. Distribute the rest so that their signed counts are balanced with total $B-Q$. This is possible even for negative $B-Q$, by swapping the two signs for that placement. The split is tight and $Q(B-Q)\ne0$.

For $v=1$ and $u\ge Q+2$, let $z_i$ denote the edge from positive $i$ to the negative and $Z=\sum_i z_i$. The opposite-pair identities give positive-only degrees $z_i-Z$. Cutting off each $Q$-subset of positives as before gives
$$
  \sum_{i<j\in S} d_{ij}=\sum_{i\in S} z_i-QZ/2\qquad(|S|=Q).
$$
This forces $d_{ij}=(z_i+z_j-Z)/(Q-1)$. Indeed after subtracting this answer every $Q$-subset sum of the remaining positive edges is zero. Swap one vertex to get vanishing sums of $Q-1$ differences among $u-2>Q-1$ possible vertices. Therefore every difference is zero and the common edge is zero. Comparing the resulting degree $(u-2)(z_i-Z)/(Q-1)$ with $z_i-Z$ proves every $z_i=Z$ and hence $Z=0$. For $v=1,u=Q=2$, cutting off either opposite pair and then the two positives gives all three singletons as cuts, which span the three edges. The excluded case is treated below. The possibility $u=Q+1,v=1$ has zero remainder.

## 5. Necessity

When $r=0$ all reduced signed counts at equality are identical. At two or more selected levels their first-level signed counts are then identical as well. When $r=1$ or $Q-1$ these first-level counts are still balanced since just one terminal count differs from the others. Average over the compressions of Section 1. The first selected level alone must satisfy its own signed equality. This is a further affine equation independent of the full one.

For $m=1$ and $r=0$, every reduced terminal class has signed total $B/Q$. Consequently the total signed agreement with any fixed row is prescribed, giving another equation after averaging the retained contrast. For $n\ge3$ such a row equation is independent of a full clique equation.

Suppose a skipped level has $u<s$. Inside each original prefix above that level consider the signed totals sent to its different children. At most one of these totals can fail to be divisible by $s$. To see this, fix the compressed earlier prefixes and independently permute the selected suffix tree within each child. A signed vector of terminal counts whose sum is not divisible by $s$ is nonconstant. By transitivity any one output slot can take at least two integer values. If two children had this property, independent choices would give a range at least two at that slot. Tightness requires a range of at most one. Thus all but one child have total divisible by $s$. As both $u$ and $v$ are smaller than $s$, each such total is zero. The signed sum of pairs whose first difference is at this skipped level is zero in every tight coloring. This equation is independent since it vanishes identically with all skips frozen.

Finally take a single selected level preceded by a skipped one, $u=Q,v=1$, $Q\ge3$. At the first skipped digit, the preceding argument permits only a split of one cancelling pair from all other positives, or all positives from the one negative, or no split. Thus the first-difference arrays span at most $Q+1$ dimensions, fewer than $\binom{Q+1}2$. Any nonzero linear annihilator supplies an extra equality.

## 6. Last-digit sign choices, indicators and additional vertices

If a last selected binary digit uses different signs, change that digit separately in each word to undo the signs. Earlier selected observations are unchanged and the final selected contrast changes by precisely the prescribed pair sign. For a tree ending at the last selected digit this is a diagonal linear isomorphism of its contrast space. This proves the criterion through that digit. The same construction for a polar inequality with only earlier levels selected leaves all additional equalities from necessity in those earlier coordinates.

For later, unselected digits, first freeze them. We can eliminate every remaining edge term at those higher levels by varying only the suffixes of its two rows and taking rectangular differences. To do so we need a tight assignment where the two rows have the same actual prefix through the last selected level. Before undoing the digit flips the two desired words either coincide or differ only at the last selected digit.

For any specified pair of opposite signs, coincidence is obtained by cancellation. For a prescribed positive pair, cancellation with one negative lets one of the two join the other. For two negative rows, cancel one positive with each and put both pairs together. Distinct symbols are also attainable on every specified pair. To separate two positives use two surplus symbols if necessary, or use a cancelling pair at a different symbol. Two negatives can be assigned distinct cancelling symbols. To separate opposite signs, let the prescribed positive be one of the surplus rows and choose the symbol of the cancelling pair containing the prescribed negative freely. If the two prescribed positives are the only positives, one is surplus and one is in a cancelling pair. These constructions use $B>0$ and both signs. Arbitrary permutations of the selected terminal symbols give any required distinct pair. This justifies the rectangular-difference argument.

For the hull including individual indicators, average any proposed tight equation over the common permutations of children in the original tree. The edge terms are invariant and the indicators become constants. After removing the determined multiple, only a sum of one-position functions remains. Work first in the original signed coordinates, undoing any last digit flips. Assigning any cancelling pair one common full word and varying that word shows the functions have the form $b_i f(x)+c_i$. When all skipped digits are common and fixed, the $B$ surplus positives have unequal balanced counts. The common function $f$ is constant on this slice. To join different slices, vary one skipped digit at a time using the tight splits with nonzero signed totals from Section 4. The value of the sum cannot change, so $f$ agrees on those slices. This proves the extended assertion. For outside vertices, first vary two of them to remove their mutual edge coefficients. Vary one outside word and apply the one-position assertion on the clique. Each edge to the clique is then a constant pair matrix by rectangular differences. No further equations remain.

This proves the criterion. In the nonnegative sign case one should use the unsigned criterion in [CLIQUES.md](CLIQUES.md) directly, including its small-size restrictions.

## 7. A complete two-digit family with explicit separating tables

Use only the two binary levels, so $g_1$ records parity signs and $g_2$ records the second signed contrast within each parity. For **even** $n\ge4$ take two arbitrary sign vectors $b,c$ subject to
$$
                   \sum_i b_i\equiv 2\pmod4.
$$
For each such choice, (4) is a facet. The case of a constant $b$ follows by the unsigned clique theorem and then flipping the last digit. There are $2^{n-2}$ choices of $b$ up to sign and $2^{n-1}$ of $c$ up to sign. The first count follows by prescribing the parity of the number of negative signs. Different pairs of choices give different supporting hyperplanes.

Set $h=n-1$. On distinct indices prescribe
$$
  G_{1,ij}=-b_i b_j/h,\qquad G_{2,ij}=-c_i c_j/h,\qquad
  P_{1,ij}=(1+G_{1,ij})/2,\quad P_{2,ij}=(1+G_{1,ij}+2G_{2,ij})/4.     \tag{7}
$$
Use ones on all diagonals. $P_1,P_2$ are the requested probabilities. Each of the two $G$ matrices individually is the Gram matrix of random signs. Take a uniform permutation of $n/2$ plus signs and $n/2$ minus signs, then multiply by $b$ or by $c$. Nevertheless (7) violates its own facet by exactly two units in the normalization of (4).

If $b',c'$ differ from $b,c$ at $u',v'$ positions, the left side of (3) on the new directions is
$$
            \frac{4u'(n-u')+8v'(n-v')}{n-1}.
$$
It is at least four as soon as either vector is different up to overall sign. This proves separation from **all other members** of the displayed family. We next show that deleting any one row restores actual joint realizability, even retaining the full second-contrast observations at the remaining rows.

### A matching lemma for two colors of signs

For even $n\ge4$ the entire table (7) is realizable **if and only if** $4\mid\sum b_i$. One direction was proved above. To prove the converse we may remove $c$ by flipping the second digits. Denote a first sign by $X_i$. A second sign $Y_i$ contributes $Y_iY_j$ only on $X_i=X_j$. We construct an assignment law for $c_i=1$ for every $i$.

Write $a\ge d$ for the numbers of plus and minus signs of $b$ after an optional global sign flip. Thus $4\mid (a-d)$. In each block below the first signed total $\sum b_i X_i$ is zero, and the second signs sum to zero within each parity. Independently flip the first signs of a whole block with probability half and independently flip all its second signs with probability half. Thus pairs from different blocks have zero expected contrast in either coordinate.

Three types of block suffice.

* On two opposite signs choose the same first sign and opposite second signs.
* On four equal signs use one of each residue, in uniformly random order.
* On $d$ plus and $d$ minus signs use the balanced block described below.

The first two blocks have both $-b_i b_j G_{1,ij}$ and $-G_{2,ij}$ equal to one divided by the block size less one, on distinct rows in a block. We prove the same for the third.

**Balanced block.** Choose the $2d$ products $b_i X_i$ uniformly subject to their sum being zero. Exactly $i$ positive and $i$ negative rows have first sign $+1$, with probability $\binom di^2/\binom{2d}d$. The other parity contains $d-i$ of each. This gives the required first-contrast correlations. On the two parities choose the sums of second signs among the positive rows to be $U,V$. Use sums $-U,-V$ among the negative rows. Uniformly assign the prescribed signs among their rows. We can choose, with a common mixing probability independent of $i$, between
$$
 (U,V)=(i\bmod2,(d-i)\bmod2),\qquad (U,V)=(i,d-i).
$$
The target for $\mathbb E(U^2+V^2)$ is $d^2/(2d-1)$. The upper choice reaches at least $d^2/2$ for $d\ge2$, and one for $d=1$. The lower choice reaches one for odd $d$ and at most two for even $d$. For even $d\ge4$ this is sufficient. At $d=2$ its expectation is $2\cdot4/6=4/3$, exactly the target. All probabilities can therefore be rational.

The sum of all second contrasts from plus to minus is $-\mathbb E(U^2+V^2)$. Each of the $d^2$ pairs has the same expectation. The within-plus ordered sum off the diagonal is $\mathbb E(U^2+V^2)-d$, and likewise for the minus rows. This gives $-1/(2d-1)$ on each distinct pair, including the case $d=1$ with no same-sign pair.

**Joining the blocks.** If $d=0$ use only four-row blocks and uniformly permute the labels. Otherwise choose between two schemes. One has $d$ opposite pairs, the second a balanced block of size $2d$. Fill the remaining $a-d$ positions with four-row blocks in either case. Uniformly permute the rows of each sign. The total cross-sign weight in the common negative correlation coordinates is respectively $d$ and $d^2/(2d-1)$. The desired $ad/(a+d-1)$ lies between them. Take the second scheme with probability $(2d-1)/(a+d-1)$ and the first with the remaining probability. The cross weight is then $ad/(a+d-1)$. Each row has incident weight one regardless of the scheme. Symmetry within both signs now gives the required values on all within-sign pairs as well.

This proves the matching lemma. For a violating array, flip just $b_i$ at a deleted vertex. The new signed sum is divisible by four, and the resulting feasible array preserves every pair away from that row. In fact it preserves **all** second-contrast entries, including those at the deleted row. This is stronger than realizing the proper restriction. It does not claim that changing any one scalar suffices.

### Hiding the violation from the uniform totals

Every proper subset is realizable. On the whole set let $j,l$ count the negative signs of $b,c$. The two squared totals of interest are
$$
  X=\mathbb E(\sum_i X_i)^2=\frac{4j(n-j)}{n-1},\qquad
  Y=\mathbb E\sum_{z=\pm1}(\sum_{i:X_i=z}Y_i)^2=\frac{4l(n-l)}{n-1},
$$
where these target values are calculated from (7). We now seek a possibly different law realizing just the two totals.

For nonconstant $b$, $X\ge4$. By using only even sizes on both parity groups one can obtain any expected $X$ between zero and $n^2$ for $4\mid n$, and between four and $n^2$ otherwise. Indeed interpolate the smallest and largest imbalances. In both cases $Y$ can now vary from zero to $(n^2+X)/2$ by mixing the balanced and constant second signs in each parity. This includes every target since $Y\le n^2/(n-1)$. For constant $b$, $n\equiv2\bmod4$ and $X=0$. Both parity groups have odd size $n/2$, so $Y$ ranges from two to $n^2/2$. This suffices whenever $c$ is nonconstant. Finally randomly permute the positions. All pairwise averages of the requested agreement data are realized.

Thus with the sole exception of the constant-constant direction, the violating array passes **every** uniform pair-price inequality on every subset. The example requires genuinely different coefficients on the rows, and both levels have to be read on the same word. For $n=6$ the number of different directions is 512. For $n=10$ it is 131072. This mechanism leaves the unbounded-width examples of [MEMORY.md](MEMORY.md) and the single-coordinate questions of [SHARP.md](SHARP.md) separate.

## 8. Files and reproducible checks

For a six-row example take $b=(+,+,+,+,-,-)$ and $c=(+,+,+,+,+,+)$. Two rows of the same first-sign group request probabilities $2/5,1/10$ at the two levels. Rows from different groups request $3/5,1/5$. The constant on the left of the nonnegative version of (4) is seven. The two product sums on this table are $-3$ and $-6$ with the factor of two included. No joint assignment can pay the missing two units.

~~~sh
python3 -B proofs/signed_tree.py --first ++++-- --output array
python3 -B proofs/signed_tree.py --first ++++-- --output cut
python3 -B proofs/signed_tree.py --first ++++-- --omit 0
python3 -B proofs/signed_tree.py --first ++++-- --omit 5
python3 -B proofs/linear_prices.py examples/signed-six-price.json --depth 2
python3 -B proofs/signed_tests.py
~~~

The stored [table](examples/signed-six.json) and [price](examples/signed-six-price.json) are checked against the formulas. For each successful law the program outputs two groups of indices, a list of histograms on $0,1,2,3$ with rational probabilities, and the positions at which the second digit is to be flipped. Draw a histogram pair with its indicated probability. Permute each multiset uniformly amongst its own rows, independently. Apply the indicated flips, then drop the row indicated in the output. This is a direct sampling prescription with no implicit feasibility solver.

For the integer-price verifier [signed_tree.py](proofs/signed_tree.py) extracts the coefficients from the edges incident with row zero, reconstructs the entire signed inequality, compares the constant, and returns a tight tuple. The verifier checks its value. Nonmatching inputs are sent on to the other recognizers and ultimately to the general elimination algorithm. The use of five signed labels on a single level in a price file is the $Q=2$ case. A demonstrated two-layer separation is not an automatic extra deduction in a numerical comparison.

[The exact tests](logs/signed-trees.log) compare 1020 integer-weight instances with direct enumeration of first differences, 346 face tests with fraction-free rank, and 96 histogram families and 192 projected laws with direct recomputation of their moments. The six-row calculation compares every one of the 512 directions against all 512 proposed tables.
