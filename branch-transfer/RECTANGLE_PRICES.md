# Exact weighted prices for products of disjoint rectangles

A cell is a tuple of observed digits. At each cell a weight is available on the loss made in rearranging another coordinate. How much loss can still be charged after removing all the observed digits?

We give a closed formula on a family of arrays in **any number of coordinates**. Each block of cells can have many different positive prices. The formula separates what can be earned inside one block from the contributions that require several blocks. For this family, taking the best fixed order, even with a split of one budget between orders, can lose a factor exactly equal to the number of axes. The proof also gives an inequality for passing from modulus four to modulus eight or to any higher power.

The statement concerns the abstract comparison of [WEIGHTED_TWELVE.md](WEIGHTED_TWELVE.md) and [PREFIX_CLOSURE.md](PREFIX_CLOSURE.md). These identities do not enter a numerical bound on the least modulus without a separate choice and verification of the available prices.

## 1. A six by six example

Put one unit on the eight displayed cells and zero elsewhere. The budget is one.
$$
 W=\begin{pmatrix}
 1&1&0&0&0&0\\
 0&0&1&1&0&0\\
 0&0&0&0&1&0\\
 0&0&0&0&1&0\\
 0&0&0&0&0&1\\
 0&0&0&0&0&1
 \end{pmatrix}.
$$
With the first digit rearranged first, only the two rightmost columns give anything after the first step. Each yields one, and the next step removes one of them. The opposite order gives one as well. A budget share $b$ permits at most $b$ from either order on any subarray, so a split cannot help.

The joint price is **two**. Merge the first two pairs along their rows. This produces one empty column at each of those two rows. Merge these two outputs to get one empty pair. The bottom four cells give another empty pair with the roles reversed. We prove below that all remaining copies can be sorted to the required product. We also give a matching upper bound. Extra zero rows and columns have no effect on this example, so widths 7 and 11 work.

## 2. Which arrays are covered?

Take $k\ge2$ axes with finite alphabets $X_1,\ldots,X_k$, each of size at least two. Each observation currently uses one digit. An ideal on an axis is an arbitrary subset of its alphabet. A cell $\mathbf x$ denotes a tuple of singleton sets. Write $O$ for the tuple of empty sets.

Let $N\ge R$ be functions on the product of ideal lattices, both supermodular in each axis separately. Set $D=N-R$. On one axis with $n$ symbols the complete list contains $n-1$ empty sets and one full set. Write $L(N)$ for the sum of $N$ on the product of these lists minus its sum on the original cells. For $a\ge0$ and $h_{\mathbf x}\ge0$ let $C$ be the best universal coefficient in
$$
       aL(N)+\sum_{\mathbf x}h_{\mathbf x}D(\mathbf x)\ge C D(O).      \tag{1}
$$
We use total units. For an average divide $C$ by the product of the alphabet sizes.

Put $w_{\mathbf x}=\min(a,h_{\mathbf x})$. Take blocks $B_\nu=\prod_i B_{\nu i}$ such that for each $i$ the sets $B_{\nu i}$ are disjoint as $\nu$ varies. All positive clipped weights must be in the blocks. In each block choose a point $p^\nu$ such that the weights on the block can be expressed as a nonnegative sum of indicators of rectangles **all containing that point**. We allow zero weights.

Here are three ways to meet that condition.

* Every constant block qualifies.
* If $w(\mathbf x)=\min_i f_i(x_i)$ with nonnegative $f_i$, choose a maximizing symbol on each axis. Each positive superlevel set is a rectangle containing the chosen point.
* For $w(\mathbf x)=\prod_i f_i(x_i)$ with nonnegative factors choose the same points, expand each factor into its nested superlevel sets and multiply. Different products or minima can be added if they share the chosen point.

The representation is required only for the clipped weights. A single block with a specified representation can already encode an array with many levels. With one block the price is achieved by a fixed order. The phenomenon of Section 1 needs more than one block.

## 3. The formula

For block $\nu$ let $b_{\nu0}$ be the sum of weights on cells differing from $p^\nu$ in **every** coordinate. For $j=1,\ldots,k$, let $b_{\nu j}$ be the sum on the cells agreeing with $p^\nu$ in coordinate $j$ alone. Put
$$
           B_0=\sum_\nu b_{\nu0},\qquad
           T_j=\sum_\nu b_{\nu j}-\max_\nu b_{\nu j}.
$$
Use zero for an empty maximum. Then
$$
        \boxed{\displaystyle C=B_0+\sum_{j=1}^k T_j.}               \tag{2}
$$
The sequential rule on $w$ with axis $j$ processed last gives exactly $B_0+T_j$, in any order of the other axes. These assertions also hold when some raw weights exceed $a$.

For a constant block of side lengths $n_{\nu i}$ and clipped value $w_\nu$ these quantities are
$$
 b_{\nu0}=w_\nu\prod_i(n_{\nu i}-1),\qquad
 b_{\nu j}=w_\nu\prod_{i\ne j}(n_{\nu i}-1).
$$
In particular, on cells with at least two simultaneous matches, the weights need not enter (2) explicitly. They still matter to the hypothesis on the rectangles.

## 4. Sorting all the contributions with the same budget

Use intersection and union in a single coordinate at which all other coordinates agree. Such a merge can only increase either of the sums in (1) with function $R$ or $N$. First take integer multiplicities by clearing denominators. At the end one may use approximation by rational rectangle coefficients, taking the rational budget at least as large as the largest resulting clipped weight and letting it tend to $a$. It suffices in the lower bound to use $w$ in place of $h$.

At a fixed block, list its rectangles with their multiplicities. The total multiplicity is exactly the weight at $p^\nu$, since they all contain this point. In particular it is at most $a$. Regard these as separate copies of the block, with just the indicated rectangle marked in each. All other cells in that copy are reserved.

Start with the marked cells at $R$. In a marked rectangle $\prod_i I_i$ sort each axis. This produces the product of the lists consisting of $I_i$ once and $\varnothing$ repeated $|I_i|-1$ times. Call the number of nonempty coordinates of a tuple its support size. The number of empty tuples is $\prod_i(|I_i|-1)$. The tuples supported only on coordinate $j$ are $I_j$ in that coordinate and empty elsewhere, with multiplicity $\prod_{i\ne j}(|I_i|-1)$. Summed over the rectangles in a block these counts are $b_{\nu0}$ and $b_{\nu j}$. This follows by counting the cells with zero or one match with the common point.

Now for each $j$ **combine** all the tuples supported only on $j$, over all blocks, and sort their nonempty entries by inclusion. Their number of remaining nonempty copies is the greatest occurrence count of a symbol. Within block $\nu$ the count of $p^\nu_j$ is $b_{\nu j}$, and no symbol in its part of the alphabet can have more. Because the parts are disjoint, the number of newly empty tuples is exactly $T_j$. All the lists used for different $j$ are disjoint. There are now at least $C$ empty tuples. Change $R$ to $N$, earning at least $C D(O)$.

### Why the second pass still works

Restore the reserved cells at $N$ and consider first a procedure that would work **without** the final combining of one-coordinate tuples.

Partition each axis by the block parts and the individual unused symbols. Their products tile the full grid. In one copy of a diagonal tile with a marked rectangle, split each side into the rectangle side and its complement, omitting empty parts. Sort the products of all the other pieces just as the marked piece was sorted. The resulting lists form a product of side lists. Sort each side list again to get the complete distribution of the tile. In an unmarked tile start directly with the ordinary product sorting. Every tile has $a$ copies. Their products can be aligned and combined along the axes to give the full complete distribution.

To implement the procedure **after** the extra combining, keep its instructions only for pairs of support size at least two. A nontrivial merge requires two incomparable sets. They are both nonempty, so the input tuples have exactly the same support. The output support stays the same or loses the changing coordinate. No step involving an input of support size zero or one can create a larger support. It follows inductively that the retained instructions can be carried out with exactly their original inputs. They give the correct final counts on all supports of size at least two.

The remaining symbol counts on each single coordinate are now the prescribed ones, because every step in both passes preserved total symbol occurrences. Sort each of these one-coordinate lists. Its symbol counts are all equal to the required multiplicity of the full alphabet there. Its other entries become empty. The total number of tuples fixes the last empty count. This proves (1) with (2).

For the sequential claim, until the last coordinate, at least one unchanged symbol identifies a unique block. On a fibre every rectangle contributing to that fibre contains the peak symbol in the coordinate being removed. Taking the sum minus the maximum is therefore exactly summing over all other symbols. The remaining rectangles still share the projected peak. In the last coordinate the largest symbol count is $\max_\nu b_{\nu j}$. The result is $B_0+T_j$.


## 5. A matching witness, including saturation

The cases $a=0$ and empty support use $R=-1,\ N=0$ for the latter if all raw weights vanish. For $a=0$ one may use $R=-1$ and $N=-Q$, where $Q$ tests whether a tuple of ideals contains any full cell, with its value at the complete tuple decreased to zero. The indicator is separately submodular, and subtracting an indicator of the complete tuple preserves this property. Thus $D(O)=1$ and all leaf losses vanish.

Otherwise, choose for each $j$ a block $g(j)$ attaining the maximum in $T_j$. Write $J_\nu=\{j:g(j)=\nu\}$. For a tuple $X$ of subsets let $e_{\nu i}=\mathbf1_{p^\nu_i\in X_i}$. Define
$$
 H_\nu(X)=\prod_i(1-e_{\nu i})+
          \sum_{j\notin J_\nu}e_{\nu j}\prod_{i\ne j}(1-e_{\nu i}).
$$
This zero-one function is separately modular. It allows no selected peak symbol, or just one whose axis did not select this block as a maximizer. Let
$$
 H=1+\sum_\nu(H_\nu-1)+
       2b\sum_{\substack{i<j\\\nu\ne\mu}}
                |X_i\cap B_{\nu i}|\,|X_j\cap B_{\mu j}|,
$$
where $b$ is the number of blocks. This is separately modular. If the last sum is positive then $H\ge b$. If there are entries from the blocks on at least two axes but the last sum is zero, all entries from the blocks are from a single block. Then $H$ is the corresponding $H_\nu$. With entries on just one axis $i$ we have $H=1-e_{g(i),i}$. On the empty tuple $H=1$.

Within each block let $M_\nu$ consist of the cells with $h_{\mathbf x}>a$ and $H_\nu(\mathbf x)=1$. Put
$$
             Q=\sum_\nu H_\nu(X)
                   \mathbf1_{\prod_i X_i\ \text{meets}\ M_\nu}.
$$
For fixed other axes the first factor of a term is zero, one or $1-e_{\nu i}$. The second is the test that the subset meets a fixed collection of symbols. Multiplication by $1-e_{\nu i}$ preserves submodularity. Adding a different symbol can give a positive increment only before any match or the excluded symbol, and adding the excluded symbol can only make its nonpositive increment smaller when the set grows. Thus $Q$ is separately submodular. The preceding cases for $H$ give $0\le Q\le H$. At any complete tuple with an empty coordinate the indicator vanishes. At the tuple of all full sets every $H_\nu$ vanishes since $k\ge2$.

Take $R=-H$ and $N=-Q$. On a saturated cell the path term vanishes and $aL(N)$ accounts for its clipped payment. On other cells only the path term contributes. At $O$ the difference is one. This gives precisely the right side of (2).

## 6. A sharp factor for every dimension

If $M_a$ is the best sum of sequential tests on subarrays with total budget $a$ and total weight at most $w$, then
$$
        \max_j (B_0+T_j)\le M_a\le C\le k\max_j(B_0+T_j).
$$
To attain the factor $k$ use $2k$ blocks of weight one with disjoint parts on every axis. For each $j$ take two blocks of side one along $j$ and side two along every other axis. This fits on alphabets of size $4k-2$ or larger. Each contributes just one to $b_{\nu j}$ and zero to every other count. Thus $B_0=0$, every $T_j=1$, and $C=k$. On any subarray with budget $s$ the sequential rule gives at most $s$, by entrywise monotonicity and homogeneity on the original support with unit prices. Therefore $M_1=1$ and the common budget loses exactly the same factor. Section 1 is the two-dimensional example.

If the budget constraint on the sum of sequential tests is dropped, these $k$ units can be recovered by using one order on each pair of blocks with its own last coordinate. We make no general equality claim about that relaxation for arbitrary blocks.

## 7. How to pass from shorter words to longer words

This step works for **arbitrary** nonnegative weights, even if the shortened array does not have the block structure above. Use the product of prefix trees of [PREFIX_CLOSURE.md](PREFIX_CLOSURE.md). Shorten one axis at a positive depth. Suppose every shortened leaf has $s$ full extensions. For each shortened leaf $i$ choose an extension $E_i$, with a joint distribution $\pi$ on the choices under which each $E_i$ is uniform on its own $s$ extensions. No independence between choices for different leaves is needed. Let $h^E$ denote the array restricted to the chosen representatives on this axis, and $\bar h$ the array of averages over its extensions. Subscripts $f,p$ refer to the full and shorter problems. Then
$$
             s\,\mathbb E_\pi C_p(h^E,a)
                    \ \le\ C_f(h,a)\ \le\ s\, C_p(\bar h,a).         \tag{3}
$$

To prove the first inequality, embed the shorter ideal lattice into the larger one by appending the chosen path at each terminal marker present. This map preserves unions and intersections. Apply the shorter inequality to the induced functions for each choice and multiply the mean by $s$. The real-path terms are correct by uniformity. All complete ideals strictly below the cutoff depth are unchanged, with their correct scaled multiplicities. At the top shorter level take the union of all chosen paths. Sorting this list of unions by intersections and unions at each fixed complete tuple of the other coordinates gives the full complete levels from the cutoff depth onwards, by the same marker counts. For a rational distribution clear denominators, then use continuity or approximation in the rational polytope of uniform marginals.

For the other inequality, define the functions on the full ideals by restricting each ideal to the shorter depths and using any admissible shorter functions. All multiplicities in the loss scale by $s$. The path term scales by $s$ with the average weights. Taking the infimum proves the result.

In particular, constant repetition on suffixes multiplies the exact answer by $s$. Apply (3) one axis at a time. For several shortened axes the choice of the next distribution can depend on the previous choices. This follows by applying the bound successively to each already restricted array. Correlating representative choices on all axes with only one-dimensional marginals would not justify the same conclusion.

### Modulus eight from modulus four

For an $8\times3$ array, each of the four residues $i\bmod4$ has two extensions $i,i+4$. With a bit string $\sigma\in\{0,1\}^4$ take rows $i+4\sigma_i$ and also form the complementary choice. The sum of the two sharp prices from [WEIGHTED_TWELVE.md](WEIGHTED_TWELVE.md) is a valid lower bound at depth three. One can take the best of all eight complementary pairs or maximize over all sixteen probabilities under the four marginal constraints. The upper estimate is twice the sharp price on the four row averages.

The six-cell support in [examples/prefix-six.json](examples/prefix-six.json) gives a reason to keep the longer tree as well. In each restriction to four rows, the two odd rows have at most one positive entry each. If their columns agree the odd branch has just one color. If they differ, at most one color is shared by both parities and each odd row has zero price after deleting one color. The depth-two answer is zero in both cases, whereas the full answer is one by [PATH_PRICES.md](PATH_PRICES.md). The lower inequality in (3) can thus be strict.


## 8. Local verification

[The evaluator](proofs/rectangle_prices.py) accepts a list of blocks with their peaks and weighted rectangles. It computes (2) using only side lengths and coefficients. On its built-in small inputs it also expands all the cells. It replays the first pass, keeps the second-pass instructions with at least two nonempty coordinates, and checks the exact final multiplicities. A separate enumeration tests the upper witness on ideal tuples with selected saturation masks. See the [log](logs/rectangle-prices.log) and [example](examples/rectangles.json).

~~~sh
python3 -B proofs/rectangle_prices.py --input examples/rectangles.json
python3 -B proofs/rectangle_prices.py
~~~
