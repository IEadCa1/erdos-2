# When a partial sort cannot be finished

A common step in a mod-four argument is to merge two copies of a list when all but one coordinate already agree. The sum of the two costs increases. It is tempting to pay for any collection of such moves from the cost of sorting the full list. In two or more coordinates a partial sort can already be **more expensive than the final list**.

We classify the products on which completion is automatic. We then compute, for the mod-four by mod-three product, the exact amount one has to add to rescue an arbitrary partial sort. There are two answers. The price inequality is closed, while the best schedule of actual moves can have a strict endpoint. The distinction persists for arbitrarily large multiples of the example. A [second note](PARTITION_ROWS.md) gives an infinite family of exact answers and a construction for products of arbitrary trees with a single digit.

## 1. The two quantities

On each axis take a finite rooted tree, regular within a level, all branches ending at the same depth. Each internal vertex has at least two children. Axes with no digits can be suppressed. The nonroot vertices are markers. An ideal is a set of markers closed under taking nonroot ancestors. One letter consists of one ideal on each axis. A table is a multiset of letters.

* The initial table $S$ has each tuple of leaf paths once.
* For each axis sort its list of paths into a chain of ideals with the same marker counts. An explicit construction takes all the markers of count at least $i$, for $i$ from one through the number of leaves. The resulting ideals are complete levels. Write $C$ for the product of these chains, retaining multiplicity.
* A move chooses two letters agreeing on every axis except one. On the varying axis replace the two ideals by their intersection and their union. Omit trivial moves on comparable ideals. The sum over all letters and axes of the squares of the ideal sizes increases strictly. No infinite sequence is possible. A terminal table has no move left.

A cost $F$ is separately supermodular if every such move weakly increases the sum of the costs. Write $F(T)$ for the sum on a table. One can always sort $S$ to $C$, axis by axis with the same schedule on parallel slices. Put $L(F)=F(C)-F(S)\ge0$.

For $T$ reached from one $S$, define the following two quantities.
$$
 \begin{aligned}
 \lambda(T)&=\min\{a\ge1: F(T)-F(S)\le a L(F)
                       \text{ for every separately supermodular }F\},\\
 R_T(h)&=\min\{r\in\mathbb Z_{\ge0}: hT+rS\longrightarrow (h+r)C\},
                    \qquad h=1,2,\ldots
 \end{aligned}                                                    \tag{1}
$$
Use infinity if a defining set is empty. The arrow denotes a finite sequence of legal moves. The $h$ copies here are identical copies of the same intermediate table. The reserve $r$ is measured in whole copies of the original table. Any successful schedule proves $R_T(h)\ge h(\lambda(T)-1)$ when applied to an optimal lower example, or directly by the definition of $\lambda$.

In the terminology of [the weighted twelve-cell inequality](WEIGHTED_TWELVE.md), suppose an initial part of the first pass uses a sublist of $S$, leaving all other cells untouched. Marking the resulting list as $T$ includes those untouched cells. In (1) use the **nested** function $N$. If this pass creates a payment of $cD(O)$ and costs $w\cdot D$ at the observed cells, the safe estimate is
$$
                        cD(O)\le w\cdot D+\lambda(T)L(N).           \tag{2}
$$
Indeed use supermodularity of the real function $R$ on the selected part, change to $N$ at the end of the pass, and add the unchanged $N$ cells. The unpaid increment is at most $N(T)-N(S)$. The explicit two-pass proofs of the twelve-cell theorem already finish their prescribed sorts and need no loss in (2). Equation (2) is useful when trying alternative first passes.

All statements about optimal prices refer to arbitrary separately supermodular costs. As in Section 2 of the twelve-cell note, these differences can be obtained from increasing costs with increasing differences by extending via the largest contained ideal, then adding sufficiently large multiples of single indicators and compatible products. The added terms have the same sums on $S,T,C$. A specific sieve may allow only a smaller family of costs.

## 2. Which products always finish?

**Theorem.** Every partial sort from $S$ can be finished if and only if either there is at most one nontrivial axis or there are exactly two and one has just two leaves.

Call a table **balanced** at multiplicity $h$ if the sum of each product of marker indicators, using at most one marker per axis, equals its sum on $hS$. Include the empty product, which fixes total mass. Moves preserve all these sums.

For one axis, keep sorting until all ideals form a chain. Marker frequencies determine a chain uniquely. The same proof works for any balanced list at multiplicity $h$.

Now take a binary digit on one axis. Group the other ideals by their binary component $\varnothing,\{1\},\{2\},\{1,2\}$. The two singleton groups have the same sizes and marker counts. Indeed, adding the fourth group to either gives the corresponding fixed binary marginal, including each of its interactions with a marker on the other axis. Sort the other axis within each singleton group. The resulting chains agree. Merge the singletons in matching pairs to make empty and full binary sets. The counts in these last two groups are now prescribed, so sorting the other axis finishes the job. This proves more than required since every balanced input is handled.

### Two axes with at least three leaves

Choose three leaves on each axis, indexing them $1,2,3$. We may arrange that the middle leaf has a different first digit from either outer leaf. If there are just two first branches, take the two outer leaves from the same branch. For a mod-four axis one may take residues $0,1,2$ in that order.

On the nine cells merge the two A's, the two B's, the two C's and the two D's. Leave the centre alone.
$$
                \begin{array}{ccc}
                    A&A&B\\ D&\cdot&B\\ D&C&C
                \end{array}
$$
The following cost only looks at the **terminal** markers among the three selected leaves on each axis. Denote their sets by $X,Y$ and write $J=\{1,2,3\}$. Use
$$
\begin{aligned}
 f(\varnothing,Y)&=0, & f(J,Y)&=|Y|,\\
 f(\{i\},Y)&=\mathbf1_{J\setminus\{4-i\}\subseteq Y},&
 f(J\setminus\{i\},Y)&=\mathbf1_{i\in Y}+
                              \mathbf1_{J\setminus\{i\}\subseteq Y}.
\end{aligned}
$$
At fixed $X$ these are sums of containment indicators. At fixed $Y$ the singleton case tests $J\setminus\{i\}\subseteq X$ when $Y=\{i\}$. For $Y=J\setminus\{i\}$ use $\mathbf1_{4-i\in X}+\mathbf1_{J\setminus\{4-i\}\subseteq X}$. This proves separate supermodularity because projection onto the selected leaves preserves intersections and unions.

The initial cost is zero. Each merge creates one unit, giving four. In the final table only the two deepest complete levels can contribute, once in their respective chains. Their value is three. This proves impossibility. The test actually allows arbitrary distinct selected terminal leaves, as it ignores all ancestors. Using different first digits also makes the four intersections literally empty.

### Three or more axes

Choose two leaves on each of three axes. In the two-by-two-by-two block merge the three disjoint pairs
$$
                     (1,1,*),\qquad(2,*,1),\qquad(*,2,2).
$$
Use the smaller of two and the number of these pairs contained in $X\times Y\times Z$, where the sets record just the selected leaves. Any box other than the full box contains at most one pair. With two coordinates fixed and at least one of them a proper subset, at most one of the two singleton values in the third coordinate is positive. With both fixed coordinates full, both singleton values are one and the full value is two. This is separate supermodularity. The costs are zero initially, three after the merges and two at the target.

Extra axes do not affect either example. Repeat the moves on every slice of those axes and use a cost independent of them. This completes the classification.

## 3. A useful general fact about reserves

For any fixed reachable $T$ in a finite product, the infimum of $1+R_T(h)/h$ over $h$ is $\lambda(T)$. Moreover there is a constant $K_T$ such that
$$
          h(\lambda(T)-1)\le R_T(h)\le h(\lambda(T)-1)+K_T
                \qquad(h\ge1)                                      \tag{3}
$$
where the price is always finite in this setting.

To see this, index letters by $i$ and write each move as a vector $v$ with two $+1$ entries for its outputs and two $-1$ entries for its inputs. Treat tables as count vectors. The price inequality for $a$ holds precisely when $aC-(a-1)S-T$ is a nonnegative linear combination of the $v$. This follows by separation of the finite polyhedral cone. The defining dual tests are exactly the separately supermodular functions. At a finite optimum rational data give a rational solution. Multiply by a positive integer $b$ to obtain
$$
                 a' C-(a'-b)S-bT=\sum_v k_v v,
      \qquad a'=b\lambda(T),\quad k_v\in\mathbb Z_{\ge0}.
$$
A count identity alone need not be schedulable. To realize this one, reserve a fixed auxiliary table $M$ containing enough letters to supply **every** input in the right side at once. It can be chosen on a route $eS\to M\to eC$ for some fixed integer $e$. On one axis any chosen ideal occurs along a sort. For each maximal vertex in the ideal take its path, using the intersection of two paths from different children if it is internal. For distinct maximal vertices the needed leaves are disjoint. Unite the resulting paths to make the ideal. To obtain the empty ideal start with an intersection across first branches. Complete the sort by continuing to a chain. Use the product of such intermediate lists to get a specified letter, taking separate copies of $S$ for the input letters required by the count identity.

Finiteness can also be seen directly. Any one move between letters agreeing off one axis can occur along a successful sort of $2S$. In both copies put the other axes through identical intermediate sorts exhibiting the required fixed tuple. On the corresponding slice of each copy make one of the two varying ideals by the preceding construction. Perform the move between them. Finish sorting the varying ideals in the two slices together. The final chain has exactly twice the usual counts, so the rest of the product can finish. Thus the cost increment of a single move is at most $2L(F)$. Add this over a chosen finite route to $T$.

Starting with $M+bT+(a'-b)S$, execute the indicated moves in any order. Every input is available, and the result is $M+a'C$. Repeat for full batches. For $h$ not divisible by $b$, pad to the next multiple with fewer than $b$ new copies of $S$ and first bring them to $T$ by its known partial sort. Finally complete $M$. This proves (3), for example with $K_T=e+a'$. In particular this additive overhead does not justify taking the exact endpoint for any given multiplicity.


## 4. Finite products with exact endpoints

For a given multiplicity $h\ge1$ the following are maxima over all tables reached from **one** $S$. There is a table attaining both maxima in each row. In the table, a flat digit treats all its leaves as siblings.

| Product | $\max \lambda$ | $\max R_T(h)$ | Reachable tables | Terminal tables | Terminal orbits |
|---|---:|---:|---:|---:|---:|
| Two flat trits | $4/3$ | $\lceil h/3\rceil$ | 4,495 | 19 | 2 |
| Three flat binary digits | $3/2$ | $\lceil h/2\rceil$ | 736 | 9 | 2 |
| Binary tree of depth two and one trit | $4/3$ | $\lfloor h/3\rfloor+1$ | 1,193,414 | 439 | 21 |
| Flat four and one trit | $4/3$ | $\lfloor h/3\rfloor+1$ | 298,373 | 205 | 5 |

The third product keeps both parity and the terminal residues modulo four. The last product deletes the parity markers. The first two products are abstract tests on independent axes.

It suffices to classify the terminals. Continue any partial sort until a terminal is reached. This can only increase the cost and can be done first on every copy. Here is the full terminal classification for the third product. A strict endpoint means that equality between $r$ and $h(\lambda-1)$ is impossible for every positive $h$. In each case the displayed integer reserve suffices.

| $\lambda$ | Endpoint | Number of terminal tables | Minimum $r$ |
|---:|---|---:|---:|
| 1 | attained | 1 | 0 |
| 1 | strict | 96 | 1 |
| $7/6$ | attained | 6 | $\lceil h/6\rceil$ |
| $5/4$ | attained | 36 | $\lceil h/4\rceil$ |
| $4/3$ | attained | 276 | $\lceil h/3\rceil$ |
| $4/3$ | strict | 24 | $\lfloor h/3\rfloor+1$ |

Thus 96 terminal tables already respect the cost of the completed sort for every cost function. No move is possible there, but a single additional copy of $S$ suffices for any positive multiplicity.

For the flat four product the non-goal terminals consist of 180 attained and 24 strict tables, all of price $4/3$. For two trits or three binary digits all non-goal terminals have the worst price in the table, with equality allowed. The flat results will extend to arbitrarily many rows. The first, third and fourth rows also hold for balanced integer inputs with the same moments as **one** $S$, by the path construction in [PARTITION_ROWS.md](PARTITION_ROWS.md).

## 5. One strict endpoint in the mod-four product

Use a bit mask on each ideal. The first mask has bits 0 and 1 for even and odd, bits 2 through 5 for the four terminal classes in numerical order. Thus the four paths are $5,10,17,34$. The trit paths are $1,2,4$. The following representative is orbit 17, starting at index zero.
$$
 \begin{array}{rrrr}
 (0,0)&(0,0)&(0,3)&(1,0)\\
 (2,4)&(5,5)&(10,3)&(17,6)\\
 (31,0)&(39,2)&(42,4)&(51,1)
 \end{array}                                                       \tag{4}
$$
Call it $T$. Three copies and one original table cannot reach four complete tables. Even allowing arbitrarily many repetitions of this batch does not solve the obstruction.

Nevertheless, on a spare $S$ first merge $(5,1)$ with $(34,1)$ and $(17,2)$ with $(34,2)$. Call the resulting table $M$. There are 57 instructions proving
$$
                     M+3T+S\longrightarrow M+4C.                    \tag{5}
$$
An instruction can perform a move several times. Separate lists of 15, 26 and 39 instructions give
$$
                M+jT\longrightarrow(j+1)C,\qquad j=0,1,2.
$$
For $h=3k+j$ we use one initial spare table and $k$ more copies of $S$. The earlier two steps and (5) show why the spare can be reused throughout. For the price inequality the summand $F(M)$ cancels from (5), proving $\lambda(T)\le4/3$ with no extra cost. A matching integer-valued cost gives equality.

## 6. How to verify impossibility at equality

Suppose $a/b=\lambda(T)$ in lowest terms. Start with the proposed batch $bT+(a-b)S$ and the goal $aC$. The following tests also apply to all positive multiples of the batch.

1. Assign an integer potential to each letter. Check every allowed move has nonnegative increment. If the target sum is smaller than the source sum, completion is impossible. If equal, keep only zero-increment moves.
2. Starting with the set of letters in the source, repeatedly adjoin both outputs of each retained move whose two inputs are present. Ignore counts. This overestimates every letter that could appear. Do the reverse process from the target with inputs and outputs interchanged.
3. Discard any move whose inputs are outside the forward possibilities or whose outputs are outside the reverse possibilities. It suffices for one required letter to be unavailable. Return to the first step. Later potentials need only be nondecreasing on moves still under consideration.

For (4) the lower example used to prove $\lambda(T)\ge4/3$ leaves 763 tight moves out of 1,257, of which 658 survive the two tests of availability. The next potential leaves 574 tight moves, of which 298 survive. The third has nonnegative increments on these 298 but total change **$-10$**. Scaling the batch by any positive integer scales this contradiction. For the strict flat product the corresponding counts are $584,324,258,218,131$ and the change is $-2$. For the strict price-one tables there are no available initial moves at all.

## 7. Exact check and plan format

~~~sh
python3 -B proofs/unfinished_sorts.py
python3 -B proofs/unfinished_sorts.py --case mod12 --orbit 17 --copies 15 --write plan.json
~~~

The [verifier](proofs/unfinished_sorts.py) and [integer certificates](proofs/unfinished_sorts.json) require only Python 3.10 or later. The [recorded run](logs/unfinished-sorts.log) checks 2,461 instruction lines in addition to the enumeration. The second command computes a plan to sort fifteen copies of (4) with six original tables. In its output, letters are numbered by their index in the array of mask tuples. Each schedule entry gives a repetition count and a list of triples. A triple $[i,j,k]$ takes $k$ copies of each of letters $i,j$ and performs their unique nontrivial merge $k$ times.

For completeness the verifier makes every ideal and every proper move using masks. It sorts the indices in each table into a byte string. It searches from $S$ and expands one representative of each orbit, inserting all images in the visited set. The symmetries are arbitrary permutations of siblings on each axis and permutations of identical axes. The verifier checks that the listed permutations respect every move and fix the initial and final tables as multisets. The loop explores all choices of pairs in every representative. Induction on a path then proves exhaustive coverage. A representative without a possible move is terminal. Terminal orbits are ordered by the least string of each orbit.

For each representative the verifier checks the lower example on every move, the positive denominator $L(F)$ and exact price ratio. For an attained endpoint with $a=b+1$, the loop takes $bT+S$ to $aC$ and the remainder plans take $jT+S$ to $(j+1)C$ for $1\le j<b$. For strict endpoints an initial list prepares $M$ from $S$, the loop carries $M$ through unchanged, and the final lists handle all $0\le j<b$. At a strict endpoint of price one the loop takes $M+T$ to $M+C$. Each move checks its inventory before execution. The strict cases also check every restriction in Section 6. No real optimization output or tolerance enters this argument.

These local results delineate the allowed use of mod-four rearrangement costs. They give no general numerical bound on a least modulus by themselves.
