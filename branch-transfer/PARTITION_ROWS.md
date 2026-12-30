# Compressing whole rows in a product of two alphabets

Take one occurrence of each cell of a flat $n$ by $q$ array. A partial sort is allowed to use the intersections and unions of [UNFINISHED_SORTS.md](UNFINISHED_SORTS.md), keeping the other axis fixed at each step. An intermediate table records a multiset of pairs of subsets $(X,Y)$. When the second alphabet is a trit, the worst cost factor and the worst number of spare tables have the following exact values.

| Number of rows | Worst cost factor | Worst reserve for $h$ repetitions |
|---|---:|---:|
| 1 or 2 | 1 | 0 |
| 3 | $4/3$ | $\lceil h/3\rceil$ |
| $n\ge4$ | $4/3$ | $\lfloor h/3\rfloor+1$ |

The maxima are unchanged if we allow **all balanced integer inputs of one copy**. Repetitions mean $h$ identical copies of one intermediate table. Independently sorting an array where each initial cell has multiplicity $h$ allows more possibilities. We give a different estimate for that problem in Section 5.

## 1. A common chain from paths and from an arbitrary balanced state

First let the row alphabet be the leaves of a rooted prefix tree and the other alphabet a single flat digit of any size $q\ge2$. The following construction also works with multiplicities.

**Path lemma.** Suppose a multiset of ideals has the same size and the same marker counts as a list of full paths with arbitrary nonnegative integer weights. It can be obtained from that list by unions and intersections.

Label the desired ideals by slots. The root belongs to every slot. Proceed upwards. At a leaf the slots containing it are already prescribed in number. At a vertex $v$, for each child $u$ we have already formed the projections of the slots containing $u$ onto that child subtree, with the common path down through $v$ included. These projections use exactly the original paths below $u$.

If a given slot contains several children of $v$, unite those projections one at a time. Each intersection leaves a copy of the path through $v$. The resulting union is the correct projection for this slot. The other slots containing $v$ but no child require just that path through $v$. The total number of slots containing $v$ is the sum of the child counts because the prescribed counts come from paths. Thus the extra intersections fill exactly these other slots. At the root the path through the vertex is the empty ideal. This proves the lemma.

Call a table $T$ balanced at multiplicity $k$ if its total, its individual marker counts and its cross counts (one row marker and one color) agree with $kS$. Put $T^*$ equal to $T$ with the first ideals at $Y=\varnothing$ sorted into a chain. Then
$$
                          kS\longrightarrow T^*
                  \qquad\text{and}\qquad T\longrightarrow T^*.     \tag{1}
$$
For a fixed color $j$, take every first ideal in $T$ whose color set contains $j$. Balance says this list has the size and marker counts of $k$ full lists of paths. Apply the lemma at the singleton $\{j\}$ and do this separately for each color. For every requested $(X,Y)$ with $Y\ne\varnothing$, unite the corresponding singleton colors at that $X$. We get the desired letter and $|Y|-1$ empty color sets. The remaining letters now all have empty color sets. Since all counts were preserved, their first ideals have exactly the required marker counts. Sorting them to a chain gives (1).

In particular every terminal balanced table for such a product is reachable. Every upper bound on completion cost or on the needed reserve for all reachable tables at multiplicity one transfers to all balanced integer inputs at multiplicity one. This applies to the true mod-four computation with both parent markers.

## 2. A compression to at most the Bell number of rows

Now take a flat first alphabet and multiplicity one. The total is $nq$, each row symbol occurs $q$ times, each color $n$ times and each row-color pair exactly once. Thus for each row symbol $x$, the **nonempty** sets $Y$ with $x\in X$ partition the colors. A partition $\pi_x$ with $b_x$ blocks has $q-b_x$ further occurrences at the empty color set.

Group all row symbols having the same partition. There are $d\le B_q$ nonempty groups, where $B_q$ is the Bell number of the $q$-element set. Treat those groups as the letters of a smaller row alphabet. The lifting map puts
$$
                    U\longmapsto\bigcup_{i\in U}G_i
$$
on the first coordinate, with $G_1,\ldots,G_d$ the groups. It preserves intersections and unions because the groups are disjoint.

Define the canonical sort of a table by sorting $X$ at every fixed $Y$, then sorting the colors at $X=\varnothing$. For a nonempty color set $Y$ the first step leaves at most one nonempty $X$. It is the union of the groups using $Y$ as a block. This follows because a row cannot occur twice at this $Y$. At $Y=\varnothing$ the nonempty sets left are exactly the nonempty level sets of $q-b_x$. At this point all letters with nonempty first coordinate are prescribed. For the remaining letters the total and color counts prescribe a unique chain. This proves that the final table $T^\circ$ depends just on the partition of each row.

In the smaller product make the indicated partition at each of its $d$ rows by merging the singleton colors within each block. Apply the same canonical sort and denote its result by $U$. Let $E$ consist of one $(\varnothing,[q])$ and $q-1$ copies of $(\varnothing,\varnothing)$. We have
$$
\begin{aligned}
 T&\longrightarrow T^\circ=\operatorname{lift}(U)+(n-d)E,\\
 S_n&\longrightarrow\operatorname{lift}(S_d)+(n-d)E,\\
 C_n&=\operatorname{lift}(C_d)+(n-d)E .                             \tag{2}
\end{aligned}
$$
For the first line all letters with nonempty first coordinate have just been described. For the remaining chain the required total has increased by $q(n-d)$ and every color count by $n-d$ relative to the small product. The endpoint fillers give exactly this chain. The second line follows by uniting the members of each group at each singleton color and sorting the empty first coordinates. The last line follows from the flat form of $C_n$.

Consequently any schedule for $hU+rS_d$ lifts to one for $hT+rS_n$, by (2). For the analogous price statement use $F$ restricted along the lifting map and the inequality on $U$. Explicitly, for a price $a\ge1$,
$$
\begin{aligned}
 F(T)+(a-1)F(S_n)
  &\le F(\operatorname{lift}(U))+(a-1)F(\operatorname{lift}(S_d))
                                   +a(n-d)F(E)\\
  &\le aF(C_n).
\end{aligned}
$$
For fixed $q$ it therefore suffices to work on a finite list of products and inputs, however large $n$ is. One need only consider subsets of the list of set partitions of $q$ colors. This is a reduction of a family of combinatorial problems, without a polynomial size assertion in $q$.

## 3. The trit and its five row types

Encode a color subset by its bit mask, with singleton masks $1,2,4$. In order the five types are
$$
              (3,4),\quad (2,5),\quad (1,6),\quad(1,2,4),\quad(7).
$$
For $d\le4$ the [terminal calculation](UNFINISHED_SORTS.md) supplies the required upper bounds. For $d=5$ there is only one new input up to row order. Its canonical table is the following list of mask pairs, where the row singleton masks in the prescribed order are $1,2,4,8,16$.
$$
\begin{array}{lllll}
 (1,3)&(2,5)&(4,6)&(9,4)&(10,2)\\
 (12,1)&(16,7)&(23,0)&(16,0)&(0,7)\\
 (0,0)&(0,0)&(0,0)&(0,0)&(0,0)
\end{array}
$$
In particular row 16, which uses all colors together, occurs on **both** empty-color levels. The [five-type certificate](proofs/five_parts.json) has 149 instructions. It checks the following four transitions.
$$
             3U+2S_5\longrightarrow4C_5+S_5,\qquad
             jU+S_5\longrightarrow(j+1)C_5\quad(0\le j\le2).
$$
The first one preserves a raw copy for the next batch and proves the price $4/3$ by cancellation. The three remaining ones finish the sort. Equations (1) and (2) prove the asserted upper bounds.

## 4. A strict lower example in every larger tree

There is a way to carry the four-row obstruction to **every** first tree with at least four leaves, including all higher binary powers. On a single slice of a fixed color projection one must keep track of the unused letters. Simply exhibiting four troublesome leaves does not by itself prove strictness when additional letters are available.

Select four leaves. Forget all first markers except their four terminal indicators. This projection preserves moves, with the possibility of a trivial move. The projected initial table is the raw four-row product plus $n-4$ copies of the singleton color list at the empty first coordinate. The projected target is the complete four-row product plus $(n-4)E$. This holds regardless of branching since each terminal marker occurs just once in the chain and all four terminal markers appear together.

In the selected four rows make the first four partitions of Section 3. At each singleton color unite its two selected first ideals when there are two. At empty color unite the first three ideals to give first-coordinate mask 7. Ignoring the order of the letters with empty first coordinate, the projection on the selected leaves is now
$$
     (1,3),(2,5),(4,6),(9,4),(10,2),(12,1),(7,0).
$$
The other projected letters all have empty first coordinate. The steps uniting ideals are legal because the relevant sets of selected leaves are disjoint and nonempty. Only their projections have been specified. Ancestor intersections may be nonempty in the actual tree.

This is the nonempty part of orbit 3 in the flat four-row calculation. The matching price potential and both additional obstruction potentials there vanish on **all** $(\varnothing,Y)$. They can be pulled back along the projection. The verifier reruns the support restrictions with every letter of this form made freely available in both directions from the start. It still gets the successive counts $324,258,218,131$ and the contradiction $-2$. The potentials still give a price lower bound $4/3$. Thus on every such first tree there is a reachable table requiring at least $\lfloor h/3\rfloor+1$ spare copies. For a flat first alphabet with $n\ge4$, and also for the binary tree of depth two, this matches the upper bound. For the three-row flat product the smaller obstruction in Section 2 of the first note supplies the remaining lower example.

## 5. A general reserve bound on trees and digits

Suppose $T$ is any balanced integer table at multiplicity $k$ on a first tree and a single $q$-color digit. We give a direct bound even when $T$ is not a repetition of a one-copy table.

Give each leaf a null child. For an edge $e=(v,u)$, including these new edges, let $d_e$ count the leaves below $v$ and outside $u$, so an edge to a null child has $d_e=1$. Regard the root as present and a null child as absent. Write $b_{eY}$ for the number of letters having first ideal containing $v$ but omitting $u$, with color set $Y$. Balance yields
$$
                      \sum_{Y\ni j} b_{eY}=k d_e .
$$
Then any nonnegative integer $r$ satisfying
$$
                r d_e\ge\sum_{Y\not\ni j,\ |Y|\ge2}b_{eY}
                     \quad\text{for every edge and color}          \tag{3}
$$
suffices to finish $T+rS$. In particular $r=\lceil k(q-1)/2\rceil$ suffices, by adding the incidence counts of the other $q-1$ colors. For $q=2$ the right side of (3) vanishes.

To prove this, at every existing nonsingleton $Y$ request its missing singleton colors at the same first ideal. For any given color the requests are supplied by the $r$ fresh path lists. The remaining marker counts after subtracting the requested lists are nonincreasing along the tree and nonnegative by (3), including at the root and the leaves. A chain realizes these remaining counts. The path lemma makes the requests together with that chain using just the reserve at the given color.

Merge each nonsingleton with its requested singletons. This gives a full color set and empty color sets. At this point the first-ideal lists attached to the remaining singleton colors all have identical marker counts and sizes by balance, since full sets contribute equally to every color. Sort each list into the same chain, then unite the colors at each common ideal. Sorting first ideals once more at full and empty colors finishes the proof.

For the price inequality on any balanced one-copy table repeat it $k$ times and let $k$ tend to infinity. The bound of Section 5 gives price at most $(q+1)/2$, and (3) may improve it for given data. This proof of a finite bound also gives actual instructions. We make no sharpness claim for this general estimate.

## 6. A compiler for another input

~~~sh
python3 -B proofs/partition_rows.py
python3 -B proofs/partition_rows.py examples/flat-trit.json --copies 18 --write steps.json
~~~

The [compiler](proofs/partition_rows.py) checks all incidences in the given [mask table](examples/flat-trit.json), determines its partition groups and produces a sufficient reserve with an explicit schedule. Each instruction contains two bit-mask pairs and an integer number of times to merge them. In a repeated block the inventories just before any instruction are affine in the repetition index. Testing the first and last iteration suffices even for very large copy counts. The verifier checks the final counts separately. A schedule for a particular nonterminal input may use more reserve than its individual minimum.

The [tests](logs/partition-rows.log) include all 31 nonempty subsets of the five partitions, four rejections, 321 complete schedule replays, a 1,200-row example and the projection test with unrestricted empty first coordinates. No additional libraries or optimization software are needed.
