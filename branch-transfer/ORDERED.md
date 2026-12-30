# When one set of low digits attains every ordered upper bound

This is a local result about a relaxation used in the binary and joint residue comparisons. The inputs are the **marginal distributions of the individual words**. We ask when a single joint law can attain the largest permitted overlap at every specified prefix, for every pair. The answer for binary trees is a test of three rows at a time, even for arbitrarily many digits. With four alternatives at one node the exact witness size becomes four.

This question differs from prescribing arbitrary pairwise agreement probabilities. The obstructions in [MEMORY.md](MEMORY.md) and [SHARP.md](SHARP.md) still apply to the latter problem.

## 1. A three-row distinction at modulus four

Use residues in the order $0,1,2,3$. The following are counts in a two-point sample.

| Row | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| $A$ | 1 | 0 | 1 | 0 |
| $B$ | 1 | 1 | 0 | 0 |
| $C$ | 0 | 0 | 1 | 1 |

The four separate residue events can all have maximal overlaps. Use the two tuples $(0,0,3)$ and $(2,1,2)$ with equal probabilities. Now require the parity events as well. At the even node there are three alternatives, namely residue 0, residue 2, and odd. To attain all the maxima, the three events
$$
       A=B=0,\qquad A=C=2,\qquad B,C\text{ both odd}
$$
would each have probability $1/2$. They are mutually disjoint. Thus their total price has to fall by at least $1/2$. The two tuples already attain a total of one.

Run both interpretations on the same [input](examples/ordered-four.json).

~~~sh
python3 -B proofs/ordered_labels.py examples/ordered-four.json
python3 -B proofs/four_packets.py examples/ordered-four.json
~~~

## 2. Ordered insertion and threshold sets

Let a finite rooted tree represent the allowed prefixes. A sample gives row $i$ exactly one leaf. For a node $v$, write $S_v$ for the random set of rows in its subtree and $x_{iv}$ for the probability of membership. The child probabilities add to the parent probability for each row. Say that a law attains the ordered bounds when
$$
 \Pr(i,k\in S_v)=\min(x_{iv},x_{kv})\qquad\text{for all } i,k,v. \tag{1}
$$
At each node this is exactly nesting of its membership events in decreasing order of their probabilities. In particular the entire law of $S_v$ is determined. It is the law of
$$
                \{i:x_{iv}\ge t\},\qquad 0<t\le1
$$
with $t$ uniform. Each node can have a different threshold. The issue is consistency among nodes.

For an increasing supermodular price $F_v$ on sets of rows, normalize $F_v(\varnothing)=0$. Supermodularity means that adding one row has a weakly larger increment at a larger background. The integrated cost satisfies
$$
 \mathbb E F_v(S_v)\le
     \int_0^1 F_v(\{i:x_{iv}\ge t\})\,dt
    =\min_{\pi}\sum_i m^\pi_{iv}x_{iv},                            \tag{2}
$$
where $m^\pi$ is the list of successive increments in order $\pi$. The left side is bounded by the sum on the right for any order by insertion after all predecessors. Decreasing order of the $x_{iv}$ gives the integral by telescoping. The threshold law attains it. Thus (1) is equivalent to simultaneous attainment of (2) for every such family, since indicators of joint membership of two rows are allowed prices.

For the application, one can sum any number of nonnegative weighted prices on different histories. A price at one node may see only a subset of the rows. The same variable $x_{iv}$ is used throughout. This is the supermodular sign convention for the Lovász extension and the greedy marginal rule. See [Bach, Proposition 3.2](https://arxiv.org/pdf/1111.6453#page=23). The cardinality cut used in [COUNT_CUTS.md](COUNT_CUTS.md) is related to [Veldt, Benson and Kleinberg, Theorem 4.4](https://arxiv.org/pdf/2001.02817#page=16).

## 3. The exact binary criterion

**Theorem.** For a binary tree, (1) can be attained if and only if the following test holds at every internal node $v$ for every three distinct rows $i,j,k$. Write
$$
      p_{r0}=x_{r,v0},\qquad p_{r1}=x_{r,v1},\qquad
      p_{r*}=1-x_{rv}.
$$
The star represents being outside $v$. Then
$$
        \boxed{\sum_{a=0,1,*}\operatorname{med}
                  (p_{ia},p_{ja},p_{ka})\le1.}                    \tag{3}
$$
If all entries are integer multiples of $1/D$, one can use exactly $D$ equally likely samples, allowing repetitions.

**Necessity.** At each of the three alternatives, choose the two rows with largest marginals among the triple. Their common event has probability equal to the median. For the outside alternative use complements in (1) at the parent. Any two of the chosen pairs share at least one row, hence the three events are disjoint. Their sum is at most one.

**Gluing at a node.** At every node solve the local problem of assigning the children and the outside symbol with their given marginals, attaining nesting separately for each alternative. The outside nesting fixes the law of the full set of incoming rows, by complementation. This is the very law fixed by the parent. Join the two local constructions by conditioning on identical incoming sets, then refine the next node. At the root all rows are incoming. At any node the children partition its incoming rows. For integer samples match occurrences of the same incoming set and permute samples within those lists. This needs no change of denominator.

It remains to solve one simultaneous three-alternative problem. We do this constructively below.

### Packets and conflicts

For a given alternative $a$ and varying uniform threshold $t$ form the packet $P_a(t)=\{i:p_{ia}\ge t\}$. The intervals of constancy of this set have lengths equal to successive gaps in its sorted list of probabilities, including endpoints 0 and 1. Keep one vertex for every positive-length packet, including the empty set when it occurs. Its weight is the interval length. Two vertices conflict if they have the same alternative or their packets intersect. Each alternative has total weight one, and the total over packets containing any fixed row is one.

In a feasible law the times assigned to conflicting vertices are disjoint. Conversely assign sets of times to the vertices with the right lengths, disjoint on conflicts. Then at almost every time every alternative appears once and every row occurs in exactly one of the packets. This constructs the required nested coupling.

Every clique of mutually conflicting vertices must have total weight at most one. To test this, for each alternative used by the clique take the smallest packet occurring there. All larger packets for that alternative can be added. Thus the clique condition is equivalent to the following threshold test. For the chosen alternatives take positive thresholds $t_a$ such that for each pair $a,b$ there is a row $i$ with
$$
                    p_{ia}\ge t_a,\qquad p_{ib}\ge t_b.
$$
Then $\sum_a t_a\le1$ is required. It suffices to take thresholds equal to entries of the marginal table. A clique with just one alternative always passes.

For three alternatives choose one witnessing row for each of their three pairs. If two of the witnesses agree, the same row meets all three thresholds and proves the desired bound. Otherwise the median in each column is at least the threshold there. Condition (3) proves the bound. Conversely a median violation gives the three intersecting packets by taking the thresholds to be the medians.

### A coloring at the input denominator

For three alternatives the conflict graph has no induced cycle of length four or greater. On such a cycle two vertices would come from the same alternative. They have comparable closed neighborhoods since their packets are nested. If nonconsecutive they give a chord. If consecutive, an outside cycle neighbor of the smaller packet also neighbors the larger, again a chord.

A finite graph with this property has an elimination order in which the remaining neighbors of the next vertex are a clique. Here is one proof. By induction every noncomplete such graph has two nonadjacent vertices with clique neighborhoods. Take a minimal separator between two nonadjacent vertices. Every separator vertex touches both of the components containing the chosen endpoints, by minimality. Two nonadjacent separator vertices would have shortest paths through the two components giving a chordless cycle, so the separator is a clique. Apply induction in each component together with the separator. Either this smaller graph is complete or one of its two nonadjacent vertices with clique neighborhoods is outside the separator. The two chosen outside vertices have the required property in the original graph as well.

Insert vertices in reverse elimination order. Already inserted neighbors are a clique, so the unoccupied time has length at least the new vertex weight. Assign any sufficient part of this time. For denominator $D$ all intervals can be cut at multiples of $1/D$. This proves sufficiency in (3) and finishes the binary theorem.

[ordered_labels.py](proofs/ordered_labels.py) represents time by runs of integer lengths. It never loops through $D$ slots. It verifies the resulting histograms and every pairwise inclusion on each atom. The full-node test works at arbitrary binary depth, including paths missing some branches.

## 4. What a median failure costs

Let $\sigma$ be the positive excess of the left side of (3) above one. Select the three pairs as in the necessity proof. The sum of the three deficits between the requested joint probabilities and their actual values is at least $\sigma$. For the outside pair, this deficit equals that of the same pair **inside** the parent, since both values change by the same affine expression on complementation.

Suppose in the corresponding two children and the parent, each selected pair has mixed difference at least $\lambda\ge0$ at every background in the local price. Subtract $\lambda$ times the indicator of the two rows being present there. The remainder is still supermodular. Equation (2) for these remainders proves that the total upper bound can be lowered by $\lambda\sigma$. For this step monotonicity of the remainder is unnecessary, since the full-predecessor argument only needs increasing differences.

Several prices can be used together provided the sum of all subtracted pair coefficients stays below the mixed difference at every relevant background. This is a local hypothesis on the comparison function. It is not a license to add a loss to the 90a calculation without checking the relevant marginals and coefficients.

## 5. Four alternatives at one node

At the root there can be four nominal residues without a parity price. Alternatively an internal ternary node has three children and the outside symbol. In both cases there are four alternatives to couple.

**Theorem.** With four alternatives the clique test of Section 3 is necessary and sufficient. If it fails there is a failure on at most **four rows**. This number cannot be reduced to three. The common denominator assertion of Section 3 continues to hold.

### Why cliques suffice

An induced cycle on five or more vertices would have two packets of one alternative. Their closed neighborhoods are comparable, which is impossible on such a cycle. In the complementary graph their open neighborhoods are comparable, also impossible on an induced cycle of length at least five. The same observations hold after making a clique of any number of identical copies of every packet. By the [strong perfect graph theorem](https://annals.math.princeton.edu/2006/164-1/p02) the resulting graph has chromatic number equal to its maximum clique size.

For rational weights of denominator $D$ make $D$ times the weight many copies. The clique bound gives a coloring with $D$ colors, hence a sample of size $D$. For real weights the set of attainable time allocations is the convex hull of finitely many independent-set indicators. The clique inequalities and nonnegativity define a rational bounded polytope. Its vertices are rational and hence attainable, so its entire convex hull is attainable. The exact-cover requirements for an alternative or row then follow from their unit totals.

### Why six witnesses reduce to four

Assume that a violation needs more than four rows. Choose thresholds of sum $1+\epsilon$, $\epsilon>0$. All four alternatives must be used. No row can reach three thresholds, since it would cover three edges of the complete graph on the alternatives and at most three more rows would suffice. Choose one row $R_{ab}$ for each unordered pair $a,b$. There are six distinct rows. Increase each threshold to the minimum of its entries on the three incident rows. This preserves the violation. Write $1+\epsilon$ for the new sum as well.

Put $x_{ab}=p_{R_{ab},a}-t_a\ge0$. There is a zero among $x_{ab}$ at each fixed $a$. For either other label $c$ put $d_{ab,c}=t_c-p_{R_{ab},c}$. Then
$$
       d_{ab,c}\ge\epsilon,\qquad
       x_{ab}+x_{ba}=d_{ab,c}+d_{ab,d}-\epsilon\ge\epsilon
                 \quad(\{a,b,c,d\}\text{ all distinct}).          \tag{4}
$$
Indeed if the first inequality failed, lowering $t_c$ to the entry on $R_{ab}$ would keep a violation and give a row reaching three thresholds. A reduction to zero uses at most three active alternatives. The identity is the row sum.

Every edge therefore has at most one zero endpoint. Suppose $a$ has just one zero, on $ab$, and among its other two incident entries choose the smaller $x_{ac}=m_a>0$. Raise $t_a$ by $m_a$ and lower $t_b$ to the value on $R_{ac}$. All pairs can still be witnessed without $R_{ab}$. In particular $R_{ac}$ now also works for $a,b$. A remaining violation witnessed by five rows is impossible, as any witness covering all six pairs with five rows reaches at least three thresholds on one row. Hence
$$
              d_{ac,b}\ge\epsilon+m_a,\qquad x_{ca}\ge\epsilon,
 \tag{5}
$$
the last by (4). Thus every vertex with a unique zero must touch a doubly positive edge at its smaller positive entry.

If $v$ vertices have a unique zero, there are at least $8-v$ zeros, so at most $v-2$ doubly positive edges. By (5) we must have $v\le2(v-2)$. Equality is forced at $v=4$. The two doubly positive edges are a matching, and the remaining four form a cycle. Direct each of those edges away from its unique zero endpoint. Each vertex has one outgoing edge, so this is a directed four-cycle. For a matching edge $ac$ the two zero neighbors $b,d$ of its endpoints are distinct. Both ends use this matching edge as the smaller positive entry. Applying (5) twice gives
$$
 d_{ac,b}+d_{ac,d}\ge 2\epsilon+x_{ac}+x_{ca},
$$
contradicting (4).

### Sharp example

Take the following counts with denominator 15.
$$
  \begin{pmatrix}
    4&4&4&3\\
    5&3&3&4\\
    3&5&3&4\\
    3&3&5&4
  \end{pmatrix}
$$
Thresholds $(4,4,4,4)$ in the same units give a clique of weight $16/15$. The first row witnesses the three pairs among the first three labels, and the last three rows witness their respective pairs with the fourth. Every deletion of one row admits a simultaneous nested law with the original denominator. The program [four_packets.py](proofs/four_packets.py) constructs and verifies all four laws.

~~~sh
python3 -B proofs/four_packets.py examples/ordered-flat.json
python3 -B proofs/four_packets.py
~~~

For more than four alternatives the clique test alone can fail. Use five labels in a cycle and five rows, one on each edge, choosing either incident label with probability $1/2$. The five nonempty packets form a pentagon and meet the clique bound, but cannot be scheduled in two colors. Even a real-valued schedule would give an independent set of size at most two at each time, below the required total $5/2$.


## 6. Which lists of allowed residues always work?

Now forget the numerical marginals. Allow row $i$ any probability distribution supported on a prescribed nonempty set of leaves $D_i$. The question is whether (1) is always achievable, for every such choice. Here there is an exact criterion for **arbitrary finite branching**.

At each internal node form the bipartite graph of rows and local alternatives. As before these are the children and, when available, the outside of the node. A row is adjacent to an alternative when some leaf of $D_i$ gives that alternative.

**Theorem.** Universally attainable ordered bounds are equivalent to every simple cycle of each of these bipartite graphs having length divisible by four. Chords are allowed in the cycles tested. The same criterion suffices for a lift on the given common denominator.

For a binary tree the only forbidden local length is six. Thus there must not be three distinct rows which can respectively use both children, the second child and the outside, and the outside and the first child. The three rows may have other options as well. [ordered_labels.py](proofs/ordered_labels.py) tests this criterion separately from (3), using the positive entries as the allowed sets. It keeps just three candidates for each of the three pairs since only two other rows can already have been taken.

### An obstruction with denominator two

If the cycle has length $2s$ with $s$ odd, use on each of its $s$ rows one leaf for each adjacent alternative in the cycle, with probability $1/2$. Ignore every chord. Nesting would force the two adjacent half-events for each alternative to coincide. On a row the events for its two alternatives are complements. Going around the cycle would then make an event coincide with its own complement up to null sets. Other rows can be deterministic.

This obstruction can also be seen with prices. For each of the $s$ alternatives give one unit for joint membership of the two adjacent rows. The ordered relaxation gives $s/2$. If restricted to the two designated choices, an integral assignment gives at most $\lfloor s/2\rfloor$, by matching around the cycle. To allow other choices one may reward the designated choices by a sufficiently large unary term. A price for joint membership in the outside can be written as a price for joint membership in the parent plus two unary terms and a constant.

### Sufficiency by determinants

It suffices to treat one node by the gluing argument. Use the nested packets of Section 3. To each packet of alternative $a$ append a formal symbol seen by every packet of $a$ and no packet of any other alternative. Form the zero-one matrix with one column per packet and one row per original row or formal symbol. A time allocation is a decomposition of the vector of packet weights into zero-one vectors $z$ satisfying $Az=\mathbf1$.

We claim that $A$ is totally unimodular. Take any square submatrix. For each alternative order the selected columns by inclusion and subtract the preceding one, starting at the largest end. This preserves the determinant. The new columns of each alternative have disjoint supports, and the row of a formal symbol contains at most one entry. A simple cycle in the bipartite support graph of the resulting matrix projects onto a closed trail in the original incidence graph, with no repeated edge. Indeed after identifying columns of the same alternative no given row can be incident to two of them. The trail splits into edge-disjoint simple cycles. Therefore every cycle of the transformed matrix has length divisible by four.

Here is a direct determinant argument. If there is no perfect matching, the determinant is zero. Otherwise fix one perfect matching $M$. Any two distinct simple $M$-alternating cycles must be vertex-disjoint. For if they intersect, an excursion of the second cycle off the first starts and ends with a nonmatching edge, since the first cycle contains the matching edges of both endpoints. The excursion has odd length, hence distinct endpoints. Together with the two paths along the first cycle it gives three internally disjoint paths of odd lengths joining the same two endpoints. If every pair of lengths summed to a multiple of four, twice the excursion length would be a multiple of four, a contradiction.

All other perfect matchings are obtained by switching on subsets of the disjoint alternating cycles. Switching a cycle of length $4k$ changes the sign of a determinant term since it permutes $2k$ matched edges cyclically. If any alternating cycle exists, the terms cancel in pairs. Otherwise the matching is unique and the determinant is $\pm1$. This proves the claim about $A$. For general background on integrality of incidence systems see [Conforti, Cornuéjols and Vušković](https://eprints.whiterose.ac.uk/id/eprint/74351/2/surveyFINAL.pdf).

The nonnegative solutions of $Az=\mathbf1$ form a bounded polytope because each column has a formal symbol. Every vertex is integral by the determinant bound. The prescribed packet weights solve this system. For denominator $D$, take an integral solution supported on the currently positive weights, subtract one copy from the packet multiplicities, and repeat. At each step the remaining weights divided by the remaining denominator are feasible. This constructs exactly $D$ samples.

### Why this applies to optimization

Maximize the sum of (2) over row marginals supported on the allowed leaves. If the cycle test passes, take a maximizing vector and lift it simultaneously. Its expected price equals the optimized bound. At least one deterministic labeling attains that bound. This argument works for different prices and different sets of visible rows at every node. Failure of the test exhibits some prices or marginal inputs with a gap. It does not imply a gap for every given instance.

## 7. An exact two-branch row price

Consider two real branches with common rows, without a prescribed cardinality on either side. Let $F,G$ be the two total normalized increasing supermodular costs. A full orientation uses $F(S)+G(I\setminus S)$ for a subset $S$ of the row set $I$. Each cost can be a sum over many histories. Put $f^\pi_i$ equal to the marginal of inserting row $i$ in order $\pi$ for $F$, and $g^{\bar\pi}_i$ the corresponding marginal in reverse order for $G$. Then
$$
 \max_{S\subseteq I} [F(S)+G(I\setminus S)]
 =\min_{\lambda}\sum_i\max\left\{
          \sum_\pi\lambda_\pi f^\pi_i,\
          \sum_\pi\lambda_\pi g^{\bar\pi}_i\right\},               \tag{6}
$$
where $\lambda$ runs over probability distributions on orders.

Indeed for each $x\in[0,1]^I$ the sum of the two threshold integrals at $x,1-x$ is the minimum over $\pi$ of
$$
             \sum_i [x_i f^\pi_i+(1-x_i)g^{\bar\pi}_i].
$$
Decreasing order of $x$ realizes both minima. The same uniform threshold assigns rows of the first integral to one side and all the other rows to the other side. Its value is an average of deterministic prices, proving equality of the fractional and integral maxima. Linear programming duality, or finite minimax on mixtures of the deterministic labelings and orders, gives (6).

Thus one may redistribute ordinary marginal fees by mixing orders before charging each row. In the binary problem this can recover the full joint optimum, even with nonlinear history prices. For a scalar hinge, the marginal vector obtained by one order is a feasible sharing of the positive part with each row capped by its length times the slope. This supplies a second interpretation of the common-row suggestion.

[ordered_price.py](proofs/ordered_price.py) works entirely with rational arithmetic. It adds the order sorting the current LP solution whenever that constraint fails. The output consists of a deterministic split and a mixture of orders with the same value. Equality can be verified by a single direct evaluation on the split and summation of the right side, independently of the optimizer. A prescribed balance constraint would require another argument, since threshold rounding can change the sizes of the two sides.

## 8. The role of real history and of fixed rates

The matrix calculation and the split test price the same modulus at the same low digits in all histories where it occurs. If a finite procedure conditions first on a real residue $r$ and records paired bounds $A_r,B_r$ on two stages, it may take $\max_r(A_r+B_r)$. A separate maximization of each part discards the coupling. The bounds must hold for the same residue, and a partially searched branch must have its own certified bound.

For independent comparison depths with tails $\Pr(T_p\ge j)=c_p/p^j$ for $j\ge1$, changing rates on a set $B$ rescales an atom with positive coordinates $A\subseteq B$ by
$$
             \prod_{p\in A}\frac{c'_p}{c_p}
             \prod_{p\in B\setminus A}\frac{p-c'_p}{p-c_p}.
$$
Indeed the positive conditional distribution is independent of the rate. This works also with the top exponent collapsed into a tail category. A changed immediate cost must be recomputed, and every downstream use of this law must reflect the change. The secant coefficients in (4) of the count-cut note depend on the inputs. The product formula does not permit independent choices of the best rate at each virtual history of that joint comparison.


## 9. Selecting an order of binary and ternary digits

Given row marginals on residues modulo $M=2^a3^b$, choose one chain of prefix moduli from $1$ to $M$, appending one prime factor at a time. The marginals at $d\mid M$ are uniquely determined by projection. An edge from $d$ to $dp$ can be tested independently of the way we reached $d$.

For each $u\bmod d$, form the $p+1$ probabilities of $u+td\bmod dp$ for $0\le t<p$ and the outside of $u\bmod d$. Test (3) when $p=2$ and (22) when $p=3$. By Section 3 the edge is usable exactly when all $d$ local tests pass. The law of the incoming set is already fixed by its marginals. Conditioning and gluing work for every edge on a successful path, with no change of denominator.

There are $(a+1)(b+1)$ vertices and $a(b+1)+b(a+1)$ edges. Reachability gives a successful order or a cut in this divisor graph. In the latter case, for each edge leaving the reachable side it suffices to supply a failed cell and at most four rows witnessing failure. This replaces the list of all $\binom{a+b}a$ orders by a single family of local checks.

~~~sh
python3 -B proofs/ordered_mixed.py examples/order-six.json
python3 -B proofs/ordered_mixed.py examples/order-six.json --order 2 3
python3 -B proofs/ordered_mixed.py examples/order-six-impossible.json
~~~

In the first example each row puts probability $1/2$ on two entries, respectively $\{0,1\},\{0,2\},\{2,3\}$. Taking the ternary coordinate first allows the tuples $(0,0,3)$ and $(1,2,2)$. Taking the binary coordinate first produces incompatible requests on the even parent. In the third command the two boundary failures use different parent moduli and different witness sizes. The regression tests check 1771 three-row problems modulo six, including 128 with just one admissible order and 20 with neither order, and 111 larger mixed instances.

**Scope.** Separate orders need not have a common maximizing law. In [order-six-incompatible.json](examples/order-six-incompatible.json), one row is uniform on $\{0,1\}$ and another on $\{3,4\}$. They can be coupled for agreement of their parities, or for agreement of their residues modulo three. The final residue sets are disjoint, so neither requirement on its own conflicts with the final-cell maxima of zero. Requiring both lower levels simultaneously would force equality modulo six, impossible for these supports.
