# The sharp weighted inequality on the twelve residue classes

**Research note for Erdős problem 2.** The inputs are a cost of rearranging two coordinates, and twelve different coefficients on the loss at another coordinate. The output is the best universal coefficient on the loss after deleting the first two coordinates. For modulus four together with modulus three there are exactly **54 necessary linear prices** after truncating the inputs. The best of the two individual orders can be smaller by a factor of two. Even allocating a common budget optimally between both orders can lose a factor of $6/5$.

The proof combines an exact cone computation with explicit sequences of unions and intersections. The [verifier](proofs/weighted_twelve.py) uses just the Python standard library. The [certificates](proofs/weighted_twelve.json) include all 119 sequences up to symmetry. The theorem is sharp in the class of insertion costs described below. A fixed sieve may have additional constraints. This local theorem is independent of the numerical upper bound for the minimum modulus.

## 1. A calculation without a solver

Write $h_{ij}$ in four rows $i=0,1,2,3$ and three columns $j=0,1,2$. Let $a\ge0$ be the coefficient available on the rearrangement of the two axes. Use nonnegative finite $h_{ij}$ and form $w_{ij}=\min(h_{ij},a)$. Start with the four arrays
$$
 Z_1=\begin{pmatrix}
 0&0&0\\0&1&1\\0&0&0\\0&1&1
 \end{pmatrix},\qquad
 Z_2=\begin{pmatrix}
 0&0&1\\0&1&1\\0&0&1\\1&1&0
 \end{pmatrix},
$$
$$
 Z_3=\frac12\begin{pmatrix}
 0&0&1\\1&2&1\\0&0&1\\2&1&1
 \end{pmatrix},\qquad
 Z_4=\frac12\begin{pmatrix}
 0&1&1\\2&0&1\\0&1&1\\2&1&0
 \end{pmatrix}.
$$
Permute the columns arbitrarily. In the rows one may interchange the two parity classes, and independently interchange the two members of either class. The resulting sets have sizes 6, 24, 12 and 12. Call their union $\mathcal Z$ and set
$$
               C(w)=\min_{Z\in\mathcal Z}\sum_{i,j}Z_{ij}w_{ij}.
$$
For a statement about averages divide the result by 12. A uniform unit weight and budget one give $C=4$, hence a coefficient of $1/3$.

For instance
$$
 W=\begin{pmatrix}0&0&1\\0&1&2\\2&1&2\\0&2&1\end{pmatrix},
 \qquad a=2
$$
has sequential totals 1 and 2, best common-budget split $5/2$, and joint total **3**. To reproduce these statements in the package run

~~~sh
python3 -B proofs/weighted_twelve.py --budget 2 --weights 0 0 1 0 1 2 2 1 2 0 2 1
python3 -B proofs/weighted_twelve.py --example
python3 -B proofs/weighted_twelve.py
~~~

The first command evaluates the two single orders and the new rule. The second prints a proof of the joint lower bound for this particular input. The last verifies the entire theorem, including the split comparison. Fractions such as 3/7 are allowed.

## 2. The sharp statement and its scope

On the binary side the first two markers are parity and the four descendants specify the residue modulo four. On the other side the three markers are trits. Use **ideals** of markers, meaning sets closed under taking nonroot ancestors. A full path is $P_i=\{i\bmod2\text{ at level 1},i\text{ at level 2}\}$ on the left and $Q_j=\{j\}$ on the right. Write $O$ for the pair of empty sets. The complete ideals $B_e,T_f$ consist of all markers down through levels $e=0,1,2$ and $f=0,1$, respectively.

Let $R,N$ be real-valued functions on the product of the two ideal lattices. Fixing either ideal, assume the function $F=R$ or $N$ of the remaining one satisfies
$$
          F(U)+F(V)\le F(U\cap V)+F(U\cup V).                         \tag{1}
$$
Assume $D=N-R\ge0$ at every pair of ideals. Put
$$
 \begin{aligned}
 L(N)&=\sum_{e=0}^2\sum_{f=0}^1 b_e t_f N(B_e,T_f)
                   -\sum_{i,j}N(P_i,Q_j),\\
 b&=(2,1,1),\qquad t=(2,1).
 \end{aligned}
$$
The first term is 12 times the mean after aligning both digits of 2 and the first digit of 3. The second term is 12 times the original mean. Sorting the path ideals by intersections and unions on one axis and then the other proves $L(N)\ge0$.

**Theorem.** Under just these assumptions,
$$
 \boxed{a L(N)+\sum_{i,j}h_{ij}D(P_i,Q_j)\ \ge\ C(w)D(O).}             \tag{2}
$$
For every $h,a$ equality is attained with $D(O)=1$. Every one of the 54 linear prices is the unique minimum on an open set of positive inputs below the cap.

**Application to insertions.** Keep all exterior variables fixed or integrate them in both functions with the same weights. At an ideal pair keep the columns whose required prefixes are present. Take $R$ to be the cost with the next coordinate real and $N$ the cost with that coordinate nested. An increasing continuation with increasing differences on additive nonnegative inputs gives (1) for fixed labels. Turning on another marker can only increase both the background and the amount activated. Averaging preserves (1). Ordered insertion gives $N\ge R$ even on ideals that are never real paths. Then $D(O)$ is the next-coordinate loss after deleting the columns requiring a digit on either observed axis. The first term in (2) must be available on the **whole** nested cost. If a conditional instance has different scales, multiply the whole inequality by that instance's exterior mass.

A pair of functions satisfying the assumptions is sufficient as well for the relevant **differences**, in the abstract class allowing arbitrary insertion costs. Take one column per marker, and two auxiliary columns requiring opposite labels of an extra binary digit. Let $I(X)$ be the pair of largest ideals in the active marker set $X$. With the auxiliary indicators $y_0,y_1$ use the function
$$
                 N(I(X))-D(I(X))\mathbf1_{y_0\ne y_1}.              \tag{3}
$$
It produces $R$ on real auxiliary outcomes and $N$ on the nested ones. For the auxiliary pair the mixed difference is $2D\ge0$. For incomparable markers in one axis the old interior is the intersection of the interiors after the two single additions. Their union is the interior after both additions since no path contains both markers. This proves the mixed sign by (1). All remaining pairs are compatible, meaning they lie on distinct axes or one path.

Add a sufficiently large positive multiple of every compatible pair product and of the sum of all indicators. A multiple of four times the largest absolute value of (3) suffices. Subtract the value at the origin. This gives an increasing supermodular function. Each correction has zero contribution to $D$ at every ideal pair after averaging the auxiliary digit. Its contribution to $L$ is zero too, since single hits, hits on comparable prefixes and hits on distinct axes have unchanged probabilities. If a continuous extension is needed, interpolate multilinearly on the cube and beyond it add a linear excess in each coordinate at a slope at least every cube edge increment. This is an increasing function with increasing differences. The construction proves sharpness for abstract columns with adjustable costs. It does not assert realization by distinct moduli in a cover.

## 3. A proof by sorting marked copies

It suffices to prove the inequality with $w$ in place of $h$ since $D\ge0$. The expression on the left of (2) becomes
$$
 a\sum b_et_fN(B_e,T_f)
   - \sum_{i,j}\big\{w_{ij}R(P_i,Q_j)+(a-w_{ij})N(P_i,Q_j)\big\}.
$$
Suppose first the multiplicities are integers. The following two passes certify any proposed coefficient $c$.

1. Start with $w_{ij}$ copies of each path pair, valued at $R$. Pick two copies agreeing on one ideal. Replace the varying ideals by their intersection and union, keeping the fixed ideal unchanged. This only increases the sum by (1). Arrange for at least $c$ copies at $O$.
2. Replace every $R$ by $N$, recording an increase of at least $cD(O)$. Add the $a-w_{ij}$ reserved copies at each path pair. Continue the same merges for $N$, ending with exactly $ab_et_f$ copies of each complete pair and none elsewhere.

For the array $W$ in Section 1 write $i/j$ for a path pair and a string for a union of paths. A dot means the empty ideal. The entire first pass can be performed by hand.

| First two copies | New copies | Repetitions |
|---|---|---:|
| 0/2 and 1/2 | ./2 and 01/2 | 1 |
| 1/1 and 1/2 | 1/. and 1/12 | 1 |
| 2/0 and 2/2 | 2/. and 2/02 | 2 |
| 2/1 and 3/1 | ./1 and 23/1 | 1 |
| 3/1 and 3/2 | 3/. and 3/12 | 1 |
| ./1 and ./2 | ./. and ./12 | 1 |
| 1/. and 2/. | ./. and 12/. | 1 |
| 2/. and 3/. | ./. and 23/. | 1 |

The three empty pairs in the last three rows give the desired price. The second pass in the printed example takes 25 more instructions. In particular intersecting 12 and 03 leaves both first-level markers, denoted by “eo”. Omitting the parent markers would declare an incorrect empty pair. The choice of passes must account for the final full distribution. The first pass by itself need not justify the proposed payment.

### Why finitely many inputs suffice

Take the 14-dimensional pointed cone in the nonnegative orthant on $(w,a,c)$ cut out by
$$
              w\cdot Z\ge c\quad(Z\in\mathcal Z),\qquad
              a\ge w_{ij}\quad(0\le i<4,\ 0\le j<3).              \tag{4}
$$
At fixed $R,N$ the desired inequality is linear in this vector. Generate all its rays by exact halfspace intersection, starting from the coordinate rays. There are 7,636 primitive rays. Exactly 4,096 have $c=0$ and are the binary vectors $w$ with $a=1$. Their inequality follows from $L(N),D\ge0$. The remaining 3,540 rays form 119 orbits. The verifier checks both passes for each representative. Their budgets $a$ are 1, 2 or 3. No multiplication of a primitive representative is needed. All 2,261 instructions have positive integer multiplicities, with at most 38 instructions per representative. Add the ray inequalities with nonnegative real coefficients to obtain (2).

Here is the completeness argument for the enumeration. Intersect with the hyperplane on which the sum of the coordinates is one. Every vertex under the new cut is either an old retained vertex or the crossing of the cut with an old edge. Two vertices form an edge precisely when no third vertex is tight on every row tight on both. This follows by describing their smallest common face as the intersection of those tight hyperplanes. An edge of the cone base needs at least 12 common tight constraints in dimension 14. Keeping the incidence as bit sets makes this test inexpensive. For a crossing pair $u,v$ use $|\ell(v)|u+|\ell(u)|v$ with cut form $\ell$ and divide by the gcd. The new ray inherits the common tight rows and the new row. All steps use integers. A strictly interior point exists at every stage, for instance $w=\mathbf1,a=2,c=1$.

There is a second check on every representative. Index the 200 pairs of ideals by $s$. Let $M$ be the coefficient vector of $L$ and $B$ the matrix of elementary differences in (1), right side minus left side. Only the addition of two distinct minimal outside nodes is needed. There are 430 rows. Write $U=\sum w_{ij}e_{P_i,Q_j}-ce_O$. The file gives nonnegative integer vectors $\alpha,\beta$ and an integer $d>0$ such that
$$
 B^\top(\alpha+\beta)=daM,\qquad B^\top\beta+dU\ge0.                 \tag{5}
$$
Indeed
$$
 d(aL(N)+U\cdot D)=\alpha\cdot BN+\beta\cdot BR+
                         (B^\top\beta+dU)\cdot D.
$$
This local identity uses 8,092 nonzero multipliers across all representatives. It can also be used in variants where an inequality has a simple linear certificate but where no sequence of literal merges is known.

## 4. Why the cap and all 54 prices are exact

Choose a minimizing $Z$ and mark any of its positive positions where $h_{ij}>a$. The verifier constructs two separately submodular functions $H,Q$ on ideal pairs satisfying
$$
 \begin{gathered}
 H\ge0,\quad Q\le H,\quad H(O)=1,\quad Q(B_e,T_f)=0,\\
 H(P_i,Q_j)=Z_{ij},\qquad Q(P_i,Q_j)=Z_{ij}\mathbf1_{h_{ij}>a}.
 \end{gathered}
$$
The function $Q$ can take negative values. Put $N=-Q$ and $R=-H$. Then $D(O)=1$. At a marked cell there is no path loss and $L(N)$ includes precisely its value of $Z$. At an unmarked cell only the path term contributes. Thus the left side of (2) equals $\sum \min(a,h_{ij})Z_{ij}$. This also treats zero budgets, ties and zero weights. In particular at $a=0$ the uniform lower price is zero.

To check the witnesses it suffices to check the reverse of each elementary row of $B$. The local condition implies submodularity on ideals by successive available additions from $U\cap V$ to $U$ and the same additions from $V$ to $U\cup V$. Each marginal increment on the second path is at most the matching increment on the first. The four representative templates require respectively 7, 48, 108 and 88 saturation patterns modulo their stabilizers. The verifier expands these 251 witnesses by symmetry to cover all 7,776 template and mask pairs.

To check that every price is necessary, sum the $w$ coordinates of all rays in (4) tight at a representative $Z$. For each of the four representatives this gives strictly positive weights at which its price is strictly less than every other price. A larger $a$ keeps all inputs below the cap. Continuity and symmetry give the assertion on open sets.

## 5. The price of fixing an order

Given an array $x\ge0$ write
$$
 p_j=\min(x_{0j}+x_{2j},x_{1j}+x_{3j}),\quad
 r_i=\sum_jx_{ij}-\max_j x_{ij},
$$
$$
 A(x)=\sum_jp_j-\max_jp_j,\qquad B(x)=\min(r_0+r_2,r_1+r_3).
$$
Both $A$ and $B$ are minima of sums of four entries, hence nondecreasing, concave and positively homogeneous. They are the single-order rules, in the order binary then ternary, and ternary then binary.

Here is the one-axis argument in unnormalized units. Take $m$ paths and $a$ copies of each, of which $x_i$ copies are marked with $0\le x_i\le a$. Sort the marked copies into a chain by (1). The number of nonempty ideals in the chain is the largest occurrence count of any first marker. All higher markers are beneath one of these, so the number of empty ideals is the sum of $x_i$ less the largest first-marker count. Change the marked cost from $R$ to $N$ on the chain, preserving at least this many empty losses. Restore the unmarked copies and sort again to the complete distribution. Rational weights follow by clearing denominators and real weights by continuity. This is also the special case of the [weighted inequality](WEIGHTED_REARRANGEMENT.md) for one tree.

For $A$, apply the one-axis rule down each column at budget $a$. The remaining weights $p_j\le2a$ fit in the $2a$ empty binary copies per column in the nested cost. Now apply the rule there to the trit, using ordinary sorting elsewhere. This gives $A(x)$. For $B$, each row leaves $r_i\le2a$, which fits the $2a$ empty ternary copies. This gives $B(x)$.

For a splitting allowance $b$ define the best two-order split
$$
 M_b(w)=\max\{A(x)+B(y): x,y\ge0,\ x+y\le w,\
                       \|x\|_\infty+\|y\|_\infty\le b\}.
$$
By superadditivity of each rule one need only keep one array of each order. The ordinary common budget gives $M_a(w)\le C(w)$ by sharpness of (2). In fact $M_\infty(w)\le C(w)$ too. For each $Z$ use the upper witness with empty saturation set from Section 4. It has $L(N)=0$ and $D(P_i,Q_j)=Z_{ij}$. The two individual inequalities imply $A(x)\le x\cdot Z$ and $B(y)\le y\cdot Z$, regardless of the two budgets. Add them and minimize over $Z$.

**Sharp tradeoff.** For $0\le w\le a$ and $s\ge0$ one has
$$
 \boxed{\displaystyle
 M_{sa}(w)\ge \min\{s,\ \tfrac13+\tfrac{s}{2},\
                          \tfrac12+\tfrac{s}{3},\ 1\}\ C(w).}        \tag{6}
$$
Every point of this lower envelope is attained. In particular
$$
 M_{3a/2}(w)=M_\infty(w)=C(w),\qquad
 C(w)\le\frac65M_a(w),\qquad C(w)\le2\max(A(w),B(w)).
$$
The last bound follows because $M_\infty(w)\le A(w)+B(w)$. All three constants $3/2,6/5,2$ are optimal. The extra allowance $3a/2$ is a comparison of optimization problems. Inequality (2) itself needs only $a$.

**Lower envelope proof.** For each representative of (4) with $c>0$, the certificate contains three nonnegative rational splits $(x,y)$ with $x+y\le w$, attaining the following lower bounds.

| Sum of the two maxima at most | Sum of the two single-order prices at least |
|---:|---:|
| $2a/3$ | $2c/3$ |
| $a$ | $5c/6$ |
| $3a/2$ | $c$ |

Use the zero split on the rays with $c=0$. Add splits with the same coefficients as the ray decomposition, using the triangle inequality for the maxima and superadditivity for the prices. Interpolate these three witnesses and the zero split at budget zero, then use monotonicity beyond $3a/2$.

**Sharpness at every allowance.** A unit array has $C=4$ and $M_s\le4s$ since each individual rule charges at most four times its maximum. The other two linear bounds use
$$
 V=\begin{pmatrix}0&3&3\\1&1&3\\0&3&3\\1&3&1\end{pmatrix},\quad
 W=\begin{pmatrix}0&0&1\\0&1&2\\2&1&2\\0&2&1\end{pmatrix}.
$$
Their budgets are 3 and 2, and prices 6 and 3 respectively. Number cells $3i+j$ from 0. Sum two allowed deletion patterns for $A(x)$ and two for $B(y)$ as follows.

| Input | Two patterns for $A$ | Two patterns for $B$ |
|---|---|---|
| $V$ | $(0,5,6,11)$ and $(3,4,9,10)$ | $(3,4,9,11)$ and $(0,2,6,8)$ |
| $W$ | $(3,5,9,11)$ and $(1,3,7,9)$ | $(3,4,9,11)$ and $(0,1,7,8)$ |

The resulting sums bound twice the respective single-order prices from above. For $V$, both vectors of counts are bounded by the common vector $\mathbf1_{\{0,3,4,6,9,11\}}$ plus two units each. For $W$ use the common vector $(1,1,0,2,1,0,0,1,0,2,0,1)$ plus one unit each. Consequently $2M_b(V)\le4+2b$ and $2M_b(W)\le3+b$. These give the second and third pieces in (6), including the strict $5/2<3$ for $W$ at $b=2$. The fourth piece follows from $M_\infty\le C$. Finally the array
$$
 U=\begin{pmatrix}0&0&0\\0&0&1\\0&2&2\\1&2&0\end{pmatrix}
$$
has $A=B=1$ and $C=2$. This proves the factor two.

### An intermediate example by hand

Take $a=4$ and
$$
 w=\begin{pmatrix}3&4&2\\2&1&0\\4&4&0\\0&3&4\end{pmatrix},\quad
 x=\begin{pmatrix}0&0&2\\2&1&0\\2&2&0\\0&1&2\end{pmatrix},\quad
 y=\begin{pmatrix}0&0&0\\0&0&0\\2&2&0\\0&2&2\end{pmatrix}.
$$
Both single orders give 4 on $w$. But $x+y\le w$, both maxima are 2, $A(x)=4$ and $B(y)=2$. The template on the two odd rows and columns 0 and 1 shows $C\le6$. This example already attains 6 by splitting. The earlier example $W$ requires the extra freedom of a joint calculation.

## 6. How to extend the procedure

On any finite product of prefix trees, use every pair of ideals as a state, or a tuple for more axes. The real path list and the product of the complete-level counts determine $M$. The best universal price at prescribed weights is the minimum of the left side of (2) with $D(O)=1$, $D\ge0$, $BN\ge0$, $B(N-D)\ge0$ and $N$ unrestricted. This follows from (3) with the same corrections on compatible pairs. One should not impose submodularity of $D$. For a new grid use the **original** weights in this linear program until clipping is justified there. Identity (5) gives short lower certificates. For literal sorting instructions allow the row for any incomparable pair and ask if the two passes can consume only available copies. A signed identity can remain valid even when this last requirement fails.

For further axes the proof of the one-axis estimate still gives useful lower bounds. The 54 prices and the constants in (6) rely on this particular product. The 12-by-one view of the residues modulo 12 would forget the parent markers on the binary side. It also permits row permutations that merge the wrong branches. Both changes alter the problem.


## 7. The Lean check and its boundary

[WeightedTwelve.lean](lean/WeightedTwelve.lean) defines a point by its two node masks. The valid masks use the bits $(e,o,0,1,2,3)$ for the binary tree and $(0,1,2)$ for the trit. Bit positions start at zero. The two move lists use the integer $8x+y$ to denote masks $(x,y)$. The file proves that a successful two-pass check implies the lower bound for arbitrary rational-valued costs satisfying the stated inequalities on valid states. It then verifies **all 119 of the primitive positive-price representatives** by kernel reduction and specializes the theorem to the example with price 3. The Lean check uses only Std. The [log](logs/weightedtwelve-lean.log) lists the axioms.

The Python checker independently matches this finite list with the generated cone, checks the equality constructions, and verifies the split guarantees. The cone enumeration, the upper witnesses, the reductions from general real costs and the application to covers remain outside this Lean file. For clarity, use the rational theorem on rational state tables, or apply the direct merging proof of Section 3 for real values.
