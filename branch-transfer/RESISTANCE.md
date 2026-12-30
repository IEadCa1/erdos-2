# Mod four with a fixed denominator and arbitrarily many labels

**Question.** Can a mod-four table remain inconsistent after every test that forgets even a single number has passed, if the input fractions are on one fixed grid?

**Answer in this note.** Yes. The grid of thousandths works for every number of labels from five onwards. We use the same violated facet and the same deletion tests as in [SHARP.md](SHARP.md). There the exact minimum denominator under permutation symmetry is $\lfloor 5k/2\rfloor$ for $k\ge18$. Here we remove the symmetry. In the examples with $k\ge345$ all root probabilities are identical. Only one of the two probabilities on **one** other pair is changed from a realizable table.

There is an additional reason to retain the graph in the construction. Within the family in Section 2 the least denominator is bounded above and below by absolute multiples of one plus the effective resistance diameter. A long chain and a graph with many routes can behave differently even at the same label count and degree.

This concerns joint laws of residues modulo four. A table on a grid of thousandths need not have a realization on a sample space of size 1000 after a deletion. We allow arbitrary joint laws for the repairs. No extra numerical saving for the covering-system bound is claimed.

## 1. Statement and the table

Use a root $0$, a special leaf $z=1$, and $k$ ordinary leaves $2,\ldots,k+1$. Fix $w=2$. For every pair $i,j$ let $A_{ij}$ and $B_{ij}$ be the respective probabilities of equality modulo two and modulo four. The signed coordinates are $u=2A-1$, $v=2B-A$. Call a table repairable if every single omission in the signed coordinates admits a joint law for the remaining signed entries and likewise for the agreement coordinates. Each omission has its own law. We require a strict violation $F<0$ of the facet in [SHARP.md](SHARP.md), so the complete table admits no such law.

**Theorem 1.** For every $k\ge3$ and every integer $T\ge985$ there exists a repairable table with $F<0$ and least common denominator exactly $T$ in the agreement coordinates. The threshold 985 is sufficient. Its optimality is open in this argument.

Here is the construction for $k\ge345$, displayed at $T=1000$. Use a bipartite multigraph with $n$ cells of seven leaves each and $m$ cells of eight leaves each. Every seven-cell has degree four. Each eight-cell has degree two or four. The root and $z$ are outside all cells. A concrete rule for the graph follows in Section 3. Write $N_{ab}$ for the number of graph edges between two different cells.

| Pair | $1000 A$ | $1000 B$ |
|---|---:|---:|
| Root and any leaf | 503 | 503 |
| Both in one seven-cell | 647 | 456 |
| Both in one eight-cell of degree two | 644 | 453 |
| Both in one eight-cell of degree four | 644 | 457 |
| In two different cells $a,b$ | 654 | $492-2N_{ab}$ |
| $z$ and an ordinary $i$ | 654 | $492-\mathbf1_{i=w}$ |

At denominator $T$ add $T-1000$ to both columns of numerators, then divide by $T$. The counts of disagreement 497 and 346 are coprime. Thus the actual common denominator is $T$.

For smaller $k$ take index zero from [SHARP.md](SHARP.md). Its denominator $t$ is at most 860. Give the entire table and each of its repairs weight $t/T$ and use the all-zero tuple for the remaining mass. The facet vanishes on the added tuple. The old disagreement numerators have greatest common divisor one, by two consecutive numerators when $k\ge18$ and by direct check of the fifteen smaller tables. The common denominator is again exactly $T$.

### What symmetry costs

Let a group on the ordinary leaves preserve a proposed repairable table, fixing $0,z$. Let $b$ be the greatest common divisor of its orbit sizes on ordinary leaves. Then
$$
                          2T\ \ge\ (5-5/k)b .                       \tag{1}
$$
In fact the local quantities $x_i+\sum_{r\ne i}P_{ir}+P_{zi}$, with $r$ ordinary, are constant on each orbit. Their multiples by $2T$ are integral. Thus $-2TF$ is a positive multiple of $b$. Average the table over all ordinary permutations. For each fixed deletion average the relabeled repairs of its inverse images. This preserves signed repairability and $F$. Inequality (4) of the sharp-denominator note uses just moments and a positive scale, up to the use of integrality that follows it. Use that inequality with $Q=2T$ and $g=-2TF/k$ even when the symmetrized entries no longer lie on the original grid. It gives (1).

In particular **transitivity** alone forces $T\ge\lceil(5k-5)/2\rceil$. Full permutation symmetry gives the slightly stronger exact result in the companion note. The construction here singles out $w$.

## 2. The resistance criterion

For a fixed bipartite graph of the specified degrees with $k\ge345$, keep the displayed denominator 1000. In the last row of the table replace the subtraction of one by the subtraction of $G/2$ for $w$, where $G>0$ can vary. Denote the effective resistance diameter by $D$. Each edge has resistance one, including each parallel edge individually. The resistance between two cells is the least sum of squares of the edge currents of a unit flow between them. Put $D=\infty$ on a disconnected graph.

**Theorem 2.** A disconnected graph admits no repairable member of this family. For a connected graph let $T_{\min}$ be the smallest agreement denominator of a rational repairable member as $G$ varies. Then
$$
               \max(1,D/448)
              \ \le\ \frac{T_{\min}}{1000}
              \ \le\ \left\lceil\max(1,D/36)\right\rceil .          \tag{2}
$$
Here the family has fixed normalization 1000. The change of normalization by adding all-zero mass in Theorem 1 is a separate operation.

### Why resistance is necessary

For the proof it is convenient to use numerator units, of total mass $T$ with $T=1000$ in Theorem 2. Write $\widehat A=TA$ and $\widehat B=TB$. The following variables are the scaled variables of the sharp-denominator note.
$$
\begin{aligned}
 x_i &= T-\widehat A_{0i},\quad m_i=\widehat A_{0i}-\widehat B_{0i},\\
 R_{ij}&=(T-\widehat A_{0i}-\widehat A_{0j}+\widehat A_{ij})/2,\\
 P_{ij}&=2(\widehat B_{ij}+T-\widehat B_{0i}-\widehat B_{0j})-3R_{ij}.
\end{aligned}                                                       \tag{3}
$$
Translate each tuple so that the root is zero. The sign $\sigma_i$ is $1,-1,0,0$ at residues $1,3,0,2$ respectively. Set $X_i=\sigma_i^2$. Then $x_i,R_{ij},m_i$ record the mass averages of $X_i,X_iX_j,\mathbf1_{i\ {\rm at}\ 2}$, respectively. When no residue 2 occurs, $P_{ij}$ records $\sigma_i\sigma_j$. In general it has the extra nonnegative term in Section 2 of [SHARP.md](SHARP.md). With $H=\sum_{i\ {\rm ordinary}}\sigma_i$, the facet
$$
        TF=\sum_i x_i+2\sum_{i<j}P_{ij}+\sum_i P_{zi}
$$
uses ordinary indices in all sums. It is nonnegative for every tuple, since $H(H+\sigma_z)\ge0$ for integral $H$.

For the displayed table the ordinary sign matrix $S$, with diagonal $x_i$ and off-diagonal $P_{ij}$, has zero row sums. Each diagonal is 497. Within seven-cells the off-diagonal is $-123/2$, within an eight-cell of degree $d$ it is $4d-71$, and across cells it is $-4N_{ab}$. The $z$-row is $-G e_w$. Thus $TF=-G$.

Omit the second signed entry on two ordinary leaves $i,j$ in different cells. Since all root agreements are unchanged and equal in the two layers, no residue 2 can occur. The only free change to the ordinary sign matrix is an increase $\rho$ of its $i,j$ entries with $\rho\ge G/2$ by the facet. The changed matrix is positive semidefinite. Center any vector $v$ by a constant so that $v_i+v_j=0$. This preserves the quadratic form of $S$ and yields
$$
                      v^\mathsf T S v\ge (G/4)(v_i-v_j)^2.           \tag{4}
$$
For vectors constant on each cell, the left side equals $224\sum_{ab}(v_a-v_b)^2$ with the sum over edges. This follows from the $7\cdot8$ crossing entries of value $-4$ per edge and zero row sums. Taking a vector constant on each connected component rules out disconnected graphs.

On a connected graph the maximum squared potential difference divided by the sum of squared edge differences equals the resistance. Indeed Cauchy–Schwarz against any unit flow gives one direction. A minimizing flow is orthogonal to every zero-divergence vector. It is therefore a vector of potential differences by the row-space identity for the incidence matrix. That potential attains equality. This proves $G\le896/D$. Any possible common denominator $T'$ is a multiple of 1000 by the root entry. Since the changed entry differs by $G/2000$ from a multiple of $1/1000$, $GT'/2000$ is a positive integer. This gives the lower bound of (2).

For the upper bound we will prove that all the omissions can be repaired whenever
$$
                  0<G\le 2\min(1,36/D).                            \tag{5}
$$
One can use $G=2/\lceil\max(1,D/36)\rceil$. For comparison, take a path of $n$ primary vertices, double each edge, add one loop at each endpoint, then subdivide each edge, including the loops, by an eight-cell. The primary vertices are seven-cells. The resistance between the endpoint cells is $n-1$, since each segment consists of two parallel paths of length two. This has $k=23n$ ordinary leaves.

## 3. Uniformly small resistance at every size

Pick $n$ in $[k/23,k/15]$ with $7n\equiv k\bmod 8$. This interval has length at least eight when $k\ge345$. Put $m=(k-7n)/8$. Thus $n\le m\le2n$.

Use the binary [generalized de Bruijn graph of Imase and Itoh](https://doi.org/10.1109/TC.1981.1675809). On $0,\ldots,n-1$ start with two arcs out of $a$ going to $2a$ and $2a+1$ modulo $n$. Keep both arcs entering each vertex and keep loops. Insert a separate midpoint on every arc. Merge $2n-m$ disjoint pairs of midpoints, keeping all the edges. Each original vertex has degree four and each remaining midpoint has degree two or four. Take the original vertices for the seven-cells, the midpoints for the eight-cells. The program orders arcs by $2a+e$ and merges consecutive pairs starting at zero.

**A short flow.** From each of two original vertices make $t$ steps choosing the outgoing arc uniformly. Their difference of probability vectors is $d_t$. From a fixed start the distribution is uniform on $2^t$ consecutive integers reduced modulo $n$. Complete turns of length $n$ cancel in the difference. At most $2\cdot2^t$ entries of $d_t$ are nonzero and each has magnitude at most $2^{-t}$. Thus $\|d_t\|_2\le\sqrt2\,2^{-t/2}$. Send $d_t(a)/2$ on each outgoing arc. This has divergence $d_t-d_{t+1}$ and norm at most $2^{-t/2}$.

For an explicit finite rational flow stop after $l$ steps with $2^l\ge64n^2$. Send the remaining imbalance towards zero along the tree $t\mapsto\lfloor t/2\rfloor$, using reversed arcs. Its norm is at most $n\|d_l\|_1\le1/64$. The resulting unit flow has norm at most
$$
                         (1-1/\sqrt2)^{-1}+1/64 .
$$
Subdivision multiplies this norm by $\sqrt2$. Merging preserves divergence at an internal vertex and does not change the norm since the edges remain distinct.

For a midpoint endpoint split its unit current equally towards the two ends of one of its original arcs. If both endpoints are midpoints these extra currents use disjoint edges. Their total norm is at most one. Use a convex combination of the preceding original-vertex flows between the two resulting distributions. Altogether the norm is below six. Thus $D<36$ and (5) applies to $G=2$. The same construction uses only a linear number of edge variables. The code uses $O(n\log n)$ arithmetic operations to give the finite flow for a specified pair.


## 4. A law on the equality face

We construct the table before subtracting $G/2$ from the one entry. The measures below are in numerator units. Every tuple in the three main components uses only $0,1,3$, with $H=0$. Keep this feature even when making signed perturbations within a component.

| Component | Mass | Probability that each leaf, including $z$, is active |
|---|---:|---:|
| Graph flow | $448$ | $11/14$ |
| High product | $2188/7$ | $3/8$ |
| Low product | $1556/7$ | $1/8$ |
| All zero | $T-6880/7$ | $0$ |

Active means the sign is nonzero. At $z$ use an independent fair sign conditional on being active. Under either product, take the cells independently. In a cell of size $b$, choose a uniform subset of $K$ positions, and assign a uniform sign pattern on those positions of sum zero. The high-product probabilities at $K=0,2,4$ are
$$
      (842,4333,3577)/8752\quad(b=7),\qquad
      (69,409,616)/1094\quad(b=8).
$$
For the low product take two with probability $b/16$, otherwise zero.

### The flow component

Orient the graph arbitrarily and use a separate coordinate for each edge, parallel edges included. Write $U,V$ for two independent arrays of independent fair signs. On each edge put $Y_e=(U_e+V_e)/2$, and let $h_a$ be its net outward sum at cell $a$. Thus $|h_a|\le4$, the $h_a$ are integers and their sum is zero. All assignments inside the different cells are conditionally independent.

Given $h=h_a$, first select a row of the next table. In a seven-cell use the first row. In an eight-cell give the rows probabilities $3/14,11/14$, respectively. Use the indicated distribution of $K$, a uniform $K$-subset and uniform signs of sum $h$ on that subset.

| Choice | Even $h$ | Odd $h$ | $\mathbb E K$ | $\mathbb E K(K-1)$ |
|---|---|---|---:|---:|
| First | 4 or 6 with probabilities $1/4,3/4$ | 5 or 7 with probabilities $3/4,1/4$ | $11/2$ | $51/2$ |
| Second | 6 or 8 with probabilities $3/4,1/4$ | 5 or 7 with probabilities $1/4,3/4$ | $13/2$ | $73/2$ |

This keeps the first two moments of occupancies independent of the imbalance. In particular the mean count is $\mu_b=11b/14$. The mean of $K(K-1)$ for an eight-cell is $239/7$. The conditional mean of each sign is $h/b$.

### Checking the components

For a cell of size $b$ the first two occupancy moments are $\mathbb E K/b$ and $\mathbb E K(K-1)/(b(b-1))$. The common within-cell sign product is $(\mathbb E h^2-\mathbb E K)/(b(b-1))$. In the flow component $\mathbb E h^2=d/2$ at degree $d$. For two distinct cells $\mathbb E h_a h_c=-N_{ac}/2$. In the products every cell has sign sum zero. These identities give the following mass totals in (3).

| Positions | $R$ | $P$ |
|---|---:|---:|
| Both in one seven-cell | $641/2$ | $-123/2$ |
| Both in one eight-cell of degree $d$ | $319$ | $4d-71$ |
| In different cells | $324$ | $-4N_{ac}$ |
| At $z$ and an ordinary leaf | $324$ | $0$ |

Here $x_i=497$ for every leaf and $m_i=0$. These are precisely the required entries before changing the single special pair.

## 5. The changes needed for a repair

Start now with the proposed, inconsistent table. The following changes all put $F$ at zero. The symbols in this section have the scaling (3).

* On an ordinary pair put $s=G/2$, and on a pair with $z$ put $s=G$. To omit the second signed entry increase just $P$ by $s$. To omit the first also decrease $R$ by $s$.
* On a root pair with leaf $t$ put $a=G/k$ for $t=z$. Otherwise put $a=G/(2k-3)$ for the first signed omission and $a=G/(2k-1)$ for the second. Increase $P$ by $a$ on all leaf pairs incident to $t$. For a first omission also change $x_t,m_t$ by $-2a,+a$ and reduce each incident $R$ by $a$. For a second omission only increase $m_t$ by $a/2$ besides the stated changes of $P$.

Inverting (3) gives
$$
  \widehat A_{ij}=T-x_i-x_j+2R_{ij},\qquad
  \widehat B_{ij}=T-x_i-m_i-x_j-m_j+(3R_{ij}+P_{ij})/2.
$$
Thus a first omission changes $A$ by twice the change in $B$ at that pair. A second omission changes just $B$ there. The changes in $B$ have opposite signs. A convex combination restores $B$ and changes only $A$. This also gives both repairs in agreement coordinates.

### Taking out the nonzero row sums

Write $s_{ir}$ for the prescribed increases of $P$ on ordinary pairs. Put $s=\sum_{i<r}s_{ir}$. Let $d_i=\Delta x_i+\sum_{r\ne i}s_{ir}$ for ordinary $i$, and put $D_0=\sum_i d_i$. Directly from the two rules above,
$$
 s\le G\frac{k-1}{2k-3}\le 688/687,\qquad d_i\ge0,\quad D_0\le G .
$$
Use mass $d_i$ on the tuple with only $i$ and $z$ active, with opposite signs. This contributes $d_i$ to $x_i,x_z,R_{zi}$ and $-d_i$ to $P_{zi}$. Supply the requested change of $m_t$ by that much mass with just leaf $t$ at residue 2 and all other leaves at zero. This has every $x,R,P$ equal to zero. Take both amounts from the all-zero component. The cost is at most $2+2/345<985-6880/7$.

The remaining changes relative to the balanced components have a useful form. Write $e_i$ for unit vectors on the ordinary leaves.

1. For $S$ we need the sum of $-s_{ir}(e_i-e_r)(e_i-e_r)^\mathsf T$. These changes have zero row sums.
2. For $P_{zi}$ we need a sum of vectors $g_i(e_i-e_w)$ with $g_i=d_i+\Delta P_{zi}\ge0$ and $\sum_i g_i=G$. This includes the original subtraction at $w$.
3. The remaining change $\tau$ of $x_z$ has absolute value at most two. The absolute changes requested for $R$ on ordinary pairs sum to at most $s$, and on the special pairs to at most two. For the latter, any first-omission reduction and $D_0$ together cost at most $G$.

The next three sections construct these changes without a loss depending on the number of cells.

## 6. Moving a sign inside its cell

Mark a position $t$ in a cell, and attach to it an independent fair sign $\xi$. Conditional on the occupied set of size $K$, change the density of its signs only if it contains $t$. In that case use the density
$$
 1+\gamma\xi(\sigma_t-h/K),\qquad
 \gamma=\frac{(b-1)K}{4(\mu_b-|h|)(K+|h|)} .                        \tag{6}
$$
The density has mean one even conditional on the set. It lies between zero and two, since
$$
          \gamma(1+|h|/K)=\frac{b-1}{4(\mu_b-|h|)}\le1 .
$$
Averaging the auxiliary $\xi$ restores the original law. Each use of (6) can therefore choose its own marked position.

Write $\bar e$ for the vector with coordinates $1/b$ on this cell. Conditional on $h,\xi$ the mean sign vector is
$$
                        m=h\bar e+\tfrac14\xi(e_t-\bar e).           \tag{7}
$$
The vector $m$ here is a conditional mean, unrelated to the counts $m_i$ of residue 2. Indeed the chance of selecting $t$ given $K$ is $K/b$ and its conditional variance when selected is $1-h^2/K^2$. Multiplication by $\gamma$ and averaging over $K$ gives the change $(b-1)\xi/(4b)$ at $t$. Symmetry and the fixed total give the other entries. The occupancy moments do not change.

Within a cell let $v_i$ be the change of the mean of $h m_i$ with unchanged occupancies, using the coordinates of (7). The corresponding change of the off-diagonal sign products is
$$
         U(v)_{ij}=\frac{v_i+v_j}{b-2}
                     -\frac{\sum_l v_l}{(b-1)(b-2)} .                \tag{8}
$$
The row sums of this off-diagonal array must be $v_i$ by the fixed sign sum. This determines the two values, incident to the mark or away from it, by symmetry among the other positions. Formula (8) has those row sums and that symmetry. With no mark the same computation has just one value.

## 7. Moving a sign between cells

For ordinary leaves $i,r$ in different cells $a,c$ choose a unit flow $y$ from $a$ to $c$ of norm at most $L=\max(6,\sqrt D)$. In the explicit construction take $L=6$. We need a bounded function of independent signs having given linear coefficients. Use
$$
           f(U)=L\operatorname{Im}\prod_e(1+\mathrm i\,y_e U_e/L).
$$
By expansion, $\mathbb E f=0$ and $\mathbb E U_e f=y_e$. Also
$$
             |f(U)|\le L\exp(\|y\|_2^2/(2L^2))\le 5L/3 ,
$$
since $e<25/9$ by the exponential series. The bound is independent of the sum of the absolute currents. For a rational proof, put $p(t)=4+4t+2t^2+t^3$. For $0\le s\le1$ and $t\ge0$,
$$
  p(s+t)-(1+t)p(s)=t[s^2(1-s)+(2+3s)t+t^2]\ge0.
$$
Thus the product of the squared factors is at most $p(1)/p(0)=11/4$. The [Lean file](lean/Resistance.lean) checks this estimate for any finite list and the conditional recursions of the constant and linear coefficients. It also checks the centered-potential estimate and the final rational budgets.

Mark $i,r$ with independent auxiliary signs $\xi,\xi'$ as in Section 6. Let $f=f(U)$ and $g=f(V)$. Add the following **signed density** relative to the unit flow-component law, including its auxiliary signs.
$$
       -s_{ir}\left[2fg+4(\xi-\xi')(f+g)-16\xi\xi'\right].          \tag{9}
$$
It integrates to zero. To check the effect, divide by $-s_{ir}$. The changes of the second moments of $Y=(U+V)/2$, the two mixed vectors with $\xi,\xi'$, and the cross product of the marks are respectively
$$
                    yy^\mathsf T,\qquad 4y,\quad -4y,\quad -16.
$$
This uses only independence and the linear coefficients above. The squares of the auxiliary signs are unchanged. Their squares do not enter (8).

Apply divergence and then (7). The flow supplies the uniform vectors on cells $a,c$ with opposite signs. The two marks supply the corrections to $e_i$ and $-e_r$. Consequently, between different cells the only changed sign product is that of $i,r$, increasing by $s_{ir}$. More explicitly the cross-cell matrix divided by $-s_{ir}$ is the restriction of $(e_i-e_r)(e_i-e_r)^\mathsf T$. In one cell the change of the means of $h m$ is $-s_{ir} e_i$ in cell $a$, $-s_{ir} e_r$ in cell $c$, and zero elsewhere. This follows by using only the second moment of $Y$ and its mixed moments with the marks. The resulting within-cell entries are given by (8). Equation (9) leaves every $R,x$ and the $z$-row unchanged.

### The special row

Let $\zeta$ be the sign at $z$, zero allowed. Use instead the signed density
$$
                 \frac{\zeta}{11/14}\big[f+g+4(\xi-\xi')\big].       \tag{10}
$$
It changes just the special row of sign products by $e_i-e_r$, since $\mathbb E\zeta^2=11/14$. If both leaves are in the same cell, use the difference of the two single-mark changes $4\zeta\xi/(11/14)$, each with its own choice of the mark. This implements part 2 of Section 5.

### Positivity

At $L=6$ we have $|f|,|g|\le10$. The costs per unit change in (9) and (10) are at most $376$ and $28\cdot14/11$. We have
$$
             376\frac{688}{687}+2\cdot28\frac{14}{11}<448 .          \tag{11}
$$
For general $L\ge6$ multiply the density bounds by at most $(L/6)^2$. By (5) both total coefficients shrink by at least the reciprocal factor compared with the estimates at $G=2$. This proves that the mass 448 suffices. More formally, each signed perturbation on the extended space has absolute density bounded by its cost. The pushforward to tuples is bounded in both directions by that cost times the **same** unit base law. This permits different marks and different flows in the sum.


## 8. Local products and occupancy corrections

Write $E_A$ for the uniform balanced sign law on the fixed active set $A$ in a cell. In particular $E_\varnothing$ is empty. The following signed measures all have mass zero. When applied in one or two cells of a product, leave the other cells in their original laws.

### Completing the ordinary matrix

Put $\Delta_{ij}=E_{\{i,j\}}-E_\varnothing$ within a cell. It changes $x_i,x_j,R_{ij}$ by one and $P_{ij}$ by minus one.

For one unit of the ordinary change at $i,r$, use the following coefficients $\lambda$ of these signed measures.

* If the pair is in the same cell, use $\lambda_{ir}=-1$. There was no use of (9).
* Otherwise use $U(-e_i)$ and $U(-e_r)$ in the two cells. In each one the coefficients are $-1/(b-1)$ at pairs incident to the mark and $1/((b-1)(b-2))$ elsewhere.

This cancels the within-cell effects of (9) in the second case. In both cases it decreases $x_i,x_r$ by one and leaves the other first moments fixed. We obtain exactly the required change of $S$. The sum of absolute coefficients is at most three. For $x_z$ use the fair active law minus the empty one, with coefficient $\tau$ from Section 5.

For each of these local changes use the following combination of its two extensions,
$$
       \tfrac32\,[\text{low product extension}]
        -\tfrac12\,[\text{high product extension}].                 \tag{12}
$$
The coefficients sum to one. The external changes of $R$ vanish because $(3/2)(1/8)-(1/2)(3/8)=0$, also when one external position is $z$. The first sign moments in the extensions are zero. We have now met all the sign and first-moment requirements. Only within-cell $R$ has received the additional $\lambda$ entries.

### Changing one occupancy pair alone

For $i,j$ in one cell take a six-element set containing them. For each pair $Q$ in this six-set let $B$ be its four-element complement. Give the signed measure
$$
          E_B-\tfrac13\sum_{\{l,r\}\subset B} E_{\{l,r\}}
                              +E_\varnothing
$$
coefficient $3w_Q/2$, where $w_Q$ is $1/6,-1/6,1/2$ according as $|Q\cap\{i,j\}|$ is $0,1,2$. The measure inside the display preserves $x,P$ and gives $2/3$ on the six pairs in $B$. Indeed the balanced four has common sign product $-1/3$. The sums of $w_Q$ over $Q$ avoiding a given pair are one for $i,j$ and zero otherwise. Thus only $R_{ij}$ increases by one. Average over all six-sets containing $i,j$ in the cell.

For a single ordinary leaf $i$ define $C_i$ as the uniform balanced pair containing $i$, minus half a uniform balanced pair avoiding $i$, minus half the empty law. It has mass zero, zero first signs, and first occupancy change $e_i$. Use $C_z$ equal to the fair active law minus the empty law. For positions in two different cells, or one at $z$, use $C_i\otimes C_j$. Only $R_{ij}$ changes, by one. All other first and second moments vanish by the two zero masses or the zero sign means.

### Checking the available mass

All density checks are on the active subsets. Conditional signs are the same as those of the unperturbed products. Divide each signed coefficient by the probability of its subset. For a $K$-subset that probability is $\Pr(K)/\binom bK$.

| Unit operation | Absolute density bound, high | Absolute density bound, low |
|---|---:|---:|
| $\lambda$ on the affected cell or cells | 75 | 56 |
| Active $z$ minus empty | $8/3$ | 8 |
| Change of one $R$ within a cell | 38 | unused |
| $C_i$ at an ordinary site | 11 | 8 |

For the first row the inverse probabilities of each pair are bounded by 75 and 56. In a crossed operation the pair coefficients in each cell have absolute value at most $1/6$, with empty coefficient $1/2$. The inverse empty probabilities are at most 16 and 2. Adding the two bounds, one from each cell, stays within the same allowances. For the third row the combined signed coefficients are $-1/2$ on the target pair, zero on other pairs and $1/4$ on empty. After averaging, a four-set has coefficient of magnitude at most $3/20$ in sizes seven and eight. Its inverse probability is at most 125. The last row follows directly by counting pairs that contain or avoid $i$.

The remaining $R$ demand inside ordinary cells has absolute sum at most $4s$. The demand across ordinary cells is at most $s$. On pairs with $z$ the total is at most two. Use the high product for the first and last groups and the low product for the middle group. Accounting also for (12), the two required costs are bounded respectively by
$$
 \begin{aligned}
   \tfrac12(75s+16/3)+38\cdot4s+2\cdot11\cdot8/3
        &<2188/7,\\
   \tfrac32(56s+16)+64s &<1556/7.
 \end{aligned}                                                      \tag{13}
$$
Both follow from $s\le688/687$. Thus all signed changes, after adding the base measures, give nonnegative measures. Their masses and all remaining pair entries have the required values. This proves (5), and completes both theorems.

## 9. Verification and explicit sampling

Run the commands below from this directory. All use the Python standard library.

~~~sh
python3 -B proofs/resistance.py --ordinary 400 --entry 1 2
python3 -B proofs/resistance.py --ordinary 400 --flow 0 15
python3 -B proofs/resistance.py --ordinary 400 --omit signed 1 3 200
python3 -B proofs/sample_repair.py --ordinary 400 --omit signed 1 3 200 --count 4
python3 -B proofs/resistance_tests.py
python3 -B proofs/resistance_tests.py --all-pairs
~~~

The [constructor](proofs/resistance.py) returns a compact description. Add `--expand` for all pair numerators, in rows $[i,j,TA_{ij},TB_{ij}]$. Use `--denominator` to change $T$. The cells have indices $0,\ldots,n+m-1$ with the primary cells first. Label numbers start at 2 inside the first cell and are consecutive in cell order. The unit flow is listed by original arc, first half then second half, with each arc oriented in its original direction.

A repair specifies `signed` or `agreement`, the level 1 or 2, and the label pair. A large-instance recipe gives a mixture of one or two laws. Its rows have the component, operation, labels, signed coefficient and density bound. Starting with the unit component law $\mu$, an operation of density $r$, coefficient $h$ and bound $B$ uses
$$
                         |h|B\mu+hr\mu .
$$
Its mass is $|h|B$. The unspent mass is returned as a base-law row. A blank component supplies the specified exceptional tuple directly. For $k<345$ the program uses the orbit laws of the sharp-denominator construction, padded at zero. Their fixed labels, free counts and rational probabilities are returned instead.

The [sampler](proofs/sample_repair.py) selects the operation with its exact mass. For a signed density with the specified bound, it proposes from the unit law and accepts with probability $(1+\operatorname{sgn}(h)r/B)/2$. The mean acceptance probability is $1/2$. One line of output is a tuple, with position zero first. Pseudorandom samples are for inspection. They have no role in certifying a law.

The [checks](proofs/resistance_tests.py) enumerate 22,218 conditional sign allocations and 768 assignments for the latent covariance identities. They verify the local subset operators by exact summation, check explicit finite flows, and reconstruct every entry of a 347-word table from the component moments. The longer test reassembles each repair in that table at $T=985$, including both coordinate systems. It uses the same changes of numerators as at $T=1000$. It checks their moment accounting and their nonnegative budgets, without enumerating $4^{347}$ tuples. The dimension-independent arguments for the densities and the graphs are needed even when the tests pass.
