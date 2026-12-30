# The full divisor lattice and the geometry of the lifts

There is a common argument for the binary levels of [FULL_LEVELS.md](FULL_LEVELS.md) and for incomparable intermediate moduli. At modulus twelve it gives a pentagon whose five vertices all use both 4 and 6. On a suitable family of squarefree moduli, all divisor rows can be indispensable at once.

## 1. The polytope and the face

Let $M=2b$, $b\ge3$, and use a distinguished word 0 and $n\ge2b+1$ other words. Consider all pair agreement probabilities $A_{ij,s}$ for **every** divisor $s>1$ of $M$. The polytope is the convex hull of the tables of actual tuples modulo $M$. Its dimension is
$$
                   (\tau(M)-1)\binom{n+1}{2}.
$$
Indeed for one pair we can prescribe any gcd of the difference with $M$ while keeping both individual residues uniform. Add a common random translate to the two entries and choose all other words independently and uniformly. Subtract the experiment with gcd one. The differences on the chosen pair are the divisibility incidence vectors, forming an invertible triangular array. Each pair can be treated this way without changing any other pair.

For each $d\mid b$, $d>1$, use the notation $L_i^{[d]}$ of [BRANCHES.md](BRANCHES.md), with rows $A_2,A_{2d}$ and $d$ positions per side. Put $U_d=\sum_i L_i^{[d]}$. Choose two fixed leaves $z,w$ as light and heavy. The projection to $A_2,A_{2b}$ has the mixed facet proved in Section 4 of that note. Let $\mathcal F$ be the preimage of its equality face. In the following normalization the coarse supporting form is
$$
                \frac{U_b}{b-1}+\frac{L_w^{[b]}-L_z^{[b]}}b .
$$

**Theorem.** The following is the entire set of supporting forms through $\mathcal F$, up to positive scaling:
$$
 G_\beta=\sum_{\substack{d\mid b\\ d>1}}\beta_d U_d
             +\frac{L_w^{[b]}-L_z^{[b]}}b\ \ge0 .                  \tag{1}
$$
To describe the coefficients, use an index $h>1$ dividing $b$ and set
$$
 q_h=\sum_{\substack{d\mid b\\d>1}}\beta_d
           (1-d\,\mathbf1_{d\mid b/h}),\qquad
 p_h=\varphi(h)q_h.                                                \tag{2}
$$
The exact conditions are
$$
 \boxed{\ p_h\ge0,\qquad \sum_h p_h=1,\qquad
    \sum_{h\mid s,\ h>1}p_h\le f(s)\quad(s\mid b),\quad
    f(s)=\begin{cases}1-1/s&s<b,\\1&s=b.\end{cases} \ }             \tag{3}
$$
The face has codimension $\tau(b)-1$. The facets containing it correspond to the greedy order lists in Section 5.

The linear change (2) is invertible. We have $q_b=\sum_d\beta_d$. For each proper $d>1$ in increasing order solve $\sum_{1<t\mid d} t\beta_t=q_b-q_{b/d}$, then use the sum for $\beta_b$. Here the sum runs over all divisors $t>1$ of $d$. The degree condition is equivalently $\sum_d (d-1)\beta_d=1$. The original coarse form corresponds to uniform individual edge weights $1/(b-1)$, a strictly interior choice in (3).

## 2. The graph proof

In a fixed parity class number the positions by suffixes in $\mathbb Z/b\mathbb Z$, writing a residue as $\epsilon+2j$. An edge joining two different suffixes has weight $q_h$ if their difference has additive order $h$. Each vertex has exactly $\varphi(h)$ neighbors of that order. Every degree is one under the sum condition of (3). For any vector $c$ on the suffixes let
$$
 V_d(c)=d\sum_{i\bmod d}\left(\sum_{j\equiv i\bmod d}c_j\right)^2
                         -\left(\sum_j c_j\right)^2 .
$$
For an individual $d$ the diagonal in the expansion is $d-1$ and the off-diagonal coefficient in the matrix is $d\mathbf1_{d\mid i-j}-1$. Consequently
$$
 \mathcal E(c)=\sum_d\beta_d V_d(c)
        =\sum_{i<j}q_{\mathrm{ord}(i-j)}(c_i-c_j)^2.               \tag{4}
$$

**Cuts.** With nonnegative edge weights a minimum nontrivial cut can be chosen with one side a subgroup. Choose such a cut with smallest side size among all minimizers and translate its smaller side to contain zero. Any translate of this set intersecting it must be equal to it. Otherwise the intersection and union are nonempty and proper, and the cut submodularity inequality makes the smaller intersection a minimizer as well. For a nonnegative edge the sum of its indicators on the two cuts is at least the sum on their intersection and union. This proves the needed inequality. Translating by any element of the set therefore fixes the whole set, so it is a subgroup.

The subgroup of size $s$ contains precisely the differences whose orders divide $s$. The cut value at this subgroup is $s(1-\sum_{h\mid s}p_h)$. The proper subgroup inequalities in (3) are exactly the requirements that all these values be at least one. Hence $\mathcal E(c)\ge\max c-\min c$ for integer $c$, by summing the cuts between successive integer levels as in the binary proof.

**Pointwise inequality.** Use the odd counts $c$, nonzero even counts $e$ with $e_0=0$, totals $k=\sum c_i$, $h_0=\sum e_i$ and $v=e-h_0\mathbf e_0$ as in Section 4 of the full-level note. Write $h_d$ for the even count outside the zero suffix modulo $d$. The identity
$$
 U_d=V_d(c)+V_d(v)+2d(k-1)h_d
$$
holds by counting the grouped classes. By (2) and the degree identity,
$$
 \sum_{d:d\nmid j} d\beta_d
                  =1+q_{\mathrm{ord}(j)}\qquad(j\ne0).
$$
Thus $\sum_d\beta_d U_d$ is exactly expression (4) in [FULL_LEVELS.md](FULL_LEVELS.md), with edge weights indexed by orders. The list of special terms (5) there is unchanged. The same range proof, including the case $k=0$, proves sufficiency. Conversely put one leaf in each odd bin and a further one at every member of a proper subgroup. Place the light leaf at a maximum and the heavy one at a minimum. The energy must be at least one. Next start with two per bin and move one from $j$ to $i$, keeping the same rule for the special leaves. The energy $2+2q_{\mathrm{ord}(i-j)}$ must be at least two. This proves necessity inside (1).

The uniform graph has all weights positive and a cut of size $s$ has price $s(b-s)/(b-1)>1$ for $1<s<b-1$. Every proper subgroup with $s>1$ satisfies that range for composite $b\ge4$. For prime $b$ there are no intermediate subgroup conditions. Thus the coarse point is relatively interior. As in the binary proof, every $G_\beta$ vanishes on $\mathcal F$.

## 3. Excluding extra directions from intermediate even rows

First keep only the even divisors as coordinates. Average a supporting form through $\mathcal F$ over all permutations of the suffixes within each parity. The average depends only on $A_2,A_{2b}$. For two distinct same-parity positions, for example, agreement modulo $2d$ has conditional probability $(b/d-1)/(b-1)$. The average is nonzero because at the independent uniform interior point the original form is positive. The coarse facet theorem thus fixes this average up to positive scale.

Let $C^d_{ij}$ be the coefficients of $A_{ij,2d}$ on the intermediate rows $1<d<b$. These coefficients determine the deviation from the normalized average, since averaging does not change the endpoints. We give the argument that there is at most one free scalar for each such $d$.

On a nonzero difference $r\bmod b$, the functions $\mathbf1_{d\mid r}$ for the proper divisors $d>1$ are linearly independent even modulo constants. Evaluate at $r=1$ to determine the constant and then at successive proper divisors in increasing order.

* Use one nonzero even leaf and vary its suffix. Independence shows that each intermediate coefficient row sums to zero over the pairs incident to that leaf.
* Put one odd leaf in each bin. For four named leaves take the alternating difference under two disjoint swaps, as in Section 6 of the full-level proof. If $a_d$ is the corresponding alternating difference of the four named coefficients, this says that the array on different suffixes
$$
                       \sum_d a_d\mathbf1_{d\mid i-j}
$$
  has vanishing four-point differences at every choice of distinct positions. Such an array is of the form $u_i+u_j$. Translation invariance gives constant row sums, so it is constant. Independence now gives every $a_d=0$. Thus the named coefficients on leaf pairs satisfy $C^d_{ij}=z_i^d+z_j^d$. When there are any intermediate rows $b\ge4$, so four distinct suffixes exist.
* Put $b+1$ odd leaves in the bins, the double bin containing the light leaf and one ordinary leaf, with the heavy leaf a singleton. All bins are occupied. For the prefix modulo $d$ the only group with increased size is the one containing the double bin. Swap two singleton leaves in different suffixes. The resulting equality says that the combination of the functions $\mathbf1_{d\mid r}$ with coefficients the two leaves' $z^d$ differences is constant over nonzero differences $r$ to the double bin. The coefficients vanish separately. Vary the ordinary labels to see that all $z^d$ except possibly the light leaf's agree.
* Use $2b-1$ odd leaves, the heavy leaf alone in one bin and all others in pairs. Swap a double bin containing the light leaf and another double bin. Now it is the group containing the singleton whose size decreases by one. The same independence fixes the remaining equality of $z^d$.

These are all tight configurations for the coarse form. The first test now fixes the coefficients on the pairs involving 0. This gives the claimed upper dimension $\tau(b)-2$ in the normalized slice. The family (1) has that dimension by the invertible linear change in (2) and the nonzero coefficient of each intermediate row in its own $U_d$.

## 4. Why allowing all odd divisors leaves the same normal cone

This step concerns the full data, even when the odd agreement probabilities are part of the observations. Keep the even labels fixed and add $2j$ to every odd label with $j$ uniformly distributed modulo $b$. All even-divisor agreement rows remain unchanged. For each odd divisor $r>1$ the mean of its row is
$$
                 A_{2r}+(1-A_2)/r .
$$
Indeed on different parities the odd endpoint is translated uniformly modulo $r$, and on the same parity the original equality test is the one modulo $2r$. The average of the supporting form is therefore one of the even forms after normalization.

Subtract this average. The remainder is
$$
   \sum_{r\ \mathrm{odd},\ r>1,\ r\mid b}
    \sum_{i<j} Z_{ij}^r
    \left(A_{ij,r}-A_{ij,2r}-(1-A_{ij,2})/r\right).                 \tag{5}
$$
It vanishes on every coarse-tight tuple. Put the leaves of $I$ on the odd side, and all other labels at zero. For $i\in I$ define $T_i^r=Z^r_{i0}+\sum_{j\notin I,\ j>0}Z^r_{ij}$. The only remaining terms are $T_i^r(\mathbf1_{r\mid1+2s_i}-1/r)$, where $s_i$ is the suffix. The indicator functions are independent modulo constants as $s_i$ varies, since $1+2s_i$ runs through every residue of the odd part of $b$. Use the same triangular test, including difference zero for the largest odd divisor.

When $|I|=b$ and each bin occurs once, exchanging two labels makes $T_i^r$ independent of $i\in I$, for each $r$ separately. The same holds for $|I|=2b$ with two per bin. Fix $i,j$ in $I$. By varying the complement in the first case, the differences $Z^r_{i\ell}-Z^r_{j\ell}$ are constant as $\ell$ ranges over other leaves. Here $1\le n-b<n-2$ because $b\ge3$ and $n\ge2b+1$. The second case uses a different complement size, so the common difference is zero and $Z^r_{i0}=Z^r_{j0}$.

For each $r$ we now have one common leaf-pair coefficient $z$ and one root coefficient $y$. Use the tight $b+1$ case of Section 3 and vary the double bin. Independence gives $y+(n-b-1)z=0$. Use the tight $2b-1$ case and vary the singleton bin to get $y+(n-2b+1)z=0$. These equations force $y=z=0$ since $b>2$. Thus there are no further directions from odd divisors.

## 5. Greedy separation and a count of the facets

Let $\mathcal D=\{h:h\mid b,\ h>1\}$. Write $P(A)=\sum_{h\in A}p_h$ and $r(A)=f(\operatorname{lcm}A)$ for $A\subseteq\mathcal D$ with empty LCM one. Then (3) says exactly $p\ge0$, $P(A)\le r(A)$ and $P(\mathcal D)=1$. Indeed each subset lies in the principal divisor set of its LCM. The function $r$ is nondecreasing and submodular.

For the latter assertion, $f(s)+f(t)\ge f(\gcd(s,t))+f(\operatorname{lcm}(s,t))$. Comparable divisors give equality. For incomparable $s=gx,t=gy$ with $\gcd(x,y)=1$, the difference is $(1-1/x)(1-1/y)/g$ if the LCM is proper. At LCM $b$ it is $(1-1/x-1/y)/g>0$, since $x,y\ge2$ are coprime. The LCM of an intersection of two sets divides the gcd of their LCMs, proving the assertion.

The optimization step is the classical polymatroid greedy rule. See J. Edmonds, [Submodular Functions, Matroids, and Certain Polyhedra](https://doi.org/10.1007/3-540-36478-1_2). Here is a direct proof for this application. For fixed input data, invert (2) once per unit coordinate $p_h$ to compute the coefficient of each $p_h$ in $\sum_d\beta_d U_d$. Sort by increasing coefficient. In that order start at $s=1$ and assign
$$
       p_h=f(\operatorname{lcm}(s,h))-f(s),\qquad
       s\leftarrow\operatorname{lcm}(s,h).
$$
The increments on any subsequence are at most those obtained by omitting all the other steps, by submodularity. Hence this vector is feasible. It saturates every prefix inequality, which minimizes the linear cost by summation by parts. Its coordinates are fixed by these prefix equalities, so it is a vertex. Every vertex is uniquely exposed by some cost and is therefore obtained in this way.

Drop the zero increments. A list $h_1,\ldots,h_k$ now corresponds to a strict divisor chain
$$
    1=s_0<s_1<\cdots<s_k=b,\qquad s_i=\operatorname{lcm}(s_{i-1},h_i).
$$
All these lists describe distinct vertices. The principal divisor sets tight at any one vertex form a chain by the strict inequality for incomparable divisors above. At a greedy vertex all the $s_i$ are tight. A divisor strictly between successive chain members can only receive mass $f(s_{i-1})$ in its principal set, so cannot be tight. The chain can thus be recovered, and each jump has exactly one new positive coordinate.

For each $s\mid b$ let $N(1)=1$, and add $N(s)$ to $N(t)$ for every $h\mid b$ with $t=\operatorname{lcm}(s,h)>s$, processing $s$ in increasing order. Then $N(b)$ counts the facets containing $\mathcal F$. For a prime power each strict jump determines the order uniquely. At $M=2^D$ the count is $2^{D-2}$, as before. At moduli $12,24,30,60,120$ the counts are $5,20,5,67,560$. These count facets through the specified face only.

## 6. The smallest mixed example

At $b=6$ the slice is the pentagon
$$
            p_2+p_3+p_6=1,\qquad p_h\ge0,\quad p_2\le1/2,\quad p_3\le2/3 .
$$
The order list $2,3$ gives $p=(1/2,1/2,0)$ and
$$
            (\beta_2,\beta_3,\beta_6)=(-1/8,-1/6,7/24).
$$
In particular the coefficients on both the modulo 4 and the modulo 6 row are nonzero. The price is valid at any number of leaves with two special ones, and is a facet when $n\ge13$. All coefficients on all even agreement entries are nonzero here, by substitution. Removing any one of these entries is enough to hide an inconsistency of some rational data while keeping the entire modulo 3 row, by Section 8 of [FULL_LEVELS.md](FULL_LEVELS.md).

## 7. Arbitrarily many indispensable divisor rows

Take $b\ge3$ odd and squarefree and use just the order $b$. The graph has weight $1/\varphi(b)$ on differences coprime to $b$ and zero otherwise. Inverting (2) gives
$$
 \beta_d=-\frac{\mu(d)}{d\varphi(b)}\quad(1<d<b,\ d\mid b),\qquad
 \beta_b=\frac{1-\mu(b)/\varphi(b)}b .
$$
The formulas follow by summing $\mu(d)$ over divisors and using $\sum_{d\mid b}\mu(d)/d=\varphi(b)/b$. Thus every intermediate even row occurs with a nonzero coefficient on each edge. The final row also occurs on each edge since $2b\beta_b>1$ for odd squarefree $b\ge3$. Indeed $\varphi(b)\ge4$ except at $b=3$, where $\mu(b)=-1$. The parity coefficients in (1) at a leaf pair $i,j$ are
$$
            -1-2q_b-\frac{b+1}{2b}(\eta_i+\eta_j),\quad
                   \eta=e_w-e_z,
$$
which are strictly negative. The coefficients on a root pair $0i$ are
$$
          n-2+(2n-2)q_b+
            \frac{(b+1)(n-2)-2(b-1)}{2b}\eta_i>0 .
$$

Add $b$ to the label of word 0 alone. This is an affine symmetry on divisor tables. It leaves all odd rows fixed and changes the parity on pairs with 0. On these pairs the agreement at $2d$ becomes $A_d-A_{2d}$ since $d$ is odd, with $A_1=1$. All other entries are fixed. The resulting facet has a nonzero coefficient in **every nontrivial divisor row** and is incident to every word. The same rational perturbation argument therefore gives data for which every deletion of a word or a whole nontrivial divisor row restores feasibility. The number of such rows is unbounded, even when all proper projections of either kind are tested exactly.

## 8. Verification

[divisor_face.py](proofs/divisor_face.py) implements the order lists, the inverse, greedy separation, prices and rank checks on actual residues. It computes ranks modulo 31, packing one residue per 16-bit lane. After adding at most 30 multiples of another row, each lane is at most 930. Twice using $2^5\equiv1\bmod31$ reduces the lane to at most 31. The value 31 is then replaced by zero. This proves the stated rank lower bound over the rationals. Only the small examples use these rank checks.

[entry_witness.py](proofs/entry_witness.py) supplies a different explicit construction in which deleting just one scalar entry suffices. See [ENTRY.md](ENTRY.md) for the exact certificates.

~~~sh
python3 -B proofs/divisor_face.py
python3 -B proofs/divisor_face.py --half 60 --count
python3 -B proofs/divisor_face.py --half 6 --orders 2 3
~~~
