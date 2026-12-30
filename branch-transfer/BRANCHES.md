# More than two residues in each parity class

A weight test in polynomial time and a family of facets for moduli $2b$. This is the extension of the weighted inequalities in [ANCHOR.md](ANCHOR.md) to arbitrary $b\ge2$. In particular $b=4$ compares parity with a full residue modulo 8, and $b=6$ compares parity with a full residue modulo 12. Agreement on an intermediate modulus is not assumed.

For one distinguished word 0 and $n$ leaves, let $A$ and $B$ be the equality probabilities modulo 2 and modulo $2b$. We work with the projected convex hull of the two rows on all pairs, without fixing individual distributions. The underlying edge model is the complete-graph two-level partition model discussed in [the comparison with Fairbrother, Letchford and Briggs](ANCHOR.md#6-relation-to-two-level-graph-partitioning).

## 1. Weighted inequalities

Write $x_i,m_i,R_{ij},Q_{ij}$ as in Section 2 of the anchor note. Thus $x_i$ is the probability of being on the parity opposite 0 and $m_i$ is the probability of sharing its parity but missing its residue. The pair quantities $R,Q$ refer to two opposite leaves and two leaves of 0's parity, respectively. Put
$$
  P_{ij}=b(B_{ij}-Q_{ij})-R_{ij}+b(m_i+m_j),\qquad
  L_i=(b-1)x_i+\sum_{j\ne i}P_{ij},\qquad F_a=\sum_i a_i L_i .         \tag{1}
$$
The sum in $L_i$ is over other leaves only. These definitions at $b=2$ are precisely (3) of the anchor note.

Consider an actual tuple and subtract the residue of word 0. On the odd side put the leaves into classes $J_1,\ldots,J_b$, with counts $s_1,\ldots,s_b$ and $K=\sum_j s_j$. Write $h$ for the number of nonzero even leaves. Then
$$
 L_i=\begin{cases}
        b s_j-K+b h,& i\in J_j,\\
        0,&\text{residue zero},\\
        bK+b(h-1)+b(h_i-1),&\text{nonzero even residue of multiplicity }h_i.
     \end{cases}                                                    \tag{2}
$$
Indeed two odd leaves contribute $b$ times the equality indicator minus one. An odd leaf and a nonzero even leaf contribute $b$. Two nonzero even leaves contribute $b$ times one plus their equality indicator. All other pairs contribute zero.

The following test is exact. A negative weight is ruled out by making that leaf alone odd. For nonnegative weights all even leaves can be set to zero at a minimum by (2). It is necessary and sufficient to test
$$
             \sum_{j=1}^b (b s_j-K)\sum_{i\in J_j}a_i\ge0            \tag{3}
$$
over disjoint classes, allowing unused leaves. The constant term is included in the definition of $F_a$ in agreement coordinates.

## 2. An exact separation procedure

Sort $a$ in increasing order. At a fixed $K$ and fixed counts, the coefficients in (3) are $b s_j-K$ repeated $s_j$ times, together with $n-K$ zeros. The minimum is attained by sorting the coefficients in the reverse order to the weights, by a pairwise exchange. Thus some minimum is a sequence of consecutive nonempty bins and a single unused block. One may minimize over arbitrary orders of these blocks. Each order represents a legal choice and at least one minimizing order is present.

For each $K$ let a state $(r,t,f)$ have used $r$ nonempty bins, $t$ leaves assigned to a bin, and the unused block if $f=1$. Start at $(0,0,0)$. Put $l=t+f(n-K)$ and $P_j=\sum_{i\le j}a_i$ in sorted order. A bin of size $s\in[1,K-t]$ moves to $(r+1,t+s,f)$ at cost
$$
                    (bs-K)(P_{l+s}-P_l).
$$
One may also move from $f=0$ to $f=1$ for free. End at $t=K$, $f=1$, $r\le b$. Traceback gives actual residues and permits a direct test of the reported minimum. The complexity for all $K$ is $O(bn^3)$ arithmetic operations and $O(bn)$ working space. The program also caps the number of nonempty bins at $K$.

It can be unsafe to test only the most even distribution of each total $K$. With $b=6$, use three weights 27, eight weights 47 and one weight 82. For every $0\le K\le12$, counts differing by at most one pass (3) in all orders. But place the three lightest leaves together, the heaviest by itself, and use four pairs for the rest. The value is $6(81-82)=-6$.

## 3. All supporting forms through a specified face

Suppose $n\ge2b+1$. The convex hull is full-dimensional in $n(n+1)$ coordinates. Equivalently use $x,m,R,P$ as affine coordinates. They recover the two original rows by successive substitution. The all-zero tuple gives the origin. A single nonzero even residue or a single odd one gives the two individual coordinate directions. With just leaves $i,j$ odd, $R_{ij}=1$ and $P_{ij}$ is either $b-1$ or $-1$. All other pair coordinates vanish. Thus every pair contributes two independent directions.

We claim that the complete cone of inequalities through the face $F_{\mathbf1}=0$ consists of (1) with weights satisfying (3) and nonnegativity. The inclusion of these forms follows from (2). On the odd side the unweighted contribution without even deviations is
$$
             V=b\sum_j s_j^2-K^2=\sum_{i<j}(s_i-s_j)^2 .            \tag{4}
$$
If $F_{\mathbf1}=0$, either all $b$ bins are equally populated and $h=0$, or $K=0$ and at most one leaf is nonzero. Thus every $L_i$ vanishes.

Conversely let a form vanish on this face. The origin and the single nonzero even cases remove the constant and $m$ terms. Write what remains as $(b-1)a\cdot x+d\cdot R+c\cdot P$. Exactly $b$ odd leaves occupying different bins give
$$
           \sum_{i<j,\ i,j\in U}(a_i+a_j+d_{ij}-c_{ij})=0
                     \qquad (|U|=b).
$$
An edge array with zero sums on all such subsets is zero when $n\ge b+2$. In fact, compare two subsets differing only by swapping $i,j$. The differences of their edge entries to every other leaf sum to zero over any $b-1$ of those leaves. Swapping one more element makes the differences all equal, hence zero. The original entries are therefore constant and that constant vanishes.

The form now equals $F_a+\sum d_{ij}(R_{ij}+P_{ij})$. Use $2b$ odd leaves, two per bin. Only same-bin pairs contribute to this last sum, each with factor $b$. The sum of $d$ over every matching of size $b$ must vanish. Compare $ij$ and $ik$ with the same $b-1$ disjoint other pairs avoiding $i,j,k$, possible since $n\ge2b+1$. This makes all $d$ equal and hence zero. This proves the claim, including that the above face has codimension $n$.

## 4. Explicit facets for every arity

Let $e_z$ denote a coordinate unit vector. For $n\ge2b+1$ the choices $\mathbf1\pm e_z$ give facets. If $b\ge3$ there are also the following $n(n-1)$ facets, one per ordered pair of distinct leaves:
$$
                 a=\mathbf1+\frac{b-1}{b}(e_w-e_z).                 \tag{5}
$$
In particular there are at least $n(n+1)$ distinct facets through the indicated face for $b\ge3$.

For the first two choices, $V$ in (4) dominates each $|b s_i-K|$. Indeed $b s_i-K=\sum_j(s_i-s_j)$ and every integer difference has absolute value at most its square. For (5) the decrease from $V$ is at most $(b-1)D$, where $D=\max s_i-\min s_i$. This also covers unused leaves, whose coefficient zero lies in the same interval. If $D=1$, (4) is at least $b-1$ since the two sizes occur $r,b-r$ times. For $D\ge2$ the two extreme bins contribute $D^2$ between them. Each other bin contributes at least $D^2/2$ to these two. Thus $V\ge bD^2/2\ge(b-1)D$. The case $D=0$ is immediate.

For the facet assertion use Section 3. Any further tight form must be $F_{a'}$. Work always with $h=0$.

* At $\mathbf1-e_z$ make only $z$ odd to force $a'_z=0$. Then use $K=b+1$ with $z,i$ together and $b-1$ other singletons. Equality forces $(b-1)a'_i$ to equal the sum of any $b-1$ other ordinary weights. They are all equal.
* At $\mathbf1+e_z$ take $K=2b-1$ with $z$ the only singleton and the rest in pairs. Any $2b-2$ ordinary weights must sum to $(b-1)a'_z$. Thus they are constant and $a'_z$ is twice that constant.
* At (5) use $K=b+1$ with the double bin $z,i$, and $w$ one of the singletons. Exchanging singletons different from $w$ shows that all ordinary weights other than $z,w$ equal one constant $c$. This uses $b-2\ge1$. The same equality then gives $a'_w=c+(b-1)a'_z$. Use $K=2b-1$ with $w$ the singleton and $z$ in a double bin. Now $a'_z+(2b-3)c=(b-1)a'_w$, hence $a'_z=c/b$ and $a'_w=(2b-1)c/b$.

In each case the displayed assignment is tight by (2), and the only affine forms vanishing on all the specified tuples are proportional. This proves the codimension-one assertions. At $b=2$ (5) is already an average of the first two types. The exact $2n$ result in the binary case is proved in [ANCHOR.md](ANCHOR.md).

## 5. Reproduction

[branch_cone.py](proofs/branch_cone.py) runs the exact recurrence, reconstructs violating words and checks the formulas at small arities against direct enumeration. Independent rank tests reduce actual tight rows modulo 1009. The general facet statement follows from the proof above.

~~~sh
python3 -B proofs/branch_cone.py
python3 -B proofs/branch_cone.py --children 3 --weights 1 5 3 3 3 3 3
python3 -B proofs/branch_cone.py --children 6 --weights 27 27 27 47 47 47 47 47 47 47 47 82
~~~

An explicit counterexample to a weight proposal is a deterministic tuple of residues. These calculations address admissible two-row data. They do not assume a lift to all levels at once or a realization by a distinct covering system.
