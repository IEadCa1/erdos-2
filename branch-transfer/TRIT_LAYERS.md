# A sharp 4/3 bound from ordering the marker masses

The [superadditive estimate](TRIT_CONE.md) applies to any first tree with one trit. It gives the factor $15/11$ for all balanced inputs, including mixtures. Here the exact factor **$4/3$** is proved when unequal masses on incomparable markers are separated as below. The proof is analytic and uses no enumeration.

In particular it gives $4/3$ for a flat $n$-letter alphabet with uniform weights, $n\ge3$, with arbitrary real mixtures allowed. For one-copy **integer** tables we previously used a compression to the five possible row partitions. Arbitrary mixtures can use the three overlapping two-element color sets with half weights. There need not be a partition of the colors at a row. This proof addresses that issue. It concerns the cost inequality, with no new claim about the minimum count of integer reserve copies needed for a given table.

## 1. When replacement by the chain has a linear range

Use $S,T,C,r$ and the original cost from Section 1 of [the cone note](TRIT_CONE.md). Thus $r_v$ is the prescribed mass of paths containing marker $v$, and $T$ has the required individual and mixed masses. For some $\kappa>0$ suppose that whenever two incomparable markers have different masses, the greater is at least $1+\kappa$ times the smaller. If the smaller value is zero this condition is automatic.

**Theorem.** If $\kappa\ge3/2$, then
$$
        3\big(f(T)-f(S)\big)\le4\big(f(C)-f(S)\big).                 \tag{1}
$$
The coefficient is attained on uniform flat alphabets of size at least three. It is also attained for uniform positive paths in a regular leveled tree with at least three leaves whose branching numbers **after the first level** are all at least three. The first branching number may be two.

For the upper bound use the normalization of Section 2 of the cone note. In particular $H$ is a nonnegative modular row cost and $F_i,G_i$ are the chain integrals on the singleton color $i$ and on the pair missing $i$. They are nonnegative and superadditive, and satisfy
$$
 F_i+G_i\le H,\qquad F_j+F_k\le G_i,\qquad G_j+G_k\le H+F_i          \tag{2}
$$
at each vector, with $i,j,k$ all different. We now exploit a property of actual chain integrals.

For any one of the functions $F$ put
$$
                    \widehat F(v)=\lim_{t\downarrow0}
                           \frac{F(r+t v)-F(r)}t .
$$
The limit exists. For every ordering of markers by descending masses, the chain integral is linear on the region with that ordering. Indeed it is a sum of successive differences of masses times costs at successive initial segments, including the root at the start. At a tie the intervening segment has weight zero. For small positive $t$ order by $r$ first, using $v$ to break ties. The same observations apply to $G$. Clearly $\widehat H=H$.

These derivatives have three useful properties.
$$
 \begin{aligned}
   \widehat F(v)&\ge F(v),\\
   \widehat F(v+w)&\ge\widehat F(v)+\widehat F(w),\\
   \widehat F(r+v)&=F(r)+\widehat F(v).
 \end{aligned}                                                       \tag{3}
$$
The first follows by superadditivity and homogeneity. The second follows by concavity of $F$ applied to the midpoint of $r+2tv$ and $r+2tw$. For the third, factor out $1+t$ in $r+t(r+v)$.

For every feasible vector with $0\le v\le r$ coordinate by coordinate, the entire segment from $r$ to $r+\kappa v$ stays in the chosen order. Comparable markers cannot change order. For incomparable ones with $r_x>r_y$, the mass at $y$ goes no higher than $(1+\kappa)r_y\le r_x$. Ties at $r$ split according to $v$ throughout. Hence
$$
                     F(r+\kappa v)=F(r)+\kappa\widehat F(v).        \tag{4}
$$
The equality also holds at the endpoint, which may have additional ties. In a uniform tree the ratio between the masses at successive nonroot levels is the branching number of the earlier level. This explains the hypotheses of the theorem.

## 2. Two estimates of the same sum

Use $U,A_i,B_i,D,S_i,V$ from Section 3 of the cone note. In particular $r=D+U$ and
$$
       D=A_i+S_i,\qquad
       S_i=A_j+B_k=A_k+B_j,\qquad
       V=B_i+S_i,\qquad
       r+B_i=V+A_i+U.                                               \tag{5}
$$
All vectors on which we use (4), namely $B_k$ and $S_i$, lie between zero and $r$. Write
$$
 \begin{gathered}
   R=H(r),\quad C_0=H(U),\quad A=\sum_iH(A_i),\quad
   X=\sum_i F_i(B_i),\quad Y=\sum_iG_i(A_i),\\
   P=\sum_iF_i(r),\qquad Q=\sum_iG_i(r),\qquad
   s=Q-2P,\quad t=3R+P-2Q .
 \end{gathered}
$$
The last two numbers are nonnegative by (2), and $2s+t=3(R-P)$. In particular $R\ge P$. Define
$$
        Z=\sum_i\widehat F_i(S_i),\quad
        v=\tfrac12\sum_{i\ne j}\widehat F_i(B_j),\quad
        u=\tfrac12\sum_{i\ne j}\widehat G_i(B_j).
$$

The first bound for $Z$ follows from the original comparison at each $S_i$, as in the proof of $d_2\ge0$ in the cone note. Explicitly,
$$
 G_j(S_i)\ge G_j(A_j)+G_j(B_k)\ge G_j(A_j)+F_k(B_k),
$$
and similarly for $G_k(S_i)$. Use (2) and $\widehat F_i(S_i)\ge F_i(S_i)$. This gives
$$
                  Z\ge Z_0:=2(X+Y)-3(R-C_0)+A.                     \tag{6}
$$
In particular the $R$ in our notation includes the full-color part.

For a second bound apply the last inequality of (2) to $r+\kappa S_i$. Use (4), sum over $i$, and keep the slack at $r$. In (5) the two first ideals in each sum give
$$
 \widehat G_j(S_i)\ge G_j(A_j)+\widehat G_j(B_k),
 \qquad
 \widehat G_k(S_i)\ge G_k(A_k)+\widehat G_k(B_j).
$$
Consequently
$$
             Z\ge 2Y+2u-3(R-C_0)+A-t/\kappa.                       \tag{7}
$$
For every ordered pair $i\ne k$ apply $G_i\ge F_j+F_k$ to $r+\kappa B_k$, where $j$ is the third color. Sum over the six ordered pairs and divide by two. Each slack $G_i(r)-F_j(r)-F_k(r)$ occurs twice before division. Thus
$$
              u\ge v+\sum_k\widehat F_k(B_k)-s/\kappa
                           \ge v+X-s/\kappa.
$$
Returning to (7) proves
$$
                     Z\ge Z_0+2v-3(R-P)/\kappa.                    \tag{8}
$$

## 3. Eliminate the off-diagonal terms

For $i\ne j$ the last identity in (5) and (3) give
$$
 F_i(r)+\widehat F_i(B_j)=\widehat F_i(r+B_j)
      \ge \widehat F_i(V)\ge F_i(B_i)+\widehat F_i(S_i).
$$
All dropped terms are nonnegative by (3). Averaging over $j$ and summing over $i$ gives $P+v\ge X+Z$. The mean of (6) and (8) cancels the off-diagonal sum $v$ exactly. After rearrangement,
$$
 \boxed{\quad
    3(X+Y+C_0)\le4R-(A-Y)-
           \left(1-\frac{3}{2\kappa}\right)(R-P).
 \quad}                                                             \tag{9}
$$
As $A\ge Y$ and $R\ge P$, this proves (1) whenever $\kappa\ge3/2$. The lower example uses the four moves on three selected terminal leaves from [Section 2 of the sorting note](UNFINISHED_SORTS.md). One can use all other leaves untouched, or ignore all markers except the selected three. At the target these leaves occur together only in the deepest full level, with the same multiplicity as each original path. This proves sharpness on the stated uniform examples.

The same algebra gives an input-dependent improvement even with smaller separations. For a regular binary tree one can always take $\kappa=1$. In (9) the last term then costs $(R-P)/2$. The $4/3$ conclusion follows in particular when $2(A-Y)\ge R-P$. The [unconditional estimate](TRIT_CONE.md) continues to hold with no separation requirement. For a single copy on the binary tree of depth two the earlier finite theorem remains sharper.


## 4. A different way to get the sharp bound with one exception

There is also an input test with **no ratio requirement**. Say a singleton vector $B_j$ respects the order at $r$ if $r_p>r_q$ implies $(B_j)_p\ge(B_j)_q$ for markers $p,q$. Ties at $r$ can be resolved using $B_j$. In this case $\widehat F_i(B_j)=F_i(B_j)$ for all $i$. This follows by using a common ordering to compute both integrals.

**Corollary.** If at least two of the three singleton vectors respect the order, (1) holds. In fact
$$
          3(X+Y+C_0)\le 4R-(A-Y)-(R-P).
$$
One can test this from the frequencies alone. For the uniform tree modulo four, each of the two relevant vectors must have its largest leaf entry no greater than its smaller parity entry. The third vector is unrestricted.

To see this, keep both terms of $G_j(B_k)\ge F_i(B_k)+F_k(B_k)$ in the proof of (6). With $W=\sum_i\sum_{j\ne i}F_i(B_j)$ one gets $Z\ge Z_0+W$. For each $i$ choose an order-respecting $j\ne i$. By the first display in Section 3,
$$
   F_i(r)+F_i(B_j)\ \ge\ F_i(B_i)+\widehat F_i(S_i).
$$
The three chosen terms are distinct summands of $W$, even if some indices $j$ repeat. All remaining terms are nonnegative. Hence $P+W\ge X+Z$ and $P\ge X+Z_0$, proving the claim.

The exception can occur in an actual partial sort. Start from the uniform mod-four table. At residue 0 merge colors 1 and 2, and at residue 2 merge colors 1 and 3, leaving the other cells alone. In the singleton vector for color 1, the even entry is zero but an odd leaf still has mass one. The other two vectors each omit just one leaf, so their smaller parity entry and their largest leaf entry are both one.

## 5. Local checks

~~~sh
python3 -B proofs/trit_cone.py
python3 -B proofs/trit_layers.py
lean -DwarningAsError=true lean/TritCone.lean
lean -DwarningAsError=true lean/TritLayers.lean
~~~

The [rational tests](logs/trit-layers.log) cover the two estimates, the one-exception argument and a switch of ordering in a binary tree. The [Lean file](lean/TritLayers.lean) checks the order comparison and scalar eliminations. The chain representation and its application to the original costs are mathematical arguments. These estimates are independent of the numerical certificate for the minimum modulus.
