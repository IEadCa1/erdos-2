# A sharp obstruction to upper-set decompositions at 420

The loss cone in [FOUR_FLAGS.md](FOUR_FLAGS.md) has a short test on every Boolean grid of optional digits. Here we use that theorem in the opposite direction. We describe generating rays and show why several small examples give a misleading guide to the larger problem.

**Results.** On the modulus $420=4\cdot3\cdot5\cdot7$ the loss cone in the general rearrangement model has 120 facets and **1,489 extreme rays**. Of these, 886 come from the upper sets of [GRID_LOSSES.md](GRID_LOSSES.md). The remaining 603 have a different form. We give one of them without using the enumeration and prove a sharp distinction between the two families. The full incidence table persists if the three optional digits have arbitrary branching numbers and the main digit pair has branchings $2,q$ for any integer $q\ge2$.

These results concern the simultaneous losses from one fixed collection of columns. They give exact tools for deciding which tests can be charged together in an argument with an increasing, increasing-differences cost. The realization class includes an auxiliary binary coordinate. No assertion is made that arbitrary feasible profiles are realized by a particular covering-system continuation.

## 1. A ray with a short proof

Use the normalized rows $(A_S,B_S,C_S)$ of the mod-four test, with the three optional digits denoted by $a,b,c$. The physical loss row is this row times $\prod_{p\in S}(1-1/p)$ when the digits have prime branchings $p$.

| Subset | Normalized mod-four row | Normalized row at $2,q$ |
|:---|:---|:---|
| $\varnothing$ | $(0,0,0)$ | $(0,0,0)$ |
| $a$ | $(0,2,1)$ | $(0,q,q-1)$ |
| $b$ | $(0,2,2)$ | $(0,q,q)$ |
| $ab$ | $(0,2,2)$ | $(0,q,q)$ |
| $c$ | $(0,0,0)$ | $(0,0,0)$ |
| $ac$ | $(0,2,1)$ | $(0,q,q-1)$ |
| $bc$ | $(4,2,2)$ | $(2q,q,q)$ |
| $abc$ | $(4,4,3)$ | $(2q,2q,2q-1)$ |

**Feasibility.** The table is ordered and $A\le2B$. In the displayed order, use the following values in (3) of the mod-four test.
$$
\begin{array}{c|rrrrrrrr}
     &\varnothing&a&b&ab&c&ac&bc&abc\\ \hline
 D   &0&2q&0&2q&0&2q&0&2q\\
 F   &0&0&q&q&0&0&q&q\\
 J   &0&2q-2&0&2q-2&0&2q-2&0&2q-2
\end{array}
$$
For example the right side $D+2(C-B)$ is $2q-2$ at $a,ac,abc$, $2q$ at $ab$, and zero elsewhere. This constructs the table by the proof of that theorem.

**Extremality.** A nonnegative sum producing the table must satisfy every tight inequality on each summand. A summand has zero in the same zero entries. All equalities in the order on comparable rows remain. Write $v$ for the resulting common $B$ value at $a,b,ab,ac,bc$. The tight equations at $bc$ imply $A_{bc}=A_{abc}=2v$ and $C_b=C_{ab}=C_{bc}=v$. The local depth inequality at $a$ gives $C_a=C_{ac}=(1-1/q)v$. The inequality $2q(B_a-C_a)\le2B_{abc}-A_{abc}$ is tight, so $B_{abc}=2v$. The local depth inequality at $abc$ determines $C_{abc}=(2-1/q)v$. Hence all summands are proportional.

One may add further optional digits by letting the normalized rows ignore them. The equalities in the new directions force each summand to ignore them as well.

## 2. What the upper-set family would require

At normalized units an upper-set ray has the following form up to a positive scalar. For each optional subset allow a suffix of the three main depths, possibly empty. The suffix can only grow as optional digits are added. Take the same vector on every suffix, setting entries before it to zero. The three possible vectors, determined by the first active main depth over all subsets, are
$$
                   (2,1,1),\qquad(0,q,q-1),\qquad(0,0,1).           \tag{1}
$$
The normalization of each optional digit makes its remaining multiplier constant throughout the active part of the upper set.

In any nonnegative mixture of these rays let $d_S$ be the contribution to $B_S$ from the second type. Both $d$ and $B-d$ are nondecreasing. Directly from (1),
$$
          q(B_S-C_S)\le d_S\le B_S-A_S/2.                            \tag{2}
$$
Indeed the contribution to $C$ from the second type is at least $(1-1/q)d$, and that from the first type at least $B-d$. All of $A$ comes from the first type.

Applying (2) at $a$ and $bc$, and using the two monotonicities along $a\subset ab\supset b\subset bc$, gives
$$
    q(B_a-C_a)\le d_a\le d_{ab}
       \le d_b+B_{ab}-B_b\le B_{bc}-A_{bc}/2+B_{ab}-B_b .            \tag{3}
$$
In the example this would require $q\le0$. Thus a linear price that is nonpositive on the entire upper-set family can be positive on a feasible loss. At $q=2$ these are the first two binary digits and three optional single digits. With at most two optional digits the upper-set description does suffice by the single-chain result, the chain with one additional digit, and the mod-60 computation. The choice of the optional branching numbers is immaterial after normalization.

## 3. How much can (3) fail?

Let $\Omega$ be the set of all optional digits. For any two subsets $X,Y$, any $V$ containing both, and any $U$ containing $Y$, put
$$
 \Theta=q(B_X-C_X)-(B_V-B_Y)-(B_U-A_U/2).
$$
Then every feasible loss table satisfies the sharp bound
$$
            \boxed{\displaystyle (2q-1)\Theta\le q C_\Omega.}       \tag{4}
$$
Write $d=q(B_X-C_X)$ and $a_0=A_U/2$. We have $\Theta\le d$ by nonnegativity of the two subtractions. Also $\Theta\le a_0$ by $d\le B_X\le B_V$ and $B_Y\le B_U$. The earlier necessary comparison gives $d\le B_\Omega-A_\Omega/2$. Hence
$$
      C_\Omega\ge(1-1/q)B_\Omega+A_\Omega/(2q)
                      \ge (1-1/q)d+a_0\ge (2-1/q)\Theta .
$$
Taking $X=a$, $Y=b$, $V=ab$, $U=bc$ gives equality in the displayed example. At $q=2$ the exact maximum of $\Theta/C_\Omega$ is $2/3$, whereas its maximum on the upper-set family is zero. In this example the unscaled complete loss at $420$ is $3\cdot(2/3)(4/5)(6/7)=48/35$. Normalization matters when using prices on the original units.

This proof also covers a longer path $X=X_0,X_1,\ldots,X_m=Y$. For $V_i\supseteq X_{i-1}\cup X_i$ replace the first subtraction by $\sum_i(B_{V_i}-B_{X_i})$. This sum is nonnegative and at least $B_X-B_Y$. These are exactly the two facts used above. For an upper-set mixture the corresponding chain of inequalities (3) still gives $\Theta\le0$.

## 4. Exhaustion at $q=2$

The 24 entries are ordered by subset mask from 0 through 7, with the three depths contiguous. The first optional digit is the low bit. Use the 120 facet rows in Section 6 of [FOUR_FLAGS.md](FOUR_FLAGS.md), in normalized units. The numerical part below uses only integer arithmetic.

Start with the 24 coordinate rays of the nonnegative orthant. Each cut by an additional inequality retains the rays on its nonnegative side and adds one ray from each two-dimensional face spanned by rays of opposite strict signs. This follows by cutting a bounded base of the cone, as in the argument in [GRID_LOSSES.md](GRID_LOSSES.md).

Here is a way to enumerate just the neighbors needed for this step. For each current ray $x$ let $Z(x)$ be the set of current rows with equality there, including the initial coordinate rows. Fix $x$ and for every $y\ne x$ form
$$
                         D_x(y)=Z(x)\setminus Z(y).
$$
The neighbors of $x$ correspond precisely to the inclusion-minimal sets in this list. Indeed the smallest face containing $x,y$ is given by $Z(x)\cap Z(y)$. If some third ray is present, look on a bounded base of that face. It has dimension at least two, and an edge incident to $x$ gives a strictly smaller face, hence a strict subset of $D_x(y)$. On an edge there are just the two vertices. This also excludes repetitions among the minimal sets.

Process these sets in increasing cardinality, retaining just the minimal ones. A new ray needs at least 22 common tight inequalities to come from a two-dimensional face in dimension 24. It therefore suffices to consider sets of size at most $|Z(x)|-22$. Stopping at the largest eligible size among opposite signs is also valid. Smaller sets from **all** signs must be processed before stopping. For each accepted crossing pair take the combination with the two absolute row evaluations interchanged, and divide the coordinates by their common divisor. The new zero set is the common set plus the cut.

The program [flag_intersect.cpp](proofs/flag_intersect.cpp) stores 144 bits in three words. It accepts row coefficients of magnitude at most 64 and checks that the largest primitive coordinate never exceeds $10^9$. Absolute dot products are at most $24\cdot64\cdot10^9$. The sum of the two scaled vectors is calculated in signed 128-bit arithmetic, below $2\cdot24\cdot64\cdot10^{18}$ per entry. The order heuristic uses fewer than $10^5$ active rays at the start of every cut and fits signed 64-bit arithmetic. These range checks can reject an inefficient choice of cut order. Their success does not depend on the signs being strict away from a tolerance.

The supplied order prioritizes the masks $0,3,2,1,6,4,5,7$. Each inequality enters the group of the last mask in it. Within a group prefer the smallest product of the numbers of positive and negative current rays. The peak is 8,111 rays and the final list has 1,489. The Python check compares the sorted output directly with its proposed list, with no duplicated entries allowed.

## 5. From one branching to all branchings

Put $z=q-2$. In [flag_motions.json](proofs/flag_motions.json) each of 350 records contains the two integral vectors $x,v$ of a ray $x+zv$. Permuting the three optional digits gives the proposed list of 1,489 rays. All entries and equalities are on normalized rows, so these permutations need not preserve the three original branching numbers.

The Python verifier checks that at $z=0$ every vector has 23 independent tight rows, and checks the signs of all 178,680 scalar products of moving rays with moving inequalities. Each scalar product is a polynomial of degree at most two. It is identically zero or has positive constant coefficient and nonnegative remaining coefficients. Thus the incidence pattern is unchanged for every $z\ge0$. The last entry is strictly positive throughout.

**Why there can be no new rays.** We give details since checking just a collection of moving rays would give only feasibility. Slice the cone by $C_\Omega=1$. This is a bounded base by the local depth tests and monotonicity. Its dimension is 23. For each nonempty face of the base at $q=2$, average the corresponding normalized candidate vertices at a new $q$. The rows vanishing on the average are precisely the rows containing the old face. The new minimal face containing this point therefore has exactly the old tight set. This defines an inclusion-preserving injection of the old faces into the new faces, also preserving strict inclusions. Its images have the original dimensions, since each old face lies in a complete flag of faces.

For completeness, the graph of complete flags of a convex polytope, changing one proper face at a time, is connected. Subdivide the polytope by choosing a point in the relative interior of each face and coning to the subdivisions on its boundary. The top simplices correspond to the complete flags. Connect interior points of any two top simplices by a polygonal path in the interior in general position, avoiding faces of codimension at least two. Successive top simplices along the path share a facet. For each missing proper face in a flag there is exactly one other completion. The common simplex has codimension one and contains the interior point of the full polytope, so it is shared by exactly two top simplices. Thus the image of the old full flags contains every neighbor of any of its elements. By connectedness it contains every new full flag. In particular there are no missing vertices. This proves the asserted equality of face structures.

Among the rays, the 886 from (1) use the same supports for every $q$. Those starting at depth one add the indicator of their support to the vector when $q$ increases by one. The other upper-set rays are fixed. The remaining rays give 104 orbits under the three optional-digit permutations, seven of size three and 97 of size six. In the chosen scaling 54 have last value $2(q-1)$ and 549 have last value $2q-1$. For the particular inequality in Section 3 with $a,b,ab,bc$ exactly 88 rays attain equality. The verifier checks the unnormalized polynomial identity or strict slack on each moving ray.

## 6. Reproduction

~~~sh
python3 -B proofs/flag_rays.py
python3 -B proofs/flag_rays.py --enumerate
python3 -B proofs/flag_rays.py --q 2 --bases 3 5 7 --ray 10
~~~

The first command checks the proposed rays, the algebra in $q$ and their incidence. The second also recomputes the entire list at $q=2$, the part required for the completeness claim. It needs a C++17 compiler with signed 128-bit integers, by default g++ or the executable specified by CXX. See [the log](logs/flag-rays.log). The third shows one example normalized by the actual complete loss. For signed objectives supply 24 rational numbers after the option «--fees» in the same subset order. The maximum is attained on a single listed ray. The membership test itself needs neither the list of rays nor a compiler.
