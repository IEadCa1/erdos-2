# Sharp mixed tests at 36, 60 and 72

The set of retained depths at each prime runs from zero through its exponent in the indicated modulus. In particular the grid at 36 has three binary cutoffs and three ternary cutoffs. There are nine observations, one for every divisor of 36. Each is the total nested-minus-real loss on a restricted list. The common-column convention and the precise hypotheses on the allowed cost functions are in [IDEAL_LOSSES.md](IDEAL_LOSSES.md).

The following finite descriptions are exact under those hypotheses. They require only integer arithmetic and comparisons of rational numbers. The cost functions used as realizations are more general than the particular continuations in the bound for covering systems.

| Modulus | Axes | Losses | Variables on ideals | Local submodular inequalities | Extreme rays | Facets |
|---|---|---:|---:|---:|---:|---:|
| 36 | $2^2,3^2$ | 9 | 350 | 1,150 | 19 | 23 |
| 60 | $2^2,3,5$ | 12 | 240 | 520 | 49 | 30 |
| 72 | $2^3,3^2$ | 12 | 2,310 | 12,315 | 34 | 58 |

## 1. One inequality that needs all three levels on both axes

At 36 write $L_{ij}$ for the loss at binary cutoff $i$ and ternary cutoff $j$. Then
$$
        \boxed{48 L_{21}+18 L_{12}
                        \ \ge\ 36 L_{11}+9 L_{02}+8 L_{20}.}        \tag{1}
$$
There is a short proof. Let $D_j$ be the value of the ideal function on the two complete parity nodes with the other axis a path of depth $j$. Similarly let $T_i$ denote the value on the three complete trit nodes, with a binary path of depth $i$. Denote by $Z$ the value with both those levels complete. By adding children as in (6) of [CHAIN_AND_TRIT.md](CHAIN_AND_TRIT.md),
$$
 \begin{aligned}
  D_1&\ge4(L_{11}-L_{21}), &D_2&\le2L_{12}-L_{02},\\
  Z&\ge9(D_1-D_2), &Z&\ge4(T_1-T_2),\\
  Z&\le 2T_1, &T_2&\le3L_{21}-2L_{20}.
 \end{aligned}
$$
The inequality $Z\le 2T_1$ drops a nonnegative term at the empty binary ideal. The two bounds involving $T_1$ give $Z\le4T_2$. Combining the bounds on $Z$ proves (1). In particular (1) belongs to a family where both branching numbers can change. For regular branching $b,c$ on the first and second axes the same proof gives
$$
 c^2\!\left[b^2(L_{11}-L_{21})-bL_{12}+(b-1)L_{02}\right]
                \le \frac{b^2}{b-1}\big(cL_{21}-(c-1)L_{20}\big).
$$

The following table passes all three choices of two rows and all three choices of two columns. Rows index binary depths in order and columns index ternary depths.
$$
                           \begin{pmatrix}
                              0&0&8\\
                              0&12&12\\
                              9&6&8
                           \end{pmatrix} .
$$
For the two-slice tests use the exact criterion in the chain note. It applies to two nonconsecutive cutoffs on the second axis as well. In fact at a fixed ideal on the first axis the path values in the second tree satisfy (6) there, giving $L_{\rm high}\ge(1-1/q)L_{\rm low}$ between the two selected depths. Conversely, require a common lower prefix on that axis and use the next digit for the mask in (5). This realizes both cutoffs after a common rescaling.

On the displayed array the left side of (1) is 504 and the right side is 576. This proves that no family of inequalities confined to two rows or to two columns can characterize the joint table. The integer certificate below further proves that (1) defines a facet.

## 2. A realization from any upper set of depths

This construction works on any finite product grid. Write $\mathcal U$ for a nonempty upper set of depth tuples. Let $j_i$ be the **least** value of the $i$th coordinate on that set. The tuple $\mathbf j$ need not itself lie in the set. For uniform branching $b_i$ and last depth $d_i$, define
$$
      P_{\mathcal U}(\mathbf e)=
         \mathbf1_{\mathbf e\in\mathcal U}
         \prod_{\{i:e_i=j_i<d_i\}}\frac{b_i}{b_i-1}.                 \tag{2}
$$
For nonuniform branching use the digit immediately following $j_i$ in its factor. The value at the final tuple is one.

For a tuple of ideals, sum over one node $v_i$ at depth $j_i$ in each ideal, including the root at $j_i=0$. At the last level give each such node weight one. Otherwise use
$$
                    w_i(v_i)=\frac{b_i-\#\text{present children of }v_i}{b_i-1}.
$$
Let $t_i$ be the greatest depth reached in that ideal below $v_i$, allowing $t_i=j_i$. Charge the product of the weights exactly when $\mathbf t\in\mathcal U$.

This function is nonnegative. To test submodularity fix every ideal but one, as well as the selected nodes in the fixed ideals. The remaining condition is a single lower threshold on $t_i$, possibly empty or automatic. We have exactly the modular node sum or its thresholded version from the construction in Section 3 of the chain note. Thus the function is separately submodular. On path ideals it gives (2). The general ideal theorem realizes the profile. Distinct upper sets give distinct supports.

For the three specific grids in the table, the following calculation proves that (2) lists **every** extreme ray up to scaling. Section 2 alone proves the construction on other grids, without a completeness assertion there.

## 3. Checking sufficiency of the list and all supporting inequalities

Use [ideal_system.py](proofs/ideal_system.py). The variables are the values on tuples of automorphism classes of ideals. An ideal type in one tree is a sorted list of its child types, using zero for an absent child and one plus a subtree index for a present one. To generate a local inequality of type (3) in the ideal note, place the two insertions in distinct children or put them in a single present child and recurse. The independent labelled-ideal test compares the entire resulting list of moves and inequalities on the trees used here.

For each facet normal $a$, the certificate supplies nonnegative rational multipliers on these local inequalities. Starting with $a$ on the path entries and zero elsewhere, subtract the prescribed inequalities and require every residual coefficient to be nonnegative. This proves $a\cdot L\ge0$ for the projection of every admissible ideal function. The files [mod36.json](proofs/mod36.json), [mod60.json](proofs/mod60.json) and [mod72.json](proofs/mod72.json) contain the normals and multipliers in that order. The latter are proposals. Their signs, indices and the final identity are checked without the search software.

It remains to show that there are no other rays in the nonnegative cone cut out by the displayed inequalities. [grid_rays.py](proofs/grid_rays.py) starts with the coordinate rays of the nonnegative orthant. At each additional halfspace it keeps all old rays on the retained side and on the boundary. For each pair of opposite signs spanning a two-dimensional face it intersects this face with the boundary by a positive integer combination of the old rays and divides by the common divisor.

For clarity, intersect the cone with the affine hyperplane where the sum of coordinates is one. A new vertex in a cut of this bounded polytope must lie on an old edge. In a face of dimension two or more the boundary leaves at least one line through any relative interior point. The smallest old face containing two vertices is the intersection of their common tight inequalities with the old polytope. It is an edge exactly when no third vertex is on all those same tight inequalities. This justifies the incidence test used in the enumeration, including when some inequalities are redundant.

The program compares the entire resulting list with the lifted upper sets from (2). It checks full rank on the ray list and rank one less on every tight sublist of a proposed facet. Since the cone is full dimensional, every facet of this finite intersection is supported by one of its defining inequalities. The coordinate halfspaces were retained during enumeration only for convenience. To check that none contribute a missing facet one can test their tight ranks as well, as done by the verifier.

The largest list during intersection had 23, 67 and 98 rays respectively. The three facet lists use 413, 173 and 2912 nonzero local multipliers. The tests construct and verify 96,950 ideal entries in the realizations. The outcomes are in [the log](logs/grid-rays.log).

~~~sh
python3 -B proofs/ideal_system.py
python3 -B proofs/grid_rays.py
python3 -B proofs/grid_rays.py --list 36
~~~

The list command prints the tuple order before the nonnegative linear forms and the primitive integer generators. To optimize any linear payment per unit of final loss, divide each generator by its last entry and maximize the payment over this finite list. All such entries are positive.
