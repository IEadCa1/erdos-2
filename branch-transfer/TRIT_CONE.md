# A uniform 15/11 bound for one trit, including mixtures

The [previous construction](PARTITION_ROWS.md) gives an exact $4/3$ worst cost factor on a flat alphabet of size at least three and a trit when the input has the cross counts of **one** integer table. It also gives $4/3$ on the mod-four tree against a trit with the same proviso. Its general estimate for mixtures and deeper trees is two. Here we reduce two to **$15/11$** by a short sequence of inequalities. The new bound holds at arbitrary multiplicity, including fractional mixtures. No enumeration of ideals is needed.

We also give the exact obstruction to improving this proof if we keep only the superadditive comparisons used below. It leaves a gap of $1/33$ for actual trees. The two claims about sharpness must be distinguished.

## 1. Statement

Let the first coordinate be any finite rooted tree, with the root implicit and the nonroot nodes used as markers. A first ideal is closed under taking nonroot ancestors. The second coordinate is a subset of the three colors $1,2,3$. Take nonnegative real weights on the full paths to leaves of the first tree. At each singleton color take the same path measure. Their sum, with the respective colors attached, is $S$.

Replace the paths by their unique chain distribution with the same total and marker masses. Combine this with two empty color sets and one full color set to get $C$. A nonnegative measure $T$ on pairs of ideals is balanced if its total, marker masses and all mixed masses of one marker and one color equal those of $S$. For a cost $f$ use $f(T)$ for its integral.

**Theorem.** For every real-valued $f$ separately supermodular under unions and intersections on these two coordinates,
$$
 \boxed{\qquad 11\big(f(T)-f(S)\big)\ \le\ 15\big(f(C)-f(S)\big).\qquad}       \tag{1}
$$
In particular this works when cells from many copies of an initial table can be freely mixed in sorting. The cost factor is valid for every number of leaves. Even on the mod-four by mod-three lattice it is important that the one-copy classification does not assume this stronger input model.

For example, suppose a selected first pass has created empty pairs of mass $c$ and we now change the real cost $R$ to the nested cost $N$. Put $D=N-R\ge0$. If the selected masses $w$ came from $S$, include any untouched part of $S$ in $T$. As in Section 1 of [the partial sorting note](UNFINISHED_SORTS.md),
$$
                cD(O)\le w\cdot D+\tfrac{15}{11}\big(N(C)-N(S)\big).
$$
If a full schedule is given, the same argument with the scheduled endpoint saves the factor. The statement here requires no schedule for the second pass.

## 2. Remove costs already determined by the marginals

A row mass vector $v$ lists total mass at the root and marker masses at the other vertices. It is feasible precisely when its entries are nonnegative and do not increase down the tree. Call this cone $\mathcal K$. The chain at $v$ puts, at threshold $t\in(0,v_{\rm root}]$, all markers $u$ with $v_u\ge t$ into the ideal. It maximizes the integral of a supermodular function at these masses, as in Section 3 of [the tree and digit note](TREE_DIGIT.md). Write $r$ for the mass vector of the given path measure.

For every single color $i$ choose the modular **lower** function $M_i$ for $f(\cdot,\{i\})$ that agrees on paths, including paths ending at internal nodes. It is obtained by charging the increment at each vertex after its ancestors alone. Supermodularity bounds these increments from below when we build any ideal. Include the initial value at the empty ideal.

For the empty and full color sets choose modular **upper** functions $U_0,U_*$ agreeing on the chain at $r$. Order the markers by decreasing mass, with ancestors first at ties. Charge the increment after all preceding markers. The same order works on every ideal and gives equality along the chain.

At a set $Y$ of colors subtract the following function, modular in both coordinates:
$$
                    \sum_{i\in Y} M_i+(1-|Y|)U_0.
$$
Its integral is identical on every balanced measure. We use the normalized $f$ from now on. Define the modular function
$$
                      H=U_*+2U_0-\sum_i M_i.
$$
At every ideal we now have $f_0\le0$, $f_i\ge0$ and $f_*\le H$, with subscripts for the empty, singleton and full color sets. Denote the costs at pairs missing $i$ by $g_i$. Applying separate supermodularity on the trit gives, for distinct $i,j,k$,
$$
 \begin{aligned}
             f_i+g_i&\le H,\\
             f_j+f_k&\le g_i,\\
             g_j+g_k&\le H+f_i .
 \end{aligned}                                                       \tag{2}
$$
In particular $H\ge0$. The normalized initial integral is zero and the final integral is $H(r)$, using the same letter for the linear action of a modular function on marker masses.

For each mass vector $v\in\mathcal K$ let $F_i(v),G_i(v)$ be the integrals of $f_i,g_i$ on its chain. These functions are nonnegative, homogeneous and **superadditive**. Combining the chains at two vectors gives a measure at their sum, which can only increase its cost on sorting to the chain. All three inequalities (2) hold with capital letters at any one vector $v$, by integration on that same chain. Up to the end of Section 4 we use only these properties and linearity of $H$.

## 3. Six linked vectors

Let $A_i$ be the marker mass vector on the color pair missing $i$, $B_i$ the vector on singleton $i$, and $U$ the vector on the full color set in $T$. Balance gives
$$
                   D=r-U=B_i+A_j+A_k .                             \tag{3}
$$
Here $D$ is a vector, unrelated to the introductory difference of two costs. Each right side is a sum in the cone. In particular we need no subtraction-closure of $\mathcal K$. The differences $B_i-A_i$ are independent of $i$ but may have either sign.

Use the abbreviations
$$
   X=\sum_i F_i(B_i),\quad Y=\sum_i G_i(A_i),\quad
   R=H(D),\quad A=\sum_i H(A_i).
$$
Sorting each first-coordinate distribution separately and discarding the nonpositive empty-color term gives
$$
                         f(T)\le X+Y+H(U).
$$
The remaining problem is to bound $X+Y$ in terms of $R$. Write $x_i=F_i(B_i)$ and $y_i=G_i(A_i)$.

Set $S_i=A_j+B_k=A_k+B_j$, so $D=A_i+S_i$. Let $V=S_i+B_i$. This vector is independent of $i$, since $V=D+B_i-A_i$. Also $D+B_i=V+A_i$. The three additional totals we will use are
$$
          Z=\sum_i F_i(S_i),\qquad P=\sum_i F_i(D),\qquad
                            P'=\sum_i F_i(V).
$$

## 4. Five inequalities with small multipliers

The argument reduces to the following five nonnegative differences.
$$
\begin{array}{rlr}
 d_1={}&A-Y,&\\
 d_2={}&Z-2(X+Y)+3R-A,&\\
 d_3={}&P-2Y-4X+3R,&\\
 d_4={}&P'-X-Z,&\\
 d_5={}&6R-2A-P-X-Y-2P'.&
\end{array}
$$
Here is a direct proof for each.

1. $G_i(A_i)\le H(A_i)$ by the first line of (2).
2. $G_j(S_i)\ge y_j+x_k$, by splitting $S_i=A_j+B_k$ and using $G_j(B_k)\ge F_k(B_k)$. Likewise $G_k(S_i)\ge y_k+x_j$. The third line of (2) at $S_i$ bounds their sum by $H(S_i)+F_i(S_i)$. Sum over $i$ and use $\sum H(S_i)=3R-A$.
3. $G_i(D)\ge y_i+G_i(S_i)\ge y_i+x_j+x_k$. For the last step use $G_i(S_i)\ge F_j(S_i)+F_k(S_i)$, and use the two descriptions of $S_i$ separately on these two terms. Adding the third line of (2) at $D$ gives $2\sum_iG_i(D)\le3R+P$.
4. Split $V=B_i+S_i$ inside each $F_i$.
5. At $D+B_i=V+A_i$, the first line of (2) gives
$$
        H(D+B_i)\ge F_i(D)+x_i+y_i+G_i(V).
$$
Use $\sum_i G_i(V)\ge2P'$ and $\sum_i H(B_i)=3R-2A$ from (3).

Finally,
$$
                 \boxed{15R-11(X+Y)=4d_1+2d_2+d_3+2d_4+d_5.}        \tag{4}
$$
Adding the full-color contribution proves (1). In fact the slack of (1) is at least $4H(U)+4d_1+2d_2+d_3+2d_4+d_5$. The coefficients to the right provide a test of what would have to be nearly tight to approach the bound.

## 5. An exact limit of these five comparisons

We now allow a general cone and nonnegative homogeneous superadditive functions $F_i,G_i$ satisfying (2) with a nonnegative linear $H$. Retain only (3) and membership of $A_i,B_i$ in the cone. In this larger problem the best universal constant for $(X+Y)/R$ is exactly $15/11$.

Take coordinates $(u_1,u_2,u_3,v)$ with each $u_i\ge0$ and $0\le v\le\sum u_i$. The generating rays are
$$
                    A_i=(e_i,0),\qquad B_i=(e_i,1).
$$
Indeed split $v$ into three amounts between zero and the respective $u_i$. Then $D=(1,1,1,1)$. Take $H=3\sum u_i+2v$. To define $F_i,G_i$ move $u_i$ to the first position. Each function is the **minimum** of nine linear forms in these four coordinates. The rows below are their coefficient vectors.
$$
\begin{array}{c|c}
 F_i & G_i\\\hline
 (0,0,0,3)&(3,0,0,4)\\
 (0,0,1,2)&(3,0,2,2)\\
 (0,1,0,2)&(3,2,0,2)\\
 (1,0,0,2)&(3,1,2,1)\\
 (1,0,1,1)&(3,2,1,1)\\
 (1,1,0,1)&(3,5,6,-3)\\
 (2,0,2,0)&(3,6,5,-3)\\
 (2,2,0,0)&(4,2,2,0)\\
 (4,2,2,-2)&(4,6,6,-4)
\end{array}
$$
Both collections are invariant under interchanging the other two coordinates. Each row is nonnegative on the six generators. The minima are homogeneous and superadditive.

The [exact verifier](proofs/trit_cone.py) gives the remaining finite proof of (2). For each upper linear form on the right, it specifies convex combinations of the forms for the two functions on the left. It checks their sum is at most the upper form on each generator. By linearity and taking minima this proves the three inequalities everywhere on the cone. There are $1+9+9$ comparisons, each on six generators. At the prescribed vectors $x_i=2$, $y_i=3$ and $R=11$. All five differences vanish. Thus no argument using just these relaxed hypotheses can improve the constant.

The cone construction makes no assertion that the nine minima arise from chain integrals of functions on ideals. For a first tree with at least four leaves, the projection of Section 4 of the [row note](PARTITION_ROWS.md) gives a genuine lower example $4/3$ for uniform paths. The inequality $4/3\le15/11$ leaves open whether a more costly genuine example exists.

~~~sh
python3 -B proofs/trit_cone.py
~~~

[TritCone.lean](lean/TritCone.lean) proves the additive comparison for the three indexed pairs of vectors in a general domain with an addition operation, using rational function values. The [Lean record](logs/tritcone-lean.log) concerns the algebraic comparison. Constructing the chain integrals and checking the nine-plane example are separate arguments.

The [log](logs/trit-cone.log) includes 1,800 additional tests of (4). Only the finite linear comparisons are needed for the example.
