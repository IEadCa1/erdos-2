# Retaining the old deficit inside the two deeper rank errors

This is the change of inequality at the cutoff $K=12376$. One signed binary measure controls both deeper contrasts. Its total variation becomes smaller when some old even rows receive less than their full allowance. Keeping this dependence inside a square supplies a further term in the *same* reserve test used to choose the order of the old rows.

The numerical calculation also reassigns the multipliers in the joint binary comparison. The new proof does not require any estimate about the quality of that optimization.

## 1. A variable bound on total variation

Use the precise mixed comparison of [MIXED.md](MIXED.md), Sections 4–5, with the single threshold of [FIRST_POWER.md](FIRST_POWER.md). Work initially at horizon 1,500,000 and write $U$ for its preliminary coarse tail bound. Use the whole unpooled list of old even groups for the definition of the actual deficits. If $\widehat q_i$ is the exact nominal mass of group $i$ and $x_i$ its actual first assignment, set
$$
        \ell_i=\widehat q_i-x_i,\qquad h=\sum_i\ell_i,\qquad
        y_i=\ell_i/\widehat q_i
$$
at a positive mass. Use zero for the deficit fraction at a zero mass. All these quantities refer to one and the same final assignment order.

The signed measure of [COMMON_ERROR.md](COMMON_ERROR.md), Section 2, is obtained from a nonnegative excess of total at most $G_*-\sum_i c_i\ell_i$. The sum of the variations of the changes is at most $(1+h/Q)U+D_0+D_1$, where $Q$ is the full preliminary avoidance polynomial, $D_0$ the discarded price and $D_1$ the old approximation error. Thus
$$
           \|\sigma\|_{\rm TV}\le R-\sum_i(c_i-U/Q)\ell_i,
                 \qquad R=G_*+U+D_0+D_1.                         \tag{1}
$$
The two appearances of the tail have different origins. The coarse $G_*$ already includes the integrated tail estimate with the old deficit coefficient. To express the actual signed contrasts the tail measure itself must be removed. This latter change is the additional term $(1+h/Q)U$ in the variation bound.

The preliminary coefficients $c_i$ may be decreased to the verified coefficients used after the nominal 5-transfer. That decrease is nonnegative. The [color calculation](proofs/deeper.py) checks the minimum on **all** groups before pooling, at least $.895$. The checker also verifies $U/Q<.0003$. Hence $c_i-U/Q\ge\delta$ with $\delta=.894$. In (1) we can use the smaller deficit
$$
            H=\sum_i w_i y_i,\qquad w_i=q_i/S,\qquad S=2^{60},
$$
where $q_i$ is the integer lower endpoint of $S\widehat q_i$ on an individually kept group and zero on the pooled coordinate. In particular $0\le H\le h$ and
$$
                   0\le\|\sigma\|_{\rm TV}\le R-\delta H .           \tag{2}
$$
The sum defining $H$ is over the final old binary vertices. The previous negative-mass bound $T'$ remains valid. No reduced value for it will be needed.

## 2. A credit which separates by vertex

Use exactly the common signed-measure rank calculation, with later weights $1/4,1/8$ after scaling. In (3) there the only change is replacement of $3R^2/16$ by $3(R-\delta H)^2/16$. The raw parity square still cancels in the first matrix. Its vector and the pressure-interval calculation are unchanged. Both intervals may therefore use the decrease
$$
   \frac{3}{16}\big(2R\delta H-\delta^2 H^2\big).
$$
The first-order part separates into terms on individual old vertices. The opposite sign in front of the square calls for an upper bound. With $W=\sum_iw_i$,
$$
       H^2\le W\sum_iw_i y_i^2,
       \qquad
       W\sum_iw_i y_i^2-H^2
          =\sum_{i<j}w_iw_j(y_i-y_j)^2\ge0 .
$$
Define the following two **integers** at every such vertex.
$$
 L_i=\left\lfloor\frac38R\delta q_i\right\rfloor,\qquad
 B_i=\left\lceil\frac3{16}\delta^2 W q_i\right\rceil.
$$
Since $0\le y_i\le1$ the allowed credit is at least
$$
                  S^{-1}\sum_i(L_i y_i-B_i y_i^2).                  \tag{3}
$$
Some individual credits can be negative. They cannot be dropped on that account. The code below uses the whole expression, even for a vertex that previously needed no reserve adjustment.

One could replace $\delta$ by any list of individually valid nonnegative rates and apply weighted Cauchy to that list. A common rate keeps the verification short.

## 3. Interpolation and the choice of order

Use [OCCUPANCY.md](OCCUPANCY.md), Section 3. All costs here are in units of $1/S$. At vertex $i$ write $s_i$ for the signed linear balance, $D_i$ for its ordinary diagonal allowance, $A_i$ for its room, $r_i$ for the proposed increase in reserve payment and $p_i$ for the incident upper cost of that increase. Use the same endpoint tests for $r_i,p_i$ as before. With interpolation fraction $u_i\in[0,1]$, (3) changes the loss envelope to
$$
\begin{aligned}
   &u_i p_i+
      \big(m_i-u_i(p_i+r_i)\big)y_i
         -\big(a_i-u_ir_i\big)y_i^2 ,\\
   &m_i=-s_i-D_i-L_i,\qquad a_i=A_i-D_i-B_i .
\end{aligned}                                                       \tag{4}
$$
Both additional coefficients are fixed before any choices of the true labels or the tie order. The [one-variable checker](proofs/occupancy.py) maximizes (4) over $[0,1]$ by testing both endpoints and, for a concave quadratic, an interior stationary point when present. It takes the least cost over the two fractions 0 and 1 and the admissible stationary equal-cost fraction of the old rule. The proof permits any such choice. Its payment is rounded upwards at each vertex.

Select the fractions on these known coefficients, then use the final reserves to order the old rows as in Section 6 of [the transport note](TRANSPORT.md). That order determines all assignments and the true parity interval. The common lower diagonal from the two first matrices and the same $L_i,B_i$ work whichever interval occurs. The guaranteed decrease of the rank cost is already counted in (4). Accordingly the separate rank computation still prints and deducts its **original** cap-based cost. No other credit is added.

[variation_rebate.py](proofs/variation_rebate.py) evaluates the sum of (4) on all vertices. In [haar.py](proofs/haar.py) it is compared with the other complete upper estimates by taking a minimum. The enlarged horizon still uses the difference $U-U_{\rm long}$ once in the integrated comparison. The proof of the preliminary balance uses the original horizon and inequality (2) throughout.

## 4. What was recomputed

The threshold decreases from 12,377 to 12,376. The new smooth modulus is $12376=2^3\cdot7\cdot13\cdot17$. The program recomputes the avoidance terms, early mass allowances, ordered costs, prefix tests, clipping, reserve fractions and matrix entries at the actual threshold. In the color test use a floor of $.21900$, total surplus $.00665$ and normalization limit $.00154$, still checking $G_*\le.0115$. The first-power rule and the nonconstant suffix rates above 3 are those of [FIRST_POWER.md](FIRST_POWER.md).

The joint binary multipliers include 571,856 sibling inequalities and 50,488 of the 70,254 three- and four-word templates. New requests at 225,951 edges are proposals. Every edge is clipped again to its true allowable price. The accounting for the interval-specific terms follows [RENEWAL.md](RENEWAL.md), Section 4. Use a common parity split at $17/4000$. The matrix orders, in order of their checks, are $15330,16384,18433,16384,16384,18433$.

| Quantity | Direct | Complementary |
|---|---:|---:|
| Preliminary gap upper $G_*$ | 0.0114788267204205 | 0.0114854708587194 |
| Signed cap upper $R$ | 0.0116833087526965 | 0.0116959105097864 |
| Previous quadratic loss upper | 0.0000149561076274 | 0.0000149557435439 |
| Joint loss upper (4) | **0.0000106554514547** | **0.0000106507097528** |
| Deduction lower including (4) | 0.0114810383443859 | 0.0114908463631899 |

With these very same candidate matrices and multipliers the previous reserve estimate would lose about $4.30\cdot10^{-6}$ in the direct calculation. This is larger than the final direct separation. The improvement comes from respecting a correlation between an error budget and an assignment. The numbers in this table do not bound the quality of alternative multipliers.

## 5. Independent small checks

~~~sh
python3 -B proofs/variation_tests.py
lean -DwarningAsError=true lean/VariationRebate.lean
~~~

The [small tests](logs/variation-tests.log) check 5,157 individual deficits in 620 rational examples and three rejections. The [Lean file](lean/VariationRebate.lean) proves the weighted square estimate by induction on a list, the variation contraction and the directions of both roundings. The [Lean output](logs/variationrebate-lean.log) is a check of these local ingredients. The initial survival and ordering theorems are mathematical inputs to this calculation.
