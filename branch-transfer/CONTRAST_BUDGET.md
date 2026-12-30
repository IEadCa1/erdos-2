# Charge compulsory overlaps before bounding a signed contrast

The new test uses the same actual first assignments in three auxiliary inequalities. Each inequality estimates the mass left for **one** of the three binary contrasts. The main price matrices and the full selection of edge requests are unchanged. The improvements here reduce a quadratic error in the main test. They are never added to its overlap total.

Use [MIXED.md](MIXED.md), [NEIGHBORS.md](NEIGHBORS.md), Sections 5–9 of the paper, and the enlargement in [REUSE.md](REUSE.md). Here $D=3$. The color test is the one of [DEMAND.md](DEMAND.md). In this note all arithmetic in formulas uses physical units. The verifier implements prices in multiples of $1/S$ for $S=2^{60}$.

## 1. Retain mass while taking a difference

Let $a_i$ be the actual occupied fraction of an old vertex, $y_i=1-a_i$, and $s_i$ the signed first-digit mean including its null mass. A later vertex has $a_i=1$, $y_i=0$. In particular $|s_i|\le a_i$. At the vertices used in the payments let $q_i$ denote the full allowance and $q_i^-$ its rounded lower endpoint. Let $u_i^-$ be the rounded lower endpoint of the corresponding sum of reciprocal moduli. Then $q_i=W_{S_i}u_i$ for the true reciprocal sum $u_i$.

Write $R$ for the preliminary cap before its first-digit improvement. This includes twice the charge for the enlargement and old deletions in the signed test. Let $Z_1$ be the first signed sum with the adjusted weights $w$ of Section 6 of the mixed note. For $t=2,3$ let $Z_t$ be the norm in $\ell^1$ of the weighted sum of the sibling contrasts at level $t$, using the original unadjusted weights. Put $Z_1$ in absolute value when comparing it with a cap.

For an old vertex let $c_i$ be the verified lower coefficient in the main integrated test, including its nominal decrease at 5. Set $\mu=3/10000$. We check $U_\infty/Q<\mu$. In the preliminary inequalities we may keep $C_i=(c_i-\mu)q_i$ per unit of missing old mass. Replacing the nominal coefficient by this one only weakens the original surplus bound.

**First digit.** Denote by $m_{ij}$ the nominal coefficient of $a_i+s_i s_j$ at each old-later edge with lesser depth one, and set $L_i=\sum_jm_{ij}$. This is exactly the payment used to adjust the first contrast, including the change at 5 on the original assignment prices. Equation (1) of the common-neighbor note gives
$$
 |Z_1|+\sum_{ij}m_{ij}(a_i+s_i s_j)
                +\sum_{i\ {\rm old}}(C_i-L_i)y_i\le R. \tag{1}
$$
The $L_i$ in the last term pays for replacing $a_i s_j$ by $s_j$ in the signed payment. The preliminary test uses the nominal transfer at 5 with no protected color payment, exactly as in Section 5.2 of [FIFTH.md](FIFTH.md). It is valid for the eventual order of assignments. On the enlarged proof the additional ordered densities are nonnegative, and their total contribution to this preliminary measure is covered by the enlarged allowance.

**Second and third digits.** Use only old-later contacts of lesser depth one whose **greater** depth is strictly below $t$. Recompute their positive coefficients $m^{(t)}_{ij}$ directly from (4) of the mixed note, before the transfers at 5 and 7. In this case
$$
 Z_t+\sum_{ij}m^{(t)}_{ij}(a_i+s_i s_j)
                    +\sum_{i\ {\rm old}} C_i y_i\le R . \tag{2}
$$
For a proof keep the odd base exact, and on a positive increment drop all assignment subtractions except the selected ones. On each full mask the program checks
$$
       \sum_{i\perp J,\ d_i\le2}2^{d_i}B_{Ji}q_i\le K_J .
$$
This suffices for pointwise substitution of the upper density. The lower coefficients $m^{(t)}_{ij}$ use the original retained later masses, justified by the increase of the ordered densities. The selected product density at $x$ depends on at most $\max(d_i,e_j)<t$ bits. Its integral against every signed choice of the level-$t$ sibling differences vanishes. Thus we can remove the whole product density from the positive excess before testing this contrast. Its integral is $m^{(t)}_{ij}(a_i+s_i s_j)$ because the common length is one. Taking the maximizing signs at the parents proves (2).

The dependence on the greater depth is essential. A contact of depths one and two has a parity price, but its density can be supported on just one class modulo four. It is used in (2) at level three only.

## 2. Old contacts without changing the assignment order

In either inequality let $m$ denote its own cross coefficients, $l_i=L_i$ for (1) and $l_i=0$ for (2). Fix auxiliary fractions $0\le b_i\le c_i-\mu$ and $0\le\eta_i\le1$. Drop a fraction $1-\eta_i$ of the cross price at old endpoint $i$. Use $b_i q_i y_i$ of its deficit for old contacts of lesser depth one. On a pair of disjoint odd supports with $i$ earlier and $j$ later the available coefficient of $a_i a_j+s_i s_j$ is at least
$$
                           q_i^- u_j^- b_j .                         \tag{3}
$$
Indeed the earlier assignment is retained on a set of conditional mass $2x_i$ on the matching branch. Multiply the earlier-hit lower bound on the target loss by its occupied fraction and sum within the two groups. Absent targets give zero. This calculation is an alternative use of the preliminary surplus for a single contrast. The earlier-hit payments in the final integrated calculation are unchanged.

Here $b_i$ is an auxiliary rate. The actual tie order at equal depths comes from Section 9 of the paper. The main reserve $\beta_i$ is between its submitted value $\beta_i^0$ and its proposed full increase $\beta_i^1$. Thus the key used in ascending order is in
$$
 I_i=\left[\frac{c_i-\beta_i^1}{W_{S_i}},
             \frac{c_i-\beta_i^0}{W_{S_i}}\right].
$$
Use a particular direction in (3) only if the intervals certify that direction. Otherwise use the smaller of the two directional coefficients. The implementation widens the intervals to the surrounding trillionths and asks for an additional gap of $10^{-7}$ before taking a definite direction. At different depths the shallower row is earlier. These checks allow the old and auxiliary proofs to share the identical assignment even when their rates differ.

## 3. An auxiliary form for each cap

Write $h_{ij}$ for the final nonnegative coefficients on unordered pairs after these reductions and floors. Put $H=\sum h_{ij}$, $H_i=\sum_{j\ne i}h_{ij}$, and let $A$ have entries $h_{ij}/2$ off the diagonal and zero on it. Set $y_j=0$ on every later vertex. In all cases $a_i a_j\ge1-y_i-y_j$. Write $Z$ for the absolute contrast under examination. Equations (1)–(3) imply
$$
 R-Z\ \ge\ H+s^\mathsf T A s+
            \sum_{i\ {\rm old}}\big[(c_i-\mu-b_i)q_i^- -l_i-H_i\big]y_i .
 \tag{4}
$$
Only unpooled old vertices have incident prices. The pooled old coordinate in $s$ still participates in the rank term. It needs only the bound $|s_i|\le1$ and can be given zero deficit in (4).

Check nonnegative diagonal entries $d_i$ and let $\tau_t=1/4,0,1/4$ on the three tests, respectively. Require
$$
             A+\operatorname{diag}(d)+\tau_t ww^\mathsf T\succeq0 .       \tag{5}
$$
The two forms with a rank term use the adjusted **first-digit** vector $w$. The second form uses a zero vector on its border. Its diagonals were optimized with this stronger condition. This also avoids an excessive intermediate quotient at a coordinate with a very small ordinary diagonal. Since $s_i^2\le a_i^2\le1-y_i$, (4)–(5) give
$$
 R-Z\ \ge\ P-\tau_t|Z_1|^2,\qquad
 P=H-\sum_i d_i-
    \sum_{i\ {\rm old}}\left(l_i+H_i-d_i-(c_i-\mu-b_i)q_i^-\right)_+ .
 \tag{6}
$$
The floor of the last available amount is used in the verifier. The $d_i$ in this scalar inequality belongs to the auxiliary form alone.

Let $P_t$ be the three resulting constants. Start with the earlier first cap $B$. Repeatedly replace it by
$$
                \min(B,\max(0,R-P_1+B^2/4)).
$$
Any finite number of replacements is valid by (6). Use the last $B$ for the first digit, and the smaller of $R$ and $\max(0,R-P_t+\tau_t B^2)$ on digits two and three. The corresponding reductions of the main rank fees are simultaneous. No estimate of $P_t$ is added to any other $P_r$.

## 4. Computation and audit

The proposed rates and diagonals are in [contrast12428.txt.gz](proofs/contrast12428.txt.gz). The header is followed by three sets of three lines. Each set gives the $b_i$ and $\eta_i$ in billionths on the 8192 old vertices, then the diagonals in units of $1/S$ on all 16384 vertices. [contrast_budget.py](proofs/contrast_budget.py) computes the actual edge amounts and checks all ranges. For level one it takes the cross prices already used to form $w$. For the other two the off-diagonal integer is the floor of the product of the lower old and later masses, the shallow coefficient and $\eta_i$, divided by two and converted to units of $1/S$. Only eligible pairs from the existing lesser-depth-one list are used.

The three new integer forms have only ordinary vertices and at most one outer product. The checker uses the same signed-integer lower tests as for the main binary forms. A numerical proposal at a diagonal is immaterial unless every lower pivot is positive. The main and supplementary price lists are rebuilt under each recurrence. The computation at the new cutoff starts in [sharpen.py](proofs/sharpen.py).


## 5. Three uses of the same argument

In the first use, with assumed minimum 12428, the ordinary forms and the trit matrix alone leave a small positive residual. The [direct calculation](logs/sharp12428.log) reduces the rank charge by at least $.0000475054693152$. The [complementary calculation](logs/sharp12428-alt.log) reduces it by at least $.0000475767788851$. The final separations are at least $.0000048054099001$ and $.0000082122414400$ respectively.

In the second use the minimum in [SINGLE_TABLE.md](SINGLE_TABLE.md) is 12427. There is no preliminary enlargement allowance. Every contrast weight is rebuilt. The first auxiliary form now gives $P_1\ge .0058576362456109$ on the direct table. The updated three caps are at most $.0048830422930523$, $.0100594978650752$ and $.0090183152237981$. These replace the previous caps **inside** the quadratic fees, reducing them from at most $.0000908726939146$ to at most $.0000473866765268$. The difference is evaluated on the exact integers before display rounding.

In the third use $K=10001$ with the interval omitted in [PRIME_WINDOWS.md](PRIME_WINDOWS.md) Section 6. At most 618 primes through the prescribed endpoint suffice for the projection into the comparison. Here the original horizon is the finite one, so the preliminary increase covers every new term beyond 4493. The auxiliary estimates use only the earlier prices. The second auxiliary matrix is again rank-free.

A practical reason to keep the second matrix rank-free is visible in the bordered elimination. A small ordinary pivot can make the scaled quotient of an unnecessary border entry exceed the integer range. The checker rejects such an input. The replacement test removes that vector and its corresponding fee together, while leaving all range checks intact. Its validity follows directly from (5) with $\tau_2=0$.
