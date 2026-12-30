# A sharp factor of 3/2 in the passage from modulus four to eight

This note uses only the 54 prices of the [twelve-cell theorem](WEIGHTED_TWELVE.md) and the rule for [lifting a shorter word](RECTANGLE_PRICES.md) in its Section 7. It provides a weighted test at modulus $8\cdot3=24$ without a large optimization problem. The main point is that **two complementary choices of representatives can be strictly suboptimal**. The largest possible improvement from a balanced distribution on the choices is exactly $3/2$. This is already attained with eight ones and sixteen zeros.

## 1. Two computable lower bounds

Give each of the eight binary rows and three trit columns its own nonnegative weight $h_{ij}$. Take budget $a\ge0$. Use $C_8$ for the sharp coefficient on the full grid in the abstract rearrangement comparison, in total units. All rows are indexed by ordinary residues, with low digits exposed first.

A choice $s=(s_0,s_1,s_2,s_3)$ uses precisely the rows $i+4s_i$ in order $i=0,1,2,3$. Write $p_s$ for the sharp twelve-cell price of those four rows at the same budget $a$. Thus $p_s$ is the least of 54 linear functions on the clipped weights. Let $\bar s$ denote bitwise complementation. A distribution $\pi$ on the sixteen choices is balanced if every bit has marginal probability $1/2$ of being one. Define
$$
 P=\max_s(p_s+p_{\bar s}),\qquad
 L=2\max_{\pi\ \text{balanced}}\sum_s\pi_s p_s .
$$
The lifting rule gives $P\le L\le C_8$. For the upper estimate let $\bar h$ be the array of four averages of paired rows, averaging the **raw** weights in each column. Then $C_8\le2C_4(\bar h,a)$.

**Theorem.** For every $h,a$,
$$
                   \boxed{P\le L\le \tfrac32 P.}                     \tag{1}
$$
At some arrays $C_8=L=3P/2>0$. Any such strict gain over $P$ requires at least eight positive cells. There are other arrays with $L=0<C_8$.

The last assertion is important when using (1). This is a comparison of two ways of applying the four-row theorem. It gives no finite approximation factor for $C_8$ on arbitrary supports.

## 2. Eight observations are necessary and sufficient

At $a=1$ consider these eight rows.
$$
 \begin{array}{c|ccc}
 i\backslash j&0&1&2\\ \hline
 0&0&0&0\\
 1&0&0&0\\
 2&0&1&0\\
 3&0&0&0\\
 4&0&0&1\\
 5&1&0&1\\
 6&0&1&1\\
 7&1&1&0
 \end{array}
$$
Read $s_0$ as the most significant bit when numbering the choices. The sixteen prices are
$$
 (0,0,0,1,\quad 0,0,1,1,\quad 0,0,0,1,\quad 0,1,1,1).
$$
Every complementary sum is at most one. Put equal probabilities on $0000,0011,1101,1110$. Each bit is balanced and the last three choices have price one. Hence $L\ge3/2$. Twice the price on the row averages is also $3/2$. This proves equality even on the full grid.

For a direct upper witness, let $E,O$ denote the indicators of the even and odd markers in a binary ideal, $F$ that of the final marker of residue 4, and $b_0,b_1,b_2$ the indicators in a trit ideal. Define the separately modular function $H$ by
$$
 2H=2-b_1-b_2+E(b_0+b_2-1)+O(b_1+b_2-b_0-1)+F(b_1-b_2).
$$
Use $F\le E$. With neither first marker present this equals $2-b_1-b_2$. With only the even marker it is $1+b_0-b_1$ or $1+b_0-b_2$. With only the odd marker it is $1-b_0$. With both markers it is $b_2$ or $b_1$. Thus $H\ge0$. Taking $N=0$ and $R=-H$ has root loss one. The only charged positive cells are $(5,2),(6,2),(7,1)$ at half a unit each.

Why can seven cells never suffice? One parity has at most three positive cells. A positive twelve-cell price requires at least two observations on that parity. In its two lifted rows, the complementary choice selects the remaining observations. At most one of these two selections can have two or more. The joint law of any two fair bits is invariant under their simultaneous complementation, since the two diagonal entries are equal and the two off-diagonal entries are equal. The probability of getting a positive price is therefore at most $1/2$. Since every individual price is at most $P$, this gives $L\le P$. This argument uses no integrality of the weights.

For strictness of $L\le C_8$ use the [six cells](examples/prefix-six.json) of the [closure theorem](PREFIX_CLOSURE.md). All choices have price zero there, yet $C_8=1$ by the [path formula](PATH_PRICES.md).

## 3. Only three comparisons remain after symmetry

The probability constraints have one row for the total and four for the bit marginals. At an extreme distribution the columns indexed by the positive support must be independent. Otherwise a small perturbation in either direction inside the support preserves the probabilities and constraints. Conversely independence gives an extreme distribution. The [verifier](proofs/suffix_couplings.py) tries all supports of size at most five, solves the five equations by rational elimination and keeps positive solutions of full column rank.

The 48 vertices form four orbits under the eight parity-tree permutations of the four rows and independent flips of the four bits. Each such action preserves the set of prices and the complementary pairs. The representatives below list the choices as integers from 0 to 15. Their weights $\pi_s$ are proportional to the entries of $d$.

| Support | $d$ | Orbit size |
|---|---|---:|
| $0,15$ | $1,1$ | 8 |
| $0,3,13,14$ | $1,1,1,1$ | 16 |
| $0,5,11,14$ | $1,1,1,1$ | 8 |
| $0,7,11,13,14$ | $2,1,1,1,1$ | 16 |

The first orbit gives $P$. For the other three, write $s_i$ for a support element, $d_i$ for its coefficient, and $m=\sum_i d_i$. It suffices to prove
$$
                       \sum_i d_i p_{s_i}\le\frac{3m}{4}P .           \tag{2}
$$
The values of $m$ are 4, 4 and 6.

## 4. An integer domination test

Embed each of the 54 templates of the twelve-cell theorem in the eight rows specified by $s$. Double the coefficients so they are in $\{0,1,2\}$. Call the vectors $Z_s^j$. Let $w$ be the 24 clipped inputs. Choose a minimizing template $B_i=Z_{\bar s_i}^{b_i}$ at each complementary choice, so $B_i\cdot w=2p_{\bar s_i}$.

For every possible list of these $B_i$, the finite check finds nonnegative $x_i\le d_i$ with $\sum_i x_i=m/4$, and a template or average of templates $A_i$ at $s_i$ for each $x_i>0$, such that
$$
                     \sum_i x_i A_i\le\sum_i(d_i-x_i)B_i             \tag{3}
$$
component by component. Multiply by $w/2$ to bound $\sum_i x_i p_{s_i}$. Add $\sum_i(d_i-x_i)p_{s_i}$ to both sides. The resulting right side is bounded by $(3m/4)P$, proving (2). This proves the result for arbitrary real weights, including ties, without testing any optimization solver on the original inputs.


### How the finite check is kept small

The independent integer [C++ routine](proofs/suffix_couplings.cpp) receives just the 54 doubled templates. Each row is a triple of small integers. For each of the 27 upper bounds in $\{0,1,2\}^3$, a 54-bit mask records which templates fit at that row. An intersection of four masks tests all whole templates. A negative coordinate rejects a bound, and bounds above two can be reduced to two.

With four support elements, try $x_i=1$ at one choice. On its chosen rows $B_i$ is zero and at each row exactly two of the other complementary templates can be nonzero. If this test fails, the remaining search tries two half-units.

With five support elements, let 0 be the heavy choice. The four light choices each have one zero bit, at a distinct row. The complementary template of 0 contributes nothing on its chosen rows. First try $x_0=3/2$ with a single template or an average of two. A single test handles all 54 possibilities for $B_0$.

If necessary try $x_0=h/2$, $x_i=(3-h)/2$ for a light choice and $h=1,2$. These two choices share just row $i$, indexing the light choices by their zero bit. Write $Z_j(r)$ for the row triple of the base twelve-cell template used by $B_j$ and $S_r=\sum_{j\ne0,r} Z_j(r)$. The two chosen base templates with triples $U_r,V_r$ must meet
$$
\begin{aligned}
 hU_r &\le 2S_r-(3-h)Z_i(r) && (r\ne i),\\
 (3-h)V_r &\le (4-h)Z_0(r)+2Z_r(r) && (r\ne i),\\
 hU_i+(3-h)V_i &\le 2S_i .
\end{aligned}
$$
These are exactly (3) in the cells used by the two templates. The routine intersects the masks for $U$, takes the union of permitted $V$ masks at the common row, and intersects the other three masks for $V$ for each unresolved $B_0$.

The final search starts with the 24 integer capacities $2\sum_i d_i B_i$. A half-unit at $i$ with template $j$ subtracts $Z_{s_i}^j+B_i$. Keep all capacities nonnegative and use at most $2d_i$ half-units at a slot. The recursion requires two half-units for four choices, three for five. It allows repetition. Adding the successful subtractions gives (3) exactly.

| Number of choices | Lists tested | Lists reaching final search |
|---|---:|---:|
| 4, first orbit | 8,503,056 | 288 |
| 4, second orbit | 8,503,056 | 0 |
| 5 | 459,165,024 | 54,216 |

Every case succeeds. These tests are reproduced from scratch with no stored winning templates. The preceding reduction to 54 prices is separately verified.

~~~sh
python3 -B proofs/weighted_twelve.py
python3 -B proofs/suffix_couplings.py --example
python3 -B proofs/suffix_couplings.py
~~~

For a new array use the 24 weights in row order. The reported average upper bound uses the raw row averages before the cap. See the [execution log](logs/suffix-couplings.log).
