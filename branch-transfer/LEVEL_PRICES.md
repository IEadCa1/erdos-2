# Signed costs shared across the low digits

A comparison at 12421, detailed in [DEEPER.md](DEEPER.md), uses five old and later types at the trit and one-digit odd signed sums at the binary levels. Here we allow one signed sum to use several selected digits. We give two complete choices of the coefficients, at minima 12414 and 12401. These are separate computations. All prices below have to be checked on the system currently under consideration.

## 1. Why signs can change between the two digits

Write $A_t$ for the indicator that two words agree through the first $t$ digits and $g_t=2A_t-A_{t-1}$. The low digit comes first. For $s<t$ and $n$ binary words choose signs $b_i,c_i$ independently at the two levels. Put $r=(\sum b_i)\bmod 4$, taken in $[0,3]$. The inequality used here is
$$
 C+\sum_{i<j}\left(b_i b_j g_s(i,j)+2 c_i c_j g_t(i,j)\right)\ge0,
 \qquad C=\frac{3n-r(4-r)}{2}.                                      \tag{1}
$$

For two consecutive digits starting at the root, let $\sigma_i$ be the first sign and $\tau_i$ the second. Put $B=\sum b_i$. For each $\sigma,\tau\in\{\pm1\}$ take
$$
 n_{\sigma,\tau}
   =\frac{B+\sigma\sum_i b_i\sigma_i+
                      2\tau\sum_{i:\sigma_i=\sigma} c_i\tau_i}{4}.
$$
After cancelling the contributions from the opposite first sign, each summand in the numerator is either zero or twice a sum of two odd numbers. Thus all four counts are integers, possibly negative, with total $B$. Balancing them gives $4\sum n_{\sigma,\tau}^2-B^2\ge r(4-r)$. Expanding the squares proves (1).

For general $s<t$, choose a fair independent sign at each original parent of a retained digit, multiply that digit by the sign and erase all other levels. Conditional on distinct parents the expected product is zero. On the same parent the two first retained signs leading to a second test already agree. Averaging proves (1) on the original tree. The same experiment with just one retained digit gives the inequality with signs $c_i$ and constant $\lfloor n/2\rfloor$. [SIGNED.md](SIGNED.md) gives the general integrality and facet proofs. No facet claim is needed for (1).

For a full law at a vertex draw a word from it. For a subprobability law, fill its deficit with an independent uniform word. Then the expectation of every $g_t$ is unchanged, even in a comparison between two independent draws from one law. Make a fresh draw for each occurrence in (1). This also works with the nonnegative residual laws constructed on the support links. It does not assume that two original moduli choose their residues independently.

## 2. What is paid once

Let $Z_{i,t}$ be the vector of differences of the two child masses, without the factor $2^{(t-1)/2}$. Then $\mathbb E g_t(i,j)=\langle Z_{i,t},Z_{j,t}\rangle$. The unweighted matrices in [haar.py](proofs/haar.py) are multiplied by $2^{t-1}$ externally. For a multiplier $h\ge0$ on (1), subtract its nonconstant terms in the matrices and charge $hC$ **once**. For ordinary, distinct vertices the amounts added to each symmetric entry in the two unweighted matrices are
$$
           -h b_i b_j/2^s,\qquad -2h c_i c_j/2^t.
$$
For a residual label first substitute its linear combination of the original labels. Round each resulting quadratic form down in the positive semidefinite order as in Section 14 of the main paper. This includes diagonal corrections when terms have a common endpoint.

The files with suffix `.hgz` are gzip-compressed text. [signed_prices.py](proofs/signed_prices.py) reads a digit mask, two sign masks, an integer $m$ and the list of label indices. In units of $2^{-60}$ the multiplier is $h=8m$ here. The constant and all entries are rebuilt. A separate unit test compares the compact reader with the general word compiler.

| Word size | Selected levels | Minimum 12414 | Minimum 12401 |
|---|---|---:|---:|
| 3 | 1 | 55,620 | 57,321 |
| 3 | 2 | 35,903 | 40,149 |
| 3 | 3 | 7,402 | 11,081 |
| 4 | 1, 2 | 10,231 | 21,680 |
| 4 | 1, 3 | 7,170 | 12,930 |
| 4 | 2, 3 | 4,975 | 8,317 |
| 5 | 1 | 11,959 | 22,627 |
| 5 | 2 | 2,130 | 9,509 |
| 5 | 3 | 0 | 5,902 |
| 6 | 1, 2 | 5,826 | 13,025 |
| 6 | 2, 3 | 1,099 | 1,936 |

In particular the test at levels 1 and 3 uses the original parents for digit 3. Replacing these parents with the two parities would change the test. The extra fee for the whole table, before adding ordinary diagonals and the other prices, is respectively $5496746874674048/2^{60}$ and $5627670707333128/2^{60}$.


## 3. Reuse the lower bounds only on common amounts

Take the initial block through 43. Use $K=12421$ on both the old list and the main pair of upper and lower tables. Factor every modulus from the proposed minimum up to $K-1$. At either minimum only
$$
                     12420=2^2\cdot3^3\cdot5\cdot23
$$
lies wholly in the initial block. Delete it if present. Use $E=W_{\{3,5,23\}}/12420\le.0000794962965323$ in the integrated and signed estimates and $E_o=1/12420$ for the real trits. This argument uses [ALLOWANCE.md](ALLOWANCE.md), including all of its checks when the old list alone need not cover.

For the additional later candidates recompute the entire upper array $V^{\prime+}$ at the actual minimum and require the same linear slope as at 12421. Use (2) of [REUSE.md](REUSE.md) with the specified allowance $P$. All lower prices are on common old amounts. The preliminary mixed gap receives $E+P$ and each preliminary contrast allows $2(E+P)$ more. In the integrated calculation compute $D=J_1^+-\widehat J$ by (4) of that note, on the present masks and weights, and add $P-D$ to deductions. As a separate step replace the original coarse tail by $.0001436$, using the coefficient test and the continuation through two billion. For the trits use $E^*=.000145+P$ apart from $E_o$.

| Parameter | Minimum 12414 | Minimum 12401 |
|---|---:|---:|
| $P$ | .000085 | .000308 |
| $\epsilon_0$ | .0016 | .0011 |
| Single color $L_0$ | .21880 | .21908 |
| Surplus $\eta$ in the color test | .00608 | .00677 |
| Upper preliminary gap for the deficit bound | .011 | .0111 |

In both calculations take $\Delta=.064$, the odd rate $.59$, the two old odd reserves $.152,.055$, the vacancy price $.0038$ and the surplus multiplier $1/4$. At 12401 use [PRESSURE.md](PRESSURE.md) before cutting down the capacities. The larger deficit bound $111/8950$ there is used also in (3) of the five-type proof. At 12414 the original $11/895$ suffices.

For 12401 alone apply [BOTH.md](BOTH.md) to the same enlarged function. Use the lower array at 12421 on the full part of the difference. The upper array for the part omitting multiples of 15 must use the actual minimum 12401. The comparison by chains has odd root limit $10^{13}$ and binary exponent limit 24. All geometric estimates for the unrestricted table still use 28. The clipped losses in Section 6 of that note use the **new** full upper prices and the earlier lower prices on preceding depths. Thus the only omitted extension in these losses is beyond 1,500,000. No charge for an omitted new column is lost.

## 4. What to reproduce

[coupled_levels.py](proofs/coupled_levels.py) reads the proposed reserves and edge requests of the older binary certificate. The files named grouped, sibling-updates, signed-levels and extra-edges supply new diagonals, sibling multipliers, (1) and its single-digit version, and any extra requests. Use the files with the prefix `aligned-` only at 12401. The trit proposals come from the five-type calculation. The three auxiliary forms use the lower price at each tie in the old order, even where one direction can be determined.

At 12401 additionally change the multipliers on the existing three-level and four-word lists. Of 70,254 proposals, 52,593 survive. The program verifies the original direction of every constraint and accepts only nonnegative replacements. There are 117,780 extra requests for raw edges. Each is clipped together with its original request at the **one** verified capacity of that edge. These changes are made before forming a single matrix. Multipliers, prices on raw edges and ordinary diagonals play different roles.

| Magnitude | 12414 direct | 12414 complementary | 12401 direct | 12401 complementary |
|---|---:|---:|---:|---:|
| Unweighted increase, upper | .0000691188769040 | .0000625805109415 | .0002966370352754 | .0002900982117630 |
| $D$, upper | .0000448806387919 | .0000447442500192 | .0002679945458855 | .0002678576956388 |
| Five-type gain, lower | .0005708705580757 | .0005708693435158 | .0005744679330757 | .0005744667185158 |
| Joint payment before transfer changes, lower | 0 | 0 | .0002019186150978 | .0002019187809843 |
| Net gain at 3, lower | .0005646359175770 | .0005646347195444 | .0007633327199573 | .0007633317050879 |
| Rank charge, upper | .0000686526634522 | .0000688869832048 | .0000772191307314 | .0000774690075821 |

The joint payment is included in the net gain. Each row of the table is a bound in its own right. Run the commands once as written and once adding the option `--dense` to each.

~~~sh
python3 -B proofs/coupled_levels.py
python3 -B proofs/coupled_levels.py --alternate
python3 -B proofs/coupled_levels.py --advanced
python3 -B proofs/coupled_levels.py --advanced --alternate
~~~
