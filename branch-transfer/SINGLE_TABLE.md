# A single cutoff for the old assignments and the joint later values

This calculation uses $K=12427$ throughout. The intermediate proof at 12428 explains why this change is worth testing. Removing a possible row costs its full scaled allowance. When the row enters the initial list instead, it also changes the avoidance weights and the first-hit prices. In the new calculation all such changes enter before the signs of the products are checked.

## 1. Start the proof again at the stated cutoff

Assume all moduli are at least $12427$. Use the initial primes through 43 and the original numerical rate list [schedule12465.txt](proofs/schedule12465.txt). Its name records the experiment from which the rates were taken. The integer programs both receive the new threshold. The old assignment bounds $q_i$, all the $Q_I$ and $W_J$, the scalar tail and all root intervals are rebuilt. In particular
$$
    12427=17^2\cdot43,\quad 12432=2^4\cdot3\cdot7\cdot37,\quad
    12441=3\cdot11\cdot13\cdot29,\quad 12464=2^4\cdot19\cdot41
$$
are ordinary eligible initial moduli. They are omitted neither from the initial allowances nor from the definitions of the actual assignment events. An absent actual row receives assignment zero. There is no uncovered charge for deleting these four rows.

Use $F$ for the enlarged complete list through 1500000 at this one cutoff. Apply the comparison to $F^+$ completed at two billion. In [CONTINUATION.md](CONTINUATION.md) Sections 1–3 there is no extra column below $K$. Only $X$ and the cubic tail $Z$ are needed. The height test uses the scalar envelope of [REUSE.md](REUSE.md) Section 4. The support coefficient check is repeated at $K$ itself. In particular $X+Z\le0.0001436$ suffices, so the preliminary comparison may use the original crude tail $U_\infty$, and the integrated comparison may replace its constant by $0.0001436$. Keep the old deficit coefficient using $U_\infty/Q$.

There is no subtraction involving a second table. Use the combined finite upper expression in Section 5 of [MIXED.md](MIXED.md), with both the baseline and the binary increments at $K=12427$.

## 2. Price requests and the seven forms

Use the method of [DEMAND.md](DEMAND.md) with
$$
 E_o=0,\quad P=0,\quad E^*=.000145,\quad
 \epsilon_0=.0012,\quad L_0=.21868,\quad
 \rho=.19,\quad\ell=.0037,\quad\eta=.0067,\quad\tau=.25 .
$$
The excess $E^*-(X+Z)$ covers $hZ/Q<10^{-6}$. Since no modulus below $K$ is inserted, the only increase of the unweighted list is the horizon extension. The proposed ternary capacities and link fractions [joint-total.txt.gz](proofs/joint-total.txt.gz) are read at their stated values. The edge caps, available masses, the largest-three tests and the vacancy fee are all checked afresh. Apply the simultaneous correction at 5 and 7 after retaining the ternary gain.

The binary proposal is stored as two parts. From [haar12465.txt.gz](proofs/haar12465.txt.gz) use the reserve suggestions, the exponents, the edge requests, and all the link and word prices. Use [local12427.gz](proofs/local12427.gz) for the ordinary diagonals, one line of 16384 integers per level, in units $2^{-60}$. Rebuild the actual support and residual-label coefficients from the new tables. Both recurrences take the smaller of an edge request and its actual available price. All paid requests must be found, and the remaining graph is recomputed from these selected entries. The same clipping convention already used for the complementary calculation is therefore applied to both. A large suggestion cannot increase a capacity. The unused-amount calculation of [DEEP.md](DEEP.md) Section 4 takes the minimum with the pre-existing cap as well.

The three auxiliary forms of [CONTRAST_BUDGET.md](CONTRAST_BUDGET.md) use the proposals [contrast12427.txt.gz](proofs/contrast12427.txt.gz). Like the main binary forms, they have 16384 coordinates each. The middle auxiliary form has no rank term. Its input is a first-digit matrix, as are the auxiliary forms bounding the other two levels.

The verifier is [exact_cut.py](proofs/exact_cut.py). Only a run with all seven matrix tests and a strictly positive final separation establishes the requested numerical inequality. Earlier bounds, optimizers and stored logs are not hypotheses.


## 3. Direct and complementary arithmetic

| Quantity | [Direct](logs/exact12427.log) | [Complementary](logs/exact12427-alt.log) |
|---|---:|---:|
| $G_*$, upper | .0105302312250638 | .0105368748793603 |
| Original tail less new cap, lower | .0000422946717346 | .0000524129459043 |
| Reduction of the rank cost, lower | .0000434860173877 | .0000435574210031 |
| Total deduction, lower | .0105461283785037 | .0105560610906141 |
| Endpoint, upper | .9999841028465600 | .9999808137887461 |
| Separation, lower | .0000158971534400 | .0000191862112539 |

The two reductions in the middle are already included in the total deduction. Applying the comparison under its stated assumptions excludes minimum 12427 and gives $C_{90}\le12426$. The two sets of arithmetic have common analytical assumptions. In particular the proof must not be interpreted as two independent reviews of those assumptions.

~~~sh
python3 -B proofs/exact_cut.py
python3 -B proofs/exact_cut.py --alternate
python3 -B proofs/exact_cut.py --dense
python3 -B proofs/exact_cut.py --alternate --dense
~~~
