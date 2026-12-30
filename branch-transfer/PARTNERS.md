# Coupling the later binary digits of the same missing set

We give a second calculation for [HEIGHT.md](HEIGHT.md), using the same binary cap and the same three matrices. It uses a larger permitted uncovered mass and a more detailed argument about the deleted rows. The two calculations are separate.

**Claim under the comparison used here.** If all moduli of a distinct cover are at least 10,001, then at least **28 original moduli are multiples of 128**. Among these moduli there are at least nine distinct odd parts. There is a matching of at least nine disjoint pairs between the two lifts of the seventh bit, compatible on their lower binary digits and all common odd prime powers. The matching and the assertion about distinct odd parts are separate conclusions.

There is no restriction on the largest prime in a row being counted. The derivation of the numerical premise uses the comparison of the main paper. The coupling and the finite inequalities below make sense for any positive lower bound on missing mass.

## 1. A better premise for the flow

Delete every row with $128\mid m$. At $K=10001$ use the old block through 31, the horizon $L=239999$, the capped avoidance polynomial $\widehat Q$ and the restricted comparison of Sections 1–3 of the height note. All binary exponents in the retained list stop at six. The aim is to prove that its scaled uncovered mass exceeds
$$
                         E=163/100000 .
$$
Use the original restricted rates through $L$, then $\delta=1/2$ through $M=2000000000$, then $511/1000$ for the infinite remainder. These rates apply to the new proof. The auxiliary earlier tail estimates in the program are only allowances for the finite comparison.

We apply [CONTINUATION.md](CONTINUATION.md) with no new row below the cutoff, so the shock at 103 is absent. The comparison at 5 and 7, including the old assignment terms, is the same as for the restricted list. No payment for higher odd primes is taken. Equation (4) in the continuation note is checked on all 1024 supports. Thus the change in the finite comparison costs at most
$$
       X=\mathbb E\, W_{\operatorname{supp}N}
                    G_{37}((1+\min(e,6))\tau(N)).                  \tag{1}
$$
Here $N$ is the odd old root, $e$ the independent binary exponent, $W_S=Q_{O\setminus S}$, and $G_{37}$ is the nonnegative upper recursion for the increment from 37. Capping commutes with all later prime insertions. It changes the initial height but leaves the multiplier rule at each later prime intact.

### A stronger sufficient test for the low branch

In addition to Section 5 of the continuation note, maintain an upper function $V$ for the scalar comparison in which all exclusions are dropped and every later prime pays the hinge with its full kernel. It is increasing in height. Within a block of first prime $p$ use this function at the start of the block, or at the next stage for a singleton. Use the linear upper slope $\Lambda$ from the same point. At height $t$, the future increment at any prime in this block is at most
$$
                \frac{V(2t)}p
                  +\frac{\Lambda t}{p^2}\left(3+\frac1{p-1}\right).  \tag{2}
$$
Indeed drop the nonnegative miss value, use the explicit upper function at exponent one, and apply the conditional linear mean at exponent two and above. Earlier stages of the enlarged scalar envelope only increase the bound. The two terms in (2) decrease with the prime when the bounding functions are fixed. If (2) plus $t/(p-1)$ is at most one, the low branch is available below the pure threshold. Use this additional test in the same block calculation. The two sufficient tests can be used by taking their union.

### The initial law

For odd supports use the exact weighted first moment with upward rounding, and a lower mass table at the scale $2^{118}$ from the initial-law calculation in the upstream scalar program. For the binary multiplier $e+1$ use probabilities $2^{-e-1}$ for $e=0,\ldots,5$, and $1/64$ at $e=6$. Evaluate (1) by subtracting a lower discount from the linear upper moment. At $v=(e+1)t$ the discount is at least
$$
              \max(0,\Lambda v-G_{37}^+(\lceil v\rceil_{\rm grid})).
$$
Use zero beyond the grid. The weighted bound and the unweighted upper expectation are both valid. The tail $Z$ above two billion can retain the full, uncapped third moment, which only increases the estimate.

| Quantity | Mantissa 512 | Mantissa 256 |
|---|---:|---:|
| Support-weighted $X$, upper | 0.0010422226118766 | 0.0010422418977684 |
| $Z$, upper | 0.0000004201213749 | 0.0000004201213749 |
| $X+Z$, upper | 0.0010426427332514 | 0.0010426620191432 |

Both use maximum relative block width $1/2048$. Retain the original unrefined allowance $\widehat U$ for the deficit and contrast tests. At the final comparison take just $\widehat U-1043/10^6$ as a credit, replacing the earlier tail improvement in full. Recompute the contrast bounds and the directed payments with the larger $E$. Each calculation gives deduction at least $0.0053026584343158$, required excess at most $0.0053011756581489$, and endpoint at most $0.9999985172238331$. Hence the scaled missing mass exceeds $E$.

## 2. Assign a shortest active prefix

Project the missing set onto the first six binary digits and all odd coordinates. The higher digits are uniform conditional on this base, since neither the retained rows nor their kernels read them. Use half the scaled measure of the base. Its mass is strictly greater than $E/2$.

Index a deleted row by $i=m/128\ge79$, write $i=2^{d_i}o_i$ with $o_i$ odd, and choose the two values of bit seven as sides 0 and 1. Its side is fixed by the actual congruence. At each base point sample a uniform high suffix independently on each side. Assign the first active hit on each side in order of increasing $d_i$, with fixed ties. Denote by $p_i$ the conditional probability of selecting row $i$ on its side. On each side $\sum p_i=1$. We always have $p_i\le2^{-d_i}$.

For opposite-side pairs $i,j$ let $f_{ij}$ be the integral of $p_i p_j$ against the half measure. Use the same weight in the opposite orientation and put zero on same-side pairs. An edge is used only if the two rows agree on the low six bits and the common odd prime powers. The unordered total $\sum_{i<j} f_{ij}$ is strictly greater than $E/2$, and $f_i=\sum_j f_{ij}$ is the integral of $p_i$.

**Priority constraint.** If $j$ is even then for every $i$
$$
                 2^{d_j}f_{ij}\ \le\ \sum_{k\ {\rm even}}f_{ik}.     \tag{3}
$$
Here even refers to the index $m/128$. On the side opposite $i$, an active odd index wins for every high suffix. If none is active, the total conditional probability on even indices is one. In the first case $p_j=0$. In the second case $2^{d_j}p_j\le1$. Multiply by $p_i$ and integrate. This proves (3) simultaneously for the entire graph. Without priority a full row could be assigned only after a half row. The right side condition would then fail.

The stronger weighting in (3) reflects a feature of the real binary tree. For instance a row prescribing two additional bits can receive only one quarter of its partner's entire payment to the even indices. The bound uses the same assignments as the row and pair charges.

## 3. Capacities after avoiding old odd rows

Write $S_i$ for the old odd support of $i$. In the notation of the height note put
$$
 w_i=\frac1{128i}\prod_{\substack{p\mid i\\p>31}}c_p,\qquad
 v_i=W_{S_i}w_i,\qquad
 C_{ij}=W_{S_i\cup S_j}\frac{w_iw_j}{w_{\gcd(o_i,o_j)}} .
$$
Then
$$
                    f_i\le v_i,\qquad f_{ij}\le C_{ij}.              \tag{4}
$$
The scaling and the independent suffixes give the factors $1/128$ and $2^{-d_i-d_j}$ in the pair estimate, as in Section 4 of the height note. For the odd part, only the least common multiple is specified. At each later prime use the density bound once. All points avoid the retained old odd rows off the indicated support. This event is independent of the old prescribed digits, and its scaled mass is at most $W$ by the old survival ratio. This proves (4), including for a vertex by itself.

For $i>1000$ we have $v_i\le22\cdot10^{-6}$. For at most one later prime use $c=1000/489$ and $i\ge1001$. For at least two start with 37 and 41 and use $c^2/(128\cdot37\cdot41)$, with additional prime multipliers decreasing the bound. This cap is valid under the new rates too.

The largest eight prices together give less than $0.000804$, whereas $E/2=0.000815$. Since every vertex cover has price greater than $E/2$, the bipartite matching bound gives at least nine disjoint edges. For a fixed odd part the sum over all admissible indices with that odd part is at most twice the largest one. A largest choice has odd index, or an even index below 158. Sorting these possibilities gives at least nine distinct odd parts. As in [SHIFTS.md](SHIFTS.md) the matching bound based only on vertex prices works for a specified binary displacement as well. For the pair prices we use independent high suffixes.

## 4. A certificate for a fixed pair of side sizes

Suppose at most 27 vertices have positive weight. The smaller side has size $l$ with $9\le l\le13$. Use budgets $n_0=l$, $n_1=27-l$. These bound the sizes even when fewer than 27 vertices occur. The labels of sides 0 and 1 can be exchanged so the smaller side comes first.

For a vertex $i$ placed on side $s$ choose nonnegative $\alpha_{si},\eta_{si},b_{si}$ and nonnegative weights $\beta_{sij}$ on even neighbors with
$$
                   \eta_{si}+\sum_{j\ {\rm even}}\beta_{sij}\le\alpha_{si}.
$$
Use the following fractions on an incident pair.
$$
     A_s(i,j)=
       \begin{cases}
        \alpha_{si}&j\ \text{odd},\\
        \eta_{si}+2^{d_j}\beta_{sij}&j\ \text{even}.
       \end{cases}
$$
Equation (3) gives $\sum_j A_s(i,j) f_{ij}\le\alpha_{si}f_i$. In particular an individual fraction can exceed one. On the ordered pair with $i$ on side zero, $j$ on side one, an upper bound on what is left to pay is
$$
                      C_{ij}(1-A_0(i,j)-A_1(j,i))_+ .             \tag{5}
$$

**Charging several edges together.** Choose any ordered list of distinct vertices and a nonnegative price $q$. This price can pay $q$ once on every edge between two listed vertices. Put a cost $\lfloor a/2\rfloor q$ on the vertex at position $a$ starting at one. If $r$ of these vertices occur, the total of their costs is at least the sum of the first $r$ costs, which is $\lfloor r^2/4\rfloor q$. This pays for every crossing edge among them. Arbitrarily many lists may be used by subtracting their total prices once from (5).

A common price $\rho$ can pay $\rho$ per pair at cost $n_0 n_1\rho$. Also subtract $b_{0i}+b_{1j}$ per pair, putting costs $n_{1-s}b_{si}$ on each participating vertex. Split each remaining positive amount arbitrarily between its two endpoints. For each candidate vertex and each of its two possible sides, let $D_{si}$ sum the resulting assigned amounts for all possible neighbors, the ordered-list costs, and
$$
                  \alpha_{si}v_i+n_{1-s}b_{si}.
$$
Thus absent neighbors may have been charged in full. With thresholds $T_0,T_1\ge22\cdot10^{-6}$ we have proved the upper bound
$$
 n_0 T_0+n_1 T_1+n_0n_1\rho+
                 \sum_i\max(0,D_{0i}-T_0,D_{1i}-T_1).              \tag{6}
$$
The maximum here is important. An individual modulus can occur at most once in the system, hence at most one of its two sides is present.

More generally one can add $\mu$ to the row fraction on the first side and subtract the same amount on the second, without changing the sum of the actual incident charges. Pay the positive part of each shifted fraction and require $T_s$ to cover the shifted omitted-row bounds. The supplied side files use $\mu=0$.

## 5. Integer check of the row count

The [side lists](proofs/side-prices/) have one file for each possible smaller side. The [verifier](proofs/side_prices.py) computes every pair price and both orientations. A line starting with a letter specifies the following input.

* A vertex line with tag **v** gives index $i$, then $\alpha,\eta,b$ on each side. A shared file gives one triple for both.
* A priority line **b** gives the side, endpoints and $\beta$. A shared file omits the side.
* A split line **e** gives two endpoints and a proposed amount for the first. Clip to the remaining positive cost. In a shared file always allocate to the smaller index first.
* An ordered-list line **c** gives the distinct indices followed by the common price.

The header contains 27, $l$, the two thresholds and the common edge price. A sixth integer indicates a shared file and specifies $\mu$. Every price and fraction has denominator $10^{15}$. If the sum of the priority weights plus $\eta$ exceeds a proposed $\alpha$, raise the latter to pay for it. Positive products with the capacities are rounded upwards. Unlisted vertices use both fractions one, all additional payments zero, hence no edge with such a vertex needs any further charge.

| Budgets | Upper bound in (6) |
|---|---:|
| 9, 18 | 0.0007778775331190 |
| 10, 17 | 0.0007947609197640 |
| 11, 16 | 0.0008129638492710 |
| 12, 15 | 0.0008128029923330 |
| 13, 14 | 0.0008095849011050 |

All five are below $0.000815$. Thus at least **28** original rows are required. As a shorter intermediate check, [branch_prices.py](proofs/branch_prices.py) uses a single set of prices, an upper degree of 18 and at most $\lfloor26^2/4\rfloor$ pairs to exclude up to 26 vertices. The full side calculation has no need to assume the answer to this smaller test.

## 6. Further digits on the same graph

The priority construction gives a separate hierarchy of simultaneous constraints. Number hidden bits starting with bit seven as number one. At level $r$ keep the earlier hidden bits the same, flip bit $r$, and sample independent higher suffixes. Use a uniform common prefix. Whenever a selected row sees bit $r$, every shallower active prescription at the common prefix would have taken priority. Hence both endpoints see bit $r$, or the two assignments coincide at a shallower row. In the latter case discard this pair.

For every row that sees the bit the marginal is exactly the same $f_i$ as before. More explicitly take half the sum of both possible orientations at a given parent, or start there with the first child specified as on the left. A pair of seeing rows participates at most at one level, the first differing bit of their prescribed prefixes. At level $r$ its upper price is $2^{r-1} C_{ij}$, since the $r-1$ shared prefix requirements are each counted only once. This permits transferring any fraction of a row's charge to its partner at a deeper split, accounting for the level at which each pair can occur. The numerical test in Section 5 needs only the first split and the priority constraint (3).

[branch_tests.py](proofs/branch_tests.py) checks 390 full binary trees with 19,795 positive pairs and 88,560 assignments for the ordered-list bound. The argument applies to arbitrarily many hidden bits.

## 7. Reproduction

~~~sh
python3 -B proofs/height_more.py
python3 -B proofs/height_more.py --dense
python3 -B proofs/side_prices.py
python3 -B proofs/branch_tests.py
~~~

The first two calculations independently recompute the missing mass and the finite prices. The third uses that missing-mass premise and checks the five upper estimates only. The [optional search](search/fit_branch.py) solves a floating-point linear program for candidate row prices and checks the exported integer file. At each new round it can add ordered lists that were violated by the previous fractional solution. None of its numerical optimization results is taken on trust by the proof.
