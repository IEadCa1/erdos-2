# Leave the seventh binary digit unseen

This note proves the intermediate bound of 20 rows. [PARTNERS.md](PARTNERS.md) keeps the capped comparison, strengthens the missing-mass estimate and gives the bound of 28 rows.

Suppose every modulus of a distinct cover is at least 10,001. Delete **all** rows with $128\mid m$, keeping the original moduli on the rest. We first lower-bound the mass uncovered by the retained list. The argument uses a price certificate with a positive tolerance for uncovered mass. Then we show how the deleted rows must supply compatible partners at the same point of the other coordinates. There is no restriction on the largest prime of a deleted row.

This test has a separate schedule [height128.txt](proofs/height128.txt) and price file [height128.txt.gz](proofs/height128.txt.gz). The program [height.py](proofs/height.py) constructs all its numerical bounds from the two inputs. The [sparse log](logs/height128.log) and [dense log](logs/height128-dense.log) use two integer matrix algorithms on the same comparison.

## 1. Capped completion

Use the first 11 primes, through 31, as the initial block $P$, the short horizon 239999, and $K=10001$. Put $O=P-\{2\}$. The retained list may still use later primes beyond this horizon, which enter the tail as in Section 14 of the main paper.

In the avoidance polynomial on the initial block, keep only old reciprocal allowances with $\nu_2\le6$. Denote the new full value by $\widehat Q$. The odd polynomial is unchanged. At a set containing 2 the polynomial is linear in the allowances of even rows, so $\widehat Q\ge Q$. The code recomputes every required subset and its initial comparison weights. The odd normalization $\lambda=Q_O/s_O$ stays the same. Old first-hit assignments and their deficit $h=\sum_i(q_i-x_i)$ now use just the permitted even moduli. Their survival identity is $\lambda s_P=\widehat Q+h$.

Through the finite horizon complete the list of permitted later moduli with $\nu_2\le6$. The process at every fixed odd root and binary exponent $r$ evaluates the ordinary table at $j=\min(r,6)$. In fact the counts at a remaining modulus $m>1$ are exactly the number of divisors $d$ of the odd root times $2^j$ satisfying $dm\ge K$. The old odd primes have unrestricted exponents. Insertion, increasing differences, the support tree and all binary contrast identities are unchanged. In particular the extra comparisons at 5 and 7 retain the same sources in (P) and (P3). At binary depth above six the actual increments vanish. We do not use the factor two for unrestricted copies in Section 9j.7.

To keep the original grid with slope $\Lambda$, for a mask of first moment $M$ use at $r$ the discount for $j$ plus $\lfloor(r-j)M\Lambda\rfloor$ in the grid's integer units. The upper envelope after subtraction is at least its original value at $j$. The direct upper and lower root entries simply use $j$. Recheck all increment intervals and the old mass identity. The first-moment treatment above $r=28$ is still valid.

## 2. A separate improvement of the tail

A coarser calculation already suffices to construct all the matrix data. Let $U$ be the scalar tail on the unrestricted completion with this schedule at the same horizon. The usual ratio argument applies to the actual retained old rows also with the larger list of allowed old rows. Thus a valid upper bound for the scaled tail is
$$
 \frac{\widehat Q+h}{Q}\,U=(1+h/\widehat Q)\widehat U,\qquad
 \widehat U=\frac{\widehat Q}{Q}\,U .
$$
The original proof permits any subset of the eligible prior rows in forming the distortion kernels. It needs only their pointwise density bounds for this use of the scalar tail.

Now apply the initial comparison to the capped completion itself. Use its own checked weights. At a binary hit the multiplier is $\min(r,6)+1$. More explicitly take $j=0,\ldots,6$ with masses $2^{-j-1}$ for $j<6$ and $1/64$ for $j=6$. Use the old odd product law with the mask weights for a binary miss at $j=0$ and a hit otherwise. Multiply the retained odd entries by $j+1$ and multiply their probabilities by the indicated mass. The first and third moments get the factors $j+1$ and $(j+1)^3$ respectively. Retained probabilities are rounded down, moments up, at scale $2^{118}$. The weights still depend on the original support. Capping does not change whether 2 is present.

[The tail program](proofs/binary_tail.py) propagates the lower law of multipliers through 239999 keeping factors through six. At a later prime $p$ the multiplier is one with probability $1-c_p/p$ and $1+e$ with probability $c_p(p-1)/p^{e+1}$ for $e\ge1$. Carry the full upper moments separately. Use the remaining short-range calculation through $10^7$ and [the sharper last estimate](TAIL.md). This gives $\widehat U'\le\widehat U$. Take only the guaranteed difference $\widehat U-\widehat U'$ as an additional deduction at the endpoint, retaining the original balance caps and coefficients.

## 3. A test with an allowed uncovered mass

Extend the product to include every prime and digit in the original list. Use the distortion rules determined by the retained rows only, and write $\mu$ for the resulting measure multiplied by $\lambda$. Let $F$ be the set left uncovered by all retained rows. To test $\mu(F)\le E$, disintegrate $\mu|_F$ over the old coordinates. Conditional on a surviving old point, the sum of the conditional bad probabilities and the conditional probability of $F$ is at least one. Consequently this additional nonnegative submeasure can be used along with the true tail, but with total at most $E$ regardless of $h$.

The integrated inequality of [MIXED.md](MIXED.md) therefore uses $G_*+E$. For any binary contrast of absolute value at most one, the unsigned mass available for the excess increases by at most $E$, and the integral of the new term against the contrast has absolute value at most $E$. Increase each original bound on the magnitude of a contrast by $2E$. Recompute the first contrast allowance in [NEIGHBORS.md](NEIGHBORS.md) from this larger cap. The price of every shared constraint and the treatment of old deficits are unchanged. None of the formulas require that the new measure itself have a density uniform on binary cells.

A strict separation proves $\mu(F)>E$. The mass varies with the original list and the prescribed rates. It is not a statement about the ordinary uniform density for every retained list.

## 4. Pair the required rows

Every row defining the retained law ignores binary digits above the sixth. Conditional on the lower six binary digits and the other prime coordinates, the higher binary digits are still uniform and do not affect $F$. At each of the 64 parents choose either child as the left one. On the scaled projection of $F$ to the parent and other coordinates, take both children at once. In each child draw the remaining binary suffix independently and uniformly. This gives two points of $F$, each of which must hit an original deleted row. Assign the first such hit on each side in a fixed order. Use half the projected measure, so each endpoint has precisely the original scaled marginal restricted to its chosen side.

This is a nonnegative flow of value strictly greater than $E/2$ on a bipartite graph of actual rows. Its edges join labels agreeing modulo 64 and differing modulo 128. The odd parts of the two congruences must be compatible modulo their gcd. Write $t=m/128\ge79$ and put
$$
 c(t)=\prod_{p\mid t,\ p>31}c_p,\qquad
 w(t)=\frac{c(t)}{128t}.
$$
The flow incident to this vertex is at most $w(t)$. Indeed the initial uniform factors have density at most one after scaling. At later primes the probability of each prescribed prime-power class conditional on preceding axes is at most its ordinary probability times $c_p$.

For two different indices $i,j$ write $g$ for the odd part of $\gcd(i,j)$. The flow on this pair is at most
$$
                        w_{ij}=\frac{w(i)w(j)}{w(g)} .
$$
The odd prescriptions jointly cost at most the reciprocal LCM times the product of the distinct required rate factors. The two suffixes pay their binary factors independently, with the common parent counted only once and the selected child factor $1/2$ included in our normalization. This gives the formula even when one binary prescription is much longer than the other.

Every vertex cover of this graph must have total price strictly greater than $E/2$. Sort the row prices and apply the bipartite matching argument in [SHIFTS.md](SHIFTS.md). This gives a lower bound on the number of disjoint pairs. For this particular assertion one can also use any prescribed translation changing only the seventh and higher binary digits and switching the seventh. Then the higher-bit requirement in (1) of that note is imposed as well. Use independent suffixes for the sharper pair-price formula above.

The total price of all vertices exceeds $E$. The total available price for one fixed odd part is at most twice that of its first admissible multiple by a power of two. The first index $t$ for an odd part is either odd or is even and less than $2\cdot79$. Thus sorting also gives a lower bound on the number of distinct odd parts.

## 5. From partner prices to a row count

Here is a finite improvement over the sum of the largest vertex prices. Test a proposed upper bound $N$ on the number of deleted rows. Choose $t_0>0$ and put $\alpha_i=\min(1,t_0/w(i))$. Pay this fraction of the flow at each endpoint. Each row costs at most $t_0$. On the remaining edges pay at most
$$
                 r_{ij}=w_{ij}(1-\alpha_i-\alpha_j)_+ .
$$
A bipartite graph on at most $N$ vertices has at most $\lfloor N^2/4\rfloor$ edges. For any $\tau\ge0$ spend this number times $\tau$ first and put $d_{ij}=(r_{ij}-\tau)_+$. For a triangle of possible indices take a common amount $\rho$ from all three $d$ values, leaving them nonnegative. At most two edges of the triangle can actually be used. Thus the upper sum of the original $d$ values can be decreased by $\rho$. Iterate only with the amounts still left on the edges. It follows that the proposed $N$ is impossible if
$$
      Nt_0+\lfloor N^2/4\rfloor\tau
        +\sum_{i<j}(r_{ij}-\tau)_+ - \sum_{\triangle}\rho_{\triangle}
                    \ \le\ E/2 .
$$
The inequality on the other side is strict. Each trial uses a separate upper bound.

[partners.py](proofs/partners.py) uses the schedule to tabulate $w(i)$ through 1000. For $i>1000$ with at most one factor above 31 the price is at most $(1000/489)/(128\cdot1001)$. With at least two factors it is at most $(1000/489)^2/(128\cdot37\cdot41)$, since every extra distinct prime reduces the bound. Both are below $22\cdot10^{-6}$. This is the cap used for every omitted entry in the sorted lists. All $t_0$ tried are larger, so no omitted vertex has a positive residual edge. Round the residual edges up to units of $10^{-15}$ before choosing $\tau$ and packing triangles. The code tries $t_0$ equal to 34, 35, 36, 38 and 40 millionths. For each trial it chooses among zero and several of the largest edge prices. The tests of this calculation include exhaustive cut enumeration on small graphs.

## 6. A degree bound from the same matching

The uniform test already gives at least 19 rows at $E=3/2000$. For the proposed size $N=19$, the matching of size at least eight forces at least eight vertices in each part, so every degree is at most $D=11$. The same method works whenever a lower bound $k$ on the matching is available, with $D=N-k$.

Choose $0\le a_i\le1$, $b_i\ge0$, and a common budget $T\ge22\cdot10^{-6}$. The fraction $a_i$ of incident flow costs at most $a_iw_i$. From the price of each remaining edge, let each endpoint absorb up to $b_i$ of the charge. At most $D b_i$ can be used at a vertex. Consequently the vertex part of the upper bound is
$$
                 NT+\sum_i(a_iw_i+Db_i-T)_+ .
$$
The remaining edge costs are bounded by
$$
            e_{ij}=(w_{ij}(1-a_i-a_j)-b_i-b_j)_+ .
$$
Sum over all candidate pairs and apply the same triangle reduction as in Section 5, now with zero common edge fee. Every unlisted vertex has $a_i=1$, $b_i=0$. Its ordinary price can still contribute to the vertex sum, which is checked over every index up to 1000. Every index above it costs less than $T$.

The [integer input](proofs/partners.txt) uses units of $10^{-15}$ for all three types of quantities. Its first line gives $N,k,T$ and every other line gives $i,a_i,b_i$. We round charges upwards before subtracting common budgets. The vertex bound is $0.0007040757552130$ and the final edge bound is $0.0000397104661570$, for at most $0.0007437862213700$ in total. This is strictly below $E/2=0.00075$. Thus 19 rows do not suffice.

A search for the prices can use the linear program minimizing the two sums of positive parts before the triangle step. The [example generator](search/fit_partners.py) restricts the sizes of the trial fractions to reduce its dimension. Verification accepts a proposed table only through the explicit inequalities above. No optimality of the proposed prices is assumed.


## 7. What changes in the LCM estimate

Already $E=0$ with a strict separation forces two occupied children in one parent, hence $v_2(L)\ge7$ for the least common multiple $L$. In Section 4 of [COMPRESSION.md](COMPRESSION.md) this improves the target at 2 from six to seven. Indeed 2 is never deficient, so no fold is required there. All other folds still preserve the cutoff. The product lower bound from that calculation can therefore be doubled. Both numerical comparisons are needed for this last statement.
