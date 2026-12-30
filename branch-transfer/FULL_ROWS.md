# Many original congruences agree on their entire smooth part

Write an original modulus as $d r$, with $d$ its entire part on primes through 31. The assigned class determines a residue modulo $d$. Two assignments agreeing there agree modulo **every** prime power in $d$, up to the exponents in the modulus. This is a different test from asking just for agreement on some fixed low digits.

Here we assume a finite cover by distinct moduli all at least 10001. Use only $2\le d\le131072$. Restrict $r$ as in [the complete product argument](SHARED_PRODUCTS.md), with 3 to 19 different prime factors from 37 through 1499977 and at most a single square of a non-largest prime. At a given $d$ the different columns in a family have different $r$. No disjointness between their sets of large primes is assumed.

## 1. Give each possible smooth part a different price

Let $b\ge1$ be the desired number of columns with one common residue modulo $d$. Call $d$ successful if it has such a family. An unsuccessful $d$ has at most
$$
                           (b-1)d                                  \tag{1}
$$
original columns in this range by the pigeonhole principle. The factor $d$ is the number of possible labels. A separate test can require $d\ge L$ and $m\mid d$.

Fix $m$ throughout one test. For each smooth root $N\le10^{13}$ let $t=\tau(N)$ and let $u_N$ count its divisors with $2\le d\le131072$ and $m\mid d$. Put $a=\lceil12u_N/t\rceil$. If $a=0$ skip this root. Impose the possibly stronger requirement $d\ge L$ only when selecting payments. The original class $g$ is unchanged. Put $\alpha=(g,a)$ and define
$$
                       W_{\alpha d}=\sum_{N\in\alpha,\ d\mid N}\gamma_N
$$
for each eligible $d$. The weights $\gamma_N$ are the same reduced weights as in the joint difference and shared-product calculations. They are exact at their stated grid. The divisor count $u_N$ can be larger than the number of terms we will use.

Use the coverage gap $G$ from [SHARED_PRODUCTS.md](SHARED_PRODUCTS.md), equation (3). Choose a single one of the six hinge allocations for the entire subclass $\alpha$. For $r$ at one active history use $\theta_r$ for its share, $L_r$ for the inverse hit factor including $q/c_q$, and take any fixed $\lambda_{\alpha d}\ge0$ per eligible row. In units $c_q/q$ issue the gross receipt
$$
                  \min\{1,\,12\theta_r/a,\,\lambda_{\alpha d}L_r\}.    \tag{2}
$$
For an actual column $dr$ subtract $\lambda_{\alpha d} L_r$. The net is then nonpositive. Otherwise the charge is at most one. The gross total at a column $r$ is at most $12u_N\theta_r/a\le t\theta_r$, so the full-hinge constraint holds as well. These two bounds apply after restricting to **any** subset of the eligible smooth parts.

Integrate over forced histories as in Section 3 of the shared-product note. For one fixed $N,d,r$ the total debit costs at most $\lambda_{\alpha d}$. This cancellation applies separately for each column and with the same original label at all histories. For an unsuccessful $d$ the whole integrated debit is at most $\lambda_{\alpha d}(b-1)d$ before multiplying by its weight.

## 2. Count different successful row factors

For clipping policy $p$ take $V_{\alpha p}(\lambda)$ to be a lower gross receipt (2) summed on the common history process, including the terminal factors but before applying the smooth weights. Put
$$
     H_{\alpha d}(p)=W_{\alpha d}
          \max\big(0,\max_{\lambda}\{V_{\alpha p}(\lambda)
                                    -\lambda(b-1)d\}\big).           \tag{3}
$$
Here $\lambda$ need only range over the 107 trial powers already used in the rectangle calculation. Any subset of these powers is sufficient. First fix $p_\alpha$ by maximizing the sum of (3) over the eligible $d$ with $d\ge L$. Then set $J_d=\sum_{\alpha} H_{\alpha d}(p_\alpha)$. A different price may be selected for each $d$ at this same policy. Switching the clipping policy separately at each row would require a new proof of simultaneous affordability.

We have proved
$$
                       \sum_{d\ {\rm unsuccessful}} J_d\le G.        \tag{4}
$$
We can ignore successful $d$ from the very start of the payment. The already chosen policies on the remaining rows still fit every hinge. If there are fewer than $k$ successful $d$, removing the largest $k-1$ values $J_d$ cannot leave more than $G$. A strict comparison in the other direction therefore forces $k$ different successful smooth parts. The families associated to these parts have disjoint original moduli by unique factorization. Their actual repeated residues may be different.

A useful feature of (3) is that the debit slope can depend on the denominator of the label. Bounding all denominators by 131072 before selecting a price would give up this information.

## 3. Units and finite checks

[full_rows.cpp](proofs/full_rows.cpp) rebuilds the smooth classes using the exponents and divisors through 92. It also lists **all** divisors through 131072 at each positive-weight smooth root to evaluate the weights of Section 1. Exactly 6,948 different smooth numbers through this limit include 1. The candidate list omits 1. The kernel checks the number of initial roots, divisor counts, the original class weights and their minimum heights, and the eligible totals. Its history calculation is the one from the shared-product note.

Let $A=2^{60}$. At the rough bin $z$, share endpoint $h/32$ and price $\lambda=2^{-k/4}$, take the minimum of
$$
 A,\qquad \big\lfloor 12Ah/(32a)\big\rfloor,\qquad
                   \big\lfloor A2^{(z-k)/4}\big\rfloor
$$
as the integer rate for (2). Use the original lower interpolation on rough factors and shares. Each application is valid since the minimum in (2) is nondecreasing and concave in the respective argument. The other arguments can be held fixed. Round gross receipts down throughout. [The driver](proofs/full_rows.py) rounds the debit coefficient $A\lambda$ upwards by an integer fourth-power check.

A gross receipt may safely be capped at $4A$ units before multiplying by a weight. After weighting, (3) and (4) have denominator $A^2$. For each subclass the price search uses affine functions of $(b-1)d$. Restricting the list to an envelope and choosing a line by a monotone scan can only select a valid offered price. The maximum over policies is taken on the integer lower totals. With $\sum_g AW_g<7A$, and the eligible weight in each class no larger than $AW_g$, the total is below $28 A^2<2^{125}$. Also $b\le10^9$ and $d\le131072$, so $(b-1)d$ fits the signed 64-bit slope and its product with $A$ fits signed 128-bit arithmetic. Earlier products of wide masses with a rate are split at $A$.

For a claimed $k>0$ the driver checks that after $k-1$ removals the remaining integer sum is strictly greater than $81450123175714708\, A$. It also checks that after $k$ removals the comparison no longer forces a further success. A failure at this step says nothing about an upper bound for the number of families.

~~~sh
python3 -B proofs/full_rows_tests.py
python3 -B proofs/full_rows.py
~~~

The [local checks](logs/full-rows-tests.log) include price envelopes, wide products, different divisor counts and finite random lists of actual labels with an independent recount of the successful row factors.


## 4. Family sizes in a hypothetical cover

The [GNU calculation](logs/full-rows.log) and [Clang calculation](logs/full-rows-clang.log) agree exactly. The 451 choices of test include the following. The first column is the requested common residue multiplicity $b$. For each entry count different smooth parts $d$ with the indicated property. Each line in one column is an order-statistic constraint on the **same** set of family sizes.

| At least $b$ rows on one residue modulo $d$ | $d\ge2$ | $2\mid d$ | $4\mid d$ |
|---:|---:|---:|---:|
| 1 | 807 | 374 | 124 |
| 10 | 523 | 234 | 72 |
| 100 | 346 | 141 | 35 |
| 1,000 | 213 | 74 | 11 |
| 10,000 | 118 | 31 | 1 |
| 100,000 | 54 | 8 | — |
| 500,000 | 25 | 1 | — |
| 1,000,000 | 16 | — | — |
| 2,000,000 | 10 | — | — |
| 4,000,000 | 5 | — | — |
| 6,000,000 | 3 | — | — |
| 10,200,000 | 1 | — | — |

One may impose a lower bound on $d$ itself. For example, there are at least 22 different $d\ge128$ with families of size at least 10,000. There are at least five different multiples of four $d\ge128$ with families of size at least 100. In each of these statements agreement is on the entire $d$. Even for $12\mid d$ we obtain at least two different $d$ with at least ten rows each.

For each $d$ choose a largest family on one residue and let its size be $N_d$. Sort these sizes in decreasing order. For the $j$th size take the largest $b$ for which a test implies at least $j$ different successful $d$. This uses all the tests simultaneously without presuming which $d$ realize them. For the subcollection of multiples of $m$, one may include tests about multiples of any multiple of $m$. Summing the resulting lower profile, and then summing its binomial coefficients of order two, gives the following [corollaries](logs/family-totals.log).

| Restriction | Members of the chosen families | Unordered pairs within one family |
|---|---:|---:|
| Any $d\ge2$ | **56,992,134** | **118,544,216,109,325** |
| $2\mid d$ | 2,122,770 | 213,938,778,335 |
| $3\mid d$ | 183,420 | 2,036,601,030 |
| $4\mid d$ | 40,622 | 90,983,565 |
| $6\mid d$ | 6,440 | 5,557,845 |
| $8\mid d$ | 181 | 5,265 |
| $12\mid d$ | 25 | 90 |

The pair count counts different pairs of original rows. It is not a bound on the number of simultaneous solutions of two congruences. If two rough parts share prime factors, the original residues can still conflict at these common primes.

[family_totals.py](proofs/family_totals.py) reads a checked full log and computes these consequences. For a specified log it checks the positive margins again before using the counts. Run it after the full program, or use the supplied log as follows.

~~~sh
python3 -B proofs/family_totals.py logs/full-rows.log
~~~
