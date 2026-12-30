# Complete products with repeated low residues

The [common row calculation](SHARED_PRODUCTS.md) forces full products $d_i r_j$ of actual moduli. How much of a rectangle can we retain while asking that all of its prescribed residues agree? There are two different questions.

* **Uniform.** Require one residue modulo $m$ throughout the entire product.
* **By row.** For each $i$ require one residue modulo $m$ for all the $d_i r_j$, with different rows allowed to choose different residues.

Each $d_i$ is a multiple of $m$, so every cell has a well-defined label to compare. All row factors divide one integer $N\le10^{13}$ with no prime divisor greater than 31. The column factors have 3 through 19 distinct prime divisors between 37 and 1499977 inclusive. The largest prime has exponent one. At most one other prime can occur to exponent two, and all remaining exponents are one. Both factor lists have no repetitions. All cross-products must occur in the original cover.

The assumption for every consequence here is that a finite system of residue classes with pairwise different moduli at least 10001 covers the integers. The proofs compare actual residues modulo $m$. They do not prescribe the other digits or assert that the classes in a rectangle have a simultaneous intersection.

## 1. An incidence with color

At a root $N$ divisible by $m$, exactly $t'=\tau(N/m)$ of the $t=\tau(N)$ row factors are eligible. Indeed $d\mapsto d/m$ bijects them to the divisors of $N/m$. Ignore other roots. Let $a_{r,c}$ count the eligible rows that have the current column $r$ in the actual system, with prescribed residue $c\bmod m$. Put $a_r=\sum_c a_{r,c}$. A given row-column pair has at most one such color by distinctness of the moduli.

Suppose there is no uniform rectangle with $s$ rows and $b+1$ columns. For $t'\ge s$,
$$
                    \sum_r\sum_{c=0}^{m-1}
                 \frac{\binom{a_{r,c}}s}{\binom{t'}s}\le m b.         \tag{1}
$$
Take an $s$-subset of the eligible rows and one color. There are at most $b$ successful columns. Sum and reverse the counts.

For absence of a rectangle with agreement by row, take a whole list of $s$ colors on the selected rows, in increasing row order. There are now $m^s$ lists and every occupied $s$-subset of a given column contributes to exactly one. Thus
$$
                   \sum_r \frac{\binom{a_r}s}{\binom{t'}s}
                                  \le m^s b.                        \tag{2}
$$
In particular one can handle this version by choosing a good set of rows first and applying the pigeonhole principle to its color vectors.

## 2. The cheapest distribution of colors

Write $l=m$ in (1) and $l=1$ in (2), with respective debit counts $M=m$ and $M=m^s$. If $a=l z+v$ with $0\le v<l$, the fewest monochromatic $s$-subsets of an $a$-element set partitioned into $l$ colors is
$$
                  C_{l,s}(a)=l\binom zs+v\binom z{s-1}.            \tag{3}
$$
The convention is zero when the upper index is too small. Transferring one position from a cell of size $h$ to one of size $k$ with $h\ge k+2$ decreases the count by $\binom{h-1}{s-1}-\binom{k}{s-1}\ge0$. A balanced distribution attains (3).

For $u\ge0$, take the lower price
$$
        P_{l,s,n}(u)=\min_{0\le a\le n,\ a\in\mathbb Z}
                \left(1-\frac an+u\frac{C_{l,s}(a)}{\binom ns}\right).
                                                                        \tag{4}
$$
It is increasing in the weak sense and concave in $u$. For the search, the difference between consecutive expressions in (4) is
$$
                  -\frac1n+u\frac{\binom{\lfloor a/l\rfloor}{s-1}}
                                       {\binom ns}.
$$
The indices can therefore be found by binary search. When $n\le l(s-1)$ with $s>1$, the price vanishes, so no test is needed.

For $n\le t'$ a single common estimate is valid for the entire group. To see this, fix a column on the $t'$ eligible positions, with each position absent or carrying one of $l$ colors. Select $n$ positions uniformly without replacement. The mean missing fraction stays the same. The mean fraction of monochromatic $s$-subsets also stays the same because a uniform $s$-subset of the sample is uniform among the original $s$-subsets. Each sample pays at least (4) after first minimizing over distributions at the observed count. Consequently
$$
       P_{l,s,n}(u)\le 1-\frac{a_r}{t'}+u Z_r
$$
with $Z_r$ the true column summand in (1) or (2). In (1) this includes the color sum. This argument does not rely on two columns being exposed in the same history.

## 3. Paying only for multiples of the chosen modulus

Retain the exposure rule from Sections 3 and 4 of [the common row note](SHARED_PRODUCTS.md). At a single original smooth class $g$, retain all its original lower counts and upper exclusions. Partition the eligible roots for the purpose of this calculation by
$$
                  h=\left\lceil12t'/t\right\rceil,\qquad f^+=h/12 .
$$
Each subclass $\alpha=(g,h)$ has a lower count $n=\min t'$ and weight $W_\alpha'=\sum_{N\in\alpha}\gamma_N t'$. Only roots with positive rounded weight are needed. The calculation uses a separate partition for each requested $m$.

Take the full-history share $\theta_r$ at column $r$, including the choice of one of the six clipping factors. In units of $c_q/q$ at the terminal prime issue
$$
              t'\min\left(\theta_r/f^+,\,
                                P_{l,s,n}(\lambda_\alpha L)\right)
$$
and subtract a debit $t'\lambda_\alpha L Z_r$, where $L=(q/c_q)\prod_{p\in J}p^{e_p}/u_p$. The gross amount fits the old hinge share since $t'/f^+\le t$. The positive part after subtraction is at most $t'-a_r$. These are missing **eligible** rows, so the paid sum fits the full comparison with the actual system. In particular an occupied cell of a different color incurs no false missing-row charge.

Integration cancels the forced hit factors in $L$ as in the common row proof. For each $N$ the total debit is at most $t'\lambda_\alpha M b$ if the proposed rectangle is absent. Write $Y_{\alpha k}$ for the integer gross lower receipts at $\lambda_k=2^{-k/4}$, $k=0,2,\ldots,212$. The same strict test as (7) of the common row note applies with $b$ replaced by $M b$ and $AW_g$ by $AW_\alpha'$. The best choice or no payment may be made separately at each subclass.

## 4. Integer details

The [C++ program](proofs/residue_products.cpp) enumerates the original 4,326,835 smooth roots a second time using exponents and all divisors through 92. It recomputes the original class keys and checks the minimum divisor count and full weight for each of the 418 classes. It then computes the eligible weight and minimum for each subclass. The 11 moduli together give 17,139 nonempty subclasses. The [Python driver](proofs/residue_products.py) supplies 204,450 tests of price tables, with a separate inspection of the integer minimum for each argument.

Put $A=2^{60}$. After interpolating the shares to $i/32$ with the same lower-weight rule as in the common row calculation, the rate in the reassigned units is
$$
                u_i=\left\lfloor A\min(1,12i/(32h))\right\rfloor .
$$
For a rounded tariff of $z$ units, set $j=\lfloor 32hz/(12A)\rfloor$. If $w_i$ are the integer histogram masses in this rough bin the amount used is
$$
          \left\lfloor\frac{\sum_{i\le j} w_i u_i+
                                  z\sum_{i>j}w_i}{A}\right\rfloor.
$$
The numerator is exactly $\sum_i w_i\min(u_i,z)$, so the rounded result is monotone. Prefixes are stored at the higher precision. The sum of the integer masses in a bin is checked to fit a signed 64-bit integer, so the numerator fits a signed 128-bit integer.

In an earlier calculation roundoff was applied separately to the prefix and suffix. This can change monotonicity at a split. With masses 1 and 2 at rates $3/8$ and $3/4$, rounding the total down just below $3/8$ gives 1, whereas rounding the two pieces at $3/8$ gives $0+0$. Both are lower bounds. The revised calculation uses one final rounding and verifies monotonicity everywhere. The [local tests](proofs/residue_product_tests.py) include that example, all 12 eligibility bins, occupancy minima by compositions, the two incidence counts by enumeration and the exact color subsampling identity.

The driver finds the first integral multiplier $z_0$ for which the strict comparison fails on its retained trial lines. If $z_0>0$, the width guaranteed with color is $\lceil z_0/M\rceil$, since $M(\lceil z_0/M\rceil-1)<z_0$. It repeats the strict test at the resulting integer debit. An unsuccessful test does not give an upper bound.


## 5. Agreement in the original system

Here are guaranteed numbers of columns. Each row is a separate implication. Wherever there is only one row factor both notions of agreement coincide.

| Modulus $m$ | Row factors $s$ | Uniform | By row |
|---:|---:|---:|---:|
| 2 | 4 | 3,112,598 | 5,669,821 |
| 2 | 8 | 7,641 | 37,929 |
| 2 | 12 | 18 | 338 |
| 3 | 3 | 337,222 | 782,713 |
| 3 | 5 | 4,474 | 27,532 |
| 3 | 7 | 51 | 1,010 |
| 4 | 1 | 3,606,274 | 3,606,274 |
| 4 | 2 | 278,398 | 584,454 |
| 4 | 3 | 18,351 | 81,238 |
| 4 | 4 | **1,120** | **11,158** |
| 4 | 5 | 57 | 1,535 |
| 4 | 6 | 3 | 215 |
| 5 | 3 | 1,088 | 7,488 |
| 6 | 3 | 261 | 6,413 |
| 7 | 2 | 509 | 2,988 |
| 8 | 2 | 156 | 2,885 |
| 9 | 1 | 11,245 | 11,245 |
| 10 | 1 | 14,682 | 14,682 |
| 12 | 1 | 9,720 | 9,720 |
| 15 | 1 | 335 | 335 |

For example, $m=4,s=4$ in the uniform column guarantees one residue $c$ and four different multiples $d_i$ of four such that there are at least 1,120 distinct $r_j$ with
$$
             d_i r_j\text{ an original modulus},\qquad
             a(d_i r_j)\equiv c\pmod4\quad\text{for every }i,j .
$$
The residues $a(d_i r_j)$ are those assigned in the original cover. In the last column of the table the congruence instead uses $c_i$ for row $i$. As an additional example of the latter, at $m=12$ three row factors can share 14 columns with a fixed residue in each row.

~~~sh
python3 -B proofs/residue_product_tests.py
python3 -B proofs/residue_products.py
~~~

The [small checks](logs/residue-product-tests.log) are separate from the [full GNU run](logs/residue-products.log) and [full Clang run](logs/residue-products-clang.log). The two full outputs agree byte for byte. Both rebuild the initial estimates and the three integer matrix tests. The numerical comparison assumes the same earlier mathematical reductions.
