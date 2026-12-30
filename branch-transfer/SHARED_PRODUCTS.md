# Large products with exactly the same smooth rows

Suppose a finite set of congruences of distinct moduli, all at least 10001, covers the integers. We look for many distinct original moduli of the form
$$
          d_i r_j,\qquad 1\le i\le s,\quad 1\le j\le B,
$$
with **all** cross-products present. The row factors $d_i$ are distinct divisors of one integer $N\le10^{13}$ supported on primes at most 31. The column factors $r_j$ are distinct, with 3 through 19 different prime factors from 37 through 1499977. They are squarefree, or one non-largest prime may occur to exponent two. The same $N$ and exactly the same $d_i$ work for every column. We also make the stricter tests with no square allowed, or at least four primes, or both.

Counting individual moduli or counting rough parts of high multiplicity does not directly give a large rectangle. A different set of row factors could witness each multiplicity. In [the terminal tests](TERMINAL_SHAPES.md) a rectangle has one fixed largest prime and uses only a single recorded history. Here its columns can use different largest primes and occur on mutually incompatible histories. We combine them by charging **subsets of row factors** before integrating over the histories.

## 1. The incidence inequality

Fix a smooth root $N$ with $t=\tau(N)$ divisors, including 1. For each eligible rough part $r$, let $a_r=a_r(N)$ count the divisors $d\mid N$ for which $dr$ is an original modulus. If there is no rectangle of size $s\times(b+1)$, then for every $N$ with $t\ge s$,
$$
              \sum_r \frac{\binom{a_r}{s}}{\binom ts}\le b.          \tag{1}
$$
Indeed, for each subset of $s$ divisors at most $b$ columns contain them all. Sum this inequality over the possible subsets. Conversely, if (1) fails, some particular subset occurs on more than $b$ columns. Its products are distinct since the two prime ranges are disjoint.

The left side is the average number of common columns of a uniform $s$-subset. We will not need to select its best subset or even identify the successful root.

## 2. A convex counting price

For $u\ge0$ let
$$
      \psi_{s,t}(u)=\min_{0\le a\le t,\ a\ {\rm integral}}
           \left\{1-\frac at+u\frac{\binom as}{\binom ts}\right\}.   \tag{2}
$$
The first term is the fraction of absent divisors. The other term discounts the claim in proportion to the fraction of the $s$-subsets present. This is the largest possible claim valid uniformly in the unknown occupancy with that discount. It is nonnegative, nondecreasing and concave in $u$, and at most one. For $s=1$ it is $\min(1,u)$. The discrete consecutive differences of the expression being minimized are
$$
                 -\frac1t+u\,\frac{\binom a{s-1}}{\binom ts}.
$$
These are nondecreasing in $a$, so checking the adjacent integers suffices.

**Subsampling lemma.** For $t\ge n\ge s$, $\psi_{s,n}(u)\le\psi_{s,t}(u)$.

To prove this, fix any $a$ occupied positions among $t$ and choose $n$ positions uniformly without replacement. If $J$ are occupied then
$$
              \mathbb E(J/n)=a/t,\qquad
              \mathbb E\frac{\binom Js}{\binom ns}
                           =\frac{\binom as}{\binom ts}.
$$
For the second identity choose an $s$-subset of the sample. The result is uniform among all $s$-subsets. The expectation of the candidate expression for $(n,J)$ is exactly the candidate expression for $(t,a)$. Every sample has value at least the smaller minimum, as required.

This observation lets us replace a true divisor count by a common lower count for an entire class. Freezing a nonintegral expected occupancy inside the binomial coefficient would generally not give this same statement.

## 3. A payment at each active history

Use the full and actual joint recurrences and the same positive history kernels of [JOINT_DIFFERENCE.md](JOINT_DIFFERENCE.md), Sections 1–5. Work after the initial ordering on actual labels and the three integer matrix tests of [ACTIVE_PRICES.md](ACTIVE_PRICES.md). With the same reduced root weights $\gamma_N$ as in the [multiplicity calculation](MULTIPLE_COFACTORS.md), a cover requires
$$
   \sum_{N\le10^{13}}\gamma_N(F_{\rm full}(N)-F_{\rm act}(N))\le G,
       \qquad 2^{60} G\le81450123175714708 .                         \tag{3}
$$
The tests use the true nested values when propagating differences. Directed upper bounds are used on the right side of (3).

Let $g$ be a smooth class with minimum divisor count $n$. Ignore classes with $n<s$. Pick any nonnegative $\lambda_g$, fixed before the history at this class. At a terminal prime $q$, an active rough part is $r=q\prod_{p\in J}p^{e_p}$ with $J\subset[37,q)$ a subset of earlier positive exponents. Require $2\le |J|\le18$, or $3\le |J|\le18$ for the four-prime test. Each selected earlier exponent is one, with at most one marked exponent two where the earlier hit permits it. All corresponding $dr$ exceed 10000, even at $d=1$.

Use the positive rates $u_p$ from the joint difference calculation, and form the rough factor
$$
              L=\frac q{c_q}\prod_{p\in J}\frac{p^{e_p}}{u_p}.
$$
A local upper share $\theta_r$ of the full pure hinge is constructed below. In units $c_q/q$ issue the gross price
$$
                       t\min(\theta_r,\psi_{s,n}(\lambda_g L)).
$$
Deduct from this the quantity
$$
            t\lambda_g L\frac{\binom{a_r(N)}s}{\binom ts}.          \tag{4}
$$
The positive part of the difference costs at most $t-a_r(N)$ by the subsampling lemma. It also costs at most $t\theta_r$. Consequently, if the shares together fit the full hinge, the sum after deduction is bounded by the true hinge difference. It is bounded both by the full hinge and by the charge for the missing pure load. The lesser is the hinge difference. Taking only the gross amounts less (4), even if some were negative, can only weaken this conclusion.

For each fixed $r$ and root, integrating (4) costs at most $t\lambda_g\binom{a_r}s/\binom ts$. In fact the terminal factor $q/c_q$ cancels. At each forced prime the conditional probability of a sufficiently long exponent is $u_p/p^{e_p}$, which cancels its inverse. One may condition the positive exponent distribution on that forced event and keep the original history-dependent kernel at every unforced step. The resulting measure has total one. Each $r$ occurs at a unique terminal stage and has at most one selected representation in a given history. Omitting some histories or selections cannot increase the expense. No assumption that rates at different primes are independent enters this cancellation.

Let $W_g=\sum_{N\in g}\gamma_N t$ and let $V_g(\lambda)$ be a lower bound on the gross receipt at that class, including root weights and the factors $c_q/q$. If all rectangles of width $b+1$ at height $s$ are absent, (1), (3) and (4) give
$$
                \boxed{\quad
      \sum_g\max\left(0,\ \max_{\lambda}
                 \{V_g(\lambda)-b\lambda W_g\}\right)\le G .\quad}     \tag{5}
$$
Each class can use its own best trial, or no price. All choices are on different root events. In particular this maximization makes no change to the distortion rates generating the comparison.

## 4. Sharing the hinge across degrees and marked squares

Write $\ell$ for the number of earlier hits before the terminal prime. Only histories with $\ell\le18$ are used. In the band of $q$ let $p,r_*$ be the smallest and largest primes. Let $D_1,D_2$ be the two upper bounds on excluded short divisors in Section 2 of the terminal note, using the first $\ell$ rough primes to dominate all possible earlier ones. Put $h=n2^\ell$ and use an upper rounding of
$$
              T=\left(\max_{q\text{ in band}}q\delta_q+
                         D_1+D_2/p-h/(r_*-1)\right)_+ .
$$
This is an exclusion allowance in first-power units, retaining a lower bound for the contributions from the higher powers of $q$. With $b_*$ earlier exponents of at least two, the available full hinge in these units is at least
$$
                 \frac tn \big(h(1+b_*/2)-T\big)_+ .
$$
Indeed the full divisor count is at least $(t/n)h(3/2)^{b_*}$. For this lower bound it suffices to use all squarefree selections, all selections with a single marked square, and at height $h$ the additional powers of $q$ with their short exclusions. The nonnegative threshold and $t/n\ge1$ justify the extra scaling.

Choose a positive integer $m$ from $1,2,3,4,6,12$. At most $1/m$ per candidate is made available. If members at high degrees often require a small price, this can leave additional room for lower degrees. With $\ell$ earlier hits use $j$ of them, putting $i=0$ on the ordinary list and $i=1$ on a particular marked list. Set
$$
 e=(2+i)2^{\ell-1},\quad
 C=\binom{\ell-i}{j-i},\qquad
 S'=i\,2^\ell+\sum_{a=0}^{j-i}\binom{\ell-i}a .
$$
Then
$$
 \theta_r=\min\left(\frac1m,\,
           \frac{[\,m(ne-T)-n(e-S')\,]_+}{mnC}\right).             \tag{6}
$$
At background count $n$ it allocates the available hinge from the highest degree down, with each group using at most $n/m$. Summing $nC\theta_r$ over all ordinary degrees telescopes to at most $(h-T)_+$. On each marked list it gives at most $(3h/2-T)_+-(h-T)_+$. The $b_*$ such additional costs fit the stated total by convexity. Multiply by $t/n$. Omitting degrees or using only one of the two types of selections decreases the cost. One may maximize the total gross receipt over the six choices of $m$ separately at every fixed $(g,\lambda)$ in (5).

## 5. From history probabilities to a strict integer test

The [kernel](proofs/shared_products.cpp) uses the history code from [joint_count.cpp](proofs/joint_count.cpp), including the lower activation rates of Section 6 of the joint note. It omits histories with more than two earlier hits in one band and histories with more than eighteen earlier hits in total. A bill is made **before** evolving the history at its terminal prime. Neither restriction is needed when upper bounding the deduction. The two largest-prime bands at the old and new endpoints remain separate.

Let $A=2^{60}$. The rough factor $L$ is discretized at $2^{z/4}$, $0\le z\le212$. At fixed $\theta_r,\lambda$ the function $\min(\theta_r,\psi_{s,n}(\lambda L))$ is increasing and concave in $L$. Use the factor rounding and interpolation of Section 8 of the joint note. There is **no** smooth-factor multiplier in $L$ here. Within a band use lower bounds on the reciprocal hit factors and on the last multiplier. Capping $L$ at $2^{53}$ can only lower receipts. Interpolate each $\theta$ separately onto a grid of step $1/32$, rounding down the weight assigned to the larger endpoint. This is valid since $\min(\theta,z')$ is increasing and concave in $\theta$ for every fixed $z'$. As the bounds are pointwise on a history, the two interpolations can be applied in succession. All discarded terms in the gross receipt are nonnegative.

The four lists of histograms distinguish ordinary or marked selections and two or at least three selected earlier primes. Combine the appropriate lists at each trial. For every class use $A W_g$ as the integer sum of the reduced root weights times true divisor counts. In particular the class minimum $n$ only controls the dimension in (2) and the share in (6). Using a minimum count as a substitute in a negative term without a corresponding upper estimate would be unsafe.

The [driver](proofs/shared_products.py) tests the following 107 prices with $P_0=2^{120}$.
$$
              \lambda_k=2^{-k/4},\qquad k=0,2,\ldots,212.
$$
For each rough bin $z$ use $\lfloor A 2^{(z-k)/4}\rfloor/A$ for $\lambda_k L$. These rounded values come from integer fourth roots. By the finite differences in Section 2, one binary search and two comparisons suffice to certify the minimum over **all** occupancies. Round it down in units $1/A$. Prefix summation over the 32 nonzero share bins computes the weighted minimum against this price. Below the cutoff add the rounded payments using the share, above it use the remaining mass times the price. Take the largest receipt over the six admissible choices of $m$. Denote the resulting integer lower amount by $Y_{gk}$ in units $1/A$.

For the debit take $X_{gk}=(AW_g)\lceil P_0\lambda_k\rceil$ with the ceiling certified by fourth powers. If
$$
     \sum_g\max\left(0,\ \max_k\{P_0Y_{gk}-bX_{gk}\}\right)
                          >81450123175714708\,P_0,                 \tag{7}
$$
then (5) is contradicted. The left side is nonincreasing in $b$. It is safe to retain only some trial lines in each maximum, as the driver does. The reported width is the largest $b$ with this strict comparison on the retained lines plus one. The positive difference at that $b$ is printed in units of $2^{-180}$. A zero at the next comparison gives no converse.

The C++ arithmetic uses 128-bit products for factors and masses. For example $n\le28000$ and $\ell\le18$ give $12\cdot(3/2)n2^\ell 10^6<2^{57}$ before the share split. Multiplying this by 32 is still below $2^{62}$. Even counting $1073$ bands and all combinations of degrees, earlier counts and square flags, a histogram of signed 64-bit input terms fits in a signed 128-bit sum. The reduction before multiplying by $AW_g$ uses the quotient and remainder at $2^{60}$. All Python arithmetic in the strict comparison is integral.

## 6. Widths with a common set of row factors

The following are selected widths from the [GNU run](logs/shared-products.log) and the [Clang run](logs/shared-products-clang.log). The text of their outputs agrees throughout. A plus sign permits the additional square. A zero means every column factor is squarefree. The number in a column heading is the required minimum number of different rough primes. A dash is an omitted entry.

| Rows | 3+ | 3 zero | 4+ | 4 zero |
|---:|---:|---:|---:|---:|
| 1 | 6,941,828,567 | 3,572,950,502 | 6,777,254,755 | 3,489,375,872 |
| 4 | 1,639,934,511 | 873,203,413 | 1,555,964,908 | 822,193,336 |
| 8 | 157,145,188 | 88,323,800 | 132,219,834 | 72,689,769 |
| 12 | 21,286,289 | 12,526,892 | 12,958,268 | 7,190,450 |
| 16 | 4,338,869 | 2,684,740 | 1,247,888 | 612,930 |
| 20 | 1,132,383 | 716,856 | 70,013 | 28,121 |
| 24 | 295,231 | 189,125 | 1,466 | 427 |
| 25 | 200,398 | 128,541 | 419 | 109 |
| 32 | 14,475 | 8,632 | 1 | 1 |
| 40 | 206 | 103 | — | — |
| 41 | 107 | 52 | — | — |
| 42 | 59 | 28 | — | — |
| 44 | 16 | 7 | — | — |
| 52 | 1 | 1 | — | — |

In particular an eight-row product in the first column uses at least 1,257,161,504 distinct original moduli. A squarefree 41 by 41 product is forced as well. Different assertions may use different witnesses. No two columns in a rectangle are required to have a common largest prime. The conclusion concerns the moduli. It gives no automatic agreement among the corresponding residue classes.

~~~sh
python3 -B proofs/shared_products_tests.py
python3 -B proofs/shared_products.py
~~~

The first command checks the subsampling identity, independent occupancy minima, the debit inequality, trial filtering and the endpoint decision on small examples. The [small log](logs/shared-products-tests.log) is separate from the two full runs. The full command builds the three initial integer matrix tests and the two recurrences before constructing any histograms. This is a conditional structural result for a putative cover at minimum 10001.
