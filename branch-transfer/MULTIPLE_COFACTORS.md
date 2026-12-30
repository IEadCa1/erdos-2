# Many original moduli with one rough part and a common smooth multiple

Assume a cover by distinct moduli of minimum at least $10001$. As in [JOINT_DIFFERENCE.md](JOINT_DIFFERENCE.md), write each modulus as $dr$, with $d$ supported on primes through 31 and $r$ on larger primes. Call a rough part $r$ **present at multiplicity $m$** if there is a single integer $N\le10^{13}$, supported on primes through 31, such that at least $m$ distinct divisors $d\mid N$ give original moduli $dr$.

The common multiple may depend on $r$. The condition is stronger than requiring $m$ rows with $d\le10^{13}$ separately. For example, divisors $2^{43}$ and $3^{27}$ separately pass this size test, but cannot belong to one such $N$. A rough part is counted just once however many choices of $N$ witness its multiplicity.

All prices below use the same *difference of joint comparisons* and the same three binary matrices as in the preceding count. No lower bound on the number of rows is used to infer the number of groups. In particular no division by a conjectured typical multiplicity is involved.

## 1. A uniform price on the unoccupied members of a group

Fix the threshold $m=k+1$. At a particular history take an initial smooth root $N$ with $t=\tau(N)$ divisors. Let $t_0=t_g\le t$ be the integer used by its smooth class in the computation. If $t_0\le k$ issue no price. Otherwise write
$$
                   \rho=1-k/t_0 .
$$
At a terminal prime $q$, a particular selection of earlier primes and the possible designation of one square specify the whole rough part $r$. For each such choice **not** present at multiplicity $m$, at least $t-k$ of the $t$ candidates $dr$ are missing at this root. Hence a payment up to $t\rho\le t-k$ fits the missing load for that choice, in units $c_q/q$.

We still have to fit all those requests into the common hinge at that history. Use $\ell$ positive earlier rough exponents. For the ordinary list put $e=2^\ell$. For each list with one square put $e=3\cdot2^{\ell-1}$. Use $s,c$ as in Section 3 of the joint difference note at the selected degree $j$. Here $c$ is a binomial coefficient. It has no relation to the rate $c_q$.

Start at the highest degree and give each possible group up to $t_0-k$ units before scaling. The groups preceding this degree number $e-s$. The resulting fraction of the actual number $t$ is
$$
 f_{\ell j}=
 \min\left\{\rho,\frac{[t_0e-T-(e-s)(t_0-k)]_+}{t_0 c}\right\}.         \tag{1}
$$
The terminal threshold is the largest one in its band. This choice differs from multiplying every old fraction by $\rho$. When the common hinge is small one can use a full share of the first eligible groups before reaching the other ones.

### Verification of the joint cost

Multiplying (1) by $t_0c$ gives a difference of two positive parts with successive subtractions $(e-s)(t_0-k)$ and $(e-s+c)(t_0-k)$. With $h_0=t_0 2^\ell$, summing these differences gives at most $[h_0-T]_+$ for the ordinary list. In a marked list it gives at most
$$
               [3h_0/2-T]_+-[h_0-T]_+ .
$$
Indeed subtracting $(t_0-k)2^{\ell-1}$ in the final positive part leaves input at least $h_0-T$. The full ranges of degrees telescope. Dropping $j<2$ or omitting any entries decreases the amount. If $b$ earlier primes have a repeated exponent, all $b$ choices of the mark together with the ordinary list fit $[h_0(1+b/2)-T]_+$ by convexity. Finally multiply by $t/t_0$. This cannot exceed $[t2^\ell(1+b/2)-T]_+$ since $T\ge0$. All original factors in the charged lists are eligible.

This proves the local payment bound for all rough parts failing the multiplicity requirement at once. A part that does meet it will be charged a common upper cost. Which particular smooth divisors occur as moduli at a successful part is immaterial to the argument.

## 2. Change of measure for an entire rough part

Keep the history-dependent rates $u_p$ of the joint difference note and its same three history states. For
$$
       r=q\prod_{p\in B}p^{e_p},\qquad p<q,\qquad
       L=\frac q{c_q}\prod_{p\in B}\frac{p^{e_p}}{u_p},
$$
use $t f_{\ell j}\min(1,\lambda L/U)$ at each selected group. The smooth divisor $d$ has disappeared from $L$. The smooth root is now unconditioned. Take deliberately reduced root masses
$$
   \gamma_N=A^{-1}\left\lfloor
                  \frac{\lfloor A\eta\min(1,\omega_N)\rfloor}{N}
                          \right\rfloor,\qquad A=2^{60}
$$
through $10^{13}$, zero outside. At any fixed rough part the integrated price is at most
$$
         \frac{\lambda}{U}\sum_N\gamma_N t\,
                  \mathbb E_{B,N} f_{\ell j} ,
$$
where only the specified rough factors are forced. This is again conditional multiplication at each forced step. We require $U$ at least the sum on the right after removing $\lambda/U$.

At fixed $t_0>k$, use the smallest threshold $T_-$ of the band for this upper bound. Dividing the expression in (1) by $\rho$ gives the old clipped shape with effective input $(T_- - k e)/(t_0-k)$ in place of $T/t$. This input decreases with $\ell$, each prefix $s-c$ increases weakly and the denominator $c$ increases weakly. Thus the price increases weakly in the earlier hit count. For an upper bound use the auxiliary count of (7) in the preceding note with starting height at least $3t_0 2^j/2$. This controls the actual rate rule, which uses $t_0$ even at a root with $t>t_0$.

For each smooth class the exact weight used here is $W_g=\sum_{N\in g}\gamma_N t$. From the upper-rounded $\rho$ subtract the lower sum of the differences from upper-rounded $f_{\ell j}$, using downward probabilities of the auxiliary count up to $18-j$. This is an upper bound on the required expectation. At all larger counts we allow the full $\rho$ for the upper estimate and no receipts on the lower side. Multiply by $W_g$ with upper rounding, then add the classes to obtain $U$. Different thresholds $k$ have their own source bounds.

## 3. Integer evaluation

[The program](proofs/joint_groups.cpp) includes the same smooth enumeration and the same band transfers as [joint_count.cpp](proofs/joint_count.cpp). The two programs differ in their use of the exposures. In this calculation the grid for $L$ has only rough factors. Its distributions for the hits, ordinary selections and the one marked square therefore depend on the smooth class, degree and band but do not require individual divisors.

First multiply each distribution by the lower $W_g f_{\ell j}$ and sum into the band's table. Since $U$ includes all the smooth roots, the same remaining factor $\min(1,\lambda L/U)$ can be applied after summing. For $U>0$ round $U/8$ upwards in integer units. It is at most one since $\sum_g W_g\le\prod_{p\le31}p/(p-1)<7$. Use the corresponding exponent adjustment of twelve quarter steps. The maximum exponent tried is 44, so saturating $L$ at $2^{47}$ is safe. All interpolation steps apply the concavity comparison of Section 8 of the joint difference note.

For the sum $V$ of prices on the chosen list, the allowance $G$ before any prices and a per-group cap $\lambda=2^{-u/4}$ the number of distinct qualifying rough parts is at least
$$
                           \lceil 2^{u/4}(V-G)\rceil .                \tag{2}
$$
Here $G$ is the same $J^++U_\infty-Q-g_0$ as in that note. [The driver](proofs/joint_groups.py) rebuilds the joint table and the three matrix tests, then certifies every positive integer ceiling by fourth powers. One can keep whichever trial exponent gives the largest certified count. These are separate lower bounds on nested sets.


## 4. Numerical conclusions

The first column below counts squarefree rough parts on primes 37 through 749993 with 3 through 19 distinct factors. The next three columns use primes through 1499977. An allowed square means that at most one prime may have exponent two and that prime may not be the largest one. All unmentioned exponents are one. The last column requires at least four distinct factors. Every numerical entry is a lower bound on the number of different rough parts with at least the indicated multiplicity.

| $m$ | Short, squarefree | Extended, squarefree | Extended, one square allowed | Same, 4–19 factors |
|---:|---:|---:|---:|---:|
| 1 | 8,673,864,337 | 9,108,184,976 | 17,917,662,599 | 16,679,825,858 |
| 2 | 8,023,465,872 | 8,400,716,871 | 16,388,190,143 | 15,212,716,206 |
| 3 | 7,319,282,809 | 7,684,292,503 | 14,799,232,051 | 13,709,553,228 |
| 5 | 5,973,687,180 | 6,246,274,251 | 11,850,251,758 | 10,851,966,639 |
| 9 | 3,654,384,459 | 3,830,119,893 | 7,009,311,164 | 6,220,833,704 |
| 17 | 1,182,634,929 | 1,236,857,355 | 2,142,709,957 | 1,697,972,586 |
| 33 | 112,773,637 | 117,496,588 | 189,330,965 | 78,949,153 |
| 49 | 11,404,608 | 11,909,453 | 18,523,540 | — |
| 65 | 1,289,683 | 1,338,058 | 1,991,395 | — |
| 81 | 122,383 | 128,983 | 200,559 | — |
| 91 | 4,288 | 5,218 | 16,274 | — |
| 93 | 1 | 181 | 4,949 | — |
| 94 | — | — | 1,641 | — |
| 95 | — | — | 3 | — |

A dash means the trials did not supply a positive bound in that cell. It gives no upper limit on possible multiplicity. In particular the 95 in the last row is a sufficient threshold for finding three witnesses. It is not a conjecture about the true maximum.

For example, in the extended range including one possible square, the search for multiplicity 81 used $u=101$ and $2^{60}V=87244850533513453$ as a downward integer bound. At multiplicity 95 these values were $u=76$ and $81455015431632871$. The comparison in (2) uses the original rational $G$ in each case.

~~~sh
python3 -B proofs/joint_groups.py
~~~

The [full log](logs/joint-groups.log) includes the price numerator and exponent of each positive trial selected. The shorter range with a square in that log requires largest prime greater than 270 when the square is present. The same object can contribute to every threshold below its multiplicity.
