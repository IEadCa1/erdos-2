# Simultaneous multiples forced in the original list

Suppose a finite set of congruence classes with distinct moduli, all at least $10001$, covers the integers. Fix $B>1$. A base $m$ qualifies when **every** modulus $md$ for $d\mid B$ occurs in the original system. A disjoint collection of bases means that their sets of moduli have pairwise empty intersection. No compatibility of their residues is asserted.

In each row below write $m=d_0r$, where $d_0$ contains the entire part on primes up to 31. Count only $r>1$ with all prime factors from 37 through 1499977, and require $d_0B\le10^8$. There is no limit on the exponents of the rough primes. The restrictions on $m$ in the second column are additional.

| $B$ | Restriction | Factors multiplying $m$ | Bases at least | Disjoint sets at least |
|---:|---|---|---:|---:|
| 16 | odd | 1, 2, 4, 8, 16 | 711 | 711 |
| 6 | coprime to 6 | 1, 2, 3, 6 | 661 | 661 |
| 12 | none | 1, 2, 3, 4, 6, 12 | 6,613 | 1,103 |
| 18 | none | 1, 2, 3, 6, 9, 18 | 1,378 | 230 |
| 20 | none | 1, 2, 4, 5, 10, 20 | 678 | 113 |
| 25 | none | 1, 5, 25 | 3,025 | 1,009 |
| 27 | none | 1, 3, 9, 27 | 204 | 51 |

These are separate conclusions about the **same** system. A row can be used in several conclusions. The proof works on the actual list after ordering. At a fixed smooth root it replaces an unknown missing member of a disjoint set by a designated missing member. This replacement need preserve only the column counts at that root. In particular, the same designated member need not be absent on all roots.

## 1. An upper allowance for discounts on the actual list

Use [ACTIVE_PRICES.md](ACTIVE_PRICES.md) through its equation (4), including the three positive semidefinite tests at the initial block through 31. Write $\eta=\prod_{p\le31}(1-1/p)$. At a nested root $N$ with these prime factors write $F_a(N)$ for the actual comparison through 1,500,000. Let $F_b(N)$ be its completion by all eligible moduli. Use the same rates and the same minimum in both comparisons. Write $U_N$ for **any** per-root upper bound on $F_b(N)$ making the upper table satisfy
$$
 J^+\ \ge\ \sum_N\frac{\eta}{N}\omega_N U_N .
$$
The weights are positive and are the ones issued by the three-level test. If $U$ is the tail cost, $Q$ the avoidance bound and $g_0$ the lower endpoint from the active calculation, a cover requires
$$
 \sum_N\frac{\eta}{N}\omega_N(U_N-F_a(N))
       \ \le\ G:=J^+ + U-Q-g_0.                                      \tag{1}
$$
We use the joint upper table of [JOINT_DIFFERENCE.md](JOINT_DIFFERENCE.md), with $G\le.0706467203970575$. The right side in the code is rational. The gaps on the left are nonnegative at each root. We may restrict to roots $N\le10^8$ and replace each root weight by
$$
 \gamma_N=2^{-60}\left\lfloor
 \frac{\lfloor2^{60}\eta\min(1,\omega_N)\rfloor}{N}\right\rfloor .
$$
No old assignments or old contact costs are charged again.

## 2. Tiling the divisors of a smooth root

At a prime $p\mid B$ set $L_p=1+\nu_p(B)$ and $a=\nu_p(N)$. For the unrestricted rows partition exponents from the **top** into intervals of length $L_p$, discarding a shorter interval at the bottom. The lower endpoints are precisely
$$
           x=a+1-jL_p\ge0,\qquad j=1,2,\ldots .
$$
For a coprime row use just the interval starting at zero when it fits. On every other prime take each exponent separately. The products of the chosen intervals are disjoint subsets of the divisors of $N$. Each is exactly $d_0\{d:d\mid B\}$, with $d_0$ given by its lower endpoints.

Fix this root. From the complete family remove the smooth divisor $d_0$ in each such set, for **every** rough part $r>1$. As usual the cutoff $d_0r\ge10001$ already removes some of these columns. Denote the comparison on the reduced family by $F_-(N)$.

Restore the single column $d_0r$ for every set where all the moduli $d_0rd$, $d\mid B$, occur in the actual list. The resulting family dominates the actual list as a vector of counts for each rough modulus. In fact when $d_0r<10001$ there was no additional removal. When $d_0r\ge10001$ all members are eligible, and an incomplete set contains at most $\tau(B)-1$ actual members. This counts each smooth factor once. The fully nested comparison at the root sees just the counts of each remaining modulus. Monotonicity thus bounds $F_a$ by the value on the restored family. We need no ordering inequality for this family across different smooth roots.

For instance take $B=12$ and $N=2^6 3^2$. Retain the binary intervals $[4,6],[1,3]$ and the ternary interval $[1,2]$. Thus the two smooth factors removed are $48$ and $6$. Missing $144r$ in the first set and missing $12r$ in the second suffice to dominate the actual counts after deleting $48r$ and $6r$, respectively, whenever both bases are eligible.

## 3. The price of restoring a base

For a finite collection of later stages put
$$
                 w(r)=\frac1r\prod_{p\mid r}c_p,\qquad
                 c_p=\frac1{1-\delta_p}.
$$
Adding a column with rough part $r$ to the ordered comparison increases its value by at most $w(r)$. Here is a direct verification for the joint recurrence. In the notation of the joint difference note write $B(V)$ for the future increment and $K_cV=V_0+c B(V)$. For pure input $y\le x$ and larger future $W$, we have
$$
     \Phi(x,W)-\Phi(y,V)
          \le c(x-y)+K_c(W-V).                                      \tag{2}
$$
At fixed pure load the difference of two maxima is at most the larger matching difference. Increasing differences give $W_i-V_i\ge W_0-V_0$ for positive depths. Thus the larger matching difference is at most $K_c(W-V)$. At fixed future the slope in the pure load is at most $c$. In the curved branch it is $B(W)/(1-x)^2$, used only when $x<\delta$ and $x+B(W)\le1$. The other branch is affine with slope $c$. Both branches join continuously.

At the last prime of $r$ the additional pure load is $p^{-\nu_p(r)}$ when the column is active. At an earlier required prime $p$ the chance of a sufficiently long exponent in $K_{c_p}$ is $c_p/p^{\nu_p(r)}$. At all other primes the kernel has mass one. Backwards induction in (2) gives the bound. The same argument adds the bounds for restoring several columns. One can first bound all exponents and pass to the limit by the linear first-moment estimate.

Let $U_N^-$ be an upper bound on $F_-(N)$. On each root we have
$$
      U_N-F_a(N)\ge (U_N-U_N^-)_+
                   -\sum_{\text{restored }d_0r} w(r).               \tag{3}
$$
This uses $F_a\le U_N$ as well as the bound by the restored family. In particular (3) makes no inference about the sign of a difference of unknown exact values from two upper estimates. It replaces a specified contribution to an upper table by a smaller upper bound when available.

For a qualifying base $m=d_0r$, calculate its total charge in (3) over the roots. The event $d_0B\mid N$ has probability $1/(d_0B)$. In the unrestricted case the extra exponent at each $p\mid B$ must be a multiple of $L_p$. By the geometric law for these independent exponents the resulting mass factor is
$$
             f_B=\prod_{p\mid B}\frac{1-1/p}{1-p^{-L_p}} .
$$
For a coprime row set $f_B=1$. This factor is why the intervals were aligned at the top. The rule starting from the bottom would allow easier computation of a single activation list but would lose the factor on a qualifying base. Since $\gamma_N\le\eta/N$, the integrated charge on $m$ is at most $f_B\prod_{p\mid r} c_p/(B m)$. Write
$$
        V_B=\sum_{N\le10^8}\gamma_N(U_N-U_N^-)_+ .
$$
Together (1) and (3) give
$$
        \boxed{\sum_{m\ {\rm qualifying}}
                    \frac{\prod_{p\mid r(m)}c_p}{m}
                   \ \ge\ \frac{B}{f_B}(V_B-G).}                    \tag{4}
$$

## 4. An integer upper grid for arbitrary retained small divisors

Use the ordinary direct upper calculation with the same scalar continuation and linear shift. There are 118,599 smooth roots in the smaller traversal. The highest binary exponent here is 26, so each of them occurs in the ordinary upper traversal through exponent 28. For these roots take $U_N$ to be the minimum of the linear upper bound and the nonnegative corrected upper value used in that traversal. For roots outside take the same choice where a correction was computed, and the linear upper bound elsewhere. The table uses downward rounded probabilities on the **discount** from the linear bound and the exact geometric first moment for the full linear term. Thus it bounds the sum of these $U_N$ with the required weights. For (3) the program reconstructs $U_N$ itself at every root of the smaller traversal.

The family left by deletion need not be closed under divisors and can even omit 1. The parameter $h$ is its current cardinality, including the product of all previously read rough exponent multipliers. At stage $p$ let $k=\lfloor10000/p\rfloor$ and $D(v)$ count current retained integers through $v$. The pure load is
$$
    x=\frac h{p-1}-\frac{D(k)}p-\frac{D(\lfloor k/p\rfloor)}{p^2}.
$$
Indeed $37^3>10000$. After any positive exponent $e$, height becomes $(1+e)h$. In the small list it suffices to adjoin $pd$ for retained $d\le k/p$. Other new products exceed the largest relevant short cutoff for the subsequent stages.

To spell out the adjustment, before stage $p$ add the linear price of every excluded column still to come, using one rate factor per prime. For each current short divisor $d$ this includes $c_q/q$ and $c_q/q^2$ when $dq$ or $dq^2$ is excluded for $q\ge p$, and $c_q c_s/(qs)$ when $dqs$ is excluded for distinct $p\le q<s$. At stage $p$ put
$$
   b=D(k)/p+D(\lfloor k/p\rfloor)/p^2,\qquad
   z=\sum_{\substack{p<q\\dpq\le10000}}\frac{c_q}{pq}
$$
in which the sum is over current divisors $d$ and later primes $q$. Denote the adjusted future miss and conditional mean on a hit by $M,H$. Write $T=(H-M)/p$. Substitution into the joint recursion gives the affine choice
$$
              M+c_p\left(\frac h{p-1}-\delta_p+T\right).
$$
When $x<\delta_p$ also take the maximum with
$$
              M+c_p(b+z)+\frac{T-z}{1-x}.                           \tag{5}
$$
Indeed the future adjustments are common to the two branches apart from the new $pd$ exclusions in the hit. They contribute exactly $z$ to $T$. Formula (5) is increasing in $z$ because $c_p\ge1/(1-x)$. Either expression has nonnegative coefficients on both future values. The program therefore rounds upward within the recurrence and rounds the initial excluded prices downward before subtracting them.

Only 1,218 stages have positive $k$. The largest such $k$ is 270. The program stores a five-word bit mask for the currently relevant small divisors. A memoization key includes the stage via a separate dictionary, height, cutoff and all retained bits through that cutoff. Three reductions keep the calculation finite.

1. Each deletion costs one out of at least three original divisors. If the original count is $t$, then $h\le t\le3h/2$, also after further hits. For $h\le266$ use the maximum of the ordinary upper short counts over these integer $t$ (at most 399). For larger $h$ use the short cutoff itself. These upper counts give a lower bound for $x$. If it is at least $\delta_p$, that stage is affine. Take the largest cutoff still possibly nonlinear at this or any greater height. The code tests that it is zero at height 12000. Above that height all stages with short exclusions are affine by the same crude count.
2. A sharper reduction tests $h-D(k)$ against the largest $\lceil p\delta_p\rceil+\mathbf1_{p\le100}$ for all stages with that cutoff. The first-power contributions alone give $px\ge h-D(k)$. For a fixed $k$ this difference never decreases on adding positive exponents, since the new retained divisors can add at most their number to the short count. Process smaller cutoffs as well until a potentially active one is found. The test discards a parameter from the adjusted recursion only after proving the corresponding step affine.
3. If no retained short integer can affect a nonlinear step, the height-only scalar bound applies. At cutoff one the possible occurrence of 1 requires its own table, with no two-prime exclusions at that cutoff. Larger, already affine cutoffs use their affine formula in this table. Past the eighth multiplier use the linear conditional tail with mean multiplier $9+1/(p-1)$ and the original uniform upper allowance 1024 on the shift. Every retained family is a subset of the ordinary divisors, so the same absolute allowance applies.

The [header](proofs/divisor_packets.hpp) carries out just these extra recursions. The [driver](proofs/divisor_packets.py) inserts it into a temporary copy of the direct source and compares the ordinary upper table with a second construction of that same table. The total integer credit is rounded down to units of $2^{-60}$. The ordinary arithmetic and the extra grid use the same rates.

## 5. Counting from an upper price per base

Order all possible prices in (4) at $10001\le m<120000$, keeping just those with a rough prime and with price greater than
$$
                 R=\max\{8/120000,\ 16/(37\cdot41\cdot43\cdot47)\}.
$$
Every other eligible price is at most $R$. For $m\ge120000$ with up to three distinct rough primes this follows from $c_p<2$. With four or more, each further factor can only decrease the product bound, and extra exponents decrease it as well. Impose the coprimality restriction when scanning the sorted list. The smallest number of entries whose prefix can reach the right side of (4), with the rest allowed price $R$, is the claimed lower bound.

For the two coprime shapes every set has a unique base recoverable from any member by removing all powers of primes in $B$. Otherwise partition bases by the residues of $\nu_p(m)$ modulo $L_p$ for $p\mid B$. Two different bases in the same class have disjoint sets. There are $\prod L_p=\tau(B)$ classes. Keep a largest one.

The following are integer lower receipts and downward decimals of the right side of (4).

| $B$ | $2^{60}V_B$ lower, integer | Required sum of base prices |
|---:|---:|---:|
| 16 | 90242365662143395 | .1220168755815083 |
| 6 | 102803283722169160 | .1111254866587088 |
| 12 | 116575584208712613 | .8530614660183002 |
| 18 | 88313169786874944 | .2321570174255032 |
| 20 | 84807424585169452 | .1223037809891345 |
| 25 | 98457595992686652 | .4573005666208987 |
| 27 | 82583573184599178 | .0393244467851602 |

Run the following in the directory containing this file.

~~~sh
python3 -B proofs/divisor_packets.py
~~~

The [GNU run](logs/divisor-packets.log) and the [Clang run](logs/divisor-packets-clang.log) both rebuild all three matrices. Each uses the direct recurrence. The two outputs agree exactly. Further examples and extensions should keep the separate steps of constructing an upper table, routing missing entries at one smooth root, and bounding the price of each original object.
