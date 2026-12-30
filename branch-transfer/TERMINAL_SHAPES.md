# Which largest primes must carry an entire pattern?

Assume a finite cover of the integers by classes of distinct moduli, all at least 10001. A terminal prime $q$ in this note is the **largest prime factor of every member of one indicated configuration of original moduli**. It occurs with exponent one in all its members. Only primes $37\le q\le1499977$ are counted. We count a prime once even if it has several configurations, with different factors or at different roots.

Three examples illustrate the difference from counting individual moduli.

* For at least **139 different $q$** there exist eight distinct smooth numbers $d_i$ and eight distinct squarefree rough numbers $r_j$ with all **64** moduli $d_i r_j q$ present. Each $d_i$ divides one smooth integer $N\le10^{13}$. The $r_j$ divide one product of at most 18 primes in $[37,q)$. Here smooth means supported on the primes through 31. The factor 1 is allowed on either side.
* For at least **110 different $q$**, a multiple $m$ of $q$ and three distinct smaller primes $p_1,p_2,p_3$ give all eight original moduli $m\prod_{i\in I} p_i$ with $I\subseteq\{1,2,3\}$. The smaller primes may already divide $m$.
* For at least **42 different $q$**, there is a chain of eight original moduli under strict divisibility. Requiring each successive quotient to be a prime gives a chain of five original moduli for at least **33 different $q$**. In the latter assertion the prime quotients may repeat.

The sets of primes witnessing different statements need not coincide. These results concern the list of moduli. They do not require agreement of the associated residues. Each configuration fits inside the divisors of one $q N R$, where $N$ is as above and $R$ uses at most 18 distinct primes from $[37,q)$ to exponent one, allowing at most two exponents to be raised to two. The rectangular results use only squarefree $R$.

## 1. One nonnegative receipt per prime

Use the joint comparison on the actual rows, the same three binary matrices and the same full and incomplete lists as in [JOINT_DIFFERENCE.md](JOINT_DIFFERENCE.md). For each trial configuration, call $q$ successful if the configuration occurs. We construct nonnegative rational numbers $v_q$ such that a covering requires
$$
               \sum_{q\text{ unsuccessful}}v_q\le
               G,\qquad G\le .0706467203970575 .                    \tag{1}
$$
Sort these lower receipts from largest to smallest. Remove entries until the sum of the rest does not exceed the chosen upper bound on $G$. If it takes $h$ removals then at least $h$ different primes must have been successful. Indeed the largest $h-1$ entries cost at least as much as any $h-1$ successes. One does not have to find the actual successful primes.

The joint difference inequality gives the following general rule. Fix a smooth nested root $N$ and a history just before $q$. A true exponent of an earlier prime can be replaced by a smaller nonnegative exponent when choosing a sublist of potentially absent moduli. Suppose the sublist forces at least $m$ missing eligible moduli, each having terminal exponent one. Let $x$ and $y$ be the full and actual pure loads. Then $q(x-y)\ge m$. With $g_q(a)=c_q(a-\delta_q)_+$,
$$
    g_q(x)-g_q(y)\ \ge\
            \frac{c_q}{q}\min\{m,\ [q(x-\delta_q)]_+\}.             \tag{2}
$$
A restriction that holds only at unsuccessful $q$ pays (2) there and zero at successful ones. Propagate all these nonnegative payments on the **same** history by (1)–(2) of the joint difference note, with no requirement that the payments increase at later hits. For a full root the sum is bounded by the difference of joint values. Integrate with the reduced root weights $\gamma_N$ from Section 2 of [MULTIPLE_COFACTORS.md](MULTIPLE_COFACTORS.md). This gives (1). The only use of completion here is to calculate the available difference and its positive kernels.

## 2. A finite propagation that keeps the earlier prime factors

Use the 418 smooth classes of the joint count, including all 4,326,835 smooth integers $N\le10^{13}$. Write $g$ for the class, $t_0=\min_{N\in g}\tau(N)$ and $M_g(k)$ for an upper bound on the number of divisors of any such $N$ through $k$. This bound is obtained by enumeration at the smaller heights, using $k$ itself when desired.

Take consecutive bands of the rough primes, using singletons when the first prime is at most 270. Let $p,r$ be the first and last primes, $n$ their number and $k=\lfloor10000/p\rfloor$. At entry to the band record $\ell$ distinct positive earlier primes, $b$ of them marked as having exponent at least two. We retain at most two marks, and only $\ell\le18$. The product of the recorded earlier primes, with one extra power at each mark, is $R$. Thus
$$
         h=t_0 M,\qquad M=2^{\ell-b}3^b=\tau(R).
$$
The number of eligible first powers at a terminal stage is controlled by the number of divisors of $NR$ below the cutoff. Set
$$
  D_1=\min\left(k,M_g(k)+\sum_{j=1}^{\ell}
                       M_g(\lfloor k/p_j\rfloor)\right),\qquad
  D_2=M_g(\lfloor k/p\rfloor),
$$
where $p_j$ are the earliest rough primes, starting at 37. These are upper bounds on counts excluded from the first and second powers of any $q$ in this band, on the recorded sublist. An excluded coefficient can involve at most one earlier rough prime to the first power, since $37^3>10000$. Even a hit earlier in the same band is harmless because we use just the sublist from the entrance.

Consequently at **each** stage of the band
$$
  x\ge \frac{h}{r-1}-\frac{D_1}{p}-\frac{D_2}{p^2},\qquad
  q(x-\delta_q)\ge h+\frac h{r-1}-D_1-\frac{D_2}{p}
                                -\max_{q\text{ in band}}q\delta_q .    \tag{3}
$$
The two lower bounds have different uses. Take $a$ equal to the positive part of the first bound with fractions rounded down and deductions up at step $10^{-6}$. For the positive part $C$ of the second bound use the same directions. Set
$$
        v\le\frac1{r(1-\min(a,\min_q\delta_q))}
$$
by flooring at step $2^{-60}$. Use the joint parameter $u_q=qv$ until the first hit of this band, and zero thereafter in this band. This is permitted since $0\le u_q\le1/(1-\min(x,\delta_q))$. The chance of no hit is $(1-v)^n$. On a hit the true conditional probability of an exponent at least two is $1/q$. Mark such a hit with conditional probability $q/r$ unless two marks are already present. Thus the chance of a mark given a hit is exactly $1/r$ before the cap. The other hits are recorded only to the first power. Further true powers need not be removed from the underlying comparison.

The future payment rule depends only on the recorded history. Therefore lower bounds for the masses of the states are obtained by rounding every product down, using a lower bound for $(1-v)^n$ for the miss, and one minus an upper bound for the hit. Dropping a transition above 18 hits cannot increase the sum. In the current band the tested sublist and the cap $C$ depend only on the entrance state. They are valid after a hit as well. Each $q$ can thus use the whole entrance mass once in its own price.

## 3. A grid of common smooth and rough factors

Fix a desired shape $s\times b'$ in the first example. At a history take any $t_0$ distinct divisors of $N$ as left vertices. Use the $B=2^\ell$ squarefree divisors of $R$ as right vertices. The edge $d,r'$ is present exactly when $d r' q$ is an original modulus. Products from distinct edges are different by the separation of the prime ranges.

If $q$ is unsuccessful the graph has no complete $s\times b'$ rectangle. Let $d_i$ be the degrees on the left and $e=\sum_i d_i$. Then
$$
  \sum_i\binom{d_i}{b'}\le(s-1)\binom{B}{b'} .
$$
The successive differences of the binomial coefficient are nondecreasing, so write $e=t_0u+j$ with $0\le j<t_0$ and use
$$
     t_0\binom{u}{b'}+j\binom{u}{b'-1}
                   \le(s-1)\binom{B}{b'}.                          \tag{4}
$$
Indeed any two degrees differing by two or more may be brought one step closer without increasing the left sum. Use the largest feasible $u$ and then the largest allowed $j$. Apply the transposed test as well. Let $Z(t_0,B;s,b')$ be the smaller resulting upper bound on $e$ and put $m(B)=t_0 B-Z(t_0,B;s,b')$.

The whole array forces at least $m(B)-D_1$ eligible missing edges. The subarray obtained by discarding the empty and the one-prime right vertices has all products above the threshold. It gives at least $m(B-\ell-1)$ eligible missing edges. Use the **larger** in (2). These counts are alternatives on one array.

For $b'\le6$ all binomial products in (4) fit signed 128-bit integers. Otherwise divide (4) by $\binom{B}{b'}$, treating $B<b'$ separately. Round the two left ratios down via products at scale $2^{60}$, using
$$
 \frac{\binom u{b'-1}}{\binom B{b'}}
 =\frac{\binom u{b'-1}}{\binom B{b'-1}}\frac{b'}{B-b'+1}.
$$
Binary search on the first term alone gives an upper value for $u$. If the true $u$ is smaller, any selected remainder at this upper value suffices. At equality the second lower coefficient yields a safe upper bound on $j$, with $t_0-1$ if the coefficient has rounded to zero.

## 4. Two different chain tests

Use the entire product of exponent intervals in $NR$, and multiply all vertices by $q$. Write its rank polynomial as
$$
          \prod_{p^a\parallel NR}(1+z+\cdots+z^a)=\sum_{i=0}^D A_i z^i .
$$
This product can be partitioned into chains whose successive elements differ by increasing one exponent by one, and whose start and end ranks add to $D$. For a proof, multiply a previous chain by the next interval. In the resulting rectangle start at the lower left corner, run across the bottom and up the far side to the opposite corner. What remains is a rectangle shortened by one on each axis and shifted by one rank. Repeat. The first and last ranks in every chain have the stated sum. Induction starts from the one-element product.

There are $A_i-A_{i-1}$ chains starting at $i\le D/2$ with $A_{-1}=0$. Their length in vertices is $L_i=D+1-2i$. If no $s$ original moduli form a chain of strict divisibility, at least $(L_i-s+1)_+$ vertices in each chain are absent. If one forbids only chains of $s$ moduli whose successive quotients are prime, disjoint consecutive blocks of length $s$ still force $\lfloor L_i/s\rfloor$ absent vertices. Sum these lower bounds within the indicated test and subtract at most $D_1$ for the cutoff. No projected or shortened modulus is treated as present.

## 5. Multiplicative cubes with prime directions

In each exponent interval pair adjacent exponents starting at zero. Leave one singleton if needed. This partitions the full product into Boolean cubes. A coordinate edge in a cube multiplies the lower vertex by one prime. Directions of any face use distinct primes.

Consider a cube of dimension $j$ with no fully present $s$-face. It has at least $2^{j-s}$ absent vertices if $j\ge s$ by considering all translates in fixed directions. There is a stronger bound if $j\ge s+2$. Partition it into subcubes of dimension $s+2$. The absent points within each such subcube must realize all four patterns on **every pair** of coordinates. Otherwise the absent pattern fixes a full $s$-face of present moduli.

When $s=2$ at least five points are necessary in each subcube. When $s\ge3$ at least six are necessary. To see this, list the absent points as rows and flip entire coordinates to make one row all zeros. The column supports on the remaining rows are a pairwise intersecting antichain, since patterns 11, 10 and 01 must all occur. On at most three rows there are at most three such columns. On four rows there are at most four. In the latter case a singleton or full set cannot coexist with another set. With pairs and triples, if there are no pairs there are at most four triples. A family of one, two or three intersecting pairs leaves at most two, one or one triples respectively containing none of these pairs. Four intersecting pairs on four points are impossible, since complementary pairs are disjoint. This proves the claimed lower bounds. For $s=1$ the first partition suffices.

In the calculation the number of $j$-cubes is the coefficient of $z^j$ in
$$
             \prod_{p^a\parallel NR}\left((a+1)\bmod2+
                                      \lfloor(a+1)/2\rfloor z\right).
$$
Sum the lower missing counts and allow at most $D_1$ excluded vertices as before.

## 6. Divisor patterns with a specified terminal prime

For $B=2^{x-1}3^{y-1}5^{z-1}$ use the sets of its divisors as in [DIVISOR_PACKETS.md](DIVISOR_PACKETS.md). Here the available intervals on the primes 2, 3, 5 are aligned from the bottom. Write $a_p=1+\nu_p(N)$. The number of disjoint sets of smooth divisors is
$$
       \frac{\tau(N)}{a_2a_3a_5}
          \left\lfloor\frac{a_2}{x}\right\rfloor
          \left\lfloor\frac{a_3}{y}\right\rfloor
          \left\lfloor\frac{a_5}{z}\right\rfloor .
$$
In the coprime case use just the interval starting at zero at each prime dividing $B$ and use all exponents at other primes. The code records that case with $z=0$ and uses the effective length one at 5. Attach every divisor of $R$ and the terminal $q$ to each set. Absence of the pattern forces one missing entry per set. If some entry was already excluded then the lowest entry was excluded. Among the first $k$ integers count just those that have the required starting exponent residues, or zero exponents in the coprime case. This is a second upper bound on the number of contaminated sets. Subtract the smaller of this bound and $D_1$.

This last test concerns the number of different largest primes. The aligned comparison in the divisor note counts the bases themselves. It can find some longer patterns because it uses the entire joint recursion on a reduced list.

## 7. Reproducible integer tests

[The C++ program](proofs/terminal_shapes.cpp) receives the same rounded smooth weights, ordered primes and rate numerators as the distinct-row count. The smooth classes also retain a mass histogram of the sorted list of the numbers $1+\nu_p(N)$ for positive exponents. This suffices for the chain and cube polynomials. The named small primes matter in the divisor tests, so store their counts separately. In an entrance state $(g,\ell,b)$ the cap $C$ in (3) is common within a band. A sorted histogram with weights $w_i$ and values $x_i$ computes
$$
     \sum_i w_i\min((s x_i-d)_+,C)
$$
by finding the last zero and first saturated entry. For smooth divisor tests take $s=M$ and $x_i$ equal to the number of sets on the smooth root. For chains and cubes take $s=1$ and use the number forced absent on the joint product. For a rectangular grid the same lower bound is valid for the whole class. Multiply by the lower probability of the entrance state in that class and round down. At the end multiply the result in the band by the individual $c_q/q$ at each stage, also rounding down.

The [driver](proofs/terminal_shapes.py) redoes the comparison through 1,500,000, tests the matrices of order 8192 and rounds $2^{60}G$ up to **81450123175714708**. In each line below the last column is the sum that would remain after removing one fewer than the asserted minimum number of primes. It must strictly exceed that integer.

| Requirement at each terminal prime | Number of primes at least | Lower receipt before removals | Lower receipt with one too few removals |
|---|---:|---:|---:|
| $8\times8$ rectangular product | 139 | 109932740646189764 | 81534219702894028 |
| $20\times6$ rectangular product | 51 | 90828763381640048 | 81564346104552955 |
| $40\times4$ rectangular product | 73 | 99913632851937230 | 81559420645035651 |
| $100\times2$ rectangular product | 32 | 90743300501684982 | 81608016424895425 |
| $180\times1$ rectangular product | 2 | 81919438808681845 | 81454487266242566 |
| Eight-element strict chain | 42 | 96235693869806989 | 81633939492118437 |
| Five-element chain with prime quotients | 33 | 95836028412154469 | 81664264058455280 |
| Three independent prime directions | 110 | 152576246488298362 | 81504214540798131 |
| $m,2m,3m,6m$ | 80 | 135177816573953603 | 81625447411424526 |
| $m,2m,4m,8m$ with odd $m$ | 31 | 99762163581360082 | 81930910863666231 |

In the $180\times1$ statement the rough part including $q$ may have fewer than three distinct factors. The 95-fold statement in [MULTIPLE_COFACTORS.md](MULTIPLE_COFACTORS.md) makes a stricter demand on the rough support.

~~~sh
python3 -B proofs/terminal_tests.py
python3 -B proofs/terminal_shapes.py
~~~

The [small tests](logs/terminal-tests.log) include direct intersections in all binary matrices of three small sizes, construction of symmetric chain partitions, small face hitting sets and a check of the marking probabilities. The [full calculation](logs/terminal-shapes.log) records all positive estimates, with four fields after the name of a family and its three parameters. The fields give the initial receipt, the number removed, the sum just before the last removal and the sum afterwards. An unsuccessful trial does not exclude the existence of larger configurations.
