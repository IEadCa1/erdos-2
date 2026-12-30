# Following a marked prime and one repeated hit

This calculation at minimum modulus 10001 strengthens both columns of the table in [COUNTING.md](COUNTING.md). Keep the same scalar controls, old weights, thinning fractions and upper cap per object. The new information is in the cost **remaining after all charges for missing objects**. We track a distinguished earlier prime, the size of its exponent and whether another prime has already been repeated.

## 1. Statements about the original system

Write $m=d\,r$ where $d$ is supported on primes at most 31. Require $r$ to be squarefree with primes in $[37,749993]$. In the middle column below also require $d\le10^{13}$. The last column disregards $d$ and counts distinct values of $r$.

| Number of primes in $r$ | At least this many original moduli | At least this many different $r$ |
|---|---:|---:|
| 3 through 19 | 7,042,787,151,964 | 3,487,086,881 |
| 4 through 19 | 5,350,637,378,454 | 3,186,353,316 |

The second range is part of the first. Do not add the rows or the columns. In particular every distinct covering system with at most seven trillion classes has least modulus at most 10000, subject to the comparison and arithmetic checks.

The proof needs [COUNTING.md](COUNTING.md) Sections 1–4, [RESIDUAL.md](RESIDUAL.md) Sections 1–4 and [OLD_PACKETS.md](OLD_PACKETS.md). It replaces the final two recursions of the residual note. It uses none of the earlier numerical row lower bounds.

## 2. Which missing objects are charged

Let $N$ be the geometric smooth root, $t=\tau(N)$, and $q$ the current rough prime. Write $\ell$ for the number of distinct earlier rough hits. Fix one of the two tests, and write $j_0=2$ or $3$ according as the final prime is to bring the number of prime factors to at least 3 or 4. For every $j_0\le j\le18$ the unthinned total at degree $j$, in units $c_q/q$, is
$$
        \Theta_j(\ell)=(t S_{\ell j}-T_+)_+
                           -(t S_{\ell,j-1}-T_+)_+ .
$$
The notation is that of the counting note. The same upper band threshold $T_+$ is used before and after adding a distinguished earlier hit. A given eligible subset of $j$ earlier hit primes gets an equal share of this total before applying the fixed thinning fraction for its object. The price depends on the set of active primes and ignores repetitions. It prices first powers only in the rough part. At $q>750000$ every object charge is zero.

Use the scalar recursion $U$ of (1) in the residual note, with local payment $g_c(X_q)-\nu_q$. Here $X_q$ is the full load and $\nu_q$ is the total charge for missing objects. If we price only a subset of the degrees, the local budget still holds. Monotonicity on adding an earlier rough hit still follows from Section 4.1 of that note. In particular at a stage where no extra estimate is made, both the increase of $U$ and the saving $U-\Phi^{\rm act}$ may be bounded below by zero. No truncation of the actual list or the full comparison at nine hits is intended.

## 3. Loads with a repeated prime

At a prefix with $\ell$ earlier distinct hits set $r=0$ for all their exponents one, and $r=1$ if at least one exponent is two or more. Put
$$
       h_0=t2^\ell,\qquad h=h_0(1+r/2).
$$
This is a lower bound on the actual number of divisors. It is exact for all first powers and for a single square with all other exponents one. For $\ell=0$ only $r=0$ is used.

Let $D_v=\#\{d\mid N:d\le v\}$, $k=\lfloor10000/q\rfloor$ and let $q_i$ be the $i$th prime starting at 37. The upper endpoint below is used only in the exact-height cases:
$$
 \begin{aligned}
 X^+&=\frac{h}{q-1}-\frac{D_k}{q}
                         -\frac{D_{\lfloor k/q\rfloor}}{q^2},\\
 X^-&=\left(X^+-\frac1q\sum_{i=1}^{\ell}D_{\lfloor k/q_i\rfloor}\right)_+ .
 \end{aligned}                                                       \tag{1}
$$
The first two exclusions are smooth. An additional excluded divisor can contain at most one earlier rough prime to the first power. The $\ell$ smallest possible distinct primes maximize the displayed count. This proves the lower endpoint for all histories, including repeats. In particular (1) improves the earlier uniform subtraction of the first exclusion $\ell$ times.

## 4. Keep the distinguished prime in its own range

Denote the distinguished prime by $p<q$. It is separate from the $\ell$ hits. Its range starts at one of
$$
                   37,\ 53,\ 73,\ 101,\ 211,\ 503,\ 1009 .
$$
For $q\le2000$ store the largest $p/c_p$ through $q$ in each such range. Inclusion of $q$ here is just an upper bound. For the current range let $a$ be its lower endpoint. Use $e=1$ when adding a first power and $e=2$ when adding any higher power.

In units $c_q/q$ the full hinge increases by at least
$$
       I=\left(eh\,q/(q-1)-D_{\lfloor k/a\rfloor}
                              -q(\delta_q-X^-)_+\right)_+.            \tag{2}
$$
Each old divisor introduces at least $e$ new ones. Every higher terminal power on such a divisor is eligible, and only the first power of $p$ with the first power of $q$ can have exclusions. This proves (2).

Let $M_j$ be (3) of the residual note evaluated at the present $N,q$. Keep the product of the $j$ largest previous values of $r'/c_{r'}$ there. Define $M_{j,p}$ by taking the smaller of that product and the product of the $j-1$ largest values times the maximum in the chosen range. This still bounds every subset containing $p$. Missing status can only lower the total paid.

Exactly the fraction $j/(\ell+1)$ of the unthinned total $\Theta_j(\ell+1)$ is on the new subsets containing $p$. The rest consists of the original subsets at weakly larger individual prices. Thus the increase of the missing charge is at most
$$
 \begin{aligned}
  P={}&\sum_{j=j_0}^{\ell+1}M_j
                     (\Theta_j(\ell+1)-\Theta_j(\ell))\\
      &-\sum_{j=j_0}^{\ell+1}
          (M_j-M_{j,p})\frac{j}{\ell+1}\Theta_j(\ell+1).              \tag{3}
 \end{aligned}
$$
We need (3) numerically only for $\ell\le9$. The code substitutes upper endpoints for the two $M$'s in their separate nonnegative contributions and rounds the resulting refund down. For $2000<q\le750000$ use one for both factors, telescoping in $j$. Beyond that take $P=0$. In both cases $D_{\lfloor k/a\rfloor}=0$ and there is no dependence on the distinguished prime range.

For $\ell>0$ retain the additional fractional bound
$$
       \sigma=M_{\ell+1}\,h_0/(h_0-D_{\lfloor k/37\rfloor})\le1.
$$
The early-degree caps give the inequality. For a positive original hinge the total missing-price increase before thinning is at most $h_0$, while the actual full hinge increases by at least $h_0-D_{\lfloor k/37\rfloor}$. If the original hinge vanishes, the combined unthinned payment fits the new hinge. Both arguments work with repetitions because they can increase the full load without introducing new priced subsets. Put $\sigma=0$ at zero hits or when $q>750000$. The applicable immediate increase of $U$ is consequently at least
$$
                 L_{p,e}=\frac{c_q}{q}\max\{I-P,(1-\sigma)I\}.        \tag{4}
$$

## 5. Two arrays of lower increases and one of savings

Fix $N\le10^7$. For each distinguished range, let $D_1(\ell,r)$ and $D_2(\ell,r)$ lower-bound the net scalar increase for a marked first power and a marked power at least two. The notation $D_1,D_2$ here describes continuation functions, separate from the divisor-count function of Section 3. The terminal values and bounds beyond $\ell=9$ are zero.

Use descending primes $q\le1500000$ and the right sides at the next stage. For $e=1,2$ use
$$
 D_e(\ell,r)\ \leftarrow\ L_{p,e}+
    (1-c_q/q)D_e(\ell,r)+
       \frac{c_q}{q^2}\big[(q-1)D_e(\ell+1,r)+D_e(\ell+1,1)\big].     \tag{5}
$$
This is the coupling on every later prime. A first hit preserves the existing repetition flag. A higher power sets it to one. The same \(p\) is used throughout the scalar difference.

The saving $G(\ell,r)$ from $U$ to the actual joint upper comparison is evaluated at prefixes with no repeats or exactly one square. At the current stage $q$ use the next-stage $D$ in the range of **$q$ itself**. In particular
$$
 b=B_q(U_{\rm next})\ge b_0=
       \frac{(q-1)D_1(\ell,r)+D_2(\ell,r)}{q^2}.
$$
For the gain from subsequent savings use
$$
 \mathcal K_u G =
        (1-u/q)G(\ell,r)+
           \frac{u(q-1)}{q^2}
           \left[G(\ell+1,r)+\mathbf1_{r=0}G(\ell+1,1)/q\right].      \tag{6}
$$
The bracket keeps a square only if none has occurred already. Omitted histories have nonnegative savings.

Let $u_\pm=1/(1-\min(X^\pm,\delta_q))$. If $X^-\ge\delta_q$ take $G\leftarrow\mathcal K_cG$. The actual hinge plus missing charges fits the full hinge and the scalar kernel majorizes the true continuation. Otherwise use
$$
 G\ \leftarrow\ \min\left\{
   c(\delta_q-X^+)_+ +\mathcal K_cG,\
   (c-u_-) b_0+\mathcal K_{u_-}G,\
   (c-u_+) b_0+\mathcal K_{u_+}G\right\}.                            \tag{7}
$$
At a full load below the threshold the missing charge vanishes. Increase the actual load to the full one before comparing branches. The affine branch gives the first expression. In the other branch the difference is at least $(c-u)b_0+\mathcal K_uG$, affine in $u$ on the indicated interval. This proves the endpoint test. If only the upper endpoint reaches the threshold, the first expression already includes the ordinary scalar case.

## 6. Arithmetic and final comparison

[marked_savings.cpp](proofs/marked_savings.cpp) uses $2^{42}$ as its unit. In (6)–(7) the rate is floored on positive terms and one unit is added to the floor on negative terms. For example it multiplies the difference of the child values before dividing, avoiding a product of the entire miss value by the large denominator. Negative quotients are rounded toward minus infinity. In (2) the number of new units is rounded down and the subtraction rounded up in millionths. All positive lower recursions may be capped at 4096. There are 48,366 smooth roots. Above 10000 the 135 distinct values of $t$ suffice to identify the state. Above 2000 it suffices to retain $t,D_2,D_3,D_4$ from the small-divisor counts, giving 391 classes. Neither suffix calculation uses the divisor prices of (3) before they are replaced by the trivial cap. Each root uses its own weights in the final accumulation.

The program [repeated_count.py](proofs/repeated_count.py) recomputes the smooth weights, complete scalar gap $J_s-Q$, the two price tables and both joint gains for each table. It separately verifies the early binary payment $P_{\rm old}$ of the packet note with the reserved deficit coefficient $.865$. For a per-object cap $\lambda$ the conclusion is
$$
                 n_{\rm objects}\ge
                    \left\lceil\frac{V+G+P_{\rm old}-(J_s-Q)}{\lambda}\right\rceil .
$$
Here $G$ denotes the weighted average of the root savings. Use $\lambda=2^{-49}$ for rows and $2^{-38}$ for rough parts. The old numerical joint gain is replaced in full by $G$.

| Object | Minimum rough degree | $V$ lower | $G$ lower |
|---|---:|---:|---:|
| Original row | 3 | .1047126189628540 | .0120902548289081 |
| Original row | 4 | .1015855184799749 | .0122114934883222 |
| Different rough part | 3 | .1055782861486684 | .0114000326877356 |
| Different rough part | 4 | .1043970866305158 | .0114871698693008 |

Use the exact fractions for ceilings. With seven trillion eligible rows the endpoint upper is $.9999239947499704$. See the [full transcript](logs/repeated-count.log). The two large price tables run sequentially. The row table requires about 4.1 GB.

~~~sh
python3 -B proofs/repeated_count.py
python3 -B proofs/repeated_count.py --only parts
~~~
