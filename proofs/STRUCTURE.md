# The size and shape of a covering at 10001

**Research draft.** For a positive integer $d$, write $d=am$, where $a$ is 31-smooth and $m$ is 31-rough. The integer 1 is allowed in both roles. Let $N_m$ count the moduli with rough part exactly $m$. The degree of $m$ is $\Omega(m)$, counting prime factors with multiplicity.

We propose the following necessary conditions for any finite covering by pairwise distinct integer moduli, all at least $K=10001$.

* Some $m>1$ has $N_m\ge602$.
* At least $473561$ distinct rough parts of degree at least four occur.
* $\sum_{\Omega(m)\ge4}N_m>10^7$.

Consequently the minimum modulus is at most 10000 for any system containing at most ten million rows of degree at least four. In particular this applies if the entire system has at most ten million rows. The unrestricted problem at 10000 remains open in this work.

The main tool is the order-dependent inequality (2) below. It retains a set of divisor constraints for each rough part. The last two conclusions also have a scalar proof requiring only Python's standard library. Run **python replay.py size** for this version and **python replay.py study** for all three. See [UPPER.md](UPPER.md) §§1, 2 and 6 for the initial comparison, the fixed schedule and the elementary prime tail. Neither proof needs a mod-four saving. The two versions share the degree, capacity and tail code.

## 1. Compressing the smooth factors

Use $P=\{2,3,5,7,11,13,17,19,23,29,31\}$, let $\mathcal S$ be the 31-smooth numbers in increasing order $s_1,s_2,\ldots$, and set
$$
 \eta=\prod_{p\in P}(1-1/p),\qquad H(k)=\eta\sum_{i=1}^k 1/s_i,\qquad H(0)=0.
$$
This is a concave sequence increasing to one. Put $t_m=\#\{a\in\mathcal S:am<K\}$. We work with rough parts $m>1$. The rows with $m=1$ are handled by the initial comparison.

If $am$ is used and $b$ is a proper divisor of $a$ with $bm\ge K$ and $bm$ unused, replace that congruence by the same residue modulo $bm$. This preserves coverage, distinctness and all the $N_m$. The sum of the moduli strictly decreases, so the process terminates. If $D_m$ denotes the set of smooth factors in group $m$ after compression, the set
$$
 S_m=D_m\cup\{a\in\mathcal S:am<K\}
$$
is a divisor ideal (closed under taking divisors), with $|S_m|=N_m+t_m$.

Use the initial random integer $R$ of UPPER.md with independent geometric exponents, so that $\Pr(R=n)=\eta/n$ for $n\in\mathcal S$. Write $\widetilde E f=E[W(\operatorname{supp} R) f(R)]$, with $Q,W$ evaluated at $K=10001$. The complete and actual nested inputs at $m$ are
$$
 u_m(n)=\#\{a\mid n:am\ge K\},\qquad
 u'_m(n)=\#\{a\mid n:a\in D_m\}.
$$
For a uniform divisor of $n$, the exponents are independent uniforms. The event $am\ge K$ is increasing, and $a\in S_m$ is decreasing. The product-measure correlation inequality therefore gives
$$
 u'_m(n)\le R_m(n)u_m(n),\qquad
 R_m(n)=\frac{\#\{a\mid n:a\in S_m\}}{\tau(n)}. \tag{1}
$$
Here and below the opposite-monotonicity correlation inequality follows by conditioning on one coordinate and applying the one-dimensional rearrangement inequality, then inducting over coordinates.

## 2. A family of weighted constraints

Take a finite list of rough parts $m>1$ containing all the actual ones and possibly extra parts. Fix an arbitrary order of insertion. This is distinct from the order in which the prime layers of the comparison are evaluated. Let $\Phi$ be the increasing, directionally convex joint function of UPPER.md §1 on a prime horizon containing the list, starting with prime 37. Applying the comparison there and in §2 to the compressed system, keeping only the actual later rows and dropping every extra deduction, gives
$$
 Q\le\widetilde E\Phi(u'(R)).
$$
Indeed the initial rearrangement works with any actual set of later columns. Their nested inputs are increasing under adjoining prime factors, so all coefficients multiplying the initial slacks remain nonnegative. The initial polynomial is unchanged.

At each fixed $n$, write $x_m(n)$ for the vector with all earlier columns complete and all others zero. Put
$$
 b_m(n)=\Phi(x_m(n)+u_m(n)\mathbf e_m)-\Phi(x_m(n)),
 \qquad P_m=\widetilde E b_m,\qquad J=\sum_m P_m.
$$
With $\Phi(0)=0$, $J$ is the price of the completed list. For every list and every order we have
$$
 \boxed{Q\le\sum_m P_m\,\eta\sum_{a\in S_m}\frac1a
                 \le\sum_m P_m H(N_m+t_m).} \tag{2}
$$

To prove this, telescope actual columns in the chosen order. Increasing differences allow each marginal to be evaluated at the complete preceding vector. Convexity on its coordinate and (1) give $\Phi(u'(n))\le\sum_m R_m(n)b_m(n)$.

Tilt the law of $R$ by $\tau(R)$ and normalize to a probability $\nu$. Since $\tau$ is a product and $E\tau(R)=1/\eta$, the result is again a product law. Each $R_m$ is decreasing in the exponents. The other factor $W(\operatorname{supp}n)b_m(n)/\tau(n)$ is increasing. Monotonicity of $W$ is checked on all 2048 supports. For the marginal, all $u_j(n)/\tau(n)$ are increasing by stochastic ordering of the uniform divisor. When an exponent increases, put $\gamma=\tau(n_{\rm new})/\tau(n)\ge1$. The base and increment both grow by at least $\gamma$ componentwise. Increasing differences and ray convexity imply
$$
 \Phi(\gamma x+\gamma y)-\Phi(\gamma x)
 \ge\Phi(x+\gamma y)-\Phi(x)\ge\gamma(\Phi(x+y)-\Phi(x)).
$$
Thus the marginal grows by at least $\gamma$. A second application of the correlation inequality gives
$$
 \widetilde E(R_m b_m)\le (E_\nu R_m)P_m,\qquad
 E_\nu R_m=\eta\sum_{a\in S_m}\Pr(a\mid R)=\eta\sum_{a\in S_m}1/a.
$$
Unbounded increasing nonnegative functions may first be capped and then treated by monotone convergence. Among sets of fixed cardinality the first smooth numbers maximize the reciprocal sum. This proves (2). No truncation of the true number of rows, the largest prime factor or the largest exponent has entered this argument.

## 3. Concentration on a single rough part

The uncorrected upper calculation at 10001 in UPPER.md yields
$$
 Q>0.81249371697414,\qquad Q\le J\le J_0=Q+U-1,\qquad U\le1.0606583584508969 .
$$
The upper comparison may include all admissible columns, hence majorizes any completed list. The mod-four deduction is deliberately excluded from $U$.

First insert the single-prime columns $37\le p\le1250$. With just these columns the future has no dependence on earlier hits. Their exact marginals are
$$
 P_p=\frac{c_p}{p}\widetilde E(\tau(R)-D_{\lfloor10000/p\rfloor}(R)-p\delta_p)_+,
 \qquad D_k(n)=\#\{d\mid n:d\le k\}.
$$
Only these columns can have $t_m>7$, as $37^2>1250$. The code upper/fibres.py uses the exact first moment and subtracts a lower estimate on $\widetilde E\min(\tau,D_{\lfloor10000/p\rfloor}+p\delta_p)$, retaining only $n\le10^8$ in this deduction. It obtains
$$
 G=\sum_{37\le p\le1250}(t_p-7)P_p\le25.487492151,
 \qquad \sum_m t_m P_m\le 7J+G.
$$
Use the line of slope $s=\eta/1815$ at 637 as an upper bound for $H$ (indeed $s_{638}=1815$). Applying (2) gives
$$
 \overline N=J^{-1}\sum_m P_m N_m
 \ge630+\frac{(Q-sG)/J_0-H(637)}s>601.05 .
$$
The numerator $Q-sG$ is positive. At least one $N_m\ge602$ follows by integrality. This statement transfers to the original system since compression preserves all group sizes.

## 4. The price for degree at most three

Extend the initial portion of the list to contain every rough part of degree at most three in the chosen finite horizon. Take that horizon at least $10^7$. Denote the sum of the prices in this prefix by $J_3$. Use the scalar upper comparison, obtained by taking the larger kernel parameter $c_p$ and the positive immediate cost $g_{c_p}$ in UPPER.md (1). This majorizes each branch because the next value is increasing. Under this comparison the depths $T_r$ at earlier rough primes are independent with $\Pr(T_r\ge i)=c_r/r^i$ for $i\ge1$.

At a layer $p$ and smooth integer $n$, put $t=\tau(n)$, $k=\lfloor10000/p\rfloor$, and write $\ell$ for the number of previous positive depths and $j$ for the number at least two. Put
$$
 V=1+\ell+\binom{\ell}{2}+j+(1+\ell)/p+1/p^2,\qquad
 C=D_k(n)+D_{\lfloor k/p\rfloor}(n)/p,
 \qquad \Lambda=\sum_{37\le r<p}\mathbf1_{T_r\ge1}D_{\lfloor k/r\rfloor}(n).
$$
All indices $r,p$ of prime sums are prime. The degree-three load multiplied by $p$ is exactly
$$
 tV-C-\Lambda. \tag{3}
$$
Indeed for exponent one of $p$, one may use any previous rough divisor with at most two prime factors, including squares. For exponents two and three the remaining allowances are one and zero. No product of three rough primes is below $K$, even with repetitions. The exclusions are exactly $C$ and $\Lambda$.

First ignore $\Lambda$. Write the hinge as $tV-\min(tV,C+p\delta_p)$. Its first term uses the full moments $E\ell=\sum x_r$, $Ej=\sum x_r/r$, $E\binom{\ell}{2}=\sum_{r<s}x_rx_s$ with $x_r=c_r/r$. For the subtracted minimum propagate a lower mass table of $(\ell,j)$, adding $(0,0),(1,0),(1,1)$ with probabilities $1-x_r,x_r(1-1/r),x_r/r$.

Restoring $\Lambda$ saves $\min(\Lambda,(tV-C-p\delta_p)_+)$. Put $A=t(2+2/p+1/p^2)-C-p\delta_p$. If $\ell\ge1$, then $tV-C-p\delta_p\ge A+(\ell-1)t$. All $\ell$ terms in $\Lambda$ are at most $t$. Thus the sum of their minima with $A_+$ is at most both $\Lambda$ and the required hinge. This also holds at $\ell=0$ by the empty sum. The expected saving is at least
$$
 \sum_{37\le r<p} x_r\min\{D_{\lfloor k/r\rfloor}(n),A_+\}. \tag{4}
$$
The layer price is $c_p/p$ times the resulting hinge under the weighted law.

The implementation upper/degree.py keeps only $\ell\le17,j\le4$ in subtracted tables, and uses (4) directly. Through 1250 retain only $n\le10^8$ in deductions. Subsequently omit $C,\Lambda$ and use the lower sublaw of the initial divisor count. Through 239999 use scale $2^{118}$, rounding gross terms up and deductions down. Add the **unrestricted** scalar middle and infinite upper estimates of UPPER.md §6. Thus
$$
 J_3\le0.733416653025<0.74,\qquad J<0.874 . \tag{5}
$$
The second bound uses §3. A weaker bound $J<0.9$ with a simpler proof also suffices, as explained in §7 below.

## 5. A capacity for each rough part

Write $\mu=\widetilde E\tau(R)<6.13$. For every inserted column we have
$$
 P_m\le C_m=6.13\prod_{r^a\parallel m}\frac{c_r}{r^a}. \tag{6}
$$
At fixed $n$, the added column changes the current load at its largest prime $q$ by $u_m(n)/q^{v_q(m)}$ times the indicator that every earlier required exponent is hit. Its continuation at that layer is unchanged. The maximum in UPPER.md (1) has slope in the load at most $c_q$. In fact, on the nonlinear active branch $B\le1-a$ so $B/(1-a)^2\le1/(1-a)\le c_q$. At earlier layers the immediate load is unchanged. The difference of two maxima is at most the maximum difference on the same branch. Propagating the indicator bound with parameter $c_r$ dominates all smaller parameters since the bound is increasing in depth. This supplies one factor $c_r/r^a$ per distinct earlier required prime. Finally $u_m(n)\le\tau(n)$.

All $c_r/r\le1/34$ and $c_r\le41/20$, checked directly from the schedule and the constant infinite tail. Put $B=6.13/34^5$. For $\Omega(m)\ge5$ one has $C_m\le B$. The same holds at degree four with any prime above 2500 since $(41/20)/2500<1/34^2$. Hence exceptions $\mathcal E$ with degree at least four and $C_m>B$ are enumerated in nondecreasing quadruples up to 2500. A repeated prime divides the partial weight by $r$, with no additional factor $c_r$. An upper bound on each remaining factor is the largest $c_r/r$ still available. The code upper/fourth.py obtains
$$
 |\mathcal E|=72021,\qquad
 \sum_{\mathcal E}(C_m-B)\le0.008602534758 .
$$
For the number $L$ of actual rough parts of degree at least four, (2), (5) and $H\le1$ give $Q\le0.74+LB+\sum_{\mathcal E}(C_m-B)$. With rational endpoints this gives $L\ge473561$.

## 6. Counting original congruences

Take $\lambda=2^{-29}$, $b(w)=\max_{j\ge0}\{H(j)-\lambda j/w\}$ for $w>0$, and $b_0=b(B)$. The maximizing rank is the number of $s_i\le \eta w/\lambda$ by decreasing successive differences. For $\Omega(m)\ge4$ one has $t_m=0$ and
$$
 P_m H(N_m)\le \lambda N_m+b_0P_m+C_m(b(C_m)-b_0)_+ .
$$
For $P_m>0$ this follows from the definition of $b(P_m)$, its monotonicity and (6). It is immediate for zero price. Only the exceptions contribute to the last term. Direct rational evaluation gives
$$
 b_0\le0.309730019359,\qquad
 \sum_{\mathcal E} C_m(b(C_m)-b_0)\le0.002147305039 .
$$
If $N=\sum_{\Omega(m)\ge4}N_m\le10^7$, then
$$
 Q\le(1-b_0)J_3+b_0J+\lambda N+0.002147305039<0.802278<0.81249<Q .
$$
Here the upper bound on $b_0$ is used after collecting its coefficient as $0.874-0.74>0$. This contradiction establishes the claim with no assumption on the numbers of lower-degree moduli.

## 7. Avoiding the full joint computation for the size bound

For the last two conclusions, replace the upper bound on $J$ with a more elementary scalar estimate. One may even take the scalar functional as $\Phi$ throughout (1)–(2) and §§4–6, since it is a sum of expectations of increasing convex functions of nonnegative linear forms. Use the same parameter schedule. Write $Z=\prod_{37\le r<p}(1+T_r)$, so $Z\ge2^{\ell-j}3^j$. In the unrestricted scalar comparison the exact load times $p$ is $tZp/(p-1)-C-\Lambda$. This follows from the full divisor count, the geometric series of positive powers of $1/p$ and the same small exclusions as in (3).

Begin with the scalar expectation ignoring both exclusions, computed by upper/scalar.py. At primes through 1250 subtract from that price the following two deductions, each multiplied by $c_p/p$ and averaged. First, applying $C$ saves at least
$$
 \min\{C,(t\,2^{\ell-j}3^j p/(p-1)-p\delta_p)_+\}.
$$
Next apply $\Lambda$. Since $Zp/(p-1)\ge V$ by inclusion of the degree-three divisors, the saving **after the first deduction** still dominates (4). The terms therefore do not overlap. Both are nonnegative, so using the same lower sublaws and root truncation as in §4 is safe. The checked endpoints are
$$
 J\le1.6822381086878004-0.7840641769254089<0.9 .
$$
Using $0.9$ in place of $0.874$ in §6 now gives an upper endpoint of $0.810330559628$, still below $Q$. The number of distinct parts in §5 never needed the upper estimate on $J$. This route uses no C++ program, mod-four graph or signed-residual recursion. It does not give the 602 assertion by itself.

## Verification and scope

The supplied tests check the weighted inequality on 120 small product examples and the exact count and cross deduction on 2592 profiles with possible repeated prime factors. These are checks for implementation errors. The arguments above are needed for the unbounded statements. The proof depends on monotonicity of the actual support weight table and on $37^3>K$. For other initial blocks or thresholds these hypotheses and the small-divisor formula must be checked afresh. No conclusion about existence of covers of larger size follows from the inequalities. No external or formal review has been carried out.
