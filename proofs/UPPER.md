# A mod-four correction and a residual recursion for distinct covering systems

**Research draft, with an integer certificate.** This is a proposed computer-assisted proof of $C_{90}\le12999$. External review and formal verification are outstanding. The question is [No. 90 in the optimization table](https://teorth.github.io/optimizationproblems/constants/90a.html). We use one lower cutoff $K=13000$ for the entire family. There is no induction over candidate minimum moduli. The same calculation at $K=10001$ gives an insufficient upper estimate of $1.0594653204746135$.

The framework comes from [Balister et al.](https://doi.org/10.1007/s00222-021-01087-5), [Dai, Li, Li and Yi](https://arxiv.org/abs/2611.15110v1), [Iqbal, Theorem 2](https://github.com/abdulrahimiqbal/verified-world-records/blob/00d4e4acac99c86358b61959a5b7b0019b10a453/examples/covering_90a/PROOF.md) and [Sonny, Theorem 1++](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/blob/1114c5b51b0cd78d1145a5005fed5047445457e1/PROOF.md). [Zhao, §4](https://github.com/Naszt/covering-system-papers/tree/main/papers/polynomial-ring-nonexistence) suggests retaining information about the first digit on the initial uncovered set. We combine a parity-dependent marginal estimate with a second-order expansion of a conditional independence polynomial. We also eliminate the linear part of the future exclusions analytically. This makes it possible to propagate signed residuals on exact, shrinking divisor profiles.

## 1. Comparison on a finite product

For a hypothetical cover enlarge its CRT product by extra independent digits and missing primes. Keep all primes up to a finite horizon at least $10^7$ containing the actual primes. Inside
$P=\{2,3,5,7,11,13,17,19,23,29,31\}$ keep the actual rows. Assign every other row to its largest prime. At prime $p$ write $c=c_p=(1-\delta_p)^{-1}<p$. In a fibre whose covered proportion is $a$, retain density $\kappa_c(a)=1/(1-\min(a,\delta_p))$ on the good part. Put the remaining mass $g_c(a)=(1+c(a-1))_+$ uniformly on the bad part. For an empty or full bad set use the uniform law. All densities are at most $\kappa_c(a)$. Old marginals are preserved. On each initial point not already covered, the sum of conditional bad masses is at least one if there is a cover.

Write $u_m$ for the total of the active old projection indicators at remaining modulus $m>1$. The current load bound is $a=\sum_{j\ge1}u_{p^j}/p^j$. For $e\ge0$ put $A_e=(\sum_{j=0}^e u_{mp^j})_{m>1}$ over moduli involving only later primes. With $V_e=\Phi_{\rm next}(A_e)$ set

$$
 B_p(V)=\sum_{e\ge1}\frac{p-1}{p^{e+1}}(V_e-V_0),
 \qquad K_\rho V=V_0+\rho B_p(V).
$$

From zero terminal value use the joint comparison

$$
 \Phi_p(u)=\max\{g_c(a)+K_{\kappa_c(a)}V,\quad 1+c(a-1)+K_cV\}. \tag{1}
$$

For clarity, the ingredients of the induction follow. A directionally convex function has increasing differences in all nonnegative directions. Assuming the next function is increasing and directionally convex, $B_p$ is increasing in the inputs since each $A_e-A_0$ and $A_0$ increase. For fixed $a$, both branches are nonnegative-weight averages of the next function plus constants. The second minus the first increases with the inputs. Hence the maximum has increasing differences. If different branches attain the maximum at $x+h$ and $x+k$, say the first and second respectively, compare the first-branch increment along $h$ at $x$ with the second-branch increment along $h$ at $x+k$ by inserting the second-branch increment at $x$. The same-branch case follows directly. Holding $B$ fixed, the part in addition to $V_0$ for $a<\delta_p$ is the maximum of $B/(1-a)$ and $1+c(a+B-1)$. They switch at $B=1-a$. The left slope at $a=\delta_p$ is at most $c$. Above this point use the affine expression, even for $a>1$. The slope in $B$ increases with $a$, giving the mixed differences. These facts imply the joint property by splitting increments into coordinate directions. Nonnegative linear substitutions preserve it.

To bound a true fibre, order its future columns by increasing exponent in the current coordinate. If a column hits, its increment in the next function is at most the one with every earlier column active. Taking expectations and using each column's marginal bound $\kappa_c(a)p^{-e}$ telescopes to $K_{\kappa_c(a)}V$. Increasing the true covered fraction to the load bound is valid by monotonicity. This proves (1) is an upper estimate. The same ordering argument works for a subprobability with prescribed marginal *upper* bounds.

For the upper comparison fill every missing allowable future modulus with one arbitrary row. Distinctness permits no more than one row per full exponent vector. First work with bounded depths, then take monotone limits. One may equivalently perform the limiting future comparison before rearranging the finitely many initial axes. The scalar estimate below gives integrability. For a fully nested old integer $n$, the input at $m$ is the number of $d\mid n$ with $dm\ge K$. In particular, writing $D_k(n)=\#\{d\mid n:d\le k\}$, $h=\tau(n)$, $k=\lfloor(K-1)/p\rfloor$, we have

$$
 a_p(n)=h/(p-1)-C_p(n),\qquad C_p(n)=D_k(n)/p+D_{\lfloor k/p\rfloor}(n)/p^2 .
$$

Here $37^3>K$. Let $F(n)$ denote (1) starting at 37 with this nested history.

## 2. Initial weights and a retained penalty

Use $s_U$ for the uniform probability of the event $R_U$ of avoiding every initial row supported inside $U$. For nonempty $A\subseteq P$ let $w_A=\sum_{d\ge K,\ \operatorname{supp}d=A}1/d$. Compute this by subtracting the terms below $K$ from $\prod_{p\in A}1/(p-1)$. Put $w_\varnothing=0$, $Q_\varnothing=1$ and

$$
 Q_U=Q_{U-j}-\sum_{j\in A\subseteq U}w_A Q_{U\setminus A},\quad Q=Q_P .
$$

This is the alternating sum over families of pairwise disjoint nonempty supports. All $Q_U$ are verified positive. Independence off each support and a union bound give the same recurrence with $\ge$ for $s$. Dividing by $s_{U-j}$ and inducting on smaller sets gives $s_U/s_I\ge Q_U/Q_I$ for $I\subset U$. Indeed the ratio needed on each subtraction is bounded by multiplying smaller-set ratios along a deletion chain. Thus $r=Q/s_P$ and $\rho_I=Q_I-rs_I$ satisfy $\rho_I\ge(Q_I/Q_U)\rho_U\ge\rho_U\ge0$.

Take independent geometric exponents $T_p$ with $\Pr(T_p\ge j)=p^{-j}$ on $P$, and $R=\prod_{p\in P}p^{T_p}$. For $U=P\setminus T$ use

$$
 W(T)=Q_U-\sum_{j\in P,\ j<\min T}
 \frac{Q_{U-j}-Q_U}{j\prod_{i\in P,\ i\le j}(1-1/i)},\qquad
 \widetilde E F=E[W(\operatorname{supp}R)F(R)].
$$

The empty minimum is infinity. The weights are positive. Write $O=P-\{2\}$ and $N$ for the odd part of $R$. Define

$$
 \begin{aligned}
 D_{T,b}&=\Pr(R_{O\setminus T}\setminus R_{P\setminus T},\ x_2=b\bmod 2),\\
 f_T&=E[1_{\operatorname{supp}N=T}(F(2N)-F(N))],\\
 \alpha_*&=E\sum_{e\ge1}2^{-e-1}(F(2^eN)-F(N)).
 \end{aligned}
$$

**Claim.** Coverage implies

$$
 \widetilde E F-Q\ge \alpha_*\rho_O+r\sum_{T\subseteq O} f_T\min_b D_{T,b}. \tag{2}
$$

Process the initial coordinates from largest downwards. At $j$, let $n$ be the integer formed from the already nested larger primes and $T$ its support. Use $J=P\setminus T$. Let $q$ be the conditional probability of $R_J$ given the other actual coordinates, and $q'=1_{R_{J-j}}$. With the other coordinates fixed, denote by $\Phi_e$ the cost on a nested hit to depth $e$ at $j$. Using the subprobability $1_{R_J}$ in the ordering argument gives at most

$$
 q\Phi_0+q'\sum_{e\ge1}j^{-e}(\Phi_e-\Phi_{e-1}).
$$

Equivalently use an independent geometric depth, retaining $R_J$ for a miss and $R_{J-j}$ for a hit, and subtract $(q'-q)\Phi_0/j$. The subtraction is at least $(q'-q)F(n)/j$. At the last step, $j=2$, all $\Phi_e$ are independent of actual coordinates. Each first-digit column has integrated marginal at most $s_{O\setminus T}/2-\min_b D_{T,b}$ under the restriction. This improves the depth-one part of the sum by $\min_b D_{T,b}(F(2n)-F(n))$.

For an arbitrary set function $s$, the ordinary telescoped expression before the new depth-one improvement is

$$
 s_P F(1)+\sum_{\varnothing\ne V\subseteq P}b_V s_{P\setminus V},
 \qquad b_V=\frac1j E[1_{\operatorname{supp}n=V-j}
    E_{t\ge1}(F(nj^t)-F(n))],
$$

where $j=\min V$, $n$ uses the primes larger than $j$, and the conditional depth law is $(j-1)/j^t$. To see this, write the final hybrid average $E[s_{P\setminus\operatorname{supp}R} F(R)]$ and subtract the penalties from each step. In the penalty at $j$ set all exponents through $j$ to zero and compensate by the reciprocal probability of that event. This gives $W$ with $s$ in place of $Q$. Collecting the positive terms for $V$ telescopes their multiplier to $1/\prod_{i<j}(1-1/i)$, and the only negative occurrence comes from removing $j=\min V$. This yields the formula above. For $s=Q$ it equals $\widetilde E F$. All $b_V\ge0$ and $\sum_{2\in V}b_V=\alpha_*$. Multiply the covering inequality by $r$, subtract it from this last expression, and use $\rho_{P\setminus V}\ge\rho_O$ when $2\in V$. This proves (2).

## 3. A common budget for two kinds of loss

Assign each point of $R_O\setminus R_P$ to one even row containing it. Write $p_d$ for the assigned mass at modulus $d$, $S_d$ for its odd support. Include unused even initial moduli with mass zero and arbitrary residues. Then

$$
 \ell_d=Q_{O\setminus S_d}/d-rp_d\ge0,\qquad \sum_d\ell_d=\rho_O .
$$

The first fact uses $p_d\le s_{O\setminus S_d}/d$. The identity follows from the recurrence at 2. Group the even vertices $i$ by their odd support $S_i$ and type A, B or C according as the exponent of 2 is $1,2$ or at least 3. Write $u_i=\sum_{d\in i}1/d$ and $q_i=u_i Q_{O\setminus S_i}$. Independently at each vertex sample a row proportionally to $1/d$. An A vertex specifies a parity, and B and C vertices specify a residue modulo 4.

For each $T$ let $y_T$ be the opposite parity from one attaining $\min_b D_{T,b}$. An arc $(i,T)$ is allowed only if $S_i\cap T=\varnothing$. Give it capacity $e_{iT}\le f_Tq_i$, subject to $\sum_T e_{iT}\le \beta q_i$, $\beta=0.08$. If the supports are disjoint, all points assigned to the corresponding row have the required deletion at $T$. Price those matching the minimizing parity at $e_{iT}/q_i$ per unit of assigned mass after multiplying by $r$. The shortfalls $\ell_d$ cost at most $\beta\rho_O$ in total. Thus

$$
 \widetilde E F-Q \ge (\alpha_*-\beta)\rho_O
              +\sum_{i,T}e_{iT}\Pr(\operatorname{parity}(i)\ne y_T). \tag{3}
$$

This accounting is essential to avoid using the same mass twice.

Now condition on the first two binary digits $b$. Keep odd vertices with weights $w_S$, and give an even vertex conditional weight $u_i(b)$ equal to $u_i$ times the probability its sampled residue contains $b$, multiplied by 2 for A or 4 for B,C. These are upper bounds for the corresponding conditional union probabilities. A and B have conditional support $S_i$, and C has $S_i$ together with a common coordinate for all the higher binary digits. Vertices with intersecting supports conflict. Write $H_b(t)$ for the alternating independence polynomial with all even weights multiplied by $t$. The verified worst total $\sum w_S+2\sum_A u_i+4\sum_{B,C}u_i<1$ (first sum over odd supports) implies every subfamily polynomial is in $[1-\text{weight sum},1]$ by deletion. The same ratio induction as above, starting from all odd vertices, gives

$$
 s_P/s_O\ge \frac{\sum_b H_b(1)}{4Q_O}.
$$

Averaging $H_b(0)+H'_b(0)$ gives $Q$. The second-order Taylor remainder sums $u_i(b)u_j(b)\int_0^1 2(1-t)H_{b,ij}(t)\,dt$ over conditionally disjoint even pairs, where $H_{b,ij}$ retains vertices disjoint from both. For $U=O\setminus(S_i\cup S_j)$ write $W_U,A_U,B_U,C_U$ for the sums supported in $U$ of odd weights and of the three even types, respectively. The integral is at least

$$
 L_{ij}=1-W_U-(2A_U+4B_U+4\epsilon C_U)/3,
$$

with $\epsilon=0$ if either endpoint is of type C, and $1$ otherwise. A pair is compatible if its selected parities agree when at least one is A, or its selected residues modulo 4 agree otherwise. On averaging, the remainder is at least

$$
 \Delta=\sum_{\{i,j\}} m_{ij} u_i u_j L_{ij}\Pr(\text{compatible}),
 \qquad m_{ij}=2\text{ when A occurs, and }4\text{ otherwise}.
$$

In particular $\rho_O\ge Q_O\Delta/(Q+\Delta)$. If $\Delta\ge0.01$, (3) alone gives the required deduction. Otherwise $(\alpha_*-\beta)Q_O/(Q+0.01)\ge0.54$ is certified. Give each compatible pair the capacity $0.54\,m_{ij}u_i u_jL_{ij}$.

A witness is a small family of pairs and arcs for which at least one charged relation holds for every digit choice. Charge its weight against every listed capacity. The candidate generator produces witnesses; the audit independently enumerates the admissible digits, checks each logical implication, and verifies the exact capacity totals. For example, two vertices including an A cannot be required both to match the parity of one label and to have incompatible parities. Also, three B,B,C vertices forced to the same parity cannot all have different residues modulo 4. The sum of witness weights lower-bounds (3) for every assignment, hence also after taking expectations. The choice of packing need not be optimal.

## 4. Obtaining the pressure coefficients from below

The needed terms are differences of the exact joint function. In the smaller configuration select a maximizing branch of (1), and in the larger use the same branch. At fixed past history let $a$ be the old load and $b$ the added load. The immediate increase is at least $c(b-(\delta-a)_+)_+$. The first branch can only increase its kernel parameter, which can only raise its continuation at the larger configuration. The other branch has constant kernel and immediate increment $cb$. Consequently the difference is at least the sum of these nonnegative rewards under the smaller configuration's chosen transition kernels.

Use a common uniform variable at each step to thin its positive depth to a Bernoulli hit. The baseline and the added rows are both nested as functions of the prior exponents, so these rewards are increasing. Keep odd initial roots $n\le9\cdot10^6$, $37\le p\le7000$, and at most 15 preceding Bernoulli hits. At $\ell$ hits let $k_j=\lfloor(K-1)/(2^jp)\rfloor$ and

$$
 Z_j=\left(\frac{\tau(n)2^\ell}{p-1}
   -\frac{D_{k_j}(n)+\ell D_{\lfloor k_j/37\rfloor}(n)}{p}
   -\frac{D_{\lfloor k_j/p\rfloor}(n)}{p^2}\right)_+ .
$$

This is a lower bound on the part with binary exponent exactly $j$. In the excluded divisors, at most one earlier large prime can occur. Every such prime is at least 37. Use the lower activation rate $\kappa_c(Z_0)/p$ or its downward rounding. This rate need only be below the true rate at the coupled larger history.

Fill the gap $(\delta-Z_0)_+$ in order with $Z_1,Z_2,\ldots$, and let $v_j$ be the portion of $Z_j$ left over. The rewards for $f_T$ and $\alpha_*$ are bounded below by $cv_1$ and $c\sum_{j=1}^{12}2^{-j}v_j$ respectively. The latter follows by summing each prefix through depth $e$ with weight $2^{-e-1}$ and using $\sum_{e\ge j}2^{-e-1}=2^{-j}$. Discard the nonnegative remainder. Weight each root by $\prod_{q\in O}(1-1/q)/n$. The code rounds all probabilities and positive terms down and the threshold gap up. It finds

$$
 \alpha_*\ge0.568953759401,\qquad \sum_T f_T\ge0.334762388028.
$$

The separate lower bound for each $T$ is used, rather than just their sum. There are 269218 checked witnesses. Their certified total is $\Gamma=89974694699633/10^{17}$. The checks on (3) also cover $\Delta\ge0.01$ by testing $(\alpha_*-\beta)Q_O\cdot0.01\ge\Gamma(Q+0.01)$ directly.

## 5. An upper recursion using shrinking divisor profiles

Under the scalar kernel $K_c$ let $d=1+T_p$ be 1 with probability $1-c/p$ and equal to $j\ge2$ with probability $c(p-1)/p^j$. Let $M_p(h)$ be the remaining expected sum of $g_c(h/(p-1))$, where $h$ is multiplied by $d$ on this step. At this point all exclusions are ignored. Let $E_p(n)$ denote the remaining expectation of the sum of the linear terms $c_p C_p(n)$ under the same kernels. Write $V_p$ for the joint value. Put

$$
 X_p=V_p-M_p+E_p .
$$

Since $V_p\le M_p$ by positive-kernel comparison, $X_p\le E_p$. A prime denotes the next layer. Writing $x=h/(p-1)$, $C=C_p(n)$, $z=x-C$, $\rho=\kappa_c(z)$ and $L=B_p(M')-B_p(E')$, substitution gives

$$
 X_p=\max\{K_c X'-c(\delta-x)_+,\quad
       K_\rho X'+c\min(C,(\delta-z)_+)-(c-\rho)L\}. \tag{4}
$$

In fact $g_c(z)-g_c(x)+c C=c\min(C,(\delta-z)_+)$. Only a lower bound on $L$ is needed. The dependence of $E'$ on a positive depth at $p$ uses exactly one further prime, since $37^3>K$. Thus

$$
 B_p(E')=\sum_{q>p,\ pq<K}\frac{c_q}{pq}
                    D_{\lfloor(K-1)/(pq)\rfloor}(n).
$$

If $z\ge\delta$, both branches in (4) reduce to $K_cX'$.

**Compression.** At fixed $h$ let $m_h(k)$ majorize $D_k$ over all integers with $\tau=h$. For $h\le400$ take the maximum over multiplicative partitions $h=\prod_i(e_i+1)$ with the exponents decreasing on the first primes. Moving the primes down only increases these counts. For $p<q$ and exponents $a<b$, reassign $b$ to $p$ and $a$ to $q$. Divisors with both exponents at most $a$ are unchanged, and the rest can be paired by swapping the two exponents to make them smaller. For $h>400$ use $m_h(k)=k$.

Let $A(h)$ be the maximum of 1 and the cutoffs $k=\lfloor(K-1)/p\rfloor$ for which some $h'\ge h$ has
$$
 \frac{h'}{p-1}-\frac{m_{h'}(k)}p-\frac{m_{h'}(\lfloor k/p\rfloor)}{p^2}<\delta_p .
$$
Only $p<K$ need enter this test. At $h'\ge12000$ the trivial bound already rules out all of them. Keep the divisibility bits for prime powers $r^e\le\min(k,A(h))$ with $r<p$. When $k>A(h)$ this layer is affine, otherwise the bits determine every needed count. Along future histories $k$ and $A(h)$ cannot increase, so old bits can be discarded irrevocably. No old prime above 113 can occur in a relevant divisor since $127^2>K$. For $h<140$ generate masks by choosing actual exponent factors $e_i+1$ whose product divides $h$ and truncating the recorded bits. For larger $h$ all possible prefixes are affordable. Unreachable auxiliary states do not affect a reachable path. The program uses ascending $h$ to update in place, since an active multiplier is greater than one.

**Scalar slopes.** Put $J_p(h)=M_p(h+1)-M_p(h)$. These are nonnegative and nondecreasing, by convexity. Truncating the future sum at 239999 lowers the differences. On that interval use
$$
 J_p(h)=g_c((h+1)/(p-1))-g_c(h/(p-1))
       +E_{K_c}\sum_{i=0}^{d-1}J'(dh+i).
$$
Clamping $d$ at 5 and rounding each argument down to a grid point gives lower bounds. The grid has unit steps up to 512, then doubles its step at powers of two, with its last point used beyond the grid. By tail summation
$$
 B_p(M')=\sum_{j\ge1}p^{-j}\sum_{i=jh}^{(j+1)h-1}J'(i).
$$
Keep 5 terms below 200, 3 below 2000, and 2 thereafter. The cross exclusion term is rounded up.

**Boundary.** Put $X^+=0$ when $p>50000$ since there are no further exclusions. Also take $X^+=0$ for $h>12000$ since all steps until $p\ge K$ must be affine. On the remaining grid evaluate (4) upwards at scale $2^{43}$, treating the expectation on $d\ge8$ by $X'\le E'\le 2K\sum_{q\ge37}(q^{-2}+q^{-4})<1024$, even summing over all integers. All kernel weights are nonnegative. For the initial state,
$$
 E_{37}(n)=\sum_{b\mid n}
 \left(\sum_{bp<K}c_p/p+\sum_{bp^2<K}c_p/p^2+
       \sum_{bpq<K,\ 37\le p<q}c_pc_q/(pq)\right),
$$
where all displayed prime sums start at 37. This permits the subtraction of
$$
 \sum_{n\le10^{12}}\frac{\eta W(\operatorname{supp} n)}{n}
             (E_{37}(n)-X_{37}^+(n))_+,\qquad
             \eta=\prod_{p\in P}(1-1/p),
$$
from $\widetilde E M_{37}$, summing over $P$-smooth $n$ only. On all omitted roots use $V\le M$. This deduction is internal to the bound on $\widetilde E F$ in (2), and the mod-four deduction is in the necessary condition (3).

## 6. Scalar expectation and prime tail

The sole external numerical input is the frozen profile from Sonny. For $37\le p\le239999$ its parameters have denominator $10^6$. Use the four recorded bands to $10^7$ and $\delta=511/1000$ thereafter. The program checks the hash, domains and counts.

Compute the scalar positive part as $E Y-E\min(Y,t)$ with $Y$ the current divisor-count product. Propagate the first moment upward. For the subtracted minimum propagate a lower mass table. The law of the initial $\tau$ is obtained by conditioning on the support, then multiplying the conditional factors with probabilities $(q-1)/q^{d-1}$ for $d\ge2$ on each hit. In the finite phase propagate a lower sublaw with $d\le6$. Starting at 239999, keep a separate sublaw with 15 or fewer factors 2, at most one factor 3 and any number of factors 1. Tables use scale $2^{118}$. First and third moment multipliers at a later prime are $1+c/(p-1)$ and $1+c(7p^2-2p+1)/(p-1)^3$.

At $10^7$ use the bound $\mathcal B(Y)=\sup_{t\ge0}(27/4)t^2 \widetilde E(Y-t)_+$. It satisfies $\mathcal B(Y)\le\widetilde E Y^3$ and $\mathcal B(YZ)\le\mathcal B(Y) E Z^3$ for an independent nonnegative factor. On each gap of the retained mass table the objective is $(27/4)t^2(A-tP)$, maximized at an endpoint or $2A/(3P)$. Pay the remaining third moment in full. The idea of averaging the cubic inequality over factors is also used in [Arifuddin](https://github.com/Foundation-0/math0/tree/294c8ffe1aa0f28273e8b3b142148710b0cdf4ae/teorth_c90a) and [Tiruviluamala](https://github.com/theslyprofessor/opt-certs-2026-12/tree/37fefb9d74fdf6e0aec6a3221414418ed44addce/C_90a_v1).

Here is an elementary prime bound sufficient for this certificate. With $N=\pi(10^7)=664579$, for $j>N$ we use $p_j-1>13j$. For $\psi(x)=\sum_{p^a\le x}\log p$, take the sum of $\log(\lfloor x/b\rfloor!)$ at $b=1,2,3,5,30$ with coefficients $1,-1,-1,-1,1$. The floor coefficients in the prime power expansion are periodic modulo 30, nonnegative and one for arguments in $[1,6)$. Hence the sum dominates $\psi(x)-\psi(x/6)$. By integration, each log factorial differs from $(x/b)\log(x/b)-x/b$ by at most $1+\log x$ for $x\ge1$. The main coefficient is $\log 2/2+\log 3/3+\log 5/5-\log 30/30<0.923$. Summing at $x/6^j$ down to 1 gives
$\psi(x)\le(6/5)0.923x+5(1+\log x)^2<1.11x$ for $x\ge10^7$.
The sieve gives $\sum_{p\le10^7}\lfloor\log_2 p\rfloor=14094680$, hence $\psi(p_j)>14.6j$ for $j>N$. These numerical inequalities are checked by rational log intervals.

For $q>10^7$, the cubic factor is at most $1+7.001c/q$. Its product between $N$ and the index $j$ (excluding both) is bounded by $(j/N)^{7.001c/13}$ by integration. Summing $4c\mathcal B(Y)/(27\delta^2(p_j-1)^3)$ with this growth factor, and integrating the decreasing majorant, gives at most
$$
 \frac{4c\mathcal B(Y)}{27\delta^2\cdot169(26-7.001c)N^2}.
$$

## 7. Endpoints and scope

The first route gives $1-Q+\widetilde E F\le1.0008322393141962$. Subtracting $\Gamma$ gives at most $0.9999324923671998$ using the unrounded rational values. Coverage requires at least 1 by (3). This is the proposed contradiction.

The second program recomputes the finite part by storing $Y_p=V_p+E_p$, not the signed residual. The two branches are
$$
 c(x-\delta)+K_cY',\qquad
 g_c(z)+cC+K_\rho Y'+(c-\rho) B_p(E').
$$
It uses upper chords of the convex scalar continuation on a grid with all integers below 2048 and step doubling thereafter. Beyond 262144 use the affine asymptote, exact there. Its slope bound is $\Lambda=\prod(1+c_p/(p-1))-1$ over the finite stage, and the offset is the sum of $c_p\delta_p$. Bound the geometric remainder from $d=7$ for $M$ and from $d=9$ for $Y$ using $\Lambda hd$ and $\Lambda hd+1024$ respectively. The alternate small-divisor majorant recursively splits off any exponent factor $b\mid h,\ b>1$ on the next smallest prime $r$, maximizing the sum of bounds at $(h/b,\lfloor k/r^j\rfloor)$ for $0\le j<b$. The actual bit patterns are converted to truncated integers for direct trial division. The alternate computation uses scale $10^{11}$ and subtracts the certified positive part of $\Lambda^+\tau-Y^++E^-$ on initial smooth roots up to $10^{15}$ from $\Lambda^+\widetilde E \tau$.

To restore the later scalar tail in this second route, a future increase bounded by a nondecreasing function $G(h)$ passes through either branch with increase at most $K_cG$. This follows since both kernels are positive and the largest kernel parameter is $c$. The second finite calculation, with the same initial weights, mid-range and infinite estimates and mod-four audit, gives $0.9999134814627197$. It is an independent method for the finite recursion only. Neither computation checks the analytic derivations mechanically.

## 8. Further recomputation with tilted laws

The cross task retains the second finite-stage algorithm but also changes the initial-law calculation, the two ranges after 239999, and the binary increment table. It shares the frozen profile, elementary domain checks and logical graph audit.

At the middle stage, change the independent factor laws by weighting each value $d$ by $d/E d$. For the initial block use the full support mass and the conditional first-moment tilt, keeping the total initial mean as normalizer. Then
$$
  \widetilde E(Y-x)_+=\widetilde E Y \cdot E^*(1-x/Y)_+.
$$
Within a band of constant parameters split the primes into blocks where the largest prime is at most 1.001 times the smallest. Use the smallest threshold $x$ of the block and the product extended through the end of the block. This is an upper bound by the monotonicity of the positive part under this coupling. Accumulate the scalar first-moment price outside the tilted expectation one prime at a time. In calculating the expectation subtract only the retained mass of $\min(1,x/Y)$. The lower sublaws in tilted.py use integer scale $2^{80}$. An omitted product is always paid at full price.

For the infinite range, tilt each multiplier at primes above 31 by $d^3/E d^3$ instead. Bound the old part by its full third moment. For the tilted product $Y$ it remains to bound
$$
 \sup_{t\ge0} (27/4) E^{(3)}[(t/Y)^2(1-t/Y)_+].
$$
Keep multipliers up to 4 through prime 2000, then only 1 and 2 with at most 42 doublings. Charge all lost probability with 1. Evaluate the remaining cubic on each interval between atoms, including any interior maximum. The middle and tail upper bounds become 0.0011789266514513 and 0.0000513192673037.

For the binary coefficients, the alternate C++ code factors the odd integers directly and subtracts the exclusions from the earliest $\ell$ distinct primes individually. It forms the full hinge for each truncation depth and sums depths 1 through 12 with their geometric probabilities, dropping the entire higher-depth tail. The two marginal numerators at scale $10^{12}$ are 567059530547 and 335239692338. The resulting new packing has 269392 witnesses and pays at least 0.0009006536257690. The authoritative sum for this route is printed by the cross task.
