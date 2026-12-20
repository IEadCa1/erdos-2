# Linear prices, insertion orders and a cofactor certificate

**Research draft.** For a finite covering of the integers by congruences with distinct moduli, let $\mathcal A$ be the set of original moduli. Put
$$
 \mathcal B=\{d\ge10001:37\le P^+(d)\le30000,\quad v_{P^+(d)}(d)=1\},
$$
where $P^+(d)$ denotes the largest prime divisor. We propose the following necessary condition, with no bound on the number of rows:
$$
 \min\mathcal A\ge10001
 \quad\Longrightarrow\quad
 D_{\mathcal B}(\mathcal A):=\sum_{d\in\mathcal A\cap\mathcal B}1/d>2.15 . \tag{1}
$$
In particular, **reciprocal sum at most 2.15 implies minimum modulus at most 10000**. The sum counts overlap with multiplicity. It is not the density of a union. The proof never replaces a modulus by a smaller divisor. Any subcover must also satisfy (1) if the minimum is at least 10001.

The combinatorial principles in §§1–2 are standard forms of the Lovász extension, minimax and flow duality. See e.g. [Bach, Learning with Submodular Functions](https://arxiv.org/abs/1111.6453) and [Picard, Maximal Closure of a Graph](https://doi.org/10.1287/mnsc.22.11.1268). We give the deductions explicitly. The focus here is their application to both covering comparisons and a conditional cofactor construction giving a large feasible flow without building the graph. [Zhao on minimum gaps](https://github.com/Naszt/covering-system-papers/tree/main/papers/minimum-modulus-gap) uses complementary divisors to price missing moduli. [Zhao on reciprocal sums](https://github.com/Naszt/covering-system-papers/tree/main/papers/minimum-modulus-6-density-lower-bound) studies a different cutoff. The comparison and schedule sources are listed in [UPPER.md](UPPER.md).

## 1. A common principle for the joint and scalar comparisons

First take a finite ground set $E$ of later rows or groups of rows. Fix the initial comparison and the future prime schedule. For $S\subseteq E$, let $F(S)$ be the price when just those columns are present. Nonnegative additive inputs and directional convexity imply that $F$ is increasing and supermodular, with $F(\varnothing)=0$. Thus adding any disjoint fixed bundle has nondecreasing marginal cost as the base grows. These properties also hold after averaging with nonnegative weights.

For a permutation $\pi$ of the columns define $w^\pi_i$ as the increment when inserting column $i$. For any $S$, telescoping only the columns of $S$ in that order gives $F(S)\le w^\pi(S)=\sum_{i\in S}w^\pi_i$. Equality holds for any prefix of the order. Let $\mathcal W$ denote the convex hull of these marginal vectors. For $x\in[0,1]^E$ set $S_t=\{i:x_i\ge t\}$. Then
$$
 \min_{w\in\mathcal W} w\cdot x=\int_0^1 F(S_t)\,dt. \tag{2}
$$
Indeed every order gives an upper bound by integration. Sorting by decreasing $x_i$ makes all the threshold sets prefixes. For example, in the divisor-ideal bound of [STRUCTURE.md](STRUCTURE.md) §2, take $x_m=\eta\sum_{a\in S_m}1/a$. This converts the entire family of order inequalities into a single threshold integral.

Now fix any nonnegative column prices $v_i$. The best intercept in $F(S)\le b+v(S)$ for all sets is
$$
 \begin{aligned}
 b_* &= \max_{S\subseteq E}(F(S)-v(S))\\
     &= \min_{w\in\mathcal W}\sum_i (w_i-v_i)_+\\
     &= F(E)-\max_{w\in\mathcal W}\sum_i\min(w_i,v_i). \tag{3}
 \end{aligned}
$$
For the second line replace the maximum over sets by the maximum over $x$ of (2) minus $v\cdot x$. A threshold average cannot exceed the best set, and indicators are allowed. Apply the finite minimax theorem to the bilinear form $(w-v)\cdot x$, and maximize separately in each coordinate of $x$. The third line uses $\sum w_i=F(E)$. Mixing orders can be necessary. For two columns with value 1 only when both are present and prices $1/2$ each, the two orders give $(1,0),(0,1)$. Their equal mixture gives the optimal zero intercept, whereas either order alone gives $1/2$.

For any allowed family of sets $\mathcal A_0$, the best bound obtainable by a nonnegative linear price and its exact intercept also has a simple description:
$$
 \inf_{v\ge0}\{b_*(v)+\max_{S\in\mathcal A_0}v(S)\}
 =\max_{x\in\operatorname{conv}\{\mathbf1_S:S\in\mathcal A_0\}}
                    \int_0^1 F(S_t)\,dt . \tag{4}
$$
To see this, apply minimax to $w\cdot x$ on $\mathcal W$ and that convex hull. Using $v=w\in\mathcal W$ has zero intercept, attaining the left-to-right upper bound. Every linear estimate bounds the threshold integral on that hull by integration. This identifies the limitation of the whole class of linear prices. No assertion that the fractional maximizing $x$ is realizable by a covering is required.

## 2. A maximum flow for positive parts

For a finite collection of histories $h$ with nonnegative row contributions $a_{hi}$ and thresholds $t_h$, write
$$
 F(S)=\sum_h\left(\sum_{i\in S}a_{hi}-t_h\right)_+,
 \qquad b_h=\left(\sum_i a_{hi}-t_h\right)_+ .
$$
The capacities in the three layers of a network are $v_i$ from the source to column $i$, $a_{hi}$ from column $i$ to history $h$, and $b_h$ from $h$ to the sink. For a fixed set $S$ of columns on the sink side, choosing the cheaper side for each history gives the minimum cut with that $S$:
$$
 v(S)+\sum_h\min(b_h,\sum_{i\notin S}a_{hi})=v(S)+F(E)-F(S).
$$
The maximum flow equals $F(E)-b_*$ by (3). This is an exact finite reduction for a fixed price vector. The joint recursion has (2)–(4), but its full value need not be given by this simple positive-part network.

The small rational solver **flow.py** returns the full cost, a maximum flow, an optimizing set and the flow matrix. As a test take prices $(3,2,4)$ and two histories with $(t_h,a_h)=(4,(5,5,0)),(3,(0,2,3))$. Full cost is 8. The first two columns pay $3+2$ to the first history and the third pays 2 to the second. The flow of 7 leaves intercept 1, attained by selecting the first two columns.

For countably many columns and histories we need only weak duality. Given edge offers bounded by $a_{hi}$ and with each column offering at most its price, accept at each history the minimum of its total offers and $b_h$. Scaling down offers to meet the sink capacity is allowed. If the accepted total is $L$, then
$$
              F(S)\le F(E)-L+v(S). \tag{5}
$$
Indeed offers from omitted columns can pay no more than the decrease in that history's positive part after clipping to $b_h$. Contributions are nonnegative and summable under the estimates below.

## 3. The scalar covering model

Use $K=10001$ and the fixed schedule of UPPER.md. For a prime $p\ge37$ let $R$ be the random product over earlier primes, with independent exponents satisfying
$$
 \Pr(v_r(R)\ge j)=c_r/r^j,\qquad j\ge1,
$$
where $c_r=1$ for $r\le31$ and $c_r=(1-\delta_r)^{-1}$ otherwise. Write $W=W(\operatorname{supp}(R_{\le31}))$ for the initial weight. All $0<W\le1$. The full and actual loads are
$$
 X_p(R)=\sum_{e\ge1}p^{-e}\#\{a\mid R:ap^e\ge K\},\qquad
 Y_p(R)=\sum_{e\ge1}p^{-e}\#\{a\mid R:ap^e\in\mathcal A\}.
$$
For each actual row, $p$ is its largest prime, since $a$ divides an earlier history. The scalar comparison gives
$$
 Q\le F(\mathcal A)=\sum_{p\ge37} c_p E[W(Y_p-\delta_p)_+]\le
 J=\sum_{p\ge37} c_p E[W(X_p-\delta_p)_+] .
$$
Here only the later rows enter $F$. See UPPER.md §§1–2,6 and STRUCTURE.md §§4,7 for the independent scalar proof of
$$
 Q>0.81249371697414,\qquad J\le0.8981739317623914. \tag{6}
$$
These estimates involve no mod-four deduction or joint residual. If necessary extend the prime horizon after all actual rows. The scalar law up to the last actual prime is unchanged.

Use history $h=(p,R)$ with multiplier $\mu_h=c_p W\Pr(R)$, threshold $\mu_h\delta_p$, and contribution $\mu_h/p^e$ from $ap^e$ when $a\mid R$. The price vector is $v_d=1/(10d)$ for $d\in\mathcal B$ and zero otherwise.

## 4. The cofactor rule

For $d=ap\in\mathcal B$ let $C(a)=\prod_{r\mid a,\,r>31}c_r$, with each distinct prime used once. Choose an increasing function $f_{p,a}:\mathbb N\to[0,1]$ such that for a fresh history $R'$ of the same unconditional law,
$$
       c_p C(a)\,E f_{p,a}(\tau(R'))\le1/10. \tag{7}
$$
At the history $(p,R)$ offer $f_{p,a}(\tau(R/a))$ times the edge capacity if $a\mid R$. The key is the **remaining factor** $R/a$. We have $\Pr(a\mid R)=C(a)/a$. Conditional on $a\mid R$, the exponents of $R/a$ are still independent. At primes dividing $a$ the conditional tails are exactly $r^{-j}$, at all other earlier primes they are unchanged. The cofactor is therefore stochastically dominated under divisibility by $R'$. Using $W\le1$ and (7) bounds the total offer of this row by $1/(10ap)$, as required. This also handles all repeated prime factors in $a$.

Put
$$
 H_p(R)=\sum_{a\mid R,\;ap\ge K} f_{p,a}(\tau(R/a)),\qquad
 L=\sum_{37\le p\le30000}\frac{c_p}{p}E[W\min\{H_p(R),p(X_p(R)-\delta_p)_+\}]. \tag{8}
$$
For $a$ outside the chosen types set $f_{p,a}=0$. Both arguments of the minimum increase under divisibility of $R$. Thus in the lower evaluation of (8), it is safe to reduce each earlier rough exponent to 0 or 1. The source test (7) uses the **full** exponent law. This distinction is essential.

## 5. Exact finite certificate

**Upper quantiles.** Divide the previous primes $r>31$ into two families by $\delta_r\le1/5$ and $\delta_r>1/5$. Write $i,j$ for the two numbers of distinct such primes dividing $a$, and $c_0^*,c_1^*$ for the maximum previous $c_r$ in the families (at least 1). Keep $i+j\le9$. In (7) replace $C(a)$ by $(c_0^*)^i(c_1^*)^j$. Each offer function is zero below a rank $v$, a fraction $z/2^{24}$ at $v$ and one above $v$, or identically zero. Use a lower probability table for $\tau(R')\le512$, charging all missing mass at one. If $P_u$ are its lower probabilities, a nonzero offer is valid when
$$
  1-\sum_{u\le v}P_u+(z/2^{24})P_v
   \le 1/(10c_p(c_0^*)^i(c_1^*)^j).
$$
A null offer is always valid. The proposal uses integer scale $2^{118}$. **cofactor.py** audits all 177870 bounds with a second recurrence at $2^{144}$, starting at the integer 1 and convolving every prime separately, including the eleven small primes. On adding $r$, the divisor multiplier is 1 with probability $1-c_r/r$, and $e+1$ with probability $c_r(r-1)/r^{e+1}$ for $e\ge1$.

**History probabilities.** The clamped rough exponents are independent Bernoulli variables of probabilities $c_r/r$. Keep the probabilities of the two hit counts $(u,w)$ through $\ell=u+w\le9$ by addition of independent Bernoulli trials. This cutoff discards only nonnegative terms in (8). Group the primes through 30000 into 239 intervals $[p_0,p_1]$, each starting at the next unused prime and ending at the last prime at most $1.02p_0$ or 30000, whichever cutoff is smaller. Use the pointwise minimum of the offer functions within each interval and the maximum $\delta$ there. Sum $(c_p/p)\Pr(u,w)$ prime by prime with downward rounding at scale $2^{60}$. The independent source audit also verifies these lower weights.

**Clamped histories.** Write $n$ for the old smooth integer, $t=\tau(n)$, $k=\lfloor10000/p_0\rfloor$, and $D_b(n)=\#\{d\mid n:d\le b\}$. Since $37^3>10000$, the slack $p(X_p-\delta_p)$ is at least
$$
  t2^\ell\frac{p_1}{p_1-1}-p_1\max\delta
  -D_k(n)-D_{\lfloor k/p_0\rfloor}(n)/p_0-\ell D_{\lfloor k/37\rfloor}(n). \tag{9}
$$
The last term charges every previous hit as if it were 37. Before excluding small divisors, the total offers are at least
$$
 \sum_{d\mid n}\;\sum_{i=0}^u\sum_{j=0}^w
 \binom ui\binom wj f_{ij}\big(2^{\ell-i-j}\tau(n/d)\big). \tag{10}
$$
Here $f_{ij}$ is the interval minimum. Drop the term at $i=j=0$ for $d\le k$, and all terms with $i+j=1$ for $d\le k/37$. The latter may delete extra eligible terms, which is safe. Two earlier rough primes in $a$ already suffice for $ap\ge K$. Take the nonnegative part of the minimum of the resulting (10) and (9).

**Smooth histories.** The weighted mass of $n$ is $\eta W(\operatorname{supp} n)/n$, where $\eta=\prod_{r\le31}(1-1/r)$ over primes. Keep $n\le10^{12}$, rounding masses down at $2^{60}$. Formula (10) before exclusions depends only on the sorted list of exponents, which gives 4357 profiles across 2309712 integers. Through $10^8$ use the actual small divisors; at greater $n$ with $k>1$, subtract at most one unit per excluded term. Bound each $D_b$ from above by placing the largest exponents on the smallest primes. The exchange proof is in UPPER.md §5. For $k=0,1$ the exclusions are exact throughout. Rounding in (9)–(10) uses scale $2^{24}$ with the gross term down, losses up, offers down. The smooth average is rounded down at that same scale before multiplying by the lower interval weight. Final contributions are rounded down at $2^{60}$.

The file upper/cofactor.cpp checks $t\le8192$, $\ell\le9$, total retained smooth mass and each total interval weight below one. Thus every scaled raw sum is below $2^{47}$ (use $p/(p-1)<2$), and both weighted stages fit signed 128-bit arithmetic with a division between them. The upper quantile denoted 999999999 in the interchange file means the identically zero function.

## 6. Result and checks

Run **python replay.py density**. The recorded accepted flow is at least
$$
 L\ge347048717915257285/2^{60}>0.301016779137 .
$$
Combining (5), (6) and (8),
$$
 D_{\mathcal B}(\mathcal A)\ge10(Q+L-J)\ge2.1533656434937532>2.15
$$
using the unrounded rational endpoints. This proves the proposed implication (1). It places no upper bound on the reciprocal sum of an arbitrary cover.

The **tests** task includes exhaustive checks of (3) on 128 small flow instances, and 40 threshold calculations each tested against all 120 permutations. It also rejects two corrupted cofactor data sets and checks 460 history reductions against direct divisor enumeration including repeated powers. The accompanying programs share the frozen parameter input. This is a computational proof draft awaiting external review.
