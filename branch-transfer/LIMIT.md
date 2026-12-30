# A uniform obstruction for one retained prime

This is a statement about a numerical proof method for Erdős problem 2. It gives **no lower bound** for the minimum modulus of an actual covering. It is independent of the proposed upper bound in the accompanying paper.

## Result

Fix the cutoff $K=10001$ and the initial primes $P=\{2,3,5,7,11,13,17,19,23,29,31\}$. Use the completed joint comparison (3) of *Residue contrasts in distinct covering systems*, with the remaining primes in increasing order, at least through 29989. At each prime $p$ allow any real $1\le c_p<p$ common to the states there. Use zero terminal cost or a larger nonnegative continuation. The scalar comparison is covered too.

Choose **any** initial order, with its last exposed coordinate $b$ retained for residue comparisons. The weight notation lists $b$ first. Allow arbitrarily deep powers of $b$. In the test $J_\pi-Q-\Gamma<0$, suppose the certified deduction $\Gamma$ is bounded by the two full agreement budgets in Section 1 below. Then

$$
   J_\pi-Q-\Gamma \ \ge\ 0.0024485520600214.
$$

Adding a nonnegative upper estimate of a further tail cannot help. The assertion holds for all $11!$ initial orders. A pooled calculation that takes the worst axis separately at every initial support still gives a positive margin of $0.0007080014450845$.

This covers the quadratic component of the paper before adding any transported odd-miss term, even with more depths, arbitrarily many valid signed cuts and arbitrarily accurate matrix optimization. Its hypothesis is the **constant budget** in Section 1. A proof charging losses between later columns, jointly pricing two retained coordinates, or using genuinely different controls on real branches needs its own analysis. An argument exploiting integrality outside the stated budget is also outside the conclusion.

Run `python3 -B proofs/obstruction.py` for the stronger statement, or add `--pooled` for the single lower envelope. Without OpenMP use `--serial`. The finite certificate is independent of the floating-point search and of the upper-bound schedules.

## 1. Absorb all the allowed edges

Write $O=P\setminus\{b\}$. For a nonempty support $A$ let $w_A$ be the sum of $1/d$ over the admissible old moduli with that support. Use the usual avoidance polynomials $Q_I$, with $Q=Q_P$. For $S\subseteq O$ put

$$
 u_S=w_{S\cup\{b\}},\quad q_S=u_S Q_{O\setminus S},\qquad
 D_b=\tfrac12\sum_{S\cap T=\varnothing} u_Su_T,\qquad
 H_T=\sum_{S\cap T=\varnothing}q_S .
$$

Let $F(n)$ be the completed later comparison as a function of the initial nested integer. The independent exponents of the other initial primes give the integer $N$. Let

$$
 P_T=\mathbb E\left[\mathbf1_{\operatorname{supp}N=T}
      \sum_{j\ge1} b^{-j}\big(F(b^jN)-F(b^{j-1}N)\big)\right].
$$

The budget assumption is

$$
 \Gamma\le D_b+\sum_{T\subseteq O}H_T P_T. \tag{1}
$$

Here is why this is an optimistic ceiling for the method. Each old pair disjoint off $b$ has at most $b^j u_i u_k$ of raw price for agreement to the lesser depth $j$. This includes both orientations at equal depths, with a half each. For an old and a later vertex with disjoint other supports, the corresponding ceiling is $b^j q_i f_k$, with $\sum_{k:\,T_k=T}f_k\le P_T$. Here the symbols $u_i,q_i$ denote the corresponding masses before aggregation over depths. Independent uniform labels agree to that depth with probability $b^{-j}$. Summing these values gives (1), with a harmless extra diagonal in $D_b$.

In the Haar certificate this argument can be read directly off the constant in the quadratic form. Each paid pair contributes its raw coefficient divided by $b^j$. Nonnegative diagonal and link fees, the allowance for balance, the charges for signed triples, and the final shortfall can only decrease that constant. A replacement of raw edges by a pointwise valid witness cannot raise its uniform average. This reasoning does not require the uniform labels to come from an actual covering.

For independent geometric powers on all of $P$, let $R$ be their product. The weighted comparison is $J_\pi=\mathbb E[\mathcal W_\pi(\operatorname{supp}R)F(R)]$, with $\mathcal W_\pi$ defined in Section 4 of the paper using that order. By telescoping,

$$
 \sum_{j\ge1} b^{-j}(F(b^jN)-F(b^{j-1}N))
 =\sum_{j\ge1}(b-1)b^{-j-1}F(b^jN)-b^{-1}F(N).
$$

Thus the later part of (1) can be paid in full simply by changing the initial weights. For $V\subseteq P$, let $U=P\setminus V$. The new weights are

$$
 L_b(V)=
 \begin{cases}
 Q_U-H_{V\setminus\{b\}} & b\in V,\\
 \mathcal W_\pi(V)+H_V/(b-1)& b\notin V.
 \end{cases} \tag{2}
$$

The positive term in the second line matters. A hit on $b$ already has weight $Q_U$. On a miss the factor $1/b$ is divided by the miss probability $(b-1)/b$. In the first line $Q_U-H_{V\setminus\{b\}}\ge Q_{U\cup\{b\}}>0$ by the recurrence, since deleting additional primes only increases the remaining $Q$ values.

For the second line take the smallest weight over orders at that support. The first prime in the notation is $b$. Move every other absent prime ahead of the first hit. The subtracted terms are nonnegative. With the set $U$ fixed, write $d_j=Q_{U\setminus\{j\}}-Q_U$. The ordering that subtracts the most has the remaining absent primes sorted by increasing $d_j$. Indeed the difference of the two orders $i,j$ and $j,i$ in the sum subtracted is the positive preceding multiplier times $(d_j-d_i)/((i-1)(j-1))$. These minima need not be attained by one common permutation. All the lower weights are verified positive.

We take the pointwise minimum of (2) over a set of retained primes, and the largest $D_b$ over that set. It remains to bound the resulting weighted expectation from below for every schedule. All subsequent terms use the lower weights. Positivity permits truncation at prime 29989.

## 2. A reciprocal potential for shared controls

This step can be used for other nonnegative finite comparisons. It develops the incoming-mass argument in [Zhou's earlier obstruction, Sections 2 and 3](https://github.com/IEadCa1/erdos-2/blob/52f907582de7ee0c6eed0a1bc4497803ee452b6e/proofs/BARRIER.md). We replace the logarithm by $1-1/r$. This removes transcendental evaluations and produces an inverse transition ratio in the local bound.

At a layer, $G_s(c)\ge0$ is the immediate cost in state $s$ and $P_{st}(c)$ the transition to the next layer. The nonzero edge set is fixed. Each group starts with mass one and its initial weights are included in the costs. Let $\mu_s$ be arriving mass, and choose a reference $\nu_s$ with the same starts. At each edge take $0\le f_{st}\le\nu_s P^0_{st}$ with $\nu_t=\sum_s f_{st}$. States with zero reference mass may be discarded, since the comparison is nonnegative. Retain all transitions between retained states in the actual process. The reference need only be a positive comparison kernel with the same allowed edges. It need not be a minimizing schedule.

Write $r_s=\mu_s/\nu_s>0$ and take the potentials

$$
 \mathcal P_s(r)=d_s r+h_s(1-1/r),\qquad h_s\ge0,
$$

zero at the terminal layer. The $d_s$ may be signed. Since $r_t\ge\sum_s(f_{st}/\nu_t)r_s P_{st}(c)/P^0_{st}$, the increasing concave nonlinear part at the destination is bounded below by its weighted values on the edges. The linear part is transferred exactly, even when $d_t$ is negative. Put

$$
 \begin{aligned}
 \lambda_{st}&= f_{st}h_t/\nu_t, & \alpha_s&=h_s-\sum_t\lambda_{st},\\
 Y_s(c)&=\nu_sG_s(c)-d_s+\sum_t \nu_s P_{st}(c)d_t/\nu_t,\\
 A_s(c)&=h_s-\sum_t\lambda_{st}\, P^0_{st}/P_{st}(c).
 \end{aligned}
$$

For any interval $I_s$ containing every possible ratio, a lower bound on the total comparison is

$$
 \boxed{\sum_{\rm starts} d_s+
 \sum_{p}\inf_c\sum_{s\text{ at }p}
 \left[\inf_{r\in I_s}\{rY_s(c)+A_s(c)/r\}-\alpha_s\right].} \tag{3}
$$

Indeed subtract each source potential from the layer cost, add the next potentials, and apply the edge bounds. The differences telescope, and $\mathcal P_s(1)=d_s$. The common-rate infimum sits **outside** the state sum. Interchanging them would give another and weaker test.

On an interval of $c$ where the costs and probabilities are affine, $A_s$ is concave since all denominators are positive. For each $r>0$ the expression inside brackets is concave in $c$, so its infimum in $r$ is concave too. Lower chords between any certified endpoints suffice, including across intermediate grid points if there is no break. In $r$ the only possible interior minimum occurs when both coefficients are positive, at $r=\sqrt{A/Y}$, of value $2\sqrt{AY}$. A negative $A$ is allowed, in which case the minimum occurs at an endpoint.

## 3. A finite lower process

For every smooth integer $m=2^e n$, keep $n$ odd and $31$-smooth through $10^{10}$, and $0\le e\le18$. The initial mass is the weight (2) times $\prod_{p\in P}(1-1/p)/m$, rounded down. There are $116780$ odd roots. Partition the retained roots into 239 groups by divisor count $t=\tau(m)$ and, for small counts, a bin of $D_{100}(m)$, where $D_v$ counts divisors at most $v$. The exact bins are in `bucket`. The proof needs only the extrema and grouped sums actually computed.

Take the first branch of the joint rule. Clamp a later divisor-count multiplier to $1,2,3$. With a common lower kernel rate $x$ within a group, its probabilities are

$$
 1-x/p,\qquad x(p-1)/p^2,\qquad x/p^2.
$$

The state keeps $i\le16$ factors of two and $j\le2$ factors of three. Drop paths beyond these limits. Store the identity of a sole hit through $97$ until it is irrelevant. The clamped rough multiplier is $M=2^i3^j$. For $k=\lfloor 10000/p\rfloor$ the exact load on such a history is

$$
 a=\frac{t M}{p-1}-
 \frac{D_k(m)+\sum_{r\in B} D_{\lfloor k/r\rfloor}(m)}p-
 \frac{D_{\lfloor k/p\rfloor}(m)}{p^2}
$$

where $B$ is the set of prior rough hits. No pair of rough primes divides a number at most $k$. For several hits the cross sum is overestimated using the first $i+j$ primes from 37 onwards. For a single untracked hit the cross sum vanishes, since $101^2>10000$. All cross and second-power arguments are at most seven, so five divisibility flags suffice. Negative lower loads are clamped at zero.

For the kernel use the group minimum of $t$, the minimum of $t-D_k$, the maximum of $D_{\lfloor k/p\rfloor}$ and the largest cross counts. The immediate costs still use individual lower loads. Reducing the kernel rate and clamping the hit depth are legitimate before replacing the continuation by a lower bound, since the true continuation is increasing in its inputs. The common lowered transition now depends only on the group and state, so the initial weights in each group can be summed in the immediate costs. This is a backward induction, without assuming monotonicity of the truncated process itself.

Let $M_0=2048$ and use $c_j=M_0/(M_0-j)$ at $0\le j<M_0$. For each load below one round it down to $j/M_0$. The hinge break is exactly $c_j$. For loads at least one use the constant one plus a downward-rounded nonnegative slope times $c$. The transition rate is lowered by clipping at the group lower load, itself rounded down on this grid, and at a further cap below three. Round all rate values down at $2^{43}$. Between the chosen knots interpolate the rate linearly in $c$. This remains below $\min(c,1/(1-a))$ for a load below one, and below $c$ otherwise. Include every hinge break and every kernel break. Past the last grid point the rates are constant and the costs cannot decrease. This covers the entire continuum, even if a grid point exceeds $p$ in the auxiliary comparison.

## 4. Integer details

In units $S=2^{60}$ let $n_s=S\nu_s$ and $F_{st}=\lfloor n_s P^0_{st}\rfloor$. The next $n_t$ is their sum. Forward lower and upper masses use edgewise minima and maxima with outward rounding. The upper bound is also at most one. A positive reference edge has positive actual probability.

A ratio at a state reached by $k$ hits is at least $2^{-k-5}$. A hit has probability ratio at least $1/2$ since the reference rates are at most two. For a miss use $(p-3)/(p-1)$. The product over the full range is checked to exceed $1/32$. This ratio induction also works when the rounded lower mass is zero. It is needed by the reciprocal term.

The integer potentials are chosen by a backward pass. With $j_*$ read from the reference table, let $u$ be the rounded-down weighted price at $j_*$ and $v$ the rounded-up price at $\lfloor 0.6 j_*\rfloor$ multiplied by $4/5$ and rounded up again. These are a choice of certificate, with no optimality assumption. Set

$$
 D_s=u-v+\sum_t\left\lfloor F_{st}D_t/n_t\right\rfloor,\qquad
 H_s=v+\sum_t\left\lceil F_{st}H_t/n_t\right\rceil .
$$

Use $d_s=D_s/S$ and $h_s=H_s/S$. There are at most three outgoing transitions, hence $v\le S\alpha_s\le v+3$. Compute a lower $SY_s$ by rounding the signed coefficients $n_sD_t/n_t$ down before taking the expectation. Compute a lower $SA_s$ by starting with $v$ and adding

$$
 S\lambda_{st}\,(1-P^0_{st}/P_{st})
$$

with the coefficient rounded down for nonnegative factors, up for negative ones. Both hit ratios are the same. The subtracted $S\alpha_s$ is bounded by $v+3$. The function `phi` compares the two terms at each endpoint to locate an endpoint minimum. If integer floors tie, the unrestricted arithmetic-geometric mean is still a lower bound for positive coefficients. The integer square root is obtained by decreasing Newton iteration.

For knots $l<r$ with lower values $x,y$, the chord at $j$ is

$$
 x+\frac{(x-y)(M_0-r)}{r-l}
   +\frac{(y-x)(M_0-l)(M_0-r)}{(r-l)(M_0-j)}.
$$

Round down the constant part and the numerator of $1/(M_0-j)$ separately. The code adds these lower chords over half-open ranges and checks the final knot separately. Each resulting open segment is affine in $c$, so its endpoint limits suffice. At a shared grid boundary the same certified local endpoint is used before rounding. The aggregate value at every grid point bounds the unrounded piecewise-linear interpolant there from below. Interpolating the aggregate lower values also gives a valid bound on each interval. The checks use signed 128-bit arithmetic and overflow traps.

## 5. Certificate values

| Allowed retained axes | Lower numerator over $2^{60}$ after old-later allowance | Old-old ceiling | Remaining margin |
|---|---:|---:|---:|
| $2$ | 942527820201004788 | 0.0025702991978017 | 0.0024485520600214 |
| $3$ through $31$ | 952470936288796947 | 0.0013502451200393 | 0.0122928845887116 |
| All eleven in one envelope | 940521101967187340 | 0.0025702991978017 | 0.0007080014450845 |

Here $Q<0.8124937169741420$. Displayed lower margins use full rational inputs before decimal rounding. The last row is a cross-check with a deliberately weaker pointwise envelope. Each row stands on its own.

The proof files are [obstruction.py](proofs/obstruction.py), [reciprocal.cpp](proofs/reciprocal.cpp), [reciprocal.hpp](proofs/reciprocal.hpp) and [reference.txt](proofs/reference.txt). The last file fixes a comparison flow only. Replacing it does not change the admissible schedules. Earlier work using a logarithmic potential and a different class of pair corrections is in [the original notes](https://github.com/IEadCa1/erdos-2/blob/52f907582de7ee0c6eed0a1bc4497803ee452b6e/proofs/BARRIER.md).

## 6. Enlarging the initial block to 37

The same test applies to every one of the $12!$ orders of the twelve primes through 37. The first later prime becomes 41. The lower comparison now continues through 64997. Use `python3 -B proofs/obstruction.py --include-37` to reproduce this case. All prices and all avoidance polynomials are recomputed on the new block, including the worst order for each support. The two subsets of permitted axes give

| Retained axis | Lower numerator over $2^{60}$ after old-later allowance | Old-old ceiling | Remaining margin |
|---|---:|---:|---:|
| $2$ | 909445795814956597 | 0.0037063459129190 | 0.0043051301827528 |
| $3$ through $37$ | 921142436664119172 | 0.0019275556750501 | 0.0162291391561774 |

Here $Q<0.7808070099686358$. The count of retained odd roots is 168525 in 239 groups. There are 6481 stages. The small-divisor cutoff is now 243 and the early single-hit list has 13 primes. The same seven small indexes suffice. In the ratio induction use $2^{-k-8}$ in place of $2^{-k-5}$, with the corresponding product check at $1/256$. The new reference data in [reference37.txt](proofs/reference37.txt) fix the reference flows only. The controls still range over the whole continuum.

The additional contribution in [TRANSPORT.md](TRANSPORT.md) is outside the two budgets in (1). It charges the loss on an odd prime miss when the binary coordinate is still real. The local comparison in [FEEDBACK.md](FEEDBACK.md) instead allows the control to vary between actual residue cells. Neither is contradicted by the obstruction proved here.

## 7. The enlarged ordered method also has a positive residual

The following result includes the extra allowances of [TRANSPORT.md](TRANSPORT.md), including the additional ternary debit. It fixes the increasing order of the initial weight formula and the binary retained prime. Thus it has a different scope from Sections 1–6. The later primes run in increasing order at least through 64997, with an arbitrary shared real control at each stage.

For $b=2$ use $W_T=Q_{O\setminus T}$ and the $H_T$ of Section 1. Write $T\to U$ when $U=T\cup\{p\}$ for $p<\min T$ in $O$. Allow the full binary coefficient
$$
 H_T^+=H_T+\sum_{T\to U}
       \frac{W_U-W_T+H_T-H_U}{p-1}.
$$
Indeed each transferred rate in Section 4 of the transport note is at most $1/(p-1)$. The extra constant costs at most the part involving $W_U-W_T$ times $P_T$. On averaging the boosted raw agreement prices over uniform labels, even the deepest old groups can be included in the amplification. The old groups disjoint from $T$ but touching $p$ have total allowance $H_T-H_U$. This also covers the version with simple clipping. The ordered choice at equal binary depths can still pay at most one orientation of every old pair with coefficient at most one. Thus $D_2$ is a valid old-old ceiling, including the support-dependent version. The prices of all signed triples, all sibling constraints and all final adjustments are nonnegative. As before they cannot increase the raw constant. This bound does not presuppose that a minimizing coloring can be realized.

Insert $H_T^+$ for $H_T$ in (2), this time keeping the given order in $\mathcal W$. To include the entire ternary payment (11) of the transport note, even before clipping, let $T$ range over subsets of primes larger than 5 and put
$$
 B_T=Q_{P\setminus(T\cup\{3\})},\qquad
 a=B_{T\cup\{5\}}-B_T.
$$
With $A_U$ the unweighted odd-root contribution at support $U$, the additional permitted amount is $a(A_{T\cup\{3\}}-A_T/2)/4$. The geometric probability of missing 2 is $1/2$. Subtract $a/2$ from the weight at support $T\cup\{3\}$ and add $a/4$ at $T$, both with 2 absent. All these replacements use the same $F$ as in the completed comparison. The resulting weights are positive, so the finite lower process and reciprocal potentials apply directly.

| Initial primes | Minimum new weight, lower | Lower numerator over $2^{60}$ | Residual after all allowances, lower |
|---|---:|---:|---:|
| Through 31 | 0.6138286371539640 | 944656250945383237 | 0.0042946714496534 |
| Through 37 | 0.5526728636187052 | 905264227466599873 | 0.0006781977926048 |

The first row uses 6482 stages and the same shift of eight in the ratio bound as the second. Run `python3 -B proofs/remaining.py` and `python3 -B proofs/remaining.py --include-37`. Both have a `--serial` option. The certificate covers the stated ordered budgets at any binary depth. It leaves open genuinely different debits, changes of the initial block, and nonconstant rate profiles on real residue cells. In particular it says nothing about the existence of a covering at the cutoff.

## 8. A biased test at all binary depths for the two-coordinate method

The method in [MIXED.md](MIXED.md) requires a new obstruction. There are 13 small primes, through 41. Fix $K=10001$ and the order of that note. Take all later primes from 43 through at least 179999 and allow at every prime any shared real rate in $[1,p)$. Consider the test of (5)–(7) there with the full family of completed later columns and any nonnegative tail. Its admissible agreement certificate uses old laws of mass at most one, later laws of mass one, their stated inheritance links and the balance inequalities. It can use **any number of digits**, all joint inequalities valid on those laws, and exact positive forms. Its asserted lower deduction must hold on all laws satisfying these conditions, with old-old and old-later prices limited to those of the method.

In this class a positive residual of at least $0.0007854741037308$ remains. Full compatibility of all the words in a joint law still does not force an exclusion. The example of laws below is fractional. It does not assign a single residue to each original modulus. Additional information from true labels, intersections of later columns, the joint distribution across other axes, or choices of rates on actual fibres may escape the result.

### 8.1. An explicit parity bias

Write $J\subseteq O$, $T\subseteq O\setminus\{3\}$, $H=T\cup\{3\}$. Use $K_J,B_{Ji},W_J$ from (4) of the mixed note and its $A_J,p_J$ from (5). The total price of the later measures in the balance test, before any thinning, is $P_0+P_1$, where
$$
 P_0=\sum_T K_T p_T,\qquad P_1=\sum_T K_H p_H.
$$
If a power $r^a$ is added to a completed nested root coprime to $r$, each compatible column in the old root has at least $a+1$ copies at the new root. Each is still above the cutoff. By increasing differences, adding a nonnegative bundle $a+1$ times produces at least $a+1$ times its original increment from a no smaller base. Thus for each binary depth, or any group of depths, the unweighted prices satisfy
$$
 p_{H,E}\ge p_{T,E}\sum_{a\ge1}\frac{a+1}{3^a}
                 =\tfrac54 p_{T,E}.\tag{8}
$$
The factor already includes the probability ratio with the ternary miss. Also $p_J\ge A_J$, by applying the same argument to powers of 2. Indeed $F(2^eN)\ge(e+1)F(N)$ and $A_J+p_J$ is the full geometric binary average. The finite check gives $K_H\ge K_T>0$, hence $P_1\ge5P_0/4$.

Set every old mass to one. Give the old laws meeting 3 a first digit with sign $+1$ and make all other old laws uniform. Every higher digit is independent and uniform. Put $a=\sum_{i:3\in S_i}(1-g_i)q_i$. We assume $0\le g_i\le1$ as required in the mixed test. Thus $0\le a\le\sum_{i:3\in S_i}q_i<0.099046$.

Use common first-digit means $-1/2$ on the later laws at $T$ and
$$
                     z=(P_0/2-a)/P_1
$$
on the later laws at $H$, with all deeper digits independent and uniform. Section 8.2 proves $P_1>a$. Consequently $-1\le z\le2/5$ and the resulting aggregate measure is uniform on every binary level. Thinning can change its integral against a bounded contrast by at most the discarded mass, which is already allowed in (7) of the mixed note.

The inheritance link on adding 3 requires the law at $H$ to dominate the one at $T$ times a factor at most $p_{T,E}/(2p_{H,E})\le2/5$. The minority-sign check is $1-z\ge(2/5)(1+1/2)$, and the other sign requires $1+z\ge(2/5)(1-1/2)$. To see the latter with room to spare, the numerical estimate below gives $a/P_1<1/2$, so $z>-1/2$. Links on adding any other prime connect identical laws. Zero-price groups may be ignored. Every normalized residual law is nonnegative, and independent samples realize all joint comparisons.

### 8.2. The adjusted starting weights

For any vector $f$ on odd supports define $Df$ by first applying $L$ on the primes above 3 in both copies of the tree, then taking
$$
 (Df)_H=(Lf)_H,\qquad (Df)_T=\tfrac32(Lf)_T-\tfrac12(Lf)_H.
$$
Let $h_J=\sum_{i:S_i\cap J=\varnothing}q_i$ and $h^3_J$ be the same sum restricted to $3\in S_i$. Put
$$
 K=DW,\qquad R=D(W-h),\qquad B^3=Dh^3 .
$$
Here $K$ in this display is the vector of coefficients. The scalar cutoff remains 10001. The finite check gives $0<R_J\le R_J+B^3_J\le K_J$ and $B^3_H=0$.

Since any disjoint pair of old supports has at least one law uniform, the old-old part costs at most $D_2$ of Section 1. For an old-later pair, the uniform-label price is multiplied by $1/2$ when the old support meets 3, and by one otherwise. Indeed only the first digit can be biased and, for an old row meeting 3, a disjoint later support must avoid it. Therefore after subtracting all eligible prices the residual is at least
$$
 \sum_J R_J(A_J+p_J)+\tfrac12\sum_T B_T^3 p_T -Q-D_2.\tag{9}
$$
To check the use of $R$, first allow every pair and ignore clipping. Combining the subtractions from the base and the pair prices gives $R$ at all depths. Decreasing $b_{Hi}$ in (4) of the mixed note also increases $B_{Ti}$ by half the change, but only for old rows avoiding 3. This can only decrease the full subtraction because $A_H+p_H\ge(A_T+p_T)/2$. All other downward roundings and edge thinnings reduce the subtraction. The biased part of (9) uses only old rows meeting 3, where $B_{Ti}=3k_{Ti}/2$ before rounding and is independent of $b$. Old deficits vanish on these laws.

The first two sums of (9) are a positive weighted geometric expectation. At odd support $J$ the new coefficient is $R_J-B_J^3/2$ on a binary miss and $R_J+B_J^3/2$ on any hit. They are positive for every support. The reciprocal lower calculation gives at least
$$
             869859597644961310/2^{60}>Q+D_2 .
$$
This bound on the weighted expectation is independent of the existence of the bias. Since it is at most $\sum K_J(A_J+p_J)\le2(P_0+P_1)$, it gives $P_1\ge5(Q+D_2)/18>0.2093$. In particular $a/P_1<1/2$, justifying Section 8.1 without circularity.

### 8.3. A longer finite calculation

Run `python3 -B proofs/mixed_limit.py`, optionally with `--serial`. The initial law uses [reference41.txt](proofs/reference41.txt) only for reference flows. The computation has 16,329 stages starting at 43, 233,977 odd roots and the same 239 groups. Twelve single-hit primes through 97 are tracked. Use shift eight for the lower ratio bound. For the two longer-prime variants of Sections 6–7 and for this one, only $k$ actually used by the finite process enter the proof.

The 41 version uses two refinements of Section 3. Let $a=n/d$ be an individual lower load in $(0,1)$ and $b=\lfloor a M_0\rfloor$. At a knot $j<b$ retain the fractional numerator in the positive load term, with its mass product rounded down. At $j\ge b$ use zero. This lowers the charge at $b$, so the chord up to that point remains below the true affine portion. The segment containing the actual break, between $b$ and $b+1$, has lower charge zero. For a group kernel retain both grid indices around its clipping point and lower the rate to the true rational cap rounded down. Chords in the real control variable stay below the concave clipped kernel. The local potential is evaluated on the resulting affine lower process as in Section 4. Neither step samples the candidate controls on a finite grid to stand for all real choices.

## 9. Parity subtraction and one more real coordinate

The obstruction can cover both the stronger first contrast of [MIXED.md, Section 6](MIXED.md) and the scalar addition in [FIFTH.md](FIFTH.md). The initial primes, order, horizon, completed comparison and common-rate hypotheses are as in Section 8. Here we use the adjusted first contrast in place of the original first contrast. One can also choose to subtract just a fraction of each permitted parity price. We do not impose several different first-contrast vectors simultaneously.

Use the biased laws of Section 8 with later mean $-d$ at $T$, where $d=6/13$. First subtract the proposed parity payments from both endpoint weights as in the adjusted test. On the exact unthinned balance weights let $a'$ be the remaining old weight at vertices meeting 3. Let $P'_0,P'_1$ be the remaining later totals off and on 3. As before the additional error from later thinning is paid by the discarded allowance. These totals obey
$$
 0\le a'\le a,\qquad 0\le P'_0\le P_0,\qquad
             P'_1\ge\tfrac89 P_1.
$$
For the last inequality, the total parity price incident with each later support $H$ is at most its unweighted price times $K_H-R_H$. The expression uses the full unclipped coefficients on the later supports containing 3. The program checks $9R_H\ge8K_H$ at every such support. Nonnegativity of the new old weights follows from the vertex condition in the mixed note.

Set the later first-digit mean at $H$ to $z=(dP'_0-a')/P'_1$. From (8), $z\le9d/10$ and $9d/10+(2/5)(1+d)=1$. In the other direction, the new lower calculation again gives $P_1\ge5(Q+D_2)/18$. Hence $a'/P'_1<2/3$, which verifies the other digit inequality $1+z\ge(2/5)(1-d)$. This makes a valid balanced choice. All later levels are uniform.

The new lower bound has $d$ in place of $1/2$ in (9). To include the scalar addition use the full $d_0$ of Section 4 of the fifth-prime note, ignoring every clipping loss and allowing every binary depth. If $T$ is a subset of primes above 5 and $J=T\cup\{5\}$, this enlarges the allowed deduction to include
$$
  \tfrac32 d_0\left[(A_J+p_J)-(A_T+p_T)/4\right].
$$
Indeed at each depth the corresponding difference is nonnegative, and each scalar coefficient chosen by that method is at most $d_0$. Subtract $3d_0/2$ from the starting weight at $J$ and add $3d_0/8$ at $T$, on binary hits and misses alike. This deduction is nonnegative, so the comparison with $2(P_0+P_1)$ in Section 8.2 is still valid. All modified starting weights are checked positive.

| Allowed addition | Weighted lower numerator over $2^{60}$ | Residual lower |
|---|---:|---:|
| Adjusted first contrast | 869457596748765073 | 0.0004367939077331 |
| Adjusted first contrast and the full scalar addition at 5 | 869190907169379131 | 0.0002054775706535 |

Use `python3 -B proofs/mixed_limit.py --adjusted` or `python3 -B proofs/mixed_limit.py --five`. The residuals apply to these specified comparison tests. They neither certify the existence of a cover nor exclude a stronger argument that charges a new type of loss.

## 10. The original and adjusted contrasts can be imposed together

A stronger conclusion holds for the unchanged contrast caps used in the verifier. Keep the full scalar allowance at 5 from Section 9, and use the bias $d=1/2$ of Section 8. The modified reciprocal calculation, independently of any proposed labels, yields
$$
        869592940739969273/2^{60}\ge Q+D_2+0.0005541861071703 .
$$
The comparison has only decreased by a nonnegative term, so the bound on $P_1$ still applies. Choose the law that balances the original, unadjusted weights. The argument in Section 8 gives the displayed residual after the 5 allowance and the expected prices of **all** agreements in the permitted budget.

For any chosen subset of the parity payments the change of signed imbalance on this law has absolute value at most
$$
       \sum m_{ij}|z_i+z_j|
       \le\sum m_{ij}(1+z_i z_j),
$$
where $z_i,z_j\in[-1,1]$ are first-digit means. The inequality follows from $(1-z_i)(1-z_j)\ge0$ and $(1+z_i)(1+z_j)\ge0$. The right side is precisely the expected payment on those pairs, since all masses are one. It is at most the full expected agreement total, hence below the allowed gap. The original imbalance vanished before thinning and all rounding and thinning errors have their own allowance. All higher digits are still uniform. This single assignment therefore meets the original first-contrast constraint and every adjusted first-contrast constraint at the same time, with the unchanged right side of (7) in the mixed note.

Run `python3 -B proofs/mixed_limit.py --all-contrasts`. The previous test with $d=6/13$ is still useful when one requires the adjusted contrast itself to vanish exactly before thinning. Section 10 uses the numerical tolerance on the adjusted contrasts. Neither argument establishes a bound on the true constant from below.

## 11. A stronger obstruction with the full dependence on assignments

Fix the initial primes through 41, the natural order of the mixed comparison, $K=10001$ and at least the stages from 43 through 179999. Use all hypotheses in Section 8, including a single real control in $[1,p)$ shared across histories at each prime. Any number of digits and any inequalities valid on the joint laws are allowed. In particular one may use the inequalities of [MEMORY.md](MEMORY.md). Keep the contrast allowances of Section 10, with any of the corresponding parity adjustments.

In this setting the comparison still has a residual of at least **0.0040590878721760** when the support-dependent transfers at 5 of [FIFTH.md, Section 5](FIFTH.md) are allowed. We prove this by enlarging the available deductions once more. All allowed pair payments must use a single set of prices within their capacities. All old laws below have mass one.

### 11.1. The larger allowance

Use $K_J,R_J,B_J^3,h_J,W_J$ from Section 8.2, and write $F_J=A_J+p_J$ for the full completed price on support $J$. For each old prime $q>3$ let $T$ range over subsets of old primes above $q$, $J=T\cup\{q\}$. Define
$$
 \begin{aligned}
 \pi_q&=\prod_{\text{odd } r<q}(1-1/r),\\
 d_{q,T}&=\sum_{q<p<\min T}
 \frac{W_{J\cup\{p\}}-W_J+h_J-h_{J\cup\{p\}}}
      {p\prod_{q<r\le p}(1-1/r)} ,\\
 \mathcal B&=\sum_{q,T}
     \frac{d_{q,T}}{\pi_q}\left(F_J-\frac{F_T}{q-1}\right).
 \end{aligned}\tag{10}
$$
All products and sums here run over old primes. Each summand is nonnegative, by the column-copy comparison of Section 8.1 for $q$ in place of 3.

The term for $q=5$ allows the entire unclipped $D_T$ of the fifth-prime note. In particular $h_J-h_{J\cup\{p\}}$ is the sum of the old allowances on rows disjoint from $J$ and meeting $p$. At the base we allow every such assignment in full. On a later binary increment, the hit and miss changes of (7) in that note have the same old coefficient. Before thinning they multiply the price at $J$ less $1/4$ of the price at $T$. This difference is nonnegative at each depth. On the laws used below the expected multiplier for a binary agreement is one if the old support avoids 3, and $1-d\le1$ if it meets 3. Both $J$ and $T$ avoid 3. Therefore (10) is at least the additional deduction possible on those laws. To make this comparison, restore every omitted payment to its new capacity **before** comparing the signed changes. Those capacities were checked nonnegative. This accounts also for the reduction at the miss support.

For every $q>5$ we grant the analogous full allowance in (10) as a relaxation. The obstruction does not require a theorem awarding that deduction to an actual covering argument. It describes which further payments would still be insufficient.

### 11.2. Select the bias after seeing the controls

Keep the old labels of Section 8.1. Use parity mean $-d$ on the later labels off 3 and $z=(dP_0-a)/P_1$ on those meeting 3, with uniform higher digits. The unadjusted contrast is then zero. Write
$$
 a_0=\sum_{i:3\in S_i}q_i,\qquad
 L=P_0-\tfrac15P_1+\sum_T B_T^3 A_T .
$$
Here $T$ in the last sum ranges over odd supports off 3. The coefficient of a row meeting 3 in the old subtraction is at most $3k_{Ti}/2$, independently of clipping at the ternary hit. Consequently $0\le a\le a_0$ and $a\ge a_0-\sum_T B_T^3 A_T$. Use the original contrast weights, which are also those used before the parity adjustment with the additional edge prices. Define
$$
      Z_d=\sum_J R_JF_J+d\sum_T B_T^3p_T-\mathcal B .
$$
The computation below proves $Z_1>Q+D_2$ without using the proposed laws. As $Z_1\le\sum K_JF_J\le2(P_0+P_1)$, this again yields $P_1\ge5(Q+D_2)/18$ and $a/P_1<1/2$.

* If $L\le a_0$, take $d=1$. Then $z\le1/5$, so $1-z\ge(2/5)(1+d)$.
* If $L>a_0$, take $d=1/2$. Here $z\le2/5$ by $P_1\ge5P_0/4$, which proves the same inequality.

In both cases $z>-1/2$, giving $1+z\ge(2/5)(1-d)$. Every inheritance link thus holds. The original and adjusted contrast tests are satisfied together by Section 10. This last argument applies separately to each possible assignment of prices since the bound on their total holds for every such assignment on the same law.

### 11.3. Two uniform lower computations

On these laws the full residual including (10) is at least $Z_d-Q-D_2$. In the second case we may further lower it by $(L-a_0)/10$. This produces exactly two calculations, both unconditional in the controls.

| Expression enclosed from below | Lower bound | Residual after $Q+D_2$ |
|---|---:|---:|
| $Z_1$ | $873633817356378893/2^{60}$ | 0.0040590878721760 |
| $Z_{1/2}-(L-a_0)/10$ | $864744597704575849/2^{60}+a_0/10$ | 0.0062535158575004 |

The implementation first collects $R_JF_J$ and (10) into coefficients $r_J$ of $F_J$. It then forms the coefficients of $A_J$ and $p_J$ separately in $Z_d-\lambda L$ for $(d,\lambda)=(1,0),(1/2,1/10)$. If these are $b_J,c_J$, the starting weights at a binary miss and hit are $2b_J-c_J,c_J$. Both are checked positive. This follows the same reciprocal-potential calculation as in Section 8. The final offset $\lambda a_0$ uses the exact rational mass.

Run `python3 -B proofs/mixed_limit.py --full` to check both cases. The conclusion concerns a proof method with the stated initial block and common controls. It gives no new lower bound on the minimum-modulus constant. It leaves open the use of simultaneous real-axis constraints, interactions between later columns, integral restrictions on individual moduli and changes of control on actual histories.

### 11.4. Which improvements to the contrast are covered?

The quadratic reserve of [OCCUPANCY.md](OCCUPANCY.md) has no additional effect on the test laws, because every old mass equals one. The change of an adjusted first contrast in Section 10 costs at most the payments that defined it. In each case of Section 11.2 there is still at least 0.0040590878721760 left in the budget beyond all such payments. Thus all the original upper allowances, even if individually tightened by up to 0.004, hold on the selected laws. This includes the conclusion of a common-neighbor calculation whenever it tightens a given allowance by at most that amount. We make no assertion here about stronger restrictions that test the actual laws themselves, another initial block, or a larger mandatory change of the right side.

## 12. The obstruction on the same prime block as the main test

Now move 43 into the initial block. Keep all hypotheses of Section 11 with the later stages starting at 47. The calculation uses 16,328 primes through 179999, 316,341 odd roots and 239 groups. There are eleven earlier primes from 47 through 97 whose first isolated hits are retained. Drop just the first entry of the reference profile for Section 11. The construction works with **all** common controls in the stated domain, independently of the reference profile.

Both the payment at 7 in [SEVEN.md](SEVEN.md) and the use of omitted deep pairs in [DEEP.md](DEEP.md) stay within (10). Indeed the former uses at most the constant part of $d_{7,T}$ on each binary increment. The latter recovers part of the same scalar at 5 or 7, without exceeding the original constant part. No price on the discarded pairs is used elsewhere. Even restoring all such prices as well would be allowed by the larger test.

For this block $a_0<2(Q+D_2)/9$, as checked directly from the rational masses. In the argument of Section 11.2, the first calculation still yields $P_1\ge5(Q+D_2)/18$, so $z>-4/5$. This is enough, since $1+z>1/5\ge(2/5)(1-d)$ for the two values of $d$. The minority checks are unchanged.

| Expression | Lower bound | Residual after $Q+D_2$ |
|---|---:|---:|
| $Z_1$ | $833824923086194905/2^{60}$ | 0.0011277374821191 |
| $Z_{1/2}-(L-a_0)/10$ | $824933170127247092/2^{60}+a_0/10$ | 0.0043641055388394 |

Run `python3 -B proofs/mixed_limit.py --full --include-43`. The positive residual is a limitation of this comparison. It does not imply that any covering at 10001 exists. In Section 11.4 the corresponding guaranteed allowance for tightening on this block is $0.0011$. A common-neighbor bound that follows by summing the very same price constraints also holds on these laws. An independent extra restriction requires a new test.

## 13. Why a joint match need not force a positive scalar

Even the extra payment (5) of [JOINT.md](JOINT.md), with the two projections (6) and the inheritance constraints (7) there, need not change either obstruction in Sections 11–12. The following statement concerns the fractional law test only. In particular it imposes no ternary balance, no extra old-pair charges on shared odd primes, and no forced matching between a prescribed modulus and one specific label.

Take $\theta=1$ and full old masses. Give every old row involving 3 a ternary word of zeros, and every later label involving 3 a word beginning in 1. Use this choice also in the marked copies. Every extra agreement in (5) then vanishes. We must still check that a distribution on the two labels can meet both marginal constraints.

Let $L_0,L_1$ be the binary laws at the later vertices missing and meeting 3, respectively. They have the appropriate biases from Section 11 and independent uniform higher digits. The minority and opposite-sign tests prove $L_1\ge(2/5)L_0$ as measures at every depth. Thus $L'=(5L_1-2L_0)/3$ is a probability law. Give the marked copies at $f=0$ the binary law $L_0$ and those at $f>0$ the law $L'$. These choices do not depend on $T$, so the joint inheritance in (7) follows from the ordinary price monotonicity.

At each $e\ge1$ the binary price at $T$ has mass $p_{T,e}\ge2^{-e}A_T$ by copying the odd base. The first line of (6) follows since $b_T=3A_T/2$. On $H=T+3$ the required measure in the second line is
$$
 2^{-e}b_T(L_0/3+L'/2)
        =2^{-e}\tfrac54 A_T L_1\le p_{H,e} L_1
$$
by (8). For the ternary price in the third line give all the mass to one common word with first digit 1, using consistent prefixes. At ternary depth $f$ its required total is $2b_T3^{-f}$. The actual completed total is at least this much by copying the odd base at every binary depth and using increasing differences, exactly as in (6). At a zero price take any unused distribution.

Consequently exact word laws alone can still leave every extra price in (5) at zero. This explains the importance of coupling the ternary labels to a separate demand constraint or to one another through the earlier assignments. The stronger ordered measures of Section 7 of the joint note and the upper-set inequalities of [PROJECTION.md](PROJECTION.md) are outside the claim here.
