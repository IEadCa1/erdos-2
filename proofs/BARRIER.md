# A control-independent obstruction at 10000

This note concerns the numerical comparison functional, not a lower bound on attainable minimum moduli. Use the notation of UPPER.md with $K=10001$ throughout, all allowable moduli present, and the first eleven primes as the initial block $P$. The later primes are always in increasing order. The model in [Sonny](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/blob/1114c5b51b0cd78d1145a5005fed5047445457e1/PROOF.md) uses the weighted value
$\mathcal J=\widetilde E F$ with joint operator (1) of UPPER.md. Its basic noncoverage test needs $\mathcal J<Q$.

We give a finite certificate, independent of all later prime tails, that the following holds for **every real schedule** $1\le c_p<p$ shared across histories at each prime.

* The scalar comparison up through 20000 exceeds $0.838510$.
* The joint comparison up through 30000 is at least $946693483660546706/2^{60}>0.8211257$ with the increasing initial order.
* Even over all $11!$ initial orders the joint comparison is at least $944130537616765102/2^{60}>0.8189027$.
* $Q\le936741478657440474/2^{60}<0.812494$.

Extending any of these horizons cannot decrease the bound, by positivity of the kernels. An adaptive choice on a **true** prefix, a different set of initial primes, a different order outside the initial block, or information not present in the comparison state can escape the hypotheses.

## 1. Hiding a binary exponent

Use the increasing and directionally convex continuation from UPPER.md. For an old integer $2^e n$ with $n$ odd, let $B(e)$ be the current marginal $B_p$. Then $B(e)/(e+1)$ increases with $e$. Indeed every future input divided by $e+1$ is a sum, over divisors of $n$, of prefix averages of the increasing sequence $1_{2^i d m\ge K}$. When $e$ increases by one, both the base vector and the added vector for a hit increase by at least the factor $\lambda=(e+2)/(e+1)$. Increasing differences and convexity along a nonnegative ray give
$$
 \Phi(\lambda x+\lambda y)-\Phi(\lambda x)
 \ge\Phi(x+\lambda y)-\Phi(x)
 \ge\lambda(\Phi(x+y)-\Phi(x)).
$$

For fixed odd root and fixed history of previous large primes take a group of binary exponents with weights $\pi_e\propto2^{-e}W(\operatorname{supp}(2^e n))$. By Chebyshev's sum inequality with weights $(e+1)\pi_e$,
$$
 \sum \pi_e \kappa_c(a_e)B(e)
 \ge \frac{\sum (e+1)\pi_e\kappa_c(a_e)}
          {\sum (e+1)\pi_e}\sum\pi_e B(e).
$$
For increasing initial order, $W(T+2)\ge W(T)$, so omitting $W$ from this ratio can only lower it. Take the first branch of (1) and use a common kernel rate $x$ between 1 and this lower ratio. This replacement is made in the average, before the next time step. Because it is common, the original within-group weights persist. This gives a lower comparison by backward induction. The same argument holds with any earlier prime and its ordered powers.

Keep odd initial smooth roots up to $10^9$ and binary exponents in the two ranges 0–1 and 2–16. Group the odd roots by their divisor count $u$. Use singletons through 16, then widths 4, 8, 16, 32 on the next four successive dyadic intervals up to 256, and thereafter endpoints increasing by their integer half. There are 68 groups and 58073 roots. All omitted costs are nonnegative.

Clamp the multiplier at each later prime to $1,2,3$. Their probabilities are $1-x/p,x(p-1)/p^2,x/p^2$. Keep at most 16 twos and two threes. Track the identity of a sole hit $r\le97$ until $rp>K-1$. With $Y=2^i3^j$, $m=2^e n$, $t=\tau(m)$, $k=\lfloor(K-1)/p\rfloor$, the load is
$$
 \frac{tY}{p-1}-
 \frac{D_k(m)+\sum_{r\in A}D_{\lfloor k/r\rfloor}(m)}p
 -\frac{D_{\lfloor k/p\rfloor}(m)}{p^2},
$$
where $A$ consists of the $i+j$ prior hit primes. With multiple hits replace them by the first $i+j$ primes at least 37 to get a lower bound. If only one hit is present and the identity is not retained then its cross contribution is zero. Clamp this lower load at zero.

For the common kernel rate, take lower bounds within the group. Replace $tY-D_k$ by $(Y-1)(e+1)\min u+\min(t-D_k)$ for fixed $e$, maximize the last count, and replace each cross count by its argument. Use the maximum of these lower loads up to $e$ since the true load is increasing. The immediate costs use the individual loads; only their weights are rounded down. In particular the rounding of root masses does not alter the hidden-exponent law used for the kernel.

## 2. A general certificate for shared stage controls

Let $\mu_s$ be the arriving mass in state $s$, with one start of mass 1 per group. The initial integer weights are included in the instantaneous cost $G_s(c)$. Let $P_{st}(c)$ be the possibly substochastic transition to the next layer. Choose a reference flow with $\nu_{\rm start}=1$, $\nu_t=\sum_s f_{st}$ and $0\le f_{st}\le \nu_sP^0_{st}$ for a chosen reference kernel. Discard entering paths at zero-reference states. Every positive reference edge is positive for all actual controls. Write $r_s=\mu_s/\nu_s$ and bound it in $I_s$.

Choose any potentials $d_s r_s+h_s\log r_s$ with $h_s\ge0$ and zero terminal potentials. Set
$$
 \begin{aligned}
 \lambda_{st}&=f_{st}h_t/\nu_t,\qquad A_s=h_s-\sum_t\lambda_{st},\\
 Y_s(c)&=\nu_sG_s(c)-d_s+\sum_t \nu_sP_{st}(c)d_t/\nu_t,\\
 L_s(c)&=\inf_{r\in I_s,\ r>0}\{rY_s(c)-A_s\log r\}
          +\sum_t\lambda_{st}\log(P_{st}(c)/P^0_{st}).
 \end{aligned}
$$
The total expected cost is at least
$$
 \sum_{\rm start}d_s+\sum_p\inf_c\sum_{s\text{ at }p} L_s(c).
$$

Indeed $r_t\ge\sum_s(f_{st}/\nu_t) r_sP_{st}(c)/P^0_{st}$ over positive reference edges. Apply concavity of the log, multiplied by $h_t$. The linear terms change exactly. The cost at a layer plus next potential minus current potential is at least the sum of the local prices; telescope. A single control at each prime is important. Minimizing independently at the states would permit a different class of policies.

## 3. Covering the continuum

Use the knots $c_j=M/(M-j)$ for $M=1024$ and $0\le j<M$. Round loads below one down to multiples of $1/M$ so every hinge break occurs at a knot. At and above one use an affine lower support (round down only the weighted slope). With $j_0$ the reference index, cap the hidden rate index at $\min(\lfloor0.62M\rfloor,j_0+\lfloor0.27M\rfloor)$ and round its lower load down to a knot. At each knot selected for a state, average the clipped rates over the hidden law, rounding each rate and the final average down at scale $2^{43}$. Use linear interpolation in $c$ between selected knots. It is below the true admissible rate, an average of concave minima. The reference kernel is computed directly at $j_0$.

Include every individual cost break, all hidden rate breaks, the endpoints, and the extra points in Charge::init. On each interval $Y_s$ and $P_{st}$ are affine in $c$. The infimum over $r$ of affine functions is concave, and so are the weighted log terms. Lower chords between certified endpoints therefore work on the full interval. Writing the chord in the form $a+b/(M-j)$ permits exact range addition after rounding both coefficients down. Summing over states yields a continuous piecewise affine lower function before coefficient rounding. Checking the union of the knot sets, including both endpoints of each interval, is sufficient. Equivalently, at a global knot, use the chord to its right for a state whose own segment ends there: both unrounded chords share the certified endpoint. Beyond the final knot the rate is constant and costs cannot decrease. Extending the test range beyond $c=p$ only lowers the infimum in this auxiliary model.

### Implementation and rounding

The forward table uses integers in units $1/S$, $S=2^{60}$. Write $n_s=S\nu_s$ and $F_{st}=\lfloor n_sP^0_{st}\rfloor$, $n_t=\sum_s F_{st}$. Propagate lower and upper arriving masses by edgewise minima and maxima, rounding outwards and capping the upper at 1. For integer prices $D_s=S d_s$ and $H_s=S h_s$, compute $u,v$ from the weighted reference cost and the cost at the halved reference index, respectively. Put
$$
 D_s=u-v+\sum_t\lfloor F_{st}D_t/n_t\rfloor,\qquad
 H_s=v+\sum_t\lceil F_{st}H_t/n_t\rceil .
$$
This is just one choice of potentials. The exact $S A_s$ lies in $[v,v+3]$. After replacing it by $v$, pay 126 units since $\log r_s\le\log S<42$. Round the coefficient of $r$ down, first rounding down each signed $n_sD_t/n_t$ before multiplying by positive probabilities. A further cap at $S$ on this coefficient is safe. The minimum of $ry-v\log r$ on the ratio interval is at the clipped $v/y$ for positive $y$ or at the right endpoint otherwise. For $v=0$ use the linear expression. The log-ratio weights on outgoing edges are rounded down separately, paying up to two units per edge for negative log terms. The hit weights may be combined since their ratios agree.

The integer log enclosure uses 48 fractional bits and a 16-bit mantissa table. At input $1+i/2^{16}$, take $y=i/(2^{17}+i)$ and a lower sum $2\sum_{k=0}^{23} y^{2k+1}/(2k+1)$. The omitted part is at most $2\cdot3^{-49}/(49(1-1/9))$. Each odd power computed downward at scale $2^{58}$ is within 5 units by geometric summation of rounding errors. The table entries are therefore within 2 units at scale $2^{48}$. Linear interpolation costs at most $2^{48}/(8\cdot2^{32})=8192$ units by the second derivative bound, and the leading exponent is at most 62. Adding 9000 to the lower log encloses the upper endpoint.

## 4. All permutations of the initial eleven primes

For each permutation $\pi$, the coefficient expansion in UPPER.md gives
$$
 \mathcal J_\pi= QF(1)+\sum_{j\in P}j^{-1} E[Q_{P\setminus(T+j)}v_j(n)],
 \quad v_j(n)=\sum_{a\ge1}(j-1)j^{-a}[F(nj^a)-F(n)],
$$
where $n$ uses the primes after $j$ in the permutation and $T=\operatorname{supp} n$.

Sort by moving the smallest remaining prime $i$ leftward. When changing the adjacent order $j,i$ to $i,j$, let $n$ use the suffix after both. Set $V=T+i$, $U=P\setminus V$. The cost increase is
$$
 (ij)^{-1} E[C_jv_i(n)-C_iv_j(n)],\qquad
 C_j=Q_{U-j}-Q_U,\quad C_i=Q_{U-j}-Q_{(U-j)+i}.
$$
Since $j>i$, all allowed counts at $nj^a$ dominate those at $ni^a$. Put $D_j=(C_j-C_i\frac{j-1}{i-1}(i/j)^a)_+$. Express the contribution in the full initial distribution. At $R_0=ni^a$ the increase is at most $F(ni^a)$ times
$$
 D_j/\big((j-1)\prod_{q\in L}(1-1/q)\big),
$$
where $L$ is the common prefix. This uses the reciprocal probability that $L$ and $j$ are all missed. Every such $i$ must be the numerically smallest prime in $V$. For fixed $V,a$, include every $j>i$ outside $V$; completing the list can only increase the upper bound. The prefix consists of the smaller primes and the preceding entries of this list. The largest possible sum is attained by sorting the $D_j$ in increasing order, as is seen by exchanging two adjacent entries. Subtract this sum from $W(V)$. The program uses upper bounds on each $D_j$, dropping the subtracted term for $a\ge20$. All resulting weights are positive.

For $e=0,1$ the program verifies that the adjusted weight at one is at least the adjusted weight at zero. For $2\le e\le16$ it forms the distribution proportional to $(e+1)2^{-e}$ times the adjusted weight at each support containing 2. It takes the minimum of the tail probabilities at each depth across these supports, rounded down to units of $2^{-30}$, and then differences. This lower stochastic envelope is valid for the increasing rate lower bound. The resulting certificate applies simultaneously to all initial permutations.

## 5. A limit to one class of pair corrections

Consider deductions guaranteed by a minimum over prefix labels. Suppose that, at each initial prime $i$, non-pair costs can all be made zero by leaving the first digit zero unused and setting the auxiliary demand labels accordingly. Suppose remaining costs are for pairs disjoint away from $i$ and matching to the common prefix depth $e$ there, with preassigned prices at most $A_i i^e uv$ on masses $u,v$. Assume $\sum_i A_i\le\mathcal J_\pi/Q$. The mod-four packing in UPPER.md is of this type at $i=2$ whenever its coefficient budget is funded as in (3) there.

Choose the vertex labels independently uniformly conditional on the first digit being nonzero. The probability of a common prefix of depth $e$ is $1/((i-1)i^{e-1})$. Therefore any guaranteed deduction is at most $(\mathcal J_\pi/Q)\max_i L_i$, where
$$
 L_i=\frac{i}{2(i-1)}
 \sum_{S,T\subseteq P\setminus\{i\},\ S\cap T=\varnothing}
 w_{S+i}w_{T+i}.
$$
Exact summation gives $\max_i L_i<0.0051406$. Even after this optimistic deduction, the residual gap above $Q$ exceeds 0.001227. This applies only under the stated constraints on pricing and labels. It does not limit unrestricted multicoordinate methods.

## 6. Shorter scalar proof

For the scalar version one can use a single weighted arithmetic–geometric mean. Retain $31$-smooth initial roots up to $10^{10}$. Clamp each independent kernel parameter at 8, still using the actual $c_p$ in its immediate hinge. Clamping lowers future costs by monotonicity. Retain at most 17 twos and two threes, use the first hit primes to overcount every cross exclusion, and average the load at fixed initial divisor count before applying the convex hinge. For each state use reference weight equal to the reference mass times its reference cost, rounded down. Drop weights whose high-load component is empty. Distribute each weight over histories reaching that state proportionally to their reference flows. Weighted AM–GM on the ratios of actual to reference cost contributions bounds the log of the total ratio below by the sum of weighted log transition ratios and weighted log immediate cost ratios. Back-propagating the prices gives the edge weights of this sum. The reference distortion is $1/8$ below 100, $1/4$ below 250 thereafter and $3/8$ above. The code checks whole intervals of width $1/1024$ in $\delta$, bounding low-load terms at their right endpoints and high-load terms at the left. From $7/8$ onwards retain the high-load terms alone. Binary log endpoints use fixed-point repeated squaring: rounding the normalized mantissa down at 62 bits incurs less than two units at 36 bits after 36 squarings, by summing the log errors with weights $2^{-k}$.

The numerical lower bounds are statements about these comparison functionals only. They are not lower bounds on the actual extremal constant.

## 7. A comparison outside the shared-rate hypothesis

Here is a class of controls that can be chosen on the **real fibre** and still pass through the earlier directional-convexity comparisons. It is independent of the control lower bounds above. We state it for finitely many layers, without assuming that an infinite extension would be integrable.

Mark a predetermined fraction of each row at its largest prime, between zero and one. Carry the two resulting nonnegative input coordinates separately through the earlier linear projections, without changing the actual congruences. Let $x$ be the sum of the marked contributions to the current upper load, $y$ the remaining load and $a=x+y$. These are computed from actual active projections when choosing the distortion. They need not equal the true covered fraction. Take $c=C(x)\ge1$ and $\delta(x)=1-1/C(x)$, where $C$ is continuously differentiable, piecewise twice differentiable and satisfies
$$
 0\le C'\le C^2,\qquad 0\le C''\le2CC'. \tag{15}
$$
A finite piecewise decomposition suffices. In particular, $C(x)=1/(1-d-x)$ on any interval with $d\ge0,\ d+x<1$ is allowed, as is its continuation by the tangent line at the right endpoint. Affine $C(x)=c_0+\lambda x$ with $0\le\lambda\le c_0^2$ and $c_0\ge1$ also works.

In the notation of UPPER.md §1 use $V_0$ and $B=B_p(V)$. A valid nondecreasing directionally convex output is
$$
 V_0+H(x,y,B)+(C(x)/p-1)_+V_0,\qquad
 H=\begin{cases}
 B/(1-a)&a<\delta(x),\quad a+B<1,\\
 1+C(x)(a+B-1)&\text{otherwise}.
 \end{cases} \tag{16}
$$
When $C\le p$ the last correction to $V_0$ vanishes. For a fixed active input the original two-branch argument applies with this value of $C$. Marginal upper bounds $C/p^e$ larger than 1 still give upper bounds on the contribution of nonnegative increments. The extra term ensures that all coefficients of $V_0$ are nonnegative even when $C>p$.

**Proof of directional convexity.** In the nonlinear region all first and second partials of $H$ are nonnegative. In the other region $a+B-1\ge-1/C$. Thus
$$
 H_x=C+C'(a+B-1)\ge C-C'/C,\qquad
 H_{xx}=2C'+C''(a+B-1)\ge2C'-C''/C .
$$
All other first and second partials there are nonnegative by (15). The expressions $a-\delta(x)$ and $a+B-1$ are nondecreasing. On crossing $a=\delta(x)$ with $a+B\le1$ the changes in the three derivatives are
$$
 ((C^2-C')(1/C-B),\ C^2(1/C-B),\ 0).
$$
On crossing $a+B=1$ with $a\le\delta(x)$ all three derivatives increase from $1/(1-a)$ to $C$, allowing equality. The pieces agree at every interface. Integrating the one-sided derivatives gives increasing differences in $x,y,B$.

For the other inputs hold $x,y$ fixed. Each branch is a nonnegative linear combination of the continuations plus a constant, because of the displayed correction. Their difference in the order second minus first increases with $B$, so the maximum preserves increasing differences as in UPPER.md §1. For mixed differences use monotonicity of $B$ in the later inputs and the increasing differences of $H$. The added product has increasing mixed differences as well. This proves (16) and permits backward induction with the marked inputs. An artificial nested exponent has never been used to set a control on the original probability space.

A local way to select marked loads follows directly. For $C(x)=1/(1-d-x)$, fix $a,B$ and move $\varepsilon z$ of the load from $y$ to $x$, starting at zero. Assume $1/(1-d)<p$. The right derivative at zero is
$$
 \frac{z(a+B-1)}{(1-d)^2}
           \mathbf1_{\{a>d\ \mathrm{or}\ a+B\ge1\}} .
$$
This formula refers to a single step with continuation held fixed. Earlier maxima, if present, must still be taken into account in the full recursion.

### Two-prime example

Consider an earlier fibre leaving independent old coordinates modulo 2 and 3 uniform, followed by primes 37 and 41. The projected rows at $p$ have moduli $2p$ and $3p$ with respective multiplicities $n,m$. Use $(p,n,m)=(37,13,43),(41,14,48)$. All residues are arbitrary. There are no rows using both later primes, so $B=0$ at both stages. The repeated projections have distinct original lifts $2p5^e$ and $3p5^e$, using exponents starting at 4 separately for each base and fixing the 5-coordinate compatibly. This is a local comparison example.

Set $b=n/p$, $h=m/p$. By nesting the old projections, the two contributions at that stage become independent variables $x$ equal to $b$ with probability $1/2$ and zero otherwise, and $y$ equal to $h$ with probability $1/3$ and zero otherwise. The best shared-rate cost at each prime is $\min_{1\le c<p}E(1+c(x+y-1))_+$. Its only interior break is $1/(1-b)$, since $h>1$. Comparing the endpoints and this break gives the sum
$$
             73/144+41/81=1313/1296>1 .
$$
Mark the $2p$ rows and take $C(x)=1/(1-x)$ for $0\le x\le b$. No larger $x$ occurs under any arrangement or nesting. The output in addition to $V_0$ is $y/(1-x)$. The two costs sum to
$$
 \sum_p(h/6)(1+1/(1-b))=644677/655344<1.
$$
This is a strict separation from the infimum over the fixed controls for this projection. It gives no claim that (16) will automatically beat the barrier on the unrestricted family at 10001. A proof for that family would require a justified choice of marked rows and a new global computation. See local/adaptive.py for the rational calculation and finite-grid checks.

## 8. A no-go theorem for feedback using only the total load

**Proposition.** Keep the eleven initial primes, the later order and the complete family at $K=10001$ from the obstruction. At each later prime one may independently choose any function $C_p$ as in (15) and use (16) with $x=a,\ y=0$. Then the **same** joint lower bounds hold, including the lower bound $944130537616765102/2^{60}$ for every initial permutation. Neither the scalar nor the joint all-column comparison can reach 10000 this way. More generally the argument below needs directional convexity and monotonicity of the continuations, plus the local mixture lower bound below. It does not apply to arbitrary marked loads distinguishing different rows.

This proposition is an analytic reduction to the existing certificate. The arithmetic tests of §3 need no extra optimization variables.

### A finite mixture valid in every relevant state

At a fixed prime suppress its index. Define
$$
 f(a)=(1+C(a)(a-1))_+,\qquad k(a)=\kappa_{C(a)}(a).
$$
By §7 with zero continuation, $f$ is increasing and convex on $[0,\infty)$, with $f(0)=0$, $f(1)=1$ and $f'_-(1)=C(1)$. For $0\le a<1$,
$$
                 f(a)+(1-a)k(a)=1 .
$$
For $a\ge1$, $k(a)=C(a)\ge C(1)$.

Take all loads strictly between zero and one used on the finite set of **clamped histories** of the lower calculation before rounding or replacing cross exclusions. The odd roots, binary exponents, retained prime horizon and clamped multipliers are finite, so this is a finite set. Include both endpoints and sort to get $0=t_0<\dots<t_m=1$. These nodes are fixed across all histories at this prime. Set
$$
 d_{-1}=0,\qquad d_i=\frac{f(t_{i+1})-f(t_i)}{t_{i+1}-t_i},
 \qquad \lambda_i=(1-t_i)(d_i-d_{i-1}),\quad c_i=1/(1-t_i)
 \quad(0\le i<m).
$$
The $\lambda_i$ are nonnegative. The function $\sum_i\lambda_i g_{c_i}(a)$ is the linear interpolant of $f$ on the knots, since the slope jumps coincide. Hence $\sum_i\lambda_i=1$ by evaluating at one, and $\sum_i\lambda_i c_i=d_{m-1}\le C(1)$. At every knot below one the same weights therefore interpolate $k$ using the functions $\kappa_{c_i}$ by the mass identity. At or above one the mixture gives lower bounds on both quantities by the bound on the mean $c_i$.

Only the actual knots and loads at or above one are used. The interpolant need not bound $f$ from below between knots. For every load needed at this step and every $B\ge0$ we have
$$
      V_0+H(a,0,B)+(C(a)/p-1)_+V_0
      \ \ge\ \sum_i\lambda_i\{g_{c_i}(a)+V_0+\kappa_{c_i}(a)B\}. \tag{17}
$$
The inequality uses the first branch only. There is no assertion that a maximum of two branches commutes with mixing.

### Connecting the mixture to the lower certificate

First perform the initial permutation reduction from §4 **on the adaptive continuation**. Its exchange argument only needs $F(nj^b)\ge F(ni^b)$ for $j>i$ outside the support of $n$, which follows since every completed input count is nondecreasing under the indicated replacement. With total-load feedback the continuation depends only on those aggregated counts. Drop the omitted initial roots as before.

In (17), for each component separately apply §1 to the actual adaptive next function, still directionally convex. In particular $B(e)/(e+1)$ is increasing for the hidden binary depths. This permits replacing the component rate by its common lower rate within each group. Even if an auxiliary $c_i$ exceeds $p$, the expression on the right of (17) uses only the nonnegative marginal $B$. Clip or lower the rate **before** using it as a transition. The table of §3 always gives a positive kernel. Truncate the geometric multiplier to $1,2,3$ by monotonicity and drop unretained states by nonnegativity. The immediate cost can now be lowered at the individual clamped loads just as in the original certificate. Thus the interpolation did not require comparing $f$ to its chords at the rounded loads.

Repeat at the next prime. Equivalently draw one mixture index independently at each prime, common to all groups and histories at that prime, and take the expectation of the resulting auxiliary lower calculation. Each deterministic index schedule has precisely the same lower bound by §§2–4. This covers all $c_i\ge1$, since the auxiliary rate is capped well below $p$, and beyond the final knot at $c=1024$ the rounded low costs vanish and the high costs are nondecreasing. Averaging proves the proposition. The scalar variant dominates this lower comparison whenever it uses positive kernels (or the same positivity correction).

### Selecting a genuinely different input

At fixed continuation, $H$ as a function of the rate $c$ is nonincreasing for $a+B<1$ and nondecreasing for $a+B>1$. Thus, if $C(x)\le p$ and every state below that boundary has marked load at most every state above it, a common rate in between the two groups weakly improves every state. A one-step improvement over all common rates requires a reversed pair. The two-prime example supplies such pairs. This is a practical test for whether a proposed marking carries information beyond total load; it is not a sufficient condition for an improvement in the full recursion.

The helper hinge_mixture in local/adaptive.py computes the exact weights of the finite interpolation. The supplied checks use 70 curves on 44 loads each. The proof of the continuous statement comes from the slope decomposition and the common-rate argument, not the sample grid.

## 9. Choosing the marked classes by one linear program

There is a concrete alternative to searching over markings one at a time. At a given prime, take a finite list of weighted histories with loads $a_h$, continuation data $B_h,V_{0h}$ and disjoint class contributions $z_{hi}\ge0$ with $\sum_i z_{hi}\le a_h$. The continuation and the weights are fixed in this section. Use the following polytope of policies:
$$
 c_h=q+\sum_i u_i z_{hi},\qquad 1\le q\le p,\qquad 0\le u_i\le2q-1 .
$$
Because $2q-1\le q^2$, this uses (15) with $C(x)=q+q^2x$ and marking fractions $u_i/q^2$. The polytope is a sufficient family. Optimality below means within this specified family.

For each history the output (16) is a sum of two maxima of affine functions of $c_h$:
$$
 V_{0h}\max(1,c_h/p)
 +\max\{1+c_h(a_h+B_h-1),\ B_h/(1-a_h)\},
$$
where the last constant is included only when $a_h+B_h<1$. Thus the output is the maximum of at most four lines $I_{hj}+S_{hj}c_h$. Minimize $\sum_h m_h y_h$ for masses $m_h\ge0$ subject to $y_h\ge I_{hj}+S_{hj}c_h$ for every listed line. For earlier layers with fixed policies the same epigraph construction works recursively because their continuation coefficients are nonnegative. In general this is a one-layer optimization, not a joint linear program for all unknown policies simultaneously.

For an exact dual witness take a probability mixture of the available lines at each history, and sum the resulting affine functions with weights $m_h$. Write the result as $A+qG_0+\sum_i u_iG_i$. A lower bound valid for the whole program is
$$
 A+\min_{q\in\{1,p\}}\left(qG_0+(2q-1)\sum_i\min(0,G_i)\right). \tag{18}
$$
Maximizing (18) over the mixtures gives equality by finite minimax. For a fixed $q<p$ one can also reject an unhelpful marking at the outset. At zero slopes the right derivative in class $i$ is
$$
 \sum_h m_h z_{hi}(a_h+B_h-1)
      \mathbf1_{\{a_h>1-1/q\ \mathrm{or}\ a_h+B_h\ge1\}}.
$$
When all these derivatives are nonnegative, no nonnegative marking improves that fixed base rate. At a kink all directions in the nonnegative orthant use the right derivative of the same lines.

For the example in §7, allow both $2p$ and $3p$ classes. Write $r=1/(1-b)$. The feasible solution is $q=(r+b)/(1+2b)$, $u_1=2q-1,\ u_2=0$. At the history $(x,y)=(b,0)$ mix the line $1+c_h(b-1)$ with the zero line using weight
$$
 \frac{h+b-1+(h-1)/(1+2b)}{2(1-b)}
$$
on the former. At zero load use the zero line, and when $y=h$ use the only line. The primal value and (18) agree. The exact sum is $939848363/949593456<1$. This also separates the affine family from the optimized shared-rate comparison. The nonlinear policy of §7 has a lower cost still.

**local/selector.py** provides exact evaluation, a finite dual checker, and a small-instance solver that enumerates intersections of the subdivision hyperplanes. A linear function on each cell of this bounded polytope attains its minimum at a vertex. The vertex routine is exponential in the number of classes; the general formulation above avoids that enumeration.

## 10. A full-family test for arbitrary increasing feedback at the first later prime

Here we apply a second flow argument to the actual **complete comparison family** at 10001. The order relation on histories matters. Throughout this section use the increasing initial order and the fixed published parameters at primes from 41 through 239999. A further nonnegative increasing directionally convex continuation may be used as long as the comparison is defined. Put $p=37$, $a=a_{37}(n)$, $B=B_{37}(n)$, and let $V_0(n)$ be the continuation on missing 37. At this first layer allow a different $C(n)\ge1$ for every 31-smooth integer, subject only to $C(n)\le C(m)$ whenever $n\mid m$. This is a relaxation for evaluating the complete comparison. Arbitrary such functions need not be available on a real fibre. Any rule of §7 from fixed nonnegative row markings is increasing on the complete nested histories.

**Result.** The initial weighted cost with any such first-layer feedback in the two-branch expression is at least $0.8207643281786759>Q$. Moreover, if $C(n)\ge c_*=200/187$ for all $n$, it cannot lower that expression relative to keeping $c_*$ at 37. The rate $c_*$ is the first entry of the frozen profile. These are comparison statements. Later policies are fixed in this result.

### The sign test

Set $d=13/200$, $w_n=\eta W(\operatorname{supp} n)/n$, and
$$
 g(n)=\begin{cases}
       a+B-1&a>d,\\
       (a+B-1)_+&a\le d.
       \end{cases}
$$
This is the right derivative in the rate of the two-branch expression at $c_*$. For any nonnegative function $\psi$ increasing under divisibility the accompanying certificate proves
$$
                     \sum_n w_n g(n)\psi(n)\ \ge0 . \tag{19}
$$
The negative support is finite, so the sum is well defined, possibly positive infinite. For the comparison $H_c$ of §7 at fixed $a,B$, the function of $c$ is convex, piecewise affine. Thus $H_C\ge H_{c_*}+(C-c_*)g$ for $C\ge c_*$. This proves the second assertion using (19) with $\psi=C-c_*$. Any additional positivity correction at $C>p$ is nonnegative and vanishes at $c_*$.

For arbitrary $C\ge1$, a stronger useful inequality than a trivial bound on the negative change is
$$
 H_C\ge B+a\mathbf1_{a>d}+(C-1)g(n). \tag{20}
$$
For $a>d$ use the affine branch. Otherwise use the affine branch when $a+B\ge1$ and $H_C\ge B$ when $a+B<1$. Apply (19) to $\psi=C-1$. The three lower estimates, computed before dividing by $2^{60}$, are
$$
 \begin{array}{c|r}
 \widetilde E V_0 &838954765146633959\\
 \widetilde E B &75182043792214502\\
 \widetilde E[a\mathbf1_{a>d}]&32140035232538549
 \end{array}
$$
They give the first assertion by addition. This deduction uses no entropy estimates from the earlier obstruction.

### Why an order flow is appropriate

On a finite partially ordered set with signed weights $z_n$, a sufficient certificate for $\sum_n z_n\psi(n)\ge0$ on all increasing $\psi\ge0$ consists of nonnegative transfers $f_{nm}$ from $n$ to a strictly larger $m$ such that
$$
 r_n=z_n+\sum_{m>n}f_{nm}-\sum_{k<n}f_{kn}\ge0 .
$$
Indeed the original sum is $\sum r_n\psi(n)+\sum f_{nm}(\psi(m)-\psi(n))$. On a finite set this is also necessary. Testing indicators gives nonnegative sum on every upward closed subset. Join the source to deficits, positive weights to the sink and use arcs of capacity greater than the entire deficit upwards along the order. The cut inequalities give exactly the required sums, so a flow saturating every deficit exists. On a finite history space, (19) with the exact right derivatives is equivalent to the impossibility of improving the common rate by increasing it on any upward closed set. If a set has negative sum, a sufficiently small increase on that set improves the local cost in this relaxed model.

### Lower bounds on the two continuations

For $V_0$ use the first branch, and for $B$ use
$$
 B\ge\frac{V_{41}(37n)-V_{41}(n)}{37}.
$$
The two histories subsequently differ by the extra factor 37. At a later prime $q$, write $X$ for a lower bound on the load of the smaller history and $Y$ for a lower bound on its increase. The respective immediate rewards for the miss comparison and the increment comparison may be taken as
$$
 c_q(X-\delta_q)_+,\qquad c_q\big(Y-(\delta_q-X)_+\big)_+ . \tag{21}
$$
For the difference, take the branch attaining the maximum at the smaller input and use that branch at the larger input, exactly as in UPPER.md §4. The next transition at the smaller history has rate at least $\kappa_{c_q}(X)$, and any increase in the kernel parameter in the larger history is helpful. Both rewards can be accumulated separately under a common thinned history. Couple to the true histories using uniform variables, retain a subset of hits and reduce every depth above two to two. Dropping other paths is safe. This argument applies to each reward separately and requires no equality of maximizing branches for different histories.

Through $q\le500$ let $i,j$ count retained depths one and two. Use $h=\tau(n)2^i3^j$, $k=\lfloor10000/q\rfloor$ and
$$
 \begin{aligned}
 X&=\left(\frac{h}{q-1}
 -\frac{\min(k,D_k(n)+(i+j)D_{\lfloor k/41\rfloor}(n))}{q}
 -\frac{D_{\lfloor k/q\rfloor}(n)}{q^2}\right)_+,\\
 Y&=\frac{h}{q-1}-\frac{D_{\lfloor k/37\rfloor}(n)}q.
 \end{aligned}
$$
This follows by counting the small exclusions. In the added part the extra factor 37 is already required, so no further large prime can occur in an exclusion. For $n>10^8$ replace each $D_b(n)$ by $\min(b,\tau(n))$ in the subtractions. Keep $i\le11,j\le2$. Beyond 500 only the count $h$ is needed. Round $h$ down to at most 6000 at each step and use
$$
 X=h/(q-1)-\min(k,h)/q,\qquad Y=h/(q-1).
$$
These are valid lower bounds even after clamping, since the expression for $X$ is increasing in $h$. The transitions for multiplying $h$ by 1,2,3 have probabilities $1-\rho/q,\rho(q-1)/q^2,\rho/q^2$. Here $\rho$ is $\kappa_{c_q}(X)$ rounded by reducing $\min(X,\delta_q)$ to a multiple of $1/(q^2(q-1))$ through 500 and $1/(q(q-1))$ thereafter. Use zero terminal estimates after 239999. The late part uses backward expectations on the count grid, the early part uses forward lower probabilities with both rewards. Arithmetic is downward at scale $2^{42}$ with any subtracted threshold rounded upwards. Divide the difference reward by 37.

### All roots, including unbounded powers

For $n\le10^{12}$ take every 31-smooth integer and lower each signed coefficient $w_n g(n)$ using the lower estimate for $B$. Multiply a negative estimate by an **upper** bound for the initial mass and a nonnegative estimate by a lower bound. Round down at $2^{60}$. All coefficients with $\tau(n)>96$ in this list are checked nonnegative. Process those terms in decreasing numerical order, distributing their weights downwards equally, rounded down, to immediate divisors of divisor count greater than 40, discarding any remainder. Moving positive weight down preserves a lower bound on every increasing nonnegative test. The threshold 40 only specifies a distribution of the available weight.

For $n>10^{12}$ with $\tau(n)>96$ one has $D_{270}(n)\le\tau(n)/2$ by pairing complementary divisors. Hence $a\ge\tau(n)/74>1$ and the omitted signs are positive. Include **every** other $n>10^{12}$ by enumerating exponent tuples with $\prod(e_i+1)\le96$, with no cutoff on $n$. Use the same signed lower rule and round down at $2^{256}$. Earlier values are rescaled exactly. This leaves 151812 vertices. The positive estimates in (20) use only $n\le10^{12}$, independently of the sign transport.

Run **python replay.py pressure**. The network has 705161 arcs. A feasible transfer with 187387 positive internal edges covers the entire negative weight. The checker re-evaluates the divisibility and balance inequalities for every such transfer without using optimality of the flow routine. The sum of the remaining balances exceeds $0.0012476$. The statements for 37 concern a complete model with the given continuation. They impose no restriction on later redesigns using different continuation data or a different comparison.

## 11. A simultaneous budget for changing whole prime layers

**Scope.** Fix $K=10001$, the increasing initial order, all allowable columns, the uncorrected weighted comparison and the published schedule as a reference. Let $S$ be a set of exceptional primes. On these layers, allow the rate to depend arbitrarily on the entire past, including in ways that need not define a valid rearrangement on real fibres. Use $1\le c\le p$, or the positivity correction in (16) above $p$. Keep the two-branch formula, its loads, and the reference rates at all other primes.

**Result.** Even if $S$ contains all primes above 30000 and any two primes from 37 through 30000, the resulting comparison exceeds $0.81352>Q$. The conclusion also holds when all rates above 5000 alone are free. This result allows dependence on the full history at the designated layers. It has a different scope from §8, which allows every layer to change within a total-load-only class. Modifying the comparison itself or adding deductions is outside this assertion.

### A lower process independent of the exceptional rates

At an ordinary layer use the first branch with $g=g_c(a)$ and $\rho=\kappa_c(a)$. At an exceptional layer use only
$$
                g^*(a)=a\mathbf1_{a\ge1},\qquad \rho^*=1.
$$
Indeed $g_c(a)\ge g^*(a)$ for every $c\ge1$. Backward induction with these replacements gives increasing lower values under divisibility of the history. At an original layer first replace the future by its lower values using nonnegative coefficients, then reduce the kernel rate on the increasing lower continuation. Thus this argument does not require the unknown exceptional choices themselves to be monotone. Drop the nonnegative terminal after 239999. Couple to clamped exponents and reduce the loads by the same counting argument as in §10. No hidden-exponent averaging with adaptive future labels is used in this calculation.

For an initial smooth $n\le10^{12}$ with $t=\tau(n)$, until prime 499 use $i\le11$ and $j\le2$ counts of earlier rough exponents reduced to one or two. Histories exceeding the limits leave the process with zero future charge. Write $h=t2^i3^j$ and $k=\lfloor10000/p\rfloor$. Use
$$
 X=\left(\frac{h}{p-1}
    -\frac{\min(k,D_k(n)+(i+j)D_{\lfloor k/37\rfloor}(n))}{p}
    -\frac{D_{\lfloor k/p\rfloor}(n)}{p^2}\right)_+ .
$$
For $n>10^8$ place the exponents in decreasing order on the smallest primes when calculating the $D$ terms. This gives upper bounds on all the subtracted counts. Beyond 500 only $h$ is needed, with $X=h/(p-1)-\min(k,h)/p$.

Normalize all remaining costs by $h$. In the late part $X/h$ is nondecreasing and so are both $g_c(X)/h$ and $g^*(X)/h$. If the normalized next value is increasing, the same is true now. The possible next normalized values enter as $U'(h),2U'(2h),3U'(3h)$ with probabilities $1-\rho/p,\rho(p-1)/p^2,\rho/p^2$ respectively, and the probability shifted to the larger terms is increasing in $h$. Thus rounding a count **down** to a grid point in a normalized continuation gives a lower bound. The grid is exact through 512, then doubles its step at each power of two and ends at $2^{17}$. The factors 2 and 3 are retained even when their new counts are rounded or capped. The first value on this grid is used after the early prefix by rounding $h$ down in the same manner. Restoring actual prices multiplies the initial weights by $t$.

### Charging a change once using two passes

In this finite lower process let $U$ and $\mu$ be reference backward normalized prices and reference forward masses (including the factors 2 and 3). Use $s$ to index states at each prime. Denote the normalized next prices for a miss and for the two positive multipliers by $U'_1,U'_2,U'_3$, using zero at a dropped state. Define the nonnegative local bound
$$
 b_p(s)=\frac{g_c(X)-g^*(X)}h+
      \frac{\rho-1}{p^2}\big(2(p-1)U'_2+3U'_3-pU'_1\big)_+,\qquad
 \ell_p=\sum_s\mu_p(s)b_p(s).
$$
The change in the current step **with the reference continuation held fixed** is bounded by $b_p(s)$. Let $r_p=(p-1)/(p-c_p)$. At an exceptional layer the ratio of the new miss coefficient to the reference miss coefficient is $(p-1)/(p-\rho)\le r_p$, and both hit coefficients can only decrease. Thus, before prime $p$, the changed forward mass at each state is at most the reference mass times $\prod_{q\in S,q<p}r_q$.

Write $J_0^-$ for the reference value of the lower process. Telescope by changing layers from left to right. Each term uses the changed earlier mass and the unchanged future value, precisely the two quantities just bounded. It follows that the original comparison satisfies
$$
                \mathcal J(S)\ \ge\ J_0^-
               -\sum_{p\in S}\ell_p\prod_{\substack{q\in S\\q<p}}r_q. \tag{22}
$$
Only primes through 239999 enter the budget. In particular the right side is an inequality for **all sets** rather than a new run of the comparison for each choice. The same proof works for other lower processes with nonnegative transitions whenever one has a bound on the local difference and a componentwise arrival ratio.

### Certificate

Run **python replay.py stages**. Internally stages.cpp rounds normalized rewards, continuation prices and weighted differences outwards at scale $2^{43}$. Multipliers, rates and loads are formed from the exact rational data. Compute the upper difference using upper hits and lower miss. Initial masses have scale $2^{60}$ and forward masses use $2^{55}$ with upward rounding after each edge. The program compares the backward lower sum with an upper forward accumulation of the same reference rewards. It uses 2309712 smooth roots, 122935 early profiles and 2560 late grid points. A single backward pass followed by the corresponding forward computation gives all 21210 upper charges.

Let $T$ denote the budget sum in (22) from primes above 30000 only. With nonnegative upper charges evaluate a suffix backwards by $z\gets\ell_p+r_p z$, rounding up at $2^{80}$. The resulting bounds are
$$
 J_0^-\ge7552967712610/2^{43}>0.85867,\quad
 \max\ell_p<0.01964,\quad \max r_p<1.0026,\quad T<0.00578 .
$$
Allowing two arbitrary earlier changes therefore leaves at least
$$
          0.85867-0.01964(1+1.0026)-1.0026^2\,0.00578
          =0.8135288409272>Q .
$$
The function worst in stages.py also provides a separate suffix check. If $b$ changes are still allowed, compare skipping the current layer with the value $\ell_p+r_p z_{b-1}$ for changing it, where $z_{b-1}$ is the suffix with one fewer slot. Use the larger of the two values. The function allowance uses any specified set of primes. Both functions return **upper** budgets.

This calculation is about the fixed all-column test. In particular it neither gives a lower bound on $C_{90}$ nor implies that changing three stages would be sufficient.
