# A probability kernel for missing moduli in the joint comparison

The usual scalar calculation has an independent law at every new prime. The joint calculation is sharper, but it takes a maximum of two expressions. It might seem necessary to pay for the smaller miss coefficient from one expression and the smaller hit coefficient from the other. In fact **one whole probability kernel** lower-bounds the propagation of a missing price. It may depend on every previously exposed digit.

This observation applies to the usual distinct-modulus problem, for any minimum and any choice of the initial block. Here we first prove the comparison without arithmetic cutoffs. We then give a counting application at minimum 10001. Nothing requires the prices to be monotone under adding an earlier hit.

## 1. The difference of two comparisons

Use the joint recurrence of Section 3 of *Residue contrasts in distinct covering systems*. In a nested history at prime $p$, the pure load $a$ is the sum of $p^{-j}$ over the active pure columns of depth $j$. Let $V_i$ be the next comparison with all the columns through depth $i$ included. It is evaluated on a vector of future column counts. Put
$$
 B(V)=\frac1p\left(\sum_{i\ge1}\frac{p-1}{p^i}V_i-V_0\right),\qquad
 K_uV=V_0+uB(V).
$$
Thus a miss has probability $1-u/p$ and exponent $i\ge1$ has probability $u(p-1)/p^{i+1}$. Write $c=1/(1-\delta)$, $1\le c<p$, $\kappa(a)=1/(1-\min(a,\delta))$ and $g(a)=c(a-\delta)_+$. The comparison at this stage is
$$
       \Phi(a,V)=\max\{g(a)+K_{\kappa(a)}V,\ 1+c(a-1)+K_cV\}.
$$

Suppose the smaller list is a sublist of the larger, with the same rates and common future recurrence. Use $y,x$ for their pure loads, $V,W$ for their future values, and $D_i=W_i-V_i$. Write $\Delta=\Phi(x,W)-\Phi(y,V)$. Then for any $0\le u\le\kappa(x)$,
$$
 \boxed{\qquad \Delta\ \ge\ g(x)-g(y)+K_u D .\qquad}                 \tag{1}
$$

**Proof.** The larger future list has a weakly larger base vector at the miss and a weakly larger added vector at each positive depth. Monotonicity and increasing differences of the common future function give
$$
     W_i-W_0\ge V_i-V_0\quad(i\ge1).
$$
In particular $D_i\ge D_0\ge0$, so $K_vD$ is increasing in $v$. This uses the future value on two lists with the same nesting order. Replacing the two values by arbitrary upper bounds at this step would not suffice.

For $x\ge\delta$ the full comparison is $g(x)+K_cW$ and the smaller one is at most $g(y)+K_cV$ since $B(V)\ge0$. For $x<\delta$, increase $y$ to $x$ with $V$ fixed. The hinge vanishes on both. Subtracting the two maxima gives a lower bound by the smaller of the two differences with matching branches. These are $K_{\kappa(x)}D$ and $K_cD$. In both cases the bound includes $K_u D$ as claimed.

At $x<\delta$ one may even use
$$
    u\le \frac{\max\{\kappa(x)B(W),\ cB(W)-c(\delta-x)\}}{B(W)}
$$
when $B(W)>0$. Indeed the numerator as a function of $B$ is convex and vanishes at zero, so its last secant from any $B(V)\in[0,B(W)]$ has at least the displayed slope. The case of equal inputs is direct. The calculations below need only (1).

The constants cannot be raised uniformly. Equal lists with one missing pure column and identical futures test the hinge term. At $x=y<\delta$ take a constant miss and an added positive increment small enough that both maxima select the first branch. This gives equality in the propagation at $u=\kappa(x)$.

## 2. Prices can be chosen afresh at every history

Complete the actual later columns through the finite horizon by one column for each allowed modulus. Both lists use the same nested initial root $N$. At each level and history choose a nonnegative lower bound $\nu$ on $g(x)-g(y)$. Repeating (1) with the chosen rates gives
$$
       F_{\rm full}(N)-F_{\rm act}(N)
            \ \ge\ \mathbb E_{u,N}\sum_{p}\nu_p.                     \tag{2}
$$
One can even choose a rate after retaining the exact earlier exponents, independently on different paths. This follows by backwards induction with positive kernels. Omitting entire paths from the sum preserves a lower bound. In a finite set of primes, first one can truncate the powers in the lists and then pass to the limit using monotonicity of the two full values and the first-moment estimates, or work directly with the convergent geometric expectations at each step.

The monotonicity used in the proof concerned the **actual difference** $W_i-V_i$ of the two nested future functions. It is never necessary for a proposed lower estimate of this difference to increase with $i$. A price for a missing row can disappear as soon as one further prime hits. In [RESIDUAL.md](RESIDUAL.md) a different scalar comparison was used, so a separate argument was necessary there to bound increases of the net scalar continuation. No saving from that argument is added to (2).

For a small example take $p=5$, $c=2$, $x=y=0$ and $V_i=0$. Let $W_0=1$ and $W_i=2$ at every positive exponent. The true difference is $6/5$. Choosing a miss coefficient $1-2/5$ and hit coefficient $1/5$ separately gives only one. Equation (1) keeps $1-1/5$ for the miss and recovers the full $6/5$.

## 3. A local allocation permitting several repeated hits

At minimum 10001 take the eleven initial primes through 31. At a later prime $q$ write $t=\tau(N)$ and let $\ell$ count distinct positive earlier rough exponents. Use a band threshold $T$ at least
$$
        q\delta_q+\lfloor 10000/q\rfloor+\mathbf1_{q\le100}.
$$
For the first-power pure columns set $h=t2^\ell$. A candidate chooses $d\mid N$ and a $j$-subset of those earlier hits, then attaches $q$ to the first power. Use $2\le j\le18$. These products exceed 10000.

The first list takes the chosen earlier primes to the first power. For every earlier prime with exponent at least two, a second list takes that prime to exponent two and selects $j-1$ other earlier primes to exponent one. These second lists are disjoint, even at a history with several repeats. An actual modulus can be classified by its factorization alone.

Write $C_{\ell j}=\binom{\ell}j$, $S_{\ell j}=\sum_{i=0}^j C_{\ell i}$ and use zero at a negative upper index. Define
$$
 \theta(t;s,a,T)=\min(1,\max(0,(s-T/t)/a)).
$$
The pairs $(s,a)$ in the ordinary and marked lists are respectively
$$
  (S_{\ell j},C_{\ell j}),\qquad
  (2^\ell+S_{\ell-1,j-1},C_{\ell-1,j-1}).
$$
Every number here is in units of $c_q/q$. One may reduce $t$ in the argument of $\theta$ to any positive lower bound. Use all true divisors in listing the candidates.

If there are $r$ earlier repeats, the full number of divisors is at least $h(3/2)^r\ge h+rh/2$. Include every degree temporarily. Summing over the $ta$ members of each part gives the difference of two positive parts. Thus the two lists together require at most
$$
 [h-T]_+ + r\big([3h/2-T]_+-[h-T]_+\big)
                      \le [h+rh/2-T]_+ .                              \tag{3}
$$
This last inequality follows by convexity for $r\ge1$ and equality at zero. The first powers of $q$ alone, less all possible small exclusions, cover (3). Individually each charge is at most one. For a missing subset the sum is consequently bounded both by the full hinge and by the difference in loads times $c_q$. Their minimum equals the hinge difference. This proves the local hypothesis of (2).

The device extends to any number of prescribed extra powers. Partition the active divisors by which rough exponents exceed one and by their exact values there. A part specifying $b$ such exponents has size $h/2^b$. Besides the ordinary part at height $h$, one may give each further part of size $v$ an allowance $[h+v-T]_+-[h-T]_+$. Increasing differences of the hinge show that all these extra allowances fit at once. If only some parts are used, all other divisors can be ignored.

## 4. A price with a prescribed maximum per original row

Here is a way to exploit the full miss probability from (1). The following construction concerns any predictable rule $u_p$, chosen from the history before exposing $p$. It is the same rule for all occurrences at that history. Use strictly positive rates in the calculation. We allow an auxiliary flag recording earlier exponents, but it cannot depend on the future choice of a candidate.

For a candidate $m=dq\prod_{p\in A}p^{e_p}$ in the preceding lists, the forced primes are the elements of $A$ before $q$. A positive exponent at $p$ is at least $e_p$ with probability $u_p/p^{e_p}$, conditional on the past. The probability of the smooth root $N$ is $\eta/N$, where $\eta=\prod_{p\le31}(1-1/p)$. Given $d\mid N$, $N/d$ has the same law. Let $\omega_*(N)$ be the weight of a root in the payment, with $0<\omega_*\le\omega$, where $\omega$ is the positive weight from [ACTIVE_PRICES.md](ACTIVE_PRICES.md). Define
$$
           L=\frac{d}{\omega_*(N)}\,\frac{q}{c_q}
                       \prod_{p\in A}\frac{p^{e_p}}{u_p}.             \tag{4}
$$
The product uses the rates on the actual path. Given $\lambda>0$, use the price
$$
        \theta\min(1,\lambda L/U)                                   \tag{5}
$$
per selected occurrence in units $c_q/q$. Here $U$ is an upper bound on the conditional mean of $\theta$ under the following experiment.

* Choose a fresh smooth root and multiply it by $d$.
* At each forced prime $p$ require the exponent to reach $e_p$ and sample the excess digits with their conditional geometric law.
* At every unforced prime use the same rule on the history generated so far.

The integrated price of $m$, including the history weight $\omega_*$ and the terminal multiplier $c_q/q$, is at most $\lambda$. To prove this, replace the minimum in (5) by its second entry. The factors $d$ and $p^{e_p}/u_p$ convert the laws to the experiment above, exactly by conditional multiplication. The two other factors in (4) cancel the weight and the terminal rate. What remains is at most $\lambda\,\mathbb E_{\rm forced}\theta/U\le\lambda$. Applying an independent-prime activation formula to the original history-dependent probabilities could give a wrong upper bound.

It suffices to use the four cofactor laws of [COUNTING.md](COUNTING.md). If $a_p$ is positive in $d$ and $b_p$ is the fresh exponent at that prime, then the factor in $\tau(N)/\tau(d)$ is $1+b_p/(a_p+1)\le1+b_p/2$. Use this at 2 and 3, the ordinary $1+b_p$ elsewhere, and the upper bin of $\tau(d)$. The number of unforced hits is dominated by the independent count with probabilities $c_p/p$ through the end of the band. Couple a fresh uniform number at each prime, using the smaller threshold for every unforced hit. Counting the forced primes again in the independent count is harmless. Both price shapes increase in the smooth count and in the number of earlier hits at fixed degree, by decreasing the shortfall before division by the increasing binomial denominator. Remove any restrictions on history length for this upper estimate and use the smallest threshold of the band.

For example, at a prescribed prime whose conditional rate is $5/4$ when the reference upper rate is $3/2$, the multiplier for a first power in (4) is $4p/5$. It can be used even if the next unforced hit depends on the exponent sampled at this prime. Formula (4) cancels just this conditional probability.

## 5. Which adaptivity is permissible?

A bound for a missing subset at one node must apply with **one** lower-bound rule for its future. In particular, if there are several choices of the designated square, a different probability kernel cannot be used for each choice and then added in (2) without an additional argument. For instance, two lower entries might have opposite signs for their hit-minus-miss differences. Maximizing the propagated amount for each separately would exceed either common choice.

For a fixed prefix one may always use the two separate lower coefficients $1-c/p$ for a miss and $\kappa(x)/p$ for a hit, with the usual conditional law. More generally, if a single valid rate at this node dominates all proposed hit rates and its miss probability dominates every proposed miss probability, all such entries may be summed by positivity. This permits reductions from a common kernel.

A simpler way to keep the whole kernel in a calculation is to use a rate determined by the actual total number of hits and whether **any** earlier exponent is at least two. This information belongs to the history. The event that a particular square has been chosen is only used for selecting members of the local list. It does not affect the probability law. If a band of primes is advanced at once, the same distinction applies to the history at the start of that band.

For any two numbers $v\le w\le\kappa(x)$ the common lower row with miss mass $1-w/p$ and hit mass $v/p$ is also valid, by positivity. A component with a smaller miss can be used on any subcollection. Upper bounds on total individual prices must account for the actual coefficients that were used.


## 6. A computable rate at every prefix

Use the band data generated by [the driver](proofs/joint_count.py). The first eleven primes end at 31. The following 114,144 primes run from 37 through 1,499,977. All the rates $c_p=1/(1-\delta_p)$ are the same as in the earlier counting calculation. A band starting at $p_0$ ends at the first prime $p$ with $160p\ge161p_0$, except that primes through 270 form singleton bands and a band also ends at 749993 or the end of the list.

Price only $N\le10^{13}$. The program arranges the smooth roots into classes $g$ and stores a lower bound $t_g$ on their divisor counts. It also stores upper bounds $M_g(k)$ for the number of divisors at most $k$, $0\le k\le270$. Only these inequalities are needed for the grouping. The integer recurrence uses the minimum actual count, and either the maximum actual short count in the group or the trivial bound $k$.

At the start of the band record the number $\ell$ of positive earlier rough exponents and the indicator $b$ of at least one exponent larger than one. Hold these fixed for all rate decisions until the next band. Write $p_i$ for the $i$-th rough prime in increasing order. At a prime $p$ of the band take
$$
 \begin{aligned}
 h&=t_g\,2^\ell(1+b/2),\qquad k=\lfloor10000/p\rfloor,\\
 B_k&=\min\left(k,\ M_g(k)+\sum_{i=1}^{\ell}M_g(\lfloor k/p_i\rfloor)\right),\\
 x^-&=\left(\frac{h}{p-1}-\frac{B_k}p-\frac{M_g(\lfloor k/p\rfloor)}{p^2}\right)_+ .
 \end{aligned}                                                       \tag{6}
$$
The first-power exclusions use at most one earlier rough prime to its first power, since $37^3>10000$. The second-power exclusions are smooth. Using the smallest possible earlier primes increases the upper count. If $p>270$ there are no nonsmooth exclusions, so leaving out newly arrived rough hits within this band in (6) is safe. At smaller primes the band is a singleton. Either way the height can only be larger than the height in (6).

Put $A=2^{60}$ and choose $v=\lfloor A\kappa(x^-)/p\rfloor$. Use the probability $v/A$ of a positive power, hence $u_p=pv/A$. The miss probability is exactly $1-v/A$. Within the positive event retain the original conditional geometric law. For omitted smooth roots one can use a fixed smaller rule and issue no prices. All conclusions follow from (1) with the rates actually used.

### Three states for one rate rule

The computation separates the following three states.

| State | Earlier history | Selection event |
|---|---|---|
| 0 | No repetition | Ordinary |
| 1 | At least one repeated prime | Ordinary |
| 2 | At least one repeated prime | One of them has been chosen as the square |

The first two states form the ordinary count. The third state sums over the choices of a mark. It can count the same history several times for different moduli. States 1 and 2 use exactly the same rate, with $b=1$ in (6). A repeated exponent can contribute to state 1 with the prime omitted or selected to the first power. No duplication occurs within a given modulus.

## 7. A smaller upper bound in the forced experiment

The ordinary fresh-count upper bound of Section 4 is valid, but the probability of an unforced hit can be much smaller than $c_p/p$. The following bound also accounts for the size of the smooth cofactor.

Take $N=dN_0$ in the forced experiment. For $p=2,3,5$ take $a_p$ to be the exponent of $d$ clipped from above at $2,1,1$, respectively. Write $b_p$ for the exponents of $N_0$. With $d_0$ the upper bin of $\tau(d)$ use
$$
 \tau(N)\le t^+=d_0 x/m,\qquad
 m=\prod_{p=2,3,5}(1+a_p),\qquad
 x=\tau(N_0)\prod_{p=2,3,5}\frac{1+a_p+b_p}{1+b_p}.
$$
Here $x$ is an integer. This refinement gives twelve possible triples of clipped exponents. Truncate the fresh law at $N_0\le10^{13}$ when computing a lower bound on the **unused** fraction. Each fresh root in that calculation receives lower mass $\lfloor A\eta\rfloor$ divided by $N_0$, rounded down in integer units.

At degree $j$ before the terminal prime choose $H_0\ge(3/2)t^+2^j$. A value above 1,500,000 may be capped there since the following formula then always uses the maximum rate. Start an auxiliary count at zero. At state $z$ increase the count with probability
$$
     \frac1p\kappa_p\!\left(\frac{H_0\,2^z}{p-1}\right).             \tag{7}
$$
Use all primes through the end of the band. This dominates the number of unforced hits in the experiment. In fact there can have been at most $j$ forced hits, and the height used in the rate rule is at most $(3/2)t^+2^{j+z}$ while the unforced count is at most $z$. This bound concerns the chosen **rate rule**. The actual number of divisors at a history with many repeated powers can be larger. The transition in (7) is increasing in state and starting height, which proves the assertion by coupling. The auxiliary count is allowed to increase even on a forced step.

Let $\psi_\ell=1-\theta(t^+;s_\ell,a_\ell,T_-)$ with $T_-$ the smallest threshold in the band and with the shape for the given list. Set $\psi_{19}=0$. For the cumulative probabilities $F_{H_0}(s)$ of (7), the conditional expectation of the unused fraction is at least
$$
      \sum_{\ell=j}^{18}(\psi_\ell-\psi_{\ell+1})F_{H_0}(\ell-j).       \tag{8}
$$
All differences are nonnegative. For $\ell>18$ the true price is zero and replacing the unused fraction by zero in this estimate is safe. More precisely, when the auxiliary count is at most $18-j$, it dominates the true count and the indicated upper price at that count dominates the true one. When it exceeds that level the truncated right side contributes zero. This also applies to a root or path omitted entirely from the prices.

### Two prefix sums per difference

Here are details of the directed calculation in [joint_count.cpp](proofs/joint_count.cpp). In the variable $x$ above write
$$
       i=\left\lfloor\frac{mT_-}{d_0s_\ell}\right\rfloor,\qquad
       k=\left\lfloor\frac{mT_-}{d_0(s_\ell-a_\ell)}\right\rfloor .
$$
Clip to the range of the finite array. Then $\psi_\ell$ is one through $i$, zero above $k$, and in between equals
$$
       \frac{mT_-}{d_0 a_\ell x}-\frac{s_\ell-a_\ell}{a_\ell}.
$$
Prefix integrals can therefore be calculated from sums of mass and sums of mass divided by $x$. Use the same lower finite masses for both terms of a difference. Bound the first term below and the subtracted term above, using floors and ceilings of the reciprocal sums. Take a positive part to bound each prefix integral of $\psi_\ell-\psi_{\ell+1}$ from below.

At $x=i,k$ compute lower cumulative probabilities $a,b$ respectively for (7) at count $\ell-j$, with the starting heights rounded up to a grid. Omit the first one when $i=0$. The cumulative probability for $x\le k$ is at least $b$. At $x\le i$ it is at least $\max(a,b)$. Thus one can use $b$ times the lower integral through $k$, plus $(a-b)_+$ times the lower integral through $i$. In (7) multiply the hit mass by its probability rounded down. For the miss use one minus that rounded value minus one grid unit. Use these lower probabilities throughout. Subtract the sum of lower estimates in (8) from one to form $U$. It is recomputed for every required source class.


## 8. Computing the sum without listing the rough parts

The proof bounds individual moduli. Its computation collects many of them in the same histogram. The two operations to justify are the splitting of a real multiplier and grouping consecutive primes together.

### A concave function of a product

With $A=2^{60}$ the smooth history weight at $N$ in integer units is
$$
 \left\lfloor W/N\right\rfloor,\qquad
 W=\left\lfloor A\eta\min(1,\omega(N))\right\rfloor .
$$
Before rounding this corresponds to using $\omega_*=W/(A\eta)$ in (4). Lower $d/\omega_*$ to $d\lfloor A\eta\rfloor/W$. The hit factor for a selected ordinary prime is $A/v$ and for a square is $pA/v$. An unselected hit has factor one. After including $q/c_q$, the desired clipped price depends on the product $L$ of all these factors.

Use a grid $2^{j/4}$ through $2^{53}$. The function $z\mapsto\min(1,\lambda z/U)$ is increasing and concave. Replacing any one positive factor by a mixture of factors of no larger mean gives a lower price, with all other factors fixed. The weights of the mixture can be chosen before the other factors are known. In particular a linear interpolation at two adjacent grid points is valid. Upper rounded grid points are used to compute the fraction going to the larger point, which is then rounded down. Prices are evaluated using the real grid points or further lower bounds. All factors are at least one. Values accumulated beyond $2^{53}$ can be capped there for every $\lambda\ge2^{-53}$.

In the integer calculation a mass split is implemented on the total of a group of terms with the same multiplier or with a common lower multiplier. Equivalently perform the same fractional split on each term of that group. Rounding a later sum of nonnegative terms down cannot increase the result. The upper grid values in the smooth factor interpolation and the lower discount factors come from integer power comparisons in [census.py](proofs/census.py).

### Two hits within a band

Take the state and hit count at the entrance to a band. For each prime in this band $v$ depends on that entrance and the prime. Discard paths as soon as there are three positive powers in a single band. Keep a polynomial through degree two for the number of hits so far, separately in the three states in Section 6. A miss multiplies by $1-v/A$ and retains the state. A positive exponent advances the degree. At state 0 an exact first power contributes $(v/A)(1-1/p)$ to state 0 and every larger exponent together contributes $v/(Ap)$ to state 1. At states 1 and 2 an ordinary hit contributes $v/A$ to the same state. In addition, states 0 and 1 can send $v/(Ap)$ to state 2 for designating the new prime. At each prime record a terminal bill with multiplier $c_p/p$ on the polynomial **before** advancing it.

Suppose a term has $b$ positive hits inside the band and exactly $d$ newly designated squares, $d=0,1$. Choosing $a$ of its other primes to exponent one gives $\binom{b-d}a$ possibilities. Use the minimum value of $A/v$ in the band to power $a$, the minimum of $pA/v$ to power $d$, and for a terminal term also the minimum of $p/c_p$. None of these minima needs a common attaining prime. The band transition now has just one lower multiplier to split. Values for a newly designated square and a square designated previously are kept distinct until this step. For all earlier hits use the previous histogram, indexed by total hits, selected degree, logarithm index and state. This proves the forward recurrence by induction on the number of bands.

### Evaluating all smooth bins at once

Let $\lambda=2^{-(212-e)/4}$ with $e=0,\dots,4$. At a rough index $b$ and smooth index $s$ the price fraction before $\theta$ is $\min(1,2^{(b+e+s-212)/4}/U)$. For each upper bound $U$ find the first $k$ at which a lower approximation to $2^{(k-212)/4}$ reaches it. The fraction is one for $b+e\ge k-s$. Below that threshold start from the lower value at $k$ divided by $U$ and discount once by $2^{-1/4}$ per step, rounding down. One backward summation over all thresholds in a smooth class does this simultaneously. When the forced factors already give at least $2^{53}$ the fraction is identically one. This is checked using $p/c_p\ge32$.

Use $\theta$ at $t_g$ and at the largest band threshold. Multiply by the histogram masses and accumulate with lower rounding. Run the price calculation on both the original range through 749993 and the enlarged one through 1499977. For the original range also omit the marked bills at $q\le270$, to give the same class of moduli as [ONE_SQUARE.md](ONE_SQUARE.md).

## 9. Return to the original covering

The inequality on actual binary laws of [ACTIVE_PRICES.md](ACTIVE_PRICES.md) gives a lower bound $g_0$ on
$$
   U_\infty-Q+\mathbb E[\omega(N)F_{\rm act}(N)].
$$
Use its full positive weights on the completed joint value. If $J^+$ bounds $\mathbb E[\omega F_{\rm full}]$ and $V$ is the sum of the integrated prices for **all** candidates, (2) and the one-row bound give
$$
 n\ \ge\ \left\lceil 2^{k/4}
   \big(V-(J^++U_\infty-Q-g_0)\big)\right\rceil,\qquad
                         \lambda=2^{-k/4}.                            \tag{9}
$$
In fact the prices of actual candidates can sum to at most $\lambda n$. The remainder comes from missing candidates. This is a statement about rows of the original cover, before completion, projection or grouping. It uses no numerical conclusion of the earlier count. In particular the old scalar saving is absent from (9).

The outer calculation uses the upper grid of the completed joint comparison. At a fixed odd support $T$ its upper root price at binary exponent $i$ is the linear slope times $(i+1)$ times the odd divisor-count moment, less the lower discount, all in the table unit. Multiply by $\omega_{T,i}/2^{i+1}$ and sum. Beyond $i=28$ omit all discounts and sum the remaining geometric first moment with the last weight. This encloses $J^+$ with upper rounding. The outer integer ceilings in (9) are certified by comparing fourth powers on both sides.


## 10. Integer results

The [complete computation](logs/joint-count.log) gives $J^+\le0.8792847186474325$ and $J^++U_\infty-Q-g_0\le0.0706467203970575$. Each numerator below is in units $2^{-60}$. The two price columns are added **within** a row of this table. Each line is a separate test with its own $k$ and cap $2^{-k/4}$.

| Largest eligible prime | Distinct rough primes | $k$ | Ordinary numerator | Marked numerator | Required original rows |
|---:|---:|---:|---:|---:|---:|
| 749993 | 3–19 | 209 | 84909000471327034 | 5259659290401046 | **40,500,569,298,823** |
| 749993 | 4–19 | 208 | 84561669021697297 | 5125271472690344 | **32,175,067,651,067** |
| 1499977 | 3–19 | 210 | 83948500231755346 | 5218499404666429 | **42,630,122,460,507** |
| 1499977 | 4–19 | 209 | 83688989080110909 | 5094878253259407 | **34,067,737,233,960** |

All four tests require the smooth factor to be at most $10^{13}$, and allow squarefree rough parts or one nonlargest rough prime squared with all the other exponents one. The first two also impose $q>270$ on the marked list. At forty trillion original rows the first test gives an endpoint at most $0.9999065354463555$. At **forty-two trillion** rows the third gives at most $0.9999010649476712$. In either case this contradicts coverage at minimum 10001. The unrestricted target is still open in this calculation.

The [rational tests](proofs/joint_count_tests.py) include direct enumeration of the within-band choices, forced experiments and the cumulative-probability argument. [JointDifference.lean](lean/JointDifference.lean) checks local identities, including the comparison of the two maxima. Neither substitutes for review of the proof above or a replay of the large integer computation.

~~~sh
python3 -B proofs/joint_count_tests.py
python3 -B proofs/joint_count.py
lean -DwarningAsError=true lean/JointDifference.lean
~~~
