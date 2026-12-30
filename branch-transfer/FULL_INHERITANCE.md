# Keeping every certified parent fraction on a later color law

The general trimming theorem in [INHERITANCE.md](INHERITANCE.md) is sharp given only the separate capacities and the proposed links. In this problem there is more information. The finite recursion for extending the comparison from 1,500,000 to two billion gives a cost bound **at each initial divisor count**. Combining this observation with the true support probabilities allows one to skip the individual trimming step at every selected later vertex.

## 1. A third power estimate before averaging

Let the initial primes be those up through 43 and let $h=\prod_{p\le43}(1+\nu_p)$ be the number of divisors of the initial geometric root. Choose the continuation rates and the low-branch test from Sections 5–6 of [CONTINUATION.md](CONTINUATION.md). Let $\Delta$ be the increase in the fully nested value at this root caused just by extending the horizon. Use the same cutoff at both horizons.

The scalar estimate for that increase starts from the end of the long comparison. It processes blocks of later primes and then averages over the initial ones. Inspect it **before the first initial prime is processed**. At that point every active count is bounded by $h$. The proof of the scalar kernels for the increase gives
$$
                  0\le\Delta\le X(h).
$$
The integer grid gives a slope $l$ and values $x_j$ in units $2^{-54}$ at strictly increasing knots $h_j$. With $h_0=0$, use $x_j$ on $h_{j-1}<h\le h_j$, and $lh$ above the final knot, in the same units. The grid proof of the increasing scalar majorant uses upward rounding of the arguments and works for each such starting height. The following tests suffice for $X(h)\le\gamma h^3$ on every positive integer:
$$
   10^9 x_j\le5\cdot 2^{54}(h_{j-1}+1)^3,\qquad
   10^9 l\le5\cdot 2^{54}(h_{\rm last}+1)^2,\qquad
   \gamma=5\cdot 10^{-9}.                                            \tag{1}
$$
The separate remainder beyond two billion is unchanged. The increase of the weighted integral in the main argument still uses the tighter aggregate calculation. The cubic test only determines how much capacity is sufficient at a single vertex.

## 2. Apply the bound before combining the initial supports

A geometric exponent has $\Pr(\nu_p=e)=(p-1)/p^{e+1}$. The two factors for its miss and hit in a third power estimate are
$$
 c_{p,0}=\frac{p-1}{p},\qquad
 c_{p,1}=\frac{p(p^2+4p+1)}{(p-1)^3}-c_{p,0}.
$$
Indeed $\sum_{e\ge0}(e+1)^3 z^e=(1+4z+z^2)/(1-z)^4$. The weights here already include the probability of each event.

Fix a mask $T$ above 3, write $H=T+3$, and set $n=0$ for binary exponent zero and $n=1$ for a positive binary exponent. The integrated increase on $H$ in this binary group is bounded by
$$
       \Gamma_{T,n}=\gamma\,c_{2,n}\,c_{3,1}
               \prod_{5\le p\le43} c_{p,\mathbf1_{p\in T}},             \tag{2}
$$
where the product runs over primes. This follows from (1) by independence of the initial exponents. It uses the full hit contribution whether the new vertex reads one trit or more.

For this binary group let the ordered integrals on the ordinary horizon be $V_T,V_H,V_1$, where $V_1$ is the first-trit cutoff at $H$. Use the corresponding integrals on the longer horizon and put $\Delta_T,\Delta_H,\Delta_1$ for their increases. The two ordered increment amounts on the ordinary horizon, before multiplying by the support coefficient $k_T$, are
$$
                  V_1-V_T/2,\qquad V_H-V_1 .
$$
Each increases by a nonnegative amount, by the common insertion comparison of Section 5 of [LAYERED_TRIT.md](LAYERED_TRIT.md). Their increases sum to $\Delta_H-\Delta_T/2\le\Gamma_{T,n}$. Consequently, for **each** of these vertices, with $d_i$ its directed nominal upper bound including $k_T$, an adequate upper capacity on the longer horizon is
$$
                            c_i\ge d_i+k_T\Gamma_{T,n}.              \tag{3}
$$
The two checks using the same $\Gamma_{T,n}$ cannot reduce any capacity. One should not apply the cubic bound directly to a single signed difference of two functions.

## 3. A common last scaling

Write $u_{i,a}$ for the actual later masses in colors $a$, measured at the enlarged horizon in the binary-first order. The full-predecessor upper bound in each of the two trit batches and (3) give $\sum_a u_{i,a}\le c_i$ for every selected later vertex. Keep all these masses provisionally. Discard an unselected vertex, and trim each old vertex as before. The old proof of the demand conditions can still be used. First trim a copy of the later masses to the nominal upper bounds. This is the copy for the calculation of the losses in the demand test. Its total overhang at a support is bounded by the **sum** of the batch increases, so the original horizon budget and base cancellation apply. Then trim to the selected capacities. Every color retained in this auxiliary calculation is dominated pointwise by the provisionally retained mass. Hence its bounds on the three totals and their sum apply as lower bounds to the provisional amounts too.

As in [DEMAND.md](DEMAND.md), numbers $s_a\ge0$ of sum $\eta$ can now be chosen to leave $L_0+s_a$ in each color. Keep the old amounts as they are. Scale **all** of the provisionally retained later masses in each color by a single factor to reach the chosen total. The old total alone is less than $L_0$ in each color, so such factors lie in $[0,1]$.

Every raw link was a pointwise inequality in each color between two later vertices. All survive the same scaling. Thus each fraction $r_{ij}$ can be taken up to the individual bound
$$
          0\le r_{ij}\le1,\qquad
          r_{ij}(p-1)c_i k_S\le c_j k_T ,
$$
for a support edge $S\to T=S+p$ from $j$ to $i$. For the vertical link at one support take $p=2$, $S=T$, using dominance of the positive binary group over the zero group. No sum of the three largest fractions is required. There is still only one vacancy per vertex. The norm and residual inequalities, the weighted imbalance bound, and the payments for actual increments under reversal of order remain valid. In particular the new links are not payments from independent copies of the same measure.

This is a general way to avoid the simultaneous trimming restriction when a small upper bound on the enlargement can be attached to each selected vertex. In the absence of such a bound, (3) must be replaced by some other valid upper-capacity proof before omitting that restriction.


## 4. A robust version that allows small excesses

One can even change the threshold without replacing a proposed list of links. For selected later vertex $i$, normalize by its positive capacity $c_i$ as before. Use
$$
 \epsilon_i=\min\bigl(1,\ (d_i+k_T\Gamma_{T,n}-c_i)_+/c_i\bigr).
$$
If a mass exceeds its capacity, trim it down to the capacity before the final common scaling. The original demand argument still pays the sum of $(d_i-c_i)_+$ with the same horizon estimate. To see this, if $c_i<d_i$ extend any trim to $c_i$ to one at $d_i$ for the demand calculation. If $c_i\ge d_i$, trim the retained measure further to $d_i$ for that calculation. This comparison is between two hypothetical reductions for the same vertex. Only the first specified trim to $c_i$ is used in forming the actual laws.

For a link into $i$ of fraction $r$, write $p$ for the child law minus $r$ times its parent law in the final scaling. The raw difference was nonnegative. Trimming the parent improves the difference, and the common scaling cannot enlarge the negative part. Thus the positive and negative masses $P,N$ of $p$ obey $P\le1$, $N\le\epsilon_i$. The bound by one on $N$ also follows from $r\le1$ and the final parent mass. Put $b=P-N=1-r-t_i+rt_j$ and $u=1-r+rt_j$. With the three unit triangle vectors $e_a$,
$$
 \left\|\sum_a p_a e_a\right\|^2
    \le P^2+PN+N^2=b^2+3PN\le b^2+3\epsilon_i .
$$
Here positive and negative parts have disjoint supports. Moreover
$$
 b^2=u^2-u t_i-bt_i\le (1-r)^2+(2r-r^2)t_j-(1-r)t_i+\epsilon_i.
$$
So the norm inequality in (7) of the inheritance note needs an added constant $4\epsilon_i$. For the residual pair fill the other law's vacancy uniformly. Three times the overlap with the signed $p$ is at least $-3\epsilon_i$, so the added constant is $3\epsilon_i$.

Sum these two corrections with the actual nonnegative multipliers, charging the **child** in each case. Every other matrix coefficient and every vacancy slope stays unchanged. When (3) holds everywhere, both fees vanish. The local error estimate works for any graph of raw color-wise dominance inequalities, including a graph with cycles. It uses no topological order in the trimming step.
