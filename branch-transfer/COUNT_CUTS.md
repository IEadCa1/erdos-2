# A split among the actual later columns has a price

At a nested old root, the comparison of Section 8 of the paper averages the full-predecessor increments inside a bundle. A row keeps the same label even when it occurs at many roots. Averaging leaves another piece of information available. If columns in a nonlinear part of the price have different low binary labels, some of their joint contribution may be impossible.

This note starts from the common-row and convex counting suggestions in the research note 《90a－从273迁移的共用余数与凸计数割》 passed on by Taiheng Zhou. We use a new coefficient for the present comparison, propagate the loss through the joint recursion, and couple distinct binary depths. The resulting tests give conditional statements about actual original moduli. They do not presume that a split is forced.

## 1. The elementary count cut

At a fixed full predecessor $u$, let $n$ insertions have identical remaining coordinate $m$. Put
$$
 f(s)=\Phi(u+s e_m)-\Phi(u).
$$
The successive differences of $f$ are nondecreasing. If the $n$ insertions split into cells of sizes $z_b$, with total $n$, their total overstatement before probability factors is at least
$$
 D=f(n)-\sum_b f(z_b)
   =\sum_{t=1}^{n-1} [f(t+1)-2f(t)+f(t-1)]
                  \left(\sum_b\min(t,z_b)-t\right).               \tag{1}
$$
Expand $f$ in its linear term and the functions $(s-t)_+$. The linear terms cancel and every summand is nonnegative. In a binary split the parenthesis is $\min(z_0,z_1,t,n-t)$. With weights $w_i\ge0$ the same formula for a single hinge $(s-t)_+$ of total weight $W>t>0$ gives $\min(z_0,z_1,t,W-t)$, now with $z_b$ the weights on each side.

A directed cut for that last term has one vertex per original row, two new vertices $l,r$ for this event, edges $i\to l$ and $r\to i$ of capacity $w_i$, and $l\to r$ of capacity $\min(t,W-t)$. Fixing the sides of the rows leaves four placements of the new vertices. Their minimum is the stated expression. Reuse the same row vertices in every event. In particular, a table keyed by the cardinality of a hit set alone is insufficient. Without side requirements, putting all vertices on the same side costs zero.

## 2. Where the enlarged comparison can pay this loss

Use the notation of [MIXED.md](MIXED.md), with old cutoff 12465, and the actual enlarged list for the minimum $k$ under examination. The finite later horizon is two billion. At every absent permitted modulus one may add a dummy column with arbitrary consistent labels. There is never more than one column of any full modulus.

Use only odd supports $H$ containing 3. In (4) of the mixed note their coefficient on a true binary increment is $K_H-\sum_{i\perp H}B_{Hi}X_i$. The ternary payment has already been taken on the real trit increments. The additional changes of the binary coefficients at 5 and 7, including the expenditure of unused deep prices, use supports missing 3. The later marks in [HIGHER.md](HIGHER.md) also use a different term of the initial comparison.

At binary depth $e$ omit the subtractions with both $d_i>3$ and $e>3$ on these $H$. No binary price needs those pairs. The removal is an increase since the increment is nonnegative. By constancy of the true increment and its ordered price on that cell we can average the remaining coefficient there. A lower bound is
$$
 C_{H,e}=\left(K_H-\sum_{\substack{i\perp H\\\min(d_i,e)\le3}}
                   k_{Ti}\,2^{\min(d_i,e)}q_i\right)_+,
             \qquad T=H-\{3\}.                                   \tag{2}
$$
Here $B_{Hi}\le k_{Ti}$ and the original coefficient was already nonnegative at every point. We used the full old allowances. In [count_cuts.py](proofs/count_cuts.py) the weighted sum is evaluated by taking the subset sums of the eligibility amounts and applying $L$ on the $H$ supports. Its effect on an eligible assignment is exactly multiplication by $k_{Ti}$. The minima of the lower coefficients after flooring to millionths are
$$
      0.736611,\qquad 0.584637,\qquad 0.376186,\qquad
      0.661699\quad(e\ge4).
$$
The last improvement comes from the unused deep-deep terms. This choice differs from retaining all old depths even when no requested price uses them.

Thus for every such $H$ and $e$ we may multiply the integral of the ordered minus true increment by this coefficient. The substitution is made on the **full enlarged function**. After it has been made we can keep the old lower prices and charge the extra ordered prices as in [REUSE.md](REUSE.md). We never attribute convexity to a difference of two cutoff tables.

## 3. Combining all depths above a chosen prefix

Fix $1\le j\le D=12$. In this note $D$ is the last tested binary depth. The comparison still has three explicit price levels. Fix $N$ with support $H$ on the old odd primes. Its probability in the geometric root law is
$$
          \pi_N=\frac1N\prod_{3\le p\le43}(1-1/p),
$$
where products over $p$ are over primes. Let $U$ be the full vector of inputs at binary depths $0,\ldots,j-1$. At depth $e\ge j$, let $X_{e,b}$ consist of all columns of depths $j,\ldots,e$ in the prescribed residue $b\bmod 2^j$, with the binary requirement subsequently suppressed. These vectors are nondecreasing in $e$. For $\Phi$ the joint later value put
$$
 \Delta_e=\Phi(U+\sum_b X_{e,b})-\Phi(U)
               -\sum_b[\Phi(U+X_{e,b})-\Phi(U)],\qquad
 \Delta_{j-1}=0.
$$
Increasing differences imply $\Delta_e\ge0$.

Write $L_e$ for the integral on the real binary axis of the ordered minus actual increment at depth $e$, before the factor $\pi_N$. A column on branch $b$ contributes at most its full-predecessor marginal with $U$ and the other earlier columns of **that branch** present. This uses increasing differences first to fill in all the missing shallower columns in $U$, then to fill the earlier columns in that branch alone. Order the columns of the new depth consistently within a branch. On integrating, each column carries the factor $2^{-e}$. Summing gives
$$
                L_e\ge2^{-e}(\Delta_e-\Delta_{e-1}).
$$
The ordered full total used by the comparison telescopes at each depth regardless of the order within a bundle. Choose nonnegative $c_e\le C_{H,e}$ with $c_{D+1}=0$ and $2c_e\ge c_{e+1}$. Summation by parts gives
$$
 \sum_{e=j}^D C_{H,e} L_e
      \ge\sum_{e=j}^D 2^{-e}(c_e-c_{e+1}/2)\Delta_e .               \tag{3}
$$
We use running minima of the floors from (2), starting at $j$. Thus a single comparison can see inserted columns of several different depths in one count cut. Different choices of $j$ give separate tests of the same expenditure. Their lower bounds must not be added together.

## 4. Passing a split through the full joint recursion

At a later prime $p$ use $\delta=1-1/c$. The joint recursion is
$$
 V=V_0+\phi(a,B),\qquad
 B=\sum_{\ell\ge1}\frac{p-1}{p^{\ell+1}}(V_\ell-V_0),\qquad
 \phi(a,B)=\max\{c(a-\delta)_++\kappa_c(a)B,\ 1+c(a+B-1)\}.
$$
The pure load $a$ is linear in the terminal counts. The other argument $B$ is increasing, since in each difference both its initial input and its increment increase. It need not have increasing differences. The function $\phi$ is convex separately and has increasing differences in its two arguments. Its slope in $B$ is in $[1,c]$. These facts follow from the two branches in Section 3 of the paper.

For two disjoint packets added to a common background denote the four evaluations by indices $\varnothing,A,B,AB$ and the alternating sum by $\mathcal D$. To distinguish the second argument from packet $B$, call it $b$. Put $b^\#=b_A+b_B-b_\varnothing$. The secant in the second argument at $a_{AB}$ between $b^\#$ and $b_{AB}$ has a slope $r\in[1,c]$ in either order. At equal endpoints take any such $r$. Then
$$
 \mathcal D V=(1-r/p)\mathcal D V_0+
    r\sum_{\ell\ge1}\frac{p-1}{p^{\ell+1}}\mathcal D V_\ell +J,
 \tag{4}
$$
where
$$
 J=\phi(a_{AB},b^\#)-\phi(a_A,b_A)-\phi(a_B,b_B)
                                     +\phi(a_\varnothing,b_\varnothing).
$$
Indeed $b_{AB}-b^\#=\mathcal D b$. Both increments in the second argument in $J$ are nonnegative. By increasing differences, $J$ only decreases if we set both those increments to zero. All the child mixed differences in (4) are nonnegative.

Let $b_\varnothing\le B^*$. Uniformly in this interval the function of $x$ given by
$$
         \phi(x,b_\varnothing)-\lambda(x-\delta)_+,
                   \qquad \lambda=c(1-cB^*)_+
$$
is convex. If $cB^*<1$, the left derivative at $\delta$ is at most $c^2 B^*$ and the right derivative is $c$. Else use $\lambda=0$. Thus $J$ dominates the mixed difference of the indicated hinge times $\lambda$. Keep the immediate bound and the miss branch with coefficient $1-c/p$ in (4). Dropping the other branches preserves a lower bound.

For several packets expand the split difference into two-packet differences by adding one packet to the preceding union at the **same background**. The pure hinge differences telescope. Along a succession of misses the earlier packets remain the prescribed ones on the columns that have not been removed. The total lower bound is the sum of the immediate pure-hinge split losses at each tested prime $p$, with factor
$$
                          \prod_{47\le r<p}(1-c_r/r).
$$
There is no claim that this product gives the law of the real conditional process. It is a lower bound on the propagated coefficient in (4).

## 5. Numerical events with their original row identifiers

Test $N\le10^6$ with $3\mid N$ and all prime factors at most 43. Set $h=\tau(N)$ and require $jh\le105$. Only primes $47\le p\le199$ are retained for immediate hinge losses. Take every earlier later prime on a miss. For each binary depth $l$ the full pure load at $p$ contributed by that depth is
$$
 A_l=\frac h{p-1}-
  \frac{\#\{d\mid N:2^lpd<k\}}p-
  \frac{\#\{d\mid N:2^lp^2d<k\}}{p^2}.
$$
All higher powers pass since $p^3\ge k$. The background is $a=\sum_{l<j}A_l$ and the added total is $W=\sum_{l=j}^e A_l$. Only $0<t=\delta_p-a<W$ can give a positive loss. We use the set
$$
        E(N,e,p;j)=\{2^l p d:\ j\le l\le e,\ d\mid N,\ 2^l p d\ge k\}.
 \tag{5}
$$
The weight of each of its $n$ distinct members in the hinge is $1/p$. The higher powers of $p$ remain in the full load. Their labels are unrestricted in the lower bound.

For the background argument $b_\varnothing$ the height before $p$ is $jh$. Apply the unrestricted scalar envelope of [CONTINUATION.md](CONTINUATION.md) at every prime after $p$ through two billion, including the correct rates on the extension. With $U$ its upper value and $\Lambda$ the linear coefficient, use
$$
      B^*=\frac{p-1}{p^2}U(2jh)+
                    \frac{\Lambda jh}{p^2}\left(3+\frac1{p-1}\right).
$$
The first hit is explicit, higher powers use their conditional mean, and the miss is dropped. The probes use the array **after** the current prime has been removed. All probe heights are exact grid knots. No truncated list of later primes is used to bound this argument.

Set
$$
   C=\pi_N\, 2^{-e}(c_e-c_{e+1}/2)\,
                \prod_{47\le r<p}(1-c_r/r)\,\lambda,\qquad
   T=\min(t,W-t).
$$
If the members of (5) are split between at least two residues modulo $2^j$, the price is at least $w=C\min(1/p,T)$. In fact if the packet weights are $s_b$, the loss divided by $C$ is bounded below by $\sum_b\min(s_b,t)-t$. If no weight reaches $t$, this is $W-t$. Otherwise it is at least $\min(t,W-\max s_b)$. The latter remaining weight is at least $1/p$ on a split.

For an example at cutoff 12431 let $N=2187$, $p=47$, $e=j=1$. In the first bundle of this depth insert just the three first-power columns $22842,68526,205578$. The full predecessor is the odd base, of pure load $a=8/46-6/47-2/47^2$. Set $f(r)=\phi(a+r/47,b)$ where $0\le b\le B^*$ and $\delta_{47}=91149/10^6$. Every nontrivial split loses $f(3)+f(0)-f(1)-f(2)$. This is affine in $b$ on the checked interval, so test both endpoints. With (2) this one root costs more than $0.000000752$ on a split. It illustrates an alternative single-bundle estimate. It is not added to the full-depth accounting.

## 6. Deductions on the original rows

Denote the available upper budget by $B$. Every consistent assignment of labels to dummy columns is allowed by the main comparison. This quantifier forces **presence** as well as agreement.

* The center $2^e pN$ is the largest member of (5), divisible by all the others. At fixed $j$ it determines its event uniquely by factorization. Process missing centers in increasing order of modulus and assign each a label different modulo $2^j$ from the label of one smaller member. Missing noncenters can be assigned arbitrarily. For $n\ge2$ every missing center now causes a split. Therefore the total $w$ of events whose center is present is at least $\sum w-B$.
* Alternatively give each missing row one independent uniform label, shared across all its events. Call an event complete if **every** member is present and they all have the same actual label modulo $2^j$. Every other event with $n\ge2$ has split probability at least $1-2^{-j}$. Fix two different actual labels if available. Otherwise compare a missing row with one other member. By expectation the total $w$ of complete events is at least $\sum w-B/(1-2^{-j})$. Independence between events is unnecessary.
* Sort positive weights to bound the required number of centers or complete events. Every complete event supplies $n-1$ distinct proper-divisibility pairs with the same low digits. Pairs from different events have distinct larger endpoints, hence no pair is counted twice. For the pair count give each pair an upper share $w/(n-1)$ rounded up. Even when pairs from an event are allowed to be chosen separately, the sum of the largest shares must attain the same required mass.
* Let $r$ count disagreeing unordered pairs in (5), and let $R_n$ be the maximum possible such count on $2^j$ labels, attained by occupancies differing by at most one. If the largest occupancy is $m$, then $r\le(n-1)(n-m)$. Thus the same hinge gives at least $r\,C\min(1/(p(n-1)),T/R_n)$. Indeed outside any one packet there are at least $n-m$ of the selected first powers. Use this **instead of** the single split price. If no event contains $l+1$ present members on one label, there are at most $n(l-1)/2$ agreeing pairs of present members. Under random completion the expected number of disagreeing pairs is at least $(1-2^{-j})n(n-l)_+/2$. Testing this weighted sum against $B$ forces a set of actual members on one label in at least one event.

All numerical lower prices are floored to units of $10^{-18}$. The comparison for a given prefix is applied to every event at once. Conclusions for different prefixes need not use the same rows. Agreement concerns the specified binary digits. It does not assert compatibility on all odd digits, and the pairs need not be vertex-disjoint.


## 7. A shared residue is detectable in the actual comparison

Use $k=12401$, $j=2$, $p=53$ and $N\le2000$. Suppose that the rows of moduli 79500 and 19080 are present with different residues modulo four, for example 0 and 2. Two of the sets in (5) are
$$
\begin{array}{c|c|l}
 N&e&E\\ \hline
 375&2&15900,\ 26500,\ 79500\\
 225&3&15900,\ 47700,\ 19080,\ 31800,\ 95400 .
\end{array}
$$
They require the same label at 15900. No positive test in the selected list contains both pinned rows. Giving every occurrence its own choice would therefore give a minimum loss of zero.

For each retained set introduce the two auxiliary vertices of Section 1. Give the middle arc its integer split price, and all incident arcs a capacity greater than the sum of all split prices. Pin the two specified vertices to opposite sides. This represents the indicator of a split, irrespective of its size. For this two-terminal question the minimum is also the minimum over four labels with these pins. A two-label solution is admissible, and merging any further labels into the pinned classes cannot increase an indicator of splitting.

On the first envelope grid there are 1206 events and 2056 distinct row vertices. The minimum for these floored prices is exactly $1819237957999/10^{18}$, strictly greater than $1.819\cdot10^{-6}$. The verifier checks a feasible integer flow of this value and a labeling attaining the same value. The value is a lower bound on the actual joint loss under the pins. It is not a universal payment independent of the two residues.

[shared_cuts.py](proofs/shared_cuts.py) merges only equal **sets of full moduli**. Its independent checks enumerate 4064 binary assignments in small pinned tests. [cut_tests.py](proofs/cut_tests.py) checks the count and pair formulas, real binary coordinates in three-stage joint recursions, the multilevel inequality and the change of probability on independent depth laws.

## 8. Conditional conclusions at 12401

[split_budget.py](proofs/split_budget.py) uses T13–T17 of the paper and the three original binary forms. The assumed minimum 12401 gives an excess under $0.000600$ after the trit and binary prices. Applying (1)–(5) with this budget to any cover in this range gives the following conservative lower bounds.

| Required common modulus | Present centers | Complete events | Distinct proper-divisibility pairs | Present members with one label in some event |
|---:|---:|---:|---:|---:|
| 2 | 33627 | 8763 | 106722 | 67 |
| 4 | 3687 | 1368 | 9503 | 41 |
| 8 | — | — | — | 25 |
| 16 | — | — | — | 15 |
| 32 | — | — | — | 5 |

All the counted moduli are at most $2^{12}\cdot199\cdot10^6$. These statements are about actual rows. In the third numerical column each larger endpoint is the center of its event. The two rows may have other common factors on which their labels differ. The last column requires one event for its own prefix and allows different events at different prefixes.

A second computation at 12428 uses the weaker comparison without the supplemental first-digit inequalities as a diagnostic for testing the strength of the cuts. The result at 12401 does not require that sharper upper-bound argument.

~~~sh
python3 -B verify_all.py splits splits-dense centers
python3 -B proofs/shared_cuts.py
python3 -B proofs/cut_tests.py
~~~


## 9. Complete each missing modulus once, using the order of divisibility

This strengthening uses the same $0.0006$ budget at $12401$ and the very same events. It changes only the assignment to missing moduli. In particular it needs no extra positivity claim about the recursion.

Fix $j$ and a terminal prime $p$ in the calculation. The eligible moduli have the form $2^j p u\ge k$ with $u$ supported on the initial block. Order them by divisibility. The selected members of an event at $N,e$ are **all** eligible divisors of its center $m=2^e p N$ in this order. The root itself must be divisible by three. We impose no such condition on the divisors in its event. If $d$ belongs to two events, all of its eligible predecessors belong to both as well.

Call a member minimal when it has no proper eligible divisor. The remaining members form the interior. For each missing minimal member choose an independent uniform label among $b=2^j$ choices. Process all other missing members in increasing order of modulus. At each one choose a label different from that of one fixed proper eligible divisor. Labels outside the selected union may be arbitrary. All choices are made on full moduli and can be lifted to higher binary digits. Different terminal primes have distinct sets of full moduli.

**Interior lemma.** In every unsplit event, all its interior members are present in the original system and have the same actual label modulo $b$.

Indeed any missing interior member would have produced a disagreement with its chosen predecessor in this very event. Only the minimal members used randomness. The lemma holds at every outcome of that randomness. For example, if an event contains four successive doublings, written $m,2m,4m,8m$, then the last three must occur with equal low digits whenever the event is unsplit. No hypothesis on the presence of $m$ is needed.

In any subfamily, all but a total weight at most $B$ must be unsplit. Apply this to subfamilies whose interiors have at least a given number of elements, or contain a sufficiently long chain ending at the center. Distinct events have distinct centers. Sorting the largest weights first gives the following counts. A length counts vertices, so a length-three doubling chain is $n,2n,4n$.

| Structure in the interior required at a center | Number of distinct such centers modulo 2 | Number modulo 4 |
|---|---:|---:|
| At least five actual rows on one label | 31606 | 2580 |
| At least ten actual rows on one label | 25101 | 322 |
| A divisibility chain of length three | 30696 | 2348 |
| A divisibility chain of length four | 19742 | 338 |
| A doubling chain of length two | 19698 | 1466 |
| A doubling chain of length three | 7194 | 80 |

Under the parity test alone at least 5694 centers end a divisibility chain of length five, and at least 1312 end a doubling chain of length four. Each assertion fixes its own test. The same modulus may occur below more than one center.

**Counting the interior.** Write $r=e-j$, $u=2^r N$ and $L=\lfloor (k-1)/(2^j p)\rfloor$. The event corresponds to the divisors of $u$ exceeding $L$. For $d>1$ write $d^-=d/p_{\min}(d)$ for its largest proper divisor and take $1^-=0$. A member $d$ is interior precisely when $d^->L$. In the lowest layer count the odd divisors with that property. In all higher layers halving maps the interior members bijectively to all eligible members one layer lower. This accounts for all members, even when some layers are empty.

For the longest chain, divide successively by the smallest available prime while the result still exceeds $L$. No sequence of $t$ strict divisibilities can retain a larger quotient than division by the $t$ smallest prime factors with multiplicities. The number of steps is therefore the number of interior vertices in a longest chain ending at $u$. The initial run of factors two counts the doublings, with the final vertex retained only when it is still interior.

## 10. Charge pairs even in incomplete events

Let an event have $n\ge2$ members and let $r$ be the number of proper members **present and agreeing with a present center**, or zero if the center is absent. The probability of an unsplit event is at most $b^{-(n-1-r)}$. Indeed if the event can be unsplit, its center is present by the interior lemma, every present label must agree, and the $n-1-r$ remaining members must be missing minima. Each must take just one specified label. No independence between events is required.

As a function of $r$ the upper bound is convex. Its endpoint chord gives
$$
 \Pr(\text{split})\ \ge\
  (1-b^{1-n})\left(1-\frac{r}{n-1}\right).                         \tag{6}
$$
Consequently with $v_E=\lfloor w_E(1-b^{1-n_E})\rfloor$ in integer price units and $B$ in the same units, we have
$$
           \sum_E\frac{v_E}{n_E-1}\,r_E\ \ge\ \sum_E v_E-B .
$$
For each event keep $n_E-1$ slots of upper price $\lceil v_E/(n_E-1)\rceil$. Each real pair pays for at most one slot since its larger endpoint specifies the event. The largest slots must cover the right side. The common-residue pair requirements improve to **704948 modulo 2** and **37372 modulo 4**. Again these are distinct pairs, not necessarily disjoint.

[core_cuts.py](proofs/core_cuts.py) checks the interior sizes, the chain statistics and the rounded shares. The two grids give [these results](logs/core-cuts.log) and [these complementary results](logs/core-cuts-alt.log). The table uses the smaller counts. [core_tests.py](proofs/core_tests.py) compares with exhaustive enumeration on 5558 event shapes and 5312 partial assignments. The entire test uses $k=12401$ and does not raise the general lower bound.

~~~sh
python3 -B verify_all.py splits splits-dense interiors
python3 -B proofs/core_tests.py
~~~
