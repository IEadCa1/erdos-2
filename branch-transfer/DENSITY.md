# A necessary reciprocal sum at minimum modulus 10001

For a distinct covering system with moduli $\mathcal A$ write $R(\mathcal A)=\sum_{m\in\mathcal A}1/m$. Let $\mathcal B$ consist of moduli whose largest prime is between 37 and 30000 and occurs to the first power. Assume all moduli are at least $K=10001$. We obtain the two necessary conditions
$$
              R(\mathcal A\cap\mathcal B)>259/100,\qquad
              R(\mathcal A)>581/200.                                  \tag{1}
$$
These conditions concern the original moduli. In particular every cover of reciprocal sum at most $2.905$ has a modulus at most $10000$. No upper bound on the reciprocal sum of an arbitrary cover is assumed.

This extends the earlier [cofactor argument of Zhou](https://github.com/IEadCa1/erdos-2/blob/52f907582de7ee0c6eed0a1bc4497803ee452b6e/proofs/FLOW.md), which gave $2.15$ on the restricted sum. The new parts are the random marking of earlier prime hits, an increasing residual load after removing the offers, the joint recursion for that load and the accounting of missing old rows. The two tests in (1) use the same initial allowance separately.

## 1. Before pricing any column

Use the setup of [COUNTING.md, Section 1](COUNTING.md). Here the initial primes run through 31. Use the archive's original schedule, without the modifications of the large-count certificate. All later comparisons stop at $1\,500\,000$ with the ordinary tail bound $U_\infty$. As usual, $N$ is the geometric root on the initial block. The weights $\omega(\operatorname{supp} N)$ are the positive two-coordinate weights of the counting proof. They are at most one.

Before replacing the actual list by a scalar majorant, the initial comparison gives
$$
        Q+0.865\sum_{\text{old even }i}\ell_i
        \le U_\infty+\mathbb E\,[\omega\,\Phi^{\rm act}].           \tag{2}
$$
Indeed each old deficit coefficient is at least $1-\max_i g_i-U_\infty/Q$ and the code checks this is at least $0.865$, using the complete scalar upper table. For this application the price subtraction $g_i$ is on the actual odd-only input, which can only be smaller. All old-later overlap charges can be dropped. The same scalar table bounds the cost $J_s$ after completion, including the tail, as in Section 11 of the paper.

Let $q$ be a later prime. On each earlier history $H=N\prod_{31<r<q} r^{T_r}$ put $X_q$ equal to the sum of $q^{-e}$ over $m=aq^e\ge K$, $a\mid H$, $e\ge1$. Use $Y_q$ for the sum over actual moduli. Write $c_q=(1-\delta_q)^{-1}$. Under the scalar law $\Pr(T_r\ge k)=c_r/r^k$ at $k\ge1$. The exponents are independent. In particular
$$
         J_s=U_\infty+\sum_q c_q\mathbb E[\omega(X_q-\delta_q)_+]
$$
when using the stated tail upper bound. The code uses an upper endpoint for this quantity.

## 2. Mark every earlier prime once

Set $z=33/500$, $l=16/15$, $h=11/6$. The earlier rates $c_r$ in the finite comparison satisfy $l\le c_r\le h$. Write $c_r=t_r l+(1-t_r)h$ and mark a positive exponent at $r$ low or high with respective probabilities $t_r l/c_r$ and $(1-t_r)h/c_r$. One can draw all the marks independently in advance, also for primes with zero exponent. Use the same mark for every column involving that prime. The probabilities of the three events in the scalar history are
$$
  1-c_r/r,\qquad t_r l/r,\qquad (1-t_r)h/r .
$$
Thus a specified power $r^k$ together with a low mark costs $t_r l/r^k$. The corresponding high probability is $(1-t_r)h/r^k$. This permits two classes without replacing each actual rate by the largest in a class.

Write $m=d\prod_{r\in A}r^{b_r}\,q^e$ with $d$ smooth on the initial primes, $31<r<q$ and $b_r,e\ge1$. At a history where it is active let $i,j$ count the low and high marks in $A$, and let $L$ be the number of distinct earlier rough hits. The offer for this modulus, before the factor $c_q$, is
$$
       q^{-e} f_{q,i,j}\!\left(\tau(N/d)2^{L-i-j}\right).            \tag{3}
$$
Here $\tau$ counts positive divisors. Use all candidates in the total test. In the restricted test use only candidates of $\mathcal B$. Any absent offer is identically zero. We use no selected set with $i+j>11$. There is **no** bound on $L$ in the pointwise construction.

Each $f$ is zero below a threshold rank, fractional at that rank, and one above it, or identically zero. The thresholds satisfy two properties.
* At a fixed rank, adding any selected mark or changing a selected mark from low to high can only decrease $f$.
* If $N'$ is an independent smooth root and $Z_q$ a fresh count of all rough hits up to the end of the band of $q$, then
$$
       c_q l^i h^j\ \mathbb E f_{q,i,j}(\tau(N')2^{Z_q})\le z .      \tag{4}
$$

Conditional on activation, $N/d$ has the geometric smooth law. The hits outside $A$ can be coupled below the fresh count. This works with repeated powers in $A$ because the rank ignores all their additional digits. For each fixed assignment of marks on $A$, multiply (4) by the product of $t_r$ or $1-t_r$ on those primes and divide by $m$. Summing over assignments and using $\omega\le1$ shows that the expected price of an actual modulus, including the factor $c_q$, is at most $z/m$.

## 3. The remaining load is increasing

Let $F_q$ be the sum of all offers (3) and $F_q^{\rm act}$ their sum on actual columns. Define $x_q=X_q-F_q$. Always
$$
             0\le x_q,\qquad Y_q\le x_q+F_q^{\rm act}.
$$
The actual offers are nondecreasing on enlarging the earlier history by divisibility. The same holds for $x_q$ on adding or raising a **rough** prime, which is less immediate. Fix the marks. On adding a previously absent prime $p$, group each old candidate $m$ with $mp,mp^2,\ldots$ at the same terminal $q$. If $m$ was eligible its offer fraction changes from $f(u)$ to $f(2u)$, since $p$ is unselected there. Every copy using $p$ has offer fraction $f'(u)\le f(u)$. The net change contributed by the original and the first copy, in units of $q^{-e}$, is
$$
               1-f'(u)+f(u)-f(2u)\ge 1-f(2u)\ge0 .                \tag{5}
$$
If $m<K$ only the new eligible copies need be counted. Increasing an already positive exponent also introduces only new nonnegative terms. The argument applies to either test in (1) since the terminal exponent is unchanged. Monotonicity in the smooth root is not needed after the initial comparison.

## 4. A joint comparison with the offers removed

At the fixed smooth root and marks, define a joint recursion $\Psi$ as in (3) of the paper, using $x_q$ as its local load. It is nondecreasing on adding earlier rough powers, by (5) and the positive kernels. Write $C$ for the scalar recursion with local cost $c_q F_q^{\rm act}$, kernel $K_{c_q}$ and zero terminal value. This recursion is also nondecreasing. Then
$$
                           \Phi^{\rm act}\le\Psi+C.                 \tag{6}
$$
For a proof, at a fixed continuation $V$ write $b=B_q(V)\ge0$. The joint value as a function of the local load $a$ is nondecreasing with slope at most $c_q$. Below $\delta_q$, the branch $b/(1-a)$ is selected only for $b\le1-a$, so its slope is at most $1/(1-a)\le c_q$. On the other branch the slope is $c_q$. Above $\delta_q$ the affine formula continues. The branches meet continuously. Thus changing $Y_q$ to $x_q$ costs at most $c_q F_q^{\rm act}$. This argument uses the true continuation at that step.

Replace the continuation by the induction bound in both branches. Both kernels are positive. Since $C$ is increasing, either kernel applied to the continuation charge is at most $K_{c_q}C$. Taking the maximum proves (6). This part does not assert increasing differences for $\Psi$ in all initial inputs. It is used only after the initial comparison.

The scalar majorant of $\Psi$ costs $c_q(x_q-\delta_q)_+$ locally. Its saving against the original scalar comparison, in units $c_q/q$, is exactly
$$
               \min\{q F_q,\ q(X_q-\delta_q)_+\}.                 \tag{7}
$$
Let $V$ be any lower bound for the integrated saving (7), including $\omega c_q/q$. A further reduction $G$ from the joint comparison is given in Sections 6 and 6a. Combining (2), (4), (6) gives
$$
 z\sum_{m\in\mathcal A\ {\rm priced}}\frac1m
     \ge V+G-(J_s-Q)+0.865\sum_i\ell_i.                        \tag{8}
$$
For the restricted test we drop the last term. We will use it separately for the total.


## 5. Computing the integrated saving

Partition the primes through $1\,500\,000$ into consecutive bands $[p_0,p_1]$ ending at or before $1.001p_0$. Split at 30000. At a terminal prime $q$ in the band set $k=\lfloor10000/p_0\rfloor$ and use the largest threshold $\delta_+$ in it. Use histories having $u$ low and $v$ high earlier hits, $L=u+v\le11$, and $N\le10^{12}$. First clamp every positive earlier rough exponent to one. In this paragraph multiply the load and the offers by $q$.

Let $t=\tau(N)$ and $D_b$ count the divisors of $N$ up to $b$. A lower bound on the clamped slack is
$$
 t2^L\,\frac{p_1}{p_1-1}-p_1\delta_+
                -D_k-LD_{\lfloor k/37\rfloor}
                -D_{\lfloor k/p_0\rfloor}/p_0 .                   \tag{9}
$$
Before exclusions all first-power offers sum to
$$
 A=\sum_{i=0}^u\sum_{j=0}^v\binom ui\binom vj
                \sum_{d\mid N} f_{q,i,j}\big(\tau(N/d)2^{L-i-j}\big).
$$
Drop the terms with $i+j=0$ and $d\le k$, and those with $i+j=1$ and $d\le k/37$. This gives $A_1$. A term with two distinct previous rough hits is always eligible since $37^3>K$. Higher terminal powers in the total test supply at least
$$
          A_2=(A/(p_1-1)-D_{\lfloor k/p_0\rfloor}/p_0)_+ .
$$
Only the second power has exclusions and all excluded cofactors there are smooth. In (7) retain the smaller of $(9)_+$ and $A_1$ for the restricted calculation, or $A_1+A_2$ for the total calculation.

**Earlier repeated powers.** When (9) is positive there is additional room. In every selected rough subset counted in $A$, change exactly one exponent from one to any available larger exponent, keeping the terminal exponent one. Eligibility is now automatic, even for terms excluded from $A_1$. The increase in the full load pays all these extra offers, since each is at most the capacity of the new column. Formally $\min(a+x,b+y)\ge\min(a,b)+x$ for $y\ge x\ge0$, applied after clamping and before averaging. Only the changed terms need be counted.

Conditional on all hit identities and marks, the expected number of extra choices on $r$ is $1/(r-1)$. Let $Z_l,Z_h$ be the sums of $1/(r-1)$ over the low and high hit sets. In the sum defining $A$, weight each summand by $iZ_l/u+jZ_h/v$, ignoring a zero denominator. This gives the expected extra offers by counting subsets through each selected prime. The history calculation propagates the probabilities of $(u,v)$ and their first moments in $Z_l,Z_h$. Each step sends the current moments with the probabilities of the three outcomes, adding the incoming hit probability divided by $r-1$ to the moment of the corresponding mark.

The program [density.cpp](proofs/density.cpp) visits 2,309,712 smooth integers, grouped into 4,357 sorted exponent patterns. For each pattern, $\tau(N/d)$ over the divisors has the same multiset as $\tau(d)$, so a cumulative histogram suffices. At $k=0,1$ the exclusions are exact. At larger $k$ the 118,599 smooth roots through $10^8$ are evaluated with their individual small divisors. Above $10^8$ subtract a whole unit for every possibly excluded first-power term. For the upper bounds on $D_b$ move the larger exponents to the smaller primes. In a swap on $p<q$ the valuations admitted only before the swap map injectively to the reverse pair, whose product is smaller. Iterating proves the needed inequality.

## 6. Joint saving on the remaining load

The following is applied to the residual loads $x_q$ in (6). The smaller statement for first powers alone works with the same estimates. For the scalar majorant of $\Psi$ let $U$ be its future cost. At a prime $p$ with $x_p<\delta_p$ the saving at this node is at least
$$
            (c_p-\kappa(x_p))\min\{B_p(U),1-x_p\}.                 \tag{10}
$$
This is the difference between the scalar cost and the larger of the two joint branches with continuation $U$. Later savings propagate through the two branches with coefficients at least $1-c_p/p$ at a miss and $(p-1)/p^2$ at the first power. The argument is precisely that of [RESIDUAL.md, Section 2](RESIDUAL.md), now on the net load. It is valid at every fixed assignment of marks.

To lower-bound $B_p(U)$, add a positive power of the marked prime $p$ to coupled later histories. All net-load changes are nonnegative by (5). Consider one terminal $q>p$, writing $k=\lfloor10000/q\rfloor$, $w=D_{\lfloor k/37\rfloor}$ and $L$ for the number of rough hits except $p$ before $q$. Write $f_j^+$ for the offer function at $j$ low and no high selected marks, and $f_j^-$ for the function at $j$ high and no low marks. These bound every function at that size from above and below. Define
$$
 \begin{aligned}
 R(L)&=\sum_{j=0}^L\binom Lj\sum_{d\mid N}
        \big[1-f_j^+(\tau(N/d)2^{L-j})\big],\\
 I(L)&=\sum_{j=0}^L\binom Lj\sum_{d\mid N}
        \big[1-f_j^+(\tau(N/d)2^{L+1-j})\big].
 \end{aligned}
$$
The new net load, multiplied by $q$, is at least $R(L+1)-D_k-(L+1)w$ using only first powers. The increase in that load is at least $I(L)-w$. To see the latter, apply (5) to all squarefree earlier subsets with terminal exponent one. If the original column is ineligible but the new one is eligible, the latter supplies at least $1-f_j^+(2u)$ as well. At most $w$ new terms can be ineligible, since three rough primes already suffice. Higher powers only help by (5).

For $q\le1999$ and $L\le5$ use the following lower change in local cost, with zero elsewhere:
$$
 E_q(L)=\frac{c_q}{q}
        \max\!\left(0,\min\{I(L)-w,\,
                     R(L+1)-D_k-(L+1)w-q\delta_q\}\right).
$$
This follows by subtracting two positive parts. From terminal zero, iterate backwards
$$
     D_q(L)=E_q(L)+(1-c_q/q)D_{\rm next}(L)
                                +(c_q/q)D_{\rm next}(L+1) .
$$
The state above five counts is set to zero. Thus $B_p(U)\ge D_{\rm next}(L)/p$ for the earlier node, uniformly over the unrecorded hit identities and marks.

The prefix paths used in (10) have earlier rough exponents at most one. At the **current** prime $p$, with $k=\lfloor10000/p\rfloor$ and $w=D_{\lfloor k/37\rfloor}$, put
$$
 H^-(L)=\sum_{j=0}^L\binom Lj\sum_{d\mid N}
                f_j^-(\tau(N/d)2^{L-j}).
$$
The net load there satisfies
$$
 x_p\le\frac{t2^L}{p-1}-\frac{D_k}p-\frac{D_{\lfloor k/p\rfloor}}{p^2}
                   -\frac{(H^-(L)-D_k-Lw)_+}{p}.
$$
Use this upper bound in place of $x_p$ in (10), taking zero if it reaches the threshold. Sum with the prefix coefficients stated above and the initial weights for $N\le10^7$. This gives the common lower saving $G$ for both tests. See [density_gain.cpp](proofs/density_gain.cpp).

## 6a. Delay revealing a mark and keep both counts

The previous calculation uses the lowest allowed multiplier on every prefix and replaces the remaining marks by extremal ones. This section retains both mark counts. There is a subtlety in passing to these counts. A minimum of two functions of a random mark cannot in general be bounded below by taking the minimum after averaging the functions. We change the comparison itself first.

**Revelation rule.** Condition on the earlier marks. At $p$, use exactly the same local loads as in Section 4. Replace each positive-exponent child by its average over the mark on $p$. Use the same mark for every subsequent use of $p$ on that history. Apply the two kernel choices to these averages. On a miss the mark does not enter the child. Write $\Psi^d$ for this joint recursion, $U$ for its scalar version on the net load, and $C$ for the corresponding scalar recursion of actual offers.

Then $\Phi^{\rm act}\le\Psi^d+C$. Indeed the actual value and the current offer do not depend on the mark at $p$. In the induction for (6), first average each child bound over this mark, then apply the positive kernels. The same monotonicity of $C$ pays its continuation with the full multiplier. Both scalar expectations agree with those using marks chosen in advance, by linearity. For monotonicity compare nested histories using identical marks on common primes. This works pointwise by (5), and hence after the averaging. In particular dropping any higher positive exponent from a **difference** of two such scalar costs is valid when the difference is taken on coupled histories differing by one additional earlier prime.

This reasoning is useful even apart from the numerical result. Let $p=5,\delta=1/4,x=1/10$ and take miss cost zero. Let all positive-exponent costs equal 2 or 7 according to the mark. Under the low probability $12/23$ the joint value on the averaged continuation is $202/207$, whereas the average with the mark visible is $71/69$. The maximizing branches differ. This is an example of the kernel calculation, without a claim that those two children occur in the current covering problem.

**State and loads.** Fix $N\le10^7$ and restrict the lower calculation to earlier rough exponents zero or one. Use $s=(L,j)$ for $L\le8$ hits, of which $j$ have high marks. For a low or high hit $\sigma=0,1$, write $s+\sigma=(L+1,j+\sigma)$. The rank step for $i$ selected low and $r$ selected high marks is $f_{i,r}$. Let $h=2^L\tau(N)$ and $A$ be the first-power offer sum before exclusions in Section 5, using $u=L-j,v=j$. Put $R=h-A$, $k=\lfloor10000/p\rfloor$ and define
$$
 B_b=\sum_{\substack{d\mid N\\d\le b}}\big[1-f_{0,0}(\tau(N/d)2^L)\big].
$$
For $L>0$ put
$$
 E=\sum_{\substack{d\mid N\\37d\le k}}
 \left((L-j)[1-f_{1,0}(\tau(N/d)2^{L-1})]
     +j[1-f_{0,1}(\tau(N/d)2^{L-1})]\right)
$$
and take zero for $L=0$. With $k'=\lfloor k/p\rfloor$, use the two endpoints
$$
 x^-=\left(\frac{R}{p-1}-\frac{B_k+E}{p}-\frac{B_{k'}}{p^2}\right)_+,
 \qquad
 x^+=\frac{R-B_k}{p}+\frac{h}{p(p-1)}-\frac{D_{k'}}{p^2}.           \tag{11}
$$
In all these steps $p\le9887$, so first powers are priced in both tests. For the lower estimate charge every terminal power and allow every possible single-hit exclusion. For the upper estimate charge only the first power and ignore single-hit exclusions. In both directions the constant and second-power exclusions involving only smooth cofactors are explicit. At two distinct earlier hits eligibility is automatic. This proves $x^-\le x_p\le x^+$ uniformly in the actual hit identities, for **both** sets of offers. If $h/(p-1)<\delta_p$ we may simply use $[0,h/(p-1)]$.

**Three backward quantities.** For each state store lower bounds $D_\sigma$ for the increase of $U$ from one extra earlier hit with mark $\sigma$, uniformly over identities distinct from the other hits. The third value $G$ bounds $U-\Psi^d$ from below. Use zero beyond the last tested prime, above eight hits, and for $D_\sigma$ at eight hits. All omitted terms in these lower comparisons are nonnegative. With $\mathbb E_\sigma$ over the new hit, set
$$
 \mathcal K_r F(s)=(1-r/p)F(s)+r\frac{p-1}{p^2}\mathbb E_\sigma F(s+\sigma).
$$
The two inputs on the right are the next-stage values. For $c=c_p,\delta=\delta_p$, a valid update is
$$
 D_\sigma(s)\ \leftarrow\
 c\big(x^-(s+\sigma)-\max(\delta,x^+(s))\big)_+
               +\mathcal K_c D_\sigma(s).                           \tag{12}
$$
The first term bounds the difference of the two net hinges using (11) and monotonicity. Coupling each later exponent and mark gives the second term. Denote by $d=(p-1)p^{-2}\mathbb E_\sigma D_\sigma(s)$ a lower bound on $B_p(U)$ computed **before** this update.

Write $r_\pm=1/(1-\min(\delta,x^\pm))$. Then update
$$
 G(s)\ \leftarrow\ \min\left\{
 \begin{array}{l}
  c(\delta-x^+)_+ +\mathcal K_c G(s),\\
  (c-r_-)d+\mathcal K_{r_-}G(s),\\
  (c-r_+)d+\mathcal K_{r_+}G(s)
 \end{array}\right. .                                             \tag{13}
$$
For the affine branch subtract the local joint value from the scalar value using the full multiplier. The difference in immediate costs is $c(\delta-x_p)_+$. In the other branch the difference is $(c-r)B_p(U)$ plus the child savings at rate $r$, where $r=1/(1-\min(x_p,\delta))$. The latter lower expression is affine in $r$ throughout the allowed interval. Its minimum is at an endpoint. If $x^-\ge\delta$, both branches give $\mathcal K_c G$. This proves (13). It avoids combining the least hit multiplier from one branch with the least miss multiplier from another.

The integer calculation [density_joint.cpp](proofs/density_joint.cpp) uses the 1209 primes from 37 through 9887. Its fixed-point unit is $2^{-36}$, apart from the input and final weights. The low-mark probability on a hit is $16(5-11\delta)/69$. Both probabilities, the nonnegative multipliers and each lower sum are rounded down. Round loads and thresholds outwards. For $r$ computed at an endpoint use its floor on the hit and one unit above its floor on the miss and when subtracting it. This encloses each endpoint payment from below. If the upper load reaches the true threshold the program takes the full kernel there. A rate computed at an upward-rounded threshold could exceed $c$ and is not used.

The counts obey $\tau(N)\le500$ as checked on enumeration, so $h\le128000$. The numerator at precision $2^{24}$ of either load over $p^2(p-1)$ before division is bounded in magnitude by $4\cdot 128000\cdot 2^{24}\cdot10^8$. It is multiplied by $2^{36}$ in a signed 128-bit register. Accumulated lower values can always be capped at 4096. Above 1000 the only possible smooth exclusions use divisors up to 9. Thus the four exponents at 2, 3, 5 and 7 and the multiset of the other exponents determine the entire computed suffix, including the histogram of $\tau(N/d)$. The 48,366 roots use 6,198 such suffix classes. Each root still receives its own support weight and its own remaining prefix calculation.

The previous estimate and this one are alternative lower bounds for $G$. We use only the second. [reveal_tests.py](proofs/reveal_tests.py) enumerates 60 exact models, including all 2,580 nonterminal nodes. [Reveal.lean](lean/Reveal.lean) verifies the scalar endpoint and averaging lemmas.

## 7. How odd and even old moduli enter the same test

Let $u_S$ and $v_S$ be the sums of $1/m$ over allowed old odd and even moduli of odd support $S$ respectively. Let $U=\sum_S u_S$. For a missing old odd modulus with support $T$ put
$$
     b_T=\min\left(z,\ \frac{\sum_{S:S\cap T\ne\varnothing}
                v_S(0.865 W_S-z)}{1+U}\right).
$$
All summands are nonnegative. Charge $z/m$ for a missing old even modulus and $b_T/m$ for a missing old odd modulus. We claim the last term of (8) pays all these charges together.

For a given $S$ let $L_S$ be the reciprocal sum of missing old odd moduli meeting $S$. Remove the primes of $S$ in sequence from $O$. At one deletion $I\to I-r$ the ratio argument of Section 4 of the paper improves to
$$
 \frac{s_I}{s_{I-r}}\ge \frac{Q_I}{Q_{I-r}}
  \left(1+\sum_{\substack{m\ \rm missing,\ odd\\ r\in T_m\subseteq I}}
                \frac{Q_{I\setminus T_m}}{m Q_I}\right).
$$
Indeed omitted rows are absent from the subtracted union. Each indicated $Q$ ratio is at least one after factoring out $1/m$. Each missing row meeting $S$ occurs exactly at its first removed prime. Multiplying gives $\lambda s_{O\setminus S}\le W_S/(1+L_S)$. For an even target of odd support $S$, this bounds its first-assignment mass by $W_S/(m(1+L_S))$. Consequently
$$
 0.865\ell_i\ge
     \frac{z}{m_i}\mathbf1_{\{i\ \rm missing\}}
       +\frac{0.865W_S-z}{m_i}\frac{L_S}{1+U}.
$$
For a present target use the ratio just proved and $L_S\le U$. For a missing one use $\ell_i=W_S/m_i$. Sum and interchange the two old indices. This proves the claim, and the same weights on present old moduli cost at most $z/m$ each. Thus we may replace the last term in (8) by
$$
                  z\sum_S v_S+\sum_T b_T u_T
$$
provided all old moduli on the left are included, as in the total test.

## 8. Arithmetic and scope

The generator [density.py](proofs/density.py) rounds all probabilities down at $2^{60}$. The count for the cofactor law is propagated independently of the two tags, taking all primes through the band end. The smooth divisor-count law keeps ranks through 4096. Their product after multiplication by powers of two uses hit counts through 11. All missing probability is charged at one when testing (4). The fractional threshold atoms are rounded down at $2^{24}$ and (4) and the monotonicity requirements are rechecked on the rounded choices. The formula for the marks is exact in the rate parameters.

In (7)–(9) the unit is $2^{-24}$, and the two weighting stages each use $2^{-60}$. Positive terms are rounded down, losses up. The program uses a signed 128-bit product for the band threshold before dividing by $10^6$, including at the largest primes. Raw subset totals are bounded by $8192\cdot2^{11}$ times the unit scale, or eleven times that bound for a tagged first moment. Both averages fit signed 128-bit accumulators with a division between them.

The earlier joint-saving program of Section 6 uses $2^{48}$ for propagating prefix and future values. It rounds all lower values down and can cap the latter at 4096. It visits 48,366 smooth roots and 292 primes through 1999. The upper net load is formed over $2^{24}p^2(p-1)$. The rate difference is formed by a cross product with $10^6$, in signed 128-bit arithmetic. All divisions in the final saving are downward. The elementary products and probability sums use checked ranges and the same overflow settings as the scalar verifier. Section 6a gives the stronger calculation on a wider range of primes.

These calculations use no upper bound on the number of moduli and no compression or replacement of the original moduli. They do not imply a uniform upper bound of 10000.



## 9. Reproduction

Run the density group of the verifier. It regenerates 5,346 bands and 416,988 price thresholds. The accepted quantities, rounded outwards, are

| Quantity | Bound |
|---|---:|
| Scalar excess, upper | 0.0767903747377030 |
| Available old credits, lower | 0.0123944170161919 |
| Restricted later credit, lower | $276787719313232475/2^{60}$ |
| Total later credit, lower | $286322986717913408/2^{60}$ |
| Earlier joint saving, lower | 0.0050521630252544 |
| Additional joint saving used, lower | 0.0077815593488457 |
| Restricted reciprocal sum, lower | 2.5919130589168876 |
| Total reciprocal sum, lower | 2.9050182577729512 |

The final two lines use the original rational numbers. [density_tests.py](proofs/density_tests.py) enumerates the tag outcomes, joint and scalar recursions in small finite models and the odd missing-row correction. [Density.lean](lean/Density.lean) checks the indicated local algebra.
