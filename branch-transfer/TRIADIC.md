# Keep the first ternary digit while paying the binary prices

A binary column cannot choose a different ternary residue every time its other prime factors change. We use this constraint before the last two rearrangements. The final lower bound multiplies three measures after they have been projected onto support masks. No independence of the original columns, their labels, or the assignments of old rows is assumed.

There are two ingredients. First, a cover needs a substantial amount of later cost in each of the three residue classes. Old multiples of three can reduce that requirement, but some of their mass is itself subject to an overlap payment. Second, every old odd row with exactly one factor of three has to pick one of those same three classes. A product of three sums bounds from below the price of the cheapest possible choice.

We describe the comparison for the enlarged list of [CONTINUATION.md](CONTINUATION.md). All rearrangements, assignments and pair comparisons apply to the entire enlarged function. The original completed tables at $K=12465$ provide bounds on it, as specified below.

## 1. A payment from actual ternary increments

Use the old primes through 43. Let $O$ consist of the odd ones and $A=O\setminus\{3\}$. Write $S_i$ for the old odd support of a row, and $S'_i=S_i\setminus\{3\}$. Abbreviate $T\cup\{p\}$ as $T+p$. The weights are $W_T=Q_{O\setminus T}$. As in [JOINT.md](JOINT.md), take
$$
              \lambda=Q_O/s_O,\qquad \theta=\lambda s_A/Q_A,
$$
where $s_B$ is the survival probability of the old rows supported in $B$. All initial probabilities are scaled by $\lambda$. The deletion of modulus 12464 is the only change to the old list. Its possible uncovered mass is bounded separately by $E\le1/12464$.

After avoiding the $A$-only rows, assign the old odd rows involving three first, in order of increasing ternary exponent. Then use the old even order of the main proof. For every such row let $x_i$ be its scaled assigned mass, $q_i=W_{S_i}/m_i$ its allowance and $\ell_i=q_i-x_i$. Absent rows have zero assignment. The old odd masses satisfy
$$
           \sum_{i\ {\rm odd},\ 3\mid m_i}\ell_i=(1-\theta)Q_A,
            \qquad Q_O/Q_A\le\theta\le1 .                          \tag{1}
$$
This is the recurrence at three and the assignment identity in the joint note. Odd and even refer to moduli. Call the old odd rows with exactly one factor of three the set $I$. Write $c_i$ for the actual residue of a row involving three modulo three. Give absent rows arbitrary residues.

Keep the actual binary coordinate $x$ and ternary coordinate $y$. At $T\subseteq A$ write $H=T+3$. Use the notation of [MIXED.md](MIXED.md), including the support probabilities. Write $f_T=u_T+v_T$ with $u_T$ the cost after deleting all columns involving three. The actual increment $v_T(x,y)$ is nonnegative. Set
$$
              M_{T,c}=\int\mathbf1_{y\equiv c\bmod 3}\,v_T(x,y)
                                     \,dx\,dy,\qquad M_T=\sum_c M_{T,c}.
$$
There is no factor three in this integral.

Let $\epsilon=\min(1-\theta,\epsilon_0)$, for a fixed cap $\epsilon_0$. At each support set
$$
  Z_T(y)=\epsilon W_H+
    \sum_{\substack{i\in I,\ S'_i\cap T=\varnothing\\c_i=y\bmod3}}x_i,
  \qquad
  B_T^*=\epsilon_0+\sum_{i\in I,\ S'_i\cap T=\varnothing}q_i.          \tag{2}
$$
Then $0\le Z_T\le B_T^*$, and, crucially, $Z_T\le R_H^*(x)-w_T(x,y)$. Use the overwrite argument of Section 2 of the joint note, prescribing all the relevant ternary digits of $y$. An assigned odd row in (2) stays hit since it reads only the first digit. All the assigned even rows avoiding $H$ stay hit. Their original assignment sets and the odd ones are disjoint before overwriting. These assignments lie inside avoidance of the old odd rows supported in $A\setminus T$, of scaled mass at most $\theta W_H$. This proves the claim at each fixed $x,y$. We use just $x_i$ per matching odd row. We do not multiply this part by three.

The second line of (2) in [SEVEN.md](SEVEN.md) supplies $(R_H^*-w_T)(L^\mathsf T v)_T$ with nonnegative transposed factor, for $L=L_{>3}$. Reserve $Z_T$ times that factor on every support. After applying the transpose identity to the sum, integrating and using $k_{Ti}\ge1$ as in Section 3 of the mixed note, this gives at least
$$
      \epsilon\sum_T K_{T+3}M_T+
          \sum_{i\in I}x_i\sum_{T\cap S'_i=\varnothing}M_{T,c_i}.
                                                                    \tag{3}
$$
Each coefficient $K_{T+3}\ge0.86$ is verified on the full masks. The supplies at 5 and 7 used part of this same difference. Section 5 below protects the payment before those supplies are computed.

## 2. The pressure in each color

Let $O_{T,c}$ denote the assigned odd mass on rows involving three with $S'_i=T$ and $c_i=c$. Split it into $A_{T,c}$ from $I$ and $D_{T,c}$ from the deeper odd rows. Let $B_{T,c}$ be assigned even mass involving three, again grouped by $S'_i,c_i$. Use superscript $+$ without a color for the corresponding full allowances $q_i$, including absent rows. Write
$$
 O_c=\sum_T(O_{T,c}+B_{T,c}),\qquad
 J_0=\sum_{i\ {\rm even},\ 3\nmid m_i}\frac{W_{S_i+3}}{m_i}.
$$
The actual old survivors in color $c$ have scaled mass at least
$$
                      (\theta Q_A-J_0)/3-O_c .                     \tag{4}
$$
Indeed the old $A$-only avoidance is independent of the color. For every old even row avoiding three, keep just avoidance of the old rows off $S_i+3$. The event is independent of the prescribed digits and the color. The resulting upper charge is $W_{S_i+3}/(3m_i)$, without any claim that the original assignments were uniform in $y$.

For clarity, let $V_T$ be the original unweighted integral at the fully nested old support $T$, including its support probability and the binary geometric law. Use $V_T^-,V_T^+$ for its lower and upper bounds from the finite tables. The enlarged integral is $V_T+\Delta_T$, $\Delta_T\ge0$. The $\Delta_T$ over all $T\subseteq O$ sum to the unweighted increase in [CONTINUATION.md](CONTINUATION.md), now including all extra columns.

Let $U_T$ be the enlarged integral with actual binary coordinate at support $T\subseteq A$, still including the miss probability at three. Then
$$
          U_T\le V_T^++\Delta_T,\qquad
          M_T\le V_{T+3}^++\Delta_{T+3}-U_T/2 .                    \tag{5}
$$
The second estimate follows by arranging the ternary coordinate and then the binary one on the hit support. In particular the subtraction involves the actual $U_T$. An upper bound on $U_T$ cannot be substituted in the negative term by itself.

At a real color use the upper comparison with the primes above three rearranged. Its coefficient $(Lw)_T$ is at most $w_T\le1$, because actual survival increases on deleting an extra prime. The base $u_T$ contributes $U_T/2$ in that color, since $u_T$ removes the factor $2/3$. Thus (4) is at most
$$
             \sum_T (U_T/2+M_{T,c})+E+\text{true scaled tail}.
$$
For each $T$ cut down the $M_{T,c}$ in any way to nonnegative $m_{T,c}\le M_{T,c}$ with total at most
$$
                   \mu_T=V_{T+3}^+-V_T^-/2.
$$
Remove only the positive excess. By (5) the loss at any one color is bounded by $\Delta_{T+3}+(V_T^++\Delta_T-U_T)/2$. Hence
$$
 \sum_T m_{T,c}\ \ge\ L(\theta)-O_c,\qquad
 L(\theta)=\frac{\theta Q_A-J_0}{3}-\frac12\sum_{T\subseteq A} V_T^+
                            -E^*-\frac1{12464}.                     \tag{6}
$$
Here $E^*$ bounds $\sum\Delta_T$ plus the true scaled tail. It suffices to take the common price for all columns, the horizon and the cubic tail, plus $10^{-6}$. Indeed $h\le\sum_{\rm even}q_i<Q$ and the final unweighted tail $Z<10^{-6}$, so the additional factor $hZ/Q$ fits. This clipping is why the sharper $\mu_T$ can be used despite the sign in (5).

If $1-\theta\ge\epsilon_0$, use (3) with the lower bound
$$
              0.86\epsilon_0\left[3L(Q_O/Q_A)-\sum_T(O_T^++B_T^+)\right].   \tag{7}
$$
Otherwise fix a common $L\le L(1-\epsilon_0)$. We then have $\sum M_T\ge 3L-\sum (O_T^++B_T^+)$. We use this in the next section.

## 3. Earlier rows in the same class

Here and in Section 4 assume $1-\theta<\epsilon_0$. Let $\rho=1/10$. The verifier checks
$$
        0.86\left[3L-\sum_T(O_T^++B_T^+)\right]\ge(\rho+1/3)Q_A .
$$
Consequently the first term of (3) pays $(\rho+1/3)$ times the entire left side of (1).

First use one third of the odd deficit. If $j$ is an old odd row involving three, then
$$
   \ell_j\ \ge\ 3x_j\!
       \sum_{\substack{i\in I\ {\rm before}\ j,\ S'_i\cap S'_j=\varnothing\\c_i=c_j}} x_i .
                                                                    \tag{8}
$$
For a present target, keep the avoidance of the $A$-only rows off $S'_j$. Every assignment in this sum is in that avoidance, stays a hit of its own earlier row after overwriting the target digits, and originally lies in the target's first ternary cell. The projected obstruction depends only on coordinates outside the prescribed digits. Its scaled mass is at most $W_{S_j}-m_jx_j$. Its preimage restricted to the specified first digit has one third of its mass. Disjointness before projection gives (8), using $m_j x_j\le W_{S_j}\le1$. An absent target has $x_j=0$. A pair of first-power rows is counted just once in (8). Sharing the resulting price equally between the two orientations gives coefficient $1/2$ on the ordered first-power pairs. For a deeper odd target it gives coefficient one. There is no missing self-pair, since the empty off-three mask has no first-power odd allowance at this cutoff.

Next let $j$ be an old even row also involving three. In the earlier-hit argument keep all previous even rows with odd support disjoint from $S_j$. In addition keep $i\in I$ with $S'_i\cap S'_j=\varnothing$ and $c_i=c_j$. Apply the whole-lattice choice in (1) of [PROJECTION.md](PROJECTION.md). For a present target the deficit fraction is at least the previous expression $H_j$ plus $\sum x_i/W_{S_j}$, since the odd first assignments precede the even ones. Now use the square identity of [OCCUPANCY.md](OCCUPANCY.md) on this larger lower bound. It leaves all ordinary directed payments and square terms available and gives the additional price
$$
                    (c_j^{\rm cost}-b'_j)x_j\sum_i x_i/W_{S_j}
                         \ \ge\ \gamma x_j\sum_i x_i.               \tag{9}
$$
Here $c_j^{\rm cost}$ is the deficit coefficient of the binary calculation and $b'_j$ the final reserve. This uses the actual masses before grouping. The code limits the increase of the reserve on each such group so the remaining coefficient is at least $\gamma$, also at all interpolated values. Groups with no retained prices keep zero reserve. A tie order uses the final reserve as before.

Add these payments to (3), retaining the remaining $\rho$ times the odd deficit for use at each first-power row. The new colored measures are
$$
            t_{T,c}=m_{T,c}+\tfrac12 A_{T,c}+D_{T,c}+\gamma B_{T,c},
 \qquad     d_T=\mu_T+\tfrac12 A_T^++D_T^++\gamma B_T^+ .            \tag{10}
$$
Their combined mass at $T$ is at most $d_T$. Trim any class total above $L$ to $L$. Its lower bound is still $L-\sum_T(A_{T,c}/2+(1-\gamma)B_{T,c})$. Write
$$
    R=\sum_T(A_T^+/2+(1-\gamma)B_T^+),\qquad m=L-R>0,
    \qquad L_c=\sum_T t_{T,c}.
$$
Thus $m\le L_c\le L$ and $\sum L_c\ge 2L+m$. For an anchor mask $S$ write $z_{S,c}=\sum_{T\cap S=\varnothing}t_{T,c}$. Each actual row in $I$ uses one of these three prices. Since $x_i z_{S,c_i}+\rho\ell_i\ge q_i\min(\rho,\min_c z_{S,c})$, the following is a lower bound for the total extra payment:
$$
                     \sum_S A_S^+\min(\rho,\min_c z_{S,c}).        \tag{11}
$$
Using only half of $D$ in (10) is also valid, provided the omitted half of $D_T^+$ is added to $R$. This gives a simpler intermediate test.


## 4. A product on the union of three supports

Set
$$
 C_S=\sum_{T\cap S=\varnothing}d_T,\qquad
 H_S=\max\{\min(L,C_S/2)^2,\ \min(L,C_S/3)^3/\rho\}.
$$
If $A_S^+>0$ the program checks $H_S>0$. The minimum in (11) is at least $\prod_c z_{S,c}/H_S$. Indeed the two factors other than the smallest have product at most $\min(L,C_S/2)^2$. All three have product at most $\min(L,C_S/3)^3$.

Define $g_J=\sum_{S\cap J=\varnothing} A_S^+/H_S$, omitting terms of zero numerator. Expanding now gives the lower bound
$$
                  \sum_{T,U,V} t_{T,0}t_{U,1}t_{V,2}
                                      \,g_{T\cup U\cup V}.         \tag{12}
$$
The three measures in this product are already fixed by the cover. The expansion is an algebraic identity on three copies of the finite mask set.

For any nonnegative symmetric function $b(T,U,V)$,
$$
        \sum b(T,U,V)t_{T,0}t_{U,1}t_{V,2}
              \le \tfrac16\sum b(T,U,V)d_Td_Ud_V .                  \tag{13}
$$
Expand the three sums of color masses under the capacities. The terms with distinct colors form six equal sums after coordinate permutations. This includes repeated masks. Also $\prod L_c\ge mL^2$ by expanding $L_c=L-(L-L_c)$, or by merging two deficits at a time since their sum is at most $R$.

### A constant price

For any $a\ge0$, (12) is at least
$$
             a mL^2-\tfrac16\sum d_Td_Ud_V
                                  (a-g_{T\cup U\cup V})_+ .         \tag{14}
$$
One can find an optimal $a$ by sorting the exact-union weights. To form those weights take the subset sums of $d$, cube them and invert the subset sums. The weight at $J$ is the sum of $d_Td_Ud_V$ over exactly those triples with union $J$. This takes $O(r2^r)$ additions and subtractions on $r$ primes together with $2^r$ cubes.

### Individual prices on the three masks

Choose any nonnegative prices $b_T$. Let $P(v)$ be the least possible integral of these prices on a measure of mass $v$ bounded above by $d_T$. Fill in order of increasing price. Then a stronger option is
$$
 \begin{split}
   &mL\,P(2L+m)+L(L-m)P(m)\\
   &\quad-\tfrac16\sum d_Td_Ud_V
                   (b_T+b_U+b_V-g_{T\cup U\cup V})_+ .              \tag{15}
 \end{split}
$$
To prove it, write $I_c=\sum b_Tt_{T,c}$. The integral of $b_T+b_U+b_V$ on the three colors is $\sum_c I_c\prod_{j\ne c} L_j$. Each coefficient is at least $mL$, by the sum bound on deficits. Their sum is at least $L^2+2mL$ by expanding all three products. Use $\sum I_c\ge P(2L+m)$ for the first part and $I_c\ge P(m)$ for the remainder. Apply (13) to the loss. The prices in (15) are a certificate. They need not be optimal.

On a common grid $b_T=j_T/u$, the loss in (15) uses only the union and the sum of the three $j$ indices. Replace $d_T$ by the monomial $d_T x^{j_T}$ before taking subset sums, cubing and inverting. The coefficients now give exactly the required amounts by total index. The computation uses ordinary integer polynomials. All $d_T$ are rounded upwards and each numerator of $g_J$ downwards. An increased capacity also gives a larger $H_S$ and a smaller value of $P(v)$. The program floors the input volume of each lower price integral. With these roundings (14) and (15) are lower estimates.

## 5. What remains at 5 and 7

This step is necessary to use (3) at supports meeting the smaller odd primes. All quantities below are pointwise in the real binary coordinate. Use (1)–(4) and the notation for actual rearrangements in [SEVEN.md](SEVEN.md). The first and third lines of its (2) are unchanged. In the second line, at support $J$, subtract $Z_J(y)$ from the available survival difference. Never change the real increments. The terms used by [HIGHER.md](HIGHER.md) use the first line of (2) and the later-prime steps, so remain available.

### At 5

Take $S$ supported above five, $J=S+5$, and use $B=R_{J+3}^*$, $R=R_J^*$, $C=C_{S+3}$ and $c=\min(B,C)$ as in Section 3 of the seventh-prime note. Write $d(y)$ for actual survival after deleting $J$, $E_3$ for the rearrangement loss at five with three still real, $E_0$ for that loss with three deleted, and $G_3$ for the further three-increment after arranging five. We have
$$
       E_3\le E_0+G_3,\qquad 0\le Z_J(y)\le B-d(y).
$$
The transposed factor of (3) at $J$ is precisely $G_3$ by Section 2 of the seventh-prime note. Put $c'=(c-B_J^*)_+$. Then $B-d-Z_J\ge(c'-d)_+$ and
$$
                 d E_3+(B-d-Z_J)G_3
                           \ge c'E_3-(c'-d)_+ E_0 .                \tag{16}
$$
This follows by splitting at $d=c'$.

Set aside $a$ units of the unweighted losses at five and three for the next prime, where $0\le a\le c'$. Use (4) of the seventh-prime note with multiplier $c'-a$, and the chord $(c'-d)_+\le c'(1-d/B)$. Include $(R-\bar d)E_0$ from (3) of that note. Since $\bar d\le R$ and $c'\le B$, the coefficient remaining on $E_0$ is at least
$$
 c'(R/B-1/3)-2a/3
                   \ \ge\ 2c/3-(B-R)-2B_J^*/3-2a/3 .
$$
For $B=0$ take zero, and for $a=0$ one may always use nonnegativity. The payment on $V_0$ from the first term of (3) in that note has not changed. Thus in the fifth-prime affine profile just reduce its intercept by $2B_J^*/3$. The subsequent reserve for seven uses this smaller intercept at **both** relevant supports. A positive choice in that formula satisfies $a\le c'$ since the remaining affine headroom is at most $2(c-B_J^*)/3$.

### At 7

Now $J=T+7$ with $T$ supported above seven. Keep the reduced reserves described above. Section 4 of the seventh-prime note still gives $h(y)E_3(y)$ with $h=c_0(r-B/5)_+$ in that section's notation. Here the remaining survival difference at three is $H-r-Z_J$. Set
$$
           b'=c_0(H-B_J^*-B/5)_+,\qquad h'=\min(h,b').
$$
We have $0\le b'-h'\le c_0(H-r)$ and $b'-h'\le H-r-Z_J$. For the latter, when $b'>h$, use $b'-h\le c_0(H-B_J^*-r)$, $Z_J\le B_J^*$ and $c_0\le1$. Also $b'\le4a/5$. Hence
$$
           h' E_3+(H-r-Z_J)G_3\ge b'E_3-(b'-h')E_0 .
$$
Using the ternary rearrangement gives a coefficient at least $2b'/3-c_0(H-\bar d)$ on $E_0$. Add the same $(R_J^*-\bar d)E_0$ as before. In (8) of the seventh-prime note the last positive-part argument now decreases by $2B_J^*/3$. This proves the three intercept reductions made in [seven.py](proofs/seven.py). For negative headroom one retains zero. The unused-price argument in [DEEP.md](DEEP.md) remains valid with the revised profiles and the revised Lipschitz constants.

### Keeping the certified matrices

For the preliminary balance test keep the full previous proof without (3). For the integrated bound recompute all the scalar amounts and old-row terms at 5 and 7 with the protection above. In the assignment term (7) of [FIFTH.md](FIFTH.md) keep at most the lesser of the newly allowed coefficient and the nominal one used to build the matrices. This only eases the hit-side sign test, and the miss-side ordinary payment increases towards its independently valid original value. The base computation has its own decrease of deficit coefficients. The verifier checks that the nominal coefficients after this decrease are still conservative.

On a 5-hit the nominal payment can now exceed the available one. Charge the entire change on its agreement event. If $\omega_{Ti}$ is the rounded assignment factor and $\beta,\beta'$ are the nominal and protected fractions used on this pair, charge at most
$$
           \tfrac32\,2^{\min(d_i,e)}q_i^- f_{J,e}^-
                              \omega_{Ti}(\beta-\beta')_+ .        \tag{17}
$$
Here the two lower masses are precisely those used to set the nominal matrix capacity, and $d_i,e\le3$. The capacity's common mass factor is rounded down from their product, so (17) covers the continuous price change before the last floor. There is no need to round a second matrix entry down. At a partially used edge the same full change is safe. The smaller ordinary coefficients of [DEEP.md](DEEP.md) still pay the nominal requested entry together with its original overlay. The difference on the latter has just been charged. All other matrices and the positive-pivot check are unchanged.


## 6. Adding six later columns without changing the initial cutoff

To exclude minimum 12457 use the comparison at $K=12465$ of [CONTINUATION.md](CONTINUATION.md). In addition to the first new later modulus at 103 insert 12462 through 12457 in decreasing order. A modulus $m=bp$ has largest prime $p$ to exponent one. The list of pairs $(b,p)$ is
$$
             (186,67),(17,733),(140,89),(3,4153),(2,6229),(1,12457).
$$
All the factors of these $b$ belong to the initial block. The unweighted expectation of an insertion is evaluated after **all** previous additions. The argument for monotonicity of the extended value and the upper comparison of ordered increments is the one of Sections 2–3 of the continuation note.

Only histories with $b\mid n$ contribute at $p$. Write $h=\tau(n)$ for the divisor count just before this prime. Use the uniforms on the initial primes and the full kernels at intermediate primes as in Section 4 of that note. At 67 and 89 use the exact load before insertion
$$
 a=\frac h{p-1}-\frac{1+\#\{d\mid n:d<b\}}p-\frac{\lfloor12464/p^2\rfloor}{p^2}.
$$
At 67, the second power excludes divisors 1 and 2 and $2\mid n$. At 89 it excludes just 1. At each other prime, $a\le h/(p-1)-1/p$. This is a safe replacement because the one-step price is convex in $a$, and its increment for $a\mapsto a+1/p$ is nondecreasing in both $a$ and the continuation term $B$. The grid and slope after $p$ give
$$
          B\le (p-1)U_0(2h)/p^2+\Lambda h(3+1/(p-1))/p^2 .
$$
Use the scalar full-kernel $U_0$ through 1,500,000 with no exclusions, as at 103. The earlier new columns at later primes are included in this upper envelope.

Use exact restricted histories with $h\le54$ at 67 and 89. On the other four primes retain a lower subdistribution of $h\le1024$, rounding products down at scale $2^{100}$. In both cases the remaining probability is $1/b$ less the retained mass. Its unit charge is $c_p/p$. The sums on the two grids are at most $0.0001004988620876$ and $0.0001004990758220$. Use the common bound $P=102/10^6$. The [program](proofs/new_columns.py) checks all the inputs.

The cost $P$ has the same two uses as a missing-mass allowance in [ALLOWANCE.md](ALLOWANCE.md). It bounds an extra nonnegative measure on the binary coordinate after the larger comparison has been rearranged. It increases $G_*$ by $P$ and the preliminary contrast caps by $2P$. Unlike true uncovered mass it enters (6) as part of the extension cost, not as an additional deleted old row. The preliminary and final treatments of the original tail are unchanged. Keep its original allowance $U$ for the deficit coefficient, and use $U-1/6000$ in the final integrated bound. Never add the earlier improvement from [TAIL.md](TAIL.md).

## 7. The additive certificate

For this application take $\epsilon_0=1/2500$, $E^*=3/10000$, $L=0.2184$ and $\gamma=0.7$. The input [unions.txt](proofs/unions.txt) gives 4096 integers $j_T$ divided by 500 for the prices in (15). The binary mask order begins at prime 5 in the low bit and ends at 43. The price on every union mask is recomputed from the tables. The individual prices are just one possible choice. A trial search can change any or all of them. There is no dependence on a real optimizer in the verification.

| Quantity | Direct | Complementary |
|---|---:|---:|
| Three-color credit, lower | 0.0001195075138669 | 0.0001195138413204 |
| Charged comparison gap, upper | 0.0100552581999695 | 0.0100619021222589 |
| Final deduction, lower | 0.0100655051026279 | 0.0100753767583434 |
| Final endpoint, upper | 0.9999897530973415 | 0.9999865253639154 |

Both are below one. Therefore this draft excludes minimum 12457, subject to the mathematical comparison and the integer certificates. Both columns have been computed with both matrix tests. This version uses just the three binary matrices and the mask calculation. The [three-color matrix](COLORS.md) gives a separate calculation using the same earlier-hit terms. The two extra payments are alternatives.

~~~sh
python3 -B proofs/three.py
python3 -B proofs/three.py --alternate
python3 -B proofs/three.py --dense
python3 -B proofs/three.py --alternate --dense
python3 -B proofs/color_tests.py
~~~

The finite checks use 286,440 true CRT points. They recompute the simultaneous reductions at five and seven with a ternary survival debit, including instances with positive projections from earlier odd and earlier even rows on the same target. They test the union bounds separately against small full product sums. Neither check replaces the general argument.
