# Charge the choice of a cofactor across all cylinders

At minimum 10001 suppose we remove all multiples of a prime $p$. The common missed set $F$ must be covered on every first $p$-digit. [INCIDENCE.md](INCIDENCE.md) uses that fact repeatedly. There is another consistency condition. If a particular cofactor $a$ is absent, it cannot supply an intersection price at **any** of the other cylinders. A separate best list at each cylinder loses this information.

Here we assign a common price to the choice of each cofactor. The resulting finite proof can be checked with integers and a sort. It permits arbitrary dependence of the actual residue assignments and does not require the projected cylinders at different moduli to be independent.

## 1. What the omitted prime demands

Take the probability measure for the omission of $p$ in the earlier proof. For 71 use its separate-coordinate projection. Scale down so $\mu(F)=\beta$ where the values of $\beta$ are in Section 4. Index a deleted row by $p^{r+1}a$ before projection. Call it a first-power row if $r=0$. In formulas $a$ denotes the cofactor **after** projection. In particular the old 73 in the case of 71 maps to 71 on another coordinate. A first-power index still occurs at most once. Write $Y$ for the set of these indices, $N$ for a proposed upper bound on all deleted rows and $A_a$ for the actual cofactor cylinder. Use the earlier prices $C_D$ satisfying
$$
             \mu(F\cap E)\le C_D
$$
on every cylinder $E$ of modulus $D$, and the raw unrestricted cylinder bound $w(D)$ from the rate product.

For each $d$ set $x_d=\mathbf1_{d\in Y}$ and $s_d=x_d\mu(F\cap A_d)$, with zero when absent. Summing the first-digit conditions yields
$$
   p\beta\le\sum_{d\in Y}s_d+\sum_{\text{higher powers }i}p^{-r_i}
                                      \mu(F\cap A_i).                \tag{1}
$$
In particular any row in the last sum costs at most $\beta/p$. At an active $d$, restrict the same first-digit conditions to $F\cap A_d$. This yields $p s_d$ bounded by the analogous sum of intersection prices. We include the self contact once, as in this actual restricted sum.

## 2. One transferable upper coefficient

For $k\in Y$ put $g=\gcd(d,k)$, $a=k/g$. If the two congruences are compatible their intersection has modulus $da$. Otherwise the contribution is zero. Therefore a common upper price for either case is
$$
             v_{dk}=\min(C_d,C_k,C_{da},w(d)w(a)).
$$
One can omit $C_{da}$ if beyond the table and replace $C_k$ by the outer bound there. The product is legal even when $d$ shares factors with $a$, since each multiplier is at least one and a shared prime need be paid only once.

For a trial threshold $h\ge C_d/p$, every higher-power row costs at most $h$ on this intersection. Thus
$$
  p s_d\le Nh x_d+\sum_{k\in Y}(v_{dk}-h)_+ .                      \tag{2}
$$
For an absent $d$, (2) remains valid by positivity. This is the step that transfers part of the limitation at $d$ to the **one** variable $x_k$ used throughout the proof.

Choose nonnegative $\gamma_{dh}$ with $\sum_h\gamma_{dh}\le1$ at each $d$. Take the combination of (2) with the remaining fraction of $p s_d\le p C_d x_d$. Sum, and use (1). A first-power row of cofactor $k$ now costs
$$
 B_k=p C_k+\sum_{d,h}\gamma_{dh}(v_{dk}-h)_+
       +\sum_h\gamma_{kh}(Nh-p C_k).                               \tag{3}
$$
Let $u$ dominate both $\beta/p$ and all outer-table primary prices. Allow unlimited copies of $p u$ and replace the initial $p C_k$ in (3) by $p\max(C_k,u)$, taking $u$ beyond the table. Keep $C_k$ unchanged in the last summand at each priced $k$. Every resulting upper price is nonnegative, since the fraction assigned to (2) never exceeds one.

The sum of the largest $N$ entries must now be at least $p^2\beta$. There is at most one copy of each named $B_k$. Higher prime powers and unlisted first powers can use the common price. The second factor of $p$ comes from (2). It is not the number of different assignments of a cofactor.

## 3. Finite enumeration and finding prices

Use $t=1+\lfloor10000/p\rfloor$, including $t=141$ under the 71 projection as in the incidence note. Each cofactor has $k\ge t$ and avoids the omitted coordinate of the retained system. Given $d,a$, generate each possible $k$ once by
$$
       k=g a,\qquad g\mid d,\quad g a\ge t,\quad \gcd(d/g,a)=1 .
$$
These conditions are exactly $\gcd(d,k)=g$. For the ordinary portion $a\le A$ use the raw caps in descending order. Put $L=\max(2.1/A,1/32^2)$. Every omitted $a$ has $w(a)\le L$. Require $h\ge Lw(d)$. This controls every discarded cofactor, including the ones beyond the $C$ table. The outer bound for a first-power row $k>T$ is $\max(2.1^2/T,1/32^3)$. These estimates follow by counting the number of distinct later primes. Each later $r$ satisfies $c_r/r\le1/32$.

The actual verifier [shared_incidence.py](proofs/shared_incidence.py) starts with [incidence_iter.py](proofs/incidence_iter.py) at the newly proposed $N$. It checks all these thresholds, rounds upper prices upwards in units $10^{-14}$ and uses integer shares in units $10^{-8}$. All subsequent operations in (3) and the top sum are exact. A printed preliminary upper value above $\beta$ is allowed. Only the final common-cofactor test must be strictly smaller than $\beta$.

The search minimizes the sum of the largest $N$ entries of (3). For real $z\ge pu$ this sum is the minimum over $z$ of
$$
                     Nz+\sum_k (B_k-z)_+ .
$$
Apply this identity to the inflated upper prices, introducing one nonnegative auxiliary variable per positive part. This is a linear program once threshold choices are proposed. One can omit variables whose entries are known to stay below the proposed lower bound on $z$. Round the shares, enforcing the budget separately at each cylinder, then check the result from the beginning with exact arithmetic. No optimality claim is needed.

## 4. Results for original moduli

All rows assume a distinct cover with every modulus at least 10001. The table reports the number of rows that must be divisible by the indicated prime. Overlaps between the lists are allowed.

| Prime | $\beta$ | Earlier count | New count | Final upper at one fewer row |
|---:|---:|---:|---:|---:|
| 37 | .04220 | 920 | 1000 | .0395793059902035 |
| 41 | .03320 | 900 | 1000 | .0263730674245706 |
| 43 | .02900 | 850 | 1000 | .0218598567328786 |
| 47 | .02180 | 780 | 1000 | .0156564453145030 |
| 53 | .01280 | 640 | 1000 | .0107416648042360 |
| 59 | .00542 | 460 | 660 | .0044399232183004 |
| 61 | .00319 | 380 | 500 | .0029166223222992 |
| 67 | .00110 | 250 | 300 | .0010733341767615 |
| 71 | .000790 | 220 | 270 | .0007661166870043 |
| 73 | .001029 | 250 | 330 | .0009881663052450 |

Use $T=30000,A=600$ through 61, then $T=60000,A=900$ at 67 and $T=105000,A=1200$ at 71 and 73. All counts come from [one integer replay](logs/shared-incidence.log). The two larger inputs are explained next. For example the preliminary recurrence at $p=71,N=269$ still gives $.0009380017098600$. After cost transfer its upper bound drops below $.000790$.

## 5. The last two inputs

Use [AXES.md](AXES.md) Sections 5–6. In the omission of 73 keep the adjusted table through 239999 and extend the actual list through two billion with rate parameter $.511$ at every new prime. The remainder has the same parameter. Skip 73 in the old multipliers and every local comparison, but retain it when bounding the index of primes in the infinite remainder. The initial block ends at 31. Before and after the extension there are no columns divisible by 73 in this comparison.

By [CONTINUATION.md](CONTINUATION.md) Sections 2, 3 and 5–7, the total change $X$ and new tail $Z$ can replace the former tail $U$, retaining $U/Q$ as the deficit coefficient. The mixed coefficient bound is checked on all 1024 supports. The extra height test uses the scalar envelope as in [PRIME_WINDOWS.md](PRIME_WINDOWS.md). Writing $H_0=.000883$, $H=.001029$, the [first grid](logs/omitted-extension.log) and [second grid](logs/omitted-extension-alt.log) give
$$
 H+X+Z\le .0021118600117162 < .0021145049341561\le H_0+U,\qquad Z<U.
$$
Consequently every preliminary allowance in the existing price proof remains valid, including the factor two in the contrast tests. The new positive measure is used on the additional cost after performing all sign tests on the extended comparison. No price on the new columns is required. The four matrix runs of [prime_pair.py](proofs/prime_pair.py) suffice unchanged. It follows that the 73-free rows leave scaled mass strictly exceeding $H$.

For 71, the sum of the two remaining image prices is at most $.0002376038580730$, calculated entirely on the old part of the schedule. Hence the common missed set still has mass above $.000790$. All rates used on the explicit cofactors in Sections 1–3 are unchanged. Beyond the table the common $2.1$ bound includes $1/(1-.511)$.

~~~sh
python3 -B verify_all.py axes primes primes-dense omit-tail shared
~~~
