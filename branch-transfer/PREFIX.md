# Keeping the actual increment until the support coefficients are positive

This note gives a replacement for the binary and ternary transfers of [TRANSPORT.md](TRANSPORT.md). The two versions may be compared independently. Their deductions may **not** be added. The notation of Sections 2–9 of the paper is used throughout.

The key step is to split the later cost into the **actual** marginal gains at different binary depths. A marginal at depth $e$ depends only on the residue modulo $2^e$. It is increasing when the odd root is enlarged by divisibility, even though a difference of two increasing functions is not generally increasing. This property pays the full signed coefficients before we upper-bound any labels.

## 1. A positive expansion on the support tree

Let $O$ be an ordered list of primes, written in increasing order below. The same argument applies to a suffix of the list. For $T\subseteq O$ give it the children $U=T\cup\{p\}$ where $p<\min T$, with $\min\varnothing=\infty$. Define

$$
 a_p=\frac1{p\prod_{q\in O,\ q\le p}(1-1/q)},\qquad
 (Ls)_T=s_T-\sum_{T\to U}a_p(s_U-s_T).
$$

For a vector $v$ of nonnegative numbers assume $v_U\ge v_T/(p-1)$ whenever $T\to U$. Then
$$
 s_T\le s'_T\quad\text{for every }T
 \quad\Longrightarrow\quad
       \sum_T(Ls)_T v_T\le\sum_T(Ls')_T v_T.\tag{1}
$$

Indeed $1+\sum_{q<p}a_q=\prod_{q<p}(1-1/q)^{-1}=(p-1)a_p$. To see the telescoping identity, subtract consecutive reciprocals of the partial products. On collecting the coefficient of $s_U$ for $p=\min U$ and $T=U\setminus\{p\}$, one obtains $a_p((p-1)v_U-v_T)\ge0$. The coefficient at the empty set is a positive multiple of $v_\varnothing$. This proves (1) regardless of the signs of the individual $(Ls)_T$.

## 2. An actual marginal per binary depth

Use $O=P\setminus\{2\}$, $W_T=Q_{O\setminus T}$ and $s_T(x)=\lambda\Pr(R_{P\setminus T}\mid x)$ as in the transport note. Here $x$ is a genuine binary coordinate. For an odd nested root $N$, let $F_e(N,x)$ include the later columns with binary depth at most $e$ and with their given binary labels satisfied. Thus $F_0(N,x)=F(N)$. Set

$$
 v_{T,e}(x)=\mathbb E[\mathbf1_{\mathrm{supp}\,N=T}
             (F_e(N,x)-F_{e-1}(N,x))],\qquad e\ge1.
$$

For fixed $x$ this vector satisfies the hypothesis of (1). Coupling the root at $U$ to the root at $T$ by adding the positive power of $p$ makes both the input through $e-1$ and the added vector at $e$ grow coordinatewise. The comparison is increasing with increasing differences. The change of the support probability gives the factor $1/(p-1)$. Also $v_{T,e}$ is constant on each residue modulo $2^e$.

The descending odd-axis argument of Section 2 in the transport note gives the upper expression
$$
 Z(x)+\sum_{e\ge1}\sum_T(Ls(x))_T v_{T,e}(x).\tag{2}
$$
In particular (2) keeps all subtractions on the actual binary labels. The isolated odd-only term $Z$ is unchanged.

Write $X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x)$ for the first-hit density of old even row $i$, with odd support $S_i$. Put $X_T=\sum_{i:S_i\cap T=\varnothing}X_i$. Since $s_T\le W_T-X_T$, (1) permits us to replace $s$ by $W-X$ inside the sum in (2). Define
$$
 d_T=\sum_{T\to U}a_p(W_U-W_T),\qquad
 k_{Ti}=1+\sum_{T\to U,\ p\in S_i}a_p .
$$
The resulting coefficient at $T$ is exactly
$$
           W_T-d_T-\sum_{i:S_i\cap T=\varnothing}k_{Ti} X_i(x).\tag{3}
$$
The coefficient in (3) can still be negative. An upper label price should not be substituted at this stage.

## 3. The capacity test depends on the lesser depth

Integrate the term with $v_{T,e}$ by first averaging (3) on each residue modulo $2^e$. The averaged density of a first hit is
$$
 \bar X_{i,e}(x)=2^{\min(e,d_i)}x_i\,
  \mathbf1_{\{x\text{ agrees with }i\text{ through }\min(e,d_i)\}} .
$$
This uses uniformity of the assignment on its old cylinder, which follows from the first-hit order by nondecreasing depth. The upper allowance on $x_i$ is $q_i=W_{S_i}/m_i$. Choose $0\le b_{Tie}\le k_{Ti}$ with
$$
 \boxed{\quad\sum_{i:S_i\cap T=\varnothing} b_{Tie}\,2^{\min(e,d_i)}q_i
                      \le W_T-d_T.\quad}\tag{4}
$$
Replacing $k$ by $b$ can only raise the integral, since $v_{T,e}\ge0$. Now the coefficient is nonnegative. Replace $v_{T,e}$ by the ordered price density $Y_{T,e}$ of the same depth. The insertion proof uses actual predecessors on the cell and maximal predecessors for the price. Since that density is constant on the same cells, the average can be removed from $X_i$ in the final integral.

Use the full prices to obtain the scalar deduction
$$
       \sum_T d_T\sum_{e\ge1}\int Y_{T,e}\,dx.\tag{5}
$$
Use any verified lower totals $f_{T,E}$ for the pair terms. In Section 9 of the paper the price of an old-later agreement through $j=\min(d_i,e)$ becomes
$$
                         2^j q_i f_{T,E} b_{Tie}.
$$
Here the old quantities are aggregated by support and depth as usual. Uniform thinning retains the label distribution. The coefficient must be constant on each group being used. The earlier contrast bound and the support inheritance links remain valid because they follow from separate necessary inequalities for the same labels.

For depth cutoff $D$, keep all depths $1,\ldots,D$ and pool larger ones. At each $T,e$ first allocate the fraction of the full prices on old depths $\le D$ allowed by (4), up to one. Then use the remaining room for old depths $>D$ if $e\le D$. For $e>D$ the old depths $>D$ are excluded, so the whole group has the same bound. In each category one common scale on $k_{Ti}$ suffices. At any fixed old depth the sums in (4) are computed by a subset sum for $T$ and one for each child. In particular the factor on arbitrarily deep old rows is only two when testing a later parity. This is where keeping the true depth of the marginal changes the estimate.

## 4. Ternary insertions at all higher misses

This part uses only the error of the insertion at 3 and the ternary-dependent pieces of earlier miss subtractions omitted in deriving (2). Use the notation $w_T(x,y),d_T(x),B_T,v_T(x,y),Y_T^x(y),Y_T^0(y),P_T^3$ of Section 5 of the transport note. The symbol $d_T$ now denotes the conditional mass there. Use $O=\{p\in P:p>3\}$ in the definition of $L$ and $a_p$.

At a miss on $p>3$, the derivation of (2) removed all columns involving smaller odd primes from the subtracted base. Before deleting the ternary columns, delete those involving primes strictly between 3 and $p$. The remaining cost difference from deleting 3 is a lower bound on the omitted difference, by monotonicity. Average over the uniform smaller coordinates except $x,y$, then record the difference at the support $T$ on which every prime from 5 through $p$ missed. The probability already in $v_T$ includes those misses. As in (2) of the transport note, dividing $1/p$ by their joint probability gives $a_p$. The total unused amount, in the $\gamma=Q/s_P$ normalization, is at least the integral of
$$
  \sum_T\left[d_T Y_T^x-w_T v_T+
      \sum_{T\to U}a_p(w_U-w_T)v_T\right]
   =\sum_T(d_T Y_T^x-(Lw)_T v_T).
$$

For fixed $x,y$, the **actual** ternary increases $v_T$ satisfy the link in (1) by exactly the increasing-differences argument of Section 2 here. Since $w_T\le d_T$, this is at least $\sum_T(d_T Y_T^x-(Ld)_T v_T)$. Put $D_T(d)=d_T-(Ld)_T\ge0$. By $0\le v_T\le Y_T^x$ and $Y_T^x\ge Y_T^0$, the resulting lower bound is
$$
        \sum_T\min(d_T,D_T(d))Y_T^0.
$$
The smaller $Y_T^0$ is independent of $x$. In particular the ternary cost left after deleting binary columns has been used only after recovering nonnegative coefficients.

Write $\bar d_T=\int d_T\,dx$, $R_T=B_T-\bar d_T\ge0$ and $P_T=P_T^3=b_{T\cup\{3\}}$. Let $C_T$ bound $\int(D_T(d)-d_T)_+dx$. The integrated deduction is at least $\sum_T P_T(D_T(\bar d)-C_T)$. To replace $\bar d$ by $B$, use a fraction $\nu_{T\cup\{3\}}$ of the ratio bound on that odd-only base term as in Section 6 of the transport note. It has slack $\nu_{T\cup\{3\}}P_T R_T$ before undoing the normalization. For each nonempty $U$ with parent $T$, it is enough to require
$$
     P_U\left(\nu_{U\cup\{3\}}+\sum_{U\to V}a_r\right)\ge a_p P_T,
                        \qquad p=\min U.\tag{6}
$$
Indeed these are the coefficients of $R_U$ in $\sum \nu P R-\sum P D(R)$. The empty coefficient is nonnegative. A fraction one is always valid by the link and the identity of Section 1. For a smaller fraction the program uses an upper numerator and a lower denominator in (6). All other fractions may be zero. Thus the following extra amount is available, after dropping the factor $\lambda/\gamma\ge1$ on a positive total:
$$
             \boxed{\left(\sum_T P_T(D_T(B)-C_T)\right)_+.}\tag{7}
$$
A summand of (7) may be negative. Use an upper endpoint for $P_T$ in such a summand. Taking a positive part separately at every support would require revisiting (6).

For the clipping bound use $U_T(x)$ from Section 5 of the transport note and write $V_{T,p}(x)$ for its part touching $p$. Unless a binary-only row already covers $x$, the same union bound as there gives
$$
  D_T(d)-d_T\le\gamma\left(U_T(x)+\sum_{T\to U}a_p V_{T,p}(x)-1\right).
$$
At a binary-only hit, the left side vanishes. Since $\gamma\le1$, the expectation of the positive part on the right, with $\gamma$ removed, is an upper bound for the clipping error. Nest the binary prefixes of the nonnegative loads, compute through depth 16, and pay the higher exponents at full mean. This is a single scalar hinge. No simultaneous nesting of different rate choices is assumed.

## 5. Computation and scope

[The implementation](proofs/prefix.py) uses exact fractions, then rounds multipliers down at scale $10^9$. It checks the factors of Section 1, positivity of $W_T-d_T$, and (4). The schedules, integer enclosures and quadratic witnesses are separate inputs. The option `--transport prefix --ternary` combines (5), the modified pair prices, (7), and the mixed old coefficients with their corresponding reserve and deterministic order.

The finite test in [prefix_tests.py](proofs/prefix_tests.py) checks the signed cancellation on the actual gains, the projection to the shorter residue, the safety of clipping and the combined ternary correction. The test includes negative coefficients before clipping. For infinite completed exponent sets, first use finite common truncations and then monotone limits for the costs. Each grouped nonnegative price is bounded by the linear first moment. A convergent subsequence of the finitely many grouped label distributions suffices for the quadratic inequalities.
