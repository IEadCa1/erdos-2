# Use the omitted pairs before clipping

The option `--transport seven-deep` retains exactly the graph and the balance constraints of [SEVEN.md](SEVEN.md). It sharpens two scalar deductions. It is useful even when no finer word laws are added to the matrix.

## 1. Where there is unused mass

Write $D$ for the last exact binary depth. On an increment at depth $e>D$, no price is retained on an old row $i$ of depth $d_i>D$. One still has the original terms
$$
               -B_{Ji}X_i(x)v_{J,e}(x)
$$
before averaging on a binary cell. Use them at this point. The coefficient multiplying $v_{J,e}$ need not be nonnegative yet. The argument will leave the usual sign test intact.

For $p=5$ take $J=T+5$ on a support $T$ missing 3, 5, 7. For $p=7$ take $J=T+7$ on a support missing 3, 5, 7, 11. Put $k_5=3/2$ and $k_7=15/8$. These are the reciprocals of the earlier odd miss probabilities. The payment is at least
$$
        k_p H(L(x)) Z,\qquad
        Z=v_{J,e}(x)-v_{T,e}(x)/(p-1)\ge0 .
$$
Here $L=\sum_i l_i X_i$ is a nonnegative load and $H$ a decreasing Lipschitz function on $[0,\infty)$. For $p=5$ use only the constant slice of the fifth transfer when $e>D$, as in [FIFTH.md, Section 5](FIFTH.md). For $p=7$ use the profile in (9) of the seventh-prime proof.

## 2. Removing part of the load

If $\ell$ bounds the Lipschitz constant, choose $\beta_i$ with
$$
      0\le\beta_i\le l_i,\qquad k_p\ell\beta_i\le B_{Ji}.
$$
Use zero unless $d_i>D$ and $i\perp J$. Let $L'=L-\sum_i\beta_i X_i$. Since $0\le Z\le v_{J,e}$,
$$
\begin{aligned}
 k_p H(L') Z
 &\le k_p H(L) Z+k_p\ell\sum_i\beta_iX_i Z\\
 &\le k_p H(L) Z+\sum_{d_i>D,\ i\perp J} B_{Ji} X_i v_{J,e}.        \tag{1}
\end{aligned}
$$
Thus we may use the lighter load for the scalar payment, discarding the original deep pairs in full. These are ordinary, pre-clipping $B_{Ji}$. No price on an old vertex of depth at most $D$ has changed.

The two applications have different hit supports, distinguished by their least prime. Each hit support determines its own miss support. They may increase the same coefficient at a miss. The sign checks of both notes still apply after the scalar payment is recomputed at each depth. In particular the seventh-prime construction continues to reserve the full original allowance at 5. Inequality (1) is a subsequent consequence of the simultaneous comparison.

## 3. The two profiles

* At 5, $H(u)=\min(d,(s-u)_+)$, with $\ell=1$. Its load is stored at scale $3\cdot10^9$. If the raw load coefficient is $b$ and the stored deep price is $B$ at scale $10^9$, replace $b$ by $(b-2B)_+$.
* At 7, $H(u)=\min(d,g(1-u)_+^2)$, with $\ell=2\sqrt{dg}$. The derivative where the function is between zero and $d$ has absolute value $2g(1-u)\le2\sqrt{dg}$. Continuity extends the estimate across the two breakpoints. Use the integer upper $\ell^+=1+\lfloor10^9\sqrt{4dg}\rfloor$ at scale $10^9$. A load coefficient stored at the same scale may be decreased by at most $\lfloor8B\cdot10^9/(15\ell^+)\rfloor$, never past zero.

The changed load is used only in conditional means at $e>D$. In particular the older assignment-dependent prices at $e\le D$ are not redeployed. The clipping arguments use the lighter load through the last exact exponent in the mean bound and the entire remaining tail above it.

[deep_tests.py](proofs/deep_tests.py) checks random nonuniform point masses, including negative original coefficients, and [Deep.lean](lean/Deep.lean) verifies the local payment and one-sided Lipschitz inequalities. Neither test is used to evaluate the numerical endpoint.


## 4. A certificate can leave part of an edge unused

The rule `--transport allocated` uses the retained matrix entries themselves. A search solution often uses only a fraction of the legal price on an edge of lesser depth two or three. That unused fraction can pay for the same Lipschitz operation as in (1). There is no change to a matrix, to a link, or to the old-row deficit charges.

Let $T_0=10^9$, $S=2^{60}$ and let $i$ and $j$ be one old and one later group. Use this step only for a hit group $j$ in the treatments of 5 and 7. As before $J$ is its support. Let $b$ denote $T_0^2 B_{Ji}$ before binary clipping, and $c\le b$ the corresponding integer after the ordinary binary capacity check, but before any extra assignment term at 5. Use $c=0$ when both depths exceed $D$. On a hit at 5 a further **nonnegative** coefficient $w$ may be present from [FIFTH.md](FIFTH.md). Keep it intact. At a 7-hit used here there is no such term. The change at the corresponding miss support is also left intact.

Let $q,f$ be the stored lower masses, integers in units of $1/S$, with $f$ at the whole binary depth group. The ordinary upper limit on the submitted off-diagonal integer is
$$
                \left\lfloor s(c/T_0^2+w)\right\rfloor,\qquad
                s=\left\lfloor q f/(2S)\right\rfloor.
$$
Use the following sufficient integer $z$ in place of $c$.
* At a pooled-away pair, two deep groups, or a pair of zero capacity use zero.
* On a retained pair of lesser depth one keep $c$. All these entries are used at full capacity.
* Else let $h$ be the requested nonnegative integer at this pair, zero if absent. For $s>0$ use $z=\min(c,\lceil hT_0^2/s\rceil)$. For $s=0$ use zero.

If $z=c$ there is no price change. Otherwise $sz/T_0^2\ge h$ or the edge is unused. The proof uses the smaller of the requested price and the original capacity on the complementary replay. The primary replay independently rejects any overdraw or missing edge. Thus the new coefficient always covers the price used by the matrices. For a later depth group containing more than one depth, the same calculation applies to each depth using that group's one common coefficient. There is only one request on their combined price.

### A smaller load and a larger sign allowance

For each true later depth $e\ge2$ reduce the original load using **only** the difference $(b-z)/T_0^2$ on the ordinary coefficient. With an integer load entry $l$ the greatest permitted reductions in the units of Section 3 are
$$
  \min(l,\lfloor 2(b-z)/T_0\rfloor) \quad\text{at 5},\qquad
  \min(l,\lfloor 8(b-z)/(15\ell^+)\rfloor) \quad\text{at 7}.
$$
The first expression uses scale $3T_0$. The second uses $T_0$ and the integer $\ell^+$ from Section 3. These are exactly the inequalities $k_p\ell\beta_i\le (b-z)/T_0^2$ from (1). The right side of (1) is now paid by this part of the full original subtraction. The ordinary price $z/T_0^2$ remains, as does $w$.

The sign check at $J$ has freed an amount
$$
     L=\sum_i 2^{\min(e,d_i)} q_i^+(c_i-z_i)/T_0^2,
$$
where the $q_i^+$ are the very same **upper** allowances used in the original check. This is a difference of two finite upper-capacity tests, not a lower bound on actual assigned mass. In particular a zeroed deep-deep price contributes nothing to $L$. If $a$ was the original scalar payment coefficient after the sign check and $\tilde a$ the certified mean of the new profile on a depth-$e$ cell, one may now use
$$
                    \max\{a,\min(\tilde a,a+L/k_p)\}.
$$
Indeed the old sign inequality had right side $K_J-k_p a$. Its left side decreased by $L$. The new right side was reduced by at most $L$. The miss coefficient can only increase. All $w$ terms at 5 keep their original bounds from the unmodified load, as does the amount reserved there for 7. Recompute each load from the full $b$ once. The earlier deep-only improvement is one alternative to this calculation, so no price is spent twice.

[allocation.py](proofs/allocation.py) computes on full masks and uses the pooled addresses only to read the actual retained prices. In [haar.py](proofs/haar.py) the prices are subsequently checked from the original capacity iterator, independent of this adjustment. The search interface may generate the same graph without supplying the final prices. The extra payment is then available only at replay. The conditional tests include nonintegral mass bounds, partially retained pairs, omitted supports and a positive overlay at the hit group.
