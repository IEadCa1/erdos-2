# Restoring the mod-four price on a deep old row

Suppose an old row has fixed low bits beginning $0,1,0$. Its residue modulo four is 2 and its residue modulo eight is also 2. A later row in residue 6 modulo eight meets the modulus-four test and fails the modulus-eight test. In a lower bound the difference matters only if both tests are tied to the **same** old assignment. We derive such a price even for deep assignments on which an earlier pointwise estimate left very little room.

There are two parts to the argument. The first is an inequality for the costs of rearranging columns. The second is a transfer that changes one coefficient for the purpose of rearranging the columns, then restores it on the original law. The raw first-digit contrast and its auxiliary estimate keep their original coefficients.

## 1. An extension by one digit with no increase in the error allowance

Use the notation and hypotheses of [REVERSE_ORDER.md](REVERSE_ORDER.md). The prefixes are low digits on a binary axis. The other axis can be a whole prime-power coordinate, here the one at 3. All columns are the same at all cutoffs, with longer columns deleted. $E_j$ is the unweighted rearrangement loss through depth $j$ and $E_\infty$ the full loss. In the weighted calculation include the same support probabilities throughout.

The useful special case of (1) there is
$$
       2^d a E_d+2^{d+1} b E_{d+1}
          \le 2^{d+1}\max(a+b,2b) E_\infty                         \tag{1}
$$
for $a,b\ge0$. This is an immediate substitution of the two weights into the maximum. Fix their underlying total $a+b=m$. Taking $b=0$ costs $2^{d+1}m$. **Every** choice $0\le b\le m/2$ costs the same. We can thus move up to half the mass one digit further. At $d=2$ this gives
$$
           4a E_2+8b E_3\le\max(8(a+b),16b)E_\infty .
$$
For instance $a=b=1/2$ costs eight. Paying the separate worst cases would cost twelve. The constant is sharp for the stated loss comparison by the equality examples in the reverse-order note. No sharpness for the final covering system bound is claimed.

Among expansions of the error using the worst conditional-mean bounds $2^j m_j$ and keeping only depths at least $d$, the preceding extent of the extension is optimal. Indeed the term at $d$ in the maximum is
$$
  2^{d+1}\sum_{j\ge d}m_j+\sum_{j>d+1}(2^j-2^{d+1})m_j.
$$
Equality at the original cost therefore forces all $m_j$ after $d+1$ to vanish. The term at $d+1$ forces $m_{d+1}\le m/2$. For a regular branching number $p>2$ the coefficient $p^{d+1}$ of the next depth already exceeds the starting cost $p^{d+1}/(p-1)$ per unit. The constancy interval in (1) is specific to binary branching with this choice of conditional bounds.

## 2. The measure to which (1) is applied

Fix a support $T$ disjoint from $3,5,7$ and write $H=T+3$. Write $Y_H,Y_T$ for the two ordered binary upper densities. Put
$$
            D_e=Y_{H,e}-Y_{T,e}/2,\qquad D_{\le j}=\sum_{e=0}^jD_e.
$$
Here depth zero means the two constant bases, and $M$ is the actual increase on adjoining the later 3-columns, averaged at the real trit coordinate. Use common binary insertions with shared tie order on the hit and the miss. Each $D_e$ is nonnegative **pointwise**. An unmarked insertion contributes at least as much on the hit after scaling by the hit-to-miss ratio $1/2$, since it has all its earlier unmarked inputs and possibly more. Additional insertions contribute nonnegative prices. We will use the marginal laws of the same $Y_{H,e}$ and $Y_{T,e}$ as in the ordinary binary prices.

Let $X_i$ denote the density of an old assignment of binary depth greater than three, with odd support disjoint from $H$. Its mass is $x_i\le q_i$. Use the convention that every expression in these densities is formed before pooling the old supports. For two nonnegative combinations $A$ and $B$ of the $X_i$ with masses bounded by $a,b$ we have
$$
  \int (A+B)M
     \ge\int (A+B)D_{\le2}+\int B D_3
              -\max(8(a+b),16b)E_\infty .                           \tag{2}
$$
Indeed replace $M$ by the restricted increase through the corresponding depth, downwards by increasing differences. The latter depends only on the low digits retained. The conditional mean of $A$ on a depth-two cell is at most $4a$, and that of $B$ on a depth-three cell at most $8b$. Apply (4) of the reverse-order note and then (1). The conditional means can be removed from the integrals of the ordered increments since these are measurable on their own depths. This proves (2) with no independence assumption on the assignments.

## 3. Exchanging a pointwise coefficient for an integrated calculation

For this support, use $K_H,B_{Hi},K_T,B_{Ti}$ of [MIXED.md](MIXED.md), and write
$$
 C_I=K_I-\sum_{i:S_i\perp I}B_{Ii}X_i \quad (I=H,T).
$$
At depths greater than three the rounded $B_{Hi}$ is a common $\alpha$. The unrounded coefficient before making the trit rearrangement safe was at least $\alpha+\delta_i$, where
$$
      0\le\delta_i\le k_{Ti}-\alpha .
$$
Take $\delta_i$ equal to the rounded-down difference on individually represented masks, and zero on pooled masks. In what follows $X=\sum_i X_i$ runs over **all** these deep disjoint masks, including those in the pool. Write $V=\sum_i\delta_iX_i$.

Choose a scalar $0\le u\le\alpha$ and use the smaller deep coefficient $\alpha-u$ on the trit hit. The two coefficients for the binary comparison become
$$
               C'_H=C_H+uX,\qquad C'_T=C_T-uX/2.                    \tag{3}
$$
The change in $C'_T$ uses the same $u$, before any downward rounding in the mixed price. The original omission on the real trit increase is now at least $(uX+V)M$. All odd-anchor and support increments in [SIXTEEN.md](SIXTEEN.md) still have their old origin. In the fifth-prime argument, (3) merely replaces the upper coefficient on the no-5 trit increment, as seen by expanding $(4C_H+B)/5$ in Section 2 of [FIFTH.md](FIFTH.md). The coefficient of the no-3 base before trit ordering is unchanged.

Choose $0\le l\le h\le1$ and put
$$
           A=(h-l)V,\qquad B=uX+lV .
$$
Write $\beta=\sum_i q_i^+$, $v=\sum_i\delta_i q_i^+$, using upper endpoints. In (2) we may take
$$
         a=(h-l)v,\qquad b=u\beta+lv .
$$
Withhold $r\ge\max(8(a+b),16b)$ from the joint rearrangement error. Apply (2). For the remaining $(1-h)VM$ use the original direct copies. For the binary base the coefficient change in (3) costs exactly $uX D_0$. For depths 1 through 3 it costs $uX D_e$ before clipping. Each is returned by (2). In particular a support in the pool cannot cause a loss of base mass by failing to get its restoration. At depths greater than three all such deep-against-deep payments were omitted on $T,H$. We may still omit them since the deep coefficients remain nonnegative, and these supports are neither of the hit supports priced by the deep and unused-pair corrections at 5 and 7.

The new base price per unit of $V$ is
$$
              P_0+h(P_1-P_0),
$$
where $P_0,P_1$ are from (5) of the reverse-order note. If the direct bound is better, the base contribution from the fraction $h$ needs care. In fact the fully nested difference $D_0$ also dominates the direct bound on $M^{[0]}$ by the trit ordering inequality at depth zero. Thus $P_1$ may indeed be the maximum in that formula. At positive depths the new payments are
$$
                   h V D_1,\qquad h V D_2,\qquad l V D_3 .           \tag{4}
$$
Any of these may be omitted separately at any individual old mask, by pointwise positivity. The restoration of $uX$ is compulsory. Its cost has already been included for all three depths.

## 4. Financing the rearrangement on both supports

We state the sign checks explicitly. Without the reserve at $H$ the trit ordering cannot be reversed. Without the one at $T$ the argument would make an unproved assertion about the error on the miss.

**On the hit.** Put $U_i^+=\sum_{d=1}^3 2^d q_{i,d}^+$, and $U^+=\sum_{i\perp H}U_i^+$. Use $b_i$ for the shallow coefficient at $H$. The ordinary pointwise lower bound is
$$
      R_1=K_H-\alpha W_\varnothing
                        -\sum_{i\perp H}(b_i-\alpha)U_i^+ .
$$
Every $b_i\ge\alpha$. Use (1) of the variable-charge note, bounding the entire assignment density by $W_\varnothing$. The changed coefficient satisfies
$$
           C'_H\ge R_1+u(W_\varnothing-U^+) .
$$
Require $0\le u\le\alpha$ and
$$
                        r\le R_1+u(W_\varnothing-U^+).                \tag{5}
$$
This is a pointwise check. In the two-prime proof use
$$
 \min\{ C'_H-r,\ B_S-h_S-z_S-g_S\}
$$
in place of (3) in the variable-charge note, in its own notation. Both entries are nonnegative. To bound the result below by the affine profiles, use $C'_H-r\ge C_H-r$. It is no longer necessary that $C_H-r$ be nonnegative. The incoming and outgoing assignments in that note have not changed. On the hit, the comparison holds back $r$ from the trit rearrangement and $r$ from the binary rearrangement. These are the first two summands of (3) in the reverse-order note.

**On the miss.** We apply this version only when 5 and 7 are absent. Both unmarked transfers can only increase the coefficient of $F_T$. No deep or unused contact at $T$ pays for a change of slope in those two transfers. On the hit at 3 we used $H$ missing both 5 and 7 as well. For each later depth $e$ take $P_{ide}$ to be a sufficient ordinary coefficient for the original retained price from old mask $i$ at depth $d$. Use the fraction before the paired fifth-prime adjustment, which only reduces the charge at $T$. The conservative choice at lesser depth one is the full pre-adjustment fraction on every live pair. Use zero on pairs not retained, including when both depths exceed three. Let
$$
      R_2=K_T-\max_e\sum_{i\perp T,d}
                              2^{\min(d,e)}q_{i,d}^+ P_{ide} .
$$
Use representative depth four for the last group on either side since at least one of the two depths is at most three on every retained pair. The sufficient coefficient at a price $k$ in off-diagonal units is capped at the original allowed coefficient. Otherwise it is at least $k$ divided by the unweighted, rounded-down integer product of the old and later prices including the factor $1/2$. This is the calculation in [allocation.py](proofs/allocation.py). The factor $2^{\min(d,e)}$ bounds the conditional mean on each later cell.

Reserve $r$ from the binary ordering at $T$. In addition to the ordinary retained coefficients allow up to half of the restoration and of the new price at each depth for its subtraction on this support. The extra upper load on a cell is at most $2^{e-1}(a+b)$ for $e=1,2$, at most $4b$ for $e=3$, and zero afterwards. Require
$$
                      r+\max(2(a+b),4b)\le R_2 .                      \tag{6}
$$
The program chooses $r\le4R_2/5$ since the maximum in (6) is at most $r/4$ by (2). Upward rounding of conditional masses is included. This finances the third summand of (3) in the reverse-order note. All three expenses multiply parts of the **same** nonnegative total difference with integral $E_\infty$.

For clarity, on one deep pair let $p$ be the original sufficient coefficient, and let $s$ be the proposed rate $\delta_i$ times $h$ or $l$, possibly set to zero. The new final coefficient $p'$ on the miss is chosen at most $p$ and at most $B_{Ti}-s/2$. Before adding the recovery, retain
$$
                         p'+(s+u)/2
$$
there. This is at most $B_{Ti}+u/2$, available by (3). It also fits (6). Adding (2) leaves exactly $p'$. At the hit the ordinary cost through these depths is retained with coefficient $\alpha-u$ before the recovery. After (2) we may use up to $\alpha+s$. Thus clipping, rearrangement and addition of the price use the **same** assignment at each point. It is not necessary that the two original requested prices were equally far from their respective caps.

## 5. One choice on every occurrence

Use $S=2^{60}$ and $D=10^9$ only for numerical scales in this section. The certificate works on the ordinary old and later vertices at depths $(>3,e)$ for $e=1,2,3$. For the corresponding pair at $I=H,T$ put
$$
           N_I=\left\lfloor\frac{q_i^- f_{I,e}^-}{2S}\right\rfloor ,
$$
where both lower endpoints in the numerator are integer price units. Let $m_H,m_T$ be the original integer entries, after intersecting the requests with their price capacities. The two proposed entries for (4) are
$$
           m_H'=m_H+\lfloor N_Hs\rfloor,\qquad
           m_T'=\min\{m_T,\lfloor N_T(B_{Ti}-s/2)\rfloor\}.          \tag{7}
$$
A zero request is allowed at either end. At the hit $m_H\le\lfloor N_H\alpha\rfloor$ before adding the new term. Formula (7) may be interpolated at **one rate for both members of the pair**, rounding the resulting entries down. For each pair use the same rate at every lower level in the expansion of agreement. Such interpolation is valid by taking the convex combination of the two valid prices. All else, including the full restoration of $uX$ and (5)–(6), still holds. This convention permits very small changes in high-depth contacts without changing the proof of the relevant capacity.

For a signed change $d$ in an entry with lesser depth $e$, change the unweighted symmetric entry by $d$ on matrices $1,\dots,e$, add $2d$ to the constant and charge $2d$ to the absence of the old endpoint. Old base credits are subject to their usual absence payment as well. Auxiliary budgets use the original entries, available in their own inequalities. Applying the change only to the main matrices is therefore essential. Neither interpolation nor omission of (4) changes the signed measure used in [COMMON_ERROR.md](COMMON_ERROR.md).

If a support has no pair of individual later vertices or contains 7 we retain just the original depth-zero rule. It uses the more restrictive sign check with the full possible seven-hit charge. The two rules act on disjoint supports. No higher-prime transfer requires the portion of the ordered losses used here.

## 6. Using the actual requests

Sections 2–5 give a two-cutoff rule. Here is the more flexible choice used in the numerical test. A transfer on a small number of pairs should require only as much as is needed for those pairs. We do not require every assignment to pay through depth three.

Let $\lambda_{i,e}\in[0,1]$ be the proposed fraction at depths $e=1,2,3$ for the old mask $i$. These fractions need not decrease with $e$. Take the backward maxima $t_{i,e}=\max_{j\ge e}\lambda_{i,j}$ for $1\le e\le3$, and $t_{i,0}=1$, $t_{i,4}=0$. Allocate $\delta_i X_i(t_{i,e}-t_{i,e+1})$ to cutoff $e$. This use of the densities is legal because each integrated comparison is linear in the source and all parts sum to the original source. Send $uX$ through depth three as before. At depth $e\ge1$ the contribution from mask $i$ is now available with fraction $t_{i,e}$, enough to pay for $\lambda_{i,e}$. This is also the least nonincreasing majorant of the three requests.

Let
$$
  v_j=\sum_i \delta_i q_i^+ t_{i,j},\quad v_0=v,\quad v_4=0 .
$$
The four masses are bounded by $m_j=v_j-v_{j+1}$ at $j=0,1,2$ and $m_3=v_3+u\beta$. Substitution into (1) of the reverse-order note with coefficients $2^j m_j$ gives precisely
$$
r\ge\max\{2v+2v_2+4v_3+8u\beta,\quad
4v_1+4v_3+8u\beta,\quad 8v_2+8u\beta,\quad16v_3+16u\beta\}.         \tag{8}
$$
At a depth-$e$ cell the extra load on the miss is at most $2^{e-1}(v_e+u\beta)$, bounded by $r/4$ by (8). Thus (6) holds with the new maximum as long as $5r\le4R_2$.

Write the four affine expressions in (8) as $x_j+u z_j$. Put $d=W_\varnothing-U^+$. When $d>16\beta$ choose the least nonnegative billionth $u$ satisfying
$$
       u\ \ge\ \max_{0\le j\le3}\frac{x_j-R_1}{d-z_j}.
$$
Take $r=\max(x_j+uz_j)$. The numerical verifier checks $u\le\alpha$, (5), (6) and an additional cap $r\le .138$. If a smaller price is needed the program may decrease the common fraction on the requested positive levels. It can keep just part of the depth-zero price and use direct copies on its complement. All four mass bounds are then recomputed for the final fractions. In the reported direct experiment at $12391$ every selected support takes its full proposed fractions.

When (7) is applied with interpolation, only the fraction $\lambda_{i,e}$ of the comparison at that pair needs the positive-depth contribution. On the rest use the original payment and the restoration through that depth. Equivalently the change of each integer entry is rounded down **as a signed quantity** after interpolation. These two choices keep the same powers, orders and labels. No probability is conditioned on which of the two interpolations will give the better numerical answer.

The code [prefix_shift.py](proofs/prefix_shift.py) uses actual conditional price ceilings, with the submitted fractions merely proposals. All unused integral terms are left in the favorable direction. The proof of the [interval comparison](SECANTS.md) keeps the original unshifted payments in a separate necessary condition.
