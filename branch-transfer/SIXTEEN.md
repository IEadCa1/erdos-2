# Variable charges at 15 and a surplus calculation at 21

This note gives the changes from [JOINT_PARITY.md](JOINT_PARITY.md) and [REVERSE_ORDER.md](REVERSE_ORDER.md) in the calculation starting at minimum 12394. All old primes are at most 43. The list is completed at this same cutoff. The prices below keep the first three individual binary levels in the forms. Old depths four through sixteen contribute to a binary-free payment. They have no new free choice of label.

## 1. A pointwise bound that avoids the clip

At every actual binary point
$$
                            \sum_i X_i(x)\le W_\varnothing.          \tag{1}
$$
Indeed old even first assignments are disjoint and contained in the event of avoiding every old odd row. The latter is independent of the binary digits and has scaled mass $W_\varnothing$. The order by increasing binary depth makes $X_i=2^{d_i}x_i\mathbf1_{C_i}$ an exact conditional density. We neither bound each $X_i$ independently in (1) nor assume conditional independence.

Use the notation $S,J=S+5,U=S+3+5,B,R,H,d,\xi,\eta_S,u,f_S,m_S$ of [BOTH.md](BOTH.md). Write $Z_J^*$ for the original allowance on the trit increments before the shift at 15. Put
$$
             h_S=Z_J^*+\eta_S+m_S,\qquad
             R_S^{\rm free}=W_U-W_\varnothing-h_S .
$$
The free amount is nonnegative on all the supports. In particular $\delta=0$ in (7) of the two-prime note. We may omit its clip and the associated extension payment. The change occurs on the actual function before decomposing the ordered densities.

On the support tree above 5, fix rates $0\le t_{S,r}\le1$ independent of all labels and zero outside $1\le r\le16$. On an edge $S\to P=S+p$ use
$$
 z_P=\sum_{\substack{S_i\perp U,\ p\in S_i}}
              t_{S,d_i}X_i,\qquad
 g_S=\sum_{S\to P}\frac{z_P}{p-1}.
$$
Set $z_\varnothing=0$. Use any rates with $g_S\le R_S^{\rm free}$ everywhere. The checker computes sufficient rates as follows. Use a rounded upper allowance $q_{i,r}^+$ for a group of depth $r$ and mass at most $q_{i,r}^+$. From depth 1 upward, charge the full height
$$
                  A_{S,r}=\sum_{S\to P}
       \sum_{\substack{i:\ S_i\perp U,\ p\in S_i}}\frac{2^r q_{i,r}^+}{p-1}
$$
until the remaining room is smaller. There take the largest fraction in billionths fitting the remaining amount, continuing with any leftover room. Check that the rates are nonincreasing, with the first three equal to one. Only the terms with positive height require a nonzero fraction. The sums are computed by subtracting two subset sums on the complements of $U$ and $U+p$.

Here is the reason no exceptional binary set is needed. The rows in $z_S$ contain the prime on the edge entering $S$. Those subtracted in $B=R_U^*$ avoid every prime of $S$. The two collections are disjoint. Thus (1) implies
$$
        B-z_S\ge W_U-W_\varnothing\ge h_S+g_S .                    \tag{2}
$$
Use (3) of the joint parity note with these $z_P$ at every binary point. One still has $\widetilde H_P-\widetilde H_S\ge z_P$ by using a fraction of the available increase on each old assignment. Take $l=m_S+g_S$. The right side of (3) in that note is at most $l$. We have $u\le\eta_S$ and $v_S\le z_S$. Consequently $l+u+v_S\le H_S$ by (2). The earlier child transfer now pays
$$
                        \sum_S(f_S+g_S) A_S.
$$
In ordering this difference, $f_S+g_S\le l$ on every support. All the scalar and additional terms use the same two ordered lists.

## 2. Putting each expense on its own side

The reserve $r_S$ from (6)–(7) of the reverse-order note must be withheld on the miss at 5. The ordinary trit coefficient there is $C_{S+3}$. On the hit we need room for exactly the uses in (2) above. For the remainder of the argument take the common amount
$$
 c'=\min\{C_{S+3}-r_S,\ B-h_S-z_S-g_S\}.                            \tag{3}
$$
Both entries are nonnegative. As in the joint parity proof, $c'+l\le B$ and $c'+l+u+v_S\le H_S$. These suffice for the chord after removing $\min(d,l)E$ and $(l-d)_+G$. Also $c'\le C_{S+3}-r_S$, which is exactly the other bound used to order the trit. In particular $r_S$ need not be charged on the 5-hit while the shift on the hit need not be charged on the miss.

The fifth-prime allowance after the chord is at least
$$
                 \frac23 c'-(B-R) .
$$
The two available affine intercepts before taking the minimum are now
$$
            W_J-W_U/3-2h_S/3,\qquad
            2(K_{S+3}-r_S)/3-W_U+W_J .                             \tag{4}
$$
For a common lower estimate take their minimum and the coefficientwise maximum of their subtracted loads. The increase obtained by changing the old intercepts to (4) is computed exactly by the function named improve in [variable_mark.py](proofs/variable_mark.py).

The contribution of $z_S+g_S$ on the hit is $2(z_S+g_S)/3$ as an additional load. For outgoing terms of depths at most three no extra load is needed. At every eligible old mask $i$ the rounded shallow miss coefficient is checked to satisfy
$$
       B_{S+3,i}^{\rm shallow}\ge
               1+\sum_{\substack{S\to S+p\\p\in S_i}}\frac1{p-1}.
$$
The original coefficient on the hit for this $i$ was one in the same units, so the maximum already covers the outgoing term. This check uses the actual rounded coefficient. For incoming terms and for deeper outgoing terms simply add their full upper loads. The eligible masks of the incoming terms need not be disjoint from $S$. They are computed by the separate incoming sum. Write $M_{S,d}$ for the resulting additional mean load **before** the factor $2/3$.

At 5 add $2M_{S,d}$ in units with denominator $3\cdot10^9\cdot2^{60}$. In the lightened estimates for unused old-later contacts subtract only the reductions already allowed by the previous affine coefficients. All additional loads are kept in full.

### The two normalized loads at 7

Use the pair of supports $T,T+7$ from [SEVEN.md](SEVEN.md). Write $s_1,s_2>0$ for the intercepts from (4) after withholding the full possible ordinary transfer at 5. The second support has no outgoing edge above 5. Its entire new load comes from the edge at 7. Each such source meets 7, avoids 3 and 5 and avoids $T$. The original normalized coefficient at $T$ is at least $2/(3s_1)$ on it. Since the new rate at $T+7$ is at most one, the following additional upper bound at each depth suffices:
$$
          \frac23\left(\frac{M_{T,d}}{s_1}
                  +(1/s_2-1/s_1)_+\,M_{T+7,d}\right).              \tag{5}
$$
Indeed if the rate is $u\le1$, the excess of $u/s_2$ over $1/s_1$ is at most $u(1/s_2-1/s_1)_+$. The old normalized load at $T+7$ vanishes on these sources. Also no price on an old mask meeting 7 could have been used to lighten the load on a 7-hit. This proves (5) for the ordinary and marked calculations. If an intercept is nonpositive use zero as before.

## 3. Separating the two payments at 7

Here use $T$ above 7, $J=T+7$, $U=J+3$. Use the notation of Sections 4–5 of the joint parity note, including the incoming shift $\delta_T$, and write
$$
       d=(D_{>7}W)_J,\quad w_J=Z_J^*+\delta_T,\quad
       Z=R-H/3-2B/15-2w_J/3,\qquad P=c_0 Z_+ .
$$
We have not yet charged the marked increase out of this amount. Since $R\le H$ the earlier coefficient $b'$ satisfies $b'\ge 3P/2$. For the marked increase take
$$
                        l=\min\{f,\tfrac32(P-d)_+\}.
$$
The earlier transfer requires only $l\le f$ and $l\le b'$. It uses $l$ on the error and the same amount on the trit rearrangement. The coefficient left on $E_0$ is at least $P-2l/3$ when $Z$ is positive, and zero is always available when $Z$ is nonpositive. Thus the ordinary price still has its complete lower bound $\min(d,P)$. Only the excess over $d$ enters the new marked price. This replaces the fixed fraction in the earlier proof.

With the new loads of Section 2 let $L_*$ be the full common normalized load, with no reductions on unpriced edges. As in (9) of the seventh-prime note, $P\ge g(1-L_*)_+^2$ with $g=3\min(s_1,s_2)z/(2W_{U+5})$, where $z$ is the intercept of $Z$. Choose $0<t\le 1-\sqrt{d/g}$ or use no gain if impossible. Then
$$
         l\ge \min\{f,\tfrac32 g t^2(1-L_*/t)_+^2\}.               \tag{6}
$$
For $L_*<t$ use $(1-L_*)^2-(1-t)^2\ge (t-L_*)^2$. The code verifies $g(1-t)^2\ge d$ after rounding. Apply the conditional estimate to (6), then telescope the cumulative joint prices as in Section 5 of the joint parity note. The positive part $P$ and $l$ depend on $x$ but not on $y$, so the same trit loss is available across the conditional calculation. The ordinary step may still use the lightened load estimate afterwards.

## 4. The base price and the actual missing fraction

At a support $S$ of the first tree let $B_e$ be the cumulative difference in (6) of the joint parity note. For one unpooled mask $i$ put
$$
       \gamma_{Si}=\sum_{\substack{S\to S+p\\p\in S_i}}1/(p-1)
$$
if $S_i\perp U$, and zero otherwise. Use the sum of the individual downward billionth endpoints. On the binary base the full-group credit at this mask and depth $d$ is bounded below by the rounded product of $B_0^-,\gamma_{Si},t_{S,d},q_{i,d}^-$. The payment on actual assigned mass needs the corresponding absence adjustment.

In the first three groups use the exact occupied fraction of the group. In the remaining group let $y_i=1-\sum_{d>3}x_{i,d}/q_{i,>3}$. By monotonicity of the rates,
$$
        \sum_{d=4}^{16}t_{S,d}x_{i,d}\ge
           \sum_{d=4}^{16}t_{S,d}q_{i,d}-t_{S,4}q_{i,>3}y_i .
$$
For each positive credit subtract the upper endpoint of the rightmost coefficient times $y_i$. The program subtracts the nominal credit from the linear reserve and takes the remaining difference as an additional penalty there. If the nominal credit rounded to zero the entire comparison may be omitted. A deep row cannot be assigned the mass of some other depth for purposes of the new gain.

There is no exceptional set in the first three parity tests. Use $p_1$ on the first marked law and aggregate depths two through 24 on the second, against depth one only. A lower endpoint for the second mass is
$$
       \left(\sum_{e=2}^{23}\frac{B_e^-}{2^{e+1}}
              +\frac{B_{24}^-}{2^{24}}-\frac{B_1^+}{4}\right)_+ .
$$
This follows by summing $2^{-e}(B_e-B_{e-1})$ before substituting endpoints. The only negative cumulative term is at one. Pay the same extension correction as in the earlier proof. These label laws use a total of 2048 coordinates. The [common error](COMMON_ERROR.md) calculation supplies an additional scalar coordinate for a different purpose.
