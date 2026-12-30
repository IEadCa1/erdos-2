# Two marked differences, with parity retained on one of them

We extend [BOTH.md](BOTH.md) using the actual first assignments on binary cylinders. The new prices have two sources.

* For the columns containing 3 and 5, deletion of one further prime frees an identifiable set of assigned old rows. Their binary labels are still known. We compare them with two new parity laws on the marked columns.
* On a miss at 5 there is a separate increment from the columns containing 3 and 7. We retain this price even while paying for the unmarked increment at 7.

Throughout, use the same completed later function with all old coordinates real until their stated rearrangements. At the end extend finite truncations by the first-moment bound. The hypotheses on the later function are monotonicity and increasing differences, as in [CONTINUATION.md](CONTINUATION.md). The two sets of marked columns in this note are disjoint. The following proof also separates their payments from those on the ordinary columns.

## 1. Extra increments on a good binary point

Fix $x,y$ and the supports $S$ above 5. Use $J=S+5$, $U=S+3+5$ and the notation $B,R,d,H,\eta,\xi,u,f,m,V,V_0,G,E,E_0,A$ of the two-prime argument. Thus $H=B-Z_J(y)$ and $u=\min(\eta,H-d)$. Set
$$
   \widetilde H=H-\eta,\qquad \widetilde d=d-\eta+u,\qquad
   \widetilde\xi=\widetilde H-\widetilde d=\xi-u .
$$
The edge proof of (1) in that argument gives $\widetilde d_P\ge\widetilde d_S$ on every edge $S\to P=S+p$. In addition the increase of $\widetilde H$ pays at least
$$
       X_{S,p}(x)=\sum_{\substack{i:\ 1\le d_i\le3,\ S_i\perp U\\p\in S_i}}
                            X_i(x),
       \qquad X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x).                  \tag{1}
$$
Indeed each such old assignment is subtracted from $B_S$ and disappears in $B_P$. The increase of $W_U$ after the normalization debit has already paid for $\eta_P-\eta_S$. The odd-anchor part of $Z_J$ can only decrease.

There is one incoming edge at each nonempty $P$. Let $z_P^*$ bound (1) using $2^{d_i}q_i$ with no labels. Use zero at the root. Put
$$
  M_S=\sum_{S\to P=S+p}z_P^*/(p-1),\qquad
  H_*=\max_S(Z_J^*+\eta_S+m_S+z_S^*+M_S).
$$
Use an upper endpoint for $H_*$. Call $x$ good if
$$
                    \sum_{i:S_i\cap\{3,5\}=\varnothing} X_i(x)
                       \le W_{\{3,5\}}-H_* .                         \tag{2}
$$
The sum is on even assignments of **all** depths. On a good $x$ put $z_P=X_{S,p}(x)$ and otherwise put $z_P=0$ on the whole tree. Let
$$
       v_P=\min(z_P,\widetilde\xi_P),\qquad
       g_S(x)=\sum_{S\to P=S+p}z_P/(p-1).
$$
We have $\widetilde d_P-\widetilde d_S\ge z_P-v_P$. Use the increase of $\widetilde H$ if $v_P<z_P$ and monotonicity otherwise. Since $(p-1)a_p\ge1$,
$$
       (Dd)_S\ge f_S-(Du)_S+
                       \sum_{S\to P=S+p}(z_P-v_P)/(p-1).             \tag{3}
$$

## 2. Accounting at the two ends of each edge

Use $l=m+M$ on good $x$, and the original $l=\min(m,(B-Z_J^*-\eta)_+)$ on bad $x$. On good points (2) gives $B-Z_J^*-\eta-z_S^*\ge m+M$. In either case $l+u+v\le H$ when $l>0$. In (5) of the two-prime proof reserve
$$
           (u+v)G+\min(d,l)E+(l-d)_+G.
$$
There is enough coefficient on $G$ since $u+v\le\xi$ always and $(l-d)_+\le\xi-u-v$. Together with $(Dd)(V-V_0)$ these terms pay at least $(\min(Dd,l)+u+v)A$, by (4) there. On good points the right side of (3) is at most $m+M$. On other points its extra sum vanishes and the loss of the cap is at most the original $\Delta=m-l$. In the latter definition of $\Delta$ keep its original formula also at good points, where it is zero.

When summing in $S$, each incoming debit $v_P A_S/(p-1)$ is paid by $v_P A_P$. A child pays once. The original $u$ terms still contribute the nonnegative transpose. The combined payment is therefore at least
$$
                       \sum_S(f_S-\Delta_S+g_S(x)) A_S(y).          \tag{4}
$$
In particular, the coefficient on the extra payment has no dependence on $y$.

For the unspent rearrangement terms at 5 and 3 use
$$
       c'=\big(\min(B,C_{S+3})-Z_J^*-\eta-m-z_S^*-M\big)_+ .
$$
If $c'>0$ then $c'+l\le B$ and $c'+l+u+v\le H$. With $d'=(d-l)_+$ the same remainder as in (6) of the two-prime proof pays
$$
              c'E-(c'-d')_+ E_0,\qquad
              (c'-d')_+\le(c'+l)(1-d/B).
$$
The inequalities follow directly for $d<l$ and $d\ge l$. If $c'=0$ there is no debit. Thus in the affine profiles use the new allowance $Z_J^*+\eta+m+z_S^*+M$ also on bad points. The old proof, including its reserve $a$ for 7, goes through with this smaller intercept. In particular $a\le c'$.

In Section 5 of the two-prime proof the multiplier of the positive part before nesting the trit is now $(f-\Delta)_++g$. It is at most $l$. In the binary upper bound we may therefore subtract additionally
$$
                          g_S(x)\big(Y_U^*(x)-Y_U^0(x)\big).          \tag{5}
$$
Here the superscript 0 deletes later columns divisible by 15. Both coefficients used before replacing actual costs by ordered binary densities are nonnegative. The negative part $(\Delta-f)_+$ and its depth losses are unchanged.

## 3. Parity on the marked columns

Order the binary columns by depth, breaking ties by a single fixed order in the two lists. On a retained column its insertion price on the full list is at least the price on the restricted list, by increasing differences on the common input. An omitted column contributes its full price. The difference $Y_U^*-Y_U^0$ is therefore a sum of nonnegative densities, constant on the cylinder of each column. Reordering with unrelated tie choices would not justify this pointwise assertion.

Write $B_e$ for the difference of the two fully nested costs with the binary exponent fixed at $e$. Include the original odd support probability of $U$, with no binary probability yet. Then the marked base has mass $B_0$ and the binary columns of depth $e\ge1$ have mass
$$
                          p_e=2^{-e}(B_e-B_{e-1}).                   \tag{6}
$$
Let $F_e(I)$ use just the full table at support $I$. In terms of endpoint bounds on this table and the upper chain comparison $F_e^0(U)^+$,
$$
 \begin{aligned}
 B_e^-&=\max(0,F_e(U)^--F_e^0(U)^+),\\
 B_e^+&=F_e(U)^+-F_e(S+5)^-/2-F_e(S+3)^-/4+F_e(S)^+/8 .
 \end{aligned}                                                       \tag{7}
$$
Indeed on the list with joint columns removed, the increase on the 3-only columns is no smaller with the 5-only columns already inserted. This bounds the restricted value below by the sum of the two one-deletion values less the double-deletion value. The denominators account for the ratios of hit to miss probabilities. Formula (6) can now use $\max(0,B_e^--B_{e-1}^+)$ for the difference.


Bound the total mean of the assignment terms in (2) of depth $i$ by $Q_i^+$, with an extra bucket after 20. For each $3\le d\le20$ for which the denominator is positive, the measure of the bad set is at most
$$
       L_d=\frac{\sum_{i>d}Q_i^+}
         {W_{\{3,5\}}-H_*-\sum_{i\le d}2^iQ_i^+}.
$$
Use $L=\min(1,\min L_d)$. On any cylinder of length $h$ at least $b_h=(1-2^h L)_+$ of the conditional mass is good. On an intersection of two compatible cylinders take their **larger** depth here.

The base in (5) thus pays $b_d B_0$ per unit of an eligible assignment of depth $d$, times its factor $1/(p-1)$. For a pair with lesser depth one the product of the two cylinder densities integrates to twice the product of their masses on parity agreement. Use the following two labels per support $S$ with a child. There are 1024 such supports, all missing 7.

| Label | Later mass to retain | Eligible old depth | Remaining good factor |
|---|---|---|---|
| First | $p_1$ | 1, 2 or 3 | $b_d$ |
| Second | $\sum_{e=2}^{12} b_e p_e$ | 1 | 1 |

At each label normalize the retained mass to a probability law on its parity. Use arbitrary signs on a zero law, since its charged edges have zero price. This is one law for every incident old vertex. For an old group of occupied fraction $a_i$ with unnormalized parity mean $s_i$, and a marked law of mean $z$, the payment in units of the product of the nominal masses is $a_i+s_i z$. The constant on the edge is twice its symmetric matrix entry. The absence $1-a_i$ is paid from the old group's deficit in the same manner as an existing old-later price. Base credits have the same absence correction. All new diagonals cost their full amounts and have zero weight in the balance vector. They appear only in the first main form.

The lower bounds in (7) use the finite tables. When extending the horizon, $B_e$ increases by at most the increase $D_e$ of the full value, by monotonicity of the two costs and of the insertion difference. In (6) only the preceding term can decrease the lower bound. Summing the possible shortfalls gives
$$
                    \sum_{e\ge1}2^{-e}D_{e-1}
                 = \sum_{j\ge0}2^{-j-1}D_j .
$$
Summed over supports this is at most $.000145$. Even on perfect parity agreement, the loss is at most twice this number times the largest sum, at one support, of the retained old allowances times their rates $1/(p-1)$. Use the actual extended laws even when the corresponding nominal mass was overestimated, and charge this error in full. Thus no monotonicity of a difference of the two successive $B_e$ is assumed across horizons.

## 4. The other source at 7

Here $S$ runs over primes strictly above 7, $J=S+7$, $U=J+3$. Keep 5 absent in the marked comparison. We use the notation of [SEVEN.md](SEVEN.md), Sections 1–5. Write $R=R_J^*$, $H=R_U^*$, $B=R_{U+5}^*$, $r(y)=\mathbb E_z d(y,z)$. Use the reduced reserve $a$ obtained in Section 2 above at both supports $S,J$. Put $c_0=a/B$ if $B>0$ and zero otherwise. The previous proof has retained
$$
 \begin{aligned}
 &h(y)E_3(y)+\xi(y)G_3(y), \quad
       h=c_0(r-B/5)_+,\quad \xi=H-Z_J(y)-r,\\
 &4aS_3/5,\qquad (R-\bar r)E_0,\qquad (D_{>7}R)_J V_0 .
 \end{aligned}
$$
In addition it left unused at least $(Dr)(V_3-V_0)$. Indeed (1) of that note supplies $(Dd)V_5$. Only its $V_0$ part was used in (3) there. Use $V_5\ge V_3$ and average over the coordinate at 5.

For an edge $S\to P=S+p$ set
$$
   \delta_P=(1-\epsilon_0)(W_{P+7+3}-W_U),
   \qquad f_S=\sum_{S\to P=S+p}\delta_P/(p-1).
$$
Put $\delta_\varnothing=0$. The increase of $H-Z_J$ along the edge is at least $\delta_P$. Set $v_P=\min(\delta_P,\xi_P)$. Then $r_P-r_S\ge\delta_P-v_P$. Use a joint difference $A_S(y)$ formed at 7 in the same way as at 5, this time with both lists omitting all columns at 5 and with the second list also omitting multiples of 21. As before
$$
            A\le G_3,\qquad A\le V_3-V_0+E_3,\qquad
            (p-1)A_P\ge A_S .
$$
Consequently for any $0\le l_S\le f_S$ the sum of $(Dr)(V_3-V_0)+vG_3+l_SE_3$ pays at least $\sum_S l_S A_S$. To check this use the available $\min(Dr,l_S)$ units of the first term. The deficiency is at most $\sum_{S\to P}v_P/(p-1)$ and is covered by the child terms.

Define
$$
 b'=c_0(H-Z_J^*-\delta_S-B/5)_+,\quad
 l=\min(f,\theta b'),\qquad \theta=1/25 .
$$
The coefficient $b'$ is at most $4a/5$. Put $h'=\min(h,b')$. When $b'>h$ the difference is at most $c_0(H-Z_J^*-\delta_S-r)$, so it is bounded by both $\xi-v$ and $c_0(H-r)$. Thus
$$
                  hE_3+(\xi-v)G_3\ge b'E_3-c_0(H-r)E_0 .
$$
Take $lE_3$ from this expression and use $lS_3$ to order the corresponding joint difference at 3. Apply the unweighted rearrangement bound (4) in the seventh-prime note with multiplier $b'-l$. After adding $(R-\bar r)E_0$, the coefficient obtained on $E_0$ is at least
$$
                   c_0(R-H/3-2B/15-2w_J/3),
 \quad w_J=Z_J^*+\delta_S+\mathbf1_{f>0}\theta W_U .                 \tag{8}
$$
This follows by $l\le\theta b'\le\theta c_0 W_U$ when $f>0$ and $R\ge\bar r$. We can use zero if (8) is negative. In fact the selected marked payment can be switched off at those $x,S$ with no loss to its lower profile below. The incoming $vG_3$ must still be retained when switching it off. The other unused terms on this support are nonnegative before the chord calculation.

## 5. Turn this last payment into table entries

Let $s_1,s_2$ be the reduced positive intercepts at 5 on $S,J$, with the full amount of the unmarked fifth-prime coefficient withheld. Let $z=W_J-W_U/3-2W_{U+5}/15-2w_J/3$. Skip a support when any of these numbers is nonpositive. Use the maximum normalized load $L_*$ of Section 6 of the seventh-prime note for the three new intercepts. Keep the full loads at all depths in this part of the argument. Since $R\le H$,
$$
  b'\ge\frac32 c_0\,(R-H/3-2B/15-2w_J/3)_+,\qquad
  l\ge\min\{f,g(1-L_*)_+^2\},\qquad
  g=\frac{9\theta\min(s_1,s_2)z}{4W_{U+5}}.
$$
This follows by $a\ge\frac32\min(s_1,s_2)(1-L_*)_+$. The lower profile vanishes wherever the positive-part argument is nonpositive, as required in Section 4.

A miss at 5 has probability $4/5$, so the charged coefficient on the difference at $U$ is $5l/4$. It fits since $5l/4\le a\le C_U$. This price is applied to the two ordered binary densities at their true labels, just as in Section 2. For each binary depth $e\le16$ let $h_e$ bound the conditional mean of $l$ from below by (10) of the seventh-prime note. The code checks $h_0\ge\cdots\ge h_{16}\ge h_{17}=0$. For the difference $B_e$ on the two lists with 5 absent use
$$
 \frac54\sum_{e=0}^{16}\frac{h_e}{2^e}(B_e-B_{e-1})
       =\frac54\sum_{e=0}^{16}\frac{h_e-h_{e+1}/2}{2^e}B_e,
             \qquad B_{-1}=0.
$$
Every coefficient at right is nonnegative. Apply the finite lower endpoints for the difference of the full value and the upper chain comparison excluding multiples of 21. As each $B_e$ increases with the horizon this last step has no extension debit. The earlier scalar calculation at 7 can still use its own reduced loads on supports missing 3.

## 6. Using the protected price in the first binary comparison

One can pay a worst-case bound for the reduction of a fifth-prime price as in (17) of [TRIADIC.md](TRIADIC.md). Here we recompute the binary forms. At each affected support and pair of depths take the smaller of the old and the protected fifth-prime fractions. Put the **same** fraction on the hit and the miss. Reducing a transfer leaves the sign check easier on its hit and restores the ordinary charge on its miss, as follows from (7) in [FIFTH.md](FIFTH.md). The nominal and protected base deficit rates are still compared in the conservative direction. Both the earlier contrast calculation and the final one thus afford the recomputed entries. We need no fee for a price that neither comparison uses.

The scripts [joint_parity.py](proofs/joint_parity.py), [second_pair.py](proofs/second_pair.py) and [frontier.py](proofs/frontier.py) implement the calculation. At minimum 12398 use the complete initial block and full later list from that cutoff, with no earlier deletions. Keep the same rates at the later primes. Take $L_0=.21913$, surplus $.00675$, $\epsilon_0=.0011$ and the remaining trit parameters of the calculation at 12401. New ordinary diagonal prices are supplied for all six binary forms. The 2048 new coordinates occur on the first main form only. The earlier shared words and the old group weights involve none of these coordinates.
