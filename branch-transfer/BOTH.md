# Price the columns which use 3 and 5 together

This note continues [MIXED.md](MIXED.md), [SEVEN.md](SEVEN.md) and [TRIADIC.md](TRIADIC.md). Its input is one arbitrary covering, its completed later list and the usual first assignments at the initial primes through 43. The sharp point is to compare the value of the full list with the value after removing a set of columns. A difference of marginal increments at two primes need not be increasing when another prime is adjoined. The cost of inserting a fixed **joint** set of columns does have the monotonicity needed here.

The new price is scalar once the arithmetic of the unweighted tables is known. There is a change to the protection at 5 and 7. The pre-existing binary upper charges already include the cost of that change through the replacement rule of the ternary proof. No numerical exclusion at a nearby cutoff is a premise.

## 1. One comparison on a support tree

Use an ordered list of primes and the operator of [PREFIX.md](PREFIX.md) Section 1,
$$
        (Dv)_S=\sum_{S\to S+p} a_p(v_{S+p}-v_S),\qquad L=I-D .
$$
A child $S+p$ adjoins a prime below the least in $S$. Use the $a_p$ normalized for just the given list. If a nonnegative array $A$ satisfies $(p-1)A_{S+p}\ge A_S$, then $L^\mathsf T A\ge0$.

Suppose we have nonnegative arrays $d\le H$ and $\eta$, satisfying on each edge
$$
             d_T\ge d_S,\qquad H_T-H_S\ge \eta_T-\eta_S\ge0.
$$
Write
$$
 \xi=H-d,\quad u_S=\min(\eta_S,\xi_S),\quad
 f_S=(D\eta)_S,\qquad m_S=\sum_{S\to T} a_p\eta_T .
$$
Here $p$ is the prime added on the edge to $T$. The following implication allows the loss at a child to pay for an increase requested at a parent:
$$
          \min((Dd)_S,m_S)\ge f_S-(Du)_S .                            \tag{1}
$$
Indeed $d_T-d_S\ge\eta_T-\eta_S+u_S-u_T$. If $\xi_T\le\eta_T$, this follows by replacing $\xi_S$ by its smaller value $u_S$. Otherwise the right side is nonpositive. Sum with coefficients $a_p$, then use $0\le\eta_T-u_T\le\eta_T$ on the right to justify the cap at $m_S$.

For any $0\le l_S\le m_S$,
$$
 \sum_S\big(\min((Dd)_S,l_S)+u_S\big) A_S
               \ \ge\ \sum_S\big(f_S-(m_S-l_S)\big) A_S.             \tag{2}
$$
This follows from (1) and $\sum_S(Lu)_S A_S\ge0$. Neither the sign nor the monotonicity of an individual difference $(Lu)_S$ is required.

## 2. Apply the comparison at the two old primes

Keep the real binary point $x$ and real ternary point $y$. Now the list used by $D$ consists of primes above 5. For $S$ on this list write
$$
            H_0=S+3,\qquad J=S+5,\qquad U=S+3+5.
$$
At fixed $x$ let $B_S=R_U^*$ and $R=R_J^*$ as in the fifth-prime calculation. Write $d_S(y)$ for the actual scaled survival with $J$ deleted at $x,y$. Thus $0\le d_S\le B_S$, $\bar d_S=\mathbb E_y d_S\le R$, and $d_S$ is nondecreasing with $S$.

Define $H_S(y)=B_S-Z_J(y)$ with $Z_J$ from (2) of the ternary note. Thus $d_S\le H_S$, and $0\le Z_J(y)\le Z_J^*$. This debit for the original odd trit anchors and normalization is made before the present proof. Take
$$
               \eta_S=(1-\epsilon_0)(W_U-W_{\{3,5\}}).              \tag{3}
$$
It is nonnegative. On enlarging $S$, the assignments subtracted from $W_U$ in $R_U^*$ can only decrease. The same is true of the actual odd-anchor sum in $Z_J$, leaving its one coefficient $\epsilon\le\epsilon_0$ on $W_U$. This verifies both edge inequalities of Section 1.

Use $V,Y$ for the actual and ordered 5-increases with real $y$, and $V_0,Y_0$ for the respective increases with all 3-columns deleted. All four include the support probability on the primes above 5. In particular $V\ge V_0$. Put
$$
 E=Y-V,\qquad E_0=Y_0-V_0,\qquad G=Y-Y_0 .
$$
All are nonnegative and $E\le E_0+G$. At each nested 5-root define $A_S(y)$ by taking the cost on the completed later list less the cost on the same list with precisely the columns involving **both** 3 and 5 omitted. Average over that 5-root and the larger nested coordinates with support $S$, keeping the same probabilities as in $Y$. This is a comparison of two values of the same continuation on nested inputs. Then
$$
       0\le A_S\le G_S,\qquad (p-1)A_{S+p}\ge A_S,\qquad
       V_S-V_{0,S}+E_S\ge A_S.                                      \tag{4}
$$
The subscript on $E_S$ denotes the support. The first upper bound follows by deleting the joint columns first. With them absent, the remaining cross difference on the 3- and 5-columns is nonnegative by increasing differences. For the second inequality, adjoining a prime power at $p$ increases both the starting input and the vector of joint columns. The last inequality follows from $V-V_0+E=G+E_0$. The proof does not apply a third-difference assumption to the full cost.

## 3. A simultaneous payment with the earlier proof

In the last term of (1) of the seventh-prime note set aside $(Dd)_S V_{0,S}$. Its old use, with the $R-\bar d$ term from the base at 3, is unchanged. This leaves precisely the following three nonnegative terms for the calculation at 5, with the support suppressed,
$$
            (Dd)(V-V_0) + d E + \xi G .                             \tag{5}
$$
Here the last term is the trit-increment comparison on $J$ after paying $Z_J$. In particular its multiplier is $G$ by the transpose calculation at 5. No first term of the 5 comparison has been used.

Choose
$$
       l=\min\{m,(B-Z^*_J-\eta)_+\},\qquad \Delta=m-l.
$$
Reserve $uG$, $\min(d,l)E$ and $(l-d)_+G$. This is possible since $(l-d)_+\le\xi-u$, using $Z_J\le Z_J^*$ and $u\le\eta$. Together with the first term of (5) these pay
$$
            \big(\min(Dd,l)+u\big) A .
$$
For $d\ge l$ use (4) directly. For $d<l$ first cover $\min(Dd,d)A$ and add up to $(l-d)A$. By (2) the payment, summed over supports, is at least $\sum_S(f_S-\Delta_S)A_S$.

For the remaining terms of (5) put
$$
 c=\min(B,C_{H_0}),\qquad
 c'=(c-Z_J^*-\eta-m)_+,\qquad d'=(d-l)_+ .
$$
When $c'>0$ we have $l=m$ and $\xi-u-(l-d)_+\ge(c'-d')_+$. This follows by considering $d\ge l$ and $d<l$. It is automatic for $c'=0$. The remainder is therefore at least
$$
      d'E+(c'-d')_+G\ \ge\ c'E-(c'-d')_+E_0 .                         \tag{6}
$$
This is the chord step of the ternary proof with a reduced allowance. If $c'>0$,
$$
         (c'-d')_+\le(c'+m-d)_+\le(c'+m)(1-d/B)
$$
since $c'+m\le B$. When $c'=0$ the charge on $E_0$ is zero without any division.

## 4. What is left for 5 and 7

Use the unweighted rearrangement at 3 with both 5 supports present. On a miss at 5 the coefficient available for that loss is at least $C_{H_0}$, and on a hit it is $B$. There is room for $c'$ on both. Section 5 below uses at most $l$ more on the hit. These two amounts fit since $c'+l\le B$.

As in (4)–(6) of the seventh-prime note, keep $a$ from $c'$ at each of 5 and 3 when the proof there needs it. Combine (6) with the unweighted error estimate using coefficient $c'-a$, and with $(R-\bar d)E_0$ from the old (3) in that note. The coefficient on $E_0$ is at least
$$
   \frac23(c'-a) - (c'+m)(1-\bar d/B) + R-\bar d
                   \ge \frac23(c'-a)-(B-R)
$$
in the positive case. In the zero case take $a=0$ and use the original nonnegative $V_0$ and base contributions. Thus the **only** change to the old 5 and 7 profiles is to replace $Z_J^*$ by $Z_J^*+\eta_S+m_S$ at supports $J=S+5$ with 3 missing. In particular the 7-hit protection at $S+7$ with no 5 remains unchanged. As before a positive reserve obtained from the reduced affine bound is at most $c'$. The fifth-prime graph overlay and deficit adjustments are checked again by (17) of the ternary note.

## 5. Ordering the marked difference

For the payment in Section 3 put $g=(f-\Delta)_+$ and $b=(\Delta-f)_+$. We have $g\le l$ since $f\le m$. For fixed $x$ the trit average of $A$ is a difference between two integrals on the 5-hit, as the two lists coincide on a 5-miss. Nesting the trits in the full list only increases its value by the 3-loss on this hit. It is paid with multiplier $g$ as reserved in Section 4. The restricted list may be increased at no extra cost in the subtracted part of $gA$. For $-bA$, simply use that $A$ is at most the full cost on the hit with 3 present, then nest.

For precision, on a trit miss the difference is zero after nesting but the trit was real before that operation. Write the full and restricted conditional 5-hit costs with 3 real as $V_*,V_*^0$. The base with 3 deleted is identical for both. Their differences from that base are nonnegative. Ordered insertion of just those differences bounds their integrals by the corresponding full nested 3-hits **minus** one third of the common base. This proves both the stated assertion for $gA$ and the bound by the full joint hit for $-bA$, with all support probabilities included.

Denote the full and restricted costs at $U$ after nesting 3 by $F_U(x),F_U^0(x)$. The remaining upper expression here is bounded by
$$
               (B-g+b)F_U(x)+g F_U^0(x).
$$
Both coefficients are nonnegative. In particular $g\le B$, and $C_U=B$ by the unclipped price at this support. Substitute the two binary ordered upper densities $Y_U^*,Y_U^0$ with the actual labels of the common columns. The displayed expression is at most
$$
       B Y_U^* - f(Y_U^*-Y_U^0)+\Delta Y_U^* .                        \tag{7}
$$
To verify the sign in (7), subtract the preceding expression with its ordered densities. The difference is $(f-g)Y_U^0\ge0$. At integration the two ordered totals are the values at completely nested roots. Adding eligible columns increases the difference of totals if both the common input and the added vector increase, by increasing differences. Extension beyond the finite table also has increasing increments by the continuation argument.

## 6. Bounding the loss of the clip

The pointwise upper bound on $\Delta$ is $m$. At a real binary point write $B=W_U-X$ with $X$ the sum of all old even assignments whose odd supports avoid $U$. Then
$$
      \Delta=m-\min\{m,(W_U-Z_J^*-\eta-X)_+\}.
$$
For the base and the first three binary levels, bound its mean on any such cell by the complement of the clipped-mean estimate of [FIFTH.md](FIFTH.md) Section 4. Use 20 explicit depths and the entire geometric tail. Multiply by the appropriate upper mass of the full ordered increment. The unweighted extension to two billion is charged once at the largest such conditional rate.

For deeper increments, deleting from $X$ the terms of depth greater than three makes $\Delta=0$ by the pointwise height test in the program. The displayed clipping function is 1-Lipschitz in $X$. Thus the loss on these increments is at most the full cost of those deleted assignments against them. The original coefficient is one for all those pairs on $U$. They have both depths greater than three, and have been entirely omitted by the three-level binary comparison. The residual-load improvements for 5 and 7 use supports missing 3. They do not use these particular pairs.

The program [joint_mark.py](proofs/joint_mark.py) checks the conditions and computes the lower and upper sums. The upper table omitting multiples of 15 uses the chain comparison of [CHAINS.md](CHAINS.md) with the same later continuation and the original root probabilities. The omission takes place only in this second term of a difference. Nothing is assumed about which original moduli the putative cover contains.
