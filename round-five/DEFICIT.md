# A common deficit for the binary reserve and the ternary demand

Taiheng Zhou · computational research note · Erdős problem 2

These are modifications of the unrestricted comparison. All parameters in
decimal notation denote rationals. This note uses the reduction in
[MIXED](../branch-transfer/MIXED.md) and the old-row arguments in
[the fourth round](../round-four/frontier/JOINT-DEFICITS.md). It does not
use the illustrative grid, the hypothetical marker populations or a
bound on the number of rows.

## 1. What can be fixed before choosing an order

Suppose every modulus is at least $K$. Write $P$ for the primes through
43, $O=P\setminus\{2\}$, $A=O\setminus\{3\}$ and $Q=Q_P$ for the
avoidance polynomial. Complete the list of eligible old candidates, using
assignment zero for absent ones. As before, $\lambda=Q_O/s_O$ where
$s_I$ denotes actual avoidance on the initial primes in $I$. On the old
even candidates put
$$
  q_i=Q_{O\setminus S_i}/m_i,\qquad
  h=\sum_i(q_i-x_i),\qquad
  s=1-\lambda s_A/Q_A,\qquad \epsilon=.00154 .
$$
Here $x_i$ is scaled first-assignment mass and $S_i$ the odd support.
By the avoidance expansion $\sum_i q_i=Q_O-Q$. All the even first
assignments partition the old even hit after the odd rows have been
avoided, so $\sum_i x_i=\lambda(s_O-s_P)$. Both $s$ and $h$ are
independent of how ties are resolved. The individual $x_i$ can depend
on the order. The old odd deficits on 3 sum to $sQ_A$ by
[TRIADIC, (1)](../branch-transfer/TRIADIC.md).

In the integrated inequality, write $G$ for the mixed gap and $P_0$ for
the earlier deductions **including** the horizon saving. The requirement
for a cover is $P_0\le G$. At 12370 the preliminary calculation on the
full unpooled list gives $h\le .0116/.895$. At 10001 it gives
$h\le .060/.890$. These are prerequisites checked again at the two
cutoffs. The calculations use different prices.

## 2. Charging a given total deficit at 12370

Use the old vertex notation of
[OCCUPANCY, §§2–3](../branch-transfer/OCCUPANCY.md) in integer units
$S=2^{60}$. On each individually retained vertex write $q'_i$ for the
integer lower nominal weight and $y_i$ for the true fraction missing
in that group. Use $q'_i=0$ on the unpriced pooled coordinate. Define
$$
 H=\sum_i(q'_i/S)y_i,\qquad U=Q_O-Q-\sum_i q'_i/S.
$$
Then $h-U\le H\le h$ by $0\le y_i\le1$, including both rounding and
omitted masses in $U$. No invariant is claimed for $H$.

The old integer loss $L_0$ is computed **after** the signed adjustments
for the common ternary vacancies. It includes the variation rebate
of [VARIATION_REBATE](../branch-transfer/VARIATION_REBATE.md).
Take $\beta=1/100$ and run the same local reserve test again after
decreasing the signed linear slack at each old vertex by
$\lceil\beta q'_i\rceil$. Call its loss $L_\beta$. For clarity, the
maximum in the test bounds a cost. Subtracting from the slack adds
$\lceil\beta q'_i\rceil y_i$ to that cost. The original cost is therefore
at most $L_\beta/S-\beta H$ in physical units. This holds with the
interpolation chosen by the modified test. With that one interpolation,
the reserve, directional capacities and the order are fixed before
learning the true parity contrast. Both parity intervals use their common
diagonal for the reserve choice. The interval-specific charges are
unchanged.

For **every** cover we obtain
$$
 G-P_0\ \ge\ \beta(h-U)-(L_\beta-L_0)/S.                    \tag{1}
$$
Here $P_0$ is a numerical guarantee, not the realized credit on a
particular assignment. In (1) one uses only the modified proof and
cancels the two appearances of $L_0$. When $h\ge h_*=1/125$, (1) gives
an additional payment of at least
$\beta(h_*-U)-(L_\beta-L_0)/S$. The other case uses the original
interpolation. Selecting that case by $h$ is legitimate by §1. Selecting
an order on the basis of the resulting parity would require a different proof.

| 12370 | $U$ upper | $(L_\beta-L_0)/S$ upper | $h$ upper forced by (1) | Gain at and above $h_*$, lower |
|---|---:|---:|---:|---:|
| Direct | .0004971545025093 | .0000247498421915 | .0031344819530189 | .0000502786127834 |
| Alternate | .0004971545025093 | .0000247460104180 | .0028168207063922 | .0000502824445569 |

The conditional $h$ upper in this table is a diagnostic. Only the
two-branch uniform improvement is used in the final comparison.

## 3. Keeping both affine demands for the actual normalization

For $0\le s\le\epsilon$ let $d=\epsilon-s$, $\theta=1-s$,
$t=1-\epsilon$. Let $U_o$ be the nominal old mass involving 3, including
all old types. Use $L',T'$ for the already strengthened individual and
total trit requirements at the worst endpoint, **before** the loss $B$
to certificate capacities. Use the symbols $J_0,H_0,D_0$ of
[PRESSURE, §1](../branch-transfer/PRESSURE.md), with $H_0$ denoting its
miss base. Neither cutoff deletes an old row. The weaker single bound
before strengthening is
$$
 L=tQ_A/3-J_0/3-H_0-E^* .
$$
The actual individual requirement is at least
$$
 L+(\theta-t)Q_A/3+\theta D_0
       +(1-\theta)(J_0/3+H_0+L-U_o).
$$
Its slope in $\theta$ is $U_o+D_0+E^*+\epsilon Q_A/3\ge U_o$.
Thus it is at least $L'+dU_o$. The original combined test keeps
$(1-\theta)(3L'-U_o)$ from the raw increments before trimming.
Its slope is $Q_A-3L'+U_o\ge0$. Keeping the original constant part of the
combined test therefore gives $T'+d(Q_A-3L'+U_o)$. These arguments also
apply if the correction for the old base in the combined estimate has
been set to its nonnegative lower bound zero.

The requirements after the one simultaneous capacity reduction are
$$
   m_c\ge L'-B+dU_o,\qquad
   \sum_c m_c\ge T'-B+d(Q_A-3L'+U_o).                      \tag{2}
$$
This is precisely the trim of [DEMAND, §2](../branch-transfer/DEMAND.md).
Only the later entries are then scaled, using one common scaling in
each color. Indeed, any chosen floor $f>U_o$ and nonnegative surplus
$\eta$ with $f$ and $3f+\eta$ within (2) are feasible. Distribute
$\eta$ among the three available excesses. The old entries fit below
each chosen floor and no earlier old assignment is changed. The same
links hold. The variable part of the matrix fee becomes
$$
        \ell\left(\sum c_i-3f-\eta\right)+\tau\eta^2 .
$$
Here $c_i$ denote certificate capacities and $\tau=2^{-\mathrm{power}}$.
The pair and triple prices, directional terms, rounding allowances, and
the checks at 5 and 7 are unchanged.

There is another payment from [DEEPER, §2](../branch-transfer/DEEPER.md).
Let $E$ bound from below the protected weighted sum on even targets
meeting 3 and $\alpha$ the coefficient actually paid on old odd deficits.
The trit increment retained has total at least $3f+\eta-U_o$. The
two normalization terms together, after payment of $\alpha sQ_A$, leave
at least
$$
              s(3f+\eta-U_o+E-\alpha Q_A).                  \tag{3}
$$
This uses the old and later portions of the same argument. No separate
odd assignment payment is added. The stronger demand in (2) is a
constraint on the one trit matrix and does not itself issue a payment.

## 4. The small deficit branch at 12370

For $h\le h_*$ choose
$$
 f=.21904+.145d,\quad \eta=.00665,\quad \ell=.00426407,\quad
 \tau=1/8,\quad \alpha=.616.
$$
The earlier checks give (2) at $d=0$ and the code checks
$U_o\ge.145$, $Q_A-3L'+U_o\ge3(.145)$. It checks nonnegative vacancy
at the other endpoint. Write $E_i$ for the old even allowances meeting
3 and $w_i$ for their protected rates times the respective old weights,
as in [round four, §6](../round-four/frontier/JOINT-DEFICITS.md).
Use $E=\sum_i E_i w_i-h_*\max_i w_i$ in (3). The conservative
bound with the full preliminary $h$ allowance is still checked.

The vacancy improvement is $3\ell(.145)d$. Add (3) with the floor
replaced there by $.21904$. The resulting expression is affine in $s$,
so take the smaller of its two endpoints. For $s\ge\epsilon$ retain
the earlier large-loss payment with its signed vacancy guard in full.
The additional guarantee is the minimum of four quantities, namely the
two endpoints, the gap to that large alternative and the high-deficit
payment of §2. The minimum on both routes is $3\ell(.145)\epsilon$.

| Route | Baseline upper | Additional deduction lower | Final upper |
|---|---:|---:|---:|
| [Direct](logs/new-direct.log) | 1.0000016234323137 | .0000028565004930 | .9999987669318207 |
| [Alternate](logs/new-alt.log) | .9999984506516209 | .0000028565004930 | .9999955941511279 |

The matrix entries coincide with the original 12370 entries, including
the alternative parity interval. The additional deduction is used once
after paying for every form. The independent numerical routes share a
mathematical reduction.

## 5. A two-endpoint selection rule at 10001

Here $\alpha=.533$, $E=.032$, $\ell=.0038$, $\tau=1/4$. Use the
preliminary $h$ bound in §1 throughout. There is no use of (1).
For each endpoint of (2), denote its two right sides by $a,b$ and the
total vertex capacity by $C$. Choose
$$
 f=\min(a,b/3,C/3),\qquad
 \eta=\min(\ell/(2\tau),b-3f,C-3f).
$$
For interior values interpolate the **two selections** linearly.
All constraints on $f,\eta$ still hold by affinity. The vacancy gain
relative to the earlier $(.2118,.00665)$ is linear minus a convex
quadratic, so its value is at least the chord between the two endpoint
gains. In (3) one may use any uniform lower bound on $3f+\eta$ along
this chord. This gives another affine payment. Check their sum at both
ends, and also the large-loss alternative. The code checks the required
comparisons by fractions; decimal values in the logs are outward
enclosures. This calculation does not presume that $s$ has a known law.

