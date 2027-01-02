# Paying for the same two old moduli on the binary and ternary axes

## 1. Reduction and change from the previous certificate

Assume a finite covering by residue classes of distinct moduli, all at
least the test cutoff $K$. This argument uses the order and the finite
and tail comparisons of [the third-round manuscript](../../branch-transfer/output/pdf/Residue-contrasts.pdf).
The relevant reductions are also given in [MIXED](../../branch-transfer/MIXED.md),
[DEEPER](../../branch-transfer/DEEPER.md),
[FIRST_POWER](../../branch-transfer/FIRST_POWER.md),
[FULL_INHERITANCE](../../branch-transfer/FULL_INHERITANCE.md) and
[VARIATION_REBATE](../../branch-transfer/VARIATION_REBATE.md).
We give the additional argument required for the new ledger.

The new charge concerns two earlier-block rows **both** divisible by
six. They can intersect on both of the first digits. Their common
binary digit alone does not force the charge, and neither does their
common ternary digit alone. The comparison needs only the two
marginals of the same assignments. A cost for disagreement is retained
in the parity forms. Its unused part pays for the shortfall of the
corresponding ternary products. A second coupling prices a signed
part of the ternary vacancy on the binary deficit of the same population.

Let the initial primes be those through 43. $O$ denotes the odd ones
and $A=O\setminus\{3\}$. As in [JOINT](../../branch-transfer/JOINT.md),
use $\lambda=Q_O/s_O$ and $\theta=\lambda s_A/Q_A$. On avoiding the
$A$-only rows, assign first to the old odd rows involving 3, in increasing
ternary depth, then to old even rows in increasing binary depth.
Use the old rate order for ties within each depth. The quantities
$s_I$ denote actual avoidance probabilities, and $Q_I$ are the verified
avoidance polynomials. In particular $0<\theta\le1$.

For an even row $i$ of modulus $m_i$ let $S_i$ be its odd support,
$W_i=Q_{O\setminus S_i}$, $Q_i=W_i/m_i$, $x_i$ its assigned scaled
mass, $y_i=1-x_i/Q_i$. A missing row has $x_i=0$. On a fixed binary
word, a preceding even assignment of binary depth $d_i$ has density
$2^{d_i}x_i$ on its cylinder. No preceding row in this order examines
higher binary digits. An odd assignment is independent of the binary
word. These facts are used **before** pooling.

## 2. A new simultaneous price at one target

Let $j$ be a present even target meeting 3. Keep the earlier disjoint
even set of [OCCUPANCY](../../branch-transfer/OCCUPANCY.md) and the
earlier odd set of DEEPER. In addition admit an earlier even row $i$
meeting 3 when

* $S_i\setminus\{3\}$ and $S_j\setminus\{3\}$ are disjoint,
* the lesser binary depth is one, and the lesser ternary depth is one,
* the two parities and the two first ternary digits agree.

The two depth-one conditions may be supplied by different rows.
The earlier even row necessarily has binary depth one. Every row in
the new set is outside both earlier sets.

Fix the binary cylinder of $j$ and overwrite the odd digits of $j$,
preserving all other digits as in
[PROJECTION](../../branch-transfer/PROJECTION.md), Sections 1–2.
The new assignments lie in avoidance of the old $A$-only rows off
$S_j$. A hit of $i$ survives the overwrite. When $i$ reads more trits
than $j$, its higher trits were left in place. All three sets of
assignments are disjoint on the input side. We use the whole-lattice
projection, with no factor of three for the trit match.

Write $H_j$ for the disjoint even charge, $I_j$ for the eligible earlier
odd rows, and $B_j$ for the new set just specified. The old inequality
therefore strengthens to
$$
 y_j\ge (1-\theta)+H_j+
        \frac{1}{W_j}\left(\sum_{i\in I_j}x_i+2\sum_{i\in B_j}x_i\right).
                                                                    \tag{1}
$$
For the normalization term use $\lambda s_{O\setminus S_j}\le\theta W_j$
as in DEEPER. If $u_j$ is the unreserved rate and $b_j$ the reserve,
multiply (1) by $u_j x_j$ using
$$
 (u_j+b_j)Q_j y_j=u_j x_j y_j+b_j Q_j y_j+u_j Q_j y_j^2.
$$
The absent-row version holds with all prices multiplied by $x_j$
equal to zero. The ordinary square and reserve stay available.

For any admitted pair with matching masks in the sense of Section 2,
the resulting resource is at least
$$
       2\gamma x_i x_j\,1_{\rm same\ parity}\,1_{\rm same\ trit},
       \qquad \gamma\le u_j/W_j.                                    \tag{2}
$$
Here an indicator can be zero. At a tie require the lower rate for
either orientation. At different depths use the rate at the strictly
deeper binary target. The bound is imposed on the **whole interval**
of the old reserve interpolation. No ordering is chosen after observing
the parity contrast.

## 3. Splitting the old vertices

Use masks $s,t$ on $A$. The old eight ternary indices are described
in [LAYERED_TRIT](../../branch-transfer/LAYERED_TRIT.md).
Where a split is used, old class 3 (one trit) is divided into 8
(one binary digit) and the remaining 3 (more binary digits). Class 4
(more trits) similarly gives 9 and the remaining 4. The reciprocal
mass at both valuations one, before the cutoff subtraction, is
$$
                   \frac1{6\prod_{p\in s}(p-1)}.
$$
Subtract all short moduli with those exact valuations. Subtract
the result from the old mass of binary depth one to obtain the part
with more trits. Multiply each amount by the corresponding $W$.
[paired_even.py](core/paired_even.py) checks the split and preserves
the total allowance even if some split vertices receive no capacity.

A coarse pair key keeps both masks and whether each binary depth is
one or larger. A retained pair must have one shallow binary side and
one shallow ternary side. It must be split at both masks. Its rate is
bounded as in (2). The separate old odd to even prices can use a higher
rate on the **remaining** binary-deep part at split masks. The verifier
calculates the minimum available rate over those deeper targets and
protects it against every reserve increase. Unsplit masks keep the
original guard.

## 4. Two marginal tests and a shared shortfall

For each actual pair use the pointwise inequality
$$
             1_{\rm both}\ge1_{\rm same\ trit}-1_{\rm opposite\ parity}.
                                                                    \tag{3}
$$
The two factors can be correlated arbitrarily. The product sums are
over the original assigned masses. In particular (3) does not multiply
two collision probabilities.

Use physical mass units here. At a ternary vertex $i$ let $Q_i$ now
denote its full allowance after grouping, $X_i\le Q_i$ its assigned
mass, $C_i$ its matrix capacity, and $X'_i=\min(C_i,X_i)$.
The old masses are trimmed to capacity and are kept in the final scaling
of the later colors. This is the convention of FULL_INHERITANCE. Write
$m_i=X'_i/C_i$ and $z_i$ for its trit vector normalized by $C_i$.
The three simplex vectors have squared norm one and pairwise inner
product $-1/2$. The same-trit contribution on trimmed masses, charged
at a selected $h_{ij}\le 2\gamma C_i C_j/3$, is
$$
               h_{ij}(m_i m_j+2 z_i\cdot z_j).                     \tag{4}
$$
Trimming and lowering this price are valid by nonnegativity. Within
one coarse key take $\gamma$ to be the maximum needed across its
ternary subpairs, rounded up. Charge the opposite-parity part of (3)
once on the entire key. In particular the maximum is taken **before**
summing the charges for the binary depth groups of this key.

For binary vertices $a,b$ of that key write $Q_a,Q_b$ for the binary
allowances, $X_a,X_b$ for the assigned masses, $p_a=X_a/Q_a$ and
$z'_a$ for the signed parity mass divided by $Q_a$. The unrounded
opposite-parity debit is
$$
             \gamma Q_aQ_b(p_a p_b-z'_a z'_b).
$$
Use the larger debit $\gamma Q_aQ_b(1-z'_a z'_b)$ in the binary
matrix. This frees $\gamma(Q_aQ_b-X_aX_b)$ beyond the required debit.
Its sum over the key is the same whether expanded into the disjoint
binary or ternary subgroups. This equality just distributes the product
of the **two full coarse populations**. Unused trit subpairs leave
nonnegative slack.

The extra amount pays for replacing $m_i m_j$ by 1 in (4), apart from
the static charge
$$
 h_{ij}\left(1-\frac{\min(C_i,Q_i)\min(C_j,Q_j)}{C_i C_j}\right).
$$
Indeed
$$
 \min(C_i,Q_i)\min(C_j,Q_j)-X'_iX'_j\le Q_iQ_j-X_iX_j .
$$
Expand the difference of products and use that clipping reduces each
nonnegative increment. Multiply by $h_{ij}/(C_iC_j)\le2\gamma/3$.
Thus these paired trit prices do not enter the ordinary incident
vacancy sums. This argument also covers cells with zero assigned mass.

In integer units $S=2^{60}$, for $a_i=S C_i$ and integer price $h$,
the rate numerator is $\lceil 3hS^2/(2a_i a_j)\rceil$. Rounding the
maximum upward has a safe direction. For each corresponding binary
pair add the ceiling of this numerator times
$(\lfloor S Q_a\rfloor+1)(\lfloor S Q_b\rfloor+1)/(2S^2)$ to its
off-diagonal and charge twice this amount as a constant. The term
multiplies $z'_a z'_b-1\le0$. The static fee in the preceding display
is rounded up using rounded-down allowances.

## 5. Signed vacancy prices

After all trit link and cut fees the coefficient of the vacancy
$t_i=(C_i-X_i)_+/C_i$ on an old even vertex is $e_i$, in cost units.
For any real $\sigma_i$,
$$
 e_i t_i\le (e_i-\sigma_i C_i)_+ + \sigma_i(Q_i-X_i)
       +(\sigma_i)_+(C_i-Q_i)_+ +(-\sigma_i)_+(Q_i-C_i)_+.         \tag{5}
$$
Use $0\le t_i\le1$ on the first term and compare
$C_i t_i=(C_i-X_i)_+$ with $Q_i-X_i$ on the second. This proves (5)
including negative prices. The selected $\sigma_i$ is the ratio
$e_i/C_i$ clipped to $[-0.004,0.009]$, in consistent physical units.
The two overhangs use respectively a lower and an upper enclosure
of $Q_i$.

At a binary vertex use the larger of its two possible ternary prices.
Use zero for an unpriced part. Each difference $Q_i-X_i$ is nonnegative.
After expansion into the common underlying rows this bounds the total
signed term in (5) by the sum of the binary charges. Round a positive
coefficient against the upper allowance, a negative one against the
lower allowance. Subtract these charges from the linear reserve slack.
**Only** the recomputed joint variation and reserve loss is used in
this mode. An older unadjusted loss need not be valid for this purpose.

The preliminary mixed comparison checks $G\le0.0116$ and a minimum
even coefficient of $0.895$. Thus the total even deficit is at most
$h=116/8950$. In the alternative of large normalization loss the new
ternary proof is not required. The extra binary mismatch term is
nonpositive and the signed vacancy adjustment could help by at most
$0.004h$. Subtract that much from the large-loss alternative before
taking the minimum.

## 6. Rate and horizon checks

Keep the assignment coefficient $\gamma_t$ protected on every even
target meeting 3, including pooled targets. If $E_t$ is their total
allowance at mask $t$ and $w_t=\gamma_t W_{t+3}$, then
$$
       \sum_j u_j x_j\ge \sum_t E_t w_t - h\max_t w_t .
$$
The program verifies at least 0.0787 this way. This lower bound replaces
the coarser product of separate minima in DEEPER. The old-odd deficit
rate is 0.616. The reservations at the two odd valuations of 3 are
0.130 and 0.035. The test
$3L_0+\eta-U_o+0.0787\ge0.616W_{\{3\}}$ is performed on the current
weights with $L_0=0.21904$ and $\eta=0.00665$. In the joint demand
calculation the preliminary even deficit bound is also $116/8950$.

The comparison retains the 43 prime block and original schedule, the
finite table through 1,500,000, the extension through two billion and
the infinite remainder estimate. Every fresh route recomputes the old
mass polynomials, finite tables including the two marked exclusions,
capacities, clipping and ordering costs. All six positive-pivot tests
are compulsory. The source tree used by a run can be inspected with
`--sources`. The code only prints a strict exclusion after a rational
comparison and all six checks.

[Charges.lean](../lean/Charges.lean) proves local rational inequalities
used in Sections 2, 4 and 5. The inference from an arbitrary covering
to the comparison is a mathematical argument that still needs
independent review.

