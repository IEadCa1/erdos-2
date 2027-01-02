# Charging the parity correction on the actual deficit

This is the new unrestricted $K=10001$ comparison. The earlier
[three-form pricing](../round-four/DIAGONALS.md) and
[two trit selections](DEFICIT.md#5-a-two-endpoint-selection-rule-at-10001)
are used here. The mod 12 contact estimate is a separate result.

## 1. The shared reserve

Use the notation of [SECANTS](../branch-transfer/SECANTS.md).
Write $S=2^{60}$ and give all linear entries in integer file units.
Let $y_i$ denote the actual missing fraction of an old vertex, and
$s_i$ its signed parity mean including absence, so $|s_i|\le1-y_i$.
In interval $j$ use the original truncated contacts scaled by $\rho_j$.
Let $g_{ij}$ be the incident sum of the scaled integer contacts and
let
$$
 u_i=\left\lfloor (c_i-.0003-b_i) q_i^-\right\rfloor-L_i,
       \qquad \chi_{ij}=g_{ij}-\rho_j u_i .
$$
Here $q_i^-$ and $L_i$ are the program's lower nominal weight and
the reduction from raw to adjusted first weight, both in file units.
The pressure calculation has already checked the coefficient range,
all lower nominal contacts, and $0\le L_i$. In (2) of SECANTS, before
replacing $y_i$ by its worst endpoint, one may keep the signed term
$\sum_i\chi_{ij}y_i$. The rounding is in the upper direction on the cost.

Let $d_i$ be the minimum ordinary first diagonal across the intervals,
and let $d_i+\Delta_{ij}$ be the one used in interval $j$. Both
$\Delta_{ij}$ are nonnegative. The interval-specific diagonal and
absence costs at this coordinate obey
$$
  \chi_{ij}y_i+\Delta_{ij}s_i^2
   \le \Delta_{ij}+(\chi_{ij}-\Delta_{ij})y_i .
$$
Indeed $(1-y_i)^2\le1-y_i$. The full $\Delta_{ij}$ is paid, as
before. At each positive old vertex subtract from the common reserve
slack
$$
            w_i=\max_j(\lceil\chi_{ij}\rceil-\Delta_{ij}).            \tag{1}
$$
This is enough for either interval because $y_i\ge0$. Keep negative
values in (1). On a zero-price old coordinate retain the full
positive part in its own interval. Only the old coordinates are used.
The Schur coordinate and all the later coordinates give no such
rebate. The common diagonal $d_i$ still supplies exactly its original
quadratic occupancy improvement.

This change acts on the same old assignments as the main variation
bound. Fix both sets of prices first, compute the common remainder (1),
choose the reserve interpolation and old order, and **then** use the
interval containing the true adjusted contrast. No averaging over
incompatible orderings is involved. The initial linear and quadratic
losses printed before incorporating (1) are diagnostics. The new proof
uses only the loss recomputed after (1).

## 2. A second variation bound by slicing

Use $H$ and $h$ of [DEFICIT, §§1–2](DEFICIT.md). The retained
quantity satisfies $h-U\le H\le h$. The rank reduction of
[VARIATION_REBATE](../branch-transfer/VARIATION_REBATE.md) in this
transfer is at least
$$
          k(2R\delta H-\delta^2 H^2),\qquad
          k=1409/16384,\quad \delta=.889 .
$$
Here $R$ is the original contrast cap. The earlier proof uses
$H^2\le(\sum w'_i)\sum w'_i y_i^2$, with $w'_i=q_i^-/S$.
We retain this as one option after correcting the signed slack.

The total deficit $h$ does not depend on the choice of order. Divide
$[0,60/890]$ at $.001,.002,.003,.004,.006,.009,.014,.025,.040$.
On a slice $[x,y]$ let $l=\max(0,x-U)$, $u=y$. The elementary secant
$H^2\le(l+u)H-lu$ improves the estimate whenever the price of
coordinatewise variation was large. For any $\beta\ge0$ the rank
reduction is at least
$$
   \left[k\delta(2R-\delta(l+u))-\beta\right]H
          + k\delta^2lu+\beta l .                                  \tag{2}
$$
For $\beta=0,.005,.020$, round the bracket times each $q_i^-$
down to an integer even when the bracket is negative. Add that amount
to the linear credit in the local maximization of
[OCCUPANCY, (3)](../branch-transfer/OCCUPANCY.md). Subtract the
constant in (2) from the total cost before the final upward rounding.
Use the least of the three costs in a slice and the largest across
slices. Compare this guarantee with the earlier Jensen calculation
on the same corrected slack. The smaller guarantee is valid.
[Local Lean lemmas](lean/Prices.lean) check (1), the scalar inequality
in (2) and the relevant interpolation identities.

## 3. Inputs that changed

The 43-prime block, 655 early rates, horizon .0001456, extension
.000147 and higher rank prices are those of
[round four](../round-four/retune.py). The upper parity interval
starts at $9/500$ and uses $a=123/256,\ \rho=1/64$.
The lower interval uses its original pricing with this new right
endpoint. In particular the split is checked against the **actual**
auxiliary upper endpoint. The old driver first reports its inherited
$31/64$ in the source-assembly transcript. The actual interval
parameters are printed again when the final prices are installed.

The extra integer inputs in [prices](prices) are the high interval
ordinary diagonal for each route, a list of residual link prices, the
two lists of marked prices and the high interval signed inequalities.
The lower marked list is unchanged. The upper uses 612 marked
inequalities. The 143445 signed rows consist of 129472 triples and
13973 sets of five. A sign inequality with an odd number $k$ of
signs $e_i\in\{-1,1\}$ is
$$
       (k-1)/2+\sum_{i<j} e_i e_j X_iX_j\ge0 .
$$
For point signs $X_i$ use $(\sum_i e_iX_i)^2\ge1$. Extend to signed
means in $[-1,1]$ by independent sampling. The code checks the
underlying residual laws and the exact coefficients, and rounds
their matrix insertions down in positive semidefinite order.
See [the signed compiler](../branch-transfer/proofs/signed_prices.py)
and [the optional search tool](search/README.md). No assumption of
optimality or floating-point feasibility is used.

## 4. Numerical comparison

The adjustment is included exactly once. Only the final integer
comparison uses the new prices, recomputed contacts and all six
positive-pivot checks. The entries below are rounded outwards
independently.

| Computation | Direct upper | Alternate upper |
|---|---:|---:|
| Fourth-round independent ranks | [1.0486804162401401](../round-four/logs/ranks-direct.log) | [1.0486775097919003](../round-four/logs/ranks-alternate.log) |
| Two-endpoint trit selection | [1.0486725581814696](logs/transfer-direct.log) | [1.0486696183837110](logs/transfer-alt.log) |
| Repriced parity, signed reserve and tighter trit credit | [1.0484993998255337](logs/repriced-direct.log) | [1.0484918922612141](logs/repriced-alt.log) |

On the alternate route, before the signed transfer the second
interval's possible absence fee is .0000260902754240. This fee is
moved into the shared deficit bound, whose final cost is at most
.0000060675086815. The numbers cannot be subtracted as an independent
improvement. In particular, the old price already included a
reserve cost. The final deduction is at least .0112157055006318
against the mixed gap at most .0597075977618459. There is no strict
exclusion at 10001.

The proof is a comparison conditional on the underlying analytical
reduction. The signed and trit changes share that reduction with
earlier rounds. Independent matrix checks address arithmetic only.

