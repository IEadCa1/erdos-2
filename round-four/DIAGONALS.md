# How much can the matrix prices still save?

We give two lower certificates for optimization problems inside the
comparison. Each concerns a family with its other inputs fixed. Both
are paired with a positive-pivot upper certificate. The arithmetic
below uses $S=2^{60}$. Refer to
[the earlier transfer](../transfer-10001/README.md) for the original
upper functional at 10001.

## 1. A trace bound with compulsory costs

Write the emitted matrix in integer file units as
$$
        M(d)=M_0+\operatorname{diag}(d)
                     +\frac{ww^\top}{S\,2^r}.
$$
The free diagonal $d$ occupies the actual price coordinates. Some other
diagonal entries are fixed by the cuts. For an extra border coordinate,
first eliminate its pivot $S/16384$ by a Schur complement. The weight
at the border is zero. The correction is $-vv^\top/(S/16384)$ with
$v$ the column above the pivot. All reference forms are emitted before
congruence rescaling.

Take any integer matrix $Y$ with row norms at most $b$. Let $g_i$ denote
the squared norm of row $i$. Suppose a new ordinary diagonal $e$ must
pay at least $\max(e_i,f_i)$ at each coordinate and must make $M(e)$
positive semidefinite. Then
$$
 \sum_i\max(e_i,f_i)\ge
 \frac{\sum_i[d_i g_i+f_i(b^2-g_i)]-
                  \operatorname{tr}(Y^\top M(d)Y)}{b^2}.              \tag{1}
$$
Take the trace against $M(e)$ and use
$b^2\max(e_i,f_i)\ge e_i g_i+f_i(b^2-g_i)$.
This works at any witness rank. Optimality of the direction search is
irrelevant.

For the four main forms take $f_i=0$. In the first auxiliary form set
$f_i=(\mathrm{used}_i-\mathrm{available}_i)_+$ on the old coordinates
and zero elsewhere. In the simple orientation used here the gross
price and these floors are independent of the ordinary diagonals. Its
cost is **exactly** $\sum\max(e_i,f_i)$, because otherwise the unused
difference reappears in the absence correction. In the trit form the
effective floor follows from the incident sum, the inherited adjustment
and the vacancy rate times the capacity. Rounding the stored ceiling
down by one integer unit is a safe lower floor, clipped at zero.

[gram.cpp](gram.cpp) reads every edge, rejects duplicate entries,
validates the row norms and computes the signed integer traces and
border products. [diagonals.py](diagonals.py) finishes all squared
products with Python integers. The witnesses for this test have 32
columns and scale 400000. The bounds in the C++ checker use order at
most 20480, rank at most 128 and row scale below $2^{19}$. Each entry
of a row is checked first. Its inner products are below $2^{45}$ in
absolute value even before using the norm test. The edge trace uses
less than $2^{28}$ entries, each bounded by $2^{52}$, a factor two,
and inner products bounded by $2^{38}$ after the test. The separate
weighted sums fit signed 128-bit integers. The compiler is invoked
with overflow trapping.

## 2. Moving the six prices through the ledger

Fix all schedules, ordered offers, signed cuts and rank rates of one
original route. Permit all six ordinary diagonal vectors to change.
Charge a branch-specific parity diagonal only in that branch. The
coordinatewise minimum of the two parity diagonals is charged in the
common account and subtracted inside each interval, so that part cancels.
The other two main forms have external factors 2 and 4.

Let $C$ be the raw variation cap and $B_0$ the cap from common neighbors.
For an auxiliary payment $p$ before rank, the revised cap is obtained
from four iterations
$$
          B\gets\max(0,\min(B,C-p+B^2/4)).
$$
Start at $B_0$. This expression is increasing in $B\ge0$ and decreasing
in $p$. Replacing the auxiliary cost by (1) therefore gives a lower
bound on the attainable cap. The two-interval family requires the
cap to reach the splitting point. On a case $[l,u]$ the endpoint price is
$$
       \max_{t\in\{l,u\}}\{a^2 t^2+\rho(C-t)\}.                      \tag{2}
$$
This is the maximum of a convex function on the interval. Shrinking
the interval to the smallest possible upper endpoint can only lower
the charge. Take the larger of the two case costs, grant removal of
the **entire** remaining old-reserve loss, and cap any improvement in
the trit payment by the large-loss alternative. This proves the
improvement ceiling used in the first detector.

| Original schedule at 10001 | Original upper | Lower for all six diagonal choices | New auxiliary upper |
|---|---:|---:|---:|
| Direct | 1.0516657440944573 | 1.0515706787333365 | 1.0515751807932549 |
| Alternate | 1.0516644238090852 | 1.0515693990859945 | 1.0515737238210052 |

The upper on the right is obtained by [candidate.py](candidate.py).
The search included the compulsory auxiliary floor in the fixed
matrix and optimized only the remaining diagonal. The ordinary
price increased, while the absence correction went to zero.
No lower certificate depends on the fit.

## 3. Independent prices for the deeper digits

We now change the schedule, the rank coefficients and the diagonals.
The schedule file fixes 655 early entries at primes 47 through 4999.
Of them 433 differ from the original table. The verifier recomputes
the finite tables and the extension. The horizon allowance is
$0.0001456$, with $0.000147$ in the auxiliary transfers, leaving
more than $10^{-6}$ beyond the horizon allowance. The original
preliminary bounds on the mixed gap and minimum coefficient are
checked afresh. Every change is made in an isolated copy by
[retune.py](retune.py).

Let $c_2,c_3$ multiply the two deeper rank directions. Their total
coefficient is $T=c_2^2/4+c_3^2/8$. Let the separate raw-parity
border multiplier be $r>0$ with $r^2>2T$. Use the signed measure of
[COMMON_ERROR](../branch-transfer/COMMON_ERROR.md), raw variation
bound $C$, negative mass bound $N$ and rounded raw parity $x$. Use
$N'=N+128dn/S$, where $d$ is the denominator of $r$ and $n$ bounds
the number of coordinates. The two deeper energies together are at most
$$
 \frac{T}{2}\{C^2+(|x|+2N')^2\}
 \le \frac{T}{2}C^2+\frac{r^2}{4}x^2+
             \frac{2Tr^2}{r^2-2T}(N')^2 .                           \tag{3}
$$
The first step uses the sum of squared variations in the two parity
classes. For the second, put $A=T/2$, $b=r^2/4$ and expand
$((b-A)|x|-2AN')^2\ge0$. The raw square is returned by the Schur
complement in each first matrix. The joint variation and reserve
calculation must now use $T/2$ in place of $3/16$. The old fraction
$0.889$ is kept as in the transfer to 10001.

The choice is $c_2=11/16$, $c_3=21/32$, $r=151/256$ and $T=1409/8192$.
The second parity interval has positive rank rate $31/64$. The first
keeps $19/16$. The $9/8$ in the intermediate account is a placeholder
whose square is subtracted before adding (2). The local rational
inequalities are checked in [Charges.lean](lean/Charges.lean).

| Schedule and rank comparison | Direct | Alternate |
|---|---:|---:|
| New schedule, old rank rates and refitted diagonals | 1.0515217412786876 | 1.0515203075213699 |
| New schedule, separate rates and refitted diagonals | 1.0486804162401401 | 1.0486775097919003 |

## 4. A continuous bound on changing the rank rates

Hold the new schedule, auxiliary and trit prices, contact offers,
cut prices, split, and the two pressure slopes fixed. Allow both parity
rank multipliers, both deeper multipliers and the raw border rate to
change along with all four corresponding ordinary diagonals. Use the
same form construction and (3), with border denominator at most 256.
The proof even discards the positive negative-mass charge and allows
the old reserve loss to be zero.

For each trial direction matrix (1) supplies a supporting affine lower
bound, with cost in physical units. In the second parity interval it
has form $D_*\ge U_*+Z_*r^2-A_*a^2$. For the other two digits it is
$D_i\ge U_i-A_i c_i^2$. Here $A_i$ is the squared norm of the
projection on the unscaled positive rank direction, including its
power of two. $Z_*$ uses the raw direction and the factor $1/4$.
All $A_i,Z_*$ are nonnegative. For the latter the witness uses the
original rounded raw vector recovered from the integer border. A
second rounding changes each raw integer by at most $256\cdot256$.
Subtract $256^2 n b$ from the integer lower norm of the projected
vector before taking the nonnegative part and squaring. This follows
from the triangle inequality and the witness row norm bound.

Take a convex combination at each digit with weight sum at most one,
using zero as the remaining lower bound. Write $U_i,A_i,Z_*$ for the
combined coefficients. In (2) give the upper endpoint weight $\tau$
and the lower endpoint weight $1-\tau$. It is sufficient to meet
$$
 A_*\le l^2+(u^2-l^2)\tau,\qquad
 2A_2\le C^2/8+Z_*/2,\qquad 4A_3\le C^2/16+Z_*/4.                    \tag{4}
$$
Indeed $r^2\ge2T$ lets us drop all variable squares after (4).
Even ignoring the first parity case, the total cost of this variable
part is at least
$$
            U_*+2U_2+4U_3+\rho(C-l)-\rho(u-l)\tau .
$$
[ranks.py](ranks.py) finds a mixture and checks (4) rationally.
To isolate the fixed part, it checks that the second interval is the
larger one in the reference transcript. The bound uses the endpoints
of every displayed interval in the adverse direction. A number displayed
by the ceiling routine has a lower bound one unit of $10^{-16}$ below
that display. For a fresh run the full transcript must agree before
any of these numbers are used.

| New schedule | Continuous family lower | Achieved upper | Further savings at most |
|---|---:|---:|---:|
| Direct | 1.0486623903141401 | 1.0486804162401401 | 0.0000180259260000 |
| Alternate | 1.0486593058641082 | 1.0486775097919003 | 0.0000182039277921 |

This bound leaves open changes to the contact and cut lists or to the
form of the balance argument. The argument also does not bound schedules
outside the one priced here.

