# Testing a whole range of distortion policies

This is a lower calculation for the two positive starting functionals in
[MARKERS.md](MARKERS.md). It charges an arbitrary set of stages where a
policy may depend on the full history. The dual is built once per case
and rate spread. Querying a different exceptional set needs only a sum.

The derivation uses the reciprocal potential from
[the previous obstruction, Sections 2–4](../branch-transfer/LIMIT.md).
The changes here are normalization by the actual number of divisors,
coalescence of changing divisor profiles, a separate terminal optimization,
rate intervals at ordinary primes, and a second minimization within each
stage. The statements for the resulting positive functionals stand
independently of their application to the binary method.

## 1. Where minimization is legal

Consider the completed later comparison at $K=10001$ on a nested
integer $n$. At the current prime $p$ let $a$ be the total pure load.
The comparison is at least
$$
 g_c(a)+V(n)+\rho_c(a)\sum_{e\ge1}
          \frac{p-1}{p^{e+1}}\big(V(np^e)-V(n)\big),
 \quad g_c(a)=(1+c(a-1))_+,\quad
 \rho_c(a)=\frac1{1-\min(a,1-1/c)}.                                  \tag{1}
$$
Here $V$ is the continuation on a miss. We assume a nonnegative terminal
value and a comparison through at least 1,500,000. The allowed rates are
in $[1,p)$.

At each ordinary prime suppose all the possible rates, on **all** histories,
lie in $[c_p,\gamma c_p]$, where the center $c_p$ is arbitrary and
$\gamma\ge1$. The case $\gamma=1$ means one common rate. At exceptional
primes every history may choose freely. Rates above 179999 can also be
free. The ordinary centers need not be those in the reference file.

First take zero terminal value after 1,500,000. At each prime take the
infimum of (1) over the permitted rate interval. This produces a lower
value for the original comparison, by induction using nonnegative
transition weights. These lower continuations are increasing under
divisibility. For fixed rate the future terms are a positive combination
of increasing values. When the current load increases, the coefficient
shift moves mass only from a miss to values at least as large. The same
rate set is available at every history before taking this infimum. This
argument needs no monotonicity of an arbitrary exceptional policy.

The direction matters. Minimizing on fictitious nested histories here
constructs a **lower** bound on a proof functional. For an upper
certificate of noncoverage, choosing the rates that way can be false.
See [the partition regression](ADAPTIVE.md#5-scope-and-regression).

## 2. Quotient by the divisor count

Normalize each true value by $t=\tau(n)$. The graph stores a positive
integer $h\le t$ and upper bounds $d_b$ on
$D_b(n)=\#\{a\mid n:a\le b\}$ for the cutoffs still needed.
Set $k=\lfloor10000/p\rfloor$. A lower load is
$$
  X=\left(\frac h{p-1}-\frac{d_k}p-\frac{d_{\lfloor k/p\rfloor}}{p^2}\right)_+.
                                                                    \tag{2}
$$
Indeed, the exact version with $t$ and $D$ follows by counting excluded
small divisors. A third power cannot enter an exclusion. For fixed
nonnegative subtraction $D$ the function
$g_c((h/(p-1)-D)_+)/h$ is nondecreasing in positive $h$, as is seen by
dividing the positive part by $h$ and using $c\ge1$.

If the true rate lies between $c$ and $\gamma c$, a lower immediate
payment is $g_c(X_\gamma)/h$, where
$$
 X_\gamma=\begin{cases}
 (1-\gamma(1-X))_+ & X<1,\\
 X & X\ge1.
 \end{cases}
$$
For $X<1$ use the expensive end for the reduction, namely the largest
rate, and for $X\ge1$ use the smallest. The lower kernel may still
use $\rho_c(X)$, computed **before** changing $X$ to $X_\gamma$.
At an exceptional prime the same relaxation is allowed with $c$ free,
since the interval beginning at an actual rate contains that rate.

Choose $1\le x\le\rho_c(X)$ with $x\le5/2$. Lower the kernel first on the
increasing true continuation. After normalization use the three edges
$$
 P_0=1-x/p,\qquad P_1=2(p-1)x/p^2,\qquad
 P_2=(3p-2)x/[p^2(p-1)].                                           \tag{3}
$$
These are coefficients, with no requirement that they sum to one.
A hit of exponent $e$ multiplies the true divisor count by $e+1$.
For all $e\ge2$ the new lower count can be rounded down from $3h$.
The conditional mean of $e+1$ in that group is $3+1/(p-1)$, which gives
the last coefficient. On a single hit round down from $2h$. On a miss
keep $h$. The integer grid is exact through 255, then has 128 intervals
per octave and a final cap of $2^{20}$.

At a hit the upper counts at all remaining cutoffs can be replaced by
$\min(b,d_b+d_{\lfloor b/p\rfloor})$ since $p^2>212$. The code checks
the availability of all required indices. When profiles with the same
lower count coalesce, the new record takes coordinatewise **maxima**.
The keys based on nominal mass and a few counts choose the bins only.
A cheaper estimate at a successor can be used after (3) since every
coefficient is nonnegative. This is an induction on all histories
represented by a vertex. There is no need to assume the resulting
rounded graph increases under any ordering.

Start with every odd 43-smooth integer up to $10^{12}$ and binary
exponent 0 to 20. The initial geometric factor is
$\eta/(2^e n)$ for odd part $n$ and
$\eta=\prod_{p\le43}(1-1/p)$. Multiply by the corresponding positive
starting coefficient and by $\tau(2^e n)$ before applying normalized
prices. Round down as in [walk.hpp](obstruction/walk.hpp).
Unretained roots and deliberately discarded destinations cost zero.

## 3. The terminal table

For $180000<p\le1500000$ there are no exclusions. Use any rates
independently at every state. With next normalized values $U$ at
$h,2h,3h$ rounded down on the grid, put
$$
 b=\frac{2(p-1)U_2+3U_3-pU_1}{p^2}.
$$
Here one may simply use three for the last multiplier. The program checks
$b\ge0$. At $h\ge p-1$ use $U_1+b+1/(p-1)$. Otherwise use
$$
       U_1+\min\left\{b+\frac1{p-1},\frac{(p-1)b}{p-1-h}\right\}.
$$
This is minimization of the first branch between 1 and the activation
point of the hinge. Beyond the activation point the first branch is
constant for $h<p-1$. For $h\ge p-1$ both terms are nondecreasing in
the rate. Rounding down at scale $2^{60}$ preserves a lower value.
[after.hpp](obstruction/after.hpp) checks the ordering on all 1,792
heights at each of 97,813 primes.

## 4. Two bounds from one dual

Work on the earlier graph through 179999. It has normalized immediate
prices $G_s(c)$ and edges $P_{st}(c)$ from (3). At a fully adaptive stage
the infimum in the graph can be taken independently for each state, since
its successor lower estimates and its price formula are the same for all
true histories represented there.

Let $S=2^{53}$. The reference masses $\nu_s=n_s/S$ come from rounding down
the reference edge amounts $f_{st}=\lfloor n_sP^0_{st}\rfloor/S$ and
summing them at the destinations. Compute outward bounds on the possible
arrival masses $\mu_s$ using the extremes of (3). Remove a vertex if its
nominal or lower integer mass is zero. This only discards a nonnegative
continuation and gives a strictly positive interval for
$r_s=\mu_s/\nu_s$ at retained states. Every start has $r_s=1$.

Choose potentials $P_s^*(r)=d_s r+h_s(1-1/r)$, $h_s\ge0$.
At a destination,
$$
 r_t\ge\sum_s(f_{st}/\nu_t) r_s P_{st}(c)/P^0_{st}.
$$
The nonlinear part is increasing and concave. Apply Jensen to that
part and use the linear part exactly, even when $d_t<0$. With
$\lambda_{st}=f_{st}h_t/\nu_t$ set
$$
\begin{aligned}
 \alpha_s&=h_s-\sum_t\lambda_{st},\\
 Y_s(c)&=\nu_sG_s(c)-d_s+\sum_t\nu_sP_{st}(c)d_t/\nu_t,\\
 A_s(c)&=h_s-\sum_t\lambda_{st}P^0_{st}/P_{st}(c),\\
 L_s(c)&=\inf_{r\in I_s}\big(rY_s(c)+A_s(c)/r\big)-\alpha_s.
\end{aligned}
$$
Subtract the source potential and add the destination potential.
These differences telescope. For a terminal mass let $b_s$ be the
rounded-down product of its nominal mass and its lower price, and take
$d_s+h_s=b_s$. Then
$b_s r-P_s^*(r)=h_s(r-1+1/r)\ge h_s$.
Keep that entire terminal constant. The initial contribution consists
of $\sum_{\rm start}d_s$.

At an ordinary layer $j$ compute $M_j$ below
$\inf_c\sum_s L_s(c)$. At the same layer compute $m_j$ below
$\sum_s\inf_c L_s(c)$. One may raise $M_j$ to at least $m_j$. Thus if
$B$ is the resulting lower bound with ordinary layers through 179999,
the value after freeing **any** set $E$ of these stages is at least
$$
                  B-\sum_{j\in E}(M_j-m_j).                         \tag{4}
$$
The losses in (4) belong to this certificate. They bound the deterioration
of the certified floor. They need not equal the marginal gain in the
actual optimal policy.

## 5. Arithmetic on the continuum

Use $N=16384$ and knots $c_j=N/(N-j)$, $0\le j<N$. In each state use a
subset including zero, the reference, the last index and the downward
activation index of the immediate price when it is below one. The
kernel at the endpoints is rounded down at scale $2^{35}$, after clipping
at the smaller of $5/2$ and the reference cap enlarged by 0.22 in the
$\delta=1-1/c$ coordinate, rounded down. Between knots interpolate in
$c$. A chord stays under the concave clipped kernel. The immediate price
is affine before its hinge. At the grid index immediately below or equal
to the hinge, and thereafter, take zero. High loads at least one retain
their affine payment. The interpolation is therefore a lower bound on
each interval. Past the last grid value keep the constant lower endpoint
payments and kernels. This also permits arbitrarily large auxiliary rates.

For fixed positive $r$ the local expression is concave in $c$ on each
piece. The linear and reciprocal kernel terms have this property by
positivity of the edges. Infima preserve concavity. Consequently lower
chords suffice. [charge.hpp](obstruction/charge.hpp) adds their rounded
coefficients before taking the common minimum. The independent minimum
uses the separate endpoint minima. These operations cover the continuum.

The remaining local minimization uses endpoints of $I_s$ or, when
$Y,A>0$, the value $2\sqrt{YA}$ at the stationary point. The code uses
integer square roots. If the endpoint comparisons tie after rounding,
the unrestricted arithmetic-geometric mean still gives a lower bound
for positive arguments. The signed linear coefficients are floored
before averaging. For reciprocal terms use the lower or upper rounded
$\lambda_{st}$ according to the sign of $1-P^0/P$. The chosen potential
has integer $S\alpha_s$ up to a sum of at most three ceiling errors.
Using the lower end inside $A_s$ and subtracting the upper end outside
keeps the bound in the lower direction. All witness choices for the
potentials are heuristic. The inequalities require no optimality.

[limits.py](limits.py) reconstructs the coefficients and checks the
two bias cases separately. It adds the case-specific offsets only after
the positive comparison. For any exceptional set the smaller of the
two residuals is the useful one. The reference file helps choose
potentials. It imposes no condition on an unknown policy.

## 6. A further inclusion when the ordinary width is zero

The same floor applies when an ordinary prime uses a common total-load
rule $C(a)$ as in [the feedback lemma](../proofs/BARRIER.md) Section 8.
It suffices that $1\le C(a)\le p$ is nondecreasing and
$f(a)=(1+C(a)(a-1))_+$ is convex, with left derivative at 1 at most
$C(1)$. At a fixed prime there are only finitely many distinct completed
loads below 1. Indeed the load has the form (2) with true divisor counts,
and a load below 1 bounds $\tau(n)$ since at most $k$ and
$\lfloor k/p\rfloor$ are subtracted. The counts are integers.

Include 0 and 1 and interpolate $f$ on those knots. A slope jump $v$
at $t<1$ contributes weight $(1-t)v$ on the hinge of rate $1/(1-t)$,
starting with slope zero on the left of zero. These nonnegative weights
sum to one by evaluation at 1. Their mean rate is the last slope, at most
$C(1)$. At the actual knots below one this mixture also interpolates the
kernel by $g_c(a)+(1-a)\rho_c(a)=1$. At and above one it gives lower
bounds on both the kernel and payment. Reduce each component's kernel
to its positive graph kernel **before** transporting continuation bounds.
This is permitted on the increasing continuation even when an auxiliary
hinge rate exceeds $p$.

The mixture weights are common to the prime. At exceptional stages, the
infimum of averaged costs is at least the average of the separate infima.
Thus the lower calculation dominates the average over deterministic
choices of one mixture index at each ordinary prime. Apply (4) to each
choice. This argument uses total-load rules at ordinary layers and makes
no claim for unrestricted marked feedback at every prime.

