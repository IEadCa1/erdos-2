# Capped distortion at several real primes

This is a local comparison for a surviving fibre. It extends the one-stage
[real-cell test](../branch-transfer/FEEDBACK.md). The main result here is
an exact separation on $4\times3\times5\times7$. Even if the initial
weights can be optimized, restricting **either** of the last two stages
to a common cap loses the exclusion. We prove this with partial
information about the pure rows. The scope of the result is in Section 5.

## 1. The flow of a test measure

Condition on an earlier real history. Assume that the initial cells tested
here still have to be covered. The first axis selects these cells. At
subsequent stages, one axis at a time, read the actual digits. A pure row
at a node $v$ finishes there. Write $d_v$ for the number of children and
$G_v$ for the children avoiding all the rows that finish there. Set
$g_v=|G_v|$. A block may be a prime power. The implementation constructs
the tree by testing a congruence on each of its actual projections.

Choose an initial probability vector $\pi$. Fix stage caps $1\le C_j<d_j$.
At a node with $g_v>0$ choose
$$
    1\le r_v\le H_v=\min(C_j,d_v/g_v).
$$
If $g_v=0$ set $H_v=r_v=1$. Starting with the initial masses $\pi_i$, send
$m_v r_v/d_v$ to **each** good child. Stop the leftover mass
$m_v(1-g_v r_v/d_v)$ on the bad children and charge it once. It can be
spread uniformly there. Its density relative to the original uniform
law on the node is between zero and one. A fully good node has $r_v=1$.
A fully bad node stops everything. In particular all masses are
nonnegative and the sum of stopped and final masses is one.

At a surviving leaf $\ell$ let the continuation be bounded by
$\sum_{k:\ell\in A_k}w_k$, where $w_k\ge0$ and $A_k$ belongs to a
specified finite family $\mathcal A_k$. The same $A_k$ is used across
all the cells. For example, take one later column per item, remove its
tested conditions, and price its increment with all its predecessors
present in a common increasing continuation with increasing differences.
The actual increment on an active leaf is at most this price. This follows
by increasing the set of predecessors. Items with identical families and
scalar prices can be combined by adding the prices. When the continuation
is the union bound there is no loss from using the individual lengths.

Coverage of every tested cell implies
$$
  1\le U(\pi,r)=1-\sum_\ell m_\ell+
      \sum_k w_k \max_{A\in\mathcal A_k}\sum_{\ell\in A}m_\ell .       \tag{1}
$$
Indeed each surviving leaf would have continuation at least one.
Multiply by its mass and sum, then add the stopped mass. The conclusion
holds for any choice of the controls after observing the real tree.

## 2. Two short certificates

A decision at an ancestor affects the masses of many descendants. The
change of variables
$$
  m_{vj}=m_v/d_v+u_v\quad(j\in G_v),\qquad
  0\le d_v u_v\le (H_v-1)m_v
$$
keeps all these relations linear. Use an epigraph variable per maximum
in (1). [adaptive.py](adaptive.py) solves this LP over rational numbers.
It uses the [small simplex](../branch-transfer/proofs/control_lp.py) only
to find proposals. The change from total mass one to mass at most one is
for a feasible start. A bonus larger than the sum of all offer weights
makes the optimum spend the full mass by homogeneity.

For the lower certificate assign fractions $y_{k,A}\ge0$ of each item
to its placements, summing to one per item. Define
$$
  V_\ell=\sum_k w_k\sum_{A\ni\ell}y_{k,A},\qquad
  V_v=1+\min_{r\in\{1,H_v\}}\frac{r}{d_v}\sum_{j\in G_v}(V_{vj}-1).
                                                               \tag{2}
$$
For fixed root weights take the weighted average. For free weights take
the smallest root value. These are lower bounds on the minimum of (1).
Replacing each maximum by an average gives a lower bound, and (2)
minimizes it exactly by backward induction. Rates are independent choices
at the nodes and the local expression is affine. Thus a matching pair
proves optimality without trusting any pivot or a floating-point solver.

To require a shared cap at a stage replace $r_v$ there by $\min(c,H_v)$,
with the same $1\le c\le C_j$ on every real history. This allows the
automatic clipping from each true load. For any specified collection of
shared stages it suffices in the lower certificate to test the product of
the lists of $1,C_j$ and all the corresponding $H_v$. Between successive
breakpoints, fix all unshared endpoint decisions and a root distribution.
The value is affine in each shared cap separately since a path visits
each stage at most once. The minimum on each box is attained at a vertex.
The remaining minima over decisions, roots and boxes commute.

## 3. Unknown pure labels and an exact count recursion

[counts.py](counts.py) prices two stages of sizes $p,q$ when the labels of
the pure rows need not be known. In one old cell $i$ of weight $w$, let
$n,b,m$ bound the numbers of pure rows using just $p$, just $q$, or both.
They specify one digit on each indicated axis. The number $g$ of surviving
$p$-digits lies between $\max(0,p-n)$ and $p$. If $l_j$ is the number of
surviving $q$-digits below child $j$, then
$$
             \sum_{j=1}^g(q-b-l_j)_+\le m.                         \tag{3}
$$
The same pure row using only $q$ can hit every child. A row using both
digits spends one unit in just one child. This gives (3) even for coincident
labels. The code allows every vector satisfying this necessary condition.

Use four nonnegative totals of further-column prices. $V$ hits all leaves,
$B$ specifies just the $p$ digit, $A$ just the $q$ digit, and $D$ specifies
the full prefix including the old cell and both new digits. Restrictions
in the first three families may be forgotten. Using the fourth family
requires an actual full label, or a separate proof of that price bound.

Set $t_{i,g}=w r_{i,g}$, where the first rate may depend on $g$ and cell
type. Fix a common ceiling $T\ge t_{i,g}$. At a child with $l>0$ and $t>0$
the second rate can range up to
$\min(C_q,q/l,T/t)$. With zero mass use rate one. This ensures that
every leaf weighs at most $T/(pq)$. After subtracting one from (1) and
multiplying by $pq$, the upper cost is
$$
   D T + \sum_i \max_{g,(l_j)} \left\{
   \mathbf 1_{g>0} B q\, t_{i,g}+\sum_{j=1}^g f_{l_j}(t_{i,g},T)\right\},       \tag{4}
$$
where the inner maximization obeys (3). For $g=0$ the braces mean zero.
A $p$-only item can hit at most one child per cell. Its total leaf weight
there is at most $qt/(pq)$. A $q$-only item can hit at most one leaf below
each child. Hence with $a_l=A-(1-V)l$,
$$
 f_0=0,\qquad
 f_l=\begin{cases}
    a_l t & l>0,\ a_l\ge0,\\
    \max\{a_l\min(C_q,q/l)t,\ a_l T\}& l>0,\ a_l<0 .
 \end{cases}                                                       \tag{5}
$$
The maximum in the second line implements a **minimum** of the two
rate caps because the multiplier is negative. The tester observes $l$
and takes the endpoint giving the smaller contribution.

At fixed $t,T$ the maximization in (4) has a dynamic program with state
(number of children used, number of joint rows spent). For a child of
size $l$ add $(q-b-l)_+$ to the second index and $f_l$ to the value.
Keep the largest value and an attaining vector. One call takes
$O(g(q+1)(1+\min(m,gq)))$ arithmetic operations, aside from storing the
attaining choices. The oracle returns a supporting linear inequality
by recording the chosen piece of (5). The master LP adds every violated
inequality found and repeats. There are only finitely many possible
inequalities. The verifier reruns the oracle on the proposed point and
checks an explicit dual on the submitted finite subset.

For a group of equally weighted cells with known multiplicities of
each type, one $t$ per type and $g$ suffices for (4). The root weights
may be fixed or optimized. For the LP, each epigraph variable is shifted
up by $pqw$ to make it nonnegative. Indeed $f_l\ge-qt$ and $gt\le pw$.
The objective again uses a homogeneous bonus, here
$1+pq(1+V+A+B+D)$. A plan with all rates one and $T=1$ guarantees a
positive lifted objective at total mass one.

The dual of this LP certifies the optimum of the rule (4). A matching
realization for (1) would require a separate witness. Section 4 gives one.

## 4. A robust separation

Keep four binary residues, each with a uniform ternary digit. The next
two primes are 5 and 7, with caps $5/2$ and $7/3$. Among the twelve
real cells modulo 12, six have type L and six have type H. The position
of each type can be observed when choosing the controls. Demand a
uniform upper bound over every such arrangement. The two types have
the following upper counts, with no pure 7-only rows.

| Type | Pure 5 | Pure 5 and 7 |
|---|---:|---:|
| L | 3 | 9 |
| H | 4 | 6 |

Give the 7-only continuation $A=32/13$, the full-label continuation
$D=7/13$, and set $V=B=0$. These are union-bound prices for 32 projected
rows modulo $7\cdot13$ and seven modulo $420\cdot13$. A pure row in a
given cell has projected modulus 60 or 420 as appropriate.

**Upper certificate.** If L has exactly two good 5-digits use rate $5/2$.
Their numbers of good 7-digits satisfy $l_1+l_2\ge5$. At each later node
use the rule (5) with the full allowed rate range. For $l>0$ write
$f(l)=(A-l)$ multiplied by one for $l\le A$ and by
$\min(7/3,7/l)$ otherwise. Put $f(0)=0$. The largest possible sum is
$f(3)+f(2)=-31/39$. To see this, $f$ is decreasing on the positive
integers. Check $(5,0),(4,1),(3,2)$ at the boundary, up to order.
This gives $L=-155/78$ after the first rate. A type H with just one good
5-digit has at least one good 7-digit there. Taking both rates one gives
$H=19/13$ as an upper bound. If either type has more good 5-digits,
use both rates one. The sum is then at most $gA-(7g-m)$, which is at most
its previous bound for $g\ge3$ in L or $g\ge2$ in H.

With uniform binary weights this gives
$$
  1+\frac{6(L+H)+D\,(5/2)(7/3)}{420}=\frac{32759}{32760}.
$$
For free weights take the two binary residues with the greatest counts of
L and give each mass $1/2$. There are at least four L among their six
cells. The result is at most
$$
  1+\frac{4L+2H+D\,(5/2)(7/3)}{210}=\frac{773}{780}.                 \tag{6}
$$

**Lower certificate.** Use the real assignment in [block_demo.py](block_demo.py).
The counts of L in successive binary cells are $(2,2,1,1)$. Keep the
5-digits 0 and 1 in each L, with 3 and 2 surviving 7-digits, and keep
only the pair $(0,0)$ in each H. The surviving sets on 7 start at zero.
Put all the $A$ price on 7-digit zero. Split $D$ equally among the
$(0,0)$ leaves of every L for uniform roots, or among those of L in
the first two binary cells for free weights. Equation (2) gives equality
in both upper bounds. These fractional choices test the comparison
with unknown placements. They do not require splitting an integer row
in a hypothetical covering.

| Initial binary weights | Both adaptive, exact | Shared at 5, lower | Shared at 7, lower | Both shared, lower |
|---|---:|---:|---:|---:|
| Uniform | $32759/32760$ | $3317/3276$ | $1115/1092$ | $1115/1092$ |
| Optimized | $773/780$ | $211/210$ | $2771/2730$ | $2771/2730$ |

Thus the strict separation persists when one may choose the initial
weights. In the lower-bound realization even the most demanding
individual child has $l=3=A+D$ available in its own worst placement.
The common placement budget across children matters.

## 5. Scope and regression

This example can be realized as a projection of 171 distinct moduli
above 10000. Lift the projected row of index $e=4,\ldots,174$ and modulus
$m$ to modulus $17^e m$, retaining its residue on $m$ and imposing zero on
$17^e$. Restrict to the zero fibre modulo $17^{174}$. The verifier checks
the CRT conditions, distinctness and sizes. The example supplies a
**conditional** obstruction on that fibre. No assertion is made that an
arbitrary candidate cover at 10001 must have this profile.

For a failure test [block_demo.py](block_demo.py) uses the true
$31\times37$ partition from [the transfer note](../proofs/TRANSFER.md).
The legal test returns one. Nesting all the old labels before minimizing
the last control would return $607/1147$. The code checks all 1147 points
of the partition. This is why the flow decisions in this note are made
on the original histories.

