# Whole labels with small aggregate error

This is a test of the reach of the **fixed** third-round binary offers
at 10001, starting from [the fractional population](../round-four/LAWS.md).
The price files and the two schedules here are exactly those tested in
that note. The new schedules in the unrestricted comparison are separate.

## 1. Statement and limitations

Retain the nominal old occupancies, but require a single label for
each eligible old even modulus, using all of its binary digits and the
same first trit whenever present. Allow the distribution to vary within
each support. Keep the same fractional later laws and all their charged
inheritance and marked residual tests. Call $R$ the preliminary contrast
cap of that population test. We impose the following additional conditions.

* The raw rank mass on the entire binary tree crossed with the first
  trit differs in $L^1$ from its constant mean density by at most .054.
* The adjusted first contrast satisfies the old auxiliary bound.
  Its absolute value plus the optimistic gross binary allowance
  is at most $R$.
* The nominal old mass alone, projected onto each of the 24 cells
  modulo $8\cdot3$, has density at most $3/4$. Density is measured
  relative to uniform measure, so the mass on each cell is at most $1/32$.

There is a choice meeting all these conditions with the following
lower bounds on the relaxed endpoint. A second choice can also enforce
that **every** raw density on the 24 cells is at least its mean minus .058.

| Fixed offers | Whole-label test | Also impose all 24 lower bounds |
|---|---:|---:|
| [Direct](logs/rounded-A.log) | 1.0267998944382273 | 1.0267996944382273 |
| [Alternate](logs/rounded-B.log) | 1.0267965771843888 | 1.0267963771843888 |

These lower bounds limit deductions that have to be valid on the
specified population and have no additional resources. There is no
claim that the true first assignments can be realized. For instance,
two present old rows with an unavoidable overlap can prevent both from
having full first-assignment mass. These pointwise disjointness
conditions, compatibility with a single actual collection of later
moduli, and the full trit assignment inequalities are outside this
test. A covering is neither produced nor excluded.

The [conditional tests](ATOMS.md) and this result use different
quantifiers. Prescribing a law separately on each support and depth
can force a large deficit. Prescribing only an accurate aggregate and
one label per old modulus can still leave a bad population.

## 2. The random labels and their expected charge

For each old even modulus independently, use parity zero on supports
meeting 3 and on the pooled old vertices. Otherwise choose parity
uniformly. Choose all remaining binary digits fairly, and an independent
uniform trit if the modulus meets 3. Fill unobserved digits uniformly.
This is one compatible CRT choice per modulus. The later population
keeps its old first means with independent fair higher digits and uses
a uniform free trit. We only fix the previously specified signs on
the later marked copies.

Write $q_m=W_{S_m}/m$ for a nominal mass. On a nonpooled group use
the normalized mixture of its whole labels with these mass proportions.
Let $b_m$ be the amount from row $m$ in the raw rank sum. Its group total
is the old integer weight in that sum divided by $2^{60}$, and the
program checks $0\le b_m\le q_m$ by the common group ratio. The adjusted
weights are no larger. On an unpriced pooled group its rank sum is
unchanged between the two tests. Its total is at most the group's
full nominal mass. One may again apportion it proportionally, or use
the actual subdivisions into subweights bounded by $q_m$. The variance
proof works in either case. No priced contact has a pooled endpoint.

The expected raw density is constant. This follows from the original
parity cancellation, uniform higher digits, and a uniform trit in
expectation. Every paid edge has endpoints in distinct groups, or
one old and one later endpoint. A prefix-agreement charge is bilinear
in its two endpoint laws. Its expectation is therefore the old
fractional value. Positive supplementary prices have the same property.
We omit negative changes and grant the whole unretained nominal
allowance as in the fourth-round calculation. Indeed the original
offers have disjoint odd supports. When one endpoint has the forced
positive old sign the other has first mean zero or minus one, so
the expected agreement multiplier is at most one. This includes
restoring all omitted offers in the optimistic bound.

Call the resulting nonnegative charge $C$ and its computed expectation
upper bound $E$. This is the “unthinned” allowance of
[lowbits.py](../round-four/lowbits.py). We will use
$$
          \Pr(C<E+\delta)\ge\frac{\delta}{E+\delta}.                 \tag{1}
$$
It suffices to make the total exceptional probability for the other
conditions strictly smaller than the right side. No independence between
$C$ and those tests is required.

## 3. Three square sums and a fourth for the cell test

Let $d=v_2(m)$, $k=2$ on a fixed parity and $k=1$ otherwise. Let $a=3$
on supports meeting 3 and $a=1$ elsewhere. For the random density of
a single label its squared $L^2$ norm is $2^d a$ and its mean density
has squared norm $k$. The centered terms are independent. With $T$
the $L^1$ deviation of the entire raw density, Cauchy–Schwarz yields
$$
 (\mathbb E T)^2\le\mathbb E T^2
 \le\sum_m q_m^2(2^d a-k)\le .0007400821545261.
$$
The deviation of the adjusted parity is a sum of fair signs, with
sum of squared weights at most $\sum_m(2-k)q_m^2$. At one specified
cell modulo 24 the nonzero density of a label is
$h=a\,2^{\min(d,3)}$. Its mean is at most $k$ and is either $k$ or
zero. Its variance is at most $k(h-k)$. These are bounds for the same
choice of labels.

[rounding.py](rounding.py) computes the sums over all old candidates.
For an odd support $S$ use the square-reciprocal factor
$\prod_{p\in S}(p^2-1)^{-1}$. Summing over positive binary depths
uses $\sum 4^{-d}=1/3$, $\sum 2^{-d}=1$ and
$\sum 2^{\min(d,3)}4^{-d}=11/12$. Subtract all the short moduli
exactly, multiply by $W_S^2$ and round each support up on a $2^{-100}$
grid. In particular
$$
 \sum q_m^2\le .0000062404692675,\quad
 \sum (2-k)q_m^2\le .0000028638803996,\quad
 \sum k(h-k)q_m^2\le .0001000273205202 .
$$

## 4. Simultaneous selection

We include the concentration arguments to specify all constants.
For a function of independent inputs with changes bounded by $c_i$,
reveal one input at a time. The successive conditional-mean differences
have conditional mean zero and range length at most $c_i$. For a
centered variable of range length $c$, the log moment generating
function has second derivative equal to a variance under exponential
tilting. This is at most $c^2/4$, by taking the midpoint of the range
as a trial center. Integrating twice gives a log moment bound
$t^2c^2/8$. Multiplying conditional bounds and taking
$t=4u/\sum c_i^2$ gives the one-sided probability at deviation $u$
at most $\exp(-2u^2/\sum c_i^2)$.

The change in $T$ from one row is at most $2q_m$. Use
$\mathbb E T\le .0273$ to bound $\Pr(T>.054)$ by $e^{-57}$.
The two-sided change test on adjusted parity at tolerance $.025$
costs at most $2e^{-109}$ using only unfixed signs. The mean nominal
density in any one of the 24 cells is at most twice the old total
$2(Q_O-Q)<.4$, and one change is at most $24q_m$. The corresponding
upper test at $3/4$ costs at most $24e^{-68}$ for all cells.
Their sum is less than $10^{-24}$. Take $\delta=10^{-18}$ in (1).
The program checks both the auxiliary cap and the joint pressure cap
with these tolerances.

For the stronger version let $X$ be the mean minus the random raw
contribution of one old label at a fixed cell. It has mean zero and
$X\le 2/10001=b$. For $0\le t<3/b$,
$$
  \mathbb E e^{tX}\le
   \exp\!\left(\frac{t^2\mathbb E X^2}{2(1-tb/3)}\right).
$$
For $X\le0$ the quadratic Taylor upper polynomial suffices. For positive
$X$ use $n!\ge2\cdot3^{n-2}$ for $n\ge2$. Multiply the bounds and take
$t=u/(v+bu/3)$ where $v$ is the variance upper in §3. This gives
$\exp(-u^2/(2(v+bu/3)))$. At $u=.058$ the exponent in absolute
value is at least 16. Add $24e^{-16}$ to the preceding failure bound.
Now $\delta=1/5000000$ in (1) suffices. This second witness may differ
from the first.

All sums of assignment weights are finite. The infinite independent
products can equivalently be treated by revealing arbitrarily many rows
and taking limits. The density tails in $L^1$ and the tails on the
24 fixed cells are uniformly bounded by twice and 24 times the
remaining mass, respectively. The square sums converge as checked
above. The charge expectations follow by monotone summation of
nonnegative terms on the finitely many priced vertex pairs.
The verifier bounds $e^{-n}$ by the reciprocal of the first 91 terms
of the positive exponential series at $n$. It uses no sampled labels
or numerical optimizer.

