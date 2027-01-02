# One modulus, one position

The calculations below concern the first assignments of the old even
rows in the 43-prime block at $K=10001$. The weight of a candidate $m$
with odd support $S_m$ is $q_m=W_{S_m}/m$. Its assignment satisfies
$0\le x_m\le q_m$, including $x_m=0$ for an absent row. Under the
preliminary comparison used in [DEFICIT, §1](DEFICIT.md), a cover
requires
$$
                   \sum_m(q_m-x_m)\le 6/89 .                       \tag{1}
$$
We give necessary conditions on the distribution of the assignments.
We do not assume a bound on the number of rows.

## 1. A prefix inequality for heavy moduli

Group the candidates by their exact odd support and the positive
binary exponent $d$, with all exponents at least $D$ in the last bin.
Each candidate in the group chooses one of the $2^d$ cells. Higher
binary digits of the last group are ignored. Write $Q$ for the group's
nominal total and $L$ for its deficit. Arrange the nominal weights
in decreasing order, writing $A_k$ for the sum of the first $k$.

Suppose that $k$ labels can carry at most a fraction $p_k$ of the
surviving mass, plus a nonnegative overflow $E$. If a conditional shape
is prescribed this holds with $p_k$ the sum of its $k$ largest shares
and $E=0$. For a density ceiling $C$ times uniform, take
$p_k=\min(1,kC/2^d)$ and let $E$ be the sum of the positive excesses
over $C(Q-L)/2^d$ in the cells. Heavy candidates together retain at
least $A_k-L$ and lie in at most $k$ cells. Thus
$$
 E+(1-p_k)L\ge A_k-p_k Q.                                          \tag{2}
$$
This holds at zero surviving mass too. With no overflow the least
deficit allowed by **these scalar inequalities** is
$$
    L_*=\max\left(0,\max_{k:p_k<1}\frac{A_k-p_k Q}{1-p_k}\right).
                                                                      \tag{3}
$$
All uses of (3) here are necessary tests. A list of such tests need not
characterize the projection of a genuine cover.

For a fixed support, start with $2^d\prod_{p\in S_m}p$. Extra powers
come from that support, also allowing 2 in the last bin. The heap
in [atoms.py](atoms.py) appends factors in nondecreasing order.
Every admissible candidate occurs exactly once. Skip moduli below
$K$ without skipping their descendants. With no odd primes and an exact
binary depth the list has at most one member. The second implementation
in [concentration.py](concentration.py) generates the increasing
multiplicative sequence by merging one cursor per factor, advancing
all ties. It also recomputes the group mass from
$$
 W_{S_m} \frac{2^{-d+\mathbf 1_{d=D}}}
                 {\prod_{p\in S_m}(p-1)}
$$
by removing the small even integers with exactly the required support.
Both methods count an infinite tail by summation, with no cut on $m$.

## 2. Which conditional laws are ruled out

Use the means from [MARKERS](../round-four/MARKERS.md), one marked
bit for each least old odd prime. Before the marked bit the conditional
law is fair. Once it is present, half the cells have share
$(1+\theta)/2^d$ and the other half $(1-\theta)/2^d$. This is a
specific prescription for each support and depth, including after any
mass has been discarded. The enforced conditions become stronger when
a terminal group is refined. All computations sum lower bounds rounded
down in units of $2^{-64}$ after weighting.

| Tested depth $D$ | Sum of minimum deficits, lower |
|---:|---:|
| [4](logs/atoms4.log) | .0489748885357170 |
| [5](logs/atoms5.log) | .0693841900625961 |
| [6](logs/atoms6.log) | .0817963602906169 |
| [8](logs/atoms8.log) | .0873495275225680 |

The depth-five answer exceeds (1). In particular allowing all the
available even deficit cannot rescue the specified conditional laws.
The test on [only the 2047 retained supports at depth three](logs/visible.log)
gives .0272794973266247. It does not by itself contradict (1).

## 3. Freeing the conditional law and quantifying the excess

A free choice of the shape under a given ceiling still obeys (2).
Choose one common slope $\lambda\in[0,1]$. In each group take any
convex combination of the inequalities with net deficit coefficient
at most $\lambda$ and then use $L\ge0$. This gives
$E+\lambda L\ge b$. In the program one choice interpolates adjacent
indices straddling $kC/2^d=1-\lambda$. The term with $k=0$ is valid.
One index past the saturation point may be used with the untruncated
share $p_k=kC/2^d$, because that only weakens (2) when $Q-L\ge0$.
Another choice takes the largest nonnegative intercept and dilutes it
with the inequality $E\ge0$ when its slope is too large. Taking the
larger valid intercept independently in each group gives
$$
             \sum E\ge \sum b-\lambda\,6/89.                        \tag{4}
$$
Atoms are rounded down, the nominal total rounded up, at scale $2^{84}$
before applying the support weight, which is positive. The score is
rounded down again after weighting. All 73720 nonempty groups at depth
nine are included. The receipt is [the concentration log](logs/density9.log).

| $C$ | Lower bound on $\sum L_*$ | Common $\lambda$ | Lower bound on $\sum E$ |
|---:|---:|---:|---:|
| 2 | .0760484367381509 | 1/2 | .0040498777358337 |
| 5/2 | .0688343016917556 | 7/20 | .0002915258238564 |

Consequently, if a cover exists, a positive amount **must** exceed
even the second ceiling. This is a concentration statement. It does
not supply an extra term in the scalar proof of exclusion.

## 4. A strict test where only the mod 12 cut changes

The following ceilings were chosen to separate two relaxations at (1).
They are not hypotheses known to hold for all covers. Use $D=7$.
At exact depth two take the binary ceiling $1/4$ per cell. At other
depths use $\min(1,341/(64\cdot2^d))$. In every group meeting 3 use
the ceiling $1/3$ per trit. All ceilings are relative to the group's
surviving mass.

The separate prefix test uses the smaller of the two individual
$k$-cell bounds. Now change **only** the depth-two groups meeting 3.
Every one of their labels uses a single mod 12 cell. In each trit,
the first touched binary cell can carry at most $1/4$ and an additional
one can complete the trit to $1/3$. Equivalently, if $j$ of the
$k$ labels choose that trit, their mass is at most
$\min(j/4,1/3)$ in normalized units. Maximize the sum of these three
concave functions to get
$$
       (p_0,\dots,p_6)=(0,3,6,9,10,11,12)/12 .
$$
The upper bound remains valid with overflow equal to the sum of
binary and trit excesses. To see this, trim the excess in each binary
cell first and then any excess left in the trits, measuring both
ceilings against the original surviving mass.

[The full computation](logs/joint-atoms.log) gives

$$
   .0674144221005657 \le \sum L_{\rm separate}
       \le .0674144221005658 <6/89
       <.0674198600543842\le\sum L_{\rm joint}
       \le .0674198600543843 .
$$

The strict increase comes entirely from $m=4\cdot3^e$, $e\ge8$.
Its first five eligible moduli are $26244,78732,236196,708588,2125764$.
Write $Q=W_{\{3\}}/17496$ for their whole geometric group's mass.
Then $A_k/Q=1-3^{-k}$. The separate optimum is at $k=3$ and costs
$23Q/27$. The common test is strongest at $k=5$, costing $77Q/81$.
The difference $8Q/81$ alone moves the bound across (1). The local
four-candidate example in [GRID, §1](GRID.md) uses a different support.

For a quantitative reading, select the index giving the integer lower
estimate of (3) in each group. The smallest positive slope $1-p_k$
among these witnesses is $349/8192$. From (2) and $E\ge0$ a single
group contributes at least this slope times the positive part of
its selected lower deficit minus its actual deficit. Summing and using
(1) gives a joint overflow of at least .0000001759364428. Thus the
conclusion need not assume any exact equality of conditional laws.

[ROUNDING](ROUNDING.md) explains why these local restrictions can
matter even when a test of the aggregate binary distribution alone
is ineffective.

