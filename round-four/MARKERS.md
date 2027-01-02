# One binary digit for each old odd prime

## 1. What the witness tests

This is a lower bound on a **proof functional**. It is useful for deciding
which extensions of the binary argument to investigate. Retain the initial
primes through 43, cutoff 10001 and the hypotheses of
[the mixed obstruction, Sections 8–12](../branch-transfer/LIMIT.md).
The completed comparison uses the given later order. Its root charges
are nonnegative, increasing, and have increasing differences as
functions of the completed column counts. Use the full assignment
allowance (10) of that note, including its relaxations at primes above
5 and the stated original and adjusted binary contrasts.

The test population is fractional. Every old vertex is full. It may put
different weights on different words even when the vertex corresponds
to one modulus. All the sign laws below are consistent distributions at
every finite depth. Any inequality valid on the specified laws must
hold on them. New constraints involving individual integer moduli,
simultaneous ternary balance or other actual joint projections need a
new argument. In particular this test grants no conclusion about the
existence of a covering.

[The calculation](CONTROLS.md) bounds two explicit positive functionals
for a larger class of policies than is needed here. To transfer that
calculation to binary prices we use the column-copy assumptions above.
One should check these separately when changing the comparison.

## 2. Notation and the initial bias

Write $P=\{2,3,5,\ldots,43\}$, $O=P\setminus\{2\}$ and let
$Q=Q_P$ be the avoidance lower bound. For $J\subseteq O$ set
$W_J=Q_{O\setminus J}$. Let $q_i=W_{S_i}/m_i$ for a possible old
even modulus $m_i$, where $S_i$ is its odd support and $d_i=v_2(m_i)$.
Let $D_2$ be the old-old allowance
$\frac12\sum_{S\cap T=\varnothing}u_Su_T$, with
$u_S=\sum_{S_i=S}1/m_i$. Use
$K_J,R_J,H_J$ for $DW,D(W-h),Dh^3$ of Section 8.2 of the mixed
obstruction. Here $h_J$ sums $q_i$ over $S_i$ disjoint from $J$, and
$h^3$ keeps those with $3\in S_i$. The operator $D$ first makes the
ordered support expansion above 3, then on a ternary miss replaces the
value by three halves of the miss less one half of the hit.
[supports.py](supports.py) computes the new terms directly. It calls the
original [weight builder](../branch-transfer/proofs/mixed_limit.py) for
the two earlier functionals.

Let $N$ have the independent geometric exponents on the old odd primes.
Set $F_{J,e}=\mathbb E[1_{\operatorname{supp}N=J}F(2^eN)]$ for the
completed later comparison $F$. Define
$$
 A_J=F_{J,0},\qquad p_{J,e}=2^{-e}(F_{J,e}-F_{J,e-1}),\quad
 p_{J,\ge k}=\sum_{e\ge k}p_{J,e},\qquad
 p_J=p_{J,\ge1},\quad F_J=A_J+p_J.
$$
Let $P_0=\sum_{3\notin J}K_J p_J$, $P_1=\sum_{3\in J}K_J p_J$.
As before, the first digit is positive on old rows meeting 3 and fair
elsewhere. Write $a$ for the old signed contribution at this digit,
$a_0=\sum_{3\in S_i}q_i$. We have
$0\le a\le a_0$ and
$a\ge a_0-\sum H_J A_J$ by the unclipped old deduction.

Use first means $-d$ for later words off 3 and
$z=(dP_0-a)/P_1$ on 3. Write
$L=P_0-P_1/5+\sum H_J A_J$. Take $d=1$ when $L\le a_0$, otherwise
$d=1/2$. Then $z\le1/5$ in the first case and $z\le2/5$ in the second.
The latter uses $P_1\ge5P_0/4$. The independent weight test in Section 5
gives $P_1\ge5(Q+D_2)/18$, hence $z>-4/5$. Consequently
$1\pm z\ge(2/5)(1\mp d)$ in the two respective signs. This recovers the
first inheritance constraint and cancels the unthinned parity exactly.

## 3. The prefix recursion

Index the old odd primes by $r_1=3,r_2=5,\ldots,r_{13}=43$. For $k\ge2$,
mark an old row if its **least** odd prime is $r_k$ and $d_i\ge k$. A
marked row has mean $\theta_k$ at digit $k$ and fair independent signs at
every other digit. This definition is compatible with the parity rule.
A row with no odd prime is fair. For a row ending before a contrast,
complete its signs fairly.

Write $m_k$ for the total $q_i$ of group $k$, and $a_k$ for its actual
old contribution after the old coefficient is applied. The first $k-1$
digits of every row in this group are fair, so its contribution
**relative to uniform prefix mass** is the same in every prefix. We have
$0\le a_k\le\theta_k m_k$. For previous groups the current digit is fair.

For later labels use the same conditional probabilities at every depth
where the digit exists. Given a word $w$ of length $k-1$, let $L_J(w)$
be the probability of that prefix divided by $2^{1-k}$. It only depends
on which earlier markers are in $J$. Set
$$
 U_i(w)=\sum_{\mathbf 1_{r_k\in J}=i}
       K_J p_{J,\ge k} L_J(w),\qquad i=0,1 .
$$
At this prefix use conditional means
$$
    -s_k=-\frac1{r_k-1}\quad(r_k\notin J),\qquad
    z_w=\frac{s_k U_0(w)-a_k}{U_1(w)}\quad(r_k\in J).               \tag{1}
$$
The two signed totals cancel $a_k$ exactly.

Two inequalities for the completed increments explain why these
probabilities always exist in the stated model.

1. The columns added by the next binary exponent contain as many copies
   of each type as those added by the current exponent. A divisor that
   meets the cutoff still meets it when doubled. The base of the increment
   also increases. Thus $p_{J,e+1}\ge p_{J,e}/2$ and
   $p_{J,\ge k+1}\ge p_{J,\ge k}/2$.
2. Adjoining an absent prime $r$ with exponent $a\ge1$ gives at least
   $a+1$ copies of each previously allowed column. Increasing differences
   give at least the same multiplier on each binary increment. Including
   geometric probabilities gives
   $p_{J+r,e}\ge\beta p_{J,e}$ with
   $\beta=\sum_{a\ge1}(a+1)/r^a=(2r-1)/(r-1)^2$.

Set $B_1=(Q+D_2)/2$ and $B_2=(B_1-a_0)/2$. At step $k\ge2$ choose
$$
 \theta_k=\min\left(1,\frac{(r_k+1)B_k}{r_k^2m_k}\right),
 \qquad B_{k+1}=\frac{B_k-\theta_k m_k}{2}.                       \tag{2}
$$
The $B_k$ are lower bounds for the later price at every prefix in
relative units. Indeed at the first split the two later prices become
$P_0+P_1\pm a$. At each subsequent split the two child prices before
discarding the terminating depth equal $U_0+U_1\pm a_k$. Passing to
the next depth retains at least half by inequality 1. The price at a
shorter depth is never reused. The initial bound on $P_0+P_1$ is
established in Section 5 independently.

## 4. Inheritance on the whole word

Write $r=r_k$. The finite calculation checks $K_{J+r}\ge K_J$ on every
edge of the support lattice. Since $L_{J+r}(w)=L_J(w)$, inequality 2 gives
$U_1\ge\beta U_0$ and hence $U_1\ge(2r-1)B_k/r^2>0$. Equations (1)–(2)
now imply
$$
 -\frac{r+1}{2r-1}\le z_w\le\frac{r-1}{2r-1},\qquad
 1\pm z_w\ge \frac{r-1}{2r-1}(1\mp s_k).
$$
The linked fraction on adjoining $r$ is at most
$1/((r-1)\beta)=(r-1)/(2r-1)$. All earlier transitions are identical
on that edge. Given the same prefix, **all later transitions are
identical too**. Multiplication proves domination on every full word,
including words with vanishing parent probability. Mixtures of depths
on an edge use the same rule. Each normalized residual law is
nonnegative. Complete every word beyond the last marker with independent
fair digits.

For two independent samples agreeing to depth $e$, the probability
divided by $2^{-e}$ is obtained by evaluating the density of the first
law under the second. Two old rows disjoint off 2 have at most one
biased digit each, and cannot be biased at the same digit. Their
multiplier is exactly one. For an old row in group $k\ge2$ and a
disjoint later support the multiplier is $1-\theta_k s_k$ at common
depth at least $k$. It is one at shorter depths. For group 1 it is
$1-d$. No independence between the different digits of a later word
is required.

## 5. Passing to positive starting weights

Let $h^{(k)}_J$ sum $q_i$ over the selected old rows of group $k$ disjoint
from $J$, and $H^{(k)}=Dh^{(k)}$. With $\mathcal B$ the full allowance
(10) of the mixed obstruction, form
$$
 Z'_d=\sum_J R_JF_J+d\sum_J H_Jp_J-\mathcal B
        +\sum_{k=2}^{13}s_k\theta_k\sum_J H^{(k)}_Jp_{J,\ge k}.    \tag{3}
$$
The last sum is the improvement in the lower test. To verify it restore
all eligible old-later prices to their unclipped amounts. For an old
support avoiding 3 a decrease of the hit coefficient adds half that
decrease at the miss. At each depth the two terms have the same
agreement multiplier for that old row. The hit price is at least
$5/4$ of the miss price, so the decrease cannot improve the total
deduction. For an old support meeting 3 there is only the miss price.
For the extra transfers at primes above 3 in (10) the two support
endpoints of a paid difference are both disjoint from the old source.
At each depth their multiplier is again identical and at most one.
The unweighted difference is nonnegative by inequality 2. Restoring
the whole allowance in (10) remains conservative. These arguments
first restore the **net** nonnegative prices and only then separate
the signed transfers.

The two unconditional tests bound
$Z'_1-Q-D_2$ and $Z'_{1/2}-(L-a_0)/10-Q-D_2$. The latter subtracts
a positive amount only in the second case where it is used. To see
the new coefficients use
$$
  p_{J,\ge k}=\sum_{e\ge k}2^{-e-1}F_{J,e}-2^{-k}F_{J,k-1}.
$$
Subtract $s_k\theta_k H^{(k)}_J$ from the coefficient at exponent $k-1$
and add it at every exponent at least $k$, before the geometric weights.
The code checks positivity of both resulting tables.

For the logical order, define (2) and (3) algebraically **before**
constructing any conditional word. The code checks
$R+H+\sum_{k\ge2}H^{(k)}\le K$ coordinatewise, with all summands
nonnegative. Therefore
$$
 Z'_1\le\sum_J K_JF_J\le2(P_0+P_1).
$$
The last inequality uses $p_J\ge A_J$ by binary column copies. Whenever
the first numerical bound gives $Z'_1>Q+D_2$, this establishes the
required initialization of $B_1$, and then the bound on $P_1$ used in
Section 2. It is now legal to build the balanced laws. The original
parity adjustment estimate uses $|u+v|\le1+uv$ for means in $[-1,1]$.
Only first-digit contacts are needed for this change, so their
multipliers are unaffected by the higher digits. A discarded part of
the population costs at most its mass against a bounded contrast.

The numerical lower residual here concerns the indicated relaxation.
A positive value can be used as an allowance for further deductions
only after showing their **combined** value on the same witness fits
that allowance and that all newly imposed constraints are satisfied.

