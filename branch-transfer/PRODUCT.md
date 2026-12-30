# Simultaneous tests at several retained primes

This note states a further extension of the mod-four method. The numerical upper bound in the accompanying paper does not depend on this result. The example below separates two ways of using the same local accounting. It does not exclude a covering at $10001$.

## 1. Data and the shared loss

Use the finite product comparison in Sections 2–4 of *Residue contrasts in distinct covering systems*. Retain any nonempty set $B$ of the initial axes, and put $D=P\setminus B$. The actual low-digit strings on $B$ are denoted by $x$, with the original independent uniform law. A later column contributes a nonnegative vector whenever its specified retained digits match. The cost is increasing and has increasing differences.

Nest the axes in $D$ first. Omit the negative base subtractions on these axes to simplify the statement. For each $T\subseteq D$ let $F_T(x)$ be the average cost on histories whose hit support on $D$ is $T$, including the probability of that support. The $B$ coordinates are still real. Put $W_T=Q_{D\setminus T}$ and $\lambda=Q_D/s_D$. Write $M_{T,H}$ for the cost after forcing zero depth at every prime in $H\subseteq B$ and nesting the other retained primes. In particular

$$
 \Delta_T=M_{T,\varnothing}-\mathbb E_x F_T(x)\ge0.
$$

For $b\in B\setminus H$ let $Y_{T,H,b}(x_b)$ be the one-coordinate upper price with the axes in $H$ forced to miss. To compute it, nest the remaining axes except $b$ and insert the $b$-dependent columns by increasing depth. Start with the base cost, and add the full-predecessor increment of each column multiplied by the indicator of its actual prefix at $b$. Take the expectation over the nested histories. The ordered column inequality gives a pointwise upper bound on the average conditioned on $x_b$. Its integral equals $M_{T,H}$.

A forced miss deletes columns involving the corresponding prime. It is not a conditioning on a digit of an actual integer. All $Y$ retain the original labels of each column, though their prices can change. Let $\pi_H=\prod_{p\in H}(1-1/p)$. If $F_{T,-H}$ is the actual function with the indicated columns deleted, then

$$
 0\le M_{T,H}-\mathbb E F_{T,-H}\le\Delta_T/\pi_H. \tag{1}
$$

**Proof.** Rearrange the coordinates in $H$ before the others. All these steps have nonnegative losses. Conditional on missing every coordinate in $H$, the remaining comparison is exactly the one for $F_{T,-H}$. This event has probability $\pi_H$. The final fully nested value is independent of the rearrangement order.

## 2. A pointwise capacity inequality

Let $i$ range over the old admissible moduli meeting $B$. Its support in $D$ is $S_i$, its nonempty support in $B$ is $R_i$, and its retained part is $d_i=\prod_{b\in R_i}d_{ib}$ with $d_{ib}=b^{v_b(m_i)}$. Give unused moduli arbitrary labels. The retained cylinder $C_i$ has measure $1/d_i$. Put

$$
 q_i=Q_{D\setminus S_i}/m_i,\qquad
 U_i(x)=q_i d_i\mathbf 1_{C_i}(x),\qquad U=\sum_i U_i.
$$

Assign old points outside the $D$-only rows to their first old row meeting $B$, when there is one. Denote by $X_i(x)$ the assigned measure at $x$ scaled by $\lambda$, and $X=\sum X_i$. The ratio argument gives $0\le X_i\le U_i$. These assignments need not be uniform on $C_i$.

For each $T$, take coefficients $0\le a_{iT}\le q_i$, zero unless $S_i\cap T=\varnothing$, with

$$
    \sum_i d_i a_{iT}\le W_T. \tag{2}
$$

Write $V_T(x)=\sum_i d_i a_{iT}\mathbf1_{C_i}(x)$. Let $t(x)$ be the scaled integrated later tail on old survivors conditioned on $x$. Coverage implies

$$
 Q_D\le t(x)+U(x)+\sum_T (W_T-V_T(x))F_T(x).\tag{3}
$$

**Proof.** Before replacing the assignments by their allowances, the same inequality holds with $X$ replacing $U$ and $\sum_{i:S_i\cap T=\varnothing}X_i$ replacing $V_T$. The survivor factor $\lambda s_{P\setminus T}(x)$ in the $D$-axis rearrangement is at most $W_T$ minus those assignments, since each is hit by a row still present after deleting $T$. If $\sum_T F_T(x)\le1$, increasing all the assignments to their allowances cannot decrease this right side. Thinning the subtraction to $V_T$ only increases it. Otherwise, if $U\ge Q_D$, (2) gives (3) immediately. If $U<Q_D$, use $W_T-V_T\ge Q_D-U$ and $\sum F_T>1$.

Condition (2) can be weakened to $V_T(x)\le W_T$ for every retained cell if the labels are known.

## 3. Two lower bounds on the same overlap

Write $\langle f\rangle_C$ for the average over $C$. For each pair $i,T$ define

$$
 A_{iT}= (1-|R_i|)M_{T,R_i}
       +\sum_{b\in R_i}\langle Y_{T,R_i\setminus\{b\},b}\rangle_{C_{ib}},
 \qquad
 e_i=\sum_{b\in R_i}\frac{d_{ib}}{\pi_{R_i\setminus\{b\}}}.
$$

Then

$$
 \langle F_T\rangle_{C_i}\ge A_{iT}-e_i\Delta_T.\tag{4}
$$

Indeed, first take all columns independent of $R_i$. Adding the separate groups meeting $R_i$ at a single prime has a joint increment at least the sum of their individual increments. Columns meeting $R_i$ at several primes can be discarded for this lower bound. This yields the pointwise lower expression $\sum_{b\in R_i}F_{T,-(R_i\setminus\{b\})}-(|R_i|-1)F_{T,-R_i}$. In the negative term the restriction to the cylinder does nothing, so use the upper bound $M_{T,R_i}$. For each positive term, (1) bounds the entire missing integral of the one-coordinate majorant. Restricting that nonnegative error to $C_{ib}$ costs at most the factor $d_{ib}$.

There is also a bound that uses the full one-coordinate marginals, including later columns touching several retained primes. Write $\int_C f$ for the integral in the ambient law. The union bound on $C_i^c$ against the nonnegative measure with density $F_T$ gives

$$
 \begin{aligned}
 B_{iT}&=d_i\left(\sum_{b\in R_i}\int_{C_{ib}}Y_{T,\varnothing,b}
                     -(|R_i|-1)M_{T,\varnothing}\right),\\
 \langle F_T\rangle_{C_i}&\ge B_{iT}-d_i\Delta_T. \tag{5}
 \end{aligned}
$$

The two estimates address different situations. Bound (4) keeps the prices of columns independent of all but one of the relevant axes. Bound (5) can detect concentration in several full marginals.

## 4. Simultaneous inequality

Choose $\theta_{iT}\in[0,1]$. In addition to (2), require for each $T$

$$
     \sum_i a_{iT}\big(\theta_{iT}e_i+(1-\theta_{iT})d_i\big)\le W_T. \tag{6}
$$

Every cover must satisfy

$$
 \boxed{\sum_i q_i+\sum_T W_T M_{T,\varnothing}
          +\mathbb E t-Q_D\ \ge\
   \sum_{i,T} a_{iT}\big(\theta_{iT} A_{iT}+(1-\theta_{iT}) B_{iT}\big).} \tag{7}
$$

Integrate (3). The left side of (7) is at least $\sum_T W_T\Delta_T+\sum_{i,T}a_{iT}\langle F_T\rangle_{C_i}$. Insert (4) and (5) and use (6) once. For a scalar upper bound $U_\infty$ on the old-weighted tail, $\mathbb E t\le(Q_D/Q)U_\infty$ follows from $s_P\le s_D$ and the initial ratio argument. Apply the same normalizations throughout. The right side of (7) cannot be added to the one-axis deduction in the main paper.

For an old row specifying both $2^u$ and $3^v$, the two cost factors in (6) are $\tfrac32\cdot2^u+2\cdot3^v$ and $2^u3^v$. For a row specifying a residue modulo 12, they are both 12. In that case either lower bound can be chosen after inspecting the labels without changing the budget. More generally, paying the maximum of the two cost factors permits choosing the better bound separately at every pair.

The contrast estimates have a natural extension here. Replace $F_T$ by $M_{T,H}$ with actual prices on the remaining coordinate. A single old row's mean of an insertion increment is the usual agreement multiplier $b^{\min(e_i,e_j)}$ times its unconditional price, or zero if the labels disagree. This gives the same low-digit expansion as in the paper. It is important to use the baseline $\sum_iq_i+\sum_T W_T M_{T,\varnothing}-Q_D$ of (7) when doing so.

## 5. A strict local separation

Work on the twelve cells given by $x\bmod 4$ and $y\bmod 3$. Take $Q_D=W_\varnothing=1$, no tail and only the empty history. Give every $x$-label an old row of conditional mass $1/5$ and every $y$-label a second row of conditional mass $1/5$. For example choose disjoint residues $0,1$ at an auxiliary coordinate modulo five. Use nine unit columns per cell, each at price $1/11$, all specifying both retained coordinates. The comparison is linear. All its cell values are $9/11$. There is no rearrangement loss.

Both budget sums are $2/5$. The left side of (7) is $2/5+9/11-1=12/55$. Paying only the binary or only the ternary overlap in this same ledger gives $9/55$ in either case. Paying them simultaneously gives $18/55$, a contradiction. This demonstrates strict improvement over testing either of these two debits by itself on the same data. It is a local example of the inequality, with repeated projections. It makes no comparison to every possible one-axis proof.

The companion program `python3 -B proofs/product_tests.py` checks (1), (3), (4), (5) and (7) on small exact models and reproduces the example. The general upper-bound certificate does not rely on a numerical extrapolation of (7).
