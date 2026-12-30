# Different controls on the four actual residues

A comparison at one prime, with an exact subset recursion at arbitrary depth.

This note gives a way of retaining labels **before** optimizing a distortion parameter. It is independent of the numerical upper bound in *Residue contrasts in distinct covering systems*. The example separates the new local test both from every common rate and from arbitrary reassignments of a column to a subset of the right size. The unrestricted target of 10000 remains open here.

## 1. What can vary

Fix a real prefix of the product, except for the retained coordinate. Let the remaining cells be residues $i$ modulo $b^D$, with $b$ prime. Each further column has a specified low-bit or low-digit prefix of length $d$ on these cells. Length zero means that the column occurs on all cells. For this lemma all retained prefixes have length at most $D$. It also suffices to work on a finite tree as deep as the given list. Write $m=b^D$. No random relabeling of the actual cells is made.

At the current prime $p$ let $a_i$ be the sum of lengths of active pure powers of $p$ on cell $i$. The sets $X_i$ consist of the other active columns, including those with a power of $p$ and a nontrivial remaining modulus. The continuation on the other primes is common to all cells, increasing, and has increasing differences. These are the properties used in Sections 2 and 3 of the paper.

For a set of columns $X$ write $V_e(X)$ for the value at a nested depth $e$ on the current prime. Put

$$
 V(X)=V_0(X),\qquad
 B(X)=\sum_{e\ge1}\frac{p-1}{p^{e+1}}(V_e(X)-V_0(X)).
$$

Both are increasing. To see this for $B$, every increment $V_e-V_0$ has a larger base and a larger added vector when the column set grows. For every $1\le r<p$ the function $V+rB$ has increasing differences because it is a nonnegative average of the $V_e$. The proof does not require increasing differences of $B$ by itself.

Allow a different real rate $1\le c_i<p$ on each cell. For $a\ge0$ put

$$
 \rho_c(a)=\frac1{1-\min(a,1-1/c)},\quad
 g_c(a)=(1+c(a-1))_+,\quad
 \psi_c(a,B)=\max\{g_c(a)+\rho_c(a)B,\ 1+c(a+B-1)\}.
$$

The joint comparison on cell $i$ is $V(X_i)+\psi_{c_i}(a_i,B(X_i))$. If this prefix has not yet been covered and every extension of every cell is covered, the average of the cell comparisons is at least one. In particular the pure loads need not be the same on two cells with the same parity. The present argument keeps their actual values.

## 2. One legal cylinder per level

Let $E_d$ contain **all** further columns of retained depth at most $d$, with their retained conditions suppressed. Define $v_0=V(E_0)$, $w_0=B(E_0)$ and for $d\ge1$

$$
 v_d=V(E_d)-V(E_{d-1}),\qquad w_d=B(E_d)-B(E_{d-1}).
$$

These quantities are nonnegative. Write $\mathcal C_d$ for the set of the $b^d$ cylinders of the form $i\equiv u\pmod {b^d}$. Each such cylinder contains $m/b^d$ cells.

**Lemma.** For every assignment of the retained labels and every list of rates,

$$
\begin{aligned}
 \frac1m\sum_i\left[V(X_i)+\psi_{c_i}(a_i,B(X_i))\right]
 &\le \sum_{d=0}^D b^{-d}v_d\\
 &\quad +\max_{C_d\in\mathcal C_d,\ 1\le d\le D}
 \frac1m\sum_i \psi_{c_i}\left(a_i,w_0+\sum_{d:i\in C_d}w_d\right).
\end{aligned}\tag{1}
$$

Here and below the sum involving $C_d$ starts at $d=1$. A different cylinder can be chosen at each depth. They need not be nested. Replacing $C_d$ by an arbitrary subset of the same cardinality weakens the test.

**Proof.** Fix one maximizing branch in each cell of the left side. Denote its constant and kernel rate by $(h_i,r_i)$, either $(g_{c_i}(a_i),\rho_{c_i}(a_i))$ or $(1+c_i(a_i-1),c_i)$. The comparison at that cell becomes $h_i+V(X_i)+r_i B(X_i)$.

Insert the further columns in order of increasing depth with a common order for ties. For a column at depth $d$, let $\Delta V,\Delta B$ be the increments with all predecessors present. On each cell in the actual cylinder the increment is at most $\Delta V+r_i\Delta B$, by increasing differences of $V+r_iB$. The total over the cells is bounded by

$$
    mb^{-d}\Delta V+\Delta B\max_{C\in\mathcal C_d}\sum_{i\in C}r_i .
$$

The maximum is the same for every column at this depth. We may take it outside the sum because $\Delta B\ge0$. Summing telescopes and gives the claimed expression with the chosen branch in place of each $\psi$. Maximizing afresh can only increase this upper bound. Equivalently, the two finite maxima over branches and over cylinders commute. This proves (1).

For a nonnegative cell weight $\pi_i$, the same insertion bounds a column by $\max_C\sum_{i\in C}\pi_i(\Delta V+r_i\Delta B)$. One may separate the two maxima on $\pi_i$ and $\pi_i r_i$ to retain telescoping. The factor $b^{-d}$ in (1) uses equal weights.

## 3. Computation and rate optimization

For a fixed choice of rates one can compute the right side by a recursion on the residue tree. Each visited node remembers a subset of chosen ancestors and the set of deeper levels that still have to be placed in its subtree. Assign each pending level to one of the children. Maximize the sum of child values over all such assignments. At a leaf evaluate $\psi$ at its actual load and the accumulated increments. The recursion in [feedback.py](proofs/feedback.py) checks this answer against direct enumeration and against the branch description in Section 2.

In the binary case the number of enumerated child allocations, ignoring polynomial factors in $D$, is $O(4^D)$. At depth $t$ there are $2^t$ nodes and at most $2^t$ ancestor patterns. Summing $2^{|A|}$ over subsets $A$ of the $D-t$ deeper levels gives $3^{D-t}$. This is much smaller than enumerating $2^{D(D+1)/2}$ placements.

The choice of the rates is a convex piecewise-linear problem. At fixed $a,B$ the identity

$$
 \psi_c(a,B)=
 \begin{cases}
 \max\{1+c(a+B-1),B/(1-a)\}, & a<1,\ a+B\le1,\\
 1+c(a+B-1), & \text{otherwise}
 \end{cases}
$$

follows by considering $c$ on either side of $1/(1-a)$ when $a<1$. On a closed rate interval $[1,p-\epsilon]$, the minimum of (1) can thus be sought by linear programming. A violated affine inequality is found by the tree recursion and a maximizing branch at each leaf. For a proof of noncoverage it is enough to supply rational rates and run the recursion once.

## 4. A strict four-cell separation

Take $p=5$. A linear continuation at $q=7$ with rate one has value equal to the load there. Use the following projected data.

* At each of $i=0,1\bmod4$ use twelve pure $5^2$ columns. At $i=2,3$ use twenty-five each. Thus $a_0=a_1=12/25$ and $a_2=a_3=1$.
* Use 21 columns with remaining modulus $5\cdot7$, each specifying only parity on the retained binary coordinate. Every column can choose its own parity. The future base vanishes. The full hit value is $21/7=3$, so $w_1=3/5$ and all other increments vanish.

Here is a comparison of three relaxations on exactly these data. Results are averages over the four cells.

| Choice of rates and placement rule | Best value |
|---|---:|
| Common rate, legal parity cylinders | $26/25$ |
| Rates can differ, any two cells may receive the increment | $26/25$ |
| Rates can differ, legal parity cylinders | $61/65$ |

For any common rate $c$, the four-cell sum is at least $3+17c/25+(1-13c/25)_+\ge4+4c/25$. At $c=1$ equality holds. With arbitrary rates and arbitrary two-cell placement, put both increments on the cells of load $12/25$. Their combined contribution is at least $2(1+2/25)$, and each remaining cell contributes at least one. The uniform choice $c_i=1$ again attains the lower bound.

With actual parity cylinders take

$$
          (c_0,c_1,c_2,c_3)=(25/13,25/13,1,1).
$$

Each possible parity contains exactly one cell of each load. The low-load cells contribute $15/13$ and zero in some order. The high-load cells give $8/5$ and one. The total divided by four is $61/65<1$. No choice of the 21 labels can do better for the covering. Putting all labels on the same parity attains the upper estimate in the comparison.

To check optimality of these controls, average the two possible cylinder placements. At a high-load cell the mean is minimized when $c=1$. At a low-load cell twice the mean is $1+2c/25+(1-13c/25)_+$, minimized at $25/13$. The displayed rates minimize both this average and the worst of the two placements. Testing each cell separately against its own worst placement also misses the obstruction, since each low-load cell could individually receive the entire increment.

The same construction works modulo $2^D$ for every $D\ge2$ by giving the lower numerical half of the residues the first load and the upper half the second. The four-cell model is a local projection. It can arise from distinct integer moduli all above $10000$ on a single fibre. Lift each of the 95 projected moduli by a different power $3^e$ for $5\le e\le99$, prescribing zero on that factor. The minimum lifted modulus exceeds $10000$ and restriction to the all-zero ternary fibre recovers the projected list. No covering by this list is claimed.

## 5. Scope and next experiment

This result uses a common continuation after one marked prime and different controls on **real** cells at that prime. The obstruction in [LIMIT.md](LIMIT.md) assumes one shared control at each prime. To use (1) in the full comparison, a surviving fibre, the distributions of the pure loads on the cells, and the available column counts must still be bounded simultaneously. A separate optimal control at every fictitious nested root is unjustified. In particular (1) supplies no positive number that can simply be added to the deduction of Theorem A.

One test of a proposed extension is to keep the pure columns at a marked prime real and use (1) for the remaining columns. Bounds on the allowed pure-load vectors, including common labels at different odd roots, can be added before optimizing the rates. The negative example in [Zhou's transfer note](https://github.com/IEadCa1/erdos-2/blob/52f907582de7ee0c6eed0a1bc4497803ee452b6e/proofs/TRANSFER.md) explains why optimizing after freely replacing all labels by nested ones can give a false inequality.

## 6. Eliminating all branch and placement choices from the rate search

There is a shorter optimization than the recursion in Section 3 when the rates are free. Fix a cap $1\le C<p$. For each actual cell set
$$
 H_i=\begin{cases}\min(C,1/(1-a_i))& a_i<1,\\1&a_i\ge1,\end{cases}
 \qquad t_i=H_i-1.
$$
For $c>H_i$ in the allowed interval, replacing $c$ by $H_i$ cannot increase $\psi_c(a_i,B)$ for **any** $B\ge0$. If $a_i\ge1$ the slope is nonnegative. For $a_i<1$ use the two cases of Section 3. When $B\le1-a_i$ the value is constant above $1/(1-a_i)$, and when $B\ge1-a_i$ it is nondecreasing there. On the remaining box $1\le c_i\le H_i$ one has the single formula
$$
                 \psi_{c_i}(a_i,B)=1+c_i(a_i+B-1).
$$
This reduction holds before the choice of cylinders and also with arbitrary nonnegative weights on the cells.

Let $U_0=\sum_{d=0}^D b^{-d}(v_d+w_d)+\sum_i a_i/m$. With equal weights, the minimum of the right side of (1) is exactly $U_0-\mathcal D/m$, where
$$
\begin{aligned}
 \mathcal D=\max\ &\sum_i(1-a_i-w_0)u_i-\sum_{d=1}^D w_d T_d\\
 \text{subject to }&0\le u_i\le t_i,\quad
                T_d\ge\sum_{i\in A}u_i\qquad(A\in\mathcal C_d).
\end{aligned}\tag{2}
$$
Substitute $c_i=1+u_i$. Each placement now affects only one linear term and the adversary maximizes it independently at each depth. This proves (2). There are $m+D$ variables, $O(m)$ inequalities and $O(mD)$ nonzero entries for one rooted tree. This count is in the number of actual cells. The number of cells still grows exponentially in the depth.

The dual minimizes $\sum_i t_i s_i$ subject to
$$
 s_i+\sum_{d=1}^D y_{d,A_d(i)}\ge1-a_i-w_0,
 \qquad \sum_{A\in\mathcal C_d}y_{d,A}\le w_d,\qquad s_i,y_{d,A}\ge0,
$$
where $A_d(i)$ is the cylinder containing $i$. Thus zero improvement is equivalent to being able to supply all positive demands on cells with $t_i>0$, using only the amounts $w_d$ split between the corresponding cylinders. A unit given to a cylinder supplies a unit to **each** of its cells.

## 7. Testing on a chosen distribution of surviving cells

Suppose every extension of each tested cell must be covered. One can choose the distribution $\pi$ on these cells along with the controls. This version accommodates nonnested families, for instance the two low binary digits and the first ternary digit at once.

List the further columns in a common order. For column $j$ use the full-predecessor increments $(v_j,w_j)$ and the family $\mathcal A_j$ of allowed subsets of the surviving cells. These can be the intersections of cylinders with the surviving set, including empty intersections. Columns hitting every cell are inserted first and included in $(v_0,w_0)$. Other columns having the same family and proportional pairs of increments may be bundled. In the general weighted case, combining nonproportional pairs into one column could underestimate the maximum.

The best upper comparison in this rule is
$$
 \min_{\pi,c}\left\{
 \sum_i\pi_i\left(v_0+1+c_i(a_i+w_0-1)\right)
 +\sum_j\max_{A\in\mathcal A_j}\sum_{i\in A}\pi_i(v_j+c_i w_j)
 \right\}.\tag{3}
$$
Here $1\le c_i\le H_i$. To prove the upper bound use ordered insertion as in Section 2 with $r_i=c_i$. Only membership of each column in its assigned set is used. The families can intersect in any fashion. The expression is a linear program in $\pi_i$, $\pi_i(c_i-1)$ and one epigraph variable per column.

A two-sided certificate is particularly short. For each $j$ give a probability vector $(y_{j,A})_{A\in\mathcal A_j}$. Define
$$
 V_i=v_0+\sum_{j,A\ni i}y_{j,A}v_j,\qquad
 B_i=w_0+\sum_{j,A\ni i}y_{j,A}w_j.
$$
Then (3) equals
$$
 \max_y\ \min_i\ \min_{r\in\{1,H_i\}}
       \{V_i+1+r(a_i+B_i-1)\}.\tag{4}
$$
For fixed weights replace $\min_i$ in (4) by $\sum_i\pi_i$ acting on the inner minima. Indeed, assigning probabilities to the two endpoint rates at each cell is exactly choosing $\pi_i$ and the conditional mean $c_i$. The opposing strategy is a placement for every column. Only its individual marginals occur in the payoff, and arbitrary marginals can be realized by independent draws. Finite linear programming duality gives (4). Alternatively, for a proposed solution one need only insert the two strategies. A feasible comparison in (3) gives an upper bound and any distributions in (4) give a lower bound. Equality certifies optimality without relying on a solver.

In particular a necessary condition for coverage is a **single** set of distributions satisfying
$$
            a_i+B_i\ge 1- V_i/H_i\quad\text{for all tested cells}.\tag{5}
$$
For $a_i<1$ and a cap reaching $1/(1-a_i)$ this reads $B_i\ge(1-a_i)(1-V_i)$. In (5) the high endpoint gives the stronger of the two inequalities since $V_i\ge0$. These are fractional distributions of the **upper prices**. They need not arise from a true list of congruences. Passing the linear test does not establish coverage.

## 8. Two exact comparisons and code

Keep the loads of Section 4. Increase the number of parity columns to 25. Use $C=2$. The best equal-weight comparison is now $93/91>1$. Allowing the weights to vary gives $125/182<1$. On the two cells of load $12/25$ use equal weights $1/2$ and rate $25/13$. Give the other cells weight zero. Either parity attains $125/182$. Conversely place half the available increment $5/7$ on each parity in (4). The low cells then have optimized price $125/182$ and the high cells have price $19/14$. Their minimum and their mean give the two asserted lower witnesses. The same argument with 21 columns gives $15/26$ and $61/65$. Every individual cell could still receive enough for its separate worst-case test to be at least one.

Run `python3 -B proofs/control_lp.py` for the exact primal and dual checks. The code also checks arbitrary biased weights, mixed binary and ternary cylinder families, agreement with the independent tree calculation, and rejection of altered witnesses. It uses a small rational simplex with Bland's pivot rule. The size bound above is a bound on the formulation, not a time bound for this simplex implementation.

All these results assume **fixed real** pure loads, real surviving cells and a common continuation with the stated monotonicity properties. Choosing a different rate for every fictitious nested past can still fail, as in the transfer counterexample. Equations (2)–(5) give a finite test at a marked prime. Their gain has not been added to the global upper bound.
