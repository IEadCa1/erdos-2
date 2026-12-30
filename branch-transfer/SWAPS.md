# Comparing two primes on incomparable supports

Take two old primes $p<q$ other than 2 and keep a common mask $T$ containing neither. The usual inheritance comparison goes from $T$ to $T+p$ and from $T$ to $T+q$. Here there is information between the two **children**, even when the price at $T$ is zero.

A binary column whose odd factor uses neither $p$ nor $q$ occurs at both children. Its insertion price is evaluated after some of the columns particular to that child have already appeared. We can compare those predecessors by replacing a power of $p$ in the old factor by the same power of $q$. This operation increases the modulus. It preserves eligibility for the completed list with lower cutoff $K$. It does not prescribe any new residue for the common column.

## 1. Which columns to insert first

Work at a common finite horizon, with all admissible later moduli present. Dummy columns have arbitrary but fixed labels. They are necessary for the following divisibility comparison. Order insertions at 2 by increasing binary depth. For ties select a priority list of old odd primes. At the first prime of this list where two old factors differ in divisibility, put the factor **divisible** by the prime first. Break remaining ties by a single order on the moduli. Use the same order at every root.

Require $p$ and $q$ both to precede every prime of $T$ on the priority list. At an odd root with support $T+p$ all new columns involving $p$ precede all columns not involving $p$ at any given binary depth. The corresponding assertion holds with $q$ in place of $p$. The two subsequences of common columns are identical at corresponding roots. If the priority condition fails, the particular last-insertion calculation below need not hold.

At a fixed depth $e\ge1$ let the label of a column be its prescribed residue modulo $2^e$. Give it its nonnegative full-predecessor insertion price, including the factor $2^{-e}$. At a group of depths retain the desired common low digits of the labels. For a mask $J$, write $Y_J$ for the resulting **unnormalized** measure after averaging over the odd roots with support exactly $J$, including their probability. Set $f_J=|Y_J|$. The ordinary one-prime links still hold. At any larger divisible root every preceding column remains present at the same relative position and the base can only increase.

## 2. Coupling the two sets of powers

Hold fixed all odd powers on $T$ and set every other old odd exponent to zero. Sum with the resulting original root probabilities, including both miss probabilities for $p$ and $q$. Write $C_r$ for the price measure of just the common columns when the additional exponent at $p$ is $r$, using the weights just specified. Put $C_0=Y_T$. The true contribution of the common columns from exponent $r\ge1$ is $p^{-r}C_r$. Similarly write $D_r$ for the $q$ calculation. Componentwise as measures,
$$
 C_0\le C_1\le C_2\le\cdots,\qquad C_r\le D_r.                    \tag{1}
$$
For the first assertion use divisibility. For the second fix the binary depth. Every input at a shallower depth using an old divisor $p^a d$ maps to one with old divisor $q^a d$, with all other factors unchanged. The same map works for all flagged inputs at the present depth. This is an injection for each remaining modulus. All of those inputs precede the current common column. The other preceding common columns stay the same. Apply increasing differences to the price of this one column. The proof compares **counts** in the two predecessor vectors. It does not equate the labels of $p^a d$ and $q^a d$. The common column itself is literally the same row.

In particular,
$$
 Y_{T+p}\ \ge\ \sum_{r\ge1}p^{-r}C_r,\qquad
 Y_{T+q}\ \ge\ \sum_{r\ge1}q^{-r}C_r.                               \tag{2}
$$
The common measures in (1) include both miss probabilities. Using conditional probabilities of a positive exponent in (2) without restoring the two different probabilities of a hit would give a wrong ratio.

## 3. An overlap bound in one dimension

Take multipliers $a,b\ge0$ and put
$$
 d_r=\min\left\{\frac{a p^{1-r}}{p-1},
                 \frac{b q^{1-r}}{q-1}\right\},\qquad
 h=\frac{a}{p-1}-\frac{b}{q-1}.
$$
The two measures $aY_{T+p},bY_{T+q}$ dominate one common measure
$$
 D=d_1 C_0+\sum_{r\ge1}d_r(C_r-C_{r-1})
   =\sum_{r\ge1}(d_r-d_{r+1})C_r .                                    \tag{3}
$$
Indeed expand each series in (2) in the nonnegative successive differences. Its coefficient on $C_0$ and $C_1-C_0$ is the full geometric sum. Every later difference has the corresponding tail coefficient. Take the two minima before summing. Absolute convergence for the actual application follows from the linear first-moment bound. Equivalently one can work with the nonnegative sums and use monotone convergence.

After removing $D$ from both sides, the first side still contains $h_+Y_T$ and the second contains $(-h)_+Y_T$. Thus if $L$ is any lower bound on $|D|$,
$$
 \boxed{\quad\|aY_{T+p}-bY_{T+q}-hY_T\|_{\mathrm{TV}}
       \le a f_{T+p}+b f_{T+q}-2 L-|h|f_T .\quad}                    \tag{4}
$$
Here total variation means the sum of absolute masses, with no factor $1/2$. If the parent does not have a vertex, omit both appearances of $h$. The claim is valid even when individual common columns have different weights. If $C_r$ is supported on its own pieces added at each depth, with no further overlap of the exceptional columns, the coefficientwise minimum in (3) is exact.

For example, take $b=1$ and choose $a=(p-1)(p/q)^{j-1}/(q-1)$ with $j\ge1$. With $m_r=p^{-r}|C_r|$, any finite truncation at $R\ge j$ gives
$$
                   L=a\sum_{1\le r<j}m_r+
                     \sum_{j\le r\le R}(p/q)^r m_r .                 \tag{5}
$$
In particular the first-power multiplier at $j=1$ is $p/q$, while the multiplier on the whole first vertex is $(p-1)/(q-1)$. This difference is due to the powers after the first. Taking the smaller weight separately at each exponent before differencing would lose part of (3).

The countable list of breakpoints is complete for the exact geometric envelope. With $b=1$, the right side of (4) using $L=|D|$ is affine on consecutive intervals of $a$ between them. The left side is convex there. Hence the endpoint bounds imply each intervening bound. Include $a=0$ by continuity and the ray $b=0$ by homogeneity. This statement concerns the envelope derived here and does not assert optimality among all constraints on the labels.

## 4. From the signed measure to a matrix

Divide the signed measure on the left of (4) by a positive upper bound on the right. Its total variation is at most one. Taking differences of child masses at any depth and summing their absolute values cannot increase this norm. In normalized coordinates the three row coefficients are proportional to $a f_{T+p},-b f_{T+q},-h f_T$. Thus a single row can be used in all the available binary contrasts, including the second one that reads modulus four. There is no requirement that it be a probability measure.

If the exact masses are only known in intervals, construct a proposed row on the normalized vertices by replacing those three products by approximations. Add an upper bound on the sum of the three absolute errors to the right of (4) before dividing. This works even for a mixture of positive and negative coefficients. With the resulting row $l$, the inequality $\|Z_t^{\mathsf T}l\|_2^2\le1$ permits an extra term $\lambda ll^{\mathsf T}$ in a positive semidefinite test at fee $\lambda\ge0$. The same signed row can be tested in sign inequalities at one level. Any use that requires a nonnegative law must be justified separately.

## 5. A strict example at modulus four

Keep depth two only. There is one common column. In the $p$-root at exponent $r$ add $r$ flagged copies, one for each positive power through $r$. Use a single coordinate, no base, and $V(n)=(n-1)_+$. These are ordinary nonnegative inputs with increasing differences. Suppress the common support probability and binary factor. At the empty root the price of the lone column is zero. At either child the first insertion is free and each later one costs one, so the common last column receives one unit. Thus
$$
          f_{T+p}=\frac{p}{(p-1)^2},\qquad
          f_{T+q}=\frac{q}{(q-1)^2},\qquad C_r=C_1\quad(r\ge1).
$$
Take $p=3,q=5$. At $a=1/2,b=1$ we have $L=1/4$ and $h=0$. Inequality (4) gives an upper bound $3/16$. If the two normalized child laws were point masses on residues 0 and 2, respectively, the left side would be $11/16$. They agree in parity. Neither of the two old parent links forbids them, since the parent has zero mass. The estimate $3/16$ is attained by assigning all charged private columns on the two sides to disjoint residues. At the second bit these can be 0 and 2.

## 6. A chain of children

The same proof gives a joint construction. Let $p_1<\dots<p_k$ all precede $T$ in priority. At a fixed positive exponent $r$ the common measures $C_{j,r}$ are increasing in $j$. Here each common row avoids all these primes. Put $C_{0,r}=0$. Write $Y_j=Y_{T+p_j}$ and $m_{j,r}=|C_{j,r}|$. For real $z_j$, the following bound is valid with **any finite set** $I$ of positive exponents.
$$
\begin{split}
  \Big\|\sum_{j=1}^k z_j Y_j\Big\|_{\rm TV}
  \le {}&\sum_j |z_j| f_j\\
   &-\sum_{r\in I}\sum_{i=1}^k
       (m_{i,r}-m_{i-1,r})
       \left(\sum_{j=i}^k |z_j|p_j^{-r}
                    -\Big|\sum_{j=i}^k z_jp_j^{-r}\Big|\right).
\end{split}
$$
To see this, expand the common price at each exponent into the positive differences $C_{i,r}-C_{i-1,r}$. Bound the total variation separately on each such difference and on the unused nonnegative remainder in each child. This accounts for the absolute value **after** summation in the parentheses. The parenthesis decreases weakly as $i$ increases by the triangle inequality. Summation by parts therefore gives a nonnegative coefficient on each $m_{i,r}$ in the deduction, so separate lower bounds for these masses suffice. Taking the larger of this deduction and any other valid deduction on the same signed combination is legitimate. Adding them requires a disjointness proof.
