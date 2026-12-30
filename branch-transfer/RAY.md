# Why four is the last alphabet with a mixed-sign obstruction at saturation

Here is a short direct theorem on an arbitrary regular residue tree. It applies to any list of arities, including nonuniform radices and an unrestricted number of levels. The construction returns a mixture of at most four types of terminal histograms. It does not require optimizing over the leaves.

Take $n\ge3$ rows with fixed signs $b_i=\pm1$. Reverse the signs together if necessary, so there are $a$ plus signs and $d\le a$ minus signs. Let $Q$ be the product of all the arities and $P$ the product through the level being tested. For $\lambda\ge0$, request on each distinct pair the agreement probabilities
$$
       \Pr(i,j\text{ agree through this level})
                     =\frac{1-(P-1)\lambda b_i b_j}{P}.               \tag{1}
$$
Equivalently the signed contrast of a level of arity $k$ is $-(k-1)\lambda b_i b_j$. An arbitrary independent choice of signs at the last level is also possible if that digit is binary. Apply the row-specific flips there after sampling. In that case (1) describes the probabilities **before** those flips.

Put $B=a-d$, $r=B\bmod Q$, $w=r(Q-r)$.

**Theorem.** The exact maximum is
$$
 \boxed{\displaystyle
 \lambda_{\max}=
   \min\left\{\frac1{Q-1},\
      \frac{1-w/[n(Q-1)]}{n-1}\right\}.}                          \tag{2}
$$
It depends only on the terminal size and the two group sizes. No extra constraint at an intermediate level is needed for this specific family.

**Deletion corollary.** Suppose $Q\ge4$, $n\ge Q$ and both signs occur. At the limit $\lambda=1/(n-1)$ each individual level passes the positive-semidefinite test after division by $k-1$. Every proper row restriction is realizable but the entire array is impossible **exactly when**
$$
                      Q=4,\qquad B\equiv2\pmod4.
$$
The two-layer binary example of [SIGNED.md](SIGNED.md) Section 7 is consequently the last mixed-sign case of this type. Larger alphabets may have other deletion obstructions away from this parameter or outside (1).

## 1. Reduce to a flat alphabet

Necessity of the first bound follows from a same-sign pair since $n\ge3$. For the second, write $A_z,D_z$ for the counts of plus and minus rows at symbol $z$. The $Q$ integers $A_z-D_z$ sum to $B$. By balancing and the target pair equalities,
$$
 w\le Q\,\mathbb E\sum_z (A_z-D_z)^2-B^2
             =(Q-1)n[1-(n-1)\lambda].
$$
This is the flat signed-count test of [SIGNED.md](SIGNED.md).

For sufficiency at the terminal level randomly permute the $Q$ symbols **after** drawing the assignments. Given distinct symbols, the probability of agreement at an earlier level is $(Q/P-1)/(Q-1)$. Applying this to the terminal probabilities gives every entry of (1). It remains to construct the terminal distribution at (2). Interpolate with independent uniform symbols to obtain every smaller nonnegative $\lambda$.

If $2a<Q$ then (2) is $1/(Q-1)$, since $r=B$ and $(n-r)(n-Q+r)\le0$. Use distinct symbols within each group. With probability $2a/Q$ overlap all $d$ minus symbols with the plus symbols, otherwise make the two sets disjoint. Randomly permute each group. The cross probability is $2/Q$, as required. This also works when $d=0$.

## 2. A law with a prescribed signed count on every symbol

Now $2a\ge Q$ and the second term of (2) applies. Indeed $n\ge Q$ or $r=B$ with $n-Q+r\ge0$. Denote the desired same-sign and cross probabilities at the endpoint by $\alpha,\beta$ respectively. Then
$$
              \alpha=\frac{(n-r)(n-Q+r)}{Qn(n-1)},\qquad
              \alpha+\beta=2/Q .
$$
Write $B=hQ+r$ and choose a set $R$ of $r$ symbols. Require
$$
       A_z=D_z+h+\mathbf1_R(z).
$$
This attains the signed-count equality. We prescribe the following means and one total second moment for the minus counts:
$$
 \mathbb E D_z=d p_z,\quad
 p_z=\begin{cases}(n-Q+r)/(Qn)&z\in R,\\
                  (n+r)/(Qn)&z\notin R,\end{cases}
 \qquad
 \mathbb E\sum_z D_z^2=d+d(d-1)\alpha.                             \tag{3}
$$
The $p_z$ are nonnegative and sum to one. The cross sum is
$$
        \mathbb E\sum A_zD_z
         =d+d(d-1)\alpha+hd+d\sum_{z\in R}p_z
         =ad\beta.
$$
The square sum of $A-D$ is fixed, giving $\mathbb E\sum A_z^2=a+a(a-1)\alpha$ as well. Thus after independent uniform permutations within the two groups all required pair probabilities are correct. The equations remain valid if one group has fewer than two rows.

## 3. Attaining the moment without integrality assumptions on the means

The largest possible square sum is $d^2$. To attain it put all $d$ rows in one slot sampled with probabilities $p_z$. This meets the means. The smallest possible expected square sum with these means is
$$
      d^2 S+\sum_z \{d p_z\}(1-\{d p_z\}), \qquad S=\sum_z p_z^2.
$$
Here $\{x\}$ is the fractional part. Round cumulative means down with the same uniform displacement in $[0,1)$, then difference adjacent values. The counts are the two neighboring integers, have the prescribed means and sum to $d$. This attains the individual lower bounds simultaneously.

We have $S=1/Q+w/(Qn^2)$ and $\alpha=(nS-1)/(n-1)$. Thus the target in (3) exceeds $d^2 S$ by
$$
                     \frac{d(n-d)}{n-1}(1-S).                      \tag{4}
$$
If $d\le Q/2$, all $dp_z\le1$ since $r\le n$. The lower square sum is just $d$, which suffices. Otherwise $n\ge2d\ge Q+1$. Since $d\le n/2$, the factor $d(n-d)/(n-1)$ is at least $(Q+1)^2/(4Q)$. To see this, take the smallest allowed $d=(Q+1)/2$ in the continuous range and then $n=Q+1$. Using $w\le Q^2/4$, (4) is at least
$$
        \frac{(Q+1)^2}{4Q}\left(1-\frac1Q-\frac{Q}{4(Q+1)^2}\right)
                              \ge\frac Q4 .
$$
The final inequality reduces to $(3Q+2)(Q-2)\ge0$. This covers all the fractional-part terms. Interpolating the two laws proves (3).

For a compact description, round only the sum on $R$ to its two adjacent integers, with the right expectation. Allocate each of the two group totals evenly amongst its slots and randomly permute slots within the group. Every slot is at one of the two integers adjoining its mean, so this is another minimum law. It uses two histogram shapes. Concentration on a single slot uses at most two more. All mixture weights are rational.

## 4. Deletion and examples

For $n\ge Q$ at $\lambda=1/(n-1)$, realizability requires and suffices that $B$ be zero modulo $Q$. When deleting row $i$ use (2) with $n-1$ positions and the **same** $\lambda$. The first limit still holds. The second is equivalent to
$$
                r_i(Q-r_i)\le Q-1,\qquad r_i=(B-b_i)\bmod Q .
$$
This means $r_i=0,1$ or $Q-1$. With both signs present, the residue of $B$ must belong to both $\{0,1,2\}$ and $\{0,-1,-2\}$ modulo $Q$. For $Q\ge4$ the only possible nonzero case is two modulo four. Restriction of a realized deletion gives every smaller row subset. This proves the corollary.

For six rows with two minus signs at modulus four the maximum is $7/45$. The row-deletion example uses $1/5$ and the single-entry example with equal magnitudes uses $1/6$. At modulus twelve the same six signs give maximum $1/11$, determined by ordinary pair nonnegativity. At $n=30,d=7,Q=12$ the answer is determined by the nonzero remainder.

[alphabet_ray.py](proofs/alphabet_ray.py) returns each histogram compressed into triples (positive rows, negative rows, number of such symbols). It checks the three pair sums, including the subtraction of the diagonal. The tests cover 23,040 parameter choices and a depth-300 instance. See [the log](logs/alphabet-ray.log).

~~~sh
python3 -B proofs/alphabet_ray.py --radix 2 2 --rows 6 --minus 2
python3 -B proofs/alphabet_ray.py --radix 2 2 3 --rows 30 --minus 7
python3 -B proofs/alphabet_ray.py
~~~

## 5. Finding a separating sign choice on a general table

There is a complementary computation when no sign vector is supplied. For a fixed list of selected levels, take the signed unit family (3) of [SIGNED.md](SIGNED.md). The terms before the last binary level are one quadratic expression in the first signs $b_i$. The last selected digit, if binary and preceded by another selected level, can use any second list $c_i$, independent of $b_i$. Its minimum is therefore a separate quadratic problem. The integer remainder depends only on $\sum b_i$. For example on four residues there are $2^{2n-3}$ directions in (4) for even $n$, but the two optimizations can be done separately.

[sign_oracle.py](proofs/sign_oracle.py) processes the vertices in order. For each partial assignment it keeps the signs of already processed vertices adjacent by a nonzero cost to an unprocessed one, and the number of minus signs modulo $Q/\gcd(2,Q)$. That counter determines the final remainder. On adjoining one vertex, add the terms ending there. Two assignments with the same retained state have identical possible further costs. Keep just a minimizing one, with a witness path. Common sign negation allows the first sign to be fixed to plus. This proves exactness by induction.

If the largest retained set has size $w$, the number of states at one step is at most $2^w\min(n+1,Q/\gcd(2,Q))$. The last-sign problem needs no counter. With no sparsity advantage the algorithm remains exponential. A nonnegative result only settles the tested family. Its negative value comes with explicit signs and, on at most seven binary levels, an exportable price.

~~~sh
python3 -B proofs/sign_oracle.py examples/signed-six.json --mod-four
python3 -B proofs/sign_oracle.py examples/signed-six.json --mod-four --price-output six-check.json
python3 -B proofs/linear_prices.py six-check.json --depth 2
~~~

The price output path must be new. The known six-row obstruction is recovered with slack $-2$ in 65 states across the two computations. A path of 4096 vertices needs 16377 state visits. See [the exact tests](logs/sign-oracle.log).
