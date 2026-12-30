# Replace a down-set of old divisors by a single chain

Suppose a distinct covering system has least modulus at least 10,001. Delete all rows with moduli divisible by $b$, where the prime factors of $b$ are at most 31. If we can prove that some positive mass remains uncovered by the other rows, it must have been covered by the deleted rows. We want a quantitative charge on the original moduli.

The difficulty is that the divisors of a given root that survive the deletion usually do not form a product of prime-power chains. This note gives a uniform way to use a product-table verifier on these more general families. It also recovers the prime-power cap as a special case. We take the initial primes through 31 and the archived rates. All claims have the same mathematical qualifications as the main comparison.

## 1. How to use the ordinary table

Use uniform old coordinates and choose the distortion kernels from the retained rows only. With $P$ the initial block, write $s_I$ for the avoidance probabilities of the retained old rows. Let $\widehat Q_I$ be the initial avoidance polynomial with all old multiples of $b$ removed, regardless of whether the original list contained them. At a support $S$ containing the prime factors of $b$ the full reciprocal mass to remove before subtracting small exceptions is
$$
                    \frac1b\prod_{p\in S}\frac{p^{\mathbf1_{p\mid b}}}{p-1}.
$$
Remove the contribution of the multiples of $b$ below 10,001 from this amount. Use zero on other supports. The verifier recomputes the polynomial at every subset and its positive comparison weights $\widehat{\mathcal W}$ by Section 4 of the paper.

Scale by $\lambda=\widehat Q_P/s_P\le1$. A fixed old event with support $S$ has scaled mass, including old survival, at most $\widehat Q_{P\setminus S}$ times its uniform probability. This follows by keeping avoidance only off $S$ and using the ratio bound.

At a completely nested old root $R$, each later coordinate $u$ has column count
$$
             n_u(R)=\#\{d:d\mid R,\ b\nmid d,\ du\ge10001\}.          \tag{1}
$$
This uses that the later factor $u$ is coprime to $b$. Completion and the descending old-prime comparison apply to this restricted list. In particular adding a prime power enlarges a root by divisibility and never decreases (1). The resulting upper expression is a sum over the original roots with their original geometric probabilities and weights $\widehat{\mathcal W}$.

### A finite dominance test

Write $R=NM$, where $N$ is the part on the primes of $b$. Let
$$
     D=\{d\mid N:b\nmid d\},\qquad l=|D|.
$$
This is a nonempty down-set under divisibility. An ordinary Cartesian root can represent an upper comparison for these $l$ choices. Take a prime $q\in P$ not dividing $M$ and use the surrogate root
$$
                            R'=M q^{l-1}.
$$
List the $l$ members in increasing order as $d_0,\ldots,d_{l-1}$. It suffices that
$$
                 d_i\le q^i\qquad\text{whenever } q^i\le B,              \tag{2}
$$
where $B\ge\lfloor10000/37\rfloor$ is the largest short exclusion used by the table.

Indeed send $d_i$ to $q^i$ and leave the divisor of $M$ unchanged. The images are distinct because $q\nmid M$. For $q^i>B$ even the smallest later factor 37 already produces a permitted modulus. Otherwise (2) preserves eligibility. The whole vector in (1) is therefore dominated by the ordinary counts of the surrogate root. Monotonicity of the joint comparison proves the desired upper estimate.

A choice of $q$ always exists. Take the largest prime dividing $b$. If $d_i$ has $a$ prime factors counted with multiplicity, all $a$ proper predecessors along a divisor chain from 1 are in $D$. Thus $i\ge a$ and $d_i\le q^a\le q^i$. The same proof applies to any nonempty down-set on a chosen group of prime axes. Only the formula for its size has to change.

We can often use a smaller prime, including one absent from the root. For instance at $b=69$, $N=69$ the surviving set is $\{1,3,23\}$. When $5\nmid M$ the chain $1,5,25$ is valid. When $5\mid M$ this particular substitution could cause collisions. The code checks coprimality on the actual root.

This substitution is made **inside the final weighted sum**. The surrogate, its factorization and even its chosen prime may vary from root to root. There is no requirement that the map preserve the covering property, or that these maps be increasing along the support tree. The support used for the old weight must remain that of $R$. The monotonicity needed for ordered insertion was already proved on the actual restricted list.

## 2. A batch calculation for many integers

The program [chains.py](proofs/chains.py) inserts [chain.hpp](proofs/chain.hpp) next to the old root summation in either the direct or complementary finite recurrence. The underlying continuation values are built only once. Use the original unrestricted comparison at $R$ if $b\nmid R$, or if the odd part exceeds $10^{11}$, or if the binary exponent exceeds 18. If $b\mid R$ we have
$$
            l=\prod_{p\mid b}(e_p+1)-
                       \prod_{p\mid b}(e_p-v_p(b)+1),\qquad e_p=v_p(R).
$$
The new height $l\tau(M)$ is no larger than $\tau(R)$.

Generate the available small divisors of $N$ by filtering the enumerated odd divisors, adjoining permitted powers of two and testing $b\nmid d$. For (2) one needs only the ordered list through $B$. Try candidates in increasing order, ignoring 2 if the binary axis is outside the group. The last member of the initial block that divides $b$ suffices by the down-set argument.

Clear the prime-power indicators of the group. Insert the powers of $q$ up to $q^{l-1}$ that are no larger than $B$. The short divisor list is the product of the unchanged small divisors off the group with those powers, including 1, and restricted to $B$. These are exactly the height and signature inputs used by the ordinary recurrence. They describe a genuine product of powers of initial primes, even if writing out the full surrogate as an integer would exceed the machine type.

Let $L_R$ be the original linear upper estimate at height $\tau(R)$, $d_R$ the original lower discount and $V'$ the new upper value. The extra discount is
$$
                  \big(L_R-V'-d_R\big)_+ .
$$
The two discounts together correspond to the smaller of the old and surrogate upper bounds. This remains valid even if rounding makes the surrogate worse. With each original root mass rounded down, accumulate this nonnegative quantity separately by support and binary depth and round down again at the ordinary price scale. Add it to the original lower discount. The first moment used in the linear bound is unchanged. No truncation estimates on the surrogate distribution are needed.

For the infinite tail take $T=0.001219$, larger than the ordinary tail beyond 239999 for the original weights. Using the full old allowances, the same retained system has a valid tail bound at scale $Q_P/s_P$, with $Q_P$ the original polynomial. Restoring the scale above gives $T\widehat Q_P/Q_P$. With $J_b$ the changed finite estimate, the scaled mass of points missed by all retained rows is strictly greater than
$$
                         H_b=\widehat Q_P-J_b-T\widehat Q_P/Q_P.     \tag{3}
$$

## 3. Original row counts and a fourth ternary digit

For each possible original modulus $m=bt$ the deleted row costs at most
$$
       \frac{\widehat Q_{P\setminus \operatorname{supp}_P(bt)}}{bt}
                \prod_{\substack{r\mid t\\r>31}} c_r ,
$$
with one factor per prime. This uses the preceding old probability estimate and the conditional density bound at every later prime. Sort upper prices of distinct rows with $t\le30000$ and use the same uniform remainder bound as in [AXES.md](AXES.md) on larger $t$. The smallest number of prices whose sum exceeds $H_b$ gives a lower bound on the true count. There is no restriction on the prime factors of the original moduli.

In particular, for every $39\le b\le78$ supported on the initial primes the calculation forces at least 140 distinct original multiples. It also forces the other individual divisibilities listed at the end of [chains.py](proofs/chains.py).

At $b=81$ the retained measure and its missed set ignore all ternary digits beyond the first three. Each of the three fourth-digit values, summed across parents modulo 27, receives exactly a third of that mass. The true price test at $H_{81}/3$ therefore applies to each choice of one lift per parent. The analogous test at $H_{81}$ counts all original multiples.

Fix three shifts agreeing on all other axes and through the first three ternary digits, and cycling the next trit. Sample a missed point in lift zero and use the shifts to obtain points in lifts one and two. Each needs a deleted row. Choosing a hitting row in fixed order gives a triple of rows lying over the same parent and compatible at the other primes. The row classes in the three parts are distinct. The selected mass incident to a fixed row is bounded by its own price by invariance.

For two parts the minimum size of a vertex cover is at least the price count at $H_{81}/3$. The bipartite matching theorem gives that many disjoint pairs. For all three parts a maximal matching supplies a vertex cover by taking all its endpoints. Thus at least one third of that price count, rounded upwards, is a lower bound for the size of a disjoint family of triples. Each triple has a common parent, which may vary between triples. This does not require an analogue of the bipartite matching theorem in three parts.

~~~sh
python3 -B proofs/chains.py
python3 -B proofs/chains.py --alternate
~~~
