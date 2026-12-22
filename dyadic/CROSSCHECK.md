# A second finite recurrence at 12900

Run `python proofs/crosscheck.py` from the archive root. This calculation uses the same analytic comparison and the same first-bit diagonal as the short proof. It changes the finite recurrence, profile enumeration, initial summation, prime sieve, calculation of the tail and matrix elimination. It is a cross-check of the numerical argument, with no claim of external or formal review.

## Subtracting the continuation from a line

Use the notation of Sections 9–10 of the main paper. With $t=\tau(n)$, continue through $239999$ and define

$$
 D_p(n)=\Lambda_p t-E_p(n)-V_p(n), \qquad
 L_p(n)=\Lambda_{p'}t/(p-1)-B_p(E').
$$

The prime $p'$ is the next prime in the finite calculation. The empty continuation and its slope are zero. Here $D_p$ is a discount, unrelated to the divisor-count function with the same initial in the main paper.

The affine majorant has the identity $\Lambda_p t=c_px+K_{c_p}(\Lambda_{p'}t')$ for $x=t/(p-1)$ and the next divisor count $t'$. Subtract (12) of the paper from it. Putting $z=x-C$, $c=c_p$ and $\rho=1/(1-\min(z,\delta_p))$ yields

$$
 D_p=\min\{K_cD'+c\delta_p,\quad
 K_\rho D'+c\min(z,\delta_p)+(c-\rho)L_p\}.
$$

The two branches agree for $z\ge\delta_p$. The cross exclusion in $B_p(E')$ is at most $(t/p)\sum_{q>p}c_q/q\le\Lambda_{p'}t/(p-1)$. Thus $L_p\ge0$. The positive kernels and the first branch give $0\le D_p\le\sum_{q\ge p}c_q\delta_q$. These bounds handle the geometric tails in both directions.

In the program, let $m=D'_0$ be the miss and $A=B_p(D')$. At $z<\delta_p$ the second expression is evaluated as $m+c(z+L_p)+\rho(A-L_p)$. Although $L_p$ appears with both signs, the net coefficient $c-\rho$ is nonnegative. Bounds on it are passed in a single consistent direction. Reversing the direction of the rounding of $D$ is necessary when recovering $V$.

## Grid and state space

With no exclusions, $D(t)=\Lambda t-V(t)$ is concave and vanishes at zero by (1) of the main paper. It is constant above $196608$ since all remaining steps there are affine. Use lower chords and upper estimates $D(l)t/l$ when $t\ge l>0$, clipped to the constant ceiling. Unit grid steps persist to $3072$ and then double. For $t>12000$ all remaining steps with exclusions are affine, so the discount equals its no-exclusion version. The table uses units $2^{-39}$. On a hit the no-exclusion calculation explicitly sums multipliers 2 through 7, the profile calculation through 8. The residual conditional mean above these ranges is bounded by zero and the intercept sum.

The small-divisor maximum for $t\le400$ is computed from multiplicative partitions $t=\prod(a_i+1)$, assigning the larger exponents to smaller primes. Lowering a prime can only lower its divisors. For primes $r<s$ with exponents $a<b$, swap the exponents. Pairs of divisor powers with both exponents at most $a$ are unchanged. Pair the remaining divisors with their exponent swaps, which make them smaller. This proves the maximum is safe. Larger $t$ use the trivial maximum equal to the cutoff.

`discount.cpp` stores requirement masks for each small divisor and uses a hash table with full key comparisons. It extends the mask method of [the earlier residual calculation](https://github.com/IEadCa1/covering-systems-c90/blob/0b278c19dd8651c9c7f03477550ddcc59ac0fc71/proofs/upper/residual.cpp). We enumerate all $4326835$ full 31-smooth integers $n\le10^{13}$ with the binary prime included. For even $n$ we evaluate $V(n)$ from below and $V(n/2)$ from above, grouping their difference by odd support and whether the binary exponent is exactly one or higher. Multiplication by the common rounded-down weight $\prod_{p\in O}(1-1/p)/n$ includes the factor $2^{-v_2(n)}$. Omitted differences are nonnegative. For the total upper estimate subtract the downward-rounded sum of $D+E$ from the upper linear expectation. For the odd base use the unweighted bound $J_{\rm o}\le M$.

## Tail under two tilted distributions

`tilted.py` uses the alternate tilt of [the earlier comparison](https://github.com/IEadCa1/covering-systems-c90/blob/0b278c19dd8651c9c7f03477550ddcc59ac0fc71/proofs/UPPER.md). For the middle range tilt the product by its first moment. Under this probability law the normalized hinge is $(1-t/H)_+$. A block upper bound uses the product law at the right end of the block and the smallest threshold $t$ in it. This is valid by monotonicity along every trajectory. Blocks do not cross changes of rate. The lower sublaw calculates the discount $\min(1,t/H)$, paying the missing mass at full price.

Under the cubic tilt, a nonnegative factor $Y$ contributes the normalized integrand $(27/4)(t/Y)^2(1-t/Y)_+$. It is at most one. The program maximizes on each gap of a lower mass table for the later product, paying the missing tilted mass in full. The earlier factors cost their third moment by the product bound for the cubic envelope. Probability tables have scale $2^{80}$. The final prime inequality is shared with Section 11 of the paper. All band choices are checked.

## Results and shared parts

The finite upper estimate is $0.8375070424770623$, the later tail is at most $0.0012302382230756$, and the excess upper estimate is $0.0025652125859668$. With the safe coefficient $0.851$, the 4096-variable comparison gives a credit at least $0.0026461995592699$. These bounds alone separate the two sides. The main paper's tighter direct calculation and this one both use the same frozen schedule, the old-axis reasoning and the parity graph construction. Reusing a diagonal is permissible because the new matrix is reconstructed and tested in full.
