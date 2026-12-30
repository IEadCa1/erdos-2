# Direct pricing after deleting a joint divisor class

For the joint marks 15 and 21 one needs a bound on the cost of a restricted list at a smooth root. For 15 this means excluding all columns whose original modulus is divisible by both 3 and 5. Earlier calculations replaced the remaining local divisors by a chain. We can instead use the actual set of remaining divisors in the finite recursion. The shape used at a root persists after all later hits.

## 1. The initial family and its height

Let the initial primes be those through 43. Write $P$ for this block and choose $b=5$ or $7$. Fix a cutoff $K$ in $[12300,12465]$. The first later prime is 47. At a root
$$
                  n=3^u b^v n',\qquad \gcd(3b,n')=1
$$
the remaining coefficients of a later modulus are the divisors
$$
 {\cal D}=\{d:d\mid n,\ 3b\nmid d\}.
$$
Assume $u,v\ge1$. If either is zero the deletion has no effect. The local factor on $3,b$ is the union of $1,3,\dots,3^u$ and $b,\dots,b^v$. Its size is $u+v+1$, so $h=|{\cal D}|=(u+v+1)\tau(n')$. The power of 2 is included in $n'$. Form the root probabilities using the **original** factorization. The new $h$ affects only the input to the continuation.

After a positive exponent $a$ at a later prime $p$, the current family is multiplied by $\{1,p,\dots,p^a\}$. The new height is $(a+1)h$. An exclusion at a subsequent prime $r$ concerns a divisor at most $k_r=\lfloor(K-1)/r\rfloor$. Since $47^3>K$, it can contain at most one earlier later prime to its first power. Thus with $D(x)=\#\{d\in{\cal D}:d\le x\}$ and positive later support $L$ so far, the count is exactly
$$
                  D_L(x)=D(x)+\sum_{p\in L}D(\lfloor x/p\rfloor)
                       \quad (x\le k_r).                             \tag{1}
$$
Any prime in the sum satisfies $p<r$ and $p^2<K$, so the powers through 113 suffice. The pure input is
$$
                 \frac{h}{r-1}-\frac{D_L(k_r)}{r}
                    -\frac{D_L(\lfloor k_r/r\rfloor)}{r^2},
$$
where $h$ now includes previous later hits. Both finite recursions apply as for full roots with the new short counts. In a correction for two successive later primes $r,s$, the count at $\lfloor(K-1)/(rs)\rfloor$ only involves the original short divisors, by the same three-prime test. All such corrections use the same restricted list.

## 2. How far does the short list matter?

For each height $h\le300$ maximize over divisors $d\mid h$ with $d\ge3$. For the local multiplier $d$ choose $u+v=d-1$ with $u,v\ge1$. If $M(t,k)$ is the existing upper bound on the number of divisors through $k$ of an integer with $t$ divisors, then
$$
 \sum_{i=0}^u M(h/d,\lfloor k/3^i\rfloor)
      +\sum_{i=1}^v M(h/d,\lfloor k/5^i\rfloor)                      \tag{2}
$$
is an upper bound. Moving 7 to 5 can only increase a short count. The omitted coprimality restriction in the maximizations is harmless. We can truncate $u$ at seven while reallocating any excess to $v$, since $3^8$ already exceeds every cutoff. Take the minimum with $k$ and $h$. For $h>300$ use $k$. A height at which no local choice exists has no states to evaluate.

Use these bounds for both short counts of the pure input. Record the largest cutoff permitting the nonlinear branch and take the maximum over every greater height as well. Above this threshold only the affine update is possible, even after later hits. In the adjusted value of the direct recursion and the discount of the complementary recursion, this update uses only the current and subsequent adjusted values and the height. There is no need to reconstruct an excluded divisor. Both the largest still-relevant cutoff and the cutoff of the present prime are nonincreasing along the recursion.

## 3. Exact keys in a finite calculation

For a stage and height, retain the original prime-power indicators through the smaller of the two cutoffs of Section 2. Include the previous positive hits from (1) up to that cutoff. If the removed divisor $3b$ can still occur, include its identity. This determines every required count in (1). If it cannot occur then the short list is unaffected by this particular deletion at all subsequent stages. The height still uses the restricted family.

When the only relevant divisor is one, use the entry with no short prime factors in the original height table. This is valid also when every remaining exclusion step is affine. If the height exceeds the table ceiling, all remaining exclusion steps are affine and use the scalar interpolation supplied by the containing program. The two runs check that the critical cutoff there is zero for the excluded families. At a positive hit through the eighth multiplier use the corresponding exact successor, or the containing grid with that multiplier. Beyond the retained multipliers the original upper and lower tail estimates remain valid since only $h$ enters them.

A dictionary stores the result of each request keyed by the stage, the height and the indicators. Lookup compares the whole key. Clearing this dictionary between roots only repeats work. The direct and complementary calculations use different scalar grids, truncation rules for the adjusted values and constructions of $M$ in (2). They share the combinatorial description of the divisor set.

## 4. Lower costs and extra discounts

In the initial accumulation take odd roots up to $10^{12}$ and binary exponents through 24 for the two restricted lists. These limits omit only nonnegative credits. For each such root let $L^0,U^0$ be the lower and upper bounds for the restricted value, and $U$ the full upper value used in the ordinary discount calculation, capped by the linear majorant. In the lower run record the price $\max(0,L^0)$. In the upper run record
$$
                         (U-U^0)_+ .
$$
The latter is an extra discount from the full upper price since the restricted cost is also bounded by that full price. Round root probabilities and the final nonnegative sums down. At each mask and binary depth take the larger of the new discount and the earlier chain discount. Both are taken from the same full upper price. They must not be summed.

An upper bound for the difference of the full and restricted values also follows by subtracting the new lower cost from the full upper cost. Use the lesser of this bound and (7) of [JOINT_PARITY.md](JOINT_PARITY.md). In [MARK_LINKS.md](MARK_LINKS.md) these endpoints determine how much of a full binary law can be subtracted while keeping a nonnegative measure.

The same traversal can collect the lower sum on roots with ternary exponent exactly one. This additional slice uses **all** roots of the ordinary lower traversal and all its binary depths. Its normalization belongs to [LAYERED_TRIT.md](LAYERED_TRIT.md).
