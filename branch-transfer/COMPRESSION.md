# Compressing prime alphabets while keeping the minimum modulus

Two elementary operations turn a test for a bounded largest prime into a necessary condition on an arbitrary least common multiple. The first preserves the number of possible prime axes. The second removes an entire axis by coding its digits on a different one.

Let $N=K-1$. Only moduli strictly greater than $N$ are allowed. Regard a finite system as cylinders in the product of the digit spaces of its least common multiple. A row with prime part $p^e$ prescribes its first $e$ base-$p$ digits, with the least significant digit first. A cover restricts to a cover of any subproduct. Preimages of a cover under any map still cover the source, and enlarging any preimage preserves this property.

## 1. Rank projection

List the distinct prime factors of the least common multiple above $\sqrt N$ as $q_1<\cdots<q_s$. Write $p_i$ for the $i$th prime above $\sqrt N$, so $p_i\le q_i$. We can replace all $q_i$ by $p_i$ without losing the lower cutoff or introducing duplicate moduli. Some rows may disappear.

A row that would fall below the cutoff must have exactly one prime above $\sqrt N$ to the first power, since any two such factors, including repeats, already have product greater than $N$. At axis $i$ the only possible offending rows have modulus $q_i d$ with
$$
        \lfloor N/q_i\rfloor < d \le \lfloor N/p_i\rfloor.
$$
There is at most one row for each such $d$ by distinctness. The interval contains at most $q_i-p_i$ integers. Indeed $N/p_i-N/q_i=N(q_i-p_i)/(p_iq_i)\le q_i-p_i$, an integer upper bound on the difference, so the same inequality holds after flooring both endpoints.

Remove every first digit at $q_i$ specified by an offending row. At least $p_i$ digits remain. Choose $p_i$ of them and map the $p_i$ symbols bijectively to these choices. On all higher digits choose any injection of this size. Apply the restrictions simultaneously. Every surviving row now has modulus greater than $N$. The map on prime names is injective, so two distinct exponent vectors remain distinct. Empty preimages are discarded.

A consequence is that if no such cover has largest prime at most $L>\sqrt N$, then every such cover has at least $1+\pi(L)-\pi(\sqrt N)$ distinct prime factors above $\sqrt N$. Another consequence concerns the **least** possible LCM among systems satisfying the cutoff. In that system the primes above $\sqrt N$ form an initial segment of the primes above $\sqrt N$. A gap would give a strictly smaller LCM after projection.

## 2. Coding a large axis on an existing axis

Take two primes $p<q$, with $q$ in the LCM. Let $a$ be the largest exponent of $p$ in the system, possibly zero. Set $L=2a+1$. The following condition is sufficient for a cover with a strictly smaller LCM and the same lower cutoff to exist:
$$
 q>p^L,\qquad
 p^L+\lfloor N/p^{a+1}\rfloor-\lfloor N/p^{2a+2}\rfloor\le q.\tag{1}
$$

Leave all rows not involving $q$ unchanged. For a row of modulus $q^e p^f d$ with $e\ge1$, $0\le f\le a$, $(d,pq)=1$, the proposed new modulus is $p^J d$, where
$$
                     J=(a+1)e+f.
$$
The pair $(e,f)$ can be recovered from $J$ by division by $a+1$. Moreover $a<J\le eL$. These facts ensure distinctness, including against unchanged rows.

For each $e$ separately forbid the $e$th base-$q$ digit of every row for which $p^J d\le N$. The number of forbidden digits is at most the number of such rows. Counting only the restriction $p\nmid d$ bounds this by
$$
\begin{aligned}
 &\sum_{f=0}^a\left(
 \left\lfloor N/p^{(a+1)e+f}\right\rfloor-
 \left\lfloor N/p^{(a+1)e+f+1}\right\rfloor\right)\\
 &\hspace{8mm}\le
 \lfloor N/p^{a+1}\rfloor-\lfloor N/p^{2a+2}\rfloor.
\end{aligned}
$$
For every $f$ the underlying interval of possible $d$ is largest at $e=1$. The restriction on the original $q^e p^f d$ could only reduce the count.

By (1) we can map each block of $L$ base-$p$ digits injectively to a permitted base-$q$ digit. To map a point into the old product, keep its initial $a$ base-$p$ digits on the $p$ coordinate and encode successive disjoint blocks of length $L$, starting at the first digit, on the $q$ coordinate. The two coordinates can be dependent in this map. Every surviving prescription of $e$ base-$q$ digits fixes all $eL$ digits of the corresponding blocks. The old prescription of $f$ base-$p$ digits is then either consistent or impossible. Drop impossible rows and truncate the $eL$ fixed digits to $J$. This enlarges the preimage and keeps a cover. Offending rows were already eliminated by their last specified $q$ digit. If the largest exponent of $q$ was $E$, the new $p$-part of the LCM divides $p^{a+(a+1)E}$, smaller than $p^a q^E$. This proves the assertion.

## 3. Application at $N=10000$

The numerical certificate [rank.py](proofs/rank.py) excludes the 596 primes from 47 through 4493 as a complete continuation after the first fourteen primes. All moduli in this test must exceed 10000. It uses three binary levels, the sibling constraints, the joint comparison of [MIXED.md](MIXED.md), the transfers through [HIGHER.md](HIGHER.md) and a separate finite schedule. There is no prime tail. Rates are at most $10/3$. The linear exclusion allowance in the direct computation holds because
$$
 \frac{10}3\,10001\left(\frac1{36}+\frac1{3\cdot36^3}\right)<1024.
$$
This integral majorizes the sum of the reciprocal squares and fourth powers used in the exclusion bound. The comparison with complementary discounts is available with `--alternate`.

Subject to this numerical exclusion, any system at this cutoff has at least **586 primes above 100**, of which at least **502 exceed 600**. Its largest prime is at least 4507. The first product bound from the primes above 100 alone is $3.020\cdot10^{1883}$.

## 4. A deficiency inequality for every system

For primes $p\le100$ define
$$
  h_2=6,\quad h_3=4,\quad h_5=3,\quad h_7=h_{11}=h_{13}=2,
  \qquad h_p=1\quad\text{otherwise}.
$$
Let $M$ denote the LCM of an arbitrary system satisfying the cutoff. Call a prime $p\le100$ deficient if $v_p(M)<h_p$, including absent primes. Let $d$ be their number and $s$ the number of distinct prime factors above 100. Then
$$
                    \boxed{s\ge586+d.}
$$

Indeed (1) holds for every deficient exponent and every $q\ge4507$, as checked in [alphabet.py](proofs/alphabet.py). Fold the current largest prime onto each of the originally deficient coordinates in turn. Before each step the transformed list is still a distinct cover at the cutoff, so it must have a prime at least 4507. A fold can only remove factors from the other small coordinates. Thus every remaining deficient coordinate is still deficient when its turn comes. Each fold decreases the count of large primes by at least one. After all $d$ steps that count must still be at least 586.

In particular $M$ has at least $586+d+(25-d)=611$ distinct prime factors. This argument establishes the following size bound as well. Use the first 586 primes above 100 to bound the product of the smallest 586 large factors from below. Each additional factor is at least 4507, more than every target power $p^{h_p}$ for $p\le100$. The $d$ additional factors can therefore compensate numerically for all $d$ deficient coordinates. Consequently
$$
 M\ge 2^5 3^3 5^2\cdot7\cdot11\cdot13\!\prod_{p\le4507}p
 >1.505\cdot10^{1927}.
$$
The product is a numerical lower bound. An arbitrary system need not contain these specific primes in this argument.

Independently [HEIGHT.md](HEIGHT.md) proves that every such system has $v_2(M)\ge7$. Raise the target exponent at 2 to seven. This produces no new deficiency, hence never calls for a fold at 2. The product lower bound can therefore be doubled. The resulting product strictly exceeds $3.011\cdot10^{1927}$, using the full integer value before decimal rounding.

The file [Compression.lean](lean/Compression.lean) checks the floor inequality and the range and uniqueness of the new lengths. The full covering arguments above, and the numerical exclusion, are outside the scope of that file.
