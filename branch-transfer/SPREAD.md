# How many actual labels must occur?

This note extends the [actual-row tests of Zhou](https://github.com/IEadCa1/erdos-2/tree/52f907582de7ee0c6eed0a1bc4497803ee452b6e/dyadic) to a family of mixed moduli. We use two independent estimates of the missing mass, each conditional on the same comparison principles as in the main paper. The novelty sought here is a test involving **one label modulo a product**, combined with a way to obtain lower bounds for a whole row of the sorted residue histogram.

## Results at 10001

Suppose every modulus of a finite distinct covering system is at least $K=10001$. Call a row eligible if its prime factors are at most $239999$ and at most nine distinct prime factors exceed 31. This is the convention in Section 14 of Zhou's dyadic paper. A later row has at least one prime factor above 31.

For $b$ composite with at least two prime factors, take only eligible rows **whose modulus is a multiple of $b$**. Sort their counts at the $b$ possible residues in decreasing order. The table gives simultaneous lower bounds, by position in this sorted list. A blank gives no information.

| $b$ | First | Second | Third | Fourth |
|---:|---:|---:|---:|---:|
| 6 | 1579 | 768 | 244 | |
| 12 | 698 | 335 | 132 | 17 |
| 18 | 318 | 146 | 54 | 6 |
| 24 | 216 | 99 | 38 | 7 |
| 30 | 159 | 73 | 29 | 7 |
| 36 | 87 | 38 | 13 | 2 |
| 48 | 33 | 13 | 4 | |

In particular four different labels modulo 12 must occur. Matching separately modulo four and modulo three is insufficient for this assertion. Among eligible later rows alone the first three counts modulo 12 are at least 496, 196 and 46. The later-only ranking may be different.

For prime powers first take the minimum over the $p$ lifts of each residue modulo $p^{d-1}$ and then sort these minima. The first two lower bounds at $4,8,16,32,64$ are respectively $(1650,329),(609,170),(198,58),(51,13),(7,1)$. Thus for instance **each of the four residues modulo four occurs on at least 329 eligible multiples of four**. Each of the three residues modulo three occurs on at least 2045 eligible multiples of three, at least 852 of which are later rows.

There is also a different statement at 12. Use rows whose moduli are divisible by **4 or 3**, and count a row at $x$ if it meets $x\bmod 12$, i.e. its actual label agrees with $x$ modulo the gcd. Each of the twelve cells meets at least 666 such eligible rows. For at least one parity all six cells meet at least 807. At 24 the analogous test with 8 or 3 gives at least 87 at every cell. In this version a row can be counted on several cells. None of these statements asserts a covering exists at this cutoff.

## 1. Delete a family before choosing the probability measure

Use $P=\{2,3,5,\ldots,31\}$, $O=P-\{2\}$ and the original common schedule of the dyadic archive. All $Q$ values without a hat use the full old list at $K$. In the program a positive code $b$ deletes multiples of $b$. A negative code $-b$ deletes multiples of **any** maximal prime power dividing $b$. Here $b$ is $P$-smooth. For example $12$ means divisible by both 4 and 3, and $-12$ means divisible by at least one.

Keep only the other rows with largest prime at most $L_0=239999$. Start with the uniform measure on the old axes, and use Section 2 of *Residue contrasts in distinct covering systems* on this retained list alone up to $L_0$. Let $F$ be the event that no retained row hits, including the retained old rows. The full cover forces a deleted row or a higher-prime row to hit on $F$. In this note $F$ denotes an event, with a different meaning from the cost function of the main paper.

Write $\gamma$ for a constant scaling of this probability measure, at most one. We will prove $\gamma\Pr(F)\ge H$ separately in Sections 3 and 4. In each case use upper bounds $B(S)$ for $\gamma$ times the uniform probability of avoiding all retained old rows supported off $S$. It suffices to upper-bound avoidance of just those off $S$ with odd modulus in Section 3. Thus for any old condition on axes $S$ of volume $v$, the part of $F$ satisfying that condition has scaled mass at most $v B(S)$.

An individual row of modulus $m$ with largest prime at most $L_0$ has price
$$
          \pi(m)=\frac{1}{m}\prod_{\substack{r\mid m\\r>31}}c_r .
$$
For $g=\gcd(b,m)$ a compatible cell $x\bmod b$ can receive from this row at most
$$
           B(\operatorname{supp}_P(bm))\,\frac{g}{b}\,\pi(m) .       \tag{1}
$$
Indeed the uniform old condition has the extra factor $g/b$, and each positive later prime power costs at most $c_r/r^e$ conditional on the preceding axes. Primes not required by the row integrate to one. The conditions used for $B$ avoid all axes in the old condition, as required for independence. A row meeting the grid at multiple cells can use (1) once per cell, never twice at one cell.

## 2. Count without guessing the labels

For a prime power $b=p^d$ set $u=p$. For a positive code with two or more prime factors set $u=1$. For a negative code set $u=\prod_{p\mid b}p$. Put $m_0=b/u$. There are $m_0$ parents modulo $m_0$, each with $u$ children modulo $b$.

When $u>1$ the retained list ignores the last digit at each prime of $u$, as well as all its higher digits. Both the earlier distortion kernels and $F$ are unchanged by those digits. Consequently the child masses of $F$ are identical within a parent. When $u=1$ nothing is required. At each parent choose a child with the smallest number of compatible eligible rows in the deleted family. Sort the resulting minima in decreasing order. Remove the $r$ parents with largest minima. The chosen children of the others have combined scaled mass at least
$$
                 \frac{H-r B(\operatorname{supp}m_0)/m_0}{u}.
$$
Subtract an upper bound $T$ on the total possible contribution of all ineligible rows, given in Section 5. Denote the result by $D_r$. This subtraction is **after** division by $u$. The exceptional rows may be entirely concentrated on the chosen children.

List the upper prices (1) for the candidate deleted moduli in decreasing order, with one copy per modulus. Let $n(y)$ be the minimum number of terms needed to reach $y$, zero for $y\le0$. For a positive code the $(r+1)$-st minimum satisfies
$$
                 N_{r+1}\ge \left\lceil n(D_r)/(m_0-r)\right\rceil. \tag{2}
$$
Every row in this test meets at most one child, since $b\mid m$. For a negative code use
$$
                 N_{r+1}\ge n\big(D_r/(m_0-r)\big).                \tag{3}
$$
To prove (3), if each remaining chosen child has at most $N_{r+1}$ compatible rows, each receives at most the sum of the $N_{r+1}$ largest prices. This permits repetitions across different parents. To count only later rows for a positive code, first subtract $\sum B(\operatorname{supp}m)/m$ over all allowed deleted old rows from $D_r$. Omit those rows from the price list. Compute the ranks anew.

## 3. Estimate from the full scalar calculation

This part works for either family. The rule for deleting a modulus depends only on its $P$-part. Scale by $\gamma=Q_O/s_O$, using the retained old odd rows in $s_O$. Then $B(S)=Q_{O\setminus S}$ by the ratio inequality. Apply the initial comparison on the retained old survivors. It majorizes the probability of a hit by a retained later row. It does not require the retained system to cover. Subtract this bound from $\gamma s_P=Q+\sum\ell_i$.

We may upper-bound the later cost by completing all nondeleted candidates through $1\,500\,000$. This is only an upper estimate, with no change to the underlying probability law defining $F$. Use the positive weights $\omega$ from [COUNTING.md](COUNTING.md). The deficit coefficient $1-g_i$ is at least $0.865$ by the complete scalar table. We obtain
$$
      H=Q+E_{\rm old}-J_{\rm fin}+V+G,                            \tag{4}
$$
where $J_{\rm fin}$ is the full finite scalar upper before deletion, $V$ is a lower saving in that scalar, and $G$ is the further saving from the joint recursion on the nondeleted list. No tail is charged inside (4).

### Old component

Let $v_S$ be the reciprocal mass of all allowed old even rows with odd support $S$ and $v'_S$ the part deleted. Let $a_S$ be the reciprocal mass of deleted old odd rows whose support meets $S$. The missing-row argument of [DENSITY.md, Section 7](DENSITY.md) gives
$$
 E_{\rm old}=0.865\sum_S W_S
       \left[v'_S+(v_S-v'_S)\frac{a_S}{1+a_S}\right].
$$
The support sums are computed by products of geometric series, subtracting the moduli below the cutoff. For a union use inclusion-exclusion. The $a_S$ are calculated by subtracting the mass off $S$ from the whole deleted odd mass.

### Scalar component

At a smooth root $N$ put $t=\tau(N)$ and let $v$ count its divisors in the deleted family. Thus $v=\tau(N/b)$ on a multiple of $b$ for positive codes, and zero otherwise. For negative codes $t-v$ replaces each factor $1+\nu_p(N)$ at $p\mid b$ by $\min(1+\nu_p(N),\nu_p(b))$.

Before the terminal prime $p$ let $\ell$ be the number of earlier rough hits, $M$ the product of one plus their exponents, and $k=\lfloor10000/p\rfloor$. Write $d,h$ for upper bounds on the number of divisors of $N$ through $k,\lfloor k/37\rfloor$, respectively. Use $d',h'$ for the corresponding deleted divisors. These counts suffice since $37^3>10000$. A candidate at the first terminal power that fails the cutoff has at most one earlier rough prime to its first power. Thus lower counts at the first power are
$$
        X=t 2^\ell-d-\ell h,\qquad Y=v 2^\ell-d'-\ell h'.
$$
They are nonnegative. The true counts are at least these plus $t(M-2^\ell)$ and $v(M-2^\ell)$, respectively. Every eligible first power has every higher terminal power as well. For the full load $x$ and deleted load $y$, the scalar saving is $c_p\min((x-\delta_p)_+,y)$. It is therefore at least
$$
 \frac{c_p}{p-1}\left[
 (X-a)_+-(X-Y-a)_+
        +\mathbf1_{X>a}\,v(M-2^\ell)\right],\qquad a=(p-1)\delta_p. \tag{5}
$$
For $X>a$, both arguments of the minimum increase by at least the last summand. For $X\le a$ use zero.

Accumulate the probabilities $P_\ell$ of the hit counts and $E_\ell=\mathbb E[(M-2^\ell)\mathbf1_{\{\ell\text{ hits}\}}]$. On a new prime with hit probability $u=c_p/p$ the update of $E_\ell$ is
$$
 (1-u)E_\ell+u\left[(2+1/(p-1))E_{\ell-1}
                           +2^{\ell-1}P_{\ell-1}/(p-1)\right].
$$
This follows from the conditional mean $2+1/(p-1)$ of the new divisor multiplier on a hit. Omit the incoming term for $\ell=0$. Both arrays are rounded down at $2^{60}$. Group the primes by $k$. For each group and hit count sort the $a$ values and use cumulative sums to evaluate both hinges in (5) as a **single nonnegative difference with common weights**. The excess term uses the cumulative weight strictly before $X$.

Keep $\ell\le14$ and $N\le10^{12}$, with $\eta\omega(\operatorname{supp}N)/N$ rounded down at $2^{60}$. Here $\eta=\prod_{p\in P}(1-1/p)$. Compute the divisor exclusions individually for $N\le10^6$. Above that use the smaller of the total divisor count and the number of possible integers in the range, restricted to deleted integers for the deleted counts. The average at a fixed root is rounded down at $2^{36}$ before applying its old weight.

### Joint component

After deletion write $t_0=t-v\ge1$. Apply (10) in [DENSITY.md](DENSITY.md) to the nondeleted completed list. At a terminal prime $q$ and with $L$ other earlier rough hits put $k=\lfloor10000/q\rfloor$, $n=t_0 2^L$. Adding a marked hit increases the first-power count by at least $n-\lfloor k/37\rfloor$ and gives at least $2n-k$ eligible first powers altogether. Thus the hinge increase before the factor $c_q/q$ is bounded below by
$$
             \max(0,\min(n-\lfloor k/37\rfloor,2n-k-q\delta_q)).
$$
For the upper bound on the current load on first-power prefix paths use
$$
 \frac{n}{q-1}-\frac{\mathbf1_{k\ge1}}q-\frac{\mathbf1_{k\ge q}}{q^2}.
$$
The divisor 1 is never deleted. Use the backward and forward recursions of [RESIDUAL.md, Section 5](RESIDUAL.md) with counts through six, primes through 4999, and $1\le t_0\le500$. Ignore all other nonnegative savings. The same root truncation and weights as for (5) apply. The checked integer calculation [spread.cpp](proofs/spread.cpp) uses scale $2^{48}$ internally for this step.


## 4. A different estimate after removing old prime powers

For a single odd prime, a power of 2, or a union of a power of two and whole odd-prime axes, we can first remove those axes from the upper comparison. There is also a useful estimate for a product $2^a p$ with $p$ odd prime and $2^a\ge p$. In this section use the joint continuation only through $L_0$, with the original upper table from the dyadic proof.

Define $\widehat Q$ using only old moduli not in the deleted family. At old supports this means omitting the erased axes $E$ and reducing the mass of allowed even rows when necessary. The upper calculation at a set $I$ of remaining old primes that includes 2 is simply
$$
 \widehat Q_I=Q_{I-2}
              -\sum_{S\subseteq I-2} \widehat v_S Q_{I\setminus(\{2\}\cup S)}.
$$
Here $\widehat v_S$ is the allowed reciprocal mass of retained old even rows of odd support $S$. On the remaining odd axes no further restrictions are required for the families in this section. The program checks positivity of every polynomial and of the resulting signed support weights from Section 4 of the paper. An unused binary coordinate can stay in the calculation with no even rows.

Use the normalization $\gamma=\widehat Q_{P\setminus E}/s_P$ for the actual retained old list. Here
$$
           B(S)=\widehat Q_{P\setminus(E\cup S)}.
$$
The ratio bound applies directly. The pressure $H$ is $\widehat Q_{P\setminus E}$ less a finite joint upper estimate for the retained later cost with these signed weights. As before the estimate uses the joint value on the completed **retained** candidates, since every modulus has at most one row. The hit support of the geometric root is taken before changing its exponents in the evaluation of the cost.

**Whole odd primes and a binary cap.** In the table of root costs, restrict the odd support to a miss at every erased prime. Divide by the product of their miss probabilities. If multiples of $2^a$ are deleted, use $F(2^{\min(e,a-1)}N)$ at binary depth $e$. The entire mass from $e\ge a$ is $2^{-a}$ and has the same cost as depth $a-1$. This handles for example the test deleting all multiples of 4 or 3.

**Single products and a binary embedding.** Now delete only multiples of $b=2^a p$, $p$ an odd prime, $2^a\ge p$. At a nested root $2^e p^j N$ with $p\nmid N$ and $N$ odd, the cost needs no change if $e<a$ or $j=0$. Otherwise the permitted factors on these two axes are
$$
          1,2,\ldots,2^e\ \text{in powers of 2},\qquad
          p^v,2p^v,\ldots,2^{a-1}p^v\quad(1\le v\le j).
$$
In increasing numerical order their consecutive ratios are at most two. Within one list this is immediate. On adding the list starting at $p^v$, its first term is at most twice the preceding list's maximum since $p\le2^a$. The merged lists retain this property. Starting at one, their $k$th term, numbered from zero, is thus at most $2^k$. Map the factors in order to $1,2,\ldots,2^{e+aj}$ in powers of two.

This is an injection increasing each factor weakly. It takes every retained column above the cutoff to an allowed column in the ordinary input with root $2^{e+aj}N$, leaving all other factors alone. The remaining-modulus coordinates can therefore only increase. No row of the actual covering is replaced. This comparison acts on the counts in the nested upper calculation.

For an odd support containing $p$, the ordinary table for the support with $p$ removed includes a miss of probability $(p-1)/p$. The ratio for exact positive exponent $j$ is $p^{-j}$. Thus the embedding uses weights $2^{-e-1}p^{-j}$ on the larger binary exponents. Their entire first moment in $1+e+aj$ over $e\ge a,j\ge1$ is
$$
          2^{-a}\big((a+2)/(p-1)+ap/(p-1)^2\big).
$$
Use the joint table through depth 28 and apply the ordinary linear bound to the remaining first moment. These computations are in [cylinders.py](proofs/cylinders.py). For $b=12$ this gives survival at least $0.8670469034232233$ and finite cost at most $0.6021330973691999$.

## 5. The two exceptions and the sorted prices

The later-prime tail begins just above $239999$. Continue the same distortion law after that prime using the actual higher-prime rows. The earlier marginals, hence $F$, are unchanged. The usual scalar tail proof for the full block gives $U\le0.0012187821180224$ in the normalization $Q/s_P$. It uses only the upper rate on each earlier branch, so the list used through the finite horizon can be the retained one. For Section 3 multiply by at most $1/Q$, since $\gamma s_P\le1$. For Section 4 use the exact factor $\widehat Q_{P\setminus E}/Q$.

For support size let $A$ be an upper bound for $\sum_{31<p\le239999} c_p/(p-1)$. The total price of all moduli with at least ten such prime factors divisible by one specified smooth divisor $d$ in the sense $d\mid m$ is bounded by
$$
        \frac{1}{d}\left(\prod_{q\in P}\frac q{q-1}\right)
                     \frac{A^{10}}{10!(1-A/11)} .
$$
Sum the geometric powers of each prime. The elementary symmetric sum of order $k$ is at most $A^k/k!$. Bound the tail geometrically. In a union sum this bound over the deleting prime powers. Add this exception to the preceding tail to obtain $T$. No exceptional row is required to occur.

The code in [spread.py](proofs/spread.py) sieves all moduli through $10^6$ and bounds (1) upwards in units of $10^{-16}$. Check $c_p\le11/6$ on the relevant interval. Beyond the sieve, an eligible modulus with at most three rough factors has price at most $(11/6)^3/10^6$. With at least four use $(11/6)^4/(d\cdot37\cdot41\cdot43\cdot47)$ for the smallest deleting divisor $d$. Additional factors can only reduce this upper bound. List all explicit prices above the larger of these two bounds, then use that bound indefinitely, rounded up. Distinctness justifies using each explicit price only once in a given list.

The two pressure estimates hold for the same original label counts, even though the measures differ. Take their larger lower count separately at each order statistic. No two estimates of $H$ are added. A missing entry in the printed output is only a zero lower bound.

## 6. A way to use the labels in a further search

For a positive code the result is a constraint on the sorted counts of original labels. For instance under code 12 every choice of three residues leaves a positive required price on the other nine. For the union test a row may supply several cells, but it must use the same actual label modulo its gcd with the grid everywhere. These are restrictions on a finite collection of actual rows. They are additional to the fractional law tests in [LIMIT.md](LIMIT.md).

Run `python3 -B proofs/spread.py` for both pressure estimates. The first method recomputes its scalar bound at the long horizon. The second reconstructs the shorter joint table. In each case the event being counted is defined using only the shorter horizon. The original upper bound at the main cutoff does not use these label quotas.
