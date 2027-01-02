# A positive deficit without a hypothesis on the marginals

The test in [ROUNDING](ROUNDING.md) preserves all the nominal old
masses in its relaxation. We now impose one consequence of **disjoint
first assignments**. With the old primes through 43 the following
positive losses are compulsory, without a uniformity assumption on any
residue distribution.

| Minimum under test | Necessary old even deficit $h$, lower |
|---|---:|
| [10001](logs/depth10001.log) | .0001614287097534 |
| [12370](logs/depth12370.log) | .0001267861906011 |

These are bounds on scaled assignment mass in the old block. The argument
already applies to any selection and labeling of the eligible old rows
under the avoidance and projection hypotheses. It does not have to use
the recurrence at the larger primes. We have not added either number
to the integrated deduction because the corresponding overlaps can
already be charged there.

## 1. Which contacts can be used together?

Use the old nominal masses $q_i$ and actual scaled assignments $x_i$
of [DEFICIT](DEFICIT.md). Take $T=\sum q_i=Q_O-Q$,
$\ell_i=q_i-x_i$ and $h=\sum\ell_i$. Order old even rows by increasing
binary depth with the usual fixed ties. For a base
$b\in\{2,4,6,8,10,12\}$ put $r=2^{v_2(b)}$.
Consider rows divisible by $b$. Call them primary when their exact
power of two is $r$ and deeper when it is larger. For a row $i$
write $S_i$ locally for the odd support of $m_i/b$ and omit rows for
which $S_i$ is empty.

A pair from different nonempty, disjoint supports with at least one
primary member has gcd exactly $b$. Select it when its residues agree
modulo $b$. Let $C_b$ denote the sum of $x_i x_j$ over such unordered
pairs. A pair cannot be priced at two bases. A common target can have
many earlier partners, with different gcds.

Fix a present target $j$ on its binary cylinder. Each earlier selected
assignment has conditional mass $r x_i$ with its own value of $r$.
All the assignments are disjoint on that cylinder. Overwrite the odd
digits of $j$ as in [PROJECTION](../branch-transfer/PROJECTION.md).
Every compatible input goes to an earlier hit. Use the whole lattice
of divisors, so all the inputs fit in one event of scaled mass at most
$m_j\ell_j$. No extra multiplier from a common odd factor is used here.
Multiply by $x_j$ and use $m_jx_j\le W_j\le1$. For an absent target,
$x_j=0$ suffices. Summing over targets proves
$$
                              h\ge\sum_b r C_b.                     \tag{1}
$$
This also explains the difference between (1) and the factor 12 in
[the single-gcd argument](COLLISION.md#4-from-a-contact-to-an-actual-first-assignment-deficit).

For calculation, add the missing $\ell_i$ uniformly on the $b$ cells
to the actual point mass of each row. This is an auxiliary operation
only. Write $C_b^+$ for the sum of dot products on **all** eligible
pairs of the resulting vectors, which have known totals $q_i$.
The increase on a single pair is
$(q_iq_j-x_ix_j)/b\le(\ell_i q_j+\ell_j q_i)/b$.
Because $r\le b$ and the edge sets are disjoint across bases,
$$
                   h\ge\frac{\sum_b r C_b^+}{1+T}.                 \tag{2}
$$
The purpose of uniform completion here is to control a loss. It does
not assert a distribution for the original labels.

## 2. Coloring the thirteen odd primes

At base $b$ use $k=b+1$ colors. Color all thirteen old odd primes
independently and uniformly. Retain a support only if it is monochromatic.
Assign its vector to its color and multiply by $k^{|S|-1}$.
Within each color sum primary vectors and deeper vectors separately.
Write their masses as $L_a,H_a$.

Price every pair of **different** colors except deeper–deeper.
For two disjoint, nonempty supports $S,U$, the chance of two different
monochromatic colors is $k(k-1)/k^{|S|+|U|}$. After multiplication by
both weights the expected coefficient is exactly $(k-1)/k$, independent
of the sizes. Intersecting supports contribute zero. Thus
$$
 C_b^+=\frac{k}{k-1}\mathbb E\sum_{a<j}
 \big(\langle X_a,X_j\rangle+
       \langle X_a,Y_j\rangle+\langle Y_a,X_j\rangle\big),            \tag{3}
$$
where $X$ is primary and $Y$ deeper. This is an identity for arbitrary
fixed input vectors. No residue is chosen by the random coloring.

The expression is affine separately in each of its $2k$ vectors.
Equivalently, draw one label independently from each normalized vector
and multiply its point mass by the total of its group. Its expected
price is exactly the original. To give a lower bound it suffices to
price the least expensive of these deterministic assignments. Allow
any label when its total is zero.

## 3. The exact one-band minimum

There are $k$ primary colors and only $k-1$ cells.

* When at least one cell is unused by primary colors, all deeper
  vectors can go there for free. With at most $k-2$ occupied cells,
  split primary groups until exactly $k-2$ cells are used. This can
  only lower the price. Either one triple or two disjoint pairs
  remain. Let the smallest primary loads be $a\le b'\le c\le d$.
  The least triple costs $ab'+ac+b'c$. For $k\ge4$ the least two
  pairs cost $ad+b'c$, by the rearrangement inequality on four
  numbers. For $k=3$ use just the triple.
* With all $k-1$ cells occupied, there is exactly one double, say
  colors $i,j$. Each other deeper color can use its own primary cell.
  The two deeper colors $i,j$ independently minimize their costs.
  The price is
  $$
        L_i L_j + H_i\min_{a\ne i}L_a+H_j\min_{a\ne j}L_a .
  $$
  The formula applies when labels coincide within either original list.

Let $P(L,H)$ be the minimum of the first case and all double choices.
It is monotone in every load because it minimizes sums of nonnegative
products. This is useful for directed rounding.

## 4. Evaluation

Write $g$ for the odd part of $b$. The nominal primary mass at
nonempty support $S$ begins with
$$
       \frac{W_{S\cup\operatorname{supp}(g)}}
                   {b\prod_{p\in S}(p-1)} .
$$
The nominal deeper mass has the same starting value since
$\sum_{j\ge1}2^{-j}=1$. Remove the short moduli $m<K$ from each
class separately. The support records the **remaining** exponents
after division by $b$, so primes dividing $g$ can reappear. This
distinction is needed to identify the exact gcd.

Multiply each mass by $k^{|S|-1}$ and floor at scale $2^{70}$.
A subset sum transform gives both monochromatic loads for every subset
of primes. Empty colors have zero on both sides and permit zero cost.
It suffices to enumerate the partitions into $k$ nonempty sets. Choose
the block of the least remaining prime and recurse on the other primes.
The program checks the number against the Stirling recurrence. Each
partition represents exactly $k!$ colorings. Multiply the sum of
$P(L,H)$ by $k!k/((k-1)k^{13}2^{140})$ in (3). There are no rounding
steps inside the minimum.

[depth_partitions.py](depth_partitions.py) implements this calculation.
[partition_bound.py](partition_bound.py) also exposes the earlier
primary-only version, where one double of the two lightest loads
suffices. At minimum 10001 the latter gives only
[.0000268147766313](logs/partitions.log).
When only primary vertices are used, the loss correction in (2) may
be made separately at each binary depth with its own total nominal
mass. The two versions are alternatives. [Small tests](tests/combinatorics.py)
verify (3) directly with labeled prime colors and compare both cases
of the minimum to independent exhaustive placement.

