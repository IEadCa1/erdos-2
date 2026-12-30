# Changing the first divisor and detecting all essential rows

The starting divisor in a lift can be any integer $m\ge2$. This includes an odd prime, a prime power and a composite with several different primes. We allow observations on **every** divisor of $mb$, including divisors that share only part of $m$. The price of treating more than two initial branches is given by a simple pair formula. Section 5 below classifies when every entry above the chosen starting divisor can occur in a single facet through the specified face.

## 1. Statement

Take $M=mb$, $b\ge3$, a distinguished word 0 and $n\ge2b+1$ other words, called leaves. The polytope consists of the pairwise agreement probabilities $A_{ij,d}$ at every $d\mid M$, $d>1$, realizable by one joint law of residues modulo $M$. Its dimension is $(\tau(M)-1)\binom{n+1}2$ by the pair perturbation in [DIVISORS.md](DIVISORS.md). All the numerical examples use actual integer residues.

Call the rows at $md$ for $d\mid b$ the branch rows. To form $L_i^{[d]}$ and $U_d$ in the notation of [BRANCHES.md](BRANCHES.md), use $A_m,A_{md}$ in place of $A_2,A_{2d}$. This is an algebraic substitution. When $m>2$ some individual terms need no longer be probabilities. For two distinct special leaves $z,w$ put $\eta=e_w-e_z$ and
$$
 G_\beta=\sum_{1<d\mid b}\beta_d U_d
                  +\frac{L_w^{[b]}-L_z^{[b]}}b .
$$
Let $\mathcal F_m$ be equality in the coarse form with $\beta_b=1/(b-1)$ and all other coefficients zero. Write $q_h=\sum_d\beta_d(1-d\mathbf1_{d\mid b/h})$ and $p_h=\varphi(h)q_h$ for $1<h\mid b$.

**Theorem.** On the full table the complete set of nonzero supporting forms vanishing on $\mathcal F_m$, up to a positive scale, consists of these $G_\beta$ with
$$
 p\ge0,\quad \sum_h p_h=1,\quad
             \sum_{1<h\mid s}p_h\le 1-1/s \quad(s\mid b,\ s<b).             \tag{1}
$$
The codimension is $\tau(b)-1$. The facets through this face are given by exactly the greedy order lists of Section 5 in the divisor note. In particular **the number of branches $m$ does not enter the conditions or the count**. The inequalities themselves are valid also for fewer leaves whenever the two special leaves can be chosen.

For $M=p^D$, $m=p$ and prime $p$, the result gives $2^{D-2}$ such facets whenever $D\ge2$ and $p^{D-1}\ge3$. Section 5 below shows that one of these facets uses all the individual agreement observations. The corresponding sufficient word count is $2p^{D-1}+2$.

## 2. Merging arbitrary branches into two

Subtract word 0 from all words. Write a residue as $a+ms$, with $0\le a<m$ and $s$ a suffix modulo $b$. Keep the root branch $a=0$ unchanged in suffix coordinates. Map it to the even branch at modulus $2b$. For each $a\ne0$ choose an independent uniform $T_a\bmod b$ and map **the whole branch** to the odd branch by sending $s$ to $s+T_a$. Write $V$ for the resulting tuple at $2b$.

The only pairs with changed branch observations are leaf pairs from different nonzero first branches. For each such pair the agreement at $m$ changes from zero to one in the binary comparison. The expected agreement at $md$ changes from zero to $1/d$. The joint use of the same translation within a branch preserves all its internal agreements. On a leaf pair the coefficients of $A_m,A_{md}$ in $\sum_i a_i L_i^{[d]}$ are
$$
                -\frac{d+1}{2}(a_i+a_j),\qquad d(a_i+a_j).
$$
Hence on each changed pair the expected decrease is $(d-1)(a_i+a_j)/2$. Since $\sum_d(d-1)\beta_d=1$, this gives the exact identity
$$
 \boxed{G_\beta(v)=\mathbb E G_\beta(V)
    +\sum_{\substack{i<j,\ a_i a_j\ne0\\a_i\ne a_j}}
       \left(1+\frac{b-1}{2b}(\eta_i+\eta_j)\right).}                    \tag{2}
$$
Here the $a_i$ in the summation conditions are the first residues. Every summand is strictly positive. This proves sufficiency by the two-branch theorem. Equality requires all nonzero first residues to agree. With just one nonzero first residue, the calculation is exactly the two-branch one.

For a general nonnegative vector of leaf weights at two rows the decrease formula alone gives the same dynamic test of validity as before. A counterexample on two branches embeds into any $m$ by using just the first branches 0 and 1. Thus the weight test is also necessary.

If only branch rows are allowed, a supporting form through $\mathcal F_m$ restricts to one on the binary table by the same embedding. All branch coordinates have direct counterparts, so the affine coefficients are uniquely determined. This proves necessity for branch rows. The rest of the proof rules out new supporting directions on the other divisors.

## 3. Partial divisors and a common translation

Every divisor $D$ of $M$ can be written uniquely as
$$
             D=g t,\quad g=\gcd(D,m),\quad t\mid b,\quad
                         \gcd(t,m/g)=1.
$$
The nonbranch divisors have $g<m$. Within a first branch, agreement modulo $gt$ is the same as agreement modulo $mt$. Subtract this branch row and incorporate it into the branch coefficients of an arbitrary affine form vanishing on the coarse-tight tuples. The rest is
$$
 \sum_{\substack{gt\mid M,\ g<m\\g=\gcd(gt,m),\ gt>1}}
          \sum_{i<j} Z_{ij}^{g,t}(A_{ij,gt}-A_{ij,mt}).                \tag{3}
$$

First consider $t>1$. Put a subset $I$ of the leaves into a single branch $R$ with $1\le R<m$, all other words at zero. A crossing pair with outside suffix $s$ can agree at $gt$ only if $g\mid R$, in which case its condition is
$$
                       (m/g)s+R/g\equiv0\pmod t .
$$
For fixed $R$ there is one shift $u_R$ valid for every appearing $g,t$. Indeed reduce $R/m$ to lowest terms. Its denominator divides $m/g$ when $g\mid R$, so is coprime to each applicable $t$. Take $u_R$ equal to this fraction modulo the LCM of these $t$. The condition is $t\mid s+u_R$.

Consider one of the following tight configurations in the single nonzero first branch, placing all unused words at zero.

* $b$ leaves, one at each suffix, or $2b$ leaves, two at each.
* $b+1$ leaves, all suffixes occupied, with a double bin containing $z$ and one ordinary leaf, and $w$ a singleton.
* $2b-1$ leaves, with $w$ alone at one suffix and all other suffixes double, including the one carrying $z$.

Tightness follows from the mixed facet of [BRANCHES.md](BRANCHES.md). Subtract from the value its average over a common translation of all suffixes in $I$. Every branch entry is unchanged by this translation, as are all $t=1$ terms. Both the value and its average are zero. For fixed $R$ define $Z^t_{ij}(R)=\sum_{g\mid R} Z^{g,t}_{ij}$, using zero for missing coefficients. The centered equality is
$$
 0=\sum_{i\in I}\sum_{t>1} T_i^t
       \left(\mathbf1_{t\mid s_i+u_R}-1/t\right),
 \qquad T_i^t=Z^t_{i0}(R)+\sum_{j\notin I,\ j>0}Z^t_{ij}(R).            \tag{4}
$$
Only applicable $t$ occur. The indicated functions of a suffix are independent modulo constants. After the common translation, evaluate first at one and then at the divisors in increasing order, using zero for the divisor $b$.

With one or two per bin, swap any two chosen leaves between arbitrary distinct suffixes. By (4) and independence $T_i^t=T_j^t$ for $i,j\in I$. Hold $i,j$ fixed. Using the $b$-leaf sets, vary the $n-b$ leaves of the complement. Since $1\le n-b<n-2$, the differences $Z^t_{i\ell}(R)-Z^t_{j\ell}(R)$ are constant over the other leaves. The $2b$-leaf sets give a different complement size, so this common difference is zero, and $Z^t_{i0}(R)=Z^t_{j0}(R)$. Thus for each $t$ there is a root coefficient $y$ and a leaf-pair coefficient $z'$.

In the double-bin configuration, variation of the double bin forces $y+(n-b-1)z'=0$. In the singleton configuration it gives $y+(n-2b+1)z'=0$. Indeed one or two full layers of all suffixes contribute zero to the centered sum. The two equations are independent because $b>2$. All $Z^t_{ij}(R)$ with $t>1$ vanish. Now take $R=g$ over proper divisors of $m$ in increasing order. This triangular inversion makes each $Z^{g,t}_{ij}$ zero.

## 4. The first divisor need not be prime

The remaining $t=1$ case includes all proper nontrivial divisors of $m$. For fixed $I$ of size $b$ or $2b$ use one or two per suffix and vary $R$. Subtract the case $R=1$ and use the same triangular inversion. For each proper divisor $g>1$ the array $Z=Z^{g,1}$ has
$$
                      \sum_{i\in I,j\notin I} Z_{ij}=0
                    \qquad(|I|=b \text{ or }2b).
$$
The complement includes word 0. Put $D_i=\sum_{j\ne i}Z_{ij}$ for leaves. For $|I|=b$ the edge array $(D_i+D_j)/(b-1)-2Z_{ij}$ on leaf pairs sums to zero within every such subset. This forces each entry to be zero by the subset argument in Section 3 of the branch note. Substitute it into the cut for $|I|=2b$. This gives $-b\sum_{i\in I} D_i/(b-1)=0$. Since $n>2b$, subtraction on two sets differing by one element makes every $D_i$ equal and then zero. This determines the root coefficients as zero too.

Thus (3) vanishes identically, finishing the proof of the theorem. For instance at $M=12,m=4$ one must account for all three extra observations at 2, 3 and 6. The last uses $g=2,t=3$.

## 5. Which suffix sizes admit a facet using every branch entry?

A branch entry means one number $A_{ij,md}$ with $d\mid b$. The facet must belong to the family through $\mathcal F_m$ described above.

**Classification.** Such a facet exists exactly in the following cases.

1. At most one prime divides $b$ to exponent at least two.
2. $b=p^a q^2$ with $p,q$ distinct primes and $a\ge2$.

In every positive case, a single rational table is impossible but omitting *any* one branch entry permits a joint law on all the other entries, including all nonbranch observations. This follows by perturbing the barycenter of the facet as in [FULL_LEVELS.md](FULL_LEVELS.md), Section 8. In the negative cases we make no assertion about facets away from the specified face.

**Necessity.** Put $q_1=-1$ by the degree condition. Invert the divisor sum by the Möbius function to get
$$
          d\beta_d=-\sum_{s\mid d}\mu(s)q_{b s/d}\qquad(1<d\mid b).       \tag{5}
$$
For each $1<t<b$ dividing $b$, full support requires an order $h$ with positive mass such that $t\mid h$ and $h/t$ is squarefree. Otherwise (5) vanishes for the intermediate divisor $d=b/t$. This argument uses just a necessary condition and is independent of cancellation.

Take the last order $h_*$ of a greedy list. For some prime $p$ with $p^a\Vert b$, only this last order reaches exponent $a$ at $p$. If $b$ is a prime power we are done. Taking $t=p^a$ shows that $h_*/p^a$ is squarefree. For every other prime $q\mid b$ the choice $t=b/q$ requires $b/q\mid h_*$. With two or more other primes this forces $h_*=b$, so all other exponents are one. With a single other prime its exponent is at most two. This proves necessity.

**Sufficiency.** The coefficients of the first row $A_m$ have the strictly positive root signs and strictly negative leaf signs computed in Section 7 of the divisor note. The computation uses only $q_b\ge0$ and the degree identity. On every intermediate row, $\beta_d\ne0$ suffices. On the final row the leaf coefficients are $2b\beta_b+\eta_i+\eta_j$, and the root coefficients are $-2(n-1)b\beta_b-(n-2)\eta_i$. It suffices to show $2b\beta_b>1$.

* For squarefree $b$ use the order $b$ alone. Equation (5) has just one contributing order at each intermediate row. At the last row $b\beta_b=1-\mu(b)/\varphi(b)$. This exceeds $1/2$ except possibly at $b=6$, since the only squarefree $b\ge3$ with $\varphi(b)=2$ are 3 and 6. For 6 use orders $(2,3)$ and $\beta_6=7/24$ as computed in the divisor note.
* Suppose $b=p^a r$ with $a\ge2$, $r$ squarefree and coprime to $p$. Use orders $p^i r$ for $0\le i\le a$, skipping 1. Their individual weights $q$ are strictly decreasing. At $r>1$ the first is $(r-1)/(r\varphi(r))$. The others are $1/(r\varphi(r)p^{2i-1})$ for $1\le i<a$ and $1/(r\varphi(r)(p-1)p^{2a-2})$ at the last step. For $t=p^i s$ with $s\mid r$, the only possible terms in (5) at $d=b/t$ come from $p^i r$ and, when present, $p^{i+1}r$. They have opposite Möbius signs and different weights. For $r=1$ the last row has $b\beta_b=1+q_p$. For $r>1$ it has $b\beta_b=1-\mu(r)(q_r-q_{pr})>1/2$. When $\mu(r)=1$ use $\varphi(r)\ge2$.
* For $b=p^a q^2$ use the alternating order list $p^i q^{1+((a-i)\bmod2)}$ for $0\le i\le a$. Each step raises the running LCM and the last two together reach $b$. For $t=p^i q^j$, the candidates are at indices $i,i+1$ as far as available. When $j=0$ only the candidate with exponent one at $q$ contributes. When $j=2$ only the one with exponent two contributes, and then $i<a$ for a proper $t$. When $j=1$ the available terms have the same sign since both exponents change parity together. At the top the only squarefree positive order is $q$ for even $a$, or $pq$ for odd $a$. The values of $b\beta_b$ are respectively $1+q_q$ and $1-q_{pq}$, with $q_{pq}=1/(q^2p(q-1))$ in the latter case.

The first two negative suffix sizes are $180=2^2\,3^2\,5$ and $216=2^3\,3^3$. The test program independently traverses their 8,516 and 7,360 order lists. Each list misses an intermediate row even before cancellations are considered.

## 6. Simultaneous separation over every reference word

Let $N=n+1$. At each divisor $D$ precompute $R_i(D)=\sum_{j\ne i}A_{ij,D}$. At each $d>1$ dividing $b$ write
$$
 C_{ij}^{[d]}=dA_{ij,md}-\tfrac12(d+1)A_{ij,m},\qquad
 C_i^{[d]}=\sum_{j\ne i}C_{ij}^{[d]} .
$$
The row totals $C_i^{[d]}$ are just two linear terms in $R_i$. For a chosen reference $r$ the following two identities follow from the coefficients in Section 2 and the root terms of the branch formula. Suppress $[d]$ on the right.
$$
\begin{aligned}
 L_i^{[d]} &= (n+1)(d-1)/2+C_i-C_r-(n-1)C_{ri}-(d-1)A_{ri,m},\\
 U_d &= n(n+1)(d-1)/2+\sum_i C_i-2n C_r-(d-1)R_r(m).
\end{aligned}
$$
Thus only the last row needs all special-leaf scores. Pick a maximum for $z$ and a minimum for $w$, choosing different leaves in a tie. For $U_1=0$ put $W(h)=U_{b/h}/(b/h)$. Substitution of (5) gives
$$
   \sum_d\beta_d U_d=W(1)-\sum_{1<h\mid b}
            \frac{p_h}{\varphi(h)}\sum_{s\mid h}\mu(s)W(h/s).
$$
Compute the inner transform by replacing $W(h)$ by $W(h)-W(h/p)$ at multiples of each prime $p\mid b$ in descending divisor order. This applies the product of the prime difference operators. Then sort the resulting costs and apply the greedy rule of the divisor note.

With the divisor lists and their arithmetic precomputed, the cost for **every** reference and both special leaves at fixed $m$ is $O(N^2\tau(b)+N\tau(b)\log\tau(b))$ arithmetic and comparison operations. The first term includes reading the branch data. One can share the initial row sums for all $m\mid M$ at a cost of $O(N^2\tau(M))$. The subsequent scan over bases with $m\ge2,b\ge3$ takes
$$
 O\left(N^2\tau(M)+N\sum_{b\mid M}\tau(b)\log(2\tau(b))\right).
$$
These costs concern separation. The implementation also expands the winning form and checks its value directly, using the simple inverse of Section 1 in the divisor note.

## 7. Exact finite examples

[separate_lifts.py](proofs/separate_lifts.py) accepts these bases on your own complete tables. The output option `--form` includes a positive integral multiple of the form, indexed in input order. A nonnegative minimum does not certify membership in the full polytope.

~~~sh
python3 -B proofs/separate_lifts.py examples/entry-9-base3.json --form
python3 -B proofs/separate_lifts.py examples/entry-12-base4.json --all-bases
python3 -B proofs/entry_witness.py --modulus 12 --base 4 --omit agreement 12 2 6
python3 -B proofs/root_lifts.py --base 3 --suffix 36
python3 -B proofs/root_lifts.py --base 4 --suffix 180
~~~

[root_lifts.py](proofs/root_lifts.py) checks (2) by averaging over actual translations, computes ranks in the presence of the other divisors, and compares the scan with exhaustive enumeration of the reference and special leaves. The full arithmetic examples in [ENTRY.md](ENTRY.md) give actual residue tuples for each omission. These are local obstructions. They require a separate source of comparable joint prices before they can improve a covering bound.
