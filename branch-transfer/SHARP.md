# How small can a mod-four table with every entry indispensable be?

A rational table can fail a single mod-four inequality and still be realizable after **any one number** is omitted. This note solves the minimum-denominator question in a symmetric family. It also gives every extremal table once the number of words is at least twenty.

The setting, the choice of inequality and the symmetry matter. [RESISTANCE.md](RESISTANCE.md) drops permutation symmetry and gives examples with one fixed denominator at every size. It also shows that just transitivity still forces linear growth. The result concerns probability laws of labels. It makes no assertion that any such law gives a covering system. The finite parts of the proof use only the [integer and rational verifier](proofs/sharp_four.py). No optimizer is used for verification.

## 1. The problem and the answer

Use a reference word $0$, a special leaf $z$ and $k\ge3$ ordinary leaves. The number of words is $k+2$. Write
$$
 A_{ij}=\Pr(X_i=X_j\bmod 2),\qquad B_{ij}=\Pr(X_i=X_j\bmod 4),
 \qquad u=2A-1,\quad v=2B-A.
$$
The question is whether a single joint random tuple modulo four realizes these entries. The proposed data are invariant under permutations of the $k$ ordinary leaves. A realizing law after an omission need only realize the remaining entries. It can distinguish the leaves of the omitted pair.

For any two leaves $i,j$ use
$$
 x_i=1-A_{0i},\qquad
 R_{ij}=\frac{1-A_{0i}-A_{0j}+A_{ij}}2,\qquad
 P_{ij}=1+v_{ij}-v_{0i}-v_{0j}-R_{ij}.
$$
With sums explicitly over ordinary leaves, consider
$$
               F=\sum_i x_i+2\sum_{i<j}P_{ij}+\sum_i P_{zi}.
$$
This is the facet $F_{\mathbf1-e_z}$ of [ANCHOR.md](ANCHOR.md). Impose two requirements.

1. $F<0$.
2. Deleting any single signed entry $u_{ij}$ or $v_{ij}$ gives a realizable table on the remaining signed entries.

Let $T$ be the least common denominator of **the proposed agreement entries** $A,B$. No restriction is imposed on sample sizes in the laws after deletion.

**Theorem 1.** The smallest possible $T$ is $\lfloor5k/2\rfloor$, with precisely the following additions.

| $k$ | 3 | 5 | 6 | 7 | 8 | 9 | 11 | 15 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Add | 4 | 2 | 1 | 2 | 1 | 1 | 1 | 1 |

Imposing all the single omissions in agreement coordinates too gives the same answer. In fact the signed requirement implies them. On a leaf pair with multiplicity $a=1$ or 2 in $F$, holding $v$ fixed gives derivative $-a/2$ in $A$. Holding $A$ fixed gives derivative $2a$ in $B$. At a root pair $0i$ write $w_i=0$ for $z$, 1 for an ordinary leaf and $D_i=k+(k-1)w_i$. The two derivatives are $D_i/2-w_i$ and $-2D_i$. These follow by substitution and have opposite signs. Both signed repairs must increase $F$ to a nonnegative value. Thus the changes in $B$ have opposite signs in the two repairs. A convex combination restores $B$ and changes only $A$. The omission of $B$ alone is already the omission of $v$.

**Theorem 2.** For $k\ge18$ set $d=1$ for even $k$ and $d=0$ for odd $k$. Put
$$
 J(k)=\left\lfloor\frac{\sqrt{3k-\lambda}-\nu}{12}\right\rfloor,
 \quad \lambda=\begin{cases}41& k\equiv3\bmod4,\\23&\text{otherwise},\end{cases}
 \quad \nu=\begin{cases}1& k\text{ even},\\4&k\text{ odd}.\end{cases}
$$
All the tables at the smallest denominator have the following form, with $0\le j\le J(k)$ an integer and $i,r$ distinct ordinary leaves.

| Scaled agreement | $0z$ | $0i$ | $zi$ | $ir$ |
|---|---:|---:|---:|---:|
| $TA$ | $k-2$ | $k+1$ | $(3k+1+d)/2$ | $(3k-5+3d)/2-4j$ |
| $TB$ | $k-2$ | $k+1$ | $k$ | $k-2+d-3j$ |

Their violation is $F=-k/(2T)$. The two consecutive entries $k,k+1$ ensure that the displayed common denominator is minimal. The number of tables is $1+J(k)=\sqrt{k/48}+O(1)$. For example there are two tables at $k=64$, one at $k=65$, and 145 at $k=10^6$.

## 2. What can be learned from a single missing number

Translate the reference to zero in every deterministic tuple. Let $\sigma_i=1$ at residue 1, $-1$ at residue 3, and zero at either even residue. Then $x_i$ records $\sigma_i^2$, $R_{ij}$ records $\sigma_i^2\sigma_j^2$, and on each pair
$$
 P_{ij}=\sigma_i\sigma_j+W_{ij},\qquad W_{ij}\ge0.
$$
Here and below recording means the indicated expectation for a random law. The value of $W$ is 2 on an odd residue paired with 2, 4 on two copies of 2, and zero otherwise. Put $H=\sum_i\sigma_i$ over ordinary leaves. Pointwise,
$$
 F=H(H+\sigma_z)+2\sum_{i<r}W_{ir}+\sum_i W_{zi}\ge0.                 \tag{1}
$$
The integer $H$ cannot lie strictly between zero and $-\sigma_z$.

For a proposed symmetric table put $Q=2T$ and introduce the following **scaled** integers.
$$
 \begin{aligned}
 P&=Qx_i, & Z&=Qx_z, & U&=QR_{ir}, & R&=QR_{zi},\\
 a&=QP_{ir}, & b&=QP_{zi}, & d&=P+(k-1)a, & g&=-d-b .
 \end{aligned}
$$
Thus $QF=-kg$ and $g\ge1$. The scalar $P$ here is a first moment, distinguished from the pair entries $P_{ij}$ by its lack of subscripts. Both $P,Z$ are even. Since
$P_{ij}=2(B_{ij}+1-B_{0i}-B_{0j})-3R_{ij}$,
$$
                        3R+b\equiv3U+a\equiv0\pmod4.                \tag{2}
$$

Take a realization after omitting just $u_{zi}$ for one fixed ordinary $i$. All of the following arguments up through Section 4, except the last restriction on $U$, use this one realization. Its scaled $R_{zi}$ decreases by $r$, with the scaled $P_{zi}$ increasing by the same $r$ because $v_{zi}$ stays fixed. Write $\langle Y\rangle=Q\mathbb E Y$ in this repaired law. By (1)
$$
                    r=kg+s,\qquad s\ge0 ,
$$
where $s$ is the scaled value of $F$ after the change. Neither $r$ nor $s$ needs to be integral. The ordinary-only terms in (1) give $kd=\langle H^2+2\sum_{i<r'}W_{ir'}\rangle\ge0$.

**A local integer estimate.** For the marked ordinary leaf $i$ we have
$$
 H\sigma_i\le \mathbf1_{\sigma_i\sigma_z=-1}+H(H+\sigma_z).
$$
For $|H|\ge2$ use $H(H+\sigma_z)\ge|H|$. For $H=\pm1$ the indicator handles the case $H=-\sigma_z$. The case $H=0$ is immediate. The scaled mean of $H\sigma_i+\sum_{r'\ne i}W_{ir'}$ over ordinary neighbors is exactly $d$. Of the slack $s$, the term $\langle W_{zi}\rangle$ cannot pay for either term on the left. Twice the indicator is $\sigma_i^2\sigma_z^2-\sigma_i\sigma_z$. Consequently
$$
 2d\le(R-r)-(b+r)+\langle W_{zi}\rangle+2s-2\langle W_{zi}\rangle,
 \qquad
 \boxed{R\ge (2k-1)g+d.}                                            \tag{3}
$$

## 3. A second estimate using the number of odd leaves

Put $X=\sigma_i^2$, $Y=\sigma_z^2$ and $\theta=k^{-1}\sum_{r'}\sigma_{r'}^2$ over the ordinary leaves. The ordinary agreement data have not changed, so $\langle X\theta\rangle=\langle\theta^2\rangle$. Also $\langle Y\theta\rangle=R-r/k$. The square and the union of the two events now give
$$
 \begin{aligned}
 (P-Z)^2/Q &\le S=\langle(2\theta-X-Y)^2\rangle
                       =P+Z-2R-2r+4r/k,\\
 P+Z&\le Q+R-r.
 \end{aligned}
$$
The first inequality is the square of the mean. Combining these with (3) proves
$$
               Q\ge R+(3-4/k)r\ge (5k-5)g+d .                       \tag{4}
$$
The factor $5/2$ in the denominator comes from (3) and (4) together.

Two other necessary conditions help with the small cases. For a second ordinary leaf $r'$, the change $2r/Q$ in $A_{zi}$ is at most the probability that $i,r'$ have different parities, since $A_{zr'}$ is unchanged and originally equaled $A_{zi}$. Use also the variance of $\theta$ to get
$$
              P-U\ge kg,\qquad kP^2\le Q(P+(k-1)U).                  \tag{5}
$$

## 4. The sharp denominator and the shape at equality

Suppose $k\ge18$ and $Q\le 5k$. By (4), $g=1$. Write $D=Q-5k$, $B_*=R-2k$. The previous inequalities give
$$
 B_*\ge d-1,\qquad D\ge B_*-4+(3-4/k)s,\qquad
 B_*\equiv-d-1-2k\pmod4.                                            \tag{6}
$$

First $-1\le B_*\le4$, $d\le5$, $-6\le P+Z-6k\le4$ and $|P-Z|\le 5\sqrt k$. By $P=d-(k-1)a$ we must have $a=-3$. Indeed $a\ge-2$ gives $2P\le4k+6$, while $a\le-4$ gives $2P\ge8k-8$. Both contradict $2k-8>6+5\sqrt k$ for $k\ge18$.

Now $P=3k-3+d$ is even, so $B_*\equiv d+1\bmod4$. Thus $B_*\ge d+1$ and $D\ge d-3$. Equality $D=d-3$ would force $s=S=0$, $B_*=d+1$ and $P=Z=3k+d-1$, a contradiction. By parity $D\ge d-1$.

We have proved $T\ge\lfloor5k/2\rfloor$. At equality $D=d-1$, with $d$ as in Theorem 2. Equation (6) forces $B_*=d+1$. The even number $P+Z-6k$ is between $2d-2$ and $2d$. Its lower possibility again forces $P=Z=3k+d-1$. Thus $P+Z=6k+2d$ and the union inequality forces $s=0$. This determines $Z$ since $P$ is already fixed.

In this realization at least one of $i,z$ is always odd, and equality holds in (1). Since every $W$ vanishes, no word can have residue 2. Thus the root agreements in the two rows agree for every leaf. None of them was changed in the repair. Finally (2) and (5) give $U=2k-5+2d-4j$ for some integer $j\ge0$. In summary,
$$
 \begin{array}{c|rrrrrr}
    &P&Z&R&U&a&b\\ \hline
    &3k-3+d&3k+3+d&2k+1+d&2k-5+2d-4j&-3&-d-1 .
 \end{array}                                                         \tag{7}
$$
Inverting the definitions gives the table in Theorem 2. [Sharp.lean](lean/Sharp.lean) proves the lower and rigidity arithmetic from the moments of this one repaired pair, with integer weights and an arbitrary common multiplier. It uses the two signed tangents $\pm10(P-Z)\le25S+Q$ in place of the square-root estimate. The moment model and its hypotheses are explicit in the structure 'Repair'. A real solution of the rational linear feasibility problem also has a rational solution, by eliminating dependent columns of its finite support until the remaining ones are independent. We still have to identify precisely which $j$ work and supply the realizations.

## 5. The marked pair determines the final range

Keep the same realization with $u_{zi}$ omitted. Write $K=k\theta$ and $\ell=P-U-k=2-d+4j$. All masses and first moments in this section are scaled by $Q$. There are only three classes.

| Class | $Y,X$ | Mass | Sum of $K$ |
|---|---|---:|---:|
| A | 1, 1 | $k+1+d$ | $k(k+1+d)-(k-1)\ell$ |
| B | 1, 0 | $2k+2$ | $(k-1)(k+\ell)$ |
| C | 0, 1 | $2k-4$ | $k(k-3)$ |

For example the A mass is $R-k$. The three sums follow from $\langle X K\rangle=P+(k-1)U$, $\langle Y K\rangle=k(R-1)$ and $\langle K\rangle=kP$. Since $S=2$,
$$
                  \langle(2K-k(X+Y))^2\rangle=2k^2.                 \tag{8}
$$

By (1), $H=0$ at even $K$ and $H=-\sigma_z$ at odd $K$. Odd $K$ has mass $kd$ since $\langle H^2\rangle=kd$. It occurs only in A and B. Opposite signs within A have total mass $1+d$ by (7) and the change $r=k$. Let $e$ be the mass of odd $K$ in A. Since $\langle H\sigma_i\rangle=d$, the opposite signs at odd $K$ have mass $(e+d)/2$. Thus $e=0$ when $d=0$, and $1\le e\le3$ when $d=1$.

**A parity correction in a second moment.** For mass $M$ on integers with first moment $V$, for any integer $t$ write $\rho$ for the mass of parity different from $t$. Then
$$
          \sum (2K-c)^2\ \ge\
          M(2t-c)^2+4(2t-c)(V-tM)+4\rho.                            \tag{9}
$$
All sums use the designated masses. The inequality is $(K-t)^2\ge\mathbf1_{K\not\equiv t\bmod2}$. It is attained if $|V-tM|\le\rho$ and the three positions $t-1,t,t+1$ are available. Use masses $(\rho-(V-tM))/2$, $M-\rho$, $(\rho+(V-tM))/2$ in that order.

For $j\ge1$ use $c=2k$ in A and $c=k$ in B,C. The centers $t$ in (9) are as follows, with the column determined by $k\bmod4$.

| Class | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| A | $k-\ell$ | $k-\ell$ | $k-\ell$ | $k-\ell$ |
| B | $(k+\ell-3)/2$ | $(k+\ell-1)/2$ | $(k+\ell-3)/2$ | $(k+\ell-3)/2$ |
| C | $(k-2)/2$ | $(k-3)/2$ | $k/2$ | $(k-1)/2$ |

Use odd masses $e,kd-e,0$. In the columns for even $k$ the coefficient of $e$ in the sum is zero or $-8$. Hence taking $e=3$ gives a lower bound. Denoting the sum by $E$, substitution gives

| $k\bmod4$ | $E$ |
|---:|---|
| 0 | $(96k-352)j^2+(16k-80)j+20k$ |
| 1 | $(96k-288)j^2+(64k-256)j+28k-26$ |
| 2 | $(96k-352)j^2+(16k-80)j+20k-48$ |
| 3 | $(96k-288)j^2+(64k-192)j+36k-42$ |

The test $E\le2k^2$ is equivalent to
$$
 \begin{array}{ll}
 k\ge48j^2+8j+8 & (k\text{ even}),\\
 k\ge48j^2+32j+13 & (k\equiv1\bmod4),\\
 k\ge48j^2+32j+19 & (k\equiv3\bmod4).
 \end{array}                                                         \tag{10}
$$
Indeed in each row $E-2k^2$ is concave in $k$, positive at 18 and at the last integer of that residue class below the threshold, and nonpositive at the next one. For instance for residue 3 the value at $48j^2+32j+15$ is 48. Completing the square in (10) gives $j\le J(k)$.

## 6. Realizing the marked pair

Suppose first that $1\le j\le J(k)$. Then $k\ge64$, $56j\le k$ and $8\ell\le k$. Use the values of $e$ just chosen. In A, $V-tM=(2+d)\ell$ and $\rho=M-e$. In B the difference is $k+3-2\ell$ except at residue 1, where it is $1-k-2\ell$. In C, $V/M=(k-1)/2-1/(k-2)$, and the center is odd. These values satisfy the condition in (9) and all required positions are available. In particular A has $K\ge3$, B has $K\le k-1$ and C has even $K\ge2$.

Choose the sign at $z$ positive when it is odd. Within A distribute the opposite signs in the prescribed masses at each parity of $K$, proportionally over its positions. In C use positive sign at $i$. The required sum of the other ordinary signs is $H-\sigma_i$. It has the parity of $K-X$ and magnitude at most $K-X$. Use precisely the corresponding numbers of positive and negative signs, permuting them and the zeros uniformly over the $k-1$ free positions. This gives energy $E$. For another law change only B, using in each parity its two extreme allowed counts with the same common mean $V/M$. The B contribution alone is at least $(2k+2)(k-4)^2>2k^2$. Interpolate between these laws to obtain exactly (8).

**Index zero.** Use $e=d$. When $d=0$ put A mass $(k+5)/2$ at $K=k-1$ and $(k-3)/2$ at $K=k-3$. Give one unit at the former position opposite signs. When $d=1$ use one unit at $k-1$ with opposite signs, $(k+4)/2$ at $k$ including one opposite, and $(k-2)/2$ at $k-2$ with matching signs. The A energies are $20k-44$ and $8k-12$ respectively. In B and C give each parity its class mean, using the two bracketing integers of that parity. The variance is at most one. Thus the C cost is at most $4(2k-4)+4k^2/(2k-4)$ and B costs at most $4(2k+2)+16/(2k+2)$ for odd $k$ or $5(2k+2)$ for even $k$. With A these are below $2k^2$ for $k\ge18$. The same extreme B distribution permits interpolation up to (8).

**Recovering the original entries.** The class masses and first moments fix the parity observations except the pair of two free leaves. Equation (8) fixes $\langle K^2\rangle$, giving that last pair by symmetry. The sign observations use $\langle H^2\rangle=kd$, $\langle\sigma_zH\rangle=-kd$, $\langle\sigma_i H\rangle=d$ and $\langle\sigma_i\sigma_z\rangle=k-d-1$. These determine the free sign pairs as well. Thus only $R_{zi}$ and $P_{zi}$ have changed, respectively by $-k,+k$ in scaled units, preserving the required $v_{zi}$.

## 7. The other seven repairs

Here is a small polynomial certificate independent of the number of words. It proves the remaining upper claims for all $k\ge18$. For $j=0$ use (7). For $j>0$ we will also use a second table at $k\ge48$, with $U$ in (7) at index zero decreased by $k/14$. All remaining scaled coordinates in (7) stay fixed. The desired $U$ is the convex combination with weight $56j/k$ on this second table, by (10). This combination is used separately for each of the other seven omissions.

Write 1 for a missing first contrast and 2 for a missing second contrast. Types $z,u$ mean the root paired with the special or an ordinary leaf, $zu$ the special and one ordinary, $uv$ two ordinary. Mark the ordinary leaves of that pair and leave the other $h$ ordinary labels free. Always retain the special leaf. All quantities remain scaled by $Q$. Make just the following changes to (7), interpreted at their indicated individual entries. For an exceptional mass $m$ use a tuple with that leaf alone at residue 2 and all other labels zero.

| Type | $m$ | Changes |
|---|---:|---|
| $z1$ | 1 | $x_z$ down 2, each incident $R$ down 1 and $P$ up 1 |
| $z2$ | $1/2$ | every $P$ at $z$ up 1 |
| $u1$ | $k/(2k-3)$ | $x_u$ down $2m$, each incident $R$ down $m$ and $P$ up $m$ |
| $u2$ | $k/(2(2k-1))$ | each $P$ at $u$ up $2m$ |
| $zu2$ | 0 | $P_{zu}$ up $k$ |
| $uv1$ | 0 | $R_{uv}$ down $k/2$, $P_{uv}$ up $k/2$ |
| $uv2$ | 0 | $P_{uv}$ up $k/2$ |

The changes of $x,R,P$ in this table refer to their multiples by $Q$. Each row gives $F=0$ and changes just the specified signed entry, by the definitions in Section 1. The exceptional tuple has every $x,R,P$ zero. Its role is to supply $A_{0i}-B_{0i}$ for the affected leaf.

### 7.1. A fixed list of moments

Let $y$ denote the signs of the special and marked ordinary leaves, and choose $H=0$ or $-y_z$. Outside the exceptional tuple use residues $0,1,3$ only. For $\theta$ a conditional mean occupancy of the free positions we shall realize the following vector, in the order shown and using lexicographic pairs.
$$
 \left(1,\ (y_i^2),\ (y_i^2y_j^2),\ (y_i y_j),\
            \theta,\theta^2,\ (\theta y_i^2),\ (Hy_i)\right).         \tag{11}
$$
Its target mass is $Q-m$. The next three sets are the modified $x,R,P$ on the fixed leaves. The two scalar slots are the free first and pair occupancies $P,U$ of (7). The next set contains mixed occupancies. Each $Hy_i$ uses the sum of the indicated sign products over ordinary leaves with $x_i$ in place of a self-product. This is exactly the list computed in the function `moments` of the verifier.

These data determine every required entry. Indeed $Hy_i$ determines the mixed sign products after subtracting those with marked leaves and dividing by $h$. Finally $H^2=-Hy_z$ determines the product on two distinct free leaves. This gives the target ordinary sign total since the modifications set $F=0$.

### 7.2. A fixed finite convex hull

Use $v\in\{0,1/4,1/2,3/4,1\}$ and set
$$
                       \theta=\frac{4+(h-6)v}h .
$$
Store the target (11) with $v$ in place of $\theta$. For example the two scalar slots change to
$$
 \frac{hP-4(Q-m)}{h-6},\qquad
 \frac{h^2U-8hP+16(Q-m)}{(h-6)^2}.
$$
A mixed occupancy at a fixed leaf with scaled first moment $x$ and scaled mixed moment $r$ becomes $(hr-4x)/(h-6)$. Enumerate $y$ in the alphabet order $0,1,-1$, keeping the first nonzero sign positive. For each use $H=0$ followed by $H=-y_z$ if different. Use the five values of $v$ in increasing order. The dimension and the atom list are independent of $k$.

Multiply the transformed target by $(h-6)^2$ and, for $u1,u2$, also by $2k-3$ or $2(2k-1)$ respectively. This gives a polynomial of degree at most four for each fixed $d$ and type. The two input files [at index zero](examples/sharp-four.json) and [for the second table](examples/sharp-range.json) express its coefficients in powers of $k-k_0$ as nonnegative rational sums of the fixed atoms. Here $k_0=18$ and 48 respectively. Each block lists a denominator followed by pairs of a zero-based atom index and a positive numerator.

The code verifies these identities at the five distinct values $k_0,\ldots,k_0+4$ with $d$ held fixed. The identities are polynomial, hence hold for every $k$. All weights are nonnegative for $k\ge k_0$. This accounts for $2\cdot2\cdot7\cdot5=140$ vector equalities. The use of probes of both parities here is intentional.

### 7.3. Returning to actual labels

Conditional on an atom, choose the number $N$ of odd free leaves with mean $\mu=h\theta$ and variance $\mu(1-\mu/h)$. Its support must have the parity of $H-\sum_{\rm marked}\sigma_i$ and must lie between the absolute value $a$ of that difference and $h$. Here $a\le3$ and $4\le\mu\le h-2$. The nearest two permitted positions give variance at most one, below the target. The two extreme positions give variance at least
$$
          (\mu-3)(h-1-\mu)\ge\mu(h-\mu)/8
                              \ge \mu(1-\mu/h)
$$
since $h\ge16$. Interpolate at the same mean. Then $\mathbb E[N(N-1)]=h(h-1)\theta^2$. The numbers of positive and negative signs are fixed by $N$ and their required difference. A uniform permutation of these signs and zeros realizes all moments of (11). This proves all the upper claims for large $k$.

## 8. Small sizes and reproduction

For $3\le k\le17$ the [finite tables and witnesses](examples/sharp-small.json) give the numerator rows, with the four columns of Theorem 2, and one actual law per signed omission type. Each law is described by integer multiplicities, fixed residues and counts of the four free residues. The verifier averages over uniform permutations on the free positions. For two such positions, equality uses ordinary sampling without replacement. Each complete law is checked directly.

To exclude smaller denominators, run through the positive $T$ below the stated result. Use (2)--(5), $0\le P,Z\le Q$ even, $\max(0,2P-Q)\le U\le P$, $R\le\min(P,Z)$, and
$$
  (P-Z)^2\le Q(P+Z-2R-2kg+4g).
$$
In (4) this only requires $1\le g\le Q/(5k-5)$ and $0\le d\le Q-(5k-5)g$. The two unknown scaled differences $Q(A_{0i}-B_{0i})$ are even integers between zero and the corresponding parity agreement, separately for the special and the ordinary leaves. Invert the definitions and keep $0\le B\le A\le1$. This leaves 1,061 candidate tables in total.

The [35 inequalities](examples/sharp-lower.json) suffice to reject all candidates. Each is valid on every deterministic tuple at that size and ignores at least one signed observation of its designated type. Thus every table meeting the omission requirement must satisfy it. To verify, translate the reference to zero, assign every residue to each fixed leaf and enumerate every count vector of the four free residues. The price list is a constant followed by the two rows in order. Within each row use pairs of fixed positions including 0, then each fixed position paired with all free leaves, then all pairs of free leaves if there are at least two. Coefficients apply to sums. For a missing first signed entry check $2u+v=0$ on the agreement coefficients of that pair. For a missing second entry check $v=0$. These are finite integer tests.

~~~sh
python3 -B proofs/sharp_four.py
python3 -B proofs/sharp_four.py --ordinary 100 --index 1
python3 -B proofs/sharp_four.py --ordinary 100 --index 1 --omit signed 1 1 7
python3 -B proofs/sharp_four.py --ordinary 1000000 --index 144 --omit agreement 2 4 31
~~~

In each output law a row contains a rational probability, the fixed residues in the displayed index order, the number of free residues 1 and the number of free residues 3. Residue 0 fills the remaining free positions. Uniformly permute the free multiset. The reference word is zero. This representation avoids listing a number of tuples exponential in the number of leaves.
