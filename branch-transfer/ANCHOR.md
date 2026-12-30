# One distinguished label and the other parity

The tests here concern joint laws of residues. We give an obstruction on **every** number of labels from four onwards. All proper restrictions are realizable, and so are both rows of agreements separately and both rows of contrasts separately. The same construction works when there are $b$ choices inside a parity class, for any $b\ge2$ and at least $b+2$ labels.

For modulus four the proof gives an infinite family of facets. A whole collection of them can be separated by one quadratic-time calculation. The implementation is available for the price verifier. It is not used to add an unverified amount to the numerical bound on covering systems.

## 1. A five-label example

Distinguish label $0$. There are four other labels. Every pair agrees in parity with probability $3/4$. In the second row, which asks for equality of the whole residue modulo 4, the probabilities are $3/4$ on pairs involving label 0 and $5/8$ on other pairs.

A label on the same parity as 0 must equal it. Two other labels both have this parity with probability $5/8$, exhausting their entire second-row agreement. So labels on the opposite parity have to be distinct. Let $K$ be their number. Each label is opposite with probability $1/4$, and each pair is jointly opposite with probability $1/8$. Thus $\mathbb E K=1$ and $\mathbb E\binom K2=3/4$. But $K\le2$ requires $\binom K2\le K/2$.

Omitting one of the four other labels gives a realization. With probability $3/8$ send a uniformly selected pair of the remaining three to the two distinct opposite residues. Otherwise all labels equal 0. Omitting label 0 gives another realization. With probability $1/2$ put one randomly chosen label at residue 1 and the others at 0. With probability $1/4$ use residue 2 instead, and otherwise use all zeros.

## 2. The general count

Write $A_{ij},B_{ij}$ for the probabilities of equality modulo 2 and modulo $2b$. Call the other $n$ labels leaves, indexed by $1,\ldots,n$. Write
$$
 x_i=1-A_{0i},\quad m_i=A_{0i}-B_{0i},\qquad
 R_{ij}=\tfrac{1-A_{0i}-A_{0j}+A_{ij}}2,\quad
 Q_{ij}=\tfrac{A_{0i}+A_{0j}+A_{ij}-1}2.
$$
Here $R,Q$ are the probabilities of both leaves being on the opposite parity and both being on the parity of 0, respectively. Sums over pairs below are unordered leaf pairs only. Then
$$
 \boxed{\sum_{i<j}R_{ij}
  \le \frac{b-1}2\sum_i x_i
   +b\sum_{i<j}(B_{ij}-Q_{ij})+b(n-1)\sum_i m_i.}                   \tag{1}
$$
For an actual assignment let $K$ be the number opposite and $h$ the number of other leaves on the parity of 0 differing from it in the second row. At most $(n-1)h$ pairs on the parity of 0 lose their full agreement. On the opposite parity the count $H$ of fully agreeing pairs satisfies $2bH\ge K(K-b)$ by the sum of squares of the $b$ class sizes. Hence $\binom K2\le (b-1)K/2+bH$. Taking the expectation proves (1).

### All proper restrictions can work

For $n\ge b+1$ let
$$
 \theta=\frac{b-1}{n-2},\qquad p=\frac1n,\qquad r=p\theta,\qquad
 \begin{array}{ll}
 A_{0i}=B_{0i}=1-p,& A_{ij}=1-2p+2r,\quad B_{ij}=1-2p+r .
 \end{array}                                                       \tag{2}
$$
Then $m_i=B_{ij}-Q_{ij}=0$, $x_i=p$, $R_{ij}=r$. The left side of (1) exceeds the right side by $(b-1)/(2(n-2))$. This discrepancy remains strict when $b=2$ and $n$ is arbitrarily large.

Here are actual joint laws for every single omission. In each recipe, an unspecified choice of leaves is uniform among sets of the specified size. Assign residue zero unless a change is indicated.

* Omit a leaf. With probability $(n-1)/(nb)$ send $b$ of the remaining $n-1$ leaves to distinct odd residues. Each leaf is sent with probability $p$ and each pair with probability $r$.
* Omit 0. With probability $1-\theta$ move one leaf to 1. With probability $\theta/2$ move one leaf to 2 instead. These disjoint alternatives give the two leaf agreements in (2).

Further omissions are restrictions of these laws. Thus (2) violates a condition that is invisible to **any** tests confined to proper subsets of the words.

### Even complete single-row tests can work

Keep all the labels. With probability $(1-\theta)/b$ move $b$ leaves to 1. With probability $\theta/(b+1)$ move $b+1$ to 1. Denote this law, including its remaining mass at all zeros, by $U$. The number moved has mean one and second factorial moment $(n-1)\theta$. This realizes the parity row. Let $V$ move a single leaf to 1. Half $U$ and half $V$ gives the agreement row $B$ alone, since it uses the same single probabilities and halves the probability that a pair is moved together.

For the separate second contrast $(bB-A)/(b-1)$ we ask for a $b$-symbol law with agreement probabilities $C$ giving $(bC-1)/(b-1)$ equal to that contrast. Use mass $(b-2)/(2b)$ of $U$, half of $V$ and the remaining $1/b$ at all zeros. The single probability of a move is $(b-1)p/b$ and a pair moves together with probability $(b-2)r/(2b)$. These are exactly the required values. The first contrast is immediate from $U$. For $b=2$, both signed matrices are therefore actual sign correlations, which in particular implies positive semidefiniteness.

## 3. A cone of valid inequalities at modulus four

Use $u=2A-1$, $v=2B-A$. Define
$$
 P_{ij}=1+v_{ij}-v_{0i}-v_{0j}-R_{ij},\qquad
 L_i=x_i+\sum_{j\ne i}P_{ij},\qquad F_a=\sum_i a_i L_i .             \tag{3}
$$
The unweighted sum $F_{\mathbf1}$ is twice the right side of (1) less twice the left side for $b=2$. To see when $F_a\ge0$ is valid, first take deterministic labels. Subtract the distinguished residue so that it is 0. Let $J$ be the leaves on the other parity, $k=|J|$, and $h$ the number at residue 2. For $i\in J$ put $\sigma_i=1$ at 1 and $-1$ at 3, and let $D=\sum_{i\in J}\sigma_i$. Direct evaluation gives
$$
 L_i=\begin{cases}
       \sigma_i D+2h,&i\in J,\\
       2k+4(h-1),&\text{residue 2},\\
       0,&\text{residue 0}.
     \end{cases}                                                   \tag{4}
$$
For example, $P_{ij}$ is $\sigma_i\sigma_j$ on two odd residues, 2 on an odd residue and 2, 4 on two copies of residue 2, and zero on every pair with a 0.

A weight vector $a$ is valid precisely when it is nonnegative and on any two disjoint sets the set of greater cardinality has at least the weight of the smaller set. Necessity follows by using $h=0$ and choosing these two sets as the sign classes. Sufficiency follows from (4).

**A short test.** Sort $a_1\le\cdots\le a_n$ temporarily and put $m=a_{\lfloor n/2\rfloor+1}$. The condition above is equivalent to
$$
                         \sum_i |a_i-m|\le m.                       \tag{5}
$$
Indeed for $s=\lfloor(n-1)/2\rfloor$ the weight of the $s+1$ smallest entries must dominate that of the $s$ largest. Expanding at $m$ gives (5) in both parities. Conversely (5) expresses $a$ as a nonnegative combination of the vectors $\mathbf1\pm e_i$. Use $|a_i-m|$ times $\mathbf1+\operatorname{sgn}(a_i-m)e_i$ for each difference and put the remainder on $\mathbf1$. Every one of these generators satisfies the cardinality condition, since changing one coordinate by one can at worst turn a one-vote lead into a tie. The vector $\mathbf1$ is the average of two opposite choices.

For any proposed data, the minimum over these $2n$ rows with the stated normalization is simply
$$
                        \sum_i L_i-\max_i |L_i|.                    \tag{6}
$$
It takes $O(n^2)$ arithmetic operations to separate them at a fixed distinguished label and fixed flips. In (2) every $L_i$ is the same negative number when $b=2$.

## 4. Facets and the exact set through a face

The following statements concern the full $n(n+1)$-dimensional convex hull of the two rows on $n+1$ labels. A facet has codimension one.

* For $n\ge4$, $F_{\mathbf1-e_i}\ge0$ is a facet for every $i$.
* For $n\ge5$, $F_{\mathbf1+e_i}\ge0$ is also a facet. These $2n$ facets are exactly the facets containing the face $F_{\mathbf1}=0$.

Here is a dimension argument over the reals. Use $x_i,m_i,R_{ij},P_{ij}$ as affine coordinates. They recover $A_{0i},B_{0i}$, then $A_{ij}$ and finally $B_{ij}$. The all-zero configuration and the configurations with just one 2 or just one 1 give the origin and every single-coordinate direction on $m$ or $x$. Setting just leaves $i,j$ to odd residues gives $R_{ij}=1$, $P_{ij}=\pm1$ according to the signs, with all other pair coordinates zero. This proves full dimension.

Suppose an affine form vanishes wherever $F_{\mathbf1}=0$. The origin and the single 2 cases remove the constant and $m$ terms. Write the rest as $a\cdot x+d\cdot R+c\cdot P$. Two odd leaves of opposite signs force $c_{ij}=a_i+a_j+d_{ij}$. The form is therefore
$$
                 F_a+\sum_{i<j}d_{ij}(R_{ij}+P_{ij}).
$$
On four odd leaves with two at each sign, and all others zero, this gives $d_{ij}+d_{kl}=0$ for every two disjoint pairs. At $n\ge5$ all $d$ vanish. Indeed the graph of disjoint pairs is connected since pairs sharing one element have a common disjoint pair. There is an odd cycle $12,34,15,23,45,12$. Thus (3) gives all forms through the face. They have $n$ independent coefficients by the single 1 cases. The cone test (5) gives the complete list of possible facet directions through it, once these directions are shown to be facets.

Fix a special leaf $z$. All the preceding test configurations are also tight at either special weight, by (4). For $\mathbf1-e_z$ the configuration with only $z$ odd forces $a_z=0$. Next use the three odd leaves $z,i,j$ with $z,i$ at 1 and $j$ at 3. Their equality forces
$$
                       a_i-a_j+2d_{zi}=0 .
$$
At $n\ge4$, fixing $i$ and varying $j$ implies that all ordinary weights are equal. It follows that $d_{zi}=0$, then $d_{jk}=0$ by a disjoint pair containing $z$. This works also at $n=4$ where the odd-cycle argument was unavailable. The unique supporting direction proves the first claim.

For $\mathbf1+e_z$ at $n\ge5$ we already know $d=0$. Use three odd leaves with $i,j$ at 1 and $z$ at 3. Equality gives $a_i+a_j=a_z$ for every two distinct ordinary leaves. This forces the second claimed direction. The facets are distinct. Since the facet forms are precisely the extreme valid directions through the given face, (5) proves the list is exhaustive. In particular an arbitrary number of labels is essential even for this family of facets. The fixed-label flips below transport this statement to other faces.

## 5. Charging a matrix

For $T=\sum_i a_i$, the signed form $4F_a$ has constant $(3n-1)T$. Its coefficients on $u,v$ are as follows.

| Pair | $u$ | $v$ |
|---|---:|---:|
| $0,i$ | $(n-4)a_i+T$ | $-4((n-2)a_i+T)$ |
| $i,j$ | $-(a_i+a_j)$ | $4(a_i+a_j)$ |

Independent flips of second digits multiply a $v$ coefficient by the product of the two chosen signs. They leave $u$ unchanged. As in [TRIPLES.md](TRIPLES.md), the two levels can be any two increasing binary levels, by using common random bit flips within each true parent. A support inequality must be charged once across these levels, as explained in [ORACLE.md](ORACLE.md).

[anchor.py](proofs/anchor.py) generates the table in canonical local order with label 0 first. The price compiler recovers the proposed $a$ and the flips from the signed coefficients. It checks (5), recomputes the entire table and exhibits an attaining tuple. This avoids exponential enumeration even on the complete graph. Other tables pass to the general exact algorithm. The tests compare the rule against direct minimization for small arities, check the coefficient identities, verify independent rank lower bounds and process an example with 101 labels.

~~~sh
python3 -B proofs/anchor.py
python3 -B proofs/anchor.py --leaves 4
python3 -B proofs/anchor.py --leaves 6 --children 3
python3 -B proofs/anchor.py --leaves 5 --price 0
~~~

The last command emits a one-row price file on the first six laws. An application must choose actual law indices and a legal integer multiplier. The formula does not assert that the extra fee improves any particular numerical certificate.


## 6. Relation to two-level graph partitioning

The underlying pair variables have an earlier optimization interpretation. In the two-level partitioning problem of J. Fairbrother, A. N. Letchford and K. Briggs, take the complete graph and the alphabet sizes $2,b$. The edge projections $y,z$ in their Section 3 are precisely the deterministic coordinates of $A,B$. See [their paper, Computational Optimization and Applications 69 (2018), 653–676](https://doi.org/10.1007/s10589-017-9967-9).

The data (2) pass all three families of clique tests (18)–(20) there. The first two follow from the separate laws for $A,B$. For the third, the law with agreement matrix $C$ above gives $bB-A=bC-1$ entry by entry. On any clique of size $bt+s$, $0\le s<b$, the number of equal symbol pairs in a $b$-symbol assignment is at least $(b-s)\binom t2+s\binom{t+1}2$ by equalizing the class sizes. Substitute this into the sum of $bC-1$ to obtain (20). At $b=2$ it is the usual lower bound on a sum of pairwise sign products. Formula (1) retains a distinguished vertex and counts only the opposite parity. The separation here concerns the edge projections and those specified inequalities. It makes no assertion about priority or every possible extended formulation.
