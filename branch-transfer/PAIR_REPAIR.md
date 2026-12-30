# An exact two-parameter region for repairing one signed entry

Take an even number $n\ge4$ of words modulo four. Choose signs $b_i,c_i$ with $\sum b_i\equiv2\bmod4$. For $i\ne j$ prescribe the signed observations
$$
 U_{ij}=-\lambda b_i b_j,\qquad V_{ij}=-\mu c_i c_j,
                 \qquad \lambda,\mu\ge0 .                       \tag{1}
$$
Here $U=2A-1$, $V=2B-A$, where $A$ is the probability of equal parity and $B$ the probability of equality modulo four. A single entry means one unordered pair in **one of $U,V$**. Deleting a probability in $A,B$ is a different operation. Call (1) repairable if every one-entry deletion is realizable by some joint law. The laws after different deletions may differ.

Write $t=n-1$ and
$$
          \delta=\frac{4-3n+nt(\lambda+2\mu)}{2}.                 \tag{2}
$$
Call the signs mixed when both signs occur in $b$. The vector $c$ can always be removed by flipping the second digit separately at each position. It has no effect on the decisions below.

**Theorem.** Restrict to $0\le\lambda,\mu\le1/t$. Outside this square neither a full realization nor all single deletions are possible.

* Full realizability is equivalent to $\delta\le0$.
* For mixed signs, repairability is equivalent to $\delta\le1+\lambda-2\mu$. At $n=4$ also require $2\lambda+9\mu\le3$.
* For constant first signs, repairability is equivalent to $\delta\le\min(1+\lambda,1-\lambda+2\mu)$.

In particular $(1/n,1/n)$ is repairable, has no joint law, and violates its own facet by exactly $1/2$. In this family the smallest common denominator of the two **signed** tables with this property is $n$. The smallest denominator measured on the two **probability** tables, keeping the same signed deletion question, is
$$
 \begin{cases}
       14 & n=4,\\
       16 & n=6,\\
       3n-1 & n\ge10,\ b\text{ constant},\\
       4n & n\ge8,\ b\text{ mixed}.
 \end{cases}                                                     \tag{3}
$$
The full-realization assertion and all necessary conditions have short direct proofs. The sufficient one-entry assertion uses a finite rational certificate and a construction extending it to arbitrary $n$. No asymptotic numerical test is involved.

## 1. Obstructions

Write $X_i=\pm1$ for parity and $Y_i=\pm1$ for the second digit. Pair observations are the expectations of $X_iX_j$ and $\mathbf1_{X_i=X_j}Y_iY_j$. Each matrix with diagonal one is positive semidefinite. Even for the deletion theorem each layer is left intact by deleting in the other. The signed sums therefore give the two upper limits $1/t$.

By [SIGNED.md](SIGNED.md) (4), full realization requires $\delta\le0$. If one first entry is erased it must move by at least $\delta$ in direction $b_i b_j$. For opposite first signs the new $U_{ij}$ is at most $\lambda-\delta$ while $|V_{ij}|=\mu$. The latter cannot exceed $(1+U_{ij})/2$. This proves the mixed bound. For equal first signs the new first entry cannot exceed one, giving $\delta\le1+\lambda$. If instead the second entry of such a pair is erased, the necessary change is at least $\delta/2$ in the aligned direction. The available interval ends at $(1-\lambda)/2$, giving $\delta\le1-\lambda+2\mu$. For mixed signs these last two inequalities follow in the square from the mixed one. Indeed if $\delta>0$ then $2\mu>(2n-4)/(nt)\ge\lambda$.

For $n=4$, take first signs $(+,+,+,-)$ and $c_i=1$ after relabeling. Use the following inequality with no first entry on pair 34,
$$
\begin{aligned}
 0\le {}& 6+U_{13}-U_{14}+U_{23}-U_{24}\\
        &+2V_{12}+4V_{13}+2V_{14}+4V_{23}+2V_{24}+4V_{34}.
\end{aligned}
$$
This is one of the four-word tests in [TRIPLES.md](TRIPLES.md). It can also be verified on the 256 assignments directly. Substitution gives precisely the extra cut in the theorem.

## 2. Full realizability in the square

At zero the independent uniform law suffices. At $(1/t,0)$ take the $b_iX_i$ uniformly balanced, and independent fair second signs. At $(0,1/t)$ take parity signs uniformly among those with an even number of plus signs. Every pair has independent parity. Balance the second signs in each parity group, uniformly. The law is exchangeable, and its two second sums vanish, so every off-diagonal second entry equals $-1/t$.

The line $\delta=0$ adds two endpoints. For $\mu=1/t$ flip one $b_i$ uniformly and apply the matching lemma of [SIGNED.md](SIGNED.md) Section 7. Every first pair is flipped with probability $2/n$, so this gives $\lambda=(n-4)/(nt)$. It preserves all second observations.

For $\lambda=1/t$ the desired value is $\mu=(n-2)/(nt)$. Choose the $b_iX_i$ uniformly balanced. Both actual parity groups have odd size, because $b$ has signed total two modulo four. Require the second signs in each parity to sum to $+1$, using an optional common flip in each group afterwards. If $b$ is constant, a uniform choice suffices by exchangeability. The sum of the two squared totals is two.

Suppose there are $a$ positive and $d$ negative first signs, $a\ge d>0$. Let $r,d-r$ be the numbers of negative rows in the two parity groups. The corresponding positive counts are larger by the same positive odd number $(a-d)/2$. Thus **any** sums $z,w$ of $r,d-r$ signs can be used on the negative rows. The positive rows can supply $1-z,1-w$. Choose uniformly within each part. By symmetry and the two prescribed total sums it suffices to check
$$
 \mathbb E(z+w)=2d/n,\qquad \mathbb E(z^2+w^2)=D=d-\mu d(d-1).
$$
Indeed these give the signed sum over distinct negative pairs, then the cross sum and the positive sum.

For the smallest squares use magnitudes $r\bmod2,(d-r)\bmod2$. Their expected sum $J$ is also their expected square sum. For odd $d$ it is one. For even $d$ the hypergeometric law gives
$$
 J=1-(-1)^{d/2}\binom{n/2}{d/2}\big/\binom nd .
$$
This follows by taking the alternating coefficient of $(1-x)^{n/2}(1+x)^{n/2}$. The ratio is at most $1/(n-1)$ for $2\le d\le n/2$, since the ratio of two consecutive even cases is $(d+1)/(n-d-1)$. Thus $J\ge2d/n$. At the largest squares use magnitudes $r,d-r$, giving sum $d$. In either choice select the common sign to give the prescribed expected sum $2d/n$.

Now $J\le D$. For $d=1$ there is equality, for $d=2$ use $J=n/(n-1)$ and $n\ge6$, and for $d\ge3$ use $J\le2\le(d+1)/2\le D$. The largest choice gives at least $d$ in expectation since the magnitudes are nonnegative integers. Interpolate between the two choices. All choices have rational probabilities. This proves both endpoints, so convexity proves the full assertion.

## 3. The remaining corners

We now need a law at each new vertex of the single-deletion polygon, separately for each choice of missing coordinate. Write $\lambda=l/L,\ \mu=q/L,\ \delta=e/L$. The following lists the remaining corners, with $t=n-1$. A constant $b$ is possible here only for $n\equiv2\bmod4$.

| Case | $L$ | $l$ | $q$ |
|---|---:|---:|---:|
| Mixed, first corner | $t(nt+2)$ | $nt+2$ | $t^2+1$ |
| Mixed, second corner, $n\ge6$ | $t(nt-2)$ | $(n-2)t-4$ | $nt-2$ |
| Mixed, second corner, $n=4$ | 17 | 3 | 5 |
| Constant, first corner | $t(n+1)$ | $n+1$ | $n$ |
| Constant, second corner | $t(n+1)$ | $n-1$ | $n+1$ |
| Constant, third corner | $3nt-2$ | $3n-2$ | $3n-2$ |

Intersect the line from Section 1 with the top and right sides of the square, or with the extra line at four. In the constant case also intersect the two repair lines. This gives the table. At each listed point the program checks $2e=(4-3n)L+nt(l+2q)$. We realize the missing entry by a change of exactly $b_i b_j\delta$ at level one or $\delta/2$ at level two after removing $c$. The following construction treats every possible missing pair, with no estimate of how often it occurs.

## 4. Seventeen integers per outcome

Mark the two positions of the omitted observation. Let $u,v$ be their first signs in $b$. Among the other positions take $a$ positives and $d$ negatives. Thus $n=a+d+2$. From this section on the counts exclude the two marked rows. Use $X_1=Y_1=1$ and write $X_2=x$, $Y_2=y$. We may take $y=1$ if $x=-1$ by a common second flip on the other parity. Put
$$
  H_i=(\mathbf1_{X_i=1}Y_i,\ \mathbf1_{X_i=-1}Y_i).
$$
Let $I,J$ denote the sums of first signs in the two unmarked groups, and let $U,V$ be the corresponding vector sums of $H_i$. The observation vector begins with a constant one. Its next eight entries are
$$
       X_1X_2,\ X_1I,\ X_1J,\ X_2I,\ X_2J,\ I^2,\ IJ,\ J^2 .
$$
The last eight are the same products with $H_1,H_2,U,V$ and the dot product. A nonnegative distribution on these observations suffices. Conditional on a histogram pair, randomly permute both unmarked groups separately. Thus each group sum determines the common pair value when divided by its number of ordered pairs. Subtract the diagonal count first in the case of a square. Empty classes carry no requirement.

Multiply the target moments by $2L$. At level one set $(f,g,s,z)=(u,v,-1,l)$ and at level two use $(1,1,1,q)$. Let $p$ be $2e$ if the current level and the deletion are both one, $e$ if both are two, and zero otherwise. Then the eight target entries are
$$
 \left(
 fg(-2z+p),\
 -2zfa,\ -2zfsd,\ -2zga,\ -2zgsd,\
 2a(L-(a-1)z),\ -2szad,\ 2d(L-(d-1)z)
 \right).                                                       \tag{4}
$$
The leading target mass is $2L$. These have been transcribed from (1) directly in the verifier.

## 5. Why a finite catalogue covers every size

Reduce each unmarked group size to $0,1,2,3$ if already there, and otherwise to its representative in $\{4,5,6,7\}$ modulo four. Write the full sizes as $a+x,d+y$ where $a,d$ now denote these representatives and $x,y$ are nonnegative multiples of four. A representative less than four permits no growth. Reversing all signs and then interchanging the two marked rows if necessary, take $a\ge d$ and $u\ge v$. These transformations preserve the problem. The corner formulas do not change within such a family. In particular a group represented by zero is always empty.

Let $T(x,y)$ be the target (4), with full sizes and mass. Subtract the vector $R$ whose only nonzero entries are the last three positions at each level, there equal to
$$
                 2xy(l,l,l),\qquad 2xy(q,-q,q).
$$
We certify the polynomial identity
$$
           T(x,y)-R(x,y)=\sum_{i+j\le3} x^i y^j M_{ij}.          \tag{5}
$$
Each $M_{ij}$ is a **nonnegative rational combination of actual outcomes on the two small groups**. The constant column on the right therefore sums to mass $2L$ at the requested sizes. In particular the normalized coefficients can be used to sample an outcome. The two cardinalities $a,d$ in this finite test never exceed seven.

The target has degree at most three in each variable. Indeed $L$ has degree at most three, $l,q$ at most two, and $L-nl,L-nq$ at most two. Every term $a(L-(a-1)z)$ with $a$ a full group size is a sum of a degree-three term and a multiple of the product of the two full group sizes times $z$. The latter is at most cubic in either variable separately. The correction $e$ is also at most cubic since it equals $L+l-2q$, $L-l+2q$ or $L+l$ on the relevant unbounded corners. Equality on the Cartesian product of $0,4,8,12$ in each variable allowed to grow proves the entire identity. A fixed variable is tested just at zero. This verifies all coefficients without trusting any numerical interpolation.

It remains to add $R$ using the extra rows. With $w=\min(x,y)>0$, put $w/4$ independent groups of four new positive-negative pairs into the law. In each pair use the same parity on both rows and opposite second signs. Among its four positive rows choose the following parities.
* With probability $xy l/(4w L)$ use four equal signs, equally often plus and minus.
* Otherwise choose two of each sign, uniformly.

With probability $xy q/(w L)$ choose the four positive second signs independently and fairly. Otherwise balance them uniformly within each parity. This is possible since both parity groups have even sizes. These are valid probabilities since $\max(l,q)/L\le1/(n-1)$ and $xy/w=\max(x,y)\le n-1$.

Each new group has zero means. The total added first sums on the two sides coincide and have expected square $xy l/L$. The total added second vectors are negatives of one another and have expected squared norm $xy q/L$. All products with the original sums average to zero. The other new rows occur in groups of four equal first coefficients in $b$. Assign the four different residues once each in each group. Both of their sums vanish. This also handles $w=0$. Thus the **unnormalized** contribution of the added rows is precisely $R$.

Finally permute all unmarked positions of each sign, including the added rows, and restore the row-specific second-digit flips. This proves the one-entry claim for the entire polygon.

## 6. What is checked

[The catalogue](examples/repair-atoms.json.gz) contains 122 cases, 626 nonempty coefficient blocks and 6790 positive rational atoms. [pair_repair.py](proofs/pair_repair.py) reconstructs both histograms in each atom, checks integrality and counts, sums its 17 entries with rational coefficients, and verifies 872 vector identities. This part needs only Python's standard library. The verification at four uses the separate second corner in the table. The missing-entry rule for that small case is essential.

~~~sh
python3 -B proofs/pair_repair.py
python3 -B proofs/pair_repair.py --first ++++-- --edge 0 4 --level 1 --corner 1
python3 -B proofs/pair_repair.py --first ++++++++++++++-------- --edge 1 4 --level 2 --corner 2
~~~

Each state in a returned recipe has the second marked residue, the two unmarked histograms on the representatives, and its exact probability. Row indices are zero-based. Apply the extra groups as in Section 5 before uniformly permuting the indicated positions. If a nonconstant $c$ is requested, apply the second flips last. The numerical routine [fit_signed.py](search/fit_signed.py) is only a way to discover the small supports of the coefficient blocks. It reconstructs weights by rational elimination. One may generate an alternative file with `python3 -B search/fit_signed.py --output trial.json.gz`.

## 7. Denominators

In the signed coordinates both positive parameters must be at most $1/t$. A zero parameter cannot give $\delta>0$ in this square. For common signed denominator less than $n$, both parameters would therefore be $1/t$. This has $\delta=2$, contradicting the repair bound. Taking $\lambda=\mu=1/n$ gives $\delta=1/2$ and meets every repair bound. This proves the signed minimum.

For the ordinary probabilities let the common denominator be $T$. Write $l=T\lambda$ and $q=T\mu$. A same-sign pair in $b$ exists. The necessary and sufficient divisibilities are
$$
         T-l\equiv2q\pmod4,\qquad
               l\equiv0\pmod2\quad\text{if the signs are mixed}.
$$
This follows from $4B_{ij}=1-\lambda b_i b_j-2\mu c_i c_j$ and $2A_{ij}=1-\lambda b_i b_j$. Take $l=q=4,T=4n$ for the general mixed case. In the constant case take $l=q=3,T=3n-1$. At four use $l=4,q=3,T=14$ and at six use $l=2,q=3,T=16$. All these choices satisfy the repair inequalities strictly or at equality and have positive $\delta$.

For $n\ge16$ and $T<4n$ put $k=\lfloor T/(n-1)\rfloor\le4$. If $l+2q\le3k-1$, a violation requires $n(3k-1)>(3n-4)k$, so $n<4k$, impossible. Thus $l=q=k$. The repair constraint excludes $T=k(n-1)$ and a violation requires $T<kn+kn/(3n-4)$. Together with $T\equiv3k\bmod4$ this excludes $k=1,2$ when $b$ is constant and $k=2,4$ when it is mixed. Mixed signs require even $k$. In the constant case $n\equiv2\bmod4$ and the first possibility for $k=3$ is $T=3n-1$. For $4\le n<16$ the short exhaustive arithmetic check in [repair_tests.py](proofs/repair_tests.py) gives (3).

Only the input table has the specified denominator. No bound of that size on the denominator of a repairing law is needed. The family (1) and the deletion coordinates are essential to the minima here.

## 8. Selecting a particular point of the polygon

The commands below request the two minimal-denominator examples, a pair of user-chosen rational parameters, and the independent arithmetic tests.

~~~sh
python3 -B proofs/pair_repair.py --first ++++-- --minimum --edge 0 4 --level 1
python3 -B proofs/pair_repair.py --first ++++-- --equal --edge 2 5 --level 2
python3 -B proofs/pair_repair.py --first ++++-- --parameters 1/9 1/6
python3 -B proofs/repair_tests.py
~~~

The output gives rational barycentric weights on a triangle with one vertex at the origin. Sample the component first. A named component uses the origin (uniform independent residues), the parity endpoint or the second endpoint described in Section 2. These components always use the supplied $b,c$, including the indicated second-digit flips. A catalogue component uses the recipe of Section 6. The value in the omitted entry is allowed to depend on the choice of component and on which entry was removed. All the requested entries are recovered after averaging.

At $n=6$ with the first four rows positive and the last two negative, the choice $\lambda=1/8,\mu=3/16,c_i=1$ has within-group probabilities $7/16,2/16$ and cross probabilities $9/16,3/16$. This is a second example distinct from (7) of [SIGNED.md](SIGNED.md). Here $\delta=1/2$. The earlier example permits every row deletion, while this one permits every individual signed observation deletion.

In addition to the grid certificate, [the tests](logs/repair-tests.log) recover every pair of each of 398 small boundary completions by drawing directly from the two histograms. The four-row cut is minimized over all deterministic tuples. The denominator loop checks 28978 candidate numerators for smaller denominators, with both sign cases whenever possible, through $n=80$.
