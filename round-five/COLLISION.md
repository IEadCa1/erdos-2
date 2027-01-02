# Common contacts on two residue axes

Taiheng Zhou · research note for Erdős problem 2

**核心结论**　模 4 和模 3 的边际分布都均匀时，任意一对可以选择完全不相交的
联合分布。但三组同时选择时，三对模 12 碰撞概率之和至少为 $1/16$，且可以达到。
这里还给出不限均匀分布的二次不等式、任意带权图的接口，以及把碰撞变成旧行缺额
的方法。数值上界 12369 没有预支这里的收益。

[Exact checks and reusable routines](collision.py) · [Parameter theorem in Lean](lean/ColumnBudget.lean) · [Local algebra](lean/CrossGrid.lean)

## 1. A quadratic estimate from the two marginals

For a nonnegative $b$ by $q$ table $X$ let $r,c$ be its row and column
sums and $s$ its total. Norms below are sums of squares followed by a
square root, including on tables. For every $t>0$ put
$$
 a=2+1/t,\quad d=1+t,\quad
 A=\frac{t}{(2t+1)(t+1)^2},\quad B=2tA .
$$
Then
$$
 \boxed{\quad \|X\|^2+\frac{s^2}{bA+qB}
                       \le a\|r\|^2+d\|c\|^2 .\quad}                 \tag{1}
$$
For each $t$, the coefficient of $s^2$ is sharp for all integers
$q\le b\le2q$. For $b=4,q=3,t=1$ this gives
$\|X\|^2\le3\|r\|^2+2\|c\|^2-6s^2/5$.

**Proof.** Work only with positive cells $x=X_{ij}$. Set
$u=x/r_i$, $v=x/c_j$ and
$$
 f(u,v)=\frac{uv}{a v+d u-u v},\qquad g(u,v)=f(u,v)-Au.
$$
Each nonempty row has $\sum u=1$. We claim that each nonempty column
has $\sum g\le B$. For a fixed $v$, $f$ is concave and increasing in
$u$. Its derivative is $a v^2/(a v+(d-v)u)^2$. Maximizing $g$ for
$0\le u\le1$ therefore gives
$$
 g(u,v)\le
 \begin{cases}
 \displaystyle \frac{t^2}{(1+t)^2}\frac{v}{1+t-v},&v\le1/2,\\[4pt]
 \displaystyle \frac{v}{d+(a-1)v}-A,&v\ge1/2 .
 \end{cases}                                                       \tag{2}
$$
For the first line the maximizing $u$ is $(2t+1)v/(1+t-v)$. For the
second it is 1. One can instead clear denominators. For the first
line the difference reduces to $t((2t+1)v-u(1+t-v))^2\ge0$.

If all $v\le1/2$, use $1+t-v\ge t+1/2$ and $\sum v=1$ in the first
line. Otherwise a single entry has $v>1/2$. All other entries have
second share at most $1-v$. Their denominators in the first line
are at least $t+v$. Hence the entire column costs at most
$$
      \frac{v}{d+(a-1)v}-A+
           \frac{t^2}{(1+t)^2}\frac{1-v}{t+v}=B .
$$
It follows that $\sum f\le bA+qB$. At the same time
$\sum x^2/f=a\|r\|^2+d\|c\|^2-\|X\|^2$. Apply Cauchy–Schwarz to the
sum of $x$ to prove (1). The zero table is immediate.

The Lean theorem `ErdosTwo.ColumnBudget.matrix` verifies (1) for every
positive rational $t$ by clearing the factor $t$ and summing a
pointwise Young inequality. The inputs list positive cells by rows
and by columns. The theorem requires the same multiset in both lists
and checks the relation to row and column masses. In that notation
it proves
$$
 (2t+1)(1+t)^2s^2 \le (b+2tq)
   \left((2t+1)\|r\|^2+t(1+t)\|c\|^2-t\|X\|^2\right).
$$
The remaining graph argument, the extremal construction and the
passage from first assignments are mathematical arguments below.

To attain equality use $2q-b$ columns with a single occupied row and
$b-q$ columns with two occupied rows. Every row occurs exactly once.
Use entry $2t+1$ in a singleton column and $t+1$ in a double column.
The column inequalities are equalities and $x/f$ is constant. Scaling
is arbitrary.

For practical use at $4$ by $3$, write $r^\circ=r-s{\bf1}/4$ and
$c^\circ=c-s{\bf1}/3$. The price on the right after subtracting the mass
term is
$$
 (2+1/t)\|r^\circ\|^2+(1+t)\|c^\circ\|^2+
                       \frac{8t+5}{12(2+3t)}s^2.                     \tag{3}
$$
For fixed marginals, the derivative multiplied by $t^2$ is
$-\|r^\circ\|^2+t^2\|c^\circ\|^2+s^2t^2/(12(2+3t)^2)$, which is
nondecreasing. A rational bracket or a short list of positive rational
values suffices for certified prices. With $r^\circ=0$, the limit
$t\downarrow0$ yields $\|X\|^2\le\|c^\circ\|^2+5s^2/24$.

For general dimensions the function `best_axis_bound` encloses the
best upper bound in this family. Put $R=\|r-s{\bf1}/b\|^2$ and
$C=\|c-s{\bf1}/q\|^2$. The bound becomes
$$
 2R+C+R/t+Ct+
 \frac{s^2\big((b^2-3bq+4q^2)t+b^2-2bq+2q^2\big)}
             {bq(b+2qt)}.
$$
Its derivative times $t^2$ equals
$$
 -R+t^2 C + \frac{\Gamma t^2}{(b+2qt)^2},\qquad
 \Gamma=\frac{s^2(b-q)(b-2q)^2}{bq}.
$$
For $\Gamma\ge0$ this quantity is nondecreasing. For $\Gamma<0$
its derivative divided by $2t$ is $C+b\Gamma/(b+2qt)^3$, again
nondecreasing. Since it starts at $-R\le0$, there is at most one
strict crossing from negative to positive. The routine first checks
the zero and infinite limits when finite and optimal. Otherwise it
brackets the crossing by powers of two and uses rational bisection.
On a bracket use the smaller endpoint value separately in each
monotone term to bound the infimum from below. Only the upper value
may be used as a price in the proof.

## 2. A price on a graph of allowed contacts

For tables $X_i$ of equal dimensions define
$$
 P_i(x,y)=r_i(x)/q+c_i(y)/b-s_i/(bq),\qquad Z_i=X_i-P_i .
$$
$Z_i$ has zero row sums and zero column sums. Thus every $Z_i$ is
orthogonal to every $P_j$. In particular
$$
 D_{ij}=\langle P_i,P_j\rangle
       =r_i\cdot r_j/q+c_i\cdot c_j/b-s_i s_j/(bq).
$$
Let $w_{ij}\ge0$ be prices on permitted unordered pairs. Let $d_i$ be
any diagonal completing the symmetric off-diagonal matrix $w$ to a
positive semidefinite matrix. Let $K_i$ be any upper bound for
$\|X_i\|^2$, for instance the least of (1) in the two orientations
and the two trivial marginal squares. Applying the completed matrix
to every cell of the residuals gives
$$
 \boxed{\quad\sum_{i<j}w_{ij}\langle X_i,X_j\rangle
      \ge \sum_{i<j}w_{ij}D_{ij}
            -\tfrac12\sum_i d_i(K_i-D_{ii}).\quad}                 \tag{4}
$$
All the inputs on the right can be taken from **separate projections**.
It is not necessary to guess the products of two marginal collision
probabilities. The bound permits unrelated couplings at every vertex.
It also respects a forbidden edge by setting its weight to zero.

For a clique with unit prices take $d_i=1$. Retaining only the total
mass term in $\|\sum X_i\|^2$ gives the useful weaker specialization
$$
 \sum_{i<j}\langle X_i,X_j\rangle+
       \tfrac32\sum_i\|r_i^\circ\|^2+\sum_i\|c_i^\circ\|^2
     \ge \frac{(\sum_i s_i)^2}{24}-\frac{13}{120}\sum_i s_i^2.      \tag{5}
$$
It follows by (3) at $t=1$. With three balanced probability tables the
right side is $1/20$. Taking the limiting price $5/24$ in (4) improves
this to $1/16$.

For compatibility with the binary sign basis take the four row masses
in residue order $(r_0,r_1,r_2,r_3)$. If
$u=r_0+r_2-r_1-r_3$ and $v=(r_0-r_2,r_1-r_3)$ then
$4\|r^\circ\|^2=u^2+2\|v\|^2$. Likewise with the three equilateral unit
vectors $e_j$ at the trit, $\|\sum c_j e_j\|^2=3\|c^\circ\|^2/2$.
Thus the two imbalance penalties have ordinary quadratic coordinates.

The routine $\,\texttt{projection_cut}\,$ uses rational elimination to
test the supplied diagonal. A zero pivot must have zero remaining row.
The optional exact oracle computes $\max\|X_i\|^2$ at fixed small
margins by peeling a supporting forest. A positive cycle can be
perturbed with alternating signs in either direction. Convexity makes
one endpoint at least as good and removes an edge. In a forest there
is a leaf, whose incident mass is the smaller of the two remaining
marginal amounts. Try every such cell, subtract the smaller amount and
memoize the sorted residual margins. This includes every possible
maximizer, and all its outputs describe feasible tables.

## 3. Exact answer for any number of balanced mod-12 laws

Let $L_k$ be the minimum of the sum of unordered pair contacts of $k$
probability tables with uniform mod 4 and mod 3 marginals. Then
$$
 L_0=L_1=L_2=0,\qquad
 L_k=\frac{k(2k-5)}{48}+\frac{\mathbf1_{k=5}}{48}\qquad (k\ge3).    \tag{6}
$$

**Lower bound.** The objective is linear in each table separately.
Starting from a minimizing tuple, use the alternating cycle procedure
with the minimizing endpoint, one table at a time. Each support becomes
a forest. Multiply each table by 12. Row sums are 3 and column sums
are 4. Leaf removal proves that all entries are integers. No nonempty
proper component is possible since $3r=4c$ for its row and column
counts. The forest therefore has six edges. Every column has at
least two entries, hence exactly two.

There are only two types. In type A all columns have entries $3,1$.
Three different rows carry a 3 and the fourth row is $(1,1,1)$.
Type B has one column $2,2$ and two columns $3,1$. Two such double
columns are impossible since their four entries of size 2 would need
four distinct rows, leaving no row for a 3 or for a third double
column. In type B two rows are permutations of $(2,1,0)$.
The squared energies of A and B are 30 and 28, respectively.

Let $b'$ count type B tables and $S$ be the sum of the scaled tables.
The identity for the pair sum is
$$
  144\sum_{i<j}\langle X_i,X_j\rangle
       =6k^2-15k+b'+\tfrac12\sum_{x,y}(S_{xy}-k)^2.                 \tag{7}
$$
Only $k=5$ needs an extra argument. If $S$ is flat, a row cannot have
exactly one split of type $(2,1,0)$, by reduction modulo 3. At most
$b'$ rows can therefore be split, since there are $2b'$ split incidences.
Every unsplit row needs at least two occurrences of $(1,1,1)$ because
$5\equiv2\bmod3$. Thus $2(4-b')\le5-b'$ and $b'\ge3$.
If $S$ is nonflat, the integer residual with zero row and column sums
has squared norm at least 4, enough when $b'\ge1$. If $b'=0$ all
three entries in any residual row are congruent modulo 3. A nonzero
integer row of sum zero with this property has squared norm at least 6.
The two correction terms in (7) therefore sum to at least 3 at $k=5$.

**Attainment.** For $k=2$ disjoint matrices in units of $1/12$ are
$$
 \begin{pmatrix}3&0&0\\0&3&0\\1&0&2\\0&1&2\end{pmatrix},
 \qquad
 \begin{pmatrix}0&1&2\\1&0&2\\0&3&0\\3&0&0\end{pmatrix}.
$$
With this displayed pair fixed, the least additional contact with a
third balanced table is $16/144=1/9$. The column minima of
the sum of the displayed pair are $1,1,2$, and each column must
receive four units. The four rows $(0,1,2),(1,0,2),(3,0,0),(0,3,0)$
attain the resulting lower bound $4(1+1+2)$. See [the three-table demo](examples/contacts.html).

For $k=3$ rotate the three peaks in the first three rows and leave
the last row $(1,1,1)$. For $k=4$ use four type A tables indexed by
$j\bmod4$, with flat row $j$. In row $i\ne j$ put the 3 in column
$((i-j)\bmod4)-1$. Both blocks sum to a flat table. Concatenate such
blocks for every $k\ge6$, since $6,7,8$ are sums of 3 and 4.

For $k=5$ take two of the three cyclic type A tables with the identity
peak permutation omitted. Add three type B tables indexed by $j\bmod3$.
In rows $j,j+1$ put 2 in column $j$ and 1 in column one more than the
row index modulo 3. In row $j+2$ put 3 in column $j+2$. In the fourth
row put 3 in column $j+1$. The first three indices are all taken modulo 3.
The sum is flat and $b'=3$, proving equality. The program enumerates
the 96 individual vertices and all 152096 unordered triples with
repetitions. The proof of (6) holds for all $k$, independently of the
finite tests.

## 4. From a contact to an actual first-assignment deficit

Use the original old assignment order of [DEFICIT, §1](DEFICIT.md).
Take disjoint families of old even rows, all of exact binary depth 2
and divisible by 3. For a priced edge between two families require
$\gcd(m,n)=12$ for **every** cross pair. The labels give a table $X_i$
by putting each scaled first-assignment mass at its one mod 12 cell.
Weights on edges now lie in $[0,1]$.

Fix a present target $j$. At its binary cylinder the earlier compatible
assignments from the other priced families have densities $4x_i$,
all in the target's first trit. Overwrite the odd digits prescribed
by the target, as in [PROJECTION, §§1–2](../branch-transfer/PROJECTION.md).
Each selected assignment is carried to an earlier hit. Membership in
the obstruction event after overwriting is independent of the overwritten
digits, and this event has scaled mass at most $m_j\ell_j$. Before
overwriting all the selected inputs are disjoint and lie on one of
three equally likely first trits. Consequently
$$
           m_j\ell_j\ge12\sum_{i\ {\rm selected}}w_{ij}x_i.
$$
Here the subscript of $w$ refers to the families of the two rows.
Since $m_j x_j\le W_j\le1$, multiply by $x_j$ and use
$\ell_j\ge0$. A missing target has $x_j=0$ and satisfies the resulting
bound as well. Summing once per target gives
$$
           \sum_{j\ {\rm in\ the\ families}}\ell_j
              \ \ge\ 12\sum_{i<j}w_{ij}\langle X_i,X_j\rangle .     \tag{8}
$$
For an explicit class take three families $12p^e$ with $p=5,7,11$
and $e\ge5$, respectively. No balance of these particular families is
assumed. The right side of (5) can be used even without balance, at
the displayed cost in marginal contrasts.

Equations (4) and (8) are an interface to a new certificate. They draw
on an old deficit already used elsewhere. A proof using them must reserve
the corresponding share or replace earlier inequalities. The present
numerical results do not add (8) to an amount charged on the same rows.

