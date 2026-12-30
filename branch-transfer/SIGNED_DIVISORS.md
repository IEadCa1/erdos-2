# Signed counts on all divisors at once

A test at 4 compares parity with the next binary digit. At 12 one may also want agreement modulo 3, 4 and 6 **in the same experiment**. The three moduli do not form a chain. This note answers two questions. Which integer counts of labels produce a joint inequality on all divisor observations? What is the exact codimension of the resulting face for mixed signs?

Section 4 gives a reason for using primitive contrasts. In that basis a single violated inequality can require every observation of every pair. [DIVISOR_REPAIR.md](DIVISOR_REPAIR.md) gives rational probability laws after any one observation is erased. The counting results here are independent of the computer-assisted upper bound on $C_{90}$.

## 1. Primitive contrasts

Take $n$ residues $x_i$ modulo $Q\ge2$. Let $A_e(i,j)$ be the indicator of agreement modulo $e$, for every $e\mid Q$. Write $A_1=1$. Use the Ramanujan sums
$$
 c_d(x)=\sum_{e\mid\gcd(d,x)}e\,\mu(d/e),\qquad C_d(i,j)=c_d(x_i-x_j).
$$
Here $\mu$ is the Möbius function. Equivalently
$$
 d A_d=\sum_{e\mid d} C_e,\qquad C_1=1,\qquad c_d(0)=\varphi(d).
$$
Thus these are two invertible coordinate descriptions of a full table. Deleting an entry in one basis need not be the same as deleting an entry in the other. For $Q=4$, $C_2=2A_2-1$ and $C_4=2(2A_4-A_2)$. For $Q=12$, the coordinates of the three composite divisors are
$$
 C_4=4A_4-2A_2,\quad C_6=6A_6-3A_3-2A_2+1,\quad
 C_{12}=12A_{12}-6A_6-4A_4+2A_2 .
$$

The kernel $c_d(x-z)/Q$ is the orthogonal projector onto characters of exact order $d$ on the cyclic group. Indeed, expand the sum of the characters of order dividing $d$ as $d\,\mathbf 1_{d\mid x-z}$ and invert on divisors. Consequently
$$
 \sum_z c_d(x-z)c_e(y-z)=Q\,\mathbf 1_{d=e}\,c_d(x-y).              \tag{1}
$$
All sums with $d>1$ have mean zero.

## 2. The exact integer condition

For each row $i$ choose arbitrary integer weights $w_{id}$ on the nontrivial divisors of $Q$. With an integer $B$ define the following $Q$ numbers
$$
 N_z=\frac1Q\left(B+\sum_i\sum_{1<d\mid Q}w_{id}\,c_d(x_i-z)\right).
$$
They have sum $B$. They are integers for every choice of all the $x_i$ if and only if
$$
 \begin{aligned}
 B+\sum_i\sum_{1<d\mid Q}\mu(d)w_{id}&\equiv0\pmod Q,\\
 \sum_{e\mid d\mid Q}\mu(d/e)w_{id}&\equiv0\pmod {Q/e}
                  &&(e\mid Q,\ e>1,\ \text{each }i).                  \tag{2}
 \end{aligned}
$$
To prove the first line, take every difference $x_i-z$ coprime to $Q$. Changing just one difference so its gcd is $g$ adds
$\sum_{1<e\mid g}e\sum_{e\mid d\mid Q}\mu(d/e)w_{id}$ to the numerator. The sums for all possible $g$ are divisible by $Q$ exactly when their summands are, by Möbius inversion. This proves (2).

Set $r=B\bmod Q$ with $0\le r<Q$. Balancing $Q$ integers of this sum gives $Q\sum_z N_z^2-B^2\ge r(Q-r)$. Using (1), then taking expectations, proves
$$
 \boxed{\quad
 \sum_{1<d\mid Q}\left(\varphi(d)\sum_i w_{id}^2+
        2\sum_{i<j}w_{id}w_{jd}\,\mathbb E C_d(i,j)\right)\ge r(Q-r).
       \quad}                                                      \tag{3}
$$
A valid price on the whole divisor table is obtained directly. Tests on a tree with skipped levels can first use the compression in [SIGNED.md](SIGNED.md). Validity of a nonunit price does not by itself imply that the inequality is tight.

### Rigidity for unit weights

Suppose each weight is $+1$ or $-1$. For odd $Q$ each row has one sign on all its divisors. For even $Q$, start with one sign $b_i$ everywhere and optionally reverse it at **all** divisors $d$ with $Q/d$ odd. These are exactly the possibilities allowed by the second condition in (2). The first condition then requires $B\equiv \sum b_i\bmod Q$.

Here is a proof that does not require factoring $Q$. For a fixed row form the vector
$$
             v_x(z)=Q^{-1}\sum_{1<d\mid Q}w_{id}c_d(x-z).
$$
The vectors have zero mean, sum to zero over $x$, and their pairwise inner products are $\mathbf1_{x=y}-1/Q$. Condition (2) on changes implies $v_x-v_y$ has integer coordinates. For $x\ne y$ it has squared norm two and sum zero, hence is a difference of two coordinate vectors. The $Q-1$ vectors $v_x-v_0$, $x\ne0$, have pairwise inner product one. They must all have a common positive position or all a common negative position. Indeed each two share their positive or their negative position. A third must share the same end as those two. This includes the one-vector case. Centering now gives
$$
           v_x=b_i(\mathbf e_{\pi(x)}-\mathbf1/Q)
$$
for a permutation $\pi$. Translation invariance gives $\pi(x)=x+t_i$. Symmetry gives $2t_i=0$ modulo $Q$, so only a half-turn is possible besides the identity. This multiplies every character of order $d$ by $-1$ exactly when $Q/d$ is odd. It also proves sufficiency by writing $N_z$ as a signed count of translated positions plus a common integer.

At modulus twelve a row may therefore reverse the two signs at 4 and 12 together. Reversing only one of them is forbidden. For example, starting with all signs positive, reversing the sign at 12 alone changes the second test in (2) at $e=4$ by two, which is nonzero modulo three.

## 3. Codimension in the full table

Let $n\ge3$ with both signs occurring in $b$, set $B=\sum b_i$ and $r=B\bmod Q$. Let $k=\tau(Q)-1$. Consider the joint probability polytope with all $k\binom n2$ agreement coordinates at nontrivial divisors and all pairs. Write $\mathcal F$ for tightness of (3) for a unit profile.

**Theorem.** Its affine codimension inside the polytope is
$$
 \boxed{\quad \operatorname{codim}\mathcal F=
 \begin{cases}
     nk & r=0,\\
     k & r=1\ \text{or}\ Q-1,\\
     1 & 2\le r\le Q-2 .
 \end{cases}\quad}                                                \tag{4}
$$
Thus for composite $Q$ the mixed-sign inequality is a facet precisely in the last case. For prime $Q$ every nonzero remainder gives a facet.

It suffices to consider the unshifted counts. On each pair, shifting just one of the words by $Q/2$ negates the contrasts with $Q/d$ odd and fixes the others. This is an invertible linear map of the full contrast polytope to itself. Also reverse all signs together so $B\ge0$.

For the proof let $\mathcal K$ be the $k$-dimensional space spanned by the matrices $c_d(x-y)$ for $d>1$. Every matrix here is symmetric, with zero row sums and constant diagonal. The space contains $Q I-\mathbf1\mathbf1^\mathsf T$. Consider a putative affine equality of the form
$$
                       \sum_{i<j}K_{ij}(x_i,x_j)=\text{constant}.     \tag{5}
$$
The pair matrices are in $\mathcal K$ and use symmetric indexing. The full polytope has the stated dimension. Indeed varying just two positions on the unrestricted product, taking rectangular differences, and using the zero row and column sums gives $K_{ij}=0$. On the tight face (5) needs to hold precisely on the tuples with signed counts $h+\mathbf1_R$ for $B=hQ+r$, $|R|=r$.

**A linear observation.** Suppose $\sum_i f_i(x_i)$ is constant on such tuples. If both signs are present, put any cancelling pair at the same symbol and vary it there, holding the rest fixed. This implies $f_i=b_i f+$ a constant, for a common $f$. If only positive signs remain, swapping any two positions gives the same conclusion by putting those positions at any two distinct symbols in a balanced assignment. For a single position the assertion follows directly. If $r\ne0$, the sum on the $r$ higher cells must also be constant for every $R$. Swapping just one symbol shows that $f$ is constant.

**Opposite signs and $r\ne0$.** Take any opposite pair $i,j$ and put both at $z$. All balanced assignments of the remaining rows extend to tight ones. Subtract the equality with $z$ replaced by $z'$. The preceding observation on the remaining rows implies that every row difference of $K_{iu}+K_{ju}$ is constant in its column, for $u\ne i,j$. By centering and symmetry
$$
                       K_{iu}+K_{ju}=0 .
$$
It follows that $K_{ij}=b_i b_j K$ for a single $K\in\mathcal K$. In detail, at a vertex with neighbors of both signs the signed matrices on all its edges are identical. If one sign occurs just once, use all the other vertices and their pairwise edges. This works also for three vertices.

Such an array gives an equality if and only if $\mathbf1_R^\mathsf T K\mathbf1_R$ is independent of the $r$-subset $R$. This follows by completing the diagonal of the double sum in (5) and using $K\mathbf1=0$. At $r=1$ or $Q-1$ this holds for every $K$. In the interior take two symbols $x,y$ and compare the sets formed by adding one of them to an arbitrary $(r-1)$-subset of the other $Q-2$ symbols. The sums of $K(x,z)-K(y,z)$ over these subsets all vanish. Since $1\le r-1<Q-2$, swapping one member shows every difference is zero. The off-diagonal entries are constant. This gives exactly one parameter.

**Opposite signs and $r=0$.** The same subtraction now allows the common function $f$. For every opposite pair $i,j$, the matrices $b_u(K_{iu}+K_{ju})$ coincide for all $u\ne i,j$. Indeed their row differences agree up to row constants, which are zero by centering. Put $D_{ij}=b_i b_j K_{ij}$. Thus $D_{iu}-D_{ju}$ is independent of the third index $u$.

On any four indices involving both signs the three sums obtained by partitioning them into two pairs are equal. Apply the last relation to two different opposite pairs sharing an index. If the four signs are the same, take an outside row of opposite sign and subtract the two relations through it. This gives the same statement. It follows that $D_{ij}=L_i+L_j$ for matrices $L_i\in\mathcal K$. For example $2L_i=D_{ij}+D_{iu}-D_{ju}$ is independent of $j,u$. The representation is unique for $n\ge3$.

Conversely, for balanced signed counts all equal to $h$, each sum $\sum_j b_j L_i(x_i,x_j)$ is zero. Subtracting its diagonal and summing over $i$ with the factor $b_i$ proves (5). All $n$ matrices may therefore be chosen freely. This completes (4).

This argument applies verbatim to any finite-dimensional space of symmetric zero-row-sum kernels with constant diagonal containing $Q I-\mathbf1\mathbf1^\mathsf T$, when the words are unshifted. Take $k$ to be the dimension of that space. In particular it also handles a system of equal-size partitions which do not all come from one residue tree.

## 4. Why this basis can make every entry essential

In (3) for unit signs, the coefficient of **every** contrast of every pair is nonzero. The full equality term in the agreement basis, in contrast, can telescope to one divisor. For example without shifts the sum over $d>1$ at a given pair is $Q A_Q-1$. Keeping $A_Q$ and forgetting an intermediate $A_d$ leaves this particular obstruction unchanged.

The next note [DIVISOR_REPAIR.md](DIVISOR_REPAIR.md) gives an explicit rational table for the contrast coordinates, a law after an arbitrary one-coordinate deletion, and sharp single-parameter examples. Even the divisors of a squarefree integer with four different prime factors can be required together.

~~~sh
python3 -B proofs/contrast_space.py
python3 -B proofs/contrast_space.py --modulus 12 --signs=+++++++- --shifts 10000000
~~~

The first command checks orthogonality, integer conditions and a collection of tight affine ranks. Rank modulo 1009 supplies lower bounds on ranks over the rationals. Equation (4) supplies the matching upper bounds. See [the transcript](logs/contrast-space.log).
