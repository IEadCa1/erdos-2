# Repairing any one missing divisor contrast

Consider $n$ positions modulo $Q$ with signs $b_i\in\{1,-1\}$. Use $a$ positive and $d$ negative signs, $a>d\ge1$, $a+d=n$. For every pair of different positions and every divisor $e>1$ of $Q$ prescribe
$$
            \mathbb E C_e(i,j)=-\lambda b_i b_j\varphi(e),
            \qquad \lambda\ge0.                                      \tag{1}
$$
Here $C_e=c_e(x_i-x_j)$ is the primitive contrast of [SIGNED_DIVISORS.md](SIGNED_DIVISORS.md). The table specifies $\binom n2(\tau(Q)-1)$ scalars. A **repair** allows one chosen scalar to be respecified while realizing every other one by a single joint probability distribution on $n$ actual residues. Different deletions may use different distributions.

At $Q=4$ these are the two observations of [PAIR_REPAIR.md](PAIR_REPAIR.md) up to a fixed change of scale. At $Q=6$ the observations are $2A_2-1,3A_3-1,6A_6-3A_3-2A_2+1$. Deleting the first while keeping the third allows both $A_2$ and $A_6$ to move. We make no claim that deleting just $A_2$ with $A_6$ held fixed would give the same result.

## 1. A dimension-free formula for the test and a polynomial margin

Write $B=a-d=hQ+r$, $0\le r<Q$, and $N=\binom n2$. Let
$$
       \lambda_*=\min\left\{\frac1{Q-1},
          \frac{1-r(Q-r)/(n(Q-1))}{n-1}\right\}.
$$
The whole table is realizable exactly for $0\le\lambda\le\lambda_*$. Necessity already follows from asking for equality modulo $Q$ at every pair. For sufficiency take the law in [RAY.md](RAY.md) and uniformly permute all $Q$ symbols. The mean of $c_e$ on distinct symbols is $-\varphi(e)/(Q-1)$ and on equal symbols it is $\varphi(e)$. This gives (1) at all divisors together. A mixture with independent uniform residues handles smaller values.

**Theorem.** Suppose $Q\ge4$, $2a>Q$ and $2\le r\le Q-2$. At
$$
        \lambda=\lambda_*+\epsilon,\qquad
                   0<\epsilon\le\frac{1}{1024\,Q^2 n^9},                \tag{2}
$$
every single deletion admits a repair. No joint law realizes the whole table. The estimate in (2) is deliberately conservative. All the constructions work for rational $\epsilon$ using rational weights.

For a **composite** $Q$ these two conditions on $a$ and $r$ are also necessary for the existence of any such $\lambda$ in the mixed family. Indeed if $2a\le Q$, the full threshold is the nonnegativity bound for a same-sign pair. Many pairs need not be changed when only one entry is lost. If $r=0$ the bound $1/(n-1)$ already follows from any entire contrast matrix, since its normalization by $\varphi(e)$ is positive semidefinite with diagonal one. If $r=1$ or $Q-1$ and the pair bound does not apply, $\lambda_*=1/n$. Restricting to any proper nontrivial divisor $m$ gives the same signed remainder $1$ or $-1$ modulo $m$, hence the same upper bound or a smaller one. Deleting an entry at $Q$ leaves this test intact.

For instance $Q=12$ and seven plus signs with one minus require all five primitive contrasts on all 28 pairs. The sharp example in Section 6 permits $\lambda=9/103$, far above the guaranteed increase in (2).

## 2. Put a little probability on useful tight assignments

Let $A_z,D_z$ count the two signs on symbol $z$. Equality in the signed count requires
$$
        A_z=D_z+h+\mathbf1_R(z), \qquad |R|=r .                       \tag{3}
$$
In each assignment below uniformly permute the symbols and uniformly permute the rows within their two sign groups. For such a symmetric mixture the following two moments suffice at the endpoint:
$$
 t=\mathbb E\sum_{z\in R}D_z=\frac{dr(n-Q+r)}{Qn},\qquad
 s=\mathbb E\sum_z D_z^2=d+d(d-1)\alpha,\quad
 \alpha=\frac{1-(Q-1)\lambda_*}{Q}.                                  \tag{4}
$$
Indeed the negative-negative coincidence sum follows from $s$, the positive-negative one from $s+hd+t$, and the positive-positive one from (3). Section 2 of the ray note gives the details.

With total $j$ negative rows on $R$, distribute these as evenly as possible on $R$, and similarly on the complement. Write $L(j)$ for the resulting square sum. On $[0,d]$ use linear interpolation between consecutive integers. The function $L$ is convex, as balancing the next row in a group has increasing marginal cost. Its slopes have magnitude at most $2d$. The region of attainable moments is
$$
                      0\le t\le d,\qquad L(t)\le s\le d^2.             \tag{5}
$$
Rounding the total on $R$ to adjacent integers attains the lower endpoint. Putting all negatives in one cell on $R$ or its complement attains the upper one. These two mixtures have a common mean, so interpolation fills the interval.

Take an arbitrary list of $m\le20$ tight patterns. Include them as an equal mixture of total weight $\eta=1/(16Q n^4)$. The remaining probability can still be filled to (4). To see this, $0<t<d$ since $n>Q-r$, and both distances from the ends are at least $1/(Qn)$. If $d=1$ the second coordinate is identically one. If $d>1$, then $L(t)<s<d^2$. For $d\le Q/2$ the minimum is $d$ and $\alpha>0$. For $d>Q/2$ the estimate (4) in the ray note exceeds the rounding cost strictly for $Q>2$. All strict second-coordinate slacks are at least $1/(Q n(n-1))$, by the denominators of (4) and the integer slopes and intercepts of $L$.

Removing the included patterns and dividing by $1-\eta$ moves the requested mean by at most $2\eta d$, and the second moment by at most $2\eta d^2$. The largest possible loss of slack in the last two inequalities of (5) is at most $6\eta d^2$. These bounds prove the assertion. The program increases $\eta$ when possible by checking the finitely many affine pieces of (5). The final law will adjust only the planted mass.

## 3. Move the change in equality to the pair with a missing entry

Let that unordered pair be $p$. Set $u=(Q-1)\epsilon/Q$. We want to change the probabilities of equality modulo $Q$ from the endpoint law by $-b_i b_j u$ on all pairs other than $p$, and by $(N-1)b_i b_j u$ on $p$. Their sum weighted by $b_i b_j$ stays constant. After symmetrizing symbols this already repairs all pairs except possibly $p$.

Make a graph on unordered pairs. Join $ik$ to $jk$ when $b_i=-b_j$. A unit can be moved across any such edge by a signed sum of four assignments. Write $i$ positive and $j$ negative. Put them both at $x\in\{0,1\}$, and put the shared row $k$ at $y\in\{0,1\}$. Keep the other positions fixed. All four corners can be made tight.

* If $b_k=1$, arrange the undistinguished rows with $r-1$ higher cells excluding both 0 and 1.
* If $b_k=-1$, arrange them with $r+1$ higher cells including 0 and 1.

The lower count in both cases is $h$. Throughout this proof, any such remaining counts are possible. Put all the remaining negatives in one cell and add positives until the required differences are attained.

Give the two corners with $x=y$ coefficient $1/2$ and the two others $-1/2$. This changes the equality indicator by one on both $ik,jk$ and by zero on every other pair. With the sign weights it therefore transfers a unit. Use a common uniform permutation of the alphabet to turn the equality trade into the corresponding change in every primitive contrast.

The graph has diameter at most four. A pair with like signs has a neighbor with unlike signs. Any two unlike pairs have a common like-sign neighbor, using their two positive endpoints if those are different and a second positive position otherwise. Send $u$ from every other pair to $p$ along such paths in the signed coordinates. These signed measures have combined absolute weight at most $8(N-1)u$. There are two possible signs for $k$, requiring at most eight planted corner patterns. The labels of the actual rows will be specified by conditioning the within-group permutations as in Section 5.

## 4. Change a single contrast on that pair

Write $p=ij$ and let $e$ be the missing divisor. Relative to (1) at $\lambda_*+\epsilon$, the current table differs at $p$ by $b_i b_j N\epsilon\varphi(f)$ on every divisor $f>1$. We want the whole difference at $e$ alone, equal to $b_i b_j N\epsilon(Q-1)$. Use the symmetric function
$$
 K(x,y)=b_i b_j N\epsilon
       \left((Q-1)\frac{c_e(x-y)}{\varphi(e)}
                         -(Q\,\mathbf1_{x=y}-1)\right).                \tag{6}
$$
It has zero diagonal, zero row sums and absolute value at most $Q N\epsilon$. By orthogonality (1) of the divisor note it suffices to change the ordered pair probabilities on $p$ by $K(x,y)/Q^2$, leaving every other pair unchanged.

Use four distinct symbols $U,U',V,V'$ in uniformly random order. Place $i$ at $U$ or $U'$, and $j$ at $V$ or $V'$. For an endpoint with positive sign, put the other rows at count $h$ on its two possible cells. At a negative endpoint use $h+1$ on those two cells. Take $r-2$ further higher cells outside the four. These choices give (3) at all four corners. Use common labels for the remaining rows. This is a simultaneous uniform permutation of a fixed pattern.

Give the four corners the coefficients of
$$
         \frac{Q-3}{Q}\,K(U,V)
             \,(\mathbf e_U-\mathbf e_{U'})\otimes
                         (\mathbf e_V-\mathbf e_{V'}).                \tag{7}
$$
All effects outside the specified pair cancel exactly. At fixed distinct symbols $x,y$ the four conditional averages of $K(U,V)$, with the alternating signs included, have sum
$$
       K(x,y)\left(1+\frac2{Q-2}+\frac2{(Q-2)(Q-3)}\right)
                       =K(x,y)\frac{Q-1}{Q-3}.
$$
For the last term sum over the ordered pairs avoiding $x,y$ and use centering and symmetry. Multiply by $1/(Q(Q-1))$ and the prefactor of (7) to obtain $K(x,y)/Q^2$. Diagonal values were left unchanged. There are three types of sign pairs, so at most twelve further corner patterns. The sum of the absolute coefficient bounds is at most $4QN\epsilon$.

## 5. The signed changes give an actual probability measure

Plant the at most twenty patterns just specified. Include a type only if enough positions of its signs exist. In each occurrence of a move, fix how the at most three designated rows are sent to its marked positions by the two uniform row permutations. This event has probability at least $n^{-3}$. All other rows are permuted as usual. Conditioning in this way can increase density by at most $n^3$. Selecting a particular planted corner costs a factor at most $20/\eta$ relative to the original probability. The density changes in Sections 3 and 4 are therefore bounded in absolute value by
$$
    \frac{20 n^3}{\eta}\left(8(N-1)+4QN\right)\epsilon
       \ \le\ \frac{60 Q n^5}{\eta}\epsilon\ \le\ 1.                  \tag{8}
$$
The corner changes have total mass zero. Adding them to the original probability law gives a nonnegative probability law. Each repaired tuple is tight in (3), while the requested unmodified table violates (3) of the divisor note. This proves (2). The sampler accepts the original outcome with probability one half its new density, using integer choices only. The acceptance probability is $1/2$ on average.

The same rectangle proof works if $c_e/\varphi(e)$ in (6) is replaced by a normalized centered kernel from an orthogonal decomposition of $QI-\mathbf1\mathbf1^\mathsf T$. Each kernel must be positive semidefinite with constant diagonal, and the associated scaled projections must be mutually orthogonal. The argument uses exactly those properties. For example this applies to all levels of an arbitrary regular tree, with the first two sections carried out on its terminal alphabet.

## 6. An upper bound for all repairs and matching finite laws

If $Q$ is composite, choose an opposite pair and erase its contrast at any **proper** divisor $e>1$. By (3) of the divisor note the correction must be a decrease of at least $N(Q-1)(\lambda-\lambda_*)$ when the integer bound is active. Choose a nonzero difference $z=e$ modulo $Q$. Average the repaired difference distribution over multiplication by the units of $\mathbb Z/Q\mathbb Z$. This preserves all the observed numbers. Its probability at any difference $z$ is
$$
       \frac1Q\left(1+\sum_{1<f\mid Q}
               \frac{\mathbb E C_f(i,j)}{\varphi(f)}c_f(z)\right).
$$
Indeed both sides are constant on the gcd classes. They have the same total and contrasts by (1) of the divisor note. Before the decrease, the expression at the selected nonzero difference is $(1-\lambda)/Q$. Since $c_e(e)=\varphi(e)$, nonnegativity requires
$$
                 \lambda\le \frac{1+N(Q-1)\lambda_*}{1+N(Q-1)}.      \tag{9}
$$

For one negative position and $a=\lfloor Q/2\rfloor+1$ the file [divisor-atoms.json.gz](examples/divisor-atoms.json.gz) attains (9) in the following 17 cases. These are sharp thresholds for **all** single-contrast repairs on the stated one-parameter family. No general sharpness claim beyond the verified cases is needed.

| $Q$ | Positions | Whole table through | Every deletion through | Number of deletions |
|---:|---:|---:|---:|---:|
| 4 | 4 | $2/9$ | $5/19$ | 12 |
| 6 | 5 | $4/25$ | $3/17$ | 30 |
| 12 | 8 | $13/154$ | $9/103$ | 140 |
| 30 | 17 | $67/1972$ | $9/263$ | 952 |
| 60 | 32 | $247/14632$ | $33/1951$ | 5456 |
| 210 | 107 | $5669/1185239$ | $27/5644$ | 85065 |

The [full list](logs/sharp-divisors.log) covers 95,716 deletions. Each list of atoms has a prescribed exceptional pair type and divisor. Set the first positive residue to zero and put the second named residue at the indicated value. The record supplies the negative symbol $z$ and a subset $R$ of $a-1$ distinct symbols. The multiset of all positive symbols is $R$ together with one copy of $z$. Remove the one or two named positive occurrences. Uniformly permute the remaining positive positions and add a common uniform translation. The negative may be the second designated row. Permuting positive row names gives every deletion of that type.

The checker computes probabilities by **counting ordinary congruences**, using on the remaining positive group the numbers of singletons in each residue class and the sums of their binomial coefficients of order two. At divisor $f$ the target is $f\,\mathbb E A_f=1-b_i b_j(f-1)\lambda$ plus $b_i b_j(1-\lambda)$ just for the designated pair when $e\mid f$. It verifies those equations and then inverts the transformation for every contrast. The 7,258 atom weights are all positive rationals. Since the check at (9) is exact, mixing with independent labels gives repairs at every smaller nonnegative parameter.

## 7. Reproduction

All command-line row numbers start at zero and the last positions carry negative signs. The three arguments of the deletion are the two different positions and a nontrivial divisor.

~~~sh
python3 -B proofs/divisor_repair.py
python3 -B proofs/divisor_repair.py --modulus 12 --rows 11 --minus 2 --delete 0 10 6
python3 -B proofs/sharp_divisors.py
python3 -B proofs/sharp_divisors.py --modulus 210 --delete 0 106 35 --samples 2
~~~

The general [construction](proofs/divisor_repair.py) uses a separate rational calculation and exact sampling. Its [tests](logs/divisor-repair.log) include full tuple enumeration at modulus four. The [sharp checker](proofs/sharp_divisors.py) uses just the supplied rational atoms. A random sample is for inspection. All conclusions come from algebra or full finite checks.
