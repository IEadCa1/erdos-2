# One matrix for the three actual residues

The cost of a ternary label in [TRIADIC.md](TRIADIC.md) is paid **before** forgetting that label. That note bounds the cost by a product of three measures on support masks. Here a different calculation retains the three colors of all the measures together. Either calculation may be used with the binary price certificate after protecting the transfers at 5 and 7. Only one is used at a time.

We describe a general reduction from colored measures to a positive-semidefinite inequality. Two finite certificates apply it to the unrestricted upper bound and to [prime windows at 10000](PRIME_WINDOWS.md). All four matrices in either calculation have exact integer tests. The real-number search is outside the proof.

## 1. A common color requirement

Use the notation of Sections 1–3 of the ternary note. There are three types of vertex for each mask $T$ on the old primes from 5 to 43.

| Type | Untrimmed mass by color | Upper capacity $d_i$ |
|---|---|---|
| 0 | $A_{T,c}$ from old odd rows with exactly one factor 3 | $A_T^+$ |
| 1 | $m_{T,c}$, the clipped later increment involving 3 | $\mu_T$ |
| 2 | $D_{T,c}+B_{T,c}$ from deeper odd rows and even rows involving 3 | $D_T^++B_T^+$ |

The clipping defining $m$ is only the one in (6) of that note, before discounting any old weights. If $1-\theta\ge\epsilon_0$, the separate large-loss estimate (7) suffices. In the other case the mass over the three types in **each** color is at least $L$. The entire capacity of types 0 and 2 together is less than $L$. Therefore we can trim only type 1, putting exactly $L$ in each color while leaving every old assignment unchanged.

Write the resulting arrays as $u_{ic}$, and $u_i=\sum_c u_{ic}$. The mass of a type 0 vertex equals its actual assigned mass. We may pay $\rho(d_i-u_i)$ at each such vertex, where $\rho=1/10$, by the same normalization argument as in the ternary note.

### Pair prices before normalization

For two vertices put $P_{ij}=\sum_c u_{ic}u_{jc}$. Price an unordered pair only if one endpoint is type 0, and only if its masks $S,T$ are disjoint. For the other endpoint use the following rates $r_{ij}$.

* Another type 0 vertex has rate one. Each of the two orientations received half in (8) of the ternary note. Vertices of this type have nonempty masks, since modulus 3 is below the cutoff.
* A type 1 vertex of mask $T$ has rate
$$
                  k_{TS}=1+\sum_{\substack{p\in S\\p<\min T}}
                  \frac1{p\prod_{5\le r\le p,\ r\text{ prime}}(1-1/r)} .
$$
Use $\min\varnothing=\infty$. This retains the full coefficient in the transpose calculation giving (3) of the ternary note. In particular, applying $L$ to $\mathbf1_{S\cap T=\varnothing}$ adds exactly the indicated children. The coefficient applies to the **actual** increments and remains a lower bound when these are clipped and trimmed.
* A type 2 vertex of mask $T$ has rate $\gamma_T\le1$. The odd part can use one. For each even target of this mask require $c_j^{\rm cost}-b'_j\ge\gamma_T W_{T+3}$ at the final reserve in (9) of the ternary note. The same rate is then available on the aggregate.

Consequently the total extra payment before correcting the other two odd primes is at least
$$
           \mathcal P=\rho\sum_{i\in A}(d_i-u_i)
                                  +\sum_{\{i,j\}} r_{ij}P_{ij},      \tag{1}
$$
where $A$ in sums on vertices means type 0. This argument is valid at any fixed final tie order. It holds for the order chosen by the binary proof because all coefficient and clipping tests are uniform in the actual assignments.

### The two sets of numerical data

| Comparison | $K$ | $\epsilon_0$ | $L$ | Bound on extension cost $E^*$ | Old deletion in (6) |
|---|---:|---:|---:|---:|---:|
| Unrestricted | 12465 | 0.0012 | 0.21775 | 0.00055 | $1/12464$ |
| Prime windows | 10001 | 0.0012 | 0.21575 | 0.0004 | 0 |

The program checks all the requirements on $K_{T+3},Q_A,L,\rho$ of the ternary note from each table. It verifies that the binary deficit coefficients before reserves, but after the nominal adjustment at five, are at least $0.895$. With $b_T$ the largest submitted reserve over the four depth groups of even mask $T+3$, use
$$
            \gamma_T=\frac1{100}\min\left(88,
             \left\lfloor100\left(\frac{0.895-b_T}{W_{T+3}}-0.003\right)
                  \right\rfloor\right).
$$
All these values are checked to be between 0.70 and 0.88. Reduce the planned increase of the binary reserve whenever needed, so its maximum still leaves the stated $\gamma_T W_{T+3}$. The reserve correction and its alternative quadratic proof are recomputed with this limit. Pooled-away vertices have zero reserve throughout. See [palette.py](proofs/palette.py) and [haar.py](proofs/haar.py).

## 2. Comparing different capacity lists

Use any proposed capacities $c_i$, positive on a selected finite set of vertices and zero elsewhere. They need not match the upper data $d_i$. Trim $u_i$ down to $\min(u_i,c_i)$, for example by multiplying its three components by the same fraction. Denote this retained mass by $v_i$ with components $v_{ic}$. Then
$$
 \begin{aligned}
 U&=\sum_i(d_i-c_i)_+,& B&=\sum_{i\in A}(c_i-d_i)_+,\\
 \sum_i(u_i-v_i)&\le U,&
 \sum_{i\in A}(d_i-u_i)&\ge\sum_{i\in A}(c_i-v_i)-B .               \tag{2}
 \end{aligned}
$$
All pair terms in (1) are nonnegative, so we may use just $v$. Compute the first sum in (2) over every mask and type, including omitted vertices. The second needs just the selected anchors.

Use three unit vectors $e_0,e_1,e_2$ on a regular triangle centered at zero. Their pairwise inner products are $-1/2$ for distinct colors. At a selected vertex of positive capacity write
$$
          a_i=v_i/c_i,\quad t_i=1-a_i,\quad
          z_i=\sum_c(v_{ic}/c_i)e_c .
$$
Then $0\le t_i\le1$ and $\|z_i\|^2\le a_i^2\le1-t_i$. The vector $z_i$ is also the expectation of an actual color vector if the missing mass is filled uniformly. Use this interpretation only to test the local inequalities below.

Before the trimming (2) the sum of the three colored vectors was zero. Therefore
$$
          \left\|\sum_i c_i z_i\right\|\le U,\qquad
             \sum_i c_i t_i\le V:=\sum_i c_i-3L+U .                \tag{3}
$$
In the second formula use $\sum u_i=3L$. The capacities and the bound on $V$ are checked separately in each recurrence.

## 3. A matrix certificate

Choose nonnegative edge weights $h_{ij}\le r_{ij} c_i c_j/3$, zero on other pairs. The identity
$$
   \frac{3\sum_c v_{ic}v_{jc}}{c_i c_j}=a_i a_j+2\langle z_i,z_j\rangle
$$
is nonnegative, so a paid pair is bounded from below by
$$
              h_{ij}(1-t_i-t_j+2\langle z_i,z_j\rangle).
$$
The pair part of the matrix has off-diagonal entries $h_{ij}$ and zero diagonal. Let $H_i=\sum_j h_{ij}$ and $H=\sum_{i<j}h_{ij}$.

Let $Z$ be the matrix with rows $z_i$. We use two forms $1+\langle E,ZZ^\mathsf T\rangle\ge0$.
$$
 \begin{array}{ll}
   \text{Pair} &1+2\langle z_i,z_j\rangle\ge0,\\
   \text{Triple}&1+\langle z_i,z_j\rangle-
                 \langle z_i,z_k\rangle-\langle z_j,z_k\rangle\ge0.
 \end{array}                                                        \tag{4}
$$
For independent draws from the filled laws it suffices to test actual colors. The second line is $3/2$ times $1+\mathbf1_{i=j}-\mathbf1_{i=k}-\mathbf1_{j=k}$ on their values. For triples the indices are distinct. These inequalities do not require the original labels of the cover to be independent.

Take a nonnegative fee $f$ for each use of (4), nonnegative diagonal prices $D_i$, and $\tau=1/8$. With $A_h$ the symmetric off-diagonal matrix above, test
$$
       \mathcal H=A_h+\operatorname{diag}(D_i)+\tau cc^\mathsf T
                                      -\sum f E\succeq0 .           \tag{5}
$$
A pair subtracts $f$ in both positions. A triple subtracts $f/2$ on $ij$ and adds $f/2$ on $ik,jk$ with the transposes. Taking the inner product with $ZZ^\mathsf T$ and using (2)–(4) gives
$$
 \mathcal P\ge H-\sum f-\sum D_i-\tau U^2-\rho B
         -\sum_i (H_i-D_i-\rho c_i\mathbf1_{i\in A}) t_i .
$$
For any nonnegative $\ell$ we can remove the remaining unknowns using (3) and $0\le t_i\le1$. Thus the certified price is
$$
 \boxed{\displaystyle H-\sum f-\sum D_i-\tau U^2-\rho B-\ell V
     -\sum_i(H_i-D_i-\rho c_i\mathbf1_{i\in A}-\ell c_i)_+.}         \tag{6}
$$
Use $\ell=3/2000$. The smaller of (6) and the large-loss price (7) of the ternary note works in both cases of the normalization. Deduct the amount required to protect the payments at 5 and 7 as in Section 5 of that note. This new matrix does not alter a single off-diagonal entry of the three binary matrices.

## 4. Certificate format and accounting

The files [colors.txt.gz](proofs/colors.txt.gz) and [prime-colors.txt.gz](proofs/prime-colors.txt.gz) use the same format. In each, all price integers and capacities have unit $1/S$ with $S=2^{60}$. The header starts with `C90-colors-1` followed by vertex count, edge count and local-inequality count.

1. Each vertex gives type, mask, capacity and diagonal. The mask on primes 5 through 43 has its lowest bit at 5. The list is lexicographically sorted, with no repeated type and mask.
2. An edge gives two zero-based vertex indices $i<j$ and a requested price. The verifier recomputes eligibility, the rate and the product capacity, rounding the upper integer limit down. It uses the smaller of this limit and the request. It rejects duplicate edges.
3. Each local inequality gives $i,j,k,f$. A negative third index must be $-1$ and selects a pair. A nonnegative third index selects a triple with even fee, so all matrix entries remain integral.

Both files have 8,339 vertices. The first contains 914,521 edge requests, 23,328 pair and 14,758 triple inequalities. The second has 901,444 requests, 22,281 pairs and 15,570 triples. The calculated clipping and deficit fees depend on which of the two finite recurrences is used. The pivot algorithms are those of the binary checks, with their positive diagonal congruence or negative border. All charges precede the congruence. The matrix program rebuilds the file, runs the integer test and checks its successful output before accepting the price.

In the unrestricted direct calculation the edge total is at least $0.0010599289119110$. The diagonal fee is at most $0.0003394632540027$ and the two local fees sum to at most $0.0002635883369230$. After the other allowances (6) is at least $0.0004096690663011$. The joint net improvement after protecting 5 and 7 is at least $0.0004037730082899$. The corresponding complementary calculation gives at least $0.0004037773072180$ net. This improvement is applied once. It is not added to the product price from the same measurements.

## 5. From 12465 to 12442

The old initial block, odd avoidance polynomial and three binary matrices are built at 12465. Remove just the old row 12464 and use [ALLOWANCE.md](ALLOWANCE.md). Insert 12463 at prime 103 as in [CONTINUATION.md](CONTINUATION.md). The remaining 21 moduli are inserted one at a time in decreasing order. This permits a single calculation for each affected prime. There is related earlier work on separating smooth and later increments in [N. Tiruviluamala’s December 2026 certificate](https://github.com/theslyprofessor/opt-certs-2026-12/blob/2c23ad9e8aaf3cea253842fe8b0950d6d6e2f8d3/C_90a_ub_v3/verify_c90a_ub.py). Its numerical output is not a premise of this proof.

For each new modulus $m=bp$, $p$ is the largest prime, with exponent one. Unlike the shorter calculation, $b$ can itself involve a later prime. On the earlier primes $q<p$ use the same upper kernels as in Section 4 of the continuation note. Write $u_q=1$ on initial primes and $u_q=c_q$ on the others. Only histories with $b\mid n$ pay at $p$. Their probability is
$$
                      \prod_{q^e\parallel b}u_q/q^e .
$$
In particular $12455=5\cdot47\cdot53$ and $12449=59\cdot211$ require their earlier tilted factors. Simply using $1/b$ would be invalid.

Write $h=\tau(n)$, $D=\#\{d\mid n:d<b\}$, $D_2=\#\{d\mid n:d p^2<m\}$. Since $p^3>m$, the load immediately before insertion is
$$
                       a=h/(p-1)-(D+1)/p-D_2/p^2 .                 \tag{7}
$$
The first-power divisor $b$ accounts for the one. Indeed every modulus in the interval strictly above $m$ whose largest prime is $p$ has already been included, and 12464 has no such prime. The lower loads already containing other additions are used in the comparison. At $p$ the addition affects only the pure count. The marginal is bounded as in Section 6 of the ternary note by a scalar envelope with all exclusions removed after $p$. This envelope contains all the later insertions that have already been made.

The verifier [impulses.py](proofs/impulses.py) forms a lower sublaw at scale $2^{104}$. At $q$ it uses probability $1-u_q/q$ on exponent zero and $u_q(q-1)/q^{e+1}$ on positive exponent $e$, disallowing exponents below $v_q(b)$. Every probability product is rounded down. First enumerate the forced factors and primes less than $b$ with the complete list of divisors less than $b$. This is enough for $D_2$, since $(m-1)/p^2<b$. On all other primes below $p$ only the height multiplier matters. Form its subdistribution independently and combine the two. Retain $h\le84,128,160,320,1024$ on the successive ranges $p\le67$, $67<p<200$, $200\le p<300$, $300\le p<1000$, and $p\ge1000$. Charge the difference between the qualifying probability and the retained mass at $c_p/p$.

The unrestricted comparison through 1,500,000 gains at most $0.0003750092915835$ from these 21 columns on the first grid and at most $0.0003750100637031$ on the second. Use $P=378/10^6$. The original one-column charge at 103 and the longer comparison through two billion still use the common $1/6000$. This works because the bound on the change of horizon uses only the full count $h$ and its possible increments. The new list contains at most one column per old divisor and later modulus at every root, including on a history with an extra 47 or 59. The shape and rate arguments for that extension are unchanged.

In particular $P+1/6000+10^{-6}<E^*$. The final comparison includes $E+P$ in the excess, with $E=W_{\{19,41\}}/12464$. It uses the original tail allowance on the deficit and gives back the difference of the original constant and $1/6000$ at the end. No additional earlier tail improvement is counted.

~~~sh
python3 -B proofs/joint_bound.py
python3 -B proofs/joint_bound.py --alternate
python3 -B proofs/joint_bound.py --dense
python3 -B proofs/joint_bound.py --dense --alternate
~~~
