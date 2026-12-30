# Four labels modulo four with equal sample weights

For joint label tests with rational probabilities there is an arithmetic question after the convex hull test. How many **equally weighted** samples are needed to realize all the observations on the same four labels? Repeated samples are allowed. No independence or individual marginal distribution is imposed.

**Theorem.** Let $A,B$ be the six pairwise probabilities of equality modulo 2 and modulo 4, respectively, of four jointly distributed labels. Suppose that all these probabilities are rational with least common denominator $q$. They can be realized using $4q$ equally weighted samples of four residues. In fact $2q$ suffice if for every triple $i,j,k$ we have
$$
              q(1-A_{ij}-A_{ik}-A_{jk})\equiv0\pmod2 .              \tag{1}
$$
The minimum size belongs to $\{q,2q,4q\}$. The factor four is sharp. The upper bound uses a finite integer calculation. The lower example can be checked by hand.

The pair order is $12,13,14,23,24,34$. An equality at the second level means equality of the entire residue modulo 4. These are the coordinates $A_1,A_2$ of [TRIPLES.md](TRIPLES.md). A proposed input passes the joint probability test exactly when it satisfies the 316 facet inequalities there. For three labels at any depth, [MEMORY.md](MEMORY.md) instead gives multiplier two and an exact test of whether it is needed.

## 1. Why twelve samples can be necessary at denominator three

Use
$$
           3A=(2,2,2,2,3,2),\qquad 3B=(0,1,0,1,2,1).              \tag{2}
$$
The following multiset realizes the data. A string such as 2000 denotes the tuple $(2,0,0,0)$.

| Pattern of the first digits | Samples with multiplicity |
|---|---|
| All together | 2000 three times, 2020 three times |
| Label 3 alone | 2010 twice |
| Label 1 alone | 1002 and 1022 |
| Labels 2 and 4 apart from 1 and 3 | 1012 and 1032 |

Any realization has size $3s$. In parity, labels 2 and 4 coincide throughout. Thus labels 1, 24 and 3 form three objects, with each pair agreeing in $2s$ samples. The all-together count is $3s/2$, and the other three patterns have $s/2$ samples each. Indeed each nonconstant pattern contributes one agreeing pair among the three objects, and the constant pattern contributes three.

In all $2s$ samples where label 1 has the parity of 2 and 4, its residue must differ from both, since $B_{12}=B_{14}=0$. Only two residues of that parity exist. Hence 2 and 4 have equal residues on all these samples, exhausting $3sB_{24}=2s$. On the $s/2$ samples with label 1 alone they must be different, so label 3 equals exactly one of them. In the all-together pattern the two matches $23$ and $34$ occur together. Neither match is possible on the remaining two patterns. Their total counts are equal, so the $s/2$ samples with label 1 alone split equally. This forces $4\mid s$.

## 2. The lattice and the terminal points

For an atom $w\in\{0,1,2,3\}^4$ write $v(w)=(1,A(w),B(w))$ for its two rows of zero-one agreements with a leading one. There are 36 distinct vectors. Let $C$ be their nonnegative real cone. A lattice point here means an integer vector $x=(n,a,b)$ satisfying (1) with $n,a$ in place of $q,qA$. This congruence is necessary for integer sums of atoms since in any triple either zero or two pairs differ in parity.

Use coordinates $\delta_{ij}=n-a_{ij}$. An isomorphism of this lattice with $\mathbb Z^{13}$ is
$$
 \left(n,\delta_{12},\delta_{13},\delta_{14},
  \left(\frac{\delta_{1i}+\delta_{1j}-\delta_{ij}}2\right)_{2\le i<j\le4},b\right).
$$
The inverse solves each of the three displayed differences for $\delta_{ij}$. The fourth triple congruence follows from the first three. Every generator goes to a zero-one row. In particular each halved coordinate is the indicator that both indicated labels differ from label 1 in parity.

Call a nonzero lattice point of $C$ terminal if subtracting **any** of the 36 generators leaves $C$. The calculation in Section 3 gives precisely 105 terminal points, 17 of degree $n=2$ and 88 of degree $n=3$. Their six orbits are under permutations of labels and individual flips of the second digit. Flipping the second digit replaces $b_{ij}$ by $a_{ij}-b_{ij}$ just on the affected pairs. Each row below gives a decomposition of **twice** its representative, so the same is true throughout its orbit.

| Orbit size | $n$ | $a$ | $b$ | Sample tuples realizing twice the counts |
|---:|---:|---|---|---|
| 4 | 2 | 000222 | 000111 | 0133 0131 0113 0111 |
| 12 | 2 | 222222 | 011111 | 0222 0220 0202 0200 |
| 1 | 2 | 222222 | 111111 | 0222 0200 0020 0002 |
| 16 | 3 | 112122 | 001111 | 0113 0111 0122 0120 0212 0210 |
| 48 | 3 | 112322 | 001111 | 0133 0131 0132 0130 0222 0220 |
| 24 | 3 | 122223 | 011111 | 0133 0111 0120 0102 0220 0202 |

For each generator in a fixed order subtract the largest nonnegative integer multiple that stays within $C$. In the original coordinates a homogeneous facet $\varphi\ge0$ gives the limit $\lfloor\varphi(x)/\varphi(v)\rfloor$ whenever $\varphi(v)>0$. Once blocked, a generator remains blocked under all further subtractions. The process therefore uses at most 36 divisions into blocks of identical atoms, with a fixed number of inequalities per block. The remainder is zero or terminal. Double all removed counts and use the table for the remainder. This realizes twice any lattice point in $C$.

Apply this argument directly to $q(1,A,B)$ if (1) holds and to $2q(1,A,B)$ otherwise. Every possible sample size is a multiple of $q$. When (1) fails, every odd multiple of $q$ fails one of the same congruences. This proves the list of possible minimum sizes. The reconstruction itself does not test if a smaller admissible size works.

## 3. Why the reduction is exhaustive

[The verifier](proofs/four_samples.py) recomputes the 316 facets by [integer polar enumeration](proofs/quadruples.py), using $u=2a-n$ and $v=2b-a$ to convert conventions. It then performs the following finite reduction.

1. In the degree-one slice choose a vertex of the current face and join it to all facets of that face not containing it. These cones from the vertex cover the face, since a segment from the selected vertex can be continued until a previously slack inequality is tight. The facets of a face are the maximal proper nonempty intersections with the original facets. Recurse down to simplices, choosing the vertex incident to the most current facets and using the least index in lexicographic generator order to break ties. Only coverage is needed. There is no assumption about overlaps between the simplices.
2. In each simplex form the $13\times13$ matrix $M$ of the transformed generator rows. Every terminal point in its cone has the form $rM$ with $0\le r_i<1$, since otherwise a generator could be removed. The code finds $d>0$ and an integer matrix $H$ and checks $MH=dI$ entry by entry. The possible residues of $d r$ modulo $d$ for $rM$ integral are exactly the subgroup generated by the rows of $H$ in $(\mathbb Z/d)^{13}$. Indeed $dr=(rM)H$, and conversely $HM=dI$. Enumerate this subgroup by adjoining one row at a time and closing under all its translates. Divide the least nonnegative residues by $d$ before multiplying by $M$.
3. Convert the resulting points back into counts. A nonzero point is terminal precisely when for each generator there is a facet with strictly smaller value there than at the generator. Check both the number of terminals and equality of their set with the six orbits in Section 2. The code also reconstructs samples for every residue found and tests their counts on the actual tuples.

The finite reduction has 16,783 simplices. The counts by inverse scale $d=1,2,3,4,5,6,8$ are $12870,3516,12,355,6,6,18$ respectively. After discarding zero and removing repetitions there are 473 lattice points to test. No floating-point solver is used.

## 4. Reuse

Run the two commands from this directory. The first checks the finite reduction and sharpness example. The second reconstructs a sample table for (2).

~~~sh
python3 -B proofs/four_samples.py
python3 -B proofs/four_samples.py --mod2 2/3 2/3 2/3 2/3 1 2/3 --mod4 0 1/3 0 1/3 2/3 1/3
~~~

For checking new necessary inequalities on random residues this gives bounded equal-weight witnesses with explicit labels. It does not justify rounding a fractional agreement model to one deterministic residue per actual covering modulus. The distinction matters when the original list of legal moduli is fixed. This theorem contributes no extra numerical deduction to Theorem A.


## 5. How the required sample size can grow with the number of labels

There is no uniform multiplier independent of the number of labels even if each row on its own already has a short realization. The following construction makes the price of conditioning explicit.

Take $n$ ordinary labels and one distinguished label 0. Fix a rational $0<\tau<1$ and a proposed unit-diagonal sign correlation matrix $C$ on the $n$ labels. Specify
$$
 A_{0i}=B_{0i}=1-\tau,\qquad
 A_{ij}=1,\qquad B_{ij}=1-\frac{\tau}2(1-C_{ij}) .
$$
Then a joint law exists exactly when $C$ is realizable by signs. More precisely $N$ equally weighted samples exist exactly when $N\tau$ is integral and $C$ can be realized on $N\tau$ equally weighted samples. Indeed the ordinary labels have a common parity and on the event that this is the parity of 0 they all equal 0's residue. On the opposite event their second digits are free signs with the prescribed conditional correlation $C$. Conversely use any such signs on this event and put all labels together on the rest.

Take $n=2^d$, $d\ge2$, $\tau=1/n$ and $C=I_n$. The common denominator is $2n$. The conditional signs must be $n$ nonzero mutually orthogonal vectors in $\mathbb R^{N/n}$, so $N\ge n^2$. Equality is attained by the $n$ binary characters $(-1)^{a\cdot x}$ of $\mathbb F_2^d$ on its $n$ points. Distinct characters have zero inner product by pairing each $x$ with $x+e_j$ in a coordinate where the two indices differ.

Each of the following four single-row tests nevertheless has a realization on just $4n$ equal atoms.

* The parity data use four samples with the distinguished parity opposite all the others. This realizes both the parity agreements and the first sign matrix.
* For the agreements modulo four alone, give each ordinary label a binary string of length $4n$ with a single 1, at distinct positions. Give label 0 a string with three 1s at positions unused by those labels. Pair distances are two within the ordinary group and four across to 0.
* All off-diagonal entries of the second sign matrix equal $1-1/n$. Flip each of the $n+1$ signs at its own sample and keep the other signs positive.

The coefficient required to convert a common denominator to a joint sample count is thus at least $n/2$ in this family. The count $n$ refers to the ordinary labels only. The obstruction comes from the number of samples inside a particular parity event. The [anchor inequalities](ANCHOR.md) give a different obstruction to existence even with unconstrained sample weights.
