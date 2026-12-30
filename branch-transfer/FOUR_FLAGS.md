# A mod-four loss test with any number of single digits

**Result.** In the model of [IDEAL_LOSSES.md](IDEAL_LOSSES.md) keep the two low bits and any number of independently optional single digits. One table entry is observed for every pair of a binary cutoff and a subset of the optional digits. The following theorem gives an explicit necessary and sufficient condition for the entire table. It uses three subset transforms, takes $O((k+1)2^k)$ arithmetic operations on $3\cdot 2^k$ numbers and returns a realizing family or a violated inequality. This also gives a closed test for the complete divisor grid of $4p_1\cdots p_k$ for distinct odd primes.

The optional coordinates have any branching numbers $p_i\ge2$. The second binary branching may even be replaced by any $q\ge2$, provided the **first** branching is two. The mod-four statement has $q=2$. No assumption of a special arithmetic continuation is needed for necessity. Sufficiency allows general costs and the auxiliary coordinate of the ideal theorem. A table that passes need not arise from a distinct covering.

## 1. A self-contained example at 60

For the optional digits at 3 and 5, let $L_{j,S}$ be the loss of complete nesting compared with the actual labels at binary cutoff $j$. If a digit is absent from $S$, remove all columns using it. Keep a column on the binary side precisely when its binary depth is at most $j$. All entries use one original list and one cost function.

A necessary inequality is
$$
 \boxed{
   8 L_{2,\varnothing}+12 L_{1,\{3\}}+5 L_{0,\{5\}}
        \le 24 L_{2,\{3\}}+10 L_{2,\{5\}} .}                       \tag{1}
$$
The following array passes the tests on every inclusion chain of subsets, and on every proper rectangular subgrid. For (1) the two sides are 420 and 360. Hence the full table fails.

| Kept optional digits | No bit | Parity | Modulo four |
|:---|---:|---:|---:|
| None | 0 | 0 | 15 |
| 3 | 0 | 20 | 10 |
| 5 | 12 | 12 | 12 |
| 3 and 5 | 8 | 24 | 16 |

This example concerns the losses on deleting columns. It does not require the two columns in a pair to be coprime or their labels to be independently distributed. The obstruction is a common value needed on two different subsets. In fact (1) does not even use the row with both optional digits present.

## 2. Normalize the single digits

Write $S$ for a subset of $[k]$, and set
$$
   \pi_S=\prod_{i\in S}(1-1/p_i),\qquad
   (A_S,B_S,C_S)=(L_{0,S},L_{1,S},L_{2,S})/\pi_S .
$$
On each optional digit there is only the choice of retaining or deleting a single level. In the ideal theorem, fix an ideal $X$ on the two-level tree. Take exactly one marker on each digit in $S$, none on the others, and divide the value by $\pi_S$. The resulting functions $H_S(X)$ are nonnegative and submodular in $X$. They are nondecreasing in $S$ at **every** ideal $X$. Indeed, before normalization, the loss function with one marker on an additional digit is at least $1-1/p_i$ times the one with no marker. This follows from nonnegative value with all $p_i$ markers and decreasing successive increments.

Conversely, any such increasing family of nonnegative invariant submodular functions suffices. At marker counts $n_i$ on the optional digits use
$$
             \prod_{i:n_i>0}(1-n_i/p_i)\ H_{\{i:n_i>0\}}(X).        \tag{2}
$$
The increments from the first positive count onwards are constant. The first increment is at least these subsequent ones by the order of $H_S$. The factor on $X$ is nonnegative. This proves all the separate submodularity requirements. Apply the ideal theorem. It therefore remains to solve a simultaneous extension problem for the three values of $H_S$ on paths, which are $A_S,B_S,C_S$.

## 3. The test

Require nonnegative $A,B,C$, each nondecreasing in the inclusion order. Require $A\le2B$ pointwise. Compute
$$
   D_S=\min_{U\supseteq S}(2B_U-A_U),\qquad
   F_S=\min_{T\supseteq S}\big(qC_T-(q-1)B_T\big),\qquad
   J_S=\max_{R\subseteq S}2(C_R-F_R).
$$
The remaining test is
$$
 \boxed{\qquad
                     J_S\le D_S+2(C_S-B_S)
                   \quad\text{for every } S .\qquad}              \tag{3}
$$

Each minimum over supersets can be computed by a pass through the digits. At a fixed digit replace the value for every set missing that digit by its minimum with the value on the set enlarged by it. After any number of passes the minimum is over the supersets that added only processed digits. Use the reverse inclusion for the maximum. A witness attaining any of the three extrema may be carried with the value.

In expanded form (3) asks, for $R\subseteq S\subseteq U$ and $R\subseteq T$, that
$$
  2C_R-2q C_T+2(q-1)B_T
                \le 2B_U-A_U+2(C_S-B_S).                           \tag{4}
$$
Thus only a witness on at most four rows is needed. Since $C$ is increasing, one can take $R=S\cap T$. Taking $R=S=T$ gives $2q(B_S-C_S)\le D_S$. In particular $qC_S-(q-1)B_S\ge A_S/2$ and $F_S\ge0$. For $q=2$, (1) follows from $R=\varnothing$, $T=\{3\}$ and $S=U=\{5\}$.

## 4. Proof of necessity

Fix an actual family $H_S$. A present branch of the first level may have $0,\dots,q$ children. Write $a_S(i)$ for the value with one branch present and $i$ children there. Write $b_S(i)$ for the value with both branches present and $i$ children at each. We have
$$
     a_S(0)=B_S,\quad a_S(1)=C_S,\quad
     b_S(0)\le2B_S-A_S,\quad a_S(q)\le q C_S-(q-1)B_S .
$$
Use the two first branches for the first bound, and diminishing child increments for the second. Taking any larger set of optional digits preserves both upper estimates for these hidden values. Hence
$$
                        b_S(0)\le D_S,\qquad a_S(q)\le F_S .
$$

For $0\le i<j\le q$,
$$
                     b_S(j)-b_S(i)\le2(a_S(j)-a_S(i)).             \tag{5}
$$
To see this, augment each of the two branches from $i$ to $j$ children in succession. Each increase is at most the increase on that branch in isolation. Apply (5) first from zero to one at $S$, then from one to $q$ at $R\subseteq S$. The nonnegative value at both complete branches gives
$$
  2(C_R-F_R)\le b_R(1)\le b_S(1)\le D_S+2(C_S-B_S).
$$
This proves (3). In the example, divide by 15 after normalizing the rows. At the empty set the last path value $C_\varnothing$ is 1, and $F_\varnothing=0$ from the 3-row. Thus $b_\varnothing(1)\ge2$. At the 5-row we have $D_{\{5\}}=1$ and $B_{\{5\}}=C_{\{5\}}=1$, so $b_{\{5\}}(1)\le1$. This is the conflicting pair of requirements.

## 5. Proof of sufficiency

Prescribe the same three path values. Take
$$
 \begin{array}{c|ccc}
               &0&1&q\\ \hline
      a_S      &B_S&C_S&F_S\\
      b_S      &D_S&E_S&0
 \end{array}
 \qquad E_S=\max\big((1-1/q)D_S,\ J_S\big).
$$
Between 1 and $q$ interpolate each row linearly. All entries are nonnegative and nondecreasing in $S$. The increments in $i$ decrease in each row because of the upper bound for $F_S$ and the lower bound $E_S\ge(1-1/q)D_S$. Moreover (5) holds on the two intervals. For the first interval use (3) and $2q(B_S-C_S)\le D_S$. For the second use $E_S\ge2(C_S-F_S)$. Thus $a_S(i)-b_S(i)/2$ is nondecreasing in $i$.

Set $H_S(\varnothing)=A_S$. One branch with $i$ children has value $a_S(i)$. On the two branches with different or equal child counts $i,j$ set
$$
                       H_S(i,j)=\frac{b_S(i)+b_S(j)}{2}.             \tag{6}
$$
This last averaging step uses the fact that there are exactly two first branches. The function is nonnegative, invariant and nondecreasing in $S$. Check the submodularity inequalities on two available nodes.

* With both roots available use $D_S\le2B_S-A_S$.
* With two available children in a single branch use the decreasing increments there.
* With a child in each of two present branches, (6) makes the increments independent.
* With a child in a present branch and the other root still absent, adding that root lowers the child's increment by the increase of $a_S(i)-b_S(i)/2$.

These are all cases. Apply (2) and the ideal theorem to obtain the required table. The proof of the simultaneous extension in Sections 3–5 also holds on an arbitrary finite index poset, with the appropriate order in each extremum.

At two selector digits in the example, each maximal chain has three rows. Both pass (3). An extension on a chain can be pulled back to the full set of subsets by assigning each subset the value of the last chain element below it, using a zero function if none exists. Subgrids with a selector fixed lie on a chain. If instead only two of the three main levels remain, the necessary normalized test between the selected levels is the usual one-step test, with miss factor $1/2$ from zero and $1-1/q$ from depth one. It is sufficient by (2) on single digits, using the first level after the lower cutoff and a common required prefix when needed. The example passes all these tests.

## 6. All facets and their number

In normalized units put $P_S=2B_S-A_S$ and $Q_S=qC_S-(q-1)B_S$. Write $U\parallel T$ if neither contains the other. For $k$ optional digits the following list is irredundant. Each member is a facet in dimension $3\cdot2^k$.

1. $A_\varnothing\ge0$.
2. The three order inequalities at each one-element addition.
3. $P_U\ge0$ for every $U$.
4. $2q(B_S-C_S)\le P_U$ for each $S\subseteq U$.
5. Use (4) with $U\parallel T$, $S\subseteq U$ and $R=S\cap T$. Keep exactly those $S$ for which $S=U\cap T$ or $S\not\subseteq T$.

Consequently the number of facets is
$$
       \boxed{\displaystyle
           6^k-2\cdot5^k+2\cdot4^k-3^k+(3k+4)2^{k-1}+1 .}          \tag{7}
$$
For $k=0,1,2,3,4,5,6$ this gives $3,9,30,120,606,3636,23574$. The cost of testing membership in Section 3 is much smaller than the full list. The number is independent of the optional branching numbers and of $q\ge2$.

### Reduction to the list

The first four groups imply nonnegativity and $2Q_T\ge A_T$. For an inequality (4) take $R=S\cap T$. If $T\subseteq U$, bound the left after moving $2(C_S-B_S)$ by
$$
      2(q-1)(B_T-C_T)+2(B_S-C_S)\le P_U.
$$
Use group 4 twice. If $U\subseteq T$, one needs just $2B_S\le P_U+2Q_T$, which follows from $B_S\le B_U$ and $2Q_T\ge A_T\ge A_U$. In the remaining case $U\parallel T$, if $S\subseteq T$ replace $S$ by $U\cap T$ to obtain a stronger inequality. This proves sufficiency of the list.

### Strictness at up to three optional digits

Call a vector exposing for a row if its scalar product with that row is zero and its product with every other row is strictly positive, taking the rows in the nonnegative direction. At $0\le k\le3$ an exact finite certificate of such vectors is provided by [flags_witness.json](proofs/flags_witness.json). Each exposing vector is of the form $v_0+(q-2)v_1$ with integer components. An absent $v_1$ is zero. On multiplying by a row, the resulting polynomial in $q-2$ has degree at most two. The coefficients at the selected row all vanish. Every other constant coefficient is positive and both remaining coefficients are nonnegative. These checks prove strictness simultaneously for all $q\ge2$.

The file is a list for $k=0,\dots,3$, each in the order of the function named fork_rows. Each record gives a row name and then one or two integer vectors in increasing degree, ordered by subset mask with $(A,B,C)$ contiguous. [four_flags.py](proofs/four_flags.py) reconstructs all coefficients and performs all 15,390 polynomial checks on the 162 vectors. Numerical optimization was used to propose the file and plays no part in verifying it.

### Why three digits suffice for every dimension

Project all subsets onto a chosen set of coordinates, then use the same small table at every original subset with the given projection. This pullback is feasible by the order and the full family (4), which allow equality between indices. We will force one selected row to vanish.

* For group 2 keep the coordinate that was added.
* For group 5 keep one coordinate of $T\setminus U$. If $S\not\subseteq T$ keep one of $S\setminus T$ as well. Otherwise keep one of $U\setminus T$.
* For the other groups no coordinate need be fixed.

These requirements ensure that the selected row projects to a member of the small irredundant list. In particular incomparability and the stated restriction on $S$ survive in group 5. For $k>3$ take each choice of **one additional coordinate**, allowing a coordinate already required. At most three coordinates are used at a time. Pull back the small vector exposing the image of the selected row. Sum the pulled-back vectors. The selected row vanishes. If another row also vanished, it would vanish on each summand by nonnegativity.

In a small system a valid row that vanishes on such a vector must be zero or a positive multiple of the selected row. Indeed there is an open neighborhood of that point in the selected hyperplane on which all other inequalities are strict. A positive direction for the selected row shows that the multiple is nonnegative. We show that this condition on every projection identifies the original row uniquely.

First, an order row has zero sum of coefficients in each of the three blocks. It is nonzero on a projection containing its added coordinate. This distinguishes it from every non-order row. Two order rows must have the same block and added coordinate, since projections can contain both added coordinates. Keeping any differing extra coordinate then distinguishes their starting subsets.

The remaining rows have respective coefficient sums on the three blocks
$$
                 (1,0,0),\qquad(-1,2,0),\qquad(-1,2-2q,2q).
$$
The last type includes groups 4 and 5 together. Projection preserves the sums, so the multiple must be one. Group 3 is distinguished internally by the position of its single negative $A$ coefficient. For the last type write group 4 in the notation of (4) by taking $T=S$. The $A$ entry recovers $U$. For any coordinate $i$, the sum of $C$ coefficients at masks containing $i$, divided by two, equals
$$
                       q\,\mathbf1_{i\in T}+\mathbf1_{i\in S\setminus T}.
$$
This determines $T$ because $q\ge2$. With $U,T$ known, the $B$ coefficients recover $S$. Each such comparison is preserved in a projection that retains $i$, and every $i$ occurs in one of the chosen projections. Finally $T=S$ in group 4 is incompatible with $U\parallel T$. This proves uniqueness.

Thus the sum exposes the selected row. Summing exposing vectors for all rows gives a strictly interior point, and the open neighborhood argument gives dimension one less for each selected face. This proves the facet assertion. No conjecture on the extreme rays of an arbitrary product grid enters the argument.

### Counting

The first four groups contribute $1+3k2^{k-1}+2^k+3^k$. The number of ordered incomparable pairs $(U,T)$ is $4^k-2\cdot3^k+2^k$. At each such pair the number of choices of $S$ is
$$
                          1+2^{|U|}-2^{|U\cap T|}.
$$
The sum of the last two terms over all pairs is $6^k-5^k$. It vanishes when $U\subseteq T$ and sums to $5^k-4^k$ over $T\subseteq U$. Adding the resulting totals gives (7).

## 7. Reproduction

~~~sh
python3 -B proofs/four_flags.py
python3 -B proofs/four_flags.py --bases 3 5 --table 0 0 15 0 20 10 12 12 12 8 24 16
python3 -B proofs/four_flags.py --count 8
~~~

The rational input order is by increasing subset mask, with the first optional digit as the low bit. The default run checks all mod-60 facets against the independent ideal computation, lifts all its 49 rays, and performs the polynomial checks. Further tests compare 16,000 normalized integer tables at $q=2,3$, check every pair of distinct candidate rows through four optional coordinates against the projection argument and lift test cases into complete ideal tables. See [the log](logs/four-flags.log).
