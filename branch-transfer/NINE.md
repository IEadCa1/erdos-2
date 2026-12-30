# Eight words modulo nine

The two-digit test from [ROOTS.md](ROOTS.md) already has small examples at an odd modulus. Within one symmetry class the smallest denominator is eight, with four possible tables. A separate table of denominator eleven allows all the completions on a single equality face.

## 1. A table that can be rejected by hand

Take a reference 0, two distinguished leaves $z,w$ and five ordinary leaves. Use $A,B$ for the probabilities of agreement at 3 and 9. The entries involving ordinary leaves $i,j$ are invariant under their permutations.

| Scaled data | $0z$ | $0w$ | $0i$ | $zw$ | $zi$ | $wi$ | $ij$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $8A$ | 3 | 3 | 3 | 5 | 4 | 5 | 5 |
| $8B$ | 3 | 3 | 3 | 2 | 2 | 2 | 2 |

Translate the reference to zero. Since the root entries agree between rows, a leaf in the root branch must be exactly zero. Define on leaf pairs and individual leaves
$$
 P_{ij}=3 B_{ij}-A_{0i}-A_{0j}-2A_{ij}+1,\qquad
 L_i=2(1-A_{0i})+\sum_{j\ne i} P_{ij}.
$$
The sum runs over the other leaves. On actual assignments subject to the root condition, a pair meeting residue zero contributes nothing. Between two distinct nonzero branches the contribution is one. Within the same nonzero branch it is three times equality of the full residues less one.

Give weights 1 to $z$, 5 to $w$ and 3 to the other leaves. In each nonzero branch let $s_1,s_2,s_3$ be the three counts with sum $K$. Before including pairs between branches each of these leaves contributes $3s_j-K$ to its own $L_i$. With every weight three the weighted sum in this branch is
$$
              3\sum_{j<r}(s_j-s_r)^2 .
$$
The two special weights can reduce it by at most six times the range of the counts. This applies also when just one special leaf is in the branch, by placing the missing contribution at the mean. Each integer difference has absolute value at most its square. The sum of the three absolute differences is twice the range. Thus
$$
                 F=(L_z+5L_w+3\sum_{\rm ordinary} L_i)/2\ge0 .
$$
In the table the four leaf-pair values $8P_{zw},8P_{zi},8P_{wi},8P_{ij}$ are $-2,0,-2,-2$. Hence $8L_z=8$, $8L_w=-2$ and $8L_i=0$ for each ordinary leaf. This gives **$F=-1/8$**.

## 2. The precise minimum-denominator problem

Use all eight labels. For unrestricted data add $3(m_i+m_j)$ to the definition of $P_{ij}$, where $m_i=A_{0i}-B_{0i}$. This is exactly the two-row formula in the branch note. The full form $F$ equals three times the coarse normalized form of the root note with $m=b=3$. It has constant 84 and the following individual coefficients, applied to every pair of the indicated type.

| Coefficient | $0z$ | $0w$ | $0i$ | $zw$ | $zi$ | $wi$ | $ij$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $A$ | 25 | 41 | 33 | $-6$ | $-4$ | $-8$ | $-6$ |
| $B$ | $-39$ | $-69$ | $-54$ | 9 | 6 | 12 | 9 |

Its validity follows also by enumerating $9^2\binom{13}{5}=104247$ translated assignments with the ordinary residues sorted, as checked in [nine.py](proofs/nine.py).

Require the symmetry of Section 1, $F<0$ and a joint law on the remaining observations after deleting **any one** signed entry. The ternary contrasts are $g_1=3A-1$, $g_2=3B-A$. Every such table also admits each single agreement deletion. Indeed the coefficients $u,v$ in the displayed rows have $(3u+v)v<0$ on each pair. A change preserving $g_2$ has direction $(3,1)$ in $A,B$ while a change preserving $g_1$ has direction $(0,1)$. A repair must increase $F$. The two repairs thus move $B$ in opposite directions. A convex combination restores $B$ exactly, leaving only $A$ changed.

**Finite theorem.** The smallest common denominator of the agreement probabilities is eight. The only tables at this denominator are the one above and the following three. Each vector uses the same pair order as above.

| Table | $8A$ | $8B$ | $8F$ |
|---|---|---|---:|
| 2 | $4,3,3,5,5,5,5$ | $4,3,3,2,3,2,2$ | $-5$ |
| 3 | $4,3,3,6,5,5,5$ | $4,3,3,3,3,2,2$ | $-2$ |
| 4 | $2,4,4,5,5,4,5$ | $2,4,4,3,2,2,3$ | $-1$ |

The denominator restriction is on the input. The realizing laws after single omissions can have larger denominators and can distinguish the affected leaves.

## 3. Finite proof

For the exclusion step use [437 affine inequalities](examples/nine-prices.txt) in the original 56 entries, with constant first, then $A$ and $B$ in lexicographic pair order. Number the reference 0, $z=1,w=2$, and use 3 through 7 for the ordinary leaves. Each inequality has a pair with coefficients $u,v$ satisfying $u=0$, $v=0$ or $3u+v=0$. It therefore ignores at least one of the observations whose omission is required to work.

The [integer enumerator](proofs/nine_count.cpp) checks each inequality on all possible equality patterns. Name the branches modulo three in order of first occurrence. Inside each branch name the three suffix positions independently in order of first occurrence. Every actual tuple gives one such pattern, and every such pattern gives an actual tuple. There are 91,738 patterns. These calculations use the full, unsymmetrized prices.

Next collect the coefficients by the seven pair types. For each denominator $T=1,\ldots,8$ bound the integer counts by $0,\ldots,T$. For the three root pairs use the coordinates $TA,T(A-B)$, which are also in this interval. Other pairs use $TA,TB$. Add the integer inequality $-TF\ge1$. On a Cartesian product of intervals evaluate every row at its maximizing endpoint in each coordinate. If the maximum is negative, discard the box. Otherwise the permissible movement of a nonzero coordinate from this endpoint is at most the maximum divided by the absolute coefficient, rounded down. Tighten and repeat until no change. Split any nonsingleton interval into all its individual values. Every possible solution is retained at each step. All coefficients read from the file have absolute value at most 100,000. Even after projection the sums and products here are well within the range of signed 64-bit integers.

The search visits 620,552 boxes and leaves exactly the four tables above. For each table the [supplied witnesses](examples/nine-short.json) use 21 laws, one for each of the seven marked pairs and each of three directions. The initial digit in a key is 0 for omission of the first agreement, 1 for omission of the first contrast and 2 for omission of the second agreement or contrast. The other two digits name the representative pair. Each atom consists of a positive integer multiplicity and an eight-digit residue tuple. Permute the unmarked ordinary leaves uniformly, relabeling the marked ones to reach the requested pair.

[nine_opt.py](proofs/nine_opt.py) expands these laws and checks all 448 comparisons by counting actual tuples. It also checks that the four tables are exactly the survivors of the search. It does not assume that any completion has $F=0$.

## 4. One face for every completion

For a different example take
$$
       11A=(3,4,4,8,6,6,7),\qquad 11B=(3,4,4,3,2,2,3).
$$
The four leaf-pair contributions in units of $1/11$ are $-3,-2,-3,-2$. The corresponding individual values are $11L_z=3$, $11L_w=-4$, $11L_i=1$. Again the weighted sum is negative, with $F=-1/11$.

Here every repair can be taken on the same equality face. [Fourteen laws](examples/nine-orbits.json) supply the two signed repairs in each pair type. For the first agreement take weight $(3u+v)/(3u)$ on the first signed repair and the remaining weight on the second. Since both reach equality, this is exactly the mixture restoring $B$. The [short verifier](proofs/nine.py) checks each of the 112 omissions directly. No minimality assertion about the denominator under this extra requirement is needed.

## 5. Reproduction

~~~sh
python3 -B proofs/nine.py
python3 -B proofs/nine_opt.py
python3 -B proofs/nine_opt.py --table 1 --omit signed 1 3 5
python3 -B proofs/nine.py --omit agreement 1 0 2
~~~

Both programs print an exact sample count and the actual tuples with multiplicities when given a specific omission. The first and last commands require only the Python standard library. The second command also uses a C++17 compiler.
