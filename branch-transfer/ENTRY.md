# Hide an obstruction by changing just one entry

A table may fail to be realizable even when any single missing number makes it feasible. The constructive method below works for any finite vertex model and an exact facet. All completions can use the same list of actual tuples.

## 1. Checked examples

A scalar entry means a particular pair of words and a particular row. In each file the table is inconsistent. Every single omission in the indicated family has its own explicit joint realization of all other entries.

| Modulus | Words | Observed moduli | Single-entry omissions verified |
|---:|---:|---|---|
| [6](examples/entry-6.json) | 8 | 2, 3, 6 | All 56 entries at 2 and 6, and the 7 entries with word 0 at 3 |
| [8](examples/entry-8.json) | 10 | 2, 4, 8 | All 135 agreement entries and all 135 signed entries |
| [12](examples/entry-12.json) | 14 | 2, 3, 4, 6, 12 | All 364 entries at even divisors, with every modulo 3 entry still specified |
| [9, base 3](examples/entry-9-base3.json) | 8 | 3, 9 | All 56 agreements and all 56 ternary contrasts |
| [12, base 3](examples/entry-12-base3.json) | 10 | 2, 3, 4, 6, 12 | All 135 entries at 3, 6 and 12, keeping every entry at 2 and 4 |
| [12, base 4](examples/entry-12-base4.json) | 8 | 2, 3, 4, 6, 12 | All 56 entries at 4 and 12, keeping every entry at 2, 3 and 6 |

At modulus eight the two sets of 135 tests use the same underlying table. In an agreement test prescribe the other agreement entries. In a signed test prescribe the other signed entries, using $g_{ij,t}=2A_{ij,t}-A_{ij,t-1}$. No agreement entry is prescribed separately in a signed test. In particular omitting any one word or one level suffices in both representations.

The same distinction applies at modulus nine with $g_{ij,t}=3A_{ij,t}-A_{ij,t-1}$. The first row in the recurrence uses $A_{ij,0}=1$. The general choice of the first divisor is justified in [ROOTS.md](ROOTS.md). For small denominator examples, including restrictions on the smallest possible one, see [NINE.md](NINE.md) and [SHARP.md](SHARP.md).

This is separate from [the ten-word table with small fractions](FULL_LEVELS.md#9-a-ten-word-test-with-small-probabilities). That smaller example has short certificates for whole words and signed levels. These examples require a single number to be missing and can have much larger denominators.

## 2. Constructive proof

Let the dimension be $d$. Write each vertex in homogeneous coordinates with leading 1 and write $c$ for the coefficient column of the valid inequality, oriented as $x c\ge0$. Take $d$ linearly independent tight vertices as the rows of a $d\times(d+1)$ matrix $H$. Its row space is exactly the kernel of $c$.

For each desired omission choose a row vector $q_j$ whose leading coordinate is zero, which changes just the omitted entry in the specified coordinate system, and which satisfies $q_j c=1$. This is possible exactly when the coefficient of that entry in this system is nonzero. In the agreement system use a single-coordinate vector divided by its coefficient. For an omitted signed entry of one pair at depth $t$, use a vector supported on that pair's agreement entries at $s\ge t$, with values $p^{D-s}$ for radix $p$, then divide by its evaluation. At a later depth the two contributions to the changed signed score cancel.

Choose a reference omission $r$. Solve for rows $u_j$ by
$$
                       u_j H=q_j-q_r.
$$
The solution exists, is unique and has coordinate sum zero. Define
$$
 a_i=-\min_j u_{j,i},\qquad S=\sum_i a_i,\qquad
                         x=(aH-q_r)/S .
$$
Here $a_i\ge0$ since $u_r=0$, and $S>0$ if there are at least two distinct directions. The point $x$ has leading coordinate one and $x c=-1/S<0$. But for every $j$ the point
$$
                     x+q_j/S=(a+u_j)H/S
$$
is a convex combination of actual tuples and changes just the entry in question. This is an explicit version of the interior argument in [FULL_LEVELS.md](FULL_LEVELS.md). For the fixed simplex of tight vertices and fixed directions, this choice minimizes the required total $S$ among all common shifts of the solution rows that make them nonnegative. This last observation is not needed for validity.

## 3. What the verifier computes

The coefficient tables come from [DIVISORS.md](DIVISORS.md). The order lists at suffix sizes 3, 4 and 6 are $(3)$, $(2,4)$ and $(2,3)$ respectively. At modulus six use the flip on the distinguished word. The program checks tightness on the supplied tuples. It deletes the column of the reference agreement entry in $H$, whose coefficient is nonzero, and computes a scaled inverse by integer row operations. The omission of this column loses no equation for the differences because every target lies in the kernel of $c$.

All multiplicities are scaled to common integers. The verifier recalculates each of the 1,000 completed count tables directly, without trusting an inverse as evidence of feasibility. For speed use a radix strictly greater than the total sample count. Each digit in a packed integer encodes one coordinate. Since every tuple entry is zero or one and the multiplicities are nonnegative with the same total, no carry is possible. One equality of integers checks all the entries. The basis sizes, in the order of the table, are 84, 135, 455, 56, 225 and 140.

Each JSON file lists the moduli in increasing order. The arrays under the key `by_pair` give counts in lexicographic pair order, one array per modulus, all divided by the common denominator. The first pair is $(0,1)$. Labels are numbered from zero. The key `basis` lists the tight actual tuples used for all projected solutions.

## 4. How to get actual tuples

Run the commands from the directory containing this note. The first command checks all examples. Modulus twelve takes appreciably longer than the first two cases.

~~~sh
python3 -B verify_all.py entries
python3 -B proofs/entry_witness.py --modulus 8 --omit agreement 4 1 3
python3 -B proofs/entry_witness.py --modulus 8 --omit signed 2 1 3
python3 -B proofs/entry_witness.py --modulus 12 --omit agreement 6 1 3
python3 -B proofs/entry_witness.py --modulus 9 --omit signed 1 0 3
python3 -B proofs/entry_witness.py --modulus 12 --base 4 --omit agreement 4 2 5
~~~

For an agreement omission give the modulus and pair indices. For a signed omission give the level, starting at 1, and pair indices. Each output sample is a multiplicity and a tuple. Divide by the output denominator to get probabilities. To generate a new instance in a fresh file, select the modulus and pass `--generate PATH`. Rank selection uses the finite-field check in [divisor_face.py](proofs/divisor_face.py). The arithmetic verification of a supplied instance uses integer coordinates on the actual tuples.


## 5. Discovering a violation from the table

[separate_lifts.py](proofs/separate_lifts.py) reads either a supplied example or your own JSON object. Use the keys `modulus`, `words`, `divisors` and `by_pair`. Choose the first divisor with `--base` or the input field `base`, default two. Provide at least all divisor rows that are multiples of this first divisor, with the pairs in lexicographic order. Use integers and quoted fractions. A common positive `denominator` may also be supplied and defaults to one. Use `--all-bases` to test every admissible first divisor at once. The root flip requires an odd half-modulus and all rows.

~~~sh
python3 -B proofs/separate_lifts.py examples/entry-12.json --root 0
python3 -B proofs/separate_lifts.py examples/entry-6.json --flip
python3 -B proofs/separate_lifts.py examples/entry-8.json --price
~~~

The first run chooses the order list $(2,3)$ automatically. At the smallest example flip the parity of the root as in Section 7 of [DIVISORS.md](DIVISORS.md). The third command outputs a binary matrix price, in the input format of [ORACLE.md](ORACLE.md). Without a fixed root the algorithm tries every word. A nonnegative minimum tests this family only.
