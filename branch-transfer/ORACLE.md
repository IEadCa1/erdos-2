# Checking linear word inequalities on a sparse graph

The labels are integer residues. An input term $(i,j,d,c)$ adds $c$ exactly when words $i,j$ agree modulo $d$. Coefficients can have either sign. The script [word_oracle.py](proofs/word_oracle.py) computes the exact minimum over all assignments, including a minimizing tuple. It also constructs or separates a probability law when only some pairwise data are given. The optional input of [haar.py](proofs/haar.py) uses the same minimizer to check proposed binary word inequalities.

## 1. Which information can be forgotten?

Let $M$ be the lcm of the relevant moduli. The key for a tuple of residues on a set of words is the list of all numbers $\gcd(w_i-w_j,M)$ in pair order. Two assignments have identical keys precisely when each can be carried to the other by relabeling siblings in each prime's tree. Indeed for $p^e\parallel M$ the key records exactly how long each pair follows the same prefix. At the first digit identify the used blocks and extend this correspondence to a permutation of the alphabet. Repeat at each occupied child. This is an automorphism on the whole tree, acting on all the words at once. The maps for the different primes combine by the Chinese remainder theorem.

This also proves the gluing property. An optimal continuation constructed on one representative of the key works on any actual boundary assignment with that same key. There is no constraint on the absolute choices of residue labels in these tests.

## 2. Minimization

Use variable elimination, as in [R. Dechter, Artificial Intelligence 113 (1999)](https://ics.uci.edu/~dechter/publications/r76A.pdf). Here the lookup tables are indexed by the keys above. Initially each edge supplies one table. A table on a set of words joins all its indices in the current graph.

1. Choose a word $i$ and take all tables involving it. Let $B$ be $i$ together with all its current neighbors. Leave the other tables unchanged.
2. Enumerate the possible keys on $B$. For each prime power enumerate the refinements of the equal-prefix partition using at most $p$ children per parent. Combine the prime-power keys by multiplying their entries.
3. For each key add the indicated table values. At a fixed key of $B\setminus\{i\}$ retain the least sum over all its extensions to $B$, and one attaining extension. Replace the used tables by that one table. A table on one or zero words is constant.

Induction using the gluing property proves exactness, regardless of the elimination order. The implementation chooses a word minimizing the number of edges that its removal will add. It breaks ties by degree and then by index. Back substitution assigns an actual word using the recorded common prefix lengths. A required digit is copied. If no digit is required, choose an unused child at the relevant parent. The script evaluates the original linear expression again on the completed tuple.

The effort at a step depends on the **current** size of $B$, including the neighbors created by earlier steps. At modulus four a table on four indices needs 36 patterns. A graph with many vertices but small sets $B$ remains accessible. A large complete graph can still be expensive. The default regression checks compare 135 minima with complete enumeration. For a 100-word chain using both 3 and 4 the calculation visits 594 patterns in total.

## 3. Partial probability data

Use a JSON object with `words` and `edges`. Each edge is a list $[i,j,d,p]$ with zero-based indices $i<j$ and probability $p\in[0,1]$. Give rational numbers as integers or quoted fractions. Values on omitted edges are free. For instance, run the following command.

    python3 -B proofs/word_oracle.py examples/sparse.json

The program fits a nonnegative mixture on a list of candidate deterministic tuples. It maximizes total mass subject to a unit upper bound and, for each input edge, upper bounds $p$ on the agreement mass and $1-p$ on the disagreement mass. A solution of mass one realizes every specified probability exactly. The program checks this by evaluating actual assignments.

Suppose the current optimum is smaller. Let $y_0,y_e^+,y_e^-$ be the nonnegative dual prices for the unit bound and the two events at edge $e$. Minimize
$$
    y_0+\sum_e y_e^- -1+
           \sum_{e=(i,j,d)} (y_e^+-y_e^-)\,\mathbf1_{w_i\equiv w_j\bmod d} .
$$
A negative minimizer gives a new column, since each existing column satisfies its dual constraint. The procedure terminates because the state space is finite. A nonnegative minimum certifies a valid inequality whose value on the data equals the current optimum less one. All computations are rational. A separate invocation on a JSON object with keys `words`, `constant`, `terms` minimizes the expression itself. Each term has the same shape as an input edge, with its coefficient in the fourth position.

## 4. Using a new cut in a matrix certificate

The binary checker accepts an additional list of prices through `--word-prices FILE`. This is optional. The published matrix inputs use the compact records of Sections 9a–9f of the paper. The general interface lets a researcher test another family without editing the parser. To inspect a sample on its own, run

    python3 -B proofs/linear_prices.py examples/extra-cuts.json --depth 4
    python3 -B proofs/linear_prices.py

The file is an array of objects. Each has five entries.

| Field | Meaning |
|---|---|
| `levels` | Increasing, one-based binary levels, at most the tested depth |
| `variables` | Zero-based indices of coordinate laws or normalized link laws, in the order expected by the certificate |
| `constant` | The nonnegative integer $C$ of the inequality |
| `terms` | Lists $[a,b,c_1,\ldots,c_r]$ indexed locally into the variables with $a<b$ |
| `units` | Positive integer multiplier $h$ in units of $2^{-60}$ |

The signed expression is $C+\sum_{a<b,t}c_{ab,t}g_{ab,t}$. The checker first tests it on actual words, with the chosen levels treated as consecutive, by substituting $g_t=2A_t-A_{t-1}$ and $A_0=1$. At nonconsecutive levels use the random flips in Section 9f of the paper. Nulls and genuinely shorter words are filled with independent uniform digits. All selected signed products are preserved in expectation. Repeated occurrences of the same law correspond to independent samples.

At a true level $j$ the integer multiplier of the symmetric pair of outer products is $-hc/2^j$. This must be an integer. The factor follows from the two matrix orientations and the exterior weight $2^{j-1}$. Charge the constant $hC$ just once, before division by the price scale. The result must still pass every positive-pivot and endpoint check.

The demonstration file contains twice (4) of [MEMORY.md](MEMORY.md) in nonnegative orientation at $n=5$, and one four-level triple facet. The first row evaluates to $-1/25$ on the proposed 15-word data. As a negative control the verifier subtracts one from its constant and finds a genuine counterassignment. It also compares the general expansion with all 12 compact three-level patterns and 272 additional four-word patterns across each of three level pairs. The sample is a format and validity demonstration. Appending a new price to an existing certificate usually requires refitting the other prices.


## 5. Complete graphs with a recognized form

There is a faster route for the signed forms of [ANCHOR.md](ANCHOR.md). Use local label 0 as the distinguished one and list the pairs in lexicographic order. The validator recovers the integer weights from the coefficients, checks the scalar weight condition, verifies the full coefficient table and evaluates a deterministic equality. A nonmatching row is still sent to general elimination. The following command generates a six-label example.

    python3 -B proofs/anchor.py --leaves 5 --price 2

The weights in this example are $(2,1,1,1,1)$, and the first two binary levels are used. In a search, the law indices in the example need to be replaced by the indices actually selected. The validity test can also use other pairs of increasing binary levels. The proof of this last operation uses the independent flips at true parents in [TRIPLES.md](TRIPLES.md).


## 6. A complete graph at any depth

[CLIQUES.md](CLIQUES.md) gives an exact mixed-radix solution for a fixed clique with the same price vector on every edge. The caller can also flip the last nonzero selected binary digit independently at its endpoints. The checker recognizes the coefficients, finds the exact minimum, then evaluates its attaining tuple. Earlier levels must be unchanged by these flips. The following files demonstrate an inequality selecting levels 1, 3 and 4, with no observation from level 2.

    python3 -B proofs/clique_levels.py --labels 12 --price 1 3 4
    python3 -B proofs/linear_prices.py examples/clique-12.json --depth 4

The first command prints a proposed price. Replace the sample law indices when using it on another instance. The second reads the supplied copy of that row. The fee of 544 uses the indicated multiplier. The solver in Section 2 still handles other small or sparse coefficient systems.
