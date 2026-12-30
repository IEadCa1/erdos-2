# Residue contrasts in distinct covering systems

**Taiheng Zhou · 30 December 2026 · Research draft**

[English paper](output/pdf/Residue-contrasts.pdf) · [中文导读](output/pdf/C90-guide-zh.pdf) · [中文核验说明](CHECKPOINT_12375.md) · [Complete list of checks](REVIEW.md) · [File digests](SHA256SUMS)

## The claim under review

Take a finite cover of the integers by congruence classes with pairwise distinct moduli $1<m_1<\dots<m_n$. The proposed computer-assisted bound is

$$
                                 m_1 \le 12375 .
$$

Equivalently this proposes $C_{90}\le12375$ for [entry 90a](https://teorth.github.io/optimizationproblems/constants/90a.html). No restriction on $n$, the largest prime, the least common multiple or the reciprocal sum is imposed here. The proposed bound is 489 below the previous starred listing of 12864. It uses a new comparison at $K=12376$. Neither the 12864 result nor the numerical conclusions of the earlier papers are hypotheses.

Assume all moduli are at least $K$. The comparison supplies an upper bound $G$ for the excess available to cover all residue classes and a lower bound $P$ for deductions that have to be paid simultaneously. A cover requires $1+G-P\ge1$. Both calculations below give $P>G$.

| Quantity | [Direct recurrence](logs/variation12376-panel.log) | [Complementary recurrence](logs/variation12376-alt-panel.log) |
|---|---:|---:|
| Gap $G$, upper | 0.0114788267204205 | 0.0114854708587194 |
| Deduction $P$, lower | 0.0114810383443859 | 0.0114908463631899 |
| Endpoint, upper | **0.9999977883760346** | **0.9999946244955295** |
| Separation, lower | 0.0000022116239654 | 0.0000053755044705 |

The program compares rationals before printing outward-rounded decimals. The two recurrences are alternative checks. Each uses the same six-form mathematical reduction and the same price files.

## The shortest route to a replay

Use a full checkout with the adjacent [dyadic](../dyadic/) directory. From the repository root run

~~~sh
cd branch-transfer
python3 -B verify_all.py integrity
python3 -B verify_all.py main
~~~

For the complementary recurrence replace `main` by `alternate`. To change the integer matrix algorithm use `dense` or `alt-dense`. The two [direct](logs/variation12376-dense.log) and [complementary](logs/variation12376-alt-dense.log) dense transcripts land on the same respective endpoints. The [Clang run](logs/variation12376-clang.log) also reproduces the direct block calculation.

Use a 64-bit system with Python 3.10+ and GCC or Clang with C++17 and signed 128-bit arithmetic. The replay is offline and uses the standard library. Set `CXX` to choose the compiler, e.g. `CXX=clang++`. Allow several GB of memory and temporary storage. On a memory-limited host set both `C90_GRID_JOBS=1` and `C90_MATRIX_JOBS=1`. A full check may take hours. The command `python3 -B verify_all.py quick` runs small tests only.

For a smaller download, use the [standalone archive](https://github.com/IEadCa1/erdos-2/releases/download/c90-v3/C90-12375-replay.zip) and [its own instructions](replay/README.md). In that archive the main command is `python3 -B verify.py`. It also compares the freshly generated block transcript with the supplied record.

## What changes in the proof

The [first paper](../paper/mod-four.pdf) tracks which residues agree modulo four. The [second](../dyadic/paper/dyadic.pdf) uses that the cover must work in both parity classes and on deeper branches. Here one assignment must account for all its consequences across several primes. For example, if labels agree modulo eight, the same pair agrees modulo four and modulo two. The increment of one price affects all three binary forms. The three classes modulo 3 must also meet their demands.

A useful way to read the paper is to start at **T78–T82, pp. 203–207** for the last two steps, then follow the dependencies back to the initial comparison.

| Question for review | Mathematical argument | Computation |
|---|---|---|
| Which later columns are compared, and how is the tail bounded? | Paper §§2–6 and [horizon extension](CONTINUATION.md) | [finite tables](proofs/extended.py), [long horizon](proofs/two_tables.py) |
| How is one first assignment used for the low bits and the odd supports? | §§7–9k, [mixed comparison](MIXED.md), [support transport](TRANSPORT.md), [quadratic reserve](OCCUPANCY.md) | [binary forms](proofs/haar.py) |
| What prevents a second use of the same rearrangement loss? | T61–T74, [weighted rearrangement](WEIGHTED_REARRANGEMENT.md), [suffix interpolation](SUFFIX_INTERPOLATION.md), [reserves](RENEWAL.md) | [mark at 5](proofs/carried.py), [mark at 7](proofs/carry_seven.py) |
| Which first-trit payments remain valid for an even row? | T65–T69 and T78–T80, [first powers](FIRST_POWER.md), [small excesses](FULL_INHERITANCE.md) | [old classes](proofs/deeper.py), [rates](proofs/branch_cards.py), [color form](proofs/inheritance.py) |
| Can the assignment order be fixed before learning its parity imbalance? | T58–T59 and T76, [two intervals](SECANTS.md) | [interval prices](proofs/secant_profiles.py) |
| Why does a missing part of an old assignment reduce two other errors? | T50–T51 and T81, [one signed measure](COMMON_ERROR.md), [variation estimate](VARIATION_REBATE.md) | [vertex costs](proofs/variation_rebate.py) |
| What proves positive definiteness and the strict endpoint? | T82, [block elimination and rounding](BLOCK_CHECK.md) | [integer checker](proofs/block_check.cpp), [entry point](proofs/joint_renewal.py) |

### The last saving

If an old row has an assigned fraction $1-y_i$ of its nominal mass, its shortfall contributes to an error on the contacts. It also reduces the variation available to the deeper signed contrasts. Write $w_i$ for the retained lower mass and $H=\sum w_i y_i$. The common variation cap becomes $R-0.894H$. The improvement in the combined rank fee is at least

$$
       \frac{3}{16}\left(R^2-(R-0.894H)^2\right).
$$

Using $H^2\le(\sum w_i)\sum w_i y_i^2$ separates the saving across vertices. Include both terms, with opposite rounding directions, when choosing the reserves and the assignment order. The original rank fee is still charged. The two first-bit intervals use the same assignment order. With these prices the direct quadratic loss upper bound falls from 0.0000149561076274 to 0.0000106554514547. This difference exceeds the final direct margin.

### Numbers to check during replay

- The initial block has the 14 primes through 43. In particular $12376=2^3\cdot7\cdot13\cdot17$ belongs to this block. The 114,141 subsequent stages extend through 1,500,000. A separate sieve reaches two billion, followed by the cubic tail bound.
- The data names record their origin. The [schedule](proofs/schedule12465.txt) supplies rates and `haar12465.txt.gz` supplies requests and templates. The verifier recomputes the bounds at 12376 and clips the requests to their actual capacities. It takes 50,488 of 70,254 three- and four-word templates, with 571,856 sibling inequalities.
- The trit matrix has 15,330 vertices. Of 10,373 selected later vertices, 88 require an allowance for possible excess after the horizon extension. Their actual multipliers enter the charge. The one-color threshold is 0.21900 and the retained surplus is 0.00665.
- Check for **six** strictly positive sequences of integer lower pivots, of lengths 15,330, 16,384, 18,433, 16,384, 16,384 and 18,433, followed by the final endpoint and a zero exit status. An intermediate numerical improvement printed before the pivot tests does not certify the result.

## What the 10000 target still requires

No unconditional exclusion at minimum 10001 is claimed. Separate tests there force at least **42,630,122,460,507 original moduli** of a restricted shape. Each factors uniquely as $dr$, with $d\le10^{13}$ composed of primes through 31 and $r$ having 3–19 distinct prime factors in $[37,1499977]$. Their exponents are one, with at most one nonlargest prime allowed exponent two. In particular the target holds for covers of at most 42 trillion rows. See [A22–A24](output/pdf/Residue-contrasts.pdf), the [history comparison](JOINT_DIFFERENCE.md) and the [count transcript](logs/joint-count.log).

The [complete products](SHARED_PRODUCTS.md), [common colors](RESIDUE_PRODUCTS.md) and [smooth residues](FULL_ROWS.md) concern actual original classes. One test forces a complete four-by-1,120 product with a common residue modulo four. Another forces at least 10,200,000 rows with the same smooth part $d\ge2$ and the same whole residue modulo $d$. These witnesses can differ. Their residues at the larger primes need not be compatible.

## Further results on the mod-four method

The [companion paper](output/pdf/Agreement-laws.pdf) studies consistency of observed agreements, including obstructions invisible when testing the levels separately. The [partial sorting analysis](UNFINISHED_SORTS.md) distinguishes a sharp cost inequality from an actual schedule of union and intersection moves. For arbitrary nonnegative mixtures on a tree and one trit, the [superadditive bound](TRIT_CONE.md) is $15/11$. [Ordering the initial marker masses](TRIT_LAYERS.md) gives $4/3$ for uniform flat alphabets and under additional order or separation hypotheses. The [six short notes in Chinese](SORT-ZH.md) give examples and verification commands. These are local results and are not added to the bound in T82.

## Verification status and attribution

This is a self-archived, unrefereed draft. Taiheng Zhou supplied the earlier work and directed the investigation. OpenAI Codex assisted with derivations, search, implementation, numerical replays, exposition and preparation of the submission. The new checks reported here are automated runs by the submitting side. No independent human confirmation is claimed. The [Lean files](lean/) verify local lemmas only. In particular, the reduction from an arbitrary covering to the simultaneous inequalities and the correctness of the integer programs require review.
