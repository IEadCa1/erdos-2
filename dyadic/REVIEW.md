# A route through the argument

## Which claim to check first

Start with [Sections 2–8 of the main paper](paper/dyadic.pdf). For the proposed bound 12899 one can omit the higher-depth paths, the linked-label comparison and all results at 10001. Use `python proofs/replay.py --short`. A second implementation of the finite comparison and tail is available as `python proofs/crosscheck.py`. It gives an endpoint at most 0.9999190130266968. The two implementations share the analytic argument and first-bit graph.

The main proof has a small numerical margin. The following are useful places to try to falsify it.

1. At the last old axis the price of a column is its marginal when the preceding columns have been completed. This is an upper price by increasing differences. These prices remain nonnegative when the old survival event is restricted to any binary cylinder. The subtraction in (4) therefore uses the same assigned points as (3).
2. In (6) condition on the target's binary prefix and keep only earlier rows disjoint from its odd support. It is the **union of the retained rows intersected with the relaxed avoidance event** that is independent of the target's odd coordinates. Individual first-hit assignments may depend on those coordinates. Use them only to bound the mass of that union from below. After that bound, averaging a tied order costs a factor of at most two by swapping the endpoints.
3. The artificial label draws in Section 6 are independent only after the assigned masses have been fixed. Each vertex is drawn once per joint assignment. A repeated occurrence in a path uses the same draw and the raw edge ledger debits every occurrence. The null-label convention matters in (9).
4. The diagonal certificate includes the cost of missing old mass. The graph check does not assume that every vertex reaches its capacity. The rank-one charge is paid on the same balance inequality as the signed comparison. When the future table is rounded down, take the corresponding proportional submeasure of the actual labels.
5. For each binary increment in the bidirectional computation, the positive and negative evaluations use the same retained root weights. Terms not included in this subtraction are nonnegative. Section 16 needs upper bounds for the *whole* group as well, and those use the linear estimate on omitted roots.
6. The optional label constraint is evaluated after averaging the orders inside a bundle. Do not vary the order of the remaining moduli with the odd root. The price of an already present column is nondecreasing along the divisibility order only under the stated construction.

## What the 10001 tests do and do not show

The unrestricted conclusion 10000 is open here. Three calculations give additional evidence about the information required.

* [Integral obstruction, Sections 1–6](paper/obstruction.pdf). For a fixed column order, a family of actual residues and a completion can meet every additive dyadic balance condition considered, including all depths, while missing an integer. The result is proved by the second-moment bound on one integral. The proof never equates high conditional cost with actual coverage.
* [Concentration, Sections 1–9](paper/dispersion.pdf). Applying the hinge on each branch before averaging retains more information. A hypothetical cover must have at least 23 largest primes with strong parity concentration, a compatible binary word and at least eight largest primes with mixed 2- and 3-coordinate concentration. The two sets of primes may differ. The finite triple family in the first obstruction fails both binary requirements.
* [Integral obstruction, Sections 7–12](paper/obstruction.pdf). A separate explicit finite construction can pass the fixed-kernel scalar upper comparison on every actual binary fibre. A single condition at 3 detects its missed coverage. Its ordinary rows are specified by a finite rule and the supplied centres. The old choices are guaranteed by conditional averaging. The scalar construction is distinct from the first probabilistic example.

## A condition on the moduli alone

[Sections 13–15 of the obstruction paper](paper/obstruction.pdf) prove a joint divisibility restriction. In a hypothetical cover at 10001 every $2\le t\le36$ divides at least 207 eligible later moduli. Every 31-smooth $2\le t\le64$ divides at least three. Eligible later moduli have largest prime between 37 and 239999 inclusive and at most nine distinct prime factors above 31. The least common multiple must therefore be divisible by 2021649740510400.

The filter comparison applies to all multiples of a divisor together. The last two support bits can also be protected in the sense of Section 14. The lower credit then comes from supports omitting both 29 and 31. The new graph is checked using `proofs/screen.txt`. It is applied only when the filtered problem has an excess of at most 0.003. A larger excess already implies the lower estimate used there. The threshold itself stays fixed at 10001.

All work is presented for independent mathematical scrutiny. OpenAI Codex assisted with the derivations, implementation, numerical checks and writing.
