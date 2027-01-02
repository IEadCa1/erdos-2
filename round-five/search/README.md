# Searching for parity prices

This directory is optional. The [integer verifier](../reprice.py)
needs the five small price files and the previous proof resources.
It does not import this optimizer.

The question is whether a matrix that is already positive after adding
a costly diagonal can be improved by paying for more inequalities on
the **same** label laws. Here the variables are the ordinary diagonal,
the prices of inherited residuals, and the prices of signed sets of
three or five. The high interval's two rank coefficients are held
fixed in this tool.

## 1. The Gram calculation

After eliminating the positive auxiliary pivot, write the reference
high interval matrix without its ordinary diagonal as
$M=M_0+uu^\mathsf T-vv^\mathsf T$. Let $B$ map the $18432$ original
sign coordinates to all the residual means being tested, including
identity coordinates. Let $C$ list the signed incidences of odd subsets
on those rows. Only the ordinary and inherited residual rows enter $C$.
Rows with the 15-mark are priced by their separate squared norms.

Use a Gram factor $Y$ with each row in the Euclidean unit ball. Write
$Z=BY$ and $a_i=\|Z_i\|^2$. For a residual or a signed set, respectively,
the slacks are
$$
 g_i=1-a_i,\qquad
 s_j=(k_j-1)/2+
 \tfrac12\left(\|(CZ)_j\|^2-(|C|a)_j\right).
$$
A rank-one law satisfies these tests when all residuals are legitimate.
A higher-dimensional relaxation may violate them. As an example put
three unit vectors at angles $0,120,240$ degrees and use all positive
signs. The triangle slack is $-1/2$. On three actual signs the sum of
the three pair products is at least $-1$.

For price changes $\Delta p,\Delta h$ the symmetric part changes by
$$
 \Delta M=B^\mathsf T\left[
    \operatorname{diag}(\Delta p+\tfrac12|C|^\mathsf T\Delta h)
       -\tfrac12C^\mathsf T\operatorname{diag}(\Delta h)C\right]B .
$$
The constant fee changes by
$\sum_i\Delta p_i+\sum_j (k_j-1)\Delta h_j/2$.
Consequently the change of the Gram trace less this fee is
$-\Delta p\cdot g-\Delta h\cdot s$. The implementation evaluates both
the sparse matrix and the factor expression in the audit.

## 2. Updating many multipliers at once

For one slack $r$ and current nonnegative price $z_0$, maximize
$-(z-z_{\rm ref})r-(z-z_0)^2/(2\gamma)$ over $z\ge0$.
The maximizer is $\max(0,z_0-\gamma r)$.
With $\gamma=0$ leave the price fixed. Substitute all these updates
in the trace and minimize in $Y$, keeping an extra coordinate in
each normalized row for its unused norm. The envelope derivative is
$2(M+\Delta M)Y$. Low-rank L-BFGS here is a numerical proposal mechanism.
A nonconvex stationary point need not solve the semidefinite problem.

To find additional cuts, sample distinct triples of rows of $B$ and
test all four sign orientations up to a common reversal. Retain
negative slacks. Zero starting multipliers are allowed on these new
inequalities. Use further proximal steps, then freeze the prices, fit
the ordinary diagonal, and add a small regularization using a numerical
least eigenvalue estimate. Integer rounding can still invalidate
the proposal. Always replay every price, service cap, assignment
correction and positive pivot.

## 3. Commands

Use Python with NumPy and SciPy in a separate environment for this
search. The rest of the fifth round uses the Python standard library
and, for the large arithmetic, C++17. Run from the parent of
the round-five directory.

~~~sh
python3 -B round-five/search/fit.py
python3 -B round-five/reprice.py --record --keep recorded
python3 -B round-five/search/fit.py --folder recorded --audit
python3 -B round-five/search/fit.py --folder recorded --output offer
python3 -B round-five/reprice.py --prices offer --keep trial
~~~

The recorded folder includes the large matrix and an optional
machine-readable record of the residuals. The output folder is new and
contains the three shared price files and **one** route's diagonal.
Pass `--direct` at all three stages to search the direct route.
Keep the record and the starting prices together. When starting from
a previous offer, pass the same `--prices` directory to both the
recorder and the optimizer. The local optimizer does not write over
the prices distributed with this research.

The small demo tests a directional derivative on a triangle. The
large audit only tests the numerical interface. `--steps` controls the
L-BFGS iteration ceiling per cycle, `--rank` the number of Gram
columns, and `--draws` the count of sampled triples. The search may
take many minutes and requires enough memory for the matrix and
several sparse linear maps.

The release prices came from repeated fits with warm starts,
including a search on a 22-column factor and fixed-price checks with
26 columns. This cleaned-up search starts from the distributed
prices, supports new proposed cuts, and is intended for further
work. The output of a new fit need not equal the published proposal.
The exact inputs for reproducing the stated bounds are already in
[prices](../prices).

