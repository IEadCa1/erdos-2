# Positive integer pivots with bounded column updates

The checker [block_check.cpp](proofs/block_check.cpp) accepts the same integer forms as the sparse and dense tests. It is an additional verification route. Its purpose is to put only signed 32-bit multiplications and exact 64-bit sums in the cubic part of the proof. In particular there is no division and no rounding inside the matrix product. A small positive margin may be insufficient for this additional test. A rejection by itself does not decide the sign of the original form.

## 1. A lower bound for a Schur complement

Take an integer symmetric form in the order
$$
                          \begin{pmatrix}d&v^\mathsf T\\v&A\end{pmatrix}
$$
with $d>0$ and $k$ remaining entries in $v$. Fix $R=65536$. Take the largest integer $p\ge1$ with $(R+1)p^2\le R d$. Reject if none exists and $k>0$. Round each $v_i/p$ to a nearest integer $t_i$, and write $e_i=v_i-p t_i$. Then $2|e_i|\le p$. For every vector $y$,
$$
 \begin{aligned}
       (v^\mathsf T y)^2/d
         &\le (t^\mathsf T y)^2+(e^\mathsf T y)^2/(d-p^2)\\
         &\le (t^\mathsf T y)^2+
               \frac{k p^2}{4(d-p^2)}\|y\|^2
          \le (t^\mathsf T y)^2+\frac{kR}4\|y\|^2 .
 \end{aligned}
$$
The first step is the weighted Cauchy inequality on the two terms $p(t^\mathsf T y)$ and $e^\mathsf T y$. In particular $\ d-p^2>0$. We have proved
$$
                 A-vv^\mathsf T/d \succeq A-tt^\mathsf T-(kR/4)I.   \tag{1}
$$
The right side is integral. Use it as the next lower form and repeat. When $k=0$ require just the last positive pivot. By induction, positive lower pivots prove the input positive definite. For a lower test only the displayed inequality on $p$ and the rounding condition are needed. The largest choice is convenient for controlling the size of $t$.

## 2. The initial congruence and the existing rank term

In integer input units $S=2^{60}$ the input is $A+uu^\mathsf T/(S2^r)$, with exponent $0\le r\le16$. Check a nonempty dimension at most 20480, positive ordinary diagonals, distinct nonzero off-diagonal entries in their allowed range, $0\le u_i<S$ and the exact end of the input. At each index choose a positive power of two $f_i$ with
$$
        f_i^2 (A_{ii}+\lceil u_i^2/(S2^r)\rceil)\le H=2^{61}.
$$
This is a positive diagonal congruence. Put $x_i=f_i u_i/2^{\lfloor r/2\rfloor}$ and $D=S2^{r\bmod 2}$. The exact scaled rank term is $x_i x_j/D$. Use $\lfloor\lfloor x_i\rfloor\lfloor x_j\rfloor/D\rfloor$. Since $0\le x_i\le\sqrt{H D}\le H$ and $D\ge S$, the magnitude of the entry error is at most five. Subtract $5n$ from each diagonal. This dominates any sign of the quadratic error by the maximum absolute row sum. The machine uses signed 128-bit intermediates at this stage. In particular $f_i\le2^{30}$ and all accepted entries are tested against $H$.

The raw parity coordinate in [COMMON_ERROR.md](COMMON_ERROR.md) is already part of $A$, with a positive diagonal. No change in (1) is needed for it. The one positive outer product in the input is expanded before checking the pivots.

## 3. Why blocking is exact

Work from the last index down. Store at most 64 columns $t$ from successive applications of (1). Charge each row's diagonal immediately for its new square and penalty. Before calculating the next pivot row, subtract the dot products of the previously generated columns in this panel on the relevant off-diagonal entries. At the end of the panel update all still needed off-diagonal entries by the full inner products of the stored rows. These operations are precisely the immediate updates in (1) in a different order. An incomplete final panel has no remaining submatrix to update.

For every row, its sum of squares in all stored columns up to the time of use is at most $H$. Indeed the checker requires the diagonal to be positive after each debit, including the debit for an entry before it is used in another dot product. The exact absolute sum of products in a dot product is at most $H$ by Cauchy's inequality. This covers partial sums, previous panels and the current panel together. The absolute value of any updated off-diagonal entry is therefore at most $2H$. Rounding the next quotient with the positive half-denominator adjustment fits a signed 64-bit word. Check $|t_i|<2^{31}$ before multiplying. The difference of a positive diagonal, $t_i^2$ and the penalty is representable even at a rejected step. The integer square root by testing bits 30 through 0 uses positive candidates below $2^{31}$.

The portable loop uses unsigned accumulation of signed products with an exact bounded conversion back. The optional Arm NEON rectangle handles four rows and eight columns strictly below the diagonal. Its signed widening product and accumulation are exact under the preceding absolute-sum bound. Neither implementation uses a floating point contraction. Both use the same rule at a midpoint. Compile with the flag `-DC90_PORTABLE` to disable the optional vector kernel.

## 4. Reproducibility

The compact output reports the smallest pivot, the largest factor, and the pivot sum modulo $2^{64}$. The last number is only a diagnostic. It has no role in the proof. The verifier checks every pivot. No cache of earlier pivots is read.

[panel_tests.py](proofs/panel_tests.py) independently generates immediate updates with unbounded Python integers. It compares both C++ builds across tile boundaries, including instances with a final one-column panel. It also exercises signed entries, the rank term repairing a negative direction, singular or negative forms, repeated edges and malformed inputs. See [the test log](logs/panel-tests.log). For the most recent comparison supply the same starting tables and price files to any of the three checks.

~~~sh
python3 -B proofs/panel_tests.py
python3 -B proofs/frontier.py --shared --panel
python3 -B proofs/frontier.py --shared --panel --alternate
~~~
