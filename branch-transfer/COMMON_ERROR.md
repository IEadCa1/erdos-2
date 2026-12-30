# One signed measure for all binary contrasts

This is a strengthening of the simultaneous rank bounds of [CONTRAST_BUDGET.md](CONTRAST_BUDGET.md). It uses the **unadjusted** parity on one side of a quadratic identity even when the first matrix uses the parity adjusted for old-later agreements. Both are computed from the same assignment laws. There is no requirement that their scalar values coincide.

## 1. A four-cell test

Write $\sigma$ for a signed measure on low bits, with total variation at most $R$ and negative mass at most $T$. The total variation here is the sum of positive and negative masses. Let $P$ and $Q$ be the variation on the two parity classes. Write $v=\sigma(0\bmod 2)-\sigma(1\bmod 2)$. At the next digit take the two unscaled differences
$$
     z_2=\big(\sigma_0-\sigma_2,\ \sigma_1-\sigma_3\big)
$$
where these four subscripts denote residues modulo four. Then
$$
 \|z_2\|_2^2\le P^2+Q^2
       \le\frac{R^2+(|v|+2T)^2}{2}.                                \tag{1}
$$
Indeed $P-Q$ and $v$ differ by twice the difference of the two negative masses. The first inequality follows by taking absolute values separately inside the two parents.

The first inequality in (1) holds for **every** later level $t$. At a fixed parity the sum of the absolute values of all the differences at parents below that parity is bounded by its variation. A squared sum is at least the sum of the squares of its nonnegative summands. Thus arbitrary nonnegative prices $\lambda_t$ may use this same right side at a total multiplier $\sum_{t\ge2}\lambda_t$.

The constant cannot be improved from these three scalar data alone. Normalize $R=1$, take $T=0$ and put masses $(1+v)/2,(1-v)/2$ at two infinite words of different parities. All the later levels attain (1) together. More generally if $0\le 2T\le1-|v|$, put all negative mass on the parity of larger variation, keeping each parity in one parent at the tested level. Separate the two signs within that parent. This realizes equality at the chosen level. The simultaneous nonnegative example already enforces the factor $1/2$.

## 2. Why the measure exists

In the preliminary measure of [MIXED.md](MIXED.md), Section 4, use the original finite horizon. Let the nonnegative excess measure be $\mu$ and write $h=\sum_i\ell_i$ for the even deficits. Its total is at most $G-\sum c_i\ell_i$. Remove the true scaled tail and the omitted parts of the later prices. Replace the old weights on the original assignment laws by the integer weights actually used in the three rank vectors. These changes give a signed measure $\sigma$. Retain the uniform terms of $\mu$ in this definition. Uniform terms disappear in all contrasts.

Write $U$ for the original coarse tail, $Q_0$ for the initial avoidance lower bound, $D_0$ for the later price discarded and $D_1$ for the old approximation errors of Section 5 of the mixed note. The total variation of the changes is bounded by
$$
             (1+h/Q_0)U+D_0+D_1 .
$$
For the old replacement this follows by multiplying each absolute weight difference by a law of mass at most one. For a later law remove a proportional submeasure of its actual cost and keep its labels. Pool only after forming the laws with the same weights as the rank vectors. Complete a short word uniformly below its last digit. Its higher differences are then zero. Consequently the resulting contrast sums are those of a **single** signed measure in all three matrices.

Thus for a calculation with no deletion or enlargement,
$$
    R=G+U+D_0+D_1,\qquad
    T=R-G+(U/Q_0)\,G/.895                                             \tag{2}
$$
suffice. For the first bound use $c_i\ge U/Q_0$ as in the original proof. For the negative mass use $\mu\ge0$ and the preliminary estimate $h\le G/.895$. The first contrast of this measure is the raw weighted parity $v$. It is available before the parity-only subtraction of Section 6 in the mixed note.

## 3. Returning the raw square in the first matrix

Let $S=2^{60}$. Write $u$ for the integer weights before adjusting parity and $w$ for the adjusted weights. The columns with no first-rank price have weight zero. Let $s$ denote the vector of unscaled first differences on these laws. For positive $c$ and $a$ suppose the first unweighted matrix has a positive rank part $a^2ww^\mathsf T/S^2$ and the next two have the original unadjusted ranks with their contributions to the total fee multiplied by $c^2$. The first scalar satisfies $|w^\mathsf T s/S|\le B$ by the three auxiliary tests. The raw scalar is $u^\mathsf T s/S$.

Write $c=h/d$ with integers $h,d>0$. Use the rounded vector $v_i^*=256d\lfloor u_i/(256d)\rfloor$ and take $T'=T+128dn/S$, where $n$ bounds the number of possibly nonzero entries. Then $|v|+2T\le |(v^*)^\mathsf T s/S|+2T'$. The inequality $(x+2y)^2\le 4x^2/3+16y^2$ follows from $(x-6y)^2\ge0$. From (1) the two rank costs combined satisfy
$$
 \begin{aligned}
 c^2\left(\frac14\|z_2\|_2^2+\frac18\|z_3\|_2^2\right)
     \le c^2\left(\frac{3R^2}{16}+3(T')^2\right)
           +\frac{c^2}4\left((v^*)^\mathsf T s/S\right)^2 .          \tag{3}
 \end{aligned}
$$
The prices $1/4$ and $1/8$ already include the external level weights 2 and 4. This bound charges a larger price when the raw parity is unbalanced. We pay the last term of (3) inside the first matrix at the actual parity vector.

For clarity, let $A$ include the signed coefficients and all ordinary diagonal prices in the first matrix. Test
$$
         A+a^2 ww^\mathsf T/S^2-\frac{c^2}{4}
                   v^*(v^*)^\mathsf T/S^2\succeq0 .                 \tag{4}
$$
This returns at least the last term of (3) in the first quadratic lower bound. After cancellation the total fee for the three rank terms is at most
$$
                      a^2 B^2+c^2\big(3R^2/16+3(T')^2\big).        \tag{5}
$$
No term in this argument replaces an actual difference by a separately chosen sign. Indeed using the adjusted parity in (1) would not be justified. The whole construction is a joint rank certificate. One cannot insert the smaller scalar fee (5) in a run using the original first matrix.

## 4. A positive auxiliary coordinate

An integer certificate for (4) needs no new negative pivot. Add one ordinary coordinate, with off-diagonal values $c\,v^*/(256S)$ and diagonal $1/16384$ in physical units, and put zero in its positive rank vector. Completing the square gives exactly (4). The new coordinate is an unrestricted scalar, with no sign law, so there is no diagonal fee for it. Its positive diagonal and all its off-diagonal entries must still pass the integer checks.

The new off-diagonal entries in integer units are $h\lfloor u_i/(256d)\rfloor$ and the diagonal is $S/16384$. For a positive rank multiplier $a=p/2^j$ multiply its vector by $p$ and add $2j$ to its exponent. This is exact. Use the same convention for the later factors. The scaling of the auxiliary first-digit tests is independent of these changes. Check exact divisibility, entry sizes and the dimension of the extended matrix before applying either elimination.
