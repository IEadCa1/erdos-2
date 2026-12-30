# Keeping the parity of the same assignment in two inequalities

A one-variable refinement of the use of [auxiliary first-digit forms](CONTRAST_BUDGET.md) is possible. Knowing that a parity imbalance is large leaves less room for old contacts in the very same assignment. A positive semidefinite test can use that fact a second way, by pricing the contacts as entries of the main test. We prove an interval rule below. The number of intervals can be any positive integer.

## 1. A linear constraint retaining its quadratic part

Let $s_i$ be the signed first-digit mean at vertex $i$, with any null mass included by giving it mean zero. Write $y_i$ for the fraction missing at an old vertex, and take $y_i=0$ on the later vertices. Write $z=|w^\mathsf Ts|$ for the absolute value of the adjusted first contrast in physical units. The adjustment uses exactly the **original**, nominal cross payments with lesser binary depth one. It is computed after protecting the fifth-prime overlay, before the additions of [SHIFTING.md](SHIFTING.md) and before attaching any new parity coordinate. Let $R$ be the original signed cap and let $B$ be the improved upper bound on $z$ from the first auxiliary matrix. This matrix is the only one of the three auxiliary forms that is necessary for the [joint signed measure test](COMMON_ERROR.md).

At each old vertex let $q_i^-$ be its lower nominal mass, $c_i$ its verified lower deficit slope, and $L_i$ the sum of its original nominal first-digit cross prices. In each of the following inequalities take $b_i\in[0,c_i-\mu]$ with $\mu=.0003$ as in the auxiliary proof, and a separate retention fraction $\eta_i\in[0,1]$. The proof of (4) in that note, **before** paying for diagonals, gives
$$
  R-z\ \ge\ H+s^\mathsf T A s+
       \sum_{i\text{ old}}\big[(c_i-\mu-b_i)q_i^--L_i-H_i\big] y_i .   \tag{1}
$$
Here $H$ is the sum of the retained prices on unordered pairs, $H_i$ their incident sums, and $A_{ij}=A_{ji}$ is half the respective retained price. Old prices at equal depths use the smaller orientation. For different depths use the actual shallow-first order. A nominal old-later price receives at most its factor $\eta_i$. No price is required on the coordinates that were pooled away.

This argument is an alternative use of the original nonnegative excess. It does not need the matrices establishing the revised second and third caps. The rows of $A$ do not involve the parity vertices at 15 or the auxiliary scalar for the raw parity. In particular neither of these types of vertex affects (1).

## 2. Choosing a price on an interval

Let $[l,h]\subseteq[0,B]$ and suppose $l\le z\le h$. Choose numbers $\rho\ge0$ and $a>0$. Multiply (1) by $\rho$. Round down individual **nonnegative contact prices** before expanding their constants and products. Use $H',A',H_i'$ for the scaled, rounded prices. Inequality (1) continues to hold with these smaller prices by the proof from nonnegative contacts. Bound the last possible loss by
$$
  \xi=\sum_{i\text{ old}}
      \left[H_i'+\rho\big(L_i-\lfloor(c_i-\mu-b_i)q_i^-\rfloor_S\big)\right]_+ ,
$$
where the floor uses step $1/S$, $S=2^{60}$. Then
$$
             s^\mathsf T A' s\le\rho(R-z)-H'+\xi.                    \tag{2}
$$
Rounding the matrix entries after losing track of their constants would not justify (2). In the program the floor in the contact is taken in symmetric off-diagonal units, adding twice the resulting integer to the unordered constant and to the incident sum.

Use the first matrix of (4) in the joint signed measure note, with $c=1$, the present $a$, and the **additional positive or indefinite term** $A'$. As before, realize the negative raw-parity square by the positive Schur coordinate. Its cancellation with the later rank fees is unchanged. The additional cost on this first level, apart from its ordinary diagonals, is bounded by
$$
 \begin{aligned}
   a^2 z^2+s^\mathsf T A' s
      &\le a^2 z^2+\rho(R-z)-H'+\xi\\
      &\le \max_{t\in\{l,h\}}\big(a^2 t^2+\rho(R-t)\big)-H'+\xi.     \tag{3}
 \end{aligned}
$$
The second line holds by convexity of the scalar quadratic. For two distinct endpoints the unconstrained linear tilt $\rho=a^2(l+h)$ makes the endpoint values equal. Changing $\rho$ also changes the entries to be certified, so this is a guide to the search. The checker tests (3) at both endpoints with the actual choices.

Inequality (2) is used in obtaining an **upper** bound on the price of the added form. Its sign in the matrix is plus. Simply subtracting the new contacts as a second compulsory loss would use some original payments twice.

## 3. One order even when the diagonals differ

A subtlety is that the true $z$ is obtained only after the assignments have been made. An assignment order chosen on the assumption $z\in[l,h]$ need not produce a $z$ in that interval. To avoid this issue, fix all graph entries, raw prices and sign inequalities independent of the interval. For each vertex take the minimum $d_i^*$ of the proposed first ordinary diagonals over the intervals.

Use only $d_i^*$ in determining the reserve increases, the quadratic absence corrections and the tie order for the original assignments. All these choices, including the choices in the trit calculation, can now be made first. This determines the true $z$. At least one tested interval contains it. Use its own first matrix, paying in addition the whole amount $\sum_i(d_{i,[l,h]}-d_i^*)$. This bounds the extra diagonal charge since $|s_i|\le1$ at every genuine law coordinate. Only the common part of the diagonal was ever used against absence. The unrestricted scalar coordinate has a fixed diagonal and no such use.

Consequently the common computation can be completed with the largest, over the intervals, of the right side of (3) plus the additional diagonal cost. All required first matrices must be checked. Only the scalar bound is maximized. The shared words, including the choices of their signs on different levels, are unchanged.

## 4. Implementation

[secant_profiles.py](proofs/secant_profiles.py) reads the proposed main diagonal tables on two closed intervals meeting at one rational value. The recorded $b,\eta$ are for (1) only. The preliminary bound $B$ uses its separate prices. The raw contact values on which the interval forms are based are computed on the current table. The program checks ranges, exact powers of two in the rank vectors, the unscaled and scaled diagonal dimensions and all price debits. It then recomputes the two interval costs and the split itself. Finally the verifier checks the same trit matrix, the single auxiliary estimate on parity, the two deeper main forms and both interval forms.

The interval argument is independent of positive definiteness margins or any approximation of an optimizing vector. Approximate rates can be supplied to the integer program, which is free to reject them.
