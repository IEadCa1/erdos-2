# How much of a rearrangement loss remains after a cutoff?

In an old binary agreement proof the price on a row can become very small when that row reads many bits. One may have to reduce a coefficient to keep a later averaging step valid on **every binary point**. This note extracts a payment from what that reduction leaves unused. The first result is an exact comparison of losses. It applies to arbitrary nonnegative mixtures of truncations. In particular it includes a joint test of parity and the second bit.

The numerical application uses only the cutoff before the first binary digit. The general theorem gives a way of adding prices for mod four and for higher powers with an explicit common cost.

## 1. A sharp inequality for several cutoffs

Use a prefix axis of branching $b\ge2$ with independent uniform digits from the low end. Each column asks for a prefix of some length, possibly zero. A second axis is also to be rearranged. Assume columns have nonnegative vector inputs and the function evaluated on their sum is increasing with increasing differences. One can condition on other data common to all rearrangements and take positive sums over such data. Write $E_e$ for the difference
$$
 \text{mean with both axes nested} -
 \text{mean with both axes real}
$$
on the list obtained by **deleting** columns reading more than $e$ digits on the prefix axis. In particular, a deleted column does not reappear as a shorter one. Denote the loss on the entire list by $E_\infty$.

For any finite nonnegative list $a_0,\ldots,a_D$ one has
$$
 \boxed{\displaystyle
   \sum_{e=0}^D a_e E_e\le C_b(a)\,E_\infty,\qquad
   C_b(a)=\max_{0\le j\le D}
       \left(\sum_{e>j}a_e+\frac{b}{b-1}a_j\right).
 }                                                                  \tag{1}
$$
This constant is best possible under the stated assumptions. In particular $E_0\le2E_\infty$ for the binary axis, and $E_1+E_2\le3E_\infty$. Paying for the two latter cutoffs separately would cost $4E_\infty$.

### Proof

Arrange the prefix axis first, with the second axis real. Insert columns in increasing order of their prefix length with fixed ties. On the cylinder of a column of length $j$, all preceding columns that could contribute have lengths at most $j$. At its nested insertion all of those that satisfy the other coordinates are present. Increasing differences give a nonnegative gain on that insertion after averaging with its probability $b^{-j}$. Let $u_j$ be the total of these gains at length $j$. Then $u_0=0$ and all $u_j\ge0$. Truncation after $e$ leaves the very same gains through $e$.

In the nested prefix axis let $j$ denote the number of correct initial digits, with probability $\pi_j=(1-1/b)b^{-j}$. Now arrange the second axis. Let $v_j$ be the gain when exactly the columns of lengths at most $j$ are available for the remaining tests. Again $v_j\ge0$. Thus
$$
 \begin{aligned}
 E_\infty&=\sum_{j\ge1}u_j+\sum_{j\ge0}\pi_j v_j,\\
 E_e&=\sum_{1\le j\le e}u_j+\sum_{j<e}\pi_j v_j+b^{-e}v_e .
 \end{aligned}                                                       \tag{2}
$$
The last coefficient pools **all** lengths at least $e$ into the last retained layer. In the weighted sum the coefficient of $u_j$ is $\sum_{e\ge j} a_e$. The coefficient on $\pi_jv_j$ is the expression inside the maximum in (1). These give the assertion. The argument initially applies to a finite list. In the completed comparison take finite truncations and pass to the limit in the nonnegative series.

### A three-column equality case

Let the second axis have $q\ge2$ symbols. Use unit weights and the hinge $\phi(t)=(t-1)_+$. Two columns ask for the same prefix of length $j$ and distinct symbols on the second axis. A third asks for a prefix of length $j+1$ extending the same prefix, with no test on the second axis. The first axis is already nested. At length $j$ the two columns do not overlap on the real second axis. Nesting creates mean $1/q$. At longer lengths the third column makes the hinge affine on all changes of the other two. Thus $v_j=1/q$ is the sole nonzero gain in (2). Choosing any maximizing $j$ gives equality. This is a finite test of the rearrangement hypothesis, with no assertion that the three columns make a distinct covering.

For a single cutoff on each of several independent prefix axes, iteration gives the factor $\prod_i b_i/(b_i-1)$. For sharpness give the first two columns one common prefix at each cutoff and add one column per axis demanding the same full tuple with just that axis extended by a digit. Keep the second-axis symbols distinct on the original two, and make none of the added columns test that symbol. On the simultaneous prefix hit the loss disappears as soon as any one extension is present.

## 2. A local price conditional on the low digits

In [MIXED.md](MIXED.md) let $T$ be a support above 3 and $H=T+3$. Fix the true binary point $x$. Write $M(x)$ for the trit average of the increase on adding columns using 3. Let $U(x)$ be the cost with those columns deleted. As there, the probability on the primes above 3 has already been included. Use $F_T,F_H$ on the nested odd supports and $Y_T,Y_H$ for their ordered binary densities. In these symbols
$$
 \begin{aligned}
   U&=3F_T/2,\qquad S_3=F_H-F_T/2-M\ge0,\\
   R(x)&=S_3+(Y_H-F_H)+(Y_T-F_T)
          =Y_H+Y_T-U-M\ge0 .                                       \tag{3}
 \end{aligned}
$$
Each term in the sum defining $R$ is nonnegative by ordered insertion. Its integral is exactly $E_\infty$ for the two axes. In (3) one arranges the trit first. The integrated difference is the same when the prefix axis is arranged first as in (2).

Write a superscript $[e]$ for a cutoff at binary depth $e$. For any nonnegative integrable density $X$ and $X_e$ its conditional mean given the low $e$ digits,
$$
 \int X M
 \ \ge\ \int X_e\big(Y_H^{[e]}-Y_T^{[e]}/2\big)
                   -\|X_e\|_\infty E_e .                           \tag{4}
$$
Indeed $M\ge M^{[e]}$ by increasing differences on adding the remaining columns. The latter quantity depends on at most $e$ digits. The difference between the target ordered density and $M^{[e]}$ is at most $R^{[e]}$, since $Y_T^{[e]}\ge F_T^{[e]}$. Integrating proves (4). The individual binary increments in $Y_H-Y_T/2$ are nonnegative when the two orders use the same ties, by comparison of common insertions at nested supports.

If the same source is to be used with several cutoffs, first divide it as $X=\sum X^{(e)}$ with each component nonnegative. Apply (4) separately and use (1) with $a_e=\|\mathbb E(X^{(e)}\mid x\bmod 2^e)\|_\infty$. Using only the means one may take $a_e=2^e\int X^{(e)}$. The coefficient to reserve in (3) is $C_2(a)$. This formulation allows arbitrary use of the source on disjoint sets of rows. A source assigned to one cutoff is unavailable to the others.

For example, at $e=2$ the first two ordered increments test an old row of binary depth at least two by parity and by equality modulo four. Both comparisons use the same two low bits of that old row. If the first and second cutoffs receive mean masses $v,w$ then one may take $C_2=\max(4v+4w,8w)$. The example in Section 1 explains why the coefficient on the shared error must be calculated before adding the payments.


## 3. Recover a term left by clipping at three

In (2)–(4) of [MIXED.md](MIXED.md) the true coefficient on $M$ was
$$
             K_H-\sum_{i:S_i\perp H}k_{Ti}X_i(x).
$$
Here $i$ runs over the old even candidates and $X_i(x)=2^{d_i}x_i\mathbf1_{C_i}(x)$. Replacing $k_{Ti}$ by $b_{Hi}$ gives $C_H(x)\ge0$. Write $\alpha_T$ for the common value of $b_{Hi}$ at depths $d_i>3$. In this application these are exactly the depths in the pooled depth group on an individual old mask. Use just the masks that have their own vertex and take $T$ missing 5. For the comparison at 12397 keep
$$
        X(x)=\sum_{\substack{i:S_i\perp H,\ d_i>3\\
                    \text{individual mask}}}\delta_{Ti}X_i(x),
             \qquad 0\le\delta_{Ti}\le k_{Ti}-\alpha_T .
$$
The difference of the two coefficients supplies $X M$ in the integrated upper bound. None of this difference was used for the contrast bounds. In particular it is separate from the remaining difference $R_H^*-w_T$ used to fund the odd anchors and the two marked increments.

Let $A_I$ be the ordered cost without binary columns at odd support $I$, including the support probability. Take $B=A_H-A_T/2$. Thus $Y_H^{[0]}-Y_T^{[0]}/2=B$, a constant. Write
$$
  a=\sum_i\delta_{Ti} q_i^+,\qquad
  P_0=\tfrac34 A_T^-,\qquad P_1=\max(P_0,A_H^--A_T^+/2).
$$
The endpoints are from the finite tables. The difference defining $B$ can only increase under extension of the horizon. It is a single trit insertion difference at the binary base. This is the comparison of [CONTINUATION.md](CONTINUATION.md), Section 3.

There is also a direct lower bound $M^{[0]}\ge P_0$. Indeed after deleting the 3-columns the cost is $3A_T/2$ without the miss probability. Mark for each column $m$ occurring there every multiple $3^f m$, $f\ge1$. They are available in the completed list and are distinct. At any fixed true trit point an active copy has at least its source's price in the original insertion order, since all originals precede it. At each $f$ the expected contribution is at least $3^{-f}$ times the original price. Sum the copies and use $\sum_{f\ge1}3^{-f}=1/2$. The proof is the one at a single prime in [HIGHER.md](HIGHER.md), with the base independent of the binary coordinate.

If $a>0$ and $0\le r\le2a$ units of the error (3) can be reserved, apply (4) at cutoff zero to the fraction $r/(2a)$ of $X$. Use the direct copies on the rest. With $\overline X=\int X\le a$, this gives
$$
 \boxed{\displaystyle
       \int XM+r E_\infty
            \ge \overline X\left(P_0+\frac{r}{2a}(P_1-P_0)\right).} \tag{5}
$$
Here (1) is used at $b=2,j=0$. Even if $P_1=P_0$ the direct comparison pays for the expression. Use zero at $a=0$. This is a statement about payments on **the original assignments**. An absent row earns zero.

## 4. Verify the three reserves in (3)

Use a common downward grid of denominator $10^9$ for the mixed coefficients, and $2^{60}$ for probability and price units. Take $\delta_{Ti}$ equal to the rounded-down unit-plus-edge coefficient of the mixed construction less $\alpha_T$. It is nonnegative by the checks. Use upward endpoints $q_{s,d}^+$ of the allowances on odd mask $s$ in the four groups $1,2,3,>3$. Put
$$
    h_s=\sum_{d=1}^3 2^d q_{s,d}^+ .
$$
The sum of all assignment densities at any point is at most $W_\varnothing$. Thus with $b_{Hs}$ denoting the shallow coefficient,
$$
      C_H(x)\ge R_1:=K_H-\alpha_T W_\varnothing
                  -\sum_{s\perp H}(b_{Hs}-\alpha_T)h_s.             \tag{6}
$$
This tests the sign pointwise, prior to arranging either axis.

For the opposite 3-miss support use $B_{Ts}^{s}, B_{Ts}^{d}$ for the shallow and deep mixed coefficients, with $s$ as the mask subscript. Set
$$
  R_2=K_T-\sum_{s\perp T}
         \big(B_{Ts}^{s}h_s+8 B_{Ts}^{d}q_{s,>3}^+\big)
          -\mathbf1_{7\in T}\,\frac{15}{8}(D_{>7}W)_T .             \tag{7}
$$
In the last term adjoin primes at the mask $T-\{7\}$, keeping 7 fixed. The first two subtractions suffice for every binary increment. At depths $e\le3$ the conditional mean of any deep assignment on a cell of length $e$ is at most $2^e q_i\le8 q_i$. At $e>3$ these deep pairs have already been omitted, after any corrections in [DEEP.md](DEEP.md). The last term pays even the largest possible unmarked seventh-prime reduction. At a miss on 5, restoring a retained fifth-prime price on its paired hit can only **increase** the coefficient here. There is no fifth-prime hit at $T$.

Take $r=(\min(2a,R_1,R_2))_+$. The amount $r$ is withheld as follows.

1. Use $C_H-r$ in the minimum with $B_S$ for the rearrangement at 3 in Section 2 of [JOINT_PARITY.md](JOINT_PARITY.md), with $S=T$. It suffices to increase the allowance at $T+5$ by $r$, since $\min(B_S,C_H-r)\ge\min(B_S,C_H)-r$. The marked payment using 15 on the support $T+3+5$ and its good-set test retain their original budgets. Only the subsequent unmarked transfers require this change. In particular the common amount $a$ of the seventh-prime note, unrelated to the $a$ of (5), uses the new smaller intercepts at both fifth-prime supports.
2. On the hit $H$ retain $r(Y_H-F_H)$ while doing the ordinary binary insertion. By (6) the coefficient still available is nonnegative. If the marked payment at 21 also uses this support, its multiplier after undoing the 5-miss probability is bounded by the newly reduced common amount at 7, hence by $C_H-r$. This keeps enough room on the full and restricted ordered lists separately.
3. On the miss $T$ retain $r(Y_T-F_T)$. Use the per-cell sign check (7) on the true increments before substituting the ordered upper densities. The binary base is exact. Both unmarked and marked terms at other supports retain their stated coefficients.

The first reserve is on the real trit ordering error. The other two are on the subsequent binary errors. They sum to $rE_\infty$. All three are needed in the reversal argument. The tests at $r=0$ make no new demand. The shift in the fifth-prime allowance is made after the parity prices at 15 and before the marked profile at 21. Both later unmarked profiles use it.

In (5) floor the price in parentheses, multiply by the rounded-down allowance and the downward value of $\delta$, and floor again. For a group of nominal price $b_i$ and unoccupied fraction $y_i$, retain $b_i(1-y_i)$. The deficit procedure subtracts $b_i$ from that group's linear reserve while adding $b_i$ to the constant. Use the integer pivot tests on the actual weights and adjusted reserve, including the smaller matched overlay at 5.

## 5. Finite checks and proof scope

[reverse_tests.py](proofs/reverse_tests.py) enumerates 234 products containing 68,796 points, with 5,850 weighted tests and 1,378 extreme conditional tests. It recomputes all four real and nested costs directly. It also attains equality at 264 maximizing indices and checks the product examples. [ReverseOrder.lean](lean/ReverseOrder.lean) proves the weighted bound for an arbitrary finite list of atoms $x_j=u_j+\pi_j v_j$ with $0\le z_j=\pi_jv_j\le x_j$. Its parameter $g=1/(b-1)$ accounts for the extra amount in the last layer. The CRT comparison producing these atoms and the signs in (6)–(7) are mathematical arguments outside that local formalization.
