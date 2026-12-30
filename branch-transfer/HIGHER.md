# Marked copies at all remaining odd primes

This note supplies the extra term in `--transport all-odd`. It can be used together with the payments at 3, 5 and 7. The finite horizon is arbitrary, with the later list completed at that horizon. All old exponents, including the binary exponent, must be unrestricted for the formula below. A real mark is tested on its actual low digits.

## 1. Separate supplies at each prime

Keep the notation of [SEVEN.md](SEVEN.md), Sections 1 and 2. Fix the actual binary coordinate $x$. For each old $q>7$ take $T$ supported strictly above $q$ in the old block and put $J=T\cup\{q\}$. Write $V_{q,T}(x)$ for the increase averaged over the **real** $q$-coordinate with the smaller odd coordinates deleted. The primes strictly above $q$ are nested. The probability of the support $T$ on these larger primes is included.

The first term in (3) of the seventh-prime note permits the simultaneous deduction
$$
                   \sum_{q>7}\sum_T (D_{>q}R^*)_J V_{q,T}(x).             \tag{1}
$$
For clarity, the last term of (1) there, at step $q$, supplies $\sum_T(D_{>q}\bar d)_T V_{q,T}$. This uses monotonicity on deleting all smaller odd axes. The first line of (2) there at support $J$ supplies $(R_J^*-\bar d_T)Y_0$. Here $Y_0\ge V_{q,T}$ is the corresponding increase with $q$ nested. The transpose of $1-D_{>q}$ is nonnegative on the vector of real increases. Applying it to the sum of the two supplies gives (1), including when some individual supports would fail the comparison. These supplies are disjoint for different $q$, since the first uses step $q$ itself and the second uses a support whose minimum is $q$. Neither has been spent at 5 or 7. The later allocation of unused binary prices uses the mixed upper expression after the supplies have been set aside.

## 2. Mark a whole family of multiples

Let $A_T$ be the price with no binary columns from (5) in [MIXED.md](MIXED.md). It includes the probability of the entire old odd support. Set
$$
 \pi_{\le q}=\prod_{\substack{r\le q\\r\ \mathrm{odd\ prime}}}(1-1/r),
 \qquad b_{q,T}=\frac{A_T}{(q-1)\pi_{\le q}} .
$$
We claim
$$
          V_{q,T}(x)\ge b_{q,T},\qquad
          \int V_{q,T}(x)\,dx\ge2b_{q,T}.                              \tag{2}
$$

Condition on a nested integer $N$ supported on $T$. Take all base columns with modulus $dm\ge K$, where $d\mid N$ and $m>1$ has only later primes up to the horizon. Give each such column its insertion price in a fixed order starting at zero. The sum of the prices is $F(N)$. After averaging with the indicated support probability it is $A_T/\pi_{\le q}$. In the actual comparison, all these base columns are present before any column involving $q$ is added. For each such column mark the distinct copies
$$
                           2^e q^f dm,\qquad e\ge0,\ f\ge1 .
$$
Each active copy increases the later cost by at least the corresponding base price, since even the whole base is already present and every additional column only increases this marginal. The actual labels of different copies can be completely unrelated. This application of increasing differences is a lower bound for an actual increase. We can leave every other increase unused. Finite sublists suffice, with limits justified by nonnegativity and the first-moment estimate.

For $e=0$ the activation probability at fixed $x$ is $q^{-f}$. Summing in $f$ gives the first inequality in (2). Averaging also in $x$ gives $2^{-e}q^{-f}$ and summing the full family gives the second. One cannot assume the factor two pointwise.

## 3. The old assignments

Write $a_p=1/(p\prod_{q<r\le p}(1-1/r))$ and $T\to T+p$ for edges with $q<p<\min T$ in the initial block. From the definition of $R^*$,
$$
 (D_{>q}R^*)_J=\sum_{T\to T+p}a_p
       \left(W_{J+p}-W_J+\sum_{\substack{i:S_i\cap J=\varnothing\\p\in S_i}}X_i(x)\right).
$$
All terms are nonnegative. Apply the two different bounds in (2) to (1). A lower bound for the deduction after integration is
$$
 2\sum_{q,T}\sum_{T\to T+p} a_p b_{q,T}(W_{J+p}-W_J)
        +\sum_i w_i x_i,\quad
 w_i=\sum_{\substack{q,T,p:T\to T+p\\S_i\cap J=\varnothing,\ p\in S_i}}a_p b_{q,T}.
                                                                         \tag{3}
$$
The first-hit mass $x_i$ is unknown. The original mixed comparison already proves $\sum_i c_i\ell_i\le G_*^+$, where $q_i=x_i+\ell_i$. This constraint holds independently of the new deduction. For any $t\ge0$,
$$
 \sum_i w_i x_i \ \ge\
 \sum_i q_i^-\min(w_i^-,t c_i^-)-t\max(G_*^+,0).
$$
Indeed, multiply $q_i=x_i+\ell_i$ by the minimum and bound the two terms separately. This is a consequence of the original necessary condition. The original deficit may still be charged in the strengthened comparison. No new edge is required.

[The implementation](proofs/higher.py) uses lower root endpoints for $A_T$ and rounds each summand of $w_i$ down at scale $2^{60}$. It tests zero and $t=2^{-j}$ for $7\le j\le38$ and takes the best of these simultaneous bounds. All calculations precede pooling. The independent finite models of [seven_tests.py](proofs/seven_tests.py) exercise the disjoint supplies, including positive deductions at 11. The marked-copy test uses nonlinear integer costs with increasing differences, unrelated labels and extra base columns. [Higher.lean](lean/Higher.lean) records the scalar charge and the two summation factors.

For the scope of [LIMIT.md](LIMIT.md), Section 11, $F_T=A_T+p_T\ge2A_T$ by copying the base at every binary depth. At each fixed nested binary depth we can make the same copies with $q^f$, so $F_J-F_T/(q-1)\ge qF_T/(q-1)^2$. Thus the extra allowance (10) there dominates (3) even before reducing $w_i x_i$ by the deficit estimate. There is no new conclusion about the unrestricted target $10000$ from this comparison.
