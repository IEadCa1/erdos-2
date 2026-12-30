# A joint comparison after charging the missing moduli

The upper bound on the size of one charge in [COUNTING.md](COUNTING.md) makes it possible to keep part of the gain from a joint recurrence. The continuation whose increment matters is the scalar cost **left after paying for the missing moduli**. This note proves how much of that increment is available. In particular, we do not add a joint improvement for a fully completed list to a full missing-modulus estimate.

All comparisons below are at $K=10001$. The old primes are those through 31. The two price lists, one for individual moduli and one for whole rough parts, are used in separate arguments. Unweighted probabilities on the old primes have the geometric exponents of the paper.

## 1. A pointwise version of the scalar comparison

Fix a full old root $N$ and an earlier history of rough prime powers. Put $t=\tau(N)$. At stage $p$ let $x$ be the load from all allowed moduli and $y$ that from the actual list. They are $X_p,Y_p$ of the counting note at this history. Write $c=1/(1-\delta_p)$, $g_c(a)=c(a-\delta_p)_+$, $\kappa(a)=1/(1-\min(a,\delta_p))$ and
$$
 B_p(V)=p^{-1}\big(\mathbb E[V\mid\text{a positive exponent at }p]-V_0\big),
 \qquad K_rV=V_0+rB_p(V).
$$
Here $V_0$ is the outcome at exponent zero. Conditional on a positive exponent, exponent $b\ge1$ has probability $(p-1)/p^b$. The history everywhere else is fixed.

At this stage let $\nu$ be the sum of the tickets assigned to missing objects, including the factor $c/p$. A missing individual modulus gets its own ticket. A missing rough part gets the tickets of all its smooth divisors. If one modulus with that rough part occurs, this latter test makes no deduction there. Use the weights in the counting note, with the additional caps in Section 3 below. Their local budget gives
$$
        0\le\nu\le g_c(x)-g_c(y).
$$
Take every earlier rough hit count $\ell$, retaining degrees $2\le j\le18$ among the earlier primes. The proof of the local budget applies without an upper bound on $\ell$. The finite credit table will later omit $\ell>18$, which can only decrease the guaranteed credit. For individual charges one can omit histories with $N>10^{13}$ from the start. There is no bound on $N$ for the rough-part test.

With zero terminal cost set
$$
       U_p=g_c(x)-\nu +K_c U_{\rm next} .\tag{1}
$$
The recursively computed joint comparison $\Phi^{\rm act}$ of Section 3 of the paper, applied to the actual list, satisfies $\Phi^{\rm act}_p\le U_p$. Indeed its scalar majorant costs at most $g_c(y)+K_c\Phi^{\rm act}_{\rm next}$, since the actual joint continuation has increasing differences. Now use the local budget and the positive kernel. The scalar recursion (1) is used here on the old roots after the initial comparison. No assertion about increasing differences of $U$ is needed.

## 2. What survives the deduction at an earlier stage?

Suppose $x<\delta_p$. Then $\nu=0$. Increase $y$ to $x$ in the two branches of the actual joint upper bound, keeping its continuation fixed. This is allowed by Section 3 of the paper. Replace this continuation by $U_{\rm next}$ in both branches, using the positivity of both kernels. Put $b=B_p(U_{\rm next})$. Subtracting both possibilities from $U_p$ leaves at least
$$
   \boxed{(c-\kappa(x))\min(b,1-x).}\tag{2}
$$
In the first branch this is just $(c-\kappa(x))b$ before taking the minimum. In the other branch the difference is $c(1-x)-1=(c-\kappa(x))(1-x)$. For $x\ge\delta_p$ keep only the scalar estimate, with the same $\nu$ as in (1).

Further savings verified at successor nodes can be included as well. For any $1\le r\le c$ the miss and the exact first power have coefficients at least
$$
                  1-c/p,\qquad (p-1)/p^2
$$
in $K_r$. Both estimates hold at once. Before applying (2), replace the actual continuation by the scalar comparison less those already verified savings. Either branch pays at least the weighted sum of those two savings. The remaining comparison is exactly the one in (2).

It remains to lower-bound $b$. The two full scalar futures with and without a marked prime $p$ use the same independent exponent law at every subsequent prime $q$. Couple those exponents. It suffices to give a lower bound for the change of the local scalar value minus the missing tickets at each such $q$. We will show that **every** change is nonnegative, with a numerical lower bound for some of them.

## 3. A restriction on each ticket

At terminal stage $q$, choose a $j$-subset of the earlier rough hits, $2\le j\le18$. For each $d\mid N$ the ticket before multiplication by $c_q/q$ is
$$
             w\,\theta_{\ell j}(t,T_+).
$$
The thinning fraction $w$ is fixed for that modulus or rough part when active. It does not depend on which additional rough primes are present. $T_+$ is the upper threshold for the band containing $q$. In the early bands with first prime at most 270, reduce the cap on $w$ from one to $1-2^{1-j}$. In bands starting at most at 2000 use the larger of the ordinary source bound and $1/16$ for individual rows or $1/2$ for rough parts. Raising this denominator decreases the allowed thinning fraction. Each of these changes preserves all per-object upper bounds.

For $q\le2000$ let $D^+_{q,j}$ be $(q/c_q)$ times the product of the $j$ largest values of $r/c_r$ at distinct preceding rough primes $r$. Only reachable subsets matter. Write $\lambda_0$ and $\lambda_1$ for the two individual caps from the counting note. With $b_j=1-2^{1-j}$ for $q\le270$ and one otherwise, the following bound holds for the average of $w$ over all divisors of $N$ for any particular $j$-subset,
$$
 M_j=
 \begin{cases}
  \displaystyle\min\left(b_j,\frac1t\sum_{d\mid N}\min(1,16\lambda_0 dD^+_{q,j})\right)&\text{individual moduli},\\[3pt]
  \min(b_j,2\lambda_1 D^+_{q,j})&\text{rough parts}.
 \end{cases}\tag{3}
$$
The logarithms in the price calculation are rounded down, so the unrounded product is safe in (3). For $q>2000$ take $M_j=1$. These upper bounds increase weakly with $j$ since $r/c_r>1$. Missing objects alone can be bounded by the same average with zeros on present ones.

## 4. Adding a marked rough prime

Fix $p<q$, a positive exponent for $p$, and all other exponents before $q$. Let $\ell$ count the positive rough exponents other than $p$ and put
$$
   h=t2^\ell,\quad k=\lfloor10000/q\rfloor,\quad w_0=\min(t,\lfloor k/37\rfloor).
$$
All costs in this section are in units of $c_q/q$. Let $\Delta G$ be the increase of $(qX_q-q\delta_q)_+$ on adjoining the power of $p$. Let $\Delta P$ be the increase of the tickets for missing objects in the same units.

There are at least $h$ new candidate first powers, given by $pq$ times a smooth divisor and a subset of the other $\ell$ rough primes. Since $37^3>10000$, an ineligible candidate must be $pqd$ and must have $d\le k/37$. At most $w_0$ such divisors occur. Thus the full load in these units increases by at least $h-w_0$. This reasoning allows any exponent of $p$ and any exponents of the other primes.

Write $D_u(N)=\#\{d\mid N:d\le u\}$. Before adding $p$ we have
$$
 X_q\ge x_-=
 \left(\frac{h}{q-1}-
 \frac{D_k(N)+\ell w_0}{q}-\frac{D_{\lfloor k/q\rfloor}(N)}{q^2}\right)_+ .
$$
Indeed the unrestricted geometric sum uses at least $h$ divisors. Exclusions at the first power can use at most one earlier rough prime to the first power. Exclusions at the second power use only smooth divisors. Higher powers do not have exclusions. Therefore
$$
       \Delta G\ \ge\ I=\big(h-w_0-q(\delta_q-x_-)_+\big)_+.\tag{4}
$$

### 4.1. Why the net increase is always nonnegative

For a fixed active subset, $\theta_{\ell j}$ is nondecreasing in $\ell$. This follows by writing its unclipped form as $1-(T_+/t-S_{\ell,j-1})/\binom{\ell}{j}$, using the increasing denominator and decreasing numerator as long as it is positive. The quantity vanishes when $j>\ell$. Every individual change of unthinned price is nonnegative, including on the newly activated subsets.

The unthinned sum at degree $j$ is
$$
 \Theta_j(\ell)=(tS_{\ell j}-T_+)_+-(tS_{\ell,j-1}-T_+)_+ .
$$
The sum of its changes over $2\le j\le18$ is at most $h$. Indeed the sum telescopes, $S_{\ell+1,18}-S_{\ell,18}=S_{\ell,17}\le2^\ell$ and the change of the subtracted positive part is nonnegative. The same changes together are at most the entire new hinge by the local budget. For every fixed subset the change is the same for every smooth divisor. Applying (3) to these changes yields
$$
    0\le\Delta P\le\sum_{j=2}^{\min(18,\ell+1)}M_j
                       \big(\Theta_j(\ell+1)-\Theta_j(\ell)\big).\tag{5}
$$

At $\ell=0$ there is no change of tickets. Otherwise put $M=M_{\min(18,\ell+1)}$. If the previous hinge was zero, (5) gives $\Delta P\le M\Delta G$. If it was positive, $\Delta G\ge h-w_0$ and $\Delta P\le Mh$. In either case
$$
            \Delta P\le \frac{Mh}{h-w_0}\Delta G.
$$
For $q>270$ we have $w_0=0$. In the remaining cases the early cap gives $M\le1-2^{-\ell}\le1-w_0/h$. This proves nonnegativity without a restriction on $N$ or $\ell$.

### 4.2. A computable increment

Take the larger of the two resulting lower bounds
$$
 E_q(\ell)=\frac{c_q}{q}\max\left\{
    \left(1-\frac{Mh}{h-w_0}\right) I,\quad
    I-\sum_j M_j\big(\Theta_j(\ell+1)-\Theta_j(\ell)\big)
 \right\} .\tag{6}
$$
Use $c_q I/q$ at $\ell=0$, including when $h=w_0$. This estimate no longer depends on the identity or the exponent of the marked prime, or on the other positive exponents. Their count suffices.

## 5. The two short recursions

Use only $N\le10^7$, $q\le2000$ and $0\le\ell\le5$ for the additional loss. Empty suffixes and any count above five supply zero. At a fixed smooth root run the backward calculation
$$
  D_q(\ell)=E_q(\ell)+(1-c_q/q)D_{\rm next}(\ell)
                                  +(c_q/q)D_{\rm next}(\ell+1).
$$
All omitted changes are nonnegative by Section 4. On a path reaching $p$ with $\ell$ earlier rough hits, comparison (1) gives $B_p(U_{\rm next})\ge D_{\rm next}(\ell)/p$ by coupling the later exponents. This uses the future sum **before** including stage $p$.

For the prefix probabilities in Section 2, start at zero hits with mass one, and multiply along each miss or first power by its lower coefficient there. Keep at most five hits. On such a path the full current load is at most
$$
 x_+=\frac{t2^\ell}{p-1}-\frac{D_{\lfloor10000/p\rfloor}(N)}p
                         -\frac{D_{\lfloor10000/p^2\rfloor}(N)}{p^2}.
$$
This time only the guaranteed exclusions are subtracted. If $x_+<\delta_p$ insert $x_+$ for $x$ in (2) and $D_{\rm next}(\ell)/p$ for $b$. Both factors decrease or stay fixed. Otherwise claim zero. Sum the lower savings with the prefix masses and then multiply by the actual old-root weight $\eta\omega(\operatorname{supp} N)/N$. Call the resulting sum $B_{\rm joint}$. With $V$ the computed lower credit and $n$ the number of present objects, the revised inequality is
$$
           \boxed{V+B_{\rm joint}-(J_s-Q)\le\lambda n.}\tag{7}
$$
Here $\lambda$ is the per-object cap of the respective test. Formula (7) follows by integrating (1), bounding the missing credit below by $V-\lambda n$ and using (2). The original scalar tail is unchanged.

## 6. Replay and cross-checks

The integer calculation in [residual.cpp](proofs/residual.cpp) uses $2^{48}$ internally and a final output in units of $2^{60}$. It enumerates 48,366 smooth roots and 292 rough primes up to 1999. The upper products in (3) start at an upward rounded cap and saturate at one. The divisor average uses sorted divisors and their partial sums. The two subtractions in (6) both use upward rounded fractions, and the hinge increments have integer numerators in millionths. The future sum can be reduced at any time to 4096 since its coefficients are nonnegative. For the current saving both the slope difference and the permitted mean are rounded down.

[residual_tests.py](proofs/residual_tests.py) checks 42 small products by direct enumeration. It uses the same presence decision for a modulus in all histories. It visits every continuation of the actual joint and scalar problems, then recomputes the marked increment by summing over future subsets. Both the missing tickets and the joint improvement are strictly positive at the root in 25 of the trials. The pointwise kernel, ticket and net-change inequalities are checked in [Residual.lean](lean/Residual.lean). These tests cover local steps of the argument.
