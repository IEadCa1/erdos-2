# Counting actual moduli at the cutoff 10001

Assume every modulus of a finite distinct covering is at least $K=10001$. In this note the **smooth part** $d$ uses all prime powers at primes up to 31 and the **rough part** $m$ is the complementary factor. The following statements concern rows of the original covering. They do not count projected copies.

| Condition on the rough part | Required moduli with $d\le10^{13}$ | Required different rough parts, without a limit on $d$ |
|---|---:|---:|
| Squarefree, 3–19 primes in $[37,749993]$ | 5,072,278,852,882 | 2,573,390,350 |
| Squarefree, 4–19 primes in $[37,749993]$ | 3,311,877,781,701 | 2,248,704,698 |

The second row is a subset of the first. The two columns use separate tests. These bounds do not give an upper restriction on the size of a finite covering.

## 1. Apply the two-coordinate calculation before completing the list

Start with the joint comparison on the actual list, then upper-bound it by the scalar version through $L=1500000$. Its rates are the original ones in the archived parameter table with the numerator adjustments in [census.py](proofs/census.py). They have denominator $10^6$ through 239999. As in the main paper the upper tail $U_\infty$ uses the ordinary initial weights, and is charged in the actual normalization by at most $(1+h/Q)U_\infty$.

In [MIXED.md](MIXED.md), use the **actual** later columns, with depth threshold three in Section 3. Drop all nonnegative overlaps in Section 4. Write
$$
 H_T=\sum_{i:S_i\cap T=\varnothing}q_i B_{Ti},\qquad
 \omega(T)=K_T-2H_T,\qquad \omega(T\cup\{2\})=K_T
$$
for odd supports $T$, where the $q_i$ are the full allowances. Both weights are positive and at most one. The scalar comparison before the price subtraction has the expression
$$
 Z_*+\sum_T K_Tp_T=\sum_T\left[(K_T-H_T)A_T+K_Tp_T\right].
$$
In the odd-root notation of Section 8 of the paper, $A_T+p_T$ is the full geometric average over binary depths at this support, of which $A_T/2$ is the binary miss term. The last expression is therefore the expectation with weight $\omega$. No signed label certificate is needed in this application. The old coefficients are nonnegative, since even after completion $\max_i g_i\le0.1311855294053613$ and $\max_i g_i+U_\infty/Q<1$. Only the base contributions $A_T$ need to be bounded for this check.

Let $N$ now include the whole initial block, including 2. Take independent geometric depths there. For $37\le r<p$ take independent later depths with $\Pr(T_r\ge j)=c_r/r^j$ for $j\ge1$. Put $H=N\prod r^{T_r}$. Write $Y_p$ for the sum of $p^{-b}$ over $a\mid H,b\ge1$ with $ap^b$ in the actual list. For $X_p$ use every $ap^b\ge K$. Distinctness gives $Y_p\le X_p$. The scalar recursion has a kernel independent of the list, so
$$
 Q\le U_\infty+\sum_{37\le p\le L} c_p\mathbb E[\omega(\mathrm{supp}\,N)(Y_p-\delta_p)_+]
 \le J_s:=U_\infty+\sum_{37\le p\le L} c_p\mathbb E[\omega(\mathrm{supp}\,N)(X_p-\delta_p)_+].
$$
The integer calculation in [count_base.py](proofs/count_base.py) gives $J_s-Q\le0.1046343944693904$.

## 2. A payment per selected occurrence

Take a stage $37\le p\le749993$. Let $\ell$ be the number of earlier rough primes with positive depth and $t=\tau(N)$. Use each smooth divisor $d\mid N$, each $j$-subset of those $\ell$ primes, and $p$ itself. All $j\ge2$ give eligible moduli since $37^3>K$. A selected column has weight one in $pX_p$. Define
$$
 C_{\ell j}=\binom\ell j,\quad S_{\ell j}=\sum_{i=0}^j C_{\ell i},\quad
 T_p^*=p\delta_p+\lfloor10000/p\rfloor+\mathbf1_{p\le100}.
$$
First powers alone yield $p(X_p-\delta_p)\ge t2^\ell-T_p^*$. For each column of degree $j$ among the earlier primes use a fraction at most
$$
 \theta_{\ell j}(t,T_p^*)=\min\{1,\max\{0,(S_{\ell j}-T_p^*/t)/C_{\ell j}\}\}.
$$
This fills the highest degrees first, since $tC_{\ell j}\theta$ is the difference between $(t S_{\ell j}-T_p^*)_+$ and $(t S_{\ell,j-1}-T_p^*)_+$. The sum over any missing subset is at most both $p(X_p-\delta_p)_+$ and $p(X_p-Y_p)$. Hence it cannot exceed $p((X_p-\delta_p)_+-(Y_p-\delta_p)_+)$. Multiply by $\omega c_p/p$ and integrate.

If the total integrated charge on the candidates is $V$ and any single original object has integrated charge at most $\lambda_0$, then
$$
                       V-(J_s-Q)\le\lambda_0 n.\tag{1}
$$
Here $n$ counts the original objects that actually occur. An object can be an individual modulus or the whole family with one specified rough part. In either case the object has a unique largest prime and is charged at just that stage.

## 3. Four cofactor laws

To count individual rows, keep $N\le10^{13}$ and $\ell\le18$. For a fixed $d$ and a fixed selected rough part, the activation probability times $c_p/p$ is $1/D$, where $D=d\prod_{r\mid m}(r/c_r)$. Given activation, $N_0=N/d$ again has its original geometric law. If $G$ consists of those primes among 2 and 3 dividing $d$ and $b_r=v_r(N_0)$, then
$$
 \tau(N)\le\tau(d)\tau(N_0)\prod_{r\in G}
             \frac{b_r+2}{2(b_r+1)}.\tag{2}
$$
Indeed each shared prime with $a=v_r(d)\ge1$ contributes the ratio $1+b_r/(a+1)\le1+b_r/2$ on top of $\tau(d)$. This is strictly more informative than multiplying both divisor counts when there is a shared prime. Both the divisor and its cofactor are treated using their actual exponents in the finite tables.

Round $\tau(d)$ upwards to the first eligible $u$ in the fixed list of 55 integers in [census.py](proofs/census.py). Replace the unforced rough hits by a fresh count $Z$ including all rough primes through the end of the current band. This dominates them by coupling, because it may include the forced primes again. Use the lower band threshold $T_-$ to find an upper bound $U_{G,j,u}$ on the expectation of $\theta_{Z+j,j}$ applied to the right side of (2) with $u$ for $\tau(d)$. The function increases weakly with both the count and the number of hits. For the latter, when the old value is positive, increasing $\ell$ raises the available lower-degree subtotal and increases the denominator of the remaining shortfall. The weight $\omega$ is at most one.

Take $\lambda_0=2^{-49}$, lower logarithm bins $v=\lfloor32\log_2d\rfloor$, $b_r=\lfloor128\log_2(r/c_r)\rfloor$ and $D_-=2^{\min(6272,4v+\sum b_r)/128}\le D$. The log-bin $b_r$ here is unrelated to the exponent in (2). Use the upper band threshold $T_+$ and pay
$$
 \theta_{\ell j}(t,T_+)\min(b_j,\lambda_0 D_-/U_{G,j,u}).
$$
In bands beginning at most at 270, use $b_j=1-2^{1-j}$ and round $2^{60}U_{G,j,u}$ up to a multiple of $2^{j-1}$. This makes the saturation test integral. In later bands take $b_j=1$. For every band beginning at most at 2000, first raise the source bound to at least $1/16$. The integrated price of each row is at most $\lambda_0$. The integer computation in [census.cpp](proofs/census.cpp) gives $V\ge120725430205977137/2^{60}$ for $j\ge2$, and $V\ge117120128812199419/2^{60}$ for $j\ge3$. The final row counts combine these prices with the additional loss in Section 5.

## 4. A whole rough part at once

For a fixed rough part take all $t$ smooth divisors at each activation. One group can be paid $t\theta_{\ell j}(t,T_+)$, then thinned using the rough-only activation factor, the fresh rough count and the upper bound on $\mathbb E[\omega t\theta_{Z+j,j}(t,T_-)]$. Charge the entire group if any of its rows occurs. Here $N$ need not be bounded. Take $\lambda_1=2^{-38}$. Use the same $b_j$ rule with the rough-part bands and a source floor of $1/2$ in bands starting at most at 2000. The bins have denominator 128 with a final index of $41\cdot128$. The two total prices are at least $0.1055782861486684$ and $0.1043970866305158$. Appendix A3 of the paper and [rough.cpp](proofs/rough.cpp) give the separate convolution. No conditional independence between different divisors in the same group is needed.

## 5. A further loss on the same actual list

The local budget yields (1) for any thinning. For the specified prices we use [RESIDUAL.md](RESIDUAL.md) to prove a stronger inequality. Keep every number of rough hits in the analytic price rule, with $2\le j\le18$. Only the lower sum for $V$ drops histories with more than 18 hits. In the test for at least four rough factors we also omit $j=2$. Omitting those tickets leaves the same lower bounds on the net increase in Section 4 of the residual note.

Write $B$ for a lower bound on the additional joint loss after the tickets of the missing objects have already been deducted. Use
$$
                 n\ge\left\lceil\frac{V+B-(J_s-Q)}{\lambda}\right\rceil.
$$
The lower bounds on $B$ are $10297840389999795/2^{60}$ for individual moduli and $9705348420090357/2^{60}$ for rough parts. The remaining gaps before subtracting $V$ are at most $0.0957024417311930$ and $0.0962163465959579$, respectively. The printed counts use the full rational values. With at most five trillion eligible individual rows the upper endpoint is at most $0.9998716069653403$. Coverage requires at least one.

## 6. Reproduction

Run `python3 -B proofs/census.py` and `python3 -B proofs/rough.py`. The former uses about 4.1 GB for the two large smooth tables. Both use directed integer arithmetic, including the logarithm bins constructed by comparing integer powers. The small test in [local_tests.py](proofs/local_tests.py) checks the source caps for all four cofactor types and the subset recursion against a direct sum on seven primes.
