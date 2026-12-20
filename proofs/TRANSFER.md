# The transfer deficit: a finite problem for a pointwise comparison

**This is a reduction and a counterexample to an invalid shortcut. It does not prove the unrestricted bound 10000.** Fix $K=10001$. Allow a choice between just two rates, 1 and 2, after the prefix columns have been nested. On the full input, with the quadratic terminal below, the resulting numerical functional $J_{\min}$ satisfies
$$
      J_{\min}\le685213994481867/2^{50}
      \le0.6085922827753150,\qquad
      Q-J_{\min}>0.2039. \tag{1}
$$
A local covering example attains a spurious value $607/1147$ when one ignores the transfer problem. We give an explicit **signed** necessary inequality retaining that problem. In particular a hypothetical distinct cover at 10001 must produce transfer errors totalling more than $0.2039$ in the normalization of (7). The full list can be cut at prime 239999. All primes above that cutoff are handled by a valid terminal.

This note uses [UPPER.md](UPPER.md) §§1–2,6 for the initial weights, distortion, and the elementary prime tail. See [BARRIER.md](BARRIER.md) §§7–11 for the distinction between valid feedback on the real fibre and numerical state choices after nesting.

## 1. Terminal and backward rule

Use $R=239999$. After fixing the actual coordinates through $R$, remove incompatible rows. Each remaining later row has modulus $m>1$ made of primes above $R$, with multiplicities $u_m$ inherited from the projection. For the terminal take the scalar square bound
$$
 U_{\rm end}(u)=\sum_{q>R} E\left[\left(\sum_{e\ge1}
       \sum_{\substack{a\mid Z_{<q}}}u_{aq^e}/q^e\right)^2\right],
 \qquad \Pr(v_r(Z_{<q})\ge j)=2/r^j \quad(R<r<q,\ j\ge1).
$$
The exponents are independent. Only actual remaining moduli are needed here. This terminal is increasing and directionally convex. If a previously uncovered prefix has all extensions covered by these later rows, its terminal is at least one. Indeed use fixed $c=2$ after $R$, apply the scalar comparison to the actual list and bound $(2a-1)_+\le a^2$. Alternatively the square is a finite sum over ordered pairs of rows with the joint indicator evaluated by their least common multiple.

At each prime $37\le p\le R$ write $a$ for the sum of the lengths of the currently active pure powers of $p$ in the projected list. For later columns use nested hits of depth $e$, with next value $V_e$ and
$$
 B=\sum_{e\ge1}\frac{p-1}{p^{e+1}}(V_e-V_0).
$$
Compute
$$
 \begin{aligned}
 U_p&=V_0+\psi(a,B),\\
 \psi(a,B)&=\min\left(a+B,\ 
       \begin{cases} B/(1-a)& a<1/2,\\ 2(a+B)-1 &a\ge1/2 .
       \end{cases}\right) . \tag{2}
 \end{aligned}
$$
This is the smaller of the two joint expressions with $c=1,2$. Indeed when $a<1/2$ and $a+B>1$ the uniform line is already the smaller choice. For a fixed load both of the original joint formulas are nondecreasing in every $V_e$ because their kernels have nonnegative coefficients; their minimum is too. Each is nondecreasing in $a$ when $B\ge0$. By induction $U$ is increasing in active inputs and $V_e$ is increasing in $e$. At fixed $a$, $\psi$ is nondecreasing and 2-Lipschitz in $B$. Increasing differences, however, can fail.

Take $J_{\min}=\widetilde E U_{37}$ with all allowable later moduli completed and the eleven initial primes nested as in UPPER.md. In (7) this full input bounds the smaller nested list of actual rows by monotonicity.

## 2. A sharp one-layer failure of naive transfer

Let $r<p$ be distinct odd primes and $m=(p-1)/2$. On the product modulo $r,p$ take $m$ rows specifying the first $m$ residues modulo $p$. For every residue modulo $r$, use $p-m$ rows specifying it and the remaining residues modulo $p$. This is a partition. The load is identically 1 at the last layer. If all the $r$ labels are aligned before taking the pointwise minimum, there are $r-1$ branches of load $m/p$ and one of load $(m+r(p-m))/p$. The last-layer price is
$$
          h(a)=\psi(a,0)=\min(a,(2a-1)_+).
$$
The resulting mean is $1-m/p+m/(rp)$, strictly below 1. At $r=31,p=37$ it is $607/1147$.

This is a real projection of a finite distinct integer cover. For the 607 projected rows choose distinct exponents $e=9,\ldots,615$. Lift each modulus by $2^e$, adding residue 0 on that factor. Complete the other old branches by $2^{j-1}\bmod 2^j$ for $1\le j\le615$. Every point with smaller binary valuation is covered by this chain; the others see the displayed partition. The lifted rows have distinct moduli above 10000. The whole cover has minimum **2**, so it only disproves the local transfer rule.

The infimum $1/2$ in this one-layer test is sharp. On a uniform old product preserving individual projected masses, every true cover has mean load at least 1 and nesting preserves that mean. Since $h(a)\ge a-1/2$, the nested value is at least $1/2$. The example tends to $1/2$ as $r,p$ tend to infinity. The failure can be large even when every original modulus is distinct.

## 3. A deficit along an actual path

Keep the actual rows for this argument. At a true prefix, write $U=U_p$ as computed by (2) from its active projections. Stop when $U\ge1$. Otherwise $a<1$ and $V_0\le U<1$. The fraction $\alpha\le a$ covered on the current fibre leaves good digits of positive measure. For a digit $x$ let $U'(x)$ be the next comparison evaluated on its actual child. It includes the base columns, hence $U'(x)\ge V_0$. Define
$$
 b=E_x\left[\mathbf1_{\rm good}\{\min(1,U'(x))-V_0\}\right],
 \qquad e_p=\frac b{1-\alpha}-\psi(a,B). \tag{3}
$$
The expectation uses the uniform fibre. Choose any good child whose capped value is at most the mean over good children. Its change in capped price is at most $e_p$, with the sign retained. A minimum child is one such choice.

For $0\le b\le1-\alpha$, inspection of (2) gives $b/(1-\alpha)\le\psi(\alpha,b)$. In the upper half of the load interval the difference from the second line is $(2\alpha-1)(1-b/(1-\alpha))\ge0$. Thus
$$
 e_p\le \psi(a,b)-\psi(a,B)\le2(b-B)_+. \tag{4}
$$
In particular positive error requires a uniform rearrangement loss exceeding **two** deductions. The exact identity is
$$
 b-B=\underbrace{E_xU'(x)-(V_0+B)}_{\text{real minus nested}}
    -E_x[\mathbf1_{\rm bad}(U'(x)-V_0)]
    -E_x[\mathbf1_{\rm good}(U'(x)-1)_+] . \tag{5}
$$
The bad digits and the excess above one on good digits are distinct sources of savings.

If a cover exists, a path formed in this way starting outside the initial covered set must stop at price at least one, by the terminal property. Thus $1\le U_{\rm start}+\sum e_p$ on each such path. A start already at price at least one gives an empty sum. This argument involves only actual fibres and needs no convex rearrangement for (2).

## 4. The signed initial transfer

Use exactly the notation $R_J,s_J,Q_J,W$ from UPPER.md §2. For a uniform point in the uncovered initial set $R_P$, choose a point minimizing the actual $U_{37}$ on $R_P$. Such a minimum exists on the finite product of the relevant prefix digits. The initial law has $s_P\ge Q>0$. Write $\gamma=Q/s_P$.

Use the usual hybrid replacements in descending prime order. At prime $j$, fix the remaining actual coordinates other than $j$ and the nested larger coordinates. If $T$ is the support of the latter, set $J=P\setminus T$, $q=\Pr(R_J\mid x_{\ne j})$ and $q'=\mathbf1_{R_{J-j}}$. In this context $F(x_j)$ is the current initial comparison on the actual $j$-coordinate, $F_0$ is its base without $j$-dependent columns and $F_{\rm nest}$ is the same comparison with $j$ nested. Define
$$
 D_0=\gamma\sum_{j\in P} E_{\rm hybrid}\left[
       q'\left(E_{x_j} F(x_j)-E_{\rm geom} F_{\rm nest}\right)\right]. \tag{6}
$$
The outer expectation is over the fixed coordinates described above. Already nested larger primes have independent geometric depths. All remaining smaller actual coordinates are uniform. The error is signed.

Since $F(x_j)\ge F_0$ and $\mathbf1_{R_J}\le q'$, the conditional restricted expectation is at most
$$
 qF_0+q'(E_{\rm geom}F_{\rm nest}-F_0)
       +q'(E_{x_j}F-E_{\rm geom}F_{\rm nest}).
$$
The first two terms are the original hybrid expression. The penalty $(q'-q)F_0/j$ can be lowered using only monotonicity, and the telescoped coefficients multiplying the surviving-set probabilities are nonnegative for the same reason. Thus the signed terms in (6) replace exactly the use of increasing differences in that step. The ratio argument of UPPER.md §2 gives $Q U_{\rm start}\le J_{\min}+D_0$. This uses the minimum on $R_P$, bounded by its conditional mean. No mod-four deduction is used.

Combining with the path calculation proves the proposed necessary condition:
$$
           \boxed{D_0+Q\sum_{\rm path} e_p\ \ge Q-J_{\min}>0.2039 .} \tag{7}
$$
It holds for every path defined in §3 starting from a minimum initial point. A sufficient way to rule out a hypothetical cover would be to show that for at least one such path the left side is at most $0.2039$. One may use (4) to relax the later terms. This additional upper estimate is **open here**. Equation (7) preserves the signs of the actual changes and isolates the role of the residue choices.

For any single uniform replacement the difference in (5) or (6) can also be written as a sum of explicit marginal differences. Sort the restricted columns by increasing prefix depth $d_i$. Conditional on column $i$ hitting, its earlier active columns are exactly the compatible earlier prefixes, a set $C_i$. If $\partial_i F(S)$ is the increment at a set $S$ of earlier columns, the difference is
$$
 \sum_i p^{-d_i}\left(\partial_i F(C_i)-\partial_i F(\{1,\ldots,i-1\})\right).
$$
This identifies which incompatibilities matter to a proposed replacement argument.

## 5. Upper certificate for the numerical benchmark

The sole purpose of **python replay.py pointwise** is to verify (1). This program proves no noncoverage conclusion. The companion **python replay.py local** checks the explicit counterexample including a direct enumeration of the 1147 points.

For a completely nested past of divisor count $h$, the terminal is majorized by $K h^2$. Indeed the second-moment multiplier at rate 2 is $1+2(3p-1)/(p-1)^2$. For $p>10^7$ this is at most $1+6.001/p$. With $N=664579$ use the same prime-index bound as UPPER.md §6, $p_j-1>13j$. Hence
$$
  \sum_{j>N}(p_j-1)^{-2}(j/N)^{6.001/13}
      \le\frac1{13(13-6.001)N}.
$$
Back to 239999 update $K\gets K+ (1+2K(3p-1))/(p-1)^2$ at scale $2^{90}$, rounded up. This gives $K\le0.0000005660375472$.

A simple global fallback for omitted high counts is $L h+Z h^2$. Starting with $L=0,Z=K$ and using the available choice $c=1$, update $L\gets L+(1+L)/(p-1)$ and $Z\gets Z(1+(3p-1)/(p-1)^2)$, upwards at scale $2^{60}$. On a positive hit the divisor multiplier $d$ has conditional probability $(p-1)/p^{d-1}$ for $d\ge2$. Conditional on $d\ge r$ its first two moments are $r+1/(p-1)$ and $r^2+2r/(p-1)+(p+1)/(p-1)^2$. This handles an entire remainder at a time.

For $500<p\le R$ ignore all exclusions and use $a=h/(p-1)$. The ideal value is increasing in $h$, so round each future grid argument up. Use unit steps below 2048, then double step sizes on dyadic intervals, ending at 262144. Use the fallback beyond the last point and on $d\ge5$. Through 499 retain up to nine factors 2 and two factors 3. Use the fallback when exceeding those counts or when $d\ge4$. Through the entire recursion use (2) with upper continuations. The hit average minus the miss may be replaced by its positive part if necessary. This is safe because the state function is nondecreasing separately in the continuations and because raising the hit component cannot hurt.

On initial smooth $n\le10^7$ keep $D_{\lfloor10000/p\rfloor}(n)/p+D_{\lfloor10000/p^2\rfloor}(n)/p^2$ in the early load, ignoring all cross exclusions. For $10^7<n\le10^{12}$ ignore all exclusions and group by the divisor count. On the remaining initial mass pay the fallback using the full weighted first and second moments minus lower retained moments. Conditional on an old prime $p$ being present, its first two divisor multipliers have moments $(2p-1)/(p-1)$ and $(4p^2-3p+1)/(p-1)^2$. The program brackets initial masses at $2^{50}$, continuation values upwards at $2^{30}$ and uses signed 128-bit arithmetic with overflow traps. The three upper contributions at scale $2^{50}$ are 587447761227256, 97172023578835 and 594209675776. Their sum gives (1). All comparison and transfer arguments in this draft remain subject to independent mathematical review.
