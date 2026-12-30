# A uniform allowance at minimum 12397

We explain how to continue the calculation at $K=12397$ into a short range of smaller minima while keeping the seven integer forms fixed. The same calculation bounds how much can be lost when the original moduli do not agree on their binary prefixes. No previous numerical exclusion is used as a premise. The needed scalar bounds are stronger than a yes-or-no exclusion.

## 1. What must pass in the initial comparison

Take the one-cutoff comparison at 12397 with the two marked terms of [JOINT_PARITY.md](JOINT_PARITY.md) and the recovery in [REVERSE_ORDER.md](REVERSE_ORDER.md). The old primes are those through 43. Compute the finite prices through 1,500,000 and use the extended comparison through two billion. In the trit calculation take $L_0=.219125$, surplus $\eta=.00672$, $\epsilon_0=.0011$, extension $.000145$, and odd-allowance bound $h_0=.0112/.895$. Use $\Delta=.064$, odd rate $.59$, vacancy price $.0038$ and imbalance multiplier $1/4$. The other inputs are those for 12398.

The run of [frontier.py](proofs/frontier.py) with the reverse-order option has to verify the following inequalities, including the three auxiliary forms supplying the $P_i$ in (6) of [CONTRAST_BUDGET.md](CONTRAST_BUDGET.md).

| Quantity before perturbation | Direction | Value |
|---|---|---:|
| Net deductions less mixed gap, $m_0$ | at least | .000014 |
| Contrast cap $R$ before any neighbor improvement | at most | .01134 |
| $P_1,P_2,P_3$ before the auxiliary rank charge | at least | .005730, .000679, .001720 |
| Rank fee already subtracted | at least | .000069 |
| Twice the largest marked exposure of Section 3 of the joint parity note | at most | .02 |

The lower bound on the old rank fee is deliberate. We replace it by a new upper bound. The rank exponents are $0,3,5$ on the main forms. The old maximum fifth-prime clipping rate before the parity terms is below $.07$ by the holder test in [joint_mark.py](proofs/joint_mark.py).

## 2. Loss of a small amount of coverage

For minimum $k\le K$ some of the moduli below $K$ may be removed at total expense $E$, applying [ALLOWANCE.md](ALLOWANCE.md) with the rates of the retained problem. Use the conservative row bound $\prod_{p\mid n,\ p>43}c_p/n$ also in a single trit. Keep other additional moduli as full later columns, with integrated increase at most $P$ at the original horizon. In particular they do not change the old block. Put $a=E+P$ and require $a\le.001$. The enlarged list must allow every marked copy used in the comparison. For the application with all additional later columns present this follows from the modulus threshold. The near-minimum omission in Section 5 also satisfies this property.

The preliminary mixed gap increases by at most $a$, its contrast cap by at most $2a$. This is (2) of [REUSE.md](REUSE.md) and the comparison of ordered densities in [CONTINUATION.md](CONTINUATION.md). All lower label prices use only the common list. In particular no rearrangement is applied to the difference of two cost functions. The enlarged comparison is performed first. The even deficit bound can increase from $h_0$ to
$$
                          h=h_0+a/.895 .
$$
The tail normalization is still covered by $.000145$ before the allowance for $P$, since $Q>.74$, $h<.014$ and the charge beyond two billion is less than $10^{-6}$.

### The trit forms

In the base estimate for one color the loss is at most $a$. The smaller endpoint of the two affine improvements in [PRESSURE.md](PRESSURE.md) loses at most $\epsilon_0 a$, since only the slope involving the earlier single-color bound changes. Thus the new floor
$$
                          L_0'=L_0-1.01a
$$
is valid. The combined demand loses at most
$$
               (3/2+1/.895+3\epsilon_0(1+\epsilon_0))a < 3.03a .
$$
Indeed use the unchanged price on the binary-free base and $3\max g_i/2\le1$ for the cost of the larger deficit. The last term comes from the combined normalization improvement. The upper and lower caps for clipping are still based on the original comparison as in the inheritance proof. The allowance for the growth of the nested later masses is taken exactly once. The separate loss on passing from these canonical capacities to the supplied capacities is unchanged. Leave the surplus $\eta$ fixed.

At the end of the permitted range the program checks the single-color floor is above the total old allowance on 3, and checks the old-even normalization contribution and the inequality paying the odd deficits with rate $.59$. All edge and inheritance bounds use the same old weights. The larger vacancy costs at most $3.03\cdot.0038a$. The other branch, on losing at least $\epsilon_0$ of the normalization, can lose at most $3\epsilon_0 a$. For the minimum of these two lower estimates use the larger loss.

### Other charges

* The higher-prime assignment price in [HIGHER.md](HIGHER.md) loses at most $a/128$, the largest multiplier in the maximum there.
* For the common mark at 15 the full-minus-restricted value at a nested root increases on inserting the new columns on both lists, using the same omission rule. Insert common columns by increasing differences, then insert the additional marked ones. The same argument applies to 21. The original value of each cumulative difference is still a lower bound. The loss for omitted growth of the clipping charges at 15 increases by at most $.07P$. No such new charge is needed for the nonnegative telescoped coefficients at 21.
* The binary parity calculation uses successive differences of the cumulative marked values. As in (6) of the joint parity note, an overestimate of the successive mass can only arise at its preceding endpoint. The sum of the additional deficits over all depths and supports is at most $P$. Thus $.02P$ suffices. The same extended labels are used on every edge of a marked vertex.
* The reverse-order argument keeps its original lower price on a cumulative binary-free difference. It uses neither successive differences there nor new upper amounts. Its nonnegative reserves depend on old weights and old assignment bounds. The ordinary protected profiles at 5 and 7 and the earlier upper deficit rates remain valid as in the continuation note.

## 3. A bound for the entire change

Let $R'=.01134+2a$. Starting with $z=R'$, repeat four times
$$
                     z\leftarrow R'-.005730+z^2/4 .
$$
This uses the first auxiliary contrast without any common-neighbor correction. Take the following upper bound for the main rank fee:
$$
    J(a)=z^2+\tfrac14(R'-.000679)^2
                      +\tfrac18(R'-.001720+z^2/4)^2 .
$$
All three arguments before squaring are positive and at most $R'$ on the entire interval. By the auxiliary proof the same three integer forms apply to these tests. No prescribed sign or tie order depends on $a$.

Let $D$ be the cost of any further valid deductions reserved in the enlarged comparison. The covering condition and the foregoing estimates give
$$
 \boxed{\displaystyle
        D\le b(a)=-.000014-.000069+J(a)
                      +a(1+3.03\cdot.0038+.09+1/128).
 }                                                                    \tag{1}
$$
Everything at right is increasing in $a$. A negative value excludes a cover. A positive value can bound the total price of forced disagreements, including disagreements in a dummy completion.


## 4. Charging each additional modulus

[margin_band.py](proofs/margin_band.py) factors the entire interval $[12351,12396]$. A modulus supported on the old block is charged by its reciprocal if present. A modulus with more than one rough factor, counted with multiplicity, is removed with the uniform product charge. For a modulus $n=bp$ with all factors of $b$ in the old block and a prime $p>43$, insert the individual column. The program checks
$$
                \lfloor12396/p\rfloor=b,\qquad p^3\ge12397
$$
and distinctness of the terminal primes over all such additions. Previous additions are allowed in bounding each new one. Only earlier histories whose current integer is divisible by $b$ can be affected.

The following is the calculation of [TRIADIC.md](TRIADIC.md) Section 6 with the bound on second powers stated more generally. Use uniform initial prime exponents, then independent full kernels at all subsequent primes below $p$. These dominate the propagation of the insertion as in [CONTINUATION.md](CONTINUATION.md). Put $h$ equal to the divisor count before $p$, $D$ equal to the number of current divisors strictly below $b$ and
$$
           D_2=\#\{v\mid b:\ v\le\lfloor12396/p^2\rfloor\}.
$$
An upper bound on the local load without $n$ is
$$
                     x=\frac{h}{p-1}-\frac{1+D}{p}
                                            -\frac{D_2}{p^2}.
$$
The extra one is $b$ itself. For $p\le111$ enumerate $D$ with the exact histories through $h=54$. In particular for $12395=5\cdot37\cdot67$ the forced cofactor has no 2, so only one exclusion is guaranteed in the second-power term. At larger primes use $D=0$ conservatively and the height sublaw through 1024.

Use the scalar envelope $U_0$ after $p$, with upper slope $\Lambda$, and set
$$
 B^*=\frac{p-1}{p^2}U_0(2h)
       +\frac{\Lambda h}{p^2}\left(3+\frac1{p-1}\right).
$$
With the hinge function $\phi$ of the joint continuation the cost per retained history is bounded by $\phi(x+1/p,B^*)-\phi(x,B^*)$. This uses convexity in the first argument and increasing differences between the two arguments. Charge $c_p/p$ on the remaining probability within $1/b$. The program sums with rational arithmetic and rounds each total up to a multiple of $10^{-15}$.

## 5. The first three moduli

| Row | Last prime | [Direct upper](logs/margin-band.log) | [Complementary upper](logs/margin-band-alt.log) |
|---:|---:|---:|---:|
| 12396 | 1033 | .000001772985819 | .000001772987341 |
| 12395 | 67 | .000037259917638 | .000037260014530 |
| 12394 | 6197 | .000000136383481 | .000000136383501 |

On either grid the rows 12396 and 12394 together cost less than $2\cdot10^{-6}$. If 12395 is absent we are free to omit that column in completing the list at 12394. Every required multiple of a retained column still belongs to the enlarged comparison, since no proper divisor of 12395 reaches 12394. Hence, conditional on Section 1, every cover with minimum at least 12394 must include 12395. In particular no minimum can exceed 12395. Indeed $b(.000002)\le-.0000091433242200$. This implication uses no assumption that 12395 can itself be attained.

If all three columns are present, $.000040$ suffices for the allowance, giving a positive upper budget below $.000035$. This can be used in tests on the low digits of the original rows. All such deductions have to be covered by (1). The conclusion of this note is an intermediate one if a stronger comparison is available later.

~~~sh
python3 -B proofs/frontier.py --reverse
python3 -B proofs/margin_band.py
python3 -B proofs/frontier.py --reverse --alternate
python3 -B proofs/margin_band.py --alternate
~~~

The two seven-form commands can also be run with the additional option `--dense`. The last-prime probes are independent of the matrix algorithm.
