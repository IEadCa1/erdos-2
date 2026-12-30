# Erase a later prime before taking the conditional probabilities

Let a finite distinct system cover all integers and suppose its minimum modulus is at least 10,001. We study the **original** classes, before any projection or renaming. For $p>31$ remove every modulus divisible by $p$. Use only the retained rows to choose the distortion kernels at every later prime. Let $F$ be the set missed by the retained system. The probability law and $F$ are independent of the deleted coordinate at $p$.

## 1. Omit one prime in a finite table

Use the initial primes $P$ through 31. In the later recursion skip $p$ entirely. At its stage there would be no columns involving $p$, so its continuation increment and pure count would both vanish. In the finite programs we read its distortion parameter to keep the other parameters in place but omit the prime from the list of transitions. All other rates and cutoffs stay unchanged. The ordinary tables include the geometric laws on the original old roots. Nothing is multiplied by a new geometric factor at the missing prime.

This is implemented in [axis_prices.py](proofs/axis_prices.py) using the same two finite programs as in the paper. The range of possible short divisors and signatures still uses the full set of small primes. A bit for an omitted prime will never be activated. The estimate on the sum of possible linear exclusions still holds since the set of prime indices is a subset. All occurrences of the pure counts, the later adjustment, the geometric products and the initial exclusion coefficients use the list after omission.

For $37\le p\le61$ use the basic comparison, at scale $\lambda=Q_P/s_P$ for the retained old list. The old list has not changed. For the range beyond $239999$ we can allow the extra prime in the scalar upper model. Its positive multipliers, if present, can only increase the scalar tail. Thus the verified ordinary bound $T=0.001219$ applies. Write $J_p$ for the changed finite upper integral. We obtain
$$
                        \lambda\Pr(F)>H_p:=Q_P-J_p-T .                \tag{1}
$$
This follows by subtracting the upper estimate of later hits from the scaled old survival $Q_P$. Completing the later columns is used only in that upper estimate. The law of the original missed set has no artificial $p$-columns.

## 2. One price per original modulus

For each residue modulo $p$ the scaled mass in (1) on that residue is exactly $1/p$ of the total. For an original modulus $pt$ the relevant row has scaled probability at most $w(t)/p$ with
$$
               w(t)=\frac{Q_{P\setminus\operatorname{supp}_P(t)}}{t}
                       \prod_{\substack{r\mid t,\ r>31\\r\ne p}}c_r.
$$
Indeed keep old avoidance only off the prescribed coordinates. Use the bound on each conditional prime-power density and the uniform law at $p$. This also covers repeated factors of $p$, whose higher digits still cost the uniform probabilities. The product uses each other prime once.

For $t\le30000$ enumerate the exact value and round it upwards to a multiple of $10^{-16}$. For $t>30000$ a common upper bound before rounding is
$$
             L=\max\left\{\frac{2.1^2}{30000},
                       \frac{2.1^3}{37\cdot41\cdot43}\right\}.
$$
All rates are below 2.1. With at most two other primes the first expression suffices. Every further prime after the first three costs a factor at most $2.1/47$. This bound uses no restriction on the final prime factors of the deleted rows.

Take $N(x)$ to be the smallest number of prices needed for a sum strictly above $x$. Use the larger prices in descending order, once per $t$, then allow unlimited copies of the rounded $L$. Distinctness of the original moduli gives at least $N(H_p)$ rows in **each** residue and at least $\max(pN(H_p),N(p H_p))$ in total.

A joint version also follows. Choose two different first digits and a translation that maps the first to the second, preserving all other prime axes. A missed point in the first digit and its translate need a pair of deleted rows. The event and measure are invariant under the translation. As in Section 3 of [CHAINS.md](CHAINS.md), a vertex cover in the resulting bipartite graph has size at least $N(H_p)$, giving that many disjoint compatible pairs. This statement is for each fixed pair of digits and each fixed admissible translation separately.

## 3. Allow some multiples, excluding only a product

Now erase only the rows divisible by $2^j p$. The old list still has not changed. The later labels at $p$ need not be uniform in the retained distortion law. At an old root with binary exponent $e$ let
$$
                             u_e=\min(1,j/(e+1)).
$$
We claim that the required unweighted value at that root is at most
$$
                      (1-u_e)V_{\rm omit}+u_e V_{\rm full}.          \tag{2}
$$
The full list includes every eligible later column, and the omitted one drops all columns with a factor $p$.

For a fixed remaining modulus divisible by $p$ and a fixed odd divisor of the root, the allowed binary exponents for meeting the threshold form a final segment of $0,\ldots,e$. Among such a segment the proportion strictly below $j$ is at most $u_e$. Thus the input vector is dominated by the same convex combination of the two input vectors. The full input dominates the omitted input componentwise. By increasing differences the continuation is convex along this nonnegative direction. Indeed its equal-length secant increments along the line are nondecreasing. This proves (2). The same argument works on every finite truncation.

For a general old divisor $b$, the fraction of divisors of $R$ not divisible by $b$ is $1-\tau(R/b)/\tau(R)$ when $b\mid R$ and one otherwise. This fraction still gives a valid chord in (2) for deletion of multiples of $bp$. To see this, sample a uniform divisor of $R$. The exponents are independent uniforms. The indicators of meeting the threshold and of divisibility by $b$ are both increasing. Their covariance is nonnegative, first in one variable by averaging the product of two differences over two copies, then in several variables by conditioning on the last one and using induction. This proves the fraction bound on each remaining modulus.

For $j=1$ evaluate (2) on the two sets of finite tables. Retain exponents through 28. Beyond them $u_{29}$ is an upper bound on $u_e$. Apply it to the two first-moment bounds, using the fact that the exact full value is at least the exact omitted value. Use $T$ again for the infinite tail. Deleted row prices now include $c_p$ and only even $t$ are eligible. This proves quantitative tests for multiples of 74 and 82.

## 4. A first-bit argument for an omitted 67

For $p=67$ use the two-coordinate comparison with its own normalization $Q_O/s_O$. Use the adjusted schedule [omit73.txt](proofs/omit73.txt) throughout this test and omit 67, retaining 73. Recompute the scalar tail with 67 omitted also from the multipliers below $239999$. The common upper bound is $0.001224$. Allow a scaled uncovered mass $\beta=0.0011$, which adds $\beta$ to the gap and $2\beta$ to the contrast cap. Use this tail throughout the signed and integrated tests. Both finite programs now require an upper and a lower array. All three binary depth groups and the deeper group, the adjusted first-bit test and the scalar and assignment transfers run at the new masses. All reserves start at zero. There is no use of any positive-semidefinite certificate in this test.

Apply (1)–(4) of [NEIGHBORS.md](NEIGHBORS.md) to the ordinary parity cross prices. This gives a lower bound on
$$
                  P_0=\sum_{ij}\eta_i m_{ij}(1+s_i t_j).
$$
Here $s_i$ is a signed mean of a partially filled old law, $t_j$ a later one and $m_{ij}$ half the price of a parity agreement. In this application $P_0$ can be charged **directly** to the integrated inequality by leaving the entire binary payment unused elsewhere. Indeed
$$
 \eta_i m_{ij}(1+s_i t_j)=
     \eta_i m_{ij}(a_i+s_i t_j)+\eta_i m_{ij}(1-a_i).
$$
The first term fits the parity agreement, since it is nonnegative and $\eta_i\le1$. The sum of the second terms at $i$ is at most the old deficit payment, by $\eta_i L_i\le C_i-L_i\le c_i q_i$. All old-old terms are dropped here. Add only the separate transfers at the odd primes. The sum exceeds the recomputed mixed gap. This gives scaled mass greater than $0.0011$ for the points missed by the 67-free rows.

If the absence of a prime is impossible, every first digit at that prime must appear on a multiple. Otherwise restrict the putative cover to the unused digit. Only prime-free rows remain, and they must cover every other coordinate by the CRT. They would give a cover with the prime absent and the same threshold.

~~~sh
python3 -B proofs/axis_prices.py
python3 -B proofs/axis_prices.py --alternate
~~~


## 5. A test at 73 with a nonzero allowance

Remove all multiples of 73, allowing all other primes. Use the initial block through 31, the rates [omit73.txt](proofs/omit73.txt), binary depth three and [omit73.txt.gz](proofs/omit73.txt.gz). Skip 73 in the finite kernels and in the scalar tail product. With $\lambda=Q_O/s_O$ the charge for a missed set may be included exactly as in [ALLOWANCE.md](ALLOWANCE.md). The allowance is $0.000883$ on the integrated mass and twice this on every contrast. No restriction on the number of primes or on the last prime is made. All the original signs and capacities are recomputed on the reduced list.

The direct and complementary upper endpoints including the allowance are $0.9999946531279556$ and $0.9999972384645852$. Hence the 73-free rows alone leave scaled mass strictly above $0.00085$. This is also true for any list of such distinct rows with the stated minimum even if it never came from a cover. In that formulation take the missed set as the extra submeasure. The law uses only the retained rows.

## 6. Two projections with exceptions

Let $p=67$ or 71 and first discard the $p$-multiples. Restrict the old 73-axis to an injection of $p$ symbols into its 73 symbols independently at each depth. Read this restriction on a new $p$-axis. A nonempty inverse image of a modulus $73^e d$, with $(d,73p)=1$, now has modulus $p^e d$. For other rows the modulus is unchanged. There are no collisions of moduli. The original $p$-axis, if needed for lifting, is kept separately and independently.

An exception satisfies $p^e d\le10000<73^e d$. Enumerate these possibilities and price them at their **image** modulus by [allowance.py](proofs/allowance.py) with the modified schedule and 73 missing. The upper price is the off-support odd bound times the product of the rates of the distinct later factors divided by the modulus. The remaining regular rows determine the law. The exceptional rows need not have been used to choose it. At the first digit leave out the labels of the $73-p$ costliest exceptions. Fewer distinct forbidden values suffice if some labels agree or some rows are absent. The other injections are arbitrary.

| New prime | Possible exceptions | Still charged at most | Scaled mass upper |
|---:|---:|---:|---:|
| 67 | 13 | 7 | .0008479863306955 |
| 71 | 4 | 2 | .0002376038580730 |

At 71 the total price even for all four exceptions is below $.00085$, as the program checks. This permits a different choice of forbidden labels in the singleton test. The usual choice leaves scaled missed mass greater than $.000645$ after the still charged exceptions are put back. The first projection also excludes absence of 67 independently of Section 4.

The tests are [prime_pair.py](proofs/prime_pair.py) and the [direct](logs/prime-pair.log), [complementary](logs/prime-pair-alt.log), [dense](logs/prime-pair-dense.log) and [complementary dense](logs/prime-pair-alt-dense.log) runs. See [INCIDENCE.md](INCIDENCE.md) for the actual row counts.
