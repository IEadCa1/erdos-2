# The first repetition, the first two exclusions and reciprocal sums

Assume that a finite distinct covering system has no modulus below 10001. Write $\mathcal B$ for the original moduli whose largest prime factor lies in $[37,30000]$ and occurs to the first power. Write $\mathcal A$ for the whole list. This note strengthens the two lower bounds in [DENSITY.md](DENSITY.md). All marks, schedules and offer cutoffs are those of that note throughout. We do not need a new bound on the price of any one actual modulus.

## 1. The common budget

Retain (2), (6) and (8) of the density note. The offer at $q$ on a modulus with smooth part $d$, selected set of earlier rough primes $A$, terminal exponent $e$ and $i,j$ selected low and high marks uses
$$
             q^{-e} f_{q,i,j}\bigl(\tau(N/d)2^{L-i-j}\bigr),
$$
where $N$ is the smooth root and $L$ the number of distinct earlier rough hits. Each mark is shared by all occurrences of its prime. We use the same rate $z=33/500$ on each reciprocal. For the restricted test only moduli in $\mathcal B$ receive offers. The scalar cost, before offers or joint savings, has excess at most $.0767903747377030$.

Let $V_B,V_A$ be the two integrated offers truncated by the available hinge, using (7) of the density note. Let $G$ be a joint saving on the remaining load valid for both tests. The payment and the original-row credit in [OLD_PACKETS.md](OLD_PACKETS.md) are $P$ and $R$. We need the two lower bounds
$$
   z\sum_{\mathcal B}\frac1m\ge V_B+G+P-(J_s-Q),\qquad
   z\sum_{\mathcal A}\frac1m\ge V_A+G+P+R-(J_s-Q).                   \tag{1}
$$
The loss already paid by $R$ is dropped in the restricted test. Each comparison uses (1) separately.

## 2. A square in the joint comparison

Use the delayed revelation of [DENSITY.md](DENSITY.md) Section 6a. The first extension through 29989 already gives the [intermediate numerical result](logs/repeated-density.log) with the original $V_B,V_A$. We explain the additional states.

A prefix records $L\le8$ hits, $j$ high marks, and a flag $r$ taking values 0, 1 or 2. Flag zero means that all the hit exponents are one. The other two flags designate exactly one exponent equal to two in the low or high group, respectively. The prime carrying that square still has only one mark. Other histories can be omitted when taking lower bounds on the joint saving or on the increase of the residual scalar cost.

Put $t=\tau(N)$. The number of eligible divisor positions before exclusions is $h=t2^L$ if $r=0$ and $3h/2$ otherwise. In Section 6a let $A$ be the sum of the first-power offers, in units of $1/q$, before exclusions on the all-first-power history. Write $A_{\alpha,\beta}$ for its summand selecting $\alpha$ low and $\beta$ high primes, including the binomial counts. When one low prime is squared add
$$
                 \sum_{\alpha,\beta}\frac{\alpha}{L-j}A_{\alpha,\beta}.
$$
Use $\beta/j$ in the high case. The denominators are positive for the flags in use. Indeed that fraction of the subsets contains the particular prime. Its second power provides one extra choice in just those subsets. It cannot create an exclusion because $37^3>10000$. Use the new height and sum in (11) of the density note. The exclusions themselves use the original first powers only.

Store $G(s)$ for the saving and $D_\sigma(s)$ for the increase of scalar cost from adjoining a hit of mark $\sigma$, for each recorded state $s$. At $r=0$ store also $D_\sigma^{[2]}(s)$ for the increase from a squared hit. The current hit must be an actual prime outside all the earlier ones. The bounds ignore its identity, but all comparisons use that same prime at every subsequent step.

For $G$ and $D_\sigma$ use the substochastic continuation
$$
  \mathcal K_u V(s)=(1-u/q)V(s)+
          \frac{u(q-1)}{q^2}\mathbb E_\gamma
                    \left[V(s+\gamma)+\mathbf1_{r=0}V(s+2\gamma)/q\right].       \tag{2}
$$
Here $\gamma$ denotes the new mark. The notation $+2\gamma$ means one hit with exponent two of that mark. The mark is revealed after the positive-exponent children have been averaged. For $D_\sigma^{[2]}$ keep only the single-hit term in the bracket. Above eight hits use zero. In each increase bound the immediate term is the lower endpoint at the state augmented with the indicated distinguished hit less the greater of the threshold and the upper endpoint without that hit, positive part times $c_q$. Apply (2) at $u=c_q$. This is exactly (12) of the density note with a larger state space. Each omitted difference is nonnegative by its monotonicity lemma.

For the lower bound $b$ on the future multiplier $B_q(U_{\rm next})$, take
$$
     b=\frac{q-1}{q^2}\mathbb E_\sigma D_\sigma(s)
       +\frac1{q^2}\max\left\{\mathbb E_\sigma D_\sigma(s),\
                              \mathbb E_\sigma D_\sigma^{[2]}(s)\right\},           \tag{3}
$$
with only the first option in the maximum for a nonzero flag. Higher exponents dominate the squared one on the same marked history. Apply (13) of that note with (2) and (3). The endpoints suffice because the branch difference with the scalar comparison is affine in the rate across the entire tested interval. No minimum is moved inside an expectation over the hidden mark.

## 3. Two different uses of the order of earlier primes

At most one earlier rough hit can enter an exclusion at the first power of the terminal prime. Such a cofactor has the form $rd$ with $d\mid N$, where $r$ is an earlier rough hit. Define $k_r=\lfloor10000/(qr)\rfloor$. For $q>270$ these numbers vanish. For $q\le270$ each such prime forms its own band in the original offer table.

**In the joint comparison** we need uniform lower and upper endpoints. The residual excluded amount at $r$ is the sum of the unoffered fractions at all $d\le k_r$ that divide $N$. At a common cutoff the high mark has the larger residual. Its excess over the low residual increases with the cutoff, since every added summand has that sign. Consequently the largest possible exclusion uses the $L$ smallest preceding rough primes and puts the high marks on the smallest of those. For the least exclusion take the $L$ largest preceding primes, with high marks on the largest. Both claims follow by pairwise exchanges. In a state with more hits than predecessors revert to the coarse bound. Such a state cannot be reached on the original product.

**In the integrated scalar payment** we use actual probabilities. Instead of always inserting $L$ copies of the restriction at 37, record the two largest values $h_1,h_2$ of $k_r$ on the active earlier hits, with zeros for missing positions. Propagate these two integers together with the counts of low and high hits and the two conditional first moments of the preceding calculation. A new hit appends the next cutoff until two have been seen. They are in decreasing order since the primes are increasing. Equation (4) of the density note and the actual offer rules are unchanged.

At a given positive $d$ the number of excluded single-hit terms is at most
$$
            u_d=\mathbf1_{L>0}\left(\mathbf1_{d\le h_1}
                                 +(L-1)\mathbf1_{d\le h_2}\right).
$$
Thus at most $u_d$ units need be removed from the slack for these terms. In the offered amount remove the larger low-mark fractions first, up to the available $L-j$ copies, then the high-mark ones. This overestimates the excluded offers even if all earlier labels were selected adversarially. The two upper exclusions need not be attained simultaneously. For a large smooth root handled only by its exponent pattern, use the same upper count for both subtractions, with the divisor counts maximized as in the earlier proof.

## 4. Additional payment when exactly one prime repeats

Work in units of $1/q$ with marks and identities fixed and the earlier rough exponents temporarily clamped to one. Let $T$ lower-bound the full slack $q(X_q-\delta_q)$ and $A_1$ the first-power offers after exclusions. Use a lower bound for $A_1$ throughout. If a particular earlier hit repeats, one additional power introduces at least $h/2$ new units in the full load without exclusions. Its additional first-power offer $w$ is the fraction computed from the marked subset sums in Section 2 and $0\le w\le h/2$. No independence between different selected subsets is required.

For $T>0$ the previous calculation retained all the additional first-power offers from changing one selected exponent at a time. Suppose precisely this one earlier hit has exponent at least two. The increase in available room beyond those offers is at least $h/2-w$. Consequently the additional amount beyond the previous calculation is at least
$$
       \min\{(A_1-T)_+,h/2-w\}\quad(T>0),\qquad
       \min\{A_1+w,(T+h/2)_+\}\quad(T\le0).                            \tag{4}
$$
For the total calculation the previous upper choice of payable offers includes the higher terminal powers as well. Replacing the lower bound $A_1$ in the first term by this larger lower bound can only increase the correction. Formula (4) therefore holds for both. For $T\le0$ the previous count paid nothing. If the repeated hit has exponent above two, the further copies add at least as much room as those of their first-power offers already counted.

Given an earlier hit at $r$, the probability of exponent at least two is $1/r$. Conditional on the hit identities and marks, the probability that this is the unique repeated hit is
$$
                 \frac1{r-1}\prod_{s\ {\rm hit}}(1-1/s).
$$
The product is at least its value on the $L$ smallest rough primes. The extra $1/(r-1)$ uses precisely the two first moments propagated in the offer table. Only these disjoint events supply the additional amount in (4).

## 5. Verification

The first calculation combines the original [density.cpp](proofs/density.cpp) with [density_powers.cpp](proofs/density_powers.cpp). In the refined test [short_history.py](proofs/short_history.py) and [density_short.cpp](proofs/density_short.cpp) implement the two leading exclusions and (4), and [density_sorted.cpp](proofs/density_sorted.cpp) uses the ordering argument in the joint bound. The controlled transition order, direction of rounding and the distinction between the two sums are common to both versions. The new receipt in the integrated payment never enters the joint saving.

~~~sh
python3 -B proofs/repeated_density.py
python3 -B proofs/repeated_density.py --refined
~~~

Both commands reconstruct all prices and the full initial comparison. There are 48,366 smooth roots in the new joint calculation through the first 3,234 rough primes. Beyond 10000 the multiset of all exponents gives 492 classes. Beyond 1000 the exponents at 2, 3, 5 and 7 must still be distinguished, leaving 6198 classes. Smaller stages are evaluated on the individual roots.

| Quantity | [One square](logs/repeated-density.log) | [Two leading exclusions and the extra payment](logs/density-refined.log) |
|---|---:|---:|
| $2^{60}V_B$ lower | 276787719313232475 | 281707483419047023 |
| $2^{60}V_A$ lower | 286322986717913408 | 291444520316288862 |
| $2^{60}G$ lower | 11852638046340778 | 12085637148409947 |
| Restricted sum lower | 2.6349583496780317 | 2.7026751625785275 |
| Full sum lower | 2.9484340074550017 | 3.0188024436545985 |

Thus the full reciprocal sum must **exceed 3.0188**. It must **exceed 2.7026** even when restricted to $\mathcal B$. Either a full sum at most $3.0188$ or a restricted sum at most $2.7026$ suffices for least modulus at most 10000. The bounds do not assume an upper limit on the number of rows.

[repeat_tests.py](proofs/repeat_tests.py) compares the first two cutoffs and their moments with explicit enumeration, verifies the two sign orders by exchange, tests the correction for one repeated prime and checks the accounting of new marked subsets. See [these tests](logs/repeat-tests.log).
