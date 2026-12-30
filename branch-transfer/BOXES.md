# Common residues throughout a set of divisors

Fix $j\ge1$. For a positive integer $D$ count the distinct starting moduli $m$ for which
$$
            \text{every }dm,\ d\mid D,\ \text{occurs with a common residue modulo }2^j .
                                                                    \tag{1}
$$
All occurrences must be actual rows. We only count $2^j\mid m$. There is no requirement on agreement at odd primes or at the higher bits. Each starting modulus counts once in its own test. Different starts can share rows. In the example $D=60$, (1) requires all twelve rows with multipliers
$$
              1,2,3,4,5,6,10,12,15,20,30,60 .
$$

This calculation is conditional on the signed upper comparison at minimum 12397 and its uniform perturbation [BAND.md](BAND.md). In particular it does not take the existence of a covering at any indicated minimum for granted. The price of a split is paid by the true binary ordering errors on all supports after the earlier transfers. Only the original moduli enter the conclusions.

## 1. Reserve on each binary increment

Use the three priced depths and the order of the main comparison at $K=12397$. The old assignments, coefficients $K_J$, $B_{Ji}$ and weights $q_i$ retain the meanings of [MIXED.md](MIXED.md). The subscript $J$ is now an arbitrary odd support, including the empty set. Define
$$
 c_{J,e}=\left(K_J-\xi_J-
       \sum_{\substack{i:S_i\cap J=\varnothing\\\min(d_i,e)\le3}}
            B_{Ji}\,2^{\min(d_i,e)}q_i\right)_+.                     \tag{2}
$$
The coefficients $B$ are the ones before thinning on the increment. They are at least the multipliers on the remaining subtractions. For $e>3$ the old rows of depth greater than three have already been omitted after the relevant load corrections. Averaging over the cell of length $e$ justifies the powers of two as in (2) of [COUNT_CUTS.md](COUNT_CUTS.md). A negative untruncated expression gives zero by the original sign check.

Here is the precise allowance $\xi_J$. Take a missing summand as zero, and let $J+p$ denote adjoining $p$ rather than ordinary addition.

* If $3,5\in J$, write $S=J-\{3,5\}$. Use
$$
 \xi_J=\sum_{S\to S+p}\left[
    a_p(W_{J+p}-W_J)+
      \frac{1}{p-1}\!\!\sum_{\substack{i:S_i\cap J=\varnothing,\,p\in S_i\\d_i\le3}}\!\!
                                      2^{d_i}q_i\right]
$$
on the tree above five. This bounds $f+g$ in (4) of [JOINT_PARITY.md](JOINT_PARITY.md). For $e\le3$ the coefficient of the full upper price before the ordered substitution is at least $B-f-g$ by the proof of (7) in [BOTH.md](BOTH.md). For $e>3$ the loss $\Delta$ there is bounded by the omitted assignment densities of depth greater than three, on the same support. In detail the coefficient $B-f-g+\Delta$ on the actual full increment is at most $W_J-X_{\rm shallow}-f-g$, since $B=W_J-X_{\rm shallow}-X_{\rm deep}$. Increase it to that amount before substitution. The restricted coefficient can be increased to $f+g$. Both comparisons are on nonnegative increments and preserve the claimed lower bound on the ordering loss.
* If $3\in J$ and $5\notin J$, use $.01$ for the reverse-order reserve and an additional $.04$ if $7\in J$. The former is tested in [reverse_order.py](proofs/reverse_order.py). The latter bounds the multiplier $5l/4$ at the mark 21 since $l\le b'/25$ and $b'\le 4a/5\le4/5$.
* If $5\in J$ and $3\notin J$, use $3/2$ times the unprotected constant drift and the full shallow assignment increase in (7) of [FIFTH.md](FIFTH.md). Explicitly, for $S=J-\{5\}$ this is
$$
        \xi_J=\frac32\sum_{S\to S+p}a_p
        \left(W_{J+p}-W_J+
               \sum_{\substack{i:S_i\cap J=\varnothing,\ p\in S_i\\d_i\le3}}
                           2^{d_i}q_i\right).
$$
The available full and restricted prices may use different clips. The quoted allowance covers even the unthinned amount.
* Otherwise use $.01$ for the reverse-order test and, if $7\in J$, add $(15/8)(D_{>7} W)_J$. This is the maximum scalar hit price including the modification for unused contacts. On the miss side of either the fifth- or seventh-prime transfer the coefficient of a binary increment can only increase.

The reserves for the seven-form proof and for this test use the **same old coefficients**. The three forms on auxiliary contrasts are used to enclose rank fees separately. They never subtract from the integrated error used here. Equation (2) also applies to the larger table used at the proposed minimum. Rearrangement is done on that table before separating the change from the common continuation.

## 2. One set of events for an interval of minima

For every prefix of interest take all odd roots $N\le10^7$ supported on the odd old primes. There are 23,454 such roots including 1. Put $h=\tau(N)$ and use $jh\le105$. The pure terminal primes run from 47 to 199, with all earlier later primes on a miss. Use [COUNT_CUTS.md](COUNT_CUTS.md) Sections 3–5 with the following choices.

First, to combine the losses at successive depths use $c_j=c_{J,j}$, $c_e=\min(c_{J,e},2c_{e-1})$ for $j<e\le18$ and $c_{19}=0$. Then $c_e-c_{e+1}/2\ge0$ and (3) there applies. In particular the coefficient may rise after the third depth.

Second, keep the event at the fixed threshold $K=12397$,
$$
          E(N,e,p;j)=\{2^l pd : j\le l\le e,\ d\mid N,\ 2^l pd\ge K\}.
$$
On the actual enlarged list at threshold $k\in[12362,12397]$ the set is still present in the comparison. A real row missing from the system has been given a consistent dummy label. For the pure hinge, the background load $a$ from $l<j$ is at most $a(12362)$ and the total load $a+W$ through $e$ is at least $(a+W)(12397)$. Removed extra moduli with more than one later prime cannot enter any of these pure loads. Thus the weight in the last minimum of Section 5 in that note can be lowered uniformly to
$$
   \min\big(1/p,\ \delta_p-a(12362),\
                        (a+W)(12397)-\delta_p\big)_+ .
$$
Even if the added members outside the fixed event take adversarial labels, a split inside the event puts at least $1/p$ outside any largest packet. The price bound still holds. The shared comparison uses only upper bounds on the continuation, valid even in the presence of all earlier and later additions.

## 3. Counting original rows

For fixed $j$ the center $c=2^e pN$ uniquely specifies $N,e,p$. A missing nonminimal member can be assigned a label different from that of a fixed eligible strict divisor, proceeding in increasing order of modulus. Any event containing the member also contains that divisor. This is the completion in [COMPLETION.md](COMPLETION.md). Therefore if an event is unsplit under this choice, all its nonminimal members are present in the original list with the same label. In particular every other event must pay its entire split weight $w$.

Whenever $D\mid c$ and $c/D$ is nonminimal in the event, all required members of (1) are nonminimal with $m=c/D$. For the enumerated $D$, its prime factors are below 47. Write $D=2^r d$, with $d$ odd. Test $d\mid N$ and $r\le e-j$. After removing the compulsory factor $2^jp$ from $c/D$, find its largest strict divisor by dividing by its smallest prime factor. For the value 1 there is no predecessor. Otherwise nonminimality is exactly that the resulting divisor multiplied by $2^jp$ reaches $K$. Of the eligible events for this $D$, the total price of all but the actual successes is at most the budget. Charging the largest possible weights first therefore gives a lower count of distinct starts.

For the pair count use the chord bound of the completion note with $b=2^j$ and $n$ members. For an event with $w$ integer units put
$$
                 a=\lfloor w(1-2^{-j(n-1)})\rfloor.
$$
A missing center or a pair with distinct original labels cannot supply an agreeing pair. The budget requires a total of at least $\sum a-B$ in agreeing-pair shares. Create $n-1$ slots with upper value $\lceil a/(n-1)\rceil$ per slot and take the largest first. Each actual pair counted in this argument has a unique larger endpoint. The uniform choices on missing minimal members can be used separately from the deterministic certificate for (1).

## 4. Examples of the numerical conclusion

Use the lower value across the two suffix grids for each entry. A bound in one column requires no assumption that another column is attained. Each test concerns actual moduli with terminal prime at most 199 and odd old part at most $10^7$.

| Assumed minimum | Allowance $10^6a$ | Budget $10^6 B$ | Proper pairs equal mod 4 | $D=4$ | $D=6$ | $D=60$ |
|---:|---:|---:|---:|---:|---:|---:|
| 12394 | 40 | 35 | 10,931,127 | 169,237 | 93,004 | 8,974 |
| 12391 | 121 | 128 | 3,303,469 | 58,269 | 33,421 | 310 |
| 12385 | 223 | 245 | 1,381,940 | 25,893 | 14,575 | 0 |
| 12377 | 368 | 412 | 539,140 | 10,405 | 5,400 | 0 |
| 12372 | 541 | 612 | 208,951 | 3,767 | 1,560 | 0 |
| 12362 | 928 | 1060 | 29,020 | 59 | 0 | 0 |

For example, at minimum 12391 there must be at least 33,421 different $m$ for which $m,2m,3m,6m$ all occur and agree modulo four. The corresponding bound for $m,2m,4m,8m,16m$ is 14,183. A zero entry means the selected computation gives only the trivial bound.

The price scale is $10^{18}$. The program [box_prices.py](proofs/box_prices.py) verifies the support coefficients and the two suffix envelopes, then [box_counts.cpp](proofs/box_counts.cpp) enumerates the roots, packets and divisors. [box_tests.py](proofs/box_tests.py) independently rebuilds the member lists on 74 roots with trial weights, compares 25,530 positive events and checks all 1,200 count outputs including the ceilings in the pair allocation. The logs record [the direct prices](logs/box-prices.log), [the complementary prices](logs/box-prices-alt.log) and [the finite checks](logs/box-tests.log). The two count programs require the seven-form and column premises in the band note.

~~~sh
python3 -B proofs/box_prices.py
python3 -B proofs/box_prices.py --alternate
python3 -B proofs/box_tests.py
~~~
