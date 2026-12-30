# Exact loss profiles for nested cutoffs and for several prime axes

We study the mean gain from arranging all labels on prefixes to lie on the zero path. The question is which gains can occur **simultaneously** when a list of columns is truncated in different ways. In the mod-four application one must keep the distinction between an observation at parity and an observation at depth two. There is a different geometry for two observations at independent primes.

Here are two complete descriptions for the general rearrangement model of [REVERSE_ORDER.md](REVERSE_ORDER.md).

* On one axis with an arbitrary list of truncation depths the normalized region is a simplex. Its vertices give the best inequality for **signed** combinations of the losses, also with branching varying from digit to digit.
* On any number of axes with two permitted depths per axis, divide every loss by the product of appropriate miss probabilities. Precisely the nonnegative increasing tables occur. This gives a finite optimal pricing algorithm and explicit equality examples. Multiplying the one-axis descriptions produces too small a cone, already for 2 and 3.

These are results about the hypotheses of a rearrangement lemma. The constructed examples allow independent input coordinates for columns and increasing functions with increasing differences. We do not infer sufficiency for a fixed number-theoretic continuation, let alone for a distinct covering.

## 1. The model and the normalization

For finitely many independent digit axes a column has a specified prefix, possibly empty, on each axis. It contributes a fixed nonnegative vector when all those requirements are met. Evaluate an increasing function $\Phi$ of the sum. Increasing differences means that the cost of adding a nonnegative vector is nondecreasing in the starting vector. A hinge of a nonnegative linear form has these properties. One may also sum costs on disjoint blocks of input coordinates.

For a tuple of cutoff depths retain exactly those columns with no requirement longer than the corresponding cutoff. A real column uses its specified digits. A nested column uses zeros at its specified depths. A loss is the nested expected cost less the real expected cost, with uniform independent digits. It is nonnegative by ordered insertion, one axis at a time. Other rearranged axes without a cutoff are allowed. When the denominator is the full loss exclude the zero denominator, or state the inequalities in homogeneous form.

The results allow real coefficients. With rational tables all the constructions use rational data.

## 2. A simplex along one axis

Observe depths $d_0<\cdots<d_D$ on one distinguished axis. Let $b_j$ be the branching number of the digit immediately after depth $d_j$, and set $r_j=(b_j-1)/b_j$. Write $L_j$ for the loss at depth $d_j$, $L$ for the unrestricted loss. The model permits one more digit after the last observed depth.

**Theorem 1.** Define $s_{-1}=0$ and successively
$$
        m_j=r_j(L_j-s_{j-1}),\qquad s_j=s_{j-1}+m_j.                \tag{1}
$$
A table occurs if and only if $m_j\ge0$ for all $j$ and $s_D\le L$. The last mass is $m_{D+1}=L-s_D$. In particular, at $L=1$ the vertices are the zero table and the $D+1$ profiles
$$
  P^{(j)}_i=0\ (i<j),\qquad P^{(j)}_j=1/r_j,\qquad
  P^{(j)}_i=1\ (i>j).                                              \tag{2}
$$
Consequently the smallest $C$ with $\sum w_jL_j\le CL$ for arbitrary real $w_j$ is
$$
                    \max\left(0,\max_j\left(\frac{w_j}{r_j}
                                             +\sum_{i>j}w_i\right)\right).
                                                                         \tag{3}
$$

**Proof.** Arrange the distinguished axis first, then all others. At each depth $h$ let $u_h$ be the gain on its prefix insertions and $v_h$ the remaining rearrangement gain conditional on the initial run of correct digits being exactly $h$. Set $x_h=u_h+\pi_h v_h$, $z_h=\pi_h v_h$, where $\pi_h$ is the probability of that run length. The unrestricted loss is $\sum_h x_h$. The same summation as in (2) of the reverse-order note gives
$$
                  L_j=\sum_{h\le d_j}x_h+\frac{z_{d_j}}{b_j-1},
                    \qquad 0\le z_h\le x_h .
$$
Suppose $s_{j-1}\le\sum_{h<d_j}x_h$. Then $L_j\ge s_{j-1}$ and
$$
 s_j=(1-r_j)s_{j-1}+r_j L_j
                      \le\sum_{h<d_j} x_h+r_jx_{d_j}+(1-r_j)z_{d_j}
                      \le\sum_{h\le d_j} x_h .
$$
This proves necessity by induction, including skipped depths. Conversely use the three-column equality example of [REVERSE_ORDER.md](REVERSE_ORDER.md) at depth $d_j$. Normalize its nonzero full loss to one. It gives exactly (2). To obtain zero at all observed depths arrange two conflicting auxiliary labels behind the same prefix of length $d_D+1$. Add the examples with the nonnegative masses in (1), using separate cost coordinates. This realizes the proposed table. Formula (1) uniquely recovers the mixture, proving both the simplex description and (3).

**Modulo four.** If the observations are $E_1,E_2$ on a binary prefix, then
$$
       E_1\ge0,\qquad 2E_2\ge E_1,\qquad E_1+2E_2\le4E .
$$
The vertices in units of the unrestricted loss are $(0,0),(2,1),(0,2)$. The second inequality prevents a large parity loss from completely disappearing at the next depth. The three inequalities also give $E_1+E_2\le3E$. If columns beyond depth two are forbidden in the problem under study, the additional equality $E_2=E$ must be imposed.

## 3. Two depths on each of many axes

On each axis $i=1,\ldots,k$ choose a lower depth $h_i$ and a strictly higher depth $h'_i$. Write $b_i$ for the branching immediately after the lower depth, $r_i=1-1/b_i$, $r(S)=\prod_{i\in S}r_i$. For $S\subseteq I=\{1,\ldots,k\}$ use the higher depth just on the axes of $S$. Write the loss as $L(S)$, and $M(S)=L(S)/r(S)$.

**Theorem 2.** The loss cone is given exactly by
$$
                 M(\varnothing)\ge0,\qquad
                 M(S)\le M(S\cup\{i\})\quad(i\notin S).              \tag{4}
$$
At $M(I)=1$ the vertices are the indicators of nonempty upper sets of the Boolean lattice. In the original units a generating ray is
$$
                        L(S)=r(S)\mathbf1_{\{S\in\mathcal U\}}.       \tag{5}
$$
Every array in (4) can be produced by the model, even using only one more digit than the lower depth on each axis.

**Necessity and extremality.** Hold all other cutoffs fixed and discard columns above the higher depth on axis $i$. By Theorem 1 at the lower depth $L(S)\le L(S\cup\{i\})/r_i$. This proves (4). If $M$ is nonnegative and increasing, list its distinct positive values $t_1<\dots<t_a$ with $t_0=0$. Then
$$
              M=\sum_{j=1}^a(t_j-t_{j-1})\mathbf1_{\{M\ge t_j\}} .
$$
The sets in this sum are upper sets. At $M(I)=1$ this is a convex combination. A zero-one point of the unit cube cannot be a nontrivial convex combination of distinct points of that cube. It remains to realize each ray by columns, which we do next.

## 4. Realizing an arbitrary upper set

First take $h_i=0$ for all $i$. Write $u(S)=\mathbf1_{\{S\in\mathcal U\}}$. Suppose $u(\varnothing)=0$. For each symbol $t=0,\ldots,b_i-1$ have one column reading that symbol on axis $i$ alone. Give the columns independent input coordinates. Let $x_{it}$ be their zero-one hit indicators, $n_i=\sum_t x_{it}$ and
$$
 D=\{i:\exists t>0,\ x_{it}=1\},\qquad
           \Psi(x)=-u(D)\prod_i(1-x_{i0}).
$$
Use the cost
$$
                     \Phi(x)=\sum_i n_i+\sum_{i<j}n_i n_j+\Psi(x).  \tag{6}
$$

* A first increase of $\Psi$ is at least $-1$, so the linear term ensures monotonicity.
* At two distinct nonzero symbols of one axis the second difference of $\Psi$ is nonnegative. A first symbol can only activate the membership test once. When the zero symbol is one of the pair it removes that possible negative first difference.
* Across different axes, the first difference at a nonzero symbol lies in $[-1,0]$ with one at the zero symbol lying in $[0,1]$. The mixed difference is therefore at least $-1$. The corresponding product $n_i n_j$ contributes one.

Thus this is an increasing supermodular function of the hit set. For a function on the whole positive orthant first take its multilinear interpolation on the cube. Its first and mixed partial derivatives are averages of the nonnegative discrete differences. Each own second derivative is zero. To extend beyond the cube clip every coordinate at one and add $B\sum_{it}(x_{it}-1)_+$, with $B$ at least every first difference. Marginal slopes can only jump upwards at one. This supplies increasing differences also for vector increments of arbitrary size.

For either the real or nested points, $\mathbb E n_i$ equals one on $S$ and zero outside it. Distinct axes are independent, so the first two sums in (6) have identical means for both choices. At a nested point $\Psi=0$. Either a zero column hits or there is no hit and $u(\varnothing)=0$. At a real point $\Psi=-u(S)$ if every selected axis misses zero, and vanishes otherwise. Its mean is $-r(S)u(S)$, as required.

If $\mathcal U$ contains the empty set it contains every set. Use two permanent incompatible labels at an auxiliary binary coordinate. On each selected axis add one masking column reading zero. With cost $2(t-1)_+$ on the count of active columns, the discrepancy on the auxiliary pair vanishes at any masking hit and otherwise has mean one. This gives the all-sets ray.

For general $h_i$ require in every column a common prefix of length $h_i$ on every axis. The indicated symbols test the immediately following digits. All costs are now multiplied in expectation by the same probability of that common cylinder. Rescale by its reciprocal. The construction proves sufficiency in (4).


## 5. A mixed-modulus obstruction and an optimal price

For a single step an individual loss ray on axis $i$ has the form $(1,r_i)$ or $(0,1)$. If the two-axis region were generated by products of such rays, the quantity
$$
       L(12)-r_2 L(1)-r_1 L(2)+r_1r_2 L(\varnothing)
$$
would have to be nonnegative. Here the numbers inside parentheses stand for sets of axis indices.

Take axes of sizes 2 and 3. Use one column for each of the two symbols and one for each of the three symbols. Each column reads only its own axis. Charge the hinge $(t-1)_+$. With just axis $i$ real, one active column costs zero. Nested, either all or none hit and the mean cost is $r_i$. With both axes real there are two active columns. The mean number of nested hits is also two, but the probability of no hit is $1/3$. Using $(t-1)_+=t-1+\mathbf1_{t=0}$ gives the table
$$
            (L(\varnothing),L(1),L(2),L(12))=(0,1/2,2/3,1/3).
$$
Its proposed product coordinate is $-1/3$. No interaction between the two real label choices has been imposed. All that is needed is the hinge on their sum. The example with a common low binary digit gives the same effect between a **mod-four refinement** and a trit.

For arbitrary prices $a_S$, assume $L(I)>0$. The sharp coefficient against the full loss is
$$
    \sup \frac{\sum_S a_S L(S)}{L(I)}
            = \max_{\varnothing\ne\mathcal U\ \text{upper}}
                       \sum_{S\in\mathcal U}\frac{r(S)a_S}{r(I)}.     \tag{7}
$$
The left side can be negative. Every nonempty upper set includes $I$, so keep its weight aside. The rest is a maximum-weight closure problem. Connect a source to positive weights and negative weights to a sink with the respective absolute capacities. Use arcs of capacity larger than the total positive weight on the upward edges, ignoring edges into the mandatory top. A minimum cut has no large arc leaving its source side. That side, with the top restored, attains (7).

There is a certificate for checking the optimum without repeating the search. Write $w_S=r(S)a_S/r(I)$. Move nonnegative amounts from any $S$ to supersets. This only increases the objective on increasing tables $0\le M\le1$ with $M(I)=1$. For the resulting weights $w'_S$ an upper bound is $w'_I+\sum_{S\ne I}(w'_S)_+$. The flow on upward edges supplies such moves. Equality with the sum on the displayed upper set proves the optimum.

For branching $(2,3,5)$, in subset mask order from 0 to 7, take
$$
       a=(-7,5,4,-6,5,-5,0,1).
$$
The upper set is all nonempty sets. The three moves in scaled units are $15/2$ from mask 1 to 3, $15/8$ from 1 to 5 and $45/8$ from 4 to 5. The optimal coefficient is $163/8$.

## 6. Exact checks

[loss_profiles.py](proofs/loss_profiles.py) takes fractions as strings. For a chain, give the branching immediately after each observed cutoff. On a cube the first axis is the least significant bit of a mask. Negative integers and rational weights are supported. Put the price list last so that an entry such as $-1/2$ is read as a price.

~~~sh
python3 -B proofs/loss_profiles.py --chain 2 2 2 --fees 0 1 1
python3 -B proofs/loss_profiles.py --axes 2 3 5 --fees -7 5 4 -6 5 -5 0 1
python3 -B proofs/loss_profiles.py
~~~

The last command checks 9,330 signed chain tests, 191 explicit constructions on the products $(2,3),(2,3,4),(2,2,2,2)$ and 381,080 two-entry comparisons. It independently enumerates the nonempty upper sets and compares the dual certificate with exhaustive optimization in 60 examples through five axes. The numbers of extreme normalized tables in one to five axes are $2,5,19,167,7580$. See [the log](logs/loss-profiles.log).

Theorems 1 and 2 answer different questions. The independent-axis description in (4) requires just two cutoffs per axis. It does not assert that imposing separate copies of (1) suffices when several axes each have three or more cutoff depths.
