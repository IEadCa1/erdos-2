# An agreement at two real coordinates using only their separate marginals

When an old even row also reads a trit, a simultaneous match looks like a six-color comparison even at binary depth one. This note gives a lower bound using only the two-color and three-color laws already used in the separate comparisons. It needs an error allowance on the whole continuation. The orientations in the two upper laws may differ. In particular no joint distribution of labels from two unrelated rearrangements is assumed.

The result is a local inequality. It is not included in the computation at 12,385.

## 1. A general comparison with a binary outer digit

Fix exterior data, including the support above 3. Include its probability in all the costs below. The real coordinates are independent, a binary word $x$ and a word $y$ of any arity. The words can be longer than the prefixes in the required agreement. Split $x$ into two parity events of probability $1/2$. Write $s$ for one of them and $-s$ for the other. Let $C$ be a fixed event of the $y$ coordinate of probability $m$. In the trit application $C$ is a prescribed first trit and $m=1/3$.

Use a monotone continuation with increasing differences, on a list of columns requiring prefixes of either or both coordinates. Let $F(x,y)$ denote the cost. Delete all columns using $y$ to get $U(x)$. One can also keep only a subset of the $y$ columns, giving $F^d(x,y)$ and $v^d=F^d-U$. In applications the subset consists of those reading at most $d$ digits of $y$. Write $F^d_0(y)$ and $U_0$ for the corresponding values when the binary columns are all deleted. Put $v_0^d=F_0^d-U_0$. All integrals involving $s$ or $C$ below include the event probability.

A star on a coordinate means to nest its labels with the original marginal probabilities. Use independent nested coordinates. Write
$$
 \begin{aligned}
 E^d&=\mathbb E F^d(x^*,y^*)-\mathbb E F^d(x,y),\\
 M_+^d(C)&=\mathbb E[\mathbf1_{C}(y)\mathbf1_{x^*>0}
                       (F^d(x^*,y)-U(x^*))].
 \end{aligned}
$$
Here $x^*>0$ means at least one nested binary digit is present. The trit event in $M_+^d$ uses the **real** labels. The total surplus indicator on positive binary exponents carries its original probability $1/2$.

For the other order first nest $y$ in the **full** list $F$. At each such outcome order the binary insertions by length with the original binary labels, charging the full-predecessor increments. Average over $y^*$ to get a binary density $Y(x)$ of the positive-depth prices. Make the same calculation, with the restricted order, on $U$ to get $Y_0(x)$. They satisfy
$$
 \begin{gathered}
 \mathbb E_{y^*} F(x,y^*)\le A+Y(x),\quad A=\mathbb E F_0(y^*),\\
 U(x)=U_0+Y_0(x)-l(x),\quad l(x)\ge0,\qquad Y\ge Y_0 .
 \end{gathered}
$$
The final inequality is measure dominance by increasing differences on common insertions as in [MARK_LINKS.md](MARK_LINKS.md). Set $B=Y-Y_0$ and $E=\mathbb E F(x^*,y^*)-\mathbb E F(x,y)$.

**Proposition.** Put $h=\Pr(y^*>0)$, the probability of the first hit under nesting. For any such sublist and event,
$$
 \boxed{\ 2\mathbb E[\mathbf1_s\mathbf1_C v^d(x,y)]
    \ge 2M_+^d(C)-2\mathbb E_x[\mathbf1_{-s} B(x)]
                         -2E^d-2(h-m)_+\mathbb E_x l(x).\ }          \tag{1}
$$
In particular there is no last charge when the event is a first digit. One may replace $B$ here by the measure $B^d$ defined in the same way on the sublist, which is nonnegative and at most $B$.

**Proof.** Write $S_0^d=\mathbb E F_0^d(y^*)-\mathbb E F_0^d(y)$ and $L_x^d=\mathbb E F^d(x^*,y)-\mathbb E F^d(x,y)$. Ordering the binary axis at each real $y$ gives a pointwise nonnegative increase in its mean. When restricting that increase to $C$, the result is at most $L_x^d$. Applying the same operation to $U$ gives the unrestricted increase $\mathbb E l$ and the restricted increase $m\mathbb E l$. Hence
$$
 2\mathbb E[\mathbf1_C v^d]\ \ge\
 2M_+^d(C)+\mathbb E_y[\mathbf1_C v_0^d]-2L_x^d+2m\mathbb E l .
$$
Set $D^d=v^d-v_0^d$. It is nonnegative by increasing differences. For the portion in the opposite parity the base term is exactly half the unrestricted base, and the nonnegative $D^d$ can be integrated over all $y$. To bound it, nest $y$ with $x$ real and **keep the miss equal to $(1-h)U(x)$**. On the hit only, bound the binary insertions from above. The mean over $y$ of $F^d(x,y)$ is then at most
$$
 (1-h)U(x)+\mathbb E F_0^d(y^*)-(1-h)U_0+Y^d(x)-(1-h)Y_0(x).
$$
After subtracting $U(x)+\mathbb E_y v_0^d$, this yields
$$
                   \mathbb E_y D^d(x,y)\le B^d(x)+h l(x)+S_0^d.
$$
Using the whole binary upper bound on the miss would introduce $l(x)$ in place of $h l(x)$.

Subtract twice the opposite-parity part from the first comparison. The base cancels exactly. Since $l\ge0$, $2m\mathbb E l-2h\mathbb E[\mathbf1_{-s}l]\ge-2(h-m)_+\mathbb E l$. Finally, in the binary-first order the remaining loss on $y$ is nonnegative at every binary depth, including the zero depth of probability $1/2$. Thus $2L_x^d+S_0^d\le2E^d$. This proves (1).

For the full trit use $E^d=E$. To keep just the first power of 3, [REVERSE_ORDER.md](REVERSE_ORDER.md) gives $E^1\le3E/2$ at the same exterior support. Thus (1) costs at most $2E$ on the full increment and $3E$ on the first one. The unit of the corresponding opposite-parity mass is the same in both. In particular if the ordered masses $Y_T,Y_H$ already include the miss and hit probabilities at 3, then
$$
                              B=Y_H-Y_T/2 .
$$

## 2. A contact paid from both marginal lists

For any $d$ one always has $2\mathbb E[\mathbf1_s\mathbf1_C v^d]\ge\mathbb E_y[\mathbf1_C v_0^d]=2M_0^d(C)$, with $M_0^d$ the binary-zero measure including its half probability. One can use a convex combination of this and (1). For an even old row of binary depth one the density on parity $s$ is twice its assigned mass. This is exactly the factor on the left of (1). For a shallow old trit use $d=\infty$. For a deeper old trit use the first-power increment as in [LAYERED_TRIT.md](LAYERED_TRIT.md). First apply the eligibility transpose before putting in the chosen fractions of the estimates.

For example, let $x_{s,c}$ be the assigned masses of a group with the same ternary depth class, let $x=\sum_{s,c}x_{s,c}$ and $\chi=\sum_{s,c}s x_{s,c}$ with parities written as signs. Put $b=\int B$ and $\xi=\int \operatorname{sign}(x') B(x')\,dx'$. Then
$$
          2\sum_{s,c}x_{s,c}\int_{-s} B=b x-\chi\xi .
$$
The first positive term in (1) summed against the same group depends only on $\sum_s x_{s,c}$ for each $c$. The subtracted term depends only on parity. For one rate on both old trit depth classes one can combine their opposite-parity charges before forming the parity matrix. There is no need to identify any individual column in the two different nesting orders.

At a support each price chosen for (1) must fit its real trit increment. The remainder is available for the baseline $2M_0^d$. A sufficient extra charge on the whole ordering loss is the sum of twice the selected rates times their old shallow allowances and three times those rates times their old deep allowances. The extra charge must be budgeted on all components of $E$. The same extension argument as in [MARK_LINKS.md](MARK_LINKS.md) bounds any increase of an opposite-parity charge on passing from the nominal to the enlarged horizon. This application is a possible additional constraint on the two matrices. It needs new prices and a new positivity check.

## 3. The corresponding mod-four inequality

Suppose now the event at $x$ is one specified low word $s$ of length two, of mass $1/4$. Keep the same $C$ of mass $m=h$ and write $M^d=M_+^d+M_0^d$. Repeat the proof with factor four. Subtract the three other cells, whose common base is three quarters of the total. The result is
$$
 4\mathbb E[\mathbf1_s\mathbf1_C v^d]\ge
 4M^d(C)-3\mathbb E_y[\mathbf1_C v_0^d]-
     4\int_{x\not\equiv s\bmod 4}B^d(x)\,dx-4L_x^d-3S_0^d .        \tag{2}
$$
The error is at most $6E^d$ since $S_0^d\le2(E^d-L_x^d)$. Here a shorter binary column contributes uniformly on its compatible extensions to length two. The right side is therefore a signed trit marginal together with the complement of a mod-four contact. For a word of length $k\ge1$ replace 4 by $2^k$ and 3 by $2^k-1$. The same proof gives an overall error of at most $2(2^k-1)E^d$. This version may be used together with the parity version on disjoint budget shares.
