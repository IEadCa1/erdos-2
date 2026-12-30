# Keeping the binary exponent in the ternary calculation

The same old assignments enter two calculations. The binary one uses a nested trit coordinate and the original binary labels. Here the binary coordinate is nested first, with the trit labels still real. We do not identify these two ordered distributions. We relate each of them to the original distribution and budget the resulting losses.

Throughout, $T$ is a subset of the old primes above three, $H=T+3$, $K_H=k_T$ and $L$ is the support operator on primes above three. We include the probability of the indicated support. Real digits at 2 and 3 are $x$ and $y$. A first trit is denoted by $c$ and the remaining trits together by $r$. Use the old assignment order of [DEEPER.md](DEEPER.md), ordering ties in the first odd group by increasing final rate divided by avoidance weight. These odd assignments have no binary coordinate. All assignments precede the grouping by support.

## 1. Overwrite one trit while retaining a pointwise bound

Write $S_i'$ for the odd support of an old row with 3 removed. Call a row eligible at $T$ if $S_i'\cap T=\varnothing$. On a fixed $x$ the densities of the even assignments are $X_i(x)$ as in [MIXED.md](MIXED.md). Keep the original odd masses $x_i$.

The elementary overwrite argument pays for shallow odd assignments with one factor of 3, since overwriting all trits with a matching first digit preserves those hits. A row reading more trits need only be tested against the later columns reading the first trit alone. This gives a conditional-mean requirement. It would be unsafe to add its mass conditional on the higher trits directly to the unconditional masses of all other rows.

Fix $x$ and all old coordinates outside 2 and 3, before integrating them out. Take the following probabilities over the actual trit word in the original first-assignment list. Use unscaled probabilities at this fixed point.

* $a$ is the probability assigned to eligible even rows with no factor 3.
* $s$ is the probability assigned to eligible old rows reading exactly one trit, with first digit $c$. Write $s=s_o+s_e$ for the odd and even parts.
* $b$ is the probability assigned to eligible old rows reading two or more trits, with first digit $c$. Write $b(r)$ for this probability conditional on the trits above the first.

Disjointness on the input side gives $a+s+b\le1$, $s+b\le1/3$, $0\le b(r)\le1/3$. Put
$$
 t(a)=(1-3a/2)_+,\qquad D(r)=(1-t(a))b+t(a)b(r).                      \tag{1}
$$
Then $\mathbb E_r D=b$ and $0\le D\le1/3$. We also have
$$
                         a+s+D(r)\le1.                              \tag{2}
$$
For $a\ge2/3$ this is disjointness. Otherwise the left side is at most $a+1/3+t(a)/3\le1$. A positive left side implies a hit at the prescribed output $(c,r)$. If $a>0$, one hit ignores all trits. If $s>0$, a hit reads only $c$. In the remaining case $t=1$, and positivity means that the deep trit hit occurs on the prescribed suffix. All these hits survive deletion of $T$.

Fix $0\le\sigma_T\le1$ nonincreasing under adjoining primes. Integrate $s_o+\sigma_T(s_e+D(r))$ over the exterior coordinates, with the usual scaling $\lambda$, and add $\epsilon W_H$, where $\epsilon=\min(1-\theta,\epsilon_0)$. Call the resulting amount $Z_T(x,c,r)$. The original image argument, using (2) and the avoidance of the remaining old odd rows not reading 3, gives
$$
            Z_T\le R_H^*(x)-w_T(x,y).
$$
One pointwise upper bound for this debit is
$$
 Z_T^*(x)=\epsilon_0+\sum_{\substack{i\text{ odd}\\v_3(m_i)=1\\i\text{ eligible}}}q_i
          +\sigma_T/3+
          \sigma_T\sum_{\substack{i\text{ even}\\v_3(m_i)=1\\i\text{ eligible}}}X_i(x).
                                                                        \tag{3}
$$
Here $\lambda\le1$. The even assignments in the last sum are disjoint from the even assignments subtracted in $R_H^*$.

There is an edge cost for (1). On passing to a child, both $b$ and $b(r)$ can only decrease. Decreasing $a$ by $h$ can increase $t$ by at most $3h/2$, while the two endpoints of (1) differ by at most $1/3$. Hence the upward change of $D$ is at most $h/2$. For an edge adjoining $p$ the increase in $R_H^*-Z_T$ is at least
$$
 (1-\epsilon_0)(W_{H+p}-W_H)
  +(1-\sigma_T/2)
   \sum_{\substack{i\ {\rm even},\,i\perp H\\p\in S_i}}X_i(x).         \tag{4}
$$
This is why an assignment payment at 15 has to be rechecked when introducing the deeper trit price.

## 2. Which real increments pay

Write $v_T$ for the increase on adding all later columns involving 3, and $v_T^{(1)}$ for the increase on adding only the later columns reading exactly one trit. Thus $v_T^{(1)}$ depends only on $c$ at this stage. Both it and $v_T-v_T^{(1)}$ are insertion differences obtained by adjoining a fixed set to a common input. Their transposes under $L$ are nonnegative by the support argument in [MIXED.md](MIXED.md). Against the second difference one can discard the $D(r)$ part of (1). Against the first one integrate (1) over $r$.

At a support $T$ disjoint from $S_i'$ set
$$
 k_{Ti}=1+\sum_{T\to T+p,\ p\in S_i'}a_p,\qquad
 k_{Ti}^{\sigma}=\sigma_T+
     \sum_{T\to T+p} a_p\big(\sigma_T-\mathbf1_{p\notin S_i'}\sigma_{T+p}\big).
$$
Both are nonnegative. They vanish off the eligibility set by convention. They are the transforms by $L$ of the eligibility indicator and its product with $\sigma$. Let $M_{T,c}$ and $M^{(1)}_{T,c}$ be the integrals of the two real increments on color $c$, with no factor 3. The normalization and shallow odd terms of the earlier proof remain. In addition each deep odd row pays $x_i k^\sigma_{Ti} M^{(1)}_{T,c_i}$.

For an even row one first has the density $X_i(x)$ times the corresponding increment, with coefficient $k_{Ti}^{\sigma}$. Drop the binary columns on this increment using increasing differences, **after** restoring the support sum by the transpose identity. The resulting increment is independent of $x$. Thus we have the actual assigned mass $x_i$ times the trit increment at binary exponent zero. Shallow even rows may use the whole trit increment there and deep even rows just the first-power one.

## 3. A four-way split of the later measures

At the enlarged horizon, nest the binary coordinate at every real ternary word. Group the geometric binary exponent into zero and positive, and then use the real trit increments from the first power and all deeper powers separately. Include $k_T$ in each measure. The four new vertices are as follows.

| Index | Binary exponent | Ternary insertion |
|---:|---|---|
| 1 | 0 | From first power to the full list |
| 5 | 0 | From no 3 to the first power |
| 6 | positive | From first power to the full list |
| 7 | positive | From no 3 to the first power |

Keep the indices 0, 2, 3 and 4 of the earlier old-row calculation. Within each of the four later types, the parent fractions for one-prime extensions remain admissible by increasing differences. At a fixed mask, the measures at 6 and 7 dominate those at 1 and 5 respectively, color by color. The positive binary exponents have total probability $1/2$, equal to the mass at zero. For each positive exponent the background and the inserted vector have both increased. These vertical links use no change of support or weight.

Use the largest-three condition of [INHERITANCE.md](INHERITANCE.md), including a vertical link in the same test as the ordinary links. Process the zero-exponent supports first, with a topological order within each type. Subsequent scaling of all later amounts of one color by a common factor leaves every link intact.

For a binary group let $V_T,V_H$ denote the contributions at fully ordered odd supports $T,H$ in that group, and $V_1$ the contribution at $H$ when only the first trit is used. The two later masses in this group are at most
$$
                k_T(V_1-V_T/2),\qquad k_T(V_H-V_1).                 \tag{5}
$$
Indeed order the trit columns by increasing depth. The full-predecessor bound applies separately to the first batch and to the remaining insertions. Use (5) first at the enlarged horizon, then control trimming to nominal capacities as in Section 5. In computing $V_1$ at the nominal horizon, the roots at ternary exponent exactly one have probability $2/9$, whereas the event of positive exponent has probability $1/3$. Multiply the recorded first-exponent sum by $3/2$. Its error is at most $3/2$ times the difference of the endpoints for the full $H$ contribution in this binary group. Both the exponent-zero part and the positive part need their own directed endpoints.

At an old-later edge use $k_{Ti}/k_T$ for type 0 on all four later vertices, and $k_{Ti}^{\sigma}/k_T$ for type 2 on 5 and 7. For type 3 use $2k_{Ti}^{\sigma}/k_T$ on 1 and 5, and for type 4 use that doubled rate on 5 alone. The doubling removes the geometric probability of binary exponent zero. Each is the rate before conversion to regular-triangle coordinates. The old-old edges retain the previous shallow-target rules.

## 4. The cost of reversing the order

Let $E_T$ be the difference between the fully nested mean on $T,H$ at the enlarged horizon and the mean with 2 and 3 both real, with the common probabilities included. The binary-first comparison at a fixed real trit can only increase the **whole** cost. After integration in the trit, this increase is at most $E_T$. For the trit increment we also subtract the binary-first change in the cost without 3. That change is nonnegative, so discarding this subtraction is safe. In particular, for the difference of the new and old trit increments in the three colors, the sum of the positive parts is at most $E_T$. At the first-power cutoff it is at most $3E_T/2$, by the truncation theorem of [REVERSE_ORDER.md](REVERSE_ORDER.md) applied to the ternary axis.

For each selected old odd vertex $i$ let $v_i$ be the vector of reduced color masses. It has total at most the certificate capacity $c_i$. At a later support $T$ let $p_{ij}$ be the actual pair price in units of mass products, including the conversion back from triangle coordinates. Thus the required term is $p_{ij}\sum_c v_{i,c} v_{j,c}$. Denote by $p_{iT}$ the maximum rate over the later vertices at this support, zero if no rate is used. This rate fits the available old term, since it is bounded by the same eligibility coefficient for the whole relevant increment. In each color the later submeasures are disjoint parts of that increment. Pass from the real to the binary-first calculation once for the whole sum with rate $p_{iT}$, then lower the rates of individual parts. The resulting error is at most $r_TE_T$ where
$$
 r_T=k_T\left(\sum_{\text{type }0}c_i p_{iT}
                +\frac32\sum_{\text{type }2}c_i p_{iT}\right).        \tag{6}
$$
If the stored edge money in physical units is $h_{ij}$, then $c_i p_{ij}=3h_{ij}/c_j$. This avoids dividing by very small old vertices before multiplying back. Use upward rounding. The even rows need no such payment because they used only the binary-free increment, already exact in the real trit.

The order used to **pay** (6) is the original one. In that order $E_T$ is the sum of the trit error at fixed real $x$ and the two binary errors at $H$ and $T$. Reserve the same $r_T$ on all three. Where a price has already been reserved under [SHIFTING.md](SHIFTING.md), add (6) to that reserve. The extra coefficient on the hit can be made available by moving part of the deep rate, subject to exactly the same four restoration checks. On the miss the conditional sign bound also loses $r_T$. This use of the same assignments does not change their original signed-cap inequality.

## 5. Why the color requirements survive

First form all four measures at the enlarged horizon. Use (5) there, before trimming to the nominal capacities. With $V_I$ denoting a nominal integral, put $\Delta_I=V_I^{\rm long}-V_I$. The four ordered contributions of (5) are each nondecreasing in the horizon. This uses the insertion-by-insertion result of [CONTINUATION.md](CONTINUATION.md) at the fully nested binary roots and a common order on the trit axis. Consequently the sum of all capacity overhangs at mask $T$, relative to the nominal directed upper bounds, is at most
$$
                           k_T(\Delta_H-\Delta_T/2).
$$
This controls the loss on any one color and the total loss. No ordering is applied to a difference of two continuation functions.

In the single-color survivor comparison of [PRESSURE.md](PRESSURE.md), nest the binary coordinate with that color still real. Since the whole cost is increased, we may use the four raw components and the no-three base $(V_T+\Delta_T)/2$ in that color. The extra base and the overhang together cost at most $k_T\Delta_H$. The rest of the single-color proof, including the binary-free unmarked credit and the normalization factor, applies to this bound. The final cut to the supplied certificate capacities is treated by the same completion of a trimmed measure as in that note.

For the total there is a small additional debit. Write $U_T$ for the actual binary average on the miss at 3 at the enlarged horizon. Put $D_T^-=V_T+\Delta_T-U_T\ge0$. If $M_T$ is the old real trit increment and $N_T$ is the total raw binary-first increment **before** multiplying by $k_T$, then
$$
                    M_T\le N_T+3D_T^-/2 .
$$
Indeed the whole real cost only increases under binary nesting, and the cost without any 3-column is $3U_T/2$. In (3) of [DEMAND.md](DEMAND.md) we therefore have
$$
 (K_T+k_T/2)U_T+k_TM_T
 \le (K_T+k_T/2)(V_T+\Delta_T)+k_T N_T
                                  +(k_T-K_T)_+D_T^- .
$$
Adding the capacity overhang leaves horizon charge $K_T\Delta_T+k_T\Delta_H$, within the earlier allowance. The demand before making the order change remains a separate valid bound on the original real assignments. In particular use that earlier bound for the odd deficit normalization and the extra terms of the pressure calculation.

Let $L_0,\eta$ be the intended floor and surplus after capacity cuts. The new total demand might be lower than $3L_0+\eta$ by at most
$$
                   \delta=\sum_T(k_T-K_T)_+D_T^-.
$$
Scale the later colors to the smaller of the available and the intended total, retaining at least $L_0$ in each. This is possible because the single-color requirements were preserved and all the old allowances together are less than $L_0$. The triangle imbalance is still at most $\eta$. The missing capacity has increased by at most $\delta$. With vacancy fee $\ell$ the only additional payment required is $\ell\delta$. Thus increase the reserve on the miss at every mask by $\ell(k_T-K_T)_+$. One may make the same small increase on all three constituent errors of Section 4 for simplicity. This correction is needed even though both orderings give the same fully nested value.

## 6. A smaller protection cost from the same assignments

There is a more economical choice when $0\le\sigma_T\le3/4$. Set $u=a+s$ in the notation of Section 1. Replace (1) by
$$
                     D_*(r)=u b+(1-u)b(r).                           \tag{7}
$$
Again $\mathbb E_r D_*=b$. In this version the bound is needed only after multiplying the deep term by $\sigma_T$. Indeed $b\le1-u$ and $b(r)\le1/3$ give
$$
      u+\sigma_TD_*(r)\le u+\sigma_T(1-u)(u+1/3)\le1 .
$$
Whenever $u=0$ only the conditional mass remains. When $u>0$ at least one surviving row ignores the overwritten higher digits. This proves the hit implication in both cases.

On an edge the increase of $D_*$ is at most one third of the drop of $a+s$. The drop in the shallow part of the debit covers the term from $s$, even if $\sigma$ also decreases. Thus the factor $1-\sigma_T/2$ in (4) can be replaced by $1-\sigma_T/3$.

Here is the associated improvement in the allowance. Denote the full eligible old odd allowances of depths one and greater than one by $Q_0,Q_2$, respectively. Let $A(x)$ be the total density of eligible old even assignments with no 3, and $E(x)$ that of eligible old even assignments involving 3. At the same support set $\sigma=\sigma_T$, $\alpha=1-\sigma/3$. From $D_*(r)\le b+(1-a-s)/3$ one obtains
$$
 Z_T \ \le\ Z^{\rm abs} -\sigma A/3 +\sigma E,\qquad
 Z^{\rm abs}=\epsilon_0+\alpha Q_0+\sigma Q_2+\sigma/3.               \tag{8}
$$
We used $\lambda\le1$ for the constant and an upper allowance for each odd sum. For example, the term with $s_o$ has net coefficient $1-\sigma/3$. In particular $R_H^*-Z_T\ge W_H-Z^{\rm abs}-\alpha A-\sigma E$.

If the incoming and cumulative exposures of earlier assignments on an edge are at most $\alpha P$, where $P$ comprises old even assignments disjoint as assignments from $A$ and $E$, then $A+P+E\le W_\varnothing$. As $\sigma\le\alpha$ we have
$$
 W_H-Z^{\rm abs}-\alpha(A+P)-\sigma E
 \ge W_H-W_\varnothing-
       \big(\epsilon_0+\alpha Q_0+\sigma Q_2+\sigma(1-W_\varnothing)/3\big).
                                                                        \tag{9}
$$
Equation (9) is a uniform room test. In a separate affine estimate on individual assignments one must still use (8). In particular the small last term in (9) cannot be substituted for $\sigma/3$ in a price which does not also use the bound on $A+P+E$.

## 7. Passing an incoming exposure down a path

This version of [JOINT_PARITY.md](JOINT_PARITY.md) concerns the columns divisible by 15. Let $S$ be a support above 5. At fixed $x$ write $X_i$ for the old even assignment densities, now restricting to rows avoiding 3 and 5. Choose a fraction $\gamma_i$ in $[0,1]$ on each of a selection of these assignments. Use the same fraction on every support. In (4) take constant $\sigma$ on all supports containing 5. Increase the old potential $\eta_S$ of [BOTH.md](BOTH.md) by
$$
                   P_S=\alpha\sum_{i:\ S_i\cap S\ne\varnothing}
                                      \gamma_i X_i .
$$
The new amount on adjoining $p$ comes exactly from the old masks that avoid $S$ and contain $p$. They have just ceased to be eligible. The new potential is nondecreasing, and (4) finances the increase. Keep the previous direct incoming rule on the fraction $1-\gamma_i$, or a smaller fraction on that edge. Thus no occurrence of an assignment is spent twice.

If $a_p$ is the coefficient on the support tree above 5, the price on an assignment in the new increment changes from $\alpha/(p-1)$ to
$$
                     \alpha(\gamma_i a_p+(1-\gamma_i)/(p-1)).
$$
It can be strictly larger for $p>7$. The cost of propagating this amount is explicit. In the cap $m_S$ of the two-prime argument add $\sum_{S\to S+p}a_p P_{S+p}$. This is the new outgoing price plus $P_S\sum_{S\to S+p}a_p$. Reserve $P_S$ in the incoming term as well. The ordinary direct incoming exposure uses only its unpropagated fraction. These incoming terms involve only assignments meeting $S$, whereas the original subtraction at $S+3+5$ uses rows disjoint from $S$. This is exactly the disjointness required for (9).

The term propagated on assignments through depth three can be bounded using the sums of $2^d q_i$ at each depth. For a direct incoming exposure at $S+7$, the original domination argument in the joint-parity calculation still applies to assignments avoiding $S$ and meeting 7. The part of $P_{S+7}$ from assignments already meeting $S$ is included in $P_S$. Thus when comparing the two profiles one may charge the first support in full and use only the positive difference of the two inverse intercepts at the second.
