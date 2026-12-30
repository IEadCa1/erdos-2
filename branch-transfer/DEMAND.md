# Combining the demand in one color with the demand in all three

This note continues [INHERITANCE.md](INHERITANCE.md) and [REUSE.md](REUSE.md). The earlier certificate discarded excess mass to make the three colors exactly equal. The present certificate uses a second necessary inequality on their **sum**. Keeping some of this excess reduces the fee for missing mass. The resulting imbalance has an explicit price.

## 1. Two different survivor tests

Use the original initial block through 43 and the assignment order of [TRIADIC.md](TRIADIC.md). In the first application we use the cutoff $K=12465$ for the tables behind the binary prices. The actual minimum under examination is $k=12431$. Of the 34 possible additions the three old ones are
$$
   12432=2^4\cdot3\cdot7\cdot37,\qquad
   12441=3\cdot11\cdot13\cdot29,\qquad
   12464=2^4\cdot19\cdot41.
$$
Remove them if present. Each allowance is $W_{S_i}/m_i$ by [ALLOWANCE.md](ALLOWANCE.md), including for the odd modulus. Use their sum $E\le0.0002348623121809$ for the integrated and signed tests. In the real-color tests below use the simpler $E_o=\sum 1/m_i$ over the deletions. The other 31 additions have a prime above 43 and are included in the second upper table.

Use the original and enlarged tables with the identical list of rates. Work first on the enlarged complete function through two billion. In Section 1 of the inheritance note replace its two old deletion charges by $E_o$. Take $P=0.000410$ in (2) of the reuse note and use $0.0001436$ for the extended horizon and the tail. The program verifies this tighter cap on both grids. In particular $E^*=0.00056$ suffices for the sum of the unweighted increases $\Delta_J$ and the scaled tail, including the extra $hZ/Q<10^{-6}$. Use the reuse note's cancellation (4) only in the final integrated test.

Write $T\subseteq A$, $H=T+3$, $k_T=K_H$. Use the unweighted enlarged integral $U_T$ at a miss on 3, including its probability $2/3$, with the binary axis still real. Let $u_{T,c}=k_T M_{T,c}$ be the weighted true ternary increment in color $c$, and let $O_c$ be the total of the old odd and even assignments involving 3 in that color. Retain the capacities
$$
 d_T=k_T(V_H^+-V_T^-/2).
$$
They refer to the original fully nested table. The loss on trimming the $u_{T,c}$ to a total at most $d_T$ is bounded by
$$
 D_T=k_T\left(\Delta_H+\frac{V_T^++\Delta_T-U_T}{2}\right).
 \tag{1}
$$
Indeed $\sum_c M_{T,c}\le V_H^++\Delta_H-U_T/2$, and $V_T^+\ge V_T^-$. The right side of (1) is nonnegative. It bounds the loss on any single color and also the loss on all colors together.

For a single color, apply (1) and (2) of the inheritance note. Before the final reduction to certificate capacities its demand is
$$
 L(\theta)=\frac{\theta Q_A-J_0}{3}
               -\frac12\sum_T k_T V_T^+ - E_o-E^*,\qquad
 J_0=\sum_{\substack{i\ {\rm even}\\3\nmid m_i}}\frac{W_{S_i+3}}{m_i}.
 \tag{2}
$$
Here $J_0$ does not assume that the first assignments in that sum are uniform at 3.

For the sum of the three colors use the integrated real-increment bound (2) of [MIXED.md](MIXED.md), before replacing the ternary increment by a nested one. On each part increase the relevant survival array to its $W$ bound, using the nonnegative transpose, or drop its nonnegative assignment subtractions. This gives
$$
 Q+h\le\sum_T[(K_T+k_T/2)U_T+\sum_c u_{T,c}]+E_o+\text{scaled tail}.
 \tag{3}
$$
The miss coefficient follows from $3(LW)_T/2=K_T+k_T/2$. No clipping at 3 has been spent in this bound.

The sum over all colors gives an exact identity on the old assignments,
$$
 Q+h+\sum_c O_c
      =\theta Q_A-J_*+\sum_{\substack{i\ {\rm even}\\3\nmid m_i}}\ell_i,
 \qquad J_*=\sum_{\substack{i\ {\rm even}\\3\nmid m_i}}q_i
       =W_\varnothing-Q-\sum_{\substack{i\ {\rm even}\\3\mid m_i}}q_i.
$$
Use (1) once. In the resulting upper charge the terms involving $U_T$ have coefficient $K_T\ge0$, so $U_T\le V_T^++\Delta_T$ can now be used. The total charge on the increases and true tail is at most $3E^*/2$ since all $K_J\le1$. Consequently the combined old and reduced later mass is at least
$$
 L_\Sigma(\theta)=\theta Q_A-J_*-
            \sum_T(K_T+k_T/2)V_T^+-E_o-\tfrac32 E^* .
 \tag{4}
$$
Both the single-color and combined estimates hold on the same assignments. Equation (4) avoids spending the full clipping error, allowance and tail three times.

## 2. Keep a specified surplus

For $1-\theta\ge\epsilon_0$ use the large-loss test (3) of the inheritance note. Otherwise use (2) and (4) at $\theta=1-\epsilon_0$. Denote the certificate capacities by $c_i$ as in that note, and let $U=\sum_i(d_i-c_i)_+$ include omitted vertices. Use original old allowances on the old types. The largest-three test and the order of reduction in the inheritance lemma apply directly to the raw measures and the proposed capacities. The loss bound has the same form if a proposed capacity exceeds $d_i$. There is no first pass of trimming that might destroy a link before the lemma is used.

Check
$$
 \begin{aligned}
  L(1-\epsilon_0)-U&\ge L_0>U_o,\\
  L_\Sigma(1-\epsilon_0)-U&\ge 3L_0+\eta,\\
  3L_0+\eta-U_o&\ge(\rho+1/3)Q_A ,
 \end{aligned}
$$
where $U_o$ is the sum of all old allowances involving 3. The last line pays for the odd deficits and earlier odd pairs in the small-loss case. If the reduced totals are $m_c$, select $0\le s_c\le m_c-L_0$ with $\sum s_c=\eta$. This is possible by the first two lines. Keep all reduced old masses and scale all later entries of color $c$ by one common factor to reach $L_0+s_c$. The old total in each color is less than $L_0$. The same links hold after this scaling.

With the triangle vectors $e_c$ of unit length, the vertex vectors $z_i$, and the vacancies $t_i$ of the inheritance note, the two identities replacing its (6) are
$$
       \sum_i c_i z_i=\sum_c s_c e_c,\qquad
       \sum_i c_i t_i=V=\sum_i c_i-3L_0-\eta .
$$
The first vector has norm at most $\eta$. In (8) of that note use $\tau cc^\mathsf T$ in place of $cc^\mathsf T/8$. In (9) use the new $V$ and subtract the further fee $\tau\eta^2$. Every local pair, triple, link and residual inequality is unchanged. In particular the link diagonals still have their own fee. The gain as a function of $\eta$ with fixed prices is $\ell\eta-\tau\eta^2$ on the permitted interval. Neither optimality nor stationarity is required.

## 3. Numerical applications

All decimal inputs to the certificates denote exact rationals. The cutoff 12431 uses the first line. The two other nearby cutoffs illustrate the remaining budget for the count cuts. The interval calculation at 10001 uses its own table and price file.

| Actual cutoff | $P$ | $E^*$ | $\epsilon_0$ | $L_0$ | $\rho$ | $\ell$ | $\eta$ | $\tau$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12431 | .000410 | .00056 | .0012 | .21859 | .19 | .0037 | .0067 | .25 |
| 12428 | .000450 | .00060 | .0012 | .21855 | .19 | .0037 | .0067 | .25 |
| 12401 | .000830 | .00098 | .0012 | .21799 | .19 | .0037 | .0067 | .25 |
| 10001 | 0 | .00054 | .0014 | .21640 | .17 | .0032 | .0067 | .125 |

At 12428 the old deletions are the same as at 12431. At 12401 include also $12420=2^2\cdot3^3\cdot5\cdot23$ and $12427=17^2\cdot43$. At 10001 there are no old deletions. In every case the verifier factors every integer in the affected interval before using the list.

The [primary calculation](logs/total12431.log) at 12431 finds $L_\Sigma(1-\epsilon_0)\ge0.6626356570667735$. The reduction to capacities costs at most $0.0000246202194518$. This leaves more than the requested $0.66247$. The single-color lower bound after the capacity cut is $0.2186140632601880$. The 8339 vertices have 22212 inheritance links and 42092 residual pairs. The gain before the payments at 5 and 7 is at least $0.0005314713420519$, and after them at least $0.0005255752840407$. The updated support weights and prices are checked by [total_demand.py](proofs/total_demand.py) and [inheritance.py](proofs/inheritance.py).

| Computation | Endpoint upper | Separation lower |
|---|---:|---:|
| [Original recurrence](logs/total12431.log) | .9999975882175110 | .0000024117824890 |
| [Complementary recurrence](logs/total12431-alt.log) | .9999942512307009 | .0000057487692991 |

Both matrix tests reproduce both results. See [dense](logs/total12431-dense.log) and [alternate dense](logs/total12431-alt-dense.log). Each endpoint below one excludes the stated minimum, giving $C_{90}\le12430$ under the comparison.

## 4. Two more prime intervals at minimum 10001

Repeat Sections 1–3 with the window parameters and the finite table through 4493. Use the unrestricted-tail argument and the two projections of [PRIME_WINDOWS.md](PRIME_WINDOWS.md). Between 4493 and the left endpoint keep the remaining primes with $\delta=1/2$. Above the right endpoint keep all primes through two billion with $\delta=0.48$, then use the infinite tail. Rebuild the two auxiliary bounds as in the window note. The charged window comparison uses the larger common cap $0.00054$ throughout.

| Omitted interval | Direct upper | Alternate upper | Required number through its right endpoint |
|---|---:|---:|---:|
| $(4547,250000]$ | .0004926812541058 | .0004927050487565 | 617 |
| $(4549,2000000]$ | .0005388361933560 | .0005388377715465 | 618 |

The final endpoints are at most $0.9999830146943977$ and $0.9999839795863995$. Thus at least 618 different primes at most two million divide the original LCM. Among those primes at least 593 exceed 100, at least 509 exceed 600 and one is at least 4561. All larger prime factors remain unrestricted. Combining this with [the seventh binary digit](HEIGHT.md), the part of the LCM supported on primes at most two million exceeds $1.183\cdot10^{1953}$. The fourth ternary digit is already included in the small-prime accounting.

Replays use [rank_total.py](proofs/rank_total.py). The four outputs are [direct](logs/long-windows.log), [alternate](logs/long-windows-alt.log), [dense](logs/long-windows-dense.log) and [alternate dense](logs/long-windows-alt-dense.log).
