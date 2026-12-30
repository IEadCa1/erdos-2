# Keeping the actual occupancy through three binary digits

Suppose a finite covering by distinct moduli has minimum at least $10001$. Write each modulus as $dr$ with $d$ its full part on primes at most $31$. Restrict to $d\le10^{13}$ and squarefree $r$ supported on $[37,749993]$. The following counts refer to original moduli.

| Number of prime factors of $r$ | Required rows |
|---|---:|
| 3 through 19 | 12,029,917,032,670 |
| 4 through 19 | 8,783,890,559,851 |

The second set is contained in the first. Hence **at most twelve trillion classes** suffices for the conditional bound $m_1\le10000$. The argument gives no general upper bound on the number of classes. The separate count of different rough parts in [MARKED_SAVINGS.md](MARKED_SAVINGS.md) remains valid without the restriction on $d$.

The difficulty in using a binary agreement calculation here is that completing the list of columns would erase the missing objects we want to count. We keep an unknown mass at **each end** of an agreement. A diagonal payment at a later vertex is proportional to its actual mass. After summation by parts it changes the weight of two neighboring binary depths in the counting argument.

## 1. Actual measures in upper boxes

Keep the notation of [MIXED.md](MIXED.md) Sections 1–5. Use the eleven initial primes through 31, the actual list through $L=1500000$ and the schedule in [census.py](proofs/census.py). Use the original upper tail $U$, with normalization at most $(1+h/Q)U$ on survivors. There is no projection or change of the input moduli. Perform the comparison through the ordering at 3 and the ordering at 2 on the actual list. For each odd support $T$, write $A_{T,e}$ for the root cost at binary exponent $e$, including the probability of the odd support. Set
$$
       A_T=A_{T,0},\qquad p_{T,e}=2^{-e}(A_{T,e}-A_{T,e-1})\quad(e\ge1).
$$
These $p_{T,e}$ are the integrals of the ordered binary increments. Use groups $e=1,2,3,\ge4$ and write $p_v$ for their grouped totals on a fixed support. The coefficient $K_T$ is kept outside these totals.

Obtain upper bounds $f_v\ge p_v$ from the **completed joint** recursion. Add every missing column in a common order, breaking ties the same way as on the actual list. A retained insertion into a larger input has at least its original value by increasing differences. All extra insertions have nonnegative value. This proves dominance for each depth separately. For a fixed positive depth use the upper endpoint of the completed value and the lower endpoint of its predecessor in the difference above. For the last group use the completed upper total for depths at least two, less the completed lower bounds at two and three. Only these inequalities and the bounds on $A_T$ use completion.

At each later vertex $v$, divide the actual ordered increment measure by $f_v$. Its mass is $a_v=p_v/f_v\le1$. Use the binary labels of the original columns, kept through their first three available digits. A vertex of capacity zero can be omitted. At an old vertex $i$, divide the actual first-assignment masses by the full allowance $q_i$ and put $a_i=1-y_i$. At all vertices use **subprobability** measures and give no label to the missing mass.

For level $t$ let $s_{i,t}$ have one entry per word of length $t-1$, the mass of the zero child less the mass of the one child. Use zero beyond a vertex's available depth. Then
$$
 \|s_{i,t}\|_2^2\le \|s_{i,t}\|_1^2\le a_i^2\le a_i .
$$
For a pair with lesser depth $l\le3$ the normalized agreement through that depth equals
$$
      2^l\sum_{|w|=l}\mu_i(w)\mu_j(w)
      =a_i a_j+\sum_{t=1}^l 2^{t-1}s_{i,t}\cdot s_{j,t}.                \tag{1}
$$
This follows by writing twice the sum of the two child products as the product of the sums plus the product of the differences. No independence of the actual assignments is needed.

## 2. Price both kinds of vacancy

Use the same mask coefficients $K_T,B_{Ti}$ and the same admissible thinning on every positive binary increment as in the mixed calculation. Let $q_i^-\le q_i$ be the downward old mass, and set
$$
 H_T=\sum_{i\perp T}q_i^- B_{Ti},\qquad
 G=U-Q+\sum_T(K_T-H_T)A_T+\sum_v K_{T(v)}p_v .
$$
Rounding down inside $H_T$ increases this upper comparison. Use the completed upper base at every support to verify
$c_i=1-\sum_{T\perp i}B_{Ti}A_T-U/Q\ge C=.865$ and $C\ge U/Q$. By (4)–(6) of the mixed calculation,
$$
                       G\ge C\sum_i q_i y_i+\mathcal E,
$$
where $\mathcal E$ includes the actual old-later contacts. In particular $G\ge0$.

Choose $0\le b_i\le C$ at the old vertices. Use $b_iq_i y_i$ for the old-old comparison in [TRANSPORT.md](TRANSPORT.md). Order the old assignments by increasing depth and within a depth by increasing $b_i/W_i$, where $W_i$ is the avoidance weight. For disjoint odd masks use at most $q_i b_j u_j$ on (1) for $i$ preceding $j$, where $u_j=q_j/W_j$. On a tie this permits the larger of the two directional products. The program uses lower endpoints for both factors in either direction. For an old-later pair use at most $q_i f_v B'_{Tiv}$ with the common safe price for the respective groups. Indeed the mass at $v$ in (1) is divided by the same $f_v$. The later box can be a strict upper bound without compromising this inequality. Discard pairs with both depths greater than three.

Denote the chosen nonnegative coefficients on (1) by $h_{ij}$, with one entry for each unordered pair. Let $H_o$ be their sum over old-old pairs, $r_i$ their incident sums, and $M_t$ the matrix with symmetric off-diagonal entries $h_{ij}/2$ on pairs of lesser depth at least $t$, zero elsewhere. For nonnegative diagonal vectors $d_t$, verify
$$
 M_t+\operatorname{diag}(d_t)+\tau_t w_t w_t^{\mathsf T}\succeq0,\qquad
               (\tau_1,\tau_2,\tau_3)=(1,1/8,1/32).
$$
Here $w_t$ is $w$ restricted to the vertices available at level $t$, extended by zero elsewhere. Put $d_i=\sum_t2^{t-1}d_{t,i}$. Use $a_i a_j\ge1-y_i-y_j$ on old-old edges and $a_i a_v\ge a_v-y_i$ on old-later edges. Apply the matrices to each contrast coordinate, using the norm bound of Section 1. This yields
$$
 G+\sum_{t=1}^3 2^{t-1}\tau_t\left\|\sum_j w_{t,j}s_{j,t}\right\|_2^2
                   \ge P+\sum_v\beta_v p_v ,                           \tag{2}
$$
where
$$
 \begin{aligned}
 P&=H_o-\sum_{i\ {\rm old}}d_i-
       \sum_{i\ {\rm old}}\big[r_i-d_i-(C-b_i)q_i^-\big]_+,\\
 \beta_v&=(r_v-d_v)/f_v .
 \end{aligned}
$$
In the old positive part the program also rounds down the available reserve. The rates $\beta_v$ may have either sign. At a later vertex the cost used above is $d_v p_v/f_v$, including any harmless extra diagonal on unavailable levels. The program stores each $h_{ij}/2$ in units of $2^{-60}$ and takes twice its value in the incident sums.

## 3. Eliminate the unknown contrast error

For $g_i=\sum_{T\perp i}B_{Ti}A_T$ let $g_i^+$ be a certified upper endpoint from the completed base. The pointwise nonnegative excess in Section 4 of the mixed calculation gives (7) there for the same actual assignments. In that test take the sign of each coordinate of the combined contrast vector independently on its two children, with opposite signs within a pair. This is a mean-zero function of magnitude at most one. It bounds the entire $\ell^1$ norm at level $t$ by $G+U$, using the exact weights $(1-g_i)q_i$ at old vertices and $K_T f_v$ at later ones.

Use the midpoint $(1-g_i^+/2)q_i^-$ instead of the unknown old weight. Round both kinds of weights down to units $1/S$, $S=2^{60}$. With $m=4096$ old and $m$ later vertices, it suffices to take
$$
  \epsilon=U+\frac12\sum_i q_i^+ g_i^+ +4m/S,\qquad
  \left\|\sum_j w_{t,j}s_{j,t}\right\|_2 \le G+\epsilon .
$$
The old mass rounding costs less than one unit per old vertex, and the final weight rounding costs less than one per vertex. This argument requires no lower bound on the actual base.

Put $g=G-\sum_v\beta_v p_v$ and $B=\sum_v(\beta_v)_+ f_v$. Then $0\le G\le g+B$. From (2) get
$$
                        g+\tfrac{11}{8}(g+B+\epsilon)^2\ge P .          \tag{3}
$$
The left side increases on $g\ge-B$. Integer bisection verifies $g\ge-0.0034131867705386$. This does not posit a preliminary small gap for the incomplete list.

## 4. Move the charge into the history weights

On each support abbreviate the four later rates by $\beta_1,\beta_2,\beta_3,\beta_4$, using the fourth at every deeper level. Summation by parts gives
$$
 g=U-Q+\sum_{T,e\ge0}\frac{\omega_{T,e}A_{T,e}}{2^{e+1}},\qquad
 \begin{aligned}
 \omega_{T,0}&=K_T-2H_T+\beta_1,\\
 \omega_{T,e}&=K_T-2\beta_e+\beta_{e+1}\quad(1\le e\le3),\\
 \omega_{T,e}&=K_T-\beta_4\qquad(e\ge4).
 \end{aligned}                                                        \tag{4}
$$
For instance the positive depth $e$ receives $(K_T-\beta_e)2^{-e}$ from its own increment and $-(K_T-\beta_{e+1})2^{-e-1}$ from the next. The full scalar majorant now uses the positive weights $\omega$. Some exceed one, with maximum at most $1.0110882860944980$.

Let $J_\omega$ denote that full scalar majorant before the tail and subtraction of $Q$. Apply the missing-row method of [COUNTING.md](COUNTING.md) Sections 2–3 and the marked recursion in [MARKED_SAVINGS.md](MARKED_SAVINGS.md), using just the difference between the scalar and actual joint recursions there. The old packet payment of that note is omitted entirely. Its deficit budget has already been used in (2). On the two **lower savings only** use $\widehat\omega=\min(1,\omega)$. To see why, at a fixed smooth root the full scalar value minus the actual joint value is nonnegative and at least the sum of the charge for missing rows and the extra saving. Multiplying this difference by $\widehat\omega$ only weakens the lower bound after weighting by $\omega$. The old per-object upper estimate uses $\widehat\omega\le1$. Consequently
$$
                    g\le U-Q+J_\omega-V-D+\lambda n,                  \tag{5}
$$
where $V$ is the total price before deleting present rows, $D$ is the marked saving and $n$ counts present eligible rows. The estimate still uses the original tail. No completion has entered the quantity on the left.

## 5. Integer replay

Choose $\lambda=2^{-101/2}$. Use the log grid of denominator 128 with terminal index 6464. For the short-range marked calculation round $16 S\lambda$ up to $11586$ by checking consecutive squares around $2^{27}$. The source floor $1/16$ and all band endpoints are as in the earlier row calculation. Within each support the new tables record the exact binary exponent truncated at four. Index only the divisor bins reached by some smooth integer at most $10^{13}$. Every divisor of such an integer is itself on that list. A separate pass builds the list of bins and every later access checks membership.

The [replay log](logs/active-count.log) gives $U-Q+J_\omega\le .0962872028545197$. Combining (3) and (5) leaves at most $.0997003896250583$ before savings. The exact integer numerators of the savings in units $1/S$ are

| Degrees | $S V$ lower | $S D$ lower | $n$ lower |
|---|---:|---:|---:|
| 3–19 | 109437970945550644 | 14219342643634440 | 12029917032670 |
| 4–19 | 106968360568357215 | 14338578794046435 | 8783890559851 |

For the positive margin $a=V+D-(U-Q+J_\omega-g_{\rm lower})$ the answer is $\lceil\sqrt{2^{101}a^2}\rceil$. The comparison uses exact rational endpoints before decimal display. The integer inequality at $10^{13}$ rows has normalized endpoint at most $.9987251370301008$.

~~~sh
python3 -B proofs/active_count.py
~~~

The [driver](proofs/active_count.py) recomputes the actual comparison's boxes and the scalar upper table. The [three-level calculation](proofs/three_active.py) checks all contact capacities and uses [integer panels](BLOCK_CHECK.md) for the three forms of order 8192. The [row calculation](proofs/active_census.cpp) and the [marked calculation](proofs/active_savings.cpp) use only integer operations. The optimizer is unnecessary.
