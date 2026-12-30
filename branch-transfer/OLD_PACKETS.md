# Old binary cylinders before any later-column charges

This is a local addition to the number-of-rows and reciprocal-sum comparisons. It applies at minimum 10001, with all primes through 31 in the initial block. It recovers compulsory collisions amongst the original even moduli using only the deficit left in these two estimates. A general comparison which is already charging the same contacts cannot add this amount again.

Write $O$ for the old odd primes, $W_S=Q_{O\setminus S}$, $\lambda=Q_O/s_O$ and $S_i$ for the odd support of an old modulus $m_i$. For the definitions of $Q$ and survival $s$ see Sections 4–6 of the main article. All old rows we sum over are the allowed candidates, actual or missing. The base calculation in [count_base.py](proofs/count_base.py) checks, separately for each schedule, that the following amount is still available after forming the effective scalar weights and bounding the tail,
$$
               C\sum_{i\text{ even}}\ell_i,\qquad C=0.865,\quad
               \ell_i=q_i-x_i,\qquad q_i=W_{S_i}/m_i.                     \tag{1}
$$
The $x_i$ are scaled first assignments to old even rows after avoiding all old odd rows. Missing rows have $x_i=0$. Order the even rows by increasing binary depth, then by increasing support mask within a depth. On the actual binary cylinder a first assignment at depth $d_i$ has conditional density $2^{d_i}x_i$ by that order.

## 1. What can be charged even at an absent target?

Group old even rows by $S_i$ and by binary depth $1,2,3,\ge4$. Denote the allowance and reciprocal sum of group $v$ by $q_v$ and $u_v$. Candidate $i$ uses a label fixed modulo $2^{d_i}$, arbitrary if the row is missing. For an old target $j$, keep earlier rows of depths at most three in strictly earlier groups with disjoint odd supports. Write
$$
    H_j=\sum_{\substack{i\ {\rm kept}\\
                     a_i\equiv a_j\bmod 2^{d_i}}}2^{d_i}x_i ,
$$
where $a_i$ is the row's residue. Denote by $U$ the full reciprocal sum of the old odd candidates. Let $L_S$ be the reciprocal sum of those which are missing and meet $S$.

At a present target, the projection in [PROJECTION.md](PROJECTION.md) gives
$$
 m_j\ell_j\ge W_{S_j}-\lambda s_{O\setminus S_j}+H_j
             \ge W_{S_j}L_{S_j}/(1+U)+H_j.                            \tag{2}
$$
The last inequality uses the avoidance ratios of [DENSITY.md](DENSITY.md) Section 7, giving $\lambda s_{O\setminus S}\le W_S/(1+L_S)$ by multiplying the ratios and counting a missing odd modulus on the first removed prime it meets.

Choose $z=33/500$. At each group use a rate $\gamma_v$ between the specified minimum
$$
                  (.805,\ .810,\ .835,\ .865)
$$
for its depth and $C$. Then for a target in group $v$, present or absent,
$$
 \gamma_v m_j\ell_j\ge \gamma_v W_{S_j} L_{S_j}/(1+U)+
            \gamma_v H_j+z\mathbf1_{\{j\text{ absent}\}}.                \tag{3}
$$
For a missing row the left side is $\gamma_v W_{S_j}$. It suffices to check
$$
  .805\,\min_S W_S/(1+U)
        \ge z+C\sum_{d_i\le3,\ i\ {\rm even}}2^{d_i}q_i .
$$
The last sum is at most $.3581401728741219$. This direct check is the reason for limiting earlier rows to three binary digits. A later row can carry an arbitrarily deep binary word.

## 2. Packets of rows of different depths

At every positive-weight group draw one candidate $i$ with probability $q_i/q_v$. Mark it occupied with conditional probability $x_i/q_i$. Use independent draws between groups for this calculation, with the actual assignments and residues already fixed. Write
$$
                     y_v=\sum_{i\in v}\ell_i/q_v .
$$
The price from (3) on an ordered pair $v<w$ of disjoint odd supports, $d_v\le3$, is
$$
  2^{d_v}q_v u_w\gamma_w\,
       \Pr(v\text{ occupied, agreement through digit }d_v).           \tag{4}
$$
This is obtained by summing over the earlier row and the later target. The target's status is immaterial in (4). The distribution on its candidates must use the same full allowances as when that vertex acts as an earlier endpoint.

Use packets with pairwise disjoint odd supports, in ordered groups of the following depths.
$$
            (1,1,>1),\qquad (1,2,2,>2),\qquad(1,2,3,3,>3).
$$
Every such packet has a pair agreeing through its shorter depth. For example, after avoiding the first row of a quadruple, all other rows would have to use the opposite parity. The three remaining words cannot occupy different residues of that parity modulo four. More generally let $t$ be the penultimate depth. Truncate the last word to length $t$. The binary cylinders occupy a total of $2^t+1$ slots among the $2^t$ possible words. A collision in the truncated words is a true match at the shorter original length, since at most one row was truncated.

Put a nonnegative charge $f_P$ on each packet. At every pair the sum of all packet charges using it must be at most the coefficient of (4). Whenever every group except possibly the last is occupied, some listed contact is paid. The contribution from $P$ is therefore at least
$$
                    f_P\left(1-\sum_{v\in P\setminus\{\rm last\}} y_v\right).
$$
To pay for unoccupied draws, put $b_v=\sum_{P\text{ using }v\text{ before last}} f_P$. With $0<q_v^-\le q_v$ an integer-grid lower endpoint, take
$$
                     \gamma_v=C-b_v/q_v^- .
$$
Set $b_v=0,\gamma_v=C$ at an unused group with zero lower mass. Then $(C-\gamma_v)q_v y_v\ge b_v y_v$. The verifier constructs all capacities using only the lower rates and requires the final $\gamma_v$ to dominate those rates. It follows that the full sum of packet charges is an unconditional deduction from (1).

## 3. Sharing the budget with the earlier reciprocal-sum argument

Let $a_T$ now denote the full reciprocal sum of the old odd candidates of support $T$. In the total reciprocal calculation assign each missing odd candidate in $T$ the fraction
$$
      b_T=\min\left(z,\ \frac{1}{1+U}
                   \sum_{v:S_v\cap T\ne\varnothing}\gamma_v q_v\right)
$$
of its reciprocal. This is paid by the first term of (3), after interchanging summations. Missing even candidates receive $z/m_j$ by its last term. When actual old moduli are included on the left with rate $z$, the old contribution to the right becomes
$$
                R_{\rm old}=z\sum_v u_v+\sum_T b_T a_T .
$$
The packet deduction $P_{\rm old}=\sum f_P$ is still available. For a calculation omitting some old moduli on the left, drop all of $R_{\rm old}$ and keep just $P_{\rm old}$. This applies in particular to both number-of-rows tests.

## 4. Reproduction

[old_packets.py](proofs/old_packets.py) uses $2^{-60}$ as the unit for allowances, lower directed rates times reciprocal sums, and prices. All floors are in the stated direction. For each of the two equal-depth groups in turn as a pair, add the earlier vertices in increasing order of depth and then try deeper groups, charging the smallest residual capacity on the edges and vacancy budgets. The search order has no bearing on validity.

| Depth of the repeated level | Packets with positive price | Price in units $2^{-60}$ |
|---:|---:|---:|
| 1 | 46183 | 283674663272703 |
| 2 | 30046 | 109747138515528 |
| 3 | 744 | 904796307832 |

Hence $P_{\rm old}\ge .0003420238034596$ and $R_{\rm old}\ge .0124188673049717$. The latter replaces the old-row amount of the earlier density proof. [The replay](logs/old-packets.log) also enumerates all 4232 binary choices on the three truncated packet shapes.

~~~sh
python3 -B proofs/old_packets.py
~~~
