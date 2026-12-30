# Exact joint losses for a prefix chain and one further digit

Fix a binary word and a trit. We may keep the word through any specified length and we may either include or delete the columns that use the trit. The six losses for lengths zero, one and two are the smallest instance of the problem below in which separate tests omit an inequality. Its statement requires only six numbers.

Use the rearrangement model of [IDEAL_LOSSES.md](IDEAL_LOSSES.md), including the permission to use an auxiliary axis. All columns and their labels are held fixed across all cutoffs. This note characterizes loss tables in that model. In an application to a specified continuation, necessity of the tests is unconditional under the comparison hypotheses, while the equality constructions are statements about the model.

## 1. A mod-four obstruction with a trit

Write $(A,B,C)$ for the losses on retaining zero, one and two low bits, with all trit columns deleted. Write $(A',B',C')$ for the corresponding losses with the trit columns present, **multiplied by $3/2$**. A row of three losses does not need to be nondecreasing.

For each row impose its own chain test
$$
                    A\ge0,\qquad 2B\ge A,\qquad 4C\ge A+2B           \tag{1}
$$
and the corresponding primed inequalities. Require also $A\le A'$, $B\le B'$ and $C\le C'$. The remaining test is
$$
                      \boxed{4(B-C)\le2B'-A'.}                     \tag{2}
$$
These conditions are necessary and sufficient. The table $(0,2,1)$ with primed row $(4,2,2)$ meets the separate chain and coordinate tests but violates (2) by four. The unscaled second row in that example is $(8/3,4/3,4/3)$.

Here is a direct way to see the extra inequality. Use the nonnegative functions on binary prefix ideals from the preceding note. Let $D$ be the value on the ideal with both parity nodes present, with no second digits and no trit. At the primed level this ideal has value at most $2B'-A'$ by submodularity. It has value at least $D$ by the trit test. Now adjoin all four second-digit nodes to the unprimed ideal. Each has increment at most $C-B$, the increment on its own one-parent path. Nonnegativity gives
$$
                       4(B-C)\le D\le2B'-A'.
$$
Thus the common hidden quantity $D$ cannot be replaced by separate favorable choices for the two observations.

## 2. General criterion in one pass

Take a prefix tree with depths $0,\ldots,D$ and branching $b_{i+1}$ from level $i$ to $i+1$. Define
$$
                r_i=1-1/b_{i+1}\quad(i<D),\qquad r_D=1 .
$$
The second axis has one step of branching $q\ge2$. Write $L_i$ for the loss before that step and $U_i$ for the loss after that step divided by $1-1/q$. The symbols $L,U$ in this note refer only to these losses.

**Theorem.** Starting with $s_{-1}=c_{-1}=0$, at level $i$ set
$$
 m_i=r_i(U_i-s_{i-1}),\qquad s_i=s_{i-1}+m_i .
$$
Test the three inequalities
$$
                 m_i\ge0,\qquad c_{i-1}\le L_i\le U_i.               \tag{3}
$$
If they hold set
$$
 c_i=\max\left\{r_iL_i+(1-r_i)c_{i-1},
                    \ L_i-(1/r_i-1)m_i\right\}.                     \tag{4}
$$
Then the table occurs if and only if all tests pass. The procedure takes linear time and a constant number of rational registers for membership alone.

**Two functions on the same ideals.** In the ideal description, average the labels of the second axis. Write $H_0(X)$ for its value when no such marker is present and $H_1(X)$ for the value with one marker divided by $1-1/q$. These are nonnegative submodular functions on the first tree. Adjoining all $q$ markers can increase the value at most $q$ times the increase on the first one. The resulting value is nonnegative, hence $H_0(X)\le H_1(X)$. Conversely any such functions extend to the two trees. At second-axis cardinality $k$ take
$$
 H(X,k)=
 \begin{cases}
   H_0(X)&k=0,\\
   (1-k/q)H_1(X)&k\ge1 .
 \end{cases}                                                        \tag{5}
$$
The successive differences at that axis are nonincreasing exactly when $H_0\le H_1$. At every fixed cardinality the first-axis requirement holds. The ideal theorem realizes these functions by columns.

**Necessity.** Use $C_i$ for the complete tree through $i$ and $N_i$ for the number of nodes in level $i$, with $N_0=1$. Write
$$
                 D_i^j=H_j(C_i)/N_i,\qquad j=0,1 .
$$
Here $C_0$ is empty. For either function, denote its path values by $Y_i$. Adding the $N_i$ new nodes after $C_{i-1}$ costs at most $N_i(Y_i-Y_{i-1})$. Each is compared with its own ancestor path by decreasing increments. Therefore
$$
 D_0^j=Y_0,\qquad D_i^j\le D_{i-1}^j/b_i+Y_i-Y_{i-1}\quad(i\ge1).
                                                                         \tag{6}
$$
Apply this to $H_1$. Inductively $0\le D_i^1\le U_i-s_{i-1}=m_i/r_i$. Indeed $(1-r_{i-1})(U_{i-1}-s_{i-2})=U_{i-1}-s_{i-1}$.

On the other row we have $0\le D_i^0\le D_i^1$. Starting with $D_0^0=L_0$, (6) implies inductively
$$
 D_i^0\le\min(L_i-c_{i-1},m_i/r_i).
$$
For the induction use $L_i-(1-r_i)D_i^0\ge c_i$ by the two displayed bounds. This proves (3), including the coordinate order from the path ideals.

For $D=2$ and two binary levels the first update gives $c_0=A/2$ since $A\le A'$. The next update gives
$$
       c_1=\max\{B/2+A/4,\ B-B'/2+A'/4\}.
$$
The last test $C\ge c_1$ gives (1) and (2).

## 3. Constructing all passing tables

For $0\le j\le D$ write
$$
             p_j(i)=
  \begin{cases}
        0&i<j,\\
        1/r_j&i=j,\\
        1&i>j .
  \end{cases}
$$
The upper row is the unique mixture $\sum_j m_j p_j$. We show that all passing tables are nonnegative combinations of the following pairs:
$$
          U_i=p_j(i),\qquad L_i=\mathbf1_{i\ge t}\,p_j(i),
                \qquad j\le t\le D+1.                              \tag{7}
$$
The case $t=D+1$ leaves the lower row zero. In a mixture the start index $t$ can be chosen separately for different fractions of one $m_j$.

At the beginning of step $i$ earlier starts contribute $c_{i-1}$. To fill $L_i-c_{i-1}$ first start
$$
                    x=\min\{m_i,\ r_i(L_i-c_{i-1})\}
$$
from the new mass at $i$. This contributes $x/r_i$. Take the rest from as yet unused earlier masses at rate one. If the rest is positive, the new mass has been exhausted. The availability test is then $L_i\le s_{i-1}+m_i/r_i=U_i$. The total that has started after this step is
$$
                 c_{i-1}+x+L_i-c_{i-1}-x/r_i=c_i
$$
by (4). Once started a mass remains active at all later steps. Assign the never-started portions to $D+1$. This proves the proposed decomposition.

**Realizing (7).** At $j<D$, for each node $v$ at depth $j$ write $n_v(X)$ for its number of children in the ideal $X$. The root is present by convention. Set
$$
     H_1(X)=\sum_{\substack{|v|=j\\v\in X}}
                       \frac{b_{j+1}-n_v(X)}{b_{j+1}-1} .
$$
This is a nonnegative modular function since the sum is a linear combination of the two level counts. It takes the values $p_j$ on paths. For $t=j$ use $H_0=H_1$, and for $t=D+1$ use zero. If $j<t\le D$, retain the summand for $v$ only if $X$ contains at least one depth-$t$ descendant of that particular node. This gives the required values on paths and $H_0\le H_1$.

For submodularity, sum instead over **all** $v$ at level $j$. For a missing $v$ the new condition already gives zero. Each summand is now a nonnegative decreasing modular function times the indicator of meeting a given set. To check (1) of the ideal note, if both ideals meet the set use modularity and the nonnegative value at their intersection. If only one meets it, use decrease on taking the union. If neither meets it all terms vanish. For $j=D$ use the cardinality of the last level for $H_1$, with only the two choices $H_0=H_1,0$.

**Extremality and pricing.** Normalize by $U_D=1$. The unique upper decomposition forces any convex decomposition of (7) to use the same $j$. At this $j$ the normalized lower entries $L_i/p_j(i)$, $i\ge j$, lie in the unit interval and each is zero or one on the displayed pair. Thus the pair is a vertex. There are
$$
                         (D+1)(D+4)/2
$$
vertices, nine at depth two. A signed linear objective on the two rows has its exact maximum on these vertices. For each $j$, maximize a suffix sum of its lower prices after $j$, also testing the empty suffix and the complete suffix with the factor $1/r_j$ on the first term. The upper-row objective has the same expression with just the complete suffix. Maintaining the suffix maximum while moving backwards takes linear time.


## 4. Exact arithmetic and a reproducible counterexample

[chain_and_trit.py](proofs/chain_and_trit.py) takes the **actual**, unscaled losses on both rows. It performs the normalization internally. The first command below rejects the table of Section 1. The second realizes an equality table with $j=t=1$. The third maximizes the left side of (2) less the right side per unit of full loss, expressed in the original units. Its optimum is zero.

~~~sh
python3 -B proofs/chain_and_trit.py --rows 0 2 1 8/3 4/3 4/3
python3 -B proofs/chain_and_trit.py --rows 0 2 1 0 4/3 2/3
python3 -B proofs/chain_and_trit.py --prices 0 4 -4 3/2 -3 0
python3 -B proofs/chain_and_trit.py
~~~

The default tests compare (3)–(4) with the explicit inequalities on all $5^6=15625$ normalized integer tables with entries from zero to four. They reconstruct all 1024 passing tables. They also compare the signed optimum with direct evaluation on every generator in 330 rational examples and test the ideal witnesses on four different trees. At binary depth three this enumerates 676 labelled ideals and checks 123788 local inequalities. See [the log](logs/chain-and-trit.log).
