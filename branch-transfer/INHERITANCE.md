# Keeping color information when a support grows

This note strengthens the three-color argument of [COLORS.md](COLORS.md). The later increments on two supports came from a common list of labeled columns. When a prime is adjoined to the support, every previously present column still has its original ternary residue. We retain a quantitative consequence of this fact, even after reducing the masses to a list of prescribed capacities.

There are two steps. First we show that the reductions of mass can be made in a useful order. The only budget test on a target with many incoming links involves the **three largest** fractions. Second we use the resulting conditional color laws to test additional inequalities, with the same matrix dimension as before. The argument extends to an arbitrary number of colors.

## 1. A weighted demand before assigning the labels

Use the notation of Sections 1–3 and 5 of [TRIADIC.md](TRIADIC.md). The cutoff of the original table is $K=12465$. In the stronger calculation the initial deletions and enlargement have the bounds of [REUSE.md](REUSE.md). All old probabilities continue to use just the retained old list. The symbols $T$ and $H=T+3$ are supports excluding and including 3 respectively. Write $k_T=K_{T+3}$ for the coefficient on $H$ in [MIXED.md](MIXED.md), so $0<k_T\le1$. Distinguish this number from the coefficient $k_{Ti}$ on an anchor $i$.

In a given real color, instead of bounding $(Lw)_T$ by one, increase the array $w_T(x,y)$ to $W_{T+3}$ **before** applying $L$. This is a valid increase of the sum by the nonnegativity of $L^\mathsf T f$ at every $x,y$. Use the actual unweighted integral $U_T$ of the enlarged miss at 3 as in the ternary note. For the survivor mass $R_c$ this gives
$$
 \begin{aligned}
 \frac{\theta Q_A-J_0}3-O_c
    &\le R_c\\
    &\le \sum_T k_T\left(U_T/2+M_{T,c}\right)
                             +E_{\rm old}+\text{scaled tail}.            \tag{1}
 \end{aligned}
$$
We take $E_{\rm old}=1/12464+1/12441$ here. The integrated test uses a slightly sharper allowance for those same two rows. This argument does not require any ternary uniformity of the old even assignments.

For later vertices take as raw mass $u_{T,c}=k_T M_{T,c}$. Write
$$
 d_T=k_T\left(V_{T+3}^+-V_T^-/2\right),\qquad
 L(\theta)=\frac{\theta Q_A-J_0}3-\frac12\sum_T k_T V_T^+
                                 -E_{\rm old}-E^*.                     \tag{2}
$$
All $V^\pm$ come from the original table, with the probabilities of their supports. Use $E^*=0.00056$ for the enlargement and the tail. Equation (5) of the ternary note gives
$$
 \left(\sum_c u_{T,c}-d_T\right)_+\le
     k_T\left(\Delta_{T+3}+(V_T^++\Delta_T-U_T)/2\right).
$$
The right side is nonnegative. For **any** choice of trimmed color masses with total $\min(\sum_c u_{T,c},d_T)$ this also bounds the loss on each individual color. Thus the $U_T$ terms cancel in (1). Since $k_T\le1$ we need only the unweighted enlargement bound used in (2).

Use the three types of [COLORS.md](COLORS.md). On the two old types use the actual masses and their old full allowances $d_i$ as before. On a later vertex of mask $T$ use $d_i=d_T$. The price file supplies capacities $c_i>0$ on its selected vertices. Complete it by zero elsewhere and set
$$
       U=\sum_i(d_i-c_i)_+,\qquad B=\sum_{i\in I_0}(c_i-d_i)_+,
$$
where $I_0$ denotes the anchors. At each vertex trim its raw mass down to its proposed capacity whenever necessary. By the preceding estimate and $(a-c)_+\le (a-d)_+ + (d-c)_+$ the **total remaining mass in each color** is at least $L(\theta)-U$, whatever the distribution of losses among the colors.

Take $\epsilon_0=0.0012$. If $1-\theta\ge\epsilon_0$ use the first term in (3) of the ternary note, in which the weighted integrals already occur. This gives at least
$$
                  \epsilon_0[3L(Q_O/Q_A)-U_o],                         \tag{3}
$$
where $U_o$ is the sum of all old allowances at 3. We applied (1) before any trimming to certificate capacities. In the other case, verify
$$
 L(1-\epsilon_0)-U\ge L_0=0.21860>U_o,\qquad
                  3L_0-U_o\ge(\rho+1/3)Q_A
$$
with $\rho=1/10$. The earlier odd and even payments therefore remain available under Section 3 of the ternary note. The second term of its (3) now uses rate $k_{Ti}/k_T$ against a later vertex, since the factor $k_T$ was included in its mass.

## 2. Trimming a family of measures while retaining prescribed links

Here is the general finite lemma. Let the vertices of an acyclic directed graph carry nonnegative raw weights $u_{ia}$ on $q$ colors and capacities $c_i>0$. A link from $j$ to $i$ is labeled by $r_{ij}\in[0,1]$. Require
$$
    \frac{u_{ia}}{c_i}\ge r_{ij}\frac{u_{ja}}{c_j}
       \quad\text{for every color }a.                                 \tag{4}
$$
Suppose at every vertex the sum of the largest $q$ incoming fractions is at most one, using the whole list if shorter.

**Lemma.** There exist $0\le v_{ia}\le u_{ia}$ with $\sum_a v_{ia}=\min(c_i,\sum_a u_{ia})$ and with (4) still true for the $v$.

**Proof.** Process vertices in topological order. At the current vertex the necessary lower mass of color $a$, in units of $c_i$, is
$$
                         m_a=\max_{j\to i} r_{ij}v_{ja}/c_j .
$$
Use zero for an empty maximum. The lower mass fits the available color by (4). Choose one maximizing parent for each positive $m_a$. There are at most $q$ distinct chosen parents. For each parent the total of its contributions over the colors for which it was chosen is at most its own fraction, since $\sum_a v_{ja}\le c_j$. The sum over all chosen parents is at most one. Fill the rest of the required mass from the unused color amounts in any order. This proves the induction.

The test on the incoming list is sharp if only (4) and the separate parent capacities are available. In a star put one full parent on each of as many distinct colors as there are terms in the largest-$q$ sum. Put zero on the other parents. Put exactly the required lower amounts at the center. If their sum exceeds its capacity then the unreduced data meet (4), but no reduction retaining all the parent totals can satisfy it.

### Why the links are legal here

Use the lemma at selected later vertices, adding just one prime at each step. For $T=S+p$, $p$ any old prime above 3 outside $S$, the two raw increments obey
$$
                       (p-1)M_{T,a}\ge M_{S,a}.
$$
Indeed hold $x,y$ fixed and condition on every other old exponent. For each positive value of the $p$-exponent, both the input missing 3 and the vector of new columns involving 3 grow coordinatewise relative to the miss at $p$. Common columns still have the same prescribed digits. Increasing differences give the desired comparison on that root. The support probabilities have ratio $1/(p-1)$. Integrate on the same real color. The argument works for each removed prime, regardless of the order chosen for the support-tree calculation.

At a link from the later vertex $j$ of mask $S$ to $i$ of mask $T$, check the exact inequality
$$
                  r_{ij}(p-1)c_i k_S\le c_j k_T .                        \tag{5}
$$
It implies (4). Check the largest-three budget at every selected child. Trim the old masses as in Section 1 without any links. Since the resulting totals are at least $L_0$ in all three colors and the old total is strictly smaller than $L_0$, we can now scale down **all** later entries of a fixed color by a common factor to give exactly $L_0$ in that color. This preserves every link. Scaling each support separately could destroy (4).

## 3. Four types of local inequalities

Use the resulting masses $v_{ia}$ at the selected vertices. With the same regular triangle $e_a$ of unit vectors set
$$
 a_i=\sum_a v_{ia}/c_i,\qquad t_i=1-a_i,\qquad
 z_i=\sum_a(v_{ia}/c_i)e_a.
$$
We have $0\le t_i\le1$ and $\|z_i\|^2\le1-t_i$. The last common scaling gives the exact identities
$$
              \sum_i c_i z_i=0,\qquad
              \sum_i c_i t_i=V:=\sum_i c_i-3L_0 .                    \tag{6}
$$
In the earlier method the balance had to pay for the lost mass. Here the trimming occurs before the last scaling. The price for this change is the subtraction of all $U$ in each of the three color demands.

Use any of the following expressions as nonnegative inequalities.
$$
\begin{array}{ll}
 \text{Pair}&1-(t_i+t_j)/2+2z_i\cdot z_j,\\
 \text{Triple}&1-t_k/2+z_i\cdot z_j-z_i\cdot z_k-z_j\cdot z_k,\\
 \text{Link}&(1-r)^2-(1-r)t_i+(2r-r^2)t_j-\|z_i-rz_j\|^2,\\
 \text{Residual}&1-r-t_i+r t_j+2(z_i-rz_j)\cdot z_k .
\end{array}                                                         \tag{7}
$$
In the last two rows $r=r_{ij}$ belongs to a checked link. The first two rows improve on the corresponding inequalities of the earlier note.

* For the pair use $a_i a_j+2z_i\cdot z_j\ge0$ and $a_i a_j\le (a_i+a_j)/2$.
* For the triple use the original filled-color inequality when vertex $k$ has mass one. When the mass at $k$ is zero, $1+z_i\cdot z_j\ge1/2$. Interpolate linearly, allowing zero masses at the other two vertices.
* The vector $z_i-rz_j$ is from nonnegative color masses of sum $b=1-r-t_i+r t_j$. Hence its squared norm is at most $b^2$. With $u=1-r+r t_j$, we have $0\le t_i\le u$ and $u\ge1-r$. Therefore
$$
     b^2\le u^2-u t_i\le(1-r)^2+(2r-r^2)t_j-(1-r)t_i .
$$
* For the last row fill the vacancy at $k$ uniformly. Its overlap with the nonnegative residual measure is nonnegative. Three times that overlap equals $b+2(z_i-rz_j)\cdot z_k$.

## 4. One scalar check after the matrix

Write each expression of (7) as $b_e-\sum_i A_{ei}t_i+\langle E_e,ZZ^\mathsf T\rangle\ge0$ with row vectors $z_i$ in $Z$. Some $A_{ei}$ are negative. Choose nonnegative fees $f_e$ and nonnegative diagonal prices $D_i$. Keep the edge prices $h_{ij}$ and the definitions $H_i,H,A_h$ of [COLORS.md](COLORS.md) with the new later rate from Section 1. Test
$$
 \mathcal H=A_h+\operatorname{diag}(D_i)+cc^\mathsf T/8
                                  -\sum_e f_e E_e\succeq0.           \tag{8}
$$
For example, the link row adds $f_e(e_i-r e_j)(e_i-r e_j)^\mathsf T$ to the matrix, where here $e_i,e_j$ are coordinate vectors of the vertex space. The residual row subtracts $f_e$ on $ik$ and adds $rf_e$ on $jk$, with the transposes.

For the small-loss case the new price is bounded from below by
$$
 H-\sum_e f_e b_e-\sum_i D_i-\rho B-\ell V
 -\sum_i\left(H_i-D_i-\rho c_i\mathbf1_{i\in I_0}
                         -\sum_e f_e A_{ei}-\ell c_i\right)_+,      \tag{9}
$$
where $\ell=1/400$. Indeed take the inner product of (8) with $ZZ^\mathsf T$, using (6) and (7). Use the *original* $D_i$ for the norm bound. The diagonal added by a link already has a fee in (7). The remainder is the scalar positive-part estimate of Section 3 of the color note. Its anchor term uses $\sum_{i\in I_0}(d_i-u_i)\ge \sum_{i\in I_0} c_i t_i-B$, where $u_i$ is the original assigned mass. The rank-one term vanishes by (6).

Use the lesser of (9) and (3). Before adding this price to the main estimate, perform the reductions and edge charges at 5 and 7 in Section 5 of the ternary note. The same pointwise bound $B_T^*$ works because the anchors and $\epsilon_0$ are unchanged.
