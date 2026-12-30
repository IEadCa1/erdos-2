# How many levels and how many words must be tested?

This note concerns exact consistency of low-digit data. The application to covering systems is as a source of inequalities, as in Sections 9b–9f of *Residue contrasts in distinct covering systems*. The obstructions here are to local tests. None is a covering system.

Two different limits occur.

* For **three words** with binary digits at $D\ge2$ levels, the full-dimensional prefix-agreement polytope has
  $1+3D(D+1)/2$ vertices and $(4^D+8)/3+3D$ facets. A test for all these facets takes linear time in $D$ with exact arithmetic. For every $D\ge3$, there are inconsistent data that pass after deleting *any one level*, both for agreement probabilities and for signed products.
* At **modulus four** the number of words needed is unbounded. For every odd $n\ge5$ we give data on $n(n+1)/2$ words. Every proper subset of the words has a joint mod-four distribution. Even on the full set each of the two signed matrices separately has a distribution of signs. The two matrices cannot come from one law of residues.

There is a third distinction when the inputs have to come from a fixed number of equally weighted samples. Section 2 gives a decision algorithm and a sharp bound.

## 1. Agreement coordinates

Let the alphabet sizes be $k_1,\ldots,k_D\ge2$. For a joint law of three words, $A_{r,t}$ is the probability of agreement through level $t$ on pair $r\in\{12,13,23\}$. Digits are taken from low to high. Write $A_{r,0}=1$,
$$
 m_{r,t}=A_{r,t-1}-A_{r,t},\quad
 g_{r,t}=2A_{r,t}-A_{r,t-1},\quad
 M_t=\sum_r m_{r,t}.
$$
Vectors without a pair subscript have the three entries in this order. Use $\sigma_r$ for the sign vector positive on $r$ and negative on both other pairs, and $\sigma_+$ for the all-positive vector. Define
$$
 L_r(m)=\sigma_r\cdot m,\quad
 e_t=\max(0,\max_r L_r(m_t)),\quad E_t=\sum_{s=1}^t e_s .
$$
The agreement polytope is the convex hull of deterministic indicator vectors in $\mathbb R^{3D}$. A vertex has all words together until a first split. It may then keep one pair together until a second split, or stay with that pair. If the first split has at least three available children it may instead separate all three immediately. These possibilities give
$$
  1+3D(D+1)/2+\#\{t:k_t\ge3\}
$$
distinct zero-one vectors. Each is extreme because a convex combination attaining each of its coordinates must use that same vector.

## 2. A single state variable and exact sample sizes

The five possible partitions are $A$ (all together), $B_r$ (just pair $r$ together), and $Z$ (all distinct). Use the current amount $x$ in state $A$ as a state variable. All other amounts are determined. Before level $t$ they are $A_{r,t-1}-x$ and $1-\sum_r A_{r,t-1}+2x$. In the discussion of integer populations, multiply the probabilities including the total mass one by the proposed population $q$.

Let $x'$ be the new amount in $A$, and $w=x-x'$. The following is the exact transition criterion from any feasible preceding state, under pair monotonicity:
$$
\begin{aligned}
 0\le x'&\le\min\{x,\min_r A_{r,t}\},\\
 w&\le\min(M_t/2,M_t-\max_r m_{r,t}),\\
 x+2x'&\le\sum_r A_{r,t} &&\text{when }k_t=2 .
\end{aligned}\tag{1}
$$
For integer populations require $x,x'$ to be integers. The amounts sent from $A$ to $B_r$ must lie in
$$
   [(w-m_{r,t})_+,\ A_{r,t}-x'].
$$
The remaining mass needed for pair $r$ comes from its old one-pair state. The intervals are nonempty by the preceding state and the first line of (1). The lower endpoints sum to at most $w$ exactly when $2w\le M_t$ and $w\le M_t-\max_r m_{r,t}$. This follows by considering all subsets of one, two, or three positive summands. At a binary split the upper endpoints must also sum to at least $w$, which is the last line of (1). With more children any excess goes directly to $Z$. These conditions suffice by filling intervals consecutively. The construction uses integers throughout when all endpoints are integers.

**Greedy rule.** Take $x_0=q$ in population units. At each step take
$$
 x_t=\max\left(0,x_{t-1}-\min\{\lfloor M_t/2\rfloor,
                                       M_t-\max_r m_{r,t}\}\right). \tag{2}
$$
Then check (1). Taking less mass into the next step makes all later upper bounds easier and can only lower the next required minimum. Induction shows that this constructs a population whenever one exists. Over the reals start at one and omit the floor. This gives another proof of the flow characterization in [TRIPLES.md](TRIPLES.md). In particular it justifies the criterion with a mixture of binary and larger alphabets.

If $q$ is the least common denominator of a rational input, every equally weighted realization has size divisible by $q$. The real rule uses half-units of $1/q$, since $M_t/2$ is the only possible new denominator. Every feasible input can therefore use either $q$ or $2q$ atoms, and (2) determines which size is minimal. For one binary digit with all three agreements $1/2$, exactly four equally weighted atoms are needed. The all-together probability is $1/4$. Even three ternary levels can require doubling, as in the example $A_1=(2,2,2)/3$, $A_2=(1,1,1)/3$, $A_3=(0,1,1)/3$. Formula (2) fails at the final step for $q=3$ and succeeds for $q=6$.

## 3. An irredundant description

For $t\ge2$, let $\alpha_s\in\{0,12,13,23\}$ be a choice at each $2\le s<t$, where $L_0=0$. List the inequalities
$$
 1+\sigma\cdot g_t-\sum_{2\le s<t} L_{\alpha_s}(m_s)\ge0. \tag{3}
$$
Use all $\sigma_r$ and, at a binary level, $\sigma_+$. Include the same tests at $t=1$ with empty sum. Also include $m_{r,t}\ge0$ for $t\ge2$ and $A_{r,D}\ge0$. The last three inequalities are omitted for a single binary digit.

These inequalities suffice. Indeed the three first-level signed tests give $e_1=0$ and imply $m_{r,1}\ge0$ by addition. In the one-digit binary exception the all-positive inequality combined with a signed test gives $A_{r,1}\ge0$. Maximizing over the independent earlier choices in (3) yields the three-word criterion of [TRIPLES.md, Section 2](TRIPLES.md). In particular, a violated inequality can be found by keeping one running total and a maximizing choice for each earlier level.

**Facets.** Each listed inequality has a point where it is tight and all the others are strict. Here are the details. Put $\epsilon=1/(100D)$. Start with $m_1=(1/2,1/2,1/2)$ and all later $m_s=(\epsilon,\epsilon,\epsilon)$. This is an interior point. For a chosen inequality at level $t$, make these changes.

1. At a level $2\le s<t$ used in (3), change the entry at $\alpha_s$ to $3\epsilon$ if $\alpha_s\ne0$. This gives precisely that unique maximizing choice. Use the original row at choice zero.
2. Just before the target write $x$ for the mass still all together and $b_r=A_{r,t-1}-x$. At the first step use $x=1,b_r=0$. At later target steps the preceding construction has $x>1/5$ and every $b_r>1/5$. Indeed after the first step they are $1/4$ each, and each later step before the target consumes at most $3\epsilon$ from any of those amounts. The all-distinct mass is $E_{t-1}$.
3. For a target with sign $\sigma_r$ put $m_{r,t}=b_r+2\epsilon$, both other entries $\epsilon$. For the all-positive sign take $A_{r,t}=x/3$ for each $r$. To target a step inequality, set the indicated $m_{r,t}=0$ and the other two to $\epsilon$. To target a last-level nonnegativity set the indicated $A_{r,D}=0$ and use $m_{s,D}=2x/3$ on the other two pairs.
4. After the target use the original equal changes of size $\epsilon$.

To verify strictness at the signed targets, the signed slacks after subtraction of $E_{t-1}$ are
$$
   2(b_r-L_r(m_t)),\qquad 2\left(\sum_r A_{r,t}-x\right)
$$
for the distinguished and all-positive forms. These identities follow by substitution while $x>0$. The first construction saturates only the indicated distinguished form. The remaining common mass is $x-2\epsilon>0$, and the indicated one-pair state becomes empty. Equal positive changes at the next step restore strictness even at that pair. The second construction leaves $x'=0$, with all three pair amounts positive, and only the all-positive test tight. From then on the true $Z$ mass is at least the debt $E$ and every later signed test is strict. At a zero step entry the two equal positive changes give no positive excess and all $b_r$ were positive. At a last-level target the indicated signed slack is $2x/3$ and, if present, the all-positive slack is positive since the other two $b$'s sum to more than $x/3$. For the single ternary-level case there is no all-positive test. All unused coordinates stay positive. These checks prove the claim.

The strict interior gives dimension $3D$. A point on just one nontrivial supporting inequality has a relatively open neighborhood in its hyperplane within the polytope. Thus each row defines a different facet. For $b_t=\mathbf1_{k_t=2}$ and $D\ge2$ the count is
$$
  3D+(3+b_1)+\sum_{t=2}^{D}(3+b_t)4^{t-2}.
$$
At all binary levels this is $(4^D+8)/3+3D$, giving $14,33,100,359,1386$ at depths two through six. At depth one the counts are four and six for two and at least three children, respectively.

## 4. Every level can matter

Choose the final level $t=D\ge3$. Alternate $r_s=12,13,12,13,\ldots$ from $s=2$ through $D$. Use $\sigma_{r_D}$ and all earlier $\alpha_s=r_s$ in (3). Its normal in agreement coordinates is
$$
 -\sigma_{r_2},\quad
 \sigma_{r_s}-\sigma_{r_{s+1}}\ (2\le s<D),\quad
 2\sigma_{r_D}.
$$
No level vanishes. In signed coordinates use $A_s=(A_{s-1}+g_s)/2$. The first normal has component at pair 23 at least $1/4$. At $2\le s<D$ the component at $r_s$ is at least $1/2$, since its leading coefficient is $1/2$ and the remaining alternating tail starts positively. The last coefficient vector is $\sigma_{r_D}$.

Start at its isolated witness in Section 3 and decrease $A_{r_D,D}$ by $\delta=\epsilon/64$. The selected inequality fails by $2\delta$. In either coordinate system, delete any one level. To complete the remaining data, change one entry on that unobserved level by $2\delta$ divided by its corresponding signed normal coefficient. Choose a component of magnitude at least $1/4$. This restores equality and changes none of the observed rows.

Every other inequality at the starting point has slack at least $\epsilon$. In (3) the runner-up choice at any earlier level loses at least $\epsilon$. For the other tests the bound follows directly from the construction. A change of size $a$ in one $A$ entry changes any listed left side by at most $4a$. Changing one $g$ entry by $a$ changes a geometric sequence of agreement entries with total absolute change at most $a$, so the same bound suffices. The two perturbations cost at most $4\delta+32\delta<\epsilon$. All other tests therefore remain valid.

This proves existence of an actual joint law extending every proper row projection. It also proves that any conjunction of tests on proper subsets of levels can miss a violation, even if each test on its selected levels is exact. This statement applies to the two coordinate systems separately. Giving both $A_t$ and $g_t$ at the same level can reveal an earlier omitted row.

Run `python3 -B proofs/triple_facets.py --depth 4` to print an example and all eight completions. The default test verifies 3,471 isolated witnesses, uses modular rank of tight zero-one points as an additional lower rank test at small depths, compares integer feasibility with enumeration on 23,100 finite grids and validates 984 completions through depth 64.

## 5. The number of words cannot be bounded, even at modulus four

For each word $i$ use a first bit $a_i$ and a second sign $x_i\in\{-1,1\}$. For each pair the signed products are
$$
    u_{ij}=2\Pr(a_i=a_j)-1,\qquad
    v_{ij}=\mathbb E[\mathbf1_{a_i=a_j}x_ix_j].
$$
Thus the two agreement rows are $(1+u)/2$ and $((1+u)/2+v)/2$. The laws here need only be joint. A test on them is valid in particular for independent samples from the residual laws in Section 9 of the paper.

### 5.1. The inequality to use

Use $n=2s+1\ge5$ left words and $m=\binom n2$ right words. Index the right words by the edges $e=\{i,j\}$ of the complete graph on the left words, oriented $i<j$. Denote the left first bits by $a_i$ and the right first bits by $b_e$. Put $W_{ie}=+1$ at the first endpoint, $-1$ at the other, zero elsewhere. For fixed reference words $i_0,e_0$, all joint laws obey
$$
\begin{aligned}
 \sum_{i<j}(v_{i,ij}-v_{j,ij})
 &\le \frac{n^2-1}{2}\Pr(a_{i_0}=b_{e_0})\\
 &\quad+(n-1)\sum_i \Pr(a_i\ne a_{i_0})
         +2\sum_e \Pr(b_e\ne b_{e_0}).
\end{aligned}\tag{4}
$$
To prove this, replace each actual first-bit agreement indicator by the common reference indicator. Each incidence costs at most its two first-bit discrepancies, giving the last two terms. When the reference bits agree, the left side on a deterministic outcome after replacement is $\sum_{i<j}(x_i-x_j)y_{ij}$ with right signs $y_e$. With $k$ positive $x_i$ this is at most $2k(n-k)\le(n^2-1)/2$.

The sign inequality in this last step is the known $Z_n$ inequality of T. Vértesi and K. F. Pál, [equation (17c)](https://arxiv.org/pdf/0712.4225#page=4). Our use of it is through the actual equality of the first digits. The two discrepancy sums make (4) valid without any prescribed first digits. The explicit missing-incidence completions below are also needed for the local-versus-global statement.

### 5.2. The proposed data

Let $M$ be the least even integer at least $m$. Set
$$
    \lambda=1/M,\qquad \eta=1/10,\qquad
    c_0=(s+1)/n,\qquad c=c_0+\eta/m.
$$
On either side separately set $u=1$ and $v=0$ for all distinct pairs. Across the sides set
$$
                 u_{i,e}=2\lambda-1,\qquad v_{i,e}=\lambda c W_{ie}. \tag{5}
$$
Inequality (4) fails by $2\lambda\eta>0$. In the first instance, with $n=5$, there are 15 words, $\lambda=1/10$ and $c=61/100$. The left side of (4) is $1.22$ and the right side is $1.20$. The full input contains 105 pairs. See [wide15.json](examples/wide15.json).

Both matrices separately have exact sign laws with diagonal one. For $u$ use one common bit on each side, agreeing with probability $\lambda$. For $v$ number the left words modulo $n$. Each offset $d=1,\ldots,n-1$ gives a matching of $i$ to $\{i,i+d\}$. The right vertices in that matching are distinct since $2d\not\equiv0\bmod n$. The matchings partition the incidences. Choose each matching with probability $\lambda c$, and choose the empty matching with the remaining probability. Give each matched pair the prescribed product $W_{ie}$ using an independent uniform sign on each pair. Give independent uniform signs to the singletons. This realizes $v$. In particular both matrices pass all positive semidefinite tests and all ordinary sign inequalities.

### 5.3. Completion on the event of equal parities

It suffices to change one cross entry attached to an arbitrary omitted word, leaving all other entries exact. Fix a special edge $e_*=\{a,b\}$ and a chosen endpoint $i_*\in e_*$. We will realize (5) except for $v_{i_*,e_*}$, which changes by $-2\lambda\eta W_{i_*,e_*}$.

Use a common first bit on each side. On the event of equal first bits we need a law of signs with cross products $c W_{ie}$ except for the selected entry, where we need $(c-2\eta)W_{i_*,e_*}$. Write $X_i$ for the left signs. Start with the uniform law $\mu_0$ on exactly $s$ positive signs. At the two special endpoints, the probabilities of $++$, $--$, and a split are
$$
        A_0=\frac{s-1}{2n},\quad B_0=\frac{s+1}{2n},\quad C_0=\frac{s+1}{n}.
$$
Preserve the conditional law in each case, changing the probabilities to
$$
 C=c-\eta,\qquad
 A=(n-2)(c-C/2)-s(1-C),\qquad B=1-A-C .
$$
Call this law $\mu$. It gives split probability $C$ at $e_*$ and $c$ at every other edge. Indeed at an edge adjacent to $e_*$ the probability is $[A(s+1)+Bs]/(n-2)+C/2$. At disjoint edges use symmetry and the fixed total of $s(s+1)$ splits. The identity $C+(m-1)c=s(s+1)$ explains the perturbation. Also
$$
 A-A_0=\frac{\eta}{m}\left(n-2-\frac{m-1}{2}\right)\in[-\eta/2,0],
 \qquad B\ge B_0,\qquad C\ge C_0/2 .
$$
Since $A_0\ge1/10$, $\mu$ dominates $\mu_0/2$ everywhere.

For every right edge $e=\{i,j\}$, $i<j$, take the initial conditional mean of its sign to be $(X_i-X_j)/2$. This choice gives the split probability with the correct signs at its endpoints. At another left word $k$ it gives
$$
 \Pr(X_k\ne X_j)-\Pr(X_k\ne X_i).
$$
Modify only the cases with $X_i=X_j$. There the initial conditional mean is zero. It is convenient to prescribe the signed measure $\nu_e$ to add to the current measure of the mean. In other words add $\nu_e(X)/\mu(X)$ to the conditional mean at $X$.

* **Special edge.** Put $\beta=-\eta W_{i_*,e_*}$. Use $-\beta/2$ times $\mu_0$ conditioned on $++$ at this edge and $-3\beta/2$ times $\mu_0$ conditioned on $--$. The two endpoint expectations both change by $\beta$. The other left signs have respective conditional means $-3/(n-2)$ and $1/(n-2)$, so their corrections cancel.
* **Adjacent edge.** Let $i'$ be its endpoint in $e_*$ and $k$ the other special endpoint. The only unwanted expectation is $\eta W_{i',e}$ at $k$. Put $\beta=-\eta W_{i',e}$. Take $-\beta/2$ times each of the two uniform laws conditioned on $++$ or $--$ at $e$ and on $X_k=-1$. The correction is $\beta$ at $k$, zero at both endpoints, and zero elsewhere by symmetry and the fixed sum $\sum X_i=-1$.
* **Disjoint edge.** No correction is needed.

These are honest conditional means. At $e_*$ the absolute amounts are $\eta/2$ and $3\eta/2$, bounded by $A_0/2$ and $B_0$. In each adjacent-edge case the restricted event has $\mu_0$ probability
$$
         \frac{s^2-1}{2n(2s-1)}\ge1/10 .
$$
The correction $\eta/2$ fits in half this mass. The two signs on each right word can now be sampled with their required probabilities, independently given the left vector. All changes were on nonsplit edges, where the conditional mean had room on both sides.

### 5.4. Completing the within-side entries

With probability $\lambda$ use the preceding signs and equal first bits. Otherwise use opposite first bits and the same conditional sign law, multiplying each side coordinatewise by the initial segment of an independent uniform balanced sign mask of length $M$. The same mask can serve on both sides. The expected product on any two distinct coordinates of the mask is $-1/(M-1)$. Every within-side signed expectation therefore vanishes, because
$$
            \lambda-(1-\lambda)/(M-1)=0.
$$
Cross entries vanish on this latter event since the first bits differ. This constructs actual residues with exactly the one exceptional incidence. Any word can be omitted by choosing an incident pair. Restrict this law to the remaining words. A further restriction realizes every smaller subset.

The numerical test [wide.py](proofs/wide.py) reconstructs all the conditional cross products for every exceptional incidence on 15 and 28 words. For one 15-word completion it also generates 40,480 weighted assignments of actual residues and checks all pair probabilities directly. [Wide.lean](lean/Wide.lean) verifies the local discrepancy bound and the counting inequality for signs. The general construction above uses no enumeration.

## 6. How to use these results

For a fixed triple, (2) decides the population problem. To separate fractional agreement data, maximizing the left-out choices in (3) takes one pass. An explicit list of all facets would grow exponentially. For larger sets, (4) is linear in the first and second signed products, so the same pricing rule as Section 9f of the paper applies once a set of left and right words and reference indices is selected. At two arbitrary binary levels first use the independent flips within each true parent from that section.

The two examples have different meanings. Increasing the number of levels in a bounded window misses Section 4 as long as a proper projection is used. Increasing depth cannot make a bounded number of words exact even at modulus four. Neither result asserts that a cut for general joint laws separates every invalid product model. In the main computation the inequalities are necessary conditions, and are used with their own costs.

```sh
python3 -B proofs/triple_facets.py
python3 -B proofs/triple_facets.py --depth 4
python3 -B proofs/wide.py
```
