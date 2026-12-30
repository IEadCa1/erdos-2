# Matching whole moduli under a shift of the last digit

There is a stronger reading of the quotas in [SPREAD.md](SPREAD.md). For prime powers and for deletion by **any** of several prime powers, the same arguments require pairs of actual rows that are compatible after a prescribed shift. The shift may be chosen after the moduli and labels are known. Disjoint pairs here means no row is used twice.

## 1. Two examples at the cutoff 10001

Keep the definition of eligibility in the spread note. Let $L$ be the least common multiple of the actual system, enlarged to a multiple of the grid modulus if necessary.

* On the grid modulo four, choose an integer $h$ divisible by the odd part of $L$ and congruent to $2\bmod4$. There must be at least **3,300 disjoint pairs** of eligible rows whose moduli are multiples of four. Each pair can be oriented from residue 0 or 1 to its opposite lift (2 or 3 respectively), so that
$$
                    a_j-a_i\equiv h\pmod{\gcd(m_i,m_j)}.             \tag{1}
$$
  Each parity has at least 329 such pairs. At least one parity has at least 1,650. In a separate matching one can require at least 1,872 disjoint pairs in total with every row having at least one prime factor above 31.
* On the grid modulo twelve, choose any cell $x$ and any $h$ divisible by the part of $L$ coprime to 6, with $h\equiv2$ or $10\bmod12$. Use eligible rows with $4\mid m$ **or** $3\mid m$. There are at least **666 disjoint pairs** admitting one solution of
$$
 z\equiv x\pmod{12},\qquad z\equiv a_i\pmod{m_i},
             \qquad z+h\equiv a_j\pmod{m_j}.                        \tag{2}
$$
  On at least one parity the lower bound is 807 for every such choice starting there. Both cell tests and the full greatest common divisor in (1) are required. A match for one shift is not automatically a match for a different shift.

Each assertion concerns a matching chosen for the specified test. Simultaneous existence of one matching working for every shift is not claimed.

## 2. The comparison graph

Take a grid of modulus $b$ and erase every row divisible by at least one maximal prime power $p^d\parallel b$. This includes ordinary deletion at a single prime power. It does not include positive composite codes such as $+12$ in the spread note. Put $u=\prod_{p\mid b}p$ and $m_0=b/u$ as there.

The parents are residues modulo $m_0$. At each parent choose two children $x,x'$ modulo $b$ that differ in the last digit at **each** grid prime. Choose any shift $h$ from $x$ to $x'$ divisible by the part of $L$ coprime to $b$. These conditions can be imposed together by the Chinese remainder theorem. The higher digits at each grid prime are free.

The vertices on the left and right are the eligible deleted rows meeting $x$ and $x'$, respectively. These sets are disjoint since every deleted row sees at least one of the changed digits. A pair is an edge if it admits (2) with $b$ in place of 12. Equivalently (1) suffices once the two cell tests hold, by the generalized Chinese remainder theorem. Use only later rows for the optional later test.

## 3. Charging a vertex cover

Through the smaller horizon $239999$, the retained system is unchanged by the shift. Its kernels and its uncovered event $F$ are invariant. Indeed each grid coordinate is read only below the changed digit, and the other coordinates do not change. The shift preserves the uniform law on the old product. No invariance of higher-prime kernels is needed.

On the product through this horizon let a point of $F$ be exceptional when it has no eligible deleted hit. Every extension to the remaining primes must then be covered by an ineligible row. Continue the distortion law as in Section 5 of the spread note. Its marginal through the smaller horizon is unchanged. Consequently the exceptional points have total scaled mass at most the same $T$. For the later test also charge the allowed deleted old rows in full, as in that note.

Choose the parent tests and remove $r$ parents. The selected left cells of the remaining parents have combined scaled mass in $F$ at least
$$
                  \frac{H-r B(\operatorname{supp}m_0)/m_0}{u}.
$$
A paired point is good when both it and its shifted copy are nonexceptional. The loss in this comparison is at most **one** $T$. Indeed it is bounded by the sum of exceptional masses on all chosen left and right cells. These cells are mutually disjoint. Measure preservation identifies the loss from a translated right endpoint with its exceptional mass in the right cell.

Select one eligible hit at each good endpoint. These hits give an edge. Every vertex cover of the graph must include at least one of them. The good mass is therefore at most the sum of the cell prices (1) in the spread note over the vertices of that cover. Right-side prices apply by measure preservation. Use a minimum vertex cover at each parent.

In a finite bipartite graph the least vertex cover size equals the largest matching size. To see this, start with a maximum matching and follow alternating paths from unmatched left vertices, first taking an unmatched edge to the right, then the matched edge back. No reached right vertex can be unmatched. Take the unreached left vertices together with the reached right vertices. They meet every edge and contain exactly one endpoint of each matched edge. The reverse bound is immediate.

## 4. Worst choices, order statistics and full tuples

At each parent minimize the maximum matching size over the two cells and shift. These choices are finite modulo $L$. Remove the $r$ largest minima. For a prime power, each row belongs to just one parent. The minimum covers across parents therefore use distinct moduli. For a union of several tests, a row can supply a vertex in more than one parent. Use the per-parent bound in that case. This is precisely the calculation in (2) and (3) of [SPREAD.md](SPREAD.md). Thus every nonzero order statistic in those two cases is also a lower bound for the corresponding worst matching size. The argument permits different shifts in different parents. With one prime power, the unrounded $r=0$ total gives the global number of disjoint pairs, also printed by the verifier. In particular the unrounded totals at modulus four are 3,300 and 1,872. For powers 8, 16, 32 and 64 the respective totals for all eligible rows are 2,435, 1,584, 806 and 221.

For $b=p^d$ one can choose **all** $p$ children over each parent, with prescribed shifts from one of them. A hyperedge consists of one eligible row on each child, hit simultaneously by a single point and its translated copies. The same disjoint-cell argument bounds the size of every set of vertices meeting all such tuples. A maximal family of vertex-disjoint tuples provides a hitting set by taking all its vertices. Thus a lower bound $z$ on the total hitting-set size gives at least $\lceil z/p\rceil$ disjoint tuples. For $p=2$ use equality of matching and cover sizes instead. For example the bounds 2,045 and 852 at $p=3$ imply at least 682 disjoint triples, or 284 triples using later rows only. These deductions use the same pressure numbers and do not change an endpoint.

## 5. Direct calculation on supplied labels

[shifts.py](proofs/shifts.py) builds the graph and returns both certificates on zero-based row indices. The input is a list of candidate rows with the desired eligibility and any other filters already imposed. It checks the final-digit change and the pairwise congruences. The coverage argument additionally requires the shift to preserve all nongrid conditions of the retained system. The script can also be used on a partial list without that hypothesis, in which case it only computes the matching.

~~~sh
python3 -B proofs/shifts.py
python3 -B proofs/shifts.py examples/shift.json
python3 -B proofs/spread.py
~~~

The first command independently enumerates actual integers in 1,568 small cell tests. It compares graph edges with simultaneous hits on a common integer and charges a minimum vertex cover on a surviving set. The second computes a single example. The last command recomputes the large pressure bounds.
