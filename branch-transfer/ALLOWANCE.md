# Allow a short interval below a verified threshold

In the final application only modulus 12464 uses this allowance. The separate later column 12463 is included by [CONTINUATION.md](CONTINUATION.md), at its own prime 103.

An additive uncovered-mass correction for smooth moduli is also used in [N. Tiruviluamala’s 12864 certificate](https://github.com/theslyprofessor/opt-certs-2026-12/blob/2c23ad9e8aaf3cea253842fe8b0950d6d6e2f8d3/C_90a_ub_v3/verify_c90a_ub.py) based on the 12900 tables. That work also estimates later columns by perturbation. The present implementation recomputes the tables at 12465, with its own mixed and longer-horizon comparison. It does not take numerical results from that certificate as inputs.

This argument separates the threshold used to build the finite comparison from the minimum actually being excluded. It uses the same tolerance principle as [HEIGHT.md](HEIGHT.md), now for a finite set of possible moduli. The two applications have independent data.

Let $K$ be the lower cutoff for all original tables and $k_0\le K$ the threshold to be excluded. Suppose an actual system covers and its distinct moduli are at least $k_0$. Delete every row with modulus in $[k_0,K)$. Form the entire comparison using the retained list. This includes all distortion kernels, old first assignments, the normalization $\lambda$ and the tail estimates. Extend the product if needed to accommodate digits in the deleted rows. A coordinate needed only by a deleted row can be taken uniform.

## 1. One charge for each possible modulus

Let $P$ be the old block, $O=P-\{2\}$, and $S(m)$ the support of $m$ in $O$. For a deleted modulus $m$ the scaled mass that it can cover among the remaining uncovered points is at most
$$
                e_m=\frac{Q_{O\setminus S(m)}}{m}
                         \prod_{\substack{p\mid m\\p>\max P}} c_p .
$$
Indeed these points avoid every retained old odd row off $S(m)$. Such avoidance is independent of the old digits of the specified row under the uniform initial law. The scaled probability of avoidance is at most $Q_{O\setminus S(m)}$ using the original cut at $K$. After the old coordinates, integrate the specified later prime powers in order, charging $c_p/p^j$ for a length-$j$ condition, once per prime. Unspecified coordinates have total conditional mass one. The upper density holds on every history.

There is at most one row for each $m$. Thus a putative cover implies that the scaled uncovered mass of the retained list is at most
$$
                         E=\sum_{m=k_0}^{K-1} e_m .                  \tag{1}
$$
The union bound remains valid if all the deleted rows can overlap. It requires no rearrangement of the labels of the deleted rows.

## 2. Where the expense enters

At a retained old survivor add the conditional probability of being uncovered by all retained rows to the conditional bad-mass sum. This restores the covering inequality on every real old point. The added nonnegative measure has total at most $E$ and contains no factor depending on the old deficit. Consequently:

* use $G_*+E$ for the required integrated deduction,
* add $2E$ to each contrast cap, then recalculate the common-neighbor improvement using this new cap,
* in Section 3 of [HIGHER.md](HIGHER.md) use $G_*^++E$ for the preliminary deficit estimate.

The two occurrences of $E$ in a contrast pay respectively for the change of total excess and the signed integral of the added measure. There is no additional copy of $E$ in the integrated estimate. The local prices and the integer matrices remain exactly those constructed at $K$. The new credit from the last stage of [TAIL.md](TAIL.md) is evaluated only at the endpoint, as before.

## 3. Application

At $K=12465$ take $k_0=12464$. There is only one possible extra modulus. It factors as $12464=2^4\cdot19\cdot41$ and is wholly in the old block. Formula (1) gives $E=Q_{O\setminus\{19,41\}}/12464\le0.0000761542556537$. Either the extra row is missing, or the retained list must work up to that tolerance.

[allowance.py](proofs/allowance.py) evaluates (1) using the actual support of every possible row in the interval. In [haar.py](proofs/haar.py) the line beginning `Charged comparison gap upper` includes the resulting addition. The lower internal cutoff is set by `--admit-from`, while `--cutoff` refers to the unchanged table and price certificate. Taking the two equal restores the ordinary test. For a different interval or different parameters one must rerun the comparison. In particular subtracting (1) directly from a previously displayed margin would miss the changes of the caps.
