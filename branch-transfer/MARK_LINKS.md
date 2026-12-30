# A marked increment is part of the original binary distribution

A calculation can keep a single parity variable for a whole set of marked columns. There is then information relating that variable to the binary laws already on the two ends of the mark. Here the mark is a joint divisibility condition, such as $15\mid m$. The argument also works for any finite collection of specified columns.

## 1. One order on two lists

Fix a later horizon, a binary depth $e$ and an odd root. Assume an increasing continuation with increasing differences on the vector of remaining column counts. Order the binary insertions as in [PREFIX.md](PREFIX.md). Delete the marked columns and use the restriction of **the same order**. Assign every marginal its column's original binary label. At a surviving column the smaller predecessor gives a weakly smaller marginal. The deleted columns have zero marginal on the smaller list. After multiplication by $2^{-e}$ and averaging over any common group of roots the two measures satisfy
$$
                 0\le Y^0\le Y,\qquad A=Y-Y^0\ge0 .                 \tag{1}
$$
A marked payment can use this entire difference. It includes the increases on columns that survive the deletion. A distribution of just the deleted labels need not represent $A$.

At binary depth zero write $B_0$ for the difference of the two ordered root values. With $B_e$ denoting their difference at depth $e$ and including the probability of the odd support, the mass at a positive depth is $2^{-e}(B_e-B_{e-1})$. These formulas use pointwise domination of the insertion prices. A difference of two unrelated arrangements does not have this property.

## 2. The two extra subtractions for a joint mark

Let $T$ omit 3 and 5. Set $J=T+5$, $H=T+3$, $U=T+3+5$, and omit the multiples of 15. At supports $J$ and $H$ the two lists coincide. By ordinary inheritance applied to the restricted list,
$$
         Y^0_U\ge Y_J/2,\qquad Y^0_U\ge Y_H/4 .                     \tag{2}
$$
For each extension, common columns retain their label and all their original predecessors. Integrating the added prime powers gives $1/(p-1)$. Hence each of
$$
        Y_U-A_U,\qquad Y_U-A_U-Y_J/2,\qquad Y_U-A_U-Y_H/4            \tag{3}
$$
is a nonnegative measure. The two subtractions of parent measures are separate. Their sum can count the same contribution twice.

This holds on each depth, on any collection of depths, and after projection onto common lower bits. For instance for $e\ge2$ one may sum the three **original** depth groups $2,3,>3$ with their own masses and project to parity. No change in their conditional probabilities is allowed on this projection.

Let $F$ be the mass of $Y_U$, $P$ the mass after multiplying a chosen parent by its coefficient, and $a$ the mass of $A_U$ in one such comparison. Write $z_U,z_p,z_A$ for the means of the sign $+1,-1$ on the two parities, normalized within the corresponding measures. One has
$$
                    |Fz_U-Pz_p-a z_A|\le F-P-a .                    \tag{4}
$$
More generally, for any prefix depth $j$ common to the observations the vector of differences of child masses has $\ell^1$ norm at most $F-P-a$. This puts the parity and mod-four constraints of (3) on the same labels.

## 3. Directed enclosures and matrix use

A safe way to enclose (4) when the masses are unknown is to use an upper endpoint on the first term and lower endpoints on both subtractions. At a group of depths use separate upper or lower endpoints as appropriate for its constituent vertices. This adds nonnegative measures to a residual known to be nonnegative. Hence the new absolute-value bound is just the sum of these signed coefficients. One can check the same sign in the verifier by adding the integer coefficients. If the sum is positive, divide by it to get a new probability law. A zero residual needs no row.

At any one level the normalized vector $l$ of such coefficients can receive a fee $w\ge0$ with a simultaneous positive term $wll^{\mathsf T}$ in the matrix, just as in [SWAPS.md](SWAPS.md). Unlike a general signed difference there, each residual in (3) also permits inequalities for probability laws. Its entries depend on the original vertices and are never new independent variables.

For a small illustration, take $F=10$, $P=3$, $a=6$ and means $(z_U,z_p,z_A)=(0,1,0)$. The ordinary inheritance inequality $|Fz_U-Pz_p|\le F-P$ and the link without the parent both hold. The combined inequality would require $3\le1$. To see a compatible case, put $z_A=-1/2$ with the same $z_U,z_p$. The remaining unit of mass can be divided equally between the parities.

## 4. Paying for a longer horizon

Use the vertices at the nominal finite horizon. With an extension of the same two lists, ordered insertion prices increase separately on each list by the monotone difference in [CONTINUATION.md](CONTINUATION.md). In the notation of (1) write $\Delta,\Delta^0\ge0$ for those increases. Then
$$
                   A_{\rm long}\ge A-\Delta^0
$$
as measures. This avoids assuming that the difference of the two increments is monotone. Summing over all binary depths, including depth zero, the increase on the restricted list is at most the increase on the full list, by monotonicity of the horizon increment in the input. All increments have the same support probabilities.

On a priced pair whose lesser binary depth is one, the normalized agreement is twice the probability of agreement. Thus for the positive depths an upper bound on the extension error is twice the maximum total incident old mass with its price factors at one marked vertex, times the full increase bound. If using a lower bound on the base $B_0$ separately, no extension debit is needed for it since insertion of the marked set is monotone under extension. Do not apply this argument to a label that varies with the horizon.
