# A sharp conditional interpolation for any branching number

This strengthens Sections 1 and 6 of [LAYERED_TRIT.md](LAYERED_TRIT.md). One no longer has to choose between paying for three quarters of the deep mass and losing half a unit of the edge price. The full deep mass fits with an edge loss of $1/3$, and the same argument works at a digit of any arity.

## 1. The interpolation

Fix all exterior coordinates. Let $m$ be the probability of one prescribed first digit, $0<m<1$. For a uniform digit of arity $q$ take $m=1/q$. Use the same first assignment on the original, unmodified points. Let $u$ be a probability of assigned events which force a hit after the digit is overwritten regardless of the suffix. Write $r(z)$ for a second assigned mass conditional on the suffix $z$. A positive $r(z)$ forces a hit at that particular suffix. Assume
$$
               0\le r(z)\le m,\qquad b=\mathbb E_z r(z),\qquad
               0\le u\le1-b.
$$
The number $u$ is the unconditional probability for the first group at these fixed exterior coordinates, independent of $z$. The two groups are disjoint on the original points. Define
$$
   \boxed{D(u,b,r)=b+(1-u-b)\frac{r-b}{1-b}
                 =\frac{u b+(1-u-b)r}{1-b}.}                           \tag{1}
$$
It is a convex combination of $b$ and $r$, and has mean $b$. At $u=0$ it is exactly $r$. At $u=1-b$ it is exactly $b$. The two useful pointwise inequalities are
$$
             u+D\le1,\qquad D\le m(1-u)+(1-m)b .                       \tag{2}
$$
The first follows from $1-u-D=(1-u-b)(1-r)/(1-b)$. For the second, $(r-b)/(1-b)\le m$, since $r\le m$ and $b\ge m b$. A positive value of $u+D$ forces a hit by the stated hypothesis at $u>0$ and the identity at $u=0$.

Now drop some assigned events without reassigning their points. This replaces $(u,b,r)$ by $(u',b',r')$ with each coordinate no larger. Then
$$
                   D(u',b',r')-D(u,b,r)\le m(u-u').                  \tag{3}
$$
First decrease $u$ with $b,r$ fixed, then decrease $b$ with $r$ fixed, then decrease $r$. The first difference equals $(u-u')(r-b)/(1-b)$. The second step cannot increase $D$ since $D=r+u'(b-r)/(1-b)$ and $(b-r)/(1-b)$ increases in $b$ for $r\le1$. The last step cannot increase $D$ by the convex combination formula. These comparisons concern the formula on a numerical domain, so it is unnecessary for the intermediate triple to be a probability model.

## 2. Optimality of the coefficient on a dropped assignment

Suppose an interpolation is nonnegative, preserves the mean, respects $u+D\le1$, and vanishes where $u=r=0$. Suppose its possible increase when only $u$ falls is at most $K(u-u')$. Take $r=m$ on a set of probability $b/m$ and zero elsewhere, for $0<b<m$. At $u=0$ the mean of the interpolation on this set must be $m$. At $u=1-b$ it is $b$ almost surely since its mean equals its pointwise upper bound. Thus
$$
                        K\ge\frac{m-b}{1-b}.
$$
Let $b$ decrease to zero. This proves $K\ge m$. It also applies using equiprobable suffixes of arbitrarily large finite length. Formula (1) simultaneously attains the optimal edge bound and preserves all of the mean.

The coefficient $1-m$ on $b$ in the second half of (2) is optimal at fixed $m$ and fixed coefficient $m$ on $1-u$. At $u=1-b$, equality of the mean with $b$ forces $D=b$.

## 3. Application to the previous price calculation

Set $u=a+s_o+s_e$ with the notation of the layered-trit note. Write $b=b_o+b_e$ for deep odd and even assignments with the prescribed first digit. The pointwise quantity to subtract in addition to $a$ is
$$
                      s_o+\sigma(s_e+D),\qquad 0\le\sigma\le1.
$$
It fits by (2). For a child support use $0\le\sigma'\le\sigma$. By (3), when $a,s_o,s_e,b,r$ decrease, the net release including $a$ is at least
$$
 (1-m\sigma)(a-a')+(1-m\sigma)(s_o-s_o')
                      +(1-m)\sigma(s_e-s_e').
$$
The odd and even shallow terms can therefore cover the part of (3) arising from $s_o,s_e$. The factor on the old assignments with no trit is now $\alpha=1-m\sigma$ at the full range of rates.

After scaling and integration define $\beta=(1-m)\sigma$, and use the upper allowances $Q_0,Q_2$ of the two odd types, $A$ for the even assignments avoiding this digit and $E$ for those using it. We obtain the stronger pointwise bound
$$
 Z\le Z^{\rm abs}-m\sigma A+\beta E,\qquad
 Z^{\rm abs}=\epsilon_0+\alpha Q_0+\beta Q_2+m\sigma .                \tag{4}
$$
Indeed $s_o+\sigma(s_e+D)\le m\sigma(1-a)+\alpha s_o+\beta(s_e+b)$. The constant term is multiplied by a scaling factor at most one. For a disjoint additional exposure of size at most $\alpha P$, the sum $A+E+P$ is at most $W_\varnothing$. Since $\alpha-\beta=1-\sigma\ge0$, the uniform room test is
$$
 W_H-Z^{\rm abs}-\alpha(A+P)-\beta E
 \ge W_H-W_\varnothing-
       \big(\epsilon_0+\alpha Q_0+\beta Q_2+m\sigma(1-W_\varnothing)\big).
$$
As before use (4) in the separate affine prices, and the last formula only for a test that uses the joint disjointness bound. In particular an exposure on a parent edge is not automatically available elsewhere as well.

The calculation at 12,385 uses the earlier interpolation. This result gives a way to increase the rates in later tests while preserving the required inequalities.
