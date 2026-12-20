# 互素坐标组与分支数

本模块是札记 01 第 11 至 13 页、第 17 页的补充。它提供一种在有真实投影信息时使用的局部判据。对任意固定的初始坐标值，把其余坐标分为等重的分支坐标与若干相互独立的组。只涉及一个组及分支坐标的行可以按组计数，涉及多个组的行需要单独控制。

## 怎样换算输入

设分支总数为 $P$，先删去只含分支坐标的行已经盖住的分支，剩余 $b$ 个。令 $s_i$ 是第 $i$ 组在这 $b$ 个分支上所盖比例之和的上界。比如，固定一个模 $p$ 的分支坐标，若第 $i$ 组有 $N_i$ 条投影到 $p q_i$ 的行，则可取 $s_i=N_i/q_i$。若一个条件不涉及分支坐标，在组内质量为 $w$，则它在剩余分支上合计至多贡献 $bw$。同一组内可以用并集界，也可以通过具体的余数表精确计算。混合行输入是全体分支上的总概率上界，取值单位与 $s_i$ 不同。尚有未计入的行时，不应把局部漏量当成全系统漏量。

函数只接受整数、有理数对象或分数字符串，以免误用二进浮点数。以下示例在 local 目录运行。

~~~python
from fractions import Fraction as F
from branches import lower_missed, balanced, partition_bound

s = [F(8, 5), F(11, 7)]
print(lower_missed(3, 0, s, mixed=F(1, 100), method=partition_bound))
print(lower_missed(37, 0, [F(3, 2)]*28, method=balanced))
~~~

运行 python branches.py 可复核 649 个小规模预算向量和文中的 37 分支例子。运行 python tail.py 检查去掉大素因子以后的全系统必要条件。分配的精确搜索在非零余数种类多时可能很慢，可先用 balanced 和 poisson_binomial 两个下界。

## Exact relaxation

Let $u_{ij}$ be the fraction covered by group $i$ on remaining branch $j$. Assume only independent group coordinates and the constraints $0\le u_{ij}\le1$, $\sum_j u_{ij}\le s_i$. With $d=b-\sum_i\lfloor s_i\rfloor$ and $r_i=s_i-\lfloor s_i\rfloor$, the minimum of $\sum_{j=1}^b\prod_i(1-u_{ij})$ is zero for $d\le0$. Otherwise it equals
$$
 \min_{\varphi:\{i:r_i>0\}\to[d]}\sum_{j=1}^d
                       \prod_{\varphi(i)=j}(1-r_i).
$$
Indeed the objective is affine in each row separately. Choose rowwise extreme points using all available mass. There is at most one fractional entry in each row. Move any duplicate full entry to a free column by swapping entries in that row. The old column still has zero contribution. Move fractional entries off fully covered columns. The displayed partition problem remains. With $n$ remainders all bounded by $\beta$, replace them by $\beta$ and balance the bin counts as evenly as possible by convexity of the exponential. The exact formula uses the empty product 1.

One may also take the expectation of $(d-\sum \xi_i)_+$ for independent Bernoulli variables of parameters $r_i$. To see this, draw the group coordinates independently. The number of branches blocked by each group is an independent integer with mean at most $s_i$. Apply consecutive-integer convex interpolation in each variable, then increase its mean to $s_i$. This polynomial time bound can be weaker.

## Separation and transfer

Take a fixed earlier fibre with 37 branches and 28 later primes $41\le q\le173$. Suppose precisely $\lfloor3q/2\rfloor$ labels project to each $37q$, with no other rows in the local test. The infimum of the conventional comparison (37 first) equals $\sum_q\lfloor 3q/2\rfloor/(37q)>1.13$. Under a miss of 37 the continuation is zero. Upon a hit every later load exceeds one, so even the smallest scalar hinge is at least that load. Taking all rates equal to 1 attains the infimum. But the fraction missed in the actual fibre is strictly above $17/592$ by the balanced bound: there are nine remaining columns with 28 residual fractions below $1/2$. The three sentences refer to a fixed projection only. Distinct lifts are explicitly generated in branches.py.

This extends to a necessary condition for arbitrary finite distinct covers. After deleting all rows with a prime above $10^7$, the remaining system misses a fraction less than $1.049\cdot10^{-6}$. Use the uniform product on the old primes and scalar distortion with $c=2,\delta=1/2$ on the later primes. Every missed point needs total later bad mass at least one. The last argument of UPPER.md applies with the third moment of the uniform divisor product through $10^7$ in place of the optimized cubic envelope.

In particular, fix coordinates up to 31. If the retained part projects to no more than the stated 28 budgets, and other retained rows have conditional union measure at most $1/100$, the conditional missed fraction exceeds $17/592-1/100$. Such old fibres must have combined measure below 57 parts per million. Also, each must have more than 256 compatible lifts at some residual modulus in the deleted part. If the maximum multiplicity is $m$, the late comparison load is bounded by $m\tau/(p-1)$, so the conditional cubic estimate costs at most $m^3$ times the tail bound with the uniform factors up to 31 removed. The accompanying check verifies that $m=256$ is insufficient.

The missing step towards 10000 is to infer strong branch constraints for unknown residue choices while controlling rows joining several groups. No assertion is made that all candidate systems violate these necessary conditions.

## 自适应比较

参见札记 01 第 18 至 22 页和 BARRIER.md 第 7 至 9 节。执行 python adaptive.py 可直接验证两层投影中固定参数和自适应规则的严格分离。两种费用分别是 1313/1296 与 644677/655344。测试还在有理数网格上检查了含切线延伸的比较公式的单调性与递增差分。连续变量的一般结论依赖正文推导。

The marked load is a function of the original active row projections. It is available when the true distortion is chosen, before performing the comparison. The adaptive calculation concerns a specified projection and does not change the global numerical upper bound.

The helper hinge_mixture returns a finite probability distribution on rates for prescribed knots of an increasing convex load-only price. It checks nonnegative slope jumps and total mass one. The barrier reuses the first-branch lower certificate at those rates.


## 单层线性规划

selector.py 的输入是有限个五元组 (质量, 总负载, 后续增量 B, 未命中时的后续值 V0, 分组负载向量)。所有数均用整数或 Fraction。组内各行采用相同的标记比例，各组互不相交。small_optimum 适合少量分组和历史，可精确求解第 21 节的仿射策略族。value 和 lower 可直接核查给出的策略与对偶混合，避免枚举顶点。大型问题可按第 21 节列出的不等式交给线性规划器，再以有理数检查输出。

For a finite stage, run python selector.py to compare the exact primal, dual and vertex calculations. Functions value and lower can check larger supplied witnesses without enumerating vertices. See BARRIER.md §9 for the LP and its scope.


## 重排误差

counterexample.py 给出札记 05 第 2 节的完整反例。它是最小模数为 2 的覆盖，反例针对投影上的重排规则。path_test.py 直接在 50 个小型真实覆盖投影上核验选路和局部误差等式，比较范围为三个素数坐标。它们是检查解析公式的例子。第 5 节所需的统一误差上界仍未证明。
