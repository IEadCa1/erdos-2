# 怎样继续搜索

复算只需要整数证书和主程序。下列程序用于提出新证书，另需 NumPy、SciPy 和支持有符号 128 位整数的 C++17 编译器。所有命令都在本目录执行，路径相对本目录。程序在临时目录编译，不会改动相邻的上游文件。

## 先检查局部方法

如果要提出新的模四不等式，建议从最小的反例开始。以下程序只用 Python 标准库。

    python3 -B proofs/triple_tree.py
    python3 -B proofs/quadruples.py
    python3 -B proofs/prefix_lp.py examples/four-words.json
    python3 -B proofs/product_lp.py examples/mod12.json
    python3 -B proofs/control_lp.py

第一个程序按层计算三个标签在更早的数位上已经全异的最小质量。第二个程序核对四个模 4 标签的 316 个面。后两个 JSON 例子分别检查前缀链和全部指定的约数。输出中的常数加上各系数与输入相等概率的内积，必须对所有真实余数组合非负。若输入违反它，复算程序会给出该值和它在确定性赋值上的最小值。

两种输入都按字典序排列下标对。四个标签的顺序为 $(12,13,14,23,24,34)$。概率使用整数或引号中的分数字符串。写入的是配对相同的概率，签名矩阵中的量则为 $2A_t-A_{t-1}$。混合例子中每一行的键是实际模数，两行之间不必有整除关系。可行时程序返回真实整数元组和概率，收到数据后会重新计算所有边际。

## 从一个门槛转到另一个门槛

先在可写的空目录下选择输出文件名。新门槛需要重新计算每个容量和矩阵。下面以一个独立的小例子演示把原来的参数文件微调后再检验。命令的结果有可能被拒绝。

    python3 -B search/test_search.py
    python3 -B search/rates.py --cutoff 12641 --old-prime 37 \
      --seed proofs/schedule12651.txt --through 9000 --passes 8 \
      --output trials/rates12641.txt
    python3 -B search/reprice.py --cutoff 12641 --old-prime 37 \
      --transport plain --rates trials/rates12641.txt \
      --seed proofs/haar12651.txt.gz --rounds 5 \
      --output trials/prices12641.txt.gz

第一步检查四个目标函数的方向导数、价格格式、迁移与整数导出。第二步在初始控制附近计算分段线性目标的折点，按斜率变化选择新的控制并阻尼更新。在搜索中截断乘数分布、压缩大约数个数、截断初始根，只为节省时间。参数表在门槛以上的部分仍需用完整递推复算。第三步把旧的二阶及更深价格截到新容量，重新构造低位矩阵并拟合自由对角线。若只想原样重建和检验指定种子，可用相同门槛、对应规则及参数文件，并取 --rounds 0。

移到第一批素数以 41 结束的情形时，指定 --old-prime 41 和 --support-map proofs/support41.txt。采用正文中的二元、三元联合比较时使用 --transport mixed。若还要调整第一位的平衡权重，使用 --transport balanced。再加上 5 的独立扣减时用 --transport five。三者均已处理三进制坐标，不能另加 --ternary。此前的一维标量传递用 --transport plain。不同版本的额外扣减不能直接相加。

## 从头拟合或者改变跨层约束

    python3 -B search/fit_prices.py --cutoff 12641 --old-prime 37 \
      --transport plain --rates trials/rates12641.txt \
      --seed proofs/haar12651.txt.gz --rank 24 \
      --iterations 80 --inner 110 --exponents 2,3,5 \
      --output trials/joint12641.txt.gz

省略 --seed 可从头开始。初始保留深度由 --depth 设定，默认三层。种子给出深度、预留量和初始乘子。--rank 是浮点搜索的向量维数，与素因子个数的证明无关。--exponents 指定平衡项的二次系数 $2^{-r_t}$。--basic 关闭新三层和四词约束的抽样，--samples 控制每组层的抽样数。程序拒绝覆盖已有输出。

参数表有 21210 个百万分之一单位的整数，按从 37 到 239999 的素数顺序排列。移入初始块的素数仍占原来位置，初始块之后的计算跳过这些位置。设置 --proxy 2/5 可以用完整旧行与后续列价格的一个比例来估计参数变化，分数只影响搜索。主计算采用保留的整数表，表中的每个值都要落在允许区间。

高维版本先在每个深度把旧行与后续列分别按支撑分组。掩码的第 $j$ 位对应第 $j$ 个奇素数，从 3 的最低位开始。支撑文件两行各为 2047 个递增的掩码，第一行对应旧行，第二行对应后续列。未单列的掩码全部并入该层的一个汇总点。它们仍影响平衡、总量和误差。单列的掩码可以改变，只要验证时使用同一文件。保留与高质量互补支撑有较多相容边的掩码是一个起点。

## 搜索目标

令 $X_t$ 为低秩因子，$Z_t$ 为坐标行和归一化剩余行在 $X_t$ 上的取值。对边 $ij$ 和深度 $d$ 形成
$$
 b=1+\sum_{t=1}^d 2^{t-1}\langle X_{i,t},X_{j,t}\rangle .
$$
实数价格 $w$ 的允许区间为 $[0,c]$。按 $\operatorname{clip}(w+\eta c b,0,c)$ 更新。在低秩最小化中使用这一价格对 $b$ 的乘积减去变化量的平方除以 $2\eta c$，可以得到相同的方向导数。

对单位球的不等式使用非负乘子。对常数项归一化为一的约束 $b\ge0$，乘子更新为 $h'=(h-\rho b)_+$。对应的目标项为 $((h')^2-h^2)/(2\rho)$。每隔若干轮从当前最易违反的局部组合中抽样并增加约束。完整的数据结构和梯度在 [fit_prices.py](search/fit_prices.py)、[word_prices.py](search/word_prices.py) 和 [kernels.cpp](search/kernels.cpp) 中。最终使用对角缩放后的最小特征值估计提出对角线补量。

本次计算还使用过阶段性固定深层边与共享乘子、分层继续优化、重新选择旧行预留量，以及在新的门槛上热启动。这些数值选项并没有唯一选择。仓库提供的是可继续搜索的实现和最终的整数输入，未要求从一个随机种子逐位重建同一个浮点轨迹。请特别注意三个层次。

1. 搜索目标可能暂时高估扣减，尚未结算整数舍入、预留亏量和全部主元。
2. 对角补量必须计入总费用。若某个整数主元非正，保留该次失败，重新估计有问题的方向，增加对角线后再算总量。只检查浮点特征值不足以通过。
3. 两种递推分别计算所有价格。更改任意一个参数，不能沿用之前的正定性或端点。即使两者都通过，仍需要数学审查。

## 直接复算试验文件

    python3 -B proofs/haar.py --cutoff 12641 --old-prime 37 \
      --transport plain --rates trials/rates12641.txt \
      --certificate trials/joint12641.txt.gz
    python3 -B proofs/haar.py --cutoff 12641 --old-prime 37 \
      --transport plain --rates trials/rates12641.txt \
      --certificate trials/joint12641.txt.gz --alternate

在核心例子附近试验时，先看缺口、共享不等式费用、再看预留亏量。不改变数学上的预算时，正定性搜索不能跨过 [LIMIT.md](LIMIT.md) 的障碍。若要使用新发现的混合标签不等式，还需要证明相应的价格确实同时可用。

## 怎样复用这次的扩展

在主算例附近先保持初始素数取到 43，指定 `--old-prime 43 --support-map proofs/support43.txt`。主证书需要三层，数据量由支撑列表控制。选用的分支规则逐步加强如下。

| `--transport` | 使用的信息 |
|---|---|
| `mixed` | 2 和 3 两个坐标先保留真实标签 |
| `balanced` | 按已经使用的第一位价格调整平衡权重，使用共同邻点 |
| `five` | 额外使用 5 的标量扣减 |
| `five-edges` | 还按同一批旧行逐个调整命中和未命中的价格 |
| `seven` | 保住 5 的价格，再利用 7 的重排误差 |
| `seven-deep` | 用两端都超过保留深度的旧价格放宽扣减 |
| `allocated` | 按实际提交的边反查剩余额度，重算每一层允许的标量 |
| `all-odd` | 在完整的后续列表中用 [标记的倍数](HIGHER.md) 收回 7 以后各素数上的一部分费用 |

这些都是同一条推导的不同取舍，不能把各次输出中的扣减直接相加。从第五项起，矩阵候选可共用同一套容量。最后两项还需要知道最终提交了哪些非零条目。搜索时给出的目标值不包含尚未提交的边所能释放的收益。若要收紧一千万以后的尾项，主复算可以再加 `--long-sieve`。该选项只在终值中兑现差额，见 [TAIL.md](TAIL.md)。

拟合时用 `--polish 50` 可以在固定深层边、相邻层条件和多词共享乘子后，对各层分别多做 50 次更新。输入已有种子时，也可以用 `--iterations 0 --polish 50` 直接进入这一步。`--rounds` 控制提交前的对角拟合。`--rank` 控制低秩近似维数。搜寻预留量时，不要只考虑剩余亏量，有向的旧行之间的价格也随之改变。可先尝试校正亏量平方项仍很大的那一小批点。

### 已有主证书的局部调整

主表的默认参数是 `--cutoff 12465 --old-prime 43 --transport all-odd`。中间结论还使用 `--extended-sieve --equilibrate --admit-from 12464`。搜索程序计算表内的边和乘子，不估计最后的边框舍入、漏点补偿和改进的无穷尾项。改动后要把新价格交给验证器。若要另试门槛，必须显式指定参数路径和支撑文件。

还可以把边和共享乘子固定，用 [refine_diagonal.py](search/refine_diagonal.py) 单独调整普通坐标上的对角价格。设去掉这些价格后的矩阵为 $H$。对第 $i$ 行取非零向量 $(y_i,z_i)$，令 $X_i=y_i/\|(y_i,z_i)\|$，这样每一行都在单位球内。最小化 $\mathrm{tr}(X^\mathsf THX)$。按驻点条件估计使 $H+\mathrm{diag}(d)$ 半正定且 $d\ge0$ 的新对角，随后检查最小特征方向。这个检验只用来提出一个候选。

~~~sh
mkdir -p trials
python3 -B search/refine_diagonal.py --level 1 --steps 690 --dimension 27 \
  --seed proofs/haar12465.txt.gz --fixed-ppm 150 \
  --output trials/diagonal1.txt.gz --keep trials/first.npz
python3 -B proofs/haar.py --certificate trials/diagonal1.txt.gz
python3 -B proofs/haar.py --certificate trials/diagonal1.txt.gz --alternate
~~~

省去 `--fixed-ppm` 时会按估计出来的负方向调整。第一层的最终候选用到 150 个百万分之一的对角补量，第二、三层使用自适应补量。互补递推的第三层另加了 30 个百万分之一的对角补量。用 `--warm` 读取前次输出的 `npz` 低秩向量可继续迭代。更换为有限素因子测试时，指定 `--rank-last 4493` 和相应的 `--seed proofs/rank4493.txt.gz`，用 `proofs/rank.py` 验证。所有补量在整数证书中全额收费。

## 遇到负主元时

[diagnose.py](search/diagnose.py)可以在与验证器相同的取整矩阵上寻找负方向，也可以根据一份已有的整数向量直接计算二次型。下列例子沿用前面的小实验文件。

~~~sh
python3 -B search/diagnose.py --cutoff 12641 --old-prime 37 \
  --transport plain --rates trials/rates12641.txt \
  --seed trials/joint12641.txt.gz --level 2 \
  --ray-out trials/ray.txt --diagonal-ppm 0,1500,0 \
  --output trials/changed.txt.gz
~~~

各层补量以百万分之一为单位。例中只在第二层，把已取整的总对角线乘以 $1500/10^6$ 向上取整，加入普通对角价格。程序重新核算费用和亏量，再写出另一份候选证书。用 `--ray-in trials/ray.txt` 可跳过浮点特征向量迭代。一个严格为负的整数二次型足以否定所提交的取整矩阵。一个非负结果只检查了该方向，仍须把新文件交给完整的两种整数复算。

本次搜索中有一次第二层的浮点估计未发现负方向。整数消元在第 15 个主元处拒绝了它，随后用整数向量验证了该矩阵确有负方向。增加对角线并计入费用后才得到另一张可用的证书。只保留成功输入可以缩小复算包，不能把这个过程理解成所有数值试探都通过。

另一次失败来自过于保守的取整。主界第一位的旧稀疏测试在第 8 个主元处拒绝了同一份输入。直接展开秩一项的稠密整数检验通过。将边框坐标的单位放大，负对角按平方同步放大，可以减少取整的相对损失。这个操作保持精确的舒尔补，不能修复真的负方向。取整矩阵与取整之前的目标矩阵要分开判断。

在最终门槛的互补递推中，尽管两次改变边框缩放，旧候选仍在第三层失败。按互补递推的未缩放整数矩阵算，找到了相对普通对角项约 $-8.03\cdot10^{-7}$ 的负方向。用该层总对角线的 $30/10^6$ 向上取整，增加普通坐标的价格，计入的额外费用不超过 $0.0000000114144195$。随后从头复算。文件中的最终证书已经包含这个变化，再加一次会改变目标。

## 新约束的独立试验

~~~sh
python3 -B proofs/anchor.py --leaves 4
python3 -B proofs/ten_words.py
python3 -B proofs/separate_lifts.py examples/entry-8.json --price
python3 -B proofs/entry_witness.py --modulus 8 --omit signed 2 1 3
python3 -B proofs/word_oracle.py examples/sparse.json
python3 -B proofs/linear_prices.py
python3 -B proofs/projection.py --modulus 15 --mass 3=1/33 5=32/2145
python3 -B proofs/joint_labels.py
python3 -B proofs/spread.py
~~~

* [ORACLE.md](ORACLE.md)说明如何给任意几个标签写出整系数不等式，并通过 `--word-prices` 接到已有矩阵。编译器会在真实标签上求出左端最小值。添加后仍要付共享常数、重算矩阵。
* [PROJECTION.md](PROJECTION.md)按约数上集优化，再由可行流给出反方向的界。它能同时处理多个共同奇因子。在全局证书里，只有确实来自同一组分配的价格可以一起使用。
* [JOINT.md](JOINT.md)把同一列在两种数制下的标签放在一起。[SPREAD.md](SPREAD.md)则给出真实标签的计数下界。一个值得研究的问题是如何在同一松弛中同时保留价格边际和整数行数。对单个标签做任意分割时，[LIMIT.md](LIMIT.md)第 13 节展示了可能完全失去收益的情形。



## 怎样复用极小分母构造

[SHARP.md](SHARP.md) 把普通标签分成已指名的至多两个，以及可交换的剩余标签。混合原子的维数与总标签数无关。清除分母后的目标是次数至多四的向量多项式。求每个系数在这些原子生成的锥里的非负表示，就可一次性证明所有较大的标签数。

~~~sh
python3 -B proofs/sharp_four.py --ordinary 100 --index 1
python3 -B proofs/sharp_four.py --ordinary 100 --index 1 --omit signed 1 1 9
python3 -B search/fit_sharp.py --output trials/sharp-new.json
python3 -B search/fit_sharp.py --second --output trials/range-new.json
python3 -B proofs/separate_lifts.py examples/entry-12-base4.json --all-bases --form
~~~

前两行只需要标准库。中间两行用浮点线性规划找可能的支撑，再用有理数消元和多项式恒等式判断。求得的非负表示通常不唯一。最后一行在所有合法初始约数中寻找违反的条件，并把系数还原到输入顺序。该步骤所需的行和、莫比乌斯反演和排序见 [ROOTS.md](ROOTS.md) 第 6 节。

## 继续延长同一份证书

原价格覆盖的列包括 12,465 及以上模数。要把更小模数接回来，先按最大素因子分组。初始块内用 [ALLOWANCE.md](ALLOWANCE.md) 检查漏点，后续素数则可用 [CONTINUATION.md](CONTINUATION.md) 在其成为纯列时计价。下面的命令固定本稿的数值。更换输入时需在代码中同步改动截断、纯负载及其分组，并重新证明新的误差界。

~~~sh
python3 -B verify_all.py supplement
python3 -B proofs/advance.py
python3 -B proofs/advance.py --alternate
~~~

若多个候选模数在同一素数处出现，要核算它们一起加入时的增量。单列增量可以因其他列先加入而增加。逐列估计时，后一列必须使用已经纳入先前各列的基准，或用能控制所有更大基准的共同上界。

## 对两侧的行同时计价

[PARTNERS.md](PARTNERS.md)中的线性规划允许两侧的顶点有不同的价格。较小侧的规模取 9 至 13。以下例子从 11 比 16 的价格中读出有序列表，求一组新价格。需要 NumPy 和 SciPy。只在新目录下保存候选文件。

~~~sh
python3 -B search/fit_branch.py --rows 27 --left 11 --rounds 2 \
  --seed proofs/side-prices/11.txt --output trials/side11.txt
python3 -B proofs/side_prices.py
python3 -B verify_all.py height-more
~~~

首条命令将新价格写成整数，并用精确计算报告该侧规模的上界。输出即使未低于要求的流量也可保留作下一轮的候选。第二条命令只读随包的五份价格。最后一条命令重建遗漏量，核对全部配对证书。用新的较小侧规模或行数时，还要验证遗漏量、匹配及有限枚举的截断对该参数仍然成立。

## 固定一个分母，或固定一组标签

~~~sh
python3 -B proofs/resistance.py --ordinary 400 --entry 1 2
python3 -B proofs/resistance.py --ordinary 400 --flow 0 15
python3 -B proofs/sample_repair.py --ordinary 400 --omit signed 1 3 200 --count 4
python3 -B proofs/clique_levels.py --labels 6 --radix 2 2 2 --agreement 2/5 2/5 1/10
python3 -B proofs/clique_levels.py --labels 6 --radix 2 2 2 --weights 1 1 -3 --words
python3 -B proofs/clique_levels.py --labels 12 --price 1 3 4
python3 -B proofs/linear_prices.py examples/clique-12.json --depth 4
~~~

[RESISTANCE.md](RESISTANCE.md)的表可以用来检查新算法是否错误地接受全部数据，或错误地拒绝删减数据。若想降低分母，可分别改变三个组件的占用率，用整数条件检验相等概率的分子，再检验所有非负性预算。对于固定图，还可以用最小能量的单位流替换程序中的有限流。

[CLIQUES.md](CLIQUES.md)讨论固定一组位置后各层相等对数的联合分布。只有两两数据相同时，总数判据才直接决定共同可实现性。一般输入可以先选定一组位置，再对层做精确分离。新产生的价格还需通过相应的矩阵核验。

## 让同一个模 3 余数参与定价

[TRIADIC.md](TRIADIC.md) 和 [COLORS.md](COLORS.md) 各有一个独立的搜索入口。第一种用三次卷积，第二种用三角形向量和一张半正定矩阵。它们对同一批重合事件取下界。一次复算只用其中一个。

### 先生成可以重用的支撑数据

    python3 -B search/color_inputs.py --output trials/main.json.gz
    python3 -B search/color_inputs.py --windows --output trials/windows.json.gz

初始表、支撑、二进制预留量和三色能力都从验证源码重新计算。输出有三组长度为 4096 的分数表，另有偶数旧行的分量、每个支撑上能够保留的比例和一张可选近似表。换另一条递推时加 --alternate。两个搜索程序只读这种中间文件。完整证明复算不会读取它。

### 给三次卷积选择支撑价格

    python3 -B search/fit_unions.py --test
    python3 -B search/fit_unions.py --input trials/main.json.gz \
      --output trials/new-unions.txt

所求的是 [式 (15)](TRIADIC.md#individual-prices-on-the-three-masks) 中的 $b_T=j_T/500$。先让每个 $j_T$ 可以是实数，把该支撑的质量分到相邻的两个整数格中。对并集的惩罚函数作反演的转置，和另外两份子集和的卷积相乘，就能算出将一小份质量从一个格移到另一个格的导数。最低总价格对排序有折点，使用一种按排序填充得到的次梯度。把结果取整，再用整数卷积同时核验起点和终点。取两者中较好的一张。可用 --start proofs/unions.txt 指定起点。搜索不保证最优。

### 拟合三色矩阵

    python3 -B search/fit_colors.py --demo
    python3 -B search/fit_colors.py --input trials/main.json.gz \
      --approximate --output trials/new-colors.txt.gz
    python3 -B search/fit_colors.py --input trials/windows.json.gz \
      --template proofs/colors.txt.gz --output trials/new-window-colors.txt.gz

第一条在 14 点上以方向差分检查连续目标、检验价格文件格式，并运行两种整数消元。后两条可能需要较长时间。可先试 --rank 8 --warm-steps 2 --steps 3 --samples 10000 --iterations 10 --rounds 1 --polish-steps 10 --cutoff 0.000003。这样的短搜索只适合检查流程。

* --cutoff 控制保留顶点的最小候选容量，默认 $8\cdot10^{-9}$。--template 用已有证书指定保留的类型与支撑，忽略其他价格。--approximate 用两处根值的下端点之差为后续增量建议容量。即使候选容量偏小，证明程序仍按原先的上界为裁剪收费。
* 设对角价格为 $D_i$，边价格为 $h_{ij}$。在暂定的低秩向量与空缺量上，对每一条边加入有界的二次正则项再取最优价格。若本轮步长为 $\eta>0$，从旧值 $h$ 出发，试探值为
$$
             h+\eta(1+2z_i\cdot z_j-t_i-t_j).
$$
  把试探值截到从零至边容量的区间。见 [color_kernel.cpp](search/color_kernel.cpp)。对角价格向 $t_i+\|z_i\|^2-1$ 指出的方向移动。局部不等式的乘子向违反量指出的方向移动。固定这些步长后，可用 L-BFGS-B 拟合向量与空缺量。每隔几轮抽取有权重的二元与三元组，加入违反的条件。
* 默认先在至多 16 维作 72 轮较大的调整，再在 44 维作 76 轮较小的调整，后者取最后 25 轮价格的平均。最后固定边和局部乘子，用一组低秩试探向量估计所需对角线，沿最小特征值的方向反复检查并补足。导出时再增加安全量，所有增量在整数价格中全额计入。
* 完整的整数价格文件随证明提供。抽样、特征值算法和数值库版本都会影响新搜索的路径。程序给出的近似分数没有证明效力。一份新价格只有通过相应的整数检验，才能用于相应的结论。

### 把新表交给完整验证器

下列命令把证明文件复制到新的临时目录，只替换一份建议价格，再运行通常的验证器。原文件、日志和完整性清单均不改变。最后两种算法还应加 --alternate、--dense 或同时加两项再检查。三次卷积路线也支持这四种组合。

    python3 -B search/replay_candidate.py triadic trials/new-unions.txt
    python3 -B search/replay_candidate.py joint trials/new-colors.txt.gz
    python3 -B search/replay_candidate.py windows trials/new-window-colors.txt.gz

若整数消元失败，可以增加对角线并重新核对余量。若通过消元而总扣减不足，需要重新选价格或改进数学估计。这个入口不会改变门槛、递推参数、要支付的漏点费用或解析假设。

## 本轮主证书的选择与复核

当前的门槛是 12376。检验从 [joint_renewal.py](proofs/joint_renewal.py) 开始。在 [coupled_levels.py](proofs/coupled_levels.py) 中保留旧模板与可用边的编号，重新指定乘子。`coupled-joint.gz` 给出三元与四元联合条件的新乘子，`coupled-sibling-updates.txt.gz` 给出兄弟节点约束，`coupled-extra-edges.gz` 给出追加请求。所有这些数只指定想用多少，每个请求都须经过相应的范围或容量核对。`coupled-signs.hgz` 的多层价格在两个区间共用。

两个区间在 $17/4000$ 相接。先确定共同的高位价格，再分别调整第一位的两组价格。第一位各自的剩余分布、带符号约束和对角费用由 [interval_rows.py](proofs/interval_rows.py) 和 [secant_profiles.py](proofs/secant_profiles.py) 核算。只有两套普通对角线逐项的较小值参与确定旧行次序。新价格文件给出的浮点目标，不能代替整数主元检验或[逐组损失比较](VARIATION_REBATE.md)。

搜索目录包含若干较早阶段的辅助程序，可以用来研究参数与价格的影响。复现已经给出的数值只需要固定的整数输入和验证程序。这里没有提供逐步重现全部试验性优化轨迹的脚本。若要换门槛，须先确认旧行和后续列的划分是否变化，再重建两类价格、颜色需求和尾项，最后还要核对全部六张矩阵。
