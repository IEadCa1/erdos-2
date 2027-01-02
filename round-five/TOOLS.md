# 第五轮工具与复算指南

这里所有命令均从包含 round-five 的上一级目录运行。小算例使用 Python 3.10
或更高版本。大规模计算还需能以 C++17 编译有符号 128 位整数的 Clang 或 GCC。
Lean 文件只用 Std，本轮用 4.37.1 检查。可选的调价程序需要 NumPy、SciPy，
整数核验不使用它们。网页可离线打开。

## 先看工具能回答什么

| 我想知道的问题 | 直接入口 | 输出怎样解释 |
|---|---|---|
| 单独最优的两组余数还能不能加第三组 | [三表演示](examples/contacts.html) | 固定所示的无碰撞两表，最小总碰撞是 1/9。三组同时改，最小为 1/16 |
| 只有模 4 和模 3 两边的质量，如何给模 12 碰撞定价 | [collision.py](collision.py) | 只看边际可用参数不等式。小表还可以精确枚举森林。允许用正半定矩阵为特定边定价 |
| 旧行能否分摊成指定的分布 | [atoms.py](atoms.py) | 给出必须损失的首次分配质量。每个模数只能选一个余数 |
| 允许每格偏离均匀很多，结论还有多强 | [concentration.py](concentration.py) | 输出满足上限所需的总缺额，以及允许任意分布时被迫超出上限的质量 |
| 两个投影分开都过关，合并会怎样 | [joint_atoms.py](joint_atoms.py) | 只改变模 12 那条约束，查看上下两侧严格分离。上限是为分离实验选的 |
| 一定有多少旧行缺额 | [depth_partitions.py](depth_partitions.py) | 不用均匀性。枚举的是素因子集合的分拆，先后深度用同一着色 |
| 整体分布足够平衡能否代替逐组检查 | [rounding.py](rounding.py) | 限定旧定价的反例。给每个旧模数一个标签，同时满足全树总变差检验 |
| 不知道具体余数时，怎样依格局选费率 | [模 84 演示](examples/grid.html) | 切换同列、分散、极端和临界格局。可逐格改变位置 |
| 已有行、列、单格价格，最多能补齐多少格 | [ferrers.py](ferrers.py) | 返回可达图样、整数策略的混合、再多一格所需的全部阻断价格 |
| 更换一组高区间价格后能否严格通过 | [reprice.py](reprice.py) | 重新生成全部整数矩阵和扣减，最后才检查是否小于 1 |
| 怎样搜索一份更好的价格 | [search/fit.py](search/fit.py) | 输出需另行核验的候选。只在搜索中使用浮点数 |

## 小型自检

~~~sh
python3 -B round-five/check.py
python3 -B round-five/check.py --node --lean
python3 -B round-five/check.py --extended
python3 -B round-five/check.py --cpp
~~~

第一条重算小例子、故意改坏证书并确认程序会拒绝，并核对日志中的上下界、计数和价格文件摘要。
第二条还需 Node 和 Lean，会测试两个演示、行数计算器和四份 Lean 证明。
第三条重算较大的旧行、浓度和素因子分拆表，需要较长时间。
第四条需要 C++17 编译器，会把计数程序的两种强制上界与直接有理数计算对照 2240 次，并复算四表不等式与五表例外。
这些命令均不会重建全部大矩阵。完整包可加上 --sources 核对上游输入并组装隔离副本。
本地原始日志在 [logs](logs)，机器可读结果在 [results.json](results.json)。

### 直接使用独立部件

~~~sh
python3 -B round-five/twelve.py
python3 -B round-five/collision.py
python3 -B round-five/shared_pair.py
python3 -B round-five/global_block.py
python3 -B round-five/ferrers.py --grid 12 7 --budgets 4/5 7/5 3/5
python3 -B round-five/atoms.py --bits 5
python3 -B round-five/atoms.py --bits 3 --retained
python3 -B round-five/atoms.py --bits 8 --export atom-cuts.csv
python3 -B round-five/joint_atoms.py
python3 -B round-five/concentration.py --depth 9 --caps 2 5/2
python3 -B round-five/partition_bound.py
python3 -B round-five/depth_partitions.py --minimum 10001
python3 -B round-five/rounding.py --moments
~~~

局部碰撞程序和矩形问题不需要读取上一轮的价格。
row、column、cell 三个预算按此顺序给出，使用分数可以避免输入浮点误差。
矩形程序的规模主要取决于有界整数分拆数。建议先改小型案例。

旧行 CSV 把每条见证保存为二进制深度、奇支撑掩码、所用最大原子数、
以 $2^{-64}$ 为单位的损失下界、最小符合条件的模数。奇支撑最低位代表 3，
其后依次为 5 到 43 的素数。最后一层合并更深指数。导出路径应当是新文件。

### 在自己的表上复用

在 round-five 目录的 Python 环境里，下面的调用只用行和、列和就能给出碰撞下界，
不用查看 12 个位置的具体耦合。

~~~python
from fractions import Fraction as F
from collision import projection_cut
from ferrers import capacity

margins = [([F(1, 4)] * 4, [F(1, 3)] * 3)] * 3
edges = {(0, 1): 1, (0, 2): 1, (1, 2): 1}
print(projection_cut(margins, [1, 1, 1], edges))
print(projection_cut(margins, [1, 1, 1], edges, exact=True))

n, attained, cuts = capacity(12, 7, F(4, 5), F(7, 5), F(3, 5))
print(n, attained, len(cuts))
~~~

前两个输出分别是 1/20 与 1/16。第三个例子还可查看达到上界的混合和阻断价格。把 exact=True 改为 optimize=True 可用有理数二分自动选参数。第三个问题最多能补 17 格。
对一般图，非对角价格与给定对角线合在一起必须是正半定的，程序会验证。
若某一对不满足共同投影的假设，就不要给它价格。调用
global_block.check_list(moduli,R) 可对有限的互异整数表做模 84 预算检查，
其中 $R$ 为与 84 互素的外部模数。返回 True 表示已排除，False 表示没有结论。

## 从原始输入复算大结果

需要完整包。不同机器上耗时不一，单个大计算可能持续几十分钟以上。
建议逐条运行，保留几个 GB 临时磁盘和充足内存，先用单线程。
CXX 指定编译器，C90_GRID_JOBS 和 C90_MATRIX_JOBS 控制上游任务，
C90_COUNT_JOBS 控制本轮的行数直方图。大多数命令自动清理临时目录。
使用 --keep 或 --sources 时请指定尚未存在的目录。

### 一般候选上界 12369

~~~sh
python3 -B round-five/verify.py --quick
python3 -B round-five/verify.py --sources inspect12370
python3 -B round-five/verify.py --direct --keep k12370-direct
python3 -B round-five/verify.py --keep k12370-alt
python3 -B round-five/verify.py --original
~~~

默认采用互补递推。--original 仅启用上一轮留下的 12370 候选价格，
不加入本轮的缺额分支。此模式的互补路线也能严格小于 1。
若同时要求 --original 和 --direct，则原始终值略高于 1，
程序会按设计拒绝出具严格排除。正常的两条新路线都要求全部六张矩阵通过。
可加 --dense 改用另一份整数消元实现。

提供 [直接](logs/12370-direct.sha256) 和 [互补](logs/12370-alt.sha256)
两套矩阵摘要。将 --keep 输出与相应清单比较可以确认检查的是同一批矩阵。
本轮另外用全矩阵消元逐张复核，见[直接记录](logs/12370-direct-dense.log)与
[互补记录](logs/12370-alt-dense.log)。

### 无行数限制的 10001

~~~sh
python3 -B round-five/transfer.py --direct
python3 -B round-five/transfer.py
python3 -B round-five/reprice.py --direct
python3 -B round-five/reprice.py --record --keep recorded
python3 -B round-five/rounding.py
~~~

前两条只改三色需求。接下来两条是本轮最终计算，使用 [prices](prices) 的整数输入。
最后一条从第三轮原表重新生成固定价格反例的计算依据，与本轮最终价格是不同实验。
对于 10001，PASS 只表示计算和证书检查通过。要排除覆盖还必须严格小于 1。
搜索、输出新价格和复算新建议的方法见[调价说明](search/README.md)。

### 原始行数的条件结论

~~~sh
python3 -B round-five/gap.py
python3 -B round-five/count.py
C90_COUNT_JOBS=3 python3 -B round-five/fine_count.py --step 8
C90_COUNT_JOBS=3 python3 -B round-five/fine_count.py --step 16
~~~

第一条把原始缺口算到小数点后 40 位，同时给出计数输入文件的 SHA-256。
后面每条均从原始参数开始。不同精度是同一问题上的单独下界，不可相加。
取整时第 16 位小数有时足以改变整数行数，故复核程序用 40 位区间检查两侧幂。
推荐同时阅读[定价证明](PAIRED_COUNT.md)与[原始差分引理](../branch-transfer/JOINT_DIFFERENCE.md)。

