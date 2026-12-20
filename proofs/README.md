# 模互异覆盖系统的最小模数问题

本包供数学复核与后续研究使用。五份中文札记的正文源文件在 tex 目录，另附五篇英文推导、程序、公开参数附件和本次复算记录。没有向任何网站或外部作者提交。

## 阅读建议

如果只读一篇来找下一步研究方向，建议从札记 05 的式 (5)、(7) 开始。那里把尚未解决的部分写成真实余数相容性产生的有符号误差，并给出一个揭示错误捷径的整数覆盖。数值基准自身不能证明一般的 $10000$。

| 关注点 | 先读 | 离线复算 |
| --- | --- | --- |
| 目前的无条件候选上界 | 札记 02，特别是模四相容性 | main，另有 alternate 和 cross |
| $10000$ 的下一步 | 札记 05 第 2 至 5 节 | pointwise 和 local |
| 两项有条件的 $10000$ | 札记 03、04 | size、study、density |
| 证明方法的障碍和自适应算子 | 札记 01 第 17 至 27 节 | orders、local、pressure、stages |

各篇的解析论证与程序一一对应。复算不把日志中的结论作为输入。

## 主要结果

1. **候选上界 $C_{90}\le12999$。** 直接从任意模数均不小于 $13000$ 的系统出发。保留初始偶模数在模 $4$ 上的两位信息，把相容性与后续压力合并计价，再对所有允许模数作整体递推。有限段两种计算路线的最终上端点分别为 $0.9999324923671998$ 和 $0.9999134814627197$，都小于所需的 1。见 [英文推导](UPPER.md) 和中文札记 02。
2. **目标 $10000$ 的方法障碍。** 对指定的初始 11 素数集合、之后的素数升序和联合比较公式，$K=10001$ 时全部实参数与初始排列共用下界 $0.8189027$，可用总量小于 $0.812494$。再允许札记 01 第 15 节所定义的一类单坐标配对修正，仍有超过 $0.001227$ 的缺口。见 [英文推导](BARRIER.md) 和中文札记 01。它不限制所有可能的证明方法，也没有给 $C_{90}$ 提供新的下界。
3. **一万门槛下的真实结构约束。** 设每个模数 $d=am$，其中 $a$ 的素因子均不超过 $31$，$m$ 的素因子均大于 $31$。若所有模数至少为 $10001$，则有一个 $m>1$ 至少出现 $602$ 次。满足 $\Omega(m)\ge4$ 的不同 $m$ 至少有 $473561$ 个，且仅这类模数即超过一千万条。这里 $\Omega$ 计重数。特别地，至多一千万条同余类的模互异覆盖一定有模数不超过 $10000$。主要方法是取因子封闭的组内压缩、两次乘积测度反向相关以及任意加列次序下的边际费用分配。见 [英文推导](STRUCTURE.md) 和中文札记 03。
4. **原始模数的倒数和与最小割。** 若所有模数至少为 $10001$，则仅统计最大素因子落在 $[37,30000]$ 且其指数恰为一的模数，倒数和就超过 $2.15$。这给出无条数限制、倒数和至多 $2.15$ 的覆盖的最小模数上界 $10000$。方法用到超模函数的阈值积分，给出了最佳线性截距的精确公式与标量情形的有限最小割模型。用互补因子的条件几何律同时检验整类流量。见 [英文推导](FLOW.md)、中文札记 04 及可复用的 flow.py。
5. **真实分支的整数条件。** 对分支数和互素坐标组的预算，给出一个精确的放松问题和两个快速下界。旧比较即使最优也无法排除的一个投影例子，实际漏量严格大于 $17/592$。另有无穷尾项估计，用于把局部测试接回一般有限系统。见 [分支程序说明](local/README.md)。
6. **超出固定参数假设的自适应规则。** 在每条原始行上预先标记一个比例，根据真实纤维上的标记负载选取扭曲参数。札记 01 第 17 至 18 节给出保留方向凸性的一组微分条件。只依赖总负载时，第 19 至 20 节将自适应费用下估为对固定参数的混合，原障碍仍成立。按来源区分负载后，在具体的两层投影中，逐层固定参数的最小费用为 $1313/1296>1$，自适应费用为 $644677/655344<1$。第 21 节和 local/selector.py 将指定策略族中的标记选择写成单层线性规划，附有原问题、对偶和分区顶点三种核对。一般情形下按来源区分行的规则尚未给出新的无条件数值上界。
7. **完整模型的首层检验。** 对 $K=10001$、初始块升序、后续 $41$ 至 $239999$ 的公开参数，只改变 $37$ 这一层。允许按旧整数选择沿整除关系递增的任意参数。第 22 至 24 节给出统一费用下界 $0.8207643281786759$，仍大于可用总量。若参数处处不低于表中首项，调整还不能降低该模型的费用。对应的整除关系流量检验和札记 04 的线性定价网络解决不同问题。
8. **多层同时改变的影响。** 札记 01 第 25 至 27 节建立一次正推和一次逆推得到的费用预算。若固定完整比较模型和初始升序，允许 $30000$ 以上全部层及 $37$ 至 $30000$ 的任意两层按历史自由选参数，其余层保留公开表，比较费用仍超过 $0.81352$。这一结论无须假定例外参数本身随负载递增。程序还检查了所有大于 $5000$ 的层同时放开的情形。
9. **重排误差归约。** 假设可以在嵌套后的每个状态任选两个参数中的较优值，数值基准至多为 $0.6085922827753150$。真实投影中直接这样做会给出错误结论，局部例子的嵌套值为 $607/1147$，同类末层检验下确界为 $1/2$。札记 05 的主命题要求任何假想反例沿特定路径积累超过 $0.2039$ 的归一化误差。能否证明相反的误差上界仍是开放步骤。见 [英文推导](TRANSFER.md)。

以上是 AI 辅助的计算数学研究草稿。解析论证和程序尚未经外部独立复核、同行评审或形式化验证。main 和 alternate 独立重算有限段。cross 还替换了初始权重算法、中段、尾项与二进增量，结果为 $0.9999227252804424$。三条路线共用公开参数和图约束审计。正向方法在 $K=10001$ 得到 $1.0594653204746135$，尚不能证明无规模限制的 $10000$。

## 离线复算

在解压后的本目录打开终端。若只复算一千万条的结论，运行 python replay.py size，仅需 Python 3.10+ 标准库。完整复算建议 Python 3.10+ 与 64 位 GCC 13 或更新版本。无需第三方 Python 包或网络。C++17 程序需要有符号 128 位整数。用环境变量 CXX 可以指定编译器。OpenMP 仅用于障碍证书；若编译器不支持，可给 replay.py 加 --serial。下列任务会在临时目录编译程序并删除临时文件，日志不作为数值输入。

~~~text
python replay.py hashes
python replay.py tests
python replay.py local
python replay.py main
python replay.py alternate
python replay.py cross
python replay.py study
python replay.py size
python replay.py density
python replay.py pressure
python replay.py stages
python replay.py pointwise
python replay.py scalar
python replay.py joint
python replay.py orders
python replay.py diagnostic
~~~

也可直接用 python replay.py full 运行全部任务。完整复算包含多次大规模状态递推，耗时可能为数十分钟，依机器和编译器而定。联合下界默认至多使用四个线程，若内存紧张可以使用 --serial。要单独复算上界，运行 main 即可。Windows 环境如只有 py 命令，可将 python 替换为 py -3。

| 任务 | 检验范围 |
| --- | --- |
| hashes | 与包内 SHA256SUMS 核对文件，验证内容是否一致，不能认证来源 |
| tests | 初始权重和望远镜恒等式，5 个故意损坏的约束，1000 组精确递推恒等式，三阶包络，64 个小型 CRT 直接枚举，120 个分组检验，2592 个含重复因子的计数检验，最大流、阈值积分、流量约束与汇点计数检验，768 个例外层选择，3 个故意损坏的偏序流 |
| local | 649 个小预算向量的穷举、局部例子、删去超大素因子后的必要条件、自适应比较、重排反例及 50 个小型覆盖的有符号路径检验 |
| main | $K=13000$，带符号余项、缩减的因子状态、模四修正 |
| alternate | 同一 $K$，有限段改用 $V+E$ 递推、凸插值和直接试除 |
| cross | 有限段用替代法，另行计算初始律、中段、无穷尾项与二进增量，共用模 4 约束核验 |
| study | $K=10001$，正向诊断允许超过 1，另证三项结构条件 |
| size | 仅用标量比较和 Python 标准库复算 473561 个不同大素因子部分及逾一千万条的结论，与 study 共用次数、容量和尾项模块 |
| density | 包含 size 的全部核验，另检验 177870 个源点容量与流量下界，证明倒数和条件 |
| pressure | 对完整模型的首层递增反馈，计算延续值与增量下界，再按整除偏序核对流量 |
| stages | 对任意例外素数集合计价，输出整体影响上界，复核后缀递推 |
| pointwise | 只算嵌套模型的逐状态数值基准，不给出真实覆盖上界 |
| scalar | 标量模型的参数障碍，整数加权算术--几何平均证书 |
| joint | 联合模型的参数障碍，初始升序 |
| orders | 全部初始排列和单坐标修正上限，实际运行的下界会交给 pair_ceiling.py |
| diagnostic | 用长双精度重新枚举、按每个素数 65 个值查错；这不是连续域的证明 |

## 建议的审查顺序

- 先读 UPPER.md 的第 2、3 节。核查初始权重重排中的首位边际，特别是把分配损失限制在同一份预算中的步骤。generator.py 只生成候选分配，audit.py 另外重算约束并核对每个不相容组。
- 再读 UPPER.md 第 5 节。检验余项恒等式、丢弃大状态时的符号以及最大化小因子数所用的指数交换论证。残差程序走完 152171535 个状态。替代程序不使用残差的斜率表。
- 复核 BARRIER.md 时应区分“每层共用一个实参数”和“每个状态独立选择”。式中的下确界位于状态求和之外。证明所用的辅助核只为比较泛函提供下界，不能据此给真实覆盖指定依赖于嵌套随机数的参数。
- 复核 STRUCTURE.md 时先看第 2 节的两次反向相关和第 5 节逐列的费用上界。第 7 节给出不需联合递推的规模证明。注意对所有组计费的次序与联合递推处理素数的次序互不干扰。
- 复核 FLOW.md 时先看第 1 至 2 节与 flow.py 的小例子，再检查第 4 节中的条件几何律。源点容量必须使用完整指数分布。仅在对汇点接收量取下界时把大素因子指数压至一次。
- 检查 logs 的逐项结果。正式的上界与障碍验证均以整数或有理数计算。英文正文和中文札记中的显示值向保守方向舍入。

## 参数和来源

本包直接借用 [Sonny 的公开附件](https://github.com/SonnyChecksIn/erdos-covering-90a-ub/tree/1114c5b51b0cd78d1145a5005fed5047445457e1)，保留 upper/SONNY-LICENSE.txt。upper/cert_90a_ub.json 的 SHA-256 为 5d5b71771a6b115f152cc7798a1fefd3faf9951d9c733213e4e5c11049bfe707。该附件原本陈述的是 13099。程序使用其中的参数表，门槛由本包另行给出，未导入上游程序的正向数值结论。若进行版本管理，请勿自动转换该 JSON 的换行。

初始首位保留来自对 [Chunyin Zhao 的多项式环论文](https://github.com/Naszt/covering-system-papers/tree/main/papers/polynomial-ring-nonexistence) 第 4 节的研究。相关证明路线、旧计算和来源链接列在五篇英文推导及中文札记中。

## 中文源码

在 tex 中对 paper.tex、upper.tex、structure.tex、flow.tex 和 transfer.tex 分别运行两次 XeLaTeX。需 ctex、Fandol 字体和标准 TeX Gyre 字体。正文不依赖插图即可阅读。复刻页眉、页脚和辅助图需另装 reportlab、pypdf 并执行 finish_pdf.py。绘图脚本默认使用 Windows 字体，也可通过 NOTE_CJK、NOTE_LATIN 和 NOTE_BOLD 指向本机可用的 TrueType 字体。文档制作工具只用于排版，数值复算不依赖它们。

## English quick start

Start with TRANSFER.md for the signed transfer deficit and the counterexample to pointwise optimization after nesting. The pointwise task computes a benchmark only. Read UPPER.md for the positive result, BARRIER.md for the obstruction and STRUCTURE.md for the weighted divisor-ideal inequalities. For the conditional result at 10000, python replay.py size uses only the standard library. Run python replay.py study for all three structural conditions, including the bound of 602 rows sharing one rough part. Read FLOW.md for the linear pricing theorem and its cofactor application. The density task includes size and adds the restricted reciprocal-sum certificate. Use flow.py for the finite exact solver. See BARRIER.md §§7–11 for a marked-load adaptive comparison and a proof that feedback on the total load alone still meets the same obstruction under the specified convexity assumptions. The pressure task tests all increasing rates at 37 for the specified continuation using a flow on the divisor lattice. The stages task also checks simultaneous rate changes on arbitrary subsets via forward charges and backward values. The stand-alone branch test is documented in local/README.md. Run python replay.py main for the primary upper-bound certificate, python replay.py alternate for a second finite recursion, and python replay.py orders for the obstruction allowing every initial permutation. Use python replay.py full for all checks. The cross task additionally replaces the initial-law computation, middle and infinite estimates, and binary increments. It shares the parameter input, domain checks and logical graph audit. The unrestricted numerical exclusion test at 10001 is deliberately marked diagnostic. Python 3.10 or newer, a 64-bit GCC toolchain with 128-bit integers and the standard library suffice. Use --serial to omit OpenMP. The logs are outputs, never inputs to the numerical verifiers. This research draft has not been externally reviewed.

