# 从模四推广到多坐标的余数重排

如果只读一个例子，请从[第三册第 1 页](output/pdf/Prefix-closure-zh.pdf)开始。模八的八行可按模四分成四对。每对取一行做检验，再检验余下四行，最好只能得到 1。把每行的总使用量保持不变，改成四种各占四分之一的选法，就能得到 3/2。这个例子的完整联合最优值也是 3/2。

## 按手里的问题选方法

| 给定什么 | 能算什么 | 证明与程序 |
|---|---|---|
| 模四和模三的十二个非负权重 | 取 54 个线性式的最小值，得到精确价格 | [第一册，14 页](output/pdf/Twelve-residues-zh.pdf) · [证明](WEIGHTED_TWELVE.md) · [计算](proofs/weighted_twelve.py) |
| 任意深度二进制和另一棵树，每个奇偶分支至多占两列 | 沿树递推，得到精确价格 | [第二册，10 页](output/pdf/Path-prices-zh.pdf) · [证明](PATH_PRICES.md) · [计算](proofs/path_prices.py) |
| 任意多棵前缀树，有些格子的权重为正 | 判定任意目标前缀组合能否得到正价，构造推导树 | [第三册，22 页](output/pdf/Prefix-closure-zh.pdf) · [证明](PREFIX_CLOSURE.md) · [计算](proofs/prefix_closure.py) |
| 固定各轴的分支数 | 判定能否让所有固定顺序同时失败，构造最少格子的例子 | [完整分类](ORDER_GAP.md) · [计算](proofs/order_gaps.py) |
| 任意深度二进制和模三，三列都允许有权重 | 在线性时间内找到删到零的最小费用。预算内的权重还给出相差至多两倍的上下界 | [证明](TRIT_PRUNING.md) · [计算](proofs/trit_pruning.py) |
| 各坐标投影互不相交的大块，每块由共同经过一点的长方体加权得到 | 精确价格，以及逐轴顺序在这个类上的最坏倍数 | [证明与短词推广](RECTANGLE_PRICES.md) · [计算](proofs/rectangle_prices.py) |
| 模八和模三的二十四个权重 | 平衡选行的最佳下界、行平均上界，以及相对互补选行的最优倍数 3/2 | [证明](SUFFIX_COUPLINGS.md) · [计算](proofs/suffix_couplings.py) |

这里的价格指重排损失与各个余数格上已知损失相加后，能统一保证的目标损失系数。每次计算用**总和**作单位。按均匀概率使用时要除以格子数。[单轴重排](WEIGHTED_REARRANGEMENT.md)解释了带权问题从哪里来。

## 从可手算的反例开始

即使逐轴的每一种顺序都给出零，联合检验仍然可能给出正数。模八与模三有[六格例子](examples/prefix-six.json)。模四、模三、模五组成的 60 个余数有[八格例子](examples/order-sixty.json)。在各自的网格上，都不能再少用一格。

~~~sh
python3 -B proofs/prefix_closure.py --input examples/prefix-six.json
python3 -B proofs/prefix_closure.py --input examples/order-sixty.json
python3 -B proofs/order_gaps.py --axes 2,2 3 5
python3 -B proofs/trit_pruning.py --example
python3 -B proofs/rectangle_prices.py --input examples/rectangles.json
python3 -B proofs/suffix_couplings.py --example
~~~

[前两册说明](PATH-ZH.md)给出十二格和路径输入的格式。运行程序时加 --help 可看参数。使用 Python 3.10 或以上的标准库，分数可以写成 "2/7"。第三册最后五节证明的 3/2 比较两种从模四取得的下界。六格例子说明这两个下界可以同时为零，即使模八联合价格为正。

## 逐项复核

在包的根目录运行。平衡选行的完整证明需要 GNU 或 Clang 的 C++17 编译器，默认名为 g++，可用环境变量 CXX 指定。程序在临时目录编译。

~~~sh
python3 -B proofs/weighted_twelve.py
python3 -B proofs/path_prices.py
python3 -B proofs/prefix_closure.py
python3 -B proofs/order_gaps.py
python3 -B proofs/trit_pruning.py
python3 -B proofs/rectangle_prices.py
python3 -B proofs/suffix_couplings.py
~~~

最后一条核验 48 个极点和 476,171,136 组三比二不等式所需的整数模板组合。[日志](logs/suffix-couplings.log)给出每类剩余的搜索数。十二格锥的完整性、取等构造、树的排序证明和算术应用有各自的证明责任。前两册另有两个 Lean 4.37.1 加 Std 的局部检查，范围见[前两册说明](PATH-ZH.md)。第三册的证明采用数学论证与可执行的有限检查。

三册原稿见 [twelve_zh.tex](paper/twelve_zh.tex)、[path_zh.tex](paper/path_zh.tex) 和 [closure_zh.tex](paper/closure_zh.tex)，用 XeLaTeX 各编译两遍。文件校验值见包内 SHA256SUMS。

这些结果服务于 Erdős 第 2 题。代入覆盖系统前，需在每个真实分支上证明相应损失可用，并核对所有重排项共享的预算。局部最优倍数不能直接换算成最小模数上界的改进。
