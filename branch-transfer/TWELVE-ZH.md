# 十二个余数格

[中文札记](output/pdf/Twelve-residues-zh.pdf) · [英文定理与证明](WEIGHTED_TWELVE.md) · [纯 Python 验证器](proofs/weighted_twelve.py) · [Lean 局部定理](lean/WeightedTwelve.lean)

这是 Erdős 第 2 题的一项局部方法。保留模四的奇偶父节点，同时保留模三一位。对后续重排损失允许十二格各有不同的权重。

先将每格权重截至共同预算，再取 54 个线性式的最小值。按均匀平均计价时将结果除以 12。这给出了文中抽象插入费用下的最大保证。与挑选一种逐轴顺序相比，联合计算最多能把保证翻倍。即使同一份预算能在两种顺序间最优拆分，联合计算仍可再提高 20%。札记给出了两个上限的取等表和任意拆分预算下的比较曲线。

**读法**　先读第 1、3 节，再按第 5、6 节手算封面例子。它把两种逐轴顺序得到的 1、2，和同预算最优拆分得到的 5/2，提高到 3。第 12、13 节说明如何接到同余类的计算中，及更换分支树时要重新证明什么。

## 复算

在含有本页的目录运行。需要 Python 3.10 或更高版本的标准库。

~~~sh
python3 -B proofs/weighted_twelve.py
python3 -B proofs/weighted_twelve.py --example
python3 -B proofs/weighted_twelve.py --budget 2 --weights 0 0 1 0 1 2 2 1 2 0 2 1
~~~

第一条从头计算十四维锥，核验两遍排序、对偶乘子、取等构造与折线比较。第二条列出手算过程。最后一条按模四的 0、1、2、3 行依次输入，每行按模三的 0、1、2 列排列。接受分数输入。

另外可以用 Lean 4.37.1 核对两遍排序及全部 119 个代表的有理费用下界。它仅依赖 Std，不需要 Mathlib。

~~~sh
lean -DwarningAsError=true lean/WeightedTwelve.lean
~~~

Python 负责核对极射线的完备性和取等构造。Lean 负责排序证明与 119 个具体代表，未覆盖整个定理。日志见 [Python](logs/weighted-twelve.log) 和 [Lean](logs/weightedtwelve-lean.log)。中文原稿在 [paper/twelve_zh.tex](paper/twelve_zh.tex)，用 XeLaTeX 编译两遍。

这是研究草稿。局部的最优比例不能直接乘到全局上界上。这里只使用抽象的费用性质，单独一张最优权重表未必来自同一套真实同余类。
