# 从模四到任意二进制深度

开头可以先看两张表。把奇数行上的两个模三标签互换，所有行和、列和及奇偶支总量都保持不变。两种逐轴顺序在两张表上也都得零。正确的联合最优总量却分别为 1 和 0。

| 想看什么 | 从这里开始 |
|---|---|
| 模八手算例子、任意深度的公式和证明 | [10 页中文札记](output/pdf/Path-prices-zh.pdf) |
| 二进制任意深度，每个奇偶支至多两个有权重的完整列 | [英文证明](PATH_PRICES.md)与[路径计算器](proofs/path_prices.py) |
| 模四与模三，十二个权重完全任意 | [14 页中文札记](output/pdf/Twelve-residues-zh.pdf)与[英文证明](WEIGHTED_TWELVE.md) |
| 54 个线性式、两种顺序和最优拆分 | [十二格计算器](proofs/weighted_twelve.py)与[证书](proofs/weighted_twelve.json) |
| 为什么权重可以随结果变化 | [单轴的两函数重排不等式](WEIGHTED_REARRANGEMENT.md) |

这两个定理适用于不同的权重范围。路径公式能处理任意二进制深度。第二坐标可以是素数幂，每个奇偶支的正权重只能出现在两个指定的完整列上。十二格定理允许所有格子同时有权重。两者都允许单格权重超过预算，并给出抽象费用模型中的取等构造。

## 用自己的表计算

复制[模八示例](examples/path-eight.json)。字段 radices 按低位到高位列出第二棵树的各层分支数，例如模九用 [3,3]。columns 先列偶数行的两个列号，再列奇数行的两个列号。weights 按整数余数 0、1、2 等依次列出这两个位置的非负权重。行数应为 2 的正整数次幂。budget 是完整重排项的预算。分数可写作字符串，例如 "3/7"。计算只需 Python 3.10 或以上版本的标准库。

~~~sh
python3 -B proofs/path_prices.py examples/path-eight.json
python3 -B proofs/weighted_twelve.py --budget 2 --weights 0 0 1 0 1 2 2 1 2 0 2 1
~~~

## 复核

~~~sh
python3 -B proofs/path_prices.py
python3 -B proofs/weighted_twelve.py
python3 -B proofs/weighted_twelve.py --example
~~~

第一条列举固定两列支撑的 65,536 张模八零一表，检查 288 次完整的两遍排序和取等实例，并在模四时与十二格公式交叉核验。第二条重新枚举十四维锥，核验排序、乘子、取等构造与折线保证。第三条打印十二格严格改进例子的合并步骤。对应日志见[路径](logs/path-prices.log)与[十二格](logs/weighted-twelve.log)。

用 Lean 4.37.1 与 Std 可额外检查局部论证。

~~~sh
lean -DwarningAsError=true lean/PathPrices.lean
lean -DwarningAsError=true lean/WeightedTwelve.lean
~~~

[树上的递推](lean/PathPrices.lean)对任意有限二叉树检验两种递推的等价性、直接配对的消去与加法界的算术部分。[十二格排序](lean/WeightedTwelve.lean)检验 119 个代表的有理费用下界。一般排序构造、极射线完整性及一般取等证明未全部形式化。

这里研究的是覆盖系统第 2 题会用到的局部不等式。不能把局部提高的比例直接乘入一般上界。两个中文原稿都可以用 XeLaTeX 编译两遍。
