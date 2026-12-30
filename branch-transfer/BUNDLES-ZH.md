# 模四及其推广 · 四册合订资料

四册共 63 页中文，附完整英文论证、可运行的有理数核验、示例输入和局部 Lean 检查。读者可以直接从[第四册的一张模二十四表](output/pdf/Tree-digit-zh.pdf)开始。删掉整格直到联合价格变成零，至少要删去三份权重。保留全部格子，真正的最优系数却是五个半单位，即 $5/2$。

## 新增的两条定理

**一棵树和一个数位。** 第一轴是一棵有限余数树，允许同一层的分支数和下一层不同。第二轴有 $q$ 种颜色。只要完整重排的预算至少为最大的行和，就能用一棵树上的线性规划求出精确价格。对于模三，树上的每个节点只需四个变量。下界由各条边使用的颜色份额证明，上界由另一个边界费用表给出。两张表都能直接核对。[证明](TREE_DIGIT.md) · [计算器](proofs/tree_digit.py) · [已解的证书](examples/tree-twenty-four-proof.json)

**整格删除会多花多少。** 如果第一轴是二进制，第二轴为模三，在同一预算条件下，最小整格删除费用与联合价格的比至多为 $4/3$。最差的例子在模四已出现，复制到任意更深的树仍然取等。只需线性次数的运算就能给出不低于删除费用四分之三的下界证书。[证明](TRIT_RATIO.md) · [计算器](proofs/trit_ratio.py)

如果某一行超出了总预算，可先检查具体下界证书需要的预算。仍不够时，第四册的程序会给出区间。第一册处理任意十二格权重，第二册在它的支撑条件下允许每个格子单独超预算。

## 阅读和复算

| 范围 | 中文稿 |
|---|---|
| 模四与模三，任意十二格权重，54 个必要的线性式 | [第一册，14 页](output/pdf/Twelve-residues-zh.pdf) |
| 任意二进制深度，每个奇偶支至多占两列 | [第二册，10 页](output/pdf/Path-prices-zh.pdf) |
| 任意多坐标上的正价判据，逐轴失效的最小支撑与模八平衡选行 | [第三册，22 页](output/pdf/Prefix-closure-zh.pdf) |
| 任意余数树与单个数位，充分预算下的精确公式和删除费用 | [第四册，17 页](output/pdf/Tree-digit-zh.pdf) |

在本目录执行以下命令。第二条无需重做优化，会直接核验上下两张证书。最后两条运行第四册的小规模交叉检查。

~~~sh
python3 -B proofs/tree_digit.py examples/tree-twenty-four.json
python3 -B proofs/tree_digit.py examples/tree-twenty-four.json --check examples/tree-twenty-four-proof.json
python3 -B proofs/trit_ratio.py examples/tree-twenty-four.json
python3 -B proofs/tree_digit.py
python3 -B proofs/trit_ratio.py
~~~

复制[示例输入](examples/tree-twenty-four.json)即可换成自己的表。用 --write 和新文件名可以导出证书。分支数按低位到高位的次序填写，权重行按普通数值次序填写。有理数可写为字符串。求解和核对第四册只需 Python 3.10 或更新版本的标准库。朴素有理单纯形法主要供小例子使用，可按[英文说明](TREE_DIGIT.md)另用大型求解器生成两张表。

前三册各个输入格式和完整检查入口见[分项说明](PREFIX-ZH.md)。完整复算模八平衡选行需要支持 C++17 的编译器。四份中文源稿可用 XeLaTeX 各编译两遍。

~~~sh
lean -DwarningAsError=true lean/TreeDigit.lean
~~~

第四册的[形式化部分](lean/TreeDigit.lean)使用 Lean 4.37.1 和 Std，核对任意有限二叉树上允许负边价的最小边界递推、单对颜色的分配条件，以及 $4/3$ 的算术和稳定性不等式。路径和链上测度的比较、两个排序步骤、线性规划对偶与具体覆盖的应用仍依靠数学证明。

这些是研究 Erdős 第 2 题时用到的局部比较。应用时必须重新确定可以使用的损失与统一预算，局部倍数没有直接代入一般上界。
