# 模四及其推广 · 合并到一半，还能走完吗

[第五册中文稿，18 页](output/pdf/Unfinished-sorts-zh.pdf)从一张九格表开始。挑四对相邻格子，各做一次交并。有一个逐坐标超模函数，起初总和为零，四步后升到四，而完整重排只能到三。于是，继续做多少步都无济于事。

这说明研究第 2 题时可以分开看两个问题。一段合并能否用完整的重排代价支付，以及用原始表作备用时，究竟能否靠交并把合并做完。下面的结论限定在逐坐标超模的比较中。

## 三个可复用的结论

**自动完成的范围。** 在若干棵余数树的乘积上，忽略没有数位的坐标。若只有一个坐标，或恰有两个坐标且其中一个只有两个叶子，任何合并顺序都能继续走到目标。其余情形都有走不完的例子。[完整分类与两种反例](UNFINISHED_SORTS.md) · [Lean 局部证明](lean/UnfinishedSorts.lean)

**模四与模三。** 保留两个奇偶标记和四个末位标记。从一份原始表出发共有 1,193,414 张可达表，439 张终局，共 21 类。全局最坏的代价系数恰为 $4/3$。若同一张中间表有 $h$ 份，最坏恰要补 $\lfloor h/3\rfloor+1$ 张原始表。特别是第 17 类终局，三份加一张原始表仍走不完。再多加一张，即可启动一轮轮重复的合并。这个额外需求在取正整数倍时始终存在。[终局枚举和整数核验](proofs/unfinished_sorts.py) · [整数证书](proofs/unfinished_sorts.json) · [检查记录](logs/unfinished-sorts.log)

**任意行数。** 对单层的 $n\times q$ 表，若原来每一格一份，就可以按颜色的集合划分压缩成至多 $B_q$ 个行组。模三只有五种。所有 $n\ge4$ 的单层三列表都具有与上述十二格相同的两个最坏值。另有一条路径构造，能把树与单个数位的结论从实际走到的表推广到全部保持指定频数的整数表。[行压缩、路径构造及一般备用上界](PARTITION_ROWS.md) · [排程生成程序](proofs/partition_rows.py) · [五行证书](proofs/five_parts.json) · [检查记录](logs/partition-rows.log)

## 先运行两个例子

在本目录执行以下命令，只需要 Python 3.10 或更新版本的标准库。

~~~sh
python3 -B proofs/unfinished_sorts.py --case mod12 --orbit 17 --copies 15 --write plan.json
python3 -B proofs/partition_rows.py examples/flat-trit.json --copies 18 --write rows.json
~~~

第一个例子需要六份备用表。第二个[六行例子](examples/flat-trit.json)压成五种行，程序用七张备用表完成十八份输入，共 405 次操作。第一种输出用卡片编号，第二种直接用两个集合的位掩码。每个操作指明两种输入、这一步合并的对数。另有循环次数，按顺序执行即可。

~~~sh
python3 -B proofs/unfinished_sorts.py
python3 -B proofs/partition_rows.py
lean -DwarningAsError=true lean/UnfinishedSorts.lean
~~~

前两条核对全部有限证书和若干一般构造。第三条使用 Lean 4.37.1 与 Std，证明两种小反例的步骤合法、分值单调与无法完成。[Lean 输出](logs/unfinishedsorts-lean.log)没有使用未证的占位证明。大表的穷举和一般定理分别依靠整数核验与数学论证。

## 实数混合的价格

[第六册](output/pdf/Trit-mixtures-zh.pdf)允许多张表混合并取任意非负实数权重。在任意有限余数树和三种颜色上，若总质量、每个标记的质量以及标记与颜色的混合频数都与原表一致，逐坐标超模费用的通用系数可以取 $15/11$。这个常数在只保留超可加性和三色比较的放宽模型中最优。真实树上的一般最优值还有待确定。

若不等重的不可比标记之间的质量比都至少为 $5/2$，系数可以取 $4/3$。包括至少三个字母的单层均匀表，在这里可以达到等号。模四的质量比只有二，但只要两种单色都满足最大叶子频数不超过较小的奇偶频数，同一系数也适用。以上都是价格比较，不能据此断定整数排程存在。

[超可加比较及九平面例子](TRIT_CONE.md) · [链积分与允许一种例外的推论](TRIT_LAYERS.md)

~~~sh
python3 -B proofs/trit_cone.py
python3 -B proofs/trit_layers.py
lean -DwarningAsError=true lean/TritCone.lean
lean -DwarningAsError=true lean/TritLayers.lean
~~~

## 六册中文稿

| 内容 | 文件 |
|---|---|
| 模四、模三任意十二格的精确定价 | [第一册，14 页](output/pdf/Twelve-residues-zh.pdf) |
| 任意二进制深度，每个奇偶支至多占两列 | [第二册，10 页](output/pdf/Path-prices-zh.pdf) |
| 多坐标的正价判据和模八平衡选行 | [第三册，22 页](output/pdf/Prefix-closure-zh.pdf) |
| 余数树和单个数位的联合价格与整格删除 | [第四册，17 页](output/pdf/Tree-digit-zh.pdf) |
| 局部合并的代价与整数备用表 | [第五册，18 页](output/pdf/Unfinished-sorts-zh.pdf) |
| 任意余数树与三色实数混合 | [第六册，10 页](output/pdf/Trit-mixtures-zh.pdf) |

合计 91 页中文。前四册的输入方式见[分项说明](BUNDLES-ZH.md)。整套材料保留六册的 XeLaTeX 源文件。第五册的一般证明没有假设任意三色权重都对应某个具体的覆盖系统。第一册的所有代表例子已有能走完的排程，其价格不需要再乘本册的最坏系数。
