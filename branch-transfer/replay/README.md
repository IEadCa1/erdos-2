# Standalone replay of the proposed 12375 upper bound

**Taiheng Zhou · 30 December 2026**

This is a computer-assisted research draft for [constant 90a](https://teorth.github.io/optimizationproblems/constants/90a.html). The [full repository](https://github.com/IEadCa1/erdos-2/tree/c90-v3) also contains the two earlier investigations and the auxiliary results at 10001.

## Running the archive

After extracting `C90-12375-replay.zip`, open its top directory. Keep `branch-transfer` and `dyadic` next to one another. Use CPython 3.10 or later on a 64-bit machine with a GNU-compatible C++17 compiler supporting signed 128-bit integers. Use `CXX` to select the compiler. No network access, floating-point optimizer or third-party Python module is required to verify the bound.

~~~sh
python3 -B verify.py --quick
python3 -B verify.py
python3 -B verify.py --alternate
~~~

The first command verifies the archive manifest and local examples. The second and third each reconstruct the comparison at minimum modulus 12376, including all six matrix checks. The alternate command uses the complementary recurrence. Each command reads inputs from the archive, and the two full checks also compare the new output to a saved transcript. A different result or a failed test exits with an error. Allow several GB of RAM and temporary disk, and allow for hours on slower machines. The default in this wrapper is serial. The option `--dense` selects the slower dense elimination instead of block elimination.

| Recalculation | Gap upper | Deduction lower | Endpoint upper |
|---|---:|---:|---:|
| Direct | 0.0114788267204205 | 0.0114810383443859 | 0.9999977883760346 |
| Complementary | 0.0114854708587194 | 0.0114908463631899 | 0.9999946244955295 |

A cover would require an endpoint at least one. The exact comparison is made before printing the outward-rounded decimals. The [paper](https://github.com/IEadCa1/erdos-2/blob/c90-v3/branch-transfer/output/pdf/Residue-contrasts.pdf) is also included at `branch-transfer/output/pdf/Residue-contrasts.pdf`. Start with T78–T82 for the closing steps. The two recurrences share mathematical inputs and candidate prices. The reduction from coverings to inequalities still needs independent review. OpenAI Codex assisted with the mathematics, software, computations, writing and submission.

## Building this archive from a full checkout

From the repository root, the following command writes a new archive outside the checkout. The wrapper above runs from the resulting extracted directory. In the full checkout the corresponding main command is `python3 -B branch-transfer/verify_all.py main`.

~~~sh
python3 -B branch-transfer/replay/pack.py ../C90-12375-replay.zip
~~~

The archive retains the earlier dyadic proof programs, their parameters and license notice and the code shared with several related tests. It includes only the large price files needed by the current main calculation. Historical and structural tests use the full repository.

## 中文说明

解压后，在含有 `verify.py` 的目录运行上面的命令。`--quick` 只验证校验清单和小例子。两次主计算分别检查三色矩阵、奇偶预估、三个二进制层和第二个奇偶区间。二者共享数学归约。候选上界为 12375，仍需独立审阅。完整版的[中文核验路线](https://github.com/IEadCa1/erdos-2/blob/c90-v3/branch-transfer/CHECKPOINT_12375.md)和[一万门槛的附加条件](https://github.com/IEadCa1/erdos-2/blob/c90-v3/branch-transfer/CONFIGURATIONS-ZH.md)分别说明一般上界及有条件的结论。
