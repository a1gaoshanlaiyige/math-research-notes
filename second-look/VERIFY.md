# 第二辑复算说明

[八个问题](README.md) · [半整数顶点的证明](vertex-105.md) · [原归档复算记录](../REPRODUCE.md)

本辑文件位于 [second-look-2026-12-15](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/tag/second-look-2026-12-15) 标签下。取该版本的完整源码，可以保留已有的整数格证明和根目录散列清单。只看表格可直接[下载独立阅读页](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/second-look-2026-12-15/polar-105.html)，用浏览器打开。计算与交互不联网，文献链接需联网。

## 五项标准库复算

从仓库根目录运行。Python 3.10 或更新版本即可。第一条命令核对归档与目录，其余命令分别执行五项计算。

```sh
python3 tools/check_archive.py
python3 second-look/check_vertex.py
python3 second-look/check_joint_oracles.py
python3 second-look/conductor.py
python3 second-look/check_divisors.py
python3 second-look/check_chains.py
```

| 程序 | 预期检查 | 不能从该程序单独推出 |
| --- | --- | --- |
| [check_vertex.py](check_vertex.py) | 105 个幂基坐标，71 条线，52 格取等，48 阶子式绝对值 2，排列数 3,628,800 | 全部轨道的分类、增长多项式的系数 |
| [check_joint_oracles.py](check_joint_oracles.py) | 164,836 个五元素有序对，406 个只问共同独立的对偶特例，13 条边的路径，128 对十二元素二元拟阵 | 对所有输入的正确性或查询复杂度 |
| [conductor.py](conductor.py) | 三个例子的导子分别为 60、84、140，指数分别为 4、6、12，固定域内最短长度为 3、4、5 | 允许任意阶单位根的域归约、所有长度的上界 |
| [check_divisors.py](check_divisors.py) | 截止 20,000 的两列长度 807、679，交集 531。对 1,000 以内且至多有 15 个约数的数另作子集穷举 | 倒数和发散或渐近量级 |
| [check_chains.py](check_chains.py) | 21 个起点在 $1\le x\le1000$ 的精确最大值，另核小输入的完整路径 | 无穷区间上的上确界或例外集大小 |

交互表用三个单纯形的张量基，在每次重排时以大整数做消元。Python 用圆分多项式的幂基。两者都可以检查所选的 48 个取等约束。Lean 对这一步采用了另一个证明，逐线排除非零扰动。

## Lean 4.26.0

需要 Python 3.10+、Git、Lean 4.26.0 和配套的 Lake。依赖锁定在 [Mathlib v4.26.0 的提交](https://github.com/leanprover-community/mathlib4/tree/2df2f0150c275ad53cb3c90f7c98ec15a56a1a67)及 [Lake 清单](lake-manifest.json)列出的版本。首次获取依赖和缓存需要网络与足够的磁盘空间。以下命令从仓库根目录启动。

```sh
python3 second-look/verify_lean.py --setup --negative
```

`--setup` 在本目录用 Lake 准备所需 Mathlib 模块的依赖缓存。若已有同版 Mathlib 项目且缓存已就绪，可在那个项目中执行 `lake env python3 /path/to/math-research-notes/second-look/verify_lean.py --negative`，将路径换成实际路径。

[检查器](verify_lean.py)核对源码散列与 Lean 版本，在新的临时目录中用 `lean --trust=0 -DwarningAsError=true` 按依赖顺序编译 8 份项目源码，其中 [Tensor105](../cyclotomic/formalization/degree-13-105/lean/Tensor105.lean) 和 [Cyclo105](../cyclotomic/formalization/degree-13-105/lean/Cyclo105.lean) 是原有文件。标准库和 Mathlib 使用已构建的依赖。检查器核对 25 条具名公理报告，只允许 `propext`、`Classical.choice`、`Quot.sound`。声明之间有依赖，25 是报告数。

| 新源文件 | 报告数 | 关键声明 |
| --- | ---: | --- |
| [Boundary.lean](Boundary.lean#L181) | 4 | 外阶 $3s$ 时 $s$ 必须为偶数，具体五阶表的构造与不可嵌入性 |
| [ParityFace.lean](ParityFace.lean#L176) | 5 | 三轴长度 $2a+1,2b+1,2c+1$ 在 $a\ge1,b\ge2,c\ge3$ 时的有理见证及奇分母障碍 |
| [RealFace.lean](RealFace.lean#L104) | 3 | 零格定义的面紧且非空，含有具备相同奇偶障碍的极点 |
| [Polar105.lean](Polar105.lean#L220) | 6 | 完整整数格上的极多面体、数组像、消分母等价与非整数顶点 |
| [HalfVertex.lean](HalfVertex.lean#L251) | 4 | 一张表唯一确定一个顶点，精确分母为 2 |
| [Orbit105.lean](Orbit105.lean#L154) | 3 | 3,628,800 个顶点的两两不同性及逐点分母 |

`--negative` 会在临时副本中依次将 125 行改成 126 行、把分子表第一项由 0 改成 1、把排列数由 3,628,800 改成 3,628,801。三份错误输入都应在编译相应源文件时被拒绝。正确输出最后一行为

```text
PASS: 8 fresh builds, 25 axiom reports, 3 negative controls.
```

本次实测使用 macOS arm64、Python 3.12.16 与 Lean 4.26.0。预编译的 Mathlib 依赖来自该版本的缓存。五项有限计算也在 `python3 -O` 下运行。机器检查的含义以源码中精确陈述的命题和程序的实际输入为准。研究稿其余部分仍需独立审读。
