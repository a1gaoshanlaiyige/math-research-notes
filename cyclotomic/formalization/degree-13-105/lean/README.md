# 从 105 个张量列到 105 阶圆分整数格

**结论。** 令 $\zeta$ 是本原 105 次单位根，$A=\mathcal O_{\mathbb Q(\zeta)}$。用 $\iota(x)=1\otimes x$ 把 $A$ 嵌入实向量空间 $\mathbb R\otimes_{\mathbb Z}A$，令

$$
P=\operatorname{conv}_{\mathbb R}\{\iota(x):x\in A,\ x^{105}=1\}.
$$

存在明确的 $h\in A$，使 $\iota(h)\in13P$，但对**每一对**正整数 $a+b=13$，不存在 $x,y\in A$ 满足
$\iota(x)\in aP,\ \iota(y)\in bP,\ x+y=h$。
特别地，$h$ 不是 $P$ 中 13 个格点之和，允许重复，也允许不是顶点的格点。

这是 **48 维实空间里的格点问题**，不是把复数画在一张平面上。顶点集合使用全部 105 次单位根，不只使用本原根，也没有另外加入它们的负数。13 是该见证的次数；没有证明 13 最小，亦没有处理 210 阶或任意三素数情形。

## 见证可以直接写下来

取下面 26 个互异的指数，**每项的系数相同**：

```text
21 42 15 30 24 39 33 48 98 29 44 80 95
26 47 41 62 49 43 58 31 52 46 67 40 55
```

规定 $2h=\sum_e\zeta^e$。乍看除以 2 可能走出整数格；证明先给出整坐标 $h$，再验证这个等式。因此 $\iota(h)/13$ 正好是这 26 个点的平均值。不可分解的理由则是：暴露面把可能的分解限制到标记点上，稀疏整数逆给出相应坐标的约束，公共奇偶性排除了任何正次数拆分。

先看 [Audit.lean](Audit.lean) 的 `Cyclo105Audit.concrete`。该命题直接用整数环、实张量积、$x^{105}=1$ 和实凸包陈述，不需要假设“张量模型就是圆分格”。[Cyclo105.lean](Cyclo105.lean) 中 `Cyclo105.formula` 及 `powers_injective` 给出上面的指数和互异性，`primitive_witness` 适用于任一满足圆分扩张条件的域及任一本原根。

## 为什么是整个整数格

1. **坐标。** 对每个 $q=3,7,5$，前 $q-1$ 个列向量是标准基，末列是标准基负和。以 $\zeta^{35},\zeta^{15},\zeta^{21}$ 分别求值，末列等式来自非平凡单位根的几何级数。张量列 $(a,b,c)$ 恰好对应 $\zeta^{35a+15b+21c}$。指数取模 105 的逆映射是 $(2i\bmod3,i\bmod7,i\bmod5)$；`order` 双向验证，不遗漏也不重复。
2. **满射与单射。** 线性求值映射的源是 $\mathbb Z^{2\cdot6\cdot4}$。它的像包含 $1,\zeta,\ldots,\zeta^{47}$。Mathlib 的 [integralPowerBasis、生成元及维数定理](https://github.com/leanprover-community/mathlib4/blob/v4.26.0/Mathlib/NumberTheory/NumberField/Cyclotomic/Basic.lean#L843-L858) 保证这正是整个 $A$ 的整数幂基，维数为 $\varphi(105)=48$。由同秩自由模的满射性得单射，得到 `Cyclo105.lattice`，不是仅有有理线性同构。`column_roots` 还验证了所有 $x^{105}=1$ 恰好来自这些列。
3. **实凸包。** `integer_embedding` 证明格点嵌入单射。任意整值可加函数在实张量积上延拓为实线性函数，故列上的上界在整个实凸包上保持。`integer_cut` 与 `transport` 因此把每个真实的格点分解送回原证书排除的情形。这里只需要这一方向，不假设所有实凸组合都已给出了有理系数。

原 [Tensor105.lean](Tensor105.lean) 按字节保留，SHA-256：
`20c71b86dbbc5e4d4026a52b62db4e37aee6b7c03d0ee8de25ed04e87c695ff1`。
新增部分只导入它，不改写有限见证。

## 如何复验

需要 Lean **4.26.0**、同版 Mathlib 和 Python 3.9 以上。本包不捆绑工具链、第三方缓存或编译产物。在有 elan、Lake、Git 和网络的环境中，进入本目录：

```sh
lake update
lake exe cache get Mathlib.NumberTheory.NumberField.Cyclotomic.Basic Mathlib.Analysis.Convex.Combination Mathlib.LinearAlgebra.TensorProduct.Tower
lake env python3 verify.py --negative
```

已有同版 Mathlib 项目的话，可在那个项目目录中运行 `lake env python3 /path/to/verify.py --negative`。也可提前在 `PATH` 中设置 Lean 4.26.0，在 `LEAN_PATH` 中设置同版 Mathlib 及其依赖的编译目录，直接运行 `python3 verify.py --negative`。本包内部复跑使用的是后一条路径，使用官方依赖缓存，未从源码重编整套 Mathlib。

`verify.py` 校验包内源文件散列，再在新临时目录中顺序运行：

```sh
lean --trust=0 --threads=1 -o Tensor105.olean Tensor105.lean
lean --trust=0 --threads=1 -o Cyclo105.olean Cyclo105.lean
lean --trust=0 --threads=1 Audit.lean
```

最后应见 `PASS: exact statements and 12 axiom reports.`。`--negative` 额外把临时副本的指数 $21c$ 改成 $15c$，要求 Lean 拒绝这一错误的双射。核心定理只报告 `propext`、`Classical.choice`、`Quot.sound`；本包没有增加新公理，没有 `sorry` 或 `native_decide`。这是一份 Lean 与 Mathlib 框架中的证明及内部复算，不是外部同行评审或首创性认定。

只核数字可运行 `python3 check_data.py` 和 `python3 check_bridge.py`。后者用纯整数长除重算 $\Phi_{105}$，按幂基逐列核对 105 个根、两张互为逆的 $48\times48$ 整矩阵及 26 项二倍公式。Python 不是 Lean 的证明依赖。
