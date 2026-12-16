# 一个赋值原子与进制谱的自然密度

*Natural densities of radix spectra with one valuation*

**a1gaoshanlaiyige · December 2026** · [中英摘要与引用](https://a1gaoshanlaiyige.github.io/math-research-notes/third-look/density/) · [六页英文稿](https://a1gaoshanlaiyige.github.io/math-research-notes/third-look/density/density.pdf) · [TeX](density.tex) · [交互例子](https://a1gaoshanlaiyige.github.io/math-research-notes/third-look/density/rows.html) · [离线源码](rows.html)

给定一个进制 $B$，某个公式是否成立，可以用有限搜索决定。如果从 2 开始依次检查所有进制，成立的比例是否收敛？如果收敛，极限能算出来吗？

这里构造了一个固定公式。对每个输入 $e$，上述比例都收敛。这个极限可以是不可计算实数，甚至判断极限是否为 1 就已经是 $\Pi^0_2$ 完全问题。

## 从一个例子看极限

把进制 $B=2,3,\ldots$ 排成长为 $1,2,3,\ldots$ 的各行。第 $j$ 行的第 $r$ 格对应

$$
 B=\frac{j(j-1)}2+r+1,\qquad n(B)=\left\lfloor\frac jr\right\rfloor-1,\qquad 1\le r\le j.
$$

在长为 $j$ 的一行中，标签至少为 $n$ 的格子恰有 $\lfloor j/(n+1)\rfloor$ 个。相邻两项相减，就能算出标签恰为 $n$ 的格数。末行只数前半段也能控制误差。极限中每个标签占 $p_n=1/((n+1)(n+2))$，所有 $n\ge m$ 的标签合计占 $1/(m+1)$。

| 通过条件 | 前一百万个进制中通过的个数 | 极限比例 |
| --- | ---: | ---: |
| $n=3$ | 50,056 | $1/20$ |
| $n$ 是偶数 | 693,143 | $\log 2$ |
| $n$ 是平方数，含 0 | 716,027 | $\sum_{j\ge0}p_{j^2}$ |
| $n^4<B$ | 961,234 | $1$ |

最后一行的例子里，给定任意长度和任意起点，往后总能找到那么多连续的未通过进制。对于足够长的行，开头 $\lfloor\sqrt j/3\rfloor$ 格的标签都大到使四次幂超过行内的全部进制。与此同时，每个固定标签最终都能通过，漏掉的总比例趋于零。Lean 同时证明了[极限](Examples.lean#L94)和[任意长的空档](Examples.lean#L100)。

## 一个固定公式的极限能编码什么

[原稿](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/e1e0c188dba4bc6b9768f0da22be53b555c63d8d/logic/one-valuation-and-a-product-table.md)用一次赋值关系检查整张有界乘法表。这里把选取标签和检查方程所需的乘积放进同一张表。在含零的自然数上只用常量 0、1，等式、加法、乘当前进制的关系 $D_B(x,y)$ 和一个正的 $V_B(z,p)$。在 $z>0$ 时，$p$ 为整除 $z$ 的最大 $B$ 幂。只用存在量词和合取。

取标准程序编号，令 $W_e$ 为第 $e$ 个程序的停机输入集。由 [DPRM 定理](https://doi.org/10.1070/IM1971v005n01ABEH001004)，一组固定的丢番图方程可以表示 $n\in W_e$。把每个中间计算量都列入变量。在进制 $B$ 处，检查选中标签 $n(B)$ 是否有一组全部变量都小于 $B$ 的解。每个固定标签如有解，总有一天能容下同一个解。因此所构造公式的进制谱有自然密度

$$
 d_e=\sum_{n\in W_e}p_n.
$$

已知 $e$ 时，$W_e$ 可以算出 $d_e$ 的任意精度近似。反方向同时枚举停机输入和搜索「已枚举的其他项加上 $p_n$ 会超出总和」的有限证据。严格不等式让后一个搜索可以用实数的近似值完成。于是 $d_e$ 和 $W_e$ 的图灵度相同。这里不需要假设子级数表示唯一。$d_e=1$ 当且仅当该程序在每个输入上都停机。

## Proof and scope

For each fixed finite system of natural-number equations, Lean constructs one unary primitive positive formula with exactly one valuation atom. Its density is the weighted sum of its unbounded solution domain. The proof controls every initial segment, including a partial last row. The paper applies the result to a single universal system using DPRM. The resulting spectra are individually decidable in linear space in the bit length of the radix for fixed input, yet their densities realize all computably enumerable Turing degrees.

| Source | Statement or check |
| --- | --- |
| [ArithmeticCertificate](../ArithmeticCertificate.lean#L773) · [Unary](Unary.lean#L110) | The product table with one valuation, followed by existential closure leaving one input. |
| [RowTemplate](RowTemplate.lean#L257) | Compile a system and recover the selected label and all bounded equations. |
| [Frequencies](Frequencies.lean#L148) | Prefix discrepancy, [point frequencies](Frequencies.lean#L192) and [weights](Frequencies.lean#L201). |
| [RadixDensity](RadixDensity.lean#L213) | Density and its two endpoints. See also the [finite criterion for a missing label](RadixDensity.lean#L75) and [transfer from eventual agreement for each label](RadixDensity.lean#L170). |
| [Discrepancy](Discrepancy.lean#L66) | Explicit finite error estimate, before division by the number of places. |
| [Examples](Examples.lean#L83) | Four systems. The fourth-power system has density one and arbitrarily late gaps of every length. |

The use of the representation theorem, the computability and space arguments, and evaluation of the alternating harmonic series are paper arguments. The formal statement ranges over finite systems of equations. It does not certify the full computability theorem. See also the context in [Kaszycki, Mansutti and Starchak](https://arxiv.org/abs/2611.41371) and [Jockusch and Schupp, Theorem 2.21](https://arxiv.org/pdf/1010.5212#page=11).

## Reproduce

Start at the repository root with Python 3.10+, Git, Lean 4.26.0 and Lake. The Mathlib revision is fixed by [the second collection](../../second-look/lake-manifest.json). The first run needs network access for the pinned dependencies and cache.

```sh
python3 -O third-look/radix/check_rows.py
cd second-look
MATHLIB_NO_CACHE_ON_UPDATE=1 lake exe cache get Mathlib.Analysis.SpecificLimits.Basic Mathlib.Topology.Algebra.InfiniteSum.Order Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
lake env python3 -O ../third-look/radix/check_lean.py --negative
```

[check_rows.py](check_rows.py) compares direct enumeration with counts from quotient blocks, verifies the selector equations on bases 2 through 129, and checks the 20 counts in the TeX table. Extra positive lengths may be given on the command line. These finite counts cannot establish the limits.

[check_lean.py](check_lean.py) verifies seven source hashes, builds all seven modules in a new temporary directory with `--trust=0 -DwarningAsError=true` and checks 37 axiom reports. Only `propext`, `Classical.choice` and `Quot.sound` are allowed. The four compiled bodies have 1,069, 1,689, 1,690 and 2,528 atoms respectively, each with one valuation. The optional controls must reject five altered copies with the expected diagnostics. They test the proofs' sensitivity to these changes.

The [interactive table](rows.html) works locally without a server. It computes the four examples directly. To build the manuscript, run `pdflatex -no-shell-escape -halt-on-error density.tex` twice in this directory.

## Provenance

The author participated in the research and verification of the original notes. OpenAI Codex derived this extension, wrote the text and built the formal proofs and examples. This follow-up was added after the fixed third release. It has not received external peer review. No claim of priority is made.

© 2026 a1gaoshanlaiyige. Original manuscript text is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms.
