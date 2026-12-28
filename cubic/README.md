# 双中心化矩阵三次和的精确上界与稳定性

**Sharp cubic bounds and stability for doubly centered matrices** · a1gaoshanlaiyige · 28 December 2026 (UTC+8)

[Hexagon · 2612.09687v1](https://hexagonmath.org/abs/2612.09687v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09687v1) · [阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/cubic/) · [PDF · 8 页](https://a1gaoshanlaiyige.github.io/math-research-notes/cubic/cubic.pdf) · [LaTeX](cubic.tex) · [BibTeX](cubic.bib) · [复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/cubic/cubic-checks.zip) · [原始札记](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/read.html#spherical-energy-cubic-constant-all-pair-counts)

设实矩阵 $A$ 为 $k\times m$，其中 $2\le k\le m$。每一行、每一列的和均为零，且 $\sum A_{ij}^2=1$。记

$$
 T(A)=\sum_{i,j}A_{ij}^3,\qquad
 \lambda_n=\frac{n-2}{\sqrt{n(n-1)}},\qquad
 b_p^{(n)}=\frac{ne_p-\mathbf 1}{\sqrt{n(n-1)}}.
$$

| 尺寸 | 最大值 | 达到最大值的矩阵 |
| --- | --- | --- |
| $k=2$ | $0$ | 全部 |
| $3\times3$ | $1/\sqrt{18}$ | 归一化中心化单位阵的行列置换，共 6 个 |
| $3\times4$ | $1/\sqrt{18}$ | 第 4 节的两参数族，包括秩一与秩二 |
| $k\ge4$ 或 $k=3,m\ge5$ | $\lambda_k\lambda_m$ | $P_{pq}=b_p^{(k)}(b_q^{(m)})^\top$ |

最后一行中，取 $A$ 最大元素所在的位置 $(p,q)$，便得到一个最近的极值矩阵，且

$$
 \lVert A-P_{pq}\rVert_F^2\le 2400\left(1-\frac{T(A)}{\lambda_k\lambda_m}\right).
$$

式中的常数不主张最优。第 6 节把结论用于随机排列和的偏度，以及球面能量原稿里的正则单形方向。排列和的二阶、三阶矩公式来自 [Ellis、Filmus 和 Friedgut 的引理 5](https://arxiv.org/pdf/1209.5557v8#page=12)。这里没有断言球面构型全局最优。

### 形式证明 · Formal statements

All declarations use the `Cubic` namespace. A matrix is a function on two finite index types. Check the definitions of [`fitted`](Cubic/Attain.lean), [`limitSq`](Cubic/Bound.lean), [`regular`](Cubic/Regular.lean) and [`spike`](Cubic/Attain.lean) against the theorem statement.

| Statement | Lean declaration |
| --- | --- |
| All dimensions, squared bound and existence of a maximizer | [`upper`](Cubic/Bound.lean) and [`sharp`](Cubic/Attain.lean) |
| The product cases and both exceptional sizes | [`positive_equality`](Cubic/Rigidity.lean), [`equality_three` and `equality_four`](Cubic/Exceptional.lean) |
| Explicit approximation from the squared margins | [`stability`](Cubic/Stability.lean) |
| Distance to a maximizing product | [`uniform_stability`](Cubic/Uniform.lean) |

The small-size criteria use real coordinates. Their complex parametrization, choosing a nearest product by the largest entry, the optimal order example and the two applications are deductions in the text.

### 复算 · Reproduction

The [finite tests](check.py) use Python 3.10+ with assertions enabled. The first grid chooses all nonzero ternary blocks of sizes $(k-1)\times(m-1)$ for the five shapes in [checks.txt](checks.txt), then fills the last row and column. It misses all positive maximizers in size $3\times3$. Enlarging the alphabet to $-2,-1,0,1,2$ recovers all six. Permutation tests enumerate injections exactly.

For [the proof checker](CheckProof.py) use Git, [Lean and Lake](https://lean-lang.org/install/) 4.26.0 and the supplied dependency lock. Initial setup needs network access. Use the targeted Mathlib cache below or run `lake build`. The checker validates the nine dependency revisions and their tracked files. It trusts Lean and the installed dependency builds. It rebuilds the project in an empty directory with warnings treated as errors, checks all [68 axiom reports](Audit.lean) against `propext`, `Classical.choice` and `Quot.sound`, then changes three assertions in temporary copies. It requires errors in the corresponding proofs when $1/18$ is changed to $1/19$ in the small bound, $1/18$ to $1/17$ at the witness and $2400$ to $0$ in stability. Run in this directory.

```sh
python3 -IBS check.py
lake exe cache get Mathlib.Data.Real.Sqrt Mathlib.Algebra.Order.BigOperators.Ring.Finset Mathlib.Algebra.BigOperators.Fin Mathlib.Tactic.Linarith Mathlib.Tactic.FieldSimp Mathlib.Tactic.NormNum Mathlib.Tactic.Ring Mathlib.Tactic.Positivity Mathlib.Tactic.LinearCombination
python3 -IBS CheckProof.py
```

The paper compiles with pdfLaTeX. Run it twice on `cubic.tex` to resolve references. In the ZIP the file `SHA256SUMS` lists all other members. Verify them with `shasum -a 256 -c SHA256SUMS` before running the examples.

### Scope and attribution

Take a matrix with every row and column summing to zero. At unit Frobenius norm, how large can the sum of the cubes of its entries be? Only size 3 × 3 breaks the product formula. Size 3 × 4 has a continuous family of maximizers of two different ranks.

Lean checks the bound, attainment, equality criteria and a stability estimate uniform in both dimensions. An independent calculation checks 27,700 completed arrays, 900 additional examples and 32,488 injections. The applications to permutation sums and simplex coordinates are proved in the text.

The [research notes](https://doi.org/10.5281/zenodo.25698497) and this English preprint are separate versions. The contributor participated in the original research and verification. OpenAI Codex (GPT-6) reworked the proof, derived the quantitative estimates and the permutation application, wrote the paper and produced Lean and Python checks. Lean covers the sharp bound, attainment, equality criteria and the dimension-free stability inequality. The applications and the order example are outside the formalization. This revision is primarily AI-generated. Cite it separately from the original notes. No external peer review or priority claim.

投稿人参与原稿研究和核验。本修订稿主要由 OpenAI Codex（GPT-6）整理、推导和复算，人工理解与核对仅覆盖部分内容。原稿 DOI 与本篇修订稿请分开引用。未经外部同行评议，不主张优先权。

Original manuscript text © 2026 a1gaoshanlaiyige, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms.
