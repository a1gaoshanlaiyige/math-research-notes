# 泛多项式乘积的系数理想及其普通幂

**Ordinary powers of generic Gaussian ideals** · a1gaoshanlaiyige · 28 December 2026 (UTC+8)

[Hexagon · 2612.09676v1](https://hexagonmath.org/abs/2612.09676v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09676v1) · [阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/coefficients/) · [PDF · 14 页](https://a1gaoshanlaiyige.github.io/math-research-notes/coefficients/coefficients.pdf) · [LaTeX](coefficients.tex) · [BibTeX](coefficients.bib) · [复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/coefficients/coefficients-checks.zip) · [原始札记](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/read.html#cvv-ordinary-power-intersection-proof)

令 $f_i$ 为正次数的泛一元多项式，所有系数相互独立。对非空子集 $S$，记 $C_S$ 为该子乘积的全部系数生成的理想，$d_S$ 为这组多项式的次数之和。对任意整数 $s\ge1$，文稿在交换底环上给出

$$
 C_I^s=\bigcap_{\varnothing\ne S\subseteq I}
 \left(\sum_{\varnothing\ne W\subseteq S} C_W^{s+d_{S\setminus W}}\right).
$$

在域上，这给出不可约去的准素分解。第 $S$ 项仅取本身的变量后，商的 socle 即被所有变量同时消去的子空间，集中于一个多重次数，维数为 $\binom{s+d_S-1}{d_S}$。当 $s=1$ 时商为 Gorenstein 代数。若有独立的泛常数，哪些项仍不可少，见第 8 节。

三个一次因子的最深分量商给出以下例子。

| 普通幂次 | 长度 | socle 维数 |
|---|---:|---:|
| 1 | 96 | 1 |
| 2 | 660 | 4 |
| 3 | 2,610 | 10 |

[三因子一次幂的分解及原论文 Remark 8](https://arxiv.org/pdf/math/0210073#page=8)和 [Kustin 的讨论](https://people.math.sc.edu/kustin/seminar/GSU-USCseminarSpring09Atlanta.html)给出问题背景。第一幂的一般分解已有文献讨论。本文不主张首创。二元标记、对角模及其来源见正文第 1、2 节。

### 复算 · Reproduction

`check.py` 从系数卷积直接生成行。模 4 时先消去单位主元，再把偶数关系移至模 2 计算。`level.py` 另用指数向量生成各分量商，计算所有变量乘法的公共核。两项都只需 Python 标准库，建议 3.10 以上，保留断言。正文末尾和 [第一次输出](checks.txt)、[第二次输出](level.txt) 列出范围。

```sh
python3 -IBS check.py
python3 -IBS level.py
```

The paper compiles with pdfLaTeX. Run it twice on `coefficients.tex` to resolve references. In the ZIP the file `SHA256SUMS` lists all other members. Verify them with `shasum -a 256 -c SHA256SUMS` before running the examples.

### Scope and attribution

Multiply three generic linear polynomials. For the component involving all three factors, the quotient has length 96 and a one-dimensional socle. At the second power these numbers become 660 and 4. The paper describes the intersection over all subsets for arbitrary powers and arbitrary lists. An integral trace detects the classes surviving in each component.

The first calculation checks 4,101 graded pieces over the rings of integers modulo 2, 3 and 4, and 42 monomials outside the specified component. A second calculation takes kernels of 1,992 stacked multiplication maps over three prime fields. These finite tests support the examples. Sections 2 to 8 give the algebraic proof.

The [research notes](https://doi.org/10.5281/zenodo.25698497) and this English preprint are separate versions. The contributor participated in the original research and verification. OpenAI Codex (GPT-6) reconstructed and extended the proof, wrote the English manuscript and ran two Python calculations. They check 4,101 graded pieces, 42 monomial witnesses and 1,992 multiplication maps on 24 algebras. The general proofs are not formalized. This revision is primarily AI-generated. Cite it separately from the original notes. No external peer review or priority claim.

投稿人参与原稿研究和核验。本修订稿主要由 OpenAI Codex（GPT-6）整理、推导和复算，人工理解与核对仅覆盖部分内容。原稿 DOI 与本篇修订稿请分开引用。未经外部同行评议，不主张优先权。

Original manuscript text © 2026 a1gaoshanlaiyige, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms.
