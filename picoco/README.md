# 有限 Cayley–Bacharach 概形的曲线次数界

**A sharp curve bound for finite Cayley–Bacharach schemes** · a1gaoshanlaiyige · 27 December 2026 (UTC)

[Hexagon · 2612.09621v1](https://hexagonmath.org/abs/2612.09621v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09621v1) · [英文阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/picoco/) · [五页 PDF](https://a1gaoshanlaiyige.github.io/math-research-notes/picoco/picoco.pdf) · [TeX](picoco.tex) · [BibTeX](picoco.bib) · [下载复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/picoco/picoco-checks.zip)

## 从 12、13、14 看边界

取四次式。假设有限点集删去任一点后，所有经过其余点的四次式都自动经过删去的点。再假设没有次数至多 2 的曲线包含整个点集。文稿给出如下结论。

- 至少有 **12** 个点。恰有 12 个时，它们在一个平面上，由三次和四次两个方程完全交出。Hilbert 函数的一阶差分依次是 $1,2,3,3,2,1$。
- **13** 个点仍须共面。特征零时可取 $(1:t:t^3)$，其中 $t=1,\dots,13$。四次式代入后最高 12 次，恰缺 11 次项。若经过其中 12 个点却不恒为零，这 12 个根的和必须为零，与全部为正整数矛盾。
- **14** 个点可以不共面。在扭三次曲线上任取 14 个互异点，四次式限制到其参数直线上只有 12 次，经过其中 13 个点就会包含整条曲线。

## 一般结论

设 $Z\subset\mathbf P^n$ 为代数闭域上的非空有限概形，$n\ge2$，长度为 $d$。每个余长一子概形都满足上述消失条件，所用次数为 $\ell\ge1$。令 $1\le a\le b$ 且 $a+b=\ell+3$。若 $Z$ 不包含于任何次数小于 $a$ 的纯一维概形中，则

$$
u_i=H_i-H_{i-1}\ge\min(i+1,a,\ell+2-i)\quad (0\le i\le\ell+1),\qquad d\ge ab.
$$

等号恰对应平面完全交 $(a,b)$。若 $a\ge3$ 且 $d\le ab+a-2$，则 $Z$ 张成一个平面。证明允许重数，曲线可以非约化。对互异点，推论 2 给出 [Picoco 问题 1.1](https://arxiv.org/pdf/2201.01665#page=2) 所问次数界。此处不主张优先权。

第 2 页用 Gotzmann 持久性找低次曲线，并用分离子排除孤立点和嵌入点。第 3 页的等号论证利用两个平面方程的最大公因子取残余概形。若公因子非平凡，残余概形上的满评价会给原概形构造出一个分离子。第 4 页证明逆命题和共面区间。

中文原稿见[互异点](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/425a24258f36c629645efccb7b634942deeb0a21/lefschetz-transfers/picoco-short.md)与[有限概形](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/425a24258f36c629645efccb7b634942deeb0a21/lefschetz-transfers/picoco-schemes.md)。[Zenodo 增补](https://doi.org/10.5281/zenodo.25696114)保存这两篇原稿。英文修订稿另用残余论证，未收入原稿包，引用英文稿请用本页的独立条目。

## Reproduction

From this directory use Python 3.10 or later. Lean 4.26.0 needs only its standard library. The last command runs the examples, Lean and two negative tests. Give an absolute path after `--lean` if the executable is outside PATH.

```sh
python3 Check.py
lean Rectangle.lean
python3 Check.py --lean
```

[Rectangle.lean](Rectangle.lean) treats sequences of natural numbers. Write `total u n` for the first $n$ entries, starting with index zero. In the paper $H_i$ equals `total u (i+1)` and $N=a+b-1=\ell+2$.

| Declaration | What is proved | Inputs from the paper |
| --- | --- | --- |
| `find_plateau`, `envelope` | A violation forces two equal adjacent entries of small height. Without that plateau, the diagonal bound holds. | Positivity through degree $\ell+1$ and the small-value consequence of Macaulay growth. |
| `prefix_formula`, `rectangle_area` | Exact prefix sums and total $ab$. | $0<a\le b$. |
| `curve_bound` | The length bound and equality of the differences through $\ell+1$ at length $ab$. | Growth, positivity, no small plateau, and the length budget. |
| `plane_step` | Existence of the growth pattern in Lemma 3(2) in the planarity range. | As above, $a\ge3$ and a conditional pairing inequality when $H_\ell=d-1$. |
| `residual_degree` | The difference of the two degrees in the residual argument is $c-1$. | $0<c<a\le b$ and the degree sum. |

The geometric steps, including persistence, purity, the passage from a plateau to a curve, the pairing and the classification of the equality case, are proved in the paper and are outside the Lean file. Ten axiom reports contain only standard axioms. Increasing the proposed length lower bound by one or extending the planarity interval by one breaks the corresponding proof.

[Check.py](Check.py) computes ranks by integral row operations over the rationals. It tests all 332 single deletions on 23 grids, socle monomials at one-point intersections, the planar family of length $3b+1$, and positive and negative examples on the twisted cubic for $3\le b\le9$. These are examples only. The downloaded ZIP also contains SHA256SUMS. Use `shasum -a 256 -c SHA256SUMS` inside the extracted folder. To typeset the paper run `pdflatex -no-shell-escape picoco.tex` twice.

## Provenance and terms

The author participated in the underlying research and verification. The original notes were AI-assisted. OpenAI Codex (GPT-6) prepared the English revision, the residual argument, the plane example of length $3b+1$, the numerical Lean file, the example checker and this guide. This preprint has not undergone external peer review. Original manuscript text is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party material retain their existing terms. No additional code license is granted.
