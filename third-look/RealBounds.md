# BCK 非冗余度的两个首项常数 · Two leading constants in Lean

[英文预印本](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/bck.pdf) · [原稿 003](https://a1gaoshanlaiyige.github.io/math-research-notes/003/) · [Lean 源码](RealBounds.lean) · [复算脚本](check_real_bounds.py)

**a1gaoshanlaiyige · 2026 年 12 月 16 日 · 第三辑发布后的补证**

对任意 $\varepsilon>0$，同一个充分大的变量数 $n$ 上有两份可满足的实例。第一份有 $3t$ 条三色 BCK 约束，第二份有 $t$ 条九位 BoolBCK 约束。每条约束都有一个只违反它的赋值。令 $D(n)=n\log n/\log\log n$，则

$$
\begin{aligned}
\operatorname{NRD}(\mathsf{BCK},n)&\ge 3t\ge (1/3-\varepsilon)D(n),\\
\operatorname{NRD}(\mathsf{BoolBCK},n)&\ge t\ge (1/9-\varepsilon)D(n).
\end{aligned}
$$

[同时存在性](RealBounds.lean#L90)和[两个极值函数的下界](RealBounds.lean#L194)分别有独立的主声明。前者还保留了三色见证的例外项为 $012$、九位见证的例外项为单位矩阵的条件。[最大值确实存在](RealBounds.lean#L144)，因为私有见证排除了重复约束，所有可能的有序约束只有有限种。两种谓词分别见[五个三元组](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/fba399f2293135bff9d5c30a7f2acdfb17201c41/C6.lean#L20)和[行列各有一个 1 且排除单位阵的定义](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/fba399f2293135bff9d5c30a7f2acdfb17201c41/Affine.lean#L56)。

## From the integer budget to natural logarithms

The [companion proof](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/fba399f2293135bff9d5c30a7f2acdfb17201c41/LogBound.lean#L271) chooses a prime between $L$ and $4L$, where $L=\lfloor\log_2 n\rfloor$. For $L\ge 2^{12}$, it constructs both instances and proves $nL\le 9(u+5)t$ with $u=\lfloor\log_2 L\rfloor$. Set $a=\log 2$ and $K=5a-\log a$. The inequalities $\log n-a\le La$ and $ua\le\log L\le\log\log n-\log a$ give the [finite estimate](RealBounds.lean#L41)

$$
n(\log n-a)\le 9t(\log\log n+K).
$$

For a fixed $\varepsilon>0$, eventually $a\le(\varepsilon/2)\log n$ and $K\le(\varepsilon/2)\log\log n$. Multiplying out gives $(1-\varepsilon)n\log n\le 9t\log\log n$, since $(1-\varepsilon)(1+\varepsilon/2)\le 1-\varepsilon/2$. This suffices for both constants.

The preprint uses fields of order a power of two. This supplement proves the same quantitative bounds using the prime construction and packing estimates from the companion repository. The released PDF is unchanged. Its particular choice of field and dimension, its extra separation of variable positions, any upper bounds and the optimality of the constants lie outside the new declarations.

## Two consequences of private witnesses

- [Strict chains](RealBounds.lean#L153). For every permutation of the list, each new clause strictly shrinks the set of solutions of the prefix. Its private witness belongs to the earlier solution set and is lost at this step.
- [Full support](RealBounds.lean#L168). Give the complemented clauses unit weights and assign weight zero to any removed clause. On witness $i$, the original satisfied weight is 1 and the new weight is $w_i$. Even the lower inequality for relative error $\delta<1$ forces $w_i\ge 1-\delta>0$.

Both lemmas apply to any finite list with private witnesses. The two instances above have such witnesses by [to_NR and to_NRBits](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/fba399f2293135bff9d5c30a7f2acdfb17201c41/Unbounded.lean#L30).

## Reproduce

Start in the root of this repository with Git, Python 3.10 or newer, and Lean 4.26.0 including Lake. The [Mathlib version](../second-look/lakefile.toml) and [dependency revisions](../second-look/lake-manifest.json) are shared with the second supplement. The first cache download needs a network connection. The commands use a new temporary directory for the companion sources.

```sh
python3 tools/check_archive.py
work=$(mktemp -d)
git clone https://github.com/a1gaoshanlaiyige/bck-nonredundancy.git "$work/bck"
git -C "$work/bck" checkout --detach fba399f2293135bff9d5c30a7f2acdfb17201c41
cd second-look
MATHLIB_NO_CACHE_ON_UPDATE=1 lake exe cache get Mathlib.Analysis.SpecialFunctions.Log.Basic Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
lake env python3 ../third-look/check_real_bounds.py "$work/bck" --negative
```

With those Mathlib modules already available in a configured project, only the last command is needed with the paths adjusted. The checker verifies the SHA-256 hashes of all twelve sources. It builds the eleven companion modules in a fresh directory with the standard library, then adds the Mathlib search path for `RealBounds.lean`. Lean runs with `--trust=0 -DwarningAsError=true`. The 58 earlier axiom reports and seven new reports are checked by name. Their union of axioms is `propext`, `Classical.choice` and `Quot.sound`. Some declarations depend on others.

```text
PASS. Rebuilt 12 Lean files and checked 65 reports.
Rejected as expected. reversed logarithmic inequality
Rejected as expected. changed Boolean constant
Rejected as expected. included relative error one
```

The middle test substitutes $1/8$ for $1/9$ in the conclusion while leaving the proof unchanged. The failure checks that this change is detected. The best possible constant remains open here.

OpenAI Codex developed this supplementary formalization, tests and explanation from the existing research. No external peer review is claimed. The original expository text is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code retains its existing terms.
