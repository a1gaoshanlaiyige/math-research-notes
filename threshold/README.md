# Ingleton 反例的最小幂零类

*The exact nilpotency-class threshold for the Ingleton inequality* · a1gaoshanlaiyige · 27 December 2026 (UTC)

[Hexagon · 2612.09558v1](https://hexagonmath.org/abs/2612.09558v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09558v1) · [阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/threshold/) · [7 页英文 PDF](https://a1gaoshanlaiyige.github.io/math-research-notes/threshold/threshold.pdf) · [TeX](threshold.tex) · [BibTeX](threshold.bib) · [独立复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/threshold/threshold-checks.zip) · [原稿 002](https://a1gaoshanlaiyige.github.io/math-research-notes/002/)

**有限幂零群中，违反 Ingleton 不等式的最低幂零类恰为 4。** 对任何幂零类至多 3 的有限群及其任意四个子群，不等式都成立。没有额外的素数、指数或中心条件。反向用一个 $2^{21}$ 阶的四类群。下面两行是文中式 (1) 的五个因子和乘积。

| | 第一项 | 第二项 | 第三项 | 第四项 | 第五项 | 乘积 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 左边 | 8 | 8 | 64 | 64 | 8 | $2^{21}$ |
| 右边 | 1024 | 1024 | 1 | 1 | 1 | $2^{20}$ |

比值恰为 2。这个例子确定了最低幂零类，最小群阶另当别论。找一个反例即可读第 6 页。要看为什么所有更低类都不行，可从第 4 页的引理 3 开始。先选出一批点，使两个误差诱导的同态都等于同一个固定的同态，只要求这个同态在选出的点上取零。每轮选一个中心特征标，连续两次取子群的指数都不超过同一个 $r$。这两次的代价与两个误差群的阶相抵，不必除以 2 或 3。

## What is formalized

Compare [the ten factors in `Holds`](Threshold/Basic.lean) with (1). Mathlib numbers the lower central series from zero, so `lowerCentralSeries G 3 = ⊥` is the usual $\gamma_4(G)=1$. The following results are in namespace `Threshold`.

| Paper | Declaration | Scope |
| --- | --- | --- |
| Theorem | [`threshold`](Threshold.lean#L45) | For every natural number $n$, a finite nilpotent counterexample of class at most $n$ exists if and only if $4\le n$. |
| §§2–6 | [`class_bound`](Threshold.lean#L11), [`class_three_ingleton`](Threshold/Universal.lean#L37) | Universal lower bound, stated with Mathlib's class and separately with the lower central series. |
| §2 | [`by_reduction`](Threshold/Reduction.lean#L290) | Reduction to trivial center intersections and six generating pairs. |
| §§3–4 | [`collect`](Threshold/Collection.lean#L341) | Both polarizations, the cyclic identity and symmetry of the difference. |
| §5 | [`descent`](Threshold/Descent.lean#L177) | Common fiber for two maps into groups of homomorphisms. The step uses a finite cyclic character group. |
| §6 | [`fixed_fiber`](Threshold/Lift.lean#L9), [`Diagram.fiber_upper`](Threshold/LastFiber.lean#L63) | Lift to fixed group elements and count the remaining factorizations. |
| §7 | [`exact_witness`](Threshold.lean#L28), [`Binary.ratio_two`](Threshold/ExampleCounts.lean#L209) | One group. Exact order, class, four subgroup orders, both products and strict violation. |

The lower bound and example have separate import chains after [Basic](Threshold/Basic.lean). The example proves the class with translation differences. The paper uses the augmentation ideal. Neither chain assumes the other bound.

## Reproduce the two checks

Run the commands in this directory, or in the extracted `threshold-checks` directory. The ZIP includes the paper, all 18 Lean inputs and a SHA-256 list. It contains no compiled modules or third-party libraries.

**Finite examples.** Python 3.10 or later, standard library only.

```sh
python3 CompressedChecks.py
```

For $p=2$ the subgroup sets and proper lower central terms are enumerated. For $p=3$ the program works in affine slices over the field of three elements. Each row lists the exponents of $p$ in the orders of the successive lower central terms, starting at the group and ending at the identity.

| $p$ | Exponents | Class | Ratio |
| --- | --- | ---: | ---: |
| 2 | 21, 12, 6, 3, 0 | 4 | 2 |
| 3 | 59, 50, 38, 24, 12, 6, 3, 0 | 7 | 3 |

The ternary example comes from [manuscript 001, §5](https://a1gaoshanlaiyige.github.io/math-research-notes/001/). Its counts are computational here. The formal threshold proof uses only the binary witness.

**Lean proofs.** Use Git, Python 3.10+, [Lean and Lake](https://lean-lang.org/install/) with Lean 4.26.0. The toolchain and dependency revisions are pinned. Initial setup needs network access and space for Mathlib. The targeted cache command avoids requesting the entire library. A source build with `lake build` is also possible.

```sh
lake exe cache get Mathlib.GroupTheory.Nilpotent Mathlib.GroupTheory.Index Mathlib.GroupTheory.FiniteAbelian.Duality Mathlib.GroupTheory.QuotientGroup.Finite Mathlib.Tactic.Group Mathlib.Tactic.Abel Mathlib.Tactic.Linarith Mathlib.Tactic.Positivity Mathlib.Tactic.Ring
python3 CheckProof.py
```

The checker verifies the nine dependency revisions and their tracked working files. It trusts the Lean installation and the external library builds. It copies only the project sources into a temporary directory and excludes existing project objects from the search path. It rebuilds with warnings treated as errors, compares [21 named axiom reports](Audit.lean) with the allowlist `propext`, `Classical.choice`, `Quot.sound`, then requires two incorrect statements to fail in their own proofs. The altered copies replace 4 by 3 in the threshold and 2 by 3 in the product ratio. The last line should read as follows.

```text
Passed: 18 Lean inputs, 21 axiom reports, 2 negative tests.
```

To inspect the main declarations interactively, run `lake build` and open [Threshold.lean](Threshold.lean). To typeset the paper, run `pdflatex -no-shell-escape threshold.tex` twice with Latin Modern, AMS, geometry, booktabs and hyperref available.

## 来源与许可

[原稿归档](https://doi.org/10.5281/zenodo.25258015)包含 2026 年 12 月 15 日的 002 和 001 第 5 节。本修订及其形式证明另行发布。原稿作者参与研究与核验。OpenAI Codex 整理英文修订、编写形式证明及有限计算、比对参考文献。全篇及代码尚无完整的人工复核记录。形式化仅对应源码中的精确陈述。

The manuscript is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms. No external peer review or claim of priority.
