# 单坐标位移与 Ingleton 不等式

*Ingleton violations in finite p-groups by a single displacement* · a1gaoshanlaiyige · 27 December 2026 (UTC)

[Hexagon · 2612.09533v1](https://hexagonmath.org/abs/2612.09533v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09533v1) · [阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/ingleton/) · [5 页英文 PDF](https://a1gaoshanlaiyige.github.io/math-research-notes/ingleton/ingleton.pdf) · [TeX](ingleton.tex) · [BibTeX](ingleton.bib) · [独立复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/ingleton/ingleton-checks.zip) · [原稿 001](https://a1gaoshanlaiyige.github.io/math-research-notes/001/)

在 27 个位置上放置三阶上单位三角矩阵，元素取遍模三剩余类。让循环群轮换这些位置。四个子群中的两个只需在同一位置做共轭，就能使两边的乘积分别成为 $3^{61}$ 和 $3^{60}$。这个群的阶是 $3^{84}$，幂零类是 54。每个素数都可以这样构造反例。

## 看哪一页

| 页 | 问题 | 结论 |
| --- | --- | --- |
| 1 | [Craven 正式刊本](https://doi.org/10.1007/s00013-026-02308-0)第 5 节末尾四问 | 幂零群、奇数阶群都可违反。第一子群不能阿贝尔。六个两两交集可全为奇数阶。 |
| 2 | 哪些交集允许移位？ | 在模 $q$ 的矩阵群中，比值恰为 $n/q^2$。当 $q=p$ 为素数且 $n$ 为 $p$ 的幂时，类为 $2n$。 |
| 3 | 轮换能放大多少倍？ | 若 $aB$ 与 $bA$ 不相交，放大倍数等于标记的轨道大小。相交则比值不变且至多为 1。 |
| 4 | 怎样选出有效的标记？ | 固定 $A,B$ 后，存在标记与循环长度产生反例，当且仅当 $AB\ne BA$ 作为集合成立。这只刻画本文的构造。 |
| 4 | 哪些子群乘积足以排除违反？ | 两个指定子群内部各有三对交集。六对中任一对的乘积是子群，原不等式就成立。 |
| 5 | 程序到底核了什么？ | 形式化覆盖范围、有限枚举、稿件来源和参考文献。 |

## Reproduction

Run from this folder with Python 3.10 or newer. The ZIP has the same layout and includes the four earlier Lean files, so it works without a Git checkout. The Python search needs no other packages. For the formal check, install Lean 4.26.0 and put `lean` on PATH or set `LEAN` to its full path.

```sh
python3 proof/CheckActions.py
python3 proof/CheckLean.py
```

The first command uses the group law to form conjugates in **8,531** examples. Of these, 101 have disjoint local cosets. In 672 cases, both marks lie outside the opposite subgroup but the cosets still intersect. The matrix check uses cosets in 25 instances, including composite moduli and both sides of the threshold. The search of ordered subgroup quadruples covers $30^4$ cases for $S_4$ and $156^4$ for $S_5$, including repetitions. A descending bound from $|H_{34}|\ge 1$ skips tails that cannot violate the inequality. It finds 0 and 240 violations respectively. All 240 have ratio $16/15$. They count ordered tuples before taking any quotient by conjugation or symmetry.

The second command checks the five source digests and rebuilds in an empty directory using `--trust=0`. It checks 25 named axiom reports against `propext`, `Classical.choice` and `Quot.sound`. A negative test replaces the stabilizer size by the order of the acting group in a disposable copy. The changed proof must fail at the equality. No prebuilt Lean files are included.

| Claim | Lean declarations |
| --- | --- |
| Matrix group, orders and threshold | `IngletonFamily.full_family` |
| Class and the odd-order witness | `IngletonFamily.ClassProof.exact_class` and `odd_nilpotent_offender` |
| Separate witness computation | `IngletonWreath.odd_order_counterexample` |
| Six pairs and abelian exclusion | `IngletonProducts.six_pair_criterion` and `abelian_exclusion` |
| All ten orders with or without overlap | [`Amplification.all_cases`](proof/Amplification.lean#L863) |
| Exact multiplier and unchanged branch | [`amplification`](proof/Amplification.lean#L533) and [`unchanged`](proof/Amplification.lean#L885) |
| Violation test and cyclic converse | [`violation_iff`](proof/Amplification.lean#L770) and [`exists_violation_iff`](proof/Amplification.lean#L783) |

The paper uses $n$ sites. The general Lean file writes this positive number as `m+1`. Its counters are cardinalities defined by bijections with finite ordinals. The ratio statements use cross multiplication. The generation argument, entropy translation and comparison of the coordinate descriptions are on paper. This bundle does not establish a lower bound on all possible nilpotency classes. Compile `ingleton.tex` twice with pdfLaTeX.

## 来源与许可

本文依据[原稿归档](https://doi.org/10.5281/zenodo.25258015)中 001 的第 1、2、4、6 节整理。原稿作者参与研究和核验。英文修订、一般群作用下的公式、相交情形和逆向判据、新增形式化与复算有 OpenAI Codex 参与。原稿另有压缩构造，本篇集中讨论单坐标位移和排除判据。原归档的 DOI 对应 12 月 15 日快照。请引用本次修订时使用本页的版本信息。

The manuscript is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party material retain their existing terms. No external peer review or claim of priority.
