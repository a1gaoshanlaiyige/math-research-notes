# Zheng 四次 K3 铅笔的四素数判据

**Four small primes for Picard number one in Zheng's quartic K3 pencil** · a1gaoshanlaiyige · 27 December 2026 (UTC)

[Hexagon · 2612.09642v1](https://hexagonmath.org/abs/2612.09642v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09642v1) · [英文阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/k3/) · [七页 PDF](https://a1gaoshanlaiyige.github.io/math-research-notes/k3/k3.pdf) · [TeX](k3.tex) · [BibTeX](k3.bib) · [下载复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/k3/k3-checks.zip) · [直接输入分数](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#test)

给定有理数 $t\ne 0,1$，考察 [Zheng 式 (1.1)](https://hexagonmath.org/pdf/2612.07734v1#page=2) 中的四次曲面

$$
-x^4+x^3y+y^3z+z^3w=(27/256)^7 t w^4.
$$

把最简分数分别模 5、7、11、13 约化，分母是该素数的倍数就跳过。在论文第一页的表里查到**两个不同的有符号判别式平方类**，即可推出几何 Picard 群由超平面类生成。

| 参数 | 命中的平方类 | 结论 |
| --- | --- | --- |
| 3 | 模 7 得 −66，模 13 得 −187 | 几何 Picard 数一 |
| 4/7 | 跳过 7，模 5 得 −1，模 13 得 −13 | 几何 Picard 数一 |
| 182 | 模 5 和 11 都得 −1 | 判据无法确定 |

整数中通过的剩余类有 2,261 / 5,005。按最简分数分子绝对值与正分母的最大值排序，有理数中通过的密度为 221/576。两项均是这一充分判据的覆盖率。完整多项式表还列出了另外 14 个光滑余数的分圆因子。

## Reproduce the calculation

Extract the ZIP, enter `k3-checks` and run the commands below. A checkout of this directory also works. Use Python 3.10 or newer with assertions enabled. No Python packages are required. The last two commands compile temporary executables with `c++ -std=c++17 -O3`. Pass `--cxx clang++` or `--cxx g++` to select a compiler. The archived counter requires unsigned 128-bit integers. Neither command needs OpenMP.

```sh
python3 Check.py 3 182 4/7 1 0
python3 Check.py --direct
python3 Check.py --recount
```

| Input | Reproduced by [Check.py](Check.py) |
| --- | --- |
| [280 primitive traces](zheng_traces.txt) | Checks the grid and Weil bounds. Rebuilds the 28 local polynomials, their cyclotomic factors and all 14 signed square classes. Compares with [reductions.tsv](reductions.tsv). |
| The fifteen nonempty coordinate strata | Checks the zero term, full support and every exceptional order in the character sum. Counts all integer and projective tuples and all tuples smooth at the four primes. |
| [Direct.cpp](Direct.cpp) · `--direct` | Counts points from the equation in a polynomial basis with no trace input or gamma values. Compares 154 traces for $p^a\le400000$, through degrees 8, 6, 5 and 5 respectively. |
| [zheng_count.cpp](zheng_count.cpp) · `--recount` | Recomputes all 280 traces with the Gross–Koblitz formula, through degree 10 at each prime. Only this method was run for the largest 126 cases. |

The first command checks arithmetic on saved data. The two optional runs take longer. In the ZIP, `SHA256SUMS` covers every file except the checksum list itself. Run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS` in the extracted directory. To typeset the paper run `pdflatex -no-shell-escape k3.tex` twice.

## Sources and scope

The [two-prime note](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/425a24258f36c629645efccb7b634942deeb0a21/lefschetz-transfers/quartic-certificate.md) and [four-prime note](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/425a24258f36c629645efccb7b634942deeb0a21/lefschetz-transfers/zheng-residues.md) are archived in [the December supplement](https://doi.org/10.5281/zenodo.25696114). The trace data and the Gross–Koblitz counter are identical to the archived files. Cite the English revision separately. It treats the Picard-number test. Further claims on Hodge structures and correspondences in the Chinese notes lie outside this paper.

One comment in [the earlier checker](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/425a24258f36c629645efccb7b634942deeb0a21/lefschetz-transfers/check_zheng.py#L117) needs a qualification. The support does not depend on $\gcd(d,108)$ alone. Orders 2 and 10 have the same gcd but different supports. For a nonzero index of additive order $d$, the $j$th entry vanishes exactly when $d\mid\gamma_j$. Each $|\gamma_j|$ divides 108, so it suffices to test the divisors $d>1$ of 108 and full support separately. The zero index has its own calculation. The archived code already includes these cases. The arithmetic is unchanged.

**核验范围。** 原稿的分层法使用了 15 个非空坐标层。旧程序注释对阶数的表述过强，程序实际检查的情形齐全。新版把零指标、全支撑和例外阶分开检查。几何论证依赖 Saito 行列式公式、Tate 定理、Artin–Tate 公式和特化，文中给出出处。计算没有将这些几何输入形式化。

The contributor participated in the research and verification of the AI-assisted Chinese notes. OpenAI Codex (GPT-6) prepared the English revision, including the height argument, completed table, direct enumeration, Python checks and this guide. No external peer review or priority claim. The manuscript is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms. No additional code license is granted.
