# 内接奇数阶标星最大周长的支撑函数界

**A support function bound for maximal perimeters of inscribed odd stars** · a1gaoshanlaiyige · 28 December 2026 (UTC+8)

[Hexagon · 2612.09678v1](https://hexagonmath.org/abs/2612.09678v1) · [平台 BibTeX](https://hexagonmath.org/api/bibtex/2612.09678v1) · [阅读页](https://a1gaoshanlaiyige.github.io/math-research-notes/stars/) · [PDF · 4 页](https://a1gaoshanlaiyige.github.io/math-research-notes/stars/stars.pdf) · [LaTeX](stars.tex) · [BibTeX](stars.bib) · [复算包](https://a1gaoshanlaiyige.github.io/math-research-notes/stars/stars-checks.zip) · [原始札记](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/read.html#odd-star-perimeter-mean-support-gap)

给定一个内部非空的平面紧凸体 $K$，让 $q$ 是不小于 3 的奇数。在边界上按循环次序选 $q$ 个点，每次跳 $(q-1)/2$ 步连边。记周长上确界为 $L_q$，直径为 $D$，支撑函数的角平均为 $\rho$，删去常数项和一次谐波后剩下的函数为 $u$。令 $s=\cos(\pi/(2q))$。文稿证明

$$
 D(L_q-2qs\rho)\ \ge\ A_q\langle |u'|^2\rangle,\qquad
 A_q=\frac{q^3\sin^2(\pi/q)}{2(q+1)^2}.
$$

圆盘给出零超额。固定 $q$ 时，最佳几何系数 $C_q$ 在 $A_q$ 与 $A_q/s^3$ 之间。这两个界随奇数阶升高渐近相同。第 2 节 Fourier 乘子的最小值是精确的。这里的周长比较允许有角的凸体。光滑台球中的圆盘比较与刚性已有[相关定理](https://arxiv.org/html/2509.06915v2#S4)。

### 复算 · Reproduction

[检查说明](CHECKS.md) · [一次运行结果](checks.txt)

脚本只需 Python 3.9 以上的标准库。它在每个奇数阶扫描频率 2 至 $24q$，并按边界顺序独立构造近圆扰动的接点和弦。

```sh
python3 -IBS check_stars.py
```

The paper compiles with pdfLaTeX. Run it twice on `stars.tex` to resolve references. In the ZIP the file `SHA256SUMS` lists all other members. Verify them with `shasum -a 256 -c SHA256SUMS` before running the examples.

### Scope and attribution

Choose five points in boundary order and connect every second point. How much longer can the longest pentagram be than the one in a disk of equal perimeter? For every odd order q the support function gives a quantitative lower bound, even at corners. The best geometric coefficient is asymptotic to π²/(2q).

The minimum of the normalized Fourier multiplier occurs exactly at frequencies ±(q + 1). For the geometric coefficient at a fixed order the paper gives two bounds. Their ratio tends to one. Numerical checks scan 250 orders and reconstruct 48 ordered stars from actual boundary contacts.

The [research notes](https://doi.org/10.5281/zenodo.25698497) and this English preprint are separate versions. The contributor participated in the original research and verification. OpenAI Codex (GPT-6) reviewed the argument, prepared the English manuscript and wrote Python checks of the Fourier multipliers and ordered contact chords. The 250 frequency scans and 48 chord calculations are numerical checks. The general proof is not formalized. This revision is primarily AI-generated. Cite it separately from the original notes. No external peer review or priority claim.

投稿人参与原稿研究和核验。本修订稿主要由 OpenAI Codex（GPT-6）整理、推导和复算，人工理解与核对仅覆盖部分内容。原稿 DOI 与本篇修订稿请分开引用。未经外部同行评议，不主张优先权。

Original manuscript text © 2026 a1gaoshanlaiyige, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and third-party materials retain their existing terms.
