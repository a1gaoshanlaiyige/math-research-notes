# 五组数学札记 · Five mathematical studies

[导读与引用](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/) · [检索 61 个文件](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/read.html) · [下载 ZIP](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/math-notes-studies-2026-12-28.zip) · [Zenodo 1.0.0](https://doi.org/10.5281/zenodo.25698497) · [BibTeX](zenodo-25698497.bib) · [全库论文与引用](../records/README.md)

另行引用的英文修订稿 · [系数理想的普通幂](../coefficients/README.md) · [奇数阶标星周长](../stars/README.md) · [矩阵三次和](../cubic/README.md)

**请先读[校订与复算范围](EDITORIAL.md)**。本辑收录 59 份文字和 2 个程序，其中有 1 份索引、同题修订及复核记录。下表按主题计文件。[清单](FILES.tsv)列出每份公开副本的摘要和编辑情况。阅读器可以检索全文、显示公式和下载单个源文件。

| 主题 | 先读哪一份 | 本辑的核对范围 |
|---|---|---|
| 系数理想 · 16 | [普通幂交式](notes/algebra/cvv-ordinary-power-intersection-proof.md) · [文献辨析](notes/algebra/cvv-primary-source-comparison.md) | 从生成元出发，在模 2、3、4 的环上比较 4,101 个多重次数分量。一般交式需读证明。 |
| 凸几何 · 18 | [奇数阶标星周长](notes/geometry/odd-star-perimeter-mean-support-gap.md) · [联合极限](notes/geometry/disk-odd-star-joint-hausdorff-limit.md) | 区分固定阶乘子最优性与几何系数的渐近。另对等面积圆度的 7 个系数作截断核对。 |
| 球面能量 · 16 | [失稳阈值](notes/geometry/spherical-energy-one-simplex-antipodal-thresholds.md) · [三次矩](notes/geometry/spherical-energy-cubic-constant-all-pair-counts.md) | 固定环境维数，研究局部稳定和离开邻域时的能量损失。12 组切空间二阶型、36 条路径算例。 |
| 概率 · 3 | [Chernoff 位置密度附录](notes/probability/chernoff-location-audit-appendix.md) | 复算整数证书和有理数误差界，需另读解析推导。 |
| 逻辑 · 7 | [PA Wire 八字节枚举](notes/logic/pa-eight-byte-audit.md) | 指定编码中长度至多 8 的成功串共 2,358 条。结论限于有限枚举。 |
| 索引 · 1 | [原稿阅读顺序](notes/README.md) | 按原先研究问题串起各次修订。 |

### 复算 · Reproduce

在此目录下使用 Python 3.10 以上、NumPy 及 Node.js 18 以上。依赖装好后可离线复算。参阅[运行说明](README.txt)、[复算入口](checks/Replay.py)和[样本输出](checks/Example.txt)。

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB checks/Replay.py
```

The [Zenodo archive](https://doi.org/10.5281/zenodo.25698497) and the [ZIP](https://a1gaoshanlaiyige.github.io/math-research-notes/studies/math-notes-studies-2026-12-28.zip) have the same 73 files. This page and the adjacent BibTeX file are separate. For a specific note, give its path and the version DOI. The collection contains overlapping drafts and checks in five areas. Read the [editorial corrections](EDITORIAL.md) with the [original index](notes/README.md). The programs check finite cases. The earlier papers and software packages discussed in the audits are outside this edition.

a1gaoshanlaiyige 参与原稿研究和核验。研究、推导、写作与计算有 AI 辅助。OpenAI Codex（GPT-6）整理此版、核对论证、补写校订和复算程序，制作阅读器。未经外部同行评议，不主张优先权。

Original manuscript text © 2026 a1gaoshanlaiyige, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code, including embedded programs, and third-party material retain their existing terms. See [credits and terms](README.txt).
