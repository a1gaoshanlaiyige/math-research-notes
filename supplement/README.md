# 十二月增补 · Torus bundles, symplectic colorings and algebraic geometry

[中英导览与离线阅读页 1.1](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/) · [全文检索 84 份稿件](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html) · [离线阅读页 1.0](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/supplement-2026-12-28/research-supplement.html) · [完整 ZIP](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/supplement-2026-12-28/math-notes-supplement-2026-12-28.zip) · [Zenodo · 10.5281/zenodo.25696114](https://doi.org/10.5281/zenodo.25696114) · [BibTeX](zenodo-25696114.bib)

**a1gaoshanlaiyige**　2026 年 12 月 28 日（UTC+8）　原稿增补 1.0.0

按内容去重后，相对 [12 月 15 日主仓快照](https://doi.org/10.5281/zenodo.25258015)有 84 份新增或修订文字。其中环面丛 42 份，着色 11 份，几何 27 份，另有 4 份轮次索引。早期稿中的进度与待解问题保留原貌。若两份同名程序来自不同分支，分别在各自目录运行。

## 从哪个问题读起

### 12、13、14 个点有什么不同？

若经过其余所有点的四次式总会经过最后一点，且没有一条次数至多二的曲线包含整个点集，至少要有 12 个点。12 个点恰好构成平面上的三次与四次完全交。13 个点仍须共面。14 个点可以落在扭三次曲线上并张成三维空间。

[互异点短证](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-picoco-short)和[有限概形稿](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-picoco-schemes)均收入 DOI。后者对每个余长一子概形要求 Cayley–Bacharach 条件，允许重数。另见[五页英文修订稿](../picoco/README.md)，其等号证明改用残余概形。该修订稿及其 Lean 数值部分另行发布。

### 两份第九轮能合在一起读吗？

可以，但要分别看条件。取主环面丛 $T^r\to X\to B$，底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶且 $H^1(B;\mathbf Q)=0$。设 $a$ 为陈类的有理秩，$h=2b_3(B)+b_5(B)$ 为底空间奇次 Betti 数之和。目标是总有理 Betti 数 $b(X)\ge2^r$，指数始终取环面维数。

| 目录 | 条件与稿件范围 | 对照 |
| --- | --- | --- |
| [r8 · FOUR51](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r8-rank-four51) | $a\le51$，不另限 $h$ | 秩 51 的 90 份严格整数证书 |
| [r9 · PENCIL78](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-rank-pencil78) | $a\le78$，要求 $h=2$ | 秩 73 至 78 的 100 份证书 |

一般情形的 52 与 $h=2$ 时的 79 超出了这批稿件给出的连续范围。[较早的秩 49 计算](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r6-rank-frontier49)说明一种估计的局限，没有构造丛的反例。

### 辛配对着色中，哪种规则使单色团概率最小？

[输入 k 和 d 比较两种单色团概率](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/cliques.html) · [计数推导与复算](Cliques.md) · [另存单页](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/) · [论文与归档总页](https://a1gaoshanlaiyige.github.io/math-research-notes/records/)

四点时，$d=3$ 的公平规则比椭圆规则低 $11/4096$。换成 $d=4$，椭圆规则反过来低 $7/32768$。两种具体规则的比较可直接复算。下表关于**所有**条件分布的分类还依赖工作稿中的证明。

各顶点独立抽取均匀标签 $X_i\in\mathbf F_2^{2d}$，允许重复。按同一条件分布抽取翻色位 $S_i$，边色取 $B(X_i,X_j)+S_i+S_j$，其中 $B$ 为非退化交替配对。[分类稿](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-ramsey-classification)在这个模型中给出下表。

| 团阶 | 规则 |
| --- | --- |
| $k=2$ | 任意 |
| $k=3$，或 $k=4$ 且 $d\le3$ | 给定每个标签，翻色位均公平 |
| $k\ge5$，或 $k=4$ 且 $d\ge4$ | 极化为 $B$ 的椭圆二次型，允许整体取补 |

固定临界尺度 $s=k=2^d$ 与错误率 $1/s$。[集中翻色](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-ramsey-noise)与独立噪声相比，**各自减去椭圆最优值之后**的增量之比趋于 86.53% 至 86.54% 之间的常数。[四阶矩估计](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-ramsey-hermite)将归一化最小增量 $M_{s,d}(1/s)/D_R$ 的下极限与上极限夹在 0.54558 与 0.54703 之间。精确值仍待确定。这些结果限于所述模型，未给出一般 Ramsey 数的新界。原始五点证书的合作者贡献见原稿 NOTE 第 6 节。

### 四次 K3 的哪些数值可以复查？

- [输入有理数查四素数表](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#test)。在 Zheng 铅笔中，按[命题 Z1](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-zheng-residues)，两个不同的判别式平方类足以推出几何 Picard 数为 1。$t=3$ 得到 $-66,-187$。$t=182$ 虽命中两次，却都给出 $-1$，故仍未定。判据覆盖 5,005 个整数剩余类中的 2,261 个，以及 8,064 个射影剩余类中的 3,094 个。
- [四素数判据英文修订稿](../k3/README.md)给出全部 28 个光滑余数的多项式、按高度排序的覆盖密度和[复算程序](../k3/Check.py)。154 个迹另经[直接数点](../k3/Direct.cpp)核对。两份中文原稿已归档，英文修订稿另行引用。
- [覆盖次数主稿及附记](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-q14)、[10 和 11](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-q10addon)、[9](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-q9)依次处理指定四次 K3 构造中，旧二形式的迹非零时第一投影的最低次数。稿件合在一起主张 $m\ge9$ 时为 $14m$。这里不包括 $m=1,\ldots,8$，也未解决一般 Lefschetz 标准猜想。
- [Gysin 稿](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-gysin-surfaces)另给出渐近下界。源与目标三维簇相同且序列中每项的作用都无法经所述整系数对应分解时，$\liminf d/m^2\ge(33+12\sqrt6)/100$。
- [投影升维候选证明](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#lf-geom-projection)补上旧快照 P50 所用的点集前提，尤其需审读第 3、4 节。旧快照的[引用说明](../lefschetz-transfers/projection.md)保留原状。

## 文件与复算

[COMMITS.tsv](COMMITS.tsv) 固定五个目录的版本。[READING.tsv](READING.tsv) 按文字内容合并相同稿件，给出中文题名和固定链接。[FILES.tsv](FILES.tsv) 保留 758 条来源路径及 SHA-256。297 种文件内容中有 172 种在旧主仓 ZIP 中未出现，含 84 份 Markdown、69 份 Python、16 份证书、两份 C++ 及一份数据表。五个目录之外的文件和 Git 历史不在这个增补内。

| 下载 | SHA-256 |
| --- | --- |
| GitHub ZIP | `61ac77401cfcb06a9a743f33864c0a4f3de7e22bd5ffffe5f213b332241ca4d4` |
| Zenodo tar.xz | `bb4db777e22f24bf91c71665dd7b450654f710b118c82a9f392de53125700937` |

两个压缩包内的 763 个文件逐字节相同。解压后在最外层目录运行 `shasum -a 256 -c SHA256SUMS`。命令和依赖见包内 README.txt 与[复算记录](../REPRODUCE.md)。离线阅读页可搜索标题、文件名和正文，打开排版稿或切换到原始 Markdown，按 DOI 和 GitHub 链接访问外部记录时需要联网。

## English summary and attribution

The [supplement](https://doi.org/10.5281/zenodo.25696114) preserves five complete research directories at the commits listed above. The 84 new or revised texts include four indexes. They cover bounds for principal torus bundles over rational Poincaré duality bases of dimension ten with vanishing rational first cohomology, extremizers in a uniform symplectic coloring model, and several algebraic geometry problems. The general Chern rank bound reaches 51. Rank 78 requires odd Betti sum two. A [separate English revision](../picoco/README.md) of two Cayley–Bacharach notes includes a new residual argument. Cite the revision separately from the archived originals.

The author participated in research and verification. AI assisted exploration, drafting and calculations. OpenAI Codex (GPT-6) compared the sources, replayed checks, and prepared the guides, search page and four-prime lookup. Finite computations check the specified examples and certificates. The drafts have not been externally peer reviewed. No priority claim is made.

Original manuscript text by a1gaoshanlaiyige is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the author, path, DOI and version, and identify changes. Code, including embedded programs, and third-party material retain their existing terms.
