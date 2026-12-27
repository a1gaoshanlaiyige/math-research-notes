# CVV 文献对照：已知、稿件主张与已核验范围
只做窄范围一手文献对照。不宣称穷尽文献、当前仍公开未解、首证或优先权。定位的是数学对象，不是把全文或候选稿公开。

## 原题与前史
- Alberto Corso, Wolmer V. Vasconcelos, Rafael H. Villarreal, [Generic Gaussian ideals](https://arxiv.org/pdf/math/0210073#page=7), J. Pure Appl. Algebra **125** (1998), 117–127, [DOI](https://doi.org/10.1016/S0022-4049(97)80001-1)。§4 Theorem 6（预印本 PDF 第 6 页）已证明两个泛因子的第一次幂分解：Noetherian 整环上 c(fg)=c(f)∩c(g)∩L(f,g)，L(f,g)=c(fg)+c(f)^(deg g+1)+c(g)^(deg f+1)；若底环还为 Gorenstein，L(f,g) 是 Gorenstein 理想，特别覆盖任意域。Theorem 7、式 (7)（PDF 第 7–8 页）已经明写 3 因子的 c(fgh) 七项准素分解；它未另外重列底环假设，证明援引 Theorem 6。和本稿比较时最安全的是确定任意域上的共同范围。它的 L(f,g,h) 正等于 早稿 的 L_{123}(1)。[Remark 8](https://arxiv.org/pdf/math/0210073#page=8) 对这个三因子最深分量只报告 Gorenstein 实验，并提出 Huneke–Ulrich 理想专化的可能解释；没有把该实验列为定理，没有询问所有普通幂。其 §5 的多乘积结果涉及 reduction number；不是 C_I^s 的准素分解。
- Alberto Corso, Sarah Glaz, [Gaussian Ideals and the Dedekind–Mertens Lemma](https://www.ms.uky.edu/~corso/paper-ps/paper.pdf#page=9), in J. Herzog and G. Restuccia (eds.), Geometric and Combinatorial Aspects of Commutative Algebra, Marcel Dekker (2001), pp. 131–143；§5 Theorem 5.2 后（作者 PDF 第 9 页）。作者明确通报：三个、四个到一般有限 n 个泛因子的第一次 Gaussian ideal 有类似的准素分解；当时称这些分量的 Gorenstein 性未解。该段没有为 n≥4 印出子集逐项公式，也没有在这里给出任意普通幂的分解。因此不能把“第一次幂、任意因子数有类似分解”当新；也不能单据这段把 早稿 的具体公式及任意幂都宣布为已发表。
- Andrew R. Kustin, [Generic Gaussian Ideals](https://people.math.sc.edu/kustin/seminar/GSU-USCseminarSpring09Atlanta.html)（2009 年 2 月至 3 月 GSU–USC Commutative Algebra Seminar 的作者报告摘要，非期刊论文；见第 67–68 行），在系数互相独立、域 k 的设置中，把 R/L(f,g,h) 为 Gorenstein 定作 CVV 猜想；摘要所宣告的新证明仅 for R/L(f,g)，并以此朝三因子问题推进。不能把演讲表述成三因子已有证明。
- Winfried Bruns, Anna Guerrieri, [The Dedekind–Mertens Formula and Determinantal Rings](https://ricerca.univaq.it/retrieve/e2188bf9-2b1a-f28d-e053-d805fe0ac2bb/dedmertens-brgu.pdf), Proc. Amer. Math. Soc. **127** (1999), 657–663, [DOI](https://doi.org/10.1090/S0002-9939-99-04535-9)。Theorem 1、Corollaries 2–4、Remark 5(b)（657–662 页）。Thm.1 的二元商标准单项式在反序取 Y_r=x_{m+1−r}、Z_t=y_{n+1−t}（稿件两多项式次数 m,n，旧文变量数 m+1,n+1）之后，恰好是 早稿 的二元标记 x_j,…,x_m 与 y_0,…,y_{n−i} 对应的双次数 (i,j) 单项式。旧文更允许反对角线带非零权；Cor.3 的 Cohen–Macaulay 对角模差范围就是 [−m,n]，Cor.4 配合 hsop 给该范围内对角模在参数多项式环上的自由性（这是推论，不是原文标题）。Rem.5(b) 已给单位权、任意交换底环的二元商标准基。故可写「二元基的新证明」，不能声称二元基/自由性本身新。
- 同一旧文 Cor.2 的经典 Dedekind–Mertens 还给出 早稿 的两个因子所有普通幂**等式的直接推论**（并非说旧文逐字陈述分解）。记 M=c(f), N=c(g), C=c(fg), m=deg f,n=deg g；归纳得 C^s M^n=M^(s+n)N^s 及镜像 C^s N^m=M^s N^(s+m)。因 C^s⊆M^s∩N^s，后两项与交相计算是变量组互不相交的单项式理想运算，故 M^s∩N^s∩(C^s+M^(s+n)+N^(s+m))=C^s；等式在任意交换底环成立，诸项在域上是准素。陈述时不要混淆“c(fg)^s”与“两个系数理想的乘积的 s 次幂”。

## 新稿的主张与独立检查
早稿 的普遍主张（正次数，泛系数）：有限个因子，L_I(1) 在任意域 Gorenstein；将所有普通幂 s≥1 明写为子集准素分量的交，并给出同时适配的基；L_I(s) 商及迹在任意交换底环积分构造，域上 level（s=1 才普遍确称 Gorenstein），准素理想的术语则采用 Noetherian 整环假设。早期文献所识别的 CVV 问题只对应 |I|=3、s=1、任意正次数的最深分量的 Gorenstein 性，不是那个早已证明的分解等式，也不是全部幂。

已独立完成且可明确说「验证」的是三个泛一次因子的 s=1 整数完美配对（因此任意域），及 F₂ 上 s=2,3 的完整 socle（维数 4、10，仅最高多重次数；非 Gorenstein）。这些计算针对指定的最深分量商，不是对 C_I^s 所有分量的独立算法认证。另两份笔记查了 早稿 §6 最小融合起点及 §7 直和、包含方向，未发现步骤缺口，但不是独立证明整个一般定理。

建议简述：「原文已分解三因子一次幂，问的是其最深分量的 Gorenstein 性；新稿给出这一问题的候选证明，并提出更多因子、所有普通幂与统一适配基的显式公式。相关早期文献覆盖二因子基、二因子分解和多因子第一次幂的类似分解；尚无本次对照可确认的优先权结论。」
