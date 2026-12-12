# 交换迹的余量与杯积张量的切片秩

这里研究[秩 24 手稿](FRONTIER.md)中伴随丛的第二页微分。若原丛第二、三列的永久格足够大，杯积张量的切片秩能给出随环面秩增长的增益。第 5、6 节另证一个只涉及底空间和陈类的渐近判据，最强形式见式 (8)。关键是第四列微分的有界归一化秩不可能从上方逼近一个极限。结论是充分条件，尚未覆盖全部十维底空间。

## 1　不假设乘法矩阵已归一化

以下用实数域，有限维有理线性映射扩域不改变秩。给定双线性映射 $\mu:W\otimes A\to B'$，记 $\mu(U,K)$ 为所有 $\mu(u,k)$ 张成的空间。定义其切片秩

$$
d=\min_{U\subset W,\ K\subset A}
\left(\operatorname{codim}_W U+\operatorname{codim}_A K+\dim\mu(U,K)\right).
$$

这也等于使张量在三个子空间的乘积 $U\times K\times L$ 上为零的最小余维之和，其中 $L\subset(B')^*$。对前两者给定时，最大可取的 $L$ 正是 $\mu(U,K)$ 的零化子。

**缩放引理。** 可以独立选择三个因子的基，使 $W$ 的第 $i$ 个基向量对应的矩阵 $\mu_i:A\to B'$ 满足

$$
\begin{gathered}
\operatorname{tr}(\mu_i^*\mu_j)=\alpha_i\delta_{ij},
\qquad 0\le\alpha_i\le1,\qquad h=\sum_i\alpha_i\ge d/3,\\
\sum_i\mu_i^*\mu_i\le I,\qquad
\sum_i\mu_i\mu_i^*\le I .
\end{gathered}\tag{1}
$$

**证明。** 把张量 $T$ 看成三个欧氏空间的张量积中的向量。用 $P_1,P_2,P_3$ 分别表示三个因子上的正定对称收缩。对 $\lambda>0$ 极小化

$$
\|(P_1\otimes P_2\otimes P_3)T\|^2
-2\lambda\sum_{j=1}^3\log\det P_j .
$$

接近奇异边界时第二项趋向正无穷，故存在极小点。由极分解，改用可逆收缩且行列式取绝对值，极小值不变。写 $T'$ 为极小点变换后的张量，$G_j$ 为将其沿第 $j$ 因子展开所得的行 Gram 矩阵。任取单位向量 $v$，在该因子上再左乘 $\exp(-t vv^*)$，$t\ge0$。目标的右导数为 $2(\lambda-v^*G_jv)$，故 $G_j\le\lambda I$。当 $v$ 属于 $P_j$ 的小于 1 的特征空间之和时，微小负 $t$ 也可行，故该子空间上 $G_j=\lambda I$。

取 $\lambda$ 充分小，三个 $P_j$ 的上述子空间维数之和至少为 $d$。否则，对一列趋于零的 $\lambda$，三个单位特征空间的余维之和小于 $d$。取维数固定且各空间都收敛的子列。$T$ 投影到它们的张量积上等于 $T'$ 的同一投影，而 $\|T'\|^2=\operatorname{tr}G_1\le\lambda\dim W\to0$。极限给出一个违反 $d$ 的定义的三元组。

于是 $3\|T'\|^2=\sum_j\operatorname{tr}G_j\ge\lambda d$。再把整个张量除以 $\sqrt\lambda$，并正交对角化第一因子的 Gram 矩阵，即得 (1)。基的选择只用于估计线性映射的秩，不要求不同因子上由同一个自同构诱导。

## 2　收缩算子的高次矩

设 $r=\dim W$，对 (1) 的基赋予标准内积。记 $\iota_i$ 为外代数 $\Lambda W$ 上第 $i$ 个坐标的收缩，置

$$
C=\sum_i\mu_i\otimes\iota_i:
A\otimes\Lambda W\longrightarrow B'\otimes\Lambda W.
$$

对每个整数 $p\ge1$，有

$$
\operatorname{tr}\big((C^*C)^p\big)
\le 2^{r-1} h\,(2p-1)!! .\tag{2}
$$

**证明。** 令 $\gamma_i=\iota_i+\iota_i^*$。这些自伴算子满足 $\gamma_i^2=1$，不同指标反交换。置

$$
D_i=\begin{pmatrix}0&\mu_i^*\\ \mu_i&0\end{pmatrix}\otimes\gamma_i,
\qquad D=\sum_iD_i,\qquad D^{(i)}=D-2D_i.
$$

有 $\sum D_i^2\le I$，且 $D^{(i)}$ 与 $D$ 由第 $i$ 个外生成元变号的正交变换共轭。该变换保持 $D_i^2$、将 $D_i$ 变号。因此当 $p\ge2$ 时，

$$
\begin{aligned}
\operatorname{tr}D^{2p}
&=\frac12\sum_i\operatorname{tr}
\left[D_i\left(D^{2p-1}-(D^{(i)})^{2p-1}\right)\right]\\
&=\sum_i\sum_{a+b=2p-2}
\operatorname{tr}\!\left(D_i D^a D_i (D^{(i)})^b\right)
\le(2p-1)\operatorname{tr}D^{2p-2}.
\end{aligned}
$$

最后一步在 $D,D^{(i)}$ 的两组特征基中展开。每项由非负的矩阵元平方乘 $x^a y^b$ 组成，这个乘积至多为 $(a|x|^{2p-2}+b|y|^{2p-2})/(2p-2)$。两种求和都给出 $\operatorname{tr}(D_i^2D^{2p-2})$，再对 $i$ 求和。由 $\operatorname{tr}D^2=2^{r+1}h$ 得

$$
\operatorname{tr}D^{2p}\le 2^{r+1}h\,(2p-1)!! .
$$

写 $G=\sum_i\mu_i\otimes\gamma_i=C+C_+$，其中 $C_+$ 用外乘代替收缩。两者的奇异值相同，因为逐个 $\gamma_i$ 相乘给出的正交变换将每个收缩共轭为 $(-1)^{r-1}$ 倍的相应外乘。$D$ 的非对角块为 $G,G^*$，故 $\operatorname{tr}D^{2p}=2\operatorname{tr}((G^*G)^p)$。

在每个外次数中选择 $C^*C+C_+^*C_+$ 的特征基。对任一基向量 $v$，有 $\|Gv\|^2=\|Cv\|^2+\|C_+v\|^2$。由标量凸性和谱分解，$\langle v,(G^*G)^p v\rangle\ge\|Gv\|^{2p}$，求和给出 $\operatorname{tr}((G^*G)^p)\ge \operatorname{tr}((C^*C+C_+^*C_+)^p)$。对正半定 $P,Q$，有

$$
\operatorname{tr}(P+Q)^p\ge\operatorname{tr}P^p+\operatorname{tr}Q^p .
$$

事实上对 $p\ge2$，在 $P$ 的特征基上用同一凸性得 $\operatorname{tr}(P(P+Q)^{p-1})\ge\operatorname{tr}P^p$，再与交换 $P,Q$ 的式子相加。$p=1$ 为等式。由此得到 (2)。

## 3　一个随切片秩增强的充分条件

现在回到 $T^r\to X\to B$，其中 $r\ge1$ 个陈类独立，$B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶，$H^1(B;\mathbb Q)=0$。写 $R=H^*(B;\mathbb R)$，$W$ 为陈类的实张成空间。下文取

$$
\mu:W\otimes R\longrightarrow R,\quad w\otimes y\longmapsto wy,
\qquad d=\text{第 1 节定义的切片秩}.
$$

为避免把源与目标的度量混同，这里视两份 $R$ 为独立的向量空间。若能在一个次数上得到切片秩下界，也可直接用它，因为限制源及投影目标均不会增加切片秩。记

$$
n=b_2(B),\quad m=b_3(B),\quad s=b_5(B),\quad N=n+m,\qquad
f=2^{-r}\left(\sum_{q\ge2}\dim E_\infty^{2,q}
+\sum_{q\ge1}\dim E_\infty^{3,q}\right).
$$

这里的 $E_\infty$ 是原丛的永久格。若 $f>0$，置

$$
\beta=\left[\frac12-\sqrt{\frac{3\log(N/f)}{2d}}-\frac{3}{2d}\right]_+,
\qquad [z]_+=\max(z,0).
$$

**命题。** 任取整数 $p\ge2$，令

$$
H_p=\frac{2df\beta}{3}
\left(\frac{2f\beta}{N(2p-1)!!}\right)^{1/(p-1)} .
$$

若 $f=0$，规定 $H_p=0$。则

$$
\boxed{\displaystyle
\frac{b(X)}{2^r}\ge\frac{\chi(B)+2H_p}{b(B)} .}
\tag{3}
$$

特别地，若 $2m+s\le H_p$，则 $b(X)\ge 2^r$。计算中可把 $f,d$ 换成任意正下界，把 $N$ 换成任意上界。右端的 $H_p$ 对这些替换只会减小。

### 3.1　第二列和第三列的收缩能量

由[交换迹公式](MODULES.md)及[伴随丛秩估计](FRONTIER.md)，对 $Y=(X\times X)/T_{\rm diag}\to B$，有

$$
2^r\chi(B)\le b(Y)\le b(B)b(X)-2\operatorname{rank}d_2(Y).
$$

沿原丛过滤纤维 $X$ 的上同调。在伴随分次上，$d_2(Y)$ 先作纤维收缩，再以对应的陈类作乘法。可能出现的整体符号或由外侧底次数给出的符号均可提前吸收到源中，不改变秩。因而可以将外侧的乘法映射按 (1) 选基，令收缩在对应纤维基上进行。线性变基无需由环面的整自同构实现，因为所变换的是恒等张量 $\sum_i e_i\otimes e_i^*$ 的表达式。

记 $F$ 为 $f$ 定义中各格的直和，维数为 $2^rf$。原丛第三列从第二页起没有非零入射，第二列只需在第二页扣掉零列的像。因此 $F$ 可等距实现在

$$
(R^2\oplus R^3)\otimes\Lambda W
$$

之内，第二列取与 $\delta\Lambda^{q+1}W$ 正交的代表，内侧 $R^2$ 的度量延拓已选的 $W$ 度量。这里 $\delta z=\sum_i e_i\otimes\iota_i z$。内侧的 $N$ 维空间和外侧的两份 $R$ 可分别选度量。

设 $C_F$ 是外侧 $R$ 张量 $F$ 上的上述微分块。它由第 2 节的 $C$ 在 $N$ 份直和上限制，再投影得到。收缩保持各页的核和像，参见[九维第 2 节](NINE.md)。对第二列只需在目标去掉 $\delta$ 的像，第三列不用投影。由切片的正交性，取 $F$ 的适应分次的标准正交基 $\mathcal B$，有

$$
\|C_F\|_{\rm HS}^2
\ \ge\ \sum_{x\in\mathcal B}\sum_i\alpha_i\|\iota_i x\|^2-\frac12\dim F .
$$

事实上[八维第 2 节](EIGHT.md)给出第二列的每个单位向量在投影时损失的未加权平方和至多 $1/q$。这里 $\alpha_i\le1$，且所计第二列只有 $q\ge2$。

在外幂单项式 $e_S$ 上，$\sum_i\alpha_i\iota_i^*\iota_i$ 的特征值是 $\sigma_S=\sum_{i\in S}\alpha_i$。把 $F$ 的正交投影在 $N$ 份单项式基上的对角元除以 $\dim F$，再合并同一 $S$ 的项，得到概率 $p_S\le N/(2^rf)$。记 $\overline\sigma=\sum p_S\sigma_S$。任意 $t>0$ 时，凸性给出

$$
\begin{aligned}
e^{t(h/2-\overline\sigma)}
&\le\sum_S p_S e^{t(h/2-\sigma_S)}
\le \frac{N}{f}\prod_i\cosh(t\alpha_i/2)
\le \frac{N}{f}\exp(t^2h/8).
\end{aligned}
$$

最后用了 $\cosh u\le e^{u^2/2}$ 和 $\sum\alpha_i^2\le h$。优化 $t$ 得 $\overline\sigma\ge h/2-\sqrt{h\log(N/f)/2}$。结合 $h\ge d/3$ 及上面的投影损失，

$$
\|C_F\|_{\rm HS}^2\ge 2^rh f\beta .\tag{4}
$$

### 3.2　从能量到维数

限制源和正交投影目标均不增加任何奇异值。由 (2)，

$$
\operatorname{tr}((C_F^*C_F)^p)\le N 2^{r-1}h(2p-1)!! .
$$

对非零奇异值的平方用 Hölder 不等式，结合 (4) 得

$$
\frac{\operatorname{rank}C_F}{2^r}
\ge h f\beta\left(\frac{2f\beta}{N(2p-1)!!}\right)^{1/(p-1)} .
$$

按原丛的 Poincaré 对偶，第二、三列的微分块在第八、七列均有一份带符号转置。四列在伴随分次上互不重叠，故 $\operatorname{rank}d_2(Y)\ge 2\operatorname{rank} C_F\ge 2^r H_p$。这证明了 (3)。再用 $b(B)-\chi(B)=2(2m+s)$ 即得充分条件。

## 4　如何读这个界

**一组统一的参数。** 若 $n=r\ge1024$、$m=0$、$s=2$、$d=r$、$f\ge1/4$，可固定使用 $p=12$。因 $\log(4r)/r$ 在此区间递减，且 $\log 4096<9$，有 $\beta\ge3/8$，故

$$
H_{12}\ge\frac{r}{16}\left(\frac{3}{16r\cdot23!!}\right)^{1/11}>2 .
$$

最后一个下界随 $r$ 增长，起点只须比较两个整数。这里 $f\ge1/4$ 是对两列永久格的额外要求，不能仅凭 $n,m,s$ 推出。

**一般增长率。** 若 $d\ge12$ 且 $d\ge24\log(N/f)$，则 $\beta\ge1/8$。取 $p=1+\lceil\log_2(4N/f)\rceil$，用 $3,5,\ldots,2p-1$ 的几何平均不超过算术平均 $p+1$，可得

$$
H_p\ge\frac{df}{24(p+1)} .
$$

因此当 $d$ 至少与 $r$ 成正比、$N$ 至多多项式增长且 $f$ 有正常数下界时，这个判据允许奇次上同调的总维数增长到 $r/\log r$ 的某个正常数倍。

**局限。** 第四列在第二页有来自第二列的入射。此时收缩后投影到商空间的损失尚无类似第 3.1 节的控制。因此本篇不能排除第二、三列很小而第四列占大多数的情形。[traces_check.py](traces_check.py) 用整数及有理数算例核对高次矩、对角权重和第 4 节的常数，并检查第 5 节的消元与完整组计数、第 6 节的部分迹方差与四次矩。

## 5　高秩下去掉对永久格的假设

令 $\ell=b_4(B)$、$p_0=m-s/2$、$o=2m+s$。第五次的交替配对使 $p_0$ 是整数。本节给出仅涉及底空间和陈类的推论。

**渐近推论。** 对一列满足第 3 节假设且 $r\to\infty$ 的丛，假设 $n$ 至多按 $r$ 的多项式增长，且

$$
\frac{o\sqrt r(\log r)^{3/2}}{d}\longrightarrow0,\qquad
\ell-n-p_0\ \text{有统一上界}.
\tag{5}
$$

则从某一项起，均有 $b(X)\ge2^r$。例如 $d\ge cr$、$n=O(r)$、$m+s$ 有界且 $\ell\le n+O(1)$ 时适用，其中 $c>0$ 固定。此处**不要求** $R^4$ 由二次类生成。证明不提供有效的起始秩。

### 5.1　如果有反例，第四列微分秩必须从右边逼近半整数

反设存在无限个反例，沿其子列工作。由交换迹公式可设 $o\ge1$，故 $d\gg\log r$ 且 $N=n+m$ 至多多项式增长。若 $f\ge r^{-2}$，第 4 节的一般增长率给出 $f=O(o\log r/d)$，因为反例必须满足 $H_p<o$。加回 $f$ 中未计的几个低次格子，只需加上至多 $2^{-r}N(1+r)$。也计入 $f<r^{-2}$ 的情形，得到

$$
f_2+f_3=o\big((r\log r)^{-1/2}\big).
$$

这里小写 $o(\cdot)$ 表示渐近小量。以下沿用[一阶矩手稿第 1、2 节](ASYMPTOTIC.md)的格子与微分记号，特别是 $f_i=2^{-r}\sum_q F_i(q)$，$A(D)=2^{-r}\sum_q(q-r/2)D_q$。令 $b=f_2+f_3$。对两种符号的指数函数用第 3.1 节的凸性估计，取单位权重即得

$$
|A(F_2+F_3)|\le b\sqrt{(r/2)\log(N/b)}=o(1).
$$

$b=0$ 按零计。若 $b<r^{-2}$，可直接用 $|A|\le rb/2$。

对第二列还需去掉一阶矩中的常数误差。写 $C_q=\binom rq$、$M_q=r C_q-C_{q+1}$。第五页的第二列维数为 $P=G+H+F_2$，第四页的第三列维数为 $Q=Z+G^*+F_3$。两列均无新的入射，故[投影收缩估计](EIGHT.md)在相应核上仍然成立，$P_q/M_q$ 在 $q\ge1$ 非增，$Q_q/C_q$ 在 $q\ge0$ 非增。用 $M_q$ 或 $C_q$ 加权，非增函数与 $q$ 的协方差非正。$P_0$ 的贡献非正，且 $A(M)\le1$、$2^{-r}\sum M_q\ge r-1$，故

$$
A(P)\le\frac{g+h+f_2}{r-1},\qquad A(Q)\le0 .
$$

由各对偶箭头的纤维次数之和，

$$
\frac52h+4g+\frac32z=A(P)+A(Q)-A(F_2+F_3).
$$

吸收右边的 $(g+h)/(r-1)$，得 $g+h+z=o(1)$。这里 $h$ 指第六页微分的归一化秩，与第 1 节的缩放量无关。

令 $v=2^{-r}\sum_q\operatorname{rank}d_2^{4,q}$。由[一阶矩手稿式 (7)](ASYMPTOTIC.md)逐项消去 $t,u,x,w,y$，得到精确恒等式

$$
\frac{b(X)}{2^{r+1}}
=\ell-n+1-p_0-v+2g+h+z+2(f_2+f_3).
\tag{6}
$$

另一方面由交换迹，$1>b(X)/2^r\ge1-2o/b(B)=1-o(1)$，最后一步用了 $d\le r\le n$。故

$$
L<v\le L+o(1),\qquad L=\ell-n+\tfrac12-p_0 .
\tag{7}
$$

左边严格，因为 (6) 的末几项全非负且反例严格低于目标。按 (5) 和 $v\ge0$，取子列后可令 $L$ 为固定半整数。下面证明这样的单侧逼近不可能。

### 5.2　有界的第四列归一化秩不能从上面逼近极限

以对偶把 $R^6$ 识别成 $(R^4)^*$。乘法 $M(w):R^4\to R^6$ 是对称矩阵，条目是 $W$ 上的线性形式。把这些一次形式视作外代数 $\Lambda W^*$ 中的元，记 $D_M$ 为相应的外乘矩阵。用互补外次数识别收缩与外乘，或者直接转置每个微分块，得到 $v=2^{-r}\operatorname{rank}D_M$。

**引理。** 对任意一列这样的对称线性矩阵，若 $v$ 有界，存在子列和常数 $c$，使子列上 $v\le c$ 且 $v\to c$。

**证明。** 令 $k=\max_w\operatorname{rank}M(w)$。选取一组坐标使取到最大秩的向量为首向量。把外代数源限制在不含首坐标的单项式，并只保留目标中含首坐标的项，得到 $v\ge k/2$。故可取子列使 $k$ 固定。

使用下述初等事实。对线性矩阵族 $A(x)$，若 $A(x_0)$ 有最大秩，则

$$
A(x)\ker A(x_0)\subset\operatorname{im}A(x_0)\qquad\text{对每个 }x.
$$

在使 $A(x_0)$ 化成单位块与零块的基里，对 $A(x_0)+tA(x)$ 中包含单位块的高一阶子式取一次项即证。应用到 $M$，在最大秩矩阵的核与其补空间所给的分解下有

$$
 M=\begin{pmatrix} B&C\\ C^{\mathsf T}&0\end{pmatrix},\qquad B\text{ 为 }k\times k .
$$

记右下零块的空间为 $Y_0$。把 $C$ 的行组合视作 $Y_0\to W^*$ 的线性映射。取子列及行基，使前 $k-a$ 行作为这种映射秩一致有界，其余 $a$ 行的每一非零组合的最小秩趋于无穷。具体地，先在所有子列中最大化能选出的线性无关且秩一致有界的行组合个数，再逐项任选补基。若补空间内最小秩沿子列有界，就可增加一行，矛盾。行变基同步作用到转置列。

称后 $a$ 行及对应的列为高秩部分。删掉它们得到 $M_0$。其条目只用一致有界个一次变量，因为 $B$ 大小固定且余下每一行在 $W^*$ 中的像维数有界。若这些变量张成 $t$ 维空间，$2^{-r}\operatorname{rank}D_{M_0}$ 就是 $2^{-t}$ 的整数倍，其余变量给出外代数直和的重数。又因它不超过 $v$，取子列后可设它等于常数 $v_0$。加回 $a$ 行和 $a$ 列给出 $v\le v_0+2a$。当 $a=0$ 已证。

现设 $a>0$。固定任意正整数 $J$。对充分靠后的项，可在 $Y_0$ 中选出 $J$ 个列向量，使其在前 $k-a$ 行全部为零，在后 $a$ 行得到的 $aJ$ 个一次形式线性无关。先把 $Y_0$ 限制到前面各行的公共核，只损失有界余维。逐列选择时把 $W^*$ 模掉先前选中的形式，也只损失有界维数。此时所有非零高秩行组合的秩仍超过 $2(a-1)$。若每个列向量 $y$ 给出的 $a$ 个形式都线性相关，则线性矩阵族

$$
 A(y):\mathbb R^a\longrightarrow W^*/(\text{已选形式}),\qquad
 u\longmapsto u^{\mathsf T} C_{\rm high}y
$$

最大秩至多 $a-1$。在最大秩点取非零核向量 $u$，由上面的初等事实，固定组合 $u^{\mathsf T} C_{\rm high}$ 的像维数至多 $a-1$，矛盾。

让这 $aJ$ 个形式成为外代数坐标，按列分成 $J$ 组。选中列的外乘矩阵在高秩行空间中至少覆盖每个含某个完整组的单项式的全部 $a$ 个分量。要得到某个分量，只需从该组中删去相应坐标再投入该列，其他分量均因重复外乘而消失。因此其归一化秩至少为

$$
a\big[1-(1-2^{-a})^J\big].
$$

转置位置的块有相同总秩，由互补外次数的配对得到。选中的列向量线性无关，且在 $M_0$ 中对应的行、列都为零。将其列放在最前、高秩列放在最后，行按相反次序排列，得到块上三角矩阵。三个对角块正是选中列到高秩行的映射、去掉零行列的 $D_{M_0}$ 及转置位置的映射。故

$$
 v\ge v_0+2a\big[1-(1-2^{-a})^J\big].
$$

先取子列下极限再令 $J\to\infty$，得 $v\to v_0+2a$。引理得证。

将引理应用到 (7)，极限只能是 $L$，但子列上又必须 $v\le L$，矛盾。这完成了渐近推论的证明。

## 6　对四阶部分迹再取高次矩

本节把[四阶迹手稿第 3 节](KOSZUL.md)的展开用于第 1 节归一化后的全部切片。利用部分迹只有二次、四次及常数项，可以去掉第 5 节中一个 $\log r$ 因子。

**加强的渐近推论。** 在第 5 节的条件中，可以将 (5) 放宽为

$$
\boxed{\displaystyle
\frac{(2m+s)\sqrt{r\log r}}{d}\longrightarrow0,\qquad
\ell-n-m+s/2\ \text{有统一上界}.}
\tag{8}
$$

例如 $d\ge cr$ 且 $n$ 至多多项式增长时，奇次总维数可取 $o(\sqrt{r/\log r})$。仍需保留 (8) 的第二个条件。

### 6.1　中心化部分迹的方差

回到 (1) 与第 2 节的 $C$。在复化外代数上令 $\tau=2^{-r}\operatorname{tr}$，并令

$$
T=\operatorname{Tr}_{A}\big((C^*C)^2\big),\qquad
Z=T-\tau(T)I,\qquad
P=\sum_i\mu_i^*\mu_i,\quad Q=\sum_i\mu_i\mu_i^* .
$$

部分迹沿外侧系数 $A$，不除以 $\dim A$。记 $\varepsilon_i=\iota_i^*$，令 $X_{ij}=\varepsilon_i\iota_j-\delta_{ij} I/2$。由[四阶展开](KOSZUL.md)中逐项的反交换恒等式，

$$
\begin{aligned}
\tau(T)&=(\operatorname{tr}P^2+\operatorname{tr}Q^2)/4\le h/2,\\
Z&=\sum_{i,j}B_{ij}X_{ij}+U,\qquad
B_{ij}=\operatorname{tr}(\mu_i^*\mu_j P),\\
U&=\sum_{i,j,k,l}\operatorname{tr}(\mu_i^*\mu_j\mu_k^*\mu_l)
\,\varepsilon_i\wedge\iota_j\wedge\varepsilon_k\wedge\iota_l .
\end{aligned}
$$

这些展开本身不要求切片的范数相等。外积表示除以阶乘的反对称化。相对于 $\tau$，二次与四次项正交，$X_{ij}$ 两两正交且平方范数为 $1/4$。由 $0\le B\le\operatorname{diag}(\alpha_i)\le I$，二次项的平方范数为 $\operatorname{tr}(B^2)/4\le h/4$。同一四次外积至多来自四个非零排列，每个非零外积的平方范数为 $1/16$。切片的 Gram 矩阵不超过单位阵，故

$$
\tau(U^*U)
\le \frac14\sum_{j,k,l}\|\mu_j\mu_k^*\mu_l\|_{\rm HS}^2
=\frac14\sum_k\operatorname{tr}(\mu_k P\mu_k^* Q)\le h/4 .
$$

综上 $\tau(Z^2)\le h/2$。

### 6.2　把矩估计化到独立随机符号

取 $2r$ 个 Clifford 生成元 $\varepsilon_i+\iota_i$、$\mathrm i(\varepsilon_i-\iota_i)$。其平方为 1，不同生成元反交换，故按固定顺序相乘的单项式 $\Gamma_S$ 对 $\tau$ 正交归一。写 $Z=\sum_{|S|\le4} z_S\Gamma_S$，取独立公平符号 $\xi_i$，置

$$
g(\xi)=\sum_S |z_S|\prod_{i\in S}\xi_i .
$$

对任意整数 $p\ge1$，展开 $\tau(Z^{2p})$ 后，只有每个指标均出现偶数次的项有贡献，且每项中算子乘积的归一化迹绝对值至多 1。逐项取绝对值即得 $\tau(Z^{2p})\le\mathbb E g^{2p}$。

为完整起见，对次数至多 $j$ 的实多线性多项式 $g$，有 $\|g\|_{2p}\le(2p-1)^{j/2}\|g\|_2$。对变量数作归纳。写 $g=a+\xi b$，$\xi$ 为最后一个符号。由 $\binom{2p}{2i}\le\binom pi(2p-1)^i$，对 $\xi$ 平均得

$$
\mathbb E_\xi(a+\xi b)^{2p}\le(a^2+(2p-1)b^2)^p.
$$

二项式系数的比较可将两边除以 $\binom pi$，左边成为 $\prod_{k=0}^{i-1}(2p-2k-1)/(2k+1)$。再对其余变量用 $L^p$ 三角不等式，得 $\|g\|_{2p}^2\le\|a\|_{2p}^2+(2p-1)\|b\|_{2p}^2$。对 $a,b$ 分别用次数 $j,j-1$ 的归纳假设即证，常数情形直接成立。于是

$$
\tau(Z^{2p})^{1/(2p)}\le(2p-1)^2\sqrt{h/2}.
$$

### 6.3　代回秩估计

沿用第 3 节的 $F,C_F,\beta$，设 $f>0$。记 $\Pi_F$ 为内侧 $N$ 份外代数上投到 $F$ 的正交投影。先投影目标只会使正算子 $C_F^*C_F$ 在半正定序下变小，从而其平方迹不增。源上的正交压缩满足 $(\Pi H\Pi)^2\le\Pi H^2\Pi$，于是

$$
\begin{aligned}
\operatorname{tr}((C_F^*C_F)^2)
&\le\operatorname{tr}\big(\Pi_F(I_N\otimes T)\big)\\
&\le 2^rf\left(\frac h2+(N/f)^{1/(2p)}(2p-1)^2\sqrt{h/2}\right).
\end{aligned}
$$

第二步在 $I_N\otimes Z$ 的特征基上对 $\Pi_F$ 的对角元用 Hölder 不等式，这些元在 $[0,1]$ 内且和为 $2^rf$。由 (4) 和 Cauchy 不等式，计入对偶两列并用 $h\ge d/3$，可将 (3) 中的 $H_p$ 换为

$$
\boxed{\displaystyle
\widetilde H_p=
\frac{2df\beta^2/3}{1/2+(N/f)^{1/(2p)}(2p-1)^2\sqrt{3/(2d)}} .}
$$

若存在满足 (8) 的无限反例子列，仍有 $2m+s\ge1$。在 $f\ge r^{-2}$ 的项上取 $p=\lceil\log r\rceil$。此时 $N/f$ 至多多项式增长，$\beta\to1/2$，分母第二项为 $O((\log r)^2/\sqrt d)=o(1)$。因此反例必须满足 $f=O((2m+s)/d)=o((r\log r)^{-1/2})$。其余项已有 $f<r^{-2}$。这正是第 5.1 节所需的小量，其后证明逐步适用，得到加强的渐近推论。
