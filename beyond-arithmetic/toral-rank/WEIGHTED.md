# 给陈类方向加权的切片秩与十维统一下界

设 $T^r\to X\to B$ 是主丛，底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。写 $b_i$ 为有理 Betti 数，$b$ 为其总和。令

$$
n=b_2(B),\qquad h=2b_3(B)+b_5(B)=\dim H^{\rm odd}(B;\mathbb Q).
$$

更强的[张量放大证明](AMPLIFICATION.md)只需本文第 2 节的缩放论证。以下给出一条独立的幂次估计。

**定理（工作稿）。** 沿任意 $n\to\infty$ 的这类主丛序列，若 $h=O(n^{0.48})$，则

$$
\boxed{\displaystyle
n^{0.52}\left(\frac{b(X)}{2^r}-1\right)\longrightarrow+\infty .}
$$

特别地，存在绝对常数 $n_0$，使得若 $n\ge n_0$、$h\le n^{0.48}$，则 $b(X)>(1+n^{-0.52})2^r$。不要求陈类独立，也不限制 $r$ 或第四次上同调维数。证明没有给出有效的 $n_0$。

更一般地，令 $t_*=1/(1+\lambda_*)$，其中 $\lambda_*>1$ 是 $2\lambda^5-6\lambda^3+3\lambda^2-2\lambda-1=0$ 的唯一此类根。置

$$
H(t)=-t\log t-(1-t)\log(1-t),\qquad
\gamma_{\rm w}=\frac{H(t_*)}{2\log 2}=0.480389\ldots .
$$

对每个固定的 $0\le\gamma<\gamma_{\rm w}$，若 $h=O(n^\gamma)$，则定理中的 $0.52$ 可换成 $1-\gamma$。所有对数均为自然对数。这里不主张端点可取。

[前一版幂次估计](POWER.md)在切片秩较小时，需要先找 $J$ 个二次类，再把它们与一组陈类的乘积加入一个小维数空间。若两组各有 $n^a$ 和 $n^{2a}$ 个向量，这一步的代价可达 $n^{3a}$。本篇先对陈类方向降权，把它们的收缩同时用于第二至第五列。这样可以利用第二次上同调乘法的对称性，把两组向量的个数都控制在 $O(n^a)$，从而只需 $n^{2a}$ 量级的余量。

## 1　归约和参数

反设存在子列和常数 $C>0$ 使 $b(X)/2^r\le1+C n^{\gamma-1}$。按[补齐陈类](JOINT.md)及[前稿第 1 节](POWER.md)，可以换到 $r=n$、陈类构成 $W=R^2$ 的基的情形，$R=H^*(B;\mathbb R)$。在换过的丛上记
$N=2^n$，$b_X=b(X)/N$，$(m,\ell,s)=(b_3,b_4,b_5)(B)$。由前稿同节的估计，

$$
\ell\le3n+o(n),\qquad b_X=1+o(1),\qquad
\operatorname{rank}d_2(Y)=O(n^\gamma N),\qquad
Y=(X\times X)/T^n_{\rm diag}\to B.\tag{1}
$$

这里 $d_2(Y)$ 是伴随丛的第二页微分。最后一个上界允许 $b_X>1$。

取 $0<t<t_*$、$c>1/\log 2$、$a>\gamma$ 使

$$
\max(2a,1/2)<1-c(\log 2-H(t)),\qquad z=(a+\gamma)/2.\tag{2}
$$

存在性由 $\gamma<\gamma_{\rm w}$ 得到。当 $\gamma=0.48$，可取 $t=0.3838$、$c=1.444$、$a=0.4801$。记

$$
d=\min_{P,K\subseteq W}(\operatorname{codim}_W P+\operatorname{codim}_W K+\dim PK).
$$

若 $d\ge n^{2z}$，直接用[前稿第 2 节](POWER.md)得到矛盾。该节只要求 $z>\gamma$、$2z<1$，其中的矩阵列数在这里取 $\lceil n^{(z+\gamma)/2}\rceil$。以下设 $d<n^{2z}$。取实现 $d$ 的 $P_0,K_0$，置 $I_0=P_0K_0$。

## 2　只在 $P_0$ 上加权

写 $\lambda=n^{-a}$。考虑乘法 $\mu:P_0\otimes W\to R^4$ 的加权切片秩

$$
d_\lambda=\min_{U\subseteq P_0,\ K\subseteq W}
\big(\lambda\operatorname{codim}_{P_0} U+\operatorname{codim}_W K+\dim UK\big).
$$

本节和下两节证明

$$
d_\lambda<n^z \quad\text{对充分大的 }n\text{ 成立}.\tag{3}
$$

**加权缩放。** 可以独立选取 $P_0,W,R^4$ 的基，使得对 $P_0$ 的基 $e_i$，记 $\mu_i$ 为乘 $e_i$ 的矩阵，有

$$
\begin{gathered}
\operatorname{tr}(\mu_i^*\mu_j)=\alpha_i\mathbf1_{i=j},\qquad
0\le\alpha_i\le\lambda,\qquad \sigma=\sum_i\alpha_i\ge d_\lambda/3,\\
\sum_i\mu_i^*\mu_i\le I,\qquad \sum_i\mu_i\mu_i^*\le I .
\end{gathered}\tag{4}
$$

给出[三因子缩放](TRACES.md)的加权证明。在 $P_0^*\otimes W^*\otimes R^4$ 中写出张量 $T$，各因子暂取欧氏度量。设 $w_1=\lambda$、$w_2=w_3=1$。对每个 $\eta>0$ 在三个正定对称收缩 $S_i$ 上极小化

$$
\|(S_1\otimes S_2\otimes S_3)T\|^2-2\eta\sum_{i=1}^3 w_i\log\det S_i .
$$

奇异边界处目标趋于无穷，故有极小点。由极分解，允许任意可逆收缩并在行列式上取绝对值，极小值相同。记变换后的张量为 $T'$，沿第 $i$ 因子展开的行 Gram 矩阵为 $G_i$。对任意单位向量 $v$，在这一因子再左乘 $\exp(-u vv^*)$，$u\ge0$。右导数为 $2(\eta w_i-v^*G_i v)$，故 $G_i\le\eta w_iI$。在 $S_i$ 的小于 1 的特征空间之和 $L_i$ 中，微小的负 $u$ 也可行，故该空间上取等。

固定 $n$，取 $\eta$ 充分小，有 $\sum_i w_i\dim L_i\ge d_\lambda$。否则对趋于零的 $\eta$ 取一列反例使三个 $L_i$ 的维数固定且子空间均收敛。在 $\bigotimes_i L_i^\perp$ 上 $T$ 与 $T'$ 的投影相同，$\|T'\|^2=\operatorname{tr}G_1\to0$。极限给出 $T$ 在三个子空间的乘积上为零，且其加权余维之和小于 $d_\lambda$。这里用度量识别对偶。第三个子空间必须消去前两个子空间的乘积，矛盾。于是 $3\|T'\|^2=\sum\operatorname{tr}G_i\ge\eta d_\lambda$。除以 $\sqrt\eta$ 后对第一因子正交对角化，即得 (4)。

## 3　投影掉前五列边界的损失

使用[有限维模型](HIGHSLICE.md)第 2 节的 $(R\otimes\Lambda W,D)$。在原丛的第二页上以 $Z_p/B_p$ 表示第 $p$ 列的永久循环模永久边界，各外次数取直和。对 $W$ 任取以 $P_0$ 的一组基开头的基，赋予标准内积。内侧各 $R^p$ 的系数度量任取。写 $F_p=Z_p\cap B_p^\perp$，$\Pi_S$ 为正交投影，令

$$
F=\bigoplus_{p=2}^5 F_p,\quad f=\dim F/N,\quad
N_0=\sum_{i\le\dim P_0}\iota_i^*\iota_i,\quad
A_0(S)=N^{-1}\operatorname{tr}\big(\Pi_S(N_0-\dim P_0/2)\big).
$$

$\iota_i$ 在每个外幂上为第 $i$ 个坐标收缩。由永久页的对偶，$2f=b_X-2/N+\dim F_5/N$，故由 (1) 得$1/2-o(1)\le f\le1+o(1)$。所有 $Z_p,B_p$ 均对收缩封闭。由[投影损失公式](LOWSLICE.md)式 (5)，若 $S$ 对收缩封闭，则

$$
\sum_{i\le\dim P_0}\|\Pi_S\iota_i(1-\Pi_S)\|_{\rm HS}^2=-2N A_0(S).\tag{5}
$$

我们证明下式对任意上述度量都成立，

$$
-\sum_{p=2}^5 A_0(B_p)\le 1+d+2s.\tag{6}
$$

$B_3=0$。$B_2$ 是零列出射的像。该出射的每个非零矩阵元至多去掉一个 $P_0$ 指标，秩至多为 $N$。以下的子式论证给出 $-A_0(B_2)\le1$。

为同时处理第四、五列，考虑

$$
S=\begin{pmatrix}T&0\\ X_3&U_2\end{pmatrix}:
(R^2\oplus R^3)\otimes\Lambda W\to(R^4\oplus R^5)\otimes\Lambda W ,
$$

其中 $T,U_2$ 分别取 $D_2$ 在第二、三列的部分，$X_3$ 是 $D_3$ 在第二列的部分。这里 $D_i$ 指模型中升底次数 $i$ 的分量。$\operatorname{im}S$ 在第四列的投影是 $B_4$，与第五列的交是 $B_5$。事实上第四列入射只有 $T$。第五列除 $U_2$ 外还有 $X_3$ 在 $\ker T$ 上的像，这正是交的条件。零列在模型上只有到第二列的分量，第一列为空。又 $\ker S$ 对每个收缩封闭，因为总收缩与 $D$ 反交换且保持底次数。在底次数混合的空间中收缩带有 $(-1)^p$ 符号，它不改变 $N_0$ 和 (5)。

在源第二列和靶第四列分别选正交归一基适配 $K_0,I_0$。每行、每列标上外幂单项式所含的 $P_0$ 指标数。对任一满秩非零子式，取行列式展开中的一个非零项。通向第四列的矩阵元若降低标号，则源列必来自 $K_0^\perp$ 或靶行属于 $I_0$，每次降幅为 1。通向第五列的每一行至多降 2。故所选列标号之和减所选行标号之和至多为

$$
(\operatorname{codim}K_0+\dim I_0+2s)N\le(d+2s)N .
$$

按[满秩子式的投影计算](LOWSLICE.md)第 3 节，对 $(\ker S)^\perp$ 的正交归一列基，按最大阶子式绝对值平方选坐标，作为 $S$ 的列组。同样分别从 $B_4,B_5$ 选行组再合并，三次选择独立。所得子式必非零。确实，所选列的像构成 $\operatorname{im}S$ 的基，且若该像中的向量在所选行上均为零，则先由第四列所选行知其第四次分量为零，再由第五列所选行知其第五次分量为零。

每一坐标被选的概率是相应正交投影的对角元，这是 Cauchy–Binet 公式的直接推论。列组和行组大小相同，故可将标号中心化。对上面的降幅取平均并除以 $N$ 得

$$
A_0((\ker S)^\perp)-A_0(B_4)-A_0(B_5)\le d+2s .
$$

第一项等于 $-A_0(\ker S)\ge0$。对零列出射用同样的论证，此时只有一组靶行，得到前述 $-A_0(B_2)\le1$。这就证明了 (6)。

## 4　加权切片秩较大时的矛盾

若 (3) 不成立，在 $d_\lambda\ge n^z$ 的子列上用 (4)，故 $\sigma\ge n^z/3$。对 $Y$ 的第二页，在纤维 $X$ 的上同调上用原丛的底次数过滤。由[伴随丛微分公式](MODULES.md)及[收缩的伴随分次](FRONTIER.md)，在外侧底次数 $2\to4$、内侧永久列 $2,3,4,5$ 上，诱导映射为

$$
C_F=\sum_{i=1}^n\mu_i\otimes(\Pi_F\iota_i|_F).
$$

内侧底次数的符号可在各直和项的源上吸收，外侧底次数固定。实际微分的秩至少为这个伴随分次块的秩。这里外侧的源、靶用 (4) 中各自的基。内侧外代数基的前 $\dim P_0$ 个向量取为 (4) 的 $e_i$，再任取一组补向量。表示陈类张量 $\sum_i e_i\otimes e_i^*$ 时，改变 $W$ 的基也相应改变收缩的对偶基。这是实向量空间上的计算，不需要整自同构。

将补向量同时乘足够小的正数，使相应的外侧乘法矩阵满足

$$
\sum_{i>\dim P_0}\|\mu_i\|_{\rm HS}\le n^{-2}.
$$

以改过的基为正交归一基，按第 3 节重新取代表。所有坐标收缩的算子范数均至多为 1。记 $C_{F,0}$ 只取 $P_0$ 中的项，则
$\|C_F-C_{F,0}\|_{\rm HS}\le n^{-2}\sqrt{\dim F}$。以下估计对这些代表一致，无需令子空间本身收敛。

### 4.1　压缩后的平方和

切片在 Hilbert–Schmidt 内积下正交。收缩把 $F_p$ 送入 $Z_p$，故投影损失仅来自 $B_p$。由 (4) 至 (6)，

$$
\|C_{F,0}\|_{\rm HS}^2\ge
\operatorname{tr}\left(\Pi_F\sum_{i\le\dim P_0}\alpha_i\iota_i^*\iota_i\right)
-2\lambda(1+d+2s)N.\tag{7}
$$

在 $M=n+m+\ell+s=O(n)$ 份外代数上，括号中投影前的算子在指标集 $S$ 上取特征值 $\sum_{i\in S}\alpha_i$，其中补方向的 $\alpha_i$ 置零。将 $\Pi_F$ 在单项式基上的对角元除以 $\dim F$ 后按 $S$ 合并，得到概率 $p_S\le M/(N f)$。记上述特征值在这个概率下的均值为 $\overline\sigma$。任取 $u>0$，由凸性和 $\cosh x\le\exp(x^2/2)$，

$$
e^{u(\sigma/2-\overline\sigma)}
\le \frac Mf\prod_i\cosh(u\alpha_i/2)
\le\frac Mf e^{u^2\sigma/8}.
$$

最后用了 $\sum_i\alpha_i^2\le\sigma$。优化得
$\overline\sigma\ge\sigma/2-\sqrt{\sigma\log(M/f)/2}=(1/2-o(1))\sigma$，其中等号描述所给下界。又

$$
\lambda(1+d+2s)=O(n^{2z-a}+1)=O(n^\gamma)=o(\sigma).
$$

因 $f\ge1/2-o(1)$，(7) 及补方向的估计给出

$$
\|C_F\|_{\rm HS}^2\ge(1/2-o(1))\sigma fN.\tag{8}
$$

### 4.2　高次矩和秩

在全部 $n$ 个方向上，两种矩阵平方和都至多为 $2I$，且所有切片的平方范数之和至多为 $2\sigma$。故对 $\mu_i/\sqrt2$ 用[收缩高次矩估计](TRACES.md)式 (2)，对任意整数 $p\ge2$ 有

$$
\operatorname{tr}((C_F^* C_F)^p)\le
M 2^p N\sigma(2p-1)!! .
$$

该估计的证明只用两种平方和上界及总质量，允许切片不正交。这里 $M$ 来自内侧系数的直和重数，限制源及正交投影目标不会增加奇异值。

对非零奇异值的平方用 Hölder 不等式。取 $p=\lceil\log n\rceil$，由 (8)、$f\ge1/2-o(1)$、$(2p-1)!!\le (2p)^p$，

$$
\operatorname{rank} C_F
\ge\frac{\|C_F\|_{\rm HS}^{2p/(p-1)}}
{\operatorname{tr}((C_F^* C_F)^p)^{1/(p-1)}}
\gg \frac{\sigma N}{\log n}.
$$

因 $\sigma\ge n^z/3$ 且 $z>\gamma$，这与 (1) 矛盾，证明了 (3)。

## 5　交换两个二次因子后只需 $n^{2a}$ 的代价

由 (3)，存在 $U\subseteq P_0$、$K\subseteq W$ 满足

$$
\operatorname{codim}_W U\le d+\lambda^{-1}n^z=O(n^{a+z}),
\qquad \operatorname{codim}_W K\le n^z,\qquad
\dim UK\le n^z .
$$

这时使用 $W=R^2$ 和杯积交换律。把 $K$ 用作[最大秩点分解](ACTIVE.md)第 2 节的第一因子子空间，把 $U$ 用作第二因子子空间。取 $J=\lceil n^z\rceil$，从 $U$ 中选 $J$ 个向量 $y_1,\ldots,y_J$，使
$\mathbb R^J\otimes(W/K)\to R^4/(UK)$，$\epsilon_i\otimes\bar w\mapsto y_iw\bmod UK$
的秩最大。记像在 $R^4$ 中的原像为 $I$。按该节论证，取核中所有向量的全部 $W/K$ 分量张成的子空间，记其在 $W$ 中的原像为 $P$。则

$$
PU\subseteq I,\qquad
\delta:=\operatorname{codim}_W U+\dim I
\le \operatorname{codim}_W U+\dim UK+J\operatorname{codim}_W K
=O(n^{a+z}).\tag{9}
$$

具体地，在最大秩点只扰动第 $i$ 个向量，扰动得到的线性映射把原核送入原像，故有包含关系。另一方面，$\mathbb R^J\otimes(W/K)\to\mathbb R^J\otimes(W/P)$ 的核包含所取最大秩映射的核。这就给出了[前稿第 3 节](POWER.md)所需的 $J$ 份收缩。

置 $q=\lceil c\log n\rceil$。若 $\operatorname{codim}P\ge q$，前稿第 3 节的复制论证直接给出矛盾。这里只需 $z>\gamma$、$c\log 2>1$、(1) 以及上述分解。故 $\operatorname{codim}P<q$。在 $P$ 中取余维相对于 $W$ 恰为 $q$ 的子空间 $P'$，选择补空间 $U'$，用 $U'$ 的 $q$ 个方向构造实 Hirsch 复形。记其上同调总维数除以 $2^q$ 为 $b_{U'}$。

由 $P'U\subset I$ 和 (9)，[极端子式估计](MINORS.md)给出

$$
b_{U'}=O(1+\delta+h+\sqrt{n\log n})
=O(n^{a+z}+\sqrt{n\log n}).
$$

同时[前稿式 (5)](POWER.md)只用了完整丛的 $\ell\le3n+o(n)$、$h=o(n)$ 和 $0<t<t_*$，给出

$$
b_{U'}\gg_t \frac{n^{1-c(\log 2-H(t))}}{(\log n)^{3/2}} .
$$

因 $a+z<2a$，由 (2) 两式矛盾。至此所有分支均已排除，定理得证。

[复算程序](weighted_check.py) 验证指数选择，并在低维有理矩阵上检验 (5) 至 (7) 中的投影估计。有限算例不验证一般缩放与拓扑归约。
