# 从单纤维的 Hilbert 函数得到与二形式维数无关的二次界

*证明草稿。承接 [Picoco 短证](picoco-short.md) 和 [统一二次界](uniform-quadratic.md)，结合 [两次线性截断](q14.md)。本文允许源三维簇与承载截面的三维簇不同。主要需复核第 3 节的两个截断和第 4 节的次数下降。*

## 1　结论

固定复光滑射影整三维簇 $Y,X$，$H$ 很充足，给出 $X\subset\mathbf P^n$。取任意光滑截面 $i:S\hookrightarrow X$，$S\in|mH|$。对双支配整三维簇 $\Gamma\subset Y\times S$ 写 $d=\deg(\Gamma/Y)$。在 $\operatorname{Hom}_{\mathbf C}(H^{2,0}(S),H^{2,0}(Y))$ 中取加法子群

$$
\mathcal L_S=\left\{Z^*i_*:\ Z\in\mathrm{CH}^2(Y\times X)\right\}.
$$

这里用**整系数**，允许负号，$Z^*$ 将 $H^{3,1}(X)$ 送到 $H^{2,0}(Y)$。设 $\delta\ge2$ 为整数。假设 $X$ 中次数小于 $\delta$ 的整曲面只有有限多个。也允许一个都没有。

**命题。** 对 $m\to\infty$ 的任意截面和对应序列，

$$
\Gamma^*\notin\mathcal L_S
\quad\Longrightarrow\quad
\liminf_{m\to\infty}\frac{d}{m^2}\ \ge\
\alpha_\delta^2,\qquad \alpha_\delta=\frac{\delta+\sqrt{2\delta(\delta+1)}}{2(\delta+2)} .
\tag{U}
$$

左边的条件对序列中的每项都要求。特别适用于 $\Gamma^*$ 在 Gysin 核上非零的情形。等价地，对每个固定 $c<\alpha_\delta^2$，充分大 $m$ 时 $d\le cm^2$ 的作用都来自某个整系数 $Z$。两边都是有理 Hodge 映射，故相等也成立于二阶有理上同调模除子类。确实，差的像为有理 $(1,1)$ 型。

当 $X=Y$，可统一取 $\delta=3$，得到 **$(33+12\sqrt6)/100\simeq0.62394$**。若 $h^{2,0}(X)=0$ 则无待证对象。否则 $X$ 不能由平面或整二次曲面扫过。若有无穷多个，次数有界的 Chow 参数空间中有一个正维整族，取其中一条非恒定参数曲线。不同曲面的并稠密，经过有限基变换，其一般纤维有理，因为整二次曲面是三维射影空间中的光滑二次曲面或二次锥，在几何泛点上都可有理参数化。于是某条光滑射影曲线与 $\mathbf P^2$ 的乘积支配 $X$，与非零全纯二形式矛盾。这里用到非退化整簇的次数至少是余维加一，也可直接一般线性截断到曲线验证。

[统一二次界](uniform-quadratic.md) 给出首项常数 $1/4$ 和实际子簇的唯一性，本篇只给出整系数作用的因子分解。允许截面特殊，不用截面单值群。

## 2　以次线性次数消去迹

反设有违反 (U) 的序列。对每个截面，换成作用不在 $\mathcal L_S$ 中的最小次数对应。再取子列使
$d/m^2\to x<\alpha_\delta^2$。
以下的 $O$ 常数可依赖固定的 $X,Y,H$。取固定 $a\ge3$ 使 $K_X+aH$ 全局生成。

第一因子几何泛点上的 $P$ 为 $d$ 个不同点，在 $\mathbf C(Y)$ 上共轭传递。我们先证存在

$$
l=m-O(m^{2/3}),\qquad P\text{ 满足 }\mathrm{CB}(l).
\tag{3}
$$

如[统一二次界 §2](uniform-quadratic.md) 和[曲线族篇 §3](slope.md)，在 $Y$ 的一般点用一般二向量评价 $\Gamma^*$，得到 $H^0(S,K_S)$ 上的泛函。它是该纤维各点评价的全非零加权和，因为各局部支的微分一般有秩二。这些泛函的张成维数 $r\le h^{2,0}(Y)$。固定 $r$ 个一般取值为基，再取一组独立变化的纤维，其泛函是前 $r$ 个的线性组合。故对在固定的 $rd$ 个点上消失的典范截面，变化纤维自身有全非零评价关系。$r=0$ 直接成立。

取 $b=O(m^{2/3})$ 使 $X$ 的齐次坐标环第 $b$ 次的维数大于 $rd$，这是固定三维簇的 Hilbert 多项式给出的。可取一个 $b$ 次式在固定点上消失，在 $X$ 上不恒零。因 $b<m$，它不含整个 $S$。变化纤维的一般点集与其零集无交，理由是第二投影占优而第一投影泛有限。乘上这个式子和 $K_X+aH$ 的一个适当截面，由伴随公式得 (3)，取 $l=m-a-b$。$r=0$ 可取 $b=0$。

写 $h_i=h_P(i)$，$a_i=h_i-h_{i-1}$，$h_{-1}=0$，$j=\lfloor l/2\rfloor$。在互异点上，评价像的零化空间可取全非零权重，不同次数的乘积给出正交配对，见[曲线族篇](slope.md)。因此有

$$
2h_j\le d,\qquad a_{l+1}>0 .
\tag{4}
$$

## 3　找出开始单调的位置

在几何泛点的代数闭域上计算。令 $s$ 为使得 $X$ 上所有通过 $P$ 的 $s$ 次式的公共零集维数至多一的最小非负整数。对 $0\le i<s$，$I_P(i)$ 的每个式子在同一个整曲面 $W\subset X$ 上消失。取 $s-1$ 次基集中的一个曲面，低次式可乘到 $s-1$ 次即知。

若 $\deg W\ge\delta$，一般投到 $\mathbf P^3$ 的像是同次数的整超曲面，所以

$$
h_i\ge h_W(i)\ge \binom{i+3}3-\binom{i+3-\delta}3
=\frac{\delta}2 i^2+O_\delta(i+1).
\tag{5}
$$

上标不足三的二项式取零。投影的一般一对一性也可从异点对的四维参数空间看出，给定一对的像重合施加三个条件，故重合对一般至多一维。

若 $\deg W<\delta$，它属于固定有限表，扩域不产生新成员，因有界次数的约化整曲面由有限型 Chow 空间参数化。取固定 $w$ 次式 $F$ 消去它，且在 $X$ 上不恒零。对充分大 $m$，$F$ 不含 $S$，故避开 $P$。乘 $F$ 将 $P$ 的 $i-w$ 次评价空间单射到 $i$ 次评价空间，像在到 $W$ 的限制映射的核中。该限制映射良定，因为 $I_P(i)\subset I_W(i)$。所以

$$
h_i\ge h_{i-w}+h_W(i)\ge h_{i-w}+\binom{i+2}2\quad(w\le i<s).
$$

迭代得 $s=O(d^{1/3}+1)=o(m)$。由 (4)、(5)，$s/m$ 有界，且任意极限 $\sigma$ 均严格小于 $1/2$。否则在 $\min(j,s-1)$ 应用 (5) 得 $x\ge\delta/4$，而 $\delta/4>\alpha_\delta^2$ 对 $\delta\ge2$ 成立。取子列固定 $\sigma$，于是

$$
\liminf h_{s-1}/m^2\ \ge\ \delta\sigma^2/2.
\tag{6}
$$

另取通过 $P$ 而不包含 $X$ 的最低次数式 $f$，次数 $v=O(d^{1/3}+1)\le s$。由 $s$ 的定义，可选一个通过 $P$ 的 $s$ 次式 $g$，不含 $X\cap(f=0)$ 中任何曲面分量。于是在 $X$ 上 $f,g$ 的公共零集至多一维。取两个一般线性式 $u,z$，其在 $X$ 上的交为光滑曲线 $R_0$，避开该公共零集。在其上有满射
$\mathcal O_{R_0}(k-v)\oplus\mathcal O_{R_0}(k-s)\to\mathcal O_{R_0}(k)$，
核为 $\mathcal O_{R_0}(k-v-s)$。取固定且足够大的 $C$，$k\ge n_0=s+v+C$ 时，核的 $H^1$ 为零，且系数截面可从环境提升。$I_{R_0}(k)=(I_X,u,z)_k$ 也在此范围成立。这些统一常数来自固定嵌入的一般二重线性截面，或在两线性式的参数泛点上取正则性界再扩域。增大 $C$ 使之也超过 $I_X$ 的生成次数。于是

$$
(R/(I_P,u,z))_k=0\quad(k\ge n_0),\qquad
n_0/m\to\sigma .
\tag{7}
$$

这里 $R$ 是环境多项式环。在模 $u$ 的商中乘 $z$ 满射，故 $a_i$ 从 $n_0$ 起非增。

## 4　什么样的相等会降低次数

设 $q\ge n_0$ 且 $a_q=a_{q+1}=e>0$。则有一条包含 $P$ 的约化曲线 $D\subset X$，总次数 $e'\le e$，分量共轭传递。这里不需要 $e\le q$。

为便于核查，记 $J=(I_P)_{\le q}$ 表示由这些部分生成的理想，$B=R/(J,u)$。由 (7) 和标准分次性，$zB_{i-1}=B_i$ 对 $i\ge q$ 成立，且 $z:B_q\to B_{q+1}$ 是同构。为每个变量定义 $zT_i(v)=x_iv$，$v\in B_q$。写 $v=zw$ 时 $T_i(v)=x_iw$，所以 $zT_iT_j(v)=x_ix_jw$，算子交换。对 $r\ge0$，将次数 $q$ 的单项式 $v$ 乘次数 $r$ 的单项式 $F$ 送到 $F(T)v$。交换两个因子在拆分中的位置不改变结果，因为 $x_i v=x_j v'$ 蕴含 $T_i v=T_j v'$。所有关系由不超过 $q$ 次的关系生成，先将关系补到 $q$ 次即可知映射良定。又 $z(T)=1$，故这是乘 $z^r$ 的左逆。于是 $\dim B_k=e$ 对 $k\ge q$ 成立。

如[概形篇 §3](picoco-schemes.md)，$\operatorname{Proj}(R/J)$ 一维、次数 $e$，且 $H^1(\mathcal I_{\operatorname{Proj}(R/J)}(q))=0$。此处 $e$ 可能大于 $q$，故补充说明超平面截面上的满射。在充分大次由 Serre 消没成立，再由乘 $z$ 的同构逐次降到 $q$，几何截面上 $z$ 避开有限支撑。若所有 $P$ 点均为孤立点，可在所有孤立部分取零，在其余开闭部分取一个一般线性式的 $q$ 次幂。提升后属于 $J_q$ 却不在全体上消失，矛盾。选经过一点的曲线分量及其所有共轭的约化并即得 $D$，$I_X$ 的生成次数保证 $D\subset X$。这也解释了 $q>l$ 时仍可使用此结论。

令

$$
E=\left\lfloor\frac{2d-1}{m}\right\rfloor.
$$

**不可能有 $1\le e\le E$ 的上述相等。** 否则 $D$ 下降取闭包得到整四维簇 $Z\subset Y\times X$，包含 $\Gamma$。若其第二投影像为 $S$，则分离分量后有扫过 $S$ 的曲线，令其一般成员 $C_1$ 的次数为 $w$。对几何泛分量，(7) 仍适用，因为它包含在 $X\cap(f=g=0)$ 中。其齐次坐标环的 Hilbert 函数一阶差分从 $n_0$ 起非增，最后等于 $w$。故对 $k$ 充分大有
$$
kw+1-p_a(C_1)\ge 1+(k-n_0+1)w,
$$
其中次数和算术亏格由平坦开集传到一般成员。因此 $p_a(C_1)\le(n_0-1)w$。在光滑曲面上移动给 $C_1^2\ge0$。由伴随
$$
(m-a)w\le K_S C_1\le 2p_a(C_1)-2\le 2(n_0-1)w-2 ,
$$
与 $n_0/m\to\sigma<1/2$ 矛盾。这个估计没有用 $w<m$。故第二投影像为 $X$。切第二因子的 $S$ 得有效循环，第一投影总次数 $me'<2d$。其中 $\Gamma$ 恰出现一次，每个其余双支配分量的次数严格小于 $d$，作用按极小性都在 $\mathcal L_S$ 内。第一投影不占优的分量在一般点无贡献，第二投影不占优的分量拉回二形式为零。切出的总作用为 $Z^*i_*$，相减得 $\Gamma^*\in\mathcal L_S$，矛盾。这里不需要各余项对应同一条曲线，也不需要先知道曲线唯一。

## 5　中项与尾和

若 $x=0$，则 $n_0=o(m)$，$E=o(m)$。若 $a_j\le E$，因 (4) 和第 4 节，从 $j$ 到 $l+1$ 必须严格下降且保持正值，不可能。因此 $a_j\ge E+1\ge 2d/m$。由 (7) 得
$d\ge 2h_j\ge 2(j-n_0+1)2d/m=(2-o(1))d$，仍矛盾。

设 $x>0$。由 $j-n_0\sim(1/2-\sigma)m$ 和 (4)，可取子列使 $a_j/m\to y$ 有限。由 (6)、(7) 对任意 $0\le z_0\le y$，

$$
\frac{x}{2}\ \ge\ \liminf\frac{h_j}{m^2}
\ \ge\ \frac{\delta}2\sigma^2+(1/2-\sigma)z_0
\ \ge\ \frac{z_0}{2}-\frac{z_0^2}{2\delta}.
\tag{8}
$$

最后一步配方。若无穷多次 $a_j>E$，则沿子列有 $y\ge2x$。取 $z_0=2x$ 得 $x\ge2x-4x^2/\delta$，迫使 $x\ge\delta/4$，矛盾。因此可设 $a_j\le E$。所有后续正项严格下降直至零。由 $a_{l+1}>0$ 得 $1/2\le y\le 2x<\delta/2$。同时
$$
h_j\le d-h_j=\sum_{i>j}a_i\le a_j(a_j-1)/2 .
$$
将此前的两个上界与 (8) 的下界比较，得到
$$
\min(x,y^2)\ge y-y^2/\delta .
\tag{9}
$$
仅用 (9) 已有 $y\ge\delta/(\delta+1)$，再用 $y-y^2/\delta$ 单调得 $x\ge (\delta/(\delta+1))^2$。下面利用中项左侧的严格下降改善它。

**从中间向前逐项计数。** 从 $a_j$ 倒推，(7) 与第 4 节给
$$
a_i\ge\min(E+1,a_j+j-i)\qquad(n_0\le i\le j).
$$
未达到 $E+1$ 时，每向前走一步至少加一，达到后至少保持此值。由 (6) 和黎曼和，置 $w=y+1/2$，有
$$
\min(x,y^2)\ge \delta\sigma^2+
 2\int_\sigma^{1/2}\min(2x,w-t)\,dt.
\tag{10}
$$
把右边看作 $\sigma$ 的函数。由 (9)，
$$
2x-\frac{\delta w}{\delta+1}\ge
2y-\frac{2y^2}{\delta}-\frac{\delta w}{\delta+1}
=\frac{2}{\delta}\left(\frac{\delta}{2}-y\right)
\left(y-\frac{\delta}{2(\delta+1)}\right)\ge0 .
$$
故在 $\sigma_*=w/(\delta+1)\in[0,1/2]$ 处，积分内的较小值为 $w-\sigma_*=\delta\sigma_*$。右边对 $\sigma$ 的导数为 $2\delta\sigma-2\min(2x,w-\sigma)$，严格递增，故最小值恰在此点。积分得到
$$
\min(x,y^2)\ge F_\delta(y):= y+\tfrac14-\frac{(y+1/2)^2}{\delta+1}.
\tag{11}
$$
由 $y^2\ge F_\delta(y)$ 有
$(\delta+2)y^2-\delta y-\delta/4\ge0$，即 $y\ge\alpha_\delta$。这个二次多项式在 $\sqrt\delta/2$ 的值为 $\delta(\sqrt\delta-1)^2/4>0$，也核实了前面使用的 $\alpha_\delta^2<\delta/4$。$F_\delta$ 在 $[0,\delta/2]$ 上非减，故
$$
x\ge F_\delta(y)\ge F_\delta(\alpha_\delta)=\alpha_\delta^2.
$$
矛盾，(U) 得证。$\square$

## 6　两个应用

1. 对[割线三维簇](spectrum.md) 的 $n=100$ 例子，固定 $c<\alpha_3^2$，充分大 $m$ 时该篇第 2 节的 (R3) 对任意光滑截面、所有 $d\le cm^2$ 成立。因 $1188m$ 最终落入此范围，该篇的非零最小算子范数 $588m$ 和等号刚性延伸到这一范围。这里仍依赖该篇关于构造及整格的计算。
2. 对[四次 K3 标点三维簇](geometry.md) 的 $H=2A-\epsilon$，可取 $\delta=100$，得 $\alpha_{100}^2\simeq1.40872$。曲面次数和这一界对应的整倍数见[算术与对应篇](zheng-transfer.md)。对第二个模型，[显式起点篇](gysin-effective.md) 另给出 $m\ge110$、$d\le m^2$ 的有限版本。
