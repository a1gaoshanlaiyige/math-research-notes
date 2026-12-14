# 用互不相交的外幂单项式控制第四、五列

设 $T^r\to X\to B$ 为主丛，$B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。假设陈类有理线性无关，记 $R=H^*(B;\mathbb R)$，$W\subset R^2$ 为陈类张成空间，置

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad o=2m+s,\qquad N=2^r.
$$

记 $d$ 为全部杯积 $\mu:W\otimes R\to R$ 的实切片秩，即

$$
d=\min_{P\subset W,\ K\subset R}
\big(\operatorname{codim}_W P+\operatorname{codim}_R K+\dim(PK)\big).
$$

限制到 $W\otimes R^2\to R^4$ 后的切片秩至多为 $d$。

**定理（工作稿）。** 固定 $0<c\le1$ 及 $0<\eta<c/(4\log 2)$。沿 $r\to\infty$ 的丛序列，若 $n,\ell$ 至多按 $r$ 的多项式增长，且

$$
d\ge r^c,\qquad
o\le \left(\frac{c}{4\log 2}-\eta\right)\log r,
\tag{1}
$$

则充分大秩时 $b(X)=\dim H^*(X;\mathbb R)>2^r$。特别地，$d\ge r^{2/3}$、$o\le(\log r)/8$ 已经足够。本文均取自然对数。定理不要求 $\ell-n$ 小，亦不要求有 Lefschetz 元。没有给出统一的起始秩。

**核心。** 若下界失败，交换迹迫使伴随丛上一个由实际收缩算子组成的矩阵具有大核。选出条目线性无关的子矩阵，按行把收缩相乘，核中的每个分量都被许多互不相交的外幂单项式消去。这一步发生在上同调上。要把它转到外代数原空间上计数，须同时处理每行的边界原像。第 3 节说明为何只需付出低次永久格维数的一个多项式倍数。

## 1　选取条目独立的矩阵

一般地，给定实双线性映射 $\mu:W\otimes A\to B'$，切片秩 $d$ 如上定义。若

$$
d\ge 2kL+L ,
\tag{2}
$$

则存在 $a_1,\ldots,a_k\in A$ 和 $b_1,\ldots,b_L\in (B')^*$，使得

$$
\xi_{ij}:w\longmapsto b_i(\mu(w,a_j)),
\qquad 1\le i\le L,\quad 1\le j\le k
$$

是 $W^*$ 中线性无关的 $kL$ 个向量。

**证明。** 对 $b'\in (B')^*$ 记 $T_{b'}:A\to W^*$ 为对应的线性映射。先选 $b_1,\ldots,b_L$ 使每个非零组合的 $T$ 秩至少为 $kL$。

在 $T_{b'}$ 秩恰为 $u<kL$ 的点，秩不超过 $u$ 的子式方程的线性化要求

$$
T_{\dot b'}(\ker T_{b'})\subseteq\operatorname{im}T_{b'}.
$$

在秩 $u$ 的单位块外加一行一列，取子式一次项即可。该线性条件在 $(B')^*$ 中的余维至少为 $d-2u$。事实上，令 $K=\ker T_{b'}$，$P=(\operatorname{im}T_{b'})^\perp\subset W$，条件恰好是 $\dot b'$ 消去 $\mu(P,K)$，而 $\operatorname{codim}K=\operatorname{codim}P=u$。

让组合系数在 $\mathbb{RP}^{L-1}$ 中变化，在每个标准仿射片上归一化。固定系数时，组元到组合的映射满射。因此在组元和系数的乘积空间内，给定组合秩为 $u$ 的集合局部包含在余维至少 $d-2u$ 的光滑子流形中。这只须对独立的子式微分用隐函数定理。由 (2)，$d-2u>L-1$，将这些子流形投影到组元空间所得像测度为零（在可数个局部紧坐标块上用低维 Lipschitz 像的测度估计）。逐个 $u$ 排除后即可选取所需组元。

逐个选择 $a_j$，每次将 $W^*$ 模掉已有的至多 $(k-1)L$ 个形式。每个非零行组合在该商中的秩仍至少为 $L$。若对所有 $a\in A$，$L$ 个 $T_{b_i}(a)$ 在商中都线性相关，则以 $a$ 为参数、将组合系数送到该商的线性矩阵族最大秩小于 $L$。在最大秩点取非零核向量，由同一个子式论证，它所给的固定行组合在整个 $A$ 上像维数至多为 $L-1$，矛盾。

## 2　保留实际收缩的有限维模型

以下说明全部过滤和收缩所用的模型。我们需要在上同调上使用环面作用的一次系数，且要在链级同时解多组边界方程。

### 2.1　从主丛到带外代数作用的复形

可先把底替换为同伦等价的光滑流形。具体地，由有限 CW 复形的单纯逼近，取同伦等价的有限单纯复形 $K$，作为一个大单形的子复形。重心细分后 $K$ 是满子复形，取所有在 $K$ 的顶点上总重心坐标为正的点。把这些坐标重新归一化，其余坐标置零，沿直线同伦得到开邻域到 $K$ 的形变收缩。再取欧氏空间到大单形的最近点投影下的原像，沿线段先收缩到该开邻域。由此得到所需的开流形。把主丛拉回，借有限维复射影空间乘积中的分类映射作光滑逼近。沿同伦等价拉回时，总空间之间的自然映射等变，且由主丛谱序列比较诱导上同调同构。

取环面不变微分形式。平均算子给出到不变形式的投影，并在上同调上为恒等，故包含是拟同构。选择联络后，不变形式分解成水平基本形式与联络分量的外积，复形写为

$$
(\Omega(B)\otimes\Lambda W,\ d_B+\partial),\qquad
\partial=\sum_i c_i\iota_i.
$$

$c_i$ 是对应陈类 $e_i$ 的曲率代表，归一化使 $du_i=c_i$。下文 $\iota_\xi$ 表示总次数 $-1$ 的导子，消去底形式，在外幂上用 $\xi\in W^*$ 收缩。把底形式写在前面时，算子带底次数的分次符号。环面作用拉回把联络分量送到其自身加上相应的环面一次形式。因此 $\iota_\xi$ 在上同调上确实诱导作用的一次系数 $I_\xi$。

### 2.2　消去底微分

将底复形按次数分成闭代表、边界和映到边界的补空间。记 $i:R\to\Omega(B)$、$\pi:\Omega(B)\to R$ 为代表选择和投影，$h$ 为把边界送回补空间、在其余部分为零的同伦。令 $i$ 选取单位和给定的曲率代表，后者可以同时选取，因为陈类独立。有

$$
d_B h+h d_B=1-i\pi,\qquad hi=\pi h=0.
$$

将这些算子延拓到外代数张量积。令

$$
I=(1+h\partial)^{-1}i,\qquad D=\pi\partial I,\qquad
\mathcal C=R\otimes\Lambda W.
$$

逆是有限和，因为每个 $h\partial$ 都降低外次数。由 $I=i-h\partial I$ 与 $\partial^2=0$ 得

$$
(d_B+\partial)I=iD-h\partial(d_B+\partial)I,
$$

故 $(d_B+\partial)I=ID$，再由 $\pi I=1$ 得 $D^2=0$。$I$ 保持底次数递减过滤，在按此过滤取谱序列时，第二页上给出同构，因而是拟同构。每个 $\iota_\xi$ 与 $h,\partial$ 均反交换，所以它与 $I$ 交换，并与 $D$ 反交换。故 $\mathcal C$ 上同调中使用的就是实际的 $I_\xi$。

写 $D=\sum_{\nu\ge2}D_\nu$，其中 $D_\nu$ 升底次数 $\nu$、降外次数 $\nu-1$。$D_2$ 是用陈类的杯积做系数的收缩。在 $1\otimes\Lambda W$ 上，$h\partial i$ 为零，故

$$
D(1\otimes u)=\delta u=\sum_i e_i\otimes\iota_i u .
$$

特别地 $B_2=\operatorname{im}\delta$ 被整个 $D$ 消去。对任意边界，其第二次分量属于 $B_2$，第三次分量为零，因 $R^1=0$。这两条性质是后面同时处理第四、五列的关键。

记 $H=H^*(\mathcal C,D)$，$\mathcal F^pH$ 是有底次数至少为 $p$ 的闭代表的上同调类。置

$$
\Delta=\dim(H/\mathcal F^4H),\qquad
G=\dim(\mathcal F^4H/\mathcal F^6H).
$$

按底次数过滤不变形式，第二页为 $R\otimes\Lambda W$，有乘法、完美的互补配对及不能被打到或打出的顶格。每次取同调保留完美配对，所以各列终值互补。$I$ 的过滤比较使这些维数适用于 $\mathcal C$。因此

$$
G\ge\frac12\dim H-\Delta.
\tag{3}
$$

这里 $\mathcal C$ 不必有乘法。所有用到乘法的配对均在消去底微分之前给出。

## 3　把上同调上的同时零化条件移到原空间

本节只用第 2 节建立的有限维模型。取 $kL\le r$ 个独立的收缩方向 $\xi_{ij}$，延拓成 $W^*$ 的基。每一行形成一个单项式

$$
M_i=\iota_{\xi_{i1}}\cdots\iota_{\xi_{ik}}.
$$

它们的指标集两两不交。记 $J\subset W^*$ 为所选 $kL$ 个方向的张成空间，$E=\Lambda J$，让 $E$ 通过收缩作用于 $\mathcal C$。记

$$
K=\{u\in\mathcal F^4 H:[M_i]u=0\ \text{对每个 }i\},
\qquad
P=kL+\binom L2 .
$$

**同时零化引理。** 有

$$
\dim\operatorname{im}\big(K\to\mathcal F^4H/\mathcal F^6H\big)
\le P(\Delta+2^{kL})+(\ell+s)N(1-2^{-k})^L .
\tag{4}
$$

不要求 $[M_i]$ 在第 4 或第 5 列的某一指定页上已经为零。

### 3.1　所有要解的相容条件

对每个 $u\in K$，线性选择底次数至少为 4 的闭代表 $x$，并线性选择 $y_i\in\mathcal C$ 使

$$
M_i x= D y_i .
$$

下面给出 $P$ 个闭元素。

$$
\iota_{\xi_{ij}}y_i,\qquad
M_a y_i-(-1)^k M_i y_a\quad (i<a).
\tag{5}
$$

前者因为 $\iota_{\xi_{ij}}M_i=0$。后者因为 $D M_a=(-1)^k M_a D$，且 $M_a M_i=(-1)^k M_i M_a$。

先对 $u$ 加至多 $P\Delta$ 个线性条件，使 (5) 的所有上同调类落在 $\mathcal F^4 H$。于是这些表达式的第二次分量全在 $B_2$ 中，第三次分量全为零。这是因为它们与从第四次开始的闭代表相差一个边界。后文用下标 $(y_i)_p$ 表示底次数 $p$ 分量。

### 3.2　从第二列的边界中分出一个自由直和项

写 $W=W_J\oplus W_0$，其中 $W_0=J^\perp$，$W_J$ 是所选基的对偶方向。令 $B'_2$ 为 $\delta$ 在 $\Lambda W_J\otimes\Lambda^{\ge1}W_0$ 上的像。则

$$
\dim(B_2/B'_2)\le2^{kL},
$$

因为剩下的源只有 $\Lambda W_J$。$B'_2$ 在 $R^2\otimes\Lambda W$ 中是一个自由 $E$ 直和项。验证如下。

将系数投到 $W_0$，使投影消去 $W_J$ 和 $W$ 外的补空间。此时 $\delta$ 只余关于 $W_0$ 的余乘法。它在每个正 $W_0$ 外次数上单射，且像在选定补空间后是某个系数空间张量整个 $\Lambda W_J$。$\delta$ 与每个收缩反交换，故 $B'_2$ 在收缩下稳定。上述系数投影在 $B'_2$ 上是到其像的 $E$ 模同构。把 $W_0\otimes\Lambda W_0$ 内投到余乘法像的线性投影逐次延拓到 $\Lambda W_J$，再通过该同构的逆即可得到 $E$ 线性收缩到 $B'_2$。事实上核中的补空间亦是若干份完整的 $\Lambda W_J$，故

$$
\mathcal Q=\big((R^2\otimes\Lambda W)/B'_2\big)
\oplus (R^3\otimes\Lambda W)
$$

是自由 $E$ 模。这里把 $W_J$ 的外因子放在 $W_0$ 前面，任一系数次数的固定符号可通过选取顶外幂生成元来吸收。外代数在收缩作用下自由，因为对一个顶外积施以所有单项式收缩恰得一组基。

再加至多 $P2^{kL}$ 个线性条件，使 (5) 的所有第二次分量落在 $B'_2$ 内。记 $\bar y_i=((y_i)_2\bmod B'_2,(y_i)_3)\in\mathcal Q$。此时

$$
\iota_{\xi_{ij}}\bar y_i=0,\qquad
M_a\bar y_i=(-1)^k M_i\bar y_a.
\tag{6}
$$

### 3.3　用单项式逐项解方程

在任一自由 $E$ 模上，(6) 保证存在同一个 $\bar z$ 满足 $M_i\bar z=\bar y_i$。只须在每个自由生成元的一份 $E$ 上证明。把收缩算子视为外代数的左乘生成元。第一组条件表明 $\bar y_i$ 的每个单项式都含第 $i$ 行全部指标。删除这一行的指标，并除去相应外乘符号，就规定了 $\bar z$ 中所有避开第 $i$ 行的系数。如果某单项式同时避开两行，则第二组条件保证两种规定一致。未规定的系数取零。这也给出了线性解。

将 $\bar z$ 线性提升为只含第二、三次分量的 $z$。于是 $y_i-M_i z$ 的第二次分量属于 $B'_2$，第三次分量为零。其第零次分量被 $D$ 消去，因为 $D y_i=M_i x$ 没有第二次分量，$D$ 在底次数零上就等于 $\delta$。第一次分量自动为零。又 $DB'_2=0$，故

$$
M_i\big(x-(-1)^k D z\big)=D(y_i-M_i z)
\quad\text{的底次数至少为 }6 .
$$

修正后的代表仍从第四次开始，且其第四、五次分量在原始外代数中被每个 $M_i$ 同时消去。

在一个外代数因子中，$\ker M_i$ 的单项式基由没有包含第 $i$ 行全部指标的子集给出，因为对包含整行的单项式，删去该行是单射。所有行的指标不交，所以公共核维数正好为 $N(1-2^{-k})^L$。若修正后的第四、五次分量都为零，则 $u$ 在 $\mathcal F^4H/\mathcal F^6H$ 中的像为零。用这两个原始系数空间的总维数乘上公共核维数，再加回所施条件数，即得 (4)。

## 4　合并估计

### 4.1　低列的统一上界

这里先允许 $o$ 随 $r$ 增长。设 $n+m$ 至多多项式增长，$d\ge r^c$，$c>0$ 固定。若 $b(X)\le N$，则

$$
\boxed{\displaystyle
\Delta/N=O\big((1+o)/d\big).}
\tag{7}
$$

右端的 $o$ 始终是底空间奇次总维数。

为明确过滤的使用，在第 2 节的模型上应用[高次矩估计](TRACES.md)第 3、6 节。该文所需的条件都能直接在此过滤上验证。第二页为 $R\otimes\Lambda W$，$d_2$ 由陈类给出。零列除单位外全被打出，第二列需先模掉 $\operatorname{im}\delta$，第三列无入射。单收缩保持过滤，与微分反交换，在上同调上诱导实际的 $I_\xi$。因而可在伴随丛上按此过滤取伴随分次估计微分秩，配对由第 2.2 节给出。无需假定任意其他模型的过滤与这里的过滤相同。

记

$$
f=N^{-1}\left(\sum_{q\ge2}\dim E_\infty^{2,q}
+\sum_{q\ge1}\dim E_\infty^{3,q}\right).
$$

有 $0\le\Delta/N-f\le (1+n(1+r)+m)/N$。若 $f<r^{-2}$，(7) 由 $d\le r$ 得到。否则令 $u=\lceil\log r\rceil$，

$$
\beta=\left[\frac12-\sqrt{\frac{3\log((n+m)/f)}{2d}}-\frac{3}{2d}\right]_+ .
$$

由[上述估计第 6.3 节](TRACES.md)和 $b(X)\le N$ 有

$$
o\ \ge\
\frac{2df\beta^2/3}{1/2+((n+m)/f)^{1/(2u)}(2u-1)^2\sqrt{3/(2d)}} .
$$

当 $r\to\infty$，$\beta\to1/2$，分母第二项为 $O((\log r)^2/\sqrt d)$，趋于零。因此 $f=O(o/d)$，即得 (7)。

### 4.2　从伴随丛取得同时零化条件

取 $A=B'=R$。若 $b(X)\le N$，在 $Y=(X\times X)/T_{\rm diag}\to B$ 上由[交换迹](MODULES.md)得到

$$
N\chi(B)\le b(Y)\le b(B)b(X)-2\operatorname{rank}d_2(Y),
\qquad
\operatorname{rank}d_2(Y)\le oN.
\tag{8}
$$

用第 1 节中的 $a_j,b_i$ 在这个微分的外侧系数上做线性组合。由[伴随丛微分公式](MODULES.md)，所得映射为

$$
\mathcal D=(I_{\xi_{ij}}):H^{\oplus k}\longrightarrow H^{\oplus L}.
$$

底次数带来的符号可在取系数组合前通过源上的符号变换吸收。因而 $\operatorname{rank}\mathcal D\le oN$。

对核中的向量 $(u_j)_{j=1}^k$，第 $i$ 个方程是 $\sum_j I_{\xi_{ij}}u_j=0$。将该行中除第 $j$ 个算子以外的全部收缩相乘后作用到此式，其他各项都出现重复指标，故 $[M_i]u_j=0$。这用的是实际收缩的反交换关系，且结论对每个分量同时成立。

把核限制到 $(\mathcal F^4H)^{\oplus k}$，再投影到 $(\mathcal F^4H/\mathcal F^6H)^{\oplus k}$。像维数至少为 $kG-oN$，因为取核的余维至多为 $oN$。每个分量都在 (4) 所估计的像中。因此只要 (2) 满足，就有

$$
\boxed{\displaystyle
k\left(\frac{b(X)}{2N}-\frac{\Delta}{N}\right)-o
\le kP\left(\frac{\Delta}{N}+2^{kL-r}\right)
+k(\ell+s)(1-2^{-k})^L .}
\tag{9}
$$

### 4.3　对数范围

反设所述序列上有无穷多个 $b(X)\le N$，取该子列。令

$$
k=2o+1,\qquad
L=\left\lceil 2^k\log\big((1+\ell+s)r^3\big)\right\rceil .
$$

由 (1) 有 $2^k\le 2r^{c/2-2\eta\log 2}$，故 $L=O(r^{c/2-2\eta\log 2}\log r)$。于是 $2kL+L\le d$ 且 $kL=o(r)$。由 (7)，

$$
kP\Delta/N=O\big(k(kL+L^2)(1+o)/d\big)\longrightarrow0 .
$$

式 (9) 右侧另外两项也趋于零，最后一项至多为 $k/r^3$。而由 (8)，$b(X)/N\ge \chi(B)/b(B)=1-2o/b(B)$。因 $b(B)\ge2r+2$，式 (9) 左侧至少为 $1/2-o(1)$，这里 $o(1)$ 表示趋于零的误差。矛盾，定理得证。

[复算脚本](highslice_check.py) 检查互不相交的单项式方程、边界直和项及一组含真实边界原像的有限维模型。复算只检验程序列出的有限维代数，不验证一般拓扑归约和极限论证。
