# 分离少数陈类方向，把奇次总维数范围扩到幂次

**定理（工作稿）。** 设 $B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶且 $H^1(B;\mathbb Q)=0$。写 $b_i$ 为有理 Betti 数，$b$ 为总和，设

$$
n=b_2(B),\qquad o=2b_3(B)+b_5(B).
$$

若 $n$ 充分大且 $o\le n^{1/8}$，则对 $B$ 上任意主丛 $T^r\to X\to B$，均有

$$
\boxed{b(X)>2^r.}
$$

这里不要求陈类线性无关，不限制 $b_4(B)$，也没有给出有效的起始值。结论加强了[对数范围的统一推论](JOINT.md)。

本文的主要步骤是小切片秩分支。先选定一些二次类，使它们与整个陈类空间的乘积在一个商空间里有尽可能大的维数。若还能从这些乘积中分出许多独立方向，伴随丛中可同时读出许多份相同的收缩。若分出的独立方向很少，就只保留对应的陈类，比较两套微分的秩。后一个比较用满秩子式中外次数的变化，避免了逐圆使用 Gysin 正合列带来的指数损失。

## 1　归约与记号

反设有 $n\to\infty$ 的一列反例。用[补齐陈类的比较](JOINT.md)第 1 节，可设 $r=n$、陈类线性无关且 $b(X)\le N=2^r$。记 $R=H^*(B;\mathbb R)$，$W=R^2$，$(m,\ell,s)=(b_3,b_4,b_5)(B)$。由[一阶矩估计](ASYMPTOTIC.md)第 6 节，

$$
\ell\le3r+o(r),\qquad b(B)=O(r).
\tag{1}
$$

这里 $o=2m+s$ 表示奇次总维数，$o(\cdot)$ 表示渐近小量。所有对数取自然对数。

取乘法 $W\otimes R^2\to R^4$ 的实切片秩

$$
d=\min_{P\subset W,\ K\subset R^2}
\big(\operatorname{codim}P+\operatorname{codim}K+\dim(PK)\big).
$$

若有无穷多项满足 $d\ge r^{13/50}$，则全部乘法 $W\otimes R\to R$ 的切片秩至少为 $d$，而 $(1+o)^2\log r=O(r^{1/4}\log r)=o(d)$。由[外代数行列式估计](DET.md)已矛盾。所以下文设 $d<r^{13/50}$。

使用[大切片秩手稿](HIGHSLICE.md)第 2 节的模型 $(\mathcal C,D)$。其底次数过滤记为 $\mathcal F$，有

$$
\mathcal C=R\otimes\Lambda W,\qquad
D=\sum_{\nu\ge2}D_\nu,\qquad
D_\nu:R^p\otimes\Lambda^q W\to R^{p+\nu}\otimes\Lambda^{q+1-\nu}W .
$$

$D_\nu$ 是以底上矩阵为系数的 $\nu-1$ 重收缩之和，$D_2$ 是以陈类乘法为系数的单收缩。$H=H^*(\mathcal C,D)$ 同构于总空间上同调，收缩 $\iota_\xi$ 在 $H$ 上诱导实际环面作用的次数 $-1$ 算子 $I_\xi$。由[交换迹](MODULES.md)，对 $Y=(X\times X)/T_{\rm diag}\to B$ 有

$$
b(X)/N\ge 1-2o/b(B)=1-o(1),\qquad
\operatorname{rank}d_2(Y)\le oN .
\tag{2}
$$

## 2　最大秩点把乘法分成两部分

令

$$
J=\lceil r^{13/100}\rceil,\qquad k=\lceil(3/2)\log r\rceil .
$$

选取实现 $d$ 的 $P_0,K$，并令 $I_0=P_0K$。置 $V=W/P_0$，$S=\mathbb R^J$，取 $S$ 的标准基 $\epsilon_1,\ldots,\epsilon_J$。选取 $y_1,\ldots,y_J\in K$，使下列线性映射的秩最大，

$$
\Psi:S\otimes V\longrightarrow R^4/I_0,\qquad
\epsilon_a\otimes\bar w\longmapsto y_aw\bmod I_0 .
$$

记 $I\subset R^4$ 为 $\operatorname{im}\Psi$ 的原像。令 $V_0\subset V$ 为下述所有分量张成的空间，即遍取 $\sum_a\epsilon_a\otimes v_a\in\ker\Psi$ 和 $1\le a\le J$，取出 $v_a$。记 $P$ 为 $V_0$ 在 $W$ 中的原像。则

$$
PK\subset I,\qquad
\delta:=\operatorname{codim}K+\dim I\le d+Jd=O(r^{39/100}).
\tag{3}
$$

事实上在最大秩点，沿任意参数扰动得到的矩阵都把该点的核送入该点的像。把最大秩矩阵化成一个单位块与零块后，对包含单位块的高一阶子式取一次项即可。只扰动第 $a$ 个 $y_a$，可知 $v_a$ 的任一提升乘任意 $K$ 中元素都落入 $I$。维数界用 $\dim V\le d$ 即得。

另一方面，$\ker\Psi\subset S\otimes V_0$，故自然满射 $S\otimes V\to S\otimes (W/P)$ 通过 $\Psi$ 分解。把 $\operatorname{im}\Psi$ 上的相应映射任意延拓，得到

$$
L:R^4/I_0\to S\otimes(W/P),\qquad
L(y_aw\bmod I_0)=\epsilon_a\otimes(w\bmod P).
$$

记 $u=\operatorname{codim}P$。若 $u\ge k$ 就用 $L$ 取得收缩的许多份复制，若 $u<k$ 就用 (3) 限制删去陈类后的秩损失。

## 3　若 $u\ge k$，可在伴随丛中复制一组收缩

取 $(W/P)^*$ 中 $k$ 个线性无关元，视为 $W^*$ 中的 $\xi_1,\ldots,\xi_k$。在 $d_2(Y)$ 外侧底次数 $2\to4$ 上，将源与 $\epsilon_a\mapsto y_a$ 复合，目标先模 $I_0$ 再施 $L$ 并取这 $k$ 个坐标。按[伴随丛的微分公式](MODULES.md)，恰好得到 $J$ 份相同的映射 $\Phi:H\to H^{\oplus k}$，其分量为 $I_{\xi_i}$。于是由 (2) 得

$$
\rho:=\operatorname{rank}\Phi\le oN/J=O(r^{-1/200}N).
\tag{4}
$$

### 3.1　第二、三列的维数

令 $\Delta=\dim(H/\mathcal F^4H)$。我们先证

$$
\Delta\le \rho+1+k2^k+(r+m)N2^{-k}.
\tag{5}
$$

只须估计 $\ker\Phi$ 在上述商中的像。对其中的类线性选取闭代表 $x$。由于每个 $\iota_{\xi_i}x$ 都是边界，其底次数 2 的分量在 $B_2=\operatorname{im}(D|_{R^0\otimes\Lambda W})$ 中，底次数 3 的分量为零。这里用了 $D$ 在零列上恰等于 $D_2$ 且 $R^1=0$。

由[大切片秩手稿第 3.2 节](HIGHSLICE.md)，对这 $k$ 个收缩存在稳定子空间 $B'_2\subset B_2$，使 $\dim(B_2/B'_2)\le2^k$，且

$$
Q=\big((R^2\otimes\Lambda W)/B'_2\big)\oplus(R^3\otimes\Lambda W)
$$

是这 $k$ 个收缩生成的外代数上的自由模。施加至多 $k2^k$ 个线性条件，即可使 $\iota_{\xi_i}x$ 的第二次分量均落入 $B'_2$。于是 $x$ 的第二、三次分量在 $Q$ 中的像被全部 $k$ 个收缩消去。这一公共核的维数恰为 $\dim Q/2^k$，因为在每个自由生成元上只有顶外积被全部生成元消去。

零次分量至多给出一个标量，因为 $D_2$ 在零列的正外次数上单射。若该标量与刚才在 $Q$ 中的像都为零，减去一个从零列发出的边界后，闭代表就从第四次开始。加回所施条件数及 $\rho$ 即得 (5)。

### 3.2　第四、五列也必须很小

由 (4)、(5) 和 $k\ge(3/2)\log r$ 得 $k^2\Delta/N\to0$。令 $G=\dim(\mathcal F^4H/\mathcal F^6H)$。由互补列的对偶和 (2)，

$$
G\ge b(X)/2-\Delta\ge(1/2-o(1))N .
$$

另一方面，对 $k$ 个单收缩应用[大切片秩手稿第 3 节](HIGHSLICE.md)的同时零化引理，即在该引理中取每行长度为 1、行数为 $k$。$\ker\Phi\cap\mathcal F^4 H$ 在上述商中的像维数至少为 $G-\rho$，故

$$
G-\rho\le\left(k+\binom k2\right)(\Delta+2^k)+(\ell+s)N2^{-k}=o(N).
$$

矛盾。这完成 $u\ge k$ 的分支。

## 4　若 $u<k$，只保留 $k$ 个陈类

将 $P$ 缩小为余维恰好 $k$ 的子空间，仍有 $PK\subset I$。取 $W=U\oplus P$，$\dim U=k$，按 $\Lambda W=\Lambda U\otimes\Lambda P$ 排列外因子。把 $D$ 中涉及任一 $P$ 坐标收缩的项全部去掉，记所得算子为 $D^0$。由于所有项都不增加 $P$ 外次数，$D^0$ 正是保持这个次数的部分，$(D^0)^2=0$。由模型的构造，

$$
D^0=D_U\otimes 1_{\Lambda P},
$$

其中 $D_U$ 是只用 $U$ 的陈类得到的同一模型。即使 $U$ 没有有理基，仍可以只在实系数底复形上加这些外生成元，并用原来的代表、投影和同伦来消去底微分。记所得上同调的总维数为 $b_U$，则 $b_U/2^k=\dim H(\mathcal C,D^0)/N$。

本节将证明

$$
b_U/2^k=O(r^{89/100}\log r).
\tag{6}
$$

关键在于允许跨越第四、五列之间的微分有任意大的变化。

### 4.1　只有两个对角块必须控制

依底次数将模型分成 $C_-=\bigoplus_{p\le4}R^p\otimes\Lambda W$ 与 $C_+=\bigoplus_{p\ge5}R^p\otimes\Lambda W$，写

$$
D=\begin{pmatrix}A&0\\ C&B\end{pmatrix},\qquad
D^0=\begin{pmatrix}a&0\\ c&b\end{pmatrix},\qquad
E=\operatorname{rank}(A-a)+\operatorname{rank}(B-b).
$$

则

$$
E\le (2\delta+s+2)N.
\tag{7}
$$

对 $A-a$，零列至多贡献 $N$，除此以外只有 $2\to4$ 的单收缩项。该差在 $K\otimes\Lambda W$ 上的像落入 $I\otimes\Lambda W$，故秩至多 $\delta N$。对 $B-b$，源在第五列的项至多贡献 $sN$，靶在顶列的项至多贡献 $N$。其余只有 $6\to8$ 的单收缩项。按底的对偶，若 $z\in R^6$ 消去 $I$，则对 $w\in P$、$y\in K$ 有 $\langle wz,y\rangle=\langle z,wy\rangle=0$。所以限制源到 $I^\perp\otimes\Lambda W$ 后，像落入 $K^\perp\otimes\Lambda W$，秩仍至多 $\delta N$，即得 (7)。

### 4.2　压缩跨过中间的矩阵

取 $H(a)=\ker a/\operatorname{im}a$ 的代表包含 $i_a:H(a)\to C_-$，取 $H(b)=\ker b/\operatorname{im}b$ 的商映射延拓 $\pi_b:C_+\to H(b)$。两者都先在 $U$ 的模型上选取，再张量 $\Lambda P$ 上的恒等。记

$$
M=\pi_b C i_a,\qquad M^0=\pi_b c i_a .
$$

于是 $M^0$ 是 $M$ 中保持 $P$ 外次数的部分。令

$$
h=\dim H(a)+\dim H(b)-2\operatorname{rank}M
=\dim\ker M+\dim\operatorname{coker}M .
$$

断言

$$
h\le b(X)+6E,\qquad
2^{r-k}b_U=h+2(\operatorname{rank}M-\operatorname{rank}M^0).
\tag{8}
$$

为证第一式，令 $D'=\left(\begin{smallmatrix}a&0\\ C&b\end{smallmatrix}\right)$，暂不要求 $(D')^2=0$。由 $CA+BC=0$ 得到

$$
\operatorname{rank}(Ca+bC)\le E,\qquad
\operatorname{rank} D\le\operatorname{rank}D'+E .
$$

将 $\operatorname{im}D'$ 投到 $C_-$，像是 $\operatorname{im}a$，核是 $C(\ker a)+\operatorname{im}b$。因此

$$
\operatorname{rank}D'
=\operatorname{rank}a+\operatorname{rank}b+
\operatorname{rank}\big(\ker a\xrightarrow{C}C_+/\operatorname{im}b\big).
$$

最后一个秩至多为 $\operatorname{rank}M+2E$。先把 $\ker a$ 限到 $i_aH(a)$，丢掉的像来自 $Ca$ 模 $\operatorname{im}b$，秩至多为 $E$。再施 $\pi_b$，因它在 $\ker b/\operatorname{im}b$ 上是恒等，丢掉的维数至多为 $\operatorname{rank}(bC|_{\ker a})\le E$。结合 $b(X)=\dim\mathcal C-2\operatorname{rank}D$ 及两个对角块的同调维数公式，即得第一式。

对 $D^0$ 本身，$ca+bc=0$，所以相同的两步不损失维数。故 $\operatorname{rank}D^0=\operatorname{rank}a+\operatorname{rank}b+\operatorname{rank}M^0$，得到第二式。

### 4.3　用满秩子式统计 $P$ 外次数的下降

给 $H(a),H(b)$ 各自在 $U$ 上的一组基张量 $\Lambda P$ 的外幂基。在 $M$ 的每一列和每一行标出相应单项式所含的 $P$ 指标数，记为权 $q$。非零项总有列权至少等于行权。

取一个非零的满秩子式。记所选列的权之和减所选行的权之和为 $L_0$。将这个子式按列展开成来自 $M^0$ 或 $M-M^0$ 的列的组合，必有某种选法的行列式非零。该选法中来自 $M^0$ 的列至多 $\operatorname{rank}M^0$ 个。在此行列式的一个非零排列项中，每个其余列至少减去一次权，且总降幅就是 $L_0$。所以

$$
\operatorname{rank}M-\operatorname{rank}M^0\le L_0 .
$$

若 $M$ 为零，这里取空子式。

将所有权中心化为 $q-(r-k)/2$，不改变 $L_0$。在整个源上和整个目标上，中心化权之和分别为零，因为两边均为若干份完整的 $\Lambda P$。故 $L_0$ 至多为未选行、列的中心化权绝对值之和。未选的总个数恰为 $h$。令 $w=\sqrt r\log r$，则

$$
L_0\le wh+O(r^2 N)e^{-2(\log r)^2}.
$$

事实上，全部行列数至多 $\dim\mathcal C=O(rN)$，而中心化权绝对值超过 $w$ 的比例至多 $2e^{-2w^2/(r-k)}$。这是公平二项分布的尾界，也可由 $\cosh(t/2)\le e^{t^2/8}$ 直接取指数矩得到。每个权的绝对值至多 $r$。代入 (7)、(8)，由 $b(X)\le N$、$\delta=O(r^{39/100})$ 及 $s\le r^{1/8}$，得到 (6)。

## 5　对数个陈类不够支撑这么小的上同调

现在只看 $U$ 的模型。它仍满足[秩分布手稿](PROFILE.md)第 3 节有限不等式的代数假设。具体地，在未消去底微分的实 Hirsch 模型中，底次数过滤的第二页为 $R\otimes\Lambda U$。底上配对完美，顶格没有入射与出射。每次取微分的同调后配对仍完美。零列的正外次数均在第二页单射送出。单收缩保持过滤、与总微分反交换，并保持各页的循环和边界。这些性质给出该文的列等式、逐格单调性与第二列的投影估计。消去底微分的比较保持上同调总维数。这里无需假设 $U$ 来自实际的商环面。

取该文第 5.2 节的参数 $t=1/3$，环面维数取 $k$，$q=\lfloor k/3\rfloor$。设

$$
C_j=\binom kj,\quad B_j=C_j+C_{j-1},\quad A_0=\ell-n-m+s/2,
$$

越界二项式取零。令

$$
D_j=\frac{n(C_{j+1}+C_{j-1}-C_{j+2}-C_{j-2})
+\tfrac s2(2C_j-C_{j+1}-C_{j-1})+A_0(C_{j+1}+C_{j-1})}{B_j}.
$$

由该文 (13)，对充分大的 $k$ 有

$$
\frac{b_U}{2^{k+1}}\ge 2^{-k} B_q (D_{q+1}-D_q)-1 .
\tag{9}
$$

为说明此处不需要 $b_U/2^k$ 有界，重述所用权重。只在 $q,q+1$ 取 $-1,B_q/B_{q+1}$，再向中心另一侧反射。第一种前缀和非正，最后两种前缀中，这些权重在固定平移后的二项质量指数小，故满足该文 (7)。具体地，后两种前缀的权重分别为 $M_j=kC_j-C_{j+1}$ 与 $C_j$。它们非负，左半段因相减的符号为 $-1$，逐项非负；符号变为 $+1$ 后逐项非正，故只需检查总和。以 $C_j$ 加权时，中心向右移 $3/2$ 后负号比正号多出 $\Theta(2^k/\sqrt k)$ 的质量。以 $M_j$ 加权时主项再乘 $k$，扣除 $C_{j+1}$ 至多损失 $2^k$。两者均足以吸收指数小的权重贡献。故可直接应用该文的有限不等式，其中 $\Sigma_3\ge-1$。有界总维数在原文中用于限制 $A_0$，此处已由原始 $r$ 维丛的 (1) 得到 $A_0\le2n+o(n)$，并有 $|A_0|=O(n)$、$s=o(n)$。

由固定平移的二项式比值，令 $\lambda=(1-t)/t$，有

$$
k(D_{q+1}-D_q)=G'(1/3)+O((n+|A_0|+s)/k),
$$

其中

$$
G(t)=\frac{\lambda}{1+\lambda}
\big[(n+A_0-s/2)(\lambda+\lambda^{-1})-n(\lambda^2+\lambda^{-2})+s\big].
$$

确实，$D_j$ 是 $j/k,1/k$ 的有理函数，系数关于 $n,A_0,s$ 线性，在 $(1/3,0)$ 附近光滑且第二变量取零时等于 $G$，故可对相邻项取差。$A_0$ 在 $G$ 中的系数 $(\lambda^2+1)/(1+\lambda)$ 在此处对 $t$ 的导数为负。取 $A_0=2n,s=0$ 时直接求得 $G'(1/3)=23n/4$，故充分大时 $D_{q+1}-D_q\gg n/k$。

由 Stirling 公式，$2^{-k}B_q\gg k^{-1/2}\exp(-\alpha k)$，其中

$$
\alpha=\tfrac13\log(2/3)+\tfrac23\log(4/3)<0.06 .
$$

代回 (9)，由 $n=r$ 以及 $k=\lceil(3/2)\log r\rceil$ 得

$$
\frac{b_U}{2^k}\gg \frac{r^{1-3\alpha/2}}{(\log r)^{3/2}} .
$$

这里 $1-3\alpha/2>0.91$，与 (6) 矛盾。两个分支都已排除，定理得证。

**适用范围。** 小切片秩部分只在 (1)、(2) 和第 4.3 节使用原丛归一化总维数的上界。其中 (1) 和第 4.3 节只需要有界，(2) 的秩上界若改为 $O(r^{1/8}N)$，则 (4) 至 (6) 的渐近结论仍成立。大切片秩部分依赖 [DET.md](DET.md) 的相应假设。

[active_check.py](active_check.py) 以整数和有理数检查第 4 节的压缩秩公式、有限矩阵的非零满秩子式及第 5 节使用的二项权重。小矩阵取分块下三角共轭生成，只测试线性代数步骤，不代替一般证明。
