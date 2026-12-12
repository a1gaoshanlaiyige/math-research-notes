# 欧拉示性数为零时，把交换迹按特征值分开

[交换迹公式](MODULES.md)的右端会出现 $\chi(B)$。不同子空间的贡献可能完全相消。若有保持陈类的自映射，可以在消去前把这些贡献分开。本页给出这种加强的推导，不作优先权判断。

## 1　两个可交换的提升

设 $T^r\to X\xrightarrow p B$ 为主丛，$r>0$，$B$ 为连通有限 CW 复形。设 $f:B\to B$ 连续，每个陈类均满足 $f^*e_i=e_i$，在有理上同调中成立即可。用复系数取广义特征空间

$$
V_\lambda=H^*(B;\mathbb C)_\lambda,\qquad
b_\lambda=\dim V_\lambda,\quad c_\lambda=\dim V_\lambda^{\rm even}-\dim V_\lambda^{\rm odd}.
$$

总维数不受扩域影响。下面的和只遍历 $b_\lambda>0$ 的特征值，包括可能出现的零。

**命题。** 无需假设 $f$ 可逆、有限阶或在上同调上可对角化，有

$$
\boxed{\displaystyle b(X)\ge 2^r\sum_\lambda \frac{|c_\lambda|}{b_\lambda}.}\tag{1}
$$

特别地，有一个非零广义特征空间只含同一奇偶性的类就已足够。即使每块都含奇偶两种类，(1) 仍可能达到目标，见第 3 节。

**提升。** 取公共正整数倍将 $f^*e_i-e_i$ 的挠性消掉。把丛沿环面乘这个整数的自同态推出，新丛的总空间是原空间除以有限平移子群。每个平移都同伦于恒等，故覆盖拉回在有理上同调上为同构，且保持 $p^*$ 的像。现在陈类在整数上相同，由主环面丛的分类存在覆盖 $f$ 的 $T$ 等变映射 $F:X\to X$。下文沿用原空间记号。

令 $Y=(X\times X)/T_{\rm diag}$。$F$ 分别作用于第一和第二因子，给出可交换的两个自映射 $F_1,F_2$。交换因子 $\tau$ 将它们互换。记 $U_{\lambda,\mu}$ 为 $H^*(Y)$ 在这两个拉回下的同时广义特征空间，记 $\beta_\lambda=\dim H^*(X)_{F^*,\lambda}$。谱序列上取同时广义特征空间是正合的，因为有限维可交换算子的主分解与不变子空间和商相容。特别地，同一对特征值在取伴随分次时保留总维数。

从 $Y\to B\times B$ 看，两个算子在纤维上都只可能差一个平移。故 $(\lambda,\lambda)$ 块在 $E_2$ 上为 $V_\lambda\otimes V_\lambda\otimes H^*(T)$。此块受 $\tau$ 保持，交换在纤维上诱导反演。与[前篇第 1 节](MODULES.md)相同，带总次数符号的交换迹为

$$
\operatorname{str}(\tau^*|U_{\lambda,\lambda})=2^r c_\lambda .
$$

从第一投影 $Y\to B$ 看，纤维是 $X$。在一处选定 $a\in X$ 后，纤维坐标为 $x\mapsto[a,x]$。$F_1$ 只把 $a$ 换成 $F(a)$，换别的代表至多引入一次平移。$F_2$ 在此坐标下就是 $F$。于是第二条谱序列给出

$$
2^r|c_\lambda|\le\dim U_{\lambda,\lambda}\le b_\lambda\beta_\lambda .
$$

逐块相除后求和即得 (1)。同样从原丛的谱序列可见 $F^*$ 的特征值都来自 $f^*$。

## 2　对偶再给一份余量

假设 $B$ 满足 $d$ 维有理 Poincaré 对偶，$f^*$ 在顶次上为非零标量 $a$。于是 $f^*$ 单射，所有特征值均非零。令 $\lambda'=a/\lambda$。在每一块记

$$
J_\lambda=p^*V_\lambda,\qquad K_\lambda=\ker(p^*|V_\lambda),\qquad
L_\lambda=\operatorname{span}\{xy:x\in K_\lambda,\ y\in V_\lambda\}\subset H^*(B).
$$

写 $j_\lambda=\dim J_\lambda$。对 $\epsilon=\pm1$ 定义

$$
R_\lambda(\epsilon)=j_\lambda^2-\epsilon\chi(J_\lambda)
+2\dim\{z\in L_\lambda:(-1)^{\rm deg} z=-\epsilon z\}.
$$

这里 $(-1)^{\rm deg}$ 逐次作用。对任意符号，都有

$$
\boxed{\displaystyle
 b_\lambda\beta_\lambda\ge
 \epsilon 2^r c_\lambda+R_\lambda(\epsilon)+R_{\lambda'}((-1)^d\epsilon).}\tag{2}
$$

**证明。** 令 $S=(-1)^{\rm deg}\tau^*$，它是对合。在 $U_{\lambda,\lambda}$ 里取从 $B\times B$ 拉回的 $V_\lambda\otimes V_\lambda$ 的像 $P_\lambda$。再沿 $X\times X\to Y$ 拉回，像恰为 $J_\lambda\otimes J_\lambda$。后者上的 $S$ 迹是 $\chi(J_\lambda)$，故 $-\epsilon$ 特征维数是 $(j_\lambda^2-\epsilon\chi(J_\lambda))/2$。

该拉回在 $P_\lambda$ 中的核包含 $K_\lambda\otimes V_\lambda$ 的像。沿单位截面 $B\to Y$ 拉回即为乘法，覆盖 $L_\lambda$。单位截面被 $\tau$ 固定，先投到 $S$ 的 $-\epsilon$ 特征空间就覆盖 $L_\lambda$ 中相应奇偶性的部分。这两笔合计说明 $P_\lambda^{-\epsilon}$ 的维数至少为 $R_\lambda(\epsilon)/2$。

$Y$ 的对偶维数为 $2d+r$，由主丛谱序列的完美配对得到。两个自映射在顶格都作用为 $a$，所以 $U_{\lambda,\lambda}$ 与 $U_{\lambda',\lambda'}$ 完美配对。这对广义特征空间同样成立，因为两边特征值的积若不等于顶次标量，配对必为零。交换在顶格的符号为 $(-1)^{d+r}$，故 $S$ 在顶格为 $(-1)^d$。于是 $U_{\lambda,\lambda}^{-\epsilon}$ 与 $U_{\lambda',\lambda'}^{-(-1)^d\epsilon}$ 完美配对。

两个 $P$ 的乘积来自底空间 $B\times B$，在顶次必为零，因为 $r>0$。因此在这对完美配对中，两侧指定的 $P$ 子空间互相正交，维数之和不超过任一侧总维数。即使 $\lambda=\lambda'$ 也成立。最后用 $\dim U_{\lambda,\lambda}=\epsilon 2^r c_\lambda+2\dim U_{\lambda,\lambda}^{-\epsilon}$ 即得 (2)。

**恒等映射也有用。** 取 $d$ 偶、$f=\operatorname{id}$、$\epsilon=1$，令 $j=\operatorname{rank}p^*$，$o=\dim H^{\rm odd}(B)$。由于 $K$ 是理想，$L=K$，有

$$
b(B)b(X)\ \ge\ 2^r\chi(B)+4\left[\binom j2+o\right].\tag{3}
$$

右边还可以加上[前篇第 4 节](MODULES.md)从 $Y\to B$ 各微分秩得到的消去量。两者分别是 $b(Y)$ 的下界和 $b(B)b(X)-b(Y)$ 的下界，不能再重复加前篇的交换符号修正量。

## 3　一个非形式的十维测试族

取 $S^2\times S^2$ 上分别从两因子拉回的复线丛，第一陈类为 $x,y$ 两个生成元。令 $N^7$ 为两丛直和的单位球丛，纤维为 $S^3$，Euler 类 $xy$。对任意 $r\ge29$，以 $N\times S^3$ 为起点，作下列定向连通和。

| 加入的空间 | 份数 | 所选映射在每个球面因子上的度数 |
|---|---:|---|
| $S^2\times S^8$ | $r-2$ | $+1,+1$ |
| $S^2\times S^8$ | $1$ | $-1,-1$ |
| $S^4\times S^6$ | $2r$ | $-1,-1$ |
| $S^3\times S^7$ | $1$ | $-1,-1$ |
| $S^5\times S^5$ | $3r-2$ | $-1,-1$ |

在起点取恒等。正号取恒等，负号取反射。每对反射的乘积保定向，在固定点附近是一个属于 $SO(10)$ 的线性变换。沿半径把这个变换平滑地接到内球上的恒等，就能在挖球处相容地作连通和。这给出自映射 $f$，只要求其上同调作用有指定的符号。陈类取起点的 $x,y$ 和前 $r-2$ 个正号球面二次类。它们独立且都被保持。

为核对非形式性，可用奇维球丛的模型（背景见 [Formality of Sphere Bundles](https://arxiv.org/abs/2304.09594)）

$$
\big(\mathbb Q[x,y]/(x^2,y^2)\otimes\Lambda(z_3),\ dz=xy\big).
$$

它来自形式底空间 $S^2\times S^2$，奇球纤维的生成元以 Euler 类为微分。$N$ 在次数 $0,2,5,7$ 的维数为 $1,2,2,1$。三重 Massey 积 $\langle x,x,y\rangle$ 给出非零类 $\pm[xz]$。在乘以 $S^3$ 后，不定性落在新三次生成元与 $x,y$ 的乘积中，仍不含该类。连通和压回起点的度一映射保留这项 Massey 积，其他加数的三次类和起点正次类的乘积全为零，故不会增加不定性。这个底空间确实非形式。

维数直接相加得 $(b_2,b_3,b_4,b_5)=(r+1,2,2r,6r)$。两块的奇偶维数如下。

| $\lambda$ | 偶次 | 奇次 | $c_\lambda$ |
|---|---:|---:|---:|
| $+1$ | $2r+2$ | $6$ | $2r-4$ |
| $-1$ | $4r+2$ | $6r-2$ | $4-2r$ |

$\chi(B)=0$，两个特征空间也都含奇类和偶类，但 (1) 给出

$$
\frac{b(X)}{2^r}\ge \frac{r-2}{r+4}+\frac{r-2}{5r}
=1+\frac{r^2-28r-8}{5r(r+4)}>1.
$$

例如 $r=32$ 右边为 $49/48$。这个例子只用来检验分块如何消除迹的相消。实际还有更强的下界。先将负号加数单独作连通和并挖去一个球，记作 $M$。所选丛在 $M$ 上平凡，且 $H^{>0}(M)\to H^*(S^9)$ 为零，最高可能的限制由边界基本类在 $M$ 内为零得到。由 Mayer–Vietoris 正合列，$H^{>0}(M)\otimes H^*(T)$ 的元素均能与另一侧的零类一起延拓，故 $b(X)\ge10r\,2^r$。

[spectrum_check.py](spectrum_check.py) 核对符号、维数和数值，几何部分由上述推导负责。
