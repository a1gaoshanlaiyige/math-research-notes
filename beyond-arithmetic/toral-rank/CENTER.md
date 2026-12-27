# 第四列错开一格后的精确消元与十维中间乘法判据

设 $T^r\to X\to B$ 是主丛，底空间为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。先假定陈类有理线性无关，记 $W\subset R^2$ 为它们张成的空间，$R=H^*(B;\mathbb Q)$。置
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B).
$$
对 $w\in W$ 写 $M(w):R^4\to R^6$ 为乘以 $w$。取任意基 $e_i$ 及对偶基 $e_i^*$，定义
$$
 d=\max_{w\in W}\operatorname{rank} M(w),\qquad
 V_q=\operatorname{rank}\left(\sum_i M(e_i)\otimes\iota_{e_i^*}:
 R^4\otimes\Lambda^qW\to R^6\otimes\Lambda^{q-1}W\right),
 \qquad v=2^{-r}\sum_q V_q .
$$

**定理 A（工作稿）。** 有 $v\ge d/2$。对于 $r\ge49$，
$$
 \boxed{v-d/2\ \le\ \frac{7n}{5\sqrt r}
 \quad\Longrightarrow\quad b(X)>2^r.} \tag{1}
$$
这里 $b$ 是总有理 Betti 数。对 $2m+s$、形式性和高阶微分均不加额外条件。若陈类相关，可以用独立秩及其陈类空间代入 (1)，再按[有限覆盖](JOINT.md)还原原环面维数。也可在补齐后取 $W=R^2,r=n$ 检查条件。独立秩至 50 的非严格结果见 [FINITE49](FINITE49.md) 及所引前稿。这里从 49 起给出统一的充分条件。

**定理 B（渐近必要条件）。** 沿任意 $r\to\infty,\ b(X)\le2^r$ 的序列，有
$$
 \liminf\frac{\sqrt r}{n}(v-d/2)
 \ge K_{9/5}(0.80,1.25)\quad(\text{约 }3.67348). \tag{2}
$$
若再有 $v=o(n)$，右侧可提高到 $K_3(1.06,1.46)$，约 $7.45874$。这里 $K$ 的精确表达式见第 5 节。

**直接可用的情形。** 若存在 $e\in W$ 使 $M(e)$ 可逆，记 $A_w=M(e)^{-1}M(w)$。令 $c$ 为所有交换子 $[A_u,A_w]$ 的像的线性包维数，则
$$
 v-d/2\le c/2 .
$$
于是 $c\le 14n/(5\sqrt r)$ 已足够。特别地，可交换时不要求可对角化。即便没有可逆元，只要能选固定的源、靶基将整个矩阵族同时化为对角形（允许零对角元），也有 $v=d/2$。第 2 节给出更一般的判据。这些都是充分条件，本文没有证明任意中间乘法都满足它们。

## 1　一个只含中间乘法和少量剩余项的恒等式

沿用 [ASYMPTOTIC §1–3](ASYMPTOTIC.md) 中的微分表。写 $C_q=\binom rq$，$c_q=2^{-r}C_q$，$\kappa=c_{\lfloor r/2\rfloor}$，$N=2^r$。数组越界时取零。记
$$
 \langle D\rangle=N^{-1}\sum_q D_q,\quad
 A(D)=\langle(q-r/2)D\rangle,\quad
 L(D)=\langle\operatorname{sgn}(q-r/2)D\rangle.
$$
各箭头的秩按源的纤维次数 $q$ 编号，对偶箭头的下标改为 $r+i-1-q$，其中 $i$ 为页数。$F_j$ 是底次数 $j$ 的永久格维数。大写秩或维数数组的小写字母为其 $\langle\cdot\rangle$，$d_6$ 的数组和平均改记为 $J,j_6$。为免符号混淆，列出需用的全部位置。

| 源底次数 | $d_2$ | $d_3$ | $d_4$ | $d_5$ | $d_6$ |
|---|---|---|---|---|---|
| 2 | $T$ | $X'$ | $Y$ | $G$ | $J$ |
| 3 | $U$ | $W'$ | $Z$ | $G^*$ | |
| 4 | $V$ | $(W')^*$ | $Y^*$ | | |

置
$$
 P_2=nC-T-X'-Y=C^++F_2+G+J,\qquad
 P_3=mC-U-W'=F_3+G^*+Z,
$$
其中 $C^+_q=C_{q+1}$ 在 $0\le q\le r$ 取值，域外补零。令 $h(q)=h(r-q)$ 定义在全体整数上，且 $\langle Ch\rangle=0$。置 $h_i(q)=h(q-i),\ H_i=-\langle Ch_i\rangle$。则
$$
 \boxed{ nH_2+(m-\ell)H_1=
 \langle Vh-P_2h_2-P_3h_1+F_4h_1+F_5h/2\rangle .} \tag{3}
$$
确实，第四列和第五列分别给出
$$
\begin{aligned}
 \langle F_4 h_1\rangle
 &= -\ell H_1-\langle T h_2+V h+W'h_1+Yh_2\rangle,\\
 \langle F_5 h/2\rangle&=-\langle U h_1+X'h_2\rangle.
\end{aligned}
$$
这里 $V_{r+1-q}=V_q$ 给出 $\langle V h_1\rangle=\langle Vh\rangle$。两式相加立即得到 (3)。关键是第四列的权重偏移一格，使 $X',W',Y$ 恰好并入两列的累积出射秩，不留下平移误差。

## 2　先消掉秩最大的一条方向

这里的论证也适用于任意对称矩阵族。由对偶配对把 $R^6$ 写成 $(R^4)^*$。取 $e$ 达到 $d$，写 $W=\langle e\rangle\oplus P$，$R^4=A\oplus K$，$K=\ker M(e)$。在此分解下
$$
 M(e)=\begin{pmatrix}L&0\\0&0\end{pmatrix},\qquad
 M(w)=\begin{pmatrix}A_w'&B_w\\ B_w^{\mathsf T}&0\end{pmatrix}\quad(w\in P),
$$
$L$ 可逆。右下角为零是 $M(e+tw)$ 的 $d+1$ 阶子式的一次项条件。若 $d=0$，整族为零，以下结论直接成立。

在外幂中把 $e$ 放在最前面。令 $D$ 表示只用 $P$ 的 Koszul 收缩，则原矩阵在有无 $e$ 的两块上写作
$$
 \begin{pmatrix}D&M(e)\\0&-D\end{pmatrix}.
$$
用 $e\wedge A$ 到无 $e$ 的 $A^*$ 的可逆块消元，剩余矩阵的秩恰为
$$
 E_q=V_q-d\binom{r-1}{q-1}\ge0,\qquad \langle E\rangle=v-d/2.
$$
其像是原像空间与“无 $e$ 的 $A^*$ 分量为零”这个子空间的交。两者都对 $P$ 中的单收缩封闭。该像位于
$$
 (K^*\otimes\Lambda^{q-1}P)\ \oplus\
 ((R^4)^*\otimes e\wedge\Lambda^{q-2}P).
$$
第一项的 $P$ 外次数为 $q-1$，第二项为 $q-2$。对像的正交基求单收缩的平方范数和，反向对低一层用伴随外乘并投影，得到
$$
 (q-2)E_q\le(r-q+2)E_{q-1}\quad(q\ge3).
$$
这里用 $\dim P=r-1$，低一层最低外次数为 $q-3$。故 $E_q/\binom{r-1}{q-2}$ 自 $q=2$ 起非增。另有 $E_q=E_{r+1-q}$。于是令
$$
 D_q^0=\min\left(\binom{r-1}{q-2},\binom{r-1}q\right),
$$
在 $2\le q\le r-1$ 上，$E_q/D_q^0$ 从左端到中心非增，再对称上升。$E_1,E_r$ 未必为零，它们只增加两端的质量。

若 $K=0$，消元后只剩 $DL^{-1}D$，左乘 $L^{-1}$ 后为
$\sum_{i<j}[A_{e_i},A_{e_j}]\otimes\iota_i\iota_j$，其中 $e_i$ 遍历 $P$ 的基。靶至多有 $c\,2^{r-1}$ 维，证明篇首结论。若 $K\ne0$，在 $A$ 块上同样定义 $c$，并记 $a=\dim\sum_{w\in P}B_w K$。在原矩阵中删掉两个非对角块，秩降低至多 $2a\,2^r$，这是因为其中之一的靶系数维数为 $a$，另一块通过 $a$ 维源系数商空间分解。故
$$
 v-d/2\le c/2+2a . \tag{4}
$$
若整族已对角，每个非零对角线性形式给出一个普通收缩，秩为 $2^{r-1}$，而一般 $e$ 同时避开所有非零形式的核。

在可逆元情形还能直接利用结合律。对 $y\in R^2$ 有 $A_w(ey)=wy$，所以 $A_u A_w(ey)=M(e)^{-1}(uwy)=A_w A_u(ey)$。又 $A_w$ 对双线性型 $M(e)$ 自伴，交换子反自伴，故所有交换子的像均在 $eR^2$ 关于该型的正交补中。特别地，
$$
 M(e)\text{ 可逆},\quad \ell-\dim eR^2\le 14n/(5\sqrt r)
 \quad\Longrightarrow\quad b(X)>2^r\qquad (r\ge49).
$$
这里不要求正定性。若 $e:R^2\to R^4$ 满射，交换子必然全为零。

## 3　区间测试

取 $3\le l\le\lfloor r/2\rfloor-1$，令 $I_l$ 为 $[l,r-l]$ 的示性函数。取 $f=I_l$，置 $p=\langle Cf\rangle$，$h=f-p$。定义 $u=H_1,\ z=H_2$，以下只选 $0<z-11u/5\le9u/5$ 的区间。直接相减得
$$
 p=1-2\sum_{i<l}c_i,\quad u=c_l-c_{l-1},\quad
 z=u+c_{l+1}-c_{l-2},\quad z/u=\frac{(r+1)(r+2)}{(l+1)(r-l+2)} .
$$

因 $\binom{r-1}{q-1}+\binom{r-1}q=C_q$，这两个数组在关于 $r/2$ 对称的 $h$ 上积分均为零。因此 $\langle Vh\rangle=\langle Eh\rangle$。用 $E$ 的对称性将 $h$ 换成 $(h+h_1)/2$，后者从两端向中心非减。由上节的比值单调性，按 $D^0$ 加权用反向 Chebyshev 不等式，得
$$
 \langle Vh\rangle\le \rho(v-d/2),\qquad
 \rho=\frac{\langle D^0h\rangle}{\langle D^0\rangle}
 =\frac{2(c_{l-1}-(1-p)\kappa)}{1-2\kappa}. \tag{5}
$$
两端额外的 $E_1,E_r$ 上测试函数取最小值，故不影响上界。最后的等式由
$\binom{r-1}q-\binom{r-1}{q-2}=C_q-C_{q-1}$
在左半边求和得到，特别地 $\sum D^0_q=2^{r-1}-C_{\lfloor r/2\rfloor}$。

按 [ASYMPTOTIC §2、§6](ASYMPTOTIC.md)，$P_i(q)/C_q$ 非增。其在二项分布下对中位数的平均绝对偏差为 $-L(P_i)$，且
$$
 -L(P_2+P_3)\le 2\kappa+f_2+f_3 .
$$
后一式也可直接用 $-L(C^+)\le2\kappa$ 和 $G+G^*,J,Z$ 各自的反射中心不低于 $r/2$。令 $\eta=\max(p-u,1-p+z)$，则 $h_i+H_i$ 对二项分布中心化，绝对值至多 $\eta$（$i=1,2$）。各减去对应的中位数倍 $C$，得
$$
 -\langle P_2 h_2+P_3 h_1\rangle\le
 z\langle P_2\rangle+u\langle P_3\rangle+
 \eta(2\kappa+f_2+f_3).
$$
因此 (3) 化为
$$
 (t+x+y)z+(u_3-t-v-y-f_4)u
 \le \rho(v-d/2)+\eta(2\kappa+b/2). \tag{6}
$$
这里 $b=2^{-r}b(X)$，$x=\langle X'\rangle,w=\langle W'\rangle,u_3=\langle U\rangle$，用到了 $\ell=t+v+w+y+f_4$ 以及 $2(f_2+f_3+f_4)+f_5\le b$。

## 4　从 (6) 到统一常数

反设 $b\le1$。置 $F=F_2+F_3+F_4,\ R_0=4g+5j_6/2+3\langle Z\rangle/2$。由 [ASYMPTOTIC (7)–(9)](ASYMPTOTIC.md)，
$$
 t+x+y=n-1+2^{-r}-f_2-g-j_6,\qquad
 v\le2t+2-2A(F)-4w-6y-2R_0 .
$$
记 $\Delta=v-d/2$。还有 $2(v-\Delta)=d\le\ell=t+v+w+y+f_4$。将 $v\le t+w+y+f_4+2\Delta$ 的四倍加到上一行第二式，得到
$$
 5v\le6t-2y+4f_4+8\Delta+2-2A(F)-2R_0 .
$$
这一步消掉了 $w$。置 $a_0=z-11u/5$，则 (6) 的左侧至少为
$$
 (t+x+y)a_0-
 \left(\tfrac95 f_4+\tfrac85\Delta+\tfrac25-\tfrac25 A(F)-\tfrac25 R_0\right)u ,
$$
这里丢掉的 $x,y,u_3$ 项均非负。因 $a_0\le9u/5$ 且 $g+j_6\le2R_0/5$，用 [ASYMPTOTIC (8)](ASYMPTOTIC.md) 得
$$
 \tfrac25R_0u-(g+j_6)a_0\ge-\tfrac8{25} R_0u
 \ge -\tfrac8{25}(1-A(F_2+F_3))u .
$$
又 $f_2+f_4\le1/2$。若 $2A(F)$ 和 $2A(F_2+F_3)$ 都不小于 $(n/r)D_r$，由 $n\ge r$ 得
$$
 \frac nr\,\left[(r-1)a_0+\left(\tfrac9{25}D_r-\tfrac{81}{50}\right)u-\eta(2\kappa+1/2)\right]
 \le (\rho+\tfrac85u)\Delta. \tag{7}
$$

取 $M=6+2/\kappa$。总有 $0\le F_q\le MnC_q$。确实同一前稿 (7)、(9)、(10) 及 $-A(F)\le r/4$ 给出
$$
 \kappa s\le2n+2+r/2+\sqrt r/2+1\le 3n,\quad
 m\le s/2+2(n+1+r/4)/3+1/2\le s/2+n,\quad
 \ell\le3n+1/2+r/2 .
$$
故 $n+m+\ell\le Mn$。对 $2A(F)r/n$ 和 $2A(F_2+F_3)r/n$，只需在总质量至多 $1/2$、各点容量 $Mr c_q$ 下，求权重 $2q-r$ 的最小加权和。按下标从小到大装入质量得到 $D_r$。

统一取 $l=\lfloor(r+1-\sqrt r)/2\rfloor$。当 $49\le r<1024$，[程序](center_check.py)逐秩核验 $0<a_0\le9u/5$、$\rho>0$，且 (7) 的方括号严格大于 $(7/5)(\rho+8u/5)\sqrt r$。只需有理数，最后一步先比较正负再平方。

当 $r\ge1024$，用 $q<r/3$ 的二项尾界 $\exp(-r/18)$，可直接取 $D_r=-0.17r$，因为 $rM\exp(-r/18)<1/300$。后一个不等式用 $0.79/\sqrt r\le\kappa\le0.81/\sqrt r$（中央二项式的 Wallis 界），在起点成立，此后相应上界递减。以下核对其余常数。

* 写 $j=\lfloor r/2\rfloor-l\le(\sqrt r+1)/2$。连乘相邻二项系数比值得 $\log(\kappa/c_l)\le j(j+1)/(\lfloor r/2\rfloor-j+1)\le (\sqrt r+1)(\sqrt r+3)/(2\sqrt r(\sqrt r-1))<0.583$。于是 $c_l>\kappa/1.8$，由 $u=c_l(r-2l+1)/(r-l+1)$ 得 $ru>0.84$。令区间长度 $L=r-2l+1\in[\sqrt r,\sqrt r+2)$，则 $p>0.43$。由 $z/u$ 的公式及 $(l+1)(r-l+2)=((r+3)^2-L^2)/4$ 得 $3.98<z/u<4$。
* 写 $\epsilon=r\bmod 2$。对 $q\le r/2$，由 $c_{q-1}/c_q=(1-\theta)/(1+\theta)$，$\theta=(r-2q+1)/(r+1)$，取对数用 $\log((1-\theta)/(1+\theta))\le-2\theta$ 逐步累加，得
$$
 c_q/\kappa\le\exp(-x_q),\qquad x_q=\frac{(r-2q)^2-\epsilon}{2(r+1)}.
$$
  对称性将此式延至全区间。于是 $c_{l-1}\sqrt r\le0.81\exp(-1/2)<0.492$，$c_l\sqrt r\le0.81\exp(-((\sqrt r-1)^2-1)/(2(r+1)))<0.51$，故 $ru<1.1$。
* 在区间内 $0\le x_q<0.57$，凸性给出 $\exp(-x_q)\le1-0.75x_q$。用 $(r-2q)^2$ 的区间均值 $(L^2-1)/3$ 得
$$
 p\le \kappa L\left(1-\frac{L^2-4}{8(r+1)}\right)<0.755 .
$$
  从而 $\eta<0.755$。此外 $\rho\sqrt r\le 2(0.492-0.245\cdot0.79)/(1-1.62/32)<0.63$。所以 $(\rho+8u/5)\sqrt r<0.685$。这里无需 $\rho>0$，因 $\Delta\ge0$，可直接用其上界。
* (7) 的方括号至少为
$$
 0.84\left(1.78(1-1/1024)-0.36\cdot0.17-1.62/1024\right)
 -0.755(1/2+1.62/32)>1.02>\tfrac75\cdot0.685 .
$$

故反设迫使 $\Delta>7n/(5\sqrt r)$，证明 (1)。

## 5　用两个区间改进渐近常数

写 $\phi$ 为标准正态密度，$p_t=\int_{-t}^t\phi(x)\,dx$。对 $0<A<B$，定义
$$
 c=\frac{p_B-p_A}{1-p_B},\qquad
 J=4((1+c)B\phi(B)-A\phi(A)),\qquad
 L_*=4((1+c)\phi(B)-\phi(A)),\qquad
 K_\gamma(A,B)=\frac{\gamma J-\max(1,c)/2}{L_*}.
$$
仅用 $(A,B)=(0.80,1.25),(1.06,1.46)$，两组的 $J,L_*$ 分别约为 $(0.9043,0.3063)$、$(0.6437,0.1916)$，均严格为正。也可直接用指数函数的交错级数至十二次并积分来验证这些符号。

记 $I(t)=\mathbf1_{\{|2q-r|\le t\sqrt r\}}$，$P_t=\langle C I(t)\rangle$。令 $\varepsilon=r^{-1/4}$，取
$$
 c_r=\frac{P_B-(1-\varepsilon)P_A}{1-P_B},\qquad
 h=(1+c_r)I(B)-(1-\varepsilon) I(A)-c_r.
$$
此时 $\langle Ch\rangle=0$，从外侧向中心依次取 $-c_r,1,\varepsilon$。用原来的 $u=H_1,z=H_2$，并仍取 $\rho=\langle D^0h\rangle/\langle D^0\rangle$。由局部中心极限定理或 Stirling 公式，单个 $I(t)$ 在左端点 $l_t$ 有 $\sqrt r\,c_{l_t}\to2\phi(t)$。由第 3 节各式线性组合并用 $c_r\to c$，得
$$
 ru\to J,\qquad rz\to4J,\qquad \rho\sqrt r\to L_* .
$$
此处 $h$ 已不单调，但 (5) 的首个不等式仍成立。因为 $\rho=o(\varepsilon)$，当 $r$ 足够大时，$(h+h_1)/2-\rho$ 从两端向中心只从负变正一次。它关于 $(r+1)/2$ 对称，对 $D^0$ 的加权总和为零。乘上由两端向中心非增的 $E_q/D_q^0$ 并求和，结果非正，只需在变号处减去一个共同的比值。额外两端贡献也非正。故 (6) 仍可用，只需取 $\eta=\max(1,c_r)+|u|+|z|$。

由第 4 节的多项式容量界和二项尾估计，$A(F),A(F_2+F_3)=o(n)$。具体地，固定任意 $\delta>0$，距中心超过 $\delta r$ 的尾部绝对矩至多 $O(nrM\exp(-2\delta^2 r))$，中间部分至多 $\delta r/2$。于是 $R_0=o(n)$，$t+x+y=n-o(n)$。直接用第 4 节 $5v$ 的上界代入 (6)，将 $\Delta$ 项移到右侧，再乘 $r/n$，得到
$$
 \tfrac95 J-o(1)\le
 (L_*+o(1))\frac{\sqrt r}{n}\Delta+\max(1,c)/2 .
$$
这里用到 $r/n\le1$，不需要 $z/u\le4$。若 $v=o(n)$，直接用 $t+y\le n$，(6) 左侧至少为 $n(z-u)-o(n/r)$，故 $9/5$ 可换成 $3$。分别代入上述两组参数得到 (2) 和它的加强。

[有限检查](center_check.py)对每个基本箭头核对 (3)，并复算 (5) 的二项式求和及有限区间的严格常数。后文的[消元测试](schur_check.py)另在小型对称矩阵族上直接检查消元余量、对偶性和集中度。两个程序均不代替证明。
