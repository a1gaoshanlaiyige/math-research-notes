# 十维反例的必要条件与微分秩的一阶矩

设 $T^r\to X\to B$ 为主丛，底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。以下假设陈类有理线性无关，记

$$
(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad
p=m-\frac{s}{2},\qquad
\kappa=2^{-r}\binom r{\lfloor r/2\rfloor}.
$$

**定理（工作稿）。** 设 $r\ge25$，$E=\sqrt{\frac r2\log(6n\sqrt r)}$，取自然对数。若 $b(X)<2^r$，则必须同时满足

$$
\boxed{\begin{aligned}
n+p-\frac{13}6-\frac E3 &< \ell,\\
\ell+3|p|+\kappa s &< 3n+\frac12+E,\\
n+m+\ell &< 3n\sqrt r.
\end{aligned}} \tag{1}
$$

任意一条失败即可推出环面秩下界。较小秩见[前篇](FRONTIER.md)。不独立时，按[八维第 1 节](EIGHT.md)换成独立秩再应用本结论。这里对 $m,\ell,s$ 的增长速度没有预设。

因为 $n\ge r$，所以 $E/n\to0$ 对所有这些参数一致成立。若一列反例满足 $r\to\infty$，取子列使 $(p/n,\ell/n,s/(n\sqrt r))\to(P,L,S)$，则

$$
1+P\ \le\ L\ \le\ 3-3|P|-\sqrt{2/\pi}\,S. \tag{2}
$$

这里用到中心二项式系数的 Stirling 渐近式。特别地，$-1\le P\le1/2$，$s=O(n\sqrt r)$。例如 $p=0$ 时，渐近上只有 $1\le L\le3$ 还可能有反例。即使 $p=0$，随 $s$ 增大，区间上端仍会降低。本文尚未排除区间内部。

## 1　为什么取一阶矩

令 $C_q=\binom rq$，越界取零。对任一有限支撑序列 $D=(D_q)$，写

$$
\langle D\rangle=2^{-r}\sum_q D_q,\qquad
A(D)=2^{-r}\sum_q(q-r/2)D_q.
$$

若 $D_q/C_q$ 在 $[0,r]$ 上非减，且 $D$ 在区间外为零，便有 $A(D)\ge0$。更一般地，对于任一实数轴上的 1-Lipschitz 函数 $\phi$ 和 $Q\sim\operatorname{Bin}(r,1/2)$，

$$
\left|\langle\phi D\rangle-\mathbb E[\phi(Q)]\langle D\rangle\right|\le A(D). \tag{3}
$$

取独立同分布的 $Q'$，记 $d(q)=D_q/C_q$。左端为 $\frac12|\mathbb E[(\phi(Q)-\phi(Q'))(d(Q)-d(Q'))]|$，由单调性可用 $\phi(q)=q$ 的情形控制。

对于[前篇微分表](RELAXATION.md)中的任一箭头，设其页数为 $i$，$D_q$ 为源纤维次数 $q$ 的秩。对偶箭头的秩为 $D^*_q=D_{r+i-1-q}$，因而

$$
A(D)+A(D^*)=(i-1)\langle D\rangle . \tag{4}
$$

这一步把纤维次数的偏移转换成了微分秩的系数。

## 2　配对消元

下表将各类秩序列记为大写字母，相应小写字母表示 $\langle D\rangle$。同一字母加星号表示 (4) 的反射。$V,Z,H$ 自对偶。$H$ 在这里指微分秩序列。

| 源底次数 | $d_2$ | $d_3$ | $d_4$ | $d_5$ | $d_6$ |
|---|---|---|---|---|---|
| 2 | $T$ | $X$ | $Y$ | $G$ | $H$ |
| 3 | $U$ | $W$ | $Z$ | $G^*$ | |
| 4 | $V$ | $W^*$ | $Y^*$ | | |

$F_i(q)$ 表示底次数 $i$、纤维次数 $q$ 的最终维数，$f_i=\langle F_i\rangle$。记 $D^+_q=D_{q+1}$，此处只取 $0\le q\le r$。逐列相减，

$$
\begin{aligned}
F_2&=nC-C^+-T-X-Y-G-H,\\
F_3&=mC-U-W-Z-G^*,\\
F_4&=\ell C-T^+-V-W^*-Y^*.
\end{aligned} \tag{5}
$$

第五列只与第二、三列配对，有

$$
F_5(q)=sC_q-U_{q+1}-U_{r-q+1}-X_{q+2}-X_{r-q+2}. \tag{6}
$$

置 $\epsilon=2^{-r}$，$a=n-1+\epsilon$，$d=1-(r/2+1)\epsilon$，$F=F_2+F_3+F_4$。则

$$
\begin{aligned}
a&=t+x+y+g+h+f_2,\qquad m=u+w+z+g+f_3,\\
\ell&=t+v+w+y+f_4,\qquad s/2=u+x+f_5/2,\\
2^{-r}b(X)&=2\epsilon+2\langle F\rangle+f_5.
\end{aligned} \tag{7}
$$

第二、三列从 $E_3$ 页起无新入射。对这两列，每一步累积出射秩除以 $C_q$ 均非减。具体地，取原始 $E_2$ 列中通过各步出射核的原像，第二列始终把最初来自零列的像保留在内。原像的余维正是累积出射秩。由[九维第 2 节](NINE.md)的环面余作用，原像在每个单收缩下封闭。若原像维数为 $k_q$，则 $qk_q\le(r-q+1)k_{q-1}$，即 $k_q/C_q$ 非增。下文只用到

$$
T,\quad T+X,\quad T+X+Y,\quad U,\quad U+W
$$

这五个序列满足 (3)。

记 $R=\frac52 h+4g+\frac32 z$。在 (5) 的前两行上取一阶矩相加，因 $-A(C^+)=d$，得到

$$
R+A(T+X+Y)+A(U+W)=d-A(F_2+F_3).
$$

故

$$
R\le d-A(F_2+F_3). \tag{8}
$$

再加上第四列，利用 $A(T^+)=A(T)-t$ 及 (4)，得到精确恒等式

$$
\frac v2+2w+3y+R
 +A(T)+A(T+X)+A(U)=t+d-A(F). \tag{9}
$$

## 3　第五列怎样限制奇次上同调

令 $\phi(q)=|q-r/2|$，$\mu=\mathbb E\phi(Q)$。一个单位平移的代价恰为中央概率，

$$
\mathbb E\phi(Q-1)-\mu=\kappa,\qquad
\mathbb E\phi(Q-2)-\mu\ge2\kappa .
$$

第一式可在中心两侧分别相减，奇数秩时正中相邻的一个取值贡献零。第二式由凸性得到。

把 (6) 乘 $\phi(q)$ 求和并除以 $2^{r+1}$，再减去 (7) 中 $s/2$ 的等式乘 $\mu$。由 $\phi(r-q)=\phi(q)$，两边配对的项相同。用 (3) 处理 $U$ 和 $X=(T+X)-T$，并用 $\phi F_5\ge0$，即得

$$
\kappa u+2\kappa x\le A(U)+A(T+X)+A(T)+\mu f_5/2 .
$$

因 $u+x=(s-f_5)/2$，由 (9) 推出

$$
v+4w+6y+2R+\kappa s+2\kappa x
\le 2t+2d-2A(F)+(\mu+\kappa) f_5 . \tag{10}
$$

这就是 $s$ 与 $2m$ 极接近时仍能独立控制 $s$ 的原因。

## 4　把永久格的一阶矩化为显式误差

下文反设 $b(X)<2^r$。暂记 $N=n+m+\ell$，$E_N=\sqrt{(r/2)\log(2N)}$，$\lambda=\sqrt{8\log(2N)/r}$。

任取 $0\le D_q\le NC_q$，且 $b=2\langle D\rangle\le1$。若 $b>0$，以 $D_q/\sum D_i$ 为概率权重对指数函数应用 Jensen 不等式，结合

$$
\mathbb E e^{\lambda(r/2-Q)}
=\cosh(\lambda/2)^r\le e^{r\lambda^2/8},
$$

就有

$$
-2A(D)\le\frac b\lambda\left(\log\frac{2N}{b}+\frac{r\lambda^2}{8}\right)
\le bE_N+\frac{1-b}{\lambda}.
$$

最后一步利用 $-b\log b\le1-b$；$b=0$ 时结论显然。由 $\mu\le\sqrt r/2$，$\kappa\le1$，及 $N\ge r\ge25$，可得 $\mu+\kappa+1/\lambda\le E_N$。取 $D=F$ 及 $D=F_2+F_3$，由 (7) 得

$$
-2A(F)+(\mu+\kappa)f_5\le E_N,\qquad
-2A(F_2+F_3)\le E_N. \tag{11}
$$

## 5　取出参数下界和上界

先用 (7) 消元，

$$
a+p-\ell+v=2g+h+z+f_2+f_3-f_4-f_5/2
\le \tfrac23 R+f_2+f_3 .
$$

由 (8)、(11) 和 $f_2+f_3<1/2$，得到

$$
\ell> n+p+v-\frac{13}6-\frac{E_N}3. \tag{12}
$$

上界要同时用到两个符号。将 (7) 代入下列各式左端，有

$$
\begin{aligned}
\ell+3p-3a&=v-2t+4w-6x-2y+3z-3h+f_4+3f_3-3f_2-3f_5/2,\\
\ell-3p-3a&=v-2t-2w-2y-3z-6g-3h+f_4-3f_3-3f_2+3f_5/2.
\end{aligned}
$$

使用 (10) 和 (11)，两行的 $f_i$ 项各自小于 $3/2$，又 $3a+2d=3n-1+(1-r)\epsilon$，故

$$
\ell+3|p|+\kappa s+2\kappa x+8(y+g+h)<3n+\tfrac12+E_N . \tag{13}
$$

最后消去根号中的未知参数。中央概率满足 $\kappa\ge1/\sqrt{2(r+1)}$，偶数行从 $r=2$ 按相邻偶数行比值 $(r+1)/(r+2)$ 归纳得更强的 $1/\sqrt{2r}$，奇数行与下一行的概率相同。由 $\kappa\le1/2$ 和 (13)，

$$
N=n+p+s/2+\ell
\le n+\frac{3n+1/2+E_N}{2\kappa}.
$$

若 $N\ge N_0=3n\sqrt r$，右端除以 $N$ 后关于 $N$ 递减。在 $N_0$ 处有 $E_{N_0}=E\le n/2$，因为 $\log(6n^{3/2})\le n/2$。于是这个比值至多为

$$
\frac{1}{3\sqrt r}+
\frac{3.5+1/(2n)}{3}\sqrt{\frac{r+1}{2r}}<1,
$$

矛盾。这就证明了 $N<N_0$。将 $E_N$ 替换为 $E$，(12)、(13) 即给出 (1)。此外 (8) 给出 $R<1+E/2$。因此任何反例中，所有 $d_5,d_6$ 及自对偶的 $d_4^{3,*}$ 的总秩之和都小于 $(1+E/2)2^r$，相比自然规模 $n2^r$ 为低阶。

[asymptotic_check.py](asymptotic_check.py) 以形式变量逐项检验 (5) 至 (9) 的消元及后续常数，另在单调函数的阶跃基上复核 (3) 的使用。程序不代替自然性和一般秩证明。

## 6　中心格检验与更强的增长限制

还可以从 (5)、(6) 再抽出两个对大秩有效的结论。下面的极限均沿 $r\to\infty$ 的任意主丛序列，仍要求陈类独立。置

$$
\tau=\frac{T_{\lfloor(r+1)/2\rfloor}+T_{\lceil(r+1)/2\rceil}}{2^{r+1}} .
$$

**命题。** 若 $b(X)/2^r$ 有界，则 $s=o(n\sqrt r)$ 且 $m=o(n\sqrt r)$。因此 (2) 中实际只能有 $S=0$。若 $\tau\to0$，则最终必有 $b(X)>6\cdot 2^r$。

[短附录](SLICE.md)将中心格检验用于去掉两个方向后单个杯积秩很小的情形。

以下简记 $b=b(X)/2^r$。只需讨论 $b$ 有界的情形，因为第二句话若失败，可转到 $b\le6$ 的子列。第 4 节同一 Jensen 估计给出 $-A(F),-A(F_2+F_3)\le O(\sqrt{r\log(2N)})$。这里 $2\langle F\rangle$ 有界，$-x\log x$ 在有界区间上有界即可。重复 (12)、(13) 的消元，得

$$
\ell+3|p|+\kappa s\le3n+O(1+\sqrt{r\log(2N)}).
$$

仍有 $N<3n\sqrt r$ 对充分大的 $r$ 成立。确实，在 $N_0=3n\sqrt r$ 处，误差是 $o(n)$，且将右侧除以 $N$ 后的相应上界递减，与第 5 节相同。于是 $\ell\le3n+o(n)$，$m+s=O(n\sqrt r)$，(8) 还给出 $R=o(n)$。

### 6.1　用中位数控制平移误差

记 $L(D)=\langle\operatorname{sgn}(q-r/2)D_q\rangle$，其中 $\operatorname{sgn}(0)=0$。若 $D_q/C_q$ 单调，取其中位数 $c$（按 $C_q/2^r$ 加权），则

$$
\langle|D-cC|\rangle=|L(D)|,\qquad
\langle|D-\langle D\rangle C|\rangle\le2|L(D)|.
\tag{14}
$$

第一式按中心左右分开求和即可。令

$$
P_2=C^++F_2+G+H,\qquad P_3=F_3+G^*+Z,\qquad
J=L(T)+L(T+X)+L(U),\quad D_0=-L(P_2+P_3).
$$

$P_2=nC-(T+X+Y)$ 和 $P_3=mC-(U+W)$ 的比值非增，故 $D_0\ge0$。第 2 节还给出 $J\ge0$，同理第四列的原始 $d_2$ 核给出 $V_q/C_q$ 非减。对页数为 $i$ 的每对秩，$L(D)+L(D^*)$ 等于以 $\operatorname{sgn}(q-r/2)-\operatorname{sgn}(q-r/2-i+1)$ 加权的归一化和，故非负。特别地 $L(G+G^*+H+Z)\ge0$。又 $-L(C^+)\le2\kappa$，从而

$$
0\le D_0\le 2\kappa+f_2+f_3 .
$$

在 (5) 上求 $L$ 并相加，利用 $L(T^+)=L(T)-2\tau$，略去 $Y,W,G,H,Z$ 及其对偶的非负贡献，得到

$$
0\le J+L(V)\le2\tau+2\kappa+f_2+f_3+f_4. \tag{15}
$$

取固定的有界光滑函数 $\psi:\mathbb R\to\mathbb R$，偶对称，前三阶导数有界。写 $z_q=(2q-r)/\sqrt r$，记

$$
h(q)=\psi(z_q)-\mathbb E\psi(z_Q),\quad
h_i(q)=h(q-i),\quad c_r=\|h\|_\infty,\quad
H_i=-\langle C h_i\rangle .
$$

此处的 $h$ 是测试函数，与前文的微分总秩记号分开使用。令 $Z_0$ 为标准正态变量。由对称性消去一次项，再由 Taylor 展开和二项分布的中心极限定理，

$$
rH_i\longrightarrow -2i^2\mathbb E\psi''(Z_0)
=2i^2\mathbb E[(1-Z_0^2)\psi(Z_0)] . \tag{16}
$$

最后一步为两次分部积分。将 (6) 乘以 $h/2$，加上 (5) 的第四列恒等式并用 $h(q)=h(r-q)$，可得

$$
\begin{aligned}
mH_1+nH_2
={}&\langle Vh\rangle-\langle(P_2+P_3)h\rangle+\langle(F_4+F_5/2)h\rangle\\
&+\langle T(h_1-h_2)+W(h_2-h_1)+Y(h_3-h_2)\rangle\\
&+\langle P_2(h-h_2)+P_3(h-h_1)\rangle .
\end{aligned}\tag{17}
$$

第二、三行合计为

$$
O_\psi\left(\frac{t+w+y+\langle P_2+P_3\rangle}{r}
        +\frac{J+D_0}{\sqrt r}\right). \tag{18}
$$

事实上每个平移差的上确界为 $O_\psi(r^{-1/2})$，其二项均值由 (16) 为 $O_\psi(1/r)$。先扣除各序列的均值倍 $C$，再用 (14) 第二式。对于 $Y,W$，分别写作 $nC-P_2-(T+X)$ 和 $mC-P_3-U$ 即可。

### 6.2　中心乘法秩很小时的六倍下界

若 $\tau\to0$，则 $t=o(\sqrt r)$。在中心左边用 $T_q/C_q$ 非减，在右边用 $T_q/C_{q-1}$ 非增，分别以相邻中心值比较即可，因为这几个二项系数都与 $2^r/\sqrt r$ 同阶。后一个单调性来自 $d_2$ 的像在第四列收缩下封闭。

现在 (9) 给出 $w+y=o(n)$，而 $\langle P_2+P_3\rangle\le1+f_2+f_3+R=o(n)$。由 (15)，(18) 是 $o(n/r)$。第一行用 (14) 第一式和 $\langle Ch\rangle=0$，绝对值至多

$$
c_r[L(V)+D_0+f_4+f_5/2]\le c_r(2\tau+4\kappa+b) .
$$

选取 $\psi$ 为区间 $[-2/3,2/3]$ 示性函数的光滑偶逼近，取值在 $[0,1]$ 中，先固定逼近再令 $r\to\infty$。记 $\varphi$ 为标准正态密度，$\gamma=\Pr(|Z_0|\le2/3)$。由 (16)，当逼近趋于示性函数时，$rH_2$ 的极限值趋于 $8\cdot(4/3)\varphi(2/3)$，$rH_1$ 的极限值是其四分之一，$\limsup c_r$ 至多趋向 $\max(\gamma,1-\gamma)$。而

$$
8\cdot(4/3)\varphi(2/3)>3.29,\qquad
0.49<\gamma<0.534.
$$

可用 $0.398<\varphi(0)<0.400$ 和 $1-x^2/2\le e^{-x^2/2}\le1$ 核对。由于 $3.29>6\cdot0.534$，可固定一个逼近使 $H_1>0$ 且 $rH_2>6c_r$ 保有固定正余量。若 $b\le6$，将 (17) 乘 $r/n\le1$ 便矛盾。

### 6.3　排除 $s$ 与 $n\sqrt r$ 同阶的情形

一般情形有 $\tau\le n\kappa$，(7) 给出 $t+w+y=O(n)$，故 (18) 是 $O_\psi(n/r)$。由 (17) 得

$$
mH_1=\langle Vh\rangle+O_\psi(n/r).
$$

对 $q>r/2$，利用 $V_{r-q}=V_{q+1}$ 和 $V_q/C_q$ 非减，

$$
0\le V_q-V_{r-q}\le\ell(C_q-C_{q+1}).
$$

扣除中位数倍 $C$ 后，按 $q$ 和 $r-q$ 配对可得

$$
|\langle Vh\rangle|\le\ell\,2^{-r}\sum_{q>r/2}(C_q-C_{q+1})|h(q)|.
$$

取 $m/(n\sqrt r)$ 收敛到 $M$ 的子列。将上式用于 $mH_1$，两边乘 $\sqrt r/n$。因为 $\sqrt r(1-C_{q+1}/C_q)$ 在正半轴的有界 $z_q$ 区间上一致趋向 $2z_q$，并且至多为 $2z_q+2$，结合 $\mathbb E z_Q^2=1$ 控制尾部，得到

$$
2M\left|\mathbb E[(1-Z_0^2)\psi(Z_0)]\right|
\le 6\int_0^\infty z\varphi(z)|\psi(z)-\mathbb E\psi(Z_0)|\,dz .
$$

对任意固定 $a>0$，再以光滑函数逼近 $[-a,a]$ 的示性函数。左端为 $4Ma\varphi(a)$，右端至多为 $6[\varphi(a)+2\varphi(0)\varphi(a)/a]$，其中用到 $\int_a^\infty\varphi\le\varphi(a)/a$。让 $a\to\infty$ 得 $M=0$。最后由 $p=O(n)$ 得到 $s=o(n\sqrt r)$。

[复算程序](asymptotic_check.py) 还核对了 (15) 所用的平移式和 (17) 的线性恒等式。极限与收缩论证仍需数学审阅。
