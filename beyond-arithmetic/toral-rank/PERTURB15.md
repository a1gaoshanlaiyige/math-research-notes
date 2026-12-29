# 第四列杯积的任意线性扰动与两个核的比较

沿用[中央区间稿](BALANCE.md)的主环面丛 $T^u\to X\to B$。底为连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。令 $W=H^2(B;\mathbb C)$，$n=\dim W\to\infty$，$E=H^4(B;\mathbb C)$，$\ell=\dim E$。不限制陈类秩或奇次总维数。

## 1　容许扰动的条件

写 $\mu(w)(x,y)=\int_B wxy$。取比较族 $\mu_0:W\to\operatorname{Hom}(E,E^*)$，允许对源和靶分别选基使比较族分成矩形块的直和，每块所用方向数（该块作为 $W$ 上线性映射的秩）至多为固定正整数 $D$。允许零块和随 $n$ 增长的块数。对任一矩阵族 $M$ 定义
$$
 d_q(M)=\sum_i M(e_i)\otimes\iota_{e_i^*}:
 E\otimes\Lambda^qW\longrightarrow E^*\otimes\Lambda^{q-1}W,\qquad
 v(M)=2^{-n}\sum_q\operatorname{rank}d_q(M).
$$
其中 $(e_i)$ 是 $W$ 的基，$(e_i^*)$ 是对偶基。记
$$
 \Delta=\mu-\mu_0,\qquad \rho=\limsup\frac{v(\Delta)}{\sqrt n}.
$$

**定理（工作稿）。** 若 $D\le10$，则
$$
 \boxed{\displaystyle
 \liminf\frac{b(X)}{2^u}\ \ge\ 1.26129-0.946(D+2)\rho .} \tag{1}
$$
若 $D\le2$，可将 $1.26129$ 改成 $3.42858$。特别地，

* 当 $D\le10$ 且 $v(\Delta)=o(\sqrt n)$ 时，下极限至少为 $1.26129$。$\rho\le0.022$ 仍给出下极限严格大于 $1.011$。
* 当 $D\le1$ 时，取另一窗宽可得 $\rho\le0.9$ 蕴含下极限严格大于 $1.010$。

若 $\Delta(w)$ 仅在固定的 $a_n$ 行或 $b_n$ 列内可能非零，先删列再删行，得 $v(\Delta)\le a_n+b_n$。若逐个矩阵均有 $\operatorname{rank}\Delta(w)\le r_n$，也有 $v(\Delta)\le2r_n$。事实上，取 $\Delta(w_*)$ 的秩最大，变基使其只有左上角的单位块。对 $\Delta(w_*)+t\Delta(w)$ 中包含该单位块的加边子式取一次项，得到 $\Delta(w)$ 右下角恒为零。允许其余位置任意耦合各块，真实杯积无须同时分块。

[分块稿第 5 节](WINDOWBLOCK.md)直接对逐次秩变化取绝对值。本稿先比较两个核，再利用中央区间关于左右的对称性，得到 $1/\sqrt n$ 的附加因子。

## 2　核的两个商

令 $M=\mu,M_0=\mu_0$，也允许一般同型矩阵族。记
$$
 K_q=\ker d_q(M),\quad K_q^0=\ker d_q(M_0),\quad J_q=K_q\cap K_q^0,\quad
 U_q=\dim(K_q^0/J_q),\quad Z_q=\dim(K_q/J_q).
$$
则
$$
 S_q=\operatorname{rank}d_q(M)-\operatorname{rank}d_q(M_0)=U_q-Z_q,\qquad
 U_q,Z_q\le\operatorname{rank} d_q(\Delta). \tag{2}
$$
两者分别是 $d_q(\Delta)$ 在 $K_q^0,K_q$ 上的秩。记 $C(r,j)=\binom rj$，越界为零。我们有
$$
 \frac{U_q}{C(n-D,q)}\ \text{在 }0\le q\le n-D\text{ 上非减},\qquad
 \frac{Z_q}{C(n,q-1)}\ \text{在 }1\le q\le n+1\text{ 上非增}. \tag{3}
$$

先证第二条。$Z_q$ 是 $d_q(M_0)K_q$ 的维数。核对单收缩封闭，矩阵收缩与单收缩反交换，故这些像在靶外次数 $q-1$ 上也对单收缩封闭。对 $L_i\subset F\otimes\Lambda^i\mathbb C^r$ 的此类子空间族，有 $i\dim L_i\le(r-i+1)\dim L_{i-1}$。这是对正交基求收缩范数平方和，再用伴随的外乘算子反向计数。因此维数除以对应二项式系数非增。

再证第一条。在 $K^0$ 中按比较块逐块加入源。对其中方向数为 $d$ 的一块，选 $W=B'\oplus P$，$\dim B'=d$，此块在 $P$ 上消失。其核为 $\bigoplus_{j=0}^d L_j\otimes\Lambda^{q-j}P$，$L_j$ 是仅在 $B'$ 上计算的该块核。逐个 $j$ 加入这些直和项，对 $d(M)$ 的像，每步模去此前的像。此前的整块核对全部单收缩封闭，当前块已加的各项至少对沿 $P$ 的单收缩封闭，故本步映射的核对沿 $P$ 的收缩封闭。于是秩增量除以 $C(n-d,q-j)$ 随 $q$ 非减。各步的增量之和正是 $U_q$。当 $j\le q<n-D$ 时，
$$
 \frac{n-d-q+j}{q+1-j}\ \ge\ \frac{n-D-q}{q+1},
$$
故每个增量除以 $C(n-D,q)$ 也非减，$q<j$ 时增量为零。各块的坐标系无须相同。

## 3　右半边的比较

取常数 $a>0$，令 $I=\{q:|2q-n|\le a\sqrt n\}$，$p_n=2^{-n}\sum_I C(n,q)$，$\psi(q)=\mathbf1_I(q)-p_n$，并令
$$
 \Psi(q)=\tfrac12(\psi(q)+\psi(q-1)),\qquad
 \omega(q)=\mathbf1_{\{q>(n+1)/2\}}+\tfrac12\mathbf1_{\{q=(n+1)/2\}}.
$$
$\Psi$ 关于 $(n+1)/2$ 对称，在右半边非增。用 $\langle R\rangle=2^{-n}\sum_q R_q$。将 $U,Z,S$ 分别与对转置族 $M^{\mathsf T},M_0^{\mathsf T}$ 作同样构造的量取平均，下文均指平均表。转置在外代数对偶下将秩表反射为 $q\mapsto n+1-q$，所以 $S$ 对称，$\langle\Psi S\rangle$ 不变。(2) 的上界相应换成扰动秩表与反射表的平均，(3) 保持成立。

记 $\varphi$ 为标准正态密度，$p=\int_{-a}^a\varphi(x)\,dx$，$A=a\varphi(a)$，$\sigma=2\varphi(a)-2\varphi(0)(1-p)>0$。正性可由 $(1-p)e^{a^2/2}=2\int_0^\infty\varphi(t)e^{-at}\,dt<1$ 得到。写 $B^+_q=C(n-D,q)$，$B^-_q=C(n,q-1)$，定义右半边的均值
$$
 e^\pm=\frac{\langle\omega\Psi B^\pm\rangle}{\langle\omega B^\pm\rangle}.
$$
则
$$
 \sqrt n\,e^+\to(D+1)\sigma,\qquad
 \sqrt n\,e^-\to-\sigma. \tag{4}
$$
第一式即[中央区间稿式 (10)](BALANCE.md)取 $c=D,j=0$，该平移计算对任何固定 $D$ 成立。第二式中 $B^-$ 是 $C(n,q)$ 关于 $(n+1)/2$ 的反射，而 $\langle\Psi C(n,\cdot)\rangle=O(1/n)$。两半边的二项质量均趋于一半，故第二式由 $D=0$ 的第一式得到。

用 (3) 在右半边作加权协方差比较，得
$$
 \langle\Psi S\rangle
 =2\langle\omega\Psi(U-Z)\rangle
 \le 2e^+\langle\omega U\rangle-2e^-\langle\omega Z\rangle . \tag{5}
$$
当 $q>n-D$ 时，对充分大的 $n$，额外的 $U_q$ 乘的是 $-p_n\le e^+$，故不影响上界。这一步需要 $Z$ 的单调方向与 $U$ 相反。

由 (3) 对 $Z$ 使用递增的 $\omega$，有
$$
 2\langle\omega Z\rangle\le (1+O(n^{-1/2}))\langle Z\rangle.
$$
这里 $B^-$ 的右半边质量与一半的差至多是有界个中心格的质量。由 $S$ 的对称性，$2\langle\omega U\rangle-\langle U\rangle=2\langle\omega Z\rangle-\langle Z\rangle$。将这些估计代回 (5)，得到
$$
 \boxed{\displaystyle
 \langle\Psi S\rangle
 \le\frac{\sigma}{\sqrt n}\big((D+1)\langle U\rangle+\langle Z\rangle\big)
       +o\left(\frac{\langle U\rangle+\langle Z\rangle}{\sqrt n}\right).} \tag{6}
$$
余项表示一个与矩阵无关的趋零系数乘所示量。两个平均秩都可用 $v(\Delta)$ 控制。这一估计对任意矩形矩阵族也成立。

## 4　应用于主环面丛

取 $p>1/2$。沿[分块稿](WINDOWBLOCK.md)的补齐比较，记补齐后总 Betti 数除以 $2^n$ 为 $b\le b(X)/2^u$。只需考虑 $b$ 有界、$\rho<\infty$ 的子列。记 $V_q=\operatorname{rank}d_q(\mu)$，$V^0_q=\operatorname{rank}d_q(\mu_0)$。由分块稿式 (3) 和第四列对偶，
$$
 \langle\Psi V\rangle=\langle\psi V\rangle
 \ge A(16-4\ell/n)-pb/2-o(1).
$$
这里中央区间的计算对所取的固定 $a$ 均成立。由体积和一阶矩有 $\ell\le3n+o(n)$ 和 $v(\mu)\le2\ell/3+o(n)$。因为秩差至多为扰动秩，$v(\mu_0)\le2\ell/3+o(n)$ 仍成立。对比较族应用分块稿第 2 至 5 节的卷积估计，记 $K_D=\max_{1\le d\le D}\kappa_d$，有
$$
 \langle\Psi V^0\rangle\le (A K_D+o(1))\,v(\mu_0)/n .
$$
因此若 $\lambda=\min(3,\limsup\ell/n)$，
$$
 \liminf\frac{b(X)}{2^u}\ge
 \frac2p\left[A\left(16-(4+2K_D/3)\lambda\right)-\sigma(D+2)\rho\right]. \tag{7}
$$
取 $a=27/40$，$K_{10}=244/193$、$K_2=0$，且 $2\sigma/p<0.946$，得到 (1)。$D=1,\rho\le0.9$ 的推论取 $a=1$。

## 5　块三角矩阵可以只计实际增加的秩

若 $M$ 保持两侧的有限过滤，取 $M_0$ 为伴随分次，假设每个分次层分成至多用 $D$ 个方向的块。此时 (7) 中的 $(D+2)\rho$ 可以改成
$$
 (D+1)\limsup\frac{v(M)-v(M_0)}{\sqrt n}.
$$
这允许非对角部分本身有很大秩。具体地，按过滤顺序加入第 $i$ 层源，每步模去此前的像。投影到第 $i$ 层靶时，先得到本层对角的像。多出的秩恰为本层对角核映入先前靶再模去此前像的秩。这个先前像对单收缩封闭，所以第 2 节对 $U$ 的证明逐层适用。秩差表本身满足 (3) 第一条。转置时反向排列两侧过滤，同样成立。于是可以在 (5)、(6) 中用平均差表代替 $U$，取 $Z=0$。实际增加的秩也可以按[分块稿第 5 节](WINDOWBLOCK.md)的商维数公式计算。

[复算程序](perturb15_check.py)检验比较核、单调性、反射与协方差不等式，也对带过滤的矩阵直接核验差表，并用有理区间复核常数。一般证明及所引主丛模型仍待审阅。
