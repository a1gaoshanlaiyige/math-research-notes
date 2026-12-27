# 用四阶矩提高临界点的全局下界

沿用 [RIGIDITY](RIGIDITY.md) 的记号，取 $k=s=2^d$、$e=1/s$。令 $d\to\infty$。本篇将临界点的下界提高到
$$
 \boxed{\displaystyle
 0.54558<\liminf\frac{M_{s,d}(1/s)}{D_R}
 \le\limsup\frac{M_{s,d}(1/s)}{D_R}\le\mathcal L(1)<0.54703 .}
$$
上界来自 [NOISE §6](NOISE.md)。当 $\eta\le1/115$ 时，[RIGIDITY §4](RIGIDITY.md) 的局部下界已经足够。以下证明其余规则的下极限至少为 $0.5455848$。这里用到了 $s\rho(x)=f(x)\le1$，其中 $\rho$ 是条件于错配的标签分布，$f$ 为错配概率函数。

## 1　拉格朗日陪集上的两个矩

用 $A$ 表示均匀拉格朗日陪集，用 $a,b,c,d'$ 表示相互独立的 $\rho$ 样本。记
$$
 X=s\rho(A),\qquad S=s^2\sum_x\rho(x)^3,\qquad
 t_{abc}=q(a+b)q(b+c)q(c+a),\qquad T=\mathbb E t_{abc}.
$$
由 Jensen 和 $s\rho\le1$ 有 $R^2\le S\le R\le1$，这里 $R=s\sum_x\rho(x)^2$。我们需要
$$
 \begin{aligned}
 \mathbb E X^3&=1+T+3R+S+O(1/s),\\
 \mathbb E X^4&\le1+8R+12R^2+4T+5S .
 \end{aligned}\tag{1}
$$

固定若干点，令其仿射张成空间的维数为 $j$。所有点同在 $A$ 中要求差向量张成的子空间全迷向。条件满足时相应概率为
$$
 \frac1s\prod_{i=0}^{j-1}(1+s/2^i)^{-1}.
$$
事实上，随机拉格朗日方向包含指定非零向量的概率为 $1/(s+1)$。已包含 $i$ 维全迷向空间时，取垂直商将 $s$ 换为 $s/2^i$，最后在 $s$ 个陪集中选中一个。计算 $m$ 阶矩时把此概率乘 $s^m$，再对 $m$ 个样本平均。

三个样本互异时 $j=2$，全迷向指示量为 $(1+t_{abc})/2$，故贡献为
$s^2\mathbb E[(1+t_{abc})\mathbf1_{\text{互异}}]/((s+1)(s+2))$。
恰有两个不同样本时贡献为 $3s(R-S/s)/(s+1)$，全相同时为 $S$。碰撞概率至多 $3R/s$，因而 (1) 第一行的绝对误差至多 $20/s$。

对四个样本，按仿射维数分解，去掉互异或线性无关条件时始终对非负式取上界。

* $j=3$ 时，三个差向量两两正交的指示量是
  $(1+t_{abc})(1+t_{abd'})(1+t_{acd'})/8$。
  乘上至多为 $8$ 的因子并展开，得此部分的贡献至多为 $1+4T+3T_4$。这里三项乘积为 $t_{bcd'}$，两项乘积为四边形上的符号积。设 $P(u)=\Pr(a+b=u)$。固定四边形的一对对角点，对另两点分别求平均，由 [TRIANGLE §2](TRIANGLE.md) 得
  $T_4=\sum_u P(u)\widehat\rho(u)^2\le R^2$，因为 $P(u)\le R/s$ 且 $\sum_u\widehat\rho(u)^2=sR$。
* $j=2$ 且恰有三个不同点时，重复的两个位置有六种选法。贡献至多 $6\mathbb E[s\rho(a)(1+t_{abc})]\le6(R+R^2)$。事实上，写 $U(z)=\mathbb E q(z+b)$，则
  $$
    \mathbb E_{b,c}t_{xbc}=-s^{-1}\sum_z q(x+z)U(z)^2\le R .
  $$
  对固定 $x,b,c$，将三项 $q$ 在 $z$ 上相乘求和得到 $-s\,t_{xbc}$，这是极化公式与椭圆符号和的直接结果。最后用 $\sum_z U(z)^2=sR$。
* $j=2$ 且四点互异时，必有 $a+b=c+d'$，故贡献至多 $2s\sum_uP(u)^2\le2R$。
* $j=1$ 时只有重数 $3+1$ 或 $2+2$，分别至多 $4S$ 和 $3R^2$。$j=0$ 时至多 $s^3\sum_x\rho(x)^4\le S$。

相加即得 (1)。

## 2　保留四点符号的平方和

令 $z=s\rho$，用 $\langle F\rangle=s^{-1}\sum_xF(x)$ 及对应内积。定义
$$
 (KF)(x)=-s^{-1}\sum_yq(x+y)F(y),\qquad u=Kz=-U,\qquad
 M=\langle z^4\rangle,\quad N=\langle u^4\rangle .
$$
由极化，$K$ 的不同行正交，故为正交算子。这里 $0\le z\le1$，$|u|\le1$，$R=\langle z^2\rangle=\langle u^2\rangle$，$S=\langle z^3\rangle$，而 $T=\langle u^3\rangle$ 由 [TRIANGLE §3](TRIANGLE.md) 得到。下面改进 (1) 中的三项。

* 维数为二且只有三个不同点时，刚才的符号项精确为
  $\mathbb E[z(a)t_{abc}]=\langle z^2 K(u^2)\rangle\le(M+N)/2$。
* 维数为二且四点互异时，保留全迷向条件。四点满足 $v=a+b=c+d'$ 时，$t_{abc}=\chi_v(a)\chi_v(c)$。把这些点都计入，包括重复点，得该部分的上界
  $$
    s\sum_v(P(v)^2+J(v)^2)\le R+N,\quad
    J(v)=\sum_x \rho(x)\rho(x+v)q(x)q(x+v).
  $$
  的确，$q(x)q(x+v)=q(v)\chi_v(x)$，故符号部分恰好给出 $J(v)^2$。由 $u(x)^2=\sum_vJ(v)\chi_v(x)$ 及 Parseval，$s\sum_v J(v)^2=N$。
* 维数为零时直接取精确值 $M$。

其余项不动，得到
$$
 \mathbb E X^4\le 1+7R+6R^2+4(T+S)+4(M+N). \tag{2}
$$

## 3　两处相切的三次多项式

令 $H(z)=(1-\exp(-z))/z=\int_0^1\exp(-uz)\,du$，含 $z=0$ 处的连续延拓。对所有 $z\ge0$ 有
$$
 H(z)\ge c_0+c_1z+c_2z^2+c_3z^3,\qquad
 (c_0,c_1,c_2,c_3)=10^{-7}(9509588,-3893735,750315,-54696).
$$
取在 $5/4$ 和 $9/2$ 处同时匹配函数值与一阶导数的三次 Hermite 插值式。由 $H^{(4)}\ge0$，余项为非负数乘 $(z-5/4)^2(z-9/2)^2$。再将四个系数分别向下舍入即可。[有理复算](hermite_check.py)用指数函数交错和包住两个节点的精确值。

当 $X\le k/8$ 时，对 [CRITICAL (2)](CRITICAL.md) 用上述多项式，得到
$$
 \frac32(T_A/C-1/3)\ge
 c_0 X+c_1X^2+c_2X^3+c_3X^4+2Y^2-o(1).
$$
当 $X>k/8$ 时，因 $Y\le X$ 且 $c_3<0$，右端一致趋于负无穷，左端至少为 $-1/2$。对所有陪集平均，用 $\mathbb E X=1$、$\mathbb E X^2=s(1+R)/(s+1)$、$\mathbb E Y^2=sw/(s+1)$ 和 (1)，余项一致为 $o(1)$，这里 $w=R-h\le2$。

## 4　分别使用两条四阶矩上界

下文设 $\eta\ge1/115$。写 $r_0=1/2-2/115$，则 $R\le r_0+4w$。首先处理 $w\ge0.0068$。由 [TRIANGLE §3](TRIANGLE.md) 还有
$$
 T\ge R^2-(3R+2)w.
$$
确实，当 $h\ge0$ 时，$T\ge h^2-(2+h)w$，代入 $h=R-w$ 即得。若 $h<0$，则 $w>R$，而 $|T|\le R$ 由第 1 节的固定点估计可得。由于 $T,S$ 的系数 $c_2+4c_3,c_2+5c_3$ 都为正，代入这两项下界后有
$$
 \begin{aligned}
 \frac32(R_{\rm red}/C-1/3)
 &\ge P_0(R)+[2-5(c_2+4c_3)]w-o(1),\\
 P_0(x)&=c_0+c_1+c_2+c_3+(c_1+3c_2+8c_3)x+(2c_2+21c_3)x^2.
 \end{aligned}
$$
在 $r_0$ 处对凸多项式 $P_0$ 取切线。因 $P_0'(r_0)<0$，若 $w\ge0.0068$ 则下极限至少为
$$
 P_0(r_0)+0.0068\,[2-5(c_2+4c_3)+4P_0'(r_0)]>0.546 ,
$$
此处方括号大于 $1$。

现在设 $0\le w<0.0068$，从而 $R\le r_0+4w<0.51$。改用 (2)，记 $\alpha=c_2+4c_3>0$，得
$$
 \begin{aligned}
 \tfrac32(R_{\rm red}/C-1/3)
 \ge{}&c_0+c_1(1+R)+c_2(1+3R)+c_3(1+7R+6R^2)\\
      &+\alpha(T+S)+4c_3(M+N)+2w-o(1).
 \end{aligned}\tag{3}
$$
置 $\Delta=u-z$ 及 $V=S-R^2=\langle z(z-R)^2\rangle$，则
$\langle z\Delta\rangle=-w$、$\langle\Delta^2\rangle=2w$。利用 $0\le z\le1,\ |u|\le1$，有
$$
 \begin{aligned}
 T&\ge S+3\langle z^2\Delta\rangle-2w,\\
 N&\le M+4\langle z^3\Delta\rangle+12w,\\
 M&\le R^3+(1+2R)V .
 \end{aligned}
$$
前两行展开后，$\Delta^2$ 的系数分别为 $u+2z\ge-1$ 和 $u^2+2uz+3z^2\le6$。第三行来自 $\langle z(1-z)(z-R)^2\rangle\ge0$。

合并两个一次误差项后再估计。令 $p(x)=3\alpha x+16c_3x^2$，则
$0\le 3\alpha+16c_3(z+R)\le3\alpha$，所以
$$
 \begin{aligned}
 \langle z p(z)\Delta\rangle
 &=-w p(R)+\langle z(z-R)(3\alpha+16c_3(z+R))\Delta\rangle\\
 &\ge-3\alpha Rw-3\alpha\sqrt{2Vw}.
 \end{aligned}
$$
这里用 Cauchy 和 $\langle z\Delta^2\rangle\le2w$。代入 (3)，有
$$
 \begin{aligned}
 \tfrac32(R_{\rm red}/C-1/3)
 &\ge P_1(R)+B V+G w-3\alpha\sqrt{2Vw}-o(1),\\
 P_1(x)&=c_0+c_1(1+x)+c_2(1+3x+2x^2)+c_3(1+7x+14x^2+8x^3),\\
 B&=2\alpha+8c_3(1+2\cdot0.51)>0,\\
 G&=2-(2+3\cdot0.51)\alpha+48c_3.
 \end{aligned}
$$
$P_1$ 在 $[0,0.51]$ 上凸且 $P_1'(r_0)<0$。在 $r_0$ 处取切线，用 $R\le r_0+4w$，再对 $\sqrt V$ 配方。此时 $w$ 的系数
$G+4P_1'(r_0)-9\alpha^2/(2B)>0.19$，故下极限至少为
$$
 P_1(r_0)=\frac{16595326389543}{30417500000000}>0.5455848 .
$$
最后按 [RIGIDITY §2](RIGIDITY.md) 转回 $D_R$ 的单位，合并小 $\eta$ 的结果即得篇首结论。这个估计尚未确定临界点的精确极限。
