# 中央符号、一阶矩的误差与十维主丛的平衡区

设 $T^u\to X\to B$ 为主环面丛，底为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。令
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad
 s=b_5(B),\quad h=2m+s,\quad
 A=\ell-n-m+s/2,\quad J=n+m-s/2=\ell-A .
$$
按[补齐比较](JOINT.md)将陈类补到 $W=H^2(B;\mathbb C)$ 的一组基，记 $b=b(X_n)/2^n\le b(X)/2^u$。对 $P\subset W$，令 $v(P)$ 表示只在 $P$ 上的第四列杯积收缩秩除以 $2^{\dim P}$，$L_3$ 为[连续渐近稿](LIMIT.md)第 2 节从第二至六列发出的五块杯积收缩在余维至多三的 $P$ 上的最小归一化总秩。

**定理（工作稿）。** 若 $n\to\infty$ 且 $b\le1.01$，则充分大的项同时满足
$$
 \boxed{\begin{gathered}
  A>14.87\sqrt n,\qquad \min_{\operatorname{codim}P\le3}v(P)>14.87\sqrt n,\\
  \ell>32.28\sqrt n,\qquad J>10.55\sqrt n,\qquad L_3>38.16\sqrt n .
 \end{gathered}} \tag{1}
$$
对有界 $b$，即使 $\ell$ 与 $n$ 同阶也有
$$
 \boxed{\displaystyle
 \ell\le3J+\left(\frac b2\sqrt{\frac\pi2}+o(1)\right)\sqrt n,\qquad
 L_3\ge\frac43\ell-\left(\frac{16b}{3}\sqrt{\frac\pi2}+o(1)\right)\sqrt n.} \tag{2}
$$
特别地，由 $J=n+m-s/2$，对任意原陈类秩都有下列推论，且无须限制 $\ell$，
$$
 \boxed{ s\ge 2n+2m-21.10\sqrt n\quad\Longrightarrow\quad
 b(X)>1.01\cdot2^u\quad (n\text{ 充分大}).}
$$
这包含 $h=2n$ 且 $m\le5.27\sqrt n$ 的情形，因为这时 $J=2m$。若 $\ell\le32.28\sqrt n$ 也有同样推论，不要求 $h=2n$。

证明中的两段权重沿用[秩分布稿](PROFILE.md)第 3、4 节。本稿另在第四列用中央符号代替线性权重，保留尚未被前几页消去的两列质量，再在同一 $P$ 上使用两种估计。这样可以在 (2) 中将通常指数矩估计的 $\sqrt{n\log n}$ 误差换成 $\sqrt n$。

## 1　中央符号给出的第四列不等式

以下 $c=\operatorname{codim}P\le3$，$r=n-c$，所有格子及微分均在 $P$ 的复 Hirsch 模型上计算。记 $C_q=\binom rq$，$\kappa=2^{-r}C_{\lfloor r/2\rfloor}$，$\langle D\rangle=2^{-r}\sum_q D_q$，$b_P$ 为模型的归一化总 Betti 数。由[有限阈值稿](THRESHOLD.md)第 2 节的删方向比较，在 $b$ 有界时一致地有
$$
 b_P\le(c+1)2^c b+o(1)\le32b+o(1). \tag{3}
$$
这里只用该节式 (5) 代入数值之前的估计。由[连续渐近稿](LIMIT.md)第 1 节的体积与一阶矩估计，$\ell\le3n+o(n)$，证明允许把 $b$ 的上界换成任一固定常数。

沿用[一阶矩稿](ASYMPTOTIC.md)式 (5)、(6) 的记号 $T,U,V,X,W',Y,Z,G,H$，其中 $W'$ 是第三列第三页的出射秩。小写 $t,u',v,w,y$ 分别是 $T,U,V,W',Y$ 的归一化质量，省略对 $P$ 的依赖。$F_i$ 为永久格维数序列，$f_i=\langle F_i\rangle$，$C^+_q=C_{q+1}$ 只取 $0\le q\le r$。记
$$
 \begin{aligned}
 P_2 &= nC-T-X-Y=C^++G+H+F_2,\\
 P_3 &= mC-U-W'=G^*+Z+F_3,\qquad
 \nu=\langle P_2+P_3\rangle .
 \end{aligned}
$$
由[秩分布稿](PROFILE.md)式 (2)、(4)、(5)，对 $P_i(q)/C_q$ 的中心值 $a_i$，
$$
 v=A+\nu-f_4-f_5/2,\qquad
 D_0:=\sum_{i=2,3}\langle |P_i-a_i C|\rangle
 \le f_2+f_3-3\kappa\nu+o(1). \tag{4}
$$
特别地 $D_0=O(1)$，$\nu=O(\sqrt n)$。这些结论只用单收缩稳定性、对偶和谱序列维数，故可对复子空间使用。各估计均可沿任意子空间序列应用，从而对这里的 $P$ 一致。

令 $\sigma_j(q)=\operatorname{sgn}(q-r/2-j)$，$\sigma=\sigma_0$，$\eta_j=-\langle C\sigma_j\rangle=2j\kappa+O(\kappa/r)$，只用 $j=1,2,3$。后式由中心附近固定步数的二项式比值得到。第四列等式乘以 $\sigma$ 后，由反射和入射的平移有
$$
 0=\langle\sigma V\rangle+\langle\sigma_1 T\rangle
   -\langle\sigma_2 W'\rangle-\langle\sigma_3 Y\rangle
   +\langle\sigma F_4\rangle . \tag{5}
$$

先估第一项。由[秩锥稿](RANKCONE.md)式 (1)，$V_q/C_q$ 是 $\beta_q=q/(r+1-q)$ 的凹折线上的值。因此 $V_q/\binom{r+1}q$ 在整数 $q$ 上凹。事实上每个生成项 $\min(\beta_q,\beta_d)$ 除以 $1+\beta_q$ 后是 $q/(r+1)$ 与 $\beta_d(1-q/(r+1))$ 的最小值，也给出右端 $q=r+1$ 的零值。此序列关于 $(r+1)/2$ 对称，中央最大值至少为加权均值 $v/2$。由 $V_q=V_{r+1-q}$，
$$
 \langle\sigma V\rangle=2^{-r}V_{\lfloor r/2\rfloor+1}
 \ge (1-1/(r+2))\kappa v .
$$
偶数 $r$ 时取到上述系数，奇数时系数可用 1。

对除以 $C_q$ 后非减的序列 $D$，有 $\langle(\sigma_j+\eta_j)D\rangle\ge0$，这是二项分布下两个非减函数的协方差非负。对 $T$ 使用即得 $\langle\sigma_1 T\rangle\ge-\eta_1 t$。又
$$
 W'=mC-P_3-U,\qquad Y=nC-P_2-(T+X).
$$
$U$ 和 $T+X$ 除以 $C_q$ 后都非减。因此
$$
 -\langle\sigma_2 W'\rangle-\langle\sigma_3 Y\rangle
 \ge\eta_2 w+\eta_3 y-(1+\max(\eta_2,\eta_3))D_0 .
$$
这里 $(\sigma_j+\eta_j)C$ 均值为零，故只需扣除 $P_i-a_i C$。结合 (4)、(5) 及 $t,v,w,y\le\ell=O(n)$ 得
$$
 \boxed{\kappa(v+4w+6y+3\nu-2t)\le f_2+f_3+f_4+o(1)\le b_P/2+o(1).} \tag{6}
$$
由 $\ell=t+v+w+y+f_4$ 和 (4)，令 $D=\ell-3A/2$，即得
$$
 \boxed{3w+4y+3\nu\le D+b_P/(4\kappa)+o(\sqrt n).} \tag{7}
$$
在 $P=W$ 取左边为零，再用 $\kappa\sqrt n\to\sqrt{2/\pi}$ 及 $2D=3J-\ell$，给出 (2) 的第一项。

## 2　同时比较两层核

记 $M(P)=w+y+\nu$。在第三页第三列及第四页第二列，归一化总维数的和为
$$
 M(P)-(1-2^{-r}).
$$
确实，两列分别是 $P_3+W'$ 和 $P_2+Y-C^+$。由 $P\hookrightarrow W$，前者单射到完整模型的对应格，后者在正外次数上也单射。与[有限阈值稿](THRESHOLD.md)式 (4) 的永久格证明相同，第三列无入射，第二列在第三页以后无入射。第二页从单位列射出的边界在正外次数的交只来自 $P$ 内的交替插入，因为若外单项式含补方向且外次数至少二，删去另一个因子后仍含补方向。第二列外次数零只需另计 $c$ 维。故
$$
 M(P)\le 2^c M(W)+O(1)\le8 M(W)+O(1).
$$

写 $B=b\sqrt{\pi n/2}$。五块总秩为 $L(P)=2t+2u'+v$。由 (4) 及 $\ell$ 的等式，
$$
 L(P)\ge2\ell-A-\nu-2w-2y-O(1).
$$
式 (7) 分别在 $P$ 和 $W$ 上使用，前者给出 $\nu+2w+2y\le 2(D+8B)/3+o(\sqrt n)$，后者用 $2M(P)$ 控制同一项。于是
$$
 L_3\ge 2A+2D-\min\left\{\tfrac23(D+8B),\ \tfrac{16}3(D+B/4)\right\}-o(\sqrt n). \tag{8}
$$
只取第一项，得 (2) 的第二个估计。两条仿射下界在 $D=6B/7$ 交会，故还得到
$$
 L_3\ge 2A-\tfrac{88}{21}B-o(\sqrt n). \tag{9}
$$

## 3　两段权重的选点

设 $b\le1.01$。在 $P=W$ 上使用[秩分布稿](PROFILE.md)第 3、4 节的两段权重。对固定的 $a>0$，取 $z>a$ 使 $\overline\Phi(z)=\overline\Phi(a)/2$，其中 $\varphi$ 为标准正态密度，$\overline\Phi$ 为其右尾概率。记
$$
 R_1=4\varphi(z)-2\varphi(a),\qquad R_2=4z\varphi(z)-2a\varphi(a).
$$
取左端外次数至 $\lfloor(n-a\sqrt n)/2\rfloor$，按 $\binom nq+\binom n{q-1}$ 加权，前半质量赋值 $-1$，后半赋值 $1$，再反射，未用到的格子赋零。分割点所在的单个格子取使总和为零的值。该稿式 (8)、(9) 在此给出
$$
 b/2\ge 6R_2+o(1)+(R_2+o(1))\,s/n-(R_1+o(1))\,A/\sqrt n .
$$
只在 $A/\sqrt n$ 有上界的子列上需要此式，且 (4) 给出 $A/\sqrt n$ 有下界。因为 $R_2>0$，若 $\liminf s/n\ge x$，则
$$
 \liminf A/\sqrt n\ge \frac{(6+x)R_2-0.505}{R_1}.
$$
下表各行的末列为严格下界。

| $x$ | $a$ | $z$ 所在区间 | $( (6+x)R_2-0.505 )/R_1$ |
|---:|---:|---|---:|
| 0 | 1.038 | $(1.4408218,1.4408219)$ | 14.871 |
| 2 | 1.168 | $(1.5489098,1.5489099)$ | 21.738 |

第一行给出 (1) 首项。由 (3)、(4)，每个 $v(P)\ge A-O(1)$，得到第二项。

余下三项只需考虑 $\ell/\sqrt n$ 有界的子列。若其中任意一项失败，由 (2) 及 $b$ 有界可知 $\ell=O(\sqrt n)$。此时 $s/2=n+m-\ell+A$，故 $\liminf s/n\ge2$，可以改用第二行。由 (7) 在 $W$ 上的估计及 (9)，
$$
 \ell\ge\tfrac32 A-B/4-o(\sqrt n),\qquad
 J\ge\tfrac12 A-B/4-o(\sqrt n),\qquad
 L_3\ge2A-\tfrac{88}{21} B-o(\sqrt n).
$$
代入 $B/\sqrt n\le1.01\sqrt{\pi/2}$ 得到 (1)。

[标准库复算程序](moment15_check.py)检查中央系数、符号平移、式 (6) 至 (9) 的组合以及两组正态积分的有理界。在本目录运行

~~~sh
python3 -S moment15_check.py
~~~

这些数值检验不代替对谱序列、方向限制和渐近极限的独立审阅。式 (1) 没有给出统一的有限起始秩。
