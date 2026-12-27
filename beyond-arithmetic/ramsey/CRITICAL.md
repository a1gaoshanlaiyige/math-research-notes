# 临界区间最小损失的下界

沿用 [NOISE](NOISE.md) 的均匀辛配对模型和记号。设 $k,d\to\infty$，$k/d\to\infty$，$ke\to\lambda\in(0,\infty)$，并且 $k/s\to\beta\in[0,\infty]$，$s=2^d$。

**命题（工作稿）。** 置 $t=\lambda+\min(\beta,\lambda/2)$。有
$$
 \liminf\frac{M_{k,d}(e)}{D_R}\ \ge\
 \lambda\,\frac{1-\exp(-t)}{t}\ \ge\ \frac23(1-\exp(-3\lambda/2)) .
$$
例如 $k=s,\ e=1/k$ 时，下极限至少为 $0.51791$，[局部公平构造](NOISE.md)给出的上极限小于 $0.54703$，独立噪声则趋于 $1-\exp(-1)$。[近等号分析第 4 节](RIGIDITY.md)进一步把下界加强到 $0.52132$。[四阶矩估计](HERMITE.md)将下界再提高到 $0.54558$。精确常数仍待确定。

## 1　匹配半边上的张成事件

固定与最近椭圆规则的错配函数 $f\in[0,1]$，其均值为 $e$。对每个拉格朗日陪集 $A$，令 $p_A$ 为该椭圆规则调整后的符号，设
$$
 x=\mathbb E_A f,\qquad y=|\mathbb E_A p_A f|,\qquad X=kx,\qquad Y=ky .
$$
这里 $\mathbb E_A$ 是陪集内的点平均。因 $p_A$ 平衡，$y\le\min(x,1-x)$。由 [STABILITY §3](STABILITY.md) 的二阶矩关系（把其中的 $v_0$ 取为 $2f$），有
$$
 \mathbb E X=ke,\qquad
 \mathbb E X^2\le \tfrac32(ke)^2+\tfrac{11}6\mathbb E Y^2,\qquad
 \mathbb E X^2\le (ke)^2+(ke)k/s .\tag{1}
$$
中间一式还用到了[三点符号积](TRIANGLE.md)证明的 $R\le1/2+11w/6$。最后一式用 $f^2\le f$。

两种调整后共同符号按从大到小排列，每种符号的总质量乘二后分别为 $1\pm2y$，其中匹配半边质量为 $1-x\pm y$，错配半边质量为 $x\pm y$。若 $x\le1/8$，匹配半边内每个真仿射超平面的质量至多为 $1/2$，因每点质量至多 $2/s$。所以匹配样本未张成匹配半边的全部权重至多为 $s(1/2+x+y)^k\le s(3/4)^k$。在张成事件上，若无错配样本，则 $g_r=1/3$，否则 $g_r=1$。于是 [SPAN (2)](SPAN.md) 的 $T_A$ 满足
$$
 \frac{T_A}{C}\ge
 \frac12\sum_{\pm}\left[(1\pm2y)^k-\frac23(1-x\pm y)^k\right]
 -s(3/4)^k .
$$
展开偶次幂。右侧 $y^j$ 的系数为 $\binom kj(2^j-\tfrac23(1-x)^{k-j})$，$j\ge2$ 时都非负。保留二次项，其对应到下式中 $Y^2$ 的系数至少为 $5(1-1/k)/2$，故 $k\ge5$ 时有
$$
 \frac32\left(\frac{T_A}{C}-\frac13\right)
 \ge 1-\exp(-X)+2Y^2-\frac32s(3/4)^k .\tag{2}
$$

## 2　用二次式逼近

函数 $h(z)=(1-\exp(-z))/z=\int_0^1\exp(-uz)\,du$ 在非负半轴上凸。令 $a=h(t)-th'(t)$，$b=-h'(t)$，则 $0<b\le1/2$。在 $t$ 处取切线并乘 $X$，得到 $1-\exp(-X)\ge aX-bX^2$。因此由 (2)，
$$
 \frac32\left(\frac{T_A}{C}-\frac13\right)
 \ge aX-bX^2+\tfrac{11}6 bY^2-o(1).\tag{3}
$$
该式对 $x>1/8$ 也一致成立。若 $y\le x/2$，则右侧至多 $aX-13bX^2/24$，因 $X>k/8$ 而趋于负无穷，左侧始终至少为 $-1/2$。若 $y>x/2$，则 $2y>1/8$，由 [STABILITY (3)](STABILITY.md) 的凸性余量，左侧至少为 $\Psi(1/8)/40-1/2$，其中 $\Psi(1/8)=(9/8)^k-1-k/8$，超过右侧上界 $ak+2bk^2$。

对 (3) 求平均。由 (1)，$\limsup\mathbb E(X^2-\tfrac{11}6Y^2)\le\lambda t$，故所得下极限至少为 $\lambda(a-bt)=\lambda h(t)$。最后由 $k/d\to\infty$，蓝团消失，$R_*/C\to1/3$，$D_R/C\to2/3$，即得所述下界。
