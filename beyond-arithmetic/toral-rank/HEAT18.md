# 沿一般旗标删去任意固定比例的陈类与收缩矩阵的秩

沿用[投影稿](PROJECT18.md)的主丛设定。记 $r=\dim W$，$d\ge2$ 为底的上同调维数上界，$a=d-1$，$A=b(B)$，$L=\dim H^*(X;\mathbf C)$，$\beta=A2^r/L$。对 $P\subset W$ 记 $X_P$ 为只用其中陈类的 Hirsch 复形，$b_P=2^{-\dim P}\dim H^*(X_P)$，$b_*=L/2^r$。以下 $d$ 固定，$r\to\infty$，假定
$$
 \beta=O(r).
$$
一般位置指相应 Grassmann 簇中某个非空 Zariski 开集。所有估计都在复数域进行。

**定理 1（研究稿）。** 取固定 $0<c<1$，$q\le cr$，$K\subset W^*$ 为一般的 $q$ 维子空间，$P=K^\perp$ 为零化子。令 $\alpha=2c/(1+c)$。则
$$
 \boxed{\displaystyle
 w=\frac{b_P}{b_*}
 = O\left((r\log r)^{c/(1+c)}\right)=o(\sqrt r).} \tag{1}
$$
例如 $q\le r/2$ 时 $w=O((r\log r)^{1/3})$。这里不要求 $w$ 趋于一。估计的关键是把沿旗标的二阶微分不等式换成独立小步的平均，再用秩多项式的凹性控制总次数分布。

**定理 2（图矩阵）。** 设 $G$ 为每侧 $k$ 个顶点的简单二部图，最大度数有固定上界，$k\asymp r$。先设各边标签独立，数目为 $q\le cr$，其张成空间 $K$ 为一般位置。在 $K$ 中可以任选这组基。则按投影稿记号，
$$
 \rho_H\ge \rho_F(G)-o(1).
$$
若图是固定 $D\ge2$ 正则的，且各固定半径下除 $o(k)$ 个根之外的球是树，则两种秩都趋于[投影稿式 (1)](PROJECT18.md)的 $c_D$。例如取 $c=1/2$，一般位置的五正则全矩阵在 $k=\lfloor r/10\rfloor$ 时已有极限 $0.944195332749\ldots$。

第 4 节还允许将更多条边分给这 $q$ 个方向。这些结论处理了 $\beta$ 与 $r$ 同阶的情形，代价是限制方向所在的空间。没有证明对每个指定的 $K$ 都成立。

## 1　总次数变量上的一步估计

在一般旗标的 $m$ 维层记总上同调维数多项式为 $H_m(z)$，底的为 $B(z)$。设
$$
 p(t)=\frac{e^t}{1+e^t},\quad
 f_m(t)=\frac{H_m(e^t)}{(1+e^t)^{m+1}},\quad
 g(t)=\frac{B(e^t)}{1+e^t}.
$$
特别地，$f_r(0)=b_*/2$，$f_{r-q}(0)=b_P/2$。$g-f_m$ 正是[删方向稿第 3 节](CURVATURE.md)的 $F$，其中 $\theta$ 化为 $d/dt$。该稿式 (4) 对于一般超平面给出
$$
 f_{m-1}\le f_m+
 \frac{f_m''-a f_m'+a g'-g''}{m(m+1)p(1-p)} .\tag{2}
$$
确实，一般超平面同时最小化各次上同调维数，因为各微分秩同时取最大值。故 $m(m+1)$ 条有向边给出的增量之和至少为单步增量乘该数。可以从 $W$ 逐层选一般超平面。最后的一般 $P$ 至少同样好，因为它在所有同维子空间中逐次最小化上同调维数。

在任意固定紧区间上，$0\le j\le4$ 时一致有
$$
 |f_m^{(j)}(t)|\le C A\,m^{j/2}.\tag{3}
$$
为看清这个界，记 $a_l=b_l(B)$。$H_m$ 的 $i$ 次系数至多为 $\sum_l a_l\binom m{i-l}$。对单项 $e^{it}/(1+e^t)^{m+1}$（此处 $i$ 为整数次数），对数的一阶导数是 $i-(m+1)p(t)$，二至四阶导数均为 $O(m)$。用上述系数上界对导数绝对值求和，相当于对 $i=l+Y$ 取期望，$Y$ 为参数 $m,p(t)$ 的二项变量，外乘的 $e^{lt}/(1+e^t)$ 有界。中心绝对矩至四阶分别为 $O(m^{j/2})$，由独立中心化求和的二次、四次展开及 Hölder 即得。

## 2　用独立对称步长累积二阶项

令 $h_m=4/(m(m+1))$，$\epsilon_m$ 为相互独立的公平正负号，$T_m=-a h_m+\sqrt{2h_m}\epsilon_m$。由 (2)、(3) 得
$$
 f_{m-1}(t)\le \mathbb E f_m(t+T_m)
          +O\left(A/m^2+At^2/m\right).\tag{4}
$$
事实上 $1/(4p(1-p))=\cosh^2(t/2)=1+O(t^2)$，替换引起的误差由第二项控制。$g$ 的导数只贡献 $O(A/m^2)$。对平均值用三阶 Taylor 公式，$\mathbb E T_m=-a h_m$，$\mathbb E T_m^2=2h_m+O(h_m^2)$，$\mathbb E T_m^3=O(h_m^2)$，$\mathbb E T_m^4=O(h_m^2)$。由 (3) 知余下误差至多 $O(A/m^2)$。

从 $m=r-q+1$ 到 $r$ 依次应用 (4)，起始 $t=0$。因 $m\ge(1-c)r$，所有中间点连同 Taylor 区间都在固定紧集内，各步前的累计位移二阶矩为 $O(1/r)$，故
$$
 f_{r-q}(0)\le \mathbb E f_r(T)+O(A/r),\qquad
 T=\sum_{m=r-q+1}^r T_m .
$$
记 $Y=T-\mathbb E T$。利用 $\cosh z\le e^{z^2/2}$，得到
$$
 \mathbb E e^{sY}\le e^{v s^2/2},\qquad
 v=\sum_m 2h_m=\frac{8q}{(r-q+1)(r+1)}
 \le\frac{8c}{(1-c)r},\qquad \mathbb E T=-av/2 .\tag{5}
$$
特别地，$|T|>r^{-2/5}$ 的概率至多为 $2\exp(-\Omega_c(r^{1/5}))$。该事件在 $\mathbb E f_r(T)/f_r(0)$ 中贡献 $o(1)$，因为紧区间上比值至多 $O(\beta)$。

## 3　先用凹性控制斜率，再对总次数取指数矩

有一个比 (3) 在 $j=1$ 时强的估计，
$$
 |f_r'(t)|\le C A,\qquad |t|\le 2 .\tag{6}
$$
确实，仍用删方向稿式 (4)，$x\mapsto F(x^{1/a})$ 是凹函数。它在 $[e^{-3a},e^{3a}]$ 内介于 0 和 $C_d A$ 之间，因为 $0\le F(e^t)=g(t)-f_r(t)\le g(t)$。在较小区间 $[e^{-2a},e^{2a}]$ 内用两侧割线夹住导数，再由 $x=e^{at}$ 换回 $t$ 即得 (6)。因此在该范围内 $f_r(t)/f_r(0)\le 1+C\beta |t|$。

按各次维数，在 $H^*(B)\otimes\Lambda W$ 的齐次坐标中为 $H^*(X)$ 的每个齐次基向量标记一个不同的同次坐标。均匀抽一个标记，设其底次数为 $l$、外次数为 $i$，令 $Z=(2i-r)/\sqrt r$。抽样与 (5) 独立。有恒等式
$$
 \frac{f_r(t)}{f_r(0)}
 =\mathbb E_{\rm 标记}\left[
 \frac{2e^{lt}}{1+e^t}
 \frac{\exp(\sqrt r Zt/2)}{\cosh(t/2)^r}\right].
$$
取 $t=\pm 2z/\sqrt r$，$0\le z\le\sqrt r$。在相应的单侧尾部上，第一因子有正常数下界，第二因子至少为 $e^{z^2/2}$，因为 $\cosh(t/2)^r\le e^{z^2/2}$。由 (6) 得
$$
 \Pr(|Z|\ge z)\le C(1+\sqrt r\,z)e^{-z^2/2}.\tag{7}
$$
当 $z>\sqrt r$ 时左端为零。

在 $|T|\le r^{-2/5}$ 上，上述恒等式的被积函数至多为
$$
 C\exp\left(\sqrt r ZY/2-rY^2/8\right).
$$
这里用到 $rT^4=o(1)$，去掉漂移只花有界因子，因为 $|\sqrt r Z|\le r$ 且 $|\mathbb E T|=O(1/r)$。

对任意固定 $Z$，令 $b=\sqrt r Z/2$。在 $y_0=vb/(1+rv/4)$ 处取凹二次函数 $by-ry^2/8$ 的切线，用 (5) 对此仿射函数的指数取期望，得
$$
 \mathbb E_Y\exp(bY-rY^2/8)
 \le\exp\left(\frac{v b^2}{2(1+rv/4)}\right)
 =\exp\left(\frac{rv}{4+rv}\frac{Z^2}2\right)
 \le\exp(\alpha Z^2/2).\tag{8}
$$
在这一步中，分母的 $1+rv/4$ 来自保留 $\cosh$ 的二次项。

令 $z_0^2=\log r+\log\log r$，用 (7) 作分层积分，
$$
 \begin{aligned}
 \mathbb E_{\rm 标记}e^{\alpha Z^2/2}
 &\le e^{\alpha z_0^2/2}+
 C\sqrt r\int_{z_0}^\infty z^2e^{-(1-\alpha)z^2/2}\,dz\\
 &\le e^{\alpha z_0^2/2}+
 C'\sqrt r\, z_0 e^{-(1-\alpha)z_0^2/2}
 =O\big((r\log r)^{\alpha/2}\big).
 \end{aligned}
$$
第二行用一次分部积分，常数允许依赖固定的 $\alpha<1$。第 2 节的累积误差除以 $f_r(0)$ 为 $O(\beta/r)=O(1)$。合并 (8) 得 (1)。


## 4　一般方向上的实际收缩

由[删方向稿第 4 节](CURVATURE.md)，先消去 $X_P$ 的内微分，得到
$$
 C'=H^*(X_P)\otimes\Lambda K^*,\qquad
 \dim C'=wL.
$$
它的同调同构于 $H$，且 $K$ 中的作用仍为普通收缩在同调上诱导的作用。新微分未必有原来的外次数降幅上界，故只用[投影引理式 (2)](PROJECT18.md)的等式。把边标签选为 $K$ 的正交基，按该稿以 $S,R$ 表示边界空间和循环空间的正交补，$Q$ 计全部 $q$ 个外指标，$\delta_i$ 为投影的交换子平方范数除以 $L$。由 $\dim S=\dim R$ 及二项方差，
$$
 \begin{aligned}
 L\sum_i\delta_i
 &\le2\operatorname{Tr}((P_R-P_S)(Q-q/2))\\
 &\le 2\|P_R-P_S\|_{\rm HS}\|Q-q/2\|_{\rm HS}
 \le wL\sqrt q .
 \end{aligned}
$$
当 $q\le cr$ 且 $k\asymp r$，这给出 $\sum_i\delta_i=o(k)$。投影稿第 2 至 4 节仅需这一点，定理 2 得证。

**允许重复。** 可将 $q$ 维一般空间中的任一正交单位基分配给更多条边，每个基向量最多用固定次，要求每个固定半径的球内除去 $o(k)$ 个根后没有重复。此时 $\sum_e\delta(\xi_e)=o(k)$ 仍成立，投影稿第 5 节的局部比较照用。也允许标签为单位向量，满足该节的局部 Gram 条件及
$$
 \left\|\sum_e|\xi_e\rangle\langle\xi_e|\right\|_{\rm op} w\sqrt q=o(k).
$$
例如 $k=r$ 的五正则图，$q=\lfloor r/3\rfloor$，将方向尽量均匀地打乱分配，每个方向约用十五次，便存在使图极限成立的分配。此例需要图的固定半径根球渐近为树。

## 5　两个范围上的补充

**图的大小不必与 $r$ 同阶。** 对所有 $q\to\infty$、$q\le cr$，其实有 $w=o(\sqrt q)$。若 $q\ge r/\log r$，用定理 1 和 $c/(1+c)<1/2$ 即得。若 $q\le r/\log r$，用删方向稿式 (5)，其中指数是 $O((r\log r)q/r^2)=O(1)$，指数项前的系数除以 $b_*$ 后也有界，故 $w=O(1)$。因此对于标签独立的图，只需 $k\to\infty$，因为 $q\le D k$。若 $q$ 有界，两种归一化秩均趋于零。重复分配时，只要 $q\to\infty$，且每个方向使用 $O(1+k/q)$ 次、$q=O(k)$，仍可用第 4 节的局部条件。尤其对任意 $k,r\to\infty$ 的固定度数正则图，都可以选 $q=\min(Dk,\lfloor r/3\rfloor)$ 再均匀打乱。

**在预先给定的方向空间中选择。** 设 $E\subset W^*$，$\dim E=m_0\ge\lambda r$，$\lambda>0$ 固定。只要求 $K$ 在 $E$ 内为一般的 $q$ 维子空间。若 $q\le c m_0$，$c<1$ 固定，则仍有 $w=o(\sqrt r)$。在第 $j$ 步已删 $j$ 个方向后，原来的 $E$ 在剩余对偶空间内的像维数为 $m_0-j$。在适配此像的基中，只取这些向量和零点之间的全部有向差。删方向稿式 (4) 的各条增量非负，可略去其他项。因此 (2) 中的 $m(m+1)$ 换为 $(m_0-j)(m_0-j+1)$，其量级仍为 $r^2$。第 2 节中 $h_m$ 的分母同样替换，最终 $v=8q/((m_0-q+1)(m_0+1))\le8c/((1-c)\lambda r)$。这使 (8) 可以取 $\alpha=2c/((1-c)\lambda+2c)<1$，余下论证不变。这里没有将 $K$ 的一般性换成对 $E$ 的一般性。

[复算程序](heat18_check.py)检查混合微分的一步不等式、位移的矩、切线系数和凹性所给斜率的数值实例。渐近证明另依赖删方向稿的有向边估计。对于只要求整组标签一般的十维情形，[投影稿第 6 节](PROJECT18.md)另有不需要本稿估计的证明。
