# 四次 K3 标点模型上，$m\ge110$ 时可统一取 $d\le m^2$

*研究稿。本篇把[曲面次数法](gysin-surfaces.md)在[标点模型](zheng-transfer.md)上的一个推论写成可检验的有限门槛。大参数用不等式，小参数用[整数复算](check_gysin.py)。没有最优性断言。*

## 1　范围

取两张复光滑四次曲面，各自的 Picard 群由超平面类生成。它们可以相同。令 $Y,X$ 分别为[几何篇 §1](geometry.md)中取一般 Plücker 超平面所得的三维簇。以下固定 $H=A+L=2A-\epsilon$。对**每个**光滑 $i:S\hookrightarrow X$，$S\in|mH|$，和每个双支配整对应 $\Gamma\subset Y\times S$，有

$$
m\ge110,\qquad d=\deg(\Gamma/Y)\le m^2
\quad\Longrightarrow\quad
\Gamma^*|_{H^{2,0}(S)}=Z^*i_*\quad\text{对某个 }Z\in\mathrm{CH}^2(Y\times X).
\tag{E}
$$

右端为整系数循环的作用。因而[标点模型 §3](zheng-transfer.md)的同参数整倍数结论和跨参数消失在上述范围内均成立，那里关于 Hodge 同态的假设照旧。这里控制整个二形式空间。旧的最低非零次数 $14m$ 问题在更小的 $m$ 已有[专门处理](q14.md)。

## 2　保留有限项

沿用[曲面次数法 §§2–4](gysin-surfaces.md)的极小反例、点集 $P$、差分 $a_i$、最低次数 $v$、基集降至至多一维的次数 $s$。以下精确化其中三个输入。

**第一，** $K_X=L$ 无基点，可取 $a=0$。[几何篇 (G10)](geometry.md) 在源 $Y$ 适用，因为它只要求源的核叶一般不代数可积和目标为光滑曲面。所以可直接取 $l=m,\ j=\lfloor m/2\rfloor$，有 $2h_j\le d,\ a_{m+1}>0$。

**第二，** $k\ge2$ 时，$X$ 的齐次坐标环第 $k$ 次维数为

$$
P_X(k)=42k^3-25k^2+21k-3>30k^3 .
$$

满射见 [Hilbert 函数篇 (H8)](q14.md)。因 $kH-K_X=kA+(k-1)L$ 充分正，Kawamata–Viehweg 消没适用，对 $k=1$ 也成立，因为 $A$ 大且 nef。Riemann–Roch 所需四数 $H^3=252,\ H^2K_X=100,\ H(c_2(X)+K_X^2)=252,\ \chi(\mathcal O_X)=-3$ 由[截面篇 §3](quartic-transfer.md)的交数和伴随公式给出。因此
$$
v\le\min(s,v_m),\qquad v_m=\min\{k\ge2:P_X(k)>m^2\}.
$$
可取单调性起点 $n_0=s+v+3$。事实上 $f,g,u,z$ 在 $X$ 上无公共零点，次数为 $v,s,1,1$。其 Koszul 列扭至 $k\ge n_0$ 后，最左项至少为 $H$，各项均无正次上同调。故全局截面的末箭头满射，且一次 Koszul 项中的系数次数至少二，能由 (H8) 提升。用[几何篇 §6.1](geometry.md)中次数至多三的方程按集合切出 $X$，足以保证截断恢复的约化曲线在 $X$ 内。

**第三，** 每个整曲面 $\Sigma\subset X$ 的次数至少 $100$，见[标点模型 §2](zheng-transfer.md)。它张成的射影空间维数至少 $24$。的确，[Hilbert 函数篇 §2.2](q14.md) 的计算给出 Plücker 线性系在 $X$ 上的秩至少 $35$。只要 $H-\Sigma$ 有效，该篇列出的类及截面维数就给出 $h^0(X,H-\Sigma)\le10$，故限制的秩至少 $25$。

对 $\Sigma$ 取一般超平面截面，再取一次，得到一条整曲线和其上至少 $100$ 个点。第一次截面在相应的超平面内仍非退化，由 $\mathcal O_\Sigma$ 的全局截面只有常数即知。第二次截面由特征零[一般位置引理](https://staff.math.su.se/shapiro/UIUC/curvesHarris.pdf#page=59)在线性维数至少 $22$ 的射影空间里处于线性一般位置。任取其中 $\min(100,1+22k)$ 个点，指定一个点后，其余点每至多 $22$ 个一组，用至多 $k$ 个超平面可覆盖它们且都避开指定点。故这些点评价独立。两次超平面截面的齐次坐标环都是相应线性商的商，累加两次得

$$
h_{s-1}\ge B(s):=\sum_{k=0}^{s-1}(s-k)\min(100,1+22k)
\ \ge 50(s-3)_+^2 .
\tag{1}
$$

这里用了 $I_P(s-1)\subset I_\Sigma(s-1)$。当 $s\ge4$ 时 $B(s)=50s^2-225s+330$，更小的值直接代入。若 $s>j$，同理 $h_j\ge B(j+1)>m^2/2$，已得矛盾。因此只看 $s\le j$ 且 $2B(s)\le m^2$。

## 3　只剩两个整数约束

置
$$
n=s+\min(s,v_m)+3,\qquad q=j-n+1,\qquad A_0=a_j,\qquad E=\left\lfloor (2d-1)/m\right\rfloor .
$$
下文同时核实 $q\ge1$。于是 $n_0\le n\le j$，且 $m>2(n_0-1)$。因此[曲面次数法 §4](gysin-surfaces.md)用移动曲线亏格及余项下降排除所有从 $n$ 起高度不超过 $E$ 的正平台，完全不需要取极限。

若 $A_0>E$，则 $A_0\ge 2d/m$，故
$$
d\ge 2B(s)+4qd/m. \tag{2}
$$
否则，从 $j$ 起的正项严格递减直到零。于是 $A_0\ge m+2-j$，且尾和上界给 $2h_j\le A_0(A_0-1)$。由前向计数和反向计数，
$$
\min\{d,A_0(A_0-1)\}\ \ge\
2B(s)+2\sum_{i=0}^{q-1}\min\{\lceil 2d/m\rceil,A_0+i\}
\ \ge\ 2B(s)+2qA_0 .
\tag{3}
$$

## 4　$m\ge300$ 时的笔算

写 $\sigma=(s-3)_+/m,\ \eta=17/40,\ x=d/m^2$。由 $v_m\le m/20+1$ 以及 (1)，
$$
0\le\sigma\le1/10,\qquad
q/m\ge 1/2-1/20-13/(2m)-\sigma\ge\eta-\sigma>0 .
$$
若 (2) 成立，则 $x\ge100\sigma^2+4(\eta-\sigma)x\ge4\eta x-4x^2/100>x$，矛盾。

若 (3) 成立，写 $y=A_0/m$，则 $0<y\le2x\le2$。先由最后一个不等式得
$$
\min(x,y^2)\ge 100\sigma^2+2(\eta-\sigma)y\ge 2\eta y-y^2/100.
$$
故 $y\ge200\eta/101$ 且 $2x\ge(4\eta-4/100)y>y+\eta$。在第一个求和式中保留离散误差。若 $Q=m(\eta-\sigma)\le q$，则因 $2d/m>A_0+m\eta$，截断后的前 $q$ 项之和至少为
$$
Q A_0+Q(Q-1)/2.
$$
确实 $q\ge\lceil Q\rceil$，前 $\lceil Q\rceil$ 项均未截断，离散和在此范围递增。于是
$$
\begin{aligned}
\min(x,y^2)&\ge100\sigma^2+2(\eta-\sigma)y+(\eta-\sigma)^2-\eta/m\\
&\ge 2\eta y+\eta^2-(y+\eta)^2/101-\eta/300=:F(y).
\end{aligned}
$$
$F(0)>0$，$F(1)>1$。在 $[0,1]$ 上 $F(y)-y^2$ 凹，故严格为正。在 $[1,2]$ 上 $F$ 递增，故 $F(y)>1$。两者都与 $x\le1$ 及上式矛盾。

## 5　$110\le m<300$ 时的整数递推

按第 2 节限制枚举 $(m,s)$。逐对验证 $q>0$ 及 $2B(s)+4qm>m^2$，后者排除 (2)，因为 $0<d\le m^2$。对 (3)，从 $a=m+2-j,\ D=2B(s)+2qa$ 出发，保持 $A_0\ge a$ 且 $\min(d,A_0(A_0-1))\ge D$。只要 $D\le m^2$，依次更新
$$
a\gets\max\{a,\min\{u\in\mathbf Z_{>0}:u(u-1)\ge D\}\},\qquad
D\gets 2B(s)+2\sum_{i=0}^{q-1}\min\{\lceil2D/m\rceil,a+i\}.
$$
由单调性这两步保持下界。脚本在全部 $4214$ 对上验证每一步 $D$ 严格增大，合计 $6275$ 次更新后，所有分支都超过 $m^2$。这排除 (3)，从而得 (E)。$\square$

在本目录执行 `python3 check_gysin.py`。脚本只用整数、分数与 SymPy 的符号恒等式，不用浮点数判断不等式。它核对上述有限部分与若干交数和配方，没有检查几何引理。
