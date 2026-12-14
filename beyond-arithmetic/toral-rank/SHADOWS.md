# 在几个中间外次数上比较第四列的核

沿用[第四列秩分布手稿](PROFILE.md)的设定。设 $B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。写 $R=H^*(B;\mathbb R)$，$(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B)$。在 $R^2$ 中任取 $r$ 维实子空间 $W$，将一组基作为陈类，令 $b$ 为相应 Hirsch 复形的总上同调维数除以 $2^r$。对独立陈类的主丛 $T^r\to X\to B$，有 $b=b(X)/2^r$。

**定理（工作稿）。** 设 $r\to\infty$、$n\ge r$、$\ell\le3n+o(n)$、$m+s=o(n)$。取

$$
t=0.4179,\qquad
\mathcal I(t)=t\log(2t)+(1-t)\log(2-2t).
$$

则

$$
\boxed{\displaystyle
 b\ \gg\ n r^{-3/2}\exp[-r\mathcal I(t)] ,\qquad \mathcal I(t)<0.013543 .} \tag{1}
$$

这加强了[前稿第 7 节式 (16)](PROFILE.md)。不要求 $b$ 有界，也不要求 $W$ 有有理基。实方向的过滤复形、各页配对及收缩见[少数方向手稿第 5 节](ACTIVE.md)。特别地，若 $b$ 有界，则 $\limsup(\log n)/r\le\mathcal I(t)$。

证明保留前稿第 7.1、7.2 节的比较，替换第 7.3 节的秩增长估计。关键是把一个微分的目标投到系数商时，丢失的像必须落在下一个微分的核里。限制这个核后，还可以反过来用它的余维在后面几层的取值控制投影损失。

## 1　对任意有限秩的投影界

记 $C_i=\binom ri$，$\beta_i=C_{i-1}/C_i$，越界二项式取零。以下 $T_i,V_i$ 分别是 $d_2$ 从第 2、4 列外次数 $i$ 发出的秩。对 $P\subseteq R^4$ 写

$$
z_i(P)=\frac{\dim\big(\ker d_2^{4,i}\cap(P\otimes\Lambda^i W)\big)}{C_i},
\quad h_i=z_i(R^4)=\ell-V_i/C_i,\quad p=\dim P.
$$

固定 $2\le j\le i<r$，令

$$
L_{ij}=\frac{C_{i+1}T_j}{C_i C_j},\qquad
x=\frac{\beta_j}{\beta_{i+1}}\in(0,1).
$$

有

$$
 z_i(P)\le h_i-L_{ij}+x z_{j-1}(P).\tag{2}
$$

事实上，将从第二列发出的微分的目标系数模掉 $P$，记所得秩为 $T_k^P$。由于 $d_2^2=0$，

$$
 C_i(h_i-z_i(P))\ge T_{i+1}^P,\qquad
 T_j^P\ge T_j-C_{j-1}z_{j-1}(P).
$$

投影后的核对所有单收缩封闭，故 $T_{i+1}^P/C_{i+1}\ge T_j^P/C_j$。合并即得 (2)。这里直接在第二页取核，无须模掉零列的像。

另一方面，把 $d_2^{4,k}$ 的源限制到 $P\otimes\Lambda^k W$。其像维数为 $C_k(p-z_k(P))$，而这族像同样对单收缩封闭。故除以目标的二项式 $C_{k-1}$ 后非增。对 $j-1<k\le i$，置 $d=\beta_{j-1}/\beta_k$，于是

$$
 z_{j-1}(P)\le (1-d)p+d z_k(P). \tag{3}
$$

以上两处单调性均用同一个事实。若 $S_a\subset A\otimes\Lambda^a W$ 对所有收缩封闭，对 $S_a$ 的正交基求各坐标收缩的平方和，再改用伴随映射在 $S_{a-1}$ 上的平方和上界，可得 $a\dim S_a\le(r-a+1)\dim S_{a-1}$。

### 1.1　两个形式的节点

使用[密度估计第 1 节](DENSITY.md)中对第四列核的系数分层。设各段系数维数为 $n_\nu$，密度为 $u_\nu\in[0,1]$，$\sum n_\nu u_\nu=h_i$。对 $0\le y\le1$，写

$$
D_i(y)=\sum_\nu n_\nu(\min(u_\nu,y)-y u_\nu).
$$

该文式 (2) 给出

$$
D_i(y)\ge (1-y)h_i-\max_P(z_i(P)-yp).
$$

因此 (2)、(3) 有两种用法。

- 取中间层 $k$，用 $z_k(P)\le h_k$，得到
  $$
  y=x(1-d),\qquad
  D_i(y)\ge L_{ij}-yh_i-xd h_k .\tag{4}
  $$
- 当 $k=i$，把 (3) 右边的 $z_i(P)$ 留在不等式中，代入 (2) 再移项，得到
  $$
  y=\frac{x(1-d)}{1-xd},\qquad
  D_i(y)\ge\frac{L_{ij}-x h_i}{1-xd}.\tag{5}
  $$

后一式用了 $1-y=(1-x)/(1-xd)$。两式中的 $d$ 都按各自所选的 $k$ 计算。

### 1.2　同时使用多个节点

取由 (4)、(5) 产生且已排序的节点 $0=y_0<y_1<\cdots<y_b<y_{b+1}=1$，本小节下标 $b$ 暂指内部节点数。置

$$
 c_i=\frac r{i(r-i+1)},\quad
 \psi_i(y)=\frac{c_i y(1-y)}{1-c_i+c_i y},\quad
 s_l=\frac{\psi_i(y_{l+1})-\psi_i(y_l)}{y_{l+1}-y_l}.
$$

按[密度估计式 (1) 和折线插值](DENSITY.md)，

$$
 \frac{V_i}{C_i}-\frac{V_{i-1}}{C_{i-1}}
 \ge\sum_\nu n_\nu\psi_i(u_\nu)
 \ge\sum_{l=1}^{b}(s_{l-1}-s_l)D_i(y_l).\tag{6}
$$

第二步因为凹函数的折线插值是
$\sum_l(s_{l-1}-s_l)(\min(u,y_l)-u y_l)$。下面只使用固定个数且极限互异的节点。当 $i/r\to1-t$ 且 $y_l\to Y_l$，由 $r\psi_i(y)\to y(1-y)/(t(1-t))$ 一致成立，有

$$
r(s_{l-1}-s_l)\to\frac{Y_{l+1}-Y_{l-1}}{t(1-t)} .\tag{7}
$$

## 2　对称区间内每个固定位置的界

反设 (1) 不成立。令 $q=\lfloor tr\rfloor$，$e=r-q$，$j=q+3$，$B_i=C_i+C_{i-1}$。由 Stirling 公式可取子列使

$$
 b=o\left(\frac{n B_q}{r2^r}\right),\qquad \ell/n\to L\in[0,3].
$$

对 $0<v<1$ 写 $\rho_v=v/(1-v)$，$\rho=\rho_t$，对 $0<v\le1/2$ 写

$$
 G_L(v)=\frac{L(\rho_v+\rho_v^{-1})-(\rho_v^2+\rho_v^{-2})}{1+\rho_v},\qquad
 Z=L-G_L(t).
$$

令 $w_i=V_i/(nC_i)$，$a_i=T_i/(nC_i)$。两序列都非减。由[前稿第 7.1 节式 (18)、(19)](PROFILE.md)的相邻格比较，

$$
 G_L'(t)+\frac{q}{r+1}r(w_{e+1}-w_e)
 +\frac{e}{r+1}r(w_e-w_{e-1})\le o(1).\tag{8}
$$

该比较在任何固定 $0<t<1/2$ 有效，所需前缀只用到固定平移的二项质量指数小。由同节末尾的单点比较，$h_i/n\le Z+o(1)$ 对 $i=e,e+1$ 成立。

对任一固定 $v\in(t,1/2)$，把这里的 $t$ 换为 $v$，反设中的小量仍成立，因为 $B_{\lfloor vr\rfloor}$ 更大。令 $e_v=r-\lfloor vr\rfloor$，有 $w_{e_v}\ge G_L(v)-o(1)$。用 $V_l=V_{r+1-l}$，可得对于 $k=\lfloor vr\rfloor$，

$$
 h_k/n\le Z(v)+o(1),\qquad
 Z(v)=
 \begin{cases}
 L-\rho_v G_L(v),&t<v<1/2,\\
 L-G_L(1-v),&1/2<v<1-t.
 \end{cases} \tag{9}
$$

这里第二行也允许 $v>1/2$。为核对取整，左半边 $w_k=\beta_k w_{r+1-k}\ge\beta_k w_{r-k}$。右半边 $k$ 和 $e_{1-v}$ 至多相差一格，$w_i$ 的相邻差在该固定比例附近是 $O(1/r)$，因为 $w_i$ 非减而 $w_i/\beta_i=V_i/(nC_{i-1})$ 非增，且 $w_i\le\ell/n=O(1)$。

### 2.1　先在中心附近限制第二列，再回到 $t$

对每个固定 $v\in[t,1/2)$，由[前稿第 7.2 节](PROFILE.md)第四列的维数比较，

$$
 L-G_L(v)+o(1)\ge
 \rho_v a_{e_v+1}+\rho_v^{-3}(1-a_{\lfloor vr\rfloor+3}).
$$

这一比较只用了上述小量、$m+s=o(n)$ 和前稿式 (3) 的有限估计。低端项中来自 $d_5,d_6$ 的秩用其对偶端的非增比值控制。由 $a_{e_v+1}\ge a_{\lfloor vr\rfloor+3}$，得到

$$
\liminf a_{e+1}\ge\liminf a_{\lfloor vr\rfloor+3}
\ge \frac{1-\rho_v^3(L-G_L(v))}{1-\rho_v^4}
=\frac{L\rho_v^2+\rho_v^4+\rho_v^3+\rho_v^2+\rho_v+1}
{(1+\rho_v)^2(1+\rho_v^2)} .
$$

在取完下极限以后让 $v\uparrow1/2$，得 $\liminf a_{e+1}\ge(L+5)/8$。代回 $v=t$ 的比较，得到

$$
 a_j\ge A-o(1),\qquad A=1-\rho^3 Z+\rho^4 (L+5)/8 .\tag{10}
$$

## 3　五个节点给出的矛盾

分别在 $i=e,e+1$ 用第 1 节。此时 $x\to\rho^2$，且 $L_{ij}/n\ge\rho A-o(1)$。在 (4) 中依次取 $k=\lfloor v_l r\rfloor$，其中

$$
(v_1,v_2,v_3,v_4)=(0.44,0.465,0.49,0.505).
$$

由 (9)，得到四个节点极限及对应的 $D_i(y_l)/n$ 下极限的下界，

$$
d_l=\rho/\rho_{v_l},\quad
Y_l=\rho^2(1-d_l),\quad
K_l=\rho A-Y_l Z-\rho^2 d_l Z(v_l)
\qquad(1\le l\le4).
$$

再在 (5) 中取 $k=i$，这时 $d\to\rho^2$，得到

$$
Y_5=\frac{\rho^2}{1+\rho^2},\qquad
K_5=\frac{\rho A-\rho^2 Z}{1-\rho^4}.
$$

加入 $(Y_0,K_0)=(0,0)$ 和 $(Y_6,K_6)=(1,0)$。七个横坐标严格递增，故对充分大 $r$ 可按上述次序使用 (6)。由 (7)，两处 $i$ 均有

$$
\liminf r(w_i-w_{i-1})
\ge\frac{\sum_{l=1}^5(Y_{l+1}-Y_{l-1})K_l}{t(1-t)} .
$$

因此 (8) 迫使

$$
0\ge G_L'(t)+
\frac{\sum_{l=0}^5(Y_{l+1}-Y_l)(K_l+K_{l+1})}{t(1-t)} .\tag{11}
$$

右端关于 $L$ 是仿射函数。其斜率小于 $-2.58$，而在 $L=3$ 时仍大于 $0.0015$。由于 $L\le3$，得到矛盾，(1) 得证。

## 4　代入幂次下界

记 $H(t)=\log 2-\mathcal I(t)$。由 (1) 可以在[加权切片秩手稿](WEIGHTED.md)的最后一步用本篇的 $t$，于是该稿的指数门槛可换成 $H(t)/(2\log2)>0.49023$。具体地，取 $c=1.444$、$a=0.4901$，就有 $c\log 2>1$ 且 $2a<1-c\mathcal I(t)$。

结合[张量放大引理](TENSOR.md)，在[统一幂次下界](AMPLIFICATION.md)中把分布下界换为本篇 (1)，门槛则为

$$
0.9804629<\frac{H(t)}{\log 2}<0.9804630 .
$$

例如取 $\gamma=0.98$、$a=0.9803$、$c=1.444$，有 $\gamma<a<1-c\mathcal I(t)$。在 $n\to\infty$、$2m+s=O(n^{0.98})$ 的十维对偶底上，对任意主丛有

$$
 n^{0.02}\left(\frac{b(X)}{2^r}-1\right)\longrightarrow+\infty .
$$

此推论使用了张量放大引理。本篇 (1) 至 (11) 的证明只依赖前稿[秩分布](PROFILE.md)第 1 至 3 节、第 5.2 及 7.1、7.2 节的比较和[密度估计](DENSITY.md)第 1 节及其所引的基础引理。

[shadows_check.py](shadows_check.py) 以有理数验证 (11) 的斜率和余量、熵与指数的严格界，并抽查有限秩节点和折线公式。脚本不代替对偶、收缩和极限的证明。
