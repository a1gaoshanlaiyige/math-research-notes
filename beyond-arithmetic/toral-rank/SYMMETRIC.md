# 对称双线性映射的最大秩缺口

令 $W$ 为 $n\ge2$ 维实或复向量空间，$\mu:W\times W\to B$ 是对称双线性映射。记 $M(w)=\mu(w,-)$，$s=\dim\mu(W,W)$，$d=\max_w\operatorname{rank}M(w)$。这里对子空间的乘积总取线性包。用 $v_j$ 表示[秩锥定理](RANKCONE.md)中的归一化 Koszul 收缩秩，
$$
 H=\frac{2}{n(n+1)}\sum_{j=1}^n(n+1-j)v_j.
$$

**命题（工作稿）。** 若 $s>d$，则
$$
 \boxed{d\ge H+\tfrac13.} \tag{1}
$$
这个与维数无关的常数不能增大。取 $n=2$，$\mu$ 为到 $\operatorname{Sym}^2 W$ 的自然乘法，则 $s=3,d=2$，两个未归一化的收缩秩为 3 和 2，故 $H=5/3$。

## 1　一般二平面上的损失

对一般的 $y,z\in W$，令 $K_y=\ker M(y),L_y=\operatorname{im} M(y)$，对 $z$ 同理。最大秩的切空间论证给出
$$
 \mu(K_y,W)\subseteq L_y,\qquad \mu(K_z,W)\subseteq L_z.
$$
具体地，将 $M(y)$ 化成单位块与零块，沿 $M(y)+tM(w)$ 对大一阶子式求导，再用对称性。取 $P=\langle y,z\rangle$。以 $P$ 为外幂方向、仍以整个 $W$ 为源系数，两个收缩秩是
$$
 V_1(P)=\dim(L_y+L_z),\qquad V_2(P)=n-\dim(K_y\cap K_z).
$$
因此
$$
 3d-V_1(P)-V_2(P)=\dim(L_y\cap L_z)-\dim\mu(z,K_y)\ge0.
$$
如果一般二平面上此差为零，那么 $\mu(z,y)\in L_y\cap L_z=\mu(z,K_y)$，故 $y\in K_y+K_z$。从而 $\mu(y,y)\in L_z$。固定一般的 $z$ 后该包含对一般的 $y$ 成立。模掉 $L_z$ 后这是多项式恒等式，故对全部 $y$ 成立。极化得到 $\mu(W,W)\subset L_z$，与 $s>d$ 矛盾。因此这个整数差至少为一。

由[一般子空间定理](RANKCONE.md)式 (2) 在 $k=2$ 的两个下界相加，得到
$$
 \frac{V_1(P)+V_2(P)}3\ge H.
$$
也可以在从 $n$ 维到一维的限制链上停在二平面这一步。合并即得 (1)。

## 2　高维子空间上的一组联合约束

仍取一般 $y$。把 $\mu$ 模掉 $L_y$，得到对称映射 $\nu$，令
$$
 b=n-\dim\operatorname{rad}\nu,\qquad
 \operatorname{rad}\nu=\{z:\nu(z,W)=0\}.
$$
这个数对一般 $y$ 固定，因为在最大秩开集的坐标片内可用有理函数计算相应的矩阵秩。假定 $d>0$，一般 $y$ 有 $\mu(y,y)\ne0$。$K_y+\langle y\rangle$ 位于 $\operatorname{rad}\nu$，因而
$$
 0\le b\le d-1,\qquad s-d\le\binom{b+1}2. \tag{2}
$$

对一般 $k$ 维 $P$，记
$$
 p_k=\dim\mu(P,W),\qquad q_k=n-\dim K_P,\qquad K_P=\bigcap_{z\in P}K_z.
$$
这正是以 $P$ 为外幂方向的首末两个未归一化秩。对 $1\le k<n$ 有
$$
 (p_{k+1}-p_k)+(q_{k+1}-q_k)\le d-\min(k,b).\tag{3}
$$
从 $p_1=q_1=d$ 出发便得
$$
 p_k+q_k\le (k+1)d-\sum_{i=1}^{k-1}\min(i,b). \tag{4}
$$
式 (2) 给出 $b$ 的下界，因此可将 (4) 与[一般子空间定理](RANKCONE.md)给出的 $p_k,q_k$ 下界直接联用。

**证明。** 取 $P,y$ 使 $P+\langle y\rangle$ 和各相关子空间均处于一般位置。记 $L_P=\mu(P,W)$。如上有 $\mu(y,K_P)\subset L_y\cap L_P$。考虑映射
$$
 P\longrightarrow (L_y\cap L_P)/\mu(y,K_P),\qquad z\longmapsto \mu(y,z).
$$
核中的 $z$ 属于 $K_y+K_P$，故 $\mu(z,P)\subset L_y$。这说明核包含于 $\nu$ 限制在 $P\times P$ 时的公共根基。

取 $\nu$ 的有限组标量分量。对每个标量对称形式，一般 $P$ 上的限制根基恰为原根基与 $P$ 的交，因为限制秩在一般情形达到原秩与 $k$ 中的较小者。对有限组分量取共同的一般开集，再取根基的交，得 $\operatorname{rad}(\nu|_{P\times P})=P\cap\operatorname{rad}\nu$，余维为 $\min(k,b)$。于是上述映射的秩至少为 $\min(k,b)$。其靶维数为
$$
 (d+p_k-p_{k+1})-(q_{k+1}-q_k),
$$
即得 (3)。

条件 $s>d$ 对固定正缺口很重要。若 $s=d$，则 $b=0$，这两条联合约束只给出较弱的不等式。[等号结构定理](RIGIDITY.md)另行处理 $H=d$ 的结构。

## 3　当只知道最大秩上界时

对任意已知上界 $d\le c$ 有
$$
 H\le c-\min\left(\tfrac13,\,
 \frac{2}{n(n+1)}\sum_{j=1}^n \big[(n+c)j-n(n+1)\big]_+\right). \tag{5}
$$
若 $s>d$，使用 (1) 即可。若 $s=d$，由源靶维数有 $v_j\le\min(n,c\beta_j)$。把此上界代入 $H$，再利用 $\frac{2}{n(n+1)}\sum_j(n+1-j)c\beta_j=c$ 得 (5)。

这一情形确实不允许独立于 $n$ 的正缺口。取相异的 $t_1,\ldots,t_n$，令
$$
 \mu(e_i,e_j)=\delta_{ij}(1,t_i)\in\mathbb F^2.
$$
此时 $s=d=2$。对每个大小为 $j-1$ 的指标集 $I$，投到对应外幂基向量的像由 $i\notin I$ 的 $(1,t_i)$ 张成。每个这样的向量都可由单独的 $e_i\otimes(e_i\wedge e_I)$ 得到，不带其他指标集分量。因此 $v_j=2\beta_j$ 对 $j<n$ 成立，$v_n=n$。代回得 $d-H=2/(n+1)$。

## 4　十维底空间、两个奇次类、独立秩 69

**命题（工作稿）。** 沿用[跨层密度分层](TRANSFER.md)中的十维有理 Poincaré 对偶底空间和主丛设定。若 $\dim H^{\rm odd}(B;\mathbb Q)=2$，陈类的有理秩 $a=69$，则 $b(X)>2^r$。结合[前稿](CONEPAIR.md)，此奇次维数下 $a\le69$ 均有 $b(X)\ge2^r$。

本节按前稿的习惯在独立化后写 $r=69$，改用 $n,m,\ell$ 表示底空间的第二、三、四个 Betti 数。陈类空间 $W$ 的维数为 $r$，因此上文的 (5) 中要用 $r$ 代替 $n$。

对 $t=1,2$，取[前稿](CONEPAIR.md)第 1 节中模掉 $L_t$ 的乘法 $W\times W\to R^4/L_t$。它对称，且其最大秩不超过逐次乘法秩 $d_{2,t+1}$。若 $d_{2,t+1}\le c$，前稿式 (2) 右端是 $H$ 的下界，所以可将该右端限制为至多 $c-\delta(c)$。由本篇 (5) 有
$$
 \delta(5)=\frac{44}{161},\qquad
 \delta(6)=\delta(7)=\delta(8)=\delta(19)=\tfrac13.
$$
这里已覆盖像的线性包维数恰等于最大秩的可能性。

反设 $b(X)\le2^r$。按[跨层密度分层](TRANSFER.md)第 5 节复验奇次总维数为 2 的八个初步下界，保留 $24,14,16,13,10$ 给出的交换迹约束。再以 $(t,c)=(1,19),(2,5)$ 各作一次验证，排除 $d_{2,2}\le19$ 和 $d_{2,3}\le5$。以下按照整数秩 $d_{2,3}$ 分支，令 $D$ 为相应下界，加入六项下界
$$
 (d_{2,1},d_{2,2},d_{2,3},d_{4,1},d_{4,2},d_{6,1})
 \ \ge\ (24,20,D,16,10,13)
$$
所给的交换迹约束。两次交换迹中，$d_{4,2}$ 的支撑估计均取截止外次数 27。$d_{2,3}$ 取下表所列的截止值。其余下界 $u$ 均用 $(n+m)2^{r-u}$ 控制支撑维数，具体作法见[前稿第 3 节](CONEPAIR.md)。

| $d_{2,3}$ 的情形 | $D$ | 截止值 | 进一步分支 |
|---|---:|---:|---|
| 6 | 6 | 24 | 无 |
| 7 | 7 | 26 | 无 |
| 8 | 8 | 27 | $n>69$，或 $n=69$ 时再分 $\ell\le195$ 与 $\ell\ge196$ |
| $\ge9$ | 9 | 27 | $m=0$ 与 $m=1$ |

前三行另加入 $(t,c)=(2,D)$ 的上界。最后一行分支穷尽，因 $2m+b_5(B)=2$。总计 $8+2+1+1+3+2=17$ 份证书。

在仓库根目录运行 `python3 beyond-arithmetic/toral-rank/symmetric_check.py`。按[整数对偶验证](PAIRS.md)第 3 节，每个分支都严格排除了反设。此次最紧的一支为 $d_{2,3}=8,n=69,\ell\ge196$，证书下界为
$$
 \frac{2251821322382182005574573381124096}{3814697265625}>2^{69}.
$$
浮点求解器仅建议约束和乘子，严格比较使用整数算术。部分约束以反设为前提，因此上述差值不能直接当作实际主丛的统一余量。
