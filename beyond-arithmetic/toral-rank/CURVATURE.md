# 沿一般旗标删去陈类的代价与收缩秩

设 $T^r\to X\to B$ 为主丛，$B$ 连通、有限 CW，$H^{>D}(B;\mathbb R)=0$，其中 $D\ge2$。写 $b_i$ 和 $b$ 为 Betti 数和总和。令 $W=H^1(T^r;\mathbb R)$，在 $P\subset W$ 上只保留对应的陈类，以 $X_P$ 表示其 Hirsch 复形。记

$$
 a=b(B),\qquad b_P=2^{-\dim P} b(X_P),\qquad b_*=2^{-r}b(X).
$$

不要求陈类独立，也不要求对偶。允许将所有数据扩域到复数。对 $\xi\in W^*$，以 $I_\xi$ 表示环面作用在 $H=H^*(X)$ 上诱导的单收缩。下文说的一般位置，指某个非空 Zariski 开集。

**结论（工作稿）。** 定义
$$
 \begin{aligned}
 L&=1+\log(2a/b_*),\\
 \mathcal B&=((D-1)^2+1)a+
 b_*\big(\sqrt{2rL}+D\big)^2.
 \end{aligned}
$$

- 对一般超平面 $P=\ker\xi$，
$$
 \boxed{0\le b_P-b_*\le \frac{\mathcal B}{r(r+1)}.} \tag{1}
$$
  对任意固定 $m$ 维子空间 $E\subset W^*$，在 $E$ 内取一般 $\xi$，分母可改为 $m(m+1)$。第 2 节给出比 (1) 强的精确二阶矩上界。
- 固定 $D$，若 $r\to\infty,\ a=O(r)$ 且 $b_*$ 有上下正常数界，则对一般的 $k=o(r/\log r)$ 个方向，同时使用这些方向上的任意矩阵系数收缩，所得归一化秩与自由外代数上的归一化秩相差 $o(1)$。系数空间可以随 $r$ 增大。若 $k\le(1-\varepsilon)\log_2 r$，还可在 $H$ 中取一个占比趋于 1 的自由外代数直和项。
- 在同样的渐近条件下，对于每个固定 $\eta>0$，满足 $\operatorname{rank} I_\xi\le (1/2-\eta)\dim H$ 的所有方向，合在一起张成的线性子空间维数至多为 $O_\eta(\sqrt{r\log r})$。这里的常数还可依赖 $D$ 和上述增长界。第 6 节也给出预先指定的任意一组独立方向上，随机取固定个数收缩相乘的平均秩。

例如，十维问题中若 $r=n=b_2(B)$，$b_4(B)$ 及奇次总维数均为 $O(n)$，则 $a=O(n)$。若 $b_*$ 介于两个正常数间，(1) 给出一般方向的一步代价 $O((\log n)/n)$。这是对[任意方向的截断比较](TRUNCATION.md)的另一种补充。本文没有得出一般十维环面秩下界。

## 1　将有向边估计延拓到所有次数

用[有限维收缩模型](HIGHSLICE.md)第 2 节，写
$$
 C^i(U)=\bigoplus_{p=0}^D H^p(B)\otimes\Lambda^{i-p} U,\qquad
 R_i(U)=\operatorname{rank}\big(d_i:C^i(U)\to C^{i+1}(U)\big).
$$
所有子空间使用同一个底复形收缩和代表选择。扩域后等式仍成立。这里不需要在单位上指定代表的像，只需要有限逆公式给出的微分与单收缩反交换，且在子空间上为相应的限制。记 $R_i=R_i(W)$，$d=D-1$。越界均取零。

任取 $W^*$ 的一组基 $\xi_1,\ldots,\xi_r$，补上 $\xi_0=0$。写 $P_{uv}=\ker(\xi_u-\xi_v)$，其中 $0\le u,v\le r,\ u\ne v$。[超平面手稿第 6 节](HYPERPLANE.md)在有向边上直接给出
$$
 \sum_{u\ne v} R_i(P_{uv})\ \ge\
 (r-i)(r-i+d)R_i + (i+1-d)(i+1)R_{i+1}. \tag{2}
$$
该文中可取环境空间第零坐标为零的补空间，便正好得到这里的边。该证明已覆盖 $d-1\le i\le r-1$。

说明 (2) 对所有整数也成立。对于 $0\le i<d-1$ 且 $i\le r-1$，在有向边的构造中只取 $F=S_{r+1,r-i}$，$G=0$。第 $i$ 次的 $K_i$ 满射仍由同一插值得到，故左侧至少为 $(r+1)(r-i)R_i$。另一方面，
$$
 (i+1) R_{i+1}\ge (r-i) R_i.
$$
事实上，按任一次序把源的底次数逐个加入，在每一步将目标模掉之前各块的像。这些像都对单收缩封闭。当前块从外次数 $j=i-p$ 出发的投影后秩除以 $\binom rj$ 非减，因为核对所有单收缩封闭。故下一级的秩至少是当前的 $(r-j)/(j+1)\ge(r-i)/(i+1)$ 倍。空块不带来负贡献。相加即得上式，它恰好吸收 (2) 中第二项的负系数。

在 $i\ge r$ 时转置并取互补外幂。令 $\widetilde A^p=(H^{D-p}(B))^*$，在 $W$ 上将总次数 $i$ 的对偶放在 $r+D-i$，用外幂的顶次乘积将外次数 $q$ 的对偶放在 $r-q$。单收缩在外幂顶次配对下的转置与自身只差次数符号，所以对偶的微分仍是由多重收缩给出的微分，取分次对偶符号即可。具体地，对偶上的单收缩与微分可分别取它们原先转置乘以 $(-1)^j$，其中 $j$ 是消去或增加一次之前的对偶总次数。两者仍反交换。对偶的收缩模与 $\widetilde A\otimes\Lambda W$ 同构，因为在每个系数上都是由一个顶次生成元生成的自由收缩模。将这个对偶模型限制到 $P$，相当于对 $C(W)/C(P)$ 取对偶，因为两者均为被 $\ker(W^*\to P^*)$ 消去的子空间。写 $W=P\oplus\langle w\rangle$ 后，商恰是 $C(P)$ 带一个外生成元 $w$ 的副本，故对偶限制后的秩为 $R_{r+D-j-2}(P)$，完整对偶的秩为 $R_{r+D-j-1}(W)$。这样 (2) 变成下标 $r+d-1-i$ 的同一不等式，两个右侧项互换。若 $r\le i\le d-1$，原式两项系数在非零秩处均非正，直接成立。其余越界情况也成立。

## 2　求和得到一个精确的二阶矩

设 $h_j=b_j(X)$、$a_p=b_p(B)$，置
$$
 \mathcal E=
 \sum_{p=0}^D \big[d^2+1-(2p-D)^2\big]a_p+
 2^{-r}\sum_j\big[(2j-r-D)^2-r-d^2-1\big]h_j .
$$
则有
$$
 \boxed{\displaystyle
 0\ \le\ \sum_{u\ne v}(b_{P_{uv}}-b_*)\ \le\ \mathcal E\ \le\ \mathcal B.} \tag{3}
$$

先看非负性。补一个方向的 Hirsch 复形是一个乘法的映射锥，长正合列给出
$b_P-b_*=2^{-\dim P}\operatorname{rank}(\mu_w|H^*(X_P))$，其中 $\mu_w$ 是乘以所补陈类。因此每一项均非负。

对 (2) 在 $i$ 上求和，右侧 $R_i$ 的总系数为
$$
 (r-i)(r-i+d)+i(i-d)
 =\tfrac12(r^2-d^2)+2\big(i-(r+d)/2\big)^2 .
$$
写 $c_i=\dim C^i(W)$，则 $R_{i-1}+R_i=c_i-h_i$。特别地，
$$
 \sum_i(2i-r-D)^2(c_i-h_i)
 =2\sum_i\big[(2i-r-d)^2+1\big]R_i .
$$
又有 $\sum R_i=2^{r-1}(a-b_*)$，在每个超平面上同样成立，维数换成 $r-1$。代入后，利用二项分布的均值与方差
$$
 2^{-r}\sum_i(2i-r-D)^2 c_i=\sum_p[r+(2p-D)^2]a_p
$$
得到 (3) 中间的不等式。

为得到最后一个上界，在每个总次数中把 $h_j$ 个标记任意分给 $c_j$ 个坐标，不重复。均匀取一个标记，其外次数 $Q$ 满足
$$
 \Pr(|2Q-r|\ge u)\le \min\big(1,(2a/b_*)e^{-u^2/(2r)}\big).
$$
这是由每个外次数的坐标数和公平二项分布的指数矩界直接得到的。对 $u^2$ 积分，有 $\mathbb E(2Q-r)^2\le2rL$。因 $|2p-D|\le D$，用平方平均的三角不等式即得 $\mathcal E\le\mathcal B$。

一般超平面将 $b_P$ 取到最小，因为各个 $R_i(P)$ 同时取最大。故 (3) 推出 (1)。只用前 $m$ 个基向量及零点给出的 $m(m+1)$ 条有向边，即得在固定 $m$ 维子空间内取一般方向的版本。

## 3　整个秩多项式的凹性

记 $B(z)=\sum_p a_p z^p$、$H_U(z)=\sum_i b_i(X_U)z^i$，并置
$$
 F_U(z)=\frac{\sum_i R_i(U)z^i}{(1+z)^{\dim U}}
 =\frac{B(z)-H_U(z)/(1+z)^{\dim U}}{1+z}.
$$
写 $F=F_W$，$p=z/(1+z)$，$\theta=z\,d/dz$。对 $z>0$ 有
$$
 \boxed{\displaystyle
 0\le p(1-p)\sum_{u\ne v}\big(F(z)-F_{P_{uv}}(z)\big)
 \le (d\theta-\theta^2)F(z).} \tag{4}
$$
特别地，$x\mapsto F(x^{1/d})$ 在正半轴上凹。

事实上，将 $W=P\oplus\langle w\rangle$ 分块可见 $R_i\ge R_i(P)+R_{i-1}(P)$，于是左侧各项非负。对 (2) 乘 $z^i$ 求和，右边 $R_i z^i$ 的系数变成
$$
 r(r+1)(1-p)+\frac{(i-rp)^2-d(i-rp)-rp(1-p)}p .
$$
而 $\theta F$ 的分子给出因子 $i-rp$，$\theta^2 F$ 给出 $(i-rp)^2-rp(1-p)$。整理即得 (4)。令 $x=z^d$，右端等于 $-d^2 x^2$ 乘所述函数的二阶导数。取 $z=1$ 恰好恢复 (3) 的中间一步。

## 4　一般子空间上的矩阵系数收缩

给定 $m$ 维 $E\subset W^*$ 和 $1\le k\le m$。取一般的 $k$ 维 $K\subset E$，令 $P=K^\perp\subset W$。置
$$
 \tau=\sum_{j=0}^{k-1}\frac1{(m-j)(m-j+1)}
 =\frac{k}{(m-k+1)(m+1)},\qquad
 M=(\sqrt{2rL}+D)^2,\quad A_0=(d^2+1)a .
$$
有
$$
 0\le b_P-b_*\le(b_*+A_0/M)(e^{M\tau}-1). \tag{5}
$$

逐步选方向。已删去 $j$ 个方向后，$E$ 在所余陈类空间的对偶中有维数 $m-j$，用 (1) 的固定子空间版。因归一化上同调维数单调不减，(1) 的 $L$ 不会增大，$r$ 也可保留作上界。因此每次归一化维数加 $A_0/M$ 后至多乘 $1+M/[(m-j)(m-j+1)]$。将这些因子相乘并用 $1+x\le e^x$ 即得 (5)。一般 $K$ 达到最小值，故只需构造一条这样的旗标。

取 $K$ 的一组基 $\eta_1,\ldots,\eta_k$。任取同型的矩形系数映射 $T_i:\mathbb F^u\to\mathbb F^v$，其中 $\mathbb F$ 为实数或复数。设
$$
 \delta(T)=2^{-k}\operatorname{rank}\left(\sum_i T_i\otimes\iota_{\eta_i}:
 \mathbb F^u\otimes\Lambda K^*\to\mathbb F^v\otimes\Lambda K^*\right).
$$
则对于每个 $K$，不只一般的 $K$，都有
$$
 \boxed{\displaystyle
 b_P\delta(T)-\tfrac{u+v}{2}(b_P-b_*)
 \ \le\
 2^{-r}\operatorname{rank}\left(\sum_i T_i\otimes I_{\eta_i}\right)
 \ \le\ b_P\delta(T).} \tag{6}
$$

为证明该式，选补空间，把 Hirsch 复形写成 $C(X_P)\otimes\Lambda K^*$，先消去 $C(X_P)$ 的内微分。按[有限逆公式](HIGHSLICE.md)第 2 节，所得模型
$$
 \big(H^*(X_P)\otimes\Lambda K^*,\,\partial\big)
$$
上的 $K$ 收缩恰是带系数次数符号的普通收缩，在上同调上诱导所需的 $I_{\eta_i}$。这里 $\partial$ 的秩为 $2^{r-1}(b_P-b_*)$。在取同调前，矩阵系数收缩的秩为 $2^r b_P\delta(T)$。限制到循环空间至多损失 $u\operatorname{rank}\partial$，投影模掉边界至多损失 $v\operatorname{rank}\partial$，证毕。

若改用所有 $k$ 个收缩的乘积，完全相同的证明给出
$$
 2^{-r}\operatorname{rank}\left(I_{\eta_1}\cdots I_{\eta_k}\right)
 \ge 2^{-k} b_P-(b_P-b_*). \tag{7}
$$
这也可读作一个自由直和项。把最高次单项式记作 $w\in\Lambda K$，取 $x_1,\ldots,x_l\in H$ 使 $wx_i$ 为 $wH$ 的基。则 $x_i$ 生成自由秩 $l$ 的子模。若存在关系，选取出现的最低次数单项式，乘其补单项式便得到 $wx_i$ 间的非零关系。此子模有模线性收缩，因为外代数 $A=\Lambda K$ 的顶次乘法配对给出左模同构 $A\simeq A^*$，而 $\operatorname{Hom}_A(-,A^*)\simeq\operatorname{Hom}_{\mathbb F}(-,\mathbb F)$ 是正合函子。此处只要求非分次直和项。

若 $D$ 固定、$a=O(r)$、$b_*$ 有上下正常数界，$m\ge cr$（固定 $c>0$），则 $M=O(r\log r)$，$A_0/M=O(1)$。当 $k=o(r/\log r)$，由 (5) 得
$$
 b_P-b_*=O\!\left(\frac{k\log r}{r}\right).
$$
由 (6)，按 $2^r b_*(u+v)$ 归一化后，实际秩与自由模型期望值 $2^r b_*\delta(T)$ 的差为 $O(k\log r/r)$，对所有系数矩阵一致成立。若 $k\le(1-\varepsilon)\log_2 r$，则 $2^k(b_P-b_*)\to0$，由 (7) 得到占比趋于 1 的自由直和项。$k$ 较大时 (6) 不需要这一自由直和项。

## 5　坏方向的维数和余维

在复数上，给定 $\delta>0$，记
$$
 Z_\delta=\{0\}\cup\{\xi\ne0:b_{\ker\xi}-b_*\ge\delta\}.
$$
这是闭代数锥，可用超平面上微分的秩下降条件定义。若整个 $m$ 维线性子空间都在 $Z_\delta$ 中，由 (3) 得
$$
 m(m+1)\delta\le\mathcal E. \tag{8}
$$

还可约束非线性代数集的余维。设 $Z_\delta$ 的复余维为 $c$。若 $r\ge4$ 且 $c+1\le r/4$，则
$$
 \boxed{\displaystyle \mathcal E\ge \frac{\delta r^2}{4(c+1)} .} \tag{9}
$$

取一个维数为 $r-c$ 的不可约分支 $Z$，它包含零点。取 $k=\lfloor r/(2(c+1))\rfloor$，在 $Z$ 中取 $k$ 个线性无关的 $\xi_i$。这是可能的，因为其线性张成维数至少 $r-c$。所有平移 $\xi_i-Z$ 均含零点。故它们的交维数至少 $r-kc$。这里使用[仿射空间交维数不等式，Stacks Project 43.13.4](https://stacks.math.columbia.edu/tag/0AZL)，亦可在 $Z^k$ 中令 $k$ 个平移后的向量相等，只加上 $(k-1)r$ 个线性方程，解集非空，由主理想定理逐个截取得到维数下界。因此在交中还可取 $l=r-k(c+1)\ge r/2$ 个 $\eta_j$，使两组合在一起仍线性无关。把它们补成 $W^*$ 的基，至少 $2kl$ 条边的差落在 $Z_\delta$ 中。用 (3) 及 $k\ge r/(4(c+1))$ 即得 (9)。

最后用 (6) 中 $k=u=v=1$、$T_1=1$ 的情形，
$$
 2^{-r}\operatorname{rank}I_\xi \ge b_*/2-(b_{\ker\xi}-b_*)/2 .
$$
故 $\operatorname{rank} I_\xi\le(1/2-\eta)\dim H$ 的非零方向必落入 $Z_{2\eta b_*}$。由 (8)、(9) 和 $\mathcal E=O(r\log r)$ 得到篇首结论。一般实子空间也可据此避开坏方向，因为复代数闭集的补开集若非空，则在实参数中也有点。

## 6　加强为全部坏方向的线性张成维数

下面的结论比第 5 节的余维估计更强，完全使用线性代数。它能排除许多彼此独立而且各自例外的方向。对于 $0<\eta\le1/2$，定义
$$
 Z(\eta)=\big\{\xi:\operatorname{rank}I_\xi\le(1/2-\eta)\dim H\big\},
 \qquad \ell_*=\mathcal B/b_*.
$$

**定理。** 实、复两个域上均有
$$
 \boxed{\displaystyle \dim\operatorname{span}Z(\eta)=O_\eta(\sqrt{\ell_*}).} \tag{10}
$$
特别地，若 $D$ 固定，$a=O(r)$ 而 $b_*$ 有上下正常数界，则全部坏方向所在的单个线性子空间维数为 $O_\eta(\sqrt{r\log r})$。对预先指定的任意一组 $m$ 个线性无关方向，若 $m/\sqrt{\ell_*}\to\infty$，每个固定 $s$ 个不同方向上的收缩乘积，在均匀不放回抽取时满足
$$
 \mathbb E\operatorname{rank}(I_{\xi_{i_1}}\cdots I_{\xi_{i_s}})
 =(2^{-s}+o(1))\dim H. \tag{11}
$$
这些方向无需处在一般位置。

### 6.1　任意稳定子空间上，一条随机差边仍有大秩

将 $m$ 个预定的独立方向记为 $\xi_i$。固定 $V\subset H$，假定所有单收缩保持 $V$，无需分次。在这 $m$ 个下标中等概率不放回抽 $2k$ 个，两两分组，得到差向量 $\lambda_j=\xi_{u_j}-\xi_{v_j}$。置 $K=\langle\lambda_1,\ldots,\lambda_k\rangle$，$P=K^\perp$，$N=\dim H$，
$$
 w=b_P/b_*,\qquad w_0=\exp\!\left(\frac{4k\ell_*}{m^2}\right),\qquad 4k\le m .
$$
则 $\mathbb E w\le w_0$。事实上每步在剩余方向上均匀抽一条有向边，先前没有用过的向量在模掉已取差向量后仍线性无关。用 (3) 时，把剩余向量补成基，并舍弃其他非负项。每步有至少 $m^2/4$ 条可抽边，且 $\mathcal B/b_*$ 在逐步删方向时不增，故每步归一化维数的条件期望至多乘 $1+4\ell_*/m^2$。

对每种抽取结果先用第 4 节的模型 $\widetilde C=H^*(X_P)\otimes\Lambda K^*$，其维数为 $wN$，边界维数为 $(w-1)N/2$。在循环中取 $V$ 的原像 $\widetilde V$，它对这 $k$ 个普通收缩封闭。取以这 $k$ 个方向为坐标的正交外幂基。每个收缩算子范数至多 1，故在 $\widetilde V$ 上的秩至少是其 Hilbert–Schmidt 范数平方。对 $k$ 个方向相加，下界就是外次数算子在 $\widetilde V$ 上的压缩迹。外次数低于 $k/2$ 的所有负偏差之和至多为 $wN\sqrt k/4$，因为公平二项分布的绝对偏差均值至多为标准差 $\sqrt k/2$，负半边只占一半。于是
$$
 \frac1k\sum_{j=1}^k \operatorname{rank}(I_{\lambda_j}|V)
 \ge \frac{\dim\widetilde V}2-\frac{wN}{4\sqrt k}
       -\frac{(w-1)N}2
 =\frac{\dim V}2-\frac N4\left(w-1+\frac w{\sqrt k}\right).
$$
因每条抽取边的边缘分布相同，取期望后，对于一条均匀差边有
$$
 \mathbb E\operatorname{rank}(I_{\xi_i-\xi_j}|V)
 \ge\frac{\dim V}2-eN,\qquad
 e=\tfrac14(w_0-1+w_0/\sqrt k). \tag{12}
$$
这里的误差用 $N$ 归一化，可以统一用于任意 $V$。若在抽取前已排除至多 $t$ 个下标，且 $m\ge 4k+2t$，上面剩余有向边条数的下界仍然有效，因为最后一次抽取前至少还剩 $m/2+2$ 个下标。因此在这个版本中仍可保留同一个 $w_0$ 和 $e$。

### 6.2　两条收缩之间有一个二阶秩不等式

若 $A,B$ 是同一空间上反交换、平方为零的两个算子，则
$$
 \operatorname{rank}A+\operatorname{rank}B
 \ge \operatorname{rank}(A-B)+2\operatorname{rank}(AB). \tag{13}
$$
确实，把它们看作二元外代数的作用。按 (7) 后面的自由直和论证，可裂去秩为 $\operatorname{rank}(AB)$ 的自由直和项，其上逐份有 $2+2=2+2$。在补模上乘积为零，剩下的就是秩的次可加性。

对 $s$ 个均匀不放回抽取的下标，记
$$
 a_s=\frac{2^s}{N}\mathbb E\operatorname{rank}
       (I_{\xi_{i_1}}\cdots I_{\xi_{i_s}}).
$$
有 $a_0=1$，$0\le a_s\le1$，后者也由自由直和项可见。条件于已选的 $s$ 个方向，令 $V$ 为它们的收缩乘积的像，因反交换性而对所有收缩封闭。在 $V$ 上对另两条未选的方向使用 (13)，再用 (12) 估计右侧第一项，最后对已有选择取期望，得到
$$
 a_{s+2}\le 2a_{s+1}-a_s+2^{s+1}e .
$$
这对 $0\le s\le t-2$ 同时成立，只须 $m\ge4k+2t$。两次求和得
$$
 a_t\le1-t(1-a_1)+2e(2^t-t-1). \tag{14}
$$

若所有方向都属于 $Z(\eta)$，则 $a_1\le1-2\eta$。取 $t=\lceil 1/\eta\rceil$，$k=2^{2t+4}$。若 $m\ge4k+2t$ 且 $m^2\ge2^{t+6}k\ell_*$，则 $w_0\le 1+2^{-t-3}$，$2e\,2^t<1$，与 $a_t\ge0$ 及 (14) 矛盾。由于 $\ell_*\ge1$，这证明 (10)。

若 $m/\sqrt{\ell_*}\to\infty$，令 $k$ 趋于无穷而 $k\ell_*/m^2\to0$，则 $e\to0$。任何子列都有子列使所有固定 $s$ 的 $a_s$ 同时收敛。极限序列凹、非负，初值为 1，且每一项至多为 1，所以恒等于 1。即得 (11)。

[复算程序](curvature_check.py)在 54 个混合收缩复形上核对有向边的全次数估计、二阶矩和带参数的不等式，并在其中 36 个上直接计算同调上的矩阵系数收缩秩。一般超平面的独立曲线证明见[向量丛手稿](BUNDLES.md)。定理涉及的任意维数、一般位置和渐近极限仍依赖上述数学论证。


## 7　把若干方向事先绑为一组

固定 $s\ge1$。任取 $m$ 组、每组 $s$ 个方向，假定全部 $ms$ 个方向合在线性无关。记每组的收缩乘积为 $J_j$，$K$ 为全部方向张成的空间，$P=K^\perp$，$N=\dim H$，$w=b_P/b_*$。这里选择的是指定组，不能直接套用 (11) 的随机抽取结论。

**命题。** 对任意收缩稳定子空间 $V\subset H$，令 $p=2^{-s}$。有
$$
 \boxed{\displaystyle
 p\dim V-wN\sqrt{\frac{p(1-p)}m}
 \ \le\ \frac1m\sum_{j=1}^m\operatorname{rank}(J_j|V)
 \ \le\ p\dim V .} \tag{15}
$$
例如，只要 $w=o(\sqrt m)$，对 $H$ 本身至少有 $1-o(1)$ 比例的组使该组的外代数在 $H$ 中有维数占比 $1-o(1)$ 的自由直和项。可以只对一部分组使用此命题，$w$ 也只用所选的组计算。

### 7.1　上下两个外次数投影

在任意有限维自由收缩模 $F$ 上取收缩稳定子空间 $U\subset T\subset F$，写 $M=\dim F$。把各组补为一组方向基，在 $F$ 的每个自由因子上都用相应的正交外幂基。令 $L_j$ 和 $A_j$ 分别为第 $j$ 组的外次数等于 $0$ 和 $s$ 的正交投影。则
$$
 \operatorname{rank}(J_j|T/U)\ge
 \operatorname{tr}(\Pi_T A_j)-\operatorname{tr}(\Pi_U L_j), \tag{16}
$$
其中 $\Pi$ 表示向相应子空间的正交投影。事实上，$J_j$ 在 $T$ 上的秩至少为其 Hilbert–Schmidt 范数平方，即第一项。投影到商的损失是 $\dim(J_jT\cap U)$，而 $J_jT$ 已被该组每个单收缩消去，所以 $J_jT\cap U\subseteq U\cap\operatorname{im}L_j$，维数至多为第二项。限制到 $U$ 上各单收缩的共同核这一点，允许保留 $p\dim U$ 的主项。

在坐标基上，$\sum_j A_j$ 及 $\sum_j L_j$ 各自的特征值按重数归一化均服从 $\operatorname{Bin}(m,p)$。相对均值的正偏差或负偏差总量均至多为 $M\sqrt{mp(1-p)}/2$。对 (16) 取平均，得到下界
$$
 p\dim(T/U)-M\sqrt{p(1-p)/m}.
$$
用第 4 节消去其余方向后的模型，$F=H^*(X_P)\otimes\Lambda K^*$，$M=wN$。取 $U$ 为边界，$T$ 为 $V$ 在循环中的原像，即得 (15) 左边。右边由各组分别使用 (7) 后的自由直和论证得到。

### 7.2　两个小子空间的版本

若 $T,U$ 在 $F$ 中占比都很小，令
$$
 g(x)= x\sqrt{\frac{\log(M/x)}{2m}}\quad(0<x\le M),\qquad g(0)=0.
$$
同一左边界可改为
$$
 \frac1m\sum_j\operatorname{rank}(J_j|T/U)
 \ \ge\ p\dim(T/U)-g(\dim T)-g(\dim U). \tag{17}
$$

证明时，以秩为 $x>0$ 的投影 $\Pi$ 的对角元除以 $x$，在 $M$ 个基向量上得到每点质量至多 $1/x$ 的概率分布。令 $Y$ 为 $\sum_j A_j-mp$ 或 $\sum_j L_j-mp$ 的某个对角元。对这个新分布，任取 $\lambda>0$，
$$
 \exp(\pm\lambda\,\mathbb E Y)\le
 \mathbb E\exp(\pm\lambda Y)
 \le (M/x)\exp(m\lambda^2/8).
$$
最后一项来自原来均匀分布的二项指数矩。单个 Bernoulli 变量的对数指数矩二阶导数为倾斜分布下的方差，至多 $1/4$，故中心化后对数至多为 $\lambda^2/8$。取对数并最小化，除以 $m$ 后得 $x|\mathbb E Y|/m\le g(x)$。在 (16) 两项上分别使用即得 (17)。

### 7.3　十维时无须估计 $w$ 的四列

设 $B$ 如[十维判据](DIRECTIONAL.md)，$n=b_2(B)\to\infty$，陈类为 $H^2(B)$ 的基，$b_3(B)=O(n)$，$b_*=O(1)$。写
$$
 V_i=\bigoplus_q E_\infty^{i,q}(X),\qquad
 V_{\mathrm{out}}=V_2\oplus V_3\oplus V_7\oplus V_8 .
$$
不论上述指定组的 $w$ 如何，都有
$$
 \boxed{\displaystyle
 \frac1m\sum_j\operatorname{rank}(J_j|V_{\mathrm{out}})
 =p\dim V_{\mathrm{out}}+O\!\left(2^n\sqrt{\frac{\log n}{m}}\right).} \tag{18}
$$
左侧换成在 $H$ 上的平均秩，可以保留相应下界。特别地，固定 $s$、$m/\log n\to\infty$ 时，误差是 $o(2^n)$。若其余列总维数为 $o(2^n)$，则整个 $H$ 上也有主项 $p\dim H$ 及 $o(2^n)$ 的误差。

第三列的唯一可能入射来自第一列或第零列。第一列为零，第零列在 $d_2$ 后只剩单位，故 $V_3$ 是 $H^3(B)\otimes\Lambda W$ 中的稳定子空间。第二列只模去 $d_2$ 从第零列射来的像，维数为 $2^n-1$。所以 $V_2$ 是 $H^2(B)\otimes\Lambda W$ 中一对稳定子空间的商，分子和分母的维数均为 $O(2^n)$。上述单收缩在每页诱导次数 $(0,-1)$ 的作用，可直接在过滤 Hirsch 模型上看出。两次用 (17)，此时 $M=O(n2^n)$，$x=O(2^n)$。写 $y=x/2^n$，利用有界区间上 $y^2|\log y|$ 有界，就得到 (18) 的误差。若系数空间为零，直接略去该列。

底及外代数的对偶使第二页有完全配对，微分为导子，顶格没有入射，故配对逐页传到最终页。单收缩在各页的互补列上也互为带次数符号的转置，反序相乘只多一个符号。因此第七、八列贡献同样的秩。实际 $H$ 上的乘积保持过滤，秩不小于伴随分次上的秩。这里没有估计第四至第六列的误差。

### 7.4　仅凭 (10)、(11) 不能推出指定组的结论

以下是抽象外代数模，不断言来自环面丛。取 $2m$ 个方向 $a_i,b_i$，$1\le i\le m$。取 $L=2^m$ 份 $m$ 元自由收缩模的直和，故总维数为 $2^{2m}$。第 $l$ 份中，$I_{a_i}$ 为第 $i$ 个普通收缩，而 $I_{b_i}=\lambda_l I_{a_i}$，其中 $\lambda_l$ 两两不同且非零。

任一非零方向在至多一份中作用为零，因而总秩比例至少是 $(1-1/L)/2$。从这 $2m$ 个方向中均匀不放回选固定 $s$ 个，其下标 $i$ 重复的概率至多为 $\binom{s}{2}/(2m-1)$。没有重复时，乘积的秩比例恰为 $2^{-s}$。然而预先指定的 $m$ 个乘积 $I_{a_i}I_{b_i}$ 全都为零。

实际上，对任意一组独立方向随机抽取时的 (11) 也成立。固定某一份，投影到该份的 $m$ 维方向空间后，若原先只有 $M'$ 个独立方向，可能全部进入核。改为先对所有份平均。给定已抽出的 $j$ 个方向，若再取的第 $j+1$ 个方向使投影秩不增，且这个现象对一般 $\lambda$ 成立，则它属于这 $j$ 个方向在有理函数域 $\mathbb F(\lambda)$ 上的投影张成空间的原像。这个原像作为常向量空间维数至多为 $2j$，因为在两个不同的一般参数值上的投影合在一起是单射。故其余 $M'-j$ 个候选中至多 $j$ 个满足此条件。否则，只在至多 $j+1$ 个参数值上秩增长会失败，可取一个非零的最高阶子式，次数至多为 $j+1$。对 $j=0,\ldots,s-1$ 求和即得当 $M'\to\infty$、$s$ 固定时的结论。这说明指定成组的问题还需要用到 $H$ 的来源。


[复算程序的分组部分](curvature_check.py)还核对混合复形上的 (15)、外次数区间商上的 (15)、(16) 和上述反例的坐标抽样计数。


## 8　单方向代价与收缩秩亏损的双边比较

在这里利用主丛模型中的乘法。记 $d_0=\lfloor D/2\rfloor$，令 $\xi\ne0$，$P=\ker\xi$。有
$$
 \boxed{\displaystyle
 1-\frac{2\operatorname{rank}I_\xi}{N}
 \ \le\ \frac{b_P}{b_*}-1
 \ \le\ d_0\left(1-\frac{2\operatorname{rank}I_\xi}{N}\right).} \tag{19}
$$

取 $\xi(u)=1$。加入外生成元 $u$ 之前，记其对应陈类在 $H^*(X_P)$ 上的乘法为 $T$。因它来自底上二次类，$T^{d_0+1}=0$。按 $u$ 分解映射锥，得
$$
 0\longrightarrow\operatorname{coker} T\longrightarrow H
 \longrightarrow\ker T\longrightarrow0 ,
$$
这里略去次数平移。收缩 $I_\xi$ 恰为先投到 $\ker T$，再经自然映射到 $\operatorname{coker} T$，最后包含回 $H$，在齐次分量上至多相差次数符号。确实，代表元写成 $z+yu$ 时收缩只给出 $\pm y$。

若 $T$ 的长度 $i$ 的 Jordan 链有 $c_i$ 条，则
$$
 N=2\sum_i c_i,\qquad \operatorname{rank}I_\xi=c_1,\qquad
 b_P/b_*=\frac{\sum_i i c_i}{\sum_i c_i}.
$$
这是因为长于 1 的链的核向量在余核中为零。对每个 $i\ge2$ 有 $1\le i-1\le d_0$，所以 (19) 成立。

从而对固定 $D,\alpha>0$，所有 $b_{\ker\xi}\ge(1+\alpha)b_*$ 的方向张成空间维数为 $O_{D,\alpha}(\sqrt{\ell_*})$。只须在 (10) 中取 $\eta=\alpha/(2d_0)$，若 $\alpha>d_0$ 则集合为空。故当 $a=O(r)$、$b_*$ 有上下正常数界时，给定任意一组 $m\gg\sqrt{r\log r}$ 个独立方向，且 $m/\sqrt{r\log r}\to\infty$，从中均匀选一个方向删除，归一化代价的期望为 $o(1)$。这里允许的方向集可以完全由特殊点构成。

