# 稠密矩阵的四次迹与可忽略的方向

沿用[中间比例稿](MIDDLE17.md)。主环面丛 $T^u\to X\to B$ 的底为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。记
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),
 \qquad E=2+2n+2\ell,\quad h=2m+s .
$$
将陈类补齐到 $W=H^2(B;\mathbb C)$ 的基。记补齐后的总上同调为 $H$，$N=\dim H$，$b=N/2^n\le b(X)/2^u$，$\beta=(E+h)/b$。$I_\xi$ 为 $H$ 上沿 $\xi\in W^*$ 的实际收缩。

对任意线性矩阵族 $\mu:W\to\operatorname{Hom}(U,V)$，以 $\mathcal M$ 表示把每个条目 $\xi$ 换成 $I_\xi$ 后的矩阵。以下估计允许矩阵宽度增长。相对于中间比例稿有两点变化。

* 在子空间 $P\subset W$ 上计算系数矩阵，$P$ 外的系数可以任意连接所有行和列。
* 计算四次迹时，可换用对偶矩阵族。对个别大的奇异值，还可以利用相应奇异向量的结构降低它的贡献。

## 1　下界和十维推论

令 $c=\operatorname{codim}P$。在 $P$ 上先作固定的源限制、靶投影和可逆换基，写所得矩阵为
$$
 \sum_{i=1}^q\xi_i A_i,\qquad \xi_i\in P^*\text{ 线性无关},\qquad
 A_i\in\mathbb C^{v\times d}\text{ 线性无关}.
$$
任取同型矩阵 $B_i$ 使 $\operatorname{tr}B_i^* A_j=\delta_{ij}$。在矩阵空间上使用 Frobenius 内积，定义
$$
 \mathcal L(Z)=\sum_{ij}Z_{ij}B_i^*A_j-\frac{\operatorname{tr}Z}d I_d,\qquad
 G=\mathcal L^*\mathcal L .
$$
选 $\gamma\ge0$ 和有限多个 $q$ 阶矩阵 $Z_l$，只要求
$$
 G\ \le\ \gamma I+\sum_l |Z_l\rangle\langle Z_l| . \tag{1}
$$
这里 $|Z\rangle\langle Z|$ 把 $T$ 送到 $Z\operatorname{tr}(Z^*T)$。例如可取 $G$ 的所有大于 $\gamma$ 的特征值 $\lambda$ 及相应正交单位特征向量，将各向量乘 $\sqrt{\lambda-\gamma}$。令
$$
 D=\left(\frac1d+\gamma+
 \min\left\{\left\|\sum_l Z_l^*Z_l\right\|_{\rm op},
                 \left\|\sum_l Z_l Z_l^*\right\|_{\rm op}\right\}\right)^{-1}. \tag{2}
$$
若 $A_i$ 正交归一，取 $B_i=A_i$、$\gamma=\|G\|_{\rm op}$ 和空表，就回到[中间比例稿式 (2)](MIDDLE17.md)。

**定理（工作稿）。** 假定 $n\to\infty$，$\beta=O(n)$。以下两种范围均有
$$
 \boxed{\displaystyle \operatorname{rank}\mathcal M\ge (1-o(1))DN .} \tag{3}
$$

1. $c$ 有界且 $q/\log n\to\infty$。
2. $(c+1)n\log^2 n=o(q^2)$。例如 $q$ 与 $n$ 同阶时可以取任意 $c=o(n/\log^2 n)$。

第一种范围使用[分组自由性稿](FREE16.md)。第二种范围以[删方向稿](CURVATURE.md)中的一般子空间估计为基础，独立于分组自由性稿。第 5 节给出第二种范围中无法通过原来的全空间判据取得线性下界的例子。

**推论。** 对 $\mu_p(w):H^p(B)\to H^{p+2}(B)$ 乘以 $w$ 的矩阵，$p=2,3,4$，分别按上述任一范围取一次 (2)，得到 $D_p$。允许分开选择 $P$，也可略去任意块并取 $D_p=0$。若固定 $C,\varepsilon>0$ 满足
$$
 E+h\le Cn,\qquad 2D_2+2D_3+D_4\ge\min(E,h)+\varepsilon n, \tag{4}
$$
则充分大时 $b(X)>(1+\varepsilon/C)2^u$。此推论不另假设 $\beta=O(n)$。

## 2　对偶矩阵与谱分解

对任意 $N$ 阶方阵 $X_i$，记
$$
 \delta(X)=\min_{U'\subset\mathbb C^N}
 \left(N-\dim U'+\dim\sum_i X_i U'\right).
$$
有如下有限不等式，
$$
 \boxed{\displaystyle \operatorname{rank}\sum_i A_i\otimes X_i\ \ge\ D\delta(X).} \tag{5}
$$
由[中间比例稿式 (6)](MIDDLE17.md)，可以在每个 $X_i$ 两侧同时乘同一对可逆矩阵得到 $Y_i$，使
$$
 \sum Y_i^*Y_i\le I,\qquad \sum Y_iY_i^*\le I,\qquad
 \sigma=\sum\|Y_i\|_F^2\longrightarrow\delta(X).
$$
以 $Y$ 表示竖排 $Y_i$ 的矩阵。令 $T_A=\sum_i A_i\otimes Y_i$，同样定义 $T_B$。写
$$
 Z=T_B^*T_A=\frac{I_d}d\otimes\sum_iY_i^*Y_i+
     (\mathcal L\otimes1)\left(\sum_{ij}E_{ij}\otimes Y_i^*Y_j\right).
$$
两项正交，$\operatorname{tr}Z=\sigma$。第一项的平方范数至多 $\sigma/d$。对第二项应用 (1)，$\gamma I$ 的贡献至多为
$$
 \gamma\sum_{ij}\|Y_i^*Y_j\|_F^2
 =\gamma\operatorname{tr}\left[\left(\sum_iY_iY_i^*\right)^2\right]\le\gamma\sigma.
$$
其余贡献至多为 $\sum_l \|Y^*(\overline{Z_l}\otimes I)Y\|_F^2$，这里横线为逐项共轭。由 $YY^*\le I$，对任意 $R$ 有
$$
 \|Y^*(R\otimes I)Y\|_F^2
 \le\operatorname{tr}\big(Y^*(R^*R\otimes I)Y\big).
$$
取 $R=\overline{Z_l}$ 并求和，或在左边取伴随后再估计，得到两种算子范数上界中较小的一项乘 $\sigma$。因此 $\|Z\|_F^2\le\sigma/D$。将 $Z$ 左乘其像空间的正交投影再取迹，Cauchy 不等式给出
$$
 \sigma^2\le\operatorname{rank}(Z)\|Z\|_F^2
 \le\operatorname{rank}(T_A)\sigma/D.
$$
取极限即得 (5)，其中没有要求 $Z$ 自伴。取代入方阵阶数为 1，立刻得到
$$
 D\le \min_{\lambda\ne0}\operatorname{rank}\sum_i\lambda_i A_i . \tag{6}
$$

**奇异向量为何有用。** 对特征值 $\lambda$，若单位特征向量是酉矩阵除以 $\sqrt q$，则 (2) 只为超过 $\gamma$ 的部分增加 $(\lambda-\gamma)/q$。第 4 节的计算中，大特征值的贡献也可这样处理。

## 3　在过滤后估计 $\delta$

按[过滤稿第 1 节](FILTER16.md)取 $W=P\oplus U_0$，用至多出现 $j$ 个 $U_0$ 外指标的子复形在 $H$ 上给出递增过滤 $F_j$。其层 $G_j=F_j/F_{j-1}$ 及总和 $G'=\bigoplus_{j=0}^c G_j$ 满足
$$
 \dim G_j\le\beta N2^{-c}\binom cj .
$$
所有实际收缩保持过滤，消去 $P$ 的方向严格降层。故在 $G'$ 上诱导的收缩 $J_\xi$ 只依赖 $\xi\in P^*$。由伴随分次秩不增及 (5)，
$$
 \operatorname{rank}\mathcal M\ge
 \operatorname{rank}\sum_i A_i\otimes J_{\xi_i}
 \ge D\,\delta\big((J_{\xi_i})_i\big).
$$
这里先对原矩阵取伴随分次，再作系数限制与投影。

**有限层情形。** 若 $c$ 有界，对任意固定 $a$ 将 $q$ 个方向每 $a$ 个合为一组，略去末尾不足一组者。任意提升这些方向到 $W^*$ 仍然独立。由[有环矩阵稿式 (5)](GRAPH16.md)，在 $G'$ 上可选到一组，使其外代数作用具有余维 $o(N)$ 的自由直和项。由[中间比例稿第 4 节](MIDDLE17.md)，
$$
 \liminf\delta/N\ge1-2^{-a}\binom a{\lfloor a/2\rfloor}.
$$
令 $a\to\infty$ 即得 (3)。

**层数允许增长。** 我们需要以下简单事实。若 $F$ 是 $k$ 元外代数的自由模，$S\subset T\subset F$ 是两个稳定子空间，则在商 $T/S$ 上
$$
 \dim(T/S)-\delta(T/S)\le 2^{-k}\binom k{\lfloor k/2\rfloor}\dim F . \tag{7}
$$
这里 $\delta$ 使用全部 $k$ 个生成元。确实，任取 $T/S$ 的子空间，令其原像为 $V$，$J V$ 在本段表示 $k$ 个生成元作用于 $V$ 后的像之和。该子空间的维数减对应像维数等于 $\dim V-\dim(J V+S)$，至多为 $\dim V-\dim J V$。对自由模使用中间比例稿第 4 节的二项式下界即得 (7)。

将 $q$ 个方向提升，记其张成空间为 $Q_0$。取
$$
 k=\left\lfloor q^2/(n\log n)\right\rfloor .
$$
在第二种范围内 $k\to\infty$ 且 $k=o(q)$。在 $Q_0$ 中取一般的 $k$ 维 $K_0$。由[删方向稿式 (5)](CURVATURE.md)，以 $P'=K_0^\perp$ 记所余方向，
$$
 w=b_{P'}/b=O(1).
$$
事实上，该式除以 $b$ 后，指数为 $O(n\log n)\,k/((q-k+1)(q+1))=O(1)$，指数前的系数是 $1+O(\beta/(n\log(2\beta)))=O(1)$。同稿第 4 节给出一个维数为 $wN$ 的自由收缩模，其稳定子空间的商为 $H$，使用的是 $K_0$ 中的收缩。于是每个 $G_j$ 都是这个自由模中两个稳定子空间的商，只须将过滤拉回到循环空间即可。

用 $K_0$ 的生成元时，$\delta$ 在直和上可加。对两项的情形，把任意子空间投影到第一项，再取它与第二项的交，维数相加恰为原维数，相应像维数相加至多为原像维数。反向直接取直和。增加方向只会使 $\delta$ 增大，因此可先逐层使用 (7)，每层损失至多 $O(N/\sqrt k)$。

中心区间 $|j-c/2|\le\sqrt{c\log n}$ 外的维数之和至多 $2\beta N/n^2=o(N)$，这是公平二项分布的指数尾界，$c=0$ 时直接取唯一一层。故
$$
 N-\delta\big((J_{\xi_i})_i\big)
 \le O\left(\frac{1+\sqrt{c\log n}}{\sqrt k}\right)N+o(N)=o(N),
$$
证明第二种范围下的 (3)。

**证明十维推论。** 对外代数 $\Lambda W$ 先按 $U_0$ 外指标数取分次，$P$ 上的收缩仍作用在自由模上。故 (5) 给出每块下界 $(1-o(1))D_p\,2^n$。由 (6) 各 $D_p=O(n)$。按[中间比例稿第 4 节](MIDDLE17.md)，利用对偶并计入第二页微分平方为零，得到 $2D_2+2D_3+D_4\le(E+h)/2+o(n)$。由 (4)，$|E-h|\ge2\varepsilon n-o(n)$。[交换迹](MODULES.md)给出 $b\ge |E-h|/(E+h)$，故 $\beta=O(n)$。再对实际收缩使用 (3)，同一交换迹估计给出
$$
 |E-h|\le b\big(E+h-2(2D_2+2D_3+D_4)+o(n)\big)
 \le b\big(|E-h|-2\varepsilon n+o(n)\big).
$$
由 $|E-h|\le Cn$ 即得推论。

## 4　重复差值的代价

取素数 $p\ge5$，在 $\mathbb C^p$ 上用
$$
 W_{ab} e_x=\exp(2\pi\mathrm i b x/p)e_{x+a},\qquad (a,b)\in\mathbb F_p^2 .
$$
对集合 $S\subset\mathbb F_p^2$，取 $A_g=B_g=W_g/\sqrt p$，每个 $g\in S$ 用独立方向。由[中间比例稿第 5 节](MIDDLE17.md)，$A_g^* A_h$ 是 $W_{h-g}/p$ 乘一个单位标量。对 $g=h$ 这项在 $\mathcal L$ 中被消去，对不同非零差值则两两正交。

令 $r_z=\#\{g\in S:g+z\in S\}$。对任意整数 $t\ge0$，保留 $r_z>t$ 的非零差值为集合 $B$。定义
$$
 b_+=\max_{g\in S}\#\{z\in B:g+z\in S\},\qquad
 b_-=\max_{g\in S}\#\{z\in B:g-z\in S\}.
$$
则 (2) 可取到至少
$$
 \boxed{\displaystyle \frac p{1+t+\min(b_+,b_-)} .} \tag{8}
$$
事实上，对每个非零差值，$G$ 的对应块为 $|Z_z\rangle\langle Z_z|$，矩阵 $Z_z$ 的非零元在 $(g,g+z)$ 处，模长均为 $1/\sqrt p$。该块的特征值上界为 $r_z/p$。对 $B$ 以外的块用 $\gamma=t/p$，其余保留整块。因每个 $Z_z$ 每行每列至多一个非零元，两个算子范数分别是 $b_-/p,b_+/p$。这证明 (8)。

取 $S=\{(a,a^2+e):a\in\mathbb F_p,\ e=0,1\}$。第一坐标差非零时，固定两个 $e$ 的取值便唯一确定有序对，故重数至多为 4。其余非零差值只有 $(0,\pm1)$，各有重数 $p$，但每个点只有一条这样的出边和一条入边。因此取 $t=4$ 得 $D\ge p/6$。若在同一组系数上只取 $\gamma=\|G\|_{\rm op}$、空表，则 $\gamma=1$，下界不足 1。这个比较固定了系数和基，未对所有压缩求极值。

## 5　压缩系数无法删掉的额外方向

仍取素数 $p\to\infty$。先在 $P$ 上取中间比例稿第 5.1 节的 $q\sim p/5$ 个独立方向，矩阵为 $W_{j,j^2}$，$j$ 遍历那里选取的指标集合。于是 $D=p/2$，且任意标量上三角抽取的阶数均为 $o(p)$。

再加下列 $c=o(p/\log^2 p)$ 个独立方向，使 $n=q+c$，矩阵大小保持 $p$ 阶。令
$$
 a=\lfloor p^{1/4}\rfloor,\qquad t=\lfloor p/a\rfloor,\qquad
 L=\lceil\log p\rceil,\qquad c=a^2 L .
$$
在前 $at$ 个坐标上附加
$$
 E_{ij}\otimes V_l,\qquad 1\le i,j\le a,\quad 1\le l\le L,
$$
其余坐标补零，$V_l$ 为 $t$ 阶矩阵。可以选它们使不存在两个维数均至少为 $tL^{-1/3}$ 的子空间 $U\subset\mathbb C^t,\ Z\subset(\mathbb C^t)^*$ 满足 $Z V_l U=0$ 对所有 $l$ 成立。

确实，若有这样的子空间，可以各缩小到 $b_0=\lceil tL^{-1/3}\rceil$ 维。在两组 Grassmann 坐标片上共有 $2b_0(t-b_0)$ 个复参数。固定子空间后，条件对 $L$ 个矩阵给出 $L b_0^2$ 条独立线性方程，这个数严格大于参数数目。具体地，选定两个单位子块的坐标片后，每个矩阵相应的 $b_0\times b_0$ 子块由其余条目和子空间参数唯一决定。因此坏矩阵组落在有限多个低维光滑像中，测度为零。

**与全空间检验的差别。** 对此矩阵族作任意一次固定的源限制和靶投影，在全部方向上计算 (2)。若有某个附加矩阵压缩后非零，则由 (6) 有 $D\le t=o(p)$。若它们全部变零，记所用源向量及靶泛函张成的空间分别为 $U',Z'$。将其各自前 $at$ 个坐标分成 $a$ 组，再将各组投影的像分别相加得 $U,Z$。此时 $ZV_l U=0$，因为所有 $(i,j)$ 都已计入。因此
$$
 \min(\dim U',\dim Z')\le a b_0+(p-at)=o(p).
$$
再由 (6) 得 $D=o(p)$。所以在全空间上，即使允许预先作任意一次压缩和可逆换基，也无法由该谱判据获得线性下界。这包括中间比例稿原有的相应判据。

另一方面，在 $P$ 上计算并使用 (3) 第二种范围，实际秩至少为 $(p/2-o(p))N$。此例也没有长的标量上三角抽取。若存在一个阶数 $k$ 的抽取，在全空间一般位置代值可知所有源向量独立，所有靶泛函也独立。令 $t_0=\lceil p^{9/10}\rceil$。当 $k\ge t_0$ 时，只在 $P$ 上考察前 $t_0$ 个源向量，它们的全部像已张成至少 $p-o(p)$ 维，见中间比例稿第 5.1 节。后 $k-t_0$ 个独立靶泛函均消去这个空间，故 $k=o(p)$，无须限制后的对角条目仍非零。

若第三列能抽出上述族，$m=p$、$s=2p$、$\ell/n\to5/4$，则 $h/n\to20$、$E/n\to9/2$。在 (4) 中取 $D_3=p/2$，其余取零，仍可用 $C=25,\varepsilon=2/5$。这里给出的是中间比例的条件检验和抽象矩阵的区分例。未断言这些复矩阵和给定维数同时由某组底空间实现，也没有改善[比例稿](RATIO17.md)中不加矩阵条件的端点。

[标准库复算](dense18_check.py)检查 (1) 中大特征值的保留、(5) 中的矩阵迹估计、(7) 的小维数单项式商以及 (8) 的差值计数。一般证明和引用的主丛结果仍待独立审阅。
