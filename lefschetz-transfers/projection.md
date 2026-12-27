# 从平面投影恢复 Cayley–Bacharach 点集上的曲线

*研究手稿。下文给出 Picoco 问题在特征零、互异点情形的候选证明，尚未经同行审阅。重点是第 3、4 节的提升论证，尤其是投影点落在候选曲线奇点时的处理。*

## 1　命题与文献中的问题

在代数闭特征零域 $k$ 上工作。设 $P\subset\mathbb P^N$ 是 $d$ 个互异点组成的非空集合，$N\ge2$。称 $P$ 满足 $\mathrm{CB}(l)$，若每个次数 $l$ 的齐次式只要在 $P$ 中除一点外的所有点上消失，在剩下一点也必消失。曲线一律取约化纯一维闭子簇，允许可约。给定一条包含 $P$ 的曲线，称只在一个分量上的点为该分量的私有点。

**定理 P（拟证）。** 设 $E,l\ge1$ 均为整数，$P$ 满足 $\mathrm{CB}(l)$，且

$$
d<(E+1)(l-E+2). \tag{P1}
$$

则存在包含 $P$ 的曲线 $D$，次数 $c\le E$。它包含在每一条次数 $\le E$ 且包含 $P$ 的曲线中。更精确地，

$$
c\le\min\{E,l-E+1,\lceil l/2\rceil\},\qquad
d\ge c(l-c+3). \tag{P2}
$$

$D$ 的每个次数为 $s$ 的不可约分量至少有 $s(l-c+3)$ 个私有点。$c$ 恰为 $P$ 的一般平面投影所能落入的平面曲线的最小次数。

取 $h=E+1$，将 Picoco 的次数参数 $k$ 记作 $l$，(P1) 就是 [Picoco，Question 1.1](https://arxiv.org/pdf/2201.01665#page=2) 的点数条件。该文 Theorem A 给出 $3\le h\le5$ 的情形，$h=2$ 在该文同页已有说明。若需要一条次数恰为 $h-1$ 的曲线，可为 $D$ 添加一般直线。[Levinson–Stapleton–Ullery，Question 0.2](https://arxiv.org/pdf/2304.09963#page=2) 以 $e=h-1$ 重述问题。[Banerjee，Theorem 1.13](https://arxiv.org/pdf/2403.07272#page=10) 给出渐近结果。[Huang–Kadets–Martin，Corollary 1.6 后的讨论](https://arxiv.org/pdf/2506.08848#page=3) 解释了相关的零周问题。这里按 Picoco 本人的原式取界，不对优先权作判断。

证明先把所有点投到平面。原点集的每个齐次坐标都给出一个比初始权重低一次的评价关系。Serre 对偶将二者之比转成投影曲线上的有理一次截面。对投影矩阵求导，可证这些一次截面在正规化上正则，且按原来的坐标逐点恢复给定点集。

## 2　投影、全非零权与平面次数

给每个点选定非零齐次向量 $v_j\in k^{N+1}$，$1\le j\le d$，坐标记 $v_{j\mu}$，$0\le\mu\le N$。由 $\mathrm{CB}(l)$，存在 $w_j\in k^\times$ 使

$$
\sum_{j=1}^d w_j A(v_j)=0
\quad\text{对每个次数 }l\text{ 的齐次式 }A. \tag{P3}
$$

事实上，评价像不包含任一坐标单位向量，所以它的零化空间不包含在任一个坐标超平面中。底域无限，便可同时避开这些超平面。

令 $T=(t_{i\mu})_{0\le i\le2,\,0\le\mu\le N}$ 为独立变量组成的三行矩阵，在 $\Omega=\overline{k(t_{i\mu})}$ 上工作。写

$$
y_j=T v_j,\qquad Q=\{[y_1],\ldots,[y_d]\}\subset\mathbb P^2_\Omega .
$$

矩阵满秩，投影中心避开各点及任意两点的连线，故所得点仍互异。先保留 $y_j$ 的实际向量，不分别归一化。由 (P3)，

$$
\sum_j w_j A(y_j)=0\quad(\deg A=l),\qquad
\sum_j w_j v_{j\mu} B(y_j)=0\quad(\deg B=l-1). \tag{P4}
$$

第二式用的是 $X_\mu B(TX)$，不要求每个 $v_{j\mu}$ 非零。两条关系均可对系数作扩域。

写 $h_Q(a)$ 为次数 $a$ 齐次式在这些向量上评价的秩。$a+b=l$ 时，两个评价像在非退化双线性型 $\sum_j w_j u_j u'_j$ 下正交，故

$$
h_Q(a)+h_Q(b)\le d .
$$

用 $a=\lfloor l/2\rfloor$、$b=\lceil l/2\rceil$。若没有次数 $\le b$ 的曲线通过 $Q$，这两个评价映射都单射，所以

$$
d\ge\binom{a+2}{2}+\binom{b+2}{2}
=\left\lfloor\frac{(l+3)^2}{4}\right\rfloor
\ge(E+1)(l-E+2).
$$

这与 (P1) 矛盾。取次数最低的平面曲线 $C=(g=0)$，$c=\deg g\le\lceil l/2\rceil$。线性方程的核在扩域下保持，故 $g$ 的系数可取在 $k(T)$ 中。最低次数保证它在 $\Omega$ 上约化，并保证每个不可约分量都有私有点。

**分量的点数。** 对次数 $s$ 的不可约分量 $B\subset C$，写 $Q_B$ 为其私有点。乘上其余分量的方程，(P4) 的第一式给出 $Q_B$ 在次数 $n=l-c+s$ 的全非零评价关系。平面上次数 $n$ 的式子满射到 $H^0(B,\mathcal O_B(n))$，因为 $H^1(\mathbb P^2,\mathcal O(n-s))=0$。故 $H^1(B,\mathcal I_{Q_B/B}(n))\ne0$。平面整曲线为 Gorenstein，$\omega_B=\mathcal O_B(s-3)$，Serre 对偶给出非零映射

$$
\mathcal I_{Q_B/B}\longrightarrow \mathcal O_B(s-3-n).
$$

两端都是整曲线上的无挠秩一层，故该映射单射。比较 Euler 示性数得到

$$
|Q_B|\ \ge\ s(n+3-s)=s(l-c+3). \tag{P5}
$$

点可以在 $B$ 的奇点上。对各分量求和得到 $d\ge c(l-c+3)$。若 $c\ge E+1$，因 $c\le\lceil l/2\rceil$，函数 $x(l-x+3)$ 在 $[E+1,c]$ 上递增，矛盾。故 $c\le E$。再用

$$
0<(E+1)(l-E+2)-c(l-c+3)
=(E+1-c)(l-E+2-c)
$$

得 $c\le l-E+1$，特别是 $l-c+3\ge E+2$。还需证明能把次数 $c$ 的平面曲线提升回原空间。

## 3　Serre 对偶给出的齐次坐标

以下 $\mathcal I=\mathcal I_{Q/C}$ 是约化点集在整个平面曲线上的理想层。它在奇点处未必可逆。平面曲线是 Cartier 除子，故 $\omega_C=\mathcal O_C(c-3)$。对任意相干层 $\mathcal F$，使用函子性同构

$$
H^1(C,\mathcal F)^\vee
=\operatorname{Hom}_C(\mathcal F,\omega_C).
$$

这里是全局层同态空间，见 [Stacks Project，Lemma 53.4.1(5)](https://stacks.math.columbia.edu/tag/0BS2)。该对偶不需要 $C$ 光滑或不可约。

对 $n\ge l-c$ 有 $c-3-n\le2c-3-l<0$，所以 $H^1(C,\mathcal O_C(n))=0$。由理想层的正合列，

$$
H^0(C,\mathcal O_C(n))
\longrightarrow H^0(Q,\mathcal O_Q(n))
\xrightarrow{\delta_n}H^1(C,\mathcal I(n))
\longrightarrow0 .
$$

用 $y_j$ 平凡化各纤维。次数 $n$ 的评价关系恰好对应于

$$
H^1(C,\mathcal I(n))^\vee
=\operatorname{Hom}_C(\mathcal I,\omega_C(-n))
\xrightarrow{\ \delta_n^\vee\ }
H^0(Q,\mathcal O_Q(n))^\vee
\tag{P6}
$$

的像，且 $\delta_n^\vee$ 单射。这里再次用到平面的齐次式给出 $C$ 上的全部截面。若 $R$ 是次数 $b$ 的式子，$n-b\ge l-c$，把左侧同态乘以 $R$ 对应右侧将每个权重乘以 $R(y_j)$。这是将次数 $n-b$ 的短正合列通过乘 $R$ 映入次数 $n$ 的短正合列，再对边界映射取对偶。不要求 $R$ 在 $C$ 上为非零因子。

由 (P4) 和 (P6)，存在唯一的同态

$$
\begin{aligned}
U&\in\operatorname{Hom}_C(\mathcal I,\omega_C(-l)),
&&\delta_l^\vee(U)=(w_j)_j,\\
V_\mu&\in\operatorname{Hom}_C(\mathcal I,\omega_C(1-l)),
&&\delta_{l-1}^\vee(V_\mu)=(w_jv_{j\mu})_j .
\end{aligned}
$$

**每个分量上 $U$ 在泛点非零。** 否则选这个分量的一个私有点 $[y_j]$。在不遇其他分量的邻域中，因目标无挠，$U$ 为零。于是 $U$ 延拓为 $\mathcal I_{(Q\setminus\{[y_j]\})/C}\to\omega_C(-l)$，在该邻域取零即可。忘掉该点的正合列映射说明原评价关系的第 $j$ 个权重必为零，与 $w_j\ne0$ 矛盾。此处也允许私有点为奇点。

记 $Y_0,Y_1,Y_2$ 为平面齐次坐标。先用一次乘法的函子性得到

$$
\sum_{\mu=0}^N t_{i\mu}V_\mu=Y_iU,\qquad 0\le i\le2, \tag{P7}
$$

因为两边在 (P6) 中的权重都是 $(w_j (T v_j)_i)_j$。对 $t_{i\mu}$ 的偏导记为 $\partial_{i\mu}$，只对 $g$ 的系数求导时将 $Y$ 固定，另记 $g_i=\partial g/\partial Y_i$。在 $g(T,Tv_j)=0$ 中对 $t_{i\mu}$ 求导，得

$$
(\partial_{i\mu}g)(y_j)+v_{j\mu}g_i(y_j)=0.
$$

第一项的多项式次数为 $c$，第二项中的 $g_i$ 次数为 $c-1$。乘权重 $w_j$，用 (P6) 在同一次数 $l-c$ 的单射性，得到

$$
(\partial_{i\mu}g)U+g_i V_\mu=0
\quad\text{于 }\operatorname{Hom}_C(\mathcal I,\omega_C(c-l)). \tag{P8}
$$

这是从有限点上的导数关系推广到整条曲线的关键。只用多项式交点个数来做这一步，会多要求一个关于 $l$ 的下界。

在每个分量的泛点，$\mathcal I$ 与 $\omega_C$ 都是一维，所以可取比值 $h_\mu=V_\mu/U$。它是 $\mathcal O_C(1)$ 的有理截面。(P7)、(P8) 化为

$$
T h=Y,\qquad \partial_{i\mu}g+g_i h_\mu=0. \tag{P9}
$$

这些等式首先只在各分量的函数域中成立。不能直接在投影曲线的奇点处把 (P8) 除以一个偏导数。

## 4　正规化上的正则性与奇点分支上的取值

令 $\nu:\widehat C\to C$ 是正规化，即各整分量的正规化的不交并。以下证明每个 $h_\mu$ 都是 $\nu^*\mathcal O_C(1)$ 的正则截面，并且能在 $Q$ 的每一个原像处读出原坐标。这里不预设这些点在 $C$ 的光滑处，也不预设它们只有一个分支。

任取 $\widehat C$ 上的闭点 $b$，选 $a\in\{0,1,2\}$ 使 $Y_a(\nu b)\ne0$。令

$$
u_j=\nu^*(Y_j/Y_a)\quad(0\le j\le2),\qquad
H_\mu=h_\mu/Y_a .
$$

取局部参数 $z$。在完备局部环 $\Omega[[z]]$ 中写出 $u_j$，在 $\Omega((z))$ 中写出 $H_\mu$。因特征为零，$k(T)$ 上的导子 $\partial_{i\mu}$ 唯一延伸到 $\Omega$。令 $\Delta_{i\mu}$ 在 $\Omega((z))$ 中逐项作用于系数并固定 $z$。这个导子保持 $\Omega[[z]]$ 和其极大理想，取常数项后就是 $\partial_{i\mu}$。不要求它保持相应分量的函数域。

至少有一个 $g_i(T,u)$ 不是零级数。事实上 $g$ 约化，故每个分量的一般点光滑。取 $i$ 使 $g_i(T,u)$ 的 $z$ 阶最小，零级数的阶视为无穷大。这时 $g_j(T,u)/g_i(T,u)$ 全都在 $\Omega[[z]]$ 中。把 (P9) 除以相应的 $Y_a$ 次幂，再对恒等式 $g(T,u)=0$ 作 $\Delta_{i\mu}$ 微分，有

$$
H_\mu=-\frac{(\partial_{i\mu}g)(T,u)}{g_i(T,u)}
      =\sum_{j=0}^2\frac{g_j(T,u)}{g_i(T,u)}\Delta_{i\mu}u_j
      \ \in\ \Omega[[z]] . \tag{P10}
$$

所以有理截面在每个分支上都没有极点。尤其在奇点处，允许三个偏导数同时在闭点消失。

现在设 $\nu b=[T v_r]$，记 $\rho=(T v_r)_a\ne0$。由 $u_j(0)=(T v_r)_j/\rho$，

$$
(\Delta_{i\mu}u_j)(0)=\frac{v_{r\mu}}{\rho}
\big(\delta_{ij}-\delta_{ia}u_j(0)\big).
$$

Euler 齐次恒等式给出 $\sum_j u_j g_j(T,u)=c\,g(T,u)=0$。先除以 $g_i(T,u)$ 再取常数项，所有比值都已证明正则。因此 (P10) 给出

$$
H_\mu(0)=\frac{v_{r\mu}}{\rho}
\left(1-\delta_{ia}\sum_{j=0}^2
 u_j(0)\left(\frac{g_j(T,u)}{g_i(T,u)}\right)(0)\right)
=\frac{v_{r\mu}}{\rho}. \tag{P11}
$$

这里 $i=a$ 的情形也成立，正是使用三行齐次投影矩阵的理由。计算适用于 $[Tv_r]$ 上方的每个分支，故不需要事后剔除奇点处的点。

## 5　提升、唯一性和下降

由 (P9)，$T h=Y$ 在正规化上处处成立。因此 $h_0,\ldots,h_N$ 无公共零点，定义态射

$$
\psi:\widehat C\longrightarrow\mathbb P^N_\Omega,\qquad
\psi^*\mathcal O(1)=\nu^*\mathcal O_C(1).
$$

其像避开投影中心，且投影与 $\psi$ 的复合就是 $\nu$。故每个不可约分量都双有理到自己的像，不同分量的像也不同。对应于 $B\subset C$ 的像分量 $\widetilde B$ 的次数正好是 $\deg B$。令 $D$ 为这些像的约化并，得 $\deg D=c$。由 (P11)，$D$ 包含 $P$。在 $B$ 上的每个私有点对应 $\widetilde B$ 上的一个私有点，否则投影后它会落在其他分量上。由 (P5)，$\widetilde B$ 至少有 $s(l-c+3)>sE$ 个这样的点，其中 $s=\deg\widetilde B$。

设 $D'$ 是任意次数至多 $E$ 且经过 $P$ 的约化纯曲线。若 $\widetilde B\not\subset D'$，取 $x\in\widetilde B\setminus D'$。再作一次一般平面投影，中心可避开两条曲线、上述有限个点两两之间的连线，以及 $x$ 与 $D'$ 的连接锥，后者维数至多二。于是在平面上，$\widetilde B$ 的像不包含在 $D'$ 的像中，因为 $x$ 的像不在后者上。两者无共同分量，次数各至多 $s,E$，却有多于 $sE$ 个互异交点，违反 Bézout 定理。当 $N=2$ 时直接用平面 Bézout 即可。故 $D\subset D'$。

特别地，$D$ 是唯一的最小次数曲线。对每个 $\sigma\in\operatorname{Aut}(\Omega/k)$ 都有 $\sigma D=D$，所以 $D$ 可下降到 $k$。具体地，其齐次理想各次部分的行最简形受所有 $\sigma$ 固定，系数属于 $k$。这里固定域是 $k$，因为任一超越元可扩张为超越基，再作平移并延伸到代数闭包。若原点集只在特征零域 $k_0$ 的代数闭包 $k$ 上逐点定义，但作为集合在 $k_0$ 上定义，同样由唯一性作 Galois 下降到 $k_0$。最后，固定次数时的投影评价矩阵的秩在一般矩阵上达到最大值。对次数 $0,\ldots,c$ 同时使用这个事实，知 $c$ 是一般平面投影的最小次数。定理 P 得证。$\square$

### 5.1　严格不等号何时必要

设 $a=E+1$、$b=l-E+2$，于是 $a+b=l+3$。当 $a\le b$ 即 $l\ge2E-1$ 时，取仿射平面中一个 $a\times b$ 的网格。具体地，令 $f,g$ 是次数分别为 $a,b$ 的首一可分一元多项式，取全部 $(x,y)$ 使 $f(x)=g(y)=0$。权重

$$
w_{xy}=\frac{1}{f'(x)g'(y)}
$$

给出次数 $l=a+b-3$ 的全非零评价关系。由 Lagrange 插值，$\sum_{f(x)=0}x^j/f'(x)=0$ 对 $0\le j\le a-2$ 成立，$g$ 同理。总次不超过 $l$ 的每个单项式总有一个指数在相应的范围内。可是次数至多 $E=a-1$ 的曲线若过全部点，就必须含全部 $a$ 条竖直线，矛盾。

### 5.2　临界点数 $d=ab$ 的分类

若 $d=ab>0$、$P$ 满足 $\mathrm{CB}(l)$，则有以下两种可能。

- $P$ 落在次数严格小于 $\min(a,b)$ 的曲线上，仍具有第 5 节证明的最小性及私有点界。
- $P$ 在一个平面中是次数 $a,b$ 的两条曲线的横截完全交。

为证此事，仍取一般投影，记 $c$ 为经过 $Q$ 的平面曲线的最小次数。先证 $c\le c_0=\lfloor(l+3)/2\rfloor$。若 $c>\lceil l/2\rceil$，第 2 节的配对估计已迫使 $d=\lfloor(l+3)^2/4\rfloor$。写 $M(n)=\binom{n+2}{2}$ 对 $n\ge0$，$M(n)=0$ 对 $n<0$，负次的评价秩也取零。直接计算

$$
M(c_0)+M(l-c_0)-\left\lfloor\frac{(l+3)^2}{4}\right\rfloor
=
\begin{cases}
1& l\text{ 偶},\\
2& l\text{ 奇}.
\end{cases}
$$

若 $c>c_0$，则左端前两项就是两次评价秩，与配对界矛盾。$l=1$ 时只需使用单个评价秩不超过点数。故 $c\le c_0$。此时 (P5) 仍适用，因为 $l-c+s\ge0$。由 $c(l+3-c)\le ab$ 在半区间中的单调性，得 $c\le\min(a,b)$。若严格小于，则 $c\le\lceil l/2\rceil$ 且 $l-c+3>E$，第 3–5 节照用。

设 $c=\min(a,b)$。此处不依赖 (P8)，因为次数 $l-c$ 的消没在临界处可能失效。对 $n=l,l-1$ 仍有 $n>c-3$，故 (P6) 仍能定义 $U,V_\mu$。$U$ 在每个分量的泛点非零，而 $\mathcal I$ 是约化纯曲线上的无挠层，故

$$
U:\mathcal I\hookrightarrow
\mathcal O_C(c-3-l)
$$

单射。余核为有限长度层，两边 Euler 示性数之差为 $d-c(l+3-c)=0$，故 $U$ 是同构。于是 $\mathcal I\subset\mathcal O_C$ 由一个 $\mathcal O_C(l+3-c)$ 截面给出。将这个截面提升至平面即可看出 $Q$ 是次数 $c,l+3-c$ 的完全交，因 $Q$ 约化，交点都是横截的。

现在 $V_\mu U^{-1}$ 是 $C$ 本身上的正则一次截面，可提升为平面上的线性式 $B_\mu$。由 (P6) 的函子性和 $w_j\ne0$ 有 $B_\mu(y_j)=v_{j\mu}$。当 $c\ge2$ 时，$Q$ 张成平面，故由这些线性式组成的矩阵 $B$ 满足 $TB=1$，给出恢复 $P$ 的线性嵌入。当 $c=1$ 时，原点集也共线，因为一般三行矩阵保持任何三个线性独立的向量线性独立。此时在任一包含该直线的平面中都可作所需的完全交表示。

上述完全交表示也可取在原底域 $k$ 上。$c\ge2$ 时，点集的张成平面由一次评价矩阵的核确定。平面内两式的完全交理想是饱和的，因为其齐次坐标环为一维 Cohen–Macaulay 环。各次消失理想均由评价矩阵的核给出，故与扩域可交换。若 $c<l+3-c$，在次数 $c$ 取一个非零元，再在次数 $l+3-c$ 取一个不为前者倍数的元。若两次数相等，取该次的一个基。扩域后它们仍生成同一完全交理想，故在原域上已给出所需表示。

若 $a\le b$，平面完全交的理想中没有次数至多 $E=a-1$ 的非零元。即使在更高维，若有这样的曲线，取中心避开曲线与原平面的一般投影，在原平面上用逆线性同构校正，便得到同一矛盾。若 $a>b$，则 $c=b\le E$，每个分量仍有至少 $sa>sE$ 个私有点，故第 5 节的包含性仍成立。

## 6　四次 K3 例子中的应用

本节独立于 [Hilbert 函数的方法](q14.md)。它说明如何直接从定理 P 得到四次 K3 例子的一个有效界。

**推论。** 取 [几何实例](geometry.md) 中 $N=2$ 的情形。对每个 $m\ge68$ 和每个光滑 $S_m\in |mH|$，有 $\gamma_m=14m$。

具体地，取 $\operatorname{Pic}(T)=\mathbb Zh$ 的光滑四次曲面 $T\subset\mathbb P^3$，$M=T^{[2]}$，一般非退化交替形式给出三维簇 $X\subset M$。以 $A$ 记 Hilbert–Chow 类，$2\epsilon$ 记例外除子，$L=A-\epsilon=K_X$ 在 $X$ 上充足，$H=2A-\epsilon=A+L$ 很充足。写 $i:S_m\hookrightarrow X$，$0\ne\omega\in H^{2,0}(X)$。$\gamma_m$ 是双支配整三维子簇 $\Gamma\subset X\times S_m$ 中使 $\Gamma^*i^*\omega\ne0$ 的最小第一投影次数。几何实例 (G1) 给出次数 $14m$、迹为 $6m\omega$ 的显式对应。

### 6.1　先找次数至多十七的曲线

取极小对应 $\Gamma$，写 $d=\gamma_m\le14m$，$K=\mathbb C(X)$。由几何实例 (G10)，$\Gamma$ 在第一因子几何泛点上的纤维 $P$ 是 $d$ 个互异点，满足 $\mathrm{CB}(m)$，且在 $K$ 上的 Galois 作用传递。

若在 (P1) 中取 $E=14$，则 $14m<15(m-12)$ 只在 $m\ge181$ 时成立。但几何实例能排除稍高次数的曲线。取 $E=17$，只需

$$
14m<18(m-15),
$$

即 $m\ge68$。由定理 P 和下降，得到包含 $P$ 的曲线 $D$，其 $H$ 次数 $c\le17$。每个次数为 $s$ 的几何分量至少有 $s(m-c+3)>3s$ 个私有点。由于 $X$ 在 $H$ 嵌入中按集合由次数至多三的方程切出，见几何实例第 6.1 节，Bézout 迫使 $D\subset X_{\overline K}$。

每个分量有私有点，故由点集的传递性，分量也受传递置换。下降再取闭包得整四维子簇 $Z\subset X\times X$，包含 $\Gamma$。若第二投影像只是 $S_m$，则一个几何分量展开后给出扫过 $S_m$ 的整曲线族。记其一般成员为 $C$，$s=H\cdot C$，在光滑曲面上 $C^2\ge0$。一般平面投影双有理且保次数，故 $p_a(C)\le (s-1)(s-2)/2$。由伴随公式，

$$
ms\le K_{S_m}\cdot C\le2p_a(C)-2\le s(s-3),
$$

与 $s\le17$ 矛盾。所以 $Z$ 双支配，分离几何分量后每个分量给出的族都扫过 $X$。

### 6.2　识别曲线族

在 $Z$ 上用第二因子的 $S_m$ 切出有效 Cartier 除子。几何泛纤维的交长为 $cm$。去掉一份 $\Gamma$ 后，剩余部分中第一投影占优的分量按重数计总次数为

$$
0\le cm-d\le c(c-3)<c(m-c+3)\le d .
\tag{P12}
$$

这里首尾的点数界都来自 (P2)。因此剩余部分不含另一份 $\Gamma$。因 $d$ 极小，其他双支配分量均消去 $i^*\omega$。第一投影不占优的分量在一般点上无贡献，第二投影不占优的分量拉回二形式为零，投影公式给出

$$
0\ne\Gamma^*i^*\omega=mZ^*(H\cup\omega).
\tag{P13}
$$

回顾几何实例第 4、7 节。对扫过 $X$ 的整曲线族的一般成员 $C$，记 $k=A\cdot C/4$、$k'=A\cdot\iota(C)/4$。此处 $\iota$ 为 Beauville 剩余对合。两者都是正整数。由 [$\iota^*A=4L-A$，Boissière–Cattaneo–Nieper-Wißkirchen–Sarti，§6.1](https://sarti.pages.math.cnrs.fr/home/BCNS_Hilb2K3_22janv2015.pdf#page=11) 得

$$
H\cdot C=5k+k'.
$$

若 $k\le2$ 或 $k'\le2$，则族在 Hilbert 概形中的参数像维数至多二。若 $k=1$，则 $C=C_u$ 是含固定点 $u\in T$ 的标点曲线，次数为七。

若 $D$ 几何整，(P13) 迫使参数像至少三维。否则由几何实例第 4.3 节，该算子通过参数像光滑射影模型上的二形式，给出 $X$ 到正几何亏格曲面的占优有理映射，违反几何实例第 2 节。于是 $k,k'\ge3$，与 $c\le17$ 矛盾。故 $D$ 可约。每个分量次数至少七且分量共轭，故恰有两个分量且各自次数至多八。这迫使两者的 $k$ 都等于一，所以 $D=C_{u_1}\cup C_{u_2}$ 且 $c=14$。

### 6.3　去掉所有余项

若还有分量 $\Gamma'$ 支配第一因子，它也必支配 $S_m$。在其几何泛点上，第二坐标 $z$ 位于某个 $C_{u_j}\cap S_m$，故 $(u_j,z)$ 是几何实例第 2 节的标点双覆盖 $D_m$ 上的点。由于这支曲线族扫过 $X$，而标点族向 $T$ 的纤维恒为一维，$u_j$ 为 $T$ 的泛点。因此 $(u_j,z)$ 的闭包维数至少为二，再由 $D_m\to S_m$ 有限即得所述占优性。

令 $P'$ 为 $\Gamma'$ 的几何泛纤维，$d'=|P'|$。由 (G10)，$P'$ 满足 $\mathrm{CB}(m)$，特别是 $d'\ge m+2$。两条标点曲线至多交于 $\{u_1,u_2\}$ 一点，故按传递性 $P'$ 不含公共点。两支共轭，因此每条都有私有点。一般平面投影将两条曲线投为不同的七次整曲线，仍保留 $P'$ 的互异性及私有性。确实，除避开割线族的一般成员以使投影双有理外，只需避开每个指定私有点与另一分量的连接锥，以及有限条指定点间的连线。现在对这两条平面曲线的并应用 (P5) 的证明。该估计本身只需要各分量确有私有点和 $m-14+7\ge0$，不需要证明投影后的曲线次数最低。于是

$$
d'\ge14(m-11),\qquad
d'\le14m-d\le14(14-3)=154,
$$

在 $m\ge68$ 时矛盾。因此没有余项支配第一因子，$d=14m$。交长等于互异点个数，故极小对应的几何泛纤维就是两条标点曲线与 $S_m$ 的约化概形交。$\square$

本节的门槛来自定理 P 中取 $E=17$。它依赖几何实例关于低次整曲线族和特征叶丛的论证。定理 P 及其临界点数分类均不使用这些几何输入。
