# 五个方向分别满足五次幂为零时的收缩估计

采用 [五次式手稿](ISOTROPIC.md) 的十维有理对偶、$H^1(B;\mathbb Q)=0$ 及复系数记号。另假设陈类映射 $c:W\to H^2(B;\mathbb C)$ 的秩至少为 6。令 $b_X=\dim H^*(X;\mathbb C)$，$I_\xi$ 为 $\xi\in W^*$ 对应的收缩。

**定理（工作稿）。** 任取六个线性无关的 $\xi_i\in W^*$，记 $J:H^*(X;\mathbb C)\to H^*(X;\mathbb C)^6$ 为它们的联合映射。则
$$
 \boxed{\displaystyle b_X\le314\operatorname{rank}J .} \tag{1}
$$
特别地，给定任意系数矩阵族 $\mu$，用 $L$ 表示余维不超过 5 的复子空间上的归一化外代数秩下界，$R=\operatorname{rank}\mathcal M/b_X$，则
$$
 \boxed{\displaystyle L\le17+\frac{1602932}{17}\,R\le17+94291\,R.} \tag{2}
$$

主要变化是把底空间的单位和顶次单独处理。为了得到标量收缩估计，五个陈类只需**各自**五次幂为零。混合的五重乘积可以非零。它们在链方程中引入一个误差，经过提升后，该误差最低次项总要从单位出发、外乘五次、再进入顶次。至少六个独立的陈类确保这条路线在上同调上为零。

## 1　两个只涉及底空间端点的映射

取 [ISOTROPIC 第 1.2 节](ISOTROPIC.md) 的交换微分分次代数模型 $\mathcal A$。它满足 $\mathcal A^0=\mathbb C$，$\mathcal A^1=0$，$\mathcal A^{10}=\mathbb C\omega$，$\mathcal A^{>10}=0$。令 $S=\mathbb C[t_1,\dots,t_r]$，每个变量的上同调次数为 2，多项式次数为 1。按所选 $W$ 的基，以闭的陈类代表定义 $S$ 在 $\mathcal A$ 上的作用。$w\in W$ 对应的线性形式写为 $w(t)$。

设
$$
 G=(S\otimes\Lambda W,d_G),\qquad d_G w=w(t),\qquad
 \varepsilon:G\longrightarrow\mathbb C
$$
为原点的 Koszul 分解及其增广。另有 $u:\mathcal A\to\mathbb C$ 为投到单位，$v:\mathbb C\to\mathcal A$ 为 $1\mapsto\omega$。它们是次数 0、10 的 $S$ 线性映射，目标或源中的 $\mathbb C$ 均取原点模。

由 [SIX 第 1、3 节](SIX.md)，存在极小自由模型
$$
 f:\mathcal F=(S\otimes H,D)\longrightarrow\mathcal A,\qquad
 H=H^*(X;\mathbb C),\qquad D(0)=0 .
$$
把 $u f$ 沿 $\varepsilon$ 提升为链映射 $U:\mathcal F\to G$，把 $v\varepsilon$ 沿 $f$ 提升为次数 10 的链映射 $V:G\to\mathcal F$。两次提升都使用该文第 3 节的有限自由生成元过滤。于是 $f V$ 与 $v\varepsilon$ 同伦。$\varepsilon U$ 与 $u f$ 甚至相等，因为 $\operatorname{Hom}_S(\mathcal F,\mathbb C)$ 的微分为零。

写 $K=\ker c$。需要以下两个性质，
$$
 \operatorname{im}U(0)\subset\Lambda K,\qquad
 V(0)\big((\Lambda^{\le5}W)\wedge\Lambda K\big)=0. \tag{3}
$$

**验证。** 对所有映射在 $S$ 上张量另一个 $G$ 并取上同调。$\mathcal F\otimes_S G$ 可通过 $1\otimes\varepsilon$ 映到 $H$，也可通过 $f\otimes1$ 映到 $\mathcal A\otimes_S G$，两者均为拟同构。理由分别是 $\mathcal F,G$ 具有上述有限自由过滤，故与它们张量保持拟同构。$G\otimes_S G$ 同样可把任一个因子增广，得到 $\Lambda W$。两种识别只差外次数符号，因为两份对应外生成元的差是闭的，分别映到 $w$ 和 $-w$。

因此 $U(0)$ 的像可以通过 $u\otimes1$ 计算，$V(0)$ 的核通过 $v\otimes1$ 计算，外次数符号不影响 (3)。具体地，取 $W$ 的一组基，其前 $a=\operatorname{rank}c$ 个元素的陈类独立，其余为 $K$ 的基，后者的代表取零。在 $\mathcal A\otimes_S G$ 中，一个循环的单位分量上的外积必须被前 $a$ 个收缩消去。比较微分的底次数 2 即知这一点，因为一次系数空间为零且陈类独立。所以单位分量在 $\Lambda K$ 中。

另一方面，若外单项式 $\gamma$ 缺少前 $a$ 个方向中的一个 $w_i$，则由底空间对偶性，存在八次闭代表 $\eta_i$ 使 $\eta_i c(w_j)=\delta_{ij}\omega$。这里是链级等式，因为第十次已等于上同调。于是
$$
 \omega\otimes\gamma=d(\eta_i\otimes w_i\wedge\gamma).
$$
由于 $a\ge6$，至多使用五个前列方向的外单项式一定缺一个。这给出 (3)。

## 2　五次幂分解上的误差只通过两个端点

现取五个独立的 $\lambda_i\in W$，假设 $c(\lambda_i)^5=0$ 对每个 $i$ 成立。在五变量环上取模掉极大理想五次幂的极小自由分解，再按 $x_i\mapsto\lambda_i(t)$ 扩标量到 $S$，记为 $\mathcal P$，微分矩阵为 $d_j$。$P_0$ 的生成元在零次，$P_j$ 的生成元在上同调次数 $8+j$，$1\le j\le5$。$d_1$ 是五次单项式行，$d_j$ 在 $j\ge2$ 时都是线性的。

构造次数 $-9$ 的链映射 $C:\mathcal P\to G$。置 $C_0=0$，以 $C_1$ 记录 $d_1$ 的各个五次单项式作用在 $\mathcal A$ 的单位上所得的 $\omega$ 系数。每个 $C_1$ 的分量都是标量。对 $j\ge2$ 逐列解
$$
 d_G C_j=-C_{j-1}d_j.
$$
右侧是闭的，因 $d_{j-1}d_j=0$ 以及上一步的方程。它的多项式次数为 1，故由 Koszul 正合性可取多项式次数 0 的原像。这样 $C_j$ 的各个分量都在 $\Lambda^{j-1}W$ 中。第一项中对应纯五次幂的分量为零，但允许其余分量非零。

在 $\mathcal P\otimes_S\mathcal F$ 上令 $\widehat C(z\otimes y)=C(z)U(y)$，这是到 $G$ 的次数 $-9$ 链映射。这里用的是 $G$ 的乘法。记
$$
 \partial a=d_{\rm target}a-(-1)^{|a|}a d_{\rm source}.
$$
令 $g:\mathcal P\otimes_S\mathcal F\to\mathcal A$ 在第零项为 $f$，其余为零。只有 $d_1$ 会使它不与微分交换。任何五重陈类乘积作用在 $\mathcal A$ 上都只将单位送到顶次，故
$$
 \partial g=-v\varepsilon\widehat C.
$$

存在次数零的 $S$ 线性映射 $p:\mathcal P\otimes_S\mathcal F\to\mathcal F$，满足
$$
 \partial p=-V\widehat C,\qquad p_0(0)=1_H. \tag{4}
$$
事实上，取同伦 $T$ 使 $\partial T=f V-v\varepsilon$，则 $\partial(g-T\widehat C)=-fV\widehat C$。由 $f$ 在这个源上的 Hom 拟同构，闭映射 $-V\widehat C$ 也是边界。先取一原像 $p$，再用同一拟同构提升闭映射 $g-T\widehat C-fp$ 的类，向 $p$ 加上这个闭提升。此时 $fp$ 与 $g-T\widehat C$ 的差为边界。限制到 $P_0$，由 $C_0=0$ 及 Hom 拟同构的单射性，$p_0$ 与恒等同伦。由 $D(0)=0$ 即得 (4)。

## 3　改为五个纯幂之后，只在最后一项检查阶数

设 $\mathcal Q$ 是 $\lambda_i(t)^5$ 的 Koszul 复形，每个外生成元的上同调次数为 9。取 [RESIDUE 第 1 节](RESIDUE.md)的齐次比较映射 $a:\mathcal Q\to\mathcal P$，在第零项为恒等，第一项取对应纯五次幂的基向量，第 $j\ge1$ 项的系数次数为 $4(j-1)$。则 $C a$ 的第零、第一项均为零。

构造次数 $-10$ 的同伦 $h:\mathcal Q\to G$ 使 $\partial h=C a$。令 $h_0=h_1=0$。若 $d_j^{\mathcal Q}$ 表示纯幂 Koszul 微分，逐列解
$$
 d_G h_j=C_j a_j+h_{j-1}d_j^{\mathcal Q}\quad(2\le j\le5).
$$
右侧闭，因为 $\partial(Ca)=0$ 且前一步成立。它的多项式次数为 $4(j-1)>0$，因此可在 $G$ 中取原像 $h_j$，每一项都是多项式次数 $4(j-1)-1$、外次数 $j$。置 $\widehat h(z\otimes y)=h(z)U(y)$。由 (4) 可知
$$
 p'=p(a\otimes1)+V\widehat h:\mathcal Q\otimes_S\mathcal F\to\mathcal F
$$
已是链映射，且 $p'_0(0)=1_H$。

注意 $p'_5$ 的多项式最低次数仍至少为 16。第一项的下界由比较映射给出，第二项可能出现的第 15 次系数都形如
$$
 V(0)\,(\gamma\wedge-)\,U(0),\qquad \gamma\in\Lambda^5 W .
$$
它们由 (3) 全部为零。对 $2\le j<5$，这里**没有**要求 $p'_j$ 的最低次数仍为 $4(j-1)$。

## 4　五个位置的常数项

取原变量的任一线性代入 $t_i=\sum_{b=1}^5 \zeta_b(u_i)x_b$，其中 $\zeta_b(\lambda_j)=\delta_{bj}$。于是 $\lambda_j(t)=x_j$，$D$ 的一次系数为 $-I_{\zeta_b}$。对 $\mathcal Q$ 中标号为 $I$ 的列置
$$
 q_I=p'_I\Big/\prod_{i\in I}x_i^5 .
$$
由 $p'$ 是链映射，完全满足 [RESIDUE 式 (3)](RESIDUE.md) 的递推。$q_I$ 只在 $I$ 内允许负幂，这已足够逐步提取常数项。只在最后需要总次下界，而
$$
 \operatorname{ord}(x_1\cdots x_5 q_{[5]})\ \ge\ 5+16-25=-4 .
$$
故五个差分因子中至少一个取其线性系数。按 [ISOTROPIC 第 1.2 节](ISOTROPIC.md) 五个位置的表，左侧计 177 项，右侧合并后计 137 项。于是
$$
 b_X\le314\operatorname{rank}\big(H\longrightarrow H^5,\ y\longmapsto (I_{\zeta_b}y)_{b=1}^5\big). \tag{5}
$$
这里代入的是标量线性形式。带矩阵代入的常数 $244024/17$ 仍只对五维子空间上**全部**五重乘积为零的情形使用。第 3 节的纯幂同伦不能直接套用那个代入的次数修正。

给定 (1) 的六个方向，取 $W$ 中使它们的限制构成对偶基的六维子空间 $W_1$。在 $W_1$ 上，五次式 $c(w)^5$ 的零点至少张成五维。否则取与零点张成空间相交为零的二维子空间，非零次数的二元齐次式在复数域上总有非平凡零点，矛盾。故可在 $W_1$ 中取五个独立的零点作为 $\lambda_i$，再以原六个收缩方向的线性组合为 $\zeta_b$ 给出上述代入。五个收缩的联合秩不超过 $J$ 的秩，于是 (1) 成立。

## 5　带系数的推论

在 [ISOTROPIC 第 4 节](ISOTROPIC.md) 的证明中，只有三角分块后的每个对角块使用六方向联合秩。那里可以把 1469 换成 314。寻找五维线性零空间和带系数的链方程估计仍用原证明。故 $\dim W\ge31$ 时，对某个 $1\le t\le5$ 有
$$
 L\le\big((t+1)\cdot244024/17+(31-t)\cdot314\big)R+(t+1)(6-t)+5.
$$
这里线性系数在 $t=5$ 最大，等于 $1602932/17$，常数项至多为 17。若 $\dim W<31$ 则三角分块直接给出 $L\le5+30\cdot314R$。这证明了 (2)。

[有限复核](individual_check.py)检查五个位置的计数、比较映射的次数和符号、投到顶次的外幂范围及有理数运算。一般的端点分解和链同伦提升由正文给出。
