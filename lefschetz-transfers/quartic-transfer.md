# 把四次 K3 的行列式送到截面上

*研究手稿。沿用 [参数证书](quartic-certificate.md) 与 [几何篇](geometry.md)。前四节与第 5 节的非平方情形只用经典结果及参数证书。第 6 节明确另加一个来自近期预印本的循环存在性假设。所有代数性陈述使用有理系数，在上同调中理解。*

## 1　两种参数，两种问题

取证书 (C1) 中的 $t$。令 $T=T_t$，$M=T^{[2]}$，$A=h^{[2]}$ 表示从对称平方拉回的类，$2\epsilon$ 为 Hilbert–Chow 例外除子。取
$$
L=A-\epsilon,\qquad X\in|L|,\qquad H=NA-\epsilon,\quad N\ge2,\qquad S\in|\mathcal O_X(mH)|,\quad m\ge1.
$$
$X$ 为光滑 Plücker 截面，$S$ 为光滑曲面。嵌入记为 $j:X\hookrightarrow M$ 和 $i:S\hookrightarrow X$。算术部分要求 $X$ 在 $\mathbf Q$ 上定义，可在 Plücker 超平面参数空间的非空开集中取有理点。$H$ 很充足而 $L$ 充足，见 [几何篇 §2](geometry.md)。四次曲面不含直线，因为其 Picard 群由 $h$ 生成。

**结论概览。** 记 $V=\ker(i_*:H^2(S)\to H^4(X))$、$v=\dim V$。取 $N=2$，则
$$
v=252m^3+100m^2+216m-25.
$$

- 对每个 $m\ge1$，很一般的复 $S$ 满足 $S^r$ 的有理 Hodge 猜想，$1\le r\le20$。在第 21 幂上，恰剩 $T^{21}$ 的一条行列式线的代数性。
- 若 $1-t$ 为非平方数，例如 $t=2$，在完整线性系的函数域 $K=\mathbf Q(|\mathcal O_X(mH)|)$ 上，泛截面 $S_\eta$ 的**所有自乘幂**的 $G_K$ 固定类均由 $K$ 上循环给出，每个 $\ell$ 和每个余维都成立。此处只断言指定基域的固定类，扩域后的情形见第 5 节。
- 若接受下文假设 (Z)，第一条的 $20$ 可换成 $v-1$。例如 $N=2,m=1$ 时是 $542$。到第 $543$ 幂第一次需要单独处理消失部分的行列式。这里的次数是曲面的自乘因子数，与非零迹覆盖次数不同。

## 2　一个在所有光滑截面上成立的投影公式

记 $U=h^\perp\subset H^2(T)$。用 $T\times M$ 上万有长度二子概形的循环给出 $\mu:H^2(T)\to H^2(M)$。记 $B=i^* j^*\mu$，以图的复合定义为余维二对应 $T\to S$。这一定义无需标点双覆盖光滑。由 Hilbert 平方的上同调描述，
$$
H^2(M)=\mu H^2(T)\perp\mathbf Q\epsilon,\qquad
q(\epsilon)=-2,\qquad q(\mu x,\mu y)=\int_T xy.
$$
这里 $q$ 为 Beauville–Bogomolov 型，$\mu h=A$。参见 [Beauville，§6](https://math.univ-cotedazur.fr/u/beauvill/pubs/jdg.pdf#page=11)。置
$$
u=q(H)=4N^2-2,\qquad z=q(H,L)=4N-2,\qquad q(L)=2.
$$
由 Fujiki 等式的极化，对 $\alpha,\beta\in U$，
$$
\int_S B\alpha\, B\beta
=m\int_M\mu\alpha\,\mu\beta\,LH
=mz\int_T\alpha\beta. \tag{T1}
$$
$B(U)$ 同样与 $A|_S,\epsilon|_S$ 正交。故对曲面 $T$ 上的原始投影 $\pi_U$，有
$$
\pi_U{}^t B B\pi_U=mz\,\pi_U,\qquad
\pi_R=\frac{1}{mz}B\pi_U{}^t B,\qquad R=B(U). \tag{T2}
$$
这些等式指二次上同调，投影取纯二次 Künneth 分量。实际上 $\pi_U$ 就是对角减去由一个次数一零周（可取 $h^2/4$）构造的两端及 $h\times h/4$，故 $B\pi_U{}^t B$ 作用于别的次数为零。

弱 Lefschetz、硬 Lefschetz 和 (T1) 给出
$$
H^2(S)=D_S\perp R\perp V,\qquad
D_S=\langle A|_S,\epsilon|_S\rangle .
$$
$H^1(S)=H^3(S)=0$。$D_S$ 的投影由除子交矩阵的逆给出。用极化的平方归一化取次数一零周，减去两端、$D_S$ 和 $R$ 的投影得到 $\pi_V$。全部投影均在原定义域上代数。特别地，(T1) 中出现的 $mz$ 就是 $N=2$ 时的 $6m$。

**双向传递。** 对 $T^{21}$ 及 $S^{21}$ 上的两条线有
$$
\det U\ \xrightarrow{\ B^{\boxtimes21}\ }\ \det R,\qquad
\left((mz)^{-1}\pi_U{}^t B\right)^{\boxtimes21}
\quad\text{给出逆向映射}. \tag{T3}
$$
每条线用完全交错化嵌入张量幂。故任一条线代数等价于另一条代数。这一步对每个光滑截面都成立，不需要它很一般。

## 3　所有正整数 $m$ 的消失部分

用 [Beckmann–Song，四维情形的 Fujiki 常数表](https://www.math.uni-bonn.de/people/beckmann/Files/Second_Chern_class_HK.pdf) 中 $K3^{[2]}$ 的数值 $\int_M x^4=3q(x)^2$、$\int_M c_2(M)x^2=30q(x)$。极化给出
$$
\int_M LH^3=3uz,\quad\int_M L^2H^2=2u+2z^2,\quad
\int_M L^3H=6z,\quad\int_M c_2(M)LH=30z.
$$
$S$ 的法丛有两条线丛因子 $L,mH$，故 $K_S=(L+mH)|_S$ 且
$$
e(S)=\int_M mLH(c_2(M)+L^2+mLH+m^2H^2).
$$
由 $b_2(X)=23$ 和 Noether 公式得到
$$
\begin{aligned}
v&=e(S)-25=3uzm^3+(2u+2z^2)m^2+36zm-25,\\
p_g(S)&=\frac{uzm^3+(u+z^2)m^2+7zm}{2}-1,\\
\dim V^{2,0}&=p_g(S)-1,\qquad
\dim V^{1,1}=2uzm^3+(u+z^2)m^2+29zm-21 .
\end{aligned}
$$
在 $N=2,m=1$ 处依次得 $v=543$、$p_g=87$、两维数 $86,371$。因此全范围内 $v>21$，原始交型不定。

在完整线性系的光滑开集上，$V$ 的复拓扑单值群 Zariski 稠密于 $O(V)$。说明为何这里没有 $m\gg0$ 的限制。$H$ 很充足，一般 Lefschetz 铅笔的消失圈张成 $V$，在完整线性系的单值作用下共轭到符号。$V\ne0$ 也排除了对偶簇余维大于一、一般铅笔无消失圈的情形。反射公式与非退化性给出绝对不可约性。若单值有限，平均正定型将与不定交型成比例，矛盾。由 Deligne 的反射群引理，闭包即为全正交群，含行列式负一的局部反射。所据为 [Weil I，§5](https://doi.org/10.1007/BF02684373) 与 [Weil II，(4.4.2s)](https://doi.org/10.1007/BF02684780)，也见 [高次截面篇 F1](frontier.md)。这里使用的是整个光滑开集的单值，不要求一条特殊铅笔产生全群。

## 4　复数上的两条行列式线

在很一般的 $S$ 上，固定一个自乘次数，任何有理 Hodge 类在单值群下有有限轨道。这是 [Cattani–Deligne–Kaplan，Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009) 对权零扭转的应用，详见 [F3、F3a](frontier.md)。可同时对所有次数去除可数多个真闭集。因此在 $V$ 的张量幂中只需考虑 $SO(V)$ 不变量。其余因子属于常值部分。正交不变式定理给出的配对及交错体积张量自身都是有理 Hodge 张量（各自作相应扭转）。从中取一个有理基，逐系数比较，剩余部分必须为常值 Hodge 张量。由命题 C，对 $R$ 再使用 $SO(R)$ 的不变式定理。参见 [Lehrer–Zhang，Corollary 4.2](https://arxiv.org/pdf/1612.03998#page=7)。

除了点、单位、除子和第 2 节已构造的配对外，只有两类生成元
$$
\det R\subset H^{42}(S^{21}),\qquad
\det V\subset H^{2v}(S^v).
$$
每个张量槽来自一份 $H^2$，故在 $S^r$ 的余维 $a$ 中，任一项所能使用的这类槽数至多
$$
\min(a,2r-a).
$$
若此数小于 21，全部 Hodge 类都代数。若小于 $v$，只需解决 $\det U$。特别地，即使 $r$ 很大，这也控制靠近两端的余维。两个门槛处出现的行列式线确实独立于此前生成的子代数，可在相应正交群里取反射检验。并未由此推断它们不能由别的代数循环给出。

同理，若取有限张**独立很一般**的截面 $S_j$，每张重复 $r_j$ 次，则每一块有独立的 $SO(V_j)$ 条件。对固定 $T$ 的所有旧部分，交叉配对由 $B_j\pi_U{}^t B_k$ 给出，行列式也可逐因子用 (T3) 传递。因此假设 $\det U$ 代数时，只需每个 $r_j<v_j$ 即可保证所有余维的 Hodge 猜想，总因子数没有上界。重复同一张截面时必须合并计数。

## 5　算术泛截面上的全次数结论

**命题 T。** 对 (C1) 的 $t$，若 $1-t$ 非平方，则对每个 $m,N$ 及所有 $a,r,\ell$，映射
$$
\mathrm{CH}^a(S_\eta^r)\otimes\mathbf Q_\ell
\longrightarrow H^{2a}_{\mathrm{\acute et}}((S_\eta^r)_{\overline K},\mathbf Q_\ell(a))^{G_K}
$$
满射。亦可任意加入 $T$ 的自乘因子。对证书序列 O 的任意有限多项，可同时取各自的 $T$、独立泛截面及各自的任意次重复，基域取全部线性系参数空间乘积的有理函数域。

**证明。** 先取单个 $T$。由光滑适当基变换、复拓扑与 étale 比较以及正规基底上泛点到基本群的满射，第 3 节给出几何单值在 $V_\ell(1)$ 上的闭包为 $O(V_\ell(1))$。这里几何单值指在 $\overline{\mathbf Q}$ 上让截面参数变化，故固定旧部分。可先在 Betti 有理结构上取 Zariski 闭包，再扩张标量到 $\mathbf Q_\ell$，因为同一组有理矩阵的多项式关系按次数作线性代数即可比较。取完整几何单值的不变量时，只有配对，无需消失部分的行列式。配对由 $\pi_V$ 给出，已在 $K$ 上定义。取一组线性无关的配对张量为基，余下系数必须被常数域的整个 $G_{\mathbf Q}$ 固定，因 $K/\mathbf Q$ 纯超越。

由证书 §2、§3，旧部分归一化后算术闭包含 $SO_{21}$，行列式为非平凡二次特征，所以闭包为 $O_{21}$。不变张量仍只需配对。$U$ 与 $R$ 间的交叉配对由 $B\pi_U$ 给出。所有这些张量、除子、点类均有原域循环代表，取外积及置换即可。

多参数时，各个独立线性系给出各自的全正交几何单值。对互不相同的 $T_t$，先在 Betti 侧证明联合连通群为各 $SO_{21}$ 的直积。其李代数是满投各简单因子的子直和代数。若非全直积，则两个因子通过一个自同构对角相连。具体地，半单李代数的每个简单商恰来自一个简单直和项，若少于因子数，必有两个商来自同一项。$B_{10}$ 没有非平凡图自同构，故两个标准表示在代数闭包上等价。非零不变 Hom 由线性方程下降到有理数，得到非零 Hodge 态射，违反证书 §6。这里连通群约化且中心的李代数在各因子中心均为零，所以李代数确为半单。再由 [Commelin，Theorem 9.3](https://arxiv.org/pdf/1804.06840#page=32) 得到联合 $\ell$ 进单位分支。序列 O 的行列式平方类独立，所有符号组合都出现，故全算术闭包是各 $O_{21}$ 的直积。余下同上。$\square$

**为什么要指定基域。** 即使只加上 $\sqrt{1-t}$，旧行列式就成为固定类。截面参数的几何单值也有一个定向双覆盖，在该覆盖上 $\det V$ 被固定。命题 T 没有处理所有有限扩域上才固定的类，也不自动推出很一般复截面全部自乘幂的 Hodge 猜想。对单个 $T$，在原基域的第 21 次自乘中，若 $1-t$ 为平方，旧行列式的代数性已是必要条件，此时没有符号可以消去它。

## 6　准确标出 Zheng 输入的位置

**假设 (Z)。** $T_t^{21}$ 上有一个代数循环，其类生成 $\det U$。算术使用时另要求在 $\mathbf Q(\sqrt{1-t})$ 上有代表。

[Dongzhe Zheng，Theorem B](https://hexagonmath.org/pdf/2612.07734v1#page=3) 主张更强的相对 Chow 动机同构，适用于所有光滑参数。这里仅取它蕴含的 (Z)，无需把 (C1) 的任何具体参数放入 Theorem A 的非有效例外集之外。[作者说明](https://hexagonmath.org/2612.07734v1) 标明大量使用 AI。其几何论证依赖 [Dwork 稿，Proposition 10.1 和 Theorem 16.1](https://hexagonmath.org/pdf/2612.04681v1#page=35)。本稿没有独立验证那里的循环、交数检验和动机提升。

接受 (Z) 后，(T3) 立即给出旧行列式循环，第 4 节得到 $r<v$ 的全部 Hodge 猜想，全部自乘幂的 Hodge 猜想等价于 $\det V$ 的代数性。对证书序列 S，(Z) 的循环在 $\mathbf Q$ 上，故第 5 节的旧部分改用特殊正交不变式即可。由同一联合群论证，序列 S 内的混合积也适用。对这些截面目前没有给出 $\det V$ 的代数循环。

最后，$B(X)$ 在此模型中早可由 [Charles–Markman](https://www.math.ens.psl.eu/~charles/Lef_Markman.pdf#page=2) 和弱 Lefschetz 得到。(T1)–(T3) 计算了实现旧部分及其行列式的显式对应，命题 T 则依靠基域的两个独立单值计算。二者都不要求一般三维簇的标准猜想。
