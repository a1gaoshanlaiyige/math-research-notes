# 从互补商丛的边缘同态恢复奇次列

设 $T^r\to X\xrightarrow{\pi}B$ 是主丛，$B$ 为连通有限 CW 复形，满足 $d$ 维有理 Poincaré 对偶。系数取有理数，记 $R=H^*(B)$，$b(X)=\dim H^*(X)$。本页以十维的两种小奇次情形为目标，先给出适用任意 $d,r$ 的判据。

**十维推论。** 假设 $d=10,\ H^1(B)=0$，陈类独立。对陈类空间 $W$ 的每个有理子空间 $U$，只保留 $U$ 对应的圆，得到商丛 $\pi_U:X_U\to B$。设 $W$ 上有一个秩为 6 的交替型 $\omega$。以下任一条件都推出

$$
\boxed{b(X)\ge \frac{35}{32}\,2^r.}
$$

- 有非零的 $z\in H^7(B)$，在每个 $\omega$ 各向同性的 $U$ 上均满足 $\pi_U^*z\ne0$。
- 有非零的 $z\in H^5(B)$，与 $\ker(\pi^*|H^5(B))$ 正交，且在上述每个 $U$ 上均满足 $\pi_U^*z\ne0$。

只检查极大各向同性子空间也够。若交替型的秩改为 2 或 4，系数可分别换成 $3/2$ 或 $5/4$。第 4 节构造两族非形式底空间。上述下界在这两族上恰好等于原丛所有奇数底次数列保留的总维数。偶数底次数还有额外贡献。

## 1　互补的子空间为何要一起看

一般情形取 $W=H^1(T^r)$，借助转移微分 $d_2$ 在陈类独立时与陈类空间相认。对有理子空间 $U\subset W$，取特征格为 $U\cap H^1(T^r;\mathbb Z)$ 的商环面。这个子格饱和，所以商映射的核连通。将原丛沿此商映射推出得到 $X_U$。记

$$
K_U^p=\ker(\pi_U^*:R^p\longrightarrow H^p(X_U)),\qquad
A_U^p=(K_U^{d-p})^\perp\subset R^p.
$$

若 $U\subset V$，则 $K_U^p\subset K_V^p$ 且 $A_U^p\supset A_V^p$，因为有自然的 $X_V\to X_U$。固定 $q=\dim U$。在 $X_U$ 的谱序列中，底行 $E_\infty^{d-p,0}=R^{d-p}/K_U^{d-p}$。顶行没有入射，因而

$$
E_\infty^{p,q}(X_U)=A_U^p\otimes \Lambda^q U
\subset R^p\otimes\Lambda^q U.
$$

理由是 $E_2$ 页上两个格子完美配对，微分互为带符号转置，顶格始终保留。于是顶行每一步的核恰与底行的新边界正交。等价地，$A_U^p$ 是沿纤维积分到 $R^p$ 的像。

对原丛定义

$$
L_{p,q}=\sum_{\dim U=q}A_U^p\otimes\Lambda^q U
\ \subset R^p\otimes\Lambda^q W.
$$

由 $X\to X_U$ 的自然性，顶行元素拉回原丛后都代表永久循环，允许成为边界。两项的顶次乘积由 $R$ 的配对和外幂的楔积算出，至多相差一个固定符号。顶格没有边界，故双线性型的秩给出

$$
\dim E_\infty^{p,q}(X)
\ \ge\ \operatorname{rank}\langle L_{p,q}, L_{d-p,r-q}\rangle. \tag{1}
$$

给 $W$ 选基，记 $U_J$ 为下标在 $J$ 中的基向量张成的空间，$A_J=\bigoplus_p A_{U_J}^p$。只取坐标子空间时，互补指标才能有非零楔积。由 (1) 的分块配对即得

$$
b(X)\ \ge\ \sum_{J\subseteq\{1,\ldots,r\}}
  \operatorname{rank}\langle A_J,A_{J^c}\rangle. \tag{2}
$$

这也说明只看原丛边缘同态会丢失信息。即便在 $X$ 上某个底类已经变成零，两个较低秩商丛的纤维积分仍可在对应的互补位次配成非零乘积。

## 2　一条类的所有存活方向

取 $0\ne z\in A_W^p$。若 $2p=d$，另要求 $z^2=0$。置

$$
M_q(z)=\operatorname{span}\big\{\Lambda^q U:\dim U=q,\ \pi_U^*z\ne0\big\}
\subset\Lambda^q W .
$$

则有

$$
\boxed{\displaystyle
\sum_{i\in\{p,d-p\}}\sum_j\dim E_\infty^{i,j}(X)
\ \ge\ 2\sum_{q=0}^r\dim M_q(z).}\tag{3}
$$

左边的中列只计一次。事实上，$z\otimes\Lambda^{r-q}W\subset L_{p,r-q}$，因为每个 $A_V^p$ 都含 $A_W^p$。它与 $L_{d-p,q}$ 的配对秩正是 $\dim M_q(z)$。对每个 $U$，存在 $a\in A_U^{d-p}$ 满足 $\langle a,z\rangle\ne0$，当且仅当 $z\notin K_U^p$。再用外幂的完美配对即可。

若 $p\ne d-p$，加上对偶列就得到 (3)。若 $2p=d$，在 $L_{p,q}$ 与 $L_{p,r-q}$ 两侧分别先列出 $z\otimes\Lambda^qW$ 和 $z\otimes\Lambda^{r-q}W$。左上块因 $z^2=0$ 为零。其余两个非对角块的秩为 $\dim M_q(z)$ 与 $\dim M_{r-q}(z)$，故整个矩阵的秩至少为二者之和。这一论证也适用于 $q=r-q$。

**十维如何检查。** 设 $H^1(B)=0$ 且陈类独立。对每个 $U$，第三列的 $(3,0)$ 无入射。第 1 列为空，零列除单位外在 $E_3$ 已消失。因此 $K_U^3=0$，$A_W^7=R^7$。只要 $z\in R^7$ 在某个超平面上存活，便有 $\sum_q\dim M_q(z)\ge 2^{r-1}$。也可以按 (2) 计数。若 $m=b_3(B)=1$，只需一半以上（含一半）的坐标子空间上 $H^7$ 存活。更一般地，第 3、7 两列至少贡献 $2\sum_J\operatorname{rank}(\pi_{U_J}^*|R^7)$。

再看 $m=0,\ s=b_5(B)=2$。此时 $K_U^5$ 正好是 $d_3^{2,2}(X_U)$ 的像，因为入射的 $d_2,d_4$ 来源为空，$d_5$ 的源在零列。若 $K_W^5=0$，取任一 $z$ 即得 $2^{r+1}$。若它是一条线，交替配对下 $A_W^5=K_W^5$。取该线的生成元 $z$，$\pi_U^*z\ne0$ 等价于 $d_3^{2,2}(X_U)=0$。这是只需检验一个低次微分的条件。若 $K_W^5=R^5$，(3) 不提供这一列的正下界，仍可尝试 (1)。

## 3　为什么允许非坐标子空间能带来增益

写 $W=P\oplus N$，其中 $N$ 是 $\omega$ 的根，$P$ 有辛基 $(a_i,b_i)_{i=1}^h$，$\omega(a_i,b_j)=\delta_{ij}$。若所有各向同性 $U$ 都满足 $\pi_U^*z\ne0$，它们的顶外幂都可用于 $M_q(z)$。只须在 $P$ 中构造，再任意楔上 $N$ 的坐标外幂。因此总维数要乘 $2^{r-2h}$。

在 $P$ 内，次数 0、1 贡献 $1,2h$。次数 2 可以用不同辛对间的 $4\binom h2$ 个坐标楔积，以及 $h-1$ 个独立的 $a_i\wedge b_i-a_1\wedge b_1$。后者属于允许的张成空间，因为展开 $(a_i+a_1)\wedge(b_i-b_1)$ 即可。若 $h=3$，次数 3 先取每对各用一项的 8 个坐标楔积。再固定一对中的一个向量，楔上另外两对的上述差，共增加 6 项。它们在坐标基中的支撑互不相交，也不与先前 8 项相交。

| $2h$ | 次数 0 至 $h$ 的维数下界 | 总和 | (3) 给出的 $b(X)/2^r$ 下界 |
|---:|---|---:|---:|
| 2 | 1，2 | 3 | $3/2$ |
| 4 | 1，4，5 | 10 | $5/4$ |
| 6 | 1，6，14，14 | 35 | $35/32$ |

若只数同一辛基下各向同性的坐标子空间，$h=3$ 时每对只有三种选择，共 $3^3=27$，仅得 $27/32$。上面的差项把下界推进到 1 以上。

## 4　两族非形式例子与奇次列的准确维数

给定 $r\ge 2h$，$1\le h\le3$，取 $W$ 上秩 $2h$ 的交替型 $\omega$，在基 $w_i$ 下写为 $\omega_{ij}$。以下同时构造 $p=5,7$ 两种底空间。令 $k=p-3$，构造有限维分次交换微分代数 $C$，除单位外的基为

$$
w_i\ (2),\quad x\ (k),\quad h_i\ (k+1),\quad m_i\ (k+2),\quad z\ (p),
$$

括号表示次数。规定

$$
d h_i=m_i,\qquad xw_i=m_i,\qquad h_i w_j=\omega_{ij}z.
$$

其他微分和未指定的正次乘积皆为零。三个正次元的乘积全零，且 $m_i$ 消去所有正次元，故结合律和导子法则都成立。上同调基为 $1,w_i,x,z$。

取十维 Poincaré 双重化 $D=C\oplus C^\vee$，这里 $(C^\vee)^i=(C^{10-i})^*$。对偶部分平方为零，作用和微分取

$$
(a\varphi)(b)=\varphi(ba),\qquad
(d\varphi)(b)=(-1)^{|\varphi|}\varphi(db),
$$

另一方向的乘法由分次交换性确定。导子公式由代入得到。对偶部分的上同调就是 $H(C)$ 的移位对偶，在次数 10 对单位取值给出完美配对。

这是可实现的底空间模型。取它的极小 Sullivan 模型作空间实现，见 [Hess，定理 1.24](https://www.math.uic.edu/~bshipley/hess_ratlhtpy.pdf)。模型单连通且各次有限维，形式维数 10 不被 4 整除。由有理手术实现定理，可取同有理同伦型的单连通光滑闭流形 $B$，见 [Su，推论 3.3.1](https://bpb-us-e1.wpmucdn.com/sites.uw.edu/dist/1/19021/files/2022/09/Zhixu-Su_Dissertation.pdf#page=32)。取 $w_i$ 的公共整数倍为陈类，以下将纤维生成元有理缩放回原记号。两种 $p$ 依次有

$$
(b_2,b_3,b_4,b_5)(B)=(r+1,0,0,2),\qquad (r,1,1,0).
$$

两族都非形式。三重 Massey 积 $\langle w_i,x,w_j\rangle$ 在 $\omega_{ij}\ne0$ 时代表 $\pm2\omega_{ij}z$，因 $H^{p-2}(B)=0$ 无不定性。

在主丛的 [Hirsch 模型](MODULES.md) 中，$D\otimes\Lambda W$ 按 $C$ 和 $C^\vee$ 分成两个子复形。先看 $C$ 部分。记 $\iota_i$ 为相应纤维坐标收缩，$\iota_\omega=\sum_{i<j}\omega_{ij}\iota_j\iota_i$。对任意 $\eta\in\Lambda W$，加上纤维生成元的微分后有

$$
d\left(x\otimes\eta-\sum_i h_i\otimes\iota_i\eta\right)
=2z\otimes\iota_\omega\eta .
$$

换用 $\Lambda U$ 时只须把各坐标泛函限制到 $U$ 上。消去 $h_i,m_i$ 对后，剩下的微分只有单位到 $W$ 的外幂余乘法以及上式。确实，可以先以 $d(h_i\otimes\eta)$ 为新 $m_i$ 基，再用上式的括号替代 $x\otimes\eta$。两次换基的修正项都提高底次数。对偶复形的箭头与其互为转置，因为顶次乘法配对完美。

这证明 $\pi_U^*z\ne0$ 恰好等价于 $\omega|_U=0$。当 $p=5$ 时，$K_W^5$ 正好是 $z$ 张成的线，另一方向的对偶元素没有入射。当 $p=7$ 时，$A_W^7=R^7$。于是两族都满足第 3 节的条件。

设 $\kappa=\dim\ker(\iota_\omega:\Lambda W\to\Lambda W)$。因定义域和值域相同，余核维数也为 $\kappa$。原丛奇数底次数列的总永久维数为 $2\kappa$，分别来自 $z$ 上的余核和对偶部分的核。这里按底次数过滤 Hirsch 模型即可计算原丛谱序列。在微分形式模型上，用联络形式代表纤维生成元，按水平次数过滤的比较映射在 $E_2$ 上为同构。换成拟同构的底模型时，若闭代表相差一个恰当项，给纤维生成元加上相应的底一次原像即可，比较映射仍保持过滤并在 $E_2$ 上给出同构。

在辛部分 $P$ 上，$\iota_\omega$ 每次删去一个完整辛对。在使坐标外幂正交归一的内积下，它的伴随 $L$ 是楔上 $\sum_i a_i\wedge b_i$。逐对计算得 $[\iota_\omega,L]=(h-j)I$ 在 $\Lambda^jP$ 上成立。取内积即知 $j<h$ 时 $L$ 单射，$j>h$ 时 $\iota_\omega$ 单射。故

$$
\kappa=2^{r-2h}\sum_{j=0}^h
 \left(\binom{2h}j-\binom{2h}{j-2}\right)
=2^{r-2h}\binom{2h+1}{h}.
$$

这与第 3 节表中维数完全一致。再计入偶数底次数列，单位箭头的总秩为 $2^r-1$，故

$$
b(X)=2\left((r+3)2^r-2(2^r-1)-2(2^r-\kappa)\right)
=2(r-1)2^r+4+4\kappa.
$$

以上等号仅说明奇次列的估计可以精确。对总维数，这些例子还留有很大余量。若交替型秩为 8，同一构造的奇次列贡献降为 $63\cdot2^r/64$，单靠这两组列已经不够。

[odd_check.py](odd_check.py) 用有理矩阵核对辛秩 2 至 8 的外幂张成维数与收缩核维数，并在小维数直接对 $C$ 部分加入纤维微分后的矩阵求秩。计算不涉及空间实现定理。

## 5　当整个第五次上同调都在原丛中消失

仍设 $d=10,\ m=0,\ s=2$，陈类独立。若有两条不同的直线 $\ell_1,\ell_2\subset R^5$，各对应一个秩 2 的交替型 $\omega_i$，且

$$
\omega_i|_U=0\quad\Longrightarrow\quad
\operatorname{im} d_3^{2,2}(X_U)\subseteq\ell_i,
$$

则第五列单独就贡献至少 $2^r$ 维。这里允许 $K_W^5=R^5$。

事实上，在 $\omega_i$ 的各向同性 $U$ 上，$A_U^5$ 含 $\ell_i$，因为 $\ell_i^\perp=\ell_i$。记这批 $U$ 的顶外幂在次数 $q$ 张成 $N_{i,q}$。由第 3 节，$\sum_q\dim N_{i,q}\ge 3\cdot2^{r-2}$。在 (1) 中使用 $\ell_i\otimes N_{i,q}\subset L_{5,q}$。两条线各自的自配对为零，互配非退化。$N_{1,q}$ 与 $N_{2,r-q}$ 的楔积配对秩至少为 $\dim N_{1,q}+\dim N_{2,r-q}-\binom rq$。把两组非对角块的秩都计入后，对 $q$ 求和得到 $2(2\cdot 3\cdot 2^{r-2}-2^r)=2^r$。

**恰好取到这个第五列下界的例子。** 给定 $r\ge3$。先取两个形式维数为 10 的分次对偶代数。

- 第一个是 $\mathbb Q[a]/(a^3)\otimes\Lambda(h,k)$，次数依次为 $2,3,3$，取 $a^2hk$ 为定向类。记 $z=ah,\ t=ak$。
- 第二个是第 4 节意义下的双重化。原代数的基除单位外有二次元 $x,y,b,c,w_4,\ldots,w_r$ 和四次元 $u,v$，仅有非零正次乘积 $xb=u,\ yc=v$ 及其交换。记 $u',v'$ 为相应六次对偶元。

按连通和方式合并，保留两个代数的内部乘法，认同单位和定向类，两边正次元互乘为零。写 $h',k'$ 为七次对偶元，取 $hh'=kk'=a^2hk$，交叉配对为零。在合并后的代数上规定

$$
dh=u,\quad dk=v,\quad du'=h',\quad dv'=k'.
$$

其他指定基元上微分为零。两侧内部的正次乘积均无 $h,k,u',v'$ 分量，故导子律在这些乘积上成立。跨侧乘积的检验只有 $hu'$ 与 $kv'$ 的右端出现非零项，分别由 $uu'=hh'$ 与 $vv'=kk'$ 抵消。由此得到十维对偶微分代数。按第 4 节的实现定理可取光滑闭流形，其 $(b_2,b_3,b_4,b_5)=(r+2,0,1,2)$。三重 Massey 积 $\langle b,x,a\rangle$ 给出非零的 $\pm z$，无不定性。

取 $W=\langle a,b,c,w_4,\ldots,w_r\rangle$ 为陈类空间。$d_2$ 在 $x,y$ 所在的两组上同调上为零。对 $x\otimes\eta$ 用 $h\otimes\iota_b\eta$ 修正，对 $y\otimes\eta$ 用 $k\otimes\iota_c\eta$ 修正，得到

$$
d_3(x\otimes\eta)=z\otimes\iota_a\iota_b\eta,\qquad
d_3(y\otimes\eta)=t\otimes\iota_a\iota_c\eta .
$$

这里下标取相应的坐标泛函。第二列其余来源在 $d_2$ 的核中时代表元已闭，因为 $W$ 内乘积只有 $a^2$ 可能非零且它不是边界。因此上式列全了到第五列的微分，限制到任意 $U$ 只需限制三个坐标泛函。取 $\omega_1=b^*\wedge a^*$，$\omega_2=c^*\wedge a^*$，相应直线为 $\mathbb Qt,\mathbb Qz$。两个收缩在整个外代数上各有秩 $2^{r-2}$，而且在外次数 2 上分别命中 $z,t$，故 $K_W^5=R^5$。对偶给出等秩的出射。第五列恰好留下 $2\cdot2^r-4\cdot2^{r-2}=2^r$ 维。
