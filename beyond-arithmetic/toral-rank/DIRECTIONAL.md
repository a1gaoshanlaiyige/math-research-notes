# 奇次总维数与第二 Betti 数同阶时的杯积判据

设 $B$ 连通、有限 CW，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。令
$$
 (n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B),\qquad E=2+2n+2\ell,\qquad h=2m+s .
$$
本篇给出 $h\asymp n$ 时的充分条件。使用复系数，写 $R=H^*(B;\mathbb C)$，$W=R^2$，令
$$
 \mu_p:W\longrightarrow\operatorname{Hom}(R^p,R^{p+2}),
 \qquad \mu_p(w)a=wa,\quad p=2,3,4 .
$$
下述条件只涉及底的杯积。主丛的陈类不必独立或张成 $W$。

**一条直接的推论。** 固定 $\varepsilon>0$，沿 $n\to\infty$ 的序列，若 $h\le(1-\varepsilon)n$，且杯积的对偶映射
$$
 (R^4)^*\longrightarrow\operatorname{Sym}^2 W^*
$$
的像包含 $\xi_1^2,\dots,\xi_k^2$，其中 $\xi_j$ 线性无关、$k\ge h+\varepsilon n$，则从某一项起，对底上的所有主 $T^r$ 丛都有
$$
 b(X)>(1+c_\varepsilon)2^r
$$
其中 $c_\varepsilon>0$ 与 $r$ 无关。特别地，若上述像包含某一整组对偶基的平方，则允许 $h$ 达到 $(1-\varepsilon)n$，对 $b_4(B)$ 的大小没有额外要求。本篇不假定底形式。

第 2 节给出三种判据，分别使用三角矩阵、普通乘法秩和若干份矩阵的线性组合。第 5 节允许预先配对的行块或列块，第 6 节用任意阶数的矩阵代入及一个有限张量检验，给出严格超过标量三角抽取的例子。

## 1　共同的数值门槛

沿 $n\to\infty$ 的序列，对每个 $p=2,3,4$，选择下文的一个判据，得到一个数 $k_p\ge0$，也可以直接取零。记
$$
 K=k_2+k_3+k_4/2 .
$$

**定理（工作稿）。** 若有固定 $\varepsilon>0$ 使
$$
 \boxed{\displaystyle K\ge\min(E,h)+\varepsilon n,} \tag{1}
$$
则存在与环面维数无关的 $c>0$，使充分靠后的底空间上所有主 $T^r$ 丛均满足 $b(X)>(1+c)2^r$。这里不要求事先给出 $|\chi(B)|$ 的下界，不要求 $h$ 的上界。

各判据对任意 $\mu:W\to\operatorname{Hom}(A,D)$ 叙述。第 2 节与第 6 节的判据都满足
$$
 0\le k_p\le\min(\dim A,\dim D). \tag{2}
$$
第 5 节的判据对 (2) 有小幅放宽，该节另行验证共同的数值门槛仍然适用。每个判据还可以对 $\mu$ 的转置使用。判据允许逐个底空间、逐个 $p$ 不同，但下文中的固定常数须沿序列一致。

补齐陈类至 $W$ 的基后，令 $H$ 为总空间的上同调，$b_*=\dim H/2^n$，$I_\xi$ 为环面作用的一次收缩。对基 $e_i$ 及对偶基 $e_i^*$，记
$$
 \mathcal M_p=\sum_i\mu_p(e_i)\otimes I_{e_i^*}.
$$
各判据的关键性质是，在 $E+h=O(n)$ 且 $b_*$ 有上下正常数界时，
$$
 \operatorname{rank}\mathcal M_p/\dim H\ \ge\ k_p/2-o(n). \tag{3}
$$
转置杯积与原杯积给出的矩阵秩相等，因为在总空间的 Poincaré 配对下，$I_\xi$ 是带次数符号的自身转置。这个符号由导子公式得到，并且与 $\xi$ 无关。

## 2　从方向上的秩得到 (3)

固定 $0<\eta<1/2$。由[坏方向的张成维数](CURVATURE.md)第 6 节，存在 $Z\subset W^*$，$\dim Z=O_\eta(\sqrt{n\log n})$，使
$$
 \xi\notin Z\quad\Longrightarrow\quad
 \operatorname{rank} I_\xi>(1/2-\eta)\dim H .
$$
写 $P_0=Z^\perp\subset W$。这里 $Z$ 可随总空间变化，所以下面的乘法秩判据要能用于任一这样的 $P_0$。

### 2.1　三角矩阵

取 $a_1,\ldots,a_k\in A$，$\varphi_1,\ldots,\varphi_k\in D^*$，满足
$$
 \varphi_i\mu(w)a_j=0\quad(j<i,\ w\in W),\qquad
 \xi_i(w)=\varphi_i\mu(w)a_i.
$$
要求 $\xi_i$ 可分成有界多个线性无关组，令 $k_p=k$。特别地，它们可以是一组线性无关的泛函。因为对一般 $w$ 所有对角元均非零，(2) 成立。把 $\mathcal M_p$ 的源、靶分别用这两组向量限制、投影，就得到对角块为 $I_{\xi_i}$ 的三角矩阵。在 $Z$ 中的对角方向至多为组数乘 $\dim Z$，故
$$
 \operatorname{rank}\mathcal M_p/\dim H\ge
 (1/2-\eta)\big(k-O_\eta(\sqrt{n\log n})\big).
$$
先令 $n\to\infty$，再令 $\eta\downarrow0$ 即得 (3)。篇首的推论令 $p=2$，取 $\xi_i^2$ 的原像为 $\varphi_i$，取 $a_j$ 使 $\xi_i(a_j)=\delta_{ij}$ 即可。

### 2.2　以低秩乘法元为源的普通矩阵秩

下面只检验线性映射的秩。任取系数商 $\pi:D\to D'$ 和正整数 $L$，令
$$
 A_{\pi,L}=\operatorname{span}\{a\in A:
      \dim\operatorname{span}_{w\in W}\pi\mu(w)a\le L\}.
$$
给定 $P\subset W$，定义
$$
 \Gamma(P)=\sup_{\pi,L,\ w\in P}
 \frac{\operatorname{rank}\big(\pi\mu(w)|A_{\pi,L}\big)}{L}.
$$
允许恒等商。取某个固定 $\delta>0$，可令
$$
 \boxed{\displaystyle k_p=\inf_{\operatorname{codim}P\le\delta n}\Gamma(P).} \tag{4}
$$
例如，若一组基向量 $a_i$ 的 $\mu(W)a_i$ 都有维数至多 $L$，而使 $\operatorname{rank}\mu(w)<b$ 的集合不包含任何余维至多 $\delta n$ 的线性子空间，则可取 $k_p=b/L$。这只要求基向量逐个满足秩条件，不要求其线性组合也满足。

为证 (3)，在 $P=P_0$ 时选 $\pi,L,w$，记分子为 $b$。从 $A_{\pi,L}$ 的指定张成元中先后选 $a_j$，每次都使 $\pi\mu(w)a_j$ 落在此前所有 $\pi\mu(W)a_i$ 的和之外。每个已选元消耗的维数至多为 $L$，所以至少可选 $\lceil b/L\rceil$ 个。每一步可取泛函在此前的和上为零、在 $\pi\mu(w)a_j$ 上不为零。所得三角矩阵的每个对角方向都不在 $Z$，因为它在 $w\in P_0$ 处非零。这一步不要求这些方向线性无关。因此 $\operatorname{rank}\mathcal M_p/\dim H\ge(1/2-\eta)\Gamma(P_0)$。对充分大 $n$，$\operatorname{codim}P_0\le\delta n$，从而得到 (3)。

### 2.3　对几份矩阵作线性组合

取正整数 $L$，固定线性变换 $U_j:D\to\mathbb C^b$、$V_j:\mathbb C^b\to A$。若
$$
 \sum_{j=1}^L U_j\mu(w)V_j
 =\operatorname{diag}\big(\xi_1(w),\ldots,\xi_b(w)\big)
 \qquad(w\in W)
$$
且 $\xi_i$ 可分成有界多个线性无关组，则可取 $k_p=b/L$。也可以只要求对每个余维不超过 $\delta n$ 的 $P$，能选出这样的恒等式使各 $\xi_i|_P$ 均非零，允许依 $P$ 选择，取最坏的 $b/L$。这里 $\delta>0$ 固定。一般 $w$ 给出 $b\le L\min(\dim A,\dim D)$。

代入收缩后，等式左侧秩至多为 $L\operatorname{rank}\mathcal M_p$。右侧用第 2.1 节的计数，或者在第二个版本中选 $P=P_0$，即可证明 (3)。这个判据的好处是可以先把干扰项抵消。例如包含两个系数块且只有非对角块带有干扰项时，令 $J$ 为对第二块变号的对合，取 $(\mu+J\mu J)/2$ 即可一次抽出两个对角块。

## 3　代回交换迹，自动获得欧拉示性数下界

反设结论不成立。按[补齐陈类的比较](JOINT.md)第 1 节，可在一个子列上取 $r=n$ 且 $b_*\le1+o(1)$。由[奇次占优的估计](BOTH.md)第 1 至 4 节，此时 $h=O(n)$ 且 $\ell=O(n)$。具体地，该文第 3 节控制 $\ell$，第 4 节排除 $h/n\to\infty$ 的子列。

由 (2) 有
$$
 K\le n+m+\ell/2\le (E+h)/2 .
$$
若有第 5 节的行块或列块，则用该节修正后的 $K\le(E+h)/2$。因此 (1) 强制 $|E-h|\ge2\varepsilon n$。由[交换迹公式](MODULES.md)，$b_*\ge |E-h|/(E+h)$，于是 $b_*$ 确有上下正常数界，可用 (3)。

在伴随丛 $Y\to B$ 的第二页，底次数 $2,3,4$ 发出的微分块分别给出 $\mathcal M_2,\mathcal M_3,\mathcal M_4$，前两块另有转置对偶块，而第四列只计一次。因此
$$
 \operatorname{rank}d_2(Y)/\dim H\ge
 2\,\operatorname{rank}\mathcal M_2/\dim H+
 2\,\operatorname{rank}\mathcal M_3/\dim H+
 \operatorname{rank}\mathcal M_4/\dim H\ge K-o(n).
$$
将交换迹的下界和这次微分给出的上界合用，
$$
 |E-h|\le b_*\big(E+h-2K+o(n)\big)
 \le |E-h|-2\varepsilon n+o(n),
$$
矛盾。篇首单独的推论中，可取 $c_\varepsilon$ 只依赖 $\varepsilon$，因为这里的线性无关组数为 1，而且 $h\le n$，所有维数估计对该类底空间一致。


## 4　平方判据的显式门槛

对篇首的推论，取 $0<\varepsilon\le1$，$t=\lceil 8/\varepsilon\rceil$。下述一组常数已经足够，未做优化。
$$
 \boxed{\displaystyle n\ge2^{8t},\qquad c_\varepsilon=\varepsilon/12.} \tag{5}
$$

假设补齐陈类后 $b_*\le1+\varepsilon/12\le2$。由[一阶矩的粗估](BOTH.md)式 (7)，$\ell\le4n+3$。具体地，沿用该式的秩变量并暂写 $t_2$ 为其第二列的二页秩，则
$$
 \ell=t_2+v+w+y+f_4
 \le 3t_2+2-2A(F)+f_4\le4n+3,
$$
因为 $t_2\le n$，$-A(F)\le n b_*/4$，$f_4\le b_*/2$。于是 $2n\le E\le12n$，$E+h\le13n$。又 $h\le n$，故 $b_*\ge(E-h)/(E+h)\ge1/3$。按[收缩秩手稿第 6 节](CURVATURE.md)的记号，
$$
 \ell_* \le 82\cdot39n+
  \left(\sqrt{2n(1+\log(78n))}+10\right)^2
 \le n\big(3402+4\log(78n)\big).
$$

取 $\eta=\varepsilon/8$。若至少有 $m'\ge\varepsilon n/4$ 个指定方向的秩比例不超过 $1/2-\eta$，它们线性无关，且 $m'\ge2n/t$。置 $k'=2^{2t+4}$，则
$$
 m'\ge4k'+2t,\qquad (m')^2\ge2^{t+6}k'\ell_* .
$$
核对第二式时，用 $n/(3402+4\log(78n))$ 递增，只需在 $n=2^{8t}$ 验证。此时括号不超过 $512t$，而 $2^{5t-17}\ge t^3$ 对 $t\ge8$ 成立。第一式直接代入即得。这与收缩秩手稿中 (14) 后的估计矛盾。

故 $\operatorname{rank} d_2(Y)/\dim H$ 至少为
$$
 (1-2\eta)(k-\varepsilon n/4)\ge k-\varepsilon n/2
 \ge h+\varepsilon n/2,
$$
这里用了 $k\le n$。于是 $E-h\le b_*(E-h-\varepsilon n)$。若括号非正则矛盾，否则 $b_*\ge1+\varepsilon n/(E-h-\varepsilon n)>1+\varepsilon/12$，同样矛盾。这给出 (5)。

[复算程序](curvature_check.py)在小维数上核对三角块及两份矩阵抵消的秩、(2) 给出的 $2K\le E+h$ 和显式门槛中所用的整数比较。


## 5　事先指定的两方向行块或列块

第 2.1 节的三角矩阵判据可以按以下方式加强。仍可与前三种判据在不同底次数上混用。

对 $\mu:W\to\operatorname{Hom}(A,D)$，选取固定线性变换
$$
 U:\bigoplus_{i=1}^{k^0} A_i\longrightarrow A,\qquad
 V:D\longrightarrow\bigoplus_{i=1}^{k^0} D_i
$$
使 $V\mu(w)U$ 对每个 $w$ 均为分块上三角矩阵，即从 $A_j$ 到 $D_i$ 在 $j<i$ 时为零。允许三种对角块
$$
 (a_i(w)),\qquad
 \begin{pmatrix}a_i(w)&b_i(w)\end{pmatrix},\qquad
 \begin{pmatrix}a_i(w)\\ b_i(w)\end{pmatrix}.
$$
这里每个块的源和靶维数由所示矩阵确定，$a_i,b_i\in W^*$。假定这些块可以分成有界多组，每一组中**全体对角泛函合在线性无关**，一对 $a_i,b_i$ 必须放在同一组。不同组之间允许有线性关系。令 $l$ 为两方向块的数量，包含行块和列块。则式 (1) 的充分条件可使用
$$
 \boxed{\displaystyle k_p=k^0+\frac{l}{354}.} \tag{6}
$$

**秩的增量。** 分块上三角的秩至少是所有对角块的秩之和，块不必为方阵。确实，按前 $j$ 块分别过滤源和靶，核的第 $j$ 个分次片嵌入第 $j$ 个对角块的核。对一般 $w$ 每个对角块均有秩一，所以 $k^0\le\min(\dim A,\dim D)$。代入收缩后依然分块上三角，对角线上方的块可以任意。

写 $A'=I_{a_i},B'=I_{b_i}$。对行块，$A'$ 消去 $\operatorname{im}A'$，所以在 $(\operatorname{im}A'+\operatorname{im}B')/\operatorname{im}A'$ 上诱导到 $\operatorname{im}A'B'$ 的满射。对列块，先投影到第一项，核方向上还能取到 $B'\ker A'\supseteq\operatorname{im}B'A'$。因此两种情形均有
$$
 \operatorname{rank}(\text{收缩后的对角块})
 \ge \operatorname{rank} I_{a_i}+\operatorname{rank}(I_{a_i}I_{b_i}).
$$
在 $E+h=O(n)$、$b_*$ 有上下正常数界时，按各组分别使用[单方向估计](CURVATURE.md)式 (10) 与[预先配对估计](BLOCKS.md)式 (9)。补齐陈类后独立秩为 $n$，充分大时满足后者所需的秩至少 11。对固定 $\eta>0$，除 $O_\eta(\sqrt{n\log n})$ 个块之外，第一项秩比例至少为 $1/2-\eta$，配对时第二项还至少为 $1/708-\eta$。先让 $n\to\infty$，再让 $\eta\downarrow0$，得
$$
 \operatorname{rank}\mathcal M_p/\dim H
 \ge k^0/2+l/708-o(n).
$$
这正是用 (6) 时的式 (3)。

**欧拉示性数的检查。** 新的 $k_p$ 可能略大于式 (2) 的上界，故需重新核对第 3 节中 $K$ 的估计。原有判据记 $k_p^0=k_p,\ l_p=0$，本节判据记 $k_p^0=k^0,\ l_p=l$。由 $l_p\le k_p^0\le\min(\dim A,\dim D)$，
$$
 K\le n+m+\ell/2+\frac{\ell+s+\ell/2}{354}
 \le 1+n+\ell+m+s/2=(E+h)/2 .
$$
这仍强制式 (1) 蕴含 $|E-h|\ge2\varepsilon n$，所以第 3 节的交换迹证明完整保留。这里只用到了分块三角形和各组的全体独立性。如果仅知每个方向对内部独立，各对之间可能反复出现完全相同的方向，不能据此使用 (6)。


## 6　矩阵代入的最小秩判据

这条判据可直接用于一个矩阵族，不需要寻找三角形。对 $\mu:W\to\operatorname{Hom}(A,D)$，记 $\mathcal M=\sum_i\mu(e_i)\otimes I_{e_i^*}$。给定 $\xi\in W^*\setminus\{0\}$，定义
$$
 \gamma_\mu(\xi)=\inf
 \left\{\frac1d\operatorname{rank}\sum_i\mu(e_i)\otimes X_i:
 \quad d\ge1,\ X_i\in\operatorname{Mat}_d(\mathbb C),\quad
 \sum_i\xi(e_i)X_i=1_d\right\}.
$$
它与基无关，矩阵 $X_i$ 不要求交换。取 $d=1$ 即知 $\gamma_\mu(\xi)\le\min(\dim A,\dim D)$。对任意非零 $\xi$，都有
$$
 \boxed{\displaystyle
 \operatorname{rank}\mathcal M\ \ge\ \gamma_\mu(\xi)\operatorname{rank}I_\xi .} \tag{7}
$$
令 $d=\operatorname{rank}I_\xi$。若 $d=0$ 则已成立。否则取 $L:\mathbb C^d\to H$，$Q:H\to\mathbb C^d$ 使 $Q I_\xi L=1_d$。把 $\mathcal M$ 限制、投影到第二因子上的这两个映射后，正是定义中的矩阵，$X_i=Q I_{e_i^*} L$。限制、投影不增加秩，证明完成。

因此若使 $\gamma_\mu(\xi)\ge k_p$ 的方向张成空间维数至少为 $\delta n$（固定 $\delta>0$），则可直接使用这个 $k_p$。在第 2 节的条件下总能选到 $\xi\notin Z$，由 (7) 得 (3)。这里只要求大量方向各自满足最小秩下界，不要求它们的任意线性组合都满足。

另有可累加的版本。若固定变换后有若干对角块 $\mu_j$，允许其上方还有任意非对角块，下方全为零，则对各块分别使用 (7)。假设每个块给定 $\gamma_{\mu_j}(\xi_j)\ge c_j>0$，$c_j$ 一致有界，且所用的 $\xi_j$ 可分成有界多个线性无关组。可以取 $k_p=\sum_j c_j$。事实上，只有 $O_\eta(\sqrt{n\log n})$ 个方向可能落在 $Z$ 中，舍去它们一共损失 $o(n)$。其余各块按 (7) 计算后相加即可。对一般 $w$，每个对角块有秩至少 $c_j$，因为在 $d=1$ 时可以用 $w/\xi_j(w)$ 作代入。故这个版本同样满足 (2)。

### 6.1　一个有限的张量检验

无需枚举所有 $d$。例如，若有固定线性映射 $P,Q$ 满足
$$
 P\big(\mu(w)\otimes\mu(v)^{\mathsf T}\big)Q=
 \xi(w)\xi(v)\,1_u\qquad(w,v\in W),
$$
则 $\gamma_\mu(\xi)\ge\sqrt u$。事实上令 $M=\sum_i\mu(e_i)\otimes X_i$，在 $M\otimes M^{\mathsf T}$ 中先重排张量因子，再对系数因子使用同一限制和投影，得到
$$
 1_u\otimes\left(\sum_i\xi(e_i)X_i\right)\otimes
 \left(\sum_i\xi(e_i)X_i\right)^{\mathsf T}=1_{ud^2}.
$$
于是 $(\operatorname{rank}M)^2\ge ud^2$。下例展示这个有限检验可以严格超过单份矩阵上的标量三角抽取。

### 6.2　得到 32，而任意标量三角抽取至多 31

在 $1024$ 个顶点上，将每一对不同顶点之间的边定一个方向，得到锦标赛。取参数空间 $W$ 的独立坐标为一个 $z$ 和每条有向边的一个 $x_{ij}$，定义
$$
 \mu(w)=z(w)\,1_{1024}+\sum_{i\to j} x_{ij}(w) E_{ij},\qquad \xi=z .
$$
在 $\mu(w)\otimes\mu(v)^{\mathsf T}$ 上只取形如 $(i,i)$ 的行和形如 $(j,j)$ 的列。非对角元 $\mu(w)_{ij}\mu(v)_{ji}$ 全为零，因两个相反方向只选了一个。对角元都是 $z(w)z(v)$。故第 6.1 节取 $u=1024$，给出 $\gamma_\mu(z)\ge32$。

可以选定一个锦标赛，使任意两个各有 16 个顶点的集合 $T,S$ 之间，都有某条从 $T$ 到 $S$ 的边。事实上随机独立等概率定向。若交集至少有两点，这样的边自动存在。否则指定 $T,S$ 之间没有所求边的概率至多 $2^{-255}$，因为有至少 $16^2-1$ 条不同的边需要满足指定方向。由
$$
 \binom{1024}{16}^2\,2^{-255}<1
$$
知所需锦标赛存在。

对这样的矩阵族，若能像第 2.1 节那样抽出 32 个非零标量对角元，则前 16 个源向量线性无关，后 16 个靶泛函线性无关。取各自的坐标支撑并集 $S,T$，大小均至少为 16。由三角条件，所有 $i\in T$、$j\in S$ 之间均不能有 $i\to j$ 的边。否则取第 $i$ 坐标非零的后段靶泛函和第 $j$ 坐标非零的前段源向量，在它们的配对中 $x_{ij}$ 有非零系数。矛盾。这里允许任意线性变换，甚至没有要求所得对角泛函独立。

### 6.3　把差别保持到线性规模

取上述族的 $L$ 份直和，源、靶和所有参数均独立。第 6 节的累加版本取 $L$ 个不同的 $z_j$，给出 $k_p=32L$。参数总维数为 $(1+\binom{1024}2)L$，所以这个数与参数维数同阶。

即使允许源向量和靶泛函跨越多个块混合，标量三角抽取的长度也至多为 $31L$。取一个这样的三角抽取，在一般 $w$ 处代值，得到对角非零的上三角矩阵。它是原 $L$ 个块各自贡献的矩阵之和。对其中一个块，记 $j_0$ 为在该块上前 $j_0$ 个源向量的坐标支撑并集首次达到至少 16 个点的位置。

- 若不存在 $j_0$，该块全部源向量的支撑至多为 15，贡献秩至多 15。
- 否则，前 $j_0$ 列在该块的贡献秩至多为 $15+1$。序号大于 $j_0$ 的所有靶泛函在该块上的支撑并集至多为 15，否则同样得到禁止的矩形。这里使用了不同块的参数相互独立。将该块贡献矩阵中行号不超过 $j_0$、列号大于 $j_0$ 的项改为零，则后半列的秩至多为 15，整个修改后的贡献秩至多为 31。

修改的都是严格上三角位置，因而各块修改后相加，仍为对角非零的上三角矩阵，秩等于抽取长度。对各块秩求和即得 $31L$。本例比较的是一般矩阵族上的两个代数判据，没有断言这个族来自特定十维空间的杯积。


[复算程序](curvature_check.py)还检验矩形分块的秩比较、$2K\le E+h$ 的修正、不同阶数的数值矩阵代入及上面的组合计数。$1024$ 阶锦标赛的存在性由第 6.2 节的概率估计给出。
