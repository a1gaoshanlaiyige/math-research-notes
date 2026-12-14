# 怎样用有限数据判定全纯二形式的迹

*研究手稿。下述范数界、有限判据及提升检验是本文推导，尚未经同行审阅。所附文献用于核对证明中采用的已有结果。*

设 $X/k$ 是光滑射影几何整三维簇，$k\subset\mathbb C$，$h^{2,0}(X)=1$。设 $i:S\hookrightarrow X$ 是光滑超平面截面，$h=[S]$，$\nu=\int_Xh^3$。给定一个几何对应

$$
X\xleftarrow{\ p\ }Y\xrightarrow{\ q\ } S,
\qquad
A=p_*q^*i^*,\qquad
A\omega=a\omega,\quad 0\ne\omega\in H^{2,0}(X).
$$

假设 $p$ 支配且泛有限，$q$ 支配。先在特征零消解不定点，使 $Y$ 光滑射影，两映射均为态射。$p_*$ 在全纯形式上等于函数域的迹，可在有限 étale 开集上核对。我们要判定 $a\ne0$。以下用到两个可从交数读出的正整数

$$
d=\deg p,\qquad e=\int_Y p^*h\,q^*[\mathrm{pt}_S].
$$

$e$ 是 $p^*h$ 在 $q$ 的一般几何纤维上的总次数。若 $Y$ 几何不连通，几何基变换后对各分支求和，$d,e$ 均取总数。

本章给出三个层次的结论。

1. **已知对应时**，只要 $\ell^n>\sqrt{de}$，在几何 Brauer 群最大可除子群的 $\ell^n$-挠上检验一次，就能双向判定 $a\ne0$。等号一般不够。
2. **不知道 Picard 数时**，可以选一个好约化点和一条单重 Frobenius 特征线。只算该点上有限个图的交数，就可双向判定。同一点适用于任意可特化到这里的对应。
3. **只有次数上界时**，给定 Segre 次数界 $D$，可以选取依赖 $D$ 的好点，把这个范围内的几何存在性化为有限检验。我们没有给出保证包含非零对应的先验 $D$。

以下证明不假设 Tate 猜想、Mumford–Tate 猜想、Frobenius 半单性或 Lefschetz 标准猜想。

## 1. 从全纯二形式到整格

以下未标系数的复上同调取自 $X(\mathbb C)$。记

$$
\begin{aligned}
B&=H^2(X,\mathbb Z)/\mathrm{tors},&
L&=c_1(\mathrm{NS}(X_{\mathbb C}))\subset B,& M&=B/L,\\
Q_h(x,y)&=\int_X x\,y\,h,&
T&=L_{\mathbb Q}^{\perp_{Q_h}}\subset B_{\mathbb Q} .
\end{aligned}
$$

由指数正合列和 Lefschetz $(1,1)$ 定理，$L$ 是饱和子格。由硬 Lefschetz 与 Hodge–Riemann 双线性关系，$Q_h$ 在 $L_{\mathbb Q}$ 上非退化，$B_{\mathbb Q}=L_{\mathbb Q}\oplus T$。特别有 $M_{\mathbb Q}\simeq T$。一般不能把 $T\cap B\to M$ 当作整格同构。

**引理 1.** $T$ 中的类与 $X$ 上每条代数曲线的类配对为零。$A$ 保持 $L$ 和 $T$。在 $T$ 上，$A$ 或为零，或可逆。后一种情形等价于 $a\ne0$。

**证明。** 对任一曲线 $C$，硬 Lefschetz 给出唯一 $z\in H^2(X,\mathbb Q)$ 使 $hz=[C]$。按 Hodge 型分解，$z$ 为 $(1,1)$ 型，因而 $z\in L_{\mathbb Q}$。这里只用上同调中的线性逆映射。对 $x\in T$ 和除子类 $l$，投影公式给出

$$
Q_h(Ax,l)=\int_X x\,(i q)_*p^*(hl)=0.
$$

$A$ 保持整除子类，且是有理 Hodge 态射。$T$ 中没有非零的有理 $(1,1)$ 类。若 $a=0$，共轭性给出 $A|_{H^{0,2}}=0$，故 $A(T)$ 纯为 $(1,1)$ 型，只能为零。若 $a\ne0$，由于 $H^{2,0}$ 恰为一维，$\ker(A|_T)$ 纯为 $(1,1)$ 型，同样为零。于是 $A|_T$ 及其在 $T_{\mathbb C}$ 每个 Hodge 分量上的限制都可逆。$\square$

这也适用于任意 $Z\in\mathrm{CH}^2(S\times X)$ 的作用 $A_Z=Z_*i^*$。每个三维整分量可消解成上述形式。若它在 $S$ 上的像至多一维，拉回的全纯二形式为零。若它在 $X$ 上的像至多二维，推出的二次上同调类支撑在真闭集上，落入除子类空间。后一条也可直接对配对使用投影公式，或在像的消解上作 Gysin 分解。因此 $A_Z\omega\ne0$ 一定检出至少一个支配两个因子的整分量。

相关背景见 [Voisin，§§1.2–1.5，定理 1.4、1.14 和引理 1.11](https://webusers.imj-prg.fr/~claire.voisin/Articlesweb/verbanianotes.pdf)。

## 2. 需要多少层 Kummer 信息

记 $\bar X=X_{\bar k}$，$\operatorname{Br}$ 表示上同调 Brauer 群，$D_\ell(X)$ 表示 $\operatorname{Br}(\bar X)\{\ell\}$ 的最大可除子群。通过选定的 $\bar k\hookrightarrow\mathbb C$ 与比较同构，有

$$
\begin{aligned}
0&\longrightarrow \mathrm{NS}(\bar X)/\ell^n
 \longrightarrow H^2_{\mathrm{et}}(\bar X,\mu_{\ell^n})
 \longrightarrow \operatorname{Br}(\bar X)[\ell^n]\longrightarrow0,\\
0&\longrightarrow D_\ell(X)
 \longrightarrow\operatorname{Br}(\bar X)\{\ell\}
 \longrightarrow H^3_{\mathrm{et}}(\bar X,\mathbb Z_\ell(1))_{\mathrm{tors}}
 \longrightarrow0,\\
D_\ell(X)[\ell^n]&\simeq M/\ell^n M .
\end{aligned}
$$

最后一式按比较同构选定 Tate 扭转的平凡化，仅作几何群及其对应作用的识别。它来自自由商格 $H^2_{\mathrm{et}}(\bar X,\mathbb Z_\ell(1))/(\mathrm{NS}(\bar X)\otimes\mathbb Z_\ell)$ 与 $\mathbb Q_\ell/\mathbb Z_\ell$ 的张量积。详见 [Colliot-Thélène–Skorobogatov，命题 4.2.6，式 (4.3)–(4.5)](https://wwwf.imperial.ac.uk/~anskor/brauer.pdf#page=108)。

若从群论端得到域嵌入 $k(S)\hookrightarrow k(Y)$，在几何整分支上，对 $\beta\in D_\ell(X)[\ell^n]$ 实际检验的是

$$
 \operatorname{Cor}_{\bar k(Y)/\bar k(X)}
 \left(\operatorname{Res}_{\,q^\#}\big((i^*\beta)_{\bar k(S)}\big)\right)
 \in\operatorname{Br}(\bar k(X))[\ell^n]. \tag{1}
$$

先在模型上限制到 $S$，也可用 $S$ 处的非分歧特化。闭浸入 $i$ 自身只在 $S$ 的泛点给出局部环到剩余域的映射，没有给出函数域之间的反向嵌入。对 $p$ 缩到有限 étale 的稠密开集后，上同调推出是转移，Kummer 列上的转移来自范数。再限制到泛点就得到 (1)。由 [同书定理 3.7.2、推论 3.7.3](https://wwwf.imperial.ac.uk/~anskor/brauer.pdf#page=94)，几何 Brauer 类到函数域单射，所以 (1) 检验的正是 $A$ 在上述商格上的模 $\ell^n$ 作用。多分支时要把所有项相加。若使用 $G_{k(X)}$ 的开子群，要先限制到几何核并按几何分支作转移，不能只保留一个常数域共轭项。

有限层上有两处容易误判。

- 算术 $\operatorname{Br}(X)$ 可以含有常数类及其他在 $\bar X$ 上消失的类。只算它的转移不能判定 $a$。
- 即使在 $\bar X$ 上，整个 $\ell^n$-挠仍可能含有来自 $H^3$ 挠子群的额外部分。若 $\ell^c$ 消去上式末项，则
  $D_\ell(X)[\ell^n]=\ell^c\operatorname{Br}(\bar X)[\ell^{n+c}]$。这是因为右边落在可除部分，且可除部分的每个元素都能在其内部作除法。也可只用从整 $\ell$ 进二次上同调约化的 Kummer 类。

### 2.1 全局范数界

**定理 2.** 在 $T_{\mathbb C}$ 的 Hodge 度量下有

$$
\|A|_T\|_{\mathrm{op}}\le\sqrt{de}.
\tag{2}
$$

因此对任意素数 $\ell$ 和任何满足 $\ell^n>\sqrt{de}$ 的正整数 $n$，

$$
a\ne0\quad\Longleftrightarrow\quad
A:D_\ell(X)[\ell^n]\longrightarrow D_\ell(X)[\ell^n]\ \text{非零}.
\tag{3}
$$

**证明。** 对同型的 $x,y\in T_{\mathbb C}^{r,s}$ 置

$$
\langle x,y\rangle_h=\epsilon_{r,s}\int_X x\,\bar y\,h,\qquad
\epsilon_{2,0}=\epsilon_{0,2}=1,\quad \epsilon_{1,1}=-1.
$$

不同型取正交。由于 $h\in L$，$T$ 属于原始上同调，此度量正定。写 $u=p^*h$。对 $Y$ 上任意代数曲线，$p^*y$ 与 $q^*i^*x$ 同它的配对都为零，这由引理 1 及投影公式得到。因此它们对于 $Y$ 上任意有理充足类均为原始类。取充足类 $b$，对 $u+\delta b$ 用 Hodge–Riemann，再令正有理数 $\delta\to0$。这样在两类张成的空间上得到半正定配对，足以应用 Cauchy–Schwarz。不需要假定 $p^*h$ 充足。

投影公式和 $\int_S i^*x\,\overline{i^*x}=\int_X x\,\bar x\,h$ 给出

$$
\begin{aligned}
\|p^*y\|_u^2 &=d\|y\|_h^2,\\
\|q^*i^*x\|_u^2 &=e\|x\|_h^2,\\
\langle Ax,y\rangle_h&=\langle q^*i^*x,p^*y\rangle_u.
\end{aligned}
$$

逐型使用 Cauchy–Schwarz 即得 (2)。多分支时可在直和上作同一计算。

置 $r=\operatorname{rk}M$。若 $a\ne0$，引理 1 说明 $A|_T$ 可逆。$M$ 上的整矩阵与 $A|_T$ 在有理数上共轭，故

$$
1\le |\det(A|_M)|\le (de)^{r/2}.
$$

如在 $M/\ell^n M$ 上作用为零，则矩阵每项均可被 $\ell^n$ 整除，从而 $\ell^{nr}\mid\det(A|_M)$，矛盾。反向由引理 1 立即得到。$\square$

这是一条关于有限系数上同调的判据。仅给出抽象 profinite 群某个预先固定的有限商，通常没有同时给出非分歧子群、可除部分及转移后的类在绝对上同调中是否非零。特别地，在一个有限商的二次群上同调里非零的类，膨胀到绝对 Galois 群后可能消失。第 4 节的有限检验使用代数模型和候选循环的方程。

**若已知分解群的全部次数。** 对 $p^*S$ 中支配 $S$ 的各分量 $w$，记重数 $e_w$，沿 $p$ 和 $q$ 到 $S$ 的次数为 $f_w,d_w$，后一映射不支配时令 $d_w=0$。由限制到 $S$ 的精细相交公式，$i^*A$ 是各分量上的拉回、推出之和，系数为 $e_w$。$i^*$ 在 $T$ 上为等距嵌入，因其像在曲面的超越部分，且交叉配对恰给出 $Q_h$。在各分量的曲面消解上重做逐型的 Cauchy–Schwarz，得到

$$
\|A|_T\|_{\mathrm{op}}\le\sum_w e_w\sqrt{f_wd_w}
\le\sqrt{d\sum_w e_wd_w}\le\sqrt{de}.
$$

最后一步允许 $p^*S$ 中还有沿 $p$ 不支配 $S$、沿 $q$ 却支配 $S$ 的分量。这些分量对 $i^*A|_T$ 的贡献为零，但可能增大 $e$。因此，掌握局部次数时可以把 (3) 的阈值换成第一项上界。

**去掉一维假设的代价。** 若暂时允许 $h^{2,0}$ 任意，式 (2) 的证明仍有效。式 (3) 也有一个较弱版本，只须 $\ell^n>\Delta_h de$，其中 $\Delta_h=|\det Q_h|$ 在 $B$ 的整基下计算。事实上 $A$ 在 $T$ 上消失仍等价于它在 $H^{2,0}$ 上消失，但非零时可能有核。取 $Q_h$ 的伴随 $A^\dagger$。它保持 Hodge 型、除子空间与 $T$，在 $T$ 上也是正定 Hodge 度量的伴随。由整矩阵的伴随矩阵公式，$\Delta_h A^\dagger$ 保持 $B$，故也保持 $L$ 并作用于 $M$。若 $A$ 在 $M/\ell^n M$ 上消失，则 $(\Delta_h/\ell^n)A^\dagger A$ 在 $M$ 上整，在 $T$ 上半正且范数小于 $1$。若它非零，全部非零特征值的乘积既为正整数又小于 $1$，矛盾。此论证不要求伴随算子由代数对应实现。以下仍设 $h^{2,0}=1$。

### 2.2 等号与核叶层

若 $\ell^n=\sqrt{de}$，$a\ne0$ 且这一层作用为零，则行列式上界取等号，所有奇异值都等于 $\sqrt{de}$，故 $|a|=\sqrt{de}$。对全纯二形式直接计算

$$
\left\|q^*i^*\omega-\frac{a}{d}p^*\omega\right\|_u^2
=\left(e-\frac{|a|^2}{d}\right)\|\omega\|_h^2 .
$$

$u$ 可用 Kähler 形式的半正拉回表示，且在 $p$ 为局部同构的稠密开集上正定。全纯二形式的这个半范数为零蕴含该形式恒为零。于是 $q$ 的一般纤维经 $p$ 映出的曲线族覆盖 $X$，并在一般点切于 $\ker\omega$。

反过来，若有这样的覆盖曲线族，先在参数空间中取一般二维截面，使总族仍支配 $X$，再消解并作 Stein 分解，得到 $u_0:U\to X$ 泛有限、$\pi:U\to B_0$ 一般纤维为光滑几何连通射影曲线。缩小曲面 $B_0$ 后，$u_0^*\omega$ 与每个垂直切向量收缩均为零，故它是 $\pi^*\Omega^2_{B_0}$ 的截面。因 $\pi_*\mathcal O_U=\mathcal O_{B_0}$，可写为 $\pi^*\eta$，其中 $\eta$ 是非零有理二形式。充足性保证 $u_0^{-1}S$ 有支配 $B_0$ 的分量 $D_0$。其上 $\pi^*\eta$ 非零，迫使 $u_0|_{D_0}$ 支配 $S$。取 $U\times_{B_0}D_0$ 的支配分量并消解，两投影给出 $p,q$，且

$$
q^*i^*\omega=p^*\omega,\qquad a=d=e.
$$

因此，存在取到 $|a|=\sqrt{de}$ 的对应，当且仅当核方向有覆盖代数曲线族。此处只刻画最大绝对值的情形。

### 2.3 同一开子群上，一个有限商能分辨多大的对应

固定 $X,S,k,\ell,n$。记 $K=k(X)$，$F=k(S)$。存在一个可在选定候选之前固定的连续有限商 $\chi_n:G_F\twoheadrightarrow Q_n$，具有下列性质。设同一个开子群 $H=G_{k(Y)}\subset G_K$ 上的两个几何来源同态 $\varphi_j:H\to G_F$ 在 $G_k$ 上相容，给出作用 $A_j$、标量 $a_j$ 与次数 $d,e_j$。则

$$
\chi_n\varphi_1=\chi_n\varphi_2
\quad\Longrightarrow\quad
A_1\equiv A_2\pmod{\ell^n}\ \text{于 }M.
$$

在此前提下，

$$
\begin{aligned}
a_1\ne a_2 &\ \Longrightarrow\ 
  \ell^n\le\sqrt{de_1}+\sqrt{de_2},\\
a_1=0,\ a_2\ne0 &\ \Longrightarrow\ 
  \ell^{2n}\le de_2 .
\end{aligned}
$$

**证明。** 取有限群 $D_\ell(X)[\ell^n]$ 的一组生成元。将它们限制到 $\bar k(S)$，用 Kummer 同构写成 $H^2(G_{\bar k(S)},\mu_{\ell^n})$ 的类。每个类选一个连续二余循环。因系数有限、定义域紧，每个余循环都经几何群某有限商的两个变量分解。几何群闭嵌入 $G_F$，故存在开正规子群 $U_n\triangleleft G_F$，其与几何群的交包含于这些有限商所有核的交。取 $Q_n=G_F/U_n$。

在 $H\cap G_{\bar k(X)}$ 上，两个拉回的余循环逐项相同。若有额外常数，对其他几何分支作同一共轭变换，因 $U_n$ 正规，同余仍成立。对同一源作几何转移并相加，由 (1) 得所需同余。在 $A_1-A_2$ 上应用引理 1 和行列式论证，利用范数的三角不等式得到第一界。若 $a_1=0$，则 $A_1|_T=0$，故只需第二个算子的上界。$\square$

所以对于指定的 $de_j$ 上界，预先固定一个合适的有限商，就能阻止同一 $H$ 上出现模该商相同却一零一非零的配对。这里仍须知道上同调类及开子群上的转移。命题没有把非零性化为读取抽象有限群的阶，也没有声称对不同 $H$ 的两个映射可以直接比较。

**可进一步只保留一列兼容的类。** 在 $M$ 中固定非零本原向量 $v_0$。令 $R$ 为保持 $M$ 的有理 Hodge 自同态所成的环。由引理 1 对 $M_{\mathbb Q}\simeq T$ 的证明，任一非零元在有理数上可逆。故求值映射 $R\to M,\ u\mapsto u(v_0)$ 是有限秩自由阿贝尔群之间的单射。令 $b$ 为余核中各有限阶元素的阶的最小公倍数，无挠时取 $b=1$。由 Smith 标准形，对任意 $\ell$，只要在 $M/\ell^{n+v_\ell(b)}M$ 中知道 $A(v_0)$，就能唯一确定 $A$ 在 $R/\ell^nR$ 中的像。因此上面的构造也可只用这一个较高层的几何 Brauer 类。除有限多个素数外，无须增加层数。求出 $R$ 本身可能很难，故这项简化主要说明理论上所需类的数量。

## 3. 选择一个能检出泛纤维非零作用的好点

式 (3) 给出精度，实际计算 $M$ 仍可能需要知道几何 Néron–Severi 群。下面给出只用有限域点数和代数循环交数的方法。

把 $(X,S,h)$ 降到有限生成的特征零域 $k_0\subset\mathbb C$，铺开为整的有限型 $\mathbb Z$-概形 $\mathcal B$ 上的光滑射影族，通有点的剩余域为 $k_0$。缩小基底，使其在特征零上有 $h^{2,0}=1$，并保持几何整性。记 $b_2=\dim H^2(X,\mathbb Q)$。

**引理 3.** 在 $\mathcal B$ 任一非空开集内可选一个有限域点 $v:\operatorname{Spec}\mathbb F_Q\to\mathcal B$。令 $F$ 为 $X_v$ 的 $Q$ 次幂 Frobenius 态射。在未扭转的 $H^2_{\mathrm{et}}(X_{\bar v},\mathbb Q_\ell)$ 上，$F^*$ 有一特征值 $\lambda$ 满足

- $\lambda/Q$ 不是单位根。
- 对每个 $f\ge1$，$\lambda^f$ 都是 $(F^*)^f$ 的单重特征值。

这里 $\ell$ 可事先指定，只须避开剩余特征。点的定义域可以是其像点剩余域的有限扩张。

**证明。** 先取给定开集的特征零纤维上一个数域值点，记数域为 $K_0$，对应三维簇为 $X_0$。该点在排除有限多个素位后有整延拓。以下只对数域使用 Chebotarev。

**第一步，找到代数单值群内的余特征。** 令

$$
V=H^2_{\mathrm{et}}(X_{0,\bar K_0},\mathbb Q_\ell(1)),\qquad
G=\overline{\rho(G_{K_0})}^{\,\mathrm{Zar}}\subset\mathrm{GL}(V).
$$

取 $w\mid\ell$，$E=K_{0,w}$ 是 $\mathbb Q_\ell$ 的有限扩张。由 [Faltings，《p-Adic Hodge Theory》，III，定理 4.1](https://websites.umich.edu/~bhattb/almost_purity_2011/Faltings_-_p-adic-Hodge-theory.pdf)，有 $G_E$ 等变的半线性分解

$$
\mathbb C_\ell\otimes_{\mathbb Q_\ell} V
\simeq
\bigoplus_{j=0}^2
 H^{2-j}(X_{0,E},\Omega^j)\otimes_E\mathbb C_\ell(1-j).
$$

两个端点的维数均为一，因为 $h^{2,0}=h^{0,2}=1$。比较在这里用的是局部域 $E$ 上的光滑真簇，无需 $w$ 处好约化。不能把任意子域 $k\subset\mathbb C$ 直接当作这样的局部域。

在 $\mathbb C_\ell(t)$ 型分量上以 $z^t$ 作用，得到余特征 $\mu$。下面说明 $\mu$ 落在 $G_{\mathbb C_\ell}$ 内。由 [Chevalley 的线稳定子定理，Milne《Algebraic Groups》定理 4.27 及 4.14](https://www.jmilne.org/math/Books/iAG2017.pdf#page=106)，$G$ 是 $\mathrm{GL}(V)$ 某个有理表示中一条直线的稳定子。特征零下 $\mathrm{GL}(V)$ 的有理表示完全可约，可把这个表示嵌入 $V,V^\vee$ 的有限个混合张量幂的直和。这里未对 $G$ 假设完全可约性。

那条直线扩标量后是 $G_E$ 稳定的半线性直线。若它在两个异权的一维坐标上投影均非零，就会得到 $\mathbb C_\ell(t)\simeq\mathbb C_\ell(t')$，$t\ne t'$，与 [Tate，《p-Divisible Groups》，§3 定理 2](https://www.math.purdue.edu/~tongliu/teaching/598/p-divisible.pdf) 矛盾。因此该线只落在一个权上，必被 $\mu$ 保持。这就证明了所需包含关系。

**第二步，把单重性保留到所有有限扩域。** 取

$$
m_0=\operatorname{lcm}\{r\ge1:\varphi(r)\le b_2^2\},
$$

其中 $\varphi$ 为 Euler 函数。由素因子分解可得 $\varphi(r)^2\ge r/2$，所以该最小公倍数只涉及有限多个整数。条件「$g^{m_0}$ 至少有一个单重且异于 $1$ 的特征值」在 $G$ 上是 Zariski 开条件。具体地，把特征多项式的根有序排列，坏集由有限个闭条件组成，即每个根要么为 $1$，要么等于某个其他位置的根。有序根到系数空间是有限态射，坏集的像闭。这个开集非空，因为 $\mu(z)$ 的特征值为 $z,1,\ldots,1,z^{-1}$，取 $z$ 非单位根即可。

Galois 像 Zariski 稠密，故与该开集相交。其原像是非空、共轭稳定的 profinite 开集，包含某个有限商中一个共轭类的完整原像。由 [Chebotarev 密度定理，Milne《Class Field Theory》定理 3.23](https://jmilne.org/math/CourseNotes/CFT.pdf#page=173)，可取避开所有已排除素位及 $\ell$ 的几何 Frobenius 落在其中。

扭转一次后，几何 Frobenius 的根是 $\lambda_i/Q$。由 [Deligne，《La conjecture de Weil I》，定理 (1.6)](https://www.numdam.org/item/PMIHES_1974__43__273_0/)，未扭转的各次特征多项式在 $\mathbb Z[T]$ 中。每个 $\lambda_i/Q$ 的次数至多 $b_2$，任意两根之比的次数至多 $b_2^2$。若它们之一为单位根，其阶必整除 $m_0$。因此选中的根 $\lambda/Q$ 不是单位根，且 $\lambda$ 与其他任何根之比都不是单位根。任意正幂后均保持单重。$\square$

**选点时如何核查。** 数域点处的 Betti 数可由 Hodge 数求出。对有限域纤维，记 $B_{\rm tot}=\sum_j b_j$。点数公式给出
$\exp(\sum_{n\ge1}\#X_v(\mathbb F_{Q^n})t^n/n)$
的有理表达式，分子次数为奇次 Betti 数之和，分母次数为偶次 Betti 数之和。由权重分离没有约分。前 $B_{\rm tot}$ 个点数已唯一确定该有理函数，因为两个候选交叉相乘后的差次数至多 $B_{\rm tot}$。按权重拆出各次特征多项式，检验上述单位根条件即可。引理 3 保证枚举好点能终止，不提供最小好素数的估计。

## 4. 一条 Frobenius 特征线给出的交数公式

令 $Z=(q,p)_*[Y]$，维数为三，视作 $S\times X$ 上的余维二循环。也允许任意整系数三维循环 $Z$。把 $Z$ 通过一个离散赋值环特化到引理 3 选定的 $v$ 上，得到 $Z_v$，允许它定义在 $\mathbb F_{Q^f}$ 上。下一节会证明可以这样作。记

$$
W_v=(i_v\times\mathrm{id})_*Z_v,\qquad
P(T)=\prod_{j=0}^6\det(T-F^*\mid H^j_{\mathrm{et}}(X_{\bar v},\mathbb Q_\ell)).
$$

$P$ 使用所有次数的上同调，均不扭转。由权重分离，$\lambda$ 在 $P$ 中仍为单根。设 $E_\lambda=\mathbb Q(\lambda)$，$\mathcal O_\lambda$ 为其整数环，写

$$
\frac{P(T)}{T-\lambda}=\sum_{j=0}^{B_{\rm tot}-1} c_jT^j,\qquad
N_j=\deg\bigl(W_v\cdot\Gamma_{F^j}\bigr),\qquad
\Gamma_{F^j}=(\mathrm{id},F^j)_*[X_v].
$$

所有交数均在几何纤维上取，$j=0$ 时图就是对角线。定义

$$
\Theta_v(Z_v)=\frac{\sum_j c_jN_j}{P'(\lambda)}\in E_\lambda .
\tag{4}
$$

**定理 4.** 对上述特化，$\Theta_v(Z_v)$ 是泛纤维 $A_Z|_T$ 的一个特征值，因而是代数整数，并有

$$
A_Z\omega\ne0\quad\Longleftrightarrow\quad \Theta_v(Z_v)\ne0.
\tag{5}
$$

当 $Z=(q,p)_*[Y]$ 时，对任何 $\ell^n>\sqrt{de}$，还有完全有限的检验

$$
 A_Z\omega\ne0
 \quad\Longleftrightarrow\quad
 \sum_j c_j N_j\notin \ell^n P'(\lambda)\mathcal O_\lambda .
\tag{6}
$$

**证明。** 采用对应从第一因子拉回、向第二因子推出的约定。令 $A_v=(W_v)_*$。由 Künneth 与 Poincaré 对偶，

$$
N_j=\sum_{r=0}^6(-1)^r\operatorname{Tr}\big((F^*)^j A_v\mid H^r\big).
\tag{7}
$$

为核对符号，把 $W_v$ 的类拆成 $u\otimes z$，其中 $u$ 次数为 $6-r$，$z$ 次数为 $r$，略去扭转。该项给出的算子是 $x\mapsto(\int_X x\,u)z$。其在 (7) 右边的贡献为 $(-1)^r\int_X (F^*)^jz\,u=\int_X u\,(F^*)^jz$，正是沿正向图的拉回积分。关于以 Frobenius 多项式分离上同调次数的方法，见 [Katz–Messing，定理 2(1)，第 76–77 页](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=83)。

取一个 $E_\lambda\hookrightarrow\overline{\mathbb Q}_\ell$。多项式

$$
\Pi_\lambda(T)=\frac{P(T)}{(T-\lambda)P'(\lambda)}
$$

在 $\lambda$ 处值为 $1$，并按足够的重数消去其余广义特征空间。因此 $\Pi_\lambda(F^*)$ 正是到 $\lambda$ 特征线的投影。$A_v$ 与 $(F^*)^f$ 交换，由引理 3 该线在取 $f$ 次幂后仍单独分离，所以 $A_v$ 保持这条线。它未必与 $F^*$ 交换。式 (7) 给出 $\Theta_v(Z_v)$ 正是 $A_v$ 在此线上的标量，因为该线在偶数次 $H^2$ 内。

现在把这条线放回泛纤维。扭转一次后，$Q_h$ 是 Galois 不变配对，几何除子类在某个有限扩域上定义。因此这条线上任意向量都与特殊纤维的全部除子类正交。事实上对每个除子类取固定它的某个 Frobenius 幂，配对就等于自身乘 $(\lambda/Q)^s\ne1$。泛纤维的除子类特化为特殊纤维除子类，$h$ 也随之特化。所以经光滑真基变换，此线位于泛纤维的 $T\otimes\overline{\mathbb Q}_\ell$ 内，尽管特化时 Picard 数可以增加。用到的只是这一个包含关系。

循环类与特化相容，故该标量是泛纤维 $A_Z|_T$ 的特征值。引理 1 给出 (5)。这里并未把 $\Theta_v(Z_v)$ 与指定复嵌入下的 $a$ 直接等同。由于 $A_Z$ 保持满格 $T\cap B$，特征值为代数整数。若 $Z$ 来自 $p,q$，由 (2) 它的每个复共轭的绝对值均至多 $\sqrt{de}$。非零代数整数的所有复共轭不可能都小于 $1$，否则其绝对范数是介于 $0$ 与 $1$ 之间的整数。应用于 $\Theta_v(Z_v)/\ell^n$ 即得 (6)。$\square$

**共轭性与下降。** 还可以精确说明 $\Theta_v(Z_v)$ 和 $a$ 的关系。对每个 $g\in\mathbb Q[t]$，$g(A_Z)$ 保持 $T$，在全纯线上按 $g(a)$ 作用。由引理 1 的同一证明，

$$
g(a)=0\quad\Longleftrightarrow\quad g(A_Z|_T)=0.
$$

故 $A_Z|_T$ 的最小多项式恰为 $a$ 在 $\mathbb Q$ 上的不可约最小多项式，$\Theta_v(Z_v)$ 与 $a$ 代数共轭。其次数整除 $\dim T$。特别地，若 $p,q$ 定义在 $k$ 上，函数域迹给出 $H^0(X,\Omega^2_{X/k})$ 上的 $k$-线性自同态，所以 $a\in k\cap\overline{\mathbb Q}$。当 $k\cap\overline{\mathbb Q}=\mathbb Q$ 时，$a\in\mathbb Z$ 且 $A|_M=a\,\mathrm{id}$。此时在式 (3) 中只需取任意一个**精确阶**为 $\ell^n$ 的可除 Brauer 类作检验。

还有一个对提升有用的必要条件。若特殊循环的检验值来自同一个特征零几何对应，则 $\mathbb Q(\Theta_v)$ 必能嵌入每一个可用好点 $v'$ 的 $\mathbb Q(\lambda_{v'})$。这是因为这个对应也可在 $v'$ 处特化，所得检验值与原来的检验值都与 $a$ 共轭。第 6.2 节给出该条件失败的实例。

**实际需要的模数。** $c_j\in\mathcal O_\lambda$。记 $s_\ell=v_\ell(|\operatorname{Norm}_{E_\lambda/\mathbb Q}P'(\lambda)|)$。式 (6) 只需知道各 $N_j\bmod\ell^{n+s_\ell}$。理由是可在 $\mathcal O_\lambda\otimes\mathbb Z_\ell$ 中判定代数整数 $\Theta_v$ 是否属于 $\ell^n$ 倍整数环，而 $\ell^{s_\ell}$ 在这个半局部环内属于 $P'(\lambda)$ 生成的理想。须检验 $\ell$ 上方的全部素理想，单取其中一个可能漏掉非零值。对不整除该固定范数的素数，$s_\ell=0$。

**交数的计算。** 图与循环可能有过剩相交。可以在 $\overline{\mathbb F}_Q$ 上移动到适当相交再用 Tor 公式，见 [Stacks，移动引理 0B1U](https://stacks.math.columbia.edu/tag/0B1U) 和 [交数公式 0B08](https://stacks.math.columbia.edu/tag/0B08)。也可以对 $W_v$ 的每个整分量 $C$ 直接算
$\chi(\mathcal O_C\otimes^{\mathbf L}_{\mathcal O_{X_v\times X_v}}\mathcal O_{\Gamma_{F^j}})$。
由 Riemann–Roch，两个 Chern 特征的首项分别是两循环的类，余维之和恰为环境维数，故 Euler 示性数就是交数。这样只涉及有限个相干层运算，不需要把交点假设为横截的有理点。

## 5. 哪些特殊循环能给出特征零对应

### 5.1 固定一个好点，保留支配基底的分支

在 $\mathcal S\times_{\mathcal B}\mathcal X$ 上固定相对 Segre 嵌入。对一个三次 Hilbert 多项式 $\Phi$，记相对 Hilbert 概形为 $\mathcal H_\Phi$。它在 $\mathcal B$ 上射影，见 [Grothendieck 的表示定理，Nitsure 定理 5.1，取商层的源为结构层](https://arxiv.org/pdf/math/0504590)。把支配 $\mathcal B$ 的不可约分支称为水平分支。只取闭子概形的三维基本循环，计入各分量的一般重数。

**特化的依据。** 给定特征零上的循环，可把各整分量放入各自的相对 Hilbert 概形，在需要同时特化时取这些参数空间的纤维积。对应参数点的闭包因真性而满射到 $\mathcal B$。在指定的 $v$ 上取闭点，可用一个离散赋值环连接该参数点与此闭点，见 [Stacks，引理 28.5.10](https://stacks.math.columbia.edu/tag/01OU)。故总能在所选好点特化基本循环，无须 $Y$ 自身在该点有好约化。

这里说明定理 4 所需的相容性。把万有平坦族拉回这个离散赋值环。环境为环上的光滑射影概形，正则且有充足线丛。族的结构层有有限局部自由分解，平坦性保证分解限制到两纤维仍正合。每个纤维上，结构层的 $\operatorname{ch}_2$ 等于三维基本循环的类，这是 [Fulton《Intersection Theory》定理 18.3 及推论 18.3.2](https://link.springer.com/chapter/10.1007/978-1-4612-1700-8_19) 的首项公式。Chern 类相容，加上 [光滑真基变换，Stacks 引理 59.94.4](https://stacks.math.columbia.edu/tag/0GKD)，给出所需的有理 $\ell$ 进循环类相容性。杯积、拉回及对偶配对亦相容，因此对应算子相容。除子类同理，必要时先扩张赋值使除子有定义。离散赋值环自身的剩余域未必有限，但特殊参数闭点定义在有限域上，几何上同调在代数闭域扩张下不变。几何 Néron–Severi 群亦不变，可由 Picard 概形的连通分支看出。

**推论 5.** 每个水平分支只需在固定的 $v$ 上任选一个闭点计算 (4)，就能判定这个分支的几何泛纤维上是否有使 $A_Z\omega\ne0$ 的成员。

**证明。** 该分支的通有点可特化到选定的任一闭点。它的剩余域有限生成于 $k_0$，可嵌入 $\mathbb C$ 并延拓原嵌入。由 (5)，通有点作用非零当且仅当所选闭点通过检验。再取此分支上任意给定的复参数点，其像在 $\mathcal B$ 的通有点上方。像点的闭包仍满射到 $\mathcal B$，在 $v$ 上取该闭包内的另一个闭点。原参数点与分支通有点都能特化到这一点，对两者各用一次 (5) 即可。$\square$

此结论判定几何存在性。对固定的算术域 $k$，一个几何分量未必逐个定义在 $k$ 上，其共轭和还可能在全纯二形式上相消。若要求具体 $G_k$ 上的转移，应对实际下降的完整循环重新使用 (3) 或 (4)。

### 5.2 给定 Segre 次数界后，怎样选可以反推的好点

对于 $S\times X$ 上的三维整循环 $Z$，以两因子上 $i^*h,h$ 的外积线丛计算 Segre 次数。记 $D_Z$ 为这个次数。在 $Z$ 的消解上设 $u=p^*h$，$w=q^*i^*h$。若它支配两因子，则

$$
\begin{aligned}
D_Z&=\int_Y(u+w)^3=\nu(d+3e)+3\int_Y u^2 w,\\
\left(\int_Y u^2w\right)^2
&\ge\left(\int_Yu^3\right)\left(\int_Yu w^2\right)
=\nu^2de.
\end{aligned}
$$

第二行对极化 $u+\delta b$ 用 Hodge 指数不等式再取极限即可。因 $d+3e\ge 2\sqrt{3de}$，有

$$
\|A_Z|_T\|_{\mathrm{op}}
\le \sqrt{de}\le \frac{D_Z}{(3+2\sqrt3)\nu}.
\tag{8}
$$

对任意有效三维循环，按重数应用三角不等式，仍有最左与最右两项之间的界。非支配分量在 $T$ 上作用为零。

**定理 6.** 给定正整数 $D$，可在 $\mathcal B$ 的某个非空开集内选满足引理 3 的点 $v_D$，使下列两件事等价。

1. $S_{\mathbb C}\times X_{\mathbb C}$ 上有 Segre 次数至多 $D$ 的三维整子簇 $Z$，且 $A_Z\omega\ne0$。
2. $S_{\bar v_D}\times X_{\bar v_D}$ 上有 Segre 次数至多 $D$ 的三维整子簇 $Z_0$，且 $\Theta_{v_D}(Z_0)\ne0$。

两边均可换成相同次数范围的有效三维循环。判定只需有限个 Hilbert 分支上的交数，统一取 $\ell^n>D/((3+2\sqrt3)\nu)$ 即可使用 (6)。

**证明。第一步，构造有限的 Hilbert 多项式列表。** 在固定 $\mathbb P^N$ 中，设 $Z$ 是任一代数闭域上的三维整子簇，次数至多 $D$。所有含 $Z$ 的 $D$ 次齐次方程共同定义一个闭子概形，其三维基本循环恰为 $[Z]$。以下把一般重数这一点也核实。

对 $x\notin Z$，从避开 $x$ 与 $Z$ 所张锥的一个一般 $\mathbb P^{N-5}$ 投影到 $\mathbb P^4$。锥的维数至多四，故可这样选。投影在 $Z$ 上有限，因为拉回的超平面线丛充足。像为次数至多 $D$ 的整超曲面，且不经过 $x$ 的像。取其方程拉回，再乘以在 $x$ 不消失的适次式，便得到所需的 $D$ 次方程。故公共零点集就是 $Z$。

再取 $x\in Z$ 的光滑点。令中心避开所有连结 $x$ 与 $Z\setminus\{x\}$ 的直线的并的闭包，该闭包含有嵌入切空间 $\mathbb T_xZ$。投影在 $x$ 处切映射单射，且该点的纤维仅含这一点，并且约化。有限映射到其像在该点附近是同构，因为有限代数在此纤维由 $1$ 生成，应用 Nakayama 引理即可。故像超曲面在投影点光滑。拉回的切超平面是中心与 $\mathbb T_x Z$ 张成的超平面。中心在非空开集中变化，这些超平面稠密遍历包含 $\mathbb T_x Z$ 的超平面族，故所得微分张成余法空间。补足至 $D$ 次时取在 $x$ 不消失的因子即可。由 Nakayama 引理，这些方程在光滑点生成 $Z$ 的理想，给出一般重数一。低维嵌入成分不改变三维循环。

因此只需考虑至多 $\binom{N+D}{D}$ 个 $D$ 次方程的参数族。这是有限型族，Hilbert 多项式仅有有限多种。也可直接在参数空间各不可约分支的函数域上算 Gröbner 基，去掉分母和首项系数消失处后首项理想不变，再对剩余真闭集递归。由 Noether 归纳终止。保留三次且首项系数不超过 $D/6$ 的多项式。为使参数化的子概形包含在相应的 $S\times X$ 中，计算这份列表时一开始就加上环境 $S\times X$ 的方程。与环境作概形交不会改变上述光滑点处的理想和三维基本循环。

**第二步，避开竖直分支。** 对列表中每个 $\Phi$，从 $\mathcal B$ 删去 $\mathcal H_\Phi$ 中所有不支配基底的不可约分支的像。这些是有限多个真闭集，由射影性保证像闭。剩余开集非空，在其中用引理 3 选 $v_D$。于是这批 Hilbert 概形在 $v_D$ 上的每个几何闭点都有水平来源。

**第三步，比较两边。** 若特征零存在所求整子簇，第一步给出的子概形可特化，基本循环仍有效且次数不变，(5) 保证特殊循环的检验值非零。因 (4) 线性，至少一个整分量检验值非零。反过来，在特殊纤维对 $Z_0$ 使用第一步。相应的参数点定义在某有限扩域上，并在水平分支内。取该分支的通有点，用 (5) 反推非零。通有点的几何基本循环至少有一个非零整分量，次数至多 $D$。依引理 1，它支配两个因子。最后用推论 5、(8) 和定理 4 的范数论证，即得有限检验和统一精度。$\square$

对于用有限方程有效给出的铺开模型，上述检验可按有限型参数空间的分支分解、闭像消元、有限域点数与交数计算实行。Hilbert 概形的实际规模可能很大。若只需固定次数范围的几何结论，甚至可先列出所有水平分支，再对每支在同一好点取一个闭点，无需为此排除全部竖直分支。排除竖直分支的用处是允许从特殊纤维上新找到的循环反推存在性。

## 6. 两个可以逐项核对的例子

### 6.1 严格精度界可以取到等号

取椭圆曲线 $E:y^2=x^3-x$，$B_0=E^2$，$X=B_0\times\mathbb P^1$，定义在 $\mathbb Q$ 上。用平面三次曲线的齐次坐标 $[X_j:Y_j:Z_j]$。在 $B_0$ 上取外积线丛 $\mathcal O_E(1)\boxtimes\mathcal O_E(1)$ 的两个截面

$$
s_0=Y_1Y_2,\qquad s_1=(Y_1-Z_1)(Y_2-Z_2).
$$

取 $S$ 为这支铅笔的图闭包。它是相应 Segre 嵌入的超平面截面，$\rho:S\to B_0$ 是在十八个几何基点的吹起。因为 $Y=0$ 和 $Y=Z$ 在 $E$ 上各截出三个互不相交的单点，两截面的零集在基点横截。这在模 $5$ 后仍成立。取

$$
Y=S\times\mathbb P^1,\qquad
p=\rho\times([u:v]\mapsto[u^d:v^d]),\qquad
q=\operatorname{pr}_S.
$$

此时 $e=d$，且 $A=d\,\operatorname{pr}_{B_0}^*\rho_*i^*$。除去因子 $d$，这是到 $\operatorname{pr}_{B_0}^*H^*(B_0)$ 的投影，因为 $i^*\operatorname{pr}_{B_0}^*=\rho^*$ 且 $\rho_*\rho^*=1$。故 $A|_T=d$。特别是 $d=\ell^n$ 时，$a=d\ne0$，而式 (3) 中该层的作用为零。这验证了严格不等号的必要性。

模 $5$ 时 $\#E(\mathbb F_5)=8$，$H^1(E)$ 的两个根是 $-1\pm2\mathrm i$。$H^2(X)$ 中取 $\lambda=-3+4\mathrm i$，它是 $(-1-2\mathrm i)^2$，在所有正幂下保持单重。$P$ 的全部 32 个根按重数列为

$$
\{r_1r_2s:r_1,r_2\in\{1,-1+2\mathrm i,-1-2\mathrm i,5\},\quad s\in\{1,5\}\}.
$$

令 $t_0=2,\ t_1=-2,\ t_j=-2t_{j-1}-5t_{j-2}$。由投影描述及 (7)，

$$
N_j=d(1+5^j-t_j)^2,\qquad 0\le j\le31 .
$$

其中 $N_0=0$，前六项除以 $d$ 为 $0,64,1024,10816,409600,10291264$。将上述 32 个根和交数代入 (4)，得到 $\sum_jc_jN_j=dP'(\lambda)$。例如 $d=3$ 时，在 $\mathbb Z[\mathrm i]/7$ 内逐项计算得

$$
P'(\lambda)=6+2\mathrm i,\qquad
\sum_jc_jN_j=4+6\mathrm i,\qquad
\Theta_v=3.
$$

这一例也说明只看对角交数 $N_0$ 会漏掉非零作用。

### 6.2 特殊纤维上一条非零的可分三次对应无法提升

把上例椭圆曲线改为 $E:y^2=x^3+x+1$，保持 $X=E^2\times\mathbb P^1$ 和相同的铅笔构造。模 $5$ 和模 $7$ 都是好约化，因为 $x^3+x+1$ 与 $x^3+x$ 的判别式分别为 $-31,-4$，在这两个剩余特征下均不消失。直接枚举得

| 剩余特征 $r$ | $\#E(\mathbb F_r)$ | $t_r=r+1-\#E(\mathbb F_r)$ | $t_r^2-4r$ |
|---|---:|---:|---:|
| $5$ | $9$ | $-3$ | $-11$ |
| $7$ | $5$ | $3$ | $-19$ |

令 $\gamma_r,\bar\gamma_r$ 为 $T^2-t_rT+r$ 的两根。两处都可取 $\lambda_r=\gamma_r^2$。事实上 $H^2(X)$ 上的根是 $\gamma_r^2,\bar\gamma_r^2$ 和五个 $r$。若 $\gamma_r^2/r$ 是单位根，它与其倒数的和 $t_r^2/r-2$ 必为有理整数，与表中数值矛盾。两根之比 $\gamma_r^2/\bar\gamma_r^2=(\gamma_r^2/r)^2$ 也不是单位根。又因 $t_r\ne0$，

$$
\mathbb Q(\lambda_5)=\mathbb Q(\sqrt{-11}),\qquad
\mathbb Q(\lambda_7)=\mathbb Q(\sqrt{-19}).
$$

在模 $5$ 的椭圆曲线上，按群法取同源 $u=1+F_E$，其中 $F_E$ 是五次幂 Frobenius。$u$ 的微分为恒等。在 $H^1(E)$ 上，由加法态射的 Künneth 分解，$u^*=1+F_E^*$。故其次数为 $(1+\gamma_5)(1+\bar\gamma_5)=3$。取

$$
Y_5=S_5\times\mathbb P^1,\qquad
q_5=\operatorname{pr}_{S_5},\qquad
p_5=\big((u\times\mathrm{id}_E)\circ\rho_5\big)\times\mathrm{id}_{\mathbb P^1}.
$$

$p_5$ 为泛 étale 的三次映射。令 $Z_5=(q_5,p_5)_*[Y_5]$。在 $\lambda_5$ 线上，上例中的 $\rho_{5,*}\rho_5^*$ 给出恒等，第一椭圆曲线因子的 $u_*$ 给出

$$
\Theta_5(Z_5)=\frac{3}{1+\gamma_5}=1+\bar\gamma_5\ne0.
$$

它生成 $\mathbb Q(\sqrt{-11})$。若同一 $(X,S)$ 的特征零几何对应能特化到这个循环，甚至只要它在这一特征线上有相同的作用，第 4 节的共轭性就要求 $\mathbb Q(\sqrt{-11})$ 嵌入 $\mathbb Q(\sqrt{-19})$，不可能。任意非零整数倍也有同一障碍。这个例子排除的是指定特殊作用的提升。这里的 $X$ 本身有非零的特征零对应，第 6.1 节的投影构造仍然有效。

## 7. 还缺哪一步

对给定 $p,q$，式 (3) 与式 (6) 都能排除「当前精度太低」的疑问。对给定 $D$，定理 6 把搜寻和提升放进同一个有限范围。其量词是**先给 $D$，再选 $v_D$**。如果在一个任取的特殊纤维上找到高次数的非零循环，它仍可能完全处于竖直分支。要从这里推出一般的存在结论，还需要在某个受控次数内构造非零对应，或证明一个已找到的特殊循环有水平来源。
