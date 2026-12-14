# 从双有理 Hom 到三维 Lefschetz 标准猜想

*研究手稿。引理 2 的几何附加条件、各例与探索附录的论证在下文展开。引用的文献用于核对基础定理。*

以下固定有限生成域 $k/\mathbf Q$、嵌入 $k\subset\mathbf C$ 和其中的代数闭包 $\bar k$。设 $X/k$ 是光滑射影几何整三维簇，$i:S\hookrightarrow X$ 是定义在 $k$ 上的光滑几何整超平面截面。记

$$
K=k(X),\qquad F=k(S),\qquad v=\operatorname{ord}_S,\qquad
h=[S],\qquad L(\alpha)=h\cup\alpha .
$$

有理系数的 $B(X)$ 在这里仅剩 $L:H^2(X)\to H^4(X)$ 的逆是否由余维二代数对应给出。次数零由点类处理，次数一的逆的 Künneth 张量是除子型 Hodge 类，可用 Lefschetz $(1,1)$ 定理。下文在 Betti 实现中证明，代数对应的结论由比较同构传到每个 $\ell$ 进实现。若给定的是有限个代数对应的 $\mathbf Q_\ell$ 线性组合实现逆，则在 Betti 有理基下，求组合系数是一个有理线性方程组。它有 $\mathbf Q_\ell$ 解就有有理解。对应按作用方向书写。几何子簇 $Z\subset X\times S$ 的两投影为 $p,q$，用它作从 $S$ 到 $X$ 的对应时，作用是 $p_*q^*$。

## 1. 主判据

设 $G_M$ 为域 $M$ 的绝对 Galois 群，$\pi_K:G_K\to G_k$、$\pi_F:G_F\to G_k$ 为限制到常数的映射。记 $K_g=K\bar k$、$F_g=F\bar k$，下标 $g$ 表示扩充常数。令

$$
U_\ell(V)=T_\ell\operatorname{Br}(V_{\bar k})\otimes_{\mathbf Z_\ell}\mathbf Q_\ell .
$$

在第 2 节给出的解释下，$U_\ell(X)$ 是几何函数域上的非分歧二阶上同调，$s_v:U_\ell(X)\to U_\ell(S)$ 为特化。对开子群 $H\subset G_K$ 和满足 $\pi_F\varphi=\pi_K|_H$ 的连续开同态 $\varphi:H\to G_F$，写

$$
H_g=H\cap G_{K_g},\qquad
A_\ell=\operatorname{Cor}_{H_g}^{G_{K_g}}\circ(\varphi|_{H_g})^*,
\qquad M_\ell=A_\ell s_v .
$$

这里 $A_\ell:U_\ell(S)\to U_\ell(X)$。**余限制在几何群之间取。**

**定理 1.** 若 $h^{2,0}(X)=1$，固定任意一个素数 $\ell$，下列条件等价。

1. $B(X)$ 成立。
2. 存在 $A\in\mathrm{CH}^2(S_{\mathbf C}\times X_{\mathbf C})_{\mathbf Q}$，使得 $A_*:H^{2,0}(S)\to H^{2,0}(X)$ 非零。
3. 存在 $(H,\varphi)$ 使 $A_\ell\ne0$。
4. 存在 $(H,\varphi)$ 使 $M_\ell\ne0$。
5. 存在 $(H,\varphi)$ 使 $\operatorname{Tr}(M_\ell)\ne0$。
6. 存在同一对 $(H,\varphi)$ 和同一个整数 $m>0$，对每个素数 $\ell$ 都有 $M_\ell=m\,\mathrm{id}_{U_\ell(X)}$。还可要求 $\pi_K(H)=G_k$ 且 $\varphi$ 满射。

这里的量词很重要。对固定的一对 $(H,\varphi)$，第 3 条不推出第 4 条，第 4 条也不推出第 5 条。第 8 节给出同一个三维簇上的两个例子。若第 4 条对固定一对成立，则它对所有 $\ell$ 成立，并且每个 $M_\ell$ 都可逆。

**不限制 $h^{2,0}$ 时**，第 1 条与第 6 条仍等价。第 2 条中的非零可换为满射，第 3 条可换为若干对的像生成 $U_\ell(X)$，第 4 条可换为可逆。若 $U_\ell(X)=0$，第 6 条只要求存在这样的覆盖与同态，存在性见第 5 节取零循环的情形。一般情形的剩余障碍见第 6 节。

前五条的基础是 Charles 的曲面判据与双有理 Hom 定理。第六条中把有理线性组合变成一对满射数据，需要额外的几何构造。下文还会把覆盖选成光滑的有限平坦覆盖，几何单值群为全对称群。**这些结论未给出对任意 $X$ 构造非零作用的无条件方法。**

## 2. 特化的定义域与系数

### 2.1 只在非分歧部分特化

令 $n=\ell^r$。对光滑射影几何整 $V$，Kummer 序列与 Brauer 纯性给出

$$
\begin{aligned}
U_n^{\mathrm{fin}}(V)
&:=\operatorname{Br}(V_{\bar k})[n]\\
&=\bigcap_{w}\ker\!\left[
H^2(G_{\bar k(V)},\mu_n)\xrightarrow{\partial_w}
H^1(G_{\kappa(w)},\mathbf Z/n)\right].
\end{aligned}
$$

$w$ 可取 $V_{\bar k}$ 的所有余维一点，也可取函数域上平凡于 $\bar k$ 的所有除子赋值。前者由纯性，后者还用到真性。参见 [Colliot-Thélène–Skorobogatov，推论 3.7.3、命题 5.2.2](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf) 与 [Česnavičius，定理 1.2](https://arxiv.org/pdf/1711.06456)。

在 $K_g$ 上用 $S_{\bar k}$ 所给的赋值 $\bar v$。固定向可分闭包的一次延拓，记几何分解群、惯性群为 $D_{\bar v},I_{\bar v}$。有

$$
1\longrightarrow I_{\bar v}\longrightarrow D_{\bar v}
\longrightarrow G_{F_g}\longrightarrow1.
$$

在对应的 Hensel 离散赋值域上，由 [Witt 正合列，Colliot-Thélène–Skorobogatov 定理 3.6.2](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf#page=90)，非分歧项恰为膨胀的像，且膨胀单射。因此对 $\partial_{\bar v}\alpha=0$ 可定义

$$
s_v(\alpha)=\operatorname{Inf}^{-1}\!\left(\alpha|_{D_{\bar v}}\right).
$$

也可直接把来自 $X_{\bar k}$ 的 Brauer 类拉回 $\mathcal O_{X_{\bar k},\eta_{S_{\bar k}}}$，再拉到剩余域。此法显示，若 $\alpha$ 来自 $X_{\bar k}$，所得类来自 $S_{\bar k}$，且特化等于 $i^*$。两种描述相容，改变延拓造成的内共轭无影响。这里没有选取 $G_{F_g}\to D_{\bar v}$ 的截面。对任意有分歧的二阶类，不能直接写出上述逆膨胀。常见的 $\partial_{\bar v}(\{-t\}\cup\alpha)$ 在有分歧部分一般依赖一致化元 $t$。

### 2.2 Tate 模与有限层

对 $r$ 取逆极限，Brauer 群上的转移为乘 $\ell$，得到

$$
0\longrightarrow \mathrm{NS}(V_{\bar k})\otimes\mathbf Z_\ell
\longrightarrow H^2_{\mathrm{et}}(V_{\bar k},\mathbf Z_\ell(1))
\longrightarrow T_\ell\operatorname{Br}(V_{\bar k})\longrightarrow0 .
$$

右端是自由 $\mathbf Z_\ell$ 模。这里先在有限系数下取非分歧条件，再取极限，最后反转 $\ell$，避免混用不同的函数域连续上同调定义。Betti 比较给出

$$
U_\ell(V)\simeq
\left(H^2(V(\mathbf C),\mathbf Q)/\mathrm{NS}(V_{\mathbf C})_{\mathbf Q}\right)
\otimes_{\mathbf Q}\mathbf Q_\ell(1)
$$

作为向量空间，且与代数对应相容。式中比较依赖已选嵌入。记 $B_\ell^0(V)$ 为 $\operatorname{Br}(V_{\bar k})\{\ell\}$ 的最大可除子群。依据 [Colliot-Thélène–Skorobogatov，命题 4.2.6 及式 (4.2)–(4.6)](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf#page=108)，

$$
\begin{aligned}
B_\ell^0(V)[\ell^r]&\simeq
T_\ell\operatorname{Br}(V_{\bar k})/\ell^r,\\
\operatorname{Br}(V_{\bar k})\{\ell\}/B_\ell^0(V)
&\simeq H^3_{\mathrm{et}}(V_{\bar k},\mathbf Z_\ell(1))_{\mathrm{tors}} .
\end{aligned}
$$

所以对固定 $(H,\varphi)$，$M_\ell\ne0$ 当且仅当有某个 $r$ 及某个 $\alpha\in B_\ell^0(X)[\ell^r]$ 在同一有限层上的像非零。若 $\ell^t$ 杀掉上式的有限商，可把输入条件写成

$$
\alpha\in\ell^t\operatorname{Br}(X_{\bar k})[\ell^{r+t}].
$$

这只用两个有限层。若第 6 条成立，一切 $\ell\nmid m$ 都可取 $r=1$。指定一个坏素数后不能先验指定 $r=1$。这里简化的是对给定同态的检验，并未把连续开同态的存在化为一个有限群方程。

## 3. 由开同态得到代数对应

### 3.1 常数与 Hom 方向

固定相容的闭包，写 $E=(K^{\mathrm{sep}})^H$、$k_E=E\cap\bar k$。则 $E/K$ 有限可分，未要求正规，且

$$
\pi_K(H)=G_{k_E},\qquad
H=G_E,\qquad H_g=G_{E\bar k},\qquad
[G_{K_g}:H_g]=[E:Kk_E].
$$

等式来自 Galois 对应和常数域的线性无交。$\varphi$ 的像落在 $\pi_F^{-1}(G_{k_E})=G_{Fk_E}$，对这个新的目标仍是开同态。现在 $E/k_E$、$Fk_E/k_E$ 都是正则函数域。对任意素数 $p$，$k_E$ 都是 sub-$p$-adic 域，可把一组超越基映到 $\mathbf Q_p$ 的一组代数独立元素，再嵌入 $\mathbf Q_p$ 的某个有限扩张。

[Mochizuki，《The Local Pro-p Anabelian Geometry of Curves》，定理 17.1，亦即导言定理 B](https://www.kurims.kyoto-u.ac.jp/~motizuki/The%20Local%20Pro-p%20Anabelian%20Geometry%20of%20Curves.pdf) 给出双射

$$
\operatorname{Emb}_{k_E}(Fk_E,E)
\xrightarrow{\ \sim\ }
\frac{\operatorname{Hom}^{\mathrm{open}}_{G_{k_E}}(G_E,G_{Fk_E})}
{\operatorname{Inn}(G_{F_g})}.
$$

因而箭头是 $F\hookrightarrow E$，几何上是支配有理映射 $Y\dashrightarrow S_{k_E}$。几何内共轭在系数 $\mu_n$ 的几何上同调中给出同一映射。只给出几何群同态、删掉算术底群，或者只给出 $H^2$ 上的线性映射，均未满足此定理的假设。

取 $X_{k_E}$ 在 $E$ 中的正规化，解消奇点和上述有理映射的不定点，得到光滑射影几何整 $Y/k_E$ 和两个态射

$$
X_{k_E}\xleftarrow{\ p\ }Y\xrightarrow{\ q\ } S_{k_E},
\qquad \deg p=[E:Kk_E],\qquad q\ \text{支配}.
$$

$q$ 的一般纤维维数为一。反过来这样的图式给出群同态。若 $Fk_E$ 在 $E$ 中相对代数闭，则 $G_E\to G_{Fk_E}$ 满射。一般情况下，像是相对代数闭包对应的开子群。

### 3.2 余限制与几何推前

在 $X_{\bar k}$ 上缩小到 $p$ 有限 étale 的稠密开集，有限 étale 迹在泛点处正是群上同调余限制，见 [Stacks，Tag 03SH](https://stacks.math.columbia.edu/tag/03SH)。具体地，把 $\beta\in\operatorname{Br}(S_{\bar k})[n]$ 提升至 $H^2(S_{\bar k},\mu_n)$，作 $p_*q^*$，再投到 Brauer 群。提升之差来自除子，推拉后仍来自除子。在泛点处，所得类等于 $\operatorname{Cor}(\varphi_g^*\beta)$。Brauer 群向函数域单射，故此法同时证明非分歧性与等式

$$
A_\ell=(p_*q^*)_{\mathrm{tr}},\qquad
M_\ell=(p_*q^*i^*)_{\mathrm{tr}}.
\tag{1}
$$

这里的下标表示在除去除子类的商上作用。全程无须 $E/K$ 正规。若把 $H$ 换成正规核 $N\triangleleft G_K$ 并限制 $\varphi$，由余限制传递性，新算子是旧算子的 $[H_g:N\cap G_{K_g}]$ 倍。因此有理非零性也可在正规开子群中检测。这样变换后不保证原同态的满射性或有限层非零性。

当 $k_E\ne k$ 时，式 (1) 所用的是由一次常数嵌入选出的几何分支。算子一般只要求 $G_{k_E}$ 等变。把所有几何分支相加得到的是共轭算子之和，可能相消。需要下降的对象会在第 4 节另行构造。

### 3.3 完整群与几何 pro-$\ell$ 商

对正则函数域 $M/k_0$ 记

$$
\Pi_{M/k_0}^{(\ell)}
=G_M/\ker\!\left(G_{M\bar k}\to G_{M\bar k}^{(\ell)}\right).
$$

它保留完整的 $G_{k_0}$，仅将几何核换成最大 pro-$\ell$ 商。[Corry–Pop，定理 1](https://www2.math.upenn.edu/~pop/Research/files-Res/Mz5.pdf) 表明，先在完整 $G_K$ 中选定 $H=G_E$ 后，可以把 Hom 条件换成

$$
\Pi_{E/k_E}^{(\ell)}\longrightarrow\Pi_{Fk_E/k_E}^{(\ell)}
\quad\text{在 }G_{k_E}\text{ 上连续、开，模几何内共轭}.
$$

这也可等价地写成从 $H$ 到上述目标的连续开同态，因为几何核上的映射自动经最大 pro-$\ell$ 商分解。所得域嵌入与完整版本相同。

就二阶计算而言，若 $G=G_{M\bar k}$，$P=G^{(\ell)}$，则

$$
H^2(P,\mu_{\ell^r})\xrightarrow{\ \mathrm{Inf}\ } H^2(G,\mu_{\ell^r})
$$

是同构。令 $N=\ker(G\to P)$。每个连续特征 $N\to\mathbf F_\ell$ 都经某个 $N/(N\cap U)$ 分解，其中 $U$ 正规开于 $G$，故其共轭轨道有限。若 $H^1(N,\mathbf F_\ell)\ne0$，一个非零向量的轨道生成有限维非零 $P$ 模，故存在非零不变向量。相应 $N$ 的指数 $\ell$ 子群正规于 $G$，会给出严格大于 $P$ 的 pro-$\ell$ 商，矛盾。于是 $H^1(N,\mu_{\ell^r})=0$，五项正合列给出单射。满射来自 [Merkurjev–Suslin，定理 11.5](https://doi.org/10.1070/IM1983v021n02ABEH001793)，几何域含全部单位根，选一个本原 $\ell^r$ 次单位根将 $\mu_{\ell^r}^{\otimes 2}$ 与 $\mu_{\ell^r}$ 识别后，二阶类由一次 Kummer 类的杯积生成。这里的余限制仍可经完整的 $H_g\subset G_{K_g}$ 计算。

要区分另一种限制。若一开始就要求 $H$ 来自固定 $\Pi_{K/k}^{(\ell)}$ 的开子群，则 $H_g$ 必须包含 $G_{K_g}\to G_{K_g}^{(\ell)}$ 的核。等价地，$E\bar k/K_g$ 的正规闭包的群必须是 $\ell$ 群。第 5 节中全对称单值群的覆盖在次数至少三时不满足该条件。故前一段的替换没有证明这种更强限制下的存在性。它也没有证明这种限制下不存在其他见证。

## 4. Hodge 判据、逆对应及下降

在本节省略复基变换。令

$$
T_V=\mathrm{NS}(V)_{\mathbf Q}^{\perp}\subset H^2(V,\mathbf Q),
\qquad b_V(u,w)=\int_V uw\,h_V^{\dim V-2},
\qquad h_X=h,\quad h_S=i^*h .
$$

Hodge 指数定理给出除子部分的非退化性。$T_V$ 是原始部分的 Hodge 子结构，与除去除子类的商自然同构。Lefschetz $(1,1)$ 定理和可极化性说明，$T_V$ 无非零纯 $(1,1)$ 型有理子对象或商。因此所有次数零的代数对应都尊重这两部分的分解。限制 $j=i^*|_{T_X}$ 为等距嵌入，因 $i_*i^*=L$。若 $h^{2,0}(X)=1$，则 $T_X$ 简单。事实上非零真分解的一个直和因子必无 $(2,0)$ 部分，因共轭也无 $(0,2)$ 部分。

若 $A:T_S\to T_X$ 由代数对应诱导，则其伴随为 $A^\dagger={}^{t}A\,L$。对若干这样的 $A_\nu$ 定义

$$
C=\sum_\nu A_\nu\,{}^tA_\nu\in\mathrm{CH}^2(X\times X)_{\mathbf Q},
\qquad R=C L .
$$

在 $T_X$ 上，$R=\sum_\nu A_\nu A_\nu^\dagger$。用 Weil 算子把原始相交配对化为正定 Hermite 配对，伴随不变，因为 Hodge 映射与 Weil 算子交换，两边皆为权二原始部分。于是

$$
\ker R=\bigcap_\nu\ker A_\nu^\dagger,\qquad
\operatorname{im}R=\sum_\nu\operatorname{im}A_\nu.
\tag{2}
$$

若右端为 $T_X$，取 $P\in\mathbf Q[t]$ 使 $P(R)R=1$ 于 $T_X$。设 $D_a$ 为除子类基，$G_{ab}=\int_X hD_aD_b$，则

$$
D=\sum_{a,b}(G^{-1})_{ab}D_a\times D_b,\qquad
\Lambda=D+(1-DL)P(R)C
\tag{3}
$$

给出 $L$ 的完整逆。因为 $DL$ 在 $H^2(X)$ 上恰是投到除子部分的投影，式 (3) 分别在两部分上验证即可。若 $T_X=0$ 直接取 $D$。这个证明只需要曲面对应的像生成超越商，因此一旦有这种生成性，换用 $X$ 上任何其他充足极化重作 (2)–(3)，也能得到相应的逆。

以上是 [Charles，《Remarks on the Lefschetz standard conjecture and hyperkähler varieties》，命题 8、推论 10、注 11](https://arxiv.org/pdf/1002.5011#page=6) 的曲面判据在此处的显式写法。若 $h^{2,0}=1$，任一非零 $A$ 已满射。任一非零 $A j$ 都是 $T_X$ 的 Hodge 自同构。这里没有假设 $\ell$ 进表示绝对不可约。对固定数据的非零性和秩与 $\ell$ 无关，因为式 (1) 在各素数处都来自同一个有理线性映射。

反过来，若 $B(X)$ 成立，取其逆对应 $\Lambda$。复数上定义的有限个循环可在 $\bar k$ 上的整有限型参数空间铺开，缩到光滑稠密开集后令各分量平坦，取一个 $\bar k$ 值点。常值光滑射影族中平坦循环的上同调类局部常值，故可保持逆对应作用。具体地可在 $\mathbf C$ 上比较同一几何连通参数空间中的原点与特化点。所得循环定义于某有限扩张。$L$ 在 $k$ 上定义，其逆在 $H^4\to H^2$ 上唯一。用 étale 比较可见每个共轭在这一次数上的作用相同，故对该逆对应作归一化 Galois 迹即得到 $k$ 上的有理对应。此处的唯一性是平均有效的原因。

令 $\pi_{S,\mathrm{tr}}$ 为在 $H^2(S)$ 上投到 $T_S$、在其他次数为零的代数对应。只需同调投影性质。构造时先用点类给出次数零与四投影，再用 $H^3(S)\to H^1(S)$ 的逆 Lefschetz 张量。它属于 $H^1(S)\otimes H^1(S)$ 中的有理 $(1,1)$ 部分，故有除子代表。两侧分别与 $L_S$ 复合给出一次及三次投影。由对角线减去这些投影以及相交矩阵给出的除子投影即得所求。其上同调作用规范，故也能在 $k$ 上取有理代表。

取正整数 $m$ 清除分母，得到 $k$ 上的整循环

$$
\Gamma=m\Lambda\,i_*\pi_{S,\mathrm{tr}},
\qquad
\Gamma_*j=m\,\mathrm{id}_{T_X}.
\tag{4}
$$

在 $T_S$ 上，$\Gamma_*=m j^\dagger$。其余上同调次数及除子部分作用全为零。若只要求第 4 条，分解 $\Gamma_{\bar k}$ 并取一个贡献非零的整分量即可。投影不支配 $X$ 的分量在 $X$ 的泛点消失，投影不支配 $S$ 的分量在解消后经曲线或点分解，不能传递全纯二形式。下一节将整个作用保存在一个几何整分量上。

## 5. 一个光滑覆盖就能承载整个超越作用

**几何引理 2.** 设 $V=X\times S$，$\dim X=3$、$\dim S=2$，暂时不要求 $S$ 是 $X$ 的超平面。固定很充足外积线丛 $\mathcal L=\mathcal L_X\boxtimes\mathcal L_S$，置 $u=c_1(\mathcal L)$。给定 $k$ 上任意整系数余维二循环 $\Gamma$，存在任意大的正整数 $N$ 和光滑射影几何整子簇 $Z\subset V$，使得

$$
[Z]=[\Gamma]+N u^2\quad\text{于 }\mathrm{CH}^2(V)_{\mathbf Q}.
\tag{5}
$$

可同时要求下列性质。

- $p:Z\to X$ 有限平坦，几何单值群为全对称群 $\mathfrak S_d$，$d=\deg p$。
- $q:Z\to S$ 支配，几何泛纤维为光滑整曲线。
- 若已给定光滑几何整超平面 $i:S\hookrightarrow X$，可令 $D=Z\times_X S\subset S\times S$ 光滑几何整，两投影均有限平坦，各自的几何单值群均为全对称群，且 $D$ 与对角线横截。

此处“任意大”只断言有无界的次数序列。以下从 [Kleiman，定理 (5.8)](https://www.numdam.org/item/PMIHES_1969__36__281_0.pdf) 所用的退化簇方法出发，另行证明有限性、连通性及单值群性质。

### 5.1 在 $K_0$ 中控制一次 Chern 类

写 $\Gamma=\sum n_a\Gamma_a$。对各分量取光滑射影解消 $\rho_a:\widetilde\Gamma_a\to V$。在 $K_0(V)=G_0(V)$ 中取

$$
\alpha=-\sum n_a(\rho_a)_![\mathcal O_{\widetilde\Gamma_a}]=[B]-[C].
$$

$\alpha$ 秩为零，行列式平凡，因为在余维至少二的闭集外平凡。Grothendieck–Riemann–Roch 的首个非零项给出 $\mathrm{ch}_2(\alpha)=-[\Gamma]$。取满射 $(\mathcal L^{-a})^{\oplus r}\twoheadrightarrow C$，核为 $C'$，并令 $E=B\oplus C'$。可将 $r$ 取至至少三。于是 $E$ 秩为 $r$，$E_t=E\otimes\mathcal L^t$ 满足

$$
\det E_t=\mathcal L^{r(t-a)},\qquad
c_2(E_t)=[\Gamma]+\binom r2(t-a)^2 u^2.
\tag{6}
$$

这里扭转项 $\alpha\otimes\mathcal L^t$ 的秩和一次 Chern 类都为零。取外积的原因是 $u^2$ 在 $H^2(S)\to H^2(X)$ 上仅经除子类分解。一般线丛的一次 Chern 类可能含 $H^1(X)\otimes H^1(S)$ 分量，其平方不能这样处理。

### 5.2 退化簇和有限平坦性

固定充分大的 $t$，取一般矩阵

$$
\sigma:\mathcal O_V^{r-1}\longrightarrow E_t,\qquad
Z=\{\operatorname{rank}\sigma\le r-2\}.
$$

下文只用有限阶射流的独立插值。对任意固定长度界，高扭转在该长度以内的零维子概形上同时满射求值。这可在有限个点 Hilbert 概形的普遍理想层上用相对 Serre 消灭证明。因此一般性条件均可在同一个有限维仿射参数空间中检验。$k$ 无限，有限个非空 Zariski 开集的交有 $k$ 值点。

在一点，秩至多 $r-3$ 的矩阵余维为六，超过 $\dim V=5$，故一般矩阵处处避开它。秩恰为 $r-2$ 的层光滑且余维二。在一个可逆的 $(r-2)$ 阶子式附近，行列变换把退化条件化成两个函数 $f_1=f_2=0$，它们的一阶、二阶射流可独立指定。由横截性，$Z$ 光滑且纯余维二。局部两方程正则列的关系给出全局正合列

$$
0\longrightarrow\mathcal O_V^{r-1}
\xrightarrow{\sigma} E_t
\longrightarrow\mathcal I_Z\otimes\det E_t\longrightarrow0 .
\tag{7}
$$

由 (7) 的二阶 Chern 特征即得 $[Z]=c_2(E_t)$，故有 (5)。非空性亦由 (6) 在 $\{x\}\times S$ 上的次数对大 $t$ 为正得到。

下面对投影到维数 $b=3$ 的底 $X$ 作维数计数。相同证明还适用于 $b=2$，纤维环境始终是一张光滑曲面。

- 在固定 $(x,s)$ 处，$Z$ 经过该点给两个条件，沿曲面方向的 $2\times2$ 导数矩阵奇异再给一个条件。称这种点为临界点。矩阵秩为零总共给六个条件，故一般情形不存在。
- 同一 $x$ 上的两个不同临界点给六个独立条件。变化的有序点对参数维数为 $b+4$，故一般 $\sigma$ 的此类点对维数至多 $b-2$。如果有正维纤维，其一条曲线上的任意两个不同光滑点都是临界点，产生至少二维的点对族。这与 $b-2\le1$ 矛盾。
- 在一阶导数秩一处，二阶导数沿一维核投到一维余核后为零再给一个独立条件。故这类非普通临界点维数至多 $b-2$。

以上界限由在截面参数空间上建立关联簇再用一般纤维维数定理得到。第二项证明投影拟有限，真性给出有限性。源光滑、底正则、维数相同，故由 [miracle flatness，Stacks Tag 00R4](https://stacks.math.columbia.edu/tag/00R4) 得有限平坦。每个分支除子的几何一般点上只有一个临界点，且纤维在那里长二。确切地说，用一个方程消掉一个纤维变量后，另一个方程沿剩下变量的一阶项消失，二阶项非零。因特征零，局部惯性在几何一般纤维上作用为一个换位。

### 5.3 连通性、满射与全对称群

令 $X'\to X_{\bar k}$ 是任意连通有限 étale 覆盖，$V'=X'\times S_{\bar k}$，$Z'=Z\times_X X'$。对 (7) 扭以 $(\det E_t)^{-1}$ 再拉回 $V'$。用同样的符号表示拉回后各丛。断言对充分大的同一个 $t$，有

$$
H^1(V',E_t\otimes(\det E_t)^{-1})=0,\qquad
H^2(V',(\det E_t)^{-1})=0 .
\tag{8}
$$

第一式中丛为固定丛 $E\otimes(\det E)^{-1}$ 扭 $\mathcal L^{-(r-1)t}$。沿原投影到 $X_{\bar k}$ 用相对 Serre 对偶和消灭，零次、一次高阶直像均为零。平坦基变换把这一结论同时传给全部 $X'$，再用 Leray 即得。第二式由行列式仍为充足线丛，以及 Serre 对偶和 Kodaira 消灭给出。故 $H^1(V',\mathcal I_{Z'})=0$，非空性与 $H^0(\mathcal O_{V'})=\bar k$ 给出 $H^0(\mathcal O_{Z'})=\bar k$。特别地 $Z$ 几何连通，光滑性给出几何整性。

对 $q$，先注意 (6) 在 $X\times\{s\}$ 上与一份充足类相交的次数为正，故 $q$ 支配。几何泛纤维在特征零下光滑。在该三维环境上限制 (7)，同样的负扭转消灭给出几何泛纤维连通，因而为整曲线。这可在原投影到 $S$ 上先作相对 Serre 消灭，故 $t$ 仍可统一选取。于是 $k(S)$ 在 $k(Z)$ 中相对代数闭，所给 $\varphi$ 满射。

最后在 $\bar k$ 上令 $G\subset\mathfrak S_d$ 为 $p$ 的正规闭包群，$J$ 为一切余维一惯性群生成的正规子群。正规闭包中 $J$ 的不动域对 $X_{\bar k}$ 处处余维一非分歧，故由 [分支纯性，Stacks Tag 0BMB](https://stacks.math.columbia.edu/tag/0BMB) 给出连通有限 étale 覆盖 $X'\to X_{\bar k}$。上一段保证 $Z'$ 连通且光滑，所以 $J$ 在几何泛纤维的 $d$ 个点上传递。由换位生成的传递置换群必是 $\mathfrak S_d$，可按换位的边画连通图验证。于是 $J=G=\mathfrak S_d$。

对 $S\times S$，由 Serre 消灭，全局截面限制到该子簇的映射在高扭转下满射。故可同时对其两投影使用 $b=2$ 的论证，(8) 中第二式在四维环境上也成立。还可要求对角线上的矩阵横截秩降一层。这样就得到引理中的全部附加条件。$\square$

**定理 1 的收尾。** 将 (5) 用于 (4)，按本章的作用约定必要时交换因子。外积平方在超越部为零，故一对由 $k(Z)$ 给出的数据同时实现全部 $\ell$ 上的 $m\,\mathrm{id}$。当 $h^{2,0}=1$ 时，$\dim T_X>0$，所以第 6 条依次推出第 5、4、3 条。由 (1) 及 Hodge 简单性，第 3 条推出第 2 条，再由 (2)–(3) 得第 1 条。去掉 $h^{2,0}$ 假设时，满射或像生成的版本直接由 (2)–(4) 得到。对无秩限制的第 2 条版本，满射到 $H^{2,0}(X)$ 说明像在 $T_X$ 中的商仅有 $(1,1)$ 型，从而该商为零。

特别地，**取 $\Gamma=0$** 也同时得到光滑几何整、有限平坦、全对称单值群和满射 $\varphi$，但 $A_\ell=0$。仅证明存在这些群与覆盖性质无法证明所需非零性。

## 6. 一个精确的数值等价障碍

本节允许任意 $h^{2,0}$。在有理 Betti 上同调中定义

$$
W=\sum_{A\in\mathrm{CH}^2(S\times X)_{\mathbf Q}} A_*T_S\ \subset\ T_X .
$$

这里允许在 $\mathbf C$ 上取循环。铺开后特化到 $\bar k$ 不改变其作用。取有限个 $A_\nu$ 已能生成 $W$。反过来，由 (1) 及第 4 节末的分量论证，$W\otimes\mathbf Q_\ell(1)$ 正是所有 $A_\ell$ 的像之和。允许有限次扩充常数对这个等式有用。

取式 (2) 中由这组 $A_\nu$ 形成的 $R$。$R|_{T_X}$ 自伴，故有理多项式可以在零特征值取零、所有非零特征值取一。比如令 $g(t)$ 为非零特征值部分的最小多项式，用 $1-g(t)/g(0)$ 即可。得到一个代数对应，在 $T_X$ 上作用为到 $W$ 的正交投影 $P$。用 $1-DL$ 两侧复合使其在除子部分为零。取

$$
Q=1-DL-P,\qquad
\Theta=\pi_{S,\mathrm{tr}}\,{}^t\Gamma_i\, Q
\ \in\ \mathrm{CH}^3(X\times S)_{\mathbf Q},
$$

其中 $\Gamma_i$ 是 $i:S\to X$ 的图。这里仅指定 $Q$ 在 $H^2(X)$ 上的作用，左端的曲面投影会消去其他次数。

**命题 3.** $\Theta$ 总数值等价于零。它同调等价于零当且仅当 $B(X)$ 成立。

事实上，$\Theta$ 唯一可能非零的上同调作用是 $H^2(X)\to T_S$，其在 $T_X$ 上为 $j(1-P)$。因 $j$ 单射，非零恰好对应 $W\ne T_X$。另一方面，对任意互补循环，按方向记成 $A:S\to X$，相交数为

$$
\deg(\Theta\cdot{}^t A)
=\operatorname{Tr}_{H^2(X)}(A\,\pi_{S,\mathrm{tr}}\,i^*Q)
=\operatorname{Tr}_{H^2(X)}(Q A\,\pi_{S,\mathrm{tr}}\,i^*)=0 .
$$

第一个等号是对应的迹公式，因只剩偶数次数故无负号。最后一步用 $A(T_S)\subset W$ 与 $QW=0$。由定理 1 的无秩限制版本，$W=T_X$ 恰等价于 $B(X)$。$\square$

有两个值得区分的推论。

- 若 $h^{2,0}(X)=1$，则固定且无需知道 $W$ 的循环 $\Theta_0=\pi_{S,\mathrm{tr}}\,{}^t\Gamma_i$ 同调非零。$B(X)$ 恰等价于 **$\Theta_0$ 数值非零**。因若 $B(X)$ 成立，(4) 与它的配对为 $m\dim T_X$。若 $B(X)$ 不成立，简单性迫使 $W=0$，上述迹计算即给出数值平凡性。
- 在任意秩下，$X\times S$ 上余维三的数值等价与同调等价一致，足以推出 $B(X)$。这里证明的更精确说法只用到 $\Theta$ 这一类。一般情形的 $P$ 依赖全部代数对应的像，尚不能据此宣称可以有效算出 $P$。

## 7. 把迹移到剩余曲面上

对引理 2 中的单个 $Z$，写 $D=Z\times_X S$，两投影为 $p_0,q_0:D\to S$。第一投影是 $p$ 的基变换。令 $A=p_*q^*$，则平坦交叉的基变换公式给出

$$
B_D:=(p_0)_*q_0^*=i^*A,\qquad
\operatorname{Tr}_{T_X}(A j)=\operatorname{Tr}_{T_S}(B_D)
=\deg\bigl(D\cdot{}^t\pi_{S,\mathrm{tr}}\bigr).
\tag{9}
$$

末式用 $\pi_{S,\mathrm{tr}}$ 在同调上对称。此处有一个直接的赋值解释。由于 $D$ 几何整、$p_0$ 可分且次数仍为 $d$，$v$ 在 $k(Z)$ 中只有一个延拓 $w$，$e(w/v)=1$，剩余域为 $k(D)$。又因 $q_0$ 支配，$w$ 在经 $q$ 嵌入的 $F$ 上平凡，$F$ 经取剩余得到 $q_0^*:F\hookrightarrow k(D)$。所以

$$
\varphi(I_w)=1,\qquad D_w/I_w=G_{k(D)}
\longrightarrow G_F
$$

是由 $q_0$ 诱导的开同态，目标上的选择差几何内共轭。在几何非分歧上同调中，(9) 的第一式就是对 $k(D)/F$ 的余限制与第二个嵌入的拉回的复合。这里 $k(D)/F$ 的余限制使用第一个嵌入。

若 $B(X)$ 成立，按 (4)–(5) 的选法得到更强的恒等式

$$
B_D|_{T_S}=m\,j j^\dagger
=m\,\mathrm{pr}_{j(T_X)} .
\tag{10}
$$

尤其 $i^*T_X$ 的正交投影在这种情形下可以由一个可延拓到 $X$ 的双有限曲面对应实现，允许整体整数倍。仅在 $S\times S$ 上找到一个作用非零的对应不能替代可延拓性。例如对角线总有非零作用。

还有一个能逐项核算的固定点公式。设 $a=i^*c_1(\mathcal L_X)$、$b=c_1(\mathcal L_S)$，$N$ 如 (5)。对上述特定构造，(4) 在 $T_S$ 之外的作用都为零，故迹公式与横截性给出

$$
\#(D_{\bar k}\cap\Delta_{S_{\bar k}})
=N\int_S(a+b)^2+m\,\dim_{\mathbf Q}T_X .
\tag{11}
$$

去掉 (4) 的贡献、只用零循环作 (5)，则最后一项变成零。任意随手取的对应可能在除子部分和奇数上同调上有额外迹，所以 (11) 的差值检验只适用于已控制这些部分的情形。无条件正确的检验是 (9)。

## 8. 三个需要实际区分的现象

### 8.1 $A_\ell\ne0$ 但 $A_\ell s_v=0$

取 $k=\mathbf Q$，令

$$
\begin{aligned}
B&=\{x^4+y^4+z^4+w^4=0\}\subset\mathbf P^3,\\
C&=\{c^4=a^4+b^4-(a+b)^4\}\subset\mathbf P^2,\quad d=a+b,\\
X&=B\times C,\qquad S=\{xb=ya\}\subset X .
\end{aligned}
$$

$B$ 是光滑四次 K3 曲面。右侧四次式为 $-2ab(2a^2+3ab+2b^2)$，四个根互异，所以 $C$ 光滑。$X$ 有 $h^{2,0}=1$ 且 $T_X=\operatorname{pr}_B^*T_B$。$S$ 是 Segre 嵌入的超平面截面。沿轴 $x=y=0$，$x,y$ 是 $B$ 的局部参数。离轴后，平面束 $[x:y]$ 的临界值满足 $x^4+y^4=0$，而 $[a:b]:C\to\mathbf P^1$ 的分歧值满足 $a^4+b^4=(a+b)^4$，两组无交。故 $S$ 光滑，由充足性还几何连通。

在 $S$ 上写 $(x,y)=(\lambda a,\lambda b)$。有两个态射到 $B$，

$$
p=[\lambda a:\lambda b:z:w],\qquad
q=[\lambda c:\lambda d:z:w].
$$

$c,d$ 不同时为零，且 $c^4+d^4=a^4+b^4$，故第二个公式处处有意义。它可在 $a\ne0$ 与 $b\ne0$ 两片分别以 $x/a$、$y/b$ 代入并粘合。$[a:b]$ 与 $[c:d]$ 都是无基点的一次线性系在平面四次曲线上的投影，次数四。于是 $p,q$ 都泛有限且次数四。

令 $\tau$ 为将 $c$ 换成 $-c$ 的对合，$\sigma$ 为 $B$ 上将 $x$ 换成 $-x$ 的对合。则 $p\tau=p$、$q\tau=\sigma q$。由四次曲面的留数形式，$\sigma$ 在 $H^{2,0}(B)$ 上作用为 $-1$，由简单性在 $T_B$ 上也是 $-1$。从而 $\sigma_*q_*p^*=q_*p^*$ 迫使 $q_*p^*=0$ 于 $T_B$。

现在取 $Y=S\times C$，两箭头为 $q\times\mathrm{id}_C:Y\to X$ 和 $Y\to S$ 的投影。所得 $A$ 是 $\operatorname{pr}_B^*q_*$，因 $q_*q^*=4$ 而在超越部非零。但 $A j$ 对应 $q_*p^*$，故为零。这里常数域就是 $k$，$\varphi$ 也已经满射。

### 8.2 $M_\ell$ 可逆但迹为零，且常数平均相消

仍用上一例，在 $k'=\mathbf Q(\sqrt{-1})$ 上取 $\rho$ 将 $x$ 换成 $\sqrt{-1}\,x$。改用 $(\rho p)\times\mathrm{id}_C:Y_{k'}\to X_{k'}$，并把 $k'(Y)$ 视为 $K$ 的有限扩张。对选定的一支，$M_\ell$ 对应 $4\rho_*$。由于 $\rho^2=\sigma$，它在 $T_B$ 上满足 $\rho_*^2=-1$。故它可逆，有理迹为零。另一个常数共轭给出 $4\rho_*^{-1}=-4\rho_*$。这说明第 3 节中的几何余限制不能任意替换成对常数共轭的求和。

### 8.3 原始有限 Brauer 群上的非零可能完全来自扭子

令 $E_1,E_2,E_3$ 为椭圆曲线，$\tau\in E_1[2]$ 为非零点，取

$$
B=(E_1\times E_2)/\langle(x,y)\mapsto(x+\tau,-y)\rangle ,
\qquad X=B\times E_3 .
$$

所有数据可在有限生成域上定义。$B$ 是第一型双椭圆曲面，$q(B)=1$、$p_g(B)=0$。投影到 $E_1/\langle\tau\rangle$ 有零截面，基本群为纤维格子与底格子的半直积，底群通过非平凡的符号作用在纤维格子上。阿贝尔化得到 $H_1(B,\mathbf Z)=\mathbf Z^2\oplus(\mathbf Z/2)^2$。因 $p_g=0$，$T_B=0$，由 Poincaré 对偶及第 2 节的正合列，$\operatorname{Br}(B_{\bar k})=(\mathbf Z/2)^2$。亦见 [Ferrari–Tirabassi–Vodrup，表 1](https://arxiv.org/pdf/1910.12537#page=1)。

此时 $h^{2,0}(X)=1$。取很充足 $\mathcal L_B$ 及一般光滑截面 $S\in|\mathcal L_B\boxtimes\mathcal O_{E_3}(3[0])|$，令 $p:S\to B$ 为次数三的泛有限投影。用 $S\times E_3$ 经 $p\times\mathrm{id}$ 到 $X$，另向 $S$ 投影。所得 $A$ 经 $B$ 的二阶上同调分解，故在有理超越部为零。另一方面，在 $\operatorname{pr}_B^*\operatorname{Br}(B_{\bar k})[2]$ 上，$A s_v$ 由余限制复合限制而成为乘三，因而非零。投影有截面，所用子群确实非零。这是对固定数据误用有限系数的反例。

## 9. 归结

对 $h^{2,0}=1$ 的三维簇，现在可以把未解决的部分精确地问成如下问题。

> 能否找到一对在算术底群上相容的开同态数据，使某个几何非分歧、处在最大可除子群中的有限阶 Brauer 类，经过特化、拉回与几何余限制后不消失？

也可以删去特化、直接从 $S$ 的可除 Brauer 部分出发。若坚持只在剩余曲面上计算，则需同时保证双有限对应可延拓，并使 (9) 的相交数非零。Hom 定理解决了已给同态的代数实现。引理 2 解决了将已给代数作用合为单个覆盖的问题。两者都还没有保证存在能产生所需非零作用的同态。这个缺口等价于第 6 节固定循环 $\Theta_0$ 的数值非平凡性。


---

## 探索附录 A　哪些 Galois 商的联合像看不到超越作用

本附录单独陈述几何假设和证明。主判据完全不依赖本附录。只讨论商群中两个箭头的**联合像**，不主张带源的同态、核、分歧标记或上同调作用相同。

### A.1 命题和量词

在引理 2 中固定 $X,S,\mathcal L,\Gamma$ 及第 5.1 节的固定丛 $E$。令 $t$ 充分大，在第 5.2 节矩阵空间中作一般选择。以下特意将函数域记为 $P$，以免与向量丛 $E$ 混淆。基变换到 $\bar k$ 后记

$$
K_0=\bar k(X),\quad F_0=\bar k(S),\quad P=\bar k(Z),\quad
G_{P}=H_g,\quad \varphi_g:G_P\twoheadrightarrow G_{F_0}.
$$

在 $K_0$ 的代数闭包中，通过 $p,q$ 分别放入 $P$ 及 $F_0^{\mathrm{sep}}$。令 $\Omega/K_0$ 为 $P/K_0$ 的正规闭包，$d=[P:K_0]\ge6$。由第 5 节，$\operatorname{Gal}(\Omega/K_0)=\mathfrak S_d$，$G_P$ 在此群中的像为点稳定子 $\mathfrak S_{d-1}$。

**命题 A（联合像）.** 在上述构造中可同时达到以下结论。

对**每个**有限 Galois 扩张 $L/K_0$，若 $\Omega\not\subset L$，则

$$
(\operatorname{res}_L,\varphi_g):
G_P\twoheadrightarrow\operatorname{Gal}(L/K_0)\times G_{F_0}.
\tag{A1}
$$

令 $\mathcal U$ 是所有这些 $L$ 的合成域。即使把 $\Omega$ 本身加入，也仍有

$$
(\operatorname{res}_{\Omega\mathcal U},\varphi_g):
G_P\twoheadrightarrow
\operatorname{Gal}(\Omega\mathcal U/P)\times G_{F_0}.
\tag{A2}
$$

特别地，第一因子取 $G_{K_0}$ 的最大可解逆极限商或任一最大 pro-$\ell$ 商，联合像均为直积。任意预先给定的有限商也可借增大 $d$ 使其阶小于 $d!$，因而落在 (A1) 的范围。结论对 $\Gamma=0$ 与任一给定的可代数实现的 $\Gamma$ 同时适用。两个不同覆盖的 $\Omega$ 和 $\mathcal U$ 通常不同。

### A.2 统一的几何输入

下面证明两条性质。

- 对 $X_{\bar k}$ 的每一个素除子 $T$，$p^*T$ 有一个重数为一且支配 $S_{\bar k}$ 的分量。
- 对每个连通有限 étale 覆盖 $X'\to X_{\bar k}$，$q$ 的几何泛纤维 $C$ 拉回到 $X'$ 后仍连通。

关键在于，同一个 $t$ 与同一个矩阵要对所有 $T,X'$ 有效。

**分歧除子。** 记 $V=X_{\bar k}\times S_{\bar k}$，$\iota:Z_{\bar k}\hookrightarrow V$，$\operatorname{pr}_1,\operatorname{pr}_2$ 为环境投影。写 $a=c_1(\mathcal L_X)$、$b=c_1(\mathcal L_S)$，仍用 $u=\operatorname{pr}_1^*a+\operatorname{pr}_2^*b$。令 $R$ 为 $\det(dp)$ 的零除子。局部用 $f_1,f_2$ 表示第 5.2 节的方程，$R$ 的方案方程为

$$
f_1=f_2=0,\qquad \det(d_S f)=0 .
$$

在 $\operatorname{rank}(d_S f)=1$ 的开层，这三条在一阶射流空间中独立，因为秩一矩阵是行列式超曲面的光滑点。秩零坏层与矩阵秩降至少二的坏层均已避开。普遍射流求值是满射的向量丛映射，故此关联簇光滑。特征零的一般光滑性说明一般矩阵对应的整个 $R$ 光滑。这里连二阶退化的点也包括在内，$R\to X$ 的像在那里可能奇异。

令 $\xi$ 为 $\mathbf P^{r-2}$ 的超平面类。把 $Z$ 看成 $V\times\mathbf P^{r-2}$ 中由 $\sigma$ 的核线定义的图。因秩至多降一，该图同构于 $Z$，并是 $E_t\boxtimes\mathcal O(1)$ 的正则零点簇。由伴随公式

$$
\mathcal O_Z(R)=\omega_Z\otimes p^*\omega_X^{-1}
=\left((\operatorname{pr}_2^*\omega_S\otimes\det E_t)
\boxtimes\mathcal O(1)\right)|_Z .
$$

对大 $t$ 右端充足。因此 $R$ 非空，且由 Kodaira 消灭与除子正合列连通。因其光滑，$R$ 为整除子。第 5.2 节的异点对估计说明 $R$ 到分支除子 $T_*=p(R)$ 泛度一，二阶估计说明泛分歧指数为二。因此

$$
p_*[R]=[T_*],\qquad p^*T_*=2R+R',
$$

其中 $R'$ 的每个分量均为重数一。的确，任何其他重数大于一的分量都必须是另一个分歧除子，而特征零下有限映射的分歧沿余维一由 $\det(dp)$ 检出。

**水平分量。** 记 $c=\binom r2$、$\lambda=r\binom r2+\binom r3$。由核线图的顶 Chern 类计算

$$
\begin{aligned}
\iota_*[Z]&=c_2(E_t),\qquad
\iota_*(\xi|_Z)=c_3(E_t),\\
\iota_*[R]&=(\operatorname{pr}_2^*K_S+c_1(E_t))c_2(E_t)+c_3(E_t)
=\lambda t^3u^3+O(t^2).
\end{aligned}
$$

第二个等号可由 $\sum_{i=0}^r c_i(E_t)\xi^{r-i}$ 乘 $\xi$ 后取 $\xi^{r-2}$ 项读出。$O(t^j)$ 表示固定有限维数值类空间里次数至多 $j$ 的多项式。因 $C$ 是 $q$ 的几何泛纤维，积分推前给出

$$
\begin{aligned}
[T_*]&=3\lambda t^3\left(\int_S b^2\right)a+O(t^2),\\
p_*[C]&=c t^2a^2+O(t),\\
R\cdot C&=\lambda t^3\int_X a^3+O(t^2).
\end{aligned}
$$

所以

$$
R'\cdot C
=3c\lambda t^5\left(\int_S b^2\right)\left(\int_X a^3\right)+O(t^4)>0 .
$$

正交数保证 $R'$ 至少有一个分量支配 $S$。注意在此处仅知道 $d>2$ 并不足以断言残余分量支配 $S$。

对 $T\ne T_*$，所有拉回分量都是重数一。还需同时保证 $T\cdot p_*[C]>0$。用 (6) 可精确写成 $p_*[C]=c(t-a_0)^2a^2+\delta$，其中 $a_0$ 是第 5.1 节满射所用整数，$\delta$ 固定。由 Hodge 指数定理，$D\mapsto aD$ 是数值除子空间到数值曲线空间的同构。因此可写 $\delta=aD$。一旦 $c(t-a_0)^2a+D$ 充足，它与 $a$ 之积对所有非零有效除子均严格为正。由此得到第一条性质，没有对无限多个 $T$ 取一般开集的交。

**几何泛纤维的拉回。** 在 $X_{F_0^{\mathrm{sep}}}$ 上限制 (7) 并扭以行列式的逆。中间项是固定丛 $B$ 扭以 $\mathcal L_X^{-(r-1)t}$，忽略来自基点的一维向量空间。取子丛嵌入与商丛的再嵌入

$$
0\to B\to(\mathcal L_X^m)^{\oplus u_0}\to B'\to0,\qquad
B'\hookrightarrow(\mathcal L_X^{m'})^{\oplus u_1}.
$$

它们可由对偶丛高扭的全局生成给出。若 $(r-1)t>\max(m,m')$，在每个连通有限 étale $X'$ 的拉回上，商丛负扭后的 $H^0$ 为零，中间线丛负扭后的 $H^1$ 由 Kodaira 消灭为零。于是原中间项的 $H^1$ 一律为零。行列式逆的 $H^2$ 也一律为零。由 (7) 的限制得到 $C\times_X X'$ 连通。它是光滑曲线的有限 étale 覆盖，故还整。此处先将 $X'$ 变基到 $F_0^{\mathrm{sep}}$，几何连通性由 $\bar k$ 代数闭保证。

### A.3 从水平分量到所有避开正规闭包的商

$\mathfrak S_{d-1}$ 是 $\mathfrak S_d$ 的极大子群，因此 $P/K_0$ 无真中间域。若 $\Omega\not\subset L$，由 $L/K_0$ 正规得到 $P\cap L=K_0$，故 $P,L$ 线性无交。令

$$
I=PL\cap PF_0^{\mathrm{sep}} .
$$

这两个扩张均为 $P$ 的 Galois 扩张，故 $I/P$ 有限 Galois。利用 $\operatorname{Gal}(PL/P)\simeq\operatorname{Gal}(L/K_0)$，相应正规子群给出 Galois 子扩张 $L_0/K_0$，且 $I=PL_0$。

任取 $X_{\bar k}$ 的素除子 $T$，选取 A.2 中的重数一水平分量 $W$。$W$ 的赋值在 $F_0$ 上平凡，因此 $PF_0^{\mathrm{sep}}/P$ 在 $W$ 非分歧。具体地，任意有限可分 $F'/F_0$ 沿 $F_0\to\mathcal O_{Z,W}$ 基变换都是有限 étale 代数。另一方面 $e(W/T)=1$。分歧指数的乘法性给出 $L_0/K_0$ 在 $T$ 非分歧。正规性使一次延拓的验证已足够。由分支纯性，$L_0$ 给出 $X_{\bar k}$ 的连通有限 étale 覆盖。

$C$ 的函数域正是 $PF_0^{\mathrm{sep}}$。若 $L_0\ne K_0$，由于 $L_0\subset PF_0^{\mathrm{sep}}$，上述覆盖拉回到 $C$ 后在泛点分裂，违背 A.2 的整性。故 $I=P$。线性无交说明 $\ker\varphi_g=G_{PF_0^{\mathrm{sep}}}$ 映满 $\operatorname{Gal}(L/K_0)$。再用 $\varphi_g$ 满射即得 (A1)。

### A.4 加入正规闭包本身

若两个有限 Galois 扩张 $L_1,L_2$ 都不含 $\Omega$，它们的合成也不含 $\Omega$。否则 $\operatorname{Gal}(L_1L_2/K_0)$ 有给定的 $\mathfrak S_d$ 商。到两个因子的投影核互相交换，它们在 $\mathfrak S_d$ 中的像是互相交换的正规子群。对 $d\ge6$，非平凡正规子群都包含 $\mathfrak A_d$，所以至少一个像平凡，迫使一个 $L_i$ 已含 $\Omega$。因此定义 $\mathcal U$ 的各个有限扩张构成有向系。

可在此系中只取含符号二次域 $\Omega^{\mathfrak A_d}$ 的 $L$。于是 $\Omega\cap L$ 恰为该二次域。令 $Q_L=\operatorname{Gal}(L/K_0)$，则

$$
N_L:=\operatorname{Gal}(\Omega L/P)
=\mathfrak S_{d-1}\times_{\mathbf Z/2}Q_L .
$$

令 $M_L$ 为 $\ker\varphi_g$ 在 $N_L$ 中的像。它正规，由 (A1) 映满 $Q_L$，故投到 $\mathfrak S_{d-1}$ 的像是含奇置换的正规子群，只能是整个 $\mathfrak S_{d-1}$。令 $J=\mathfrak A_{d-1}\times\{1\}$，则 $[M_L,J]\subset M_L\cap J$，且其第一投影是 $[\mathfrak S_{d-1},\mathfrak A_{d-1}]=\mathfrak A_{d-1}$。从而 $J\subset M_L$。由 $N_L/J=Q_L$ 得 $M_L=N_L$。取逆极限，用紧性保证像闭，即得 (A2)。$\square$

**边界。** 判据中的非零性由图式在二阶上同调上的具体作用决定。即使把所有可解几何商和目标完整几何群放在一起，只记录联合像也会丢失这种信息。以上结论没有把两个不同的开子群规范地认同，更没有断言给出实际同态和完整惯性标记后仍不能恢复相应对应。


### A.5 两个次数独立增大时的一致性

[双次数构造](degrees.md) 用八个可变线丛补齐两种次数。这里证明命题 A 对这种变化也成立，阈值不依赖两种次数的比值。保持 $V=X_{\bar k}\times S_{\bar k}$、$a,b$ 的含义，令

$$
\mathcal F=B_0\oplus
\bigoplus_{i=1}^{8}
(\mathcal L_X^{m_i}\boxtimes\mathcal L_S^{n_i}),\qquad
|m_i-m|\le c_0\sqrt m,\qquad |n_i-n|\le c_0\sqrt n .
$$

$B_0$ 取自预先固定的有限张向量丛表，均满足第 5.2 节所需的有界射流满射条件，$c_0$ 为固定常数。$m,n$ 是两个大整数，分别对应双次数构造中的 $u,v$。这里用 $\mathcal F$ 替代 $E_t$，取 $\operatorname{rank}\mathcal F-1$ 个一般截面。对充分大的 $m,n$，新加线丛也满足同样的射流条件。行列式乘 $\operatorname{pr}_2^*\omega_S$ 充足，因为固定因子只需扭转一个固定的高次外积，其余非负外积全局生成。

先核对连通性的统一性。$\mathcal F\otimes(\det\mathcal F)^{-1}$ 的各项均为有限张固定丛中的一项扭以负外积。来自 $B_0$ 的项，两个负指数的绝对值是全部八项的指数之和。来自第 $i$ 个线丛的项，则是去掉第 $i$ 项后的七项之和。它们在两方向上一律趋向无穷。于是沿 $S$ 的零次、一次直像消失仍由相对 Serre 对偶和消灭保证。在 $q$ 的几何泛纤维的环境 $X_{F_0^{\mathrm{sep}}}$ 上，A.2 中固定丛的两次嵌入只需为有限张表各作一次。于是 (8) 和 A.2 的所有有限 étale 拉回的连通性仍一致成立。

以下 $O$ 在相应数值类空间中取任一固定范数，写 $\epsilon=m^{-1/2}+n^{-1/2}$。沿两轴分别限制 Whitney 公式，得

$$
\begin{aligned}
d&=28n^2\int_S b^2+O(n^{3/2}),\\
p_*[C]&=28m^2a^2+O(m^{3/2}),\\
R\cdot C&=280m^3\int_X a^3+O(m^{5/2}).
\end{aligned}
$$

常数 $28=\binom82$，$280=8\binom82+\binom83$。最后一行用了 A.2 的核线图公式。由 $a\cdot{}-:N^1(X)_{\mathbf R}\to N_1(X)_{\mathbf R}$ 的逆连续可知，$p_*[C]/(28m^2)$ 可写成 $a$ 乘以一个趋于 $a$ 的类。因充足锥开，对所有充分大的 $m$，它在每个有效非零除子上都严格为正。

再计算 $[T_*]=p_*[R]$，要从

$$
(\operatorname{pr}_2^*K_S+c_1(\mathcal F))c_2(\mathcal F)+c_3(\mathcal F)
$$

取沿 $S$ 积分的部分。含三个可变一次类的项，在所有 $m_i=m,n_i=n$ 时合为 $280(m\operatorname{pr}_1^*a+n\operatorname{pr}_2^*b)^3$。沿 $S$ 积分只取其中一份 $X$ 类、两份 $S$ 类。因此改回实际指数时，误差为 $O(mn^2\epsilon)$，没有 $m^3$ 或 $m^2n$ 的误差混入。含固定正次数类的其余项最多有两个可变一次类，积分后至多含一个 $m_i$，故其量级为 $O(n^2+mn)$。于是

$$
\begin{aligned}
[T_*]&=840mn^2\left(\int_S b^2\right)a+O(mn^2\epsilon),\\
R'\cdot C
&=840\cdot28\,m^3n^2
\left(\int_X a^3\right)\left(\int_S b^2\right)
+O(m^3n^2\epsilon)>0 .
\end{aligned}
$$

这里 $2R\cdot C=O(m^3)$ 已被误差吸收。只需 $m,n$ 各自超过同一个阈值，无须规定增长路径。至此 A.2 的两个输入都成立，A.3 与 A.4 原样适用。

因此，在双次数构造中，若三条覆盖的正规闭包 $\Omega_-,\Omega_0,\Omega_+$ 联合线性无交，令 $L_*=\Omega_-\Omega_0\Omega_+$，则对三者各自的 $P_j=\bar k(Y_j)$ 都有

$$
G_{P_j}\twoheadrightarrow
\operatorname{Gal}(L_*/P_j)\times G_{F_0}
$$

作为限制和各自 $\varphi_{j,g}$ 的联合映射。另两个正规闭包的合成不含当前正规闭包，故这是 (A2) 的直接推论。三个联合像都达到各自允许的最大值，超越作用却仍分别为负、零、正三个指定的标量。

