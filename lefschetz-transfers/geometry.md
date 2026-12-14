# 没有带二形式的曲面商时，怎样构造并计量非零迹

*研究手稿。下文的数值极小性是本文推导的候选结论，附完整论证，尚未经同行审阅。*

## 1　结论和适用范围

在复数域上取光滑四次曲面 $T\subset\mathbf P^3$，要求 $\operatorname{Pic}(T)=\mathbf Zh$，其中 $h=\mathcal O_T(1)$。可取很一般的四次曲面。设 $M=T^{[2]}$ 是长度二的 Hilbert 概形，$A$ 为 $h$ 诱导的 Hilbert–Chow 除子类，$2\epsilon$ 为非约化子概形的例外除子。记

$$
L=A-\epsilon,\qquad H=NA-\epsilon,\qquad N\ge2.
$$

用一个一般的非退化交替形式 $\lambda$ 在 $\mathbf C^4$ 上定义三维簇 $X\subset M$。一对不同点 $\{u,v\}$ 属于 $X$ 当且仅当 $\lambda(u,v)=0$，再取闭包。等价地，$X$ 是张成直线给出的 Grassmann 映射下一个一般 Plücker 超平面的原像。以下在 $X$ 上沿用同样的除子记号。

取任意光滑 $S_m\in|mH|$，$m\ge1$，嵌入记为 $i$。对应从第二因子拉入，推到第一因子。记 $\delta_H$ 为双支配整四维子簇 $Z\subset X\times X$ 中，使 $Z^*(H\cup\omega)\ne0$ 的最小一般纤维 $H$ 次数。记 $\gamma_m$ 为双支配整三维子簇 $\Gamma\subset X\times S_m$ 中，使 $\Gamma^*i^*\omega\ne0$ 的最小第一投影次数。这里 $0\ne\omega\in H^{2,0}(X)$。若改用从光滑射影整三维簇出发的泛有限占优态射 $p:Y\to X$ 及占优有理映射 $q:Y\dashrightarrow S_m$ 定义 $\gamma_m$，所得极小值相同。取联合像会把迹和次数同时除以联合映射的泛次数，反向则解消联合像。

**命题 G。** 对上述 $X$ 有 $K_X=L$ 充足，$h^{2,0}(X)=1$，而且不存在从 $X$ 到几何亏格为正的光滑射影曲面的占优有理映射。尽管如此，对每个 $m\ge1$ 和每个上述 $S_m$，存在光滑射影整三维簇 $Y_m$ 和占优态射 $p:Y_m\to X$、$q:Y_m\to S_m$，满足

$$
\deg p=2m(4N-1),\qquad
\operatorname{Tr}_{p}q^*i^*\omega=m(4N-2)\omega.
\tag{G1}
$$

最低曲线次数和高次截面的最低覆盖次数为

$$
\delta_H=8N-2,\qquad
\gamma_m=(8N-2)m\quad(m\gg_N 1).
\tag{G2}
$$

特别地，$N=2$ 时，$\delta_H=14$，显式覆盖的迹为 $6m$ 倍。令 $D_0=8N-2$。第 6 节给出足够界 $m\ge D_0^2+D_0-2$，因而 $N=2$ 时对每个 $m\ge208$ 和每个光滑 $S_m$ 都有 $\gamma_m=14m$。另给出不使用三次方程描述的独立界 $m\ge264$。没有断言这些起点最优。

**已知结果与本文计算。** [Beauville，§6、定理 3 和命题 6](https://math.univ-cotedazur.fr/u/beauvill/pubs/jdg.pdf#page=11) 给出 $M$ 的全纯辛几何。[Charles–Markman，定理 1.1](https://www.math.ens.psl.eu/~charles/Lef_Markman.pdf#page=2) 包含 $M$ 的标准猜想。取极化 $L$，弱 Lefschetz 及其对偶把环境的 $H^2$ 和 $H^6$ 分别同 $X$ 的 $H^2$ 和 $H^4$ 联系起来，且 $j_*j^*=L\cup-$，其中 $j:X\hookrightarrow M$。因此 $j^*(L_M^2)^{-1}j_*$ 给出 $L_X$ 的代数逆。这个例子的 $B(X)$ 早已有证明。下文研究具体的函数域图、迹系数、最低次数和达到最低次数的曲线。这里沿用 [Voisin，式 (2)、命题 1.1](https://webusers.imj-prg.fr/~claire.voisin/Articlesweb/triangle12sept.pdf#page=2) 讨论的曲面对应方向。由曲面给出满射这一判据可参照 [Charles，推论 10、注 11](https://www.math.ens.psl.eu/~charles/Lef_cmh_3.pdf#page=7)。未对优先权作判断。

## 2　从标记一个点得到泛有限覆盖

令 $\rho:\widetilde M=\operatorname{Bl}_{\Delta}(T\times T)\to T\times T$，例外除子为 $E$，$\pi:\widetilde M\to M$ 是交换两点的商。这也是万有长度二子概形到 $M$ 的有限平坦双覆盖。令 $b_j=\operatorname{pr}_j\rho$，$P=b_1^*h+b_2^*h$，则

$$
\pi^*A=P,\qquad \pi^*\epsilon=E,\qquad
\pi_*\mathcal O_{\widetilde M}=\mathcal O_M\oplus\mathcal O_M(-\epsilon).
$$

这里以双覆盖的反不变直和项定义 $\epsilon$ 的符号。取 $0\ne\eta\in H^{2,0}(T)$，把 $M$ 的辛形式归一化为 $\pi^*\sigma=b_1^*\eta+b_2^*\eta$，置 $\omega=\sigma|_X$。

张成直线的 Plücker 类为 $A-\epsilon$，可在有序对上由二阶行列式沿对角线消失一阶看出。因 $T$ 不含直线，每条直线与 $T$ 相交于有限长度的直线子概形，其长度二子概形只有有限个，故张成直线的态射有限，$L$ 充足且无基点。用 $Nh$ 代替 $h$，对应的 Plücker 类为 $H$。对 $N\ge2$，$\mathcal O_{\mathbf P^3}(N)$ 分离任意长度三的子概形，限制到 $T$ 仍如此。由 [Catanese–Göttsche，Main Theorem](https://www.mathe8.uni-bayreuth.de/de/team/prof-fabrizio-catanese-old/pdf/043.pdf#page=2)，$H$ 很充足。

一般 $\lambda$ 使 $X$ 光滑，并使 $B=X\cap(2\epsilon)$ 为光滑整曲面。这里 $(2\epsilon)$ 表示实际例外除子，它是 $T$ 上的射影线丛。在 $M$ 和该除子上分别用 Bertini，连通性来自充足性。伴随及弱 Lefschetz 给出 $K_X=L|_X$ 和 $H^{2,0}(X)=\mathbf C\omega$。由 [Abugaliev，定理 1.7](https://arxiv.org/pdf/2102.02799#page=3)，特征叶丛 $F=\ker\omega$ 的很一般叶在 $X$ 中 Zariski 稠密。若有 $X\dashrightarrow U$ 支配 $p_g(U)>0$ 的曲面，则拉回一个非零二形式必为 $\omega$ 的非零倍数。一般纤维在光滑处切于 $F$，其闭包就给出通过一般点的代数积分曲线，与稠密性矛盾。这个论证也排除了带奇点的曲面在解消后具有正几何亏格的情形。

定义

$$
D=\pi^{-1}(X),\quad a=\pi|_D,\quad b=b_1|_D,\qquad
D_m=a^{-1}(S_m),\quad a_m=a|_{D_m},\quad b_m=b|_{D_m}.
$$

$D$ 是沿 $B$ 分歧的光滑整双覆盖。对一般 $u\in T$，$b^{-1}(u)$ 是平面四次曲线 $T\cap\mathbf P(u^{\perp_\lambda})$ 在 $\operatorname{Bl}_u T$ 中的严格变换。一般 $u$ 时该截面光滑，因为固定 $u$ 改变 $\lambda$ 可得过 $u$ 的一般平面。其在 $X$ 中的像记作

$$
C_u=\overline{\{\{u,v\}\mid v\ne u,\ \lambda(u,v)=0\}}.
$$

从点对及标记点可恢复另一个点，故一般纤维双有理到 $C_u$。直接在 $\operatorname{Bl}_uT$ 上相交给出

$$
A\cdot C_u=4,\qquad \epsilon\cdot C_u=1,\qquad
L\cdot C_u=3,\qquad H\cdot C_u=4N-1.
\tag{G3}
$$

对特殊 $u$，截面可能含例外曲线，但每条纤维仍纯一维。事实上它是在 $\operatorname{Bl}_u T$ 上把非零平面方程减去一次例外除子所得的有效 Cartier 除子。源与靶光滑且相对维数恒定，由奇迹平坦性定理知 $b$ 平坦，几何泛纤维光滑整。

**为何任意光滑 $S_m$ 上的标点双覆盖仍为整簇。** 在 $\widetilde M$ 上有

$$
\int P^4=96,\quad \int P^3E=0,\quad
\int P^2E^2=-16,\quad \int PE^3=0,\quad \int E^4=24.
\tag{G4}
$$

这些数来自 $\rho_*E^2=-[\Delta]$ 和 $E$ 上的射影丛公式。对角线法丛是 $T_T$，其 $c_1=0$、$\int c_2=24$。于是

$$
\int_B\epsilon H
= \int_{\widetilde M} E^2(NP-E)(P-E)
=24-16N<0.
$$

所以 $H^0(B,\mathcal O_B(\epsilon))=0$。又因 $2\epsilon|_X=B$ 非零有效，$H^0(X,\mathcal O_X(-\epsilon))=0$。限制到 $B$ 的短正合列说明 $H^0(X,\mathcal O_X(\epsilon))=0$。现在

$$
mH-\epsilon=(m(N-1)-1)A+(m+1)L
$$

充足，因 $A$ 为 nef 且 $L$ 充足。由 Serre 对偶和 Kodaira 消没，$H^1(X,\mathcal O_X(\epsilon-mH))=0$。故 $H^0(S_m,\mathcal O_{S_m}(\epsilon))=0$。$S_m$ 也不等于 $B$，例如 $\epsilon H\cdot S_m=m(B\cdot H^2)/2>0$。若分歧截面在 $S_m$ 的函数域上有平方根，平方根作为 $\mathcal O_{S_m}(\epsilon)$ 的有理截面没有极点，因而由正规性给出非零全局截面，矛盾。双覆盖有限平坦，泛纤维为域，遂知 $D_m$ 整。此处不要求 $D_m$ 光滑。

由 (G3)，$b_m$ 占优且泛次数为 $m(4N-1)$。取

$$
Y_m\longrightarrow D\times_T D_m,\qquad
p=a\circ\operatorname{pr}_1,\quad
q=a_m\circ\operatorname{pr}_2
$$

为纤维积的解消，两个映射均与解消复合。纤维积在 $D_m$ 上平坦且几何泛纤维整，故它本身整。于是 $q$ 占优，$p$ 的泛次数为 $2m(4N-1)$。

## 3　迹系数与函数域图

一般有序对的两个局部分支给出 $a_*b^*\eta=\omega$。标点截面反向的计算可直接在上同调中进行。若 $D_m$ 有奇点，用其解消解释算子，基本类的投影公式仍给出

$$
\begin{aligned}
(b_m)_*a_m^*i^*\omega
 &=m(b_1)_*\big((P-E)(NP-E)(b_1^*\eta+b_2^*\eta)\big)\\
 &=m(4N-2)\eta.
\end{aligned}
$$

其中 $NP^2$ 项贡献 $4N\eta$，含单次 $E$ 的项推下为零，$E^2$ 项通过 $-[\Delta]$ 贡献 $-2\eta$。在稠密开集逐支求和，或先作平坦基变换，得到

$$
\operatorname{Tr}_p q^*i^*\omega
=a_*b^*(b_m)_*a_m^*i^*\omega
=m(4N-2)\omega.
$$

一般点 $x=\{u,v\}$ 的像点是 $S_m\cap C_u$ 和 $S_m\cap C_v$ 的并。两个点集不交，因为同时含 $u,v$ 的长度二子概形只能是 $x$，而一般 $x$ 不在 $S_m$。因此 $(p,q)$ 在其像上泛单射。把 $D_m$ 换成 $D$，同一构造的联合像 $Z_0\subset X\times X$ 的一般纤维就是 $C_u\cup C_v$，并且

$$
Z_0^*(H\cup\omega)=(4N-2)\omega,\qquad
H\cdot (Z_0)_x=8N-2.
\tag{G5}
$$

**对应的域扩张。** 令 $K=\mathbf C(X)$，$E_0=\mathbf C(D)$，$F_0=\mathbf C(T)$，$F_m=\mathbf C(D_m)$，$K_m=\mathbf C(S_m)$。由 $b$ 的几何泛纤维整，$E_0/F_0$ 正则，从而

$$
P_m=E_0\otimes_{F_0}F_m=\mathbf C(Y_m)
$$

是域，且 $[E_0:K]=2$、$[F_m:F_0]=m(4N-1)$、$[F_m:K_m]=2$。若 $G_R$ 表示域 $R$ 的绝对 Galois 群，选取相容可分闭包后，$G_{P_m}\to G_K$ 的像是指数 $2m(4N-1)$ 的开子群。$G_{P_m}\to G_{K_m}$ 则分解为到 $G_{F_m}$ 的满射和一个指数二的开嵌入。这里满射利用 $P_m/F_m$ 正则。后一个映射的像不是整个 $G_{K_m}$，寻找覆盖时若只准满射就会漏掉这个例子。

注意 $i^*$ 是在除子赋值处限制正则微分再取剩余域上的微分。它不能解释成整个 $K$ 到 $K_m$ 的 $\mathbf C$-域嵌入。上面的迹值由已构造出的代数映射计算，未从抽象群图单独读出。

## 4　为什么不能把曲线次数降到 $8N-2$ 以下

本节分类扫过 $X$ 的低次整曲线，再用二形式排除参数维数过低的曲线族。要区分在 $X$ 上整的对应与其几何泛纤维，后者可以分成数条曲线。

### 4.1　两个亏格界

设 $C\subset X$ 是一个扫过 $X$ 的整曲线族的一般成员。把该族取为 Hilbert 概形中的约化整子簇 $V$，去掉冗余参数。令 $\nu:B_C\to C\subset X$ 为正规化，$g=g(B_C)$。有

$$
2g-2\ge L\cdot C,\qquad
2g-2=L\cdot C\ \Longrightarrow\ \dim V\le2.
\tag{G6}
$$

证明如下。缩小 $V$ 至光滑开集，将万有族正规化并再缩小，即得正规化曲线的光滑族。这可由泛纤维的正规化、特征零下的泛光滑及固有性得到。令 $\overline{\mathcal N}$ 为 $\operatorname{coker}(T_{B_C}\to\nu^*T_X)$ 模掉挠子层的秩二向量丛。族的微分给出

$$
T_{V,[C]}\longrightarrow H^0(B_C,\overline{\mathcal N}).
$$

该映射单射。在 $C$ 的光滑稠密开集上，它就是 Hilbert 切向量的法向变形。若一个切向量在那里为零，则相应的 $\mathcal I_C/\mathcal I_C^2\to\mathcal O_C$ 在整曲线 $C$ 上为零。又因评价映射占优，这些截面在一般点张成 $\overline{\mathcal N}$，所以

$$
0\le\deg\overline{\mathcal N}\le 2g-2-K_X\cdot C.
$$

等号情形下，取两个在一般点独立的截面，它们的楔积在零次线丛上处处非零，故 $\overline{\mathcal N}\cong\mathcal O_{B_C}^{\oplus2}$。这证明 (G6)，并容许 $C$ 本身奇异。

把标点双覆盖拉到 $B_C$，写成 $W=B_C\times_X D$，投到 $T$ 的映射记为 $r$。$C$ 为覆盖族一般成员，故一般点代表两个不同点。$W$ 有限平坦且泛约化，因而约化。此处保留 $W$ 的奇点，包括两张分支相交之处。由双覆盖直和分解，

$$
p_a(W)=1-\chi(\mathcal O_W)=2g-1+\epsilon\cdot C,\qquad
h\cdot r_*[W]=A\cdot C=4k
\tag{G7}
$$

其中 $k$ 是正整数。第二个等式来自标记两点的次数相加和 $\operatorname{Pic}(T)=\mathbf Zh$。若两个标记点都不动，$C$ 的一般点也不动，故 $k>0$。

若 $r$ 有限且在约化像 $J$ 的每个一般点上恰有一个原像，则 $J\sim kh$。由 $\mathcal O_J\hookrightarrow r_*\mathcal O_W$ 的余核只有有限长度，可得

$$
2g-1+\epsilon\cdot C\le p_a(J)=1+2k^2.
$$

结合 (G6) 和 $L=A-\epsilon$，

$$
4k\ \le\ 2g-2+\epsilon\cdot C\ \le\ 2k^2.
\tag{G8}
$$

故 $k=1$ 不可能。若 $k=2$，两边必相等，(G6) 迫使 $\dim V\le2$。这一论证也涵盖 $W$ 是两支、它们的像是两条不同曲线的情况。若先将 $W$ 正规化再计算亏格，则会丢掉双覆盖的接触贡献。

### 4.2　另外两种标点行为

**有一个标记点固定。** 若 $r$ 不有限，$W$ 有一个分量被压到 $u\in T$，故一般对都含 $u$。这给出 $C\subset a(b^{-1}(u))$。由于 $b$ 的纤维纯一维而整曲线族扫过 $X$，参数 $u$ 必扫过 $T$。一般纤维整，故 $C=C_u$，其 $k=1$、$H$ 次数为 $4N-1$，族维数为二。

**没有固定点，但标点曲线重复覆盖其像。** 当 $k\le2$ 时，由 $\operatorname{Pic}(T)=\mathbf Zh$ 和推下的有效性，剩下的可能只有 $k=2$ 且 $r_*[W]=2[J]$，其中 $J=T\cap\Pi$ 是整平面四次曲线。每个 $C$ 决定唯一的 $\Pi$。对固定的 $\Pi$，交替形式在其三维向量空间上秩二，因此一般不同点的配对条件在 $J\times J$ 上是一个非恒零方程。这样的 $C$ 只有有限条，均来自其一维分量。故若 $\dim V\ge3$，相应的平面必为一般平面。

对一般 $\Pi$，令 $o=\mathbf P(\Pi^{\perp_\lambda})\in\Pi$，这里取代表该平面的三维子空间在四维辛空间中的正交补。$J$ 光滑、$o\notin J$，并且点对条件等价于连线过 $o$。投影 $J\to\mathbf P^1$ 是四重单分歧覆盖。确实，固定一般平面、改变一般 $\lambda$，其限制的核对应的点可为平面内的一般点，能避开光滑平面四次曲线的有限条拐切线和双切线。由一般参数的开稠密性，对选定的一般 $\lambda$ 和一般 $\Pi$ 同样成立。单值群由换位生成且传递，所以是 $S_4$，对无序二元子集也传递。因而同一投影纤维内的无序不同点对只有一条闭包曲线。标记其中一点时，对一般标记点恰好有另外三个点可选，故 $A$ 次数为 $3\cdot4=12$。这与 $k=2$ 矛盾。由此在这种情形也有 $\dim V\le2$。

综上，所有 $k=1$ 的覆盖族一般成员都是 $C_u$，所有 $k\le2$ 的覆盖族在 Hilbert 概形中的维数至多二。

### 4.3　由曲线族回到对应

先给出一个对较大 $k$ 有效的估计。把 $B_C$ 映到 $\operatorname{Gr}(2,4)$，拉回万有直线，得到射影线丛 $\mathscr P\to B_C$。记 $\xi$ 为从 $\mathbf P^3$ 拉回的超平面类。由于四次曲面不含直线，$T$ 在该丛上切出次数四的相对有效除子，其中包含标点曲线 $W$。由 $\xi$ 为 nef 和射影丛公式，

$$
4k=\xi\cdot W\le 4\int_{\mathscr P}\xi^2=4L\cdot C,\qquad
H\cdot C=(N-1)4k+L\cdot C\ge(4N-3)k.
\tag{G9}
$$

现在给定双支配整 $Z\subset X\times X$，假设 $Z^*(H\cup\omega)\ne0$ 且 $H\cdot Z_x\le8N-2$。其第一投影的几何泛纤维约化，分量受 Galois 群传递置换。分离分量后，各分量给出的族扫过目标 $X$，这是因为 $Z$ 整且第二投影占优。按 (G9) 把各分量的 $k$ 相加，总和至多二，因 $3(4N-3)>8N-2$ 对 $N\ge2$ 成立。

若几何泛纤维整，则 $x\mapsto[Z_x]$ 给出从 $X$ 支配其 Hilbert 参数像 $V$ 的有理映射，且 $\dim V\le2$。取该参数像的光滑射影模型 $\widehat V$，把一般曲线的万有族闭包记为 $\mathscr C\subset\widehat V\times X$。则

$$
Z^*(H\cup\omega)=f^*\big(\mathscr C^*(H\cup\omega)\big),
\qquad f:X\dashrightarrow\widehat V .
$$

此式可在 $f$ 为光滑态射、万有族平坦的开集上由基变换验证，或用图对应复合。后者可能产生第一投影不占优的分量，它们对输出的全纯二形式无贡献。右端括号中是 $\widehat V$ 上的全纯二形式，若非零则 $\dim V=2$ 且 $p_g(\widehat V)>0$，已被第 2 节排除。

所以几何泛纤维必须恰有两个分量，各自 $k=1$，即 $C_{u_1}\cup C_{u_2}$。每个分量按 (G3) 都有 $H$ 次数 $4N-1$。结合 (G5) 便得 $\delta_H=8N-2$。这里证明的是极小次数下的纤维形状，并没有断言所有极小对应都等于 $Z_0$。

## 5　单个纤维上的 Cayley–Bacharach 约束

以下观察适用于更一般的光滑射影三维簇 $X$。设 $H^{2,0}(X)=\mathbf C\omega$，且 $F=\ker\omega$ 在一般点不由代数曲线积分。设 $S$ 是光滑射影曲面，$\Gamma\subset X\times S$ 为双支配整三维子簇，第一投影次数为 $d$。则一般纤维的 $d$ 个点相对于 $|K_S|$ 满足 Cayley–Bacharach 条件。也就是说，一个典范截面若在其中任意 $d-1$ 个点上消失，就在全部点上消失。这里允许迹非零。

取一般 $x$ 和局部支 $q_j$。没有一般支在 $F$ 上的微分为零。否则不可约性说明在 $\Gamma$ 的解消上，第二投影的一般纤维正好切于第一投影拉回的 $F$，其在 $X$ 上的像给出代数积分曲线。取 $0\ne v\in F_x$ 和一般 $w\in T_xX$。对任意 $\theta\in H^0(S,K_S)$，

$$
0=(\Gamma^*\theta)_x(v,w)
=\sum_{j=1}^d \theta_{q_j(x)}(dq_j(v),dq_j(w)).
\tag{G10}
$$

第一处等于零因为所有迹都在 $\mathbf C\omega$ 中。右侧每个点值的系数都非零，因为每个 $dq_j$ 秩二且 $dq_j(v)\ne0$。这就给出所需条件。

特别地，若 $K_S$ 有性质 $\mathrm{BVA}_l$，则 $d\ge l+2$。这里该性质指存在固定真闭集，使支撑避开该集的每个长度 $l+1$ 的零维子概形都被截面分离。一般纤维避开真闭集，少于 $l+1$ 个点时可补入其他点。可比较 [Bastianelli–De Poi–Ein–Lazarsfeld–Ullery，定义 1.1 和注 3.2 的零迹方法](https://arxiv.org/abs/1511.01359)。在命题 G 的例子中，$K_X$ 无基点，故 (G10) 乘用 $K_X$ 的截面和 $mH$ 的多项式，直接给出点集在 $H$ 嵌入中满足 $\mathrm{CB}(m)$ 以及 $d\ge m+2$。

## 6　为什么最低覆盖次数没有常数误差

先取任意固定 $N\ge2$。由 (G1)，$\gamma_m\le(8N-2)m$。对极小对应 $\Gamma$，用 [定理 S](slope.md) 并取 $D=8N-2$，当 $m$ 足够大时得到整曲线族 $Z$，其一般纤维次数不超过 $8N-2$，且

$$
mZ^*(H\cup\omega)=\Gamma^*i^*\omega\ne0.
$$

由第 4 节，一般纤维为 $C_{u_1}\cup C_{u_2}$，两条参数支都支配 $T$。定理 S 说明截面中除 $\Gamma$ 外没有别的双支配分量，$\Gamma$ 的重数为一。这里甚至没有任何第一投影占优的余项。事实上，在任一这样的分量的几何泛点上记第二坐标为 $z$，它落在某条 $C_{u_j}$ 上。于是 $(u_j,z)$ 是 $D_m$ 上的标记点。因 $u_j$ 为 $T$ 的泛点，$(u_j,z)$ 的闭包维数至少为二。又 $D_m\to S_m$ 有限，故 $z$ 必为 $S_m$ 的泛点，这会强迫该分量双支配。由此 $\gamma_m=(8N-2)m$。

### 6.1　$H$ 嵌入中至多三次的定义方程

令 $U=\mathbf C^4$，$V_N=\operatorname{Sym}^NU$，$\nu_N:\mathbf P(U)\to\mathbf P(V_N)$ 为 Veronese 嵌入。取 $T$ 的这个嵌入，长度二子概形张成直线后得到

$$
M\hookrightarrow \operatorname{Gr}(2,V_N)
\hookrightarrow \mathbf P(\textstyle\bigwedge^2V_N).
$$

这是第 2 节的 $H$ 嵌入。即使 $\nu_N(T)$ 落在真线性子空间中也可以使用这个环境，因为 $\mathbf P^3$ 到四次超曲面的 $N$ 次截面限制满射。

$\nu_N(T)$ 由二次式按概形切出。事实上 Veronese 理想由二次二项式生成，可通过交换两个次数 $N$ 单项式的因子把同总指数的任一乘积整理成同一标准分组。设 $T=(\Phi=0)$，在 Veronese 像上再加入 $\Phi$ 乘全部 $2N-4$ 次齐次式。这些 $2N$ 次多项式都可写成 Veronese 坐标的二次式，而 $2N-4$ 次式无公共零点，故切出的概形正是 $\nu_N(T)$。

记这些二次式的线性空间为 $\mathcal Q$。对二维向量子空间 $W\subset V_N$，直线 $\mathbf P(W)$ 由 $\nu_N(T)$ 上的一个长度二子概形张成，当且仅当 $\mathcal Q\to\operatorname{Sym}^2 W^*$ 的秩至多一。确实，$\nu_N(T)$ 不含直线，故至少有一个限制不为零。若限制皆成比例，其共同零概形正是该二元二次式的长度二零概形。反之，过同一个长度二子概形的二元二次式成比例。

为核实这是 Plücker 坐标的三次条件，取 $P=u\wedge v$ 和任意 $\alpha\in V_N^*$，令 $w=\iota_\alpha P=\alpha(u)v-\alpha(v)u$。将 $Q,R\in\mathcal Q$ 视作对称双线性型，要求

$$
P\big(Q(-,w),R(-,w)\big)
=Q(u,w)R(v,w)-Q(v,w)R(u,w)=0
\tag{G11}
$$

对所有 $Q,R,\alpha$ 成立。左端对 $P$ 为三次，因为 $w$ 对 $P$ 为一次。在固定 $W$ 上让 $\alpha$ 变化，$w$ 遍历 $W$。右端是两个二元二次式的 Jacobian 行列式的常数倍，恒为零等价于二次式成比例。可在仿射坐标中把它写成一元多项式的 Wronskian，通过导数为零即常数验证。于是 Grassmann 的二次方程加上 (G11) 按集合切出 $M$。

最后，对每个 $\ell\in U^*$，双齐次式

$$
\lambda(x,y)\ell(x)^{N-1}\ell(y)^{N-1}
$$

分别是 $x,y$ 的 $N$ 次式且交换两变量变号，故定义 $V_N$ 上的交替双线性型，即一个 Plücker 线性式。这些线性式在不同点对处同时为零等价于 $\lambda(x,y)=0$。在非约化点对处令 $y=x+tv$ 并取一次项，所得为 $\lambda(x,v)\ell(x)^{2N-2}$，故也恰好检出切线条件。这证明 $X$ 在该嵌入中按集合可由次数至多三的方程切出。

### 6.2　统一的次数界

写 $D_0=8N-2\ge14$。设 $m\ge D_0^2+D_0-2$、$d\le D_0m$，取 $\Gamma$ 的几何泛纤维点集。它由 (G10) 满足 $\mathrm{CB}(m)$。用 [定理 S 的引理 1](slope.md) 证明中的平面对偶估计。若含点的约化曲线删去冗余分量后次数为 $c\le m$，每个次数 $s$ 的分量至少独占 $s(m-c+3)$ 个点。这个估计本身只用到 $c\le m$，并不需要引理 1 的保守阈值。于是

$$
d\ge c(m-c+3).
\tag{G12}
$$

在平面上，由维数计数可取 $c\le\lceil m/2\rceil$，因为 $m>8D_0$，此次数的多项式空间维数大于 $D_0m$。在更高维中用该引理的双锥归纳。先投影到低一维，已知投影点落在次数至多 $D_0$ 的曲线上。取两次投影，第二个中心不在第一个锥上。取经过第二个锥而不含第一个锥任何面分量的 $D_0$ 次方程，在第一个锥上切出次数至多 $D_0^2$ 的曲线。

平面基本步和归纳步都能把 $c$ 降到 $D_0$。事实上 $c(m-c+3)$ 在 $[D_0+1,\lceil m/2\rceil]$ 上递增，在 $[D_0+1,D_0^2]$ 上为凹函数，且

$$
\begin{aligned}
(D_0+1)(m-D_0+2)-D_0m
 &=m-(D_0+1)(D_0-2)>0,\\
D_0^2(m-D_0^2+3)-D_0m
 &\ge 2D_0>0.
\end{aligned}
$$

故两个区间均被 (G12) 排除。所有保留分量至少独占 $s(m-D_0+3)$ 个点，超过 $sD_0$，故最小承载曲线唯一。此数也超过 $3s$，由第 6.1 节和 Bézout 知曲线包含在 $X$。唯一性与点集的 Galois 传递性给出整的四维闭包 $Z$。若曲线族只扫过 $S_m$，则取其中扫过该曲面的整曲线 $C$，有 $C^2\ge0$ 且 $s=H\cdot C\le D_0$，故

$$
ms\le K_{S_m}\cdot C\le2p_a(C)-2\le s(s-3),
$$

矛盾。因而 $Z$ 双支配，截面中去掉一份 $\Gamma$ 后，第一投影的剩余次数至多 $c(c-3)\le D_0(D_0-3)<m+2$。由 (G10)，残量中不可能有双支配分量。投影公式给出 $mZ^*(H\cup\omega)=\Gamma^*i^*\omega$。应用第 4 节的分类及本节开头消去余项的论证，便得每个非零迹对应的次数至少为 $D_0m$。显式构造达到此界。$\square$

### 6.3　$N=2$ 时的独立复核

此时 $D_0=14$，上述阈值是 $14^2+14-2=208$。如果完全省去第 6.1 节，由 (G4) 仍得 $\deg_H X=\frac12\int(2P-E)^3(P-E)=252$。在任意 $H$ 嵌入中，$X$ 可由次数至多 $252$ 的方程按集合切出。对每个外点，一般线性投影到 $\mathbf P^4$ 可使该点的像避开 $X$ 的像，拉回像超曲面的方程即可。取 $m\ge264$，每个保留分量至少独占 $s(m-11)>252s$ 个点，Bézout 同样迫使其包含在 $X$ 中。其余论证完全相同。

## 7　独立推论，改变极化时的最低曲线次数

本节不用于命题 G。令 $\iota$ 为四次 K3 的 Beauville 剩余对合，它把一对点送到同一直线上四次交中的剩余二点。由于 $T$ 不含直线，这是正则对合，保持张成直线及 $X$。由 [Boissière–Cattaneo–Nieper-Wißkirchen–Sarti，§6.1](https://sarti.pages.math.cnrs.fr/home/BCNS_Hilb2K3_22janv2015.pdf#page=11)，

$$
\iota^*L=L,\qquad A'=\iota^*A=4L-A.
$$

在 $X$ 上，$A$ 与 $A'$ 正好给出 nef 锥的两条边。确实，弱 Lefschetz 和 $T$ 的 Picard 数为一给出 $\mathrm{NS}(X)=\mathbf ZA\oplus\mathbf Z\epsilon$。$A$ 为 nef 但不充足，原因是 $\lambda(u,du)$ 给出 $\Omega_T^1(2)$ 的截面，而

$$
\int_T c_2(\Omega_T^1(2))=24+16=40.
$$

故存在零点 $u$。此时所有以 $u$ 为支撑的长度二子概形都满足交替条件，形成 $X$ 中一条被 Hilbert–Chow 收缩的射影直线。应用 $\iota$ 知 $A'$ 同样 nef 且不充足，二者线性独立。因此每个整充足极化 $J$ 在必要时施以对合后，都可以写成

$$
J=rA+sL,\qquad r\ge0,\quad s>0,\qquad r,s\in\mathbf Z .
$$

**推论。** 对每个这样的极化有 $\delta_J=8r+6s$。当 $r>0$ 时，每个达到极小次数的对应的一般纤维仍由两条 $C_u$ 组成，此结论按选定的对合坐标理解。

**证明。** 由 (G5) 对极化的线性性，$Z_0^*(J\cup\omega)=(4r+2s)\omega$，其曲线次数为 $8r+6s$。反过来，设 $C$ 是扫过 $X$ 的整曲线族的一般成员。取

$$
k=A\cdot C/4,\qquad k'=A'\cdot C/4,\qquad L\cdot C=k+k'.
$$

$k,k'$ 都是正整数。若 $k=1$，第 4 节已证 $C=C_u$ 且 $L\cdot C=3$。所以所有这类曲线都有 $L\cdot C\ge3$。若一个非零作用对应有至少两个几何泛分量，其次数至少 $2(4r+3s)$。在 $r>0$ 的等号情形，每个分量都必须满足 $k=1$。

若几何泛纤维整，则第 4.3 节表明它在 Hilbert 概形中至少有三维的变化。第 4.1–4.2 节分别用于 $C$ 和 $\iota(C)$，得 $k,k'\ge3$。从而 $J\cdot C\ge12r+6s$，这给出所需下界，并在 $r>0$ 时严格大于上面构造的次数。$\square$

特别地，沿对称轴有 $\delta_L=6$。这一数值不依赖对 $k=k'=3$ 的三维整曲线族的进一步分类。这里保留这种可能，不把对称轴上极小对应的纤维形状作为推论。

## 8　这个例子给一般问题的限制

全纯二形式只有一个方向，仍可能没有带二形式的曲面商。这里通过二次扩张给点对加上标记，标记点投向 $T$，再同标记截面作纤维积。这个做法依赖 $X$ 自带的可识别的标点族。若给定的 $X$ 没有这种结构，任意找一个覆盖和曲面映射并不保证迹留下来。例如从 $X\to\mathbf P^3$ 拉回另一张泛有限覆盖并取全部基变换分支，来自那张覆盖的全纯二形式的总迹会经过 $H^{2,0}(\mathbf P^3)=0$。对于任意 $h^{2,0}=1$ 的三维簇，怎样保证存在一族在二形式上有非零作用的曲线，仍然是待解的一步。
