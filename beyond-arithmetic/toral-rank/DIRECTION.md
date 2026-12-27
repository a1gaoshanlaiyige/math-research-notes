# 先选陈类方向，再估计低列上的收缩秩

本篇给出一个与[逐次选择乘法元](PAIRS.md)不同的下界，并把该下界的失败转成原丛第二页的秩约束。末尾用一族矩阵比较两种方法。独立秩 51 的证书没有用到这里的结论，奇次总维数为 2 时用它推进到独立秩 75 仍是未完成的问题。

## 1　沿方向子空间取伴随分次

沿用[中间列稿](MIDDLE73.md)的独立化记号，取复系数。$W\subset R^2$，$r=\dim W$，$n=\dim R^2$，$m=\dim R^3$。记
$$
 X_{2,q}=(R^2\otimes\Lambda^q W)/\partial_0\Lambda^{q+1}W,
 \qquad X_{3,q}=R^3\otimes\Lambda^q W ,
$$
其中 $\partial_0$ 为交替插入。写 $V_{p,q}\subseteq X_{p,q}$ 为永久格，$F_{p,q}=\dim V_{p,q}$。下文只需要 $V$ 是对各单收缩稳定的子空间族。取 $p=2,3$ 和 $q\ge4-p$，令
$$
 M_{p,q}: A\otimes V_{p,q}\longrightarrow B\otimes X_{p,q-1},
 \qquad M_{p,q}=\sum_i\mu(w_i)\otimes\iota_{w_i^*},
$$
其中 $\mu:W\to\operatorname{Hom}(A,B)$ 线性，$w_i$ 是一组基。

**命题。** 假设有 $k$ 维子空间 $P\subset W$ 及常数 $c\ge0$，使得
$$
 \dim \mu(D)A\ge c\dim D\qquad(D\subseteq P). \tag{1}
$$
这里取所有乘积的线性张成。则置 $t=r-k$，有
$$
 \boxed{\operatorname{rank}M_{p,q}\ge c\,(F_{p,q}-B_{p,q}(t)).} \tag{2}
$$
$q>t$ 时 $B_{p,q}(t)=0$。其他情形令 $N_{t,p}(j)=\binom tj$ 当 $p=3$，$N_{t,2}(j)=t\binom tj-\binom t{j+1}$，取
$$
 B_{p,q}(t)=\min\left\{
 b_p\binom tq-\mathbf1_{p=2}\binom t{q+1},
 \quad \min_{4-p\le i\le q} F_{p,i}\frac{N_{t,p}(q)}{N_{t,p}(i)}
 \right\},
$$
其中 $b_2=n,b_3=m$。所有低格的这些下界可相加，因目标格互异。特别地，粗略扣除量的总和不超过 $(n+m)2^{r-k}$，最后才乘 $c$。

**证明。** 取 $W=P\oplus U$，把 $R^2$ 也按 $P,U$ 和额外补空间分解。给外单项式赋权为其 $P$ 因子的个数。第二列系数若来自 $P$，再加一，其余系数权重为零。交替插入保持权重，故两列均有此分次。取总权重至少为 $i$ 的递减过滤，$V$ 取诱导过滤，$A,B$ 权重为零。

$M_{p,q}$ 降权至多一，在相应的伴随分次上仅留下 $P$ 方向的收缩。其秩不超过原秩，可用适配过滤的基取分块三角矩阵证明。令 $V'=\operatorname{gr}V\subset X$。它仍对 $P$ 方向的收缩和 $U$ 方向的收缩分别稳定，因为这些算子各自齐次。所有格维数保持不变。

把 $V'_{p,q}$ 沿 $P$ 的联合收缩像记为 $S\subset P\otimes X_{p,q-1}$。由[支撑引理和低次传播](MIDDLE73.md)第 1 节，其核维数至多 $B_{p,q}(t)$。这一步在 $V'$ 上进行，毋须假设原子空间在分解下齐次。对 $X_{p,q-1}$ 取完全旗标，$S$ 的每个相邻商给出 $P$ 的一个子空间 $D$。相应的输出商包含 $\mu(D)A$，故这些输出的总维数至少为 $c\dim S$。由此得到 (2)。

对固定的 $\mu$，逐次选乘法元的估计与本式可以取较大者。在没有证明两个像独立时不能将二者相加。

## 2　找不到合适的方向时

对 $c>0$，若每个 $k$ 维子空间都违反 (1)，则存在 $1\le l\le k$、整数 $0\le u<cl$、$u$ 维子空间 $L\subset B$，以及 $P_i\subset W,\ K_i\subset A$，$1\le i\le l$，使
$$
 \mu(P_i)K_i\subseteq L,\qquad
 \sum_i\operatorname{codim}P_i\le l(k-l),\qquad
 \sum_i\operatorname{codim}K_i=u. \tag{3}
$$

这是[多方向总像的切空间论证](ISOTROPIC.md)第 4 节的一般参数版本。为便于复核，给出细节。取独立元组 $v=(v_1,\ldots,v_l)$，置 $B_v(a)=\sum_i\mu(v_i)a_i$。秩为 $u$ 的元组在该点满足的子式微分给出切向限制
$$
 T_v=\{z\in W^l:B_z\ker B_v\subseteq\operatorname{im} B_v\}.
$$
若所有 $u<cl$ 的元组都有 $\operatorname{codim}T_v>l(k-l)$，可取一般单射 $\mathbb C^k\hookrightarrow W$ 避开所有坏元组所张的子空间。事实上，在 $\operatorname{Gr}(l,k)$ 的标准坐标片上选规范基，参数维数为 $l(k-l)$，把它经单射送入 $W^l$ 的映射对单射变量微分满射。固定秩的坏集局部受独立子式方程约束，其余维大于额外参数维数。投影回单射空间为零测集，可取可数坐标覆盖，且 $l,u$ 的选择有限。故假设失败时存在 $\operatorname{codim}T_v\le l(k-l)$ 的坏元组。

取 $L_i=\sum_{j\le i}\mu(v_j)A$，$L_0=0$，$L=L_l$。令 $K_i=\mu(v_i)^{-1}L_{i-1}$，$P_i$ 为 $T_v$ 中前 $i-1$ 个坐标为零的元组投向第 $i$ 个坐标的像。逐次取核即得 (3) 中的两个余维关系。对 $a_i\in K_i$ 可补成 $\ker B_v$ 中后续坐标全为零的元组，代入 $T_v$ 的定义即得 (3) 的包含关系。

## 3　第二列的一条必要条件

将 (3) 用于 $\mu:W\otimes R^2\to R^4$，把 $P_i$ 记作 $P'$，令 $K'=K_i\cap W$。写 $a=\dim P',b=\dim K',e=\dim(P'\cap K')$。对原丛第二页从 $(2,j)$ 出发的微分秩 $T_j$，有
$$
 T_j\le n\binom rj-
 \left[a\binom bj+b\binom aj-e\binom ej\right]
 +u\binom r{j-1}. \tag{4}
$$
确实，模去靶系数 $L$ 后，核包含
$$
 P'\otimes\Lambda^j K'+K'\otimes\Lambda^j P'.
$$
两项分别来自 (3) 和乘法对称性。适配交空间取基便得到方括号内的维数。将靶系数恢复至多加回最后一项。这里只控制两个矩形子空间之和。一般不能断言 $(P'\cap K')W\subset L$，因为 $P'+K'$ 可能严格小于 $W$。

同样，将 (3) 用于 $W\otimes R^6\to R^8$，经对偶得到 $P_i\cdot L^\perp\subseteq K_i^\perp\subset R^4$。于是 (4) 中改用 $K'=L^\perp\cap W$，最后的 $u$ 换成 $\operatorname{codim}_{R^6}K_i$。

## 4　一个可复算的严格改进

令 $W,A,B$ 分别为次数小于 $10,3,12$ 的一元多项式空间，$\mu$ 为普通乘法。只取第三列的一份 $V_q=\Lambda^q W$，$q=5$。取 $P=\langle1,x^3,x^6,x^9\rangle$。由于 $P\otimes A\to B$ 将单项式基送到互异单项式，(1) 成立且 $c=3$。因此
$$
 \operatorname{rank}M\ge3\left(\binom{10}5-\binom65\right)=738.
$$
若只用逐个乘法元、每次投掉之前全部系数像的方法，则第一个非零乘法元已占满十维，贡献 $\binom{10}5$。其后总共至多剩两个系数方向，每个至多贡献 $\binom94$，所以该方法在此例的读数至多为 $504$。[有理数消元](direction_check.py)给出实际秩 $756$。这是比较线性代数估计的例子，未主张该乘法表由十维底空间实现。
