# 第三列的移动核与第五列的双收缩

[秩 49 的第三张表](FRONTIER49.md)通过了该稿列明的 11,778 个检验，但有一个秩超过这里所得上界的十倍。以下给出三种约束。前两节处理第三列乘法核随系数变化的问题，后三节把第五列的收缩关系传给第二列。各节均保留独立秩 $r$，最后再代入 49。限于工作稿，尚未外审。

设 $R=H^*(B;\mathbb R)$ 满足十维有理对偶经扩标量得到的 Poincaré 对偶，$R^1=0$。采用[谱序列记号](RELAXATION.md)，$W\subset R^2$ 为独立陈类张成的 $r$ 维空间，$M=R^3$，$S=R^5$，$\dim M=m$，$\dim S=2k$。用 $\binom nj=0$ 表示 $j<0$ 或 $j>n$ 时的越界项。以下假定 $m>0$。

## 1　怎样计入移动的核

写 $\phi_z(w)=wz$，$L_z=\phi_z(W)$，$U_z=\ker\phi_z$。交替配对下 $L_z$ 各向同性，因为 $z^2=0$。记
$$
 c=\max_{z\in M}\dim L_z\le k,\qquad
 \delta=\operatorname{rank}(\phi_y|_{U_z})\quad (z,y\in M\text{ 一般}).
$$
这里“一般”指一个非空 Zariski 开集。叠置矩阵 $(\phi_z,\phi_y)$ 的一般秩是 $c+\delta$，故定义无歧义。记 $\rho=\dim WM$，选 $\rho\le s\le 2k$。对一般基 $z_1,\ldots,z_m$，交 $\bigcap_i U_{z_i}$ 在 $W$ 中的余维至多 $c+(m-1)\delta$。事实上取第一个核花掉 $c$ 维，其余各个核在第一个核上至多各切掉 $\delta$ 维。

**命题 1。** 取 $t\le r$ 不小于公共核的实际余维，可取 $\min(r,c+(m-1)\delta)$。对 $1\le j\le t$，置
$$
 B_j=\min\left\{s\binom t{j-1},
 \ m\left(\binom tj-\binom{t-c}j\right)
 -(m-1)\delta\binom{t-c-1}{j-1}
 \right\}.
$$
当 $t=c$ 时末项按零计。则
$$
 \boxed{\displaystyle
 d_{3,q,2}\le\sum_{j=1}^t B_j\binom{r-t}{q-j}.}\tag{1}
$$

**证明。** 在公共核内取 $r-t$ 维空间 $H$，写 $W=H\oplus V$。从第三列发出的第二页微分在 $\Lambda H$ 上不收缩。故只需以 $V$ 为方向空间估计各次出射秩。像落在 $WM\otimes\Lambda^{j-1}V$ 中，得到第一项。现在把 $U_z$ 换成 $V$ 内的核，$c,\delta$ 不变，置 $a=t-c$。

第三列以 $V$ 为方向的外次数 $j$ 的核包含所有 $z\otimes\Lambda^j U_z$。取一般的 $z,y$，沿 $z+\lambda y$ 考察 $U_{z+\lambda y}$。在 $\lambda=0$ 附近它是 $U_z$ 到固定补空间的图，写成
$$
 u\longmapsto u+\lambda F(u)+O(\lambda^2).
$$
这是秩恒定矩阵选取一个可逆子式后的局部表达。由 $\phi_z F=-\phi_y|_{U_z}$，$\phi_z$ 在补空间上单射，故 $\operatorname{rank}F=\delta$。

将这些图的 $j$ 次外幂在 $\lambda=0$ 处展开。每个系数都在附近所有 $\Lambda^j U_{z+\lambda y}$ 的线性包内，可用线性泛函检验。第 $b$ 阶系数最多含 $b$ 个补空间因子。投影到恰含 $b$ 个的部分，就只剩对 $b$ 个因子作用 $F$ 再求和的映射。写 $U_z=\ker F\oplus D$，$\dim D=\delta$。输入中恰有 $i$ 个 $D$ 因子时，若 $i\ge b$ 此映射单射。把移出的因子经 $F|_D$ 的逆送回并作外乘，按外幂重排的符号相加便得 $\binom ib$ 倍恒等。不同 $i$ 对应不同的 $\ker F$ 次数，像独立。按补空间因子个数由小到大累积，得到
$$
 \dim\sum_{\lambda}\Lambda^j U_{z+\lambda y}
 \ \ge\
 \sum_{b=0}^{\delta}\sum_{i\ge b}
 \binom{\delta}i\binom{a-\delta}{j-i}
 =\binom aj+\delta\binom{a-1}{j-1}. \tag{2}
$$
$\delta=0$ 时只用一份 $\Lambda^j U_z$。

最后取 $M$ 的一条一般完全旗标 $0=M_0\subset M_1\subset\cdots\subset M_m=M$。在 $M_l$ 内将这些核向量的线性包投到相邻系数商 $M_l/M_{l-1}$。对 $l=1$ 至少得 $\binom aj$。对每个 $l\ge2$，可在 $M_l$ 内选一对满足上述一般秩的 $z,y$ 且 $z\notin M_{l-1}$。具体可取一组使每对都达到一般秩的有序基，取前 $l$ 个基向量张成 $M_l$，再取第 $l$ 个和第一个作 $z,y$。投影后系数 $z+\lambda y$ 非零，故相邻商至少贡献 (2)。总核维数至少
$$
 m\binom aj+(m-1)\delta\binom{a-1}{j-1}.
$$
从 $m\binom tj$ 中扣掉此数，得到第二项。证毕。

## 2　$k=2$ 时的秩与交线

设 $c=k=2$。对一般 $z,y$，有
$$
 \phi_y(U_z)\subseteq L_z\cap L_y. \tag{3}
$$
沿用上面的局部图等式即可。于是 $\delta=2$ 时一般的 $L_z=L_y$，进而 $\rho=2$。若 $\delta=1$，一般两平面相交，且 $\rho\le3$。事实上若一般两平面不同，固定一对一般平面 $L_1,L_2$，交于线 $J$，其和是 $J^\perp$。一般的第三个平面与二者均相交。若它含 $J$，由各向同性它落在 $J^\perp$ 中。否则它由与前两平面相交的不同直线张成，也落在 $J^\perp$ 中。这里可先选一般基，使涉及的各对同时落在所需开集，从而得到整个 $WM$ 的结论。这个估计覆盖 $m=3,\delta=1$。

下表中 $t$ 是公共核的实际余维，$B_j$ 一列给补空间上第三列出射的**精确秩**。

| 条件，均取 $c=k=2$ | $t$ | $(B_1,\ldots,B_t)$ |
|---|---:|---|
| $m=1$ | 2 | $(2,1)$ |
| $m=2,\ \delta=0,\ \rho\ge3$ | 2 | $(\rho,2)$ |
| $m=2,\ \delta=1,\ \rho=3$ | 3 | $(3,6,2)$ |

前两行在 $V$ 上的外次数 1 秩就是 $\rho$，外次数 2 的核对应于被整个 $V$ 杀死的系数。第二行中若有非零系数被杀，像至多二维，与 $\rho\ge3$ 矛盾。$m=2$ 且 $\rho\le2$ 时只使用 (1) 的上界。

第三行取一般基 $a,b$，令 $e_0$ 张成 $L_a\cap L_b$，并补成 $L_a=\langle e_0,e_1\rangle$，$L_b=\langle e_0,e_2\rangle$。$e_1,e_2$ 的辛配对非零，否则出现三维各向同性子空间。由
$$
 \langle wa,w'b\rangle=\langle w'a,wb\rangle
$$
知 $\phi_a,\phi_b$ 对 $e_1,e_2$ 的两个坐标泛函成比例。适当缩放后把它们写成同一泛函，连同两者各自对 $e_0$ 的坐标泛函恰成 $V^*$ 的基，因为公共核在 $V$ 中为零。取对偶基 $x,y,z$，乘法表是
$$
 xa=e_1,\quad xb=e_2,\quad ya=zb=e_0,\quad za=yb=0. \tag{4}
$$
外次数 2 的微分先投到 $e_1,e_2$ 分量，由含 $x$ 的源单项式贡献四维。余下 $a\otimes y\wedge z,b\otimes y\wedge z$ 又在 $e_0$ 分量独立贡献两维。外次数 3 的源只有两维，像由 $e_1,e_2$ 分量已能分开。

当 $r\ge2$ 且 $k=1,m=2,\rho\le1$ 时，公共核余维至多 2。直接取 $t=2$，两次像秩分别至多 $1,2$，故也可使用参数 $(c,\delta,s)=(1,1,1)$ 算出的上界 $(1,2)$，实际的 $\delta$ 可以更小。

## 3　第二列中的支撑与满像检验

记
$$
 X_q=E_3^{2,q},\quad A_q=\dim X_q,\quad
 Y_q=E_3^{5,q},\quad D_q=d_3^{2,q}:X_q\to Y_{q-2},\quad
 K_q=\dim\ker D_q=\dim E_4^{2,q}.
$$
第三页及其后的第二列没有入射。单收缩按分次符号与各页微分交换，参考[九维稿](NINE.md)。在 $X_q$ 中，收缩是在
$$
 Q_q(W)=(R^2\otimes\Lambda^q W)/\partial_0\Lambda^{q+1}W,\qquad
 \partial_0 u=\sum w_i\otimes\iota_i u
$$
中计算的。$w_i$ 是陈类空间的基。

**支撑事实。** 固定 $H\subset W$，把沿 $H$ 的零化子 $H^\perp\subset W^*$ 的各单收缩在 $X_q$ 中的共同核记为 $Z_q(H)$。当 $q\ge2$ 时，$Z_q(H)$ 正是仅用 $H$ 的外幂所得 $E_3^{2,q}(H)$ 在 $X_q$ 中的像，而且这张包含映射单射。

事实上，[投影核引理](FRONTIER.md)的证明适用于 $Q_q(W)$ 内的任一类。若代表元 $x$ 满足每个外侧坐标的 $\iota_i x=\partial_0 y_i$，再收缩一次并用 $\partial_0$ 在 $\Lambda^{q-1}W$ 上单射，得 $\iota_i y_j+\iota_j y_i=0$。逐个外幂单项式选 $y$ 使 $\iota_i y=-y_i$，即可把 $x$ 换成支撑在 $H$ 上的 $x-\partial_0 y$。该元仍是第二页循环。在仅用 $H$ 的复形中计算同一个微分，输出嵌入大复形，因而它也是小复形的循环。反过来若 $\partial_0 y$ 支撑在 $H$ 上，则外侧 $\partial_0\iota_i y=0$，故所有 $\iota_i y=0$，即 $y\in\Lambda^{q+1}H$，这也给出单射。对非有理方向，使用[实方向稿](ACTIVE.md)的过滤复形包含。

**命题 2。** 若 $m=k=2,\ \rho=4$，则
$$
 \boxed{\displaystyle d_{2,q,3}\le 2 K_{q-1}\qquad(q\ge3).}\tag{5}
$$

由 (3)，此时 $\delta=0$，可取余维二的公共核 $H$。在 $W=H\oplus V$ 上，奇数列的第二页微分只用 $V$ 方向，原因是 $H$ 消去 $M$ 并由对偶消去 $S$。第五列提出 $\Lambda H$ 后，$V$ 的外次数 0 被第三列的入射填满，外次数 2 由对偶消失。只剩外次数 1，其维数为 $8-2-2=4$。特别地，$V$ 的两个坐标收缩在 $Y$ 上都为零，小复形第五列 $E_3(H)$ 到 $Y$ 的映射也为零。于是 $D_q$ 在 $Z_q(H)$ 上消失。另一方面，两个坐标收缩把 $X_q$ 送入两份 $\ker D_{q-1}$，其联合核正是 $Z_q(H)$。由此
$$
 \operatorname{rank}D_q\le\dim X_q-\dim Z_q(H)\le 2K_{q-1}.
$$

## 4　双收缩为零时的密度

下面只假定存在独立的 $\alpha,\beta\in W^*$，使 $\iota_\alpha\iota_\beta$ 在所有 $Y_j$ 上为零。单收缩本身可以非零。令 $H=\ker\alpha\cap\ker\beta$，$h=r-2$，并写
$$
 M_j=h\binom hj-\binom h{j+1},\qquad P_j=M_j+2M_{j-1}.
$$

**命题 3。** 设 $3\le i<q\le h$。则
$$
 \boxed{\displaystyle (A_q-K_{q-2})P_i\le A_i P_q.}\tag{6}
$$

**证明。** 记 $F_j=\ker(\iota_\alpha\iota_\beta|_{X_j})$。因双收缩把 $X_j$ 送到 $\ker D_{j-2}$，有
$$
 A_j-K_{j-2}\le\dim F_j\le A_j .
$$
在 $F_j$ 上作两个单收缩，得到
$$
 0\longrightarrow Z_j(H)\longrightarrow F_j
 \longrightarrow Z_{j-1}(H)^{\oplus2}.
$$
将左项维数记成 $b_j$，最右箭头的像维数记成 $e_j$，于是 $\dim F_j=b_j+e_j$，且 $e_j\le2b_{j-1}$。

对 $j\ge4$，支撑事实及[八维稿第 2 节](EIGHT.md)给出
$$
 b_j\le \frac{M_j}{M_{j-1}} b_{j-1},\qquad
 e_j\le \frac{M_{j-1}}{M_{j-2}} e_{j-1}. \tag{7}
$$
第二个不等式用在 $Q_{j-1}(H)$ 的两份直和中。像空间在 $H$ 方向收缩下落入上一层的像，因为 $\iota_\alpha,\iota_\beta$ 与其他单收缩反交换。八维稿中投影收缩的正向平方和下界和反向上界都可逐份相加，再限制到这组稳定子空间，故分母的指标是 $j-1$。

由 $M_j/M_{j-1}=(h-j+1)/(j-1/j)$ 非增，$R_j=P_j/P_{j-1}$ 介于 (7) 中的两个比值之间。取 $\theta=R_j M_{j-2}/M_{j-1}\in[0,1]$。把 $e_j$ 的第二个上界即 (7) 乘以 $\theta$，把 $e_j\le2b_{j-1}$ 乘以 $1-\theta$，再加上 (7) 中的 $b_j$ 上界。由于
$$
 M_j/M_{j-1}+2(1-\theta)=R_j,
$$
得到 $\dim F_j\le R_j\dim F_{j-1}$。迭代即得 (6)。

### 三种适用情形

- 第 2 节表中前两行的 $V$ 为二维。令 $L=WM$，第五列提出 $\Lambda H$ 后，$V$ 次数 2 的循环系数正是 $L^\perp$，次数 0 的边界系数是 $L$。在第一行 $L$ 为 Lagrangian 平面，第二行 $L$ 为超平面或整个 $S$。两者都有 $L^\perp\subseteq L$，故双收缩为零。
- 第三行用 (4) 的 $x,y$ 坐标，公共核的余维为三，此处命题 3 的 $H$ 只取 $x^*,y^*$ 的共同核。在三维补空间中，外次数 3 的第五列循环是 $e_0\otimes x\wedge y\wedge z$ 的倍数。双收缩送到 $e_0\otimes z$，这是 $a\otimes y\wedge z$ 的边界。外次数 2 到 0 的双收缩由对偶也为零。直接看也可将循环的 $x\wedge y$ 系数记为 $u$，$x\wedge z$ 系数记为 $v$。微分的 $x$ 分量给出 $yu+zv=0$，与 $a$ 配对得 $\langle e_0,u\rangle=0$，故 $u\in e_0^\perp=WM$。
- 单方向也有相应估计。若 $\iota_\alpha Y=0$，令 $M'_j=(r-1)\binom{r-1}j-\binom{r-1}{j+1}$，则 $(A_q-K_{q-1})M'_i\le A_i M'_q$，$1\le i<q\le r,\ q\ge3$。事实上 $A_q-K_{q-1}$ 至多是 $Z_q(\ker\alpha)$ 的维数。用小复形的第二列从 $q$ 向下比较至 $i$，它在 $i\ge1$ 向大复形仍单射，不需要在 $i=1$ 认同共同核。特别地，$m=k=1$ 且 $WM\ne0$ 时，补方向只有一个，$L=L^\perp$，故满足此假设。

## 5　回代第三张表

由表中 $m=k=2,\ d_{3,1,2}=4$，可同时使用 (5)、(6)。取 $q=31$，表中给出
$$
 d_{2,31,3}=6\,934\,183\,461\,996,\qquad
 2K_{30}=659\,775\,227\,926 .
$$
仅这一处就不可能由主丛实现。另一个独立检验是第二列末页的外次数 45 和 46 的维数依次为 0 和 16。第二列此时没有新入射，仍可用八维稿的投影收缩比较，前一格为零时后一格也必须为零。

[复算程序](kernel49_check.py)只用 Python 标准库，在本目录运行 `python3 -S kernel49_check.py`。它在四张小乘法表上直接计算第二页秩，并通过分块矩阵的有理秩检验单收缩或双收缩在同调上的消失。对原第三表，(5) 在 47 个外次数中有 24 处失败，(6) 取 $q\le46,\ q-i\le11$ 的 418 行中有 86 处失败。程序中 `active` 生成 (1) 的整数行，等式选项只供有独立取等证明的分支使用。`offer` 与 `double` 分别生成 (5)、(6)。这些核验可以排除指定的形式秩表。处理所有其他表还需证明有限分支的覆盖与证书。


## 6　从双收缩到任意多个方向

前面的双收缩估计只用了两层。方向增加时，可以用相邻外次数的权重分布代替逐层猜测系数。

**命题 4。** 取 $J\subset W^*$，$\dim J=d$，令 $H=J^\perp\subset W$，$h=r-d$。若 $1\le e\le d$，且 $\Lambda^e J$ 在 $Y=\bigoplus_j E_3^{5,j}$ 上作用为零，置
$$
 M_v=h\binom hv-\binom h{v+1},\qquad
 P_j=\sum_{a=0}^{e-1}\binom da M_{j-a}.
$$
则 $e+1\le i<q\le h$ 时有
$$
 \boxed{\displaystyle
 \left(A_q-\binom de K_{q-e}\right)P_i\le A_i P_q.}\tag{8}
$$
这里的 $e$ 是每次取的收缩个数，$d$ 是可选方向的维数，允许 $e<d$。特别地，$d=e=2$ 就是 (6)。

**分层。** 对 $a=0,\ldots,e-1$，令 $F_{j,a}\subset X_j$ 是所有 $a+1$ 重 $J$ 收缩的共同核，$F_{j,-1}=0$。因 $D$ 与收缩按符号交换，
$$
 A_j-\binom de K_{j-e}\le\dim F_{j,e-1}\le A_j .
$$
把 $F_{j,a}$ 中元素送到其全部 $a$ 重收缩，得到单射
$$
 F_{j,a}/F_{j,a-1}
 \hookrightarrow \Lambda^a J^*\otimes Z_{j-a}(H).
$$
记像为 $L_{j,a}$。$a=0$ 时该映射就是 $Z_j(H)$ 上的恒等。沿 $H$ 的单收缩可任取延拓到 $W$ 的泛函，因为右边第二因子已经被 $J$ 消去。由反交换性，这些收缩把 $L_{j,a}$ 送入 $L_{j-1,a}$。而沿 $J$ 的收缩把 $F_{j,a}$ 送入 $F_{j-1,a-1}$，在上述表示中就是在第一因子 $\Lambda^a J^*$ 上收缩，差一个整体符号。

因此，对 $e+2\le j\le h$ 有
$$
 \frac{\dim L_{j,a}}{M_{j-a}}\le
 \frac{\dim L_{j-1,a}}{M_{j-1-a}},
 \qquad
 a\dim L_{j,a}\le (d-a+1)\dim L_{j-1,a-1}\quad(a\ge1).
$$
第一式与 (7) 的直和论证相同，此时 $j-1-a\ge2$，可使用支撑事实。第二式是普通外幂上的单收缩比较，前向平方和为 $a$，反向平方和不超过 $d-a+1$。

**权重比较。** 设
$$
 u_{j,a}=\frac{\dim L_{j,a}}{\binom da M_{j-a}},\qquad
 p_{j,a}=\frac{\binom da M_{j-a}}{P_j}\qquad (0\le a<e).
$$
则 $u_{j,a}\le u_{j-1,a}$，在 $a\ge1$ 时还满足 $u_{j,a}\le u_{j-1,a-1}$。可取两个随机整数 $B_{j-1},B_j$，分别有权重 $p_{j-1,*}$ 与 $p_{j,*}$，使
$$
 B_{j-1}\le B_j\le B_{j-1}+1 .
$$
事实上 $p_{j,a}/p_{j-1,a}$ 随 $a$ 非减，由 $M_v/M_{v-1}$ 随 $v$ 非增可知。因此两分布的差从非正变到非负，新分布的每个前缀和不大于旧分布。再把旧分布整体右移一格，在共同支撑上有
$$
 \frac{p_{j,a}}{p_{j-1,a-1}}=\frac{P_{j-1}}{P_j}\frac{d-a+1}{a}.
$$
这个比值非增，最左格只在新分布中出现，最右格只在右移后的旧分布中出现，故新分布前缀和不小于右移后的旧分布。用同一个均匀随机数按两个原分布的累计概率取分位点，即得所需的两个整数。$e=1$ 时两者都为零。

于是 $u_{j,B_j}\le u_{j-1,B_{j-1}}$，取期望说明 $\dim F_{j,e-1}/P_j$ 非增，迭代即得 (8)。

**适用条件。** 若 $H$ 消去 $M$，则提出 $\Lambda H$ 后，第五列在补方向最高外次数 $d$ 的循环系数为 $(WM)^\perp$，在外次数 0 的边界系数为 $WM$。所以只要 $(WM)^\perp\subseteq WM$，即可取 $e=d$。若两端之间还存在空层，有时可以减少 $e$。例如 $k=1,m=2,\rho=1$ 且公共核余维二时，可取 $xa=yb=u$，$xb=ya=0$，其中 $x,y$ 为补方向，$a,b$ 是 $M$ 的基，$u$ 张成 $WM$。第三列的两次秩为 $1,2$，由对偶第五列在补方向上的三格维数依次为 $1,0,1$，故可取 $d=2,e=1$。当公共核余维一且 $\rho=1,k=1$ 时，同一判据可取 $d=e=1$。

这节推广与第 5 节原表的排除互相独立。程序另以整数检查两组前缀和的方向，以及 $d=e=2$ 的特化。

