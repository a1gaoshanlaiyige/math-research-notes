# 奇次乘法的非退化商与秩 51 的 $b_5\ge6$ 分支

**命题（工作稿）。** 在[秩 49、50 稿](FINITE49.md)的十维有理 Poincaré 对偶、$H^1(B;\mathbb Q)=0$ 和主环面丛假设下，若独立秩为 51 且 $b_5(B)\ge6$，则总空间的总 Betti 数严格大于 $2^{\dim T}$。下述证明包括 24 条可复核的整数证书，尚未外审。

沿用[有限覆盖归约](EIGHT.md)，余下把独立秩写作 $r$。记 $R=H^*(B;\mathbb R)$，$W\subset R^2$ 为陈类空间，$M=R^3$，$S=R^5$，$\dim M=m$，$\dim S=2k$。这里的乘法表
$$
 B: W\times M\longrightarrow S
$$
满足
$$
 \langle B(w,x),B(v,y)\rangle
 =\langle B(v,x),B(w,y)\rangle . \tag{1}
$$
配对为 $S$ 上的辛形式，等式来自偶次因子的交换。把乘法表与外代数上的单收缩合成，得 $M\otimes\Lambda^qW\to S\otimes\Lambda^{q-1}W$，其秩为 $d_{3,q,2}$。把所有系数共同杀掉的方向称作公共核，其余维称作活跃维数。公共核有 $r-t$ 个独立方向时，可只保留 $t$ 个方向，再按二项式卷积。约定 $\binom nj=0$ 当 $j<0$ 或 $j>n$。

一般性的改进有两步。先把乘法像的根基分离出去。非退化商里，移动核的二次应用将活跃维数控制在只依赖商维数的范围。主项的端点还迫使一个固定超平面上的乘法由交替形式给出。最后再把根基加回，保留分量之间的约束。

## 1　非退化商的活跃维数

记 $L=WM$，$D=L\cap L^\perp$，$\dim D=d$，$\dim L/D=2u$。由 $L\subset D^\perp$ 有 $d+u\le k$。以下两节用 $\phi_z(w)$ 表示 $B(w,z)$ 在 $L/D$ 中的像。它们仍满足 (1)，且在非退化空间 $L/D$ 中共同张满。若 $u=0$，商的活跃维数为零。设 $u>0$，置
$$
 L_z=\phi_z(W),\qquad U_z=\ker\phi_z,\qquad
 c=\max_z\dim L_z,\qquad
 \delta=\operatorname{rank}(\phi_y|_{U_z})\quad(z,y\text{ 一般}).
$$
“一般”指在非空 Zariski 开集内选取。各 $L_z$ 各向同性，故 $1\le c\le u$。记商的活跃维数为 $a$。

**引理 1。** 有
$$
 a\le c+\frac{\delta(\delta+1)}2,\qquad
 \delta\le\max(0,c-2). \tag{2}
$$

**证明。** 一般 $z$ 处写 $U=U_z$，$F_y=\phi_y|_U$。由最大秩矩阵的切向条件，
$$
 F_y(U)\subset L_z\cap L_y .
$$
所用切向条件为，若 $A+tB$ 对所有 $t$ 秩至多 $\operatorname{rank}A$，则 $B(\ker A)\subset\operatorname{im} A$。对 $A$ 选可逆的最大子式，再取所有多一行一列的子式的一次项即可。参见[移动核稿第 1 节](KERNEL49.md)。

现在对线性族 $y\mapsto F_y$ 再用一次。选若干一般 $y_i$，令 $D_i=\operatorname{im}F_{y_i}$。有
$$
 F_{y_j}\left(\bigcap_{i<j}\ker F_{y_i}\right)
 \ \subset\ \bigcap_{i\le j}D_i.
$$
一般 $y$ 的像 $\operatorname{im}F_y$ 没有非零公共向量。否则该向量落在所有一般 $L_y$ 中，由各向同性与它们的和正交，违背非退化性。因此可逐个选择一般 $y_i$ 使右侧交维数从 $\delta$ 起，只要尚未为零就严格下降。交为零后可继续添加一般向量使之张满 $M$。在 $U$ 上逐次切核一共至多切掉 $\delta+(\delta-1)+\cdots+1$ 维，得第一式。

取补空间 $W=U\oplus P$，用 $\phi_z$ 识别 $P$ 与 $L_z$。线性族
$$
 C_y(p,p')=\langle\phi_z(p),\phi_y(p')\rangle
$$
由 (1) 对称，且 $\phi_z^{-1}F_y(U)\subset\ker C_y$。由 $L_y$ 张满及 $\phi_y(U)\subset L_z$，所有 $C_y:P\to P^*$ 的像共同张满 $P^*$。故 $c=1$ 时 $\delta=0$。若 $c\ge2$，一族秩至多一的对称矩阵不可能有此性质。事实上两个独立像直线上的秩一对称矩阵相加已是秩二。于是 $c-\delta\ge2$。证毕。

除 $c=u\ge3,\ \delta=u-2$ 的情形外，(2) 给出
$$
 a\le b_0=u+\binom{u-2}{2}. \tag{3}
$$
因此可在 $b_0$ 个方向上对商取逐格秩上界
$$
 P_i=\min\left(2u\binom{b_0}{i-1},\ m\binom{b_0}i\right). \tag{4}
$$
此式也用于 $u=0$，此时只有 $P_0=0$。

## 2　极端情形中的共同超平面

**引理 2。** 若 $c=u\ge3,\ \delta=u-2$，则存在超平面 $W_0\subset W$ 和拉格朗日子空间 $T\subset L/D$，使 $\phi_y(W_0)\subset T$ 对所有 $y$ 成立。写 $W=W_0\oplus\mathbb R h$，则
$$
 M\longrightarrow T^*,\quad y\longmapsto
 \langle\,\cdot\,,\phi_y(h)\rangle|_T
$$
满射。记核为 $M_1$，取补空间 $M_0$。于是 $m\ge u$，$\phi_{M_1}(W_0)=0$，并且 $W_0$ 上的有效方向嵌入 $\Lambda^2 M_0^*$。

**证明。** 先证 $C_y$ 有共同线性因子。由引理 1 的证明，一般 $C_y$ 秩恰为二。取其中之一并按可逆块和核写成 $\operatorname{diag}(A,0)$。其余每个 $C_y$ 按相同分块写成
$$
 \begin{pmatrix}E&B'\\ (B')^t&0\end{pmatrix}.
$$
右下块为零仍由切向条件。对两者的线性组合取 Schur 补，得
$$
 (B')^t A^{-1}B'=0,\qquad
 (B')^t A^{-1}E A^{-1}B'=0.
$$
因共同核为零且 $u>2$，一般 $B'\ne0$。其像落在二维非退化形式 $A^{-1}$ 的一条各向同性直线上。这样的直线至多两条，$B'$ 的线性空间不能为两个真子空间之并，故可固定同一条直线 $\mathbb R\ell$。把 $\ell$ 看作在后块上为零的泛函。第二个等式说明 $E$ 在前块的 $\ker\ell=\mathbb R A^{-1}\ell$ 上限制为零。由一般性，这些结论对全族成立。于是每个 $C_y$ 都在 $H\times H$ 上为零，其中 $H=\ker\ell\subset P$。

取拉格朗日分解 $L/D=P\oplus P^*$，首项为 $L_z$，记 $\phi_y|_P=(A_y,C_y)$。对 $p\in H$ 写 $C_y(p)=\lambda_y(p)\ell$。各 $\lambda_y$ 张满 $H^*$，因为 $C_y$ 的像共同张满 $P^*$。由 $L_y$ 各向同性，$\ell A_y|_H$ 与 $\lambda_y$ 成比例。比例系数可取与 $y$ 无关的常数 $\theta$。确实，对两个 $\lambda_y$ 独立的向量考察它们的和即得相同比例，再对任意向量与这两个向量分别求和即可，包括 $\lambda_y=0$ 的情形。

一般 $C_y$ 的核含于 $H$，故 $F_y(U)\subset H$ 对所有 $y$ 成立。取 $\ell(p_0)=1$，则
$$
 W_0=U\oplus H,\qquad T=H\oplus\mathbb R(\theta p_0,\ell)
$$
满足要求。$T$ 是拉格朗日子空间，因所有像张满 $L/D$，余下的 $h$ 方向在 $(L/D)/T\simeq T^*$ 上满射。对 $w\in W_0$，(1) 说明
$$
 (x,y)\longmapsto \langle\phi_x(w),\phi_y(h)\rangle
$$
是交替形式。它在第二个变量上消去 $M_1$，故在第一个变量上也消去 $M_1$。由满射性即得 $\phi_{M_1}(W_0)=0$。此外，交替形式为零等价于 $w$ 是公共核方向。证毕。

令 $w=\binom u2$，用 $w$ 个方向补足 $W_0$ 的有效方向，再保留 $h$，取 $b=w+1$。外次数 $i$ 中，$M_0$ 系数且含 $h$ 的源维数为 $u\binom w{i-1}$。剩余非零部分只来自 $M_0$ 系数且不含 $h$ 的源，以及 $M_1$ 系数且含 $h$ 的源。它们的像都在 $T\otimes\Lambda^{i-1}\mathbb R^w$ 中。因此可取
$$
 P_i=u\binom w{i-1}+
 \min\left\{u\binom w{i-1},\ u\binom wi+(m-u)\binom w{i-1}\right\}. \tag{5}
$$

## 3　加回根基与对偶扣除

给定 $d,u$ 和商的某个上界表 $P$，记其方向数为 $b$，取
$$
 e=md,\qquad t=b+e .
$$
在此要求 $t\le r$，程序对每张使用的表均作检查。对 $0\le j\le t$ 定义
$$
 Q_j=\sum_{i=0}^b \left[
 P_i\binom e{j-i}+
 \min\left\{
 \left(m\binom bi-P_i\right)\binom e{j-i},
 \ d\binom bi\binom e{j-i-1}
 \right\}\right]. \tag{6}
$$

**引理 3。** 可在 $t$ 个方向上使用 $Q_j$ 作为原乘法表的秩上界，并在卷积前扣除同一对偶格不能重复占用的部分。

**证明。** 在 $L$ 中给 $L/D$ 选线性截面，把 $B$ 分成商分量和 $D$ 分量。先在商的公共核内选 $r-b$ 维子空间 $K$。只对 $D$ 分量作一般的任意小扰动，使
$$
 K\longrightarrow\operatorname{Hom}(M,D)
$$
满射。维数条件保证可以这样做。由于 $D$ 与整个 $L$ 正交，这个扰动仍满足 (1)。任一给定微分的秩在扰动趋向原表的极限中只能下降，故只需估计扰动后的秩。这里对双线性表所作的变动无需来自新的上同调环。

把 $K$ 分解为满射的核与一个 $e$ 维补空间 $E$。借助上述满射，可把 $K$ 在 $W$ 中的补空间换成 $V$，使 $D$ 分量在 $V$ 上为零。$V$ 维数为 $b$，商表在 $V$ 上的各次秩与原先补空间上相同。$K$ 内余下的 $r-t$ 个方向在两分量上全零。于是只需计算 $V\oplus E$ 上的秩。

在 $V$ 次数 $i$、$E$ 次数 $j-i$ 的源上，设只看 $V$ 的商表秩为 $p_i$。先投向商，像维数为 $p_i\binom e{j-i}$。在此核上继续看 $D$ 分量，源核与目标的维数分别为
$$
 \left(m\binom bi-p_i\right)\binom e{j-i},\qquad
 d\binom bi\binom e{j-i-1}.
$$
所得总上界关于 $p_i$ 单调不减，代入 $P_i$ 并相加得 (6)。

设实际的 $t$ 方向秩为 $q_i$。由 (1)，第三列到第五列的微分复合其辛对偶为零。具体地，复合的各项按两次收缩的反交换性抵消。同一第五列目标格上的入射与出射因而满足
$$
 q_i+q_{t+2-i}\le 2k\binom t{i-1}.
$$
这一步只用 (1) 和外幂对偶，故对扰动也有效。令 $j=t+2-i$，对 $2\le i\le j\le t$ 令
$$
 \epsilon_i=\frac{\max(0,Q_i+Q_j-2k\binom t{i-1})}{1+\mathbf1_{i=j}} .
$$
当 $i=j$ 时分子为偶数。卷积时两格总共至少损失 $\epsilon_i$ 份较小的权重，因此
$$
 \boxed{\displaystyle d_{3,q,2}\le
 \sum_{i=0}^t Q_i\binom{r-t}{q-i}
 -\!\!\sum_{\substack{2\le i\le j\le t\\i+j=t+2}}
 \epsilon_i\min\left\{\binom{r-t}{q-i},\binom{r-t}{q-j}\right\}.} \tag{7}
$$
证毕。

固定 $m,k$，让 $d,u$ 遍历非负整数且 $d+u\le k$。每次取 (4)，当 $3\le u\le m$ 时再取 (5)。以下两种单列处理的情形从相应枚举中剔除。对候选表按 (7) 逐外次数取最大值，所得约束对其并集成立。

## 4　$k=3$ 的两个单列分支

两种情况都是 $u=k=3$，故 $d=0$，$WM=S$。所有第五列的说法都可先在有效方向上验证，因公共核也消去第五列的第二页出射，剩余方向只需张量上外幂。

**$m=2$。** 引理 2 要求 $m\ge3$，故 (3) 适用，至多三个有效方向。满像要求至少三个方向，在补空间上用 (4) 得到 $(0,6,6,2)$。第五列第三页的外次数零被入射填满，外次数三由对偶也消失。三个有效方向中任意双收缩因此都为零，可用[移动核稿式 (8)](KERNEL49.md) 中的 $(d,e)=(3,2)$。本例从 (4) 的统一枚举中剔除。

**$m=3$ 且适用引理 2。** 此时 $M=M_0$。若活跃维数至多三，仍由 (4) 覆盖。现设活跃维数四，把 $W_0$ 除去公共核后记作 $V$。引理 2 给出的 $V\to\Lambda^2 M^*$ 为同构。可给 $h$ 加上一个 $V$ 向量使 $hM$ 各向同性。确实，加上 $v$ 后，$hM$ 上的交替配对恰增加两倍对应于 $v$ 的交替形式。于是 $S=hM\oplus T$ 为拉格朗日分解。

取 $M$ 上的体积形式，将 $V$ 识别为 $M$，$T$ 识别为 $M^*$。相差一个总符号，乘法即为
$$
 hx=x\in hM,\qquad vx=v\wedge x\in\Lambda^2 M\simeq T.
$$
写 $\partial_j:M\otimes\Lambda^j V\to T\otimes\Lambda^{j-1}V$ 表示只用 $V$ 的微分。$\partial_1$ 满射，$\partial_2$ 在两边识别为 $\operatorname{End}(M)$ 后是 $A\mapsto A-\operatorname{tr}(A)I$，可在 $x\otimes(v\wedge w)$ 上直接检验。因此 $\partial_2$ 可逆，而 $\partial_3$ 由与单收缩反交换也单射。加上含 $h$ 的源，其在 $hM$ 分量上已单射，故得到**精确**秩表
$$
 (0,6,18,12,3). \tag{8}
$$
这里未使用扰动，对该表卷积取等。

还要证明沿 $h$ 的坐标收缩在 $E_3^{5,*}$ 上为零。在 $hM,T$ 分量上，把第五列第二页元素写为
$$
 (a+h\wedge b,\ c+h\wedge f)
$$
其中 $a,b$ 以 $M$ 为系数，$c,f$ 以 $T$ 为系数，外幂只用 $V$。由两个拉格朗日子空间各自配对为零及 (1)，第五列出射在 $hM$ 分量上只沿 $V$ 作用，并且在 $R^7\simeq M^*\simeq T$ 下就是 $\partial$，至多差整体符号。在 $T$ 分量上只沿 $h$ 作用。故循环条件给出 $\partial b=0$ 和 $f=\pm\partial a$。缩去 $h$ 后的 $(b,0)$ 是第三列 $h\wedge b$ 的边界，$(0,f)$ 也是第三列的边界。由此可用[移动核稿式 (8)](KERNEL49.md) 中的 $(d,e)=(1,1)$。此分支取代 $m=k=3$ 时 (5) 的统一估计。

## 5　独立秩 51 的复核

取 $r=51$，基础不等式由[跨层分层稿](TRANSFER.md)的 `load_model` 在关闭浮点搜索时生成，加上[秩 49、50 稿](FINITE49.md)的后页循环和窗口行。固定 $k$ 时再加入原有的第三列约束。下表每个端区间各用一条证书，中间每个 $m$ 值先用一条 (7) 的统一证书。额外两条在第 4 节说明。

| $k$ | 低端 | 中间值 | 高端 | 证书数 |
|---|---|---|---|---:|
| 3 | $m\le1$ | $2,3,4$ 及两条例外 | $m\ge5$ | 7 |
| 4 | $m\le3$ | $4,5$ | $m\ge6$ | 4 |
| 5 | $m\le4$ | $5,6$ | $m\ge7$ | 4 |
| 6 | $m\le5$ | $6$ | $m\ge7$ | 3 |
| 7 | $m\le6$ | $7$ | $m\ge8$ | 3 |
| 8 | $m\le8$ | 无 | $m\ge9$ | 2 |
| $\ge9$ | 所有 $m$ | 无 | 无 | 1 |

[验证器](moving51_check.py)只用 Python 标准库，读入[证书](moving51.cert)的非负权重和插值节点，按有理数重建所有插值行，以[整数对偶验证](dual_check.py)计算下界。在本目录运行 `python3 -S moving51_check.py`。另有[可选搜索器](moving51_search.py)，需要 SciPy。24 个严格下界中的最小值来自 $m=k=4$，为
$$
 \frac{1719519181448555527671906304}{762939453125}
 > 1.000891\cdot 2^{51}.
$$
本节只覆盖 $k\ge3$，其证书不依赖 $k\le2$ 分支所用的新约束。
