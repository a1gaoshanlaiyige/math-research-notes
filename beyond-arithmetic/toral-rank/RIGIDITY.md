# 最大矩阵秩取等时的完整分解

设 $W$ 为 $n\ge1$ 维实或复向量空间，$M:W\to\operatorname{Hom}(A,B)$ 为线性映射。设 $V_j$ 为 $M$ 的第 $j$ 个 Koszul 收缩矩阵的秩，$v_j=V_j/\binom nj$。见[秩向量手稿](RANKCONE.md)。该文给出
$$
 \max_w\operatorname{rank}M(w)\ \ge\
 \frac{2}{n(n+1)}\sum_{j=1}^n(n+1-j)v_j. \tag{1}
$$
这里证明取等时的逆向结构定理。所有向量空间有限维。

**定理（工作稿）。** (1) 取等，当且仅当删去共同核、将目标缩至全部像之和后，可以对源和靶分别作一次固定的换基，使整个矩阵族具有形式
$$
 \boxed{\displaystyle
 M(w)=\bigoplus_{d=1}^n (w\wedge -)\otimes 1_{C_d}:
 \bigoplus_{d=1}^n\Lambda^{d-1}W\otimes C_d
 \longrightarrow\bigoplus_{d=1}^n\Lambda^d W\otimes C_d .}\tag{2}
$$
重数 $c_d=\dim C_d$ 唯一。这里不需要给矩阵取多份直和，也不预设秩向量在一条极射线上。一个数值等式同时约束了全部矩阵的公共基。

## 1　由等号得到每个超平面的分解

充分性已由[秩向量手稿第 3 节](RANKCONE.md)给出。以下假设取等。把源除以共同核，将靶取为全部像之和，这不改变各个秩。对 $n$ 归纳，$n=1$ 时由单个矩阵的标准形即得。

设 $n\ge2$。由[秩向量手稿式 (5)、(6)](RANKCONE.md)，有唯一一组非负有理数 $c_d$，使各个秩等于标准块 $M_d(w)=w\wedge-$ 的秩以 $c_d$ 为权的和。先说明重数全为整数。由同文第 3 节的取等推论，每个 $k$ 维子空间上的全部秩都等于标准块按这些权重给出的秩。特别地，记 $B_U=\sum_{w\in U}M(w)A$，则
$$
 \dim B-\dim B_U=\sum_{d=1}^{n-k}\binom{n-k}d c_d .
 \tag{3}
$$
这是因为标准块的相应商就是 $\Lambda^d(W/U)$，而 $\dim B=V_1$。$k=0$ 时同样成立。按 $n-k=1,\ldots,n$ 递增，(3) 每次新增一个系数为 1 的未知数，故 $c_d$ 均为整数。

固定 $W=U\oplus \mathbb F e$，$m=\dim U=n-1$。每个超平面都取等，故由归纳假设，$M|_U$ 可以化为外乘块。把相对于 $U$ 的共同核及靶补空间一并保留，可写成
$$
 A=\bigoplus_{p=0}^m\Lambda^p U\otimes L_{p+1},\qquad
 B=\bigoplus_{p=0}^m\Lambda^p U\otimes L_p,\qquad
 \dim L_i=c_i+c_{i+1}\quad(0\le i\le n).
 \tag{4}
$$
其中 $c_0=c_{n+1}=0$。此时 $M(u)$ 为左外乘 $u$。这些重数可将每个标准块按系数外幂是否含 $e$ 分解读出。也可由 $U$ 上各个秩的唯一分解及 $\dim A=V_n,\ \dim B=V_1$ 得到。$L_n,L_0$ 分别对应 $U$ 的共同核和未被命中的靶。

## 2　最后一个矩阵逐块是右外乘

置 $N=M(e)$。所有非零参数的秩相同，这是第 1 节用在直线上的结论。给定非零 $u\in U$，有
$$
 N\ker M(u)\subseteq\operatorname{im}M(u). \tag{5}
$$
直接把 $M(u)$ 化成单位块与零块，沿 $M(u)+tN$ 对大一阶子式求导即可。

从 $A$ 的外次数 $p$ 到 $B$ 的外次数 $q$ 取任一系数分量 $T:\Lambda^pU\to\Lambda^q U$。式 (5) 说 $T$ 把含因子 $u$ 的向量送到仍含 $u$ 的向量，对每个 $u$ 都成立。于是 $q<p$ 时 $T=0$，$q\ge p$ 时 $T$ 必为右外乘一个固定的 $q-p$ 次形式。

证明这个断言。取 $U$ 的基，对 $p$ 元组 $I$，$T(e_I)$ 必须包含 $I$ 的每个因子，故可写为
$$
 T(e_I)=\sum_{J\cap I=\varnothing} a_{I,J}\, e_I\wedge e_J,\qquad |J|=q-p.
$$
固定 $J$，若 $I$ 仅换去一个基向量 $e_i$ 并加入 $e_l$，将 $e_i,e_l$ 都排在各自外积首位，再对 $e_i+e_l$ 使用 (5)，可知两个系数相等。确实，在模掉 $e_i+e_l$ 后这两项互相抵消，其余项或者含两个方向而消失，或者具有不同的剩余指标。所有避开 $J$ 的 $I$ 可经此类交换相连。因此系数只依赖 $J$。$p=0$ 时直接取 $T(1)$。

用 $i=p+1$ 记源重数的下标。$N$ 由一组系数给出
$$
 N_i^k:L_i\longrightarrow\Lambda^k U\otimes L_{i+k-1},
 \qquad 1\le i\le n,\quad 0\le k\le n-i.
$$
作用在外幂上时，输入外积总是放在这些形式的左边。记 $d_i=N_i^0:L_i\to L_{i-1}$。以下组合 $d$ 与高次项时，对形式因子默认取恒等。

## 3　对角块的秩可以单独读出

把第 $j$ 个 Koszul 收缩矩阵按是否带有 $e$ 的外幂拆开，此处拆的是收缩所在的外幂，和 (4) 的系数外幂不同。其对角块为 $D_j(U)$ 和 $\pm D_{j-1}(U)$，非对角块为 $N$ 张量恒等。因此
$$
 V_j(W)-V_j(U)-V_{j-1}(U)
 =
 \operatorname{rank}\left(\ker D_{j-1}(U)
 \xrightarrow{\,N\otimes1\,}\operatorname{coker}D_j(U)\right).
 \tag{6}
$$
这是对角块消元，$j=1,n$ 也成立。

由[外乘块满秩公式](RANKCONE.md)，左侧核只可能在系数外次数 $p\ge j-1$ 上非零。右侧余核只可能在系数外次数 $q\le j-1$ 上非零。第 2 节又给出 $q\ge p$，故实际只用到 $p=q=j-1$，即 $d_j$。

在 $\Lambda^{j-1}U\otimes\Lambda^{j-1}U$ 上，记 $E$ 为从第二份向第一份转移一个外因子的求和算子，$F=E^*$。由 $FE-EF=0$ 在此双次数成立，$\ker E=\ker F=(\operatorname{im}E_{\rm in})^\perp$，这里 $E_{\rm in}$ 是从相邻双次数进入的转移。故 (6) 右边是 $\dim\ker E\cdot\operatorname{rank}d_j$，其中 $\dim\ker E>0$，例如同一基单项式的两个副本张量即在核中。

对重数为 $c_i$ 的标准直和，(6) 左边完全相同，而标准直和中 $d_j$ 的秩为 $c_j$，因为 $e$ 把不含它的系数送到含它的那一份。故
$$
 \operatorname{rank}d_j=c_j \quad(1\le j\le n).
 \tag{7}
$$

## 4　二阶变形给出相邻块之间的关系

以下所有换基均保持 $M|_U$ 的形式不变。将 $N_i^k$ 的右外乘公式也用于比原来少一个外因子的输入，以 $\widehat N$ 记此操作。若 $i\ge2$，$z\in\Lambda^{i-2}U\otimes L_i$，则 $\widehat N z\in A$，因为其目标重数下标恰比外次数多 1。此时 $M(u)$ 的核中有向量 $u\wedge z$，而
$$
 N(u\wedge z)=u\wedge\widehat N z .
$$
故 $u\wedge z-t\widehat N z$ 在 $M(u)+tN$ 下的像模 $t^2$ 为零。

由于此矩阵在 $t=0$ 附近秩恒定，该一次近似总能延长到二次。具体地，选在零点可逆的最大阶子式，把核写成其余自由坐标的图，图映射的系数是零点正则的有理函数。令自由坐标取给定的一次近似，解出的其余坐标到一次也必与给定近似一致。因此 $N\widehat N z\in\operatorname{im} M(u)$。这对每个非零 $u$ 成立。

凡外次数小于 $m$，能被 $U$ 中每个非零向量整除的外积只能是零。取外次数 $i-2$ 的项，得到 $d_{i-1}d_i=0$。结合 (4)、(7)，有正合列
$$
 0\longrightarrow L_n\xrightarrow{d_n}L_{n-1}\longrightarrow\cdots
 \longrightarrow L_1\xrightarrow{d_1}L_0\longrightarrow0 .
 \tag{8}
$$

更一般地，假定 $N$ 的次数 $1,\dots,k-1$ 各项已经消去，$k\ge1$。令 $R_i=N_i^k$。在 $N\widehat N z$ 中取外次数 $i-2+k$，它对 $2\le i\le n-k$ 严格小于 $m$，因此
$$
 d_{i+k-1} R_i+R_{i-1}d_i=0 \qquad(2\le i\le n-k).
 \tag{9}
$$
这里从外积后为零回到系数为零，用到任一非零 $k$ 次形式都能与某个 $i-2$ 次形式外乘非零。公式中没有换序两份正次数形式，因其中一项总是零次。

## 5　消去所有高次项

另有一个来自 $N$ 的秩的条件。由 (7)，$N$ 的对角块秩之和为
$$
 \sum_{i=1}^n\binom{n-1}{i-1}c_i=\operatorname{rank}N ,
$$
等号来自直线限制的秩。这迫使
$$
 R_1(\ker d_1)\subseteq\Lambda^k U\otimes\operatorname{im}d_{k+1}.
 \tag{10}
$$
确实，按外次数递减过滤源和靶，像在各层的首项空间至少包含对角块的像。总维数相等，故各层都恰好等于对角块的像。对零外次数的 $\ker d_1$，次数 $k$ 的像是最低可能非零项。这就证明 (10)，特别覆盖 (9) 为空的最后一步。

构造映射 $T_i:L_i\to\Lambda^kU\otimes L_{i+k}$，$0\le i\le n-k$，使
$$
 d_{i+k}T_i=R_i+T_{i-1}d_i\qquad(1\le i\le n-k).
 \tag{11}
$$
先按 $d_1$ 的一个线性截面定义 $T_0$，使 $T_0d_1$ 在该截面的像上抵消 $R_1$。由 (10)，右端于是可沿 $d_{k+1}$ 提升，得到 $T_1$。若已构造到 $T_{i-1}$，对右端施以 $d_{i+k-1}$，由 (9)、前一步的 (11) 及 $d_{i-1}d_i=0$，结果为零。由 (8) 正合即可继续。

令 $T_A,T_B$ 在 (4) 的两组空间上按同一组 $T_i$ 右外乘，越界取零。二者均严格提高外次数，且 $T_B M(u)=M(u) T_A$。因此作换基
$$
 M(w)\longmapsto (1+T_B) M(w) (1+T_A)^{-1}
$$
不改变 $M(u)$。在 $N$ 中，次数 $k$ 的新项恰为 $R_i+T_{i-1}d_i-d_{i+k}T_i=0$。低于 $k$ 的项不变。依次处理 $k=1,\ldots,n-1$，最后只剩 $d_i$。

取 (8) 的线性分裂，得 $L_i\simeq C_i\oplus C_{i+1}$，$d_i$ 从第一份恒等到 $L_{i-1}$ 的第二份，其他为零。将它们代回 (4)，恰好是 $W=U\oplus\mathbb F e$ 上各个外乘块的分解。具体地，用含 $e$ 的项把 $e$ 放在外积最右端，$e\wedge a=(-1)^{i-1}a\wedge e$ 的固定符号可在每个 $C_i$ 的含 $e$ 部分同时调整。这就证明了 (2)。

[复算程序](rigidity_check.py)从标准块出发，作保持超平面作用的非平凡混合换基，再逐阶恢复对角块。它检验第 4、5 节的符号和消元算法。一般情形依赖上面的证明。

## 6　应用到对称双线性映射

设 $A=W$，且 $M(w)u=M(u)w$。若 $M\ne0$，则 (1) 取等当且仅当存在非零 $b\in B$ 和非退化对称双线性型 $\varphi$，使
$$
 M(w)u=\varphi(w,u)b .
$$

若有等号，则共同核为零，因其中的非零向量 $u$ 会使 $M(u)=0$，而非零参数的秩相同。由 (2) 在某一个重数坐标投影，写该分量为 $w\wedge P(u)$，其中 $P:W\to\Lambda^{d-1}W$ 是线性映射。若 $d<n$，对称性给出 $w\wedge u\wedge P(u)=0$ 对每个 $w$ 成立，因而 $u\wedge P(u)=0$。当 $d=1$ 时已知 $P=0$。当 $2\le d<n$ 时，第 2 节的右外乘论证给出 $P(u)=u\wedge z$，此时分量交替又对称，只能为零。所以仅有 $d=n$ 的块。由源维数知其重数为 1，故像张成一条线，共同核为零正是所述非退化性。反过来，固定一组顶外积坐标，用 $W$ 与 $\Lambda^{n-1}W$ 的完美配对即可将任一个这样的型写成 $M_n$。

特别地，若陈类空间等于整个二次上同调，则第二列的杯积只要像张成至少二维，最大秩估计 (1) 就一定是严格不等式。把各个 $V_j$ 换成下界仍有严格性。关于何时有与维数无关的正差值，见[对称映射的定量估计](SYMMETRIC.md)。
