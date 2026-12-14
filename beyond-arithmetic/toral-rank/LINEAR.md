# 十维底空间上奇次上同调占小比例时的有效下界

设 $T^r\to X\to B$ 为主丛，$B$ 是连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。设 $b_i$ 为有理 Betti 数，$b$ 为其总和，令

$$
 n=b_2(B),\qquad h=2b_3(B)+b_5(B)=\dim H^{\rm odd}(B;\mathbb Q),
 \qquad \varepsilon=10^{-12}.
$$

**定理（工作稿）。** 若 $h\le\varepsilon n$，则 $b(X)\ge 2^r$。更精确地，

$$
 \boxed{\displaystyle n\ge6,\quad h\le 10^{-12}n
 \quad\Longrightarrow\quad b(X)>(1+10^{-12})\,2^r.}
 \tag{1}
$$

第 6 节将 (1) 的假设放宽至 $h\le10^{-10}n$，并在 $n\ge10^{10}$ 时把余量提高到 $10^{-11}$。这对所有环面维数和陈类秩一致成立，没有对 $b_4(B)$ 或形式性加条件。常数保守。例如只要 $h>0$，假设就已经要求 $n$ 极大。定理的意义是允许 $h$ 随 $n$ 按固定正比例增长，并给出不随 $n$ 衰减的余量。若 $h=o(n)$，任意这样的序列最终都落入 (1)。例如上一条[幂次估计](AMPLIFICATION.md)所需的 $h=O(n^{0.98})$ 就属于这个范围。一般问题的背景见 [Zoller 讲义，猜想 1.3](https://www.math.ku.dk/english/calendar/events/rank-conjectures/TRC_script.pdf)。

**证明路线。** 当 $n\ge10^5$ 时，即使删去任意五个陈类方向，第二列的微分仍必须有大秩。这让我们在陈类空间中找到六个方向和许多共同的源向量，所有两两乘积线性无关。要把这一点转成伴随丛的秩下界，困难在于其余方向也会进入矩阵。第 2 节用十一个平方为零的交换变量，直接把整个矩阵代入[六方向引理](SIX.md)中的链方程。其他方向无需逐个消去。

## 1　带矩阵系数的收缩下界

这一节与第 2 节只需要 $B$ 连通、有限 CW，且 $H^{>10}(B;\mathbb R)=0$。令 $W=H^1(T^r;\mathbb R)$，选基 $u_1,\ldots,u_r$。记 $H=H^*(X;\mathbb R)$，$I_i$ 是环面作用在上同调上沿 $u_i^*$ 的一次系数。给定任意实线性映射

$$
 \mu:W\to\operatorname{Hom}(A,D_0),\qquad \mu_i=\mu(u_i),
 \qquad \mathcal M=\sum_i\mu_i\otimes I_i .
$$

假设有 $\lambda_1,\ldots,\lambda_6\in W$ 和 $v_1,\ldots,v_k\in A$，使 $6k$ 个向量 $\mu(\lambda_j)v_b$ 线性无关。则

$$
 \boxed{\displaystyle k\dim H\le 168396360\,\operatorname{rank}\mathcal M .}
 \tag{2}
$$

作为对比，只有六个指定方向时可以直接用[SIX](SIX.md)式 (1)。这里 $\mathcal M$ 可以混入任意其他方向，且下界中保留了 $k$ 倍。

令 $K=\mathbb R^k$。将源用标准基向量送到 $v_b$，从目标投到六份 $K$，令 $\mu(\lambda_j)v_b$ 映到第 $j$ 份的第 $b$ 个基向量。把这两侧的线性映射作用于 $\mu_i$，所得六个分块记为 $M_{ij}:K\to K$。若 $\lambda_a=\sum_i\lambda_{ai}u_i$，则

$$
 \sum_i\lambda_{ai} M_{ij}=\delta_{aj}1_K,\qquad
 \operatorname{rank}\left(\sum_i M_{ij}\otimes I_i\right)\le\operatorname{rank}\mathcal M .
 \tag{3}
$$

## 2　十一个辅助因子

取交换代数 $Z=\mathbb R[z_1,\ldots,z_{11}]/(z_1^2,\ldots,z_{11}^2)$，令 $l=\sum_s z_s$。用 $Z$ 的正则表示，即 $z_s$ 在 $Z$ 上以乘法作用。以下变量均按普通交换变量计算，$z_s$ 不计入 $x$ 的多项式次数。

在[六方向手稿第 3.1 节式 (6)](SIX.md)中取六个线性形式 $\lambda_a(t)=\sum_i\lambda_{ai}t_i$，以 $D(t),p_j(t)$ 记该处矩阵。让它们作用于

$$
 E=H\otimes K^{\otimes 11}\otimes Z,\qquad
 t_i\ \longmapsto\
 \sum_{s=1}^{11}z_s\sum_{j=1}^6 x_j M_{ij}^{(s)} .
 \tag{4}
$$

上标表示只在第 $s$ 个 $K$ 上作用。不同位置的矩阵交换，同一位置的两项相乘含 $z_s^2=0$，故所有 $t_i$ 的像相互交换。它们又和作用于 $H$ 的系数交换。因此这是合法的多项式代入。由 (3)，$\lambda_a(t)$ 变为 $l x_a$ 乘恒等矩阵。

用波浪号表示代入后的算子。原方程中的 $d_1$ 由六次单项式组成，其余 $d_j$ 都是线性的。置

$$
 P_0=l^{11}\widetilde p_0,\qquad
 P_j=l^{6-j}\widetilde p_j\quad (1\le j\le6).
$$

不必除以 $l$。直接乘回方程，得

$$
 \widetilde D P_j-(-1)^j P_j\widetilde D=P_{j-1}d_j(x)
 \qquad (1\le j\le6).
$$

确实第一式用 $l^5l^6=l^{11}$，其余各式用 $l^{6-j}l=l^{6-(j-1)}$。另有 $\widetilde D(0)=0$、$\widetilde D^2=0$。因为 $l^{11}=11!z_1\cdots z_{11}$ 在 $Z$ 上的乘法秩为 1，故

$$
 \operatorname{rank} P_0(0)=k^{11}\dim H .
$$

另一方面，$\widetilde D$ 的一次部分为 $-\sum_j x_j\sum_{s,i} I_i\otimes M_{ij}^{(s)}\otimes z_s$。固定 $j,s$，按 $i$ 求和的整块中有十个恒等的 $K$ 因子，乘 $z_s$ 的秩是 $2^{10}$。由 (3) 得

$$
 \sum_{j=1}^6\operatorname{rank}[x_j]\widetilde D
 \le6\cdot11\cdot 2^{10} k^{10}\operatorname{rank}\mathcal M .
$$

这里 $[x_j]$ 表示一次单项式的系数。由[六方向手稿第 6 节的定量消元](SIX.md)，$\operatorname{rank}P_0(0)$ 至多是左端的 $2\cdot6837496$ 倍。这已经给出常数 $924210659328$。下面保留 $Z$ 的次数，将常数降至 (2) 的数值。

### 2.1　只看零次到十一次的块

记 $E_b=H\otimes K^{\otimes 11}\otimes Z_b$，下标指 $z$ 次数。一次系数 $A_j=[x_j]\widetilde D$ 从 $E_b$ 到 $E_{b+1}$ 的秩至多为

$$
 11\binom{10}{b}\,k^{10}\operatorname{rank}\mathcal M ,
$$

因为只对不含 $z_s$ 的 $b$ 元子集，乘 $z_s$ 才非零。$\widetilde D$ 的 $x$ 次数为 $\nu$ 的每个系数都将 $z$ 次数提高 $\nu$。

按[SIX 第 7 节](SIX.md)逐步限制变量后的定量消元，有 $P_0(0)\in U'_5\otimes E^*+E\otimes V'_5$。将源限制到 $E_0$，靶投影到 $E_{11}$，左侧的秩仍为 $k^{11}\dim H$。右侧只需分别计算 $U'_5$ 投到 $E_{11}$、$V'_5$ 限制到 $E_0$ 的维数上界。

在构造 $U'_5$ 的一个系数乘积中，设除最先作用的 $A_j$ 外，其余各因子的次数总和为 $d$，每个次数 $\nu\ge2$ 的因子计代价 $\nu-1$，总代价至多为 5。因此 $0\le d\le10$。要到达 $E_{11}$，只用到 $A_j$ 从 $E_{10-d}$ 到 $E_{11-d}$ 的块。对偶侧同理，只用到 $A_j$ 从 $E_d$ 到 $E_{d+1}$ 的块的对偶。两处都是 $\binom{10}d$。沿 SIX 第 7.2 节的递推，代价至多 $m$ 时，按 $d$ 计数的上界多项式为

$$
 W_0(u)=1,\qquad
 W_m(u)=W_{m-1}(u)+\sum_{\nu=2}^{m+1}\binom{6-m+\nu-1}{\nu}u^\nu W_{m+1-\nu}(u).
$$

第一项继承上一层的全部乘积。新增项的首个系数按递推仅用前 $6-m$ 个变量，因此先按其次数和单项式选择计数，再将余下乘积的次数一并记入。重复计算只会放宽上界。于是两侧总共给出因子

$$
 2\cdot6\cdot11\sum_{d=0}^{10}\binom{10}d[u^d]W_5(u)
 =132\cdot1275730=168396360.
$$

再约去 $k^{10}$ 得到 (2)。


## 3　主丛与伴随丛

回到定理的十维假设。由[补齐陈类](JOINT.md)第 1 节，将陈类补成 $H^2(B;\mathbb R)$ 的基后，归一化维数 $b(X)/2^r$ 只会下降或不变。因此只须证明 $r=n$ 且陈类为基的情形。若 $n\le5$，条件迫使 $h=0$，由[纯偶底空间的下界](MODULES.md)即得结论。

以下取 $n\ge6$，记 $N=2^n$，反设 $b(X)\le(1+\varepsilon)N$。记 $R=H^*(B;\mathbb R)$，$(m,\ell,s)=(b_3,b_4,b_5)(B)$，用陈类同构将 $W$ 识别为 $R^2$，取 $\mu(w):R^2\to R^4$ 为乘 $w$ 的映射。由[伴随丛微分公式](MODULES.md)第 4.2 节，$\mathcal M$ 是 $Y=(X\times X)/T^n_{\rm diag}\to B$ 的 $d_2$ 在外侧底次数 $2\to4$ 上的块，整体符号不影响秩。记整个 $d_2$ 的秩为 $D_Y$。交换迹给出

$$
 b(X)\ge N\left(1-\frac{2h}{b(B)}\right)\ge0.99N,\qquad
 \operatorname{rank}\mathcal M\le D_Y\le N\left(h+\frac{\varepsilon b(B)}2\right).
 \tag{5}
$$

先给出 $b(B)$ 的粗上界。使用[一阶矩手稿](ASYMPTOTIC.md)第 2 节式 (7) 至 (9)，以 $t,x,y,g,h_6$ 记第二列各出射秩之和分别除以 $N$，用 $h_6$ 区分第六页秩与奇次总维数。记 $v,w$ 为该处第四列的第二页以及第三列的第三页归一化出射秩，$F=F_2+F_3+F_4$。因为 $\langle F\rangle\le b(X)/(2N)\le1$，所以 $-A(F)\le n/2$。由 (9) 中各项非负及 $t\le n$ 得

$$
 (v+w+y)/2\le n+1+n/2,\quad
 \ell=t+v+w+y+f_4\le4n+3,\quad
 b(B)=2+2n+2\ell+h\le12n .
 \tag{6}
$$

若 $6\le n<10^5$，有 $h=0$。外侧底次数 $0\to 2$ 的块是所有 $I_i$ 的联合映射，秩至少为前六项秩和的六分之一。由[SIX 第 7 节](SIX.md)取 $p_0(0)=1_H$，有

$$
 D_Y\ge\frac{b(X)}{6\cdot31752}>5\cdot10^{-6}N .
$$

这与 (5)、(6) 给出的 $D_Y\le6\varepsilon nN<6\cdot10^{-7}N$ 矛盾。下文只处理 $n\ge10^5$。

## 4　删去五个方向后仍有大秩

任取余维恰为 5 的 $P\subset W$。设 $p_i$ 是 $P$ 的基，$\iota_i$ 为相应的坐标收缩。记

$$
 t_P=2^{-\dim P}\operatorname{rank}
  \left(\sum_i\mu(p_i)\otimes\iota_i:R^2\otimes\Lambda P\to R^4\otimes\Lambda P\right).
$$

先将 (6) 略微收紧。对完整的 $n$ 个方向，$F_j\le(n+m+\ell)\binom nj\le6n\binom nj$，$d=\langle F\rangle\le1$。置 $\lambda=\sqrt{8\log(6n)/n}$。若 $d>0$，按 $F_j/(2^n d)$ 取概率，对 $e^{\lambda(n/2-j)}$ 用 Jensen 不等式及 $\cosh(\lambda/2)^n\le e^{n\lambda^2/8}$，得

$$
 -A(F)\le \frac d\lambda(\log(6n)-\log d+n\lambda^2/8)
 \le 2\sqrt{n\log(6n)/2}<0.02n .
$$

这里用了 $-d\log d\le1$。最后一步在 $10^5$ 成立且 $\log(6n)/n$ 递减。$d=0$ 时也成立。在 (6) 中用这个估计代替 $-A(F)\le n/2$，得 $\ell\le3.04n+3$ 以及 $b(B)\le9n$。

取 $U$ 为 $P$ 在 $W$ 中的五维补空间。只保留 $U$ 的实 Hirsch 复形仍有对偶，见[实陈类比较](LOWSLICE.md)第 1 节。第二列在外次数 $0,1$ 的永久格分别至少为 $n-5$、$5n-10-\ell$。前一个只受零列入射，后一个除零列入射外，只有到第四列的出射。对偶给出第八列同样的维数。故其总上同调维数除以 $2^5$ 满足

$$
 b_U\ge\frac{2(6n-15-\ell)}{32}\ge\frac{5.92n-36}{32}.
$$

由[最大子式比较](MINORS.md)，令 $b_X=b(X)/N$，得

$$
 b_U\le b_X+8t_P+16+8s+
 2 b_X\sqrt{n\log(b(B)/b_X)/2}
 \le18+8t_P+8\varepsilon n+0.018n.
$$

最后一步用 $0.99\le b_X\le1+\varepsilon$，$\log(13n)/n$ 递减且 $\log(13\cdot10^5)<15$。联同 (5) 得

$$
 t_P>0.020n,\qquad D_Y\le5.5\cdot10^{-12}nN .\tag{7}
$$

## 5　同时选出六个方向和一组共同的源向量

取 $a=0.01$。若 $\operatorname{rank}\mu(w)=u<an$，秩不超过 $u$ 的子式方程在 $w$ 处的线性化要求扰动落在

$$
 P_w=\{v:\mu(v)\ker\mu(w)\subseteq\operatorname{im}\mu(w)\}.
$$

若 $\operatorname{codim}P_w\le5$，在其中取余维相对于 $W$ 恰为 5 的 $P$。计算 $t_P$ 时，源系数限制到 $\ker\mu(w)$ 后像系数至多 $u$ 维，其余源系数也只有 $u$ 维。故 $t_P\le2u<2an$，与 (7) 矛盾。因此 $\operatorname{codim} P_w\ge6$。

于是能选 $\lambda_1,\ldots,\lambda_6$，使每个非零系数组合在 $\mu$ 下的秩至少为 $an$。具体地，组合系数在 $\mathbb{RP}^5$ 内变化，各仿射片上对六元组映到其组合的映射都是满秩的。秩恰为 $u$ 的点处有至少六个独立的子式微分，用隐函数定理，秩恰为 $u$ 的坏点集局部包含在余维至少 6 的光滑子流形中。投影到六元组空间时，额外参数只有五维，故像的测度为零。此处可取可数个局部坐标块，再对有限个 $u$ 求并。子式微分的计算见[矩阵选取引理](HIGHSLICE.md)第 1 节。

取 $k=\lfloor an/6\rfloor$。逐个选择 $v_b\in R^2$。将 $R^4$ 模掉此前所选的 $6(b-1)$ 个像向量，每个非零组合的秩仍至少为 $an-6(b-1)\ge6$。若任一 $v_b$ 都给出相关的六个新像，则取由 $v_b$ 决定的六列矩阵的最大秩点，其秩小于 6。取该点的非零核向量，沿任意扰动对子式取一次项，这个核向量对应的固定线性组合就把整个 $R^2$ 映到该最大秩点的像中，违背秩至少为 6。归纳得到 (2) 所需的 $6k$ 个独立向量。

最后由 (2)、(5) 及 $k=\lfloor n/600\rfloor\ge n/610$，

$$
 \frac{D_Y}{nN}\ge\frac{k\,b(X)}{168396360\,nN}
 \ge\frac{0.99}{610\cdot168396360}>9\cdot10^{-12}.
$$

这与 (7) 矛盾，定理得证。$n=5$ 时五份 Hopf 圆丛的乘积在纯偶底空间上取等，因此统一严格下界中的 6 不可再降。

## 6　允许的奇次维数比例还可扩大一百倍

这里得到一个独立于小 $n$ 分段常数的推论，

$$
 \boxed{\displaystyle n\ge10^{10},\quad h\le10^{-10}n
 \quad\Longrightarrow\quad b(X)>(1+10^{-11})2^r .}\tag{8}
$$

同样补齐陈类，反设 $b(X)/N\le1+10^{-11}$。第 3 节的 (5) 右边改为 $N(h+10^{-11}b(B)/2)$。第 4 节对完整复形的一阶矩估计仍成立，因为只用到 $\langle F\rangle\le1$ 和 $n+m+\ell\le6n$，后者由 (6) 及新的 $h$ 上界给出。因此 $b(B)\le9n$，$D_Y/(nN)\le1.45\cdot10^{-10}$。

改用[多项式截断比较](TRUNCATION.md)第 2 节。对每个余维 5 的 $P$，只保留 $P$ 的复形的总上同调维数除以 $2^{n-5}$ 后至多为

$$
 2^5\binom{10}5(1+10^{-11})<8100.
$$

暂以各小写秩符号指该复形。实方向的各页对偶和一阶矩恒等式仍成立，见[小切片秩第 1 节](LOWSLICE.md)。对 $F$ 和 $F_2+F_3$ 中任一序列 $F'$，有 $\langle F'\rangle\le4050$。重复第 4 节的 Jensen 计算，外次数改成 $n-5$，仍可用 $n$ 控制指数矩。于是

$$
 -A(F')\le4051\sqrt{n\log(6n)/2}<0.15n.
$$

在 $n=10^{10}$ 时只需用 $\log(6n)<25$，之后 $\log(6n)/n$ 递减。由[一阶矩式 (7) 至 (9)](ASYMPTOTIC.md)，

$$
 \tfrac52(g+h_6)\le 1+0.15n,\quad
 3y\le t_P+1+0.15n,\quad
 t_P+y\ge n-1-h/2-g-h_6-4050>0.93n.
$$

所以 $t_P>0.65n$。第 5 节可改取 $a=0.30$、$k=\lfloor n/20\rfloor\ge n/21$，得到

$$
 \frac{D_Y}{nN}\ge\frac{0.99}{21\cdot168396360}>2.7\cdot10^{-10}.
$$

矛盾，故 (8) 成立。结合 (1)，因 $n<10^{10}$ 时 $h\le10^{-10}n$ 强制 $h=0$，对全部 $n\ge6$ 在这个较宽的条件下仍有 $b(X)>(1+10^{-12})2^r$。


**复核范围。** [代入检查](linear_check.py)核对平方零变量下的消项、六个投影和常数。[自由分解检查](six_check.py)覆盖六方向消元中的有限计算。主丛模型、任意维数的链映射提升、秩不等式与切空间论证依赖上述证明。这是未经过外部同行评审的工作稿。
