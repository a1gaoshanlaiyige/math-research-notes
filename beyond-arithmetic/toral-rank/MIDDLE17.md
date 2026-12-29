# 中间比例下的两项杯积检验

设 $T^u\to X\to B$ 为主丛，底空间连通、有限 CW，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。以下采用复系数，令
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),\quad
 E=2+2n+2\ell,\quad h=2m+s,\quad J=n+m-s/2 .
$$
令 $W=H^2(B)$，$\mu_p(w):H^p(B)\to H^{p+2}(B)$ 为乘以 $w$，$p=2,3,4$。记 $b$ 为[补齐陈类](JOINT.md)后总 Betti 数除以 $2^n$，故 $b\le b(X)/2^u$。下文 $n\to\infty$，原丛陈类秩任意。

**第一项检验只看第四列。** 令 $k=\dim\bigcap_{w\in W}\ker\mu_4(w)$，源取 $H^4(B)$ 模掉这个共同核所得的商。由对偶，靶可缩为同维的像之和，记维数为 $r=\ell-k$。在 $W$ 的任意一组基上取所得矩阵 $M_i$，配以任意 Hermitian 内积，在源上作可逆换基使 $\sum M_i^*M_i=I_r$。定义
$$
 \Psi(Z)=\sum_i M_i^* Z M_i,\qquad
 D_4=\sum_{i,j}\|\Psi(M_i M_j^*)\|_F^2 .
$$
$\|\cdot\|_F$ 为 Frobenius 范数。若 $r=0$，取 $D_4=0$。

**定理 A（工作稿）。** 若 $b$ 有界，则每种上述选择均满足
$$
 \boxed{\displaystyle k+D_4\ge \frac{\ell+3J}{6}
       -\left(\frac b{12}\sqrt{\frac\pi2}+o(1)\right)\sqrt n.} \tag{1}
$$
特别地，若左端比 $(\ell+3J)/6$ 小至少 $\varepsilon n$，$\varepsilon>0$ 固定，则 $b(X)/2^u\to\infty$。结果允许 $E=h$。第 1 节还给出更易计算的谱判据。

**第二项检验容许稠密矩阵。** 先给出矩阵族 $\mu(w)$ 的数值下界。允许预先作固定的源限制和靶投影，包括任意可逆换基。把所得 $v\times d$ 矩阵写成
$$
 \sum_{i=1}^q \xi_i(w)A_i,\qquad
 \xi_i\in W^*\text{ 线性无关},\qquad
 \operatorname{tr}(A_i^*A_j)=\delta_{ij}.
$$
取像空间的正交归一基即可。定义
$$
 \begin{aligned}
 \mathcal L_A(Z)&=\sum_{i,j} Z_{ij} A_i^*A_j-\frac{\operatorname{tr}Z}{d}I_d,
 \qquad K_A=\|\mathcal L_A\|_{F\to F}^2,\\
 P(A)&=(1/d+K_A)^{-1}.
 \end{aligned}\tag{2}
$$
$K_A$ 是以 $A_i^*A_j-\delta_{ij}I_d/d$ 为列的矩阵的最大奇异值平方。对 $p=2,3,4$ 各取一次 (2)，要求 $q/\log n\to\infty$，令 $P_p=P(A)$。任何一项可直接取 $P_p=0$ 并略去方向数要求。置
$$
 K=2P_2+2P_3+P_4 .
$$

**定理 B（工作稿）。** 固定 $C,\varepsilon>0$，若
$$
 \boxed{\displaystyle E+h\le Cn,\qquad K\ge\min(E,h)+\varepsilon n,} \tag{3}
$$
则充分大时 $b(X)>(1+\varepsilon/C)2^u$。这里没有对条目稀疏性或三角分解作假设。第 5 节给出一族检验样例，在 $h/n\to20$ 时单靠第三列的下界即可满足 (3)。

定理 A 利用相邻杯积的结合律及[中央符号稿](MOMENT15.md)。定理 B 使用[分组自由性稿](FREE16.md)，尤其依赖该稿的两步核与余核比较。本文的缩放作用在总上同调的收缩矩阵上。这个步骤让 (2) 中的谱量可以直接控制实际秩。

## 1　第四列对第二列乘法的限制

以 $t$ 表示 $\mu_2$ 的 Koszul 收缩秩除以 $2^n$。由中央符号稿第 1 节记号及该稿式 (4)、(7)，
$$
 t=J-w-y-\nu+f_5/2,\qquad
 3(w+y+\nu)\le (3J-\ell)/2+b/(4\kappa)+o(\sqrt n),
 \qquad \kappa\sim\sqrt{2/(\pi n)} .
$$
故 $t$ 至少为 (1) 右边。以下只需给出上界 $t\le k+D_4$。

设 $e_i$ 为 $W$ 的所选基，$T_i$ 为 $a\mapsto e_i a$ 从 $W$ 到上述 $r$ 维商的矩阵，源靶换基与 $M_i$ 的选择相配。结合律给出
$$
 M_i T_j=M_j T_i.
$$
于是 $a\mapsto (T_j a)_j$ 的像落在块矩阵 $D$ 的特征值 1 的空间内，其中
$$
 D_{ji}=M_i^* M_j,\qquad
 (D^2)_{ji}=\sum_c M_c^* M_j M_i^* M_c =\Psi(M_j M_i^*) .
$$
第一式作用在 $(T_i a)_i$ 上用到 $\sum_i M_i^*M_i=I$。矩阵 $D$ 自伴，故该像维数至多 $\operatorname{tr}D^4=D_4$。在商空间上计算第二列收缩，可以先模掉所有 $T_i$ 的共同核，归一化秩至多为这个像的维数。恢复原靶至多增加 $k$，得证。

### 1.1　与去掉迹后的算子范数比较

再假设 $r>0$，$\sum M_i M_i^*=I$。此时 $\Psi$ 保迹，且保持恒等矩阵。令
$$
 \alpha=\frac1r\sum_{i,j}|\operatorname{tr} M_i^*M_j|^2,\qquad
 \tau=\|\Psi|_{\operatorname{tr}=0}\|_{F\to F}.
$$
分别估计每个 $M_i M_j^*$ 的标量与无迹部分，用 $\sum_{i,j}\|M_i M_j^*\|_F^2=r$，得到
$$
 D_4\le\alpha+(r-\alpha)\tau^2. \tag{4}
$$
例如当 $k=o(n)$、$\ell/n\to3/2$、$J/n\to1$、$\alpha=o(n)$ 时，$b$ 有界要求 $\liminf\tau^2\ge1/2$。

若在适当基下仅前 $q$ 个矩阵非零，且 $M_i=\sqrt{r/q}\,A_i$，$A_i$ 如 (2) 正交归一，则还有
$$
 D_4\le r/q+(r/q)^2 K_{A^*}(r^2/q-1). \tag{5}
$$
这里 $A^*$ 表示族 $(A_i^*)$。确实，$\Psi$ 作为矩阵空间之间的算子，其奇异值平方和是 $\sum_{i,j}|\operatorname{tr} M_i^*M_j|^2=r^2/q$，在矩阵单位上求和即可。去掉恒等方向后还剩 $r^2/q-1$。把所有 $M_i M_j^*$ 的无迹部分排成列，所得算子为 $(r/q)\mathcal L_{A^*}$。与 $\Psi$ 复合后的奇异值平方和至多为两因子的算子范数平方和 Hilbert–Schmidt 范数平方之积，补回标量部分即得 (5)。在上一例再取 $q=n$，便有 $\liminf K_{A^*}\ge4/27$。这说明第四列若共同核太小，(2) 的一类小范数情形会先被结合律排除。

## 2　两侧缩放的总质量

给定同阶方阵 $X_1,\ldots,X_q$，阶为 $N$。定义
$$
 \delta(X)=\min_{U\subset\mathbb C^N}
     \left(N-\dim U+\dim\sum_i X_i U\right).
$$
下面给出有限维证明，说明存在可逆矩阵序列 $S,T$，使 $Y_i=S X_i T$ 满足
$$
 \sum_i Y_i^*Y_i\le I,\quad \sum_i Y_iY_i^*\le I,\quad
 \sigma:=\sum_i\|Y_i\|_F^2\longrightarrow\delta(X). \tag{6}
$$
上界直接成立。对 $Y$ 的任意子空间 $U$，限制输入到 $U^\perp$ 的质量至多 $N-\dim U$，在 $U$ 上的质量至多 $\dim\sum_iY_i U$。可逆变换不改变 $\delta$。

对 $0<\lambda<1$，在两个正定收缩 $P,Q$ 上极小化
$$
 \sum_i\|P X_i Q\|_F^2 - 2\lambda(\log\det P+\log\det Q).
$$
靠近奇异边界时目标趋于无穷，故极小点存在。按极分解也可以在可逆收缩上极小化，行列式换成绝对值即可。置 $Y_i=P X_i Q/\sqrt\lambda$。以 $\exp(-tzz^*)$ 在左或右再乘一次，取单位向量 $z$，对 $t\ge0$ 求单侧导数，便得 (6) 的两个算子上界。若 $z$ 是相应收缩特征值严格小于 1 的特征向量，则允许小的负 $t$，该方向上的不等式取等。

令 $\lambda\downarrow0$，取一条子列使两组正交特征基及这些基下的 $Y_i$ 都收敛。将 $P,Q$ 的特征值写为 $\lambda^{a_j/2},\lambda^{b_l/2}$，非负指数在扩充半轴上也可设有极限。记其极限截到 1 后为 $u_j,v_l$。在极限基下有
$$
 (X_i)_{jl}\ne0 \ \Longrightarrow\ u_j+v_l\ge1,\qquad
 (Y_i^{\rm lim})_{jl}\ne0 \ \Longrightarrow\ u_j+v_l\le1.
$$
前者由 $Y_i$ 有界，后者由 $X_i$ 有界。每个 $u_j>0$ 的行及 $v_l>0$ 的列在极限 $Y$ 上平方质量都恰为 1，故
$$
 \sum_j u_j+\sum_l v_l
 =\sum_{i,j,l}(u_j+v_l)|(Y_i^{\rm lim})_{jl}|^2
 \le\lim\sigma .
$$
取 $0<t<1$，以 $v_l<1-t$ 的列基向量张成 $U$，则所有 $X_i U$ 都落在 $u_j\ge t$ 的行空间内。因此
$\delta(X)\le\#\{l:v_l\ge1-t\}+\#\{j:u_j\ge t\}$。在 $t$ 上积分得到 $\delta(X)\le\sum_j u_j+\sum_l v_l$。结合上界即得 (6)。

## 3　任意代入矩阵的四次迹

给定 (2) 的 $A_i$ 和第 2 节的 $X_i$，有有限不等式
$$
 \boxed{\displaystyle
 \operatorname{rank}\sum_i A_i\otimes X_i\ \ge\ P(A)\delta(X).} \tag{7}
$$
取 (6) 的矩阵 $Y_i$，写 $D=\sum A_i\otimes Y_i$，其秩与左侧相同，且 $\operatorname{tr}(D^*D)=\sigma$。在
$$
 D^*D=\frac{I_d}d\otimes\sum_iY_i^*Y_i
  +\sum_{i,j}\left(A_i^*A_j-\delta_{ij}I_d/d\right)\otimes Y_i^*Y_j
$$
中两项正交。第一项的范数平方至多为 $\sigma/d$。第二项是 $\mathcal L_A$ 在第一因子上的作用，故其范数平方至多为
$$
 K_A\sum_{i,j}\|Y_i^*Y_j\|_F^2
 =K_A\operatorname{tr}\left[\left(\sum_iY_iY_i^*\right)^2\right]\le K_A\sigma ,
$$
其中迹取在矩阵平方之后。由 Cauchy 不等式有 $\operatorname{rank} D\ge\sigma/(1/d+K_A)$，取极限即得 (7)。这一步不要求代入矩阵彼此反交换。

## 4　实际收缩与外代数收缩的满质量极限

令 $X_i=I_{\xi_i}$ 为补齐丛总上同调 $H$ 上的收缩，$N=\dim H$，$\beta=(E+h)2^n/N$。若 $q\to\infty$ 且 $\log\beta=o(q)$，则
$$
 \delta(X)=(1-o(1))N. \tag{8}
$$

先看 $a$ 元自由外代数的正则模，以生成元作外乘。对从次数 $j$ 到 $j+1$ 的各外乘矩阵，同时乘以 $1/\sqrt{\max(a-j,j+1)}$。这是一次可逆的源换基，最高次上取 1。因原矩阵在源上的平方和为 $(a-j)I$，在靶上为 $(j+1)I$，得到 (6) 的两个算子上界。总质量为
$$
 \sum_{j=0}^{a-1}\min\left(\binom aj,\binom a{j+1}\right)
 =2^a-\binom a{\lfloor a/2\rfloor}.
$$
故 $\delta$ 至少为此数，直和时可加总这一下界。若只在 $H$ 的自由直和项上计算，所得 $\delta$ 是整个空间的下界。事实上在 $\delta$ 的定义中把 $U$ 与自由项相交，余维不会增加，所计像维数不会变大。加入其余收缩也不会减少 $\delta$。

对每个固定 $a$，由[分组自由性稿](FREE16.md)式 (1)，可以从这 $q$ 个指定方向中选到 $a$ 个，使自由直和项的余维为 $o(N)$。于是 $\liminf\delta/N\ge 1-2^{-a}\binom a{\lfloor a/2\rfloor}$，令 $a\to\infty$ 即得 (8)。若 $H$ 换成 $\Lambda W$ 且 $I$ 换成普通单收缩，只要 $q\to\infty$ 就有 (8)，取 $a=q$ 即可。

**证明定理 B。** 先在 $\Lambda W$ 上应用 (7)、(8)。由 (7) 取单个 $X_i=1$、其余为零可知 $P_p$ 至多为该 $A_i$ 的秩，因而为 $O(n)$。第二页微分中第 2、3 列各有一个等秩对偶块，第四列只计一次。所以 $K-o(n)$ 不超过第二页微分总秩除以 $2^n$，特别地
$$
 K\le(E+h)/2+o(n).
$$
结合 (3) 得 $|E-h|\ge2\varepsilon n-o(n)$。[交换迹](MODULES.md)于是给出 $b\ge |E-h|/(E+h)$ 有正常数下界，$\beta=O(n)$。这说明 (8) 确实可用于实际 $H$。

再用一次 (7)、(8)，伴随丛第二页微分总秩除以 $N$ 至少为 $K-o(n)$。这里采用[连续渐近稿](LIMIT.md)第 2 节的五块杯积直和，实际收缩上的对偶等秩来自总空间的对偶。由该稿式 (4)，
$$
 |E-h|\le b(E+h-2K+o(n))
 \le b\big(|E-h|-2\varepsilon n+o(n)\big).
$$
由于 $|E-h|\le Cn$，充分大时 $b>1+\varepsilon/C$，从而得到 (3) 的推论。

## 5　一类方向数与矩阵阶数同阶的检验样例

取奇素数 $p$，在 $\mathbb C^p$ 的标准基上写
$$
 W_{ab} e_x=\omega^{b x}e_{x+a},\qquad
 U_j=W_{j,j^2},\qquad \omega=\exp(2\pi\mathrm i/p).
$$
指标在 $\mathbb F_p$ 中计算。取 $S\subset\mathbb F_p$，用 $A_j=U_j/\sqrt p$，$j\in S$，作独立方向的系数。不同的 $W_{ab}$ 两两正交，因平移量不同时支撑不交，相同时可对相位求和。$U_i^*U_j$ 是 $W_{j-i,j^2-i^2}$ 乘一个单位标量。对 $i\ne j$，这两个下标确定有序对 $(i,j)$，因为可先恢复 $j+i$。所以 $\mathcal L_A$ 在对角矩阵上为零，在非对角矩阵单位上给出正交且范数为 $1/\sqrt p$ 的像。只要 $|S|\ge2$ 就有
$$
 K_A=1/p,\qquad P(A)=p/2. \tag{9}
$$
若在第三列能抽出这样的族，$n=|S|\sim p/5$、$m=p$、$s=2p$、$\ell/n\to5/4$，则 $h/n\to20$、$E/n\to 9/2$。只保留 $P_3$ 就有 $K/n\to5$，故 (3) 中可用 $C=25,\ \varepsilon=2/5$。这是条件检验，并未断言这些数据由某一族底空间实现。

### 5.1　标量三角抽取只能得到次线性的例子

在 (9) 中可选 $|S|\sim p/5$，使任何通过固定源限制和靶投影抽出的、对角条目均非零的上三角矩阵，阶数均为 $o(p)$。这里允许任意换基，也不要求对角泛函独立。

先选 $S$ 使
$$
 \max_{(a,b)\ne(0,0)}
 \left|\frac1{|S|}\sum_{j\in S}\omega^{aj^2-bj}\right|=O(p^{-1/10}).
$$
对全部 $j$ 求和，未归一化的绝对值至多为 $\sqrt p$。当 $a=0$ 直接求和，当 $a\ne0$ 展开平方并按两指标的差求和，只有差为零有贡献。对每个 $j$ 独立地以概率 $1/5$ 保留。对任意固定相位序列，加权和减去期望后，绝对值六次方的期望为 $O(p^3)$，因为展开后只出现一次的指标使期望为零。超过 $p^{9/10}$ 的概率为 $O(p^{-12/5})$，对全部 $p^2$ 个相位序列取并仍趋于零。零频率同时给出所需的集合大小。

定义 $\mathcal T(Z)=|S|^{-1}\sum_{j\in S} U_j Z U_j^*$。它保持恒等和迹，且在无迹部分的算子范数为 $O(p^{-1/10})$，因为 $W_{ab}$ 是正交特征基，特征值即上述平均。对任意 $t$ 维子空间 $V$ 的正交投影 $P_V$，分出标量部分即有
$$
 \|\mathcal T(P_V)\|_F^2\le t^2/p+O(p^{-1/5})t.
$$
这个正算子的迹为 $t$，像为 $\sum_{j\in S} U_j V$。取 $t=\lceil p^{9/10}\rceil$，Cauchy 不等式给出该像维数至少 $p-o(p)$。若上三角抽取的阶数 $k\ge t$，前 $t$ 个源向量张成这样的 $V$，后 $k-t$ 个靶泛函独立且消去整个像，故 $k-t=o(p)$。这里源和靶的独立性由在所有对角元同时非零处代值保证。这说明例子中的线性下界无法从[方向稿](DIRECTIONAL.md)第 2.1 节的单个标量三角矩阵直接取得。

### 5.2　实系数和有理系数的样例

若需要有理系数矩阵，可先将 $U_j$ 实化为 $2p$ 阶正交矩阵。实化保持乘法、共轭转置变为转置、迹变为原迹实部的两倍。故同样的正交性成立，按 $1/\sqrt{2p}$ 归一化后 $K_A=1/(2p)$，$P(A)=p$。将这些矩阵充分接近地用有理矩阵逼近，再对像空间作正交归一化，由连续性可使 $|P(A)-p|\le 1$。逼近精度可以随 $p$ 改变。

在这种版本取 $m=2p$、$s=4p$、$\ell/n\to5/4$，只须 $|S|=n\sim 2p/5$ 即仍有 $h/n\to20$、$K/n\to5$。这些第三列矩阵与有理对偶代数中的乘法限制相容。具体地，先固定任意具有所需偶次维数、奇次部分为零的有理对偶代数，保留其偶次乘法。例如只用单位及互补次数的非退化配对即可。再添加奇次部分，取一半维的各向同性空间 $U\subset H^5$，将上述有理矩阵作为 $H^2\otimes H^3\to U$ 的系数，$H^5$ 配标准非退化交替形式，其余互补次数成对作对偶。用同一个三重乘积配对 $H^2\otimes H^3\otimes H^5\to H^{10}$ 定义另外两个乘法及其分次交换版本，除单位、对偶配对及这些乘法外，其余涉及奇次输入的乘法置零。三个正次输入的总次数为 10 时，结合律由三重配对保证。总次数小于 10 且涉及奇次输入时，两次乘法只有经 $U$ 再与二次或三次类相乘可能非零，这两种乘法均因 $U$ 各向同性而消失。因此得到有理对偶代数。这个构造只用于检验系数条件，没有得到相应主丛的小 Betti 数。

[标准库复算程序](middle17_check.py)检查第四列块矩阵公式、(6) 中的门槛积分、(7) 中的四次迹分解、外幂质量及 (9) 的有序差。渐近证明仍依赖正文论证和所引工作稿。
