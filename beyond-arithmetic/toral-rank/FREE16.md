# 任意大方向空间中的乘积秩与自由外代数直和项

沿用[共同核稿](UNIFORM2.md)的记号。底空间 $B$ 是连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbf Q)=0$。独立化后的陈类空间记为 $W$，$\dim W=r$，相应总空间的复上同调为 $H$，记 $L=\dim H$，$\beta=b(B)2^r/L$。以 $I_\xi$ 表示沿 $\xi\in W^*$ 的收缩。

**定理（工作稿）。** 固定 $a\ge1$。在 $W^*$ 中预先给定 $m$ 组方向，每组 $a$ 个，全部 $ma$ 个方向线性无关。记 $T_j$ 为第 $j$ 组的 $a$ 个收缩的有序乘积。若 $m\to\infty$，$\log\beta=o(m)$，则对所有这样的预设分组一致地有
$$
 \boxed{\displaystyle
 \frac1m\sum_{j=1}^m\operatorname{rank} T_j
   =(2^{-a}+o(1))L .} \tag{1a}
$$
因此除去 $o(m)$ 组，每组在 $H$ 中都可裂出余维 $o(L)$ 的自由外代数直和项。每个直和分解只要求保持该组的收缩。此处的结论逐组成立，未要求不同组共用一个直和分解。

**随机抽取的推论。** 设 $D\le r$，$D\to\infty$ 且 $\log\beta=o(D)$。对任意预先指定的 $D$ 个线性无关方向 $\xi_1,\ldots,\xi_D$，等概率不放回抽取 $s$ 个，其中 $s\ge1$ 固定。则一致地有
$$
 \boxed{\displaystyle
 \mathbb E\operatorname{rank}(I_{\xi_{i_1}}\cdots I_{\xi_{i_s}})
       =(2^{-s}+o(1))L .} \tag{1}
$$
事实上，将 $D$ 个方向随机排列，再依次每 $s$ 个分为一组，忽略末尾不足 $s$ 个的部分。每组的边缘分布相同，对 (1a) 取期望即可。特别地，概率趋于一时，$H$ 在所抽方向下包含余维 $o(L)$ 的自由外代数直和项。对每个固定 $\eta>0$，
$$
 \boxed{\displaystyle
 \dim\operatorname{span}\{\xi:\operatorname{rank} I_\xi
       \le(1/2-\eta)L\}
   = O_\eta(1+\log\beta).} \tag{2}
$$
确实，若 (2) 失败，可在该集合中选取独立向量，使其个数除以 $1+\log\beta$ 趋于无穷，违反 (1)。自由项的断言用顶乘积秩给出的自由直和项和 Markov 不等式，见[共同核稿第 2 节](UNIFORM2.md)。

对每个固定的 $a,\eta>0$（$a$ 为整数），还可取同一个维数为 $O_{a,\eta}(1+\log\beta)$ 的 $Z\subset W^*$，使每个与 $Z$ 交为零的 $a$ 维子空间，其顶乘积秩均大于 $(2^{-a}-\eta)L$。事实上，在顶乘积秩不超过该门槛的所有子空间中选取组数最多的直和族。由 (1a)，组数为 $O_{a,\eta}(1+\log\beta)$，否则也可取比值趋于无穷的子列。取这些组的和为 $Z$ 即可。这加强了[分组稿式 (11)](JOINT15.md)的单个乘积下界。

同一组抽样还可同时处理任意大小的矩阵。若 $B_1,\ldots,B_s$ 是任意 $v\times u$ 复矩阵，令 $\rho(B)$ 为 $\sum B_j\otimes\iota_j$ 在 $s$ 元自由外代数上的秩除以 $2^s$。则
$$
 \mathbb E\sup_{u,v,B,\ \min(u,v)>0}
 \frac{\left|\operatorname{rank}\sum_j B_j\otimes I_{\xi_{i_j}}
         -L\rho(B)\right|}{L\min(u,v)}=o(1).
$$
因为在自由项上两者的相应贡献相等，余项上的误差至多为余项维数乘 $\min(u,v)$。对于 (1a) 的预设分组，换成对各组的算术平均也成立。每组的系数矩阵及尺寸均可分别选择，因为自由项上的比较同时适用于所有矩阵。这里允许矩阵的行列数与 $r$ 同阶，但每组的方向数固定。本文未证明对使用全部 $r$ 个方向的任意矩阵族也有同样的误差。

与[删方向曲率稿](CURVATURE.md)相比，(1) 只要求 $\log\beta=o(D)$，不再用 $r$ 控制方向数的下界。关键是把[共同核稿](UNIFORM2.md)的常数项中仅剩的一个非线性修正写成两个映射的复合。由此把中间部分还原为一个自由外代数矩阵的核与余核。二者要一起计数。

## 1　固定一组方向与忽略小秩的约定

先固定正偶数 $t$，从指定的 $m$ 组中均匀不放回抽出 $t$ 组，置 $d=at$，故 $d$ 为偶数。写 $E=\Lambda(e_1,\ldots,e_d)$，$J$ 为正次理想，$e_i$ 的作用为 $A_i=-I_{\xi_i}$，这里将抽到的方向重新编号。下文只保留上同调的奇偶分次。用 $a_i T=A_iT-(-1)^{|T|}TA_i$ 表示作用在齐次线性映射上的超交换子，两端可以是不同的 $E$ 模。称 $a_iT=0$ 的映射为模映射，故奇映射与生成元反交换。

沿 $m\to\infty$ 的序列，以下空间维数均为 $O_d(L)$，称秩为 $o(L)$ 的映射可忽略，写 $\simeq$ 表示两映射之差可忽略。有限次加法及左右复合保持可忽略性。这里和第 2 至 6 节均固定 $d$。允许模映射在此意义下成立。具体地，可将作用在一列空间上的矩阵按 $\simeq$ 取商。核、像、余核仍可按实际矩阵逐项计算，改变矩阵 $o(L)$ 秩只改变这些子空间 $o(L)$ 维。若 $a_iT\simeq0$，限制到
$$
 \bigcap_{i,I}\ker\big((a_iT)e_I\big)
$$
便是严格的模映射，所失维数为 $o(L)$，$I$ 取遍指标子集，$e_I$ 按递增次序作乘积。

令 $V=H/\mathcal F^4H$，$\mathcal F$ 为底次数过滤。由[分组稿第 3 节式 (8)](JOINT15.md)的整组抽样证明，记 $z=\dim\{v\in V:Jv=0\}$ 及 $R=m/\log(\beta m)$，则
$$
 \mathbb E z\le(2^{-a}+R^{-1/2}+2/m)^t\dim V+\beta e^{-2\log(\beta m)}L.
$$
这里只用投影平均，允许 $a,t$ 均固定。因为 $2^d(2^{-a})^t=1$，共同核稿第 2 节的自由项估计给出
$$
 0\le \mathbb E\left[2^d\dim\{v\in V:Jv=0\}-\dim V\right]=o(L).
$$
故除去概率 $o(1)$ 的抽样，可使方括号为 $o(L)$。在每条这样的抽样结果序列上，取该稿式 (4) 的分解 $H=F\oplus M$。$F$ 为自由模，$M\to V$ 和 $\mathcal F^7H\to M$ 的秩均为 $o(L)$。再从 $M$ 中裂去全部自由直和项并入 $F$，这两个秩不增。由顶乘积检验，
$$
 e_{[d]} M=0. \tag{3}
$$

## 2　常数项留下的三个等式

在上述分解上按共同核稿第 3、4 节先作形式相似变换，再取 $M$ 块。设变换后的微扰矩阵为
$$
 D(x)=\sum_i x_i A_i+B(x)+D_3(x)+\cdots,\qquad
 B(x)=\sum_{i\ge j}x_i x_j B_{ij}.
$$
下标 3 表示多项式次数。各系数均为奇映射。由 $D(x)^2=0$，
$$
 a(x)B(x)=0,\qquad B(x)^2=-a(x)D_3(x),\qquad
 a(x)=\sum_i x_i a_i. \tag{4}
$$

记该稿式 (5) 的中间和压缩到 $M$ 后为 $Q(x)$，记 $C_0=[1]Q$、$C_j=[x_j^{-1}]Q$ 为相应 Laurent 系数，其余变量的指数均为零。这些系数为偶映射，因为 $d$ 为偶数。该稿第 4 节的过滤计算表明，对于 $\nu\ge0$ 且 $|\nu|\ge2$，有 $[x^{-\nu}]Q\simeq0$。事实上计算只用乘法的陈类总次数减两侧幂级数次数至少为 2。由[四方向稿式 (5)](FOUR.md)的交换子等式，作同一相似变换并乘去各外生成元的一重分母后，右端每项含一个 $x_i$，其余因子在 $x_i$ 上没有极点。取常数项便得
$$
 \sum_i a_i C_i\simeq0. \tag{5}
$$

记 $a_{<i}=a_1\cdots a_{i-1}$，$a_{>i}=a_{i+1}\cdots a_d$。令 $L_T(Z)=TZ$，$R_T(Z)=(-1)^{|Z|}ZT$，这里只对奇 $T$ 使用。常数项恒等式给出
$$
 \begin{aligned}
 1_M &\simeq (-1)^{d(d+1)/2}
   \left(a_1\cdots a_d C_0+P_L-P_R\right),\\
 P_L&=\sum_{i\ge j} a_{<i}L_{B_{ij}}a_{>i} C_j,\qquad
 P_R=\sum_{i\ge j} a_{<i}R_{B_{ij}}a_{>i} C_j .
 \end{aligned} \tag{6}
$$
确实，第 $i$ 个外部因子的线性修正为 $\sum_{j\le i}x_jB_{ij}$。在它右边已有 $d-i$ 个奇算子，故该处的交换子就是 $L_{B_{ij}}-R_{B_{ij}}$。两次以上修正的总贡献可忽略。

## 3　核、余核与比较映射

本节说明后面使用的一点模论。把相差一个经过有限自由模的模映射的两个模映射称为稳定相等，记为 $\equiv$。继续允许忽略小秩，故这里自由模的维数总是 $O_d(L)$。稳定相等可左右复合。自由模是投射的，也是内射的，后一事实由顶次配对 $E\simeq E^*$ 得到。在忽略小秩的约定下同样可以提升和延拓。对自由源，可在自由生成元上取线性提升再按模结构延拓。对自由靶则作对偶。若所需等式在生成元上误差秩为 $o(L)$，延拓到全空间误差至多再乘固定的 $2^d$。对于奇映射可先反转一端奇偶并改变生成元作用的符号。

取正合行
$$
 0\longrightarrow \Omega^2 M\longrightarrow P_1
 \xrightarrow{\partial}P_0\longrightarrow M\longrightarrow0,
 \qquad P_1,P_0\text{ 自由}.
$$
$\Omega^2 M$ 即两步核。反向取自由模的两步余核 $\Sigma^2 M$。映射按行提升后限制到核，或延拓后投到余核。统一约定两端的包含与投影为偶，两个自由项之间的箭头为奇。比较两行时，竖直的端点映射取偶。若从通常的全偶正合行出发，在取两步核时应把左端的核和相邻的自由项一起移位，取两步余核时相应移位右端的两项。取两次核和两次余核在稳定意义下互逆。给出细节以固定用法。

* 两组提升的差在 $P_0$ 上落到另一行的中间箭头像内，可提升到另一行的 $P_1$。从 $P_1$ 上的差减去这个提升与 $\partial$ 的复合，便得到一个落在另一行两步核内的映射。它在原两步核上仍是原来的差，故该差经过自由模 $P_1$。延拓时用对偶论证。
* 同一证明允许各交换关系只按 $\simeq$ 成立，因为落在指定子空间之外的投影若秩为 $o(L)$，将其线性截去即可，模映射性质仍按 $\simeq$ 成立。对经过自由项的映射，可在第一步提升后就使核上取零。于是上述运算在稳定意义下无歧义。
* 对两个选择的自由正合行提升恒等映射，再反向提升。复合与恒等稳定相等，故选择不影响结论。对 $\Sigma^2M$ 取两步核时可直接使用定义它的那一行，得到 $M$。反向同理。

### 3.1　显式的两行

用 $F(N)=E\otimes N$ 表示带对角作用的模，其中
$$
 e_i(u\otimes v)=e_i u\otimes v+(-1)^{|u|}u\otimes e_i v .
$$
记 $l_i$ 为仅在第一因子上左乘 $e_i$。$F(N)$ 以 $1\otimes N$ 为自由生成空间，由外次数的三角关系即得。置 $\Gamma^j$ 为次数 $j$ 的除幂空间，基记为 $y^{[\nu]}$，$\partial_i y^{[\nu]}=y^{[\nu-\mathbf e_i]}$，负下标记零。另用 $S^j$ 表示普通齐次多项式。取
$$
 \begin{array}{lll}
 P_j=\Gamma^j\otimes F(M),&
 \partial=\sum l_i\partial_i,&
 P_0\xrightarrow{\epsilon}M\text{ 取外次数零},\\
 Q^j=S^j\otimes F(M),&
 \delta=\sum x_i l_i,&
 M\xrightarrow{\iota} Q^0\text{ 乘顶外元}.
 \end{array}
$$
两个微分均为奇模映射，$\epsilon,\iota$ 为偶模映射。正合性可逐个坐标检验。第一行固定每个坐标的除幂次数加外指标出现次数，任一正的坐标提供一对同构项。第二行固定多项式次数加外指标缺失次数，同样成立。故可取
$$
 \Omega^2 M=\ker(P_1\to P_0),\qquad
 \Sigma^2 M= Q^1/\delta Q^0 .
$$
此处保留所写奇偶，两个定义行的中间箭头均为奇，端点均为偶。

对齐次矩阵 $T:M\to M$，记 $\Phi(T):F(M)\to M$ 为在 $1\otimes M$ 上等于 $T$ 的模映射。另记 $\Psi(T):M\to F(M)$ 为顶外系数是 $T$ 的模映射。后者存在唯一，直接展开为
$$
 \begin{aligned}
 \Phi(T)(e_K\otimes v)&=(-1)^{|K||T|} (a_K T)v,\\
 \Psi(T)v&=\sum_{I\subset[d]}
   (-1)^{d|I|-\binom{|I|}2-\sum_{i\in I}i}
       e_{[d]\setminus I}\otimes (a_I T)v .
 \end{aligned} \tag{7}
$$
第一式按外指标个数归纳。第二式从顶系数依次解模映射方程，即比较 $e_i\Psi(T)$ 与 $(-1)^{|T|}\Psi(T)A_i$ 的各外单项式系数。特别地，
$$
 \Phi(T)l_i=(-1)^{|T|}\Phi(a_iT),\qquad
 l_i\Psi(T)=-\Psi(a_iT) .
$$
第二式用 $d$ 为偶数。由 $\epsilon\Psi(C_0)=\pm a_1\cdots a_d C_0$ 可见 (6) 中的首项经过自由模。

## 4　将 (6) 解释为两个复合

用 $\Phi(B):P_2\to M$ 表示在除幂基的 $(i,j)$ 项使用 $\Phi(B_{ij})$，对角也只取一次。由 (4)、(7)，它消去 $\partial P_3$，故有偶映射
$$
 \alpha:\Omega^2 M\to M,\qquad \alpha\partial=\Phi(B).
$$
同样 $\Psi(B)=\sum_{i\ge j}x_ix_j\Psi(B_{ij}):M\to Q^2$ 被 $\delta$ 消去。经 $\delta:Q^1/\delta Q^0\to Q^2$ 的逆得到偶映射
$$
 \alpha':M\to\Sigma^2 M,\qquad\delta\alpha'=\Psi(B).
$$
再用 (5) 定义
$$
 \gamma:M\to\Omega^2M,\quad
 \gamma(v)=\sum_j y_j\otimes\Psi(C_j)v,\qquad
 \gamma':\Sigma^2M\to M,\quad
 \gamma'\!\left[\sum_j x_j\otimes u_j\right]=\sum_j\Phi(C_j)u_j .
$$
后两式的值落在核内及在商上良定义，均按 $\simeq$ 理解。

有
$$
 P_L\simeq\alpha\gamma,\qquad P_R\simeq-\gamma'\alpha'. \tag{8}
$$
第一式用第 3.1 节的正合性显式取原像。对 $y_j\otimes e_U$，取 $\{j\}\cup U$ 中的最大指标 $i$。若 $i\in U$，把它从外幂中按符号移到除幂中，已在除幂中时将指数加一，系数仍为一。否则取零。这给出 $\partial$ 的收缩同伦，因为固定每个坐标的次数之和时，最大活跃坐标上的两项互逆，其他坐标的微分与此同伦反交换。

作用于 $\gamma$ 后再用 $\Phi(B)$。在 (7) 的记号下，非零项有 $i\ge j$，$K=[d]\setminus(I\cup\{i\})\subset[i-1]$，给出的矩阵是
$$
 (a_K B_{ij})(a_I C_j).
$$
移出最大外指标的符号与 $\Phi$ 的奇映射符号相消，剩下 (7) 的符号，其指数模二等于
$i-1-|K|+\sum_{k\in K}k-|K|(|K|+1)/2$。这正是用超导子展开 $a_{<i}(B_{ij}(a_{>i}C_j))$，让 $K$ 的导子作用到第一因子时的符号。

第二式用 $\delta$ 的同伦。在 $x_ix_j\otimes e_{[d]\setminus I}$ 上，取多项式指标与缺失外指标的并集中的最大指标。只有它同时出现在多项式和外幂中时，才按外幂符号把它从两处各删一次。由同一两项论证，这是收缩同伦。对 $i\ge j$ 的非零项该最大指标必为 $i$，且 $I\subset[i-1]$。用 $\Phi(C_j)$ 后得到
$$
 (a_{[d]\setminus(I\cup\{i\})} C_j)(a_I B_{ij}).
$$
设 $l=|I|$，符号指数为 $dl-\binom l2-\sum I+i-1-l$，其中 $\sum I$ 表示指标和。在 $P_R$ 的超导子展开中，指数为 $d-i+l(d-1)-\sum I-\binom l2$，相差奇数。这证明 (8)。

## 5　两个比较恒等式

本节证明
$$
 \Omega^2\alpha'\equiv\alpha,\qquad
 \alpha\,\Omega^2\alpha\equiv0 . \tag{9}
$$

### 5.1　同一个二次矩阵的两种表示

第一式只需构造下列正合行之间的提升，端点分别为 $\alpha,\alpha'$。
$$
 \begin{array}{ccccccc}
 \Omega^2 M&\longrightarrow&P_1&\xrightarrow{\partial}&P_0&\xrightarrow{\epsilon}&M\\
 \downarrow\alpha&&\downarrow U&&\downarrow V&&\downarrow\alpha'\\
 M&\xrightarrow{\iota}&Q^0&\xrightarrow{\delta}&Q^1&\longrightarrow&\Sigma^2 M .
 \end{array}
$$
用新变量 $y$ 的普通多项式编码除幂基上的各列。一个从 $P_j$ 到 $Q^l$ 的模映射由它在 $1\otimes M$ 上的矩阵决定，记为外代数取值的双齐次式 $g(y,x)$。若映射的奇偶次数为零，预合成 $\partial$ 在生成元上给出
$$
 D_y g=\sum_i y_i(l_i+\widehat a_i)g,\qquad
 \widehat a_i(e_K\otimes T)=(-1)^{|K|}e_K\otimes a_i T .
$$
后合成 $\delta$ 给出 $l(x)=\sum x_i l_i$，它与 $D_y$ 反交换。

令 $\omega=e_{[d]}$。要找 $U,V$ 在生成元上的值 $g(y),u(x)$，满足
$$
 D_y g(y)=\omega\otimes B(y),\qquad
 D_y u(x)=l(x)g(y).
$$
第一式右端由 (4) 闭合，第二式右端也闭合，因为 $l(x)\omega=0$。二式都可从最高外次数逐次往下解。对当前闭合余项的最高外次数部分，先用 $l(y)$ 的同伦
$$
 \frac{\sum_i\partial_{y_i}\iota_{e_i^*}}{\deg_y+d-\deg_E}
$$
取原像，减去 $D_y$ 作用后的结果，最高外次数严格下降。分母在两式的待解余项上均为正，因 $y$ 次数分别为 2 和 1。得到的 $g,u$ 没有顶外次数部分，外次数 $d-1$ 的部分分别为
$$
 \tfrac12\sum_i\iota_{e_i^*}\omega\otimes\partial_{y_i}B(y),
 \qquad
 \tfrac12\sum_i\iota_{e_i^*}\omega\otimes\partial_{x_i}B(x).
$$
第二式用到了二次多项式的极化对称性。于是 $l(x)u(x)$ 被各 $l_i+\widehat a_i$ 消去，且顶外系数为 $B(x)$。由 (7) 的唯一性它等于 $\Psi(B)$。这给出 $\delta V=\Psi(B)\epsilon$，两个方程也给出 $U\partial=\iota\Phi(B)$ 在 $P_2$ 上成立及 $V\partial=\delta U$ 在 $P_1$ 上成立。故上图交换，证明第一式。

### 5.2　平方为零的条件

把每个 $B_{ij}$ 延拓为 $F(M)$ 上的奇模映射 $\widetilde B_{ij}$，在生成元上的值取 $1\otimes B_{ij}$。在除幂行上作
$$
 \widehat B=\sum_{i\ge j}\widetilde B_{ij}\partial_i\partial_j:
 P_{l+2}\longrightarrow P_l .
$$
有 $\partial\widehat B+\widehat B\partial=0$。在自由生成元上检验，外乘项相消，剩下的就是 (4) 的 $a(y)B(y)=0$。又 $\epsilon\widehat B=\Phi(B)$ 在 $P_2$ 上成立。故 $\alpha$ 的两步提升可取 $P_2\to P_0$ 上的 $\widehat B$ 及 $P_3\to P_1$ 上的 $-\widehat B$。具体地，$P_2$ 以 $\partial$ 映至 $\Omega^2M$，此处两步提升是奇的，因该满射为奇。等价地，将 $P_2,P_3$ 及其左端的核同时作奇偶移位，即是第 3 节所用的偶端点约定。

所以 $\alpha\,\Omega^2\alpha$ 在 $\Omega^4 M=\partial P_4\subset P_3$ 上预合成 $\partial:P_4\to\Omega^4M$ 后，得到 $\Phi(B)\widehat B$。它在生成元上的多项式为 $B(y)^2$。由 (4)，该多项式也是 $\Phi(D_3)\partial$ 在生成元上的值，符号由 $\Phi(D_3)l_i=-\Phi(a_iD_3)$ 给出。故复合在 $\Omega^4M$ 上经过自由模 $P_3$，证明第二式。

## 6　得到一个矩阵的核与余核

由 (9) 及两次核与两次余核互逆，$\alpha'\alpha\equiv0$。令
$$
 P=(-1)^{d(d+1)/2}\alpha\gamma,\qquad
 Q=(-1)^{d(d+1)/2}\gamma'\alpha'.
$$
由 (6)、(8)，有 $P+Q\equiv1$，$QP\equiv0$，故 $P^2\equiv P$。下一步要把这个分解在实际向量空间上实现。

若 $e_{[d]}M=0$，则经过自由模的自映射把 $M$ 送入 $JM$，仍允许可忽略的误差。这是因为自由模中被顶乘积消去的正是其 $J$ 倍。模映射与各 $e_i$ 交换至多有符号，因此 $d+1$ 个这样的自映射复合即为零，按 $\simeq$ 理解。于是 $(P^2-P)^{d+1}\simeq0$。取多项式 $f$ 使 $f(t)$ 在模 $t^{d+1}$ 时为零，在模 $(1-t)^{d+1}$ 时为一。两模互素，故可取到。用 $f(P)$ 代替 $P$，不改变稳定类，并且现在 $P^2\simeq P$。

在 $M$ 中同时要求 $P^2(e_Iv)=P(e_Iv)$ 及 $P(e_Iv)=e_IPv$ 对所有 $I$ 成立，含空集。这个余维 $o(L)$ 的子空间对 $E$ 和 $P$ 都封闭。对 $E$ 的封闭性来自单项式乘法，对 $P$ 的封闭性用 $e_IPv=P(e_Iv)$ 和 $P^2(e_Iv)=P(e_Iv)$ 即得。故舍去 $o(L)$ 维后，得到实际直和 $X\oplus Y$，$P$ 投到 $X$，$1-P$ 投到 $Y$。这样的舍取不影响按 $\simeq$ 计算的模结构，因包含的任一线性左逆均与模作用交换到小秩误差。

在稳定意义下，$\alpha=P\alpha$，$\alpha'=\alpha'Q$。由 (9)，$\alpha$ 也满足 $\alpha=\alpha\,\Omega^2 Q$。因此它限制为
$$
 \Omega^2Y\longrightarrow X .
$$
这是稳定同构。它有右逆，由 $P$ 的复合公式可得。又 $\alpha'$ 在 $Y$ 上有左逆，由 $Q$ 的公式可得。取两次核并用 (9) 得上述限制也有左逆。

选 $Y$ 的极小自由表示
$$
 E^u\xrightarrow{T}E^v\longrightarrow Y\longrightarrow0 .
$$
取 $T$ 为奇映射，投影到 $Y$ 为偶。可移位源自由模以满足此约定，普通维数和秩不变。先提升 $Y/JY$ 的基，再对第一步的核做同样操作。由 $J$ 幂零所得映射满到相应空间，且
$$
 \operatorname{im}T\subset JE^v,\qquad
 \Omega^2Y=\ker T\subset JE^u .
$$
因此 $\Omega^2Y$ 和 $X$ 上的顶乘积都为零。此时稳定同构给出小秩误差下的同构。确实，取互逆稳定类的代表，两种复合均是恒等加经过自由模的映射。后者在此意义下幂零，故两种复合均可用有限几何级数求逆。因此
$$
 \dim M=\dim\ker T+\dim\operatorname{coker}T+o(L), \tag{10}
$$
每个固定收缩乘积在 $M$ 上的秩也等于在这两个空间上的秩之和加 $o(L)$。只需将近似互逆映射与该乘积交换，并在两边使用秩的次可加性。至此也解释了为何计算中可以忽略小秩，而不用预设近似模映射能在原空间上改成严格模映射。

## 7　两端合计与随机乘积

令 $c=\binom d{d/2}$，$d$ 仍取偶数。由于 $T$ 把 $J^{d/2}E^u$ 送入 $J^{d/2+1}E^v$，
$$
 \dim\ker T\ge\frac{(2^d+c)u-(2^d-c)v}{2}.
$$
将核与余核一起计数，得
$$
 \dim\ker T+\dim\operatorname{coker}T\ge c(u+v). \tag{11}
$$
这就是需要极小表示的原因。两端都可以按自由模内的子空间计算，余核一端先取线性对偶。线性转置作用下自由模仍然自由，乘积只有反序带来的符号。

对 $E^u$ 中任一稳定子空间 $Z$，将自由外单项式取成正交归一基。第 $j$ 组全部 $a$ 个生成元的乘积为范数不超过一的外乘，其在 $Z$ 上的秩至少为 Hilbert–Schmidt 范数平方。对所选 $t$ 组取算术平均，所得平方范数是一个对角算子在 $Z$ 上的压缩迹。每个外单项式的对角元正是该单项式完全缺失的组数除以 $t$。

对均匀外单项式，完全缺失的组数服从 $\operatorname{Bin}(t,2^{-a})$，因为各组指标互不相交。因此除去至多 $2^d u/d^4$ 维的坐标，所有对角元至少为
$$
 2^{-a}-\sqrt{2\log d/t} .
$$
这是二项分布的指数矩下尾界。对 $\ker T$ 和 $(\operatorname{coker}T)^*$ 分别应用，因 (11) 且 $c\ge2^d/(d+1)$，两端的尾部损失合计至多为 $(d+1)/d^4$ 倍的 (11) 左端。代入 (10)，再加上自由部分上的精确值，得对所选的 $t$ 组有
$$
 \frac1t\sum_{j\ {\rm selected}}\operatorname{rank}T_j
 \ge \left(2^{-a}-\sqrt{2\log d/t}-(d+1)/d^4\right)L-o(L).
$$
这个下界对所有好抽样一致，否则选出违反它的一条序列即可。坏抽样概率为 $o(1)$。对所选组的平均值取期望，恰好得到原来预设的 $m$ 组的算术平均。先沿原序列取下极限，再令偶数 $t\to\infty$。反向的 $2^{-a}L$ 上界由顶乘积检验对每组都成立，故得 (1a)。非负的相对缺损 $1-2^a\operatorname{rank}T_j/L$ 的平均趋于零，以平均值的平方根为阈值，便得到开头除 $o(m)$ 组外的自由项结论。

[标准库复算程序](free16_check.py)检查 (7)、(8) 的外幂符号、两种收缩同伦、比较映射、(11) 的计数及整组缺失分布。一般证明依赖上面的两步核比较和所引各稿中的过滤及常数项恒等式，尚待独立审阅。
