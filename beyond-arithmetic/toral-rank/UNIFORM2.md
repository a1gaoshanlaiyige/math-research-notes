# 十维主环面丛中任意一族收缩的共同核

沿用[联合秩稿](UNIFORM.md)的独立化。底空间 $B$ 是连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbf Q)=0$。独立化后的主 $T^r$ 丛记为 $X\to B$，$W$ 为陈类张成的 $r$ 维复空间。置
$$
 H=H^*(X;\mathbf C),\qquad L=\dim H,\qquad
 b=b(B),\qquad Q=2^r,\qquad \beta=bQ/L .
$$
对 $A\subset W^*$，记 $\mathcal R(A)$ 为 $H$ 上沿 $A$ 的一组基作联合收缩的秩。

**定理（工作稿）。** 对任意上述主丛序列和整数 $D\le r$，若
$$
 D\to\infty,\qquad \log\beta=o(D),
$$
则
$$
 \boxed{\displaystyle \inf_{\dim A=D}\mathcal R(A)\ge L-o(L).} \tag{1}
$$
这将联合秩稿式 (8b) 的损失从 $F_4+o(L)$ 降为 $o(L)$，并放宽了对 $\beta$ 的条件。若 $b$ 和 $Q/L$ 都至多按 $r$ 的多项式增长，则 $D/\log r\to\infty$ 已经足够。不限制奇次比例。结论本身不证明 $L\ge Q$。

证明先在指定的方向空间中抽取固定个数的方向，使低列及其对偶高列在舍去小维数后成为自由外代数模。利用这个自由性，可以在正式计算 Laurent 常数项前，逐阶消去低高两端与中间部分之间的微扰项。中间部分至多需要留下一个非线性因子。其左右两侧的收缩乘积用下面的外代数估计处理。

## 1　外代数模的两个维数估计

固定 $d\ge1$，令 $E$ 是 $d$ 个生成元上的复外代数，$J$ 为其正次理想。对任意有限维左 $E$ 模 $M$，记
$$
 S(M)=\{x:Jx=0\},\qquad
 c_j=\binom dj,\quad H_k=\sum_{j=0}^k c_j .
$$
对 $0\le k\le d$，有
$$
 \begin{aligned}
 \dim\big(S(M)\cap J^k M\big)&\le \frac{c_k}{H_k}\dim M,\\
 \operatorname{rank}\big(M\to\textstyle\bigoplus_{|I|=d-k}M,\quad
           x\mapsto(e_Ix)_I\big)&\le 2^{-d} H_k\dim M .
 \end{aligned} \tag{2}
$$
这里 $e_I$ 是相应的有序生成元乘积。另有 $\operatorname{rank}(e_I|M)\le 2^{-|I|}\dim M$，由第二式只对 $I$ 中的生成元取 $k=0$ 即得。

**证明。** 取 $J$ 的幂给出的伴随分次模 $G$。写 $h_j=\dim G_j$，$s_j=\dim(S(G)\cap G_j)$，有
$$
 \frac{h_j-s_j}{c_j}\ge\frac{h_{j+1}}{c_{j+1}}\qquad(0\le j<d).
$$
确实，在自然满射 $\Lambda^j\mathbf C^d\otimes G_0\to G_j$ 下取 $S(G)\cap G_j$ 的原像 $U$。生成元外乘 $U$ 后落到下一级满射的核。外乘像之和至少有 $(d-j)\dim U/(j+1)$ 维，因为对 $U$ 的正交基计所有坐标外乘的范数平方和，得到 $(d-j)\dim U$，从像之和的正交基反向计所有收缩则每个基向量至多贡献 $j+1$。这就给出所述不等式。

令 $a_j=h_j/c_j$，$a_{d+1}=0$，则 $s_j\le c_j(a_j-a_{j+1})$，且 $\dim M=\sum_j H_j(a_j-a_{j+1})$。比值 $c_j/H_j$ 随 $j$ 非增，因为 $H_j/c_j$ 中向前每步相乘的因子 $c_{i-1}/c_i=i/(d-i+1)$ 随 $i$ 递增。$S(M)\cap J^kM$ 的伴随分次嵌入 $\bigoplus_{j\ge k}(S(G)\cap G_j)$，故得第一式。

又因 $a_j$ 非增，$\dim J^{d-k}M=\sum_{j\ge d-k}c_j a_j\le 2^{-d} H_k\dim M$。对线性对偶模使用此式，便得第二式。对偶上的生成元可直接取线性转置，乘积次序反转的符号不影响秩。

## 2　低列和高列中的自由直和项

以下先固定 $d$，再令 $D\to\infty$。记 $\mathcal F$ 为底次数过滤，$V=H/\mathcal F^4H$。可以在每个 $A$ 内选出 $d$ 个方向，使相应的收缩给出 $E$ 模结构，且
$$
 \dim S(V)\le 2^{-d}\dim V+o(L). \tag{3}
$$
误差对 $A$ 一致。

为见此点，取适配 $A$ 的基，随机无放回抽取前 $D$ 个对偶坐标中的 $d$ 个。在[联合秩稿第 1 节](UNIFORM.md)记号下，取
$$
 u=\log(\beta D),\qquad K=\lceil D/2-\sqrt{Du}\rceil .
$$
最终 $K>d$，且 $K/D\to1/2$。在 $t\ge d+3$ 的各次，直接用该稿式 (3) 后的 $\mathbb E Z_d^t$ 上界。其中高支撑块的系数 $\binom{D-K+2}d/\binom Dd$ 趋于 $2^{-d}$。低支撑块与所有 $t<d+3$ 的未计格子合起来至多花费
$$
 bQ\,2^{-D}\sum_{j<K}\binom Dj
 \le bQ e^{-2u}=o(L).
$$
这是因为未计格子的活跃外指标个数至多为 $d$，而低支撑块连同系数指标也不足 $K$ 个。取不超过期望的一次抽取即得 (3)。

由 (3)，$V$ 有一个自由直和项 $V_0$，其余维 $e=o(L)$。下面说明此步。设 $z=\dim S(V)$，则 $V^*/JV^*$ 有维数 $z$。提升一组基得到满射 $E^z\to V^*$，因为 $J$ 幂零。核维数 $\delta=2^dz-\dim V=o(L)$，故全部生成元的乘积在 $V^*$ 上有秩至少 $z-\delta$。转置后在 $V$ 上有同样的秩。取这个乘积下像线性无关的一组齐次原像，它们生成自由子模。事实上，假若有关系，取出现的最低外次数的一个单项式，乘上其补单项式就得到这些顶乘积像的非平凡关系。因此可取
$$
 e\le (2^d-1)\delta .
$$
自由子模可裂出，因为外代数的顶次乘积给出 $E\simeq E^*$，这里 $E^*$ 取右正则模的线性对偶。于是 $\operatorname{Hom}_E(-,E^*)$ 等同于取线性对偶，故自由模内射。上述直和分裂均可按总次数作，取收缩映射的零次齐次部分即可。

由总空间对偶，$\mathcal F^7H$ 与 $V$ 完美配对，沿每个方向的收缩互为带次数符号的转置。故在 $\mathcal F^7H$ 中也有余维 $e$ 的自由直和项 $U_0$。此处也可只用顶乘积秩相同。先对 $H\to V\to V_0$ 取模截面，再在该满射的核中裂出 $U_0$。得到保持所选 $d$ 个收缩的分解
$$
 H=F\oplus M,\qquad F\simeq V_0\oplus U_0\text{ 自由}, \qquad
 \operatorname{rank}(M\to V)\le e,\quad
 \operatorname{rank}(\mathcal F^7H\to M)\le e . \tag{4}
$$
最后的箭头为直和投影。这里的 $M$ 不要求等于过滤的中间子商。

## 3　消去微扰矩阵的非对角块

沿所选方向取变量 $x_1,\ldots,x_d$，按[四方向稿第 2 节](FOUR.md)在 $H$ 上取微扰矩阵
$$
 D(x)=D^{[1]}+D^{[2]}+\cdots,\qquad D^{[1]}=\sum_j x_j A_j,
 \qquad A_j=-I_j,\qquad D(x)^2=0 .
$$
方括号表示多项式次数。$D^{[a]}$ 的系数改变上同调次数 $1-2a$。以下 $D(x)$ 表示矩阵，单独的 $D$ 仍是方向空间的维数。

存在 $P(x)=1+\sum_{a\ge1}P^{[a]}$，系数改变上同调次数 $-2a$，使
$$
 \widetilde D=P^{-1}D(x)P
$$
相对于 (4) 逐阶分块对角。只需做到六次，下面说明一般递推。

在两个非对角块 $\operatorname{Hom}(F,M)$ 和 $\operatorname{Hom}(M,F)$ 上作
$$
 T\longmapsto A_jT-(-1)^{|T|}TA_j .
$$
这些算子反交换且平方为零，给出自由 $E$ 模。确实，把 $M$ 按齐次的一维平凡商逐步分解，可先按 $J^iM$ 过滤，再细分各层。对两个 Hom 空间取诱导过滤，逐层得到移位的 $F$ 或其带次数符号的对偶。它们都是自由模，故扩张依次分裂。对偶自由也可由每一份正则模的顶乘积仍有秩一看出。

于是 $\partial T=D^{[1]}T-(-1)^{|T|}TD^{[1]}$ 在上述非对角块取值的多项式中，在正多项式次数处正合。逐份自由模上这是 $\sum x_j e_j\wedge$，它与 $\sum \partial_{x_j}\iota_{e_j^*}$ 的反交换子在多项式次数 $a$、外次数 $l$ 处是 $a+d-l$ 倍恒等。正多项式次数时该数非零。

若至 $a-1$ 次都已分块对角，$a\ge2$，由平方为零的 $a+1$ 次部分，当前第 $a$ 次的非对角块 $Z$ 满足 $\partial Z=0$。取 $T$ 满足 $\partial T=-Z$，其多项式次数为 $a-1$，上同调次数可取 $-2(a-1)$。用 $1+T$ 作相似变换，恰好消去 $Z$，此前项不变。依次相乘即得 $P$。常数项为恒等保证形式逆存在。

## 4　中间部分只需保留一次非线性修正

取配合 $d$ 个方向的外生成元 $\lambda_1,\ldots,\lambda_d$，记 $a_i$ 为相应陈类的闭代表。用[三方向稿第 2 节](BRIDGE.md)的链模型与过滤分裂，记代表、投影、同伦为 $i,\pi,g$。这里 $\theta$ 是所选链收缩与 $-x_j$ 的线性组合，
$$
 i_x=(1+g\theta)^{-1}i,\qquad \pi_x=\pi(1+\theta g)^{-1},
 \qquad D(x)=\pi\theta i_x .
$$
模型的底次数 1 为零，底次数至多为 10，且
$$
 i,\pi\text{ 保持过滤},\qquad
 g(\mathcal F^3)\subset\mathcal F^2,\qquad
 g(\mathcal F^{10})\subset\mathcal F^8 .
$$
这些选择只用陈类独立及其八次对偶，不要求它们张成全部二次上同调。

令 $\widetilde D_j=\widetilde D(x_1,\ldots,x_j,0,\ldots,0)$，写
$$
 (\widetilde D_j-\widetilde D_{j-1})/x_j=A_j+B_j ,
 \qquad \delta_j(T)Z=TZ-(-1)^j ZT.
$$
$B_j$ 只含前 $j$ 个变量且无常数项。以 $m_z$ 为链上左乘，$\lambda_{[d]}$ 为有序外积。置
$$
 C_\nu=P^{-1}\pi_x m_{\lambda_{[d]} a^\nu} i_x P.
$$
则有
$$
 1_H=(-1)^{d(d+1)/2}\operatorname{CT}
 \left[\delta_1(A_1+B_1)\cdots\delta_d(A_d+B_d)
        \sum_{|\nu|\le5} x^{-\nu} C_\nu\right]. \tag{5}
$$
确实，[四方向稿式 (4) 至 (6)](FOUR.md)取标量 $l=1$，其求和上限 5 来自六重陈类乘积为零，推导对任意 $d$ 成立。先将该稿各个 $Q_I$ 及微扰矩阵同时用 $P$ 作相似变换。交换子递推保持成立，$Q_I$ 的极点仍只在 $I$ 的变量上，且 $Q_\varnothing(0)=1_H$。依原递推从右向左提取常数项，即得 (5)。这里每个 $\widetilde D_j$ 都在变基后再令后续变量为零。

在 (5) 前后限制、投影到 $M$。外部因子 $A_j+B_j$ 已分块对角，故可在 $M$ 上逐项使用中间矩阵 $C_\nu$ 的压缩。称外部所有 $B_j$ 给出的总多项式次数为 $b'$。若 $b'\ge2$，每项在 $M$ 上的秩至多为 $2e+2$。具体地，拆开 $C_\nu$ 的四个幂级数因子，固定其单项式。记 $i_xP$ 的次数为 $a$，$P^{-1}\pi_x$ 的次数为 $c$，则
$$
 |\nu|=a+c+b' .
$$
按 (4)，先花至多 $e$ 维，把中间算子的输入限制到 $M\cap\mathcal F^4 H$。在 $i_xP$ 后底次数至少为 $4-2a$，允许一个秩至多一的例外。$a=0$ 时直接成立，$a\ge2$ 时下界非正。$a=1$ 时 $-g\theta i$ 的输出底次数至少为 2，而 $iP^{[1]}$ 只有投向单位的部分可能违反下界，因为正次上同调位于 $\mathcal F^2H$。

乘以 $\lambda_{[d]}a^\nu$ 后，底次数至少为
$$
 4-2a+2|\nu|\ \ge\ 8+2c .
$$
若 $c=0$，投影后落在 $\mathcal F^8H$。若 $c=1$，$-\pi\theta g$ 仍给出 $\mathcal F^8H$ 中的向量，$(P^{-1})^{[1]}\pi$ 则经过至多一维的 $\mathcal F^{10}H$。若 $c\ge2$，乘法后已为零。最后 $\mathcal F^8H\to M$ 的秩至多为 $e$。合并两端得到所述上界。固定 $d$ 时只涉及有限项，这一部分总秩至多为
$$
 C_d(2e+2),\qquad C_d=2^d\binom{d(d+4)+5}{5}.
$$
这里按左右乘法计 $2^d$ 种，再分配至多五次给 $d$ 个外部因子和四个中间幂级数因子的各个变量。分配后 $\nu$ 已经确定。由于 $1/L\le\beta 2^{-r}=o(1)$，总秩为 $o(L)$。

## 5　从左右乘积得到共同核上界

取 $1\le k<d$。在 $M$ 上把式 (5) 的源限制到 $S(M)$，靶投到 $M/J^kM$。左侧秩恰为 $\dim S(M)-\dim(S(M)\cap J^kM)$。右侧已可略去总秩 $o(L)$ 的 $b'\ge2$ 部分。

若 $b'=0$，任一右乘的 $A_j$ 都使该项为零。全在左边时，像在 $J^dM$ 内。剩下 $b'=1$ 的各项恰有一个 $B_j$，只用其一次系数
$$
 B_{j,h}=[x_h]B_j,\qquad 1\le h\le j\le d .
$$
固定 $j,h$ 后，所有中间贡献可先合为一个矩阵，因为只需取 $\sum_\nu x^{-\nu}C_\nu$ 的 $x_h^{-1}$ 系数，其余变量的指数均为零。

* 若 $B_{j,h}$ 在左边，其余因子也都必须在左边。它分隔出长度 $j-1,d-j$ 的两段收缩，较长者的秩至多为 $2^{-\lfloor(d-1)/2\rfloor}\dim M$。
* 若 $B_{j,h}$ 在右边，它必须最先作用于输入。若左边有至少 $k$ 个收缩，输出在 $J^kM$ 中。其余情形下右边在 $B_{j,h}$ 之后还要作用至少 $d-k$ 个互异收缩。固定 $j,h$ 后，这些项的和经过同一个映射
  $$
   x\longmapsto (e_I B_{j,h}x)_{|I|=d-k} .
  $$
  因为每个更长的乘积可先取其中 $d-k$ 个，再由相应分量作后续运算。由 (2)，该映射秩至多为 $2^{-d}H_k\dim M$。这里无需按右乘位置的子集数再乘一个二项式系数。

由 (2) 的第一式与上述分类，得到
$$
 \dim S(M)\le
 \left[\frac{c_k}{H_k}+
 \frac{d(d+1)}2
 \left(2^{-\lfloor(d-1)/2\rfloor}+2^{-d}H_k\right)\right]\dim M
 + C_d(2e+2). \tag{6}
$$
$F$ 自由，故 $\dim S(F)=2^{-d}\dim F$。全部 $D$ 个收缩的共同核包含于 $S(F)\oplus S(M)$。因此对每个固定的 $d,k$，
$$
 \limsup\ \sup_{\dim A=D}\frac{L-\mathcal R(A)}L
 \le 2^{-d}+\frac{c_k}{H_k}+
 \frac{d(d+1)}2\left(2^{-\lfloor(d-1)/2\rfloor}+2^{-d}H_k\right). \tag{7}
$$

最后令 $d\to\infty$，取 $k=\lfloor d/2-d^{2/3}\rfloor$。二项分布尾界给出 $2^{-d}H_k\le e^{-2d^{1/3}}$。对每个固定 $j\ge0$，有 $c_{k-j}/c_k\to1$，所以 $H_k/c_k\to\infty$。式 (7) 的右侧趋于零，得到 (1)。两次取极限的次序使 $C_d$ 的增长不影响结论。这里未给出有实用大小的有限起点。

[标准库复算程序](uniform2_check.py)检查小维数单项式模上的两个估计、自由模上的多项式同伦、常数项左右分组、变基后的过滤次数和式 (7) 的若干取值。一般情形依赖以上论证及引用的链模型和常数项公式，尚待独立审阅。

[长度可变的推广](POWERS14.md)保留了抽样和分块的误差，给出单次共同核的收敛速度，也处理全部长度为 $j$ 的收缩乘积。
