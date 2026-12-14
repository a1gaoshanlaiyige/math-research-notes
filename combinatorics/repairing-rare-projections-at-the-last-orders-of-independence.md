# 几乎查遍一张真值表：修复最罕见的投影
## Repairing rare projections at the last orders of independence

*内部候选证明，未经外审或机器形式化，不主张优先权。*

**Abstract.** An $`n\times b`$ random binary table must look exactly uniform on any $`n-r`$ rows. Count its distinct columns in the *worst* member of the support. For every fixed $`r\ge2`$ we strictly improve the independent-even-completion bound throughout the unresolved range. The obvious lower bound remains sharp on a nontrivial interval past one column per visible word. For $`r=2`$ the upper bound is at most the old one with a whole extra row omitted, subject only to the obvious floor. The proof changes the law separately on exceptional fibers. Cross-effects are controlled by the harmonic mean of two occupancy generating functions, not by the cost of their worst pair. A near-identity inverse restores all the marginals exactly.

**例子。** 有 $`n=2^m`$ 个输入、$`b`$ 位输出。任给 $`n-2`$ 个输入，整块 $`(n-2)b`$ 比特都要精确独立均匀。令 $`N=2^n`$。当 $`b/N\to c`$，即使 $`c`$ 从 $`1/4`$ 增大到 $`11/36`$，也能一直做到：抽到的**每个**函数只需 $`(1/4+o(1))N`$ 个二输入门。这段的首项不能再降。不计抽签的代价，也不要求同一张带种子的电路。

## 1. 典型表与最坏表

记

$$
k=n-r,\qquad L=2^k,\qquad q=2^{r-1},\qquad N=2^n=2qL,\qquad x=b/L .
$$

分布可以任意加权；可行指每个 $`k`$ 行投影都是全部 $`2^{kb}`$ 张子表上的均匀律。记 $`D`$ 为不同列数，$`d(n,b,r)`$ 为可行分布中最小的支撑最大 $`D`$。总有

$$
\min\{b,L\}\le d(n,b,r)\le b. \tag{1}
$$

下界只用某一个子表必须出现。当 $`n=2^m`$，把列当成 $`m`$ 位输入上的布尔函数。二输入以下的布尔门单位计费、常数和扇出免费；先按每个支撑成员取最少门数，再取支撑最大，再对分布取最小。该量夹在 $`d-m-2`$ 与 $`d+O(\sqrt N+n)`$ 之间：一个门至多新添一列；反向先算出全部单点指示，再将输入集合平分，对每半制出所有子集指示，每个不同列添一个 OR 即可。只要 $`r`$ 固定，这两项误差都是 $`o(L)`$。

记 $`f_j`$ 是在连续整数间线性插值的函数

$$
f_j(a)=j[1-(1-1/j)^a]\qquad(a=0,1,\ldots).
$$

在任何给定子表上，把每列独立补成偶校验字，若可见词的重数为 $`a_w`$，则

$$
E[D\mid\text{子表}]=\sum_w f_q(a_w)\le L f_q(x). \tag{2}
$$

[Poisson faces and the number of distinct truth columns](poisson-faces-and-the-number-of-distinct-truth-columns.md) 的定理 2 和 §6 将此转成支撑上界 $`L f_q(x)+o(L)`$。该文还给出下界 $`Lq(1-e^{-x/q})-o(L)`$；相应的典型不同列数下端，不能自动当作最坏支撑上界。以下仅作比较，不以该文的刚性为输入。

**定理 1.** 固定 $`r\ge2`$，$`n\to\infty`$，$`x`$ 在 $`[1,\infty)`$ 的任一紧段。下节定义一个一维上确界 $`B_q(x)`$，满足

$$
\begin{split}
d(n,b,r)/L &\le B_q(x)+o(1),\\
\max\{1,f_{2q}(2x)/2\}&\le B_q(x)< f_q(x)\qquad (x>1).
\end{split}\tag{3}
$$

若 $`1\le x\le3/2`$，或者 $`q=2`$ 而 $`x`$ 任意不小于一，则

$$
 B_q(x)=\max\{1,f_{2q}(2x)/2\}. \tag{4}
$$

尤其当 $`1\le x\le1+q/(2q-1)^2`$，有 $`d/L=1+o(1)`$。$`x\le1`$ 时由 (1) 已精确知道 $`d=b`$。在 $`r=2`$ 时 (4) 给出的上界恰为上一段中**再少查一行**的上界与一的较大者，按现行 $`L`$ 归一化。

下界式 (3) 的左端是对 $`B_q`$，不是对 $`d/L`$。对一般 $`x`$ 不主张 $`B_q`$ 是最优值。我们的上界分布只用偶校验列，不假定竞争的分布也这样做。

## 2. 一维数值界

放 $`j`$ 个独立球到 $`q`$ 个等可能盒，记非空盒数为 $`D_q(j)`$。给定 $`\theta>0`$，写

$$
 y=e^{-\theta},\qquad p_j=E\,y^{D_q(j)},\quad R_j=1/p_j,\quad
 M_s=2^{-s}\sum_{j=0}^s\binom sj R_j R_{s-j}. \tag{5}
$$

非整数 $`s`$ 对 $`\log M_s`$ 线性插值。这些量只依赖球盒参数。所需界是

$$
 B_q(x)=\sup_{\theta>0}\frac{\log M_{2x}}{2\theta}. \tag{6}
$$

**引理 1.** $`\log M_s`$ 关于 $`s\ge0`$ 凹。在 $`x\ge1`$ 上，(6) 是连续函数，满足 (3) 第二行。

**证明。** 取 $`Z\sim{\rm Bin}(q,y)`$，先把每个盒独立标绿，再要求全部球进绿盒，得 $`p_j=E(Z/q)^j`$，包括 $`p_0=1`$。故 $`R_j`$ 对数凹。给 $`J_s=j`$ 的概率正比于 $`\binom sj R_j R_{s-j}`$，则

$$
 M_{s+1}/M_s=E[R_{J_s+1}/R_{J_s}].
$$

$`J_{s+1}`$ 对 $`J_s`$ 的概率比在共同支撑上随 $`j`$ 增，因为除去常数是 $`(s+1)R_{s+1-j}/((s+1-j)R_{s-j})`$，且多出最右一点。因此 $`J_s`$ 随 $`s`$ 随机递增，所示期望递减。

$`\theta\downarrow0`$ 时 (6) 的被取上确界函数趋于 $`f_{2q}(2x)/2`$：先按两个等大半区拆球，再各占 $`q`$ 盒。$`\theta\uparrow\infty`$ 时趋于一，因为 $`s\ge2`$ 为整数时两边均非空的项在 $`M_s`$ 中增长如 $`e^{2\theta}`$。两端极限在紧段上一致，插值只涉有限个整数，故可加入两端取最大且结果连续。

对 $`x>1`$，任意有限正 $`\theta`$ 有

$$
 M_s\le E\exp\{\theta(f_q(J)+f_q(s-J))\}
       \le\exp\{2\theta f_q(s/2)\},\qquad J\sim{\rm Bin}(s,1/2).
$$

第一步用 Jensen，且整数 $`s\ge2`$ 时至少有一项严格。插值后仍严。零端也严，因为 $`f_q`$ 在每个正整数处斜率严格下降，$`J`$ 非退化且支撑含 $`0,1,2`$。无穷端则由 $`f_q(x)>1`$。证毕。

这里不能把最大号移进 (5)。在最罕见的子表上，我们可能要付指数大的改权；其对**另一张**子表的影响却是按二项式平均的。下面给出精确机制。

## 3. 稀有纤维的精确修复

**引理 2.** 设有限概率空间上有 $`H`$ 个交换的条件期望 $`P_j`$。给定好集 $`G`$，对每个 $`j`$ 给定对该投影可测的例外集 $`E_j`$ 和非负函数 $`g_j`$，使

$$
 \begin{array}{ll}
 g_j=0\ \text{在 }G^c,\qquad P_jg_j=1\ \text{在 }E_j,\\
 P_j1_{G^c}\le\eta\ \text{在 }E_j^c,\\
 \|P_i(1_{E_j}(1+g_j))\|_\infty\le\eta \quad(i\ne j).
 \end{array}\tag{7}
$$

若 $`(2^H-1)H\eta<1/2`$，则存在支撑在 $`G`$ 上的概率密度，其每个 $`P_j`$ 都为一。

**证明。** 写

$$
 \mathcal L f=1_{G\setminus\bigcup E_j} f+
             \sum_j 1_{E_j}g_j P_j f,\qquad
 P=1-\prod_j(1-P_j).
$$

则 $`\mathcal L`$ 为正算子，且对固定 $`i`$，

$$
 \|P_i(\mathcal L-1)f\|_\infty\le H\eta\|f\|_\infty.
$$

在 $`E_i`$ 上本项已精确给出 $`P_i f`$；在 $`E_i^c`$ 上只需付坏集损失和其余例外集的删去、加入两项。展开 $`P`$，每个非空积先作其中一个投影，其余都是压缩。所以 $`A=P(1-\mathcal L)`$ 的无穷范数小于 $`1/2`$。取 $`f=(1-A)^{-1}1`$，Neumann 级数给 $`\|f-1\|_\infty<1`$。由 $`P_iP=P_i`$ 得 $`P_i\mathcal L f=1`$，故 $`\mathcal L f`$ 合用。证毕。

取底空间为独立等可能的偶校验列，$`P_i`$ 为给定某 $`k`$ 行子表的条件期望。这些是有限交换群上的子群平均，因而交换；各投影本身已经均匀。两投影的互扰有如下界。记 $`a_w^{(j)}`$ 为在第 $`j`$ 个投影中可见词 $`w`$ 的重数。对任意 $`i\ne j`$，

$$
 \left\|P_i\prod_w R_{a_w^{(j)}}\right\|_\infty
   \le (M_{2x})^{L/2}\le e^{\theta L B_q(x)}. \tag{8}
$$

事实上，给定第 $`i`$ 张子表后，各列在第 $`j`$ 个投影中仍独立，各自均匀分布于某个仿射陪集。其方向空间 $`U`$ 是第 $`i`$ 投影的核在第 $`j`$ 投影下的像。$`U`$ 非零：在第 $`i`$ 隐去而第 $`j`$ 可见的坐标和另一个第 $`i`$ 隐去的坐标同时翻位即可，这里用了 $`r\ge2`$。取任一非零 $`u\in U`$，将 $`L`$ 个可见词按差 $`u`$ 配对。再给定每列落在哪一对。对内独立均匀，若某对收了 $`s`$ 列，它给条件期望的因子正好是 $`M_s`$。各对总列数是 $`b`$，按引理 1 的凹性即得 (8)。

## 4. 修复的成本由谐均值支付

固定 $`\varepsilon>0`$。以下常数可依赖 $`q,\varepsilon`$ 及 $`x`$ 所在紧段。写 $`B=B_q(x)`$，取

$$
 G=\{D\le (B+2\varepsilon)L\},\qquad
 E_j=\{P_j D>(B+\varepsilon)L\}. \tag{9}
$$

在 $`E_j^c`$，各列独立补全，改一列至多改变一个非空计数，故 $`P_j1_{G^c}\le e^{-c_0 L}`$，由有界差分不等式可取 $`c_0=2\varepsilon^2/\sup x`$。

先看另一投影下的例外概率。记 $`R(\theta)=\prod_w R_{a_w^{(j)}}`$，则 $`\log R=-\log P_j e^{-\theta D}`$。在该纤维上倾斜密度为 $`R e^{-\theta D}`$。不同可见词的贡献倾斜后仍独立，均在 $`[0,q]`$ 内。因此

$$
 (\log R)'=E_\theta D,\qquad
 0\le -(\log R)''={\rm Var}_\theta D\le q^2 L. \tag{10}
$$

在 $`E_j`$ 上，固定 $`\theta_0=\varepsilon/(2q^2)`$ 有 $`\log R(\theta_0)\ge\theta_0 L(B+3\varepsilon/4)`$。由 (8) 即知 $`P_i1_{E_j}\le e^{-3\theta_0\varepsilon L/4}`$。

对每个例外纤维取自己的 $`\theta`$，使 $`E_\theta D=(B+\varepsilon/2)L`$。确可取到：最小值至多为 $`L`$，只需每个非空组都选同一补全，其底概率至少 $`q^{-b}`$。凹性给

$$
 E_\theta D\le(\log R(\theta))/\theta\le L+b(\log q)/\theta.
$$

连同 (10)，可在 $`[\theta_0,\,4(\sup x)\log(q)/\varepsilon]`$ 内取值（若无例外则不必选）。由 (10) 和 Chebyshev，倾斜后

$$
  (B+\varepsilon/4)L\le D\le(B+3\varepsilon/4)L
$$

的概率至少一半，当 $`L`$ 充分大。取 $`g_j`$ 为倾斜律再限制到该带并归一的密度，在非例外纤维令它为零。于是

$$
 g_j\le 2R(\theta)e^{-\theta L(B+\varepsilon/4)}
                   \quad\text{在 }E_j. \tag{11}
$$

取步长不超过 $`1/L`$ 的等距网格覆盖给定紧区间，只需 $`O(L)`$ 个点。由 (10)，$`\log R`$ 在网格一格内变动不超过 $`q`$，故 (11) 可由相邻网点的同式乘常数支配。以全部网点的和取代按纤维选择的点，逐点用 (8)，得

$$
 \|P_i(1_{E_j}g_j)\|_\infty\le C L e^{-\theta_0\varepsilon L/4}
        \qquad(i\ne j).
$$

这里绝未在给定第 $`i`$ 张子表后把随机的 $`\theta`$ 当常数。于是 (7) 可取 $`\eta=e^{-c_1 L}`$，而 $`H=\binom nr=O_r(n^r)`$。用引理 2 再令 $`\varepsilon\downarrow0`$，得到 (3) 首行。

## 5. 第一段的精确解

接下来只需计算 (6)。整数点先令 $`A_j=y^2 M_j`$，$`a=1/q`$，则

$$
 A_2=\frac12+\frac{y}{2(a+(1-a)y)},\qquad
 A_3=\frac{3}{4(a+(1-a)y)}
     +\frac{y}{4(a^2+3a(1-a)y+(1-a)(1-2a)y^2)}. \tag{12}
$$

记 $`\lambda=2q/(2q-1)^2`$，则 $`f_{2q}(2+\lambda)=2`$。有 $`A_2\le1`$，且

$$
 1-(1-\lambda)A_2-\lambda A_3
 =
 \frac{(q-1)(1-y)^2[(2q-1)(q-2)y+q-1]}
 {2(2q-1)^2[1+(q-1)y][1+3(q-1)y+(q-1)(q-2)y^2]}
 \ge0 .
$$

由算术、几何均值比较，插值到 $`2+\lambda`$ 时 $`y^2 M_{2+\lambda}\le1`$。

另有 $`\log M_3\le\theta f_{2q}(3)`$。给出一份乘开即验的证书以处理小 $`q`$。令 $`z=e^\theta-1,\ w=q-2`$。将 $`f_{2q}(3)-2-(1+z)\partial_z\log A_3`$ 乘以下式

$$
 4q^2(q+z)(q^2+3qz+z^2-z)(4q^2+10qz+3z^2-3z)
$$

所得按 $`z^1,\ldots,z^5`$ 排列的系数为

$$
\begin{array}{l}
264+1196w+2102w^2+1881w^3+916w^4+232w^5+24w^6,\\
702+2631w+3698w^2+2491w^3+814w^4+104w^5,\\
597+1869w+2042w^2+948w^3+160w^4,\\
174+442w+336w^2+80w^3,\\
15+30w+12w^2 .
\end{array}
$$

常数项为零。这说明导数差非负，而在 $`\theta=0`$ 函数均为零。结合 $`[2,2+\lambda]`$ 与 $`[2+\lambda,3]`$ 两段的线性插值和引理 1 的低界，得 (4) 第一种情形。

## 6. 少查两行时的全区间

在 $`q=2`$ 时，写 $`T_j=y^2R_j`$。直接数两盒得

$$
 T_0=y^2,\quad T_1=y,\quad
 T_{j+1}=\frac{2T_j}{1+T_j}\quad(j\ge1).
$$

令 $`C_s=y^4 M_s=E[T_JT_{s-J}]`$，$`J\sim{\rm Bin}(s,1/2)`$。我们证明

$$
                     C_{s+1}\le C_s^{3/4}\qquad(s\ge3). \tag{13}
$$

这就够了，因为第 5 节已给 $`C_3\le y^{4(3/4)^3}`$，递推即 $`\log M_s\le \theta f_4(s)`$，插值后亦然。

将新来一球向左右各以一半概率分派。若 $`j,k\ge1,\ j+k=s`$，记 $`A=T_j,\ B=T_k`$。与目标逐项比较，差为

$$
 \begin{split}
 \Delta_{j,k}
 &=(AB)^{3/4}-\tfrac12(T_{j+1}T_k+T_jT_{k+1})\\
 &=(AB)^{3/4}-AB\bigg(\frac1{1+A}+\frac1{1+B}\bigg)\\
 &\ge(AB)^{3/4}\frac{(1-(AB)^{1/4})^2}{1+\sqrt{AB}}\ge0 .
 \end{split}\tag{14}
$$

用的是括号不超过 $`2/(1+\sqrt{AB})`$，即 $`(A+B-2\sqrt{AB})(1-\sqrt{AB})\ge0`$。但**不能**照此处理空端。对 $`j=0`$，令 $`C=T_s`$，则

$$
 -\Delta_{0,s}=y^2 C\bigg(\frac1{2y}+\frac1{1+C}\bigg)-(y^2 C)^{3/4}
 \le \frac{yC}2(1-\sqrt y)^2. \tag{15}
$$

确实，除以 $`yC`$ 后只须

$$
 \frac{y(1-C)}{2(1+C)}\le \sqrt y(C^{-1/4}-1).
$$

写 $`p=C^{1/4}`$，等价于 $`\sqrt y\,p(1+p+p^2+p^3)\le2(1+p^4)`$。这里 $`C\ge y`$，故左边至多 $`p^3+p^4+p^5+p^6\le 2(1+p^4)`$。

用 $`j=1`$ 的一档来付 (15)。取 $`A=y,\ B=T_{s-1}`$，则 $`C=2B/(1+B)`$ 且 $`B\ge y`$。(14) 给出

$$
 \Delta_{1,s-1}\ge\frac{yC}2(1-(yB)^{1/4})^2,
$$

因为 $`(yB)^{-1/4}(1+B)/(1+\sqrt{yB})\ge1`$。当 $`s\ge4`$，$`1-(yB)^{1/4}\ge(1-\sqrt y)/2`$。当 $`s=3`$，$`B=2y/(1+y)\le\sqrt y`$，故可把前述系数 $`1/2`$ 改为 $`3/4`$。两种情形均有 $`s\Delta_{1,s-1}+\Delta_{0,s}\ge0`$。对称的另一端同理，且所用两档互异。按二项系数相加，余项由 (14) 非负，故

$$
 C_{s+1}\le E[(T_JT_{s-J})^{3/4}]\le C_s^{3/4}.
$$

(13) 与定理 1 得证。

## 7. 留下的间隙

以 $`q=2`$ 为例，当 $`x`$ 从 $`1`$ 向右增加，(2) 立刻上升，但最坏支撑首项一直不动，至少直到 $`x=11/9`$。另一方面，前引 Poisson faces 的典型下端在 $`x>2\log 2`$ 后已严格大于一。这个平台究竟在哪里结束，这里未定。

限定**只用偶校验列**时还能看见一个独特的障碍。固定 $`n-3`$ 行并让每个可见词有两列或三列，适用于 $`1\le x\le3/2`$。剩下三个比特的奇偶固定，每一行在给定上述子表后都是独立公平比特串。组内任意两列在后三行的差是均匀偶字：三个非平凡特征恰分别由三行读出。所以每对整列相等概率为 $`1/4`$，有 $`j`$ 列的组平均至少贡献 $`j-\binom j2/4`$ 个词。两列与三列分别给出 $`7/4,9/4`$；按重数平均、注意共有 $`L/2`$ 组，得支撑最大 $`D/L\ge7/8+(x-1)/2`$。故偶列平台至迟在 $`x=5/4`$ 结束。这一项不施加于一般表；确切平台以及离开平台后的首项都仍有问题可做。
