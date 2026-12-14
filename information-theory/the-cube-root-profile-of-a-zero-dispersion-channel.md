# 零色散信道的立方根剖面
## The cube-root profile of a zero-dispersion channel

*纸面研究稿。以下为候选证明，未经外部同行评议或形式化，不作优先权断言。*

**Abstract.** For a fixed exotic discrete memoryless channel we obtain a success profile at excess log size $`z n^{1/3}`$ above capacity. With noiseless feedback the answer is a gamma tail of shape $`2/3`$. Without feedback, for fixed $`z>0`$, it is half a gamma tail of shape $`1/2`$, at the **same argument**. A quadratic program determines the channel parameter. The converse charges a quadratic price for the realized conditional variance in each block. One can use this price in a one-step control inequality without making the realized variance predictable at the block entrance.

## 1. 两条曲线

考虑一个**固定**有限输入、有限输出的离散无记忆信道 $`W`$，无输入费用约束。通信恰用 $`n`$ 次。消息 $`J`$ 在 $`M`$ 个选项中均匀；有反馈时，发送者在第 $`i`$ 步知道 $`J`$ 及此前的全部信道输出，无反馈时只知道 $`J`$。接收者根据输出列出至多 $`d`$ 项，$`1\le d\le M`$。以 $`P_{\rm fb}`$、$`P_{\rm nf}`$ 表示最优平均列中概率。编码、译码可取确定性规则；在随机规则下，固定所有随机源的某个实现即可不减少平均成功率。下文一律用自然对数。

设容量为 $`C`$，达容量的输入分布有共同的输出分布 $`Q`$。删去从不出现的输出。写 $`W_x=W(\cdot\mid x)`$，

$$
 d_x=C-D(W_x\Vert Q),\qquad
 v_x=\operatorname{Var}_{W_x}\log(W_x/Q),\qquad
 \mathcal A=\{x:d_x=0\}.
$$

本文假设所有达容量输入 $`P`$ 都有 $`Pv=\sum P(x)v_x=0`$，即最大色散为零。若仍存在 $`x\in\mathcal A`$ 使 $`v_x>0`$，就是通常所说的 **exotic** 信道。这样的输入符号不参加任何达容量分布，然而它正决定下面的改进。

在 exotic 情形取

$$
 \begin{split}
 z_x(y)&=W_x(y)/Q(y)-1,\\
 \rho&=\min\left\{\left\|\sum_{x\in\mathcal A}t_x z_x\right\|_{L^2(Q)}^2:
       \quad t_x\ge0,\quad \sum_{x\in\mathcal A}t_xv_x=1\right\},\\
 \kappa&=\frac43\sqrt{\frac{2\rho}{3}},\qquad
 z=\frac{\log(M/d)-nC}{n^{1/3}} .
 \end{split}                                                     \tag{1}
$$

这个最小值严格为正。记 $`G_\alpha(w)=\Gamma(\alpha,w)/\Gamma(\alpha)`$，即形状参数 $`\alpha`$、速率一的 Gamma 分布的上尾，$`w\ge0`$。

**定理 1。** 对这样的 exotic 信道，

$$
 \begin{aligned}
 P_{\rm fb}(n,M,d)
    &=G_{2/3}(\kappa (z_+)^{3/2})
                 +O_W(n^{-1/48}\log^2 n),\\
 P_{\rm nf}(n,M,d)
    &=\tfrac12G_{1/2}(\kappa z^{3/2})
                 +O_{W,I}(n^{-1/3}\log n)\qquad(z\in I).
 \end{aligned}                                                   \tag{2}
$$

第一式对全部 $`M,d`$ 一致；第二式对任意固定紧区间 $`I\subset(0,\infty)`$ 一致，不把它延到零。下标 $`+`$ 表示正部。两个式子都没有取可变停时。

特别地，令 $`d=1`$，$`M^*`$ 为固定错误上限 $`0<\varepsilon<1`$ 下可用的最大消息数。不论用平均错误还是最大错误，都有

$$
 \begin{aligned}
 \log M_{\rm fb}^*
 &=nC+n^{1/3}
       \left(\frac{G_{2/3}^{-1}(1-\varepsilon)}{\kappa}\right)^{2/3}
          +O_{W,\varepsilon}(n^{5/16}\log^2 n),\\
 \log M_{\rm nf}^*
 &=nC+n^{1/3}
       \left(\frac{G_{1/2}^{-1}(2-2\varepsilon)}{\kappa}\right)^{2/3}
          +O_{W,\varepsilon}(\log n)\qquad(\varepsilon>1/2).
 \end{aligned}                                                   \tag{3}
$$

无反馈且 $`\varepsilon\le1/2`$ 时，立方根项的系数是零。因此**每个**固定错误水平都从反馈得到严格的立方根阶增益。对 $`\varepsilon>1/2`$，可将形状 $`2/3`$ 的 Gamma 变量写成独立的形状 $`1/2`$ 与 $`1/6`$ 两个变量之和，或直接比较密度。反之，最大色散为零而不 exotic 的信道，即使有反馈也只得 $`\log M^*=nC+O_{W,\varepsilon}(1)`$。

**与文献的关系。** 立方根尺度本身不是这里提出的。Polyanskiy 的[学位论文定理 45，(3.113)](https://people.lids.mit.edu/yp/homepage/data/thesis.pdf#page=80) 给出无反馈、$`\varepsilon>1/2`$ 的这一上界，[定理 51](https://people.lids.mit.edu/yp/homepage/data/thesis.pdf#page=98) 给出达到该阶的例子。另见 [Polyanskiy–Poor–Verdú 定理 48 及附录 H](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=50)。[Tomamichel–Tan 定理 1 与 Remark 1](https://arxiv.org/pdf/1212.3689#page=5) 在无反馈且这里最大色散为零时，对 $`\varepsilon<1/2`$ 给出常数量级上余项，对 $`\varepsilon=1/2`$ 给出对数量级上余项。下文的无反馈正超额论证不依赖这些定理。

反馈下切换两种输入律的思路可参照 [Wagner–Shende–Altuğ 的定理 2 和 4](https://arxiv.org/pdf/1908.11428#page=5)，但其正方差前提在这里不能用。分块检验的动机来自同系列的 *The two variances for channel coding with feedback*，下文重给所需论证。这里每一步选择的是一个**趋于零**的偏离量，允许偏离的收益来自随机涨落，代价是可见输出的偏移。两者必须在同一尺度上比较。

## 2. 一个二次问题给出价格与实现方向

记达容量输入之一为 $`P_*`$。 输出熵的严格凹性给出 $`Q`$ 的唯一性；若 $`Q`$ 在某个可能输出上为零，混入质量 $`s`$ 的合适符号，输出熵有 $`s\log(1/s)`$ 阶的正增益，而原支撑及条件熵的变化为 $`O(s)`$，矛盾。向单点输入取单边导数，再将相对熵拆开，得

$$
 d_x\ge0,\qquad C-I(P,W)=Pd+D(PW\Vert Q).                         \tag{4}
$$

特别地，达容量等价于支撑在 $`\mathcal A`$ 上且 $`PW=Q`$。若 $`C=0`$，各行相同，不会是 exotic。

(1) 中可行的向量 $`\sum t_x z_x`$ 构成非空闭凸多面体，例如它是正 $`v_x`$ 的 $`z_x/v_x`$ 的凸包，加上零 $`v_x`$ 的 $`z_x`$ 生成的有限生成锥（这里均限 $`x\in\mathcal A`$）。零不属于其中，否则归一化系数给出 $`Pv>0`$ 的达容量分布。最小范数点记为 $`g`$，选一组实现系数 $`t_x`$，在 $`\mathcal A`$ 外补零。则

$$
   Qg=0,\qquad Qg^2=\rho>0,\qquad
                  W_xg\ge \rho v_x-c_1d_x                         \tag{5}
$$

对某个有限 $`c_1\ge0`$ 成立。对正方差活跃行，这是最小点的支撑平面对 $`z_x/v_x`$ 的不等式；对零方差活跃行可从 $`g`$ 沿 $`z_x`$ 走任意非负距离；其余只有有限多行。

**实现。** 对充分小的 $`r\ge0`$ 令

$$
 P_r=(1-r\sum_x t_x)P_*+r(t_x)_x,\qquad Q_r=P_r W=Q(1+r g).
$$

则 $`P_rv=r`$。按 $`P_r W`$ 联合抽取 $`X,Y`$，以 $`H=\log(W_X(Y)/Q_r(Y))-C`$，有

$$
 \mathbb EH=-\rho r^2/2+O(r^3),\qquad
 \operatorname{Var}H=r+O(r^2),\qquad
 \mathbb E|H-\mathbb EH|^3=O(r).                                  \tag{6}
$$

均值由 (4) 和泰勒展开得到。分母若为 $`Q`$，该变量均值为零，二阶矩为 $`r`$，且仅在混入的 $`O(r)`$ 质量上可能非零。改分母是加一项一致为 $`O(r)`$ 的量，这给其余两式。

**检验。** 另用指数倾斜 $`\widetilde Q_t=Q\exp(tg-\psi(t))`$，其中 $`\psi(t)=\log Q(e^{tg})=\rho t^2/2+O(t^3)`$。取足够小的 $`t_0>0`$，使 $`c_1 t_0\le1`$ 且在 $`[0,t_0]`$ 上 $`\psi(t)\le3\rho t^2/4`$。对任意 $`r\in[0,\max v_x]`$ 置

$$
 t(r)=\min(r,t_0),\qquad p(r)=\rho\,t(r)r-\psi(t(r)).
$$

则 $`p(r)\ge c r^2`$，且 $`p(r)=\rho r^2/2+O(r^3)`$ 在零附近成立。若一段符号的 $`v_x`$ 均值是 $`r`$，由 (5)，

$$
 \text{该段 }D(W_x\Vert\widetilde Q_{t(r)})\text{ 的均值}
                       \le C-p(r).                               \tag{7}
$$

注意 $`Q_r`$ 和 $`\widetilde Q_{t(r)}`$ 不必相等。一个用来实现，另一个给全体输入定价。

## 3. 编码的两个基本不等式

记 $`R=\log(M/d)`$，$`\Lambda(j,y^n)=\prod_i W_{x_i(j,y^{i-1})}(y_i)`$，成功事件为 $`\mathcal S`$。对任意事前固定的满支撑输出律 $`Q'`$ 和 $`l>0`$，

$$
          \Pr\{\mathcal S,\ \log(\Lambda(J,Y^n)/Q'(Y^n))<R-l\}
                          \le e^{-l}.                              \tag{8}
$$

对每个输出只须在至多 $`d`$ 个列出的消息上求和，每项小于 $`Q'(y^n)e^{R-l}/M`$。对一族有限的参考测度，可先作并集界，再按实际路径任选其中一个。

反向构造中，给每个消息独立抽一棵编码树。每个输出前缀处，按该枝祖先和前缀指定的输入律 $`P`$ 作一次新抽样。其对应的输出律 $`PW`$ 取满支撑。定义每个消息的得分为沿该枝累加

$$
                         \log\frac{W_X(Y)}{(PW)(Y)} .
$$

可以对不同消息用**各自的分母**。对固定 $`y^n`$，任一竞争消息的得分指数在这棵树下均值为一：每个新节点的比值在给定祖先时均值为一。若有不可能的过渡，取积为零，后面任选规定范围内的输入律即可。列出得分最高的 $`d`$ 项，则最优成功率至少为

$$
                 \Pr\{\text{真消息得分}\ge R+l\}-e^{-l}.              \tag{9}
$$

事实上给定真消息及其树和输出，达到阈值的竞争消息期望数不超过 $`(M-1)e^{-R-l}`$，再用 Markov 不等式。最后固定一套树。无反馈时只用各消息独立的新符号串，同样适用。

这也处理非 exotic 情形。取 $`P_*`$ 作独立输入，逐步得分恒为 $`C`$，(9) 给固定错误时 $`nC-O(1)`$ 的下界；该下界在 exotic 情形也成立。若不 exotic，则所有 $`d_x=0`$ 的行在 $`Q`$ 下的对数比恒为 $`C`$。其余行对数比的均值严格小于 $`C`$。由有限性，存在固定 $`\theta>0`$，使所有行的
$`\mathbb E_{W_x}\exp[\theta(\log(W_x/Q)-C)]\le1`$。
逐步取条件期望，以 $`Q^{\otimes n}`$ 用 (8)，得成功率至多
$`e^{-l}+\exp[-\theta(R-nC-l)]`$，给出所称上界。若 $`C=0`$，直接取一条消息即足。由平均错误换为最大错误的常数损失见 §8。

## 4. 无反馈：优化一个标量

先证 (2) 第二式。固定 $`z`$ 在正的紧区间内。对于任一码字，取 $`r`$ 为其逐行 $`v_x`$ 均值。在 (8) 对所有可能的 $`r`$ 同时取参考 $`\widetilde Q_{t(r)}^{\otimes n}`$，至多 $`(n+1)^{|\mathcal X|}`$ 种；$`l=(|\mathcal X|+5)\log n`$ 足够。真消息所对应的和在给定消息后为独立和，均值至多 $`nC-np(r)`$，方差为 $`n(r+O(r^2))`$，绝对中心三阶矩的逐项和为 $`O(nr)`$。后两个估计可在全区间上取常数：换分母引入 $`O(r)`$ 的有界量，原对数比在每行内的平均绝对中心偏差至多 $`c_2v_x`$，因为字母有限而零方差行偏差也为零。

置 $`u=n^{1/3}r`$。由 Chebyshev 不等式及 (7)，越过 $`R-l`$ 的概率不超过

$$
                \frac{C_2 u}{(z/2+c u^2)^2}.
$$

因此在足够小或足够大的 $`u`$ 上，它严格小于下列正函数在所取 $`z`$ 区间的最小值。其余 $`u`$ 在正的紧集上，应用 [Berry–Esseen 不等式，见 PPV 定理 44](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=45)，标准化误差 $`O((nr)^{-1/2})`$，得到上界

$$
       \sup_{u>0}\Phi\left(-\frac{z+\rho u^2/2}{\sqrt u}\right)
                          +O_I(n^{-1/3}\log n).                   \tag{10}
$$

这里及以下常数默认可依赖 $`W`$，$`\Phi`$ 是标准正态分布函数。只对每个确定码字取上界，然后取消息平均；没有对随机选择的类型作条件化。

(10) 的极值点为 $`u=\sqrt{2z/(3\rho)}`$。用该点的 $`r=n^{-1/3}u`$，无反馈下取独立 $`P_r`$，按 (6)、(9) 及同一正态估计即反向达到。最优标准化阈值是 $`(4/3)(3\rho/2)^{1/4}z^{3/4}`$，平方的一半为 $`\kappa z^{3/2}`$，证得 (2) 第二式。

## 5. 有反馈：对实现的方差逐块收费

以下取

$$
 B=\lfloor n^{7/24}\rfloor,\quad L=B^{1/7},\quad K=\log^2 n,\quad
 \tau=B^{-1/3},\qquad e_n=n^{-1/48}\log^2 n .
$$

将全长分成 $`B`$ 个确定的连续块，长度 $`m_j`$ 尽量相等，令 $`h_j=m_j/n\asymp1/B`$。记

$$
 Z_i=\log(W_{X_i}(Y_i)/Q(Y_i))-C+d_{X_i},\qquad
 r_j=\frac1{m_j}\sum_{i\in j}v_{X_i},\qquad
 A=n^{-1/3}\sum_j m_j r_j^2 .
$$

在给定真消息和此前输出时 $`Z_i`$ 是有界鞅差，可预见方差为 $`v_{X_i}`$。但 $`r_j`$ 在块首一般**未知**。只须对 $`z\ge0`$ 证明上界。

为清楚起见，记录下文的概率估计。如果 $`U_i`$ 是绝对值不超过 $`b`$ 的鞅差，条件方差为 $`v'_i`$，则对 $`s>0`$，

$$
 \Pr\left\{\left|\sum U_i\right|\ge s,\ \sum v'_i\le V\right\}
            \le 2\exp\left(-\frac{c s^2}{V+b s}\right).             \tag{11}
$$

这是因为 $`|\theta|b\le1`$ 时，条件指数矩至多 $`\exp(2\theta^2v'_i)`$；迭代带补偿的指数矩，再用 $`\theta=\pm\min(s/(4V),1/(2b))`$。该估计也在给定段首历史下适用。若方差和处处至多 $`V`$，积分即得任意固定阶 $`p\ge1`$ 的绝对矩至多 $`C_p(V^{p/2}+b^p)`$。

**先同时检验，再读出方差。** 对所有经验分布序列给出的可能值 $`(r_j)`$，事前各列一份输出乘积律，在第 $`j`$ 块用 $`\widetilde Q_{t(r_j)}`$，族大小至多 $`(n+1)^{B|\mathcal X|}`$。在 (8) 取 $`l=c_3 B\log n`$。同时，对每个事前固定的系数序列 $`t_j=t(r_j)`$，有

$$
 \left|\sum_j t_j\sum_{i\in j}(g(Y_i)-W_{X_i}g)\right|
                      \le c_4\sqrt{ B\log n\sum_jm_j t_j^2}.
$$

这里用有界鞅差的 Hoeffding 界：每项的条件指数矩至多 $`\exp(c_5\lambda^2t_j^2)`$，固定权重后相乘优化即可。两次检验的总例外概率为 $`O(n^{-4})`$，只要 $`c_3,c_4`$ 足够大。现在取实际的 $`(r_j)`$，用 (7) 得到在余下的成功路径上

$$
 n^{-1/3}\sum_i Z_i \ge
 z+n^{-1/3}\sum_jm_jp(r_j)
       -O\left(n^{-1/3}B\log n+n^{-1/6}\sqrt{A B\log n}\right).    \tag{12}
$$

**切去大能量路径。** 右边至少为 $`z+c A/2-O(n^{-1/3}B\log n)`$，而总方差不超过 $`n^{2/3}\sqrt A`$，后者是 Cauchy 不等式。将 $`A>K`$ 分成 $`a<A\le2a`$ 的倍增档，(11) 给每档发生 (12) 的概率至多 $`2\exp(-c_6 a^{3/2})`$，因为 $`a=O(n^{2/3})`$。合计 $`O(n^{-4})`$。若 $`A\le K`$，则

$$
            \max_j r_j\ll n^{-1/3}\sqrt{KB},\qquad
            n^{-1/3}\sum_j m_jp(r_j)=\rho A/2+O(K\max r_j).
$$

这项误差与 (12) 的误差都为 $`O(e_n)`$。尤其 $`n^{-1/6}\sqrt B\le n^{-1/48}`$。

**可预见的截取。** 为了在全空间上作下一节的计算，先按时间逐次加入方差。在当前块用累计方差除以该块的**全部长度**，未开始的块作零，得到逐步不减的能量 $`A`$。若再加一项将使 $`A>K`$，从这项起将全部鞅差置零。决策在该次输出前作出，因为 $`v_{X_i}`$ 已知；没有重写或截断实际反馈过程本身。这第一刀不改变任何 $`A\le K`$ 的路径。

再在每一块累加保留下来的方差，一旦再加一项将使本块累计方差超过 $`m_j n^{-1/3}L`$，从这项起到块末置零。记最终鞅差为 $`Z_i'`$，其可预见方差的块平均乘 $`n^{1/3}`$ 为 $`u_j`$，则 $`0\le u_j\le L`$。设做第二刀前的对应值为 $`u_j^0`$；在**全部路径**上 $`\sum h_j(u_j^0)^2\le K`$，所以第二刀切走的鞅差除以 $`n^{1/3}`$ 后总可预见方差不超过

$$
             \sum_{u_j^0>L}h_j u_j^0\le K/L.
$$

按 (11)，除去 $`O(n^{-4})`$ 的概率，它们的标准化和至多
$`O(\sqrt{(K/L)\log n}+n^{-1/3}\log n)=O(e_n)`$（取绝对值）。同时扣掉的价格非负。因而对于足够大的常数 $`c_7`$，

$$
 P_s\le
 \Pr\left\{-z+c_7 e_n+
   \sum_{j=1}^B\left(M_j-\tfrac{\rho}{2}h_j u_j^2\right)\ge0\right\}
       +O(n^{-4}),\qquad
 M_j=n^{-1/3}\sum_{i\in j}Z_i'.                                    \tag{13}
$$

这里 $`P_s`$ 是被检验的码的成功率。右边不再附带任何好路径条件。在块首历史下，$`M_j`$ 条件均值为零，二阶条件矩是 $`h_j`$ 乘 $`u_j`$ 的条件期望，不是声称给定 $`u_j`$ 后还有鞅性。


## 6. 一个停在边界的比较函数

先来推导函数。若当前分数距离目标还有 $`-x>0`$，余时 $`t`$，下一小段时长为 $`h`$，所取的方差率为 $`u`$，则标准化均值损失是 $`\rho hu^2/2`$，方差是 $`hu`$。要使成功概率的上界不随这一小步增大，恰好要比较时间导数与两个空间导数的组合。我们将直接在离散步上验证这个比较，不需要控制过程的弱收敛。

置 $`a_*=(3/2)\kappa^{2/3}/\Gamma(2/3)`$，定义

$$
 F(w)=
 \begin{cases}
 G_{2/3}(\kappa(-w)^{3/2}),& w\le0,\\
 1+a_* w,&w\ge0,
 \end{cases}
 \qquad f(t,x)=F(x/t^{1/3}),\quad t>0 .
$$

不用常数一延拓：越界的步子也需要二阶展开。由 $`F'(w)=a_*\exp(-\kappa(-w)_+^{3/2})`$，对 $`x\le0`$ 有

$$
 \begin{split}
 f_t=\frac{-x}{3t}f_x=\frac{f_{xx}^2}{8\rho f_x}
   &=\sup_{u\ge0}\left(\frac u2 f_{xx}-\frac{\rho u^2}2 f_x\right),\\
 u^*(t,x)&=\sqrt{\frac{-2x}{3\rho t}} .
 \end{split}                                                       \tag{14}
$$

最优点为 $`u^*`$。若将它截为 $`\min(L,u^*)`$，损失至多 $`C_8t^{-1}\exp(-c_8tL^3)`$：截取处 $`(-x)/t^{1/3}\gg t^{2/3}L^2`$，损失又不超过 $`f_t`$。同样直接微分给出

$$
 \|f_x\|_\infty\ll t^{-1/3},\quad
 \|f_{xx}\|_\infty\ll t^{-2/3},\quad
 [f_{xx}]_{1/2}\ll t^{-5/6},\quad
 \sup_{x\le0}|f_{tt}(t,x)|\ll t^{-2}.
$$

前三项是全实轴上的空间估计，第三项是 Hölder 半范数；$`F''`$ 在零点只需平方根正则性。

**逐块逼近。** 定义 $`T_0=1+\tau,\ T_j=T_{j-1}-h_j`$，故 $`T_B=\tau`$。从确定的 $`x_0<0`$ 开始，在每个未停的块取

$$
 x_j=x_{j-1}+\Delta_j,\qquad
 \Delta_j=M_j-\rho h_j u_j^2/2+\delta_j,\qquad 0\le u_j\le L .
$$

第一次 $`x_j\ge0`$ 就停，若一直未停则取到最后一块；记此下标为 $`\nu`$。此后比较函数的时间与位置都冻结。以下以 $`\mathbb E_{j-1}`$ 表示给定块首历史的期望，要求

$$
 \begin{gathered}
 \mathbb E_{j-1}M_j=0,\qquad
 \mathbb E_{j-1} M_j^2=h_j\mathbb E_{j-1}u_j+O(n^{-1/3}h_j L^2),
 \qquad |\delta_j|\ll n^{-1/3} h_j L^3,\\
 \mathbb E_{j-1}|M_j|^{5/2}\ll(h_j L)^{5/4}.
 \end{gathered}                                                     \tag{15}
$$

(13) 符合这些要求，且第一行中的两项误差都为零。矩估计由 (11) 得到，因块内标准化后的总可预见方差至多 $`h_j L`$，单步幅度 $`O(n^{-1/3})=O(\sqrt{h_j L})`$。

令 $`x=x_{j-1}`$，只在未停时取一步。先在 $`T_j`$ 对空间展开，再在旧位置 $`x`$ 对时间展开。所以所有导数的取值点都是 $`(T_j,x)`$，时间二阶导数只需在 $`x\le0`$ 上有界。由 (15)，比较函数增量的条件期望为

$$
 h_j\mathbb E_{j-1}
       \left[-f_t+\frac{u_j}2 f_{xx}-\frac{\rho u_j^2}2 f_x\right]
                  +\text{误差}.                                   \tag{16}
$$

**关键是先取条件矩，再把右边写成同一控制量上的平均**。$`u_j`$ 即使依赖块内的全部输出，(14) 也能逐点用于方括号。

为验证精度，记 $`h=h_j,\ T=T_j`$。绝对误差至多为常数乘

$$
 \begin{split}
 &h^2 T^{-2}+T^{-2/3}\big((hL)^{1/2}hL^2+h^2L^4\big)\\
 &\quad +T^{-5/6}\big((hL)^{5/4}+(hL^2)^{5/2}\big)
       +n^{-1/3}h\big(L^3T^{-1/3}+L^2T^{-2/3}\big).
 \end{split}
$$

依次是时间余项、漂移进入平方的两项、二阶空间泰勒余项和 (15) 的两项偏差。这里不把漂移与 $`M_j`$ 的交叉项当成零。因 $`\max h_j=o(\tau)`$，按 $`T`$ 积分比较，求和至多常数乘

$$
 (B\tau)^{-1}+ B^{-1/2}L^{5/2}+ B^{-1}L^4
    +B^{-1/4}L^{5/4}+B^{-3/2}L^5+n^{-1/3}(L^3+L^2)
        =O(B^{-1/14}).
$$

因此，乘上块首已知的未停指示并求和，

$$
                 \mathbb E f(T_\nu,x_\nu)
                   \le f(1+\tau,x_0)+O(B^{-1/14}).                 \tag{17}
$$

若在每个未停块取 $`u_j=\min(L,u^*(T_j,x_{j-1}))`$，则还有同精度的反向不等式，因为额外损失至多 $`O(\log(1/\tau)\exp(-c_8\tau L^3))`$，而 $`\tau L^3=B^{2/21}`$。

现在取 (13) 的 $`x_0=-z+c_7e_n`$ 和各块增量。若 $`x_0<0`$，(13) 右侧被计入的路径必在某一块末过线，故其概率至多为 (17) 的左侧。由于负半轴上 $`F'`$ 与 $`wF'(w)`$ 有界，初值给出 $`F(-z)+O(e_n+\tau)`$。若 $`x_0\ge0`$，直接用一作上界也满足同样的估计。这完成 (2) 的反馈上界。

## 7. 沿着真实得分切换输入

现在用 (9) 实现反向估计。令

$$
             l=5\log n,\qquad \eta=\tau^{1/3}\log n,\qquad
             x_0=-z-\eta-l/n^{1/3}.
$$

这里 $`\eta=o(e_n)`$。若 $`x_0\ge0`$，独立用 $`P_*`$ 已足够。否则在每棵树的每条可行枝上，按该枝累积的得分更新位置。设第 $`j`$ 块开始尚未过线，取

$$
             u_j=\min(L,u^*(T_j,x_{j-1})),\qquad r=n^{-1/3}u_j .
$$

在这块的每个新节点按 $`P_r`$ 抽输入，逐步使用 §3 的得分，**分母是本枝的 $`Q_r`$**。在块末加上

$$
             \Delta_j=n^{-1/3}\sum_{i\in j}
                        \left(\log\frac{W_{X_i}(Y_i)}{Q_r(Y_i)}-C\right).
$$

第一次过线后余下各步改用 $`P_*`$，得分增量即恒为 $`C`$，位置不再变化。这里停的只是调整输入的操作，不是通信过程。

在树与信道共同随机的真消息路径上，只顺次揭露访问到的节点。给定块首历史，本块使用的输入与输出对独立同分布，因为未揭露的节点都用独立新随机性，而本块的 $`r`$ 已确定。由 (6) 和 $`m_j=nh_j`$，令 $`M_j=\Delta_j-\mathbb E_{j-1}\Delta_j`$，则正有 (15) 的均值与方差精度。对总方差用 $`O(h_j L)`$、逐项幅度用 $`O(n^{-1/3})`$ 即由 (11) 得矩估计。因此

$$
               \mathbb E f(T_\nu,x_\nu)
                   \ge f(1+\tau,x_0)-O(B^{-1/14}).                 \tag{18}
$$

真消息得分达到 $`R+l`$ 恰等价于 $`x_\nu\ge-\eta`$。若没过线且 $`x_\nu<-\eta`$，有 $`T_\nu=\tau`$，故比较函数为 $`O(\exp(-c_9(\log n)^{3/2}))`$。对 $`-\eta\le x_\nu\le0`$ 它不超过一。若过线，(4) 给每个未停块的条件漂移非正，故 $`0\le x_\nu\le |M_\nu|`$；越过一的函数值在期望中多付至多

$$
 a_*\tau^{-1/3}\mathbb E\max_{j\le B}|M_j|
 \ll \tau^{-1/3}\big(\sqrt{(L/B)\log n}+n^{-1/3}\log n\big)=o(e_n).
$$

这里停后令 $`M_j=0`$，对 (11) 在各块作并集界后积分。合用 (9)、(18) 及 $`f(1+\tau,x_0)=F(-z)+O(e_n)`$，即得 (2) 的反馈下界；这些常数都不要求 $`z`$ 有界。

## 8. 反演与实例

对 (3) 所涉的每条曲线，相应分位点都严格为正且导数非零。将 $`z`$ 从该点向两侧各移足够大常数倍的 (2) 中相应误差，得到反向的严格判定。消息数取整引起的对数误差指数小，因为 $`C>0`$。对普通译码，最优平均成功率随消息数不增（删除表现较差的消息）。故平均错误下的 (3) 成立，且将目标错误改为 $`\varepsilon-1/n`$ 不影响余项。此时至少 $`1/(n\varepsilon)`$ 比例的消息有单独错误至多 $`\varepsilon`$，保留这些消息即给最大错误的结论。对常数余项只需从一开始把目标平均错误取为 $`\varepsilon/2`$。

无反馈且 $`\varepsilon\le1/2`$ 的立方根系数为零，已由 (2) 正侧及 §3 的下界推出。也可直接给出对数上余项：在 §4 的每个码字检验中取 $`R\ge nC+2l`$，用 (7) 后离均值至少 $`l`$。若 $`nr\le c_{10}l^2`$，取 $`c_{10}`$ 足够小，Chebyshev 界至多 $`1/4`$。若 $`r`$ 超过一充分小的固定数，$`np(r)`$ 已是线性量，亦足够。其余 $`r`$ 的 Berry–Esseen 误差为 $`O(1/\sqrt{nr})`$，而正态上尾低于 $`1/2`$ 至少 $`c_{11}\min(1,l/\sqrt{nr})`$，足以同时抵消该误差及并集检验的例外概率。更精细的无反馈已有界见 §1 所引文献。

**一个三输入、四输出例子。** 令 $`p\in(1/2,1)`$，$`s=(1-p)/2`$，选取 $`p`$ 使 $`(p,s,s)`$ 的熵为 $`\log 2`$。由连续性及严格递减性有唯一解。取三行

$$
 W_0=(1/2,1/2,0,0),\qquad W_1=(0,0,1/2,1/2),\qquad W_2=(p,s,s,0).
$$

三行熵相同，头两行各取一半实现均匀输出 $`Q`$，故容量为 $`\log2`$。若取正比例的第三行则第一与第二个输出概率不相等，不可能达容量。三行都活跃，只有末行方差 $`v_2=p(1-p)\log^2(p/s)`$ 为正。因 $`z_0=-z_1`$，在 (1) 中只需将 $`z_2/v_2`$ 正交投影到 $`z_0`$ 的正交补，得到

$$
                  \rho=\frac{2((p-s)^2+s^2)}{v_2^2}.
$$

在这个例子中，无反馈且错误小于一半时，上述不能参加任何达容量分布的符号，在立方根阶没有收益。允许反馈后，即使仍要求同一个固定的小错误率，也能靠按当前缺口改变它的使用比例获得严格正的立方根项。这不是反馈提高了容量。
