# 错误率一半时的四分之一个对数
## A quarter logarithm at half error

*纸面研究稿。以下为候选证明，未经外部同行评议或形式化，不作优先权断言。*

**Abstract.** On a fixed exotic discrete memoryless channel without feedback we obtain a one-dimensional formula up to a bounded additive error in log size. It holds simultaneously for errors in a compact subinterval of $`(0,1)`$, for both average and maximal error, and also for list decoding. At error $`1/2`$ the correction is $`(1/4)\log n`$. Above half, the cube-root term is followed by $`(1/3)\log n`$. A single output tilt works for every codeword. In the other direction, conditional on typical outputs, the score under a competitor’s input posterior has unit-interval concentration bounded by a constant over the effective standard deviation. A separate concentration argument for the score of the true message lets us delete bad messages at bounded cost.

## 1. 结论：同一个一元极值

固定一个有限离散无记忆信道 $`W`$，无反馈、无输入费用约束，恰好使用 $`n`$ 次。输入 $`x`$ 的输出分布记为 $`W_x`$，删去从不出现的输出。$`M`$ 条消息等概，译码器可报出不超过 $`d`$ 个候选，未列出真消息算错。$`M^*(n,\varepsilon,d)`$ 是错误概率不超过 $`\varepsilon`$ 时最大的消息数；取平均错误或最大逐消息错误皆可。定义中取确定性编码和译码，允许不同消息使用同一码字。普通译码就是 $`d=1`$。所有对数取自然底。

记 $`C`$ 为容量，$`Q`$ 为共同的达容量输出，置

$$
 d_x=C-D(W_x\Vert Q),\qquad
 v_x=\operatorname{Var}_{W_x}\log(W_x/Q),\qquad
 z_x=W_x/Q-1,\qquad \mathcal A=\{x:d_x=0\}.
$$

下文只考虑 **exotic** 情形：每个达容量输入分布 $`P`$ 均有 $`Pv=\sum_x P(x)v_x=0`$，但 $`\mathcal A`$ 里至少有一个 $`v_x>0`$ 的符号。定义

$$
 \rho=\min\left\{\left\|\sum_{x\in\mathcal A}t_x z_x\right\|_{L^2(Q)}^2:
          \quad t_x\ge0,\quad\sum_{x\in\mathcal A} t_x v_x=1\right\}>0.
                                                                    \tag{1}
$$

此数的存在及严格正性见 §2。令 $`\Phi`$ 是标准正态分布函数，$`a=\Phi^{-1}(\varepsilon)`$。

**定理 1。** 对任意固定 $`0<\xi<1/2`$，在 $`\xi\le\varepsilon\le1-\xi`$ 和所有整数 $`d\ge1`$ 上一致地，

$$
 \boxed{\displaystyle
   \log\frac{M^*(n,\varepsilon,d)}d
       = nC+\max_{s>0}\left\{\log s+a s-\frac{\rho s^4}{2n}\right\}
                       +O_{W,\xi}(1).}                             \tag{2}
$$

特别地，固定 $`\varepsilon`$ 时：

$$
 \log\frac{M^*(n,\varepsilon,d)}d-nC =
 \begin{cases}
 O(1), & 0<\varepsilon<1/2,\\
 \tfrac14\log n+O(1), & \varepsilon=1/2,\\
 \tfrac34 a \left(\dfrac{na}{2\rho}\right)^{1/3}
              +\tfrac13\log n+O(1), & 1/2<\varepsilon<1 .
 \end{cases}                                                       \tag{3}
$$

更一般地，将 $`s=n^{1/4}w`$ 代入 (2)，在 $`\varepsilon-1/2=O(n^{-1/4})`$ 的整段内都有同一个四分之一对数主项。若 $`a<0`$ 且 $`|a|n^{1/4}\to\infty`$，则修正为 $`\log(1/|a|)+O(1)`$；若 $`a>0`$ 且 $`a n^{1/4}\to\infty`$，则用 (3) 最后一行但将对数项改成 $`\tfrac13\log(na)`$ 即可。这些说法都只到有界余项为止，不要求解出常数阶或者可能的格点振荡。

**与已有结果的关系。** 见 [Polyanskiy 的学位论文定理 45，(3.113)](https://people.lids.mit.edu/yp/homepage/data/thesis.pdf#page=80) 所给错误过半时的立方根量级上界及[定理 51](https://people.lids.mit.edu/yp/homepage/data/thesis.pdf#page=98) 达到该阶的例子；另见 [Polyanskiy–Poor–Verdú，定理 48（固定组成、最大错误）与附录 H](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=50)。[Tomamichel–Tan，定理 1 与 Remark 1](https://arxiv.org/pdf/1212.3689#page=5) 给出此处固定错误小于一半时的常数上余项、一半时的 $`\tfrac12\log n+O(1)`$ 上余项。本文取同系列 *The cube-root profile of a zero-dispersion channel* 的二次价格，但重给全部证明，不用其中反馈结论。这里要分辨的是**没有反馈**时的对数项。

为什么会出现这个极值？控制波动的少数输入给累积方差 $`s^2`$，使用比例约 $`s^2/n`$，可见的输出偏差要付二次价格，故总价为 $`\rho s^4/(2n)`$。正态分位给 $`as`$，分辨一个固定长度得分区间的概率约 $`1/s`$，最后一项贡献 $`\log s`$。证明的两个要点是：上界不能为所有输入类型均摊一个对数罚项；下界必须在这个小概率尺度上控制竞争消息，且不能在换成最大错误时又丢一个对数。

## 2. 输出方向和行估计

取任一达容量输入 $`P_*`$。 输出熵的严格凹性给出 $`Q=P_*W`$ 的唯一性。它满支撑：否则混入比例 $`r`$ 的适当输入会使输出熵有 $`r\log(1/r)`$ 阶的增量，足以抵消其余 $`O(r)`$ 的变化。向各单点输入取方向导数给出 $`d_x\ge0`$，且直接拆对数有

$$
                C-I(P,W)=Pd+D(PW\Vert Q),                          \tag{4}
$$

其中 $`Pd`$ 表示 $`d_x`$ 的平均，并非列表长度。故 $`P_*`$ 支撑在 $`\mathcal A`$ 上，且只用零方差行。这里 $`C>0`$，否则所有行相同。

(1) 的像是正方差活跃行 $`z_x/v_x`$ 的凸包，加上零方差活跃行 $`z_x`$ 生成的有限生成锥，为非空闭凸集。不含零：若含零，归一化系数就在 (4) 给出正方差的达容量分布。记最小范数点为 $`g`$，取实现它的 $`(t_x)`$（在 $`\mathcal A`$ 外补零）。则 $`Qg=0,\ Qg^2=\rho`$，且有常数 $`c`$ 使

$$
 W_xg\ge\rho v_x-c d_x\quad\text{对所有 }x,\qquad
 W_xg=\rho v_x\quad\text{若 }P_*(x)>0\text{ 或 }t_x>0 .              \tag{5}
$$

第一式在正方差活跃行用最小点支撑平面，在零方差活跃行沿锥方向求导，其余行增大 $`c`$ 即可。等号则分别按 $`P_*`$ 和 $`(t_x)`$ 汇总第一式：两组均在活跃行内且总余量为零。

对小的 $`r>0`$ 取

$$
  P_r=(1-r\sum_x t_x)P_*+r(t_x)_x,\quad
  Q_r=P_r W=Q(1+rg),\qquad
  \widetilde Q_r=Q\exp(rg-\psi(r)),\quad \psi(r)=\log Q(e^{rg}).
$$

则 $`P_rv=r`$。对 $`Q'`$ 为后两种输出律之一，令 $`H_x=\log(W_x(Y)/Q'(Y))`$，在 $`Y\sim W_x`$ 下取均值 $`m_x`$ 和方差 $`\sigma_x^2`$。所有这些变量在正概率事件上有统一常数界。两种选择均有

$$
                  |\sigma_x^2-v_x|\ll r v_x+r^2 .                  \tag{6}
$$

因为换分母给 $`O(r)`$ 的有界改变量，而原变量中心化后的平均绝对值至多常数乘 $`v_x`$，由行数有限及零方差行的偏差为零即得。

对 $`Q'=\widetilde Q_r`$ 由 (5) 得逐行上界

$$
                 m_x\le C-\rho r v_x+\rho r^2/2+O(r^3).            \tag{7}
$$

对 $`Q'=Q_r`$，在 $`P_r`$ 支撑上有 $`m_x=C-\rho r v_x+O(r^2)`$，且

$$
  P_r m=C-\rho r^2/2+O(r^3),\qquad
  \operatorname{Var}_{P_r}m_X\ll r^3,\qquad
  \operatorname{Var}_{P_r}(\sigma_X^2)\ll r.                        \tag{8}
$$

第一式由 (4) 对 $`D(Q_r\Vert Q)`$ 展开，其余由 $`P_rv^2\ll r`$、(5)、(6) 得到。特别要有第一阶均值改变在达容量支撑上逐行消失，不能只靠平均消失。

## 3. 同一个倾斜对所有码字足够

令 $`S`$ 是 (2) 中的唯一极值点；目标函数严格凹且在两端均趋于负无穷。下文固定

$$
 r=S^2/n,\qquad G=\frac{\rho S^4}{2n},\qquad
 aS=4G-1,\qquad T=aS-G=3G-1.                                      \tag{9}
$$

这里 $`aS=4G-1`$ 就是极值方程。由 $`a`$ 有界，$`c_0\le S\le C_0 n^{1/3}`$，于是 $`G\ll S,\ nr^3\ll1`$。式 (2) 的修正就是 $`T+\log S`$。上界使用单一输出律 $`\widetilde Q_r^{\otimes n}`$。

给定任何码字 $`x^n`$，在其行乘积律下考虑分数 $`H=\sum H_{x_i}`$，记均值和标准差为 $`m,\sigma`$。取 $`u\ge0`$ 使 $`\sum_i v_{x_i}=S^2 u^2`$。由 (6)(7)，

$$
       m\le nC-2G u^2+G+O(1),\qquad
       |\sigma^2-S^2u^2|\ll G(1+u^2).
$$

所以 $`\sigma\ll S(1+u)`$。更重要的是

$$
                         nC+T-m-a\sigma\ge u-C_1.                 \tag{10}
$$

事实上，先将 $`\sigma`$ 换成 $`Su`$，右侧可取

$$
                    2G(u-1)^2+u-1-O(1).
$$

当 $`1/2\le u\le2`$，标准差替换只花 $`O(G/S)=O(1)`$。其余 $`u`$ 用 $`|\sigma-Su|\ll\sqrt G(1+u)`$ 和 $`1+u\ll|u-1|`$，乘上 $`|a|`$ 后可由 $`2G(u-1)^2+O(1)`$ 吸收。这就是 (10)。若随码字改动参考律，再对所有类型简单求和，恰会损失所需的精度。

## 4. 逐码字上界

对独立且一致有界变量的和，总标准差为 $`\sigma>0`$ 时，标准化后与标准正态的分布函数之差为 $`O(1/\sigma)`$。这是 [Berry–Esseen 不等式，见 PPV 定理 44](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=45) 的直接推论：三阶绝对中心矩之和至多常数乘总方差。估计在任意开闭端点下都成立。

存在只依赖 $`W,\xi`$ 的 $`K,c_2>0`$，使上节的每个码字都有

$$
            \Pr\{H\ge nC+T+K\}\le1-\varepsilon-\frac{c_2}S.        \tag{11}
$$

具体地，取 $`K\ge 2C_1+2`$。若 $`\sigma`$ 超过一足够大的常数，(10) 保证标准化阈值至少为 $`a+(u+K/2)/\sigma`$。正态上尾比 $`1-\varepsilon`$ 至少低

$$
             c_3\min\{1,(u+K/2)/\sigma\}.
$$

用 $`a`$ 的有界性即可取统一的 $`c_3`$。若最小值为一，标准差门槛充分大可吸收 Berry–Esseen 误差；否则 $`K`$ 充分大也可净留至少一半。利用 $`\sigma\ll S(1+u)`$ 与 $`S\ge c_0`$ 即得 (11)。若 $`\sigma`$ 不及该常数，再增大 $`K`$，(10) 和 Chebyshev 不等式把越线概率压到 $`\xi/2`$ 以下即可。这包括标准差零。

最后，记 $`R=\log(M/d)`$，取 $`l=\log S+C_2>0`$。在列中而分数低于 $`R-l`$ 的事件上，以 $`\widetilde Q_r^{\otimes n}`$ 作参照对每个输出最多加 $`d`$ 项，得

$$
                  \Pr\{\text{列中且 }H<R-l\}
                          \le(d/M)e^{R-l}=e^{-l}.
$$

选 $`C_2`$ 使 $`e^{-l}<c_2/S`$。若 $`R\ge nC+T+K+l`$，(11) 说明平均成功率严格小于 $`1-\varepsilon`$。这证明 (2) 的上界。

## 5. 从后验看一个竞争者

下界改用 $`Q'=Q_r`$，按 $`P_r^{\otimes n}`$ 独立抽每条消息的码字。用

$$
              i(x^n;y^n)=\log\frac{W^n(y^n\mid x^n)}{Q_r^n(y^n)}
$$

作分数，分子零时取负无穷。译码器报出分数最高的 $`d`$ 项，平分时按编号打破。此处需要比直接取指数矩强一个 $`S`$ 倍的估计。

取一行 $`x_1`$，使 $`t_{x_1}>0`$ 且 $`v_{x_1}>0`$。这行有某个可能输出 $`y_0`$ 使

$$
              \log(W_{x_1}(y_0)/Q(y_0))\ne C.
$$

因 $`Q(y_0)>0`$，另有 $`P_*(x_0)>0`$ 的行在这里为正，该行对数比恰为 $`C`$。固定输出 $`y^n`$，让输入 $`X'`$ 按先验 $`P_r^{\otimes n}`$ 或按此先验经信道后给定 $`y^n`$ 的后验抽取。后者为乘积律，各坐标的后验质量为

$$
                     \frac{P_r(x) W_x(y_i)}{Q_r(y_i)} .
$$

对 $`y_i=y_0`$ 的坐标，$`x_0,x_1`$ 的两质量分别至少是正常数及正常数乘 $`r`$；相应得分差是固定非零数。故每个这样的坐标在后验下方差至少为 $`c_4 r`$。称 $`y^n`$ 典型，若其中 $`y_0`$ 至少有 $`nQ(y_0)/2`$ 次；其补集在 $`Q_r^{\otimes n}`$ 下质量为 $`O(e^{-c_5n})`$，因 $`Q_r(y_0)\to Q(y_0)>0`$。

对每个典型输出，后验分数的标准差因此至少为 $`c_6 S`$。用 §4 开头的估计，落在任意单位区间的后验概率不超过 $`C_3/S`$。从后验换回先验，在分数不低于实数 $`h`$ 时不存在零似然问题，故

$$
 \begin{split}
 \Pr_{\rm prior}\{ i(X';y^n)\ge h\}
    &=\mathbb E_{\rm post}\left[e^{-i(X';y^n)}
                            {\bf 1}_{\{i(X';y^n)\ge h\}}\right]\\
    &\le \sum_{j\ge0} e^{-h-j}\frac{C_3}S
      \le \frac{C_4}S e^{-h}.                                    \tag{12}
 \end{split}
$$

这是逐典型输出的估计，后验用于证明，不用来抽取实际的竞争码字。

## 6. 保留固定比例的消息

先设 $`S`$ 超过充分大的固定常数。对随机抽到的一个真码字 $`x^n`$，仍用 $`m,\sigma`$ 表示在给定此码字后的信道律下分数之均值和标准差，但用的是 $`Q_r`$。存在常数 $`C_5`$ 使至少 $`3/4`$ 的抽样质量满足以下三项：

$$
 \begin{gathered}
             |m-(nC-G)|\le C_5,\qquad
             |\sigma^2-S^2|\le C_5 S,\\
             \Pr\{Y^n\text{ 不典型}\mid x^n\}\le1/S .               \tag{13}
 \end{gathered}
$$

第一项用 (8)：$`m`$ 是独立行均值的和，期望为 $`nC-G+O(nr^3)`$，方差为 $`O(nr^3)=O(1)`$。第二项用 (6)(8)：$`\sigma^2`$ 的期望为 $`S^2+O(nr^2)=S^2+O(S)`$，方差为 $`O(nr)=O(S^2)`$。分别用 Chebyshev 不等式即可。第三项用 §5 的指数小概率及 Markov 不等式。以下称满足 (13) 的码字为好码字，故其 $`\sigma=S+O(1)`$。

固定常数 $`K'>0`$，置

$$
                  H_0=nC+T-K',\qquad
                  M=\lfloor d S e^{H_0}\rfloor .
$$

对好真码字，$`H=i(x^n;Y^n)`$ 的标准差至少 $`S/2`$，所以同样有单位区间概率至多 $`C_6/S`$。令错误中发生于 $`H\ge H_0`$ 的部分为高分错误。给定真码字及典型输出，高分若被挤出，至少有 $`d`$ 个竞争者达到或超过真分。由 (12)、竞争者与真传输独立、Markov 不等式，给定这些数据、对其他码字取平均的这项概率至多

$$
                  {\bf1}_{\{H\ge H_0\}}\frac{M-1}{d}
                         \frac{C_4}S e^{-H}
                  \le {\bf1}_{\{H\ge H_0\}} C_4 e^{H_0-H}.
$$

于是对每个好真码字，平均高分错误概率至多

$$
                 \frac1S+\sum_{j\ge0}C_4e^{-j}\frac{C_6}S
                                =:\frac{C_7}S .                    \tag{14}
$$

第一项单付不典型输出；估计对 $`K'`$ 一致。

低分部分不牵涉竞争者。由 (9)(13)，对好码字，

$$
                      H_0-m=aS-K'+O(1).
$$

故先取 $`K'`$ 足够大，再令 $`S`$ 的门槛充分大，§4 的正态估计给

$$
                      \Pr\{H<H_0\}\le\varepsilon-4C_7/S .          \tag{15}
$$

这里 $`\sigma=S+O(1)`$，$`a`$ 在固定紧集上，故标准化阈值最多为 $`a-(K'-O(1))/\sigma`$；取门槛使改变量不超过一，再用正态密度下界即可。

由 (14) 对其余码字抽样再用 Markov 不等式，给定本条消息抽到任何一个好码字，至少有 $`3/4`$ 概率使这条消息的高分错误不超过 $`4C_7/S`$。由 (13)(15)，因此有一册确定的码本，至少 $`(3/4)^2`$ 比例消息的单独错误不超过 $`\varepsilon`$。保留这些消息，重新按原顺序打破平分，单独错误不会增加。所付对数代价是常数，而非 $`\log S`$。

最后，若 $`S`$ 不超过之前固定的门槛，则 $`|T|+|\log S|=O(1)`$。此时按 $`P_*^{\otimes n}`$ 独立抽码，分母用 $`Q^{\otimes n}`$，真分数恒为 $`nC`$。给定输出，竞争者得分的指数期望为一。取 $`M=\lfloor c_7 d e^{nC}\rfloor`$，以 $`c_7<\xi/2`$，同样的竞争者计数给平均错误不超过 $`c_7`$ 的一册码本；保留至少一半消息即可。对所用两种码本，$`C>0`$ 保证充分大 $`n`$ 时删后仍有至少 $`d`$ 条消息，取整损失一致有界。若普通译码另要求编码单射，满足最大错误约束时每个同码字组的消息数不超过 $`1/(1-\varepsilon)`$ 个，因为它们的成功概率之和不超过一；各保留一个仍只花常数。

这证毕 (2)。为核对 (3) 及移动范围，$`a<0`$ 时由 (9) 得 $`|a|S+2\rho S^4/n=1`$；若 $`|a|n^{1/4}\to\infty`$ 则 $`S\sim1/|a|`$。$`a>0`$ 且 $`an^{1/4}\to\infty`$ 时，不含对数的目标 $`as-\rho s^4/(2n)`$ 在 $`s_0=(na/(2\rho))^{1/3}`$ 取最大，(9) 给 $`S/s_0\to1`$。故 (2) 中整个极值夹在 $`3as_0/4+\log s_0`$ 与 $`3as_0/4+\log S`$ 之间。$`a n^{1/4}`$ 有界时直接在极值中换元即可。这里没有使用非格点假设。
