# 容量面奇异时，反馈保留四分之一个对数
## No logarithmic feedback gain on a singular capacity face

*内部研究稿。下述为纸面候选证明，未经外部评审或形式化，不作优先权断言。*

**Abstract.** In a fixed finite memoryless channel suppose that *all* input letters, available or not, have the same information mean and the same positive information variance relative to one attainable output law. When the rows usable at capacity form a singular channel, noiseless feedback changes the optimal log message count by only a bounded amount. This includes channels made nonsingular by additional, unavailable rows. The logarithmic coefficient can still be a quarter. A local martingale estimate controls an auxiliary sum at a predictable set of times, jointly with the terminal score lying in a unit interval.

**导读。** 普通传输中，有些行是达容量输入分布绝不会用的。固定信道、逐行信息量同均值同正方差时，若只在这些行上改变“看见输出就知道得分”的性质，最优消息数就可能多出一个 $`n^{1/4}`$ 因子。带反馈的编码器能观察得分，再临时决定哪几次用这些行。这篇说明它在该情形下仍不能再多挣一个无界因子。核心估计是：在得分落进指定短窗的同时，对临时挑出的至多 $`k`$ 个位置上的附加鞅取尾界，**两个因子相乘**，不必牺牲一个对数去统一处理窗口。

## 1. 范围与判据

信道 $`W`$ 固定，输入、输出字母表有限，无记忆、无费用约束。零转移不参与期望。本文只讨论以下一类：存在严格正的输出分布 $`Q`$ 和常数 $`C`$、$`V>0`$，使
$$
 \begin{gathered}
 \mathcal P=\{P:\ P\text{ 为输入分布},\ PW=Q\}\ne\varnothing,\\
 I_x(y)=\log(W_x(y)/Q(y)),\qquad
 \mathbb E_x I_x=C,\qquad \operatorname{Var}_x I_x=V
                         \qquad(\text{每一行 }x).                  \tag{1}
 \end{gathered}
$$
均值、方差按本行 $`W_x`$ 取，使用自然对数。由 $`I(P,W)=C-D(PW\Vert Q)`$，容量为 $`C`$，达容量的输入律就是 $`\mathcal P`$。若 $`C=0`$，各行必须等于 $`Q`$，故其实 $`C>0`$。条件 (1) 强于只要求达容量时色散不变。

置 $`E=\bigcup_{P\in\mathcal P}\operatorname{supp}P`$。本篇主要假设 **$`W_E`$ 奇异**：每列在 $`E`$ 内的正值彼此相同，不要求整列相同，也不是指秩。每列在 $`E`$ 内至少有一个正值。令 $`g(y)`$ 为该列在 $`E`$ 上对应的公共信息量。混合任何 $`P\in\mathcal P`$ 得到
$$
             Qg=C,\qquad \operatorname{Var}_Q g=V .
$$
按下列顺序计算 $`\delta`$：
$$
 \delta=
 \begin{cases}
  1/2,&\exists x,\ \mathbb E_x(I_x-g)\ne0,\\
  1/4,&\text{不存在上一种行，但存在 }W_x(y)>0,\ I_x(y)\ne g(y),\\
  0,&\text{其余}.
 \end{cases}                                                       \tag{2}
$$

每次发送从 $`M`$ 个消息中等概率挑出的一个，码长固定为 $`n`$，每步可使用真消息和到上一步为止的全部输出。译码器凭全部输出给至多 $`d`$ 个候选。记最优平均或最小逐消息成功率为 $`P_{\rm f}`$，$`1\le d\le M`$。下标 $`\rm o`$ 表示不许反馈。对固定 $`0<\varepsilon<1`$，以平均错误或最大逐消息错误为标准，记对应最大消息数为 $`M^*_{\rm f},M^*_{\rm o}`$。

**定理 1。** 在 (1) 和 $`W_E`$ 奇异下，一致于 $`M,d`$，
$$
 P_{\rm f}\le
 \Phi\left(\frac{nC-\log(M/d)+\delta\log n}{\sqrt{nV}}\right)
                      +O_W(n^{-1/2}).                              \tag{3}
$$
从而在上述任一错误标准下，对整数 $`d\ge1`$ 一致地，
$$
 \boxed{\displaystyle
 \log(M^*_{\rm f}/d)=\log(M^*_{\rm o}/d)+O(1)
       =nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)+\delta\log n+O(1).}    \tag{4}
$$
此式常数可依赖 $`W,\varepsilon`$。$`\Phi`$ 为标准正态分布函数。上界允许与消息、信道无关的随机种子，下界用确定性码。

(4) 的无反馈部分来自 [Three logarithmic terms in the normal approximation for channel coding，定理 1](three-logarithmic-terms-in-the-normal-approximation-for-channel-coding.md)，其第 2 节的三张表恰能逐一实现 (2)。同篇的逐输出名单测试用于下文第 4 节；困难在于不能再给定整条输入后独立取样。末段的局部输出检验来自 [Only attainable skewness counts in a feedback code，第 3 节](only-attainable-skewness-counts-in-a-feedback-code.md)；为交代新门槛和余项，本文重证所需版本。(3) 的证明不需要其他内文结论。

## 2. 有预算的联合区间估计

**引理 2。** 对一滤过，$`X_i,Y_i`$ 为适应的实鞅差，$`1\le i\le n`$，绝对值不超过固定 $`B`$，且 $`\mathbb E_{i-1}X_i^2=1`$。$`a_i\in\{0,1\}`$ 可预见，$`\sum_i a_i\le k`$ 几乎处处，$`1\le k\le n`$ 为确定整数。对每个长一的区间 $`J`$、$`u\ge0`$，
$$
 \Pr\left\{\sum_i X_i\in J,\
                 \left|\sum_i a_iY_i\right|\ge u\sqrt k\right\}
                  \le \frac{K}{\sqrt n}e^{-cu^2}.                  \tag{5}
$$
常数只依赖 $`B`$，不假定 $`X_i,Y_i`$ 条件独立。辅助和也可换成运行绝对值的最大值：达阈后按可预见规则停止收集即可。

**证明。** 以下小写 $`c`$ 和大写 $`K`$ 为可变的正常数。把每步条件律乘上
$$
       \exp(\lambda a_iY_i/\sqrt k)\big/
                \mathbb E_{i-1}\exp(\lambda a_iY_i/\sqrt k),
           \qquad |\lambda|\le\sqrt k .
$$
这些因子的积定义新概率，各步归一化分母的积至多 $`\exp(K\lambda^2)`$，由有界中心化增量的矩母函数界。以下用新条件期望 $`\widetilde{\mathbb E}_{i-1}`$。因倾斜参数有界，仍有 $`|X_i|\le B`$，并且
$$
 |\widetilde{\mathbb E}_{i-1}X_i|
   +|\widetilde{\mathbb E}_{i-1}X_i^2-1|
                           \le K|\lambda|a_i/\sqrt k.               \tag{6}
$$
估计这种扰动下一维短窗概率，不能逐项仅靠对最终密度的 Cauchy–Schwarz。

令 $`q`$ 为标准正态密度，$`r(x)=(1+x^2)^{-2}`$，对 $`t\ge1`$ 写
$$
  \eta_t=t^{-1/4}+\min(t/k,k/t)^{1/4},\qquad
  H_t(z)=t^{-1/2}\{q(z/\sqrt t)+\eta_t r(z/\sqrt t)\}.
$$
两项各有用处：一项在末端维持正的尾部，一项在扰动累计最明显的 $`t\asymp k`$ 附近补上尾部。令
$$
  \mathcal L f=(f+xf'+f'')/2 .
$$
于是 $`\mathcal L q=0`$，$`\mathcal L r/r\to-3/2`$ 当 $`|x|\to\infty`$。对整数 $`t\ge2`$，
$`\eta_{t-1}\le(1+1/(2t))\eta_t`$，因为 $`(1-1/t)^{-1/4}\le1+1/(2t)`$。我们断言
$$
 \begin{split}
 \widetilde{\mathbb E}_{i-1}H_{t-1}(z+X_i)
     &\le (1+A_i)H_t(z),\\
 A_i&=K\left\{\frac{\eta_t}{t}+
           \frac{t^{-3/2}}{\eta_t}
        +\frac{|\lambda|a_i}{\sqrt{kt}\,\eta_t}\right\},
                 \qquad t=n-i+2.                                  \tag{7}
 \end{split}
$$
为见此，在左端先用 $`(1+1/(2t))\eta_t`$ 代替 $`\eta_{t-1}`$。对 $`t^{-1/2}f(z/\sqrt t)`$ 用负一阶时间导数加二分之一空间二阶导数，贡献为 $`t^{-3/2}\mathcal L f(z/\sqrt t)`$。含系数变化后，主差是
$$
       t^{-3/2}\eta_t(\mathcal L r+r/2)(z/\sqrt t).
$$
括号在一固定紧集外非正，紧集内上界为 $`Kq`$。余项的绝对值至多
$$
    K t^{-1/2}r(z/\sqrt t)
           \big(t^{-3/2}+|\lambda|a_i/\sqrt{kt}\big).
$$
确实，在 $`t-1`$ 到 $`t`$、$`|z'-z|\le B`$ 上，任一所需时间 $`j`$ 阶与空间 $`l`$ 阶导数有界于 $`K t^{-1/2-j-l/2}r(z/\sqrt t)`$，由高斯衰减和 $`r`$ 的显式形式可见。故三阶空间、时空混合、二阶时间余项以及系数变化乘一步位移均在此价内；一二阶矩偏差用 (6)。除以 $`H_t`$ 即得 (7)。

逐路径 $`\sum A_i\le K(1+|\lambda|)`$：前两项分别由在 $`t=k`$ 处分段求和与 $`\eta_t\ge t^{-1/4}`$ 得到；第三项去掉 $`K|\lambda|`$ 后，$`t\le k`$ 时每项至多 $`k^{-1/4}t^{-3/4}`$，$`t>k`$ 时每项至多 $`a_i/k`$。取 $`z`$ 为当前和减去区间中心，将 $`H`$ 除以截至当步的 $`\prod (1+A_i)`$。由可预见性得到非负上鞅。初值不超过 $`K/\sqrt n`$，末端 $`H_1`$ 在区间内有固定正下界。所以新律下区间概率至多 $`K e^{K|\lambda|}/\sqrt n`$。

回原律并分别择 $`\lambda=\pm c_0u`$，其中 $`c_0`$ 足够小。只需 $`u\le B\sqrt k`$，更大时事件不可能。单侧的代价为
$$
    K n^{-1/2}\exp(-c_0u^2+Kc_0^2u^2+Kc_0u)
           \le K' n^{-1/2}e^{-cu^2}.
$$
这就证明了引理。以下简称 (5) 也包括长度固定有界的区间。

## 3. 隔离三阶矩的漂移

先对不限于信道的鞅作计算。设 $`X_i`$ 如引理 2，$`s`$ 为任意实数，记
$$
 R_i=s+\sum_{j=1}^iX_j,\quad
 t_i=n-i+1,\quad \kappa_i=\mathbb E_{i-1} X_i^3,\qquad
 L_t(z)=t^{-3/2}\big(z^2/t-1\big)q(z/\sqrt t).
$$
固定一个有界常数 $`\lambda_0`$，则
$$
 \Pr\{R_n\ge0\}=
       \Phi(s/\sqrt n)+\frac16\sum_i\mathbb E
             [(\kappa_i-\lambda_0)L_{t_i}(R_{i-1})]+O(n^{-1/2}).   \tag{8}
$$
全部误差对 $`s`$ 一致。这是同系列 [Buying a third-order gain with feedback，第 2–3 节](buying-a-third-order-gain-with-feedback.md) 中热核估计在共同参考偏度下的形式。这里给一个直接校正。

令 $`F_t(z)=\Phi(z/\sqrt t)+(\lambda_0/6)tL_t(z)`$。$`L_t`$ 为首项的空间三阶导数，两项去掉时间乘子后都解热方程 $`\partial_t f=\partial_z^2 f/2`$。对 $`t=t_i\ge2`$，展开
$`\mathbb E_{i-1}F_{t-1}(z+X_i)-F_t(z)`$，得到
$$
    \tfrac16(\kappa_i-\lambda_0)L_t(z)
        +O\big(t^{-2}\exp(-c z^2/t)\big).
$$
其中 $`-\lambda_0`$ 来自 $`t-1`$ 取代 $`t`$；对首项保留空间三阶、时间一阶和一次时空混合，混合项因中心化为零，余项由四阶空间、二阶时间及一时间二空间导数控制。对校正保留空间二阶与时间一阶即可。上述衰减由高斯导数及有界增量得出。

取 $`z=R_{i-1}`$。$`t\le n/2`$ 时由 (5) 的单位区间界，指数因子期望为 $`O(\sqrt{t/n})`$；大 $`t`$ 时直接用一。故总误差 $`O(1/\sqrt n)`$。最后一步 $`t=1`$ 直接用有界增量：$`F_1(z)`$ 与下一步非负的条件概率之差、以及 $`L_1(z)`$ 的绝对值，均为 $`O(\exp(-c z^2))`$，平均亦符合预算。由 $`F_n(s)=\Phi(s/\sqrt n)+O(1/\sqrt n)`$ 得 (8)。

再由 (8) 及同样的绝对值求和，长度 $`j`$ 的高斯近似误差为 $`O(\log(2j)/\sqrt j)`$。这个较粗的界对任意固定前缀之后的过程条件成立，因为剩余各步的矩假设不变，(5) 至 (8) 的常数与起点无关。端点是否包含不影响该误差。

## 4. 低分名单与可预见的稀有行

只需考虑确定性反馈码的平均成功率，将随机性预先固定即可。令 $`\mathcal A`$ 为译码成功，滤过从真消息开始，每步新见一个输出 $`Y_i`$，当步输入 $`x_i`$ 已可预见。记
$$
 \begin{gathered}
 Z=\sum_i I_{x_i}(Y_i),\quad G=\sum_i g(Y_i),\quad
 U=\sqrt n\,\|\widehat Q-Q\|_1,\quad
 X_i=(I_{x_i}(Y_i)-C)/\sqrt V,\\
 b=n^\delta,\qquad \tau=\log(M/d)-\log b,\qquad
 s=(nC-\tau)/\sqrt V,\qquad
 R_n=(Z-\tau)/\sqrt V ,
 \end{gathered}
$$
其中 $`\widehat Q`$ 为输出经验分布。在独立参考律 $`Q^n`$ 下给定消息并按码树走，真律对它的似然比恒为 $`e^Z`$，不可能转移设比值零。

以下 $`K,c`$ 只依赖于信道。取充分小的固定 $`a>0`$。置
$$
 H=\begin{cases}
  4\log(1+|Z-G|/b)-aU^2,&\delta<1/2,\\
  0,&\delta=1/2.
 \end{cases}
$$
我们要用如下两条界。$`\mathcal B`$ 是仅涉及至多 $`n/2`$ 个预先指定位置的输出的任一事件，允许为全事件。对所有 $`v,u\ge0`$ 及单位区间 $`J`$，
$$
 \begin{aligned}
 \Pr(\mathcal A,\ Z\le\tau+v-H,\ \mathcal B)
       &\le K n^{-1/2} e^v Q^n(\mathcal B)^{1/2},                   \tag{9}\\
 \Pr(Z\in J,\ H>u)
       &\le K n^{-1/2}e^{-cu}.                                    \tag{10}
 \end{aligned}
$$

**(9) 的证明。** 若 $`b=\sqrt n`$，给每个输出串最多 $`d`$ 个名额，每项换测度至多乘 $`e^{\tau+v}`$，再除 $`M`$ 即够。否则令 $`A=\tau+v+aU^2`$。在所测低分事件上 $`A-Z\ge4\log(1+|Z-G|/b)`$，故
$$
 e^Z\le K e^A(1+|G-A|/b)^{-2}
      \le K e^{\tau+v+2aU^2}(1+|G-\tau-v|/b)^{-2}.
$$
第一步用 $`1+|G-A|/b\le(1+|G-Z|/b)(1+A-Z)`$，第二步吸收 $`(1+aU^2)^2`$。所得上界已经不依赖消息或码树。

在 $`Q^n`$ 下，(5) 用于 $`(g-C)/\sqrt V`$ 和各输出的中心化指示量，给任一单位区间 $`J'`$ 上 $`G\in J',\,U\ge u`$ 的概率至多 $`K e^{-cu^2}/\sqrt n`$。另一方面，先给定 $`\mathcal B`$ 所在的全部位置，再在其余至少一半位置用 (5)，得 $`G\in J',\,\mathcal B`$ 的概率至多 $`KQ^n(\mathcal B)/\sqrt n`$。取二界几何平均，分层积分得
$$
 \mathbb E_{Q^n}[e^{2aU^2};\ G\in J',\ \mathcal B]
               \le K Q^n(\mathcal B)^{1/2}/\sqrt n.
$$
按单位区间加总平方衰减核，付 $`O(b)`$。再乘 $`d e^{\tau+v}/M=e^v/b`$ 得 (9)。

**(10) 的证明。** 仅 $`\delta=1/4`$ 非平凡。此时 $`D_i=I_{x_i}(Y_i)-g(Y_i)`$ 为有界鞅差，在 $`x_i\in E`$ 时恒为零。记 $`k'`$ 为 $`x_i\notin E`$ 的总次数，$`\widehat P`$ 为随机的输入经验分布。对每个输入律 $`P`$ 都有
$$
                P(E^c)\le K\|PW-Q\|_1 .                          \tag{11}
$$
事实上按 $`PW-Q`$ 逐坐标符号分割输入单纯形。在每个所得多面体上两侧均仿射，只需检查有限顶点；右侧为零时左侧为零。令 $`T=\sqrt n\|\widehat Q-\widehat P W\|_1`$，有 $`k'/\sqrt n\le K(U+T)`$。注意 $`T`$ 有 (5) 的联合估计：用 $`k=n`$ 和各个 $`1_{\{Y_i=y\}}-W_{x_i}(y)`$，不按 $`\widehat P`$ 条件化。

在 $`j\sqrt n\le k'<(j+1)\sqrt n`$ 的档，若 $`j>u`$ 且 $`U<j/(2K)`$，必有 $`T\ge j/(2K)`$，连同 $`Z\in J`$ 的概率至多 $`K' e^{-c j^2}/\sqrt n`$。在其余各档，$`H>u`$ 要求
$$
 |Z-G|> n^{1/4}
 \left\{\exp\left[\tfrac14\left(u+
                a\,1_{\{j>u\}}j^2/(4K^2)\right)\right]-1\right\}.
$$
在每档另取 $`k_j=\min(n,\lceil(j+1)\sqrt n\rceil)`$，只在前 $`k_j`$ 次行不属于 $`E`$ 时收集 $`D_i`$，这些时间按当步可预见。这一和在本档上等于 $`Z-G`$。因 $`\sqrt{k_j}\le\sqrt{2(j+1)}n^{1/4}`$，(5) 给出的概率至多
$$
 \frac{K'}{\sqrt n}
   \exp\left(-\frac{c}{j+1}
          \big(\exp(u/4+c' j^2 1_{\{j>u\}})-1\big)^2\right).
$$
$`j\le u`$ 有至多 $`1+u`$ 项，而 $`j>u`$ 的尾和以超指数速度衰减。对 $`u`$ 有界只须改常数，故连同 $`T`$ 的代价得到 (10)。

**两个推论。** 置 $`D=\Pr(R_n\ge0,\mathcal A^c)`$。首先
$$
           \Pr(\mathcal A)\le\Pr(R_n\ge0)-D+K/\sqrt n .            \tag{12}
$$
对 $`Z<\tau`$ 的成功，若 $`H\le\tau-Z`$，用 (9) 的 $`v=0`$；余下按 $`j\le\tau-Z<j+1`$ 用 (10) 的 $`u=j`$ 求和。其次，若对于某一 $`r\ge1`$ 有 $`Q^n(\mathcal B)\le K e^{-c r^{3/5}}`$，则
$$
       \Pr(\mathcal A,\ 0\le R_n\le\sqrt r,\ \mathcal B)
              \le K' n^{-1/2} \exp(-c'\sqrt r).                    \tag{13}
$$
在 $`H\le\sqrt r`$ 上用 (9)，取 $`v=(1+\sqrt V)\sqrt r`$；余下按 $`O(1+\sqrt r)`$ 个区间用 (10)。这里常数也可依赖所给的概率界常数。

## 5. 输出偏离抵掉三阶收益

置 $`k_x=\mathbb E_x((I_x-C)/\sqrt V)^3`$，取
$$
        \lambda_0=\mathbb E_Q((g-C)/\sqrt V)^3.
$$
对每个 $`P\in\mathcal P`$，$`Pk=\lambda_0`$。故由 (11) 同一顶点论证，对每个输入分布
$$
              |Pk-\lambda_0|\le K\|PW-Q\|_1 .                     \tag{14}
$$
单行 $`k_x`$ 未必相同，逐步取最大值可能丢掉对数尺度。以下证明
$$
      \sum_i\mathbb E[(k_{x_i}-\lambda_0)L_{t_i}(R_{i-1})]
                          \le D+O(n^{-1/2}).                       \tag{15}
$$

以二进带 $`r\le t_i<2r`$ 求和，取 $`r`$ 为二的幂，$`r\ge r_0`$ 且 $`2r\le n/2`$；$`r_0`$ 最后取为充分大的固定二的幂。略去的大时间满足 $`t_i\gg n`$，用上确界可得总价 $`O(1/\sqrt n)`$；剩下的小时间总数有界，用 (5) 逐单位区间加高斯衰减也是这个价。把一带按正向时间分块，块长 $`\ell\asymp r^{4/5}`$，末端短块并至前一块。对每块令 $`z`$ 为块前 $`R`$，$`t_0`$ 为块首剩余时间。

**冻结。** 逐项用 $`L_{t_0}(z)`$ 代替原核。对块内位移 $`b'`$，
$$
 |L_{t_i}(z+b')-L_{t_0}(z)|
   \le K r^{-3/2}\left(\frac{|b'|}{\sqrt r}+\frac{\ell}{r}\right)
         (1+|b'|/\sqrt r)^4(1+|z|/\sqrt r)^{-4}.
$$
这是核在时间与位置上的导数界。给定块前历史，有界鞅差尾界给位移的各固定正阶 $`p`$ 的绝对矩 $`O_p(\ell^{p/2})`$。由 (5)，最后因子的期望至多 $`K\sqrt{r/n}`$。整带冻结总价为 $`O(r^{-1/10}/\sqrt n)`$。

**分离。** 令 $`P'`$ 为块内真实输入经验分布。冻结后块和为 $`\ell(P'k-\lambda_0)L_{t_0}(z)`$。若 $`\|P'W-Q\|_1\le r^{-1/10}`$，则由 (14) 和 (5)，整带这部分也至多花 $`O(r^{-1/10}/\sqrt n)`$。若 $`|z|>\sqrt{r\log r}/20`$，用 (5) 加核的高斯尾，整带花 $`O(r^{-c}/\sqrt n)`$。余下称为中心起点，其概率至多 $`K\sqrt{r\log r/n}`$。

给定块前历史，除概率至多 $`K e^{-c r^{1/5}}`$ 外，块内总位移的绝对值不超过 $`\sqrt r`$，且实际输出经验分布 $`Q'`$ 满足
$`\|Q'-P'W\|_1\le r^{-1/10}/2`$。这是对分数与各输出中心化指示量用有界鞅差尾界；没有给定 $`P'`$。故中心起点上的这些例外，整带花 $`O(\sqrt{\log r}e^{-c r^{1/5}}/\sqrt n)`$。未处理的块贡献绝对值至多
$$
       K\ell r^{-3/2}1_{\mathcal D},\quad
 \mathcal D=\{\text{中心起点，块位移绝对值}\le\sqrt r\}
                \cap\mathcal B,\qquad
 \mathcal B=\{\|Q'-Q\|_1>r^{-1/10}/2\} .
$$
事件 $`\mathcal D`$ 在块末已知，$`\mathcal B`$ 只看这段确定位置上的输出。独立参考下 $`Q^n(\mathcal B)\le K e^{-c r^{3/5}}`$。

**留出终端。** 在 $`\mathcal D`$ 上，块末分数位置的绝对值至多 $`\sqrt r(1+\sqrt{\log r}/20)`$，余步 $`j`$ 在 $`r-1`$ 与 $`2r`$ 之间。给定截至块末的历史，真过程最后落在 $`0\le R_n\le\sqrt r`$ 的条件概率至少为 $`c r^{-1/8}`$。确实，按标准差 $`\sqrt j`$ 归一后，目标区间长度有正常数下界，端点绝对值不超过 $`3+\sqrt{\log r}/10`$；第 3 节末的 $`O(\log(2r)/\sqrt r)`$ 误差可吸收。终端漏报至多花 $`D`$，终端成功用 (13)，得
$$
        c r^{-1/8}\Pr(\mathcal D)\le D+K n^{-1/2}e^{-c'\sqrt r}.
$$
因此整带未付部分至多为 $`K r^{-3/8}(D+n^{-1/2})`$。取 $`r_0`$ 足够大，使各带的 $`D`$ 前系数之和不超过一；其他误差亦均可按带求和。这证明 (15)。

由 (12)、(8)、(15)，
$$
        \Pr(\mathcal A)
          \le\Phi(s/\sqrt n)-5D/6+O_W(n^{-1/2}).
$$
即得 (3)。移位标准正态分位数，因固定内点密度为正，(3) 给出 (4) 的上界。使用无反馈下界即得 (4)。

## 6. 与非奇异容量面的衔接

本篇的假设允许整张表非奇异。若只对整张表奇异的情形，$`Z=G`$，则第 4 节的联合估计中 (10) 是空的。部分奇异才需要证明即使附加行是依据过去输出选择的，(10) 仍然成立。

再接用同系列 [A linear test for a logarithmic feedback gain，定理 1](a-linear-test-for-a-logarithmic-feedback-gain.md) 中 **$`W_E`$ 非奇异** 的结论，就能给 (1) 下所有信道同一个判据：
$$
    \log (M^*_{\rm f}/M^*_{\rm o})=
    \begin{cases}
      O(1),& k_E\in\operatorname{col}(W_E),\\
      \Theta(\log n),& k_E\notin\operatorname{col}(W_E).
    \end{cases}                                                    \tag{16}
$$
确实 $`W_E`$ 奇异时，有 $`k_E=W_E\big[((g-C)/\sqrt V)^3\big]`$，向量逐点立方，必是第一种。这里只在 (16) 引用上述非奇异定理。该判据涉及矩阵的列空间，跟逐列正值是否一致是不同的检验。第二种情形并未由 (16) 给出精确增益系数；也没有把逐行同矩条件 (1) 去掉。
