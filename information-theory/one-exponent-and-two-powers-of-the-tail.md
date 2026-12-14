# 同一个指数，尾部却差了一个幂
## One exponent and two powers of the tail

*纸面研究稿。以下为候选证明，未作外部同行评议或机器形式化，不主张优先权。*

**Abstract.** For a fixed exotic DMC at rates decreasing to capacity, let $`w`$ be the block length times the Arimoto strong converse exponent. When $`w`$ diverges, we obtain the success probability without feedback to relative error tending to zero. In the range where the optimizing Rényi order differs from one by at most an inverse power of log length specified below, we also obtain the relative asymptotic with noiseless feedback. After division by $`e^{-w}`$ the two answers in this common range are asymptotic to $`(4\pi w)^{-1/2}`$ and $`w^{-1/3}/\Gamma(2/3)`$. The feedback proof works on the tilted experiment. It charges for **departures from the tilted variance**, not for generating the whole fluctuation again.

## 1. 结论与比较

固定有限输入、有限输出、无输入费用约束的离散无记忆信道 $`W`$，删去永不出现的输出。用自然对数。固定块长 $`n`$，从 $`M`$ 个等概消息中发送一个，接收方列出至多 $`d`$ 项，$`1\le d\le M`$。令

$$
             R=n^{-1}\log(M/d).
$$

无反馈时每个消息指定一个输入串；有反馈时输入可依赖该消息和全部已出现的输出，反馈无噪声且无延迟。分别记最优成功概率为 $`P_{\rm nf},P_{\rm fb}`$。下文每个结论既适用于平均成功，也适用于各消息成功率的最小值。构造最终是确定性的，允许重复码字；平均成功上界也允许随机化，因为可以固定随机源。

令 $`Q`$ 为达容量输入诱导的共同输出，$`C`$ 为容量。记

$$
 d_x=C-D(W_x\Vert Q),\qquad
 v_x=\operatorname{Var}_{W_x}\log(W_x/Q),\qquad
 \mathcal A=\{x:d_x=0\}.
$$

只考虑 **exotic** 信道：对任何达容量输入分布 $`p`$ 都有 $`pv=\sum_x p_xv_x=0`$，但 $`\mathcal A`$ 中仍有正方差行。最大色散为零、却有一条满足容量等式的行带来波动，这两个条件缺一不可。

对 $`\theta>0`$，写 $`\alpha=1+\theta,\ s=\theta/\alpha`$，定义

$$
 c(\theta)=\min_q\max_x\frac1\theta
        \log\sum_y W_x(y)^{1+\theta} q(y)^{-\theta},\qquad
 E(R)=\sup_{\theta>0}s(R-c(\theta)).                              \tag{1}
$$

$`q`$ 在输出分布上取值，正分子配零分母按无穷大计。规定 $`\theta`$ 在下述定理中取 (1) 的最优点。设

$$
 w=nE(R),\qquad
 \rho=\min\left\{\left\|\sum_{x\in\mathcal A} t_x(W_x/Q-1)\right\|_{L^2(Q)}^2:
        t_x\ge0,\ \sum_{x\in\mathcal A}t_x v_x=1\right\},\qquad
 S=\sqrt{\frac{n\theta}{2\rho}} .
$$

**定理 1。** 令 $`R>C,\ R\to C,\ w\to\infty`$，不要求这几个量单调。则

$$
  P_{\rm nf}=(1+o(1))\,\frac{S^s}{\sqrt{4\pi w}}\,e^{-w}.           \tag{2}
$$

若另有 $`\theta\le(\log n)^{-4000}`$，则

$$
  P_{\rm fb}=(1+o(1))\,\frac{w^{-1/3}}{\Gamma(2/3)}\, e^{-w},
  \qquad
  \frac{P_{\rm fb}}{P_{\rm nf}}\sim
                 \frac{2\sqrt{\pi}}{\Gamma(2/3)}\,w^{1/6}.          \tag{3}
$$

这些都是**相对**估计。对一切充分接近 $`C`$ 的右侧速率，最优点唯一，且

$$
  \theta\sim\sqrt{8\rho(R-C)/3},\qquad
  E(R)=\tfrac43\sqrt{2\rho/3}\,(R-C)^{3/2}+O((R-C)^2).              \tag{4}
$$

因此在 $`R-C\asymp n^{-b}`$ 的例子中，任意固定 $`0<b<2/3`$ 都在共同窗口里，成功率之比有 $`n^{1/6-b/4}`$ 的量级。一般不能在指数里直接把 (1) 换成 (4) 的首项。(2) 中的 $`S^s`$ 对收敛很慢的速率也不能直接略去。本文不寻求优化 (3) 的对数门槛，不把它延到固定的正超额速率。

**背景。** [Polyanskiy–Verdú，§IV 定理 7](https://people.lids.mit.edu/yp/homepage/data/arirenyi.pdf#page=5) 已将 Arimoto 的指数上界用于反馈；[Cheng–Nakiboğlu，定理 1–2](https://arxiv.org/pdf/2002.11414#page=5) 已给出固定组成码的精化强逆界，包含倾斜测度和正态近似。本稿研究的是趋近容量的退化区间，允许任意组成，求的是两侧匹配的相对式。伴篇 *The cube-root profile of a zero-dispersion channel* 给出固定立方根窗口上的两条曲线；其加性误差不能控制这里的指数小概率。下面重给全部所需证明，不调用伴篇结论。

有一个危险的换序：若先把成功路径上的累计方差视作已知，再取条件期望，一般已经破坏鞅性。这里改在倾斜信道上计分，参考分布在读到实型之前全部固定；等跨过大偏差的指数代价后，再为每一段偏离最优轨道的部分计价。最终用同一张比较函数处理早期接近高斯的过渡和终点的退化。

## 2. 解析的中心及其切向

### 2.1 三次项

取达容量输入 $`p_*`$。输出熵的严格凹性给出 $`Q`$ 唯一；它满支撑，否则掺入比例为 $`r`$ 的合适输入会给输出熵带来正的 $`r\log(1/r)`$ 阶增量，其余变化只有 $`O(r)`$。向单点输入求单侧导数并拆开对数，

$$
 d_x\ge0,\qquad C-I(p,W)=pd+D(pW\Vert Q).
$$

特别地本题 $`C>0`$。$`\rho`$ 中被取范数的向量形成一个闭凸多面体：它是正方差活跃行的 $`(W_x/Q-1)/v_x`$ 的凸包，加上零方差活跃行的 $`W_x/Q-1`$ 的非负锥。零不在其中，否则归一化系数给出带正方差的达容量分布。记最近点为 $`g`$，取实现它的 $`t_x`$，则 $`\rho>0,\ Qg=0,\ Qg^2=\rho`$，支撑平面给出 $`W_x g\ge\rho v_x`$ 对 $`x\in\mathcal A`$ 成立。

写 $`Z_x(q)=\sum_y W_x(y)^\alpha q(y)^{-\theta}`$。对任一输入律 $`p`$ 记

$$
 b_y=\sum_xp_xW_x(y)^\alpha,\qquad
 D_0=\sum_y b_y^{1/\alpha},\qquad q^p(y)=b_y^{1/\alpha}/D_0.
$$

则
$`\log\sum p_x Z_x(q)=\alpha\log D_0+\theta D_\alpha(q^p\Vert q)`$，
其中 $`D_\alpha`$ 的定义正是 (1) 中单行的式子。最大化 $`D_0`$ 的 $`p`$ 给出满支撑 $`b`$（在零处的右导数无穷），且由凹性和单侧导数，有 $`Z_x(q^p)\le D_0^\alpha`$，在 $`p`$ 的支撑上取等。故 $`s c=\max_p\log D_0`$，唯一的中心 $`q=q_\theta`$ 正是此时的 $`q^p`$。这里也可直接用 Jensen 得 $`D_\alpha\ge D\ge0`$。

当 $`\theta\downarrow0`$ 时，

$$
          \theta c(\theta)=\theta C+\frac{\theta^3}{8\rho}
                          +O(\theta^4),\qquad
          q_\theta= Q(1+\theta g/(2\rho))+O(\theta^{3/2}).         \tag{5}
$$

上界用参考 $`q'=Q e^{t g}/Q(e^{t g})`$，$`t=\theta/(2\rho)+A\theta^2`$，$`A`$ 是充分大的固定数。对所有行将对数矩母函数在零处展开，

$$
 \log Z_x(q')=
 \theta(C-d_x-t W_xg+\rho t^2/2+O(t^3))
 +\theta^2(v_x+O(tv_x+t^2))/2
 +O(\theta^3(v_x+t^2)).
$$

确实原方差为零的行抖动只有 $`O(t)`$，其余非零方差有统一正下界。正方差活跃行用 $`-A\rho\theta^3 v_x`$ 吸收三阶余项；这里对 $`0\le t\le\theta/\rho`$ 可先取统一常数。零方差活跃行的余项已足够小，非活跃行有严格间隙。

下界取 $`r=\theta/(2\rho)`$，$`p=(1-r\sum t_x)p_*+r(t_x)_x`$，相应 $`Q_r=pW=Q(1+r g)`$。在 $`pW`$ 的联合实验中，$`\log(W_X(Y)/Q_r(Y))-C`$ 的均值为 $`-\rho r^2/2+O(r^3)`$，方差 $`r+O(r^2)`$，绝对三阶矩 $`O(r)`$：若分母为 $`Q`$，它只在混入项上可能不为零。故 $`\log\sum p_x Z_x(Q_r)`$ 给 (5) 首式；减去的 $`\theta D_\alpha(q^p\Vert Q_r)`$ 仅 $`O(\theta^5)`$。事实上 $`b_y e^{-\theta C}Q(y)^{-\theta}=Q_r(y)+O(\theta^2)`$（$`p_*`$ 支撑上 $`W_x/Q=e^C`$ 于正转移），且 $`Q^\theta=Q_r^\theta(1+O(\theta^2))`$；取 $`1/\alpha`$ 次幂再归一化，故 $`q^p=Q_r+O(\theta^2)`$，在满支撑邻域内散度至多为距离平方的常数倍。最后用最优 $`p`$ 和上述 $`q'`$ 比较，$`\theta D_\alpha(q_\theta\Vert q')=O(\theta^4)`$。由相对熵的二次下界得 (5)。

### 2.2 为什么能沿中心求导

把 $`\theta`$ 限于足够小的正半轴。$`q_\theta,c(\theta)`$ 可解析延拓到零。说明如下。固定一个沿某个趋零序列出现的最优支撑 $`J`$，取 $`z\in J`$。各向量 $`W_x^\alpha-W_z^\alpha`$（$`x\in J`$，幂逐坐标取）张成的空间在充分小正参数处有常维数，因为各子式解析。取它的解析正交列基 $`B_\theta`$，延至零仍列正交：对一份独立列依次减投影，若余向量在零处消失，先除去其有限阶零点，再归一化即可。零维情形省略基列。

写 $`b=W_z^\alpha+B_\theta u`$，则最优性给 $`B_\theta^\top b^{-s}=0`$。沿此序列 $`b\to Q`$，故 $`u`$ 有确定极限，$`B_0^\top{\bf1}=0`$。在该点附近，将方程除以 $`s`$ 后成为解析方程，在零处关于 $`u`$ 的雅可比为
$`-B_0^\top\operatorname{diag}(1/Q) B_0`$，可逆。解析隐函数定理给出唯一的局部分支。所有可能的支撑只有有限个。中心在正参数上连续（用上面的紧集最大化及唯一性），任意两个不同的解析分支在足够小的开右邻域上不相交，所以最终只有同一分支。由 $`s c=\log D_0`$ 得 $`c`$ 也解析；(5) 第二式的余项遂为 $`O(\theta^2)`$。

以下定义

$$
 \begin{split}
 V_x(y)&=W_x(y)^{1+\theta}q(y)^{-\theta}/Z_x(q),\\
 A_x&=\theta c-\log Z_x(q)\ge0,\qquad
 B_x(y)=\log(V_x(y)/W_x(y)),\qquad K_x=V_x B_x,\\
 e&=\theta^2 c'(\theta),\qquad r=c+e/s.
 \end{split}                                                       \tag{6}
$$

$`B_x`$ 只在正转移上使用，不能与前述基矩阵混淆。每个最优输入律 $`p`$ 有 $`pV=q`$ 且支撑于 $`A_x=0`$。可选解析的最优 $`p=p_\theta`$：从这些行中选线性独立的一组凸表示 $`q`$；取沿序列出现的同一组，系数由子式相除给出，沿序列有界，故零点可去。非负性、等式和活跃性由解析性在充分小的正半轴上均成立。其极限 $`p_0`$ 达容量。

令 $`H_1=\theta\partial_\theta\log q`$，则 $`qH_1=0`$。对 $`A_x`$ 求导直接给出

$$
      \theta V_xH_1=K_x-e+\theta A'_x-A_x,\qquad
      pK=e,\qquad \sum p_x D(V_x\Vert q)=r .                       \tag{7}
$$

后两式用到支撑行的 $`A_x`$ 恒为零及 $`\log(V_x/q)=c+B_x/s`$ 在这些行上成立。从 (5) 有

$$
         e=\theta^3/(4\rho)+O(\theta^4),\qquad
         r=C+3\theta^2/(8\rho)+O(\theta^3).
$$

故 $`r`$ 严格递增，解 $`r=R`$ 就是唯一最优点，因为 $`s(R-c)`$ 的导数是 $`s'(R-r)`$，而较远的 $`\theta`$ 上 $`c(\theta)`$ 由单调性严格高于 $`R`$（每个单行散度随阶数不减，由对数矩母函数凸性）。于是 $`E(R)=e,\ E'(R)=s`$，(4) 成立。后文凡不另说，皆解 $`r=R`$。

注意 $`|B_x|\ll\theta`$，$`V_x\exp(-B_x)=1`$；展开得

$$
 \operatorname{Var}_{V_x} B_x=2K_x(1+O(\theta)),\qquad
 K_x=\tfrac12\theta^2(v_x+O(\theta v_x+\theta^2)).
                                                                    \tag{8}
$$

这里及下文的隐常数都可依赖于固定信道。非活跃行同样适用 (8)。

## 3. 无反馈：门槛须后移的距离

本节**改用**解 $`nr+\log S=nR`$ 的参数，暂记 $`w'=ne`$，仍用 $`S=\sqrt{n\theta/(2\rho)}`$ 表示该参数的尺度。这样的解唯一，且与 §2 的原参数之比趋于一：原点处 $`n(R-C)\asymp n\theta^2\gg n^{1/3}`$ 远大于 $`\log n`$。因此 $`w'\to\infty,\ \theta S\sim\sqrt{2w'}`$。

对于固定码字或者固定的反馈树，在按信道 $`V`$ 而非 $`W`$ 运行的实验中，设 $`B=\sum_i B_{X_i}(Y_i)`$。由 (6)，

$$
   \log\frac{dV}{dW}=B,\qquad
   \theta\left(\log\frac{dW}{dq^{\otimes n}}-nc\right)
                         =B-\sum_i A_{X_i}.                       \tag{9}
$$

这里 $`V,W`$ 在似然比中表示沿该消息的树诱导的输出律，支撑相同。另有通用的列表检验：给任一固定输出律 $`Q'`$，平均成功且 $`\log(dW/dQ')<nR-l`$ 的概率不超过 $`e^{-l}`$。只需对每个输出上至多 $`d`$ 个被列出的消息求和。用 $`Q'=q^{\otimes n},\,l=w'+\log S`$ 得到平均成功率的上界

$$
       e^{-w'}/S+\max_{\text{码字}}\mathbb E_V[e^{-B}; B\ge w'] .
$$

对固定码字，令 $`\mu=\sum_i K_{X_i}`$。若 $`\mu<(1-(w')^{-1/4})w'`$，由 (8) 及有界和的 Bernstein 界，尾概率至多 $`\exp(-c_0\sqrt{w'})`$，$`c_0>0`$。其余码字有方差和 $`\sigma^2=2\mu(1+O(\theta))`$，因单项有界于常数乘 $`\theta`$，[Berry–Esseen 界（PPV 定理 44）](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=45) 给正态分布函数误差 $`O(\theta/\sigma)`$。对有界变差测试 $`\exp(-(B-w')){\bf1}_{B\ge w'}`$ 误差至多加倍；正态项最多 $`1/(\sigma\sqrt{2\pi})`$。若 $`\mu=w'+o(\sqrt{w'})`$，由支配收敛，正态项等于 $`(1+o(1))/\sqrt{4\pi w'}`$。这就给出上界和用于反向的局部估计。

**构造。** 独立抽 $`2M`$ 个码字，各用独立同分布 $`p=p_\theta`$。除 $`o(1)`$ 比例的抽样概率外，$`\mu=w'+o(\sqrt{w'})`$，因为 $`\mathbb E\mu=w'`$ 且 $`\operatorname{Var}\mu\le n\max K_x\cdot e\ll\theta^2 w'`$。按 $`\sum\log(V_x/q)`$ 从大到小译码，平手按固定次序。真消息若有 $`B=w'+u,\ u\ge0`$，则其得分为 $`nr+u/s`$。

对固定输出串，任一竞争码字的抽样律乘上得分的指数，成为各位置按 $`p_xV_x(y)/q(y)`$ 独立的后验律。输出串各符号均出现至少 $`n\min Q/3`$ 次时，此后验下竞争得分的每个单位区间概率为 $`O(1/S)`$。为见此，单项 $`\log(V_x/q)`$ 在联合律 $`p_x V_x(y)`$ 下的方差至少为 $`\sum p_x\operatorname{Var}_{V_x}(B_x/s)\asymp\theta`$。给定 $`y`$ 后的均值为 $`c+O(\theta)`$ 一致成立：正 $`v_x`$ 的总 $`p`$ 质量是 $`O(\theta)`$，而支撑内零方差行在正转移上 $`B_x=O(\theta^2)`$。故平均条件方差至少为常数乘 $`\theta`$，在所述输出串上总条件方差至少为常数乘 $`n\theta`$。单项一致有界，Berry–Esseen 即得。逐个单位区间撤去后验权，竞争者达到真得分的概率至多 $`C_1 S^{-1}\exp(-nr-u/s)`$。输出中某种出现过少的例外，在真消息的 $`p,V`$ 联合实验下概率为 $`O(e^{-c_1 n})`$，因为边缘为 $`q^{\otimes n}`$。

所以真得分过线却被至少 $`d`$ 个竞争者追上的概率，条件于真码字和无例外输出，至多 $`2C_1 e^{-u/s}`$。这里用的是 $`M/d=S e^{nr}`$。在真消息的 $`p,V`$ 联合实验下，$`B`$ 落入任何长为 $`s`$ 的区间的概率为 $`O(1/S)`$，同样由 (8) 和 Berry–Esseen（独立项总方差至少为 $`c_2 w'`$，单项 $`O(\theta)`$）。用 (9) 换回真信道，从 $`u=0`$ 开始分长为 $`s`$ 的区间求和，平均损失至多 $`O(e^{-w'}/S)`$。这比过线主项小一个趋零因子。因此可固定一份码本，使至少 $`M`$ 个码字同时有上述典型均值且个别损失为主项的 $`o(1)`$（两类不良比例的期望都趋于零）。删去其余消息即可。

最后恢复原参数，记改用的尺度为 $`S'`$。因 $`E'=s,\ E''=O(1/\theta)`$，有
$`w'=w-s\log S'+O((\log n)^2/(n\theta))=w-s\log S+o(1)`$。
这证明 (2)。

## 4. 有反馈：同一代价的两种实现

以下只用 §2 的原参数，令 $`Z=\log n,\ \theta\le Z^{-4000}`$。用 $`V`$ 实验把指数小概率提到多项式尺度。这里**时间**按每个符号 $`e`$ 计，故总时长 $`w`$；时长 $`h=me`$ 的一块有 $`m`$ 个符号。$`w`$ 可以比 $`\log n`$ 小很多。记

$$
 \tau=Z^{-12},\quad \eta=Z^{-3000},\quad L=Z^{60},
 \quad \epsilon=Z^{-1},\quad K=Z^2,\quad l=Z^{3010}.
                                                                    \tag{10}
$$

将 $`n`$ 步分成确定的连续块。剩余时钟 $`t`$ 从 $`w+\tau`$ 递减至 $`\tau`$，每步从 $`t`$ 到 $`t-h`$，其中 $`h\asymp\eta t`$，块数 $`J_{\rm count}\ll Z^{3001}`$。例如按等比切分，使步数为 $`\lceil\eta^{-1}\log((w+\tau)/\tau)\rceil`$，内点取最近的 $`\tau+me`$；$`e\ll Z^{-12000}`$ 足以保证所需关系。以下“早段”指 $`t\ge Z^{28}`$ 的块，其余为“末段”。

### 4.1 反向界的检验价

在任意给定的真实反馈码上，令块内

$$
 u=\frac{\sum_{i\in{\rm block}}K_{X_i}}h,\qquad a_0=u-1.
$$

原始控制量 $`a_0`$ 在块首可未知。选足够小的常数 $`0<b<1`$，早段置 $`b_t=b`$，末段置 $`b_t=1`$。定义凸价格

$$
   D_t(a)=\sup_{-b_t\le\lambda\le L}
                \{\lambda a-\lambda^2/2\}.
$$

最大点是将 $`a`$ 截入该区间的结果，记作 $`\lambda(a)`$。令 $`\mathcal D=\sum hD_t(a_0)`$，$`X=B-w`$，其中 $`B`$ 为 (9) 的和，$`X`$ 不带下标时表示归一计分。我们证明

$$
 \Pr_W(\text{成功})
   \le e^{-w}\left(\mathbb E_V[e^{-X};
       \ X\ge\mathcal D-\epsilon/4,\ \mathcal D\le K]
                                     +o(w^{-1/3})\right).         \tag{11}
$$

**参考的选择。** 早段取 (7) 的 $`H=H_1`$。对充分小 $`\theta`$，有
$`A_x+\lambda(\theta A'_x-A_x)\ge0`$，$`-b\le\lambda\le L`$，但须留意首阶消失与否。具体地，非零的 $`A_x`$ 若首项为正的 $`\theta^j`$ 倍，则 $`\theta A'_x-A_x=(j-1+O(\theta))A_x`$；$`j\ge2`$ 时选小 $`b`$ 即够，$`j=1`$ 时用 $`\theta L=o(1)`$，恒零者自明。因此

$$
               A_x+\theta\lambda V_xH\ge\lambda(K_x-e).
$$

在末段要允许 $`\lambda=-1`$。改取 $`H=H_2=\log(q/Q)-q\log(q/Q)`$。有

$$
       \theta V_x H_2=K_x-e+A_x-\theta d_x
                                     +O(\theta(K_x+e)).
                                                                    \tag{12}
$$

令 $`\ell_x=\log(W_x/q)`$，由 $`B_x=\theta\ell_x-\log Z_x(q)`$ 和 (8)，
$`\log Z_x(q)=\theta W_x\ell_x+K_x+O(\theta K_x)`$（在 $`V_x`$ 下展开 $`B_x e^{-B_x}`$）。又 $`\theta q\log(q/Q)=\theta^3/(8\rho)+O(\theta^4)`$，$`\theta(c-C)`$ 有同一展开。把 $`W_x\log(q/Q)`$ 改为 $`V_x\log(q/Q)`$ 的误差乘 $`\theta`$ 后至多 $`O(\theta(K_x+e))`$：正方差行用 $`V_x-W_x=O(\theta)`$，其余用 $`O(\theta^2)`$。这证 (12)。活跃行有 $`(1+\lambda)A_x\ge0`$；非活跃行有 $`A_x=\theta d_x+O(\theta^2)`$，可吸收 $`\lambda(A_x-\theta d_x)`$。因此早段不等式在末段至多损失 $`C_2 \theta|\lambda|(K_x+e)`$。

两种 $`H`$ 都是 $`\theta g/(2\rho)+O(\theta^2)`$，在 $`q`$ 下均值为零。令 $`q_\lambda=q\exp(\lambda H-\psi_\lambda)`$ 为归一化的输出参考，则

$$
     \theta\psi_\lambda
                 =\tfrac12 e\lambda^2(1+O(\theta(1+L))).
$$

**先同时检验。** 对每块可能的行计数给出的 $`a_0`$，取 $`\lambda=\lambda(a_0)`$。对所有候选组合事前各设一个乘积参考，块上用相应 $`q_\lambda`$。总数至多 $`(n+1)^{|\mathcal X|J_{\rm count}}`$。在 §3 的列表检验中把余量取为 $`w+l`$，连同原 $`q`$ 一起检验，$`W`$ 下损失 $`o(e^{-w} n^{-2})`$。由 (9)，其余成功路径同时有

$$
       X\ge -\theta l+\sum_i A_{X_i}
                         +\theta\sum_i\log(q_{\lambda_i}(Y_i)/q(Y_i)).
                                                                    \tag{13}
$$

特别是 $`X\ge-\theta l`$。在 $`V`$ 下，对每个**固定**组合，(13) 最后一项与其逐步可预见均值之差，由有界鞅差 Hoeffding 界至多
$`C_3\sqrt{\theta l\sum h\lambda^2}`$，除去总概率 $`o(n^{-2})`$ 的例外。确实每项幅度 $`O(\theta^2|\lambda|)`$，$`\theta^4/e=O(\theta)`$，对全部组合取并即可。在 (13) 之下该例外换回 $`W`$ 只多乘 $`e^{-w+\theta l}`$。

现在读实际组合。$`D_t(a_0)\ge\lambda^2/2`$，且 $`|\lambda a_0|\le 2D_t(a_0)`$。末段总时长至多 $`Z^{28}`$，故末段 (12) 的损失和至多
$`C_4\theta(\mathcal D+L Z^{28})`$。合上面估计，(13) 给 $`X\ge\mathcal D-o(Z^{-4})(1+\mathcal D)`$。当 $`\mathcal D>K`$ 时权重至多 $`e^{-K/2}`$。其余路径给出 (11)。若早段也直接把 (12) 的余项对全长求和，这一步不再有保证。

### 4.2 正向构造的实现价

支撑于 $`A_x=0`$ 的解析 $`p_\theta`$ 及其极限 $`p_0`$ 给出一个可调杆。置 $`u_0=p_0 K_x/e`$（分子意为 $`\sum p_0(x)K_x`$），由 (8) 得 $`0\le u_0=O(\theta)`$。对 $`u_0\le u\le1+L`$ 取

$$
 P_u=p_0+\frac{u-u_0}{1-u_0}(p_\theta-p_0),
        \qquad T_u=P_u V .
$$

这是支撑于上述等号行的概率律：$`p_0`$ 的正分量只变 $`O(L\theta)`$，零分量则不会变负。它满足 $`P_u K_x=ue`$，且

$$
       T_u-q=(u-1)\left(\frac{\theta Qg}{2\rho}+O(\theta^2)\right),
 \qquad sD(T_u\Vert q)=\tfrac12 e(u-1)^2(1+O(\theta(1+L))).        \tag{14}
$$

第一式用 $`p_0V=Q+O(\theta^2)`$。在 $`V`$ 实验中若每块首根据本枝历史取 $`u`$，用 $`P_u`$ 在块内逐次独立抽输入，则该块的输出条件独立同分布 $`T_u`$。记实际执行过的块的
$`\mathcal D'=\sum h(u-1)^2/2`$。除去 $`V`$ 下 $`o(n^{-2})`$ 的概率，凡停止时 $`\mathcal D'\le K`$，都有

$$
       \left|s\sum_{\rm used}\log(T_u(Y_i)/q(Y_i))
                          -\mathcal D'\right|\le\epsilon/8.         \tag{15}
$$

事实上逐个增量的振幅至多 $`O(\theta^2|u-1|)`$，在下一块会超过预算时预先停下用于估计的和，振幅平方和至多 $`O(\theta K)`$。由 (14) 和有界鞅差界即得。停止在块端，$`u`$ 和预算测试在块首已知。

## 5. 变时钟的比较

### 5.1 去掉指数再展开

写 $`a=u-1`$。在 $`V`$ 实验中一块的 $`B`$ 增量是 $`h(1+a)+M`$，这里在块内暂用 $`M`$ 表示居中和而不是消息总数，后文会规定其条件矩。用 $`D=hD_t(a)`$（上界）或 $`D=ha^2/2`$（构造）表示该步代价。将位置置于随时间移动的坐标上：

$$
               (t,y)\longmapsto(t-h,y+\Delta),\qquad
               \Delta=M+ha-D .
$$

比较值要乘折扣 $`e^{-D}`$。第一次 $`y\ge3t/2`$ 就停止比较，若未发生则在 $`t=\tau`$ 结束。定义

$$
 \begin{split}
    F(u)&=\frac{\Gamma(2/3,(2/3)^{3/2}(-u)^{3/2})}{\Gamma(2/3)}
                                            \quad(u\le0),\\
    F(u)&=1+F'(0)u\quad (u\ge0),\\
    J(t,y)&=\exp(t-y)\,F((y-3t/2)/t^{1/3}).
 \end{split}                                                       \tag{16}
$$

$`\Gamma(\nu,x)=\int_x^\infty e^{-b} b^{\nu-1}\,db`$。$`\Gamma`$ 的形状参数使 $`F'`$ 在负半轴上恰是常数乘 $`\exp(-(2/3)^{3/2}(-u)^{3/2})`$，而无额外幂因子。越界时用直线延拓是为保留二阶光滑。对 $`y\le3t/2`$，直接微分得

$$
 \begin{split}
 J_t&=J_{yy}+\sup_{a\ge-1}
       \{a(J_y+J_{yy})-a^2(J+J_y)/2\},\\
 a_*&=(J_y+J_{yy})/(J+J_y)=\sqrt{1-2y/(3t)}-1,\quad J+J_y>0 .
 \end{split}                                                       \tag{17}
$$

$`J(t,0)=e^t\Gamma(2/3,t)/\Gamma(2/3)\sim t^{-1/3}/\Gamma(2/3)`$。前面的指数不仅给出这项归一化，还使主要贡献附近的空间变化尺度成为 $`\sqrt t`$，因此早期可以一次跨过很长的块。

以下给出展开时所用的界。称 $`|y|\le Z^{12}\sqrt t`$ 为中区。对 $`t\ge\tau`$ 全部 $`y`$ 有 $`J\ll1+t^{-1/3}`$，在 $`|y|\ge Z^{12}\sqrt t/2`$ 时甚至 $`J\ll e^{-c_3 Z^6}`$。确实在边界下方令
$`u=t(1-2y/(3t))^{3/2}`$，则 $`e^u\Gamma(2/3,u)\ll (1+u)^{-1/3}`$，且
$`t-y-u\le-c_4\min(y^2/t,|y|)`$，由凸性和零处二阶展开得到。上方用 $`t-y\le-y/3`$ 以及
$`t^{-1/3}(y-3t/2)e^{-(y-3t/2)}`$。以下全轴至多用 $`J\ll Z^4`$。

中区的点取为展开点、$`y\le3t/2`$。对
$`|b|/\sqrt t\le Z^{-400},\ 0<h/t\le Z^{-400}`$，若 $`\tau\le t-h`$，有

$$
 \begin{split}
  &\frac{\sqrt t|J_y|+t|J_{yy}|+t|J_t|}{J}\le Z^{150},
       \qquad (J+J_y)/J\ge Z^{-150},\\
  &J(t-h,y+b)=J-hJ_t+bJ_y+b^2 J_{yy}/2\\
  &\hspace{16mm}
    +O\!\left(JZ^{150}\left[
         (h/t)^2+(h/t)|b|/\sqrt t+(|b|/\sqrt t)^{5/2}\right]\right).
 \end{split}                                                       \tag{18}
$$

给出细节以说明这些松的幂次对长时段仍一致。在 $`t\ge Z^{28}`$ 时 $`|y|/t\le Z^{-2}`$。写 $`J=e^{t-y-u}R_0(u)`$，其中
$`R_0(u)=\Gamma(2/3)^{-1}\int_0^\infty e^{-v}(u+v)^{-1/3}\,dv`$，
$`|R_0^{(j)}|\ll_j u^{-j}R_0`$。在小邻域中 $`u\asymp t`$。对 $`t-y-u`$ 求一至三阶导数，每次空间导数乘 $`\sqrt t`$、时间导数乘 $`t`$ 后，大小均为 $`O(Z^{24})`$：写为 $`t`$ 乘一个在零处有二重零点的 $`y/t`$ 的解析函数即可；特别地 $`\partial_y(t-y-u)=O(|y|/t)`$。故至三阶的相对导数经同样缩放为 $`O(Z^{72})`$，邻域内函数值可比，且 $`J_y/J=o(1)`$。

在 $`t< Z^{28}`$ 时令 $`v=(y-3t/2)/t^{1/3}`$，有 $`|v|\ll Z^{19}`$，其缩放后至三阶导数也为 $`O(Z^{19})`$。在负半轴 $`F'/F\asymp1+\sqrt{|v|}`$，由上述积分式直接得到。$`F''`$ 为 $`F'`$ 乘常数和 $`\sqrt{(-v)_+}`$。因此在此邻域内 $`F`$ 值可比（$`v`$ 的变化为 $`O(Z^{19-400})`$），$`|F'|/F\ll Z^{10}`$，$`|F''|/F\ll Z^{20}`$，两点的 $`F''`$ 之差除以当前 $`F`$ 至多 $`O(Z^{30}|\Delta v|^{1/2})`$。指数因子的缩放后对数导数为 $`O(Z^{28})`$。乘积法则给出所需的前两阶界和缩放后 $`J_{yy}`$ 的空间半阶 Hölder 界，均可取 $`Z^{150}`$；下界用 $`(J+J_y)/J=t^{-1/3}F'/F`$。先作空间二阶展开，再对新位置展开时间并用混合导数换回旧位置，得到 (18)。

### 5.2 一步不等式

在每个未停块用下列假设，$`\mathbb E_0`$ 为给定块首的条件期望：

$$
 \begin{gathered}
    -1\le a\le L,\qquad \sqrt h\,|a|\le Z^2,\qquad
    \mathbb E_0 M=0,\quad
    \mathbb E_0 M^2=2h\mathbb E_0(1+a)+O(\theta h(1+L)),\\
    \Pr_0\{|M|\ge z\}\le
          2\exp\{-c_5 z^2/(h(1+L)+\theta z)\}\quad(z>0).
 \end{gathered}                                                     \tag{19}
$$

控制量 $`a`$ 未必在块首已知。出现条件均值而非给定 $`a`$ 后的均值很重要。对上界有

$$
 \mathbb E_0[e^{-D}J(t-h,y+\Delta)]
       \le (1+Z^{-2}\eta)J(t,y)+O(e^{-c_6 Z^4}).                   \tag{20}
$$

对下界，中区取 $`1+a=\max(u_0,1+a_*)`$，区外取 $`a=0`$，用 $`D=ha^2/2`$，则 (20) 有系数为 $`1-Z^{-2}\eta`$ 的反向式。中区内由 $`|a_*|\le2|y|/(3t)`$（分母 $`1+\sqrt{1-2y/(3t)}\ge1`$）得 $`|a_*|\le Z^{19}`$，$`\sqrt h|a_*|\ll Z^{12}\sqrt\eta`$。早段 $`|a_*|=O(Z^{-2})`$，故下截只在末段起效。

验证 (20)。由 (19)，$`|M|>Z^{40}\sqrt h`$ 只付 $`O(e^{-c Z^5})`$ 的概率，包括标准化至 $`M/\sqrt h`$ 后的前四阶尾矩，因 $`h\gg Z^{-3012}`$。又

$$
 D\le ha^2/2,\qquad D\ge b ha^2/2,\qquad
 \frac{|ha-D|}{\sqrt t}\ll Z^{60}\sqrt{\eta D}.
$$

第二个界用 $`a\in[-1,L]`$；末式在 $`a=0`$ 时也成立。故除掉尾部 $`|\Delta|/\sqrt t\le Z^{70}\sqrt\eta`$；中区外直接用前述绝对尾界。中区内先将 (18) 代入**不含折扣**的项，再把减去的 $`(1-e^{-D})J(t-h,y+\Delta)`$ 的函数值换成 $`J`$。记 $`U=J_y+J_{yy}`$，则条件期望减 $`J`$ 为

$$
 \mathbb E_0\!\left[
     h(-J_t+J_{yy}+aU)-D J_y-(1-e^{-D})J\right]+\mathcal R
$$

其中

$$
  |\mathcal R|\le
     JZ^{400}\big(\eta^{5/4}+\eta\mathbb E_0\sqrt D+
             \sqrt\eta\,\mathbb E_0(1-e^{-D})\big)
                     +O(e^{-c Z^4}).                              \tag{21}
$$

确实跨项 $`M(ha-D)`$ 和漂移平方除以 $`t`$ 后分别至多常数乘 $`Z^{100}\eta\sqrt D`$ 和 $`Z^{120}\eta D`$，而 $`D\le Z^4`$；交叉项并**未**取作零。(18) 里的 $`5/2`$ 次项给出 $`Z^{175}\eta^{5/4}`$，再付导数界仍小于所写预算。折扣项只用一步的相对变化，(19) 方差误差贡献 $`O(JZ^{150}\theta\eta(1+L))`$。删去尾部后恢复完整条件矩，只增加所写绝对误差。

将 (21) 的两项期望放进方括号内逐点处理。若 $`D>\eta^{1/4}`$，则 $`t\gg\eta^{-3/4}/L^2`$。此时 $`|DJ_y|/J\le DZ^{150}/\sqrt t`$，$`|haU|/J\ll Z^{150}\sqrt{\eta D}`$（此处 $`t>1`$），连同 $`O(Z^{150}\eta)`$ 及 (21) 都被 $`1-e^{-D}\gg\min(1,D)`$ 吸收。若 $`D\le\eta^{1/4}`$，可将 $`1-e^{-D}`$ 换为 $`D`$，误差至多 $`D^2/2`$。又
$`Z^{400}\eta\sqrt D\le Z^{-600}D+Z^{1400}\eta^2`$。
因此除 $`o(Z^{-2}\eta)J`$ 和绝对尾差外，只须估计

$$
              h(-J_t+J_{yy}+aU)-(1-Z^{-400})D(J+J_y).
$$

这里用了 (18) 的下界，所以 $`Z^{-600}J D`$ 等可被吸收。按 (17)，即使用截断的价格，最大化也只相当于用 $`a_*/(1-Z^{-400})`$ 考察价格的凸共轭：末段负端可能低于 $`-1`$，此时 $`a\ge-1`$ 范围内价格仍为纯二次；早段该点在 $`[-b,L]`$ 内。上界比零多至多
$`O(Z^{-400}h(J+J_y)a_*^2)=o(Z^{-2}\eta)J`$。
为见最后一项，$`t a_*^2\le Z^{24}`$，且 $`(J+J_y)/J\le 1+Z^{150}/\sqrt t`$。下界控制有 $`D\ll\eta Z^{24}`$；(17) 取等因下截至多损失 $`O(h(J+J_y)u_0^2)`$，只在 $`t< Z^{28}`$ 时出现，故 (21) 和二次替换误差也都够用。这证 (20)。

令 $`\nu`$ 为上述停止处，$`(t_\nu,y_\nu)`$ 为停止状态，$`\mathcal B_\nu`$ 为已走各步 $`D`$ 之和。初始 $`t=w+\tau`$，$`y=y_0=O(\epsilon)`$。因 $`J_{\rm count}\ll Z/\eta`$，迭代 (20) 后得

$$
       \mathbb E_V[e^{-\mathcal B_\nu} J(t_\nu,y_\nu)]
                  \le (1+o(1))\, w^{-1/3}/\Gamma(2/3),             \tag{22}
$$

下界策略有相应反向式。这里可在冻结后保持值不变，所有误差系数相乘为 $`1+o(1)`$；绝对尾差累加后仍为 $`o(w^{-1/3})`$，因为 $`w=O(n)`$。初值用 (16) 的积分式、$`w\to\infty`$ 与 $`y_0=o(1)`$ 即得。

## 6. 将任一反馈码放到比较函数之下

在 $`V`$ 的实验中考虑任意给定的码，按时间揭露真消息及输出。$`K_{X_i}`$ 在该输出前可知。上界不能先在 $`\mathcal D\le K`$ 上条件化。我们只在辅助计分中改动以下两处，不改真实输入或输出。

**上截与补足。** 每块累计 $`K_{X_i}`$，若加入下一项将超过
$`h(1+\min(L,Z^2/\sqrt h))`$，从该项起在本块不再累计，也将对应 $`B_{X_i}`$ 从辅助和中拿掉。设留下的 $`K`$ 之和为 $`k`$。若 $`k<h\max(0,1-Z^2/\sqrt h)`$，在块末补上差额 $`f`$，并给辅助 $`B`$ 补上一个条件独立的正态变量，均值 $`f`$、方差 $`2f`$；否则 $`f=0`$。取 $`1+a=(k+f)/h`$，以辅助 $`B`$ 的本块增量减 $`k+f`$ 为 $`M`$，按 $`D=hD_t(a)`$ 计价。

于是 (19) 在**全部路径**上成立。(8) 给出二阶条件矩，因为上截的决策均在该次输出前，补足亦在新正态变量抽样前决定。尾界只须对每个绝对值至多 $`C_5\theta`$ 的鞅差 $`U_i`$ 用

$$
      \mathbb E_{i-1}e^{vU_i}
           \le \exp(C_6 v^2\mathbb E_{i-1}U_i^2),
                     \qquad |v|\le c_7/\theta .
$$

这是有界区间上指数函数的二阶展开；补的中心正态量也满足此界。迭代带方差补偿的指数矩，再用总方差上界 $`O(h(1+L))`$ 优化 $`v`$ 即可。这也证明在可预见方差和至多指定预算的事件上使用相同尾估计的版本，可在超过预算前停下。

**与实际分数比较。** 若 $`\mathcal D\le K`$，则每块负偏或未达 $`L`$ 的正偏都满足 $`h a_0^2\le2K/b`$。$`a_0>L`$ 时，$`hL^2\le 2K`$。故 $`Z^2/\sqrt h`$ 这个截口在这些路径上不会触发；真正截走项的块必有 $`a_0>L`$。上截后在这种块里 $`k\ge h(1+L)-O(\theta^2)>h`$，因为 $`h\gg Z^{-3012}`$，所以所有块都无须补足。累计的截后价格不大于截前价格，且被截走的 $`K_{X_i}`$ 总和至多

$$
         \sum_{a_0>L} h a_0+O(J_{\rm count}\theta^2)
                         \le 2K/L+O(J_{\rm count}\theta^2).
$$

用 (8) 和刚证的鞅差估计，在 $`\mathcal D\le K`$ 上除去 $`V`$ 概率 $`o(n^{-2})`$ 的例外，所有块端的实际累计 $`B`$ 和辅助累计 $`\widetilde B`$ 之差均至多 $`\epsilon/4`$（绝对值）。这里用方差预算 $`O(K/L+J_{\rm count}\theta^2)`$，对块端取并。在 (11) 的期望中这些例外只花 $`o(w^{-1/3})`$，因被保留路径的 $`e^{-X}`$ 有常数上界。

以 $`y_0=\tau+\epsilon`$ 开始，(20) 的过程在停前及停止点有

$$
          y-t=\widetilde B-w-\mathcal B+\epsilon ,
$$

其中 $`\mathcal B`$ 是截至当时的截后价格。对 (11) 中非例外的路径，若一直未过线，最终 $`y-t\ge\epsilon/2>\tau/2`$，矛盾。因此必在某一块端达到 $`y_\nu\ge3t_\nu/2`$。在此块端还有
$`|B_{\le\nu}-\widetilde B_{\le\nu}|\le\epsilon/4`$。
这两项都是当时就能检验的事件。从真实成功路径扩到满足这两个块端条件的路径，丢掉其余限制。利用 $`e^{-B}`$ 为 $`V`$ 下的非负鞅（外加独立随机性无碍），可将 (11) 里的权重换为 $`e^{w-B_{\le\nu}}`$。在所保留的事件上，

$$
 e^{w-B_{\le\nu}}
       \le e^{2\epsilon}\,e^{-\mathcal B_\nu}J(t_\nu,y_\nu)
$$

因为 (16) 的 $`F`$ 在非负侧不小于一。用 (22) 即得 (3) 的上界。

## 7. 真分数上的构造与删码

下界从 $`y_0=\tau-\epsilon`$ 开始，每块按 (20) 下界策略取 $`u=1+a`$，用 §4.2 的 $`P_u`$ 抽输入。以 $`B`$ 的块增量减 $`hu`$ 为 $`M`$，按 $`D=ha^2/2`$ 计价。在真消息的随机树与 $`V`$ 联合实验中，给定块首历史，块内 $`(X_i,Y_i)`$ 独立同分布。因 (8)，每步方差为 $`2ue(1+O(\theta))`$；多出的行间方差至多 $`O(\theta^2 ue)`$，这是用 $`\max K_x=O(\theta^2)`$。中心增量绝对值为 $`O(\theta)`$，故 (19) 成立。执行直到越界或到末块，此时

$$
             y_\nu-t_\nu=B_{\le\nu}-w-\mathcal B_\nu-\epsilon .
                                                                    \tag{23}
$$

若尚有符号未用，之后按 $`p_0`$ 抽它们，继续传满 $`n`$ 步。

**读出被赋予正权重的事件。** 在 (22) 的下界期望中可去掉以下各项，总损失 $`o(w^{-1/3})`$：

* $`\mathcal B_\nu>K`$，或 (15) 在此预算内失效。用 $`J\ll Z^4`$ 即可。
* 越界且 $`t_\nu>Z^{28}`$。在越界侧 $`J\le e^{-t_\nu/2}(1+C t_\nu^{-1/3})`$，由直线延拓和指数因子可见。
* 未越界且 $`y_\nu-t_\nu<-\epsilon/2`$。此时 $`t_\nu=\tau`$，(16) 给 $`J\ll\exp(-c_8(\epsilon/\tau^{1/3})^{3/2})`$。对更大的负距离仍成立，因 $`-(y_\nu-t_\nu)`$ 的线性增益被 $`(t_\nu-y_\nu)^{3/2}/\sqrt\tau`$ 控制。
* 任何已走块有 $`|M|>Z^{40}\sqrt h`$。按 (19) 取并。

把保留下来的事件记作 $`\mathcal G`$。越界块的过冲满足
$`0\le y_\nu-3t_\nu/2\le |\Delta|+3h/2=o(\tau^{1/3})`$，因为此时旧时间至多 $`2Z^{28}`$，而 §5.2 的步长界成立。故在 $`\mathcal G`$ 上 (16) 的 $`F\le1+o(1)`$，未越界时也成立。由 (22)–(23) 得

$$
  \Pr_W(\mathcal G)=
   \mathbb E_V[e^{-B_{\le\nu}};\mathcal G]
          \ \ge\ (1-o(1))\frac{e^{-w}}{\Gamma(2/3)w^{1/3}}.         \tag{24}
$$

换测度只到已执行块的末端。这里的概率包含随机树；但 $`\mathcal G`$ 仅用真枝截至此处的资料定义。并且 (23) 给 $`\mathcal G`$ 上 $`B_{\le\nu}\ge w`$，故对**每一棵已经固定的树**都有 $`\Pr_W(\mathcal G)\le e^{-w}`$。

**译码。** 为每个消息独立抽一棵树；每个节点按该枝历史规定的输入律重新独立抽样。未停止的块用得分增量 $`\log(V_x(y)/T_u(y))`$，停止后用 $`\log(W_x(y)/Q(y))`$，后者在真枝上恒为 $`C`$。每个固定输出串上，任一竞争树的累计得分的指数对抽树均值为一，因为给定各祖先每步的乘子均值为一。若碰到不可能的转移，乘积置零，后来节点仍可任取所规定的输入律。

设已执行 $`m`$ 个符号。由 (6)–(7)，真消息总得分至少 $`nR+l`$ 等价于

$$
 B_{\le\nu}-w\ \ge\
    s\sum_{i\le m}\log(T_{u_i}(Y_i)/q(Y_i))
            +(n-m)s(c-C)+sl .
$$

在 $`\mathcal G`$ 上右侧至多 $`\mathcal B_\nu+\epsilon/8+t_\nu/2+o(\epsilon)`$，因为 (15) 成立，$`s(c-C)/e=1/2+O(\theta)`$，未用时间是 $`t_\nu-\tau`$。若越界，(23) 立即给出该不等式；若未越界，则 $`t_\nu=\tau`$，(23) 及 $`y_\nu-t_\nu\ge-\epsilon/2`$ 也足够。

先用 $`n^3M`$ 棵树，按总得分列前 $`d`$ 项，平手顺序固定。给定真树和输出且 $`\mathcal G`$ 发生，至少 $`d`$ 个竞争者达到真得分的概率至多 $`n^3 e^{-l}`$。这项按**相对**损失扣除。固定使各消息的“$`\mathcal G`$ 且成功”平均概率至少为 (24) 右侧同精度的树族。每个消息的该项不超过 $`e^{-w}`$，所以至少常数乘 $`1/(n w^{1/3})`$ 比例的消息有该项不低于总平均的 $`1-1/n`$ 倍：只须按这个门槛将平均拆成两项。因 $`w=O(n)`$，足以保留 $`M`$ 个。删去竞争者不会使任何保留项受损，故得到最小成功的相同下界。这就完成 (3)。

## 8. 量级的来源

无反馈的检验在倾斜后的单个和上读一个固定宽度小区间；典型码字下该和的标准差渐近为 $`\sqrt{2w}`$。有反馈时，读数变成一条可逐段调节的轨道。解析中心的导数在 (7) 中消去了沿这条轨道长期积累的一阶漂移误差，终点附近才换回普通对数比。取掉共同的指数后，(17) 把可调节的偏差和它付出的二次价格配在一起，留下 $`w^{-1/3}`$ 而不是 $`w^{-1/2}`$。这个差别不改变容量，也不改变这里的强逆指数；它改变的是仍能成功的消息比例相对于那个指数有多大。
