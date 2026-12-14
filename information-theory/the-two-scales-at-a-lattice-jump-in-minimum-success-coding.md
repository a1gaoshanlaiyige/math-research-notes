# 格点跳跃的两种尺度：典型相位与最坏相位
## The two scales at a lattice jump in minimum-success coding

*纸面候选证明，未经外审或机器形式化，不主张优先权。*

**Abstract.** For disjoint-support channels approaching uniform rows, suppose the differences of log row sizes form a lattice. The high-rate ratio of worst-message success to its truncation bound has a phase-dependent crossover in the tilted chi-squared parameter V. At zero, its logarithm changes on scale $`\sqrt V`$ in every finite phase norm, but on the strictly larger scale $`\sqrt{(2-\beta)V\log(1/V)}`$ in the uniform norm. Both signs attain the latter equivalent, at two fixed phases. Here an approximation theorem of Mahler on rational powers enters the coding problem. At infinity the relative deficit is exponentially small with a traveling periodic coefficient. We prove it cannot be constant for *any* span, by finding an exact corner in a continuous covering problem.

**例子。** 第一个输入只会给一个输出，第二个输入会给另外两个输出，概率为 $`(1-u_n)/2,(1+u_n)/2`$。这里格距是 $`\log 2`$。把信道用 n 次，消息数远高于 $`2^n`$，允许多条消息用同一串。从 $`u_n=0`$ 起，稍改一下第二行，某些相位会提高最坏消息的相对成功率，另一些相位反而会降低它。即使只取名单长一，这两种相位都能实现。到了大参数端，相对亏损虽已很小，但把其主尺度除去，还会看见一个不停移动的折角。

下面的两个极限要分开。先给出长度 n 的码值逼近哪族函数；然后在这族函数上求精确小端和大端。仅第一项含 n，其误差不作任意阶控制。

## 1. 码、相位与结果

不同输入 i 的输出支撑 $`S_i`$ 非空且互不相交，均固定有限。令 $`s_i=|S_i|`$、$`m=\sum_i s_i`$。假设
$$
     \langle\log s_i-\log s_j:i,j\rangle_{\mathbb Z}=h\mathbb Z,
      \qquad h>0,\qquad r=e^h .                                    \tag{1}
$$
故行长不全相同，且 r 是大于一的有理数。对数均为自然对数。给定 n，重复独立使用同一张表 n 次：
$$
    W_n(y\mid i)=(1+u_{iy,n})/s_i\quad(y\in S_i),\qquad
    \sum_{y\in S_i}u_{iy,n}=0,\qquad \max_{iy}|u_{iy,n}|\to0 .
$$
无反馈、无输入约束。给 M 条消息各指定一个输入串，允许重名；每个输出串指定至多 d 条不同消息，$`1\le d\le M`$。编码与译码都确定。取最差消息正确入列的概率，再对码最大化，得 $`P_n`$。置 $`N_n=M/d`$，用 $`a_n(Y)`$ 表示各位列最大值之积，定义截断上界
$$
       \sum_{|Y|=n}\min(1,a_n(Y)/\widehat P_n)=N_n .
$$
每条消息要达到一个正门槛，就要占用至少一单位这种截断量，所以 $`P_n\le\widehat P_n`$。在以下假设下充分大的 n 有唯一正根。

取行长给出的倾斜律
$$
   \pi_\beta(y)=s_i^{-\beta}/\sum_j s_j^{1-\beta}\quad(y\in S_i),
       \qquad \rho_i=\pi_\beta(S_i).
$$
假设 $`n^{-1}\log N_n\to R\in(H(\pi_1),\log m)`$，其中 H 是熵。令 $`\beta,\beta_n\in(0,1)`$ 分别使熵为 R 和 $`n^{-1}\log N_n`$。其唯一性来自熵导数等于 $`-\beta`$ 乘行长对数方差。以下 $`\rho`$ 不带 n 时用 $`\beta`$，而 $`\mu_n,\sigma_n`$ 是在 $`\pi_{\beta_n}`$ 下 $`\log s_i`$ 的均值和标准差。置
$$
 \begin{split}
 V_n&=n\sum_i\rho_i\frac1{s_i}\sum_{y\in S_i}u_{iy,n}^2,\qquad
 x_n=n\mu_n+\frac{\log(\sigma_n\sqrt{2\pi n})}{\beta_n},\\
 s_n&=n\log s_1-x_n\pmod h .
 \end{split}                                                       \tag{2}
$$
$`S_1`$ 可为任一支撑。以下 s 为实数相位，与带下标的行长用上下文区别。用同一记号 $`s_n`$ 仅指 (2) 的相位。

**定理 1（格相窗）。** 有仅依赖 $`\beta,h`$ 的连续函数
$$
      G:[0,\infty]\times(\mathbb R/h\mathbb Z)\longrightarrow(0,1],
      \qquad P_n/\widehat P_n=G(V_n,s_n)+o(1).                       \tag{3}
$$
一切相位 $`G(\infty,s)=1`$，一切 $`0<V<\infty`$ 有 $`G(V,s)<1`$。$`G(0,s)`$ 在某相位等于一当且仅当 r 是整数。任一指定相位都能用 $`d=1`$ 和 $`\log M=nR+O(1)`$ 实现到 $`o(1)`$。

以下固定 $`\beta,h`$，记
$$
  L_V(s)=\log G(V,s)-\log G(0,s),\qquad
                 a_V=\sqrt{(2-\beta)V\log(1/V)} .
$$

**定理 2（小参数端）。** 在每个有限 $`1\le p<\infty`$ 的相位 $`L^p`$ 中，$`L_V/\sqrt V`$ 收敛到同一个函数，并几乎处处收敛；该极限在正测度集上为正，在另一个正测度集上为负。公式见 (14)。但
$$
   \max_s L_V(s)\sim a_V,\qquad
          \min_s L_V(s)\sim -a_V                  \qquad(V\downarrow0).
                                                                    \tag{4}
$$
两个等价式各有一个与 V 无关的相位取到同样的主项。若 r 为整数，下降的那个相位可以从相对值一出发。

**定理 3（大参数端）。** 当 $`V\to\infty`$，对 s 一致有
$$
  1-G(V,s)=V^{-3/2}e^{-(1+\beta)^2V/2}
    \left[\mathcal C\left(s+\left(1+\frac\beta2\right)V+
                 \frac1\beta\log\frac1{\beta(1-\beta)}\right)+o(1)\right].
                                                                    \tag{5}
$$
$`\mathcal C`$ 为严格正、连续的 h 周期函数。它不可能是常数，甚至在 $`1+\frac12\log2`$ 模 h 处左右导数不等。这对每个 h 成立。它的一周期均值就是非格窗中相应的常数。

本文使用 [W · The width of a jump in minimum-success coding](the-width-of-a-jump-in-minimum-success-coding.md) 中的连续覆盖、局部估计和轻件损失引理。该文的信道定理假设非格；下面分别说明所用工具与这里必须改动的步骤。

## 2. 从连续覆盖定义相位函数

设 $`\nu`$ 是正半轴上的概率律。写 $`K(\nu,t)`$ 为可装的组质量上确界：一个组是有限有序列，和至少 t，以非负测度给不同组分配质量，所有位置的边缘总和不得超过 $`\nu`$。各个位置分别计费，可以重复取值。另置
$$
      U(\nu,t)=\int\min(1,p/t)\,d\nu(p),\qquad
      \nu_V=\operatorname{law}\big(\exp(\sqrt V Z-V/2)\big),
                    \qquad Z\sim N(0,1).
$$
[W, §2] 给出 $`K\le U`$、资源全变差稳定性、重件单用和有限清单的弱逼近。后一个结论的确切含义是：若物件数趋于无穷，经验律弱收敛且门槛收敛，在极限 K 对门槛连续时，真实互不重用组数的最优值除以物件数、以及经验律的 K 都收敛到该 K。连续点之外仍可用略高的极限门槛下界、及原极限门槛上界。以同样方式可比较随参数弱收敛的律。

定义
$$
 \begin{split}
 B_V(y)&=h\sum_{k\in\mathbb Z} e^{\beta kh} K(\nu_V,e^{y+kh}),\\
 A_V(y)&=h\sum_{k\in\mathbb Z} e^{\beta kh} U(\nu_V,e^{y+kh}),\\
 b_V(s)&=\sup\{y:B_V(y)\ge e^{-\beta s}\},\qquad
 c_V(s)=\sup\{y:A_V(y)\ge e^{-\beta s}\}.
 \end{split}                                                       \tag{6}
$$
两级数的 K、U 均界于 $`\min(1,e^{-y-kh})`$ 之下，故在 y 紧段上尾项一致可控。函数 A、B 随 y 平移 h 同乘 $`e^{-\beta h}`$，反函数随 s 平移 h 也平移 h。取
$$
                         G(V,s)=\exp(b_V(s)-c_V(s)).                 \tag{7}
$$

对 $`V>0`$，K 关于门槛连续，因为缩放资源在全变差下连续；它还严格下降。给 $`0<t<t'`$，在 $`t'`$ 的任一方案中，凡含 $`p\ge t'`$ 的组先用重件单独替换。另看 $`[t,(t+t')/2]`$ 中的物件。改用 t 时，每个碰到这个小段的轻件组都可从段中取一件单用，余件之和至少 $`(t'-t)/2`$。余件按 [W, (6)] 用等值组，因每件小于 $`t'`$，单位物件对组量的贡献至少 $`p/(2t')`$。若原组有 l 个该段物件，余件还至少值 $`(l-1)t`$。故增益下界是正常数乘以用到的该段质量；未用到的该段也可单用。取上确界即证。

$`A_V`$ 总是连续严格下降。$`V=0`$ 时，K 为 $`1/\lceil t\rceil`$，B 左连续，有右极限。在任意 y 紧段和 $`0<\delta<1`$ 上，
$$
            B_0(y+)-B_0(y+\delta)\ge c\delta^{2-\beta}.              \tag{8}
$$
选 k 使 $`3/\delta\le e^{y+kh}<3r/\delta`$，该项的两个整数分母至少差二，故已够。特别 $`B_0`$ 也严格下降。由正性、平移律和尾界，两种反函数都有穷。由 [W, (7)]，当 $`V'\to V<\infty`$，在极限 B 的连续点有逐点收敛。只须在反函数值的两边选连续点，用严格下降夹逼，就得 $`b_V(s)`$ 对 $`(V,s)`$ 联合连续，A 同理。这一步也覆盖需求恰是跳跃上端或下端时。

若 $`V>0`$，每个门槛都严格有 $`K<U`$。事实上归一到门槛一后，轻件密度 f 在零处趋零、在一的左极限严格正；给所有轻件改价为 $`\max(\eta,\min(1-\eta,p))`$ 仍能盖住每组，因为有超出 $`1-\eta`$ 的轻件时至少还有一件。与原总分相比可扣掉
$$
                     \int_0^\eta(\eta-p)[f(1-p)-f(p)]\,dp>0
$$
（$`\eta`$ 充分小）。重件另计。这证明 (7) 严格小于一。

若 $`V=0`$，在 $`y=c_0(s)`$ 处有 $`G(0,s)=1`$ 当且仅当 $`B_0(y)=A_0(y)`$，因左连续。也即每个大于一的 $`e^{y+kh}`$ 都是整数。若成立，相邻两项相除并考察所有后续幂的分母，知 r 为整数；反之取 $`y=0`$ 即可。

## 3. 真码，包括趋慢的发散窗

记输入串 X 的专属输出个数为 $`D_X=\prod_{i\text{ 沿 }X}s_i`$，$`J_X=\log D_X`$，把每条专属输出的实际概率乘 $`D_X`$，记所得物件的经验律为 $`\nu_X`$。给定成功门槛 P，一方面使用 X 的消息数至多为 $`dD_X K(\nu_X,D_X P)`$，把每条消息的成功集合视为权重 $`1/(dD_X)`$ 的组即可。另一方面互不重用的每个合格组可供 d 条消息复用。不同 X 的物件互不干扰。

**有界参数。** 沿子列令 $`V_n\to V<\infty`$、$`s_n\to s`$（取有界代表）。记 $`z_X=J_X-x_n\in s_n+h\mathbb Z`$，$`\rho_n`$ 为 $`\pi_{\beta_n}`$ 的输入边缘。仍有 [W, (9)]
$$
      D_X/N_n=\sigma_n\sqrt{2\pi n}\,e^{\beta_n z_X}\rho_n^n(X).
$$
对每个固定 k，
$$
      \sigma_n\sqrt{2\pi n}\ \Pr_{\rho_n^n}\{z_X=s_n+kh\}\ \to h,
                                                                    \tag{9}
$$
左边对所有 k 一致有界。将 $`\log s_i-\log s_1`$ 除以 h 后在 $`[-\pi,\pi]`$ 作整点反演即可：由 (1)，除零以外的极限特征函数的模均严格小于一，零附近按二阶展开取高斯主项。所需中心位移为 $`O(\log n)`$。对任意目标点取绝对值积分还给出一致上界。

与 [W, §3] 一样，把输入频率限定到离 $`\rho_n`$ 至多 $`n^{-1/4}`$，所失概率 $`O(e^{-c\sqrt n})`$。这时 $`\nu_X\Rightarrow\nu_V`$ 一致：独立均匀抽专属输出，归一物件的对数均值趋于 $`-V/2`$，方差趋于 V，最大单步增量趋零，均因各输入极限质量为正和 $`\log(1+u)`$ 的二阶展开而成立。取 $`P=e^{y-s_n-x_n}`$。固定 k 的 $`D_X`$ 指数大；若 y 是 $`B_V`$ 的连续点，所有单项 K 对应的门槛也都是连续点。用 (9) 与 §2 的弱逼近，得到
$$
       \frac{1}{N_n}\sum_X D_X K(\nu_X,D_XP)
                              \longrightarrow e^{\beta s} B_V(y).
$$
换成各 X 真实互不重用组数之和除以 $`N_n`$ 有同一极限。以 U 代 K 则用 A。两端尾可统一截去，因为物件均值为一，$`\beta_n`$ 在 $`(0,1)`$ 紧段，且 (9) 有一致上界。选反函数点两侧的连续点，按本节开头的夹逼得到
$$
     x_n+\log P_n\to b_V(s)-s,\qquad
     x_n+\log\widehat P_n\to c_V(s)-s .
$$
对相位的可实现性，暂令 $`\log N_n`$ 为连续变量。熵导数为 $`-\beta_n\sigma_n^2`$，均值导数为 $`-\sigma_n^2`$，故 $`x_n`$ 对 $`\log N_n`$ 的导数在距 $`nR`$ 有界的区间上一致趋于 $`1/\beta`$。选足够宽的固定区间，调好相位后把消息数取整即可。

**$`V_n\to\infty`$。** 关键是此时单字母的最大扰动仍可趋于零，无需 $`V_n`$ 比 $`\log n`$ 大。取真实列最大值的倾斜律
$$
      \pi'_n(y)\propto a_n(y)^{\beta'_n},\qquad
             H(\pi'_n)=\log N_n/n,\qquad \beta'_n\to\beta.
$$
在此律下考察单字母 $`J=-\log a_n(y)`$ 的特征函数 $`\phi_n(t)`$。我们证明长 n 和的**非格**局部估计 [W, (10)] 仍有效，尽管极限律为格型。即任意固定有界区间移到离均值 $`O(\log n)`$ 的位置，概率乘和的标准差及 $`\sqrt{2\pi}`$ 趋于区间长度，任意单位窗还有一致上界。

在固定频带内，远离 $`2\pi\mathbb Z/h`$ 的紧集及零点邻域都按通常证明处理。每个非零共振点 $`\omega`$ 的小邻域内，取分属不同行长的两个固定字母，其 J 差 $`\Delta_n\to\Delta\ne0`$。置 $`\omega_n=\omega\Delta/\Delta_n`$。由两个独立字母 $`J,J'`$ 有
$$
  1-|\phi_n(t)|^2=E[1-\cos(t(J-J'))]
          \ \ge\ c_\omega\big[(t-\omega_n)^2+V_n/n\big].           \tag{10}
$$
第一项只用选中的一对，第二项用所有同行对：倾斜下各字母概率一致正，$`|t|`$ 有正下界，同行 J 差趋零且与 u 差的绝对值可比。同行平方差之和与 (2) 的均方可比。故在这个邻域，$`|\phi_n|^n`$ 积分至多为 $`C n^{-1/2}e^{-cV_n}`$。这正好比零频主尺度小；用半数项时也有单位窗上界。先反演紧频光滑测试，再由单位窗估计作逼近，详见 [W, §3]。

这就补齐了 [W, §4] 对原非格条件的唯一使用。为说明没有另一个格点条件，回顾余下步骤。以真实倾斜的均值、标准差和斜率重算 (2) 的中心 $`x'`$。无条件局部式给出
$`\widehat P_n e^{x'}\to[\beta(1-\beta)]^{-1/\beta}`$。按真实倾斜的输入边缘限制频率到 $`n^{-1/4}`$ 内；给定这样的 X，和的条件方差 $`\asymp V_n`$，中心化单步最大值趋于零。故在固定频段上条件特征函数积的模至多为 $`\exp(-c V_n t^2)`$，不剩共振点。再限条件均值距 $`x'`$ 至多 $`D\sqrt{V_n}`$，便可逐个 X 用 [W, (12)] 的条件局部式。所失归一量是 $`O(D^{-2})+o(1)`$：异常的条件中心化和至少有一半段偏大，以二次矩控制这半段，再以**无条件**单位窗上界控制另半段，即 [W, (13)]。熵差 $`R-H(\rho)=\sum_i\rho_i\log s_i>0`$ 保证各所留类的物件数指数大。按略低于截断上界的门槛归一，各类的紧段物件密度在除去类常数后正比于 $`p^{-1-\beta}`$。重件单用，轻件以 [W, 引理 3] 的递减密度配对，再稍降门槛、截尾分箱取整。使 D 足够大可达到任意固定小于一的相对值。所以 $`P_n/\widehat P_n\to1`$。

函数在无穷远的连续性将在 §7 证明。任取子列再取收敛子列，即得 (3) 的全列结论。

## 4. 每个有限相位范数下的速度

先看 B 的反函数。置 $`b_j^*=1/[j(j+1)]`$。$`B_0(y)`$ 是离散测度
$$
      \mathcal M=\sum_{j\ge1,\ k\in\mathbb Z}
            h r^{\beta k} b_j^*\,\delta_{\log j-kh}                  \tag{11}
$$
在 $`[y,\infty)`$ 上的质量。因为 $`K(\nu_0,t)=\sum_{j\ge1}b_j^*{\bf1}_{t\le j}`$。对任一原子位置 y，只要需求满足
$$
                      B_0(y+)<e^{-\beta s}<B_0(y),
$$
就有 $`b_0(s)=y`$。这些开段称为平台。它们覆盖几乎处处：对需求坐标取任意两条 B 值作为端点，中间所有跳长之和恰为总长，由 (11) 即知；转回 s 不影响零测性。

令 $`m_j(z)`$ 为 $`\mathbb R^j`$ 上非负测度的最大质量，各个边缘不超过标准正态律，且坐标均值至少 z，见 [W, §6]。写 $`\Phi`$ 为标准正态分布函数。则
$$
 \begin{gathered}
  m_1(z)=1-\Phi(z),\qquad
  m_j(z)=1\ \ (j\ge2,\ z\le0),\\
      1-\Phi(z)\le m_j(z)\le e^{-z^2/2}\qquad(z>0).
 \end{gathered}
$$
第一行第二式取正多边形各个方向的正态投影，和为零；上界对坐标组平均使用指数凸性。例如 $`m_2(z)=2(1-\Phi(z))`$ 对 $`z\ge0`$ 成立：每组至少一个坐标不低于 z；把 $`z+x`$ 的正态尾密度配给 $`z-x`$ 再对称化，因后者密度更大而可行。

这些函数连续，并在值小于一处严格下降。最优测度可由紧性取得。平移全部坐标后把超出正态边缘的部分依次删去，损失至多为 j 倍正态平移的全变差范数，故连续。若 $`0<\alpha=m_j(z)<1`$，可把最优测度对称化，并将各边缘单调抬到正态最高 $`\alpha`$ 份：这是因每个原边缘的尾量至多为 $`\alpha`$ 与正态尾量之小者，故可按分位数抬升。对 $`\alpha'>\alpha`$ 略大，将该归一尾律按分位数改成最高 $`\alpha'`$ 份的归一律，最后将组的总量放大到 $`\alpha'`$。单个坐标下降量一致趋零。事实上正态尾的负对数在两种尾律的共同支撑半轴及其间的所有点上，导数有统一正下界：导数是密度除以尾概率，正半轴远处至少为自变量，有限段用连续性。两分位点的负对数尾量只差 $`\log(\alpha'/\alpha)`$。故稍降 z 就能严格增加质量。

[W, (16)–(17) 及其后反向装法] 因而给出对每个 j、z
$$
   K(\nu_V,j e^{\sqrt V z})\ \longrightarrow\
                        \frac1{j+1}+b_j^*m_j(z).                    \tag{12}
$$
简言之，少于 j 件的组需动用罕有的过大物件，恰 j 件的组所用物件比例上限由一阶对数展开给出，余者每件至多贡献 $`1/(j+1)`$。反向按稍高的 z 先放 j 件组，余者除去 $`o(1)`$ 可按同值装 $`j+1`$ 件组。

在上述开平台上定义 $`Z(s)`$ 为方程
$$
  e^{-\beta s}=B_0(y+)+
          \sum_{j,k:\,\log j-kh=y}h r^{\beta k} b_j^* m_j(Z(s))       \tag{13}
$$
的解。解存在唯一：右端连续，覆盖整段，离开上端后严格下降。对 $`B_V(y+\sqrt V z)`$ 用 (12) 和非整数点处的连续性，几何尾一致可截，所得极限恰为 (13) 的右侧换成 z。反函数夹逼给出 $`(b_V(s)-b_0(s))/\sqrt V\to Z(s)`$。而若 $`c_0(s)`$ 不在 $`h\mathbb Z`$，则 $`c_V(s)-c_0(s)=o(\sqrt V)`$：在邻域内每档 U 与原值的差来自跨越对数固定距离的正态尾，单件均值仍为一。具体地在 $`y+kh>0`$ 时误差至多为 $`e^{-y-kh}E[L{\bf1}_{L>e^{y+kh}}]`$，其中 $`L=e^{\sqrt V Z_0-V/2}`$，$`Z_0`$ 为标准正态；另一侧至多为 $`\Pr(L<e^{y+kh})`$。乘上格权后可求和，误差指数小，A 的原斜率绝对值在紧段内有正下界。这样有
$$
                L_V(s)/\sqrt V\longrightarrow Z(s)
                    \quad\text{几乎处处}.                           \tag{14}
$$
在 $`y=0`$ 的平台上含有 $`j=1`$ 的正权项，(13) 给正负 z 各一段正测度相位。

**可积性。** 在紧段上一致有 $`|c_V-c_0|\le C\sqrt V`$。由
$`A_V(y)=E A_0(y-\log L)`$ 及 A 的分段导数界（在各紧段有界，在左尾按 $`e^{-\beta y}`$ 增长）立即可见，反函数用上述下斜率。对 B 需多一步。用 $`U_-`$ 和 $`U_+`$ 表示下列随机位移：
$$
         U_-=\sqrt V Z_0-V/2,\qquad U_+=\sqrt V\max(1,D),
          \qquad \Pr(D\ge x)=e^{-x^2/2}\quad(x\ge0).
$$
对 $`0<V\le1`$ 有
$$
            E B_0(y-U_-)\le B_V(y)\le E B_0(y-U_+).                 \tag{15}
$$
左边用等值装组；右边将长度 l 的组逐件计作 $`\sum_{j\ge l}b_j^*`$。能用于至多 j 件组成的组的物件质量，若 $`x=y+kh-\log j\ge\sqrt V`$，至多为 $`e^{-x^2/(2V)}`$：把各组均值下界 $`e^x`$ 取 $`x/V`$ 次幂，应用 Jensen 及对数正态矩；否则只用一。正是 (15) 的右边。

两侧都是把 (11) 的各个原子按位移移动后的尾函数。在任意固定紧需求段上，任一侧的广义反函数与原反函数的差的 p 次积分均为 $`O_p(V^{p/2})`$。给出证明以处理原测度总量无穷的问题。选紧区间 $`[l,b]`$ 的内部包住原反函数和两侧反函数所需的坐标；这对充分小 V 可行，例如从 (15) 两侧在 $`B_0`$ 的连续点收敛可见。对每个原子 t 和移动后位置 $`t+U`$ 都截在该区间，将两者同为 l 的配对删去。所余配对测度有限，因质量至多
$`E B_0(l-|U|)\le C E e^{\beta|U|}`$。所需需求段上两边的降序分位点仍是原有的两个反函数值，且这一配对的 p 次距离积分至多
$$
                     E |U|^p B_0(l-|U|)=O_p(V^{p/2}).
$$
同序配对的代价只会更低：对 $`a\le b',c\le d'`$ 有
$`|a-c|^p+|b'-d'|^p\le|a-d'|^p+|b'-c|^p`$，先对有限格逐个消去交错，再以格宽趋零逼近两边及其分位点即可。由 (15) 的夹逼和 $`e^{-\beta s}`$ 在一周期上的导数界，$`(b_V-b_0)/\sqrt V`$ 在所有有限相位范数内一致有界。对给定 p 再用较高阶矩，(14) 也就给出 $`L^p`$ 收敛。

## 5. 为什么统一范数多出根号对数？

写 $`\alpha=2-\beta`$，$`\delta=a_V`$，以下 $`V\downarrow0`$。先有
$$
         B_0(y+\delta)-O(V^{\alpha/2})
               \le B_V(y)\le B_0(y-\delta)+O(V^{\alpha/2}),           \tag{16}
$$
在 y 紧段上一致。用 (15)：左侧损失只来自 $`U_-<-\delta`$，其概率 $`O(V^{\alpha/2})`$，可乘上 $`B_0(y+\delta)`$。右侧额外量至多
$`C E[e^{\beta U_+}{\bf1}_{U_+>\delta}]=O(V^{\alpha/2})`$，由所给尾式积分即得。两边均可**先删掉某一指定的原子再比较**，意思是 (15) 的相应移位尾和原尾中都不计该项，其余项估计不变。这里不需要将 $`B_V`$ 分解成各长度分别最优的和。

取 $`y_0=b_0(s)`$，需求在 $`[B_0(y_0+),B_0(y_0)]`$ 内。由 (8)，若在 $`y_0\pm\delta`$ 之外多走 $`C\sqrt V`$，C 足够大，(16) 就能判定需求的两侧。故
$$
                    |b_V-b_0|\le\delta+O(\sqrt V)
$$
在一个全周期内一致成立。以下证明两侧都尖锐。

**算术步骤。** 对每个 $`\epsilon>0`$，当 $`z\downarrow0`$，
$$
  0\le B_0(-z)-B_0(0),\quad 0\le B_0(0+)-B_0(z),
  \qquad\text{两者均为 } O_\epsilon(z^{\alpha-\epsilon}).              \tag{17}
$$
这里只需看 $`k\ge0`$。对整数 r，当 $`zr^k`$ 充分小时两种变化都为零：左边包括门槛恰为整数的一项，右边先跳再作差。若 r 非整数，用 [Mahler, *On the fractional parts of the powers of a rational number (II)*, 1957, p. 122, Theorem 2](https://carmamaths.org/resources/mahler/docs/135.pdf#page=1)：对既约的 $`r=u/v,\ u>v\ge2`$ 和任意固定 $`\eta>0`$，除有限多个正整数 k 外，$`r^k`$ 距最近整数至少 $`e^{-\eta k}`$。有限多个正 k 的非整数也有各自正间隙。因此对两种 r，除去 k 为零的本身跳跃后，可能有变化的 k 必有
$$
          k\ge\frac{\log(1/z)-O_\eta(1)}{h+\eta}.
$$
每项变动乘权后至多为 $`C(zr^{-(1-\beta)k}+r^{-\alpha k})`$，用两个向上取整分母相减即可。求几何和，再按 $`\epsilon`$ 取充分小的 $`\eta`$，即证 (17)。对非整数 r 不要求有效的起始指标。

令
$$
        s_-=-\beta^{-1}\log B_0(0),\qquad
        s_+=-\beta^{-1}\log B_0(0+).
$$
两者均有 $`b_0=0`$。它们恰为同一平台的两端，$`0<s_+-s_-<h`$。固定 $`0<\tau<1`$，取 $`z=(1-\tau)\delta`$。在 (16) 中把 $`(j,k)=(1,0)`$ 的质量 $`h/2`$ 分开。对 $`y=-z`$ 的上界，这一项在 $`B_0(-z-\delta)`$ 中全计，但在 $`B_V`$ 的逐项上界里恰按 $`\Pr(U_-\ge -z)`$ 计，因为长度一没有装法选择。对 $`y=z`$ 的下界，这一项在 $`B_0(z+\delta)`$ 中不计，在等值装法里却可按 $`\Pr(U_-\ge z)`$ 计。因此
$$
 \begin{split}
 B_V(-z)&\le B_0(-z-\delta)+O(V^{\alpha/2})
                               -(h/2)\Pr(U_-<-z),\\
 B_V(z)&\ge B_0(z+\delta)-O(V^{\alpha/2})
                               +(h/2)\Pr(U_-\ge z).
 \end{split}                                                       \tag{18}
$$
两正态小尾都是 $`V^{\alpha(1-\tau)^2/2+o(1)}`$，例如积分一个距尾起点倒数量级的短段即有相应下界。选 $`\epsilon<\alpha(1-(1-\tau)^2)`$，它们都压过 (17) 在 $`z+\delta`$ 的误差和 (18) 的余项。于是 $`B_V(-z)<B_0(0)`$ 而 $`B_V(z)>B_0(0+)`$。让 $`\tau\downarrow0`$，便得
$$
       b_V(s_-)-b_0(s_-)\sim-\delta,\qquad
       b_V(s_+)-b_0(s_+)\sim\delta .
$$
A 的反函数一致只动 $`O(\sqrt V)`$，所以得 (4)。若 r 是整数，$`B_0(0)=A_0(0)`$，起点确为一。

## 6. 大参数所需的一个精确折角

在 $`(0,1)`$ 上给定非负可积密度 f。以下 K 的定义仍按原式，用有限资源而不必归一。回顾 [W, §7] 的轻件损失
$$
 \begin{split}
 D(f)&=\int_0^1 p f(p)\,dp-K(f(p)\,dp,1),\\
 s'&=-\log p,\qquad H_u(p)=us'-(s')^2/2,\qquad f_{u,V}=\exp(H_u/V),\\
 d(u)&=\lim_{V\to\infty} V D(f_{u,V})>0 .
 \end{split}                                                       \tag{19}
$$
[W, 引理 4] 给出这个极限，且在 $`V\ge1`$ 时
$$
 V D(f_{u,V})\le
  \begin{cases}
    C(1+|u|),& u\le1,\\
    C(1+u)^3 e^{-2u+u^2/(2V)},&u>1 .
  \end{cases}                                                      \tag{20}
$$
D 为凸、正齐次、二倍 $`L^1`$-Lipschitz 的泛函，在常密度一处为零。d 是 D 的凸 Lipschitz 延拓在该点沿 $`H_u`$ 的方向导数，所以为 u 的凸函数，且在紧段上 (19) 的收敛一致。后一条也可直接看：$`V\partial_u f_{u,V}=s'f_{u,V}`$ 在 u 紧段上受 $`C s'`$ 控制，故左端等度连续。

**引理 4（折角）。** 令 $`u_*=1+\tfrac12\log2`$。则
$$
  d(u)=3/8-u/4\quad(u\le u_*),\qquad
  d'_+(u_*)-d'_-(u_*)\ge\frac{\log2}{6}.                            \tag{21}
$$

**证明。** 任何合格组至少两件，故 D 至少为 $`\int(p-1/2)f`$，代 $`f_{u,V}`$ 乘 V 取极限给出 $`3/8-u/4`$ 的下界。为判断何时能全用两件组，考察
$$
 \begin{split}
 w(p)&=H_u(1-p)-H_u(p)\\
 &=\log\frac{1-p}{p}\left(\frac12\log\frac1{p(1-p)}-u\right)
                      \qquad(0<p<1/2),\\
 \int_0^{1/2}w(p)\,dp&=(\log2)(u_*-u).
 \end{split}
$$
最后一式由 $`\int_0^a -\log p\,dp=a(1-\log a)`$ 和 $`\int_0^a(\log p)^2dp=a(2-2\log a+(\log a)^2)`$ 得到。固定 $`u<u_*`$。当 V 足够大，$`f_{u,V}(1-p)-f_{u,V}(p)`$ 在半段积分为正，因乘 V 后在 $`L^1`$ 中趋于 w。而它的符号与 w 相同，从左到右至多由正变负一次。因此在每一个前缀 $`(0,x)`$ 上积分均非负。

这足够给所有半以下物件 p 匹配一件至少为 $`1-p`$ 的物件。确实，将大半物件反射到左半边后，其每个起始段的质量不小于待配质量，按从左到右的同质量分位数配即可。余下大半物件彼此配完。故 D 等于刚才的线性下界。取极限，再用连续性补 $`u=u_*`$。

另给 $`p<1/2`$ 的物件价格 $`1/3`$，其余价格 $`2/3`$。两件合格组至少有一件在后半，三件以上也必被覆盖。这就给出另一条下界
$$
   D(f)\ge\int_0^1(p-1/2)f(p)\,dp
                -\tfrac16\int_0^{1/2}(f(1-p)-f(p))\,dp .
$$
以 $`f_{u,V}`$ 代入取极限，右边在 $`u_*`$ 与原直线相接，斜率高出 $`(\log2)/6`$。凸性给出结论。

## 7. 周期系数为什么一定在移动？

设 $`A_*=[\beta(1-\beta)]^{-1}`$、$`E_V=\exp(-\beta(1-\beta)V/2)`$。先把截断上界平滑。函数 $`\chi(y)=e^{\beta y} A_0(y)`$ 是有界 h 周期函数，均值为 $`A_*`$，由求和后展开一个周期的积分即知。故
$$
 \begin{split}
       e^{\beta y} A_V(y)/E_V
       &=E\,\chi\big(y-(\beta-\tfrac12)V-\sqrt V Z\big)
              = A_*+O(e^{-2\pi^2 V/h^2}),\\
       c_V(s)&=s+\beta^{-1}\log A_*-(1-\beta)V/2
                                      +O(e^{-2\pi^2 V/h^2}).
 \end{split}                                                       \tag{22}
$$
首个等号是按物件大小的 $`\beta`$ 次幂作正态换测，误差由圆上高斯卷积的傅里叶级数直接得出，第一行对 y 的导数也有同阶误差。以下不能把这个误差直接加到相对损失上，因为它可能比待求的项更大。

将门槛 $`e^{x}`$ 吸收进物件单位，轻件 $`p\in(0,1)`$ 的密度为
$$
       (2\pi V)^{-1/2}\exp\big(-(x+V/2)^2/(2V)\big) f_{x+3V/2,V}(p).
$$
重件在 K 和 U 中可同样单用。依据 D 的正齐次性，逐格令 $`x=y+kh`$、$`u=x+3V/2`$，有恒等式
$$
 \begin{split}
   \frac{e^{\beta y}(A_V(y)-B_V(y))}{E_V}
   ={}&\frac{h\, e^{-(1+\beta)^2V/2}}{\sqrt{2\pi V}}
     \sum_{u\in y+3V/2+h\mathbb Z}
       e^{(1+\beta)u-u^2/(2V)}D(f_{u,V}).
 \end{split}                                                       \tag{23}
$$
由 (20)，和式乘 V 后的两尾对每个平移格一致可截去，正尾有多项式乘 $`e^{-(1-\beta)u}`$，负尾有多项式乘 $`e^{(1+\beta)u}`$。用 (19) 的局部一致性可将整项 $`V e^{-u^2/(2V)}D(f_{u,V})`$ 换成 $`d(u)`$，求和后的误差为一致的 $`o(1)`$（保留权 $`e^{(1+\beta)u}`$）。

取 $`y=b_V(s)`$。此时 B 连续且恰等于 $`e^{-\beta s}`$。式 (23) 和 (22) 先给出 $`b_V-c_V=o(1)`$ 一致成立。再用
$$
    \log A_V(b_V)-\log A_V(c_V)
       =\log\left(1+\frac{A_V(b_V)-B_V(b_V)}{B_V(b_V)}\right).
$$
左边是 $`(\beta+o(1))(c_V-b_V)`$，用的正是 (22) 的**导数**。右边以 (23) 的主项除以 $`A_*`$ 即得一阶；因为相对差趋零，且 $`e^{\beta b_V}B_V(b_V)/E_V\to A_*`$。后面的周期和连续，可用 (22) 代入其相位。于是得到 (5)，其中
$$
      \mathcal C(v)=\frac{(1-\beta)h}{\sqrt{2\pi}}
              \sum_{k\in\mathbb Z} e^{(1+\beta)(v+kh)}d(v+kh).
                                                                    \tag{24}
$$
正性与连续性已由 (19)–(20) 保证。均值由展开积分恰为 [W, (21)]。

最后除去正常数并乘 $`e^{-(1+\beta)v}`$，(24) 就是凸函数的正项和，有限故仍凸。把 k 为零的这一项单列，余下整和也凸。由 (21)，其余项的左右导数差不可能抵消该项的严格折角。再乘回光滑正因子仍保留折角。这证明定理 3，亦补齐 (3) 的无穷端。
