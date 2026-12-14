# 只改动一行：最小成功率的跳跃有多宽？
## The width of a jump in minimum-success coding

*纸面候选证明。未经外部评审或机器形式化，不作优先权判断。*

**Abstract.** For deterministic list coding without feedback we resolve a discontinuity of the high-rate worst-message success probability by varying the channel with the blocklength. The rows have disjoint supports and approach the uniform laws on them. In the nonlattice case the relative value at the truncation bound has a universal crossover, parametrized by one tilted average of the row chi-squared distances times the blocklength. It is strictly increasing, with a square-root departure from its initial value and an exponentially small but positive deficit at the other end. Both endpoint equivalents have strictly positive constants, defined by one-dimensional covering problems. The large-parameter exponent comes from a tilted region where the *light-item density* is nearly uniform, not from the most likely input type alone.

**三行例。** 给三个输入分别分配 1、2、3 个输出，不同输入的输出互不重叠。前两行各自均匀，第三行用
$$
           ((1-u)/3,\ 1/3,\ (1+u)/3).
$$
接收者看见输出，当然知道用了哪个输入。可是在消息数远多于输入串数时，同一输入串要服务许多消息，输出概率能不能切得合适仍然成问题。

让名单长度为一，取 $`M_n=\lfloor(11/2)^n\rfloor`$。以下定理说明：若 $`u=u_n\to0`$，初始的常数亏损恰好在 $`u_n`$ 约为 $`n^{-1/2}`$ 时改变。比这小得多，亏损不变；比这大得多，亏损趋零。临界窗内即使多用一些这种不均匀性，极限也会严格改善。

## 1. 信道和两个结论

固定有限输入表 $`\mathcal X`$；输出表由非空、不相交的集合 $`S_i,\ i\in\mathcal X`$ 组成，$`s_i=|S_i|`$，$`m=\sum_i s_i`$。假设
$$
             \langle \log s_i-\log s_j:i,j\in\mathcal X\rangle_{\mathbb Z}
                      \quad\text{在实轴稠密}.                        \tag{1}
$$
所有对数自然。第 n 个信道是固定长 n 内重复独立使用的同一张表
$$
     W_n(y\mid i)=(1+u_{iy,n})/s_i\quad(y\in S_i),\qquad
     \sum_{y\in S_i}u_{iy,n}=0,\quad \max_{i,y}|u_{iy,n}|\to0 .
$$
支撑外为零。无输入约束、无反馈。给 M 条消息各指定一条输入串，允许重名。为每条输出串指定至多 d 个不同消息的名单，$`1\le d\le M`$。两侧确定。把每个消息正确入列的概率取最小，再对码取最大，记为 $`P_n`$。

写 $`a_n(y)=\max_i W_n(y\mid i)`$，串上的 $`a_n(Y)`$ 指逐位乘积。设
$$
 \begin{gathered}
  N_n=M/d,\qquad n^{-1}\log N_n\longrightarrow R,\qquad
                 H(q)<R<\log m,\\
  q(y)=1/(|\mathcal X|s_i)\ \ (y\in S_i),\qquad
        \sum_{|Y|=n}\min(1,a_n(Y)/\widehat P_n)=N_n .
 \end{gathered}                                                     \tag{2}
$$
充分大时根唯一，且 $`P_n\le\widehat P_n`$，因为达到门槛的每条消息至少需要一单位截断量。设
$$
 \pi_\beta(y)=s_i^{-\beta}/\sum_j s_j^{1-\beta}\ \ (y\in S_i),
 \quad H(\pi_\beta)=R,\quad
 \rho_i=\pi_\beta(S_i),\qquad
 V_n=n\sum_i \rho_i\,s_i^{-1}\sum_{y\in S_i}u_{iy,n}^2 .               \tag{3}
$$
$`\beta\in(0,1)`$ 唯一；熵导数为 $`-\beta`$ 乘 $`\log s_i`$ 的方差。$`V_n`$ 是用 $`\rho`$ 加权的各行相对原均匀律的卡方距离乘 n。在开头例中 $`H(q)=\log3+(\log6)/3<\log(11/2)`$，$`V_n=2n\rho_3 u_n^2/3`$。

**定理 1（交叉律）。** 有只依赖 $`\beta`$ 的连续严格递增函数 $`G_\beta:[0,\infty]\to(0,1]`$，使
$$
      \frac{P_n}{\widehat P_n}=G_\beta(V_n)+o(1),\qquad
     G_\beta(0)^\beta=(1-\beta)\sum_{j=1}^\infty
                         \frac{j^\beta}{j(j+1)},\qquad G_\beta(\infty)=1.
                                                                    \tag{4}
$$
特别地，$`G_\beta(0)<1`$，名单无论多长都用同一函数。本式允许 $`V_n`$ 无极限，不要求 $`u_{iy,n}`$ 沿固定方向趋零。

**定理 2（窗的两端）。** 对固定 $`0<\beta<1`$，存在有限严格正的 $`c_\beta,C_\beta`$，使
$$
 \begin{split}
    G_\beta(V)-G_\beta(0)&\sim c_\beta\sqrt V &&(V\downarrow0),\\
    1-G_\beta(V)&\sim
        C_\beta V^{-3/2}\exp\left(-\tfrac12(1+\beta)^2 V\right)
                                          &&(V\to\infty).
 \end{split}                                                       \tag{5}
$$
常数见 (15)、(21)。这是**极限函数**的两个等价式，不是说可把任意移动的 $`V_n`$ 代入 (5) 后仍对真码的差额保持相对精度。

固定信道的取满判据可比较 [When the truncation bound is sharp above entropy](when-the-truncation-bound-is-sharp-above-entropy.md)，尤其其 §6 的分层配对。这里需处理趋于零的对数差和不同步的两个极限，下文独立给出所需论证。

## 2. 连续物件的覆盖

取正半轴上的有限 Borel 测度 $`\mu`$。一组是有限有序列 $`(p_1,\ldots,p_j)`$，条目为正，总和至少 t。用一族非负测度分别给每种长度的这些组分配质量，全部坐标边缘测度加起来不超过 $`\mu`$；记组总质量的上确界为 $`K(\mu,t)`$。组内数值允许重复，但每个条目都要单独收费。写
$$
       U(\mu,t)=\int\min(1,p/t)\,d\mu(p).
$$
有下列规则：

1. $`K\le U`$。K 对资源非降、正齐次、超可加；门槛增大则不增。资源改动对 K 的影响至多为差的全变差范数。后一点可把各条目按公有部分所占的密度随机保留，丢弃任何损失条目的组；总丢量至多为被移除的边缘质量。
2. 所有 $`p\ge t`$ 的条目可单独使用。它们对 K 的贡献恰好为其质量，再加上限制到 $`p<t`$ 后的 K。事实上任何接触大条目的组都至多收一份，而不接触者可保留。
3. 每次把 $`\lceil t/p\rceil`$ 条同样大小的物件合为一组，给出
$$
      K(\mu,t)\ge\int\frac{d\mu(p)}{\lceil t/p\rceil}.
                                                                    \tag{6}
$$

**有限清单的逼近。** 若 D 个物件的经验概率律 $`\mu_D`$ 随 $`D\to\infty`$ 弱收敛到 $`\mu`$，$`t_D\to t>0`$，则
$$
 K(\mu,t+)\le\liminf \frac{\#\text{最多互不重用的合格组}}D
       \le\limsup K(\mu_D,t_D)\le K(\mu,t).                          \tag{7}
$$
中间的组要求总和至少 $`t_D`$，不允许重复使用同一物件。证明上界时先舍去长度超过 J 的组，损失不超过 $`1/J`$。各固定长度的组测度由边缘控制而紧，取弱极限，门槛闭约束与资源上界保留。证明下界时先用稍高门槛，舍去长组和接触某个紧集之外的组；在紧集上按 $`\mu`$ 零质量的分点细分，把每格大小压到下端，仍留严格余量。将各有限模式的权重先统一乘以 $`1-\epsilon`$，再乘 D 向下取整。各正质量格有足够物件，零质量格不用，故可逐一填入。放掉全部小损失即证。相同上界证明和下界的分格论证也适用于一般弱收敛概率律，只求 K 时不用整数化。

令 $`Z\sim N(0,1)`$，
$$
     L_V=\exp(\sqrt V Z-V/2),\qquad
     \mu_V=\operatorname{law}(L_V),\qquad
     B_\beta(V)=\int_{\mathbb R}e^{\beta x} K(\mu_V,e^x)\,dx .
$$
$`V=0`$ 时即单位点质量。将 K 换成 U 的积分为
$$
   A_\beta(V)=\frac{\mathbb E L_V^\beta}{\beta(1-\beta)}
             =\frac{\exp(-\beta(1-\beta)V/2)}{\beta(1-\beta)} .
$$
两积分有限且正。定义
$$
             G_\beta(V)^\beta=B_\beta(V)/A_\beta(V).                 \tag{8}
$$
$`V>0`$ 时，改变 $`x`$ 等价于将密度在对数坐标中平移，故 K 连续；$`V=0`$ 时不连续点只可能是 $`e^x`$ 为正整数的点。由 (7) 与上界 $`\min(1,e^{-x})`$（指 K 和 U）作支配，(8) 对一切有限 V 连续。用
$$
 \frac1{\lceil t\rceil}=\sum_{j\ge1}\frac{{\bf1}_{t\le j}}{j(j+1)}
$$
代入 $`K(\mu_0,t)=1/\lceil t\rceil`$ 即得 (4) 在零点的值；它严格低于一，因为在一以上的非整数门槛处严格低于 U。

## 3. 有限参数窗内的真码

先在 $`V_n\to V<\infty`$ 的子列上工作。每个输入串 X 有一组专属输出，总数为 $`D_X=\prod_{i\text{ 沿 }X}s_i`$，记 $`J_X=\log D_X`$。这些集合互不相交，逐串的实际概率也是列最大值乘积。将每个专属输出的概率乘 $`D_X`$，以这 $`D_X`$ 个物件的经验律为 $`\mu_X`$。给定成功门槛 P：

* 任何码中使用 X 的消息数不超过 $`dD_X K(\mu_X,D_XP)`$。对每条使用 X 的消息，用其成功的全部串作组，权重取 $`1/(dD_X)`$ 即可。
* 反过来，若在各个 X 处找到不用重复物件的组，总组数至少 $`N_n`$，则每组供 d 条消息重用，最后一组可少用，就有真码。

令 $`\beta_n`$ 由**原**行长的倾斜律解 $`H(\pi_{\beta_n})=n^{-1}\log N_n`$。下标 n 的 $`\rho,\mu,\sigma`$ 在本节分别表示其输入边缘、$`\log s_i`$ 的均值、标准差，$`\mu_X`$ 仍表示经验律。置
$$
    x_n=n\mu_n+\frac{\log(\sigma_n\sqrt{2\pi n})}{\beta_n},
       \qquad z_X=J_X-x_n,\qquad
   \frac{D_X}{N_n}=\sigma_n\sqrt{2\pi n}\,e^{\beta_n z_X}\rho_n^n(X).
                                                                    \tag{9}
$$
最后一式逐串成立。由 (1) 的非格条件，对固定有界区间 I，
$$
       \sigma_n\sqrt{2\pi n}\Pr_{\rho_n^n}(z_X\in I)
                                  \longrightarrow |I|.
                                                                    \tag{10}
$$
任意单位区间的左边一致有界。

为下节也能使用，给出局部估计的细节。对于每行由 n 个同分布独立有界项组成、单项律在固定数目的原子上收敛到非格律的三角阵，单项方差趋于正数。固定有界频段内，特征函数在离零紧集上一致小于一，在零邻域 n 项乘积以 $`\exp(-cnt^2)`$ 控制。傅里叶反演先用于光滑紧频支撑的测试函数，频率按和的标准差反向缩放，去中心后特征函数由三阶展开趋于高斯，故在离均值 $`O(\log n)`$ 的窗口得到 (10) 的测试函数形式。单位区间上界只需用平移的非负、紧频支撑且在单位区间内大于一的 Schwartz 函数作上界（将零附近不消失的实值频带函数放大、拉伸再平方）。由此能把光滑紧空间支撑测试函数的傅里叶变换作光滑截尾，再放掉截尾，因逆变换误差乘 $`1+x^2`$ 一致趋零。最后用两个光滑函数夹区间。半数项的和也有单位段上界。

将 X 的各输入频数比例限制在距 $`\rho_n`$ 至多 $`n^{-1/4}`$ 内，其余情形在 $`\rho_n^n`$ 下概率为 $`O(e^{-c\sqrt n})`$，例如逐个二项计数作指数估计。在所留串上
$$
                   \mu_X\ \Longrightarrow\ \mu_V
$$
一致成立，即任取这些串都有此极限。事实上，均匀独立选择 X 的专属输出后，物件的对数为各位 $`\log(1+u_{iy,n})`$ 之和。每位均值和方差分别为该行均方的 $`-1/2`$ 倍及一倍，误差都至多为均方乘 $`O(\max|u|)`$。每个 $`\rho_i`$ 正，故总均方趋于 V，中心化最大步长趋于零。用特征函数的二阶展开或方差趋零即可。

取 $`P=a e^{-x_n}`$，$`a>0`$ 固定。按 (9)–(10) 对各 X 求和，得到
$$
 \begin{split}
    \frac1{N_n}\sum_X D_X K(\mu_X,a e^{z_X})
                    &\longrightarrow a^{-\beta} B_\beta(V),\\
    \frac1{N_n}\sum_X D_X U(\mu_X,a e^{z_X})
                    &\longrightarrow a^{-\beta} A_\beta(V).
 \end{split}                                                        \tag{11}
$$
首行若将每个 $`D_X K`$ 换成最多的实际互不重用组数也有相同极限。说明细节：两端尾由单位段估计和 $`\min(1,a^{-1}e^{-z_X})`$ 一致控制。固定紧段上 $`D_X`$ 指数大；当 V 为零，先删掉有限多个跳点的任意小邻域，所删归一量由 (10) 可任意小。在剩余紧段上 (7) 沿任意收敛参数列均成立且两界相同，故有一致逼近。用 (10) 积分后将变量平移 $`\log a`$ 即得。第二行的 U 也就是 (2) 中的总量除以 $`N_n`$。

让两行极限分别略大、略小于一，利用本节开头的两条夹逼，分别得 $`e^{x_n}P_n\to B_\beta(V)^{1/\beta}`$ 和 $`e^{x_n}\widehat P_n\to A_\beta(V)^{1/\beta}`$。这证明了 (4) 的有限参数部分。

## 4. 参数发散时还能取满

现在 $`V_n\to\infty`$，但仍有 $`V_n=o(n)`$。这时改用**真实**的列最大值倾斜。记
$$
      \pi'(y)\propto a_n(y)^{\beta'},\quad H(\pi')=n^{-1}\log N_n,
      \quad J=-\log a_n(Y),\quad
      x=n\mu'+\frac{\log(\sigma'\sqrt{2\pi n})}{\beta'},
$$
其中 $`\mu',\sigma'`$ 是单字母的均值和标准差。$`\beta'\to\beta`$。由 §3 的局部估计，$`J-x`$ 在 $`\pi'^n`$ 下仍满足 (10) 和端尾所需的单位段上界。逐串换测度
$$
              1=N_n\sigma'\sqrt{2\pi n}\,e^{\beta'(J-x)}\pi'^n(Y).
$$
因此 $`\widehat P_n e^x\to A_\beta(0)^{1/\beta}`$。下面证明对任意固定 $`0<a<A_\beta(0)^{1/\beta}`$ 可达到 $`a e^{-x}`$。

每个输出决定唯一的输入串 X。记倾斜后的输入边缘为 $`\rho'`$，给定 X 时 J 的均值、标准差为 $`m_X,v_X`$。限制 X 的各频率在距 $`\rho'`$ 至多 $`n^{-1/4}`$ 内，则
$$
   v_X^2\asymp V_n,\qquad N_n(\rho')^n(X)\ge e^{cn}
$$
对足够大的 n 成立。前者由各行的条件概率与均匀概率之比趋于一，以及 $`\log(1+u)`$ 的差与 u 差之比趋于一可见。后者由极限熵差 $`R-H(\rho)=\sum_i\rho_i\log s_i>0`$ 可见。

再限制 $`|x-m_X|\le K\sqrt{V_n}`$，K 暂为大常数。称所留串为好串。对每个好串和任意固定有界区间 I 有
$$
 \#\{Y\text{ 专属 X}:J-x\in I\}
   =D'_X\left(\int_I e^{\beta z}\,dz+o(1)\right),\quad
 D'_X=N_n\sigma'\sqrt{2\pi n}(\rho')^n(X)
                       \frac{\varphi((x-m_X)/v_X)}{v_X},             \tag{12}
$$
其中 $`\varphi`$ 为标准正态密度。误差对好串一致。确实，条件于 X 时的各独立步在中心化后最大绝对值 $`o(1)`$，故在任意固定频段上条件特征函数的模至多为 $`\exp(-c v_X^2 t^2)`$：对独立副本之差展开余弦即可。按 §3 作同样的紧频反演、单位段控制及夹逼，以 $`v_X`$ 为尺度，位移除 $`v_X`$ 有界，故局部主项是所示正态密度。该密度有依 K 的正下界；换测度即得 (12)。

好串有足够总量：
$$
       \sum_{X\text{ 好}} D'_X/N_n\ \ge\ 1-O(K^{-2})-o(1).           \tag{13}
$$
只须在 $`\pi'^n`$ 下考察 $`J-x\in[0,1]`$。异常频率的总概率仍指数小于 $`1/\sqrt n`$。若在窗口内且 $`|x-m_X|>K\sqrt{V_n}`$，将 $`J-m_X`$ 按位置分成独立两半，至少一半绝对值超过 $`K\sqrt{V_n}/3`$。每半方差 $`O(V_n)`$，故该半概率 $`O(K^{-2})`$。固定该半，另一半 J 仍须进入一个长度一的区间，概率 $`O(1/\sqrt n)`$。所以上述异常合计至多 $`O(1/(K^2\sqrt n))`$。结合无条件和有条件的局部式即得 (13)。这一步不要求各类有相同的条件均值。

给定好串，归一到目标 $`a'e^{-x}`$，其中 $`a<a'<A_\beta(0)^{1/\beta}`$。物件大小 $`p=e^{x-J}/a'`$。由 (12)，除以 $`D'_X`$ 后，任何固定正紧段上按区间计数的极限测度为
$$
                       (a')^{-\beta}p^{-1-\beta}\,dp.
$$
重件 $`p\ge1`$ 各单用；轻件 $`p<1`$ 的总分也能在允许门槛 $`a/a'`$ 下几乎全转为组数。说明这个装法，同时为下文记录一个通用事实。

**引理 3（递减密度配对）。** 在 $`(0,1)`$ 上有非增的非负密度 f，且 $`\int p f(p)\,dp<\infty`$。可以按测度连续分配有限组，每组总分恰为一，组量等于该总分积分。

**证明。** 先把位于 $`[1/2,1)`$ 的物件 p 与 $`1-p`$ 配对，后者密度足够。剩下 $`(0,1/2)`$ 上密度为 $`f(p)-f(1-p)`$，仍非增。第 j 轮在 $`(0,2^{-j})`$ 内按同样规则配成和为 $`2^{-j}`$ 的小组，每 $`2^j`$ 份这样的小组合成一组。连续分配允许把同一种小组的权重除以 $`2^j`$，组内重复 $`2^j`$ 次，正好消耗原边缘。每轮中待配上半段的质量有限，余下总分至多为原密度在更小的起始段上的总分，趋于零。端点零测可忽略。

将引理用于上述轻件极限。只取有限轮，再去掉碰到任意小下截点的组（所留组数有限测度，每组各项正），重件另去掉大上截点。把剩余紧段细分，每格以其下端计费，在每组条数有界时仍可保门槛 $`a/a'`$。将各有限模式的量乘 $`D'_X`$ 和略小于一的因子，再向下取整，由 (12) 可以在每个好串独立填入，且 $`D'_X`$ 一致指数大。所得每串组量除以 $`D'_X`$ 可任意接近
$$
        (a')^{-\beta}\left(\frac1\beta+\frac1{1-\beta}\right)>1.
$$
先取 K 足够大，再将各损失取得足够小，最后 n 充分大，(13) 就给出所需真码。这证明 $`V_n\to\infty`$ 时相对值趋一。函数在无穷处的连续性也会由 §8 独立给出。

## 5. 为什么每次增加方差都会严格改善？

若 $`V'=V+w,\ w>0`$，可把 $`L_{V'}`$ 写成两个独立因子 $`L_V L_w`$。所以对每个门槛 t，
$$
       K(\mu_{V'},t)\ge
                         \mathbb E K(\mu_V,t/L_w).                  \tag{14}
$$
即允许只在同一第二因子内装组。严格说来，把 $`\log L_w`$ 轴上的紧段细分，在每段取左端的近优方案，再按真因子伸缩各项并积分，门槛仍够。右端作为因子对数的函数单调，故可由这种阶梯任意逼近。对 U 有等号。

我们证明 (14) 严格。先把 t 吸收到物件的单位中，故门槛为一。给定第二因子后，物件在对数轴上是均值可调、方差 V 固定的正态，或 $`V=0`$ 时的单点；其均值在混合时有全实轴上正密度。重件始终单用，只比较轻件。

取充分小的 $`0<\epsilon<1/4`$。选一小段均值 A，使每个条件律都有正质量的轻件，且这些轻件中至少九成落在 $`[1-\epsilon,1)`$。若 $`V>0`$，取均值充分大即可：正态左尾中再向左移固定正距，尾概率比趋于零（直接比较平移后的密度）。若 $`V=0`$，取单点在该区间内部即可。另取不交的小段 B，使每个条件律的物件期望不超过 $`1/8`$，且在 $`[\epsilon,1)`$ 内的概率至少 $`3/4`$。例如取对数均值在 $`\tfrac12\log\epsilon`$ 附近，$`\epsilon`$ 足够小即有。

从 A 取全部轻件质量为 l 的一份混合，从 B 取**混合总质量** $`2l`$，l 足够小可成，允许按共同因子分割测度。分开装时，A 轻件每组至少两件，至多给 $`l/2`$；B 轻件按总分至多给 $`l/4`$。混装则可以给 A 中的每个近一轻件配一件 B 中大小至少 $`\epsilon`$ 的轻件，给出至少 $`0.9l`$。用两个限制测度的归一化乘积就能做这个配对。重件照用，余下混合仍按 (14) 的分段法。故严格不等。

将 (14) 在 $`t=e^x`$ 下乘 $`e^{\beta x}`$ 积分，得
$`B_\beta(V')>B_\beta(V)\mathbb E L_w^\beta`$，而 A 恰按右侧比例变化。这证明严格单调性，特别每个有限 V 都有 $`G_\beta(V)<1`$。

## 6. 小参数：每个整数门槛都有自己的窗口

记 $`\gamma_0`$ 为标准正态律。对 $`j\ge1`$ 定义 $`m_j(s)`$ 为 $`\mathbb R^j`$ 上非负测度的最大可能质量（或上确界），要求每个边缘不超过 $`\gamma_0`$，且
$$
                      (z_1+\cdots+z_j)/j\ge s
$$
几乎处处。可对称化，所以等价于只约束各边缘的平均。$`m_1(s)=1-\Phi(s)`$，其中 $`\Phi`$ 是标准正态分布函数。对 $`j\ge2`$ 及 $`s\le0`$，$`m_j(s)=1`$：取两个独立标准正态组成平面向量，投影到正 j 边形的各单位方向上，和为零；$`j=2`$ 时取反向即可。对 $`s>0`$ 有
$$
               1-\Phi(s)\le m_j(s)\le e^{-s^2/2}.
$$
下界取重复条目，上界把 $`\exp(s z)`$ 用 Jensen 不等式作用于组内均值。

置 $`b_j=1/[j(j+1)]`$。将证明
$$
         c_\beta=(1-\beta)G_\beta(0)^{1-\beta}
           \sum_{j\ge2} j^\beta b_j\int_0^\infty m_j(s)\,ds .        \tag{15}
$$
级数收敛且严格为正。值得注意的是第一档只平滑阶跃，积分的一阶贡献为零。

对 $`V>0`$，以 $`Q_{j,V}(x)`$ 记门槛 $`e^x`$ 下、物件律 $`\mu_V`$ 中可放进**长度至多 j** 的组的物件总质量上确界。对每个固定 j，在 $`m_j`$ 的每个连续点 s，
$$
          Q_{j,V}(\log j+\sqrt V s)\longrightarrow m_j(s).
                                                                    \tag{16}
$$
固定 j。任何长度小于 j 的组都要有一件比一大固定量（$`j=1`$ 则无此项），这部分用量为 $`o(1)`$。把长度 j 的组测度乘 j 后对称化，取回 Z 坐标，边缘均由 $`\gamma_0`$ 控制，故可取弱极限。紧集上
$$
 \frac1j\sum_i e^{\sqrt V z_i-V/2}\ge e^{\sqrt V s}
$$
在极限强制均值至少 s，给出上界。下界取均值至少 $`s+\epsilon`$ 的组，对称化后按 $`1/j`$ 缩放，Jensen 即保证充分小时可用，令 $`\epsilon\downarrow0`$。单调性使例外 s 至多可数。

任何方案中长度 l 的物件每件贡献 $`1/l=\sum_{j\ge l}b_j`$，这里按物件边缘计。因此，取 (6) 为基准，
$$
 \begin{split}
 D_V(x)&:=K(\mu_V,e^x)-\sum_{j\ge1} b_j\,\Pr(L_V\ge e^x/j)\\
 &\ \in\left[0,\ \sum_{j\ge1} b_j
                  \big(Q_{j,V}(x)-\Pr(L_V\ge e^x/j)\big)\right].
 \end{split}                                                        \tag{17}
$$
括号各自非负。在 $`x=\log j+\sqrt V s`$ 处，$`s<0`$ 时括号至多为 $`\Phi(s+\sqrt V/2)`$。$`s\ge1,\ V\le1`$ 时每个所用组的均值至少 $`e^{\sqrt V s}`$，取幂 $`p=s/\sqrt V\ge1`$，得
$$
 Q_{j,V}(x)\le e^{-p\sqrt V s}\mathbb E L_V^p\le e^{-s^2/2}.
$$
因此括号乘 $`e^{\beta\sqrt V s}`$ 在整个实轴上有与 j 无关的可积控制。用 (16)、(17) 及 $`\sum j^\beta b_j<\infty`$，得到
$$
 \limsup_{V\downarrow0}\frac1{\sqrt V}
       \int e^{\beta x}D_V(x)\,dx\le
             \sum_{j\ge1} j^\beta b_j
                \int_{\mathbb R}\big[m_j(s)-(1-\Phi(s))\big]\,ds .
$$

这里没有要求对所有 j 同时达到各 $`Q_{j,V}`$。反向只取有限个 j 及 $`|s|\le C`$ 的窗口，V 足够小时它们不交。在第 j 个窗口按 (16) 的证明先用 j 件组，达到物件比例 $`m_j(s)-o(1)`$（在连续点）。余下物件除 $`o(1)`$ 之外可作 $`j+1`$ 件等值组，因为 $`e^x/(j+1)`$ 一致离一的下方。故
$$
      \liminf_{V\downarrow0}K(\mu_V,j e^{\sqrt V s})
            \ge\frac{1}{j+1}+b_j m_j(s).
$$
(17) 的基准趋于 $`1/(j+1)+b_j(1-\Phi(s))`$。利用非负性和 Fatou 引理，扩大有限窗口即得匹配下界。$`j=1`$ 的项为零，$`j\ge2`$ 时对两半轴合并，由标准正态对称性留下 $`\int_0^\infty m_j(s)\,ds`$。基准积分恰为 $`B_\beta(0)\mathbb E L_V^\beta`$，代回 (8) 便得 (15)。

## 7. 接近均匀的轻件密度

给 $`(0,1)`$ 上非负可积密度 f 定义损失
$$
                D(f)=\int_0^1 p f(p)\,dp-K(f(p)\,dp,1).
$$
它非负、凸、正齐次，在 $`L^1`$ 范数下 Lipschitz 常数至多二，且 $`D(1)=0`$。这里 1 是均匀密度。对实数 u，写
$$
       s=-\log p,\qquad h_u(p)=us-s^2/2,\qquad
       f_{u,V}(p)=\exp(h_u(p)/V).
$$

**引理 4。** 有严格正的函数 $`d(u)`$ 使
$$
               V D(f_{u,V})\longrightarrow d(u)
                                      \quad(V\to\infty).
                                                                    \tag{18}
$$
并且对 $`V\ge1`$，
$$
 V D(f_{u,V})\le
  \begin{cases}
     C(1+|u|),&u\le1,\\
     C(1+u)^3 \exp(-2u+u^2/(2V)),&u>1 .
  \end{cases}                                                       \tag{19}
$$

**极限和正性。** 先将 D 从非负锥凸延拓到全部 $`L^1(0,1)`$，可用
$$
           D_*(g)=\inf_{f\ge0}\{D(f)+2\|f-g\|_1\}.
$$
由 Lipschitz 性它在原定义域不变，仍是有限的凸 Lipschitz 函数。在点 1 沿 $`h_u`$ 的右方向导数存在且有限，即通常的差商单调性。因 $`h_u`$ 有上界且可积，$`V(f_{u,V}-1)\to h_u`$ 在 $`L^1`$ 成立，故该导数即 (18)。$`u\le1`$ 时 $`V\|f_{u,V}-1\|_1\le C(1+|u|)`$，给出第一项。

对 $`0<a<1/2`$，把每个 p 的价格改为 $`\max(a,\min(1-a,p))`$，每个合格组仍至少一单位：若有大于 $`1-a`$ 的单项，组内至少还有一件；否则价格都不低于原分。因此
$$
           D(f)\ge\int_0^a(a-p)[f(1-p)-f(p)]\,dp .
$$
对固定 u 选 a 足够小，使 $`h_u(1-p)>h_u(p)`$ 在 $`(0,a)`$ 恒成立，这可由 $`p\downarrow0`$ 时两者分别趋零和负无穷看出。代 $`f_{u,V}`$，乘 V 取极限，严格为正。

**反射配对的误差。** 以下 $`u>1`$，记 $`q=e^{-u}`$、$`H=\exp(u^2/(2V))`$。若 $`x\ge y>0`$ 且 $`xy\ge q^2`$，则
$$
                         f_{u,V}(x)\le f_{u,V}(y)
                              \quad(0<x,y<1).
$$
这是因为 $`h_u=(u^2-(s-u)^2)/2`$，两对数之和至多 $`2u`$。我们在几个尺度做引理 3 的配对，**不能**假设密度全程递减。

记 $`g_0=f_{u,V}`$，$`t=2^{-j}`$。只在 $`t\ge2q`$ 时继续。在半段 $`t/2\le x<t`$ 配 $`y=t-x`$，配尽较少一边。照引理 3 用匹配部分做出总和恰一的组，未配的大边舍弃，小边留下密度
$$
              g_{j+1}(y)=(g_j(y)-g_j(t-y))_+
                                      \qquad(0<y<t/2).
$$
每轮剩余仍有上述乘积条件下的顺序。更精确地，对 $`0<y\le x<t`$，
$$
        [g_j(x)-g_j(y)]_+
              \le [f_{u,V}(x)-f_{u,V}(y)]_+.                       \tag{20}
$$
归纳时，比较下一轮的 $`y\le x<t/2`$，两补点 $`t-y\ge t-x\ge q`$，故由旧式 $`g_j(t-y)\le g_j(t-x)`$。取正部不会放大正差，即证新式。

在第 j 轮，丢弃的得分至多为
$$
       \int_0^{t/2} (t-y)[f_{u,V}(t-y)-f_{u,V}(y)]_+\,dy .
$$
非零时 $`y<2q^2/t=:a`$，且 $`a\le t/2`$。该正差至多
$`H(-\log y-u)^2/(2V)`$，因 $`1-e^{-r}\le r`$。在 $`(0,a)`$ 上积分，利用 $`ta=2q^2`$ 和 $`0\le-\log a-u\le u`$，每轮损失至多 $`C H q^2(1+u)^2/V`$。一共 $`O(1+u)`$ 轮。至少做过一轮，而第一轮后密度不超过 $`H-1\le H u^2/(2V)`$，因为 $`f_{u,V}(1-y)\ge1`$ 对 $`y\le1/2`$ 成立。终止时剩余区间长度小于 $`2q`$，其总分至多为 $`2q^2(H-1)`$。这些项相加即得 (19)。

上述估计保留的是 $`q^2`$，不是 q。若只把密度不单调的整段补平，再按补入的物件**数目**计误差，会丢掉决定下一节指数的这一点。

## 8. 大参数：哪一层付主要损失？

由 §2 的重件分离，只需看 $`p=L_V/e^x<1`$ 的密度。置 $`u=x+3V/2`$。作一次对数正态的变量代换，轻件密度恰为
$$
           \frac{e^{-(x+V/2)^2/(2V)}}{\sqrt{2\pi V}} f_{u,V}(p).
$$
式中 $`3V/2`$ 包括原均值的 $`V/2`$ 和密度的 Jacobian 带来的 V。漏掉后者会改变指数。按 (8) 和损失的正齐次性，
$$
 \begin{split}
 1-G_\beta(V)^\beta
 =\frac{\beta(1-\beta)}{\sqrt{2\pi V}}\,
     e^{-(1+\beta)^2V/2}
         \int_{\mathbb R}e^{(1+\beta)u-u^2/(2V)}D(f_{u,V})\,du.
 \end{split}
$$
将积分乘 V 后，(19) 给出的支配函数在正尾至多为 $`C(1+u)^3e^{-(1-\beta)u}`$，负尾至多为 $`C(1+|u|)e^{(1+\beta)u}`$。所以 $`G_\beta(V)\to1`$，且 (18) 及支配收敛给出 (5) 的第二式，其中
$$
          C_\beta=\frac{1-\beta}{\sqrt{2\pi}}
                      \int_{\mathbb R} e^{(1+\beta)u}d(u)\,du .
                                                                    \tag{21}
$$
因此在 $`x=-3V/2+O(1)`$，也就是轻件密度提取公因子后刚好趋于均匀的区域，已能读出全部主项。这里 $`O(1)`$ 指先给 u 一个固定大窗，取极限后再放大；(19) 控制两端。最后，任意 $`V_n`$ 的子列都能再取在 $`[0,\infty]`$ 上收敛的子列，联用 §§3–5 和本节的连续性，得到 (4) 的全列结论。
