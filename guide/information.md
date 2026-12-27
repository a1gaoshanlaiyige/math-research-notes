# 信息论导读

[全部导读](README.md) · [分科目录](../CATALOG.md) · [复算记录](../REPRODUCE.md)

想从一项能手算的结果开始，可以先读第 1 节的十项子群计数。想看相同条件下两种方法能差多少，可以从第 4 节的三张信道表或第 6 节的一次回传读起。[信息论目录](../catalog/information-theory.md)收录各篇全文。

下文介绍研究稿提出的结论和证明思路。第 1、2 节附有 Ingleton 相关 Lean 源码的核验范围，其他条目按纸面候选证明阅读。

## 1. 有限奇数阶群怎样违反 Ingleton 不等式

[Craven 的预印本第 5 节](https://arxiv.org/pdf/2505.22565#page=12)分别问是否存在幂零群和奇数阶群的反例。这里可以从同一个例子看这两个问题。[正式刊本](https://link.springer.com/article/10.1007/s00013-026-02308-0)已单独说明第三个子群可取为循环群，文末列了四问。

从有限群中均匀取一个元素，分别记录它落在四个子群的哪个左陪集里。这样得到四个随机变量，它们的联合熵可以直接从子群交集的阶算出。[有限 $p$ 群构造](../information-theory/finite-p-groups-violating-the-ingleton-inequality.md)第 1 节把不等式写成两组乘积的比较。以 $H_{ij}=H_i\cap H_j$ 表示交集，三重交集也用同样记法，要求

$$
r=\frac{|H_{12}|\,|H_{13}|\,|H_{14}|\,|H_{23}|\,|H_{24}|}
{|H_1|\,|H_2|\,|H_{34}|\,|H_{123}|\,|H_{124}|}\le 1.
$$

取素数 $p$，第 2 节用 $m$ 份系数在 $\mathbb F_p$ 中的三阶上单位三角矩阵群，让循环群轮换这 $m$ 个位置。只改动第零格，就能让分子中三个交集保留全部轮换，分母只有两个因子获得同样的倍数。合计 $r=m/p^2$。取 $p=3$、$m=27$，群阶为 $3^{84}$，两边分别是 $3^{61}$ 和 $3^{60}$。第 3 节附 Python 计数，可逐格复算。

第 6 节还提出一个排除条件。在 $H_1$ 内取它与另三个子群的交集，只要这三个交集中有两个的集合乘积仍是子群，不等式便成立。换成 $H_2$ 同样成立。因此反例中 $H_1$ 和 $H_2$ 都必须非阿贝尔。

| 想核对的命题 | Lean 4.26.0 源码及运行说明 |
|---|---|
| $3^{84}$ 阶奇数阶例及其交集计数 | [单例](../information-theory/lean/ingleton-wreath/README.md) |
| 循环构造的群律、子群、计数及成立条件 $m\le p^2$ | [循环族](../information-theory/lean/ingleton-family/README.md) |
| 素数 $p$、$m=p^k$ 时循环族的幂零类为 $2m$，$k\ge3$ 时同一群给出反例 | [循环族的幂零类](../information-theory/lean/ingleton-family/IngletonClass.md) |
| 上述六种乘积条件和阿贝尔子群排除结论 | [乘积判据](../information-theory/lean/ingleton-products/README.md) |

这些文件直接写出群公理、子群谓词和有限计数。读者可将各文件中的 Ingleton 定义与原稿式 (1) 对照。[单坐标位移修订稿](../ingleton/README.md)另有推广到一般有限群作用的放大公式和充要条件。

## 2. 幂零类降到多少还能出现反例

上面的 $3^{84}$ 阶群为 54 类。[构造稿第 5 节](../information-theory/finite-p-groups-violating-the-ingleton-inequality.md)改用三维向量空间上的平移，压缩后给出 $3^{59}$ 阶、7 类、比值仍为 3 的例子。取 $p=2$ 又得到 $2^{21}$ 阶、4 类、比值为 2 的例子。

[幂零类门槛稿](../information-theory/the-exact-nilpotency-class-threshold-for-the-ingleton-inequality.md)从另一端入手，主张所有幂零类至多 3 的有限群均满足不等式。可先看第 7 节独立验算 4 类例子，再看第 5 节引理 3 如何借助中心的特征标，找到足够多使两个二次映射取同一固定值的元素。

**最小幂零类为 4** 的[修订稿和形式化](../threshold/README.md)同时证明了[全体三类及以下群的下界](../threshold/Threshold.lean#L11)和[四类压缩构造](../threshold/Threshold.lean#L28)。下降法中两次取子群的指数都不超过同一个 $r$，不要求彼此相等。最小群阶仍未由此确定。

## 3. 有反馈时，传输的二阶项由哪两个方差决定

以下编码稿均固定有限离散无记忆信道，恰好发送 $n$ 次，无输入费用约束。$C$ 为容量，$M$ 为消息数，$d$ 为译码名单上限，普通传输取 $d=1$。固定错误率指固定在 0 和 1 之间。对数均为自然对数。

[两种方差](../information-theory/the-two-variances-for-channel-coding-with-feedback.md)研究发送方能无噪声获知此前全部输出时的最优传输。先按达容量的输入分布对各行信息密度的方差加权，再在这些分布中取最小值和最大值。稿件主张这两个端点决定 $\sqrt n$ 项。[对数余项稿](../information-theory/a-logarithmic-remainder-for-channel-coding-with-feedback.md)第 8 节给出的例子中，每行都能参与某个达容量分布，直接取单行极值仍会把区间两端都放宽。

当最大色散为正时，后一稿给出独立论证，把固定错误率下普通传输的 $\log M$ 余项压到 $O(\log n)$，允许最小色散为零。这个精度还不能确定 $\log n$ 前的系数。

## 4. 容量和色散相同，消息数还能相差多少

[正色散下的三种对数项](../information-theory/three-logarithmic-terms-in-the-normal-approximation-for-channel-coding.md)第 2 节给出三张七输出信道表。第一张有八行，后两张各在原表上添一行。新增的行都无法进入达容量分布。三张表的容量、色散甚至各行的信息量分布完全相同。

对无反馈、固定错误率且相应色散为正的情形，稿件提出，$\log(M^*/d)$ 扣除容量项和正态近似项后，余下的是 $\delta\log n+O(1)$。第 1 节给出判定规则，三张表依次取 $\delta=0,1/4,1/2$。因此同样的码长、名单和错误率下，第二张表允许的消息数约为第一张的 $n^{1/4}$ 倍，精确到常数因子。

## 5. 最大色散为零，反馈何时仍有立方根量级的收益

[零色散信道的立方根剖面](../information-theory/the-cube-root-profile-of-a-zero-dispersion-channel.md)第 8 节的三输入例子里，前两行已经实现容量。第三行对最优输出分布的相对熵也等于容量，信息密度方差却为正，任何达容量分布都不能使用它。

对满足这一条件的零色散信道，稿件主张在每个固定错误率下，反馈都能让普通传输的最优对数消息数增加 $n^{1/3}$ 量级。第 1 节比较两条 Gamma 尾曲线，其中无反馈公式要求 $\log(M/d)$ 超过 $nC$，且超出量除以 $n^{1/3}$ 后保持在正数区间内并远离零和无穷大。恰在错误率 $1/2$ 时，另读[无反馈半错稿](../information-theory/a-quarter-logarithm-at-half-error.md)，其中给出 $\tfrac14\log n+O(1)$ 的修正。这里的四分之一与第 4 节的正色散例子来自不同条件。

## 6. 只许回传一次，接收方何时响铃有多重要

[一次择时回传](../information-theory/one-ring-can-be-worth-a-power-of-the-logarithm.md)比较两种约定。对文中满足 $V>0$ 和 $c_*>0$ 的奇异信道，若开局就定好时间，即使当时传回全部历史，消息数至多增加一个常数因子。若允许接收方看完当前输出再决定何时响铃，无延迟的一声空铃就可使消息数至少乘上 $\log n$ 的一个正幂。**发送方能立即看到铃声和静默**，模型按事件次数计费，时刻本身也传递信息。

[一次响铃的精确系数](../information-theory/the-exact-value-of-one-ring.md)第 2 节给出八输入、十四输出的例子。取参数 $1/4$，空铃和择时传回全部历史相对无反馈的对数消息数增益，首项均约为 $0.130269\log\log n$。

若每条路径至多允许 $1\le B=o(\log n)$ 次回传，续稿[上篇](../information-theory/reusing-the-rare-word-code.md)给出构造，[下篇](../information-theory/reusing-the-rare-word-code-part-ii.md)处理跨窗口干扰、误报和最终译码。上篇式 (3) 所列两类信道中，两种回传方式在 $B\log((\log n)/B)$ 这一阶仍有相同系数。两种方式在有限码长下是否同样好，仍不能由此推出。

## 7. 接收方只想知道某条消息是否发出

[无噪声反馈识别码](../information-theory/both-errors-in-identification-with-noiseless-feedback.md)允许接收者针对每个候选消息做一次是非判断，发送方不知道对方关心哪一条。设漏认、误认的上限分别为固定正数 $\lambda_1,\lambda_2$，且两者之和小于 1。

对至少有两种不同行分布的信道，稿件主张 $\log\log N^*$ 的二阶项通过两项错误上限之和决定，余项为 $O(\log n)$。这里取的是可识别消息数的**双重对数**。确定性编码在信道各行中寻找输出熵最大者，允许发送方私有随机性时则在各行的凸包里寻找。第 7 节的两行例子展示了输出熵相同、自信息方差不同怎样影响切换策略。

## 8. 最差消息的成功率为何会牵涉数论

在无反馈确定性名单译码中，先看每条消息有多大机会进入名单，再优化其中最差的一条。[奇异阶梯稿](../information-theory/a-singular-staircase-in-the-minimum-success-of-list-codes.md)讨论码率严格介于归一化列最大值分布的熵和输出字母数的对数之间的情形。以输出串能分配的译码名额构造截断上界，再研究最优成功率与该上界之比。

[收敛速度稿](../information-theory/the-arithmetic-speed-of-convergence-in-minimum-success-coding.md)开篇只用三行三列。取普通译码、$M_n=\lfloor(14/5)^n\rfloor$，让第三行末项为 $2^{-\alpha}$，其中 $2<\alpha<3$ 为无理数。定理 2 主张上述比值有正极限，且存在某个 $c>0$ 使误差为 $O(n^{-c})$，当且仅当 $\alpha$ 不是刘维尔数。第 6、7 节说明，若有理逼近异常精确，一张固定的无理参数表会在很长一段码长里保留有理参数表的振荡。

## 9. 样本越来越多，为什么最优检验风险仍会振荡

[高斯混合的隐藏尾部](../information-theory/how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md)先问，给隐藏均值加上独立高斯噪声后，若观测分布接近标准正态，隐藏均值的右尾最多能有多重。这里允许整个混合分布随尺度改变。[周期因子稿](../information-theory/a-periodic-factor-in-the-largest-hidden-gaussian-tail.md)主张，在文中两个转折点之间，扣除指数和对数幂后，尾质量仍有非恒定的周期因子。

[最优检验误差稿](../information-theory/when-the-optimal-testing-error-oscillates.md)转向 $n$ 个独立同分布观测，按式 (1) 随样本数调整备择分布必须满足的尾质量下限。第 5 节考察第一类错误与最坏第二类错误之和的最优值。固定同一组参数，沿一列样本数，这个值趋于约 $0.31731$，沿另一列样本数，极限至少为 $0.79408$。例子中原假设下隐藏均值的方差很小，文中未给出常用样本量下的振幅保证。

[返回导读](README.md) · [仓库首页](../README.md)
