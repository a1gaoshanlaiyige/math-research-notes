# 研究归档的分批记录

[全部分科目录](../CATALOG.md) · [八篇导读](../guide/README.md) · [本次复算记录](../REPRODUCE.md) · [旧批次的 302 项校验和](SHA256SUMS)

这里按最初的顺序保存 262 个入口，跨越几个历史批次。有些条目指向一组文章或一份源码包。后续新增的稿件和另外两个分支收录在分科目录中。

原记录中有 126 行的三个字段只剩单字。本表按所链文件的一级标题恢复题名，为这些行补写中文主题，并以“题名补录”注明。原审读记录缺失之处不推定审读次数。其余行的内审表述沿用当时的记载，形式化范围以实际提供的源码和[复算记录](../REPRODUCE.md)为准。

| 系列或原题 | 主题与版本 | 核验记录 |
| --- | --- | --- |
| [二元 jet](../k-theory/binary-jets/README.md) | 计数 v2、误收位置、真峰 v2、四位结构与精确搜索 | 纸面证明经内部独立审读，附复算；无 Lean 或外审 |
| [BCK 八位擦除：全规模](../combinatorics/bck-erasure-lean/all/README.md) | 任意变量规模与任意预定混合模式；保留 G31、G40 | Lean 4.26.0，230 源、328 项公理检查独立复跑 |
| [PA／Goodstein](../logic/pa-goodstein/README.md) | v0.21–v0.23，保留 v0.10 | v0.21 的二进制算法过 Lean；v0.22–23 是纸面证明与 Python |
| [105 阶圆分：次数 13](../cyclotomic/formalization/degree-13-105/README.md) | 整数张量与真实圆分整数格，两版均保留 | Lean 4.26.0；不证明最小次数 |
| [Pratt：沿最大子素数往下筛](../number-theory/pratt-largest-child/README.md) | n304，冻结正文和中文导读 | 双人内审，不是正常阶 |
| [参数 Büchi 空间分层](../logic/buchi-spectrum/v0.25/README.md) | v0.25，正文和可直接浏览的源码 | 纸面定理，有限测试独立复跑 |
| [210 阶圆分：次数 13](../cyclotomic/signed-210-degree-thirteen.md) | 有符号圆分的不可分解见证；正文附整数复算 | Lean 主结果已复跑；此条为正文，未判最小次数 |
| [Fredholm Pfaffian：临界解析性](../probability/analyticity-through-the-critical-fredholm-pfaffian.md) | 指数矩的单侧充要条件、内点根下的解析延拓 | 纸面证明、双人内审；具体适用范围见导读 |
| [一次取值验证整张乘法表](../logic/one-valuation-and-a-product-table.md) | 正合取变底 Büchi：乘法表、跨底存在与全称 | Lean 只核局部乘法表；跨底归约是纸面证明 |
| [105 与 210：次数 12](../cyclotomic/two-degree-twelve-witnesses.md) | 两种圆分整数格的不同不可分解见证，及换模型的对照 | 真实整数格 Lean 已过；不声称次数最小 |
| [一次取值的指数谱](../logic/the-exponents-of-a-single-valuation.md) | 固定句的指数成员、谱非空与首周期计数 | Lean 核算术与双射；复杂度结论是纸面证明 |
| [遗传素数集的对数窗筛法](../number-theory/dyadic-log-windows-for-hereditary-prime-sets.md) | Pratt 高度与 Carmichael 迭代的逆坐标双指数左尾 | 双人内审；不确定显式中心或正常阶 |
| [遗传素数集的全尺度一致幂次界](../number-theory/a-uniform-exponent-for-every-hereditary-prime-set.md) | 相对自身欧拉积的统一节约，不限对数壳链长 | 双人内审；依已归档的对数窗稿，不是高度正常阶 |
| [两个取值关系共用一个幂](../logic/two-valuations-and-one-shared-power.md) | 固定底指数谱的双指数周期 | Lean 核具体算术构造；增长率分析是纸面证明 |
| [固定读数的周期上界](../logic/faces-of-a-projected-monoid-and-shared-exponent-periods.md) | 投影幺半群与指数谱共用周期 | 全文内部独审；非形式化 |
| [固定读数的周期下界](../logic/a-sparse-family-of-moduli-and-the-cost-of-pure-powers.md) | 稀疏模数构造，补齐固定数量级 | 全文内部独审；非形式化 |
| [Pratt 树的加权跨度](../number-theory/the-weighted-span-of-a-pratt-tree.md) | 充分并行模型中的加权关键路径与固定矩 | 双内审；不等同分解时间或总工作 |
| [纯幂测试可选多少条乘法斜率](../logic/how-many-slopes-can-power-tests-select.md) | 固定底正合取中的资源界与构造 | 三人内审；网络有限复算，非完整 Lean |
| [指定素数何时进入 Pratt 图](../number-theory/when-a-named-prime-enters-a-pratt-graph.md) | 跨四类抽样的命中概率与同一例外集 | 双内审；不确定精确临界窗 |
| [排列码的连续斜率表](../logic/a-consecutive-table-from-a-permutation-code.md) | 随测试次数增长的斜率与指数周期下界 | 三份逐段内审；纸面证明，阶乘级差距仍在 |
| [几乎所有起点的素数链](../number-theory/prime-chains-from-almost-every-starting-prime.md) | 在同一密度一起点集对全部倍率控制链数 | 双人内审；不解决每个起点的猜想 |
| [Pratt 树的串行成本与去重收益](../number-theory/serial-work-and-the-savings-from-merging-a-pratt-tree.md) | 区分总工作、关键路径及去重节省 | 双人内审；模型计费不是分解耗时 |
| [排列码产生独立开关](../logic/independent-switches-from-a-permutation.md) | 固定底正合取的多位读取及唯一扩展 | 三人内审；纸面且仍有阶乘差距 |
| [取值合取式有限列的位长](../logic/when-valuation-witnesses-are-finite.md) | 紧量级界及合数底依赖 | 三份内部审读；纸面证明 |
| [Pratt 加权跨度的增长窗上界](../number-theory/a-growing-window-for-the-weighted-span-of-a-pratt-tree.md) | 上尾和增长阶矩界，不假分布猜想 | 双人内审；非精确双侧或实际分解时间 |
| [Pratt 树：统一立方根尾窗](../number-theory/a-common-power-window-for-all-positive-costs.md) | 固定正权重下，最重路径单侧尾与未截矩。 | 双内审；未外审、未形式化 |
| [Pratt 树：扩大最重路径尾窗](../number-theory/sifting-a-whole-word-before-the-first-large-multiplier.md) | 单侧尾窗扩至平方根尺度，带对数损失。 | 双内审；未外审、未形式化 |
| [最低桶负载的定制电路](../combinatorics/how-many-keys-in-every-bin.md) | 最坏键表的门数与达标概率关联；非统一算法。 | 三人内审；未外审、未形式化 |
| [完美散列与最高桶负载的定制电路](../combinatorics/circuits-for-perfect-and-bounded-load-hashing.md) | 给出定制电路的最坏门数估计；一项零门阈值仍开放。 | 三人内审；未外审、未形式化 |
| [Pratt 证书全树串行工作量的远上尾](../number-theory/a-large-deviation-for-the-full-work-of-a-pratt-certificate.md) | 四种抽样下给出远上尾与高阶矩上界；不是分解用时。 | 双内审；未外审、未形式化 |
| [双端桶负载与局部独立电路](../combinatorics/an-interval-for-every-load-and-a-circuit-for-local-independence.md) | 同时限制桶负载上限和下限，线性门数阈值仍未定。 | 三人内审；未外审、未形式化 |
| [Pratt 证书的去重收益集中在哪里](../number-theory/where-repeated-work-ends-in-a-pratt-certificate.md) | 确定和逼近按素数名去重的节省；未定主常数。 | 双内审；未外审、未形式化 |
| [短标签重名与局部独立散列](../combinatorics/short-labels-temporary-collisions-and-locally-independent-hashing.md) | 改进双端桶负载电路上界，额外项降至 r log log r。 | 三人内审；未外审、未形式化 |
| [多棵 Pratt 树能看到多少标签分布](../number-theory/how-much-of-a-pratt-label-law-can-one-see.md) | 总变差、不同标签占比与末窗占有；不估显式尾常数。 | 双内审；未外审、未形式化 |
| [从置换码构造精确独立函数](../combinatorics/linear-and-nonlinear-independence-from-a-permuted-code.md) | 小阶 k 的线性与非线性精确独立，控制每个成员的电路门数。 | 三人内审；未外审、未形式化 |
| [两轮图揭露与精确独立的电路门数](../combinatorics/two-passes-over-a-graph-and-the-cost-of-exact-independence.md) | 改善小阶的门数；区分线性无关输入与任意互异输入。 | 同版双内审及统筹复审；未外审、未形式化 |
| [坐标切分与精确独立的非线性电路](../combinatorics/a-cut-of-coordinates-and-a-quadratic-update.md) | 任意互异键的小阶精确独立，给出每成员门数上界。 | 三人内审；未外审、未形式化 |
| [反馈传输的两种方差](../information-theory/the-two-variances-for-channel-coding-with-feedback.md) | 固定码长的候选二阶反向界，按达容量输入的方差两端。 | 双内审候选；未外审、未形式化 |
| [双端桶负载的门数与线性阈值](../combinatorics/a-shared-sum-and-the-cost-of-exact-independence.md) | 给定键表的两端负载上下界同阶；另讨论全域精确独立。 | 三人内审；未外审、未形式化 |
| [反馈传输二阶公式的对数余项](../information-theory/a-logarithmic-remainder-for-channel-coding-with-feedback.md) | 固定无约束信道、最大色散为正；不确定三阶系数。 | 双内审候选；未外审、未形式化 |
| [零最大色散信道的立方根曲线](../information-theory/the-cube-root-profile-of-a-zero-dispersion-channel.md) | 正方差活跃行这类信道的候选反馈曲线，与无反馈比较。 | 三人内审候选；未外审、未形式化 |
| [反馈识别码的两项错误预算](../information-theory/both-errors-in-identification-with-noiseless-feedback.md) | 固定两项错误的和进入二阶项；是识别，不是普通传输。 | 双内审候选；未外审、未形式化 |
| [无反馈零色散特例：半错时的四分之一对数](../information-theory/a-quarter-logarithm-at-half-error.md) | 固定 exotic 信道的半错对数系数；不适用于一般信道。 | 三人内审候选；未外审、未形式化 |
| [共享累加与非线性精确独立](../combinatorics/one-running-sum-for-all-orders-of-independence.md) | 较宽阶数范围里门数匹配计数下界；不是统一采样算法。 | 三人内审候选；未外审、未形式化 |
| [反馈传输的偏度与三阶收益](../information-theory/buying-a-third-order-gain-with-feedback.md) | 在正反向矩条件下给三阶系数；先固定信道取极限。 | 双内审候选；未外审、未形式化 |
| [近容量强逆区间的两种尾部前因子](../information-theory/one-exponent-and-two-powers-of-the-tail.md) | 受限窗口内反馈改变前因子，不改强逆指数。 | 三人复审候选；未外审、未形式化 |
| [有界鞅的三个截止尺度](../probability/three-cutoffs-for-a-sharp-martingale-central-limit-bound.md) | 以总可预见方差受限为前提，估计最大区间命中和单点质量。 | 双内审候选；未外审、未形式化 |
| [反馈传输：只有容量实现输入的偏度计入上界](../information-theory/only-attainable-skewness-counts-in-a-feedback-code.md) | 在额外切空间条件下三阶界匹配，附有理反例。 | 双内审候选；未外审、未形式化 |
| [用后验控制反馈传输的三阶项](../information-theory/controlling-the-posterior-of-a-score-in-a-feedback-code.md) | 扩大三阶界匹配的范围，仍须两端投影相同。 | 双内审候选；未外审、未形式化 |
| [两张同分布信道的反馈三阶收益可以不同](../information-theory/rearranging-rows-changes-the-value-of-feedback.md) | 两张全正有理矩阵；一张系数精确，另一张是严格界。 | 双内审候选；未外审、未形式化 |
| [固定超容量速率的三类前因子](../information-theory/three-prefactors-above-capacity.md) | 无反馈固定速率窗口下的常数倍界及三个例子。 | 三人内审候选；未外审、未形式化 |
| [信道编码正态近似的三种对数项](../information-theory/three-logarithmic-terms-in-the-normal-approximation-for-channel-coding.md) | 无反馈、正色散；给出四分之一项的非对称有理例。 | 三人内审候选；未外审、未形式化 |
| [同矩信道反馈增益的线性判据](../information-theory/a-linear-test-for-a-logarithmic-feedback-gain.md) | 可用行非奇异；未涵盖部分奇异边界。 | 双内审候选；未外审、未形式化 |
| [无反馈熵门槛的错配计数](../information-theory/counting-mismatches-at-the-entropy-threshold.md) | 确定性名单；分别给出平均与最小成功。 | 三内审候选；未外审、未形式化 |
| [无反馈临界速率的两种阶梯积分](../information-theory/two-staircases-at-the-critical-rate-above-capacity.md) | 正匹配方差且匹配门槛严格低于熵门槛。 | 三内审候选；未外审、未形式化 |
| [等长精确独立的全阶门数量级](../combinatorics/linear-size-through-logarithmic-independence.md) | 逐个支持成员计费；不计采样电路或均匀构造。 | 三内审候选；未外审、未形式化 |
| [共享最大行与译码名额不可分割](../information-theory/one-shared-row-and-the-indivisibility-of-decoding-slots.md) | 区分异值与等值共行、格距例外和高率同阶界。 | 三内审候选；未外审、未形式化 |
| [反馈收益的高斯桥与相对熵变分](../information-theory/the-entropy-price-of-a-logarithmic-feedback-gain.md) | 全行可用、非奇异且同均值方差；余项小于对数阶。 | 双内审候选；未外审、未形式化 |
| [奇异可用行下无对数级反馈增益](../information-theory/no-logarithmic-feedback-gain-on-a-singular-capacity-face.md) | 限于逐行同均值、同正方差；补充线性判据。 | 三内审候选；未外审、未形式化 |
| [反馈收益的二次和四次损失](../information-theory/quadratic-and-quartic-losses-in-the-value-of-feedback.md) | 二档公平标志模型的量级，不给精确首常数。 | 双内审候选；未外审、未形式化 |
| [短输出精确独立的门数量级](../combinatorics/the-cost-of-short-outputs-at-the-last-orders-of-independence.md) | 区分输出长度与独立阶数；按支持成员计费。 | 三内审候选；未外审、未形式化 |
| [不在达容分布中的两行也能提高反馈收益](../information-theory/two-inputs-that-never-achieve-capacity-can-increase-the-feedback-gain.md) | 同矩非奇异可用子表；带单向漂移锥的变分候选。 | 双内审候选；未外审、未形式化 |
| [用多项式规模线性规划估计名单最小成功率](../information-theory/a-polynomial-list-of-bundles-for-minimum-success-above-entropy.md) | 固定相对精度；不声称高效输出整本码。 | 三内审候选；未外审、未形式化 |
| [熵门槛以上何时达到截断上界](../information-theory/when-the-truncation-bound-is-sharp-above-entropy.md) | 确定性名单最小成功；区分稠密、离散及零群。 | 三内审候选；未外审、未形式化 |
| [熵门槛附近的取整损失](../information-theory/the-harmonic-rounding-term-at-the-entropy-threshold.md) | 非格归一化上限为 1−欧拉常数，格型单列。 | 三内审候选；未外审、未形式化 |
| [从有限高斯网格到反馈编码](../information-theory/from-gaussian-cells-to-feedback-codes.md) | 有界连续策略转成名单最小成功下界，不宣称最优。 | 双内审候选；未外审、未形式化 |
| [逐行方差不同时的反馈第三项](../information-theory/a-third-term-from-unequal-row-variances.md) | 正简单色散及投影恒定条件；含二元 Z 信道例。 | 双内审候选；未外审、未形式化 |
| [弱输出标志造成的反馈损失首项](../information-theory/the-exact-weak-flag-penalty-for-feedback.md) | 先固定信道取码长极限，再减弱标志；可出现四次量级。 | 双内审候选；未外审、未形式化 |
| [固定基础相关时的反馈标志响应](../information-theory/the-reverse-flag-response-of-a-feedback-channel.md) | 基础相关固定，再令两档差趋零；不确定固定差的系数。 | 双内审候选；未外审、未形式化 |
| [熵门槛附近非极值行也有用](../information-theory/the-value-of-nonmaximizing-rows-at-the-entropy-threshold.md) | 等值共行下的取整亏变分首项；例中首项降 1/120。 | 三内审候选；未外审、未形式化 |
| [反馈编码第三项的可观测信号变分](../information-theory/a-free-signal-in-the-third-term-of-a-feedback-code.md) | 全可用非奇异与同一正色散、行方差不齐；非闭式。 | 双内审候选；未外审、未形式化 |
| [半阶独立的三位翻转](../combinatorics/three-bit-flips-at-half-the-order-of-independence.md) | 指定长输出范围给同阶界；半阶极长输出仍有缺口。 | 三人内审候选；未外审、未形式化 |
| [最坏消息成功率的奇异阶梯](../information-theory/a-singular-staircase-in-the-minimum-success-of-list-codes.md) | 高率名单的格相极限；特定不交均匀行给变化集维数。 | 三人内审候选；未外审、未形式化 |
| [最坏消息成功率的分数松弛](../information-theory/hard-positions-and-large-pools-in-minimum-success-coding.md) | 有限码长的 FPTAS 只针对分数值，不给显式码本。 | 三人内审候选；未外审、未形式化 |
| [弱输出方向的二次代价](../information-theory/a-quadratic-price-for-a-weak-output-direction.md) | 先取码长极限；区分正方差价格与零价格。 | 双人内审候选；未外审、未形式化 |
| [大字母表精确独立的门数首常数](../combinatorics/a-leading-constant-for-bounded-independence-on-large-alphabets.md) | 三个增长条件成立时首常数为一；不计种子抽样。 | 三人内审候选；未外审、未形式化 |
| [名单成功率收敛速度的算术条件](../information-theory/the-arithmetic-speed-of-convergence-in-minimum-success-coding.md) | 代数列最大值有幂次误差；特定三行族出现任意慢收敛。 | 三人内审候选；未外审、未形式化 |
| [直接逼近名单装包的极限函数](../information-theory/approximating-an-infinite-packing-profile-without-a-blocklength.md) | 固定字母表和合法输入；不是有限码长真实码值的 FPTAS。 | 三人内审候选；未外审、未形式化 |
| [方差过渡区的因果噪声设计](../information-theory/causal-noise-design-at-a-variance-crossover.md) | 非高斯策略的改进；编码解释先取码长极限。 | 两人内审候选；未外审、未形式化 |
| [长输出电路的 Hermite 窗口](../combinatorics/hermite-windows-for-the-cost-of-long-outputs.md) | 区分二点松弛的首项与真电路可达界。 | 三人内审候选；未外审、未形式化 |
| [对数平均何时消去格相](../information-theory/when-logarithmic-averaging-erases-the-lattice-and-when-the-limit-jumps.md) | 高率确定性名单，保留有理共振例外与不连续点。 | 三人内审候选；未外审、未形式化 |
| [名单最小成功跳变的宽度](../information-theory/the-width-of-a-jump-in-minimum-success-coding.md) | 不交支撑非格模型；两端等价式限于极限函数。 | 三人内审候选；未外审、未形式化 |
| [泊松面和不同真值列数](../combinatorics/poisson-faces-and-the-number-of-distinct-truth-columns.md) | 区分占比极限分布及最坏电路；固定 r≥2 大 c 未闭。 | 三人内审候选；未外审、未形式化 |
| [格相跳变的两个尺度](../information-theory/the-two-scales-at-a-lattice-jump-in-minimum-success-coding.md) | 不交支撑模型下，典型相位与极端相位的量级不同。 | 三人内审候选；未外审、未形式化 |
| [在布朗信号中隐藏门槛](../information-theory/hiding-a-threshold-in-a-brownian-signal.md) | 因果信号最优代价严格优于联合高斯策略。 | 两人内审候选；未外审、未形式化 |
| [方差反馈何时抵消弱输出线索](../information-theory/when-variance-feedback-pays-for-a-weak-output-leak.md) | 指定线段模型的变号点；先固定信道取码长极限。 | 两人内审候选；未外审、未形式化 |
| [中档输入改变反馈代价的六次项](../information-theory/a-middle-input-can-change-the-sixth-order-price-of-feedback.md) | 两张正信道表；六次指信道扰动参数，不是码长项。 | 两人内审候选；未外审、未形式化 |
| [指数多输出的共享接线](../combinatorics/a-queue-of-shared-wires-for-exponentially-many-outputs.md) | 指定门模型下的最坏门数首项；不计采样。 | 两人内审候选；未外审、未形式化 |
| [近满阶独立的罕见投影修复](../combinatorics/repairing-rare-projections-at-the-last-orders-of-independence.md) | 少查两行时最优门数平台延到至少 11/36；更大比例未定。 | 三人内审候选；未外审、未形式化 |
| [几乎全行独立时的生日碰撞](../combinatorics/birthday-collisions-with-almost-all-rows-independent.md) | 无碰撞概率范围精确；原碰撞数未必是混合泊松。 | 两人内审候选；未外审、未形式化 |
| [占盒问题中揭晓一位的影响](../combinatorics/conditioning-on-one-bit-in-the-occupancy-problem.md) | 精确估计投影修复上界；不宣称支撑最优。 | 三人内审候选；未外审、未形式化 |
| [小于任意幂但为正的反馈损失](../information-theory/a-positive-feedback-cost-smaller-than-every-power.md) | 先固定信道取码长极限；不意味着不连续。 | 两人内审候选；未外审、未形式化 |
| [少查两行时的奇偶平台](../combinatorics/two-hidden-rows-and-a-sharp-parity-plateau.md) | 一般表做到 5/16；右端锐性只对全偶列成立。 | 三人内审候选；未外审、未形式化 |
| [隐藏一行时哪些生日碰撞极限可实现](../combinatorics/which-birthday-laws-occur-with-one-hidden-row.md) | 先给固定遗漏参数的必要条件，再用一行实现各弱极限。 | 两人内审候选；未外审、未形式化 |
| [奇偶平台后的首个上升段](../combinatorics/the-first-rising-segment-after-the-parity-plateau.md) | 全偶列分布达到精确首项；一般表这里只给上界。 | 三人内审候选；未外审、未形式化 |
| [决定反馈四次代价的输出方向](../information-theory/which-output-directions-determine-the-fourth-order-feedback-cost.md) | 指定同方差信道族；先取码长极限再缩放。 | 两人内审候选；未外审、未形式化 |
| [哪些列会发生碰撞](../combinatorics/which-columns-collide.md) | 少查一行可刻画原点过程；多行只给辅助过程等约束。 | 三人内审候选；未外审、未形式化 |
| [多查一位的稀疏 Walsh 采样](../combinatorics/one-extra-coordinate-in-a-walsh-sampling-set.md) | 事前固定查询；缩小查询数不等于高效解码。 | 三人内审候选；未外审、未形式化 |
| [少量奇列打破全偶平台](../combinatorics/escaping-the-parity-plateau-by-changing-one-label.md) | 一般表已能超过全偶列终点；未定普适终点。 | 三人内审候选；未外审、未形式化 |
| [反馈对数收益的五阶尖点](../information-theory/a-fifth-order-cusp-in-the-logarithmic-feedback-gain.md) | 固定信道先取码长极限；特定正解析信道例。 | 两人内审候选；未外审、未形式化 |
| [稀疏 Walsh 采样的中点跳跃](../combinatorics/the-midpoint-jump-in-sparse-walsh-sampling.md) | 固定 d、查询重量增长；上半档另有修正因子。 | 三人内审候选；未外审、未形式化 |
| [用随机装包得到紧的 Walsh 查询数](../combinatorics/tight-walsh-sampling-from-randomized-packings.md) | 给定重量窗口内有首项与误差；不含高效解码。 | 三人内审候选；未外审、未形式化 |
| [Walsh 采样的成对剥叶](../combinatorics/peeling-the-links-of-a-walsh-sampling-set.md) | 多翻一位时扩展 d 的范围，给出相对误差。 | 三人内审候选；未外审、未形式化 |
| [预定差值下的生日碰撞极限](../combinatorics/birthday-laws-at-prescribed-differences.md) | 只隐一行；对指定目标的补全充要性，不含事后选靶。 | 三人内审候选；未外审、未形式化 |
| [反馈五次与六次之间的对数尺度](../information-theory/a-logarithmic-scale-between-the-fifth-and-sixth-feedback-terms.md) | 特定正解析信道族，先固定信道取码长极限。 | 两人内审候选；未外审、未形式化 |
| [反馈六次代价的两层边界](../information-theory/two-boundary-layers-in-the-sixth-order-feedback-cost.md) | 两端面投影相同且非零；中档输入可改合计符号。 | 两人内审候选；未外审、未形式化 |
| [平衡 Walsh 随机采样的两类泊松窗](../combinatorics/two-poisson-windows-in-balanced-walsh-sampling.md) | 随机检测率与确定性下界分开；不保证解码速度。 | 三人内审候选；未外审、未形式化 |
| [指数小反馈损失的前因子](../information-theory/a-prefactor-for-exponentially-small-feedback-costs.md) | 较窄窗口给相对渐近，较宽窗口仅给对数首项。 | 两人内审候选；未外审、未形式化 |
| [罕见反馈事件的历史三次修正](../information-theory/a-cubic-correction-from-the-past-of-a-rare-feedback-event.md) | 先固定信道取码长极限，宽度趋零而宽度与扰动之比发散。 | 两人内审候选；未外审、未形式化 |
| [七项 Walsh 采样的最大交与二次型](../combinatorics/the-pair-maximum-and-the-split-quadric-in-seven-term-walsh-sampling.md) | 随机窗与低密度确定性首项分开。 | 三人内审候选；未外审、未形式化 |
| [十一项以内 Walsh 采样的三类障碍](../combinatorics/three-obstructions-to-walsh-sampling-through-eleven-terms.md) | 八至十一项的平衡随机清单；不声称确定性次项。 | 三人内审候选；未外审、未形式化 |
| [全奇差方向下的生日碰撞约束](../combinatorics/when-all-odd-differences-can-be-hidden.md) | 两色各半，先生日极限再稀释；未定修正常数。 | 两人内审候选；未外审、未形式化 |
| [十三项 Walsh 采样的三个障碍](../combinatorics/a-pivot-a-pair-and-a-quadric-in-thirteen-term-walsh-sampling.md) | 随机概率窗与低密度确定性首项分开。 | 三人内审候选；未外审、未形式化 |
| [反馈代价的确定性树判据](../information-theory/a-deterministic-tree-test-for-the-price-of-feedback.md) | 固定宽度的指数夹逼；至多可数例外。 | 两人内审候选；未外审、未形式化 |
| [凸台球标长谱中的绕行因子](../dynamical-systems/the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md) | 按两份公开作者稿的归一化比对；正式刊本未核。 | 两人内审候选；未外审、未形式化 |
| [恰一次生日碰撞的第二系数](../combinatorics/the-second-coefficient-at-one-birthday-collision.md) | 先取生日极限再稀释，两色各半及小偏置范围。 | 两人内审候选；未外审、未形式化 |
| [反馈稀事件预算的斜率](../information-theory/the-slope-of-a-rare-event-budget-for-feedback-coding.md) | 充分小正宽度下的指数极限，不宣称普遍可微。 | 两人内审候选；未外审、未形式化 |
| [十五项 Walsh 采样的切片碰撞](../combinatorics/colliding-flats-in-fifteen-term-walsh-sampling.md) | 稠密端由碰撞而非仅遗漏控制，低密度给首项。 | 三人内审候选；未外审、未形式化 |
| [二十三项以内 Walsh 采样的四个概率窗](../combinatorics/four-windows-for-walsh-sampling-through-twenty-three-terms.md) | 平衡随机表；确定性只给低密度首项。 | 三人内审候选；未外审、未形式化 |
| [凸台球标长谱的前因子](../dynamical-systems/the-prefactor-in-the-marked-length-spectrum-of-a-convex-billiard.md) | 极大轨须双曲；折线式另须最小连接唯一。 | 两人内审候选；未外审、未形式化 |
| [生日碰撞的镜像约束](../combinatorics/a-mirror-at-the-second-birthday-collision.md) | 饱和所需偏置是必要条件，不等同可构造。 | 两人内审候选；未外审、未形式化 |
| [反馈预算中最昂贵扰动的形状](../information-theory/the-shape-of-the-most-expensive-perturbation-in-a-feedback-budget.md) | 稀事件指数展开至四次；先定信道后取码长极限。 | 两人内审候选；未外审、未形式化 |
| [从单侧 Farey 标长恢复凸台球局部正规形](../dynamical-systems/a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md) | 唯一双曲极大轨；推到桌形还须额外对称及非退化。 | 两人内审候选；未外审、未形式化 |
| [罕见反馈控制的单切与双切](../information-theory/one-cut-or-two-in-a-rare-feedback-event.md) | 连续模型中单切损失出现在三次；不外推有限码。 | 两人内审候选；未外审、未形式化 |
| [从稀疏标长恢复凸台球的接轨链](../dynamical-systems/recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md) | 唯一横截接轨与双曲条件；不是一般整桌形状刚性。 | 两人内审候选；未外审、未形式化 |
| [二元四次式的两次一般收缩](../combinatorics/two-generic-contractions-of-a-binary-quartic.md) | 二元四次式在两次一般收缩下的信息 | 题名补录 |
| [Fixed score bins in a rare feedback event](../information-theory/fixed-score-bins-in-a-rare-feedback-event.md) | 罕见反馈事件中的固定评分分箱 | 题名补录 |
| [A double Farey test for analytic billiards, even at a linear saddle](../dynamical-systems/a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md) | 线性鞍点处的双 Farey 检验 | 题名补录 |
| [An inverse test at a tangent billiard connection](../dynamical-systems/an-inverse-test-at-a-tangent-billiard-connection.md) | 台球相切连接的逆问题 | 题名补录 |
| [How far the mirror bound is sharp at a birthday collision](../combinatorics/how-far-the-mirror-bound-is-sharp-at-a-birthday-collision.md) | 生日碰撞的镜像界在哪些范围可达 | 题名补录 |
| [奇频率以外的方向](../combinatorics/directions-outside-the-odd-frequencies-of-a-walsh-sum.md) | Walsh 和中不属于奇频率的方向 | 题名补录 |
| [A phase gain for shared score grids](../information-theory/a-phase-gain-for-shared-score-grids.md) | 共用评分网格的相位收益 | 题名补录 |
| [Sparse marked lengths at a chain of tangent billiard orbits](../dynamical-systems/sparse-marked-lengths-at-a-chain-of-tangent-billiard-orbits.md) | 相切轨道链上的稀疏标长 | 题名补录 |
| [Two regular rays at a tangent billiard connection](../dynamical-systems/two-regular-rays-at-a-tangent-billiard-connection.md) | 相切连接中的两条正则射线 | 题名补录 |
| [The price of row variance in a singular channel](../information-theory/the-price-of-row-variance-in-a-singular-channel.md) | 奇异信道中的逐行方差代价 | 题名补录 |
| [A sparse star spectrum detects analytic deformations of an ellipse](../dynamical-systems/a-sparse-star-spectrum-detects-analytic-deformations-of-an-ellipse.md) | 以稀疏星形谱检测椭圆的解析形变 | 题名补录 |
| [Which inscribed stars single out an ellipse?](../dynamical-systems/which-inscribed-stars-single-out-an-ellipse.md) | 哪些内接星形能识别椭圆 | 题名补录 |
| [How late can the feedback arrive?](../information-theory/how-late-can-the-feedback-arrive.md) | 反馈最迟何时到达 | 题名补录 |
| [第五个 Walsh 层的七种极值形](../combinatorics/the-seven-extremal-forms-of-a-fifth-walsh-layer.md) | 第五层 Walsh 极值构型的七种形状 | 题名补录 |
| [Odd and even Poncelet spectra: a sharp division at $`q-2p=2`$](../dynamical-systems/odd-and-even-poncelet-spectra.md) | 奇偶 Poncelet 谱在 q−2p＝2 处的分界 | 题名补录 |
| [When independent grid phases are optimal](../information-theory/when-independent-grid-phases-are-optimal.md) | 网格之间独立选择相位的最优条件 | 题名补录 |
| [Passing through a resonant ray of a billiard connection](../dynamical-systems/passing-through-a-resonant-ray-of-a-billiard-connection.md) | 如何穿过连接中的共振射线 | 题名补录 |
| [稀疏度增长时的 Walsh 取样中点](../combinatorics/the-midpoint-jump-with-growing-walsh-sparsity.md) | 增长稀疏度下的 Walsh 采样中点 | 题名补录 |
| [Recognizing an ellipse from arbitrarily sparse stars in a wide analytic strip](../dynamical-systems/recognizing-an-ellipse-from-arbitrarily-sparse-stars-in-a-wide-analytic-strip.md) | 宽解析条带与任意稀疏的星形观测 | 题名补录 |
| [The one short wait inside a double Farey test](../dynamical-systems/the-one-short-wait-inside-a-double-farey-test.md) | 双 Farey 检验中的一次短等待 | 题名补录 |
| [How many times must the receiver speak?](../information-theory/how-many-times-must-the-receiver-speak.md) | 接收方必须回传多少次 | 题名补录 |
| [The short wait at a tangent connection of unequal slopes](../dynamical-systems/the-short-wait-at-a-tangent-connection-of-unequal-slopes.md) | 两端斜率不同的相切连接与短等待 | 题名补录 |
| [交叉与五扇窗：五十六至六十三项 Walsh 取样](../combinatorics/crossings-and-five-windows-for-walsh-sampling-up-to-sixty-three-terms.md) | 56 至 63 项 Walsh 取样的交叉和五个窗口 | 题名补录 |
| [用随机投影给 Walsh 频率表计数](../combinatorics/counting-walsh-supports-by-random-projections.md) | 用坐标投影估计频率表的总数 | 题名补录 |
| [Two polygon deficits characterize ellipses](../dynamical-systems/two-polygon-deficits-characterize-ellipses.md) | 两种内接多边形的周长亏损与椭圆识别 | 题名补录 |
| [The exceptional ellipses have transcendental axis ratios](../dynamical-systems/the-exceptional-ellipses-have-transcendental-axis-ratios.md) | 例外椭圆的轴比及其超越性 | 题名补录 |
| [The resonance branches of inscribed stars](../dynamical-systems/the-resonance-branches-of-inscribed-stars.md) | 内接星形的共振分支 | 题名补录 |
| [Independent phases on a network of grids](../information-theory/independent-phases-on-a-network-of-grids.md) | 网格网络中的独立相位 | 题名补录 |
| [A four-excursion test for the marked germ of a convex billiard](../dynamical-systems/a-four-excursion-test-for-the-marked-germ-of-a-convex-billiard.md) | 用四次离开与返回检验局部标长 | 题名补录 |
| [A geometric schedule for full feedback packets](../information-theory/a-geometric-schedule-for-full-feedback-packets.md) | 完整反馈包的几何时间表 | 题名补录 |
| [双侧压缩与超过查询重量的 Walsh 稀疏度](../combinatorics/two-sided-compression-and-superlinear-walsh-sparsity.md) | 双侧压缩和稀疏度高于查询重量的情形 | 题名补录 |
| [How stability fails at a resonant ellipse](../dynamical-systems/how-stability-fails-at-a-resonant-ellipse.md) | 共振椭圆的稳定性为何失效 | 题名补录 |
| [A Lamé spectrum for elliptic billiard comparisons](../dynamical-systems/a-lame-spectrum-for-elliptic-billiard-comparisons.md) | 比较椭圆台球所用的 Lamé 谱 | 题名补录 |
| [Phase locking at an integer grid resonance](../information-theory/phase-locking-at-an-integer-grid-resonance.md) | 网格整数共振时的相位锁定 | 题名补录 |
| [Two lists with the same excursion count in an analytic billiard](../dynamical-systems/two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md) | 离开次数相同的两组台球标长 | 题名补录 |
| [When should the receiver choose its next call?](../information-theory/when-should-the-receiver-choose-its-next-call.md) | 接收方何时应选定下一次回传 | 题名补录 |
| [在 Hamming 球中压缩 Walsh 频谱](../combinatorics/compressing-walsh-spectra-in-hamming-balls.md) | 汉明球上的频谱压缩 | 题名补录 |
| [A sharp small-divisor law for the actual billiard maximum](../dynamical-systems/a-sharp-small-divisor-law-for-the-actual-billiard-maximum.md) | 真正取最大值后的台球小除数估计 | 题名补录 |
| [Two real rotation numbers single out a noncircular ellipse](../dynamical-systems/two-real-rotation-numbers-single-out-a-noncircular-ellipse.md) | 用两个实转数识别非圆椭圆 | 题名补录 |
| [A single list and the first interaction between excursions](../dynamical-systems/a-single-list-and-the-first-interaction-between-excursions.md) | 单列标长中的首次相互作用 | 题名补录 |
| [A cubic offset inside the phase-locking window](../information-theory/a-cubic-offset-inside-the-phase-locking-window.md) | 锁相窗口内的三次偏移 | 题名补录 |
| [Why a timed pulse can beat an appointed packet](../information-theory/why-a-timed-pulse-can-beat-an-appointed-packet.md) | 可选时刻的脉冲何时胜过定时数据包 | 题名补录 |
| [折叠一份 Walsh 和：假频率也可以先减去](../combinatorics/iterated-folds-for-a-walsh-sum-and-its-zero-set.md) | 折叠 Walsh 和时预先消去假频率 | 题名补录 |
| [Near first-order stability from two real billiard marks](../dynamical-systems/near-first-order-stability-from-two-real-billiard-marks.md) | 两个实标记给出的近一阶稳定性 | 题名补录 |
| [One sparse sequence at a nonlinear billiard saddle](../dynamical-systems/one-sparse-sequence-at-a-nonlinear-billiard-saddle.md) | 非线性台球鞍点处的一条稀疏序列 | 题名补录 |
| [Alternating strains at a half-integer grid resonance](../information-theory/alternating-strains-at-a-half-integer-grid-resonance.md) | 网格半整数共振时的交替形变 | 题名补录 |
| [A common set of inputs for exact Mahler types](../number-theory/a-common-set-of-inputs-for-exact-mahler-types.md) | 多种精确 Mahler 类型共用的输入集合 | 题名补录 |
| [One ring can be worth a power of the logarithm](../information-theory/one-ring-can-be-worth-a-power-of-the-logarithm.md) | 一次回传带来的对数幂收益 | 题名补录 |
| [Walsh 取样平方根尺度的加权薄化](../combinatorics/weighted-thinning-at-the-square-root-scale-for-walsh-sampling.md) | 平方根尺度上的加权抽稀 | 题名补录 |
| [Every distinct pair of elliptic billiard clocks expands and acts minimally](../dynamical-systems/every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) | 两个不同的椭圆台球步进所生成的作用 | 题名补录 |
| [An odd number of excursions at a nonlinear billiard saddle](../dynamical-systems/an-odd-number-of-excursions-at-a-nonlinear-billiard-saddle.md) | 非线性鞍点与奇数次离开 | 题名补录 |
| [A jump in speed at a flat first variation](../information-theory/a-jump-in-speed-at-a-flat-first-variation.md) | 一阶变分退化时的速率跳变 | 题名补录 |
| [One trace splits the two excursions of a marked billiard polygon](../dynamical-systems/one-trace-splits-the-two-excursions-of-a-marked-billiard-polygon.md) | 用一条迹分开多边形中的两次离开 | 题名补录 |
| [How much of a Gaussian mixture can hide in its tail?](../information-theory/how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md) | 高斯混合分布的尾部可以隐藏多少质量 | 题名补录 |
| [One pole and the field of pure Mahler type](../number-theory/one-pole-and-the-field-of-pure-mahler-type.md) | 单个极点与纯 Mahler 类型生成的域 | 题名补录 |
| [Projective degree as an exact Mahler type](../number-theory/projective-degree-as-an-exact-mahler-type.md) | 射影次数与精确 Mahler 类型 | 题名补录 |
| [A ceiling on the value of a timed pulse](../information-theory/a-ceiling-on-the-value-of-a-timed-pulse.md) | 一次定时脉冲的收益上限 | 题名补录 |
| [用少数侧掩码消去 Walsh 取样中的对数](../combinatorics/a-mask-for-each-minority-in-walsh-sampling.md) | 给少数侧配掩码以去掉采样中的对数因子 | 题名补录 |
| [The logarithmic loss is sharp for two finite-order analytic circle maps](../dynamical-systems/the-logarithmic-loss-is-sharp-for-two-finite-order-analytic-circle-maps.md) | 两个有限阶解析圆映射的对数损失 | 题名补录 |
| [Sharp two-polygon stability at the circle for dyadic denominators](../dynamical-systems/sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) | 分母为二次幂时圆附近的双多边形稳定性 | 题名补录 |
| [Splitting a wait in the marked length spectrum of a convex billiard](../dynamical-systems/splitting-a-wait-in-the-marked-length-spectrum-of-a-convex-billiard.md) | 在凸台球标长谱中拆分等待时间 | 题名补录 |
| [A three-parameter transition in the locking of two grids](../information-theory/a-three-parameter-transition-in-the-locking-of-two-grids.md) | 两张网格锁相的三参数过渡 | 题名补录 |
| [Matching two normal charts at a tangency of equal slopes](../dynamical-systems/matching-two-normal-charts-at-a-tangency-of-equal-slopes.md) | 等斜率相切处两张正规坐标图的拼接 | 题名补录 |
| [Analytic conjugacy near the whole trapped set of an open billiard](../dynamical-systems/analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md) | 开放台球整个受困集附近的解析共轭 | 题名补录 |
| [A six-bounce response determines three analytic scatterers](../dynamical-systems/a-six-bounce-response-determines-three-analytic-scatterers.md) | 平移障碍物并观测六次碰撞的长度响应 | 题名补录 |
| [Cancel the rare word](../information-theory/cancel-the-rare-word.md) | 用一次响铃取消稀有消息的后续计划 | 题名补录 |
| [穿过 Walsh 取样的平方根临界窗](../combinatorics/the-falling-factorial-window-for-sparse-walsh-sampling.md) | 跨过 Walsh 取样的平方根临界范围 | 题名补录 |
| [Two elliptic billiard steps approximate arbitrary motions on a short arc](../dynamical-systems/two-elliptic-billiard-steps-approximate-arbitrary-motions-on-a-short-arc.md) | 两个椭圆台球步进在短弧上逼近运动 | 题名补录 |
| [An odd prime changes the sharp polygon stability exponent](../dynamical-systems/an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) | 奇素因子怎样改变多边形稳定性指数 | 题名补录 |
| [The outer sheets of a double Farey test](../dynamical-systems/the-outer-sheets-of-a-double-farey-test.md) | 双 Farey 检验的外层分支 | 题名补录 |
| [A transverse connection from the two-excursion list alone](../dynamical-systems/a-transverse-connection-from-the-two-excursion-list-alone.md) | 仅用两次离开的标长表恢复横截连接 | 题名补录 |
| [A common strip for anisotropic Gaussian deconvolution](../information-theory/a-common-strip-for-anisotropic-gaussian-deconvolution.md) | 各向异性高斯反卷积的公共条带 | 题名补录 |
| [The logarithmic power in a hidden Gaussian tail](../information-theory/the-logarithmic-power-in-a-hidden-gaussian-tail.md) | 隐藏高斯尾部的对数幂 | 题名补录 |
| [A reciprocal phase in the fourth-order cost of two grids](../information-theory/a-reciprocal-phase-in-the-fourth-order-cost-of-two-grids.md) | 双网格的四次代价与倒数相位 | 题名补录 |
| [A complex annulus from the diameter germ of an elliptic billiard](../dynamical-systems/a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md) | 由直径附近的局部动力学构造复环域 | 题名补录 |
| [Moving any one of three scatterers in a marked-length experiment](../dynamical-systems/moving-any-one-of-three-scatterers-in-a-marked-length-experiment.md) | 三座障碍物中任意移动一座的观测 | 题名补录 |
| [One visit or two: the precision of a static billiard measurement](../dynamical-systems/one-visit-or-two-the-precision-of-a-static-billiard-measurement.md) | 静态台球实验中访问一次和两次的精度 | 题名补录 |
| [A diagonal in the double Farey spectrum of a convex billiard](../dynamical-systems/a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md) | 凸台球双 Farey 谱的一条对角线 | 题名补录 |
| [在平方根窗外命中稀疏 Walsh 和](../combinatorics/beyond-the-square-root-window-in-sparse-walsh-sampling.md) | 超出平方根窗口后的稀疏 Walsh 命中集 | 题名补录 |
| [Sharp polygon stability with a dyadic first denominator](../dynamical-systems/sharp-polygon-stability-with-a-dyadic-first-denominator.md) | 第一个分母为二次幂时的多边形稳定性 | 题名补录 |
| [A coercive real and complex energy for an ellipse of small eccentricity](../dynamical-systems/a-coercive-real-and-complex-energy-for-an-ellipse-of-small-eccentricity.md) | 小偏心率椭圆的实能量和复能量 | 题名补录 |
| [A hidden tail across the focus and the major axis](../information-theory/a-hidden-tail-across-the-focus-and-the-major-axis.md) | 焦点与长轴附近的隐藏尾部 | 题名补录 |
| [All rational locks of a reciprocal grid phase](../information-theory/all-rational-locks-of-a-reciprocal-grid-phase.md) | 倒数网格相位的全部有理锁定 | 题名补录 |
| [An unbounded gap at fixed alphabet size](../information-theory/an-unbounded-gap-at-fixed-alphabet-size.md) | 固定字母表大小下无界的差距 | 题名补录 |
| [A disk bound for one event](../information-theory/a-disk-bound-for-one-event.md) | 响铃时的得分与未执行计划的圆盘约束 | 题名补录 |
| [One ray of lengths at a billiard homoclinic orbit](../dynamical-systems/one-ray-of-lengths-at-a-billiard-homoclinic-orbit.md) | 同宿轨道的一条标长射线 | 题名补录 |
| [A sparse family of maximal stars identifies a slightly eccentric ellipse](../dynamical-systems/a-sparse-family-of-maximal-stars-identifies-a-slightly-eccentric-ellipse.md) | 用稀疏极大星形识别小偏心率椭圆 | 题名补录 |
| [When the lower-valuation polygon has an odd factor](../dynamical-systems/when-the-lower-valuation-polygon-has-an-odd-factor.md) | 赋值较低的多边形含有奇因子的情形 | 题名补录 |
| [稀疏 Walsh 和中只删一位](../combinatorics/deleting-one-bit-in-a-sparse-walsh-sum.md) | 稀疏频谱中只删一位 | 题名补录 |
| [The exact value of one ring](../information-theory/the-exact-value-of-one-ring.md) | 一次响铃的精确价值 | 题名补录 |
| [When changing the entire mixing law no longer helps](../information-theory/when-changing-the-entire-mixing-law-no-longer-helps.md) | 改变整个混合律也无法继续改进的情形 | 题名补录 |
| [A periodic factor in the largest hidden Gaussian tail](../information-theory/a-periodic-factor-in-the-largest-hidden-gaussian-tail.md) | 可隐藏高斯尾部极值中的周期因子 | 题名补录 |
| [Sine and Airy laws for hidden Gaussian mass](../information-theory/sine-and-airy-laws-for-hidden-gaussian-mass.md) | 隐藏高斯质量的正弦律与 Airy 律 | 题名补录 |
| [One mark per scale at a nonlinear billiard saddle](../dynamical-systems/one-mark-per-scale-at-a-nonlinear-billiard-saddle.md) | 非线性鞍点的每个尺度只测一个标记 | 题名补录 |
| [Exact coincidences at the logarithmic offset of an open billiard](../dynamical-systems/exact-coincidences-at-the-logarithmic-offset-of-an-open-billiard.md) | 开放台球对数偏移处的精确重合 | 题名补录 |
| [Two real nodes and the two-excursion test for an analytic billiard](../dynamical-systems/two-real-nodes-and-the-two-excursion-test-for-an-analytic-billiard.md) | 两个实节点与两次离开的检验 | 题名补录 |
| [Three visits to an unknown analytic scatterer](../dynamical-systems/three-visits-to-an-unknown-analytic-scatterer.md) | 对未知解析障碍物访问三次 | 题名补录 |
| [What precision buys in the longest stars of an ellipse](../dynamical-systems/what-precision-buys-in-the-longest-stars-of-an-ellipse.md) | 椭圆最长星形的观测精度 | 题名补录 |
| [A thin marked spectrum for every noncircular ellipse](../dynamical-systems/a-thin-marked-spectrum-for-every-noncircular-ellipse.md) | 任意非圆椭圆的稀疏标长谱 | 题名补录 |
| [The critical order 39/40 for a twelve-edge polygon paired with eight or twenty-four edges](../dynamical-systems/the-critical-order-39-over-40-for-twelve-edges-paired-with-eight-or-twenty-four.md) | 十二边形配八边形或二十四边形的临界阶 39/40 | 题名补录 |
| [Odd-order rotation jets give high-order cancellation between two polygon clocks](../dynamical-systems/odd-order-rotation-jets-give-high-order-cancellation-between-two-polygon-clocks.md) | 奇阶转动展开引起的高阶抵消 | 题名补录 |
| [相近的见证与 Walsh 取样的整个次线性窗](../combinatorics/nearby-witnesses-and-the-sublinear-walsh-window.md) | 相近见证覆盖整个次线性取样窗口 | 题名补录 |
| [The noise inside the cancelled word](../information-theory/the-noise-inside-the-cancelled-word.md) | 被抵消的稀有字中还剩下哪些噪声 | 题名补录 |
| [A half-line law at the end of the ellipse](../information-theory/a-half-line-law-at-the-end-of-the-ellipse.md) | 椭圆端点处的半直线规律 | 题名补录 |
| [When the optimal testing error oscillates](../information-theory/when-the-optimal-testing-error-oscillates.md) | 最优检验错误率何时出现振荡 | 题名补录 |
| [Almost invisible perturbations of an analytic billiard](../dynamical-systems/almost-invisible-perturbations-of-an-analytic-billiard.md) | 几乎测不出的解析台球扰动 | 题名补录 |
| [Moving the rotation number in a sparse marked length test](../dynamical-systems/moving-the-rotation-number-in-a-sparse-marked-length-test.md) | 稀疏标长检验中变化的转数 | 题名补录 |
| [At most two local dynamics from sparse billiard lengths](../dynamical-systems/at-most-two-local-dynamics-from-sparse-billiard-lengths.md) | 稀疏标长留下的局部动力学至多两种 | 题名补录 |
| [Three unknown obstacles from a single visit](../dynamical-systems/three-unknown-obstacles-from-a-single-visit.md) | 单次访问与三座未知障碍物 | 题名补录 |
| [Moving one scatterer on a straight line](../dynamical-systems/moving-one-scatterer-on-a-straight-line.md) | 让一座障碍物沿直线移动 | 题名补录 |
| [The precision of finitely many visits to an analytic scatterer](../dynamical-systems/the-precision-of-finitely-many-visits-to-an-analytic-scatterer.md) | 有限次访问未知解析障碍物的精度 | 题名补录 |
| [The ellipse locally minimizes perimeter at fixed diameter germ](../dynamical-systems/the-ellipse-locally-minimizes-perimeter-at-fixed-diameter-germ.md) | 固定直径局部动力学时的椭圆周长 | 题名补录 |
| [A cubic parity obstruction for polygon pairs with odd part three](../dynamical-systems/a-cubic-parity-obstruction-for-polygon-pairs-with-odd-part-three.md) | 奇数部分为三的多边形对与三次奇偶障碍 | 题名补录 |
| [High-order odd relations for twenty and forty edges](../dynamical-systems/high-order-odd-relations-for-twenty-and-forty-edges.md) | 二十边形与四十边形的高阶奇关系 | 题名补录 |
| [少读一层：稀行极限下的 Walsh 取样](../combinatorics/reading-one-fewer-layer-for-sparse-walsh-sampling.md) | 稀行极限下的少层取样 | 题名补录 |
| [Counting real Walsh sums without recording their amplitudes](../combinatorics/counting-real-walsh-sums-without-recording-their-amplitudes.md) | 不记录振幅数值时怎样计算实 Walsh 和的种类 | 题名补录 |
| [Why nearby reports cannot multiply an extreme](../information-theory/why-nearby-reports-cannot-multiply-an-extreme.md) | 相近的报告为何不能成倍放大极端事件 | 题名补录 |
| [Critical power beyond the ellipse](../information-theory/critical-power-beyond-the-ellipse.md) | 椭圆以外的临界幂次 | 题名补录 |
| [Two ways of charging the same kernel](../information-theory/two-ways-of-charging-the-same-kernel.md) | 同一核的两种计价方法 | 题名补录 |
| [Exactly equal marked perimeters on an exceptional diagonal](../dynamical-systems/exactly-equal-marked-perimeters-on-an-exceptional-diagonal.md) | 例外对角线上的标记周长为何恰好相等 | 题名补录 |
| [How many marked lengths an analytic family needs](../dynamical-systems/how-many-marked-lengths-an-analytic-family-needs.md) | 解析族需要多少个标记长度 | 题名补录 |
| [A single analytic arc and a single billiard word](../dynamical-systems/a-single-analytic-arc-and-a-single-billiard-word.md) | 一段解析弧和一个台球碰撞序列 | 题名补录 |
| [How many visits to an analytic scatterer use the available precision?](../dynamical-systems/how-many-visits-to-an-analytic-scatterer-use-the-available-precision.md) | 充分使用读数精度所需的访问次数 | 题名补录 |
| [Paying for the collisions in a static billiard experiment](../dynamical-systems/paying-for-the-collisions-in-a-static-billiard-experiment.md) | 静态台球实验中碰撞次数的代价 | 题名补录 |
| [An irrational mark and the local geometry of a billiard connection](../dynamical-systems/an-irrational-mark-and-the-local-geometry-of-a-billiard-connection.md) | 无理标记与连接附近的几何，上篇 | 题名补录 |
| [An irrational mark and the local geometry of a billiard connection, Part II](../dynamical-systems/an-irrational-mark-and-the-local-geometry-of-a-billiard-connection-part-ii.md) | 无理标记与连接附近的几何，下篇 | 题名补录 |
| [An arbitrarily sparse family of maximal stars determines every noncircular ellipse locally](../dynamical-systems/an-arbitrarily-sparse-family-of-maximal-stars-determines-every-noncircular-ellipse-locally.md) | 固定任意非圆参考椭圆，任给正解析条带宽和支撑函数差的一致界，实轴充分近；任无穷奇数子列上，绕 (q−1)/2 圈的内接 q 星形最大周长对每个 C>0 均相差 O_C(exp(−Cq)) 即合同。不假设对称，不用补测；非有限样本、非全局刚性。 | 独立内审；未外审、未形式化 |
| [Two pivots for sparse walsh sampling](../combinatorics/two-pivots-for-sparse-walsh-sampling.md) | 实 Walsh 和 m 稀、d=⌊log₂m⌋≥2，t→∞、p=t/b→0、d log(2/p)=o(t) 时，重至多 t 的非适应命中清单最小长度渐近 b(b)_{d−1}/(t)_{d−1}（下降阶乘）。非高效算法，不称增长条件必要。 | 独立内审；未外审、未形式化 |
| [The fair endpoint for counting sparse walsh sums](../combinatorics/the-fair-endpoint-for-counting-sparse-walsh-sums.md) | 在公平测度下，若 m 项 Walsh 和的非零输入之上闭集合体积至多 q，跨所有特征异于 2 的域合并频谱和非零输入集，计数对数为 O(mqb)。实联合符号同界；指定有限域计全值另加 mq log₂｜K｜。不以普通非零密度替代上闭体积。 | 独立内审；未外审、未形式化 |
| [An arithmetic projection bound for zero tests](../combinatorics/an-arithmetic-projection-bound-for-zero-tests.md) | 给定覆盖率至少 π 的随机坐标投影，若每个对象的线性模型价格均值至多 πV，在定理的规模和整数高度界 H 下，指数深度多项式零判定树跨所有特征实际叶数不超过 2^{O(H(1+V))}。另给稀 Walsh 低层读数应用。 | 独立内审；未外审、未形式化 |
| [The top row of a sparse walsh table](../combinatorics/the-top-row-of-a-sparse-walsh-table.md) | 特征异于 2，k 位 Walsh 和少于 2^{d+1} 项，激活概率至多 Wv^d（0<v≤1/8）。给定低于 d 层在 r 个隐变量上的线性式，联合支撑计数 log≤O(k+W(d+vk)+rk)，跨特征版须统一 dyadic 说明与位长条件。不是未知振幅数值恢复。 | 独立内审；未外审、未形式化 |
| [One short billiard experiment in a prescribed rotating frame](../dynamical-systems/one-short-billiard-experiment-in-a-prescribed-rotating-frame.md) | 紧解析三障碍类，角命令及二、三座平移已知，可设计第一座的多项式平移，或给定正速率后设计多项式航向角。读六段 ℓ₁₂ 随时间的响应给形状与位置，三转角全同须商去公共平移；可预置 N 点、误差 δ 时上界 C(exp(−cN)+δ^c)。不适用任意给定轨迹。 | 独立内审；未外审、未形式化 |
| [Transcendence degree and the spacing of marked length samples](../dynamical-systems/transcendence-degree-and-the-spacing-of-marked-length-samples.md) | 有理点按 (1) 中非零主项指数贴近固定实代数函数分支时，充分短指数窗和高度约束内样本数至多为归一化曲线系数的超越度。二次无理斜率有理函数另有尖间距；应用到特设两桌的首消去曲线，不称单张桌的超越度。 | 独立内审；未外审、未形式化 |
| [Reusing the rare word code](../information-theory/reusing-the-rare-word-code.md) | 上篇。固定有限全奇异信道，正色散、b₋>0，逐路 1≤B=o(log n)，无延迟空铃，时点及静默可见。log 消息数收益以 B log((log n)/B) 归一得 (2) 下界；在 c₊=0<c₋ 或双向等投影且满足 (3) 的 ν 条件两类中与整前缀包上界匹配。 | 独立内审；未外审、未形式化 |
| [Reusing the rare word code part ii](../information-theory/reusing-the-rare-word-code-part-ii.md) | 下篇。在上篇同样的固定表、逐路稀预算及静默可见模型下，控制跨窗口干扰、误报及最终一次译码，闭合 (2) 下界和 (3) 两类匹配。非任意信道的常数公式。 | 独立内审；未外审、未形式化 |
| [How short can the measured billiard words be](../dynamical-systems/how-short-can-the-measured-billiard-words-be.md) | 两座已知、第三座所在侧已知、固定解析界，单次读数绝对误差 exp(−H)。每词及总碰撞限额 B,T，b=min(B,T/H,H)≥C(log H)^{5/2}/loglog H 时，设 D log(b/D)=log H 取小根、L=log(b/D)，达 exp(−cH) 所需访次为 D+log₂L±O(1+D/L)（充分方向 N≥CH；必要方向假设有严格内点，含确定性自适应）。 | 独立内审；未外审、未形式化 |
| [Rotational circles approaching the half turn need not imply an ellipse](../dynamical-systems/rotational-circles-approaching-the-half-turn-need-not-imply-an-ellipse.md) | 任一固定非圆椭圆的任意 C∞ 邻域内，构造不等宽、唯一最长双曲径、可双轴或无对称的光滑非椭圆，有单绕简单不变圈的无理旋转数从下趋 1/2。旧稿作者在撤稿说明中保留恒宽论证；本文另证恒宽机制（可解析）。不涉及凸焦散、全周期或解析不等宽情形。 | 独立内审；未外审、未形式化 |

[返回总目录](../CATALOG.md) · [核对本批校验和](SHA256SUMS)（路径相对仓库根目录）
