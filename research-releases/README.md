# 可复算研究归档

这里索引近期归档的论文、可浏览源码和复算入口。原研究稿与旧版本保留在原位。

| 系列 | 当前可复算版本 | 核验范围 |
|---|---|---|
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
| [二](../combinatorics/two-generic-contractions-of-a-binary-quartic.md) | 元 | 四 |
| [稀](../information-theory/fixed-score-bins-in-a-rare-feedback-event.md) | 反 | 馈 |
| [两](../dynamical-systems/a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md) | 条 |   |
| [台](../dynamical-systems/an-inverse-test-at-a-tangent-billiard-connection.md) | 球 | 相 |
| [生](../combinatorics/how-far-the-mirror-bound-is-sharp-at-a-birthday-collision.md) | 日 | 碰 |
| [W](../combinatorics/directions-outside-the-odd-frequencies-of-a-walsh-sum.md) | a | l |
| [共](../information-theory/a-phase-gain-for-shared-score-grids.md) | 用 | 分 |
| [相](../dynamical-systems/sparse-marked-lengths-at-a-chain-of-tangent-billiard-orbits.md) | 切 | 台 |
| [相](../dynamical-systems/two-regular-rays-at-a-tangent-billiard-connection.md) | 切 | 接 |
| [奇](../information-theory/the-price-of-row-variance-in-a-singular-channel.md) | 异 | 信 |
| [稀](../dynamical-systems/a-sparse-star-spectrum-detects-analytic-deformations-of-an-ellipse.md) | 疏 | 星 |
| [哪](../dynamical-systems/which-inscribed-stars-single-out-an-ellipse.md) | 些 | 内 |
| [延](../information-theory/how-late-can-the-feedback-arrive.md) | 迟 | 反 |
| [第](../combinatorics/the-seven-extremal-forms-of-a-fifth-walsh-layer.md) | 五 | 层 |
| [奇](../dynamical-systems/odd-and-even-poncelet-spectra.md) | 偶 |   |
| [独](../information-theory/when-independent-grid-phases-are-optimal.md) | 立 | 网 |
| [台](../dynamical-systems/passing-through-a-resonant-ray-of-a-billiard-connection.md) | 球 | 接 |
| [W](../combinatorics/the-midpoint-jump-with-growing-walsh-sparsity.md) | a | l |
| [宽](../dynamical-systems/recognizing-an-ellipse-from-arbitrarily-sparse-stars-in-a-wide-analytic-strip.md) | 解 | 析 |
| [双](../dynamical-systems/the-one-short-wait-inside-a-double-farey-test.md) | 层 |   |
| [需](../information-theory/how-many-times-must-the-receiver-speak.md) | 要 | 多 |
| [不](../dynamical-systems/the-short-wait-at-a-tangent-connection-of-unequal-slopes.md) | 等 | 斜 |
| [最](../combinatorics/crossings-and-five-windows-for-walsh-sampling-up-to-sixty-three-terms.md) | 多 |   |
| [用](../combinatorics/counting-walsh-supports-by-random-projections.md) | 随 | 机 |
| [两](../dynamical-systems/two-polygon-deficits-characterize-ellipses.md) | 个 | 多 |
| [例](../dynamical-systems/the-exceptional-ellipses-have-transcendental-axis-ratios.md) | 外 | 椭 |
| [内](../dynamical-systems/the-resonance-branches-of-inscribed-stars.md) | 接 | 星 |
| [网](../information-theory/independent-phases-on-a-network-of-grids.md) | 格 | 网 |
| [台](../dynamical-systems/a-four-excursion-test-for-the-marked-germ-of-a-convex-billiard.md) | 球 | 接 |
| [整](../information-theory/a-geometric-schedule-for-full-feedback-packets.md) | 包 | 反 |
| [双](../combinatorics/two-sided-compression-and-superlinear-walsh-sparsity.md) | 侧 | 压 |
| [共](../dynamical-systems/how-stability-fails-at-a-resonant-ellipse.md) | 振 | 椭 |
| [椭](../dynamical-systems/a-lame-spectrum-for-elliptic-billiard-comparisons.md) | 圆 | 台 |
| [整](../information-theory/phase-locking-at-an-integer-grid-resonance.md) | 数 | 网 |
| [同](../dynamical-systems/two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md) | 一 | 远 |
| [接](../information-theory/when-should-the-receiver-choose-its-next-call.md) | 收 | 方 |
| [H](../combinatorics/compressing-walsh-spectra-in-hamming-balls.md) | a | m |
| [台](../dynamical-systems/a-sharp-small-divisor-law-for-the-actual-billiard-maximum.md) | 球 | 最 |
| [用](../dynamical-systems/two-real-rotation-numbers-single-out-a-noncircular-ellipse.md) | 两 | 个 |
| [单](../dynamical-systems/a-single-list-and-the-first-interaction-between-excursions.md) | 列 | 标 |
| [网](../information-theory/a-cubic-offset-inside-the-phase-locking-window.md) | 格 | 锁 |
| [择](../information-theory/why-a-timed-pulse-can-beat-an-appointed-packet.md) | 时 | 空 |
| [W](../combinatorics/iterated-folds-for-a-walsh-sum-and-its-zero-set.md) | a | l |
| [双](../dynamical-systems/near-first-order-stability-from-two-real-billiard-marks.md) | 台 | 球 |
| [非](../dynamical-systems/one-sparse-sequence-at-a-nonlinear-billiard-saddle.md) | 线 | 性 |
| [半](../information-theory/alternating-strains-at-a-half-integer-grid-resonance.md) | 整 | 数 |
| [共](../number-theory/a-common-set-of-inputs-for-exact-mahler-types.md) | 同 | 输 |
| [一](../information-theory/one-ring-can-be-worth-a-power-of-the-logarithm.md) | 次 | 空 |
| [平](../combinatorics/weighted-thinning-at-the-square-root-scale-for-walsh-sampling.md) | 方 | 根 |
| [两](../dynamical-systems/every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) | 种 | 椭 |
| [非](../dynamical-systems/an-odd-number-of-excursions-at-a-nonlinear-billiard-saddle.md) | 线 | 性 |
| [平](../information-theory/a-jump-in-speed-at-a-flat-first-variation.md) | 坦 | 一 |
| [双](../dynamical-systems/one-trace-splits-the-two-excursions-of-a-marked-billiard-polygon.md) | 远 | 行 |
| [高](../information-theory/how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md) | 斯 | 混 |
| [单](../number-theory/one-pole-and-the-field-of-pure-mahler-type.md) | 极 | 点 |
| [定](../number-theory/projective-degree-as-an-exact-mahler-type.md) | 义 | 在 |
| [择](../information-theory/a-ceiling-on-the-value-of-a-timed-pulse.md) | 时 | 空 |
| [W](../combinatorics/a-mask-for-each-minority-in-walsh-sampling.md) | a | l |
| [有](../dynamical-systems/the-logarithmic-loss-is-sharp-for-two-finite-order-analytic-circle-maps.md) | 限 | 阶 |
| [二](../dynamical-systems/sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) | 幂 | 分 |
| [台](../dynamical-systems/splitting-a-wait-in-the-marked-length-spectrum-of-a-convex-billiard.md) | 球 | 标 |
| [双](../information-theory/a-three-parameter-transition-in-the-locking-of-two-grids.md) | 网 | 格 |
| [等](../dynamical-systems/matching-two-normal-charts-at-a-tangency-of-equal-slopes.md) | 斜 | 率 |
| [开](../dynamical-systems/analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md) | 放 | 台 |
| [六](../dynamical-systems/a-six-bounce-response-determines-three-analytic-scatterers.md) | 碰 | 轨 |
| [用](../information-theory/cancel-the-rare-word.md) | 一 | 次 |
| [W](../combinatorics/the-falling-factorial-window-for-sparse-walsh-sampling.md) | a | l |
| [两](../dynamical-systems/two-elliptic-billiard-steps-approximate-arbitrary-motions-on-a-short-arc.md) | 种 | 椭 |
| [奇](../dynamical-systems/an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) | 素 | 数 |
| [双](../dynamical-systems/the-outer-sheets-of-a-double-farey-test.md) | 层 |   |
| [双](../dynamical-systems/a-transverse-connection-from-the-two-excursion-list-alone.md) | 远 | 行 |
| [各](../information-theory/a-common-strip-for-anisotropic-gaussian-deconvolution.md) | 向 | 异 |
| [隐](../information-theory/the-logarithmic-power-in-a-hidden-gaussian-tail.md) | 藏 | 高 |
| [双](../information-theory/a-reciprocal-phase-in-the-fourth-order-cost-of-two-grids.md) | 网 | 格 |
| [由](../dynamical-systems/a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md) | 椭 | 圆 |
| [任](../dynamical-systems/moving-any-one-of-three-scatterers-in-a-marked-length-experiment.md) | 选 | 一 |
| [静](../dynamical-systems/one-visit-or-two-the-precision-of-a-static-billiard-measurement.md) | 态 | 台 |
| [双](../dynamical-systems/a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md) |   | F |
| [W](../combinatorics/beyond-the-square-root-window-in-sparse-walsh-sampling.md) | a | l |
| [低](../dynamical-systems/sharp-polygon-stability-with-a-dyadic-first-denominator.md) | 二 | 赋 |
| [小](../dynamical-systems/a-coercive-real-and-complex-energy-for-an-ellipse-of-small-eccentricity.md) | 偏 | 心 |
| [隐](../information-theory/a-hidden-tail-across-the-focus-and-the-major-axis.md) | 藏 | 尾 |
| [倒](../information-theory/all-rational-locks-of-a-reciprocal-grid-phase.md) | 数 | 网 |
| [固](../information-theory/an-unbounded-gap-at-fixed-alphabet-size.md) | 定 | 信 |
| [一](../information-theory/a-disk-bound-for-one-event.md) | 次 | 择 |
| [一](../dynamical-systems/one-ray-of-lengths-at-a-billiard-homoclinic-orbit.md) | 条 | 标 |
| [任](../dynamical-systems/a-sparse-family-of-maximal-stars-identifies-a-slightly-eccentric-ellipse.md) | 稀 | 奇 |
| [低](../dynamical-systems/when-the-lower-valuation-polygon-has-an-odd-factor.md) | 二 | 赋 |
| [稀](../combinatorics/deleting-one-bit-in-a-sparse-walsh-sum.md) | 疏 |   |
| [一](../information-theory/the-exact-value-of-one-ring.md) | 次 | 空 |
| [重](../information-theory/when-changing-the-entire-mixing-law-no-longer-helps.md) | 排 | 混 |
| [最](../information-theory/a-periodic-factor-in-the-largest-hidden-gaussian-tail.md) | 大 | 隐 |
| [隐](../information-theory/sine-and-airy-laws-for-hidden-gaussian-mass.md) | 藏 | 高 |
| [非](../dynamical-systems/one-mark-per-scale-at-a-nonlinear-billiard-saddle.md) | 线 | 性 |
| [开](../dynamical-systems/exact-coincidences-at-the-logarithmic-offset-of-an-open-billiard.md) | 放 | 台 |
| [两](../dynamical-systems/two-real-nodes-and-the-two-excursion-test-for-an-analytic-billiard.md) | 实 | 节 |
| [三](../dynamical-systems/three-visits-to-an-unknown-analytic-scatterer.md) | 次 | 访 |
| [内](../dynamical-systems/what-precision-buys-in-the-longest-stars-of-an-ellipse.md) | 含 | 先 |
| [任](../dynamical-systems/a-thin-marked-spectrum-for-every-noncircular-ellipse.md) | 意 | 非 |
| [1](../dynamical-systems/the-critical-order-39-over-40-for-twelve-edges-paired-with-eight-or-twenty-four.md) | 2 |   |
| [奇](../dynamical-systems/odd-order-rotation-jets-give-high-order-cancellation-between-two-polygon-clocks.md) | 数 | 阶 |
| [W](../combinatorics/nearby-witnesses-and-the-sublinear-walsh-window.md) | a | l |
| [取](../information-theory/the-noise-inside-the-cancelled-word.md) | 消 | 稀 |
| [椭](../information-theory/a-half-line-law-at-the-end-of-the-ellipse.md) | 圆 | 长 |
| [最](../information-theory/when-the-optimal-testing-error-oscillates.md) | 优 | 检 |
| [解](../dynamical-systems/almost-invisible-perturbations-of-an-analytic-billiard.md) | 析 | 台 |
| [稀](../dynamical-systems/moving-the-rotation-number-in-a-sparse-marked-length-test.md) | 疏 | 标 |
| [稀](../dynamical-systems/at-most-two-local-dynamics-from-sparse-billiard-lengths.md) | 疏 | 标 |
| [单](../dynamical-systems/three-unknown-obstacles-from-a-single-visit.md) | 访 | 数 |
| [沿](../dynamical-systems/moving-one-scatterer-on-a-straight-line.md) | 直 | 线 |
| [有](../dynamical-systems/the-precision-of-finitely-many-visits-to-an-analytic-scatterer.md) | 限 | 多 |
| [固](../dynamical-systems/the-ellipse-locally-minimizes-perimeter-at-fixed-diameter-germ.md) | 定 | 直 |
| [奇](../dynamical-systems/a-cubic-parity-obstruction-for-polygon-pairs-with-odd-part-three.md) | 部 | 为 |
| [2](../dynamical-systems/high-order-odd-relations-for-twenty-and-forty-edges.md) | 0 |   |
| [趋](../combinatorics/reading-one-fewer-layer-for-sparse-walsh-sampling.md) | 零 | 密 |
| [不](../combinatorics/counting-real-walsh-sums-without-recording-their-amplitudes.md) | 记 | 录 |
| [近](../information-theory/why-nearby-reports-cannot-multiply-an-extreme.md) | 邻 | 回 |
| [椭](../information-theory/critical-power-beyond-the-ellipse.md) | 圆 | 区 |
| [同](../information-theory/two-ways-of-charging-the-same-kernel.md) | 一 | 核 |
| [例](../dynamical-systems/exactly-equal-marked-perimeters-on-an-exceptional-diagonal.md) | 外 | 台 |
| [解](../dynamical-systems/how-many-marked-lengths-an-analytic-family-needs.md) | 析 | 族 |
| [一](../dynamical-systems/a-single-analytic-arc-and-a-single-billiard-word.md) | 条 | 解 |
| [用](../dynamical-systems/how-many-visits-to-an-analytic-scatterer-use-the-available-precision.md) | 足 | 精 |
| [静](../dynamical-systems/paying-for-the-collisions-in-a-static-billiard-experiment.md) | 态 | 台 |
| [无](../dynamical-systems/an-irrational-mark-and-the-local-geometry-of-a-billiard-connection.md) | 理 | 标 |
| [无](../dynamical-systems/an-irrational-mark-and-the-local-geometry-of-a-billiard-connection-part-ii.md) | 理 | 标 |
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

[本次发布文件的 SHA-256 清单](SHA256SUMS)（路径相对仓库根目录）。
