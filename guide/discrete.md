# 组合数学与逻辑

[全部导读](README.md) · [分科目录](../CATALOG.md) · [复算记录](../REPRODUCE.md)

先读一个只差一行的例子。13 个布尔变量能支撑 15 个各自不可删的测试。要加到 16 个，答案取决于其中有几次要排除单位矩阵，以及擦掉了它的哪一格。

下面先讲这个问题及其原型，再看随机复形、散列电路、Walsh 采样和生日碰撞。第 8 至 10 节讨论算术公式如何表达乘法，以及哪些指数会周期性地出现。最后看一个零一矩阵问题怎样联系到超图的平分。各节记号独立。除特别标明的形式化内容外，以下介绍的是研究稿提出的结论和论证，尚待外部同行评议。

## 1. BCK 擦去一格后，何时能多加一行

在一张 $3\times3$ 的方格表中擦去一格。每次测试占清单的一行，把八个可见位置接到共用的 $n$ 个布尔变量上，允许重复，不给常量。擦去 $(3,3)$ 或 $(3,2)$ 后，若能补成置换矩阵就通过，分别记作 $Q_1,Q_2$。若再排除单位矩阵，就得到 $P_1,P_2$。四种模式可以逐行预先指定。

每行都要有一份赋值，使它自己失败、其余各行同时通过。失败时允许读到任何拒绝字。这就是[普通私有见证的定义](../combinatorics/bck-erasure-lean/all/Erasure.lean#L30)。对长度为 $t$ 的任意模式序列，[Lean 主定理](../combinatorics/bck-erasure-lean/all/PrivateAll.lean#L68)给出完整判定。

- $0\le n\le12$ 时，恰好在 $t\le n$ 时可行。
- $n\ge13$ 时，写成 $n=2k+1+h$，其中 $h\in\{0,1\}$，令 $B=\binom{k}{2}+h$。任意 $t\le B$ 都可行。再多一行，必须且只须 $P_1$ 至多出现 $h+1$ 次。超过 $B+1$ 行一律不可行。

所以 13 个变量做 16 行时，两行 $P_1$ 就会超限，把其中一行换成 $P_2$ 即可。下界构造选一个中心和 $k$ 对端点，每选两对就得到一行，偶数个变量时还余下一位可用。难处在上界，要从接近极值的见证表里推出这种结构。[全规模说明与复核步骤](../combinatorics/bck-erasure-lean/all/README.md)还解释了为何 11、12 个变量要另证。若想先看构造图式，可读[早期论文第 2 节](../combinatorics/exact-private-after-one-erasure.md)，该稿定理仅覆盖 $k\ge10000$。

## 2. 保留全部位置时，三色和九位有什么不同

三色 BCK 要求三个变量的颜色是 $0,1,2$ 的某个排列，唯独禁止按 $012$ 排列。九位 BoolBCK 用布尔变量填完整矩阵，接受除单位矩阵外的五个置换矩阵。两种问题都问在 $n$ 个变量上，最多能让多少条约束各自不可删。

[下界构造](../combinatorics/bck-is-not-linear.md)把多个坐标方向的约束放在同一批格点上。两个下界都有 $n\log n/\log\log n$ 这一项，三色和九位的系数分别为 $1/3-o(1)$ 和 $1/9-o(1)$。再读[三色上界](../combinatorics/the-exponent-of-bck-nonredundancy.md)与[九位上界](../combinatorics/six-fifths-for-boolean-bck.md)，分别为 $n^{1+o(1)}$ 和 $n^{6/5+o(1)}$。三色这组界的有趣之处在于，即使幂指数趋于 1，约束数与变量数之比仍可无界。两种情形的精确增长阶都留有余地。

## 3. 随机贴三角面，什么时候所有圈都能收缩

[原问题与已知上界](https://arxiv.org/abs/1806.03351)由 Luria 和 Peled 提出。下文介绍归档稿件主张的另一方向。

在 $n$ 个顶点的完全图上，每个三角形独立地以概率 $p=c/\sqrt n$ 贴面。找得到嵌入圆盘的圈当然能收缩。反过来，允许盘折叠或重复使用同一张面，会把单连通阈值降低多少？

[单连通阈值稿](../combinatorics/simple-connectivity-threshold.md)针对 Luria–Peled 猜想 1.3 提出下界证明。对固定 $0<c<\sqrt{27/256}$，稿件主张当 $n$ 趋于无穷时，以趋于 1 的概率，能收缩的三角圈数为 $n^{5/2}$ 量级，其中不围出嵌入盘的只有 $n^{3/2}$ 量级。这就留下了大量不能收缩的圈。结合文中所引的上界，得到候选阈值常数 $\sqrt{27/256}$。

[后续稿](../combinatorics/simple-connectivity-window.md)把阈值两侧的相对误差缩到 $n^{-a}$，其中 $a>0$ 是某个绝对常数。两稿都没有确定临界点本身的极限概率和过渡区间的真实宽度。

## 4. 看完键表再设计散列电路

给定 $M=t2^r$ 个不同的 $n$ 位键，要把它们分到 $2^r$ 个桶，每桶至少有 $L$ 个键。先为这张表选最省门的电路，再对所有键表取最坏值。记独立均匀投球达到同一要求的概率为 $e^{-J}$。

[最低负载稿](../combinatorics/how-many-keys-in-every-bin.md)的定理 1 给出一个直接联系。固定 $A,B>0$，在 $2r\le n\le r^B$、$1\le L\le t\le r^A$ 且 $r\to\infty$ 时，最坏门数为

$$
\Theta_{A,B}\!\left(n+\frac{J}{\log(2+J)}\right).
$$

该稿第 7 节讲怎样一次平移就试填许多缺口，省下逐一记录桶地址的开销。这里计单键求值所用的扇入至多二的布尔门，不计寻找电路的时间。若关心桶会不会超载，可从[固定容量和完美散列](../combinatorics/circuits-for-perfect-and-bounded-load-hashing.md)读起。同时限定[上下两端](../combinatorics/an-interval-for-every-load-and-a-circuit-for-local-independence.md)时，[后续稿推论 3](../combinatorics/short-labels-temporary-collisions-and-locally-independent-hashing.md)把上界的额外项降到 $O(r\log\log r)$，在部分参数范围内仍未得到匹配的上下界。

## 5. 从完整定义域任取一组键，输出都要精确独立

换一个问题。在所有函数上选一个分布。对任意预先指定的 $k$ 个互异输入，从该分布抽取函数后，这组输入的输出必须联合均匀。各个函数可以有各自的接线，成本取分布支持中最贵的成员。

[等长输入输出的全阶估计](../combinatorics/linear-size-through-logarithmic-independence.md)讨论从 $m$ 位到 $m$ 位的函数。对 $2\le k\le2^m$，稿件给出的最小成本为

$$
\Theta\!\left(m+\frac{mk}{\log_2(2+m+k)}\right).
$$

特别地，$k$ 增至对数阶时，线性门数仍够用。先看第 1 节如何从电路能描述的表数推出下界，再读第 7、8 节如何先缩窄再放宽中间层。[前缀和构造](../combinatorics/one-running-sum-for-all-orders-of-independence.md)解释了怎样把不同独立阶所需的计算合用。这个计费方式不保证能用一张同样大小的电路读入种子并抽样。

## 6. 检测稀疏 Walsh 和，第六项为何特别

一个 Walsh 字符读取若干位的奇偶性，输出 $+1$ 或 $-1$。在 $b$ 位立方体上，把至多 $m$ 个这样的字符按实系数相加。事前选一份查询清单，每个查询至多有 $t$ 位为 1。只要和不恒为零，清单就要有一点读到非零值。

先看[中点跳跃](../combinatorics/the-midpoint-jump-in-sparse-walsh-sampling.md)。当 $t/b\to\delta$，且 $\delta$ 是充分小的正常数时，四项和五项所需的最少查询数都渐近于 $b/\delta$。到六项和七项，首项变为 $b/(\delta-\delta^2/2)$。第 1 节把两个各有四项的式子相减，常数项抵消，剩下六项就足以迫使清单满足更强的秩要求。

若 $p=t/b\to0$，可读[两次选列](../combinatorics/two-pivots-for-sparse-walsh-sampling.md)。记 $d=\lfloor\log_2m\rfloor\ge2$。当 $t\to\infty$ 且 $d\log(2/p)=o(t)$ 时，稿件给出的最少查询数渐近于

$$
b\,\frac{(b)_{d-1}}{(t)_{d-1}},\qquad (u)_j=u(u-1)\cdots(u-j+1).
$$

随 $d$ 增长，把下降阶乘直接换成普通幂可能改变首项。这里求的是保证检出所需的清单大小，快速构造和系数恢复另需论证。

## 7. 任意删掉一行都完全随机，整列还会怎样碰撞

随机二进制表有 $n$ 行、$b$ 列。要求删掉任意一行后，剩下整张表在所有可能的取值中精确均匀。让 $n\to\infty$ 且 $\binom{b}{2}/2^n\to\lambda\in(0,\infty)$，统计完整表中相同列的无序对数。

[上篇的推论 2](../combinatorics/birthday-collisions-with-almost-all-rows-independent.md)给出的无碰撞概率极限恰好填满 $[e^{-2\lambda},e^{-\lambda}]$。右端可用独立均匀列达到，左端只要把每列独立均匀地取自偶校验字。两种表删掉任意一行后分布完全相同。

[下篇](../combinatorics/which-birthday-laws-occur-with-one-hidden-row.md)进一步刻画整条分布。把碰撞数和偶、奇校验列比例之差的平方放在一起，记两者的联合弱极限为 $(X,H)$，其中 $X$ 是非负整数，$0\le H\le1$。给定 $(X,H)$ 后再抽一个均值为 $\lambda(1-H)$ 的泊松变量 $Z$，则 $X+Z$ 应服从均值为 $2\lambda$ 的泊松分布。稿件主张这也是充分条件。$Z$ 的均值可以依赖 $X$，原来的 $X$ 甚至未必是混合泊松变量。

## 8. 只用一次取值，同时核对整张乘法表

在底 $B\ge2$ 下，取值关系 $V(Z,P)$ 表示 $P$ 是整除正整数 $Z$ 的最大 $B$ 幂。以下三节的变量取非负整数，公式只用存在量词和基本条件的合取，允许常量 0、1、加法、等式、乘底和取值。指数与商都不能直接读取。

[一次取值的乘法表](../logic/one-valuation-and-a-product-table.md)把一批输入按位错开，令同一条取值关系同时约束幂和商。给定任意固定正整数 $s,a$，它要一次验证 $s^2$ 个等式 $r_{ij}=x_i y_j$，其中各输入小于 $B^a$。表的尺寸预先固定，输入范围随底变化。

该稿第 4 节据此讨论跨底搜索。它固定一个公式模板，只改一个自然数参数。即使承诺可行的底组成空集或形如 $\{B\ge B_0\}$ 的尾段，判断是否存在可行底仍是可计算枚举完全问题。给定具体底时仍可判定。文末列出的 Lean 核验范围包括乘法表和该编码的指数公式，跨底归约是纸面论证。

## 9. 多问一次，最短周期能变多长

只记录 $P=B^h$ 中哪些 $h$ 能出现，同一指数下的不同赋值只算一次。从某处起，每隔多少步就会重复同一种出现规律？固定底 2，以完全展开后的基本条件数 $n$ 计长度。[一次取值](../logic/the-exponents-of-a-single-valuation.md)时，最小最终周期至多为 $2^{O(n)}$。[两次取值共用一个幂](../logic/two-valuations-and-one-shared-power.md)给出达到 $2^{2^{\Omega(n)}}$ 的构造。即使两次取值输出相同、每个可行指数只有一份见证，仍能出现这个增长。

关键在于测试的种类。$V(P,P)$ 只问一个数本身是不是幂。合读[投影幺半群的上界](../logic/faces-of-a-projected-monoid-and-shared-exponent-periods.md)和[稀疏模数的下界](../logic/a-sparse-family-of-moduli-and-the-cost-of-pure-powers.md)，在底 2、总测试数固定为 $r\ge2$ 时，可以比较最小最终周期的二进制对数。全用纯幂时，最坏情况为 $\Theta_r(n^{r-1})$，放宽其中一次为一般取值则为 $\Theta_r(n^r)$。

## 10. 一个乘数没有上限时，纯幂测试还够用吗

要定义 $y=mt$，现在只限制 $0\le m<2^H$，另一个乘数 $t$ 可以任意大。[幂测试与斜率](../logic/how-many-slopes-can-power-tests-select.md)的定理 B 讨论底 2 的情形。若总长度限定为 $O(H)$，所需纯幂测试数的最优量级为 $\Theta(H/\log(H+2))$。比较网络让一组幂的排列同时控制多个开关，把 $t$ 送到需要的位置。

想知道开关如何分别读出，可接着看[排列码与独立开关](../logic/independent-switches-from-a-permutation.md)。如果还要求所有内部变量都由输入输出唯一确定，[有限投影与见证高度](../logic/when-valuation-witnesses-are-finite.md)的定理 3 给出另一种比较。对每个固定的 $g\ge2$，允许至多 $g$ 次取值时定义上述乘法，与只用加法定义 $H$ 位数的平方，在同样要求见证唯一的前提下，所需的最少基本条件数只相差常数倍。

## 11. 能同时指定零一行列式和正解的精确分母吗

[二元行列式与正解的分母，定理 1](../combinatorics/prescribing-a-binary-determinant-and-the-exact-denominator-of-a-positive-solution.md)

给你一个正整数 $M$，要求找一个只含 0 和 1 的方阵 $D$。既要 $\det D=M$，又要 $Dx=\mathbf 1$ 的解每一项都严格为正，且最小公分母恰为 $M$。仅凭行列式，通常只能知道分母整除 $M$。稿件把第一项直接做成 $1/M$，从而排除约分。

记 $F(n)=\tfrac12 n\log_2 n-n$。手稿主张，对每个充分大的整数阶数 $n$，从 1 到 $2^{F(n)-n^{9/10}}$ 的每个整数都能这样实现。作者没有指定从哪个有限阶数开始，也未声称误差项最优。可以先读[Shah 的行列式区间问题](https://arxiv.org/abs/2006.04701)，再比较这里额外要求的正性和精确分母。

第 7、8 节带回[超图二等分问题](https://arxiv.org/abs/1706.05539)。对偶数 $N$，要给出多少条大小都为 $N$ 的边，才能让任何红蓝染色都无法把每一条边平分？记最小边数为 $f(N)$，令 $s$ 是不能整除 $N/2$ 的最小正整数。定理 2 提出在 $s\to\infty$ 时有 $f(N)\sim 2\log s/\log\log s$。这里的增长条件落在 $s$ 上，仅令 $N$ 很大还不够。这两项均为纸面证明稿。

[返回导读](README.md) · [仓库首页](../README.md)
