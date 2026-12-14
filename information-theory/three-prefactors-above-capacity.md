# 超过容量后，成功率有三种多项式因子
## Three prefactors above capacity

*纸面研究稿，未经外部评审或机器形式化，不主张优先权。*

**Abstract.** For fixed finite discrete memoryless channels without feedback, we study the optimal probability of correct list decoding at fixed rates above capacity, with no composition restriction. At rates strictly below the terminal ray of the strong converse exponent the factor multiplying the exponential is, up to constants,
$`n^{-1/2+s\delta}`$, where $`s`$ is a maximizing slope and $`\delta`$ is one of $`0,1/4,1/2`$. All three cases occur. The criterion uses the rows attaining the Rényi radius, including rows that no optimal input at the requested slope can use. On the terminal straight line we separate average success from minimum success with **deterministic** lists. At a critical entropy the latter may lose a factor of order $`\sqrt n/\log n`$; above it even the exponent can differ.

**导读。** 先把每一行信道倾斜到一个适合观察罕见成功的测度。若知道输出以后，信息分数在码字之间还有根号块长量级的起伏，这个起伏可以用来减轻译码竞争。若输出把分数完全钉住，就没有这笔收益。容易漏掉的是第三种情形：某一行达到半径，却不能在实现最优点的输入分布里占正比例。插入约 $`\sqrt n`$ 次这种行，不一定毁掉原来的指数；它们带来的新起伏可能只有 $`n^{1/4}`$。第 6 节给出一个能在这三种情形之间切换的例子。

## 1. 模型、背景与结果

固定有限输入、有限输出、无费用约束的离散无记忆信道，行记作 $`W_x`$。删去永不出现的输出，输出字母表为 $`\mathcal Y`$。用自然对数。容量记作 $`C`$。传输 $`M`$ 个等概消息中的一个，编码是长度 $`n`$ 的确定性串，没有反馈；接收方按完整输出确定不超过 $`d`$ 项的名单，$`1\le d\le M`$。不同消息可以有同一个输入串，但在名单中占不同位置。设
$$
 N=M/d,\qquad
 P_{\rm av}=\max_{\rm code}\frac1M\sum_{j=1}^M P_j,\qquad
 P_{\min}=\max_{\rm code}\min_{1\le j\le M}P_j ,
$$
$`P_j`$ 是给定第 $`j`$ 个消息的成功率。平均成功的上界也允许随机化；**最小成功的高率现象说的是确定性译码**，不能先用随机置换把消息平均掉。两种准则都在不限制组成的全部码中优化。

对 $`0<s<1`$，令 $`\alpha=1/(1-s),\ \theta=\alpha-1`$，定义
$$
 F(s)=\max_p\log\sum_y\left(\sum_xp_xW_x(y)^\alpha\right)^{1/\alpha},
 \qquad E(R)=\max_{0\le s\le1}\{sR-F(s)\}.                       \tag{1}
$$
$`p`$ 是输入分布，$`F`$ 在两端连续延拓。写
$$
 a_y=\max_xW_x(y),\quad A_y=\{x:W_x(y)=a_y\},\quad
 C_\infty=\log\sum_y a_y,\quad q_*(y)=e^{-C_\infty}a_y,
$$
$$
 R_*=\min_p\sum_y q_*(y)\log\frac1{p(A_y)},\qquad H_*=H(q_*).      \tag{2}
$$
此处 $`H`$ 是熵。$`C\le C_\infty\le R_*\le H_*\le\log|\mathcal Y|`$。$`E`$ 是经典强逆指数；$`R\ge R_*`$ 时 $`E(R)=R-C_\infty`$。

**与已有结果的关系。** [Polyanskiy–Verdú，§IV 定理 7](https://people.lids.mit.edu/yp/homepage/data/arirenyi.pdf#page=5) 讨论了 Arimoto 界甚至在反馈下的成立。[Cheng–Nakiboğlu，定理 1–2](https://arxiv.org/pdf/2002.11414#page=5) 已为固定组成码给出有多项式因子的强逆上界；不要把其中的固定组成条件抹掉。[Joudeh–Tan，引理 3 与定理 1(a)](https://arxiv.org/pdf/2610.05791#page=3) 给出了起始于 $`R_*`$ 的直线段；他们的第一个临界率等于 (2)，第 2 节核对。本文不把指数或这条直线当作待证的新现象。问题是放开组成之后，最优成功概率在指数以外还剩下什么，以及把平均换成逐消息保证会发生什么。

### 定理 1：内点

固定 $`C<R<R_*`$。令 $`s`$ 是 (1) 的任一最优点，必在 $`(0,1)`$。以下量都在此点计算。取实现 $`F(s)`$ 的任一 $`p`$，定义
$$
 q(y)=e^{-F(s)}\Big(\sum_x p_xW_x(y)^\alpha\Big)^{1/\alpha},
 \quad c=F(s)/s,\quad e=E(R)=s(R-c)>0.
$$
$`q`$ 满支撑且不依赖 $`p`$ 的选择。逐行定义
$$
 \begin{split}
 Z_x&=\sum_y W_x(y)^\alpha q(y)^{-\theta},\qquad
 L_x=\theta c-\log Z_x\ge0,\qquad \mathcal A=\{x:L_x=0\},\\
 V_x(y)&=W_x(y)^\alpha q(y)^{-\theta}/Z_x,\qquad
 B_x(y)=\log(V_x(y)/W_x(y)),\quad K_x=\mathbb E_{V_x}B_x .
 \end{split}                                                       \tag{3}
$$
对数分数只在正转移上读取。区分两张行表：
$$
 \mathcal P=\{p:\operatorname{supp}p\subseteq\mathcal A,\ pV=q,\ pK=e\},
 \qquad \mathcal T=\bigcup_{p\in\mathcal P}\operatorname{supp}p.      \tag{4}
$$
$`\mathcal P`$ 非空。按以下规则确定 $`\delta`$：

1. 若在 $`\mathcal T`$ 上，某输出 $`y`$ 能从两行以正概率出现、且两行的 $`B_x(y)`$ 不同，则 $`\delta=1/2`$。
2. 否则 $`\mathcal T`$ 上的分数只依赖输出，记为 $`g(y)`$。每个输出都覆盖到。对所有行写
$$
 D_x(y)=B_x(y)-g(y),\qquad \mu_x=\mathbb E_{V_x}D_x .
$$
若 $`\mathcal A`$ 中有 $`\mu_x\ne0`$，仍取 $`\delta=1/2`$。
3. 若上两项都不发生，但 $`\mathcal A`$ 中有 $`D_x`$ 在正转移上不恒为零，取 $`\delta=1/4`$。
4. 剩余情况取 $`\delta=0`$。

对任意固定 $`K<\infty`$，设 $`\log N=nR+\Delta,\ |\Delta|\le K\sqrt n`$。则
$$
 \boxed{\quad P_{\min}\asymp P_{\rm av}
       \asymp \exp(-ne-s\Delta)\, n^{-1/2+s\delta}.\quad}            \tag{5}
$$
常数可以依赖信道、所选固定速率与 $`K`$，与 $`n,M,d`$ 无关。尤其 $`\Delta=O(1)`$ 时，这给出 $`\log P`$ 中 $`\log n`$ 的精确系数，余 $`O(1)`$。不是格点常数的断言。

### 定理 2：直线段

固定 $`R>C,\ R\ge R_*`$，取 $`\log N=nR+O(1)`$。则
$$
 P_{\rm av}\asymp e^{n C_\infty}/N=:p_n .                          \tag{6}
$$
最小成功有如下分类。

- 若 $`R<H_*`$，或 $`R=H_*<\log|\mathcal Y|`$ 且 $`R_*<H_*`$，则 $`P_{\min}\asymp p_n`$。
- 若 $`R=R_*=H_*<\log|\mathcal Y|`$，则
$$
                        P_{\min}\asymp p_n\,\frac{\log n}{\sqrt n}.   \tag{7}
$$
- 若 $`H_*<R<\log|\mathcal Y|`$，令 $`q_\beta(y)=a_y^\beta/\sum_z a_z^\beta`$，取使 $`H(q_\beta)=R`$ 的唯一 $`0<\beta<1`$。记 $`J_y=-\log a_y,\ j_\beta=q_\beta J`$。则
$$
                       P_{\min}\asymp e^{-nj_\beta} n^{-1/(2\beta)}. \tag{8}
$$
此时 $`j_\beta=R-C_\infty+D(q_\beta\Vert q_*)>R-C_\infty`$。
- 若 $`N>|\mathcal Y|^n`$，则 $`P_{\min}=0`$。若 $`N=|\mathcal Y|^n`$，则 $`P_{\min}=(\min_y a_y)^n`$。若 $`q_*`$ 均匀且 $`N\le|\mathcal Y|^n`$，不同消息每至多 $`d`$ 个一组、每组配一个不同的输出串，已可保证 $`P_{\min}\ge a_y^n`$，所以 $`R=H_*=\log|\mathcal Y|`$ 时这也给出匹配阶。对非均匀 $`q_*`$，在 $`R=\log|\mathcal Y|`$ 又未取满时，不把 (8) 直接延至 $`\beta=0`$。

## 2. 两个端点和一个面

固定 $`p`$ 时，(1) 中每个输出给出的项，取对数后是 log-sum-exp 的透视函数，关于 $`s`$ 凸；再用单调凸的 log-sum-exp 得目标 $`F_p(s)`$ 凸。零项可略。故 $`F`$ 凸，$`F(0)=0`$。$`F_p'(0+)=I(p,W)`$，由逐项求导得到。割线 $`F_p(s)/s`$ 在 $`s\downarrow0`$ 单调趋向此连续极限，输入单纯形紧，故收敛一致。于是 $`F'(0+)=C`$。

在另一端写 $`t=1-s`$。显然 $`F(1)=C_\infty`$，用满支撑 $`p`$ 即可逼近。对 $`p(A_y)`$ 一致远离零的输入律，有
$$
 F_p(1-t)=C_\infty+t\sum_y q_*(y)\log p(A_y)+O(t^2).
$$
因为每个 $`y`$ 处先除出 $`a_y`$，剩下的是 $`(p(A_y)+O(e^{-\eta/t}))^t`$，其中 $`\eta>0`$ 可固定。任一最优律都满足所需的远离零条件：与均匀输入比较知每个这种幂都至少是 $`1-O(t)`$，取 $`1/t`$ 次幂即可。故 $`F'(1-)=R_*`$，这也给出前述直线。取每个 $`y`$ 的一个达最大值输入并赋予该选择质量 $`q_*(y)`$，合并相同行，得 $`R_*\le H_*`$。其余不等式由凸性。

另一个等价写法：指定输出边缘 $`q_*`$，限制每个后验输入分布支撑于 $`A_y`$，最小化互信息。确实互信息是各后验分布对同一先验 $`p`$ 的相对熵加权和关于 $`p`$ 的最小值；先固定 $`p`$，最优后验就是它限制在 $`A_y`$ 后归一化。这正给出 (2)，也是 Joudeh–Tan 引理 3 的左端点。

回到 $`0<s<1`$。最优律的向量 $`b_y=\sum_x p_x W_x(y)^\alpha`$ 唯一，由严格凹性；其坐标全正，否则向补足支撑的输入扰动会得到无穷大的右导数。向单行取单侧导数得 $`\sum_y W_x(y)^\alpha b_y^{-s}\le e^{F(s)}`$，在支撑上等号。因此 (3) 中 $`L_x\ge0`$，且 $`pV=q`$。反过来，支撑于 $`\mathcal A`$ 且满足 $`pV=q`$ 的输入律都给出相同的 $`b`$，因而最优。

在任一上述最优律上，关于 $`s`$ 求偏导得
$$
 F_p'(s)=\sum_x p_x D(V_x\Vert q)=c+pK/s ,
$$
第一式用给定输出 $`y`$ 的权 $`p_x W_x(y)^\alpha/b_y=p_x V_x(y)/q(y)`$，第二式用下述 (9)。$`F`$ 的左右导数分别是这些导数的最小值与最大值：一边固定最优律比较，另一边将邻点最优律沿子列取极限，极限支撑覆盖全部输出，故导数在那里连续。最优 $`s`$ 满足 $`F'_-(s)\le R\le F'_+(s)`$，混合对应输入律即得 (4)。$`R>C`$ 保证 $`e>0`$。

取 $`p_0\in\mathcal P`$ 正好支撑在 $`\mathcal T`$，只需平均有限多个见证。我们记录一个几何估计。对任意输入串 $`x^n`$，记 $`r`$ 为不在 $`\mathcal T`$ 的位置数，$`l`$ 为不在 $`\mathcal A`$ 的位置数。则
$$
 r\le C_0\left(l+\left\|\sum_i V_{x_i}-nq\right\|_1+
                      \left|\sum_i K_{x_i}-ne\right|\right).
$$
事实上 $`(q,e)`$ 在 $`\{(V_x,K_x):x\in\mathcal A\}`$ 的凸包中，包含它的最小面恰包含 $`\mathcal T`$ 标出的那些生成点。因为点在此面的相对内部，面上任一生成点都能先取小的正质量再补全；面外点不能出现。取在该面为零、在其余生成点严格正的仿射函数后求和即可，非活跃行每个只需付有界误差。若全体点都在面上，直接用 $`r=l`$。

## 3. 内点上界：两种读数

在定理 1 的设定下记 $`b_n=ne+s\Delta`$。对输入串逐位求和，$`B=\sum B_{x_i}(y_i),\ L=\sum L_{x_i},\ Y=B-b_n`$。把对应的乘积概率简记为 $`W^n_{x^n},V^n_{x^n}, q^n`$。在正转移上有
$$
 \begin{split}
 \log(W_x/q)&=c+(B_x-L_x)/\theta,\qquad
 \log(V_x/q)=c+B_x/s-L_x/\theta,\\
 W^n_{x^n}&=e^{-b_n-Y} V^n_{x^n}
          =N e^{-b_n+(Y-L)/\theta}q^n .                           \tag{9}
 \end{split}
$$
对第一种读数可固定真消息，在 $`V`$ 下估计一条串。第二种则固定输出，把**已被选中**的串求和，平均时 $`N`$ 恰好被 $`d/M`$ 消掉。

**局部估计。** 以下反复使用同一个标准事实。独立、有统一界的实变量，方差和为 $`v`$，则其和落在任意长 $`u\ge0`$ 区间的概率至多 $`C(1+u)/\sqrt{1+v}`$。又若 $`v\to\infty`$ 且区间一端距均值至多固定倍数的标准差，只需取充分大的固定宽度，其概率就至少 $`c_0/\sqrt v`$。确实，三阶绝对中心矩之和为 $`O(v)`$，用 [Berry–Esseen，PPV 定理 44](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=45)；下界先使高斯短段质量超过两端误差。这也说明这里不要求非格性。

单行 $`K_x=D(V_x\Vert W_x)\ge0`$，且 $`K_x>0`$ 时 $`B_x`$ 在 $`V_x`$ 下有正方差：支撑相同，常对数比只能为零。行数有限，所以 $`\sum K_{x_i}\ge ne/2`$ 的码字能把坐标分成两个独立部分，各自的 $`B`$ 方差和均 $`\gg n`$。若 $`\sum K_{x_i}<ne/2`$，则 $`Y\ge-ne/4`$ 在 $`V`$ 下的概率为 $`O(e^{-\eta n})`$，由有界和的 Hoeffding 界。下文 $`\eta`$ 可减小为不同的正常数。

记 $`a=s\delta\log n`$。对 $`Y\ge-a`$ 用 (9) 第一式的乘积读数，在单位格上加总得每个消息的这部分成功率至多
$$
                         C_1 e^{-b_n+a}n^{-1/2}.                  \tag{10}
$$
若 $`\delta=1/2`$，余下 $`Y<-a`$ 的成功率平均后由第二种读数至多 $`e^{-b_n-a/\theta}`$，恰与 (10) 同阶。这已完成一般上界。

### 3.1 只有输出分数与零均值例外时

下设 $`\delta=0`$ 或 $`1/4`$。在 $`q`$ 下 $`g`$ 的均值为 $`e`$ 且方差严格正；用 $`p_0 V=q`$ 和 $`p_0K=e>0`$ 即知。记
$$
 G=\sum_i g(y_i)-b_n,\qquad U=Y-G,\qquad
 H=\frac{\|\widehat n-nq\|_1}{\sqrt n},
$$
其中 $`\widehat n`$ 是输出符号的**计数**向量。$`\mathcal A`$ 上的 $`D_x`$ 均值全为零；$`\delta=0`$ 时它们恒为零。故在 $`V`$ 下 $`U`$ 的均值大小至多 $`C_2 l`$，且随机项仅来自 $`r`$ 个位置；$`\delta=0`$ 时确定地 $`|U|\le C_2 l`$。总有 $`L\ge c_2 l`$，若没有非活跃行则 $`l=0`$。

将低段分为
$$
                      -a-j-1\le Y<-a-j,\qquad j=0,1,\ldots .
$$
$`j\ge\eta_0 n`$ 的一切成功串用 (9) 第二种读数，合计相对于 $`e^{-b_n}`$ 指数小。对小的固定 $`\eta_0>0`$，其余段在 $`\sum K_{x_i}<ne/2`$ 的码字上，也由第一种读数及上述 Hoeffding 界得同一结论，取 $`\eta_0<\min(e/8,\eta/2)`$ 即可。

对余下码字和各 j，在对应单位段中只留
$$
 \begin{split}
 |B-\sum_i K_{x_i}|+\|\widehat n-\sum_i V_{x_i}\|_1
                              &\le C_3\sqrt n\,(j+1),\\
 |U| &\le C_2 l+C_3\sqrt r\,(j+1) \quad(\delta=1/4).
 \end{split}                                                       \tag{11}
$$
删去的部分在 $`V`$ 下至多 $`C e^{-3(j+1)}/\sqrt n`$。解释这个乘积估计：用刚才的两部分分割，任一偏离必在某半边超过相应门槛的一半（对 U 先减均值，$`r=0`$ 不需估计）。用有界和不等式，取足够大的固定 $`C_3`$；给定这一半的结果，另一半仍要让 B 进入长一的区间，概率至多 $`C/\sqrt n`$。于是第一种读数对所有删去部分的总成本仍为 (10)。

余下由 §2 的面估计，
$$
                r\le C_4\big(l+\sqrt n(1+j+H)\big).
$$
故对应输出必须满足
$$
                 |G+a+j|\le C_5 n^\delta(1+j+l+H)^2 .              \tag{12}
$$
$`\delta=0`$ 只用 $`|U|\le C_2l`$。现在转到第二种读数。对 $`h\le H<h+1,\ h=0,1,\ldots`$，在 $`q^n`$ 下 (12) 与这项限制的联合概率至多
$$
               C_6 e^{-c_3 h^2} n^{\delta-1/2}(1+j+l+h)^2 .
$$
仍是把串分半：一半的计数向量偏差要大，另一半在给定前者后须使 $`G`$ 落入固定区间。$`h=0`$ 只用区间估计。按 $`j,l,h`$ 放宽求和，名单上的每组至多 d 个消息。用 (9) 可得
$$
 C e^{-b_n-a/\theta} n^{\delta-1/2}
 \sum_{j,l,h\ge0}e^{-(j+c_2 l)/\theta-c_3 h^2}(1+j+l+h)^2
                  \ll e^{-b_n+a} n^{-1/2},
$$
因为 $`a+a/\theta=\delta\log n`$。这证明了 (5) 的全部上界。分半法同时保留了单位段的小概率和偏差的衰减；若直接按每个码字的经验分布并集，所得多项式损失会淹没结论。

## 4. 反向读数：如何从少量例外行得到局部宽度

本节构造定义在 $`\mathcal A^n`$ 上的随机码字分布 $`\Pi`$。令
$$
            I=\log(V^n_{x^n}(y^n)/q^n(y^n))=\log N+Y/s
$$
（仅此处及下节只用活跃行；不可能的串记 $`I=-\infty`$）。对任意固定 $`K_0`$，目标是当 $`H\le K_0`$ 时，有
$$
 \sup_{z\in\mathbb R}\mathbb E_\Pi
                [e^I{\bf1}_{z\le I<z+1}]\le C_{K_0} n^{-\delta}.  \tag{13}
$$
同时要求至少一半先验质量落在
$$
                      |\sum_i K_{x_i}-ne|+
               \|\sum_i V_{x_i}-nq\|_1\le C_7\sqrt n .            \tag{14}
$$
这里的常数 $`C_7`$ 不依赖 $`K_0`$。期望中的数值针对给定的输出串，不是先随机平均输出。

若 $`\delta=0`$ 或 $`\mathcal T`$ 上已出现两种分数，取 $`\Pi=p_0^{\otimes n}`$。(14) 由二阶矩界。对固定输出加权 $`e^I`$ 后恰为概率分布，逐位独立，输入概率为 $`p_0(x)V_x(y_i)/q(y_i)`$。这对 $`\delta=0`$ 已足够。两分数情形下，有至少常数乘 n 个相同输出位置的条件方差为正，用局部估计即得 (13)。

### 4.1 例外行有无平均位移

现设 $`\mathcal T`$ 上分数为 $`g`$，但有一行 $`z_0\in\mathcal A`$，其 $`D_{z_0}`$ 不恒为零。若有 $`\mu_{z_0}\ne0`$，优先选这样的行。均匀抽 $`t\in[1,2]`$，再按以下输入律独立抽整串：
$$
             p_t=(1-t/\sqrt n)p_0+(t/\sqrt n)\delta_{z_0}.
$$
以下只需充分大的 n。(14) 对每个 t 都由均值偏差 $`O(\sqrt n)`$ 及二阶矩界成立。记 $`V_0=V_{z_0},\ D_0=D_{z_0},\ q_t=p_t V`$。给定 t 与输出串，加权 $`e^I`$ 后的总质量是 $`\prod_i q_t(y_i)/q(y_i)`$。当 $`H\le K_0`$ 时它为 $`O_{K_0}(1)`$：用 $`\log(1+u)\le u`$，在计数 $`nq`$ 下线性和为零。除掉这个质量得到真正的独立乘积后验。在它之下
$$
              U=\sum_i D_0(y_i)\xi_i,\qquad
 \Pr(\xi_i=1)=\frac{t V_0(y_i)}{\sqrt n\,q_t(y_i)},
$$
$`\xi_i`$ 独立。故其均值和方差满足
$$
        m_t=t\sqrt n\,\mu_{z_0}+O_{K_0}(1),\qquad
        \operatorname{Var}(U)\asymp\sqrt n .                       \tag{15}
$$
第一式中 $`O(1)`$ 来自 $`O(\sqrt n)`$ 的计数误差以及 $`q_t-q=O(n^{-1/2})`$；第二式用某个 $`V_0(y)D_0(y)^2>0`$ 及该输出出现 $`\gg n`$ 次。

把这些位置均分在两半，每半都有方差和 $`\asymp\sqrt n`$。对固定宽度的区间 $`[u,u+C_8]`$，区间概率至多
$$
                   \frac{C_9 n^{-1/4}}
                      {1+((u-m_t)/n^{1/4})^2}.                    \tag{16}
$$
中心附近直接用局部估计；远处一半必偏离，切比雪夫界乘另一半的局部估计即可。由于 $`Y=G+U`$，固定输出及 I 的单位区间后，U 所需区间独立于 t。若 $`\mu_{z_0}=0`$，(16) 已给出所需的 $`n^{-1/4}`$。若 $`\mu_{z_0}\ne0`$，把 (15) 代入 (16)，在 $`1\le t\le2`$ 积分再省 $`n^{-1/4}`$，得到 $`n^{-1/2}`$。没有按 t 给译码器额外信息。

## 5. 从局部宽度到每个消息

将 $`\Pi`$ 条件化于 (14)，(13) 至多多付因子二。对任一留下的输入串、在 $`V`$ 下，B 的方差和 $`\asymp n`$，其均值距 $`b_n`$ 至多固定倍数的 $`\sqrt n`$。令 $`a=s\delta\log n`$ 如前，取充分大的常数 $`A_0`$。对任意随后固定的常数 $`A_1>0`$，有
$$
       \Pr_V\{-a+A_1\le Y\le-a+A_1+A_0,\ H\le K_0\}
                                      \ge c_4/\sqrt n .            \tag{17}
$$
次序是：先固定 $`A_0`$ 给高斯短段足够的质量，再取 $`K_0`$ 大以吸收 $`H>K_0`$ 的联合概率，最后选 $`A_1`$，只改变 n 的起点。确实 $`-a+A_1=o(\sqrt n)`$；$`H>K_0`$ 时分成两个方差和均 $`\gg n`$ 的部分，(14) 和 Hoeffding 界在一半给 $`C\exp(-c K_0^2)`$ 因子，另一半付长度 $`A_0`$ 的局部概率，和 §3 一样。

独立抽 $`2M`$ 条这样的串，按 I 从大到小列出前 d 个，平局按固定顺序。给定真码字和满足 (17) 内事件的输出，独立竞争者达到真分数的概率由 (13) 逐单位段相加，至多
$$
          C_{K_0} n^{-\delta} \exp(-\log N+(a-A_1)/s)
                  = C_{K_0}N^{-1}e^{-A_1/s}.
$$
故至少 d 个竞争者达到的条件概率至多 $`2C_{K_0}e^{-A_1/s}`$。取 $`A_1`$ 足够大，使按 $`V`$ 衡量的事件内漏失在码本平均后不超过事件概率的四分之一。更精确地，可使每条真串条件下的期望漏失至多 $`c_4/(4\sqrt n)`$，因为同一局部上界给出事件概率 $`\le C(A_0+1)/\sqrt n`$。固定一份平均漏失至多此值的码本，删去较差的一半；每条留下的串在该事件内都有 $`\ge c_4/(2\sqrt n)`$ 的 $`V`$ 成功率。删除竞争者不会使结果变差。换回 $`W`$ 后再乘至少 $`e^{-b_n+a-A_1-A_0}`$，完成 (5)。

## 6. 三种幂在同一类例子里出现

取 $`\alpha=2,\ s=1/2`$，把输出分成大小 $`N_1=7,\ N_2=6`$ 的两组。先指定倾斜信道。设 $`v_1=v,\ v_2=1-v`$，每组内 $`q(y)=v_i/N_i`$。每个跨组点对给一行 $`V`$，质量分别为 $`v_1,v_2`$，其余为零。其中 $`0<v<1`$。定义
$$
 c=-2\log\sum_i v_i/\sqrt{N_i},\qquad
 g_i=\tfrac12(\log N_i-c),\qquad
 W_x(y)=V_x(y)e^{-g_i}\quad (y\text{ 在第 }i\text{ 组}).
$$
这是概率行。均匀选择点对诱导 q。取 $`R=\sum_i v_i\log N_i`$，则 $`e=\sum_i v_i g_i>0`$，严格性由两个组大小不同。此时 $`\delta=0`$。

现在只加一行。取第一组两个点平分 t，第二组一个点取 $`1-t`$，得到新 $`V_z`$。在正坐标定义
$$
 B_z(y)=g_i+\tfrac12\log(V_z(y)/v_i),\qquad W_z(y)=V_z(y)e^{-B_z(y)}.
$$
它归一的条件恰为
$$
 \frac{\sqrt{2tv}-v}{\sqrt7}
      +\frac{\sqrt{(1-t)(1-v)}-(1-v)}{\sqrt6}=0 .                  \tag{18}
$$
新行的 $`2\mu_z`$ 为
$$
                  f_v(t)=t\log(t/(2v))+(1-t)\log((1-t)/(1-v)).
$$
当 $`1/3\le v<1/2`$，此函数在 $`2v<t<1`$ 内严格增，有唯一零点 $`t(v)`$，因为在左端为负而在 $`t=1`$ 处为正。零点连续且趋向 $`1`$。在这个零点考察比值
$$
                 \frac{\sqrt{2tv}-v}{(1-v)-\sqrt{(1-t)(1-v)}} .
$$
它在 $`v\uparrow1/2`$ 时趋向 1。在 $`v=1/3`$ 时，$`5/6<t(v)<7/8`$，直接代入 $`f_v`$（分别比较 $`(5/4)^5/4`$ 与 1、$`(21/16)^7(3/16)`$ 与 1 即可）。比值因此大于
$$
             \frac{\sqrt{5/9}-1/3}{2/3-\sqrt{1/12}}
                         >\sqrt{7/6}.
$$
故可选中间的 v，让 (18) 与 $`\mu_z=0`$ 同时成立，而 $`D_z`$ 不恒为零。这给出 $`\delta=1/4`$。若固定 $`v=1/3`$，(18) 左边在 $`t(v)`$ 处为正，在 $`t=1`$ 处为负，取这两点之间的根则 $`\mu_z>0`$，给出 $`\delta=1/2`$。

核验最优性。所有这些行均满足 $`W_x^\alpha q^{-\theta}=e^{\theta c}V_x`$，所以 q 给出半径上界，均匀点对律给出相等的下界。具体地，对任意输入律由 Hölder 不等式，
$$
 \sum_y\big(\sum_xp_x W_x(y)^\alpha\big)^{1/\alpha}
          \le \big(\sum_xp_x Z_x\big)^{1/\alpha}=e^{sc},
$$
均匀点对时取等。由于 $`t>v`$，加入的新行在任何诱导 q 的输入律中质量都只能为零；因此 $`\mathcal T`$ 正好是全部点对。固定均匀点对输入时，关于可变 $`u`$ 的目标 $`F_p(u)`$ 为
$`\log\sum_i v_i e^{-g_i} N_i^u`$，严格凸，在 $`u=s`$ 处导数为 R。故 $`s`$ 最优，且 $`F(1)\ge F_p(1)>F(s)+(1-s)R`$ 给 $`R<R_*`$；$`e>0`$ 给 $`R>C`$。三种指数外因子依次为 $`n^{-1/2}, n^{-3/8}, n^{-1/4}`$。尤其后两例中，实际实现最优点的输入律都不使用额外行。

## 7. 直线段上平均成功与逐消息保证

记 $`a(y^n)=\prod_i a_{y_i}=e^{nC_\infty}q_*^n(y^n)`$，每条串产生给定输出的概率至多是它。逐输出按名单计数给 $`P_{\rm av}\le p_n`$。

取 (2) 中的最优输入律 p，令 $`h_y=-\log p(A_y)`$。由向每个单行的单侧导数，
$$
        \sum_{y:x\in A_y}\frac{q_*(y)}{p(A_y)}\le 1,
                  \qquad x\in\operatorname{supp}p\text{ 时取等}.   \tag{19}
$$
称一条输入串与给定输出串匹配，若每个位置都取到该列最大值。独立输入 $`p^{\otimes n}`$ 的匹配概率为 $`e^{-G}`$，其中 $`G=\sum_i h_{y_i}`$。取常数 $`K_1`$ 使得在 $`q_*^n`$ 下事件 $`G\le\log N+K_1`$ 有概率一致远离零：$`R>R_*`$ 用大数律，$`R=R_*`$ 有正方差用中心极限定理，零方差用已给的 $`O(1)`$ 裕量。独立抽 M 条输入，名单先收匹配的串。上述事件中，匹配数 X 为二项分布，均值 $`\lambda=M e^{-G}\ge d e^{-K_1}`$；有 $`\mathbb E\min(d,X)\gg d`$，因为 $`\mathbb E X^2\le\lambda+\lambda^2`$，故 $`X\ge\lambda/2`$ 的概率有统一正下界。逐输出乘 $`a(y^n)/M`$ 加总，得 (6)。

### 7.1 输出足够细时

设 $`R<H_*`$ 或 $`R=H_*<\log|\mathcal Y|`$ 且 $`R_*<H_*`$。在上面的事件中再限制 $`a(y^n)\le p_n`$，仍有一致正的 $`q_*^n`$ 概率。前者由大数律，后者由于原事件概率趋一，而新增事件为 $`-\log q_*^n(y^n)\ge\log N`$，有非零方差的中心极限定理适用。

需要慎重处理删码。取一固定大整数 $`B_0`$，抽 $`M'=B_0M`$ 条独立码字。对上述保留输出，令 $`\lambda'=M'e^{-G}\ge B_0 d e^{-K_1}`$，取 $`B_0`$ 使 $`\lambda'\ge d`$。若实际匹配数超过 $`4\lambda'`$，留空；否则让每个匹配消息被选中的概率为 $`d/(4\lambda')`$。这可通过均匀选取一个随机大小的子集实现，大小在期望的两边相邻整数间随机化，永不超过 d。各输出独立抽取名单，只为证明存在。

固定其中一条消息的输入。记 $`T`$ 为其成功概率对其余码字及上述名单随机性取均值。由 (19)，
$$
      T\le \frac{p_n}{4B_0}
           \sum_{y^n:\ {\rm 匹配}} q_*^n(y^n)e^{G(y^n)}
        =\frac{p_n}{4B_0}.
$$
这个上界对**固定整个码本**只平均名单也成立。另一方面，对随机真输入再平均，$`T`$ 的均值至少 $`c_5 p_n/B_0`$：给定该条匹配，另有 $`\operatorname{Bin}(M'-1,e^{-G})`$ 个，故不触发留空的概率至少 $`1/2`$，再对保留输出求和。$`c_5>0`$ 与 $`B_0`$ 无关。

在 $`R<H_*`$ 或上述 $`R=H_*`$ 情形中，还可将 $`a(y^n)\le p_n`$ 收紧到 $`a(y^n)\le p_n/B_0`$ 而保持同一个较小的 $`c_5`$，因为 $`B_0`$ 固定，只改变 n 的起点。以下用收紧版。记第一个消息对已抽出的码本和名单的实际成功率为 X。给定码本后逐输出独立，故
$$
       \mathbb E X\ge c_5 p_n/B_0,\qquad
       \mathbb E X^2\le (p_n/(4B_0))^2+(p_n/B_0)\mathbb E X .
$$
于是 $`X\ge c_5p_n/(2B_0)`$ 的概率至少为与 $`B_0`$ 无关的常数。选 $`B_0`$ 足够大，期望有至少 M 条消息达标，固定码本和名单，留下 M 条达标消息。这给出了**确定性**最小成功率的所需下界。

### 7.2 每行只能拿下一列时

$`R_*=H_*`$ 当且仅当各 $`A_y`$ 两两不交。若某输入在两列都达最大值，§2 的选择取同一个输入，严格改进 $`H_*`$。若各 $`A_y`$ 不交，$`p(A_y)`$ 的和至多一，最小交叉熵就是 $`H_*`$。

现在设 $`R=R_*=H_*<\log|\mathcal Y|`$，故 $`q_*`$ 非均匀。令
$$
                   u(y^n)=-\log q_*^n(y^n)-\log N,
                   \qquad a(y^n)=p_n e^{-u(y^n)} .
$$
某码字有 k 个位置未取到对应列的最大值时，概率至多 $`e^{-\eta k}a(y^n)`$（$`\eta>0`$ 固定）。对一条码字，恰有 k 个这样位置的输出串至多 $`(n|\mathcal Y|)^k`$，因为其余位置的最大列若存在就是唯一的。

先给上界。$`u<-2\log n`$ 的输出总数至多 $`N/n^2`$，至多触及 $`M/n^2`$ 条消息。对余下消息，$`u>2(k+1)\log n`$ 的 k 档总贡献逐条至多 $`p_n(n|\mathcal Y|)^k n^{-2(k+1)}`$，求和为 $`O(p_n/n^2)`$。中间的
$$
                    -2\log n\le u\le 2(k+1)\log n
$$
在 $`q_*^n`$ 下概率为 $`O((k+2)\log n/\sqrt n)`$，由局部估计。按名单计数再平均，这一档贡献至多常数乘 $`p_n e^{-\eta k}(k+2)\log n/\sqrt n`$。加总 k，用剩余消息的平均给最小值上界。

下界不能只按每条消息分一个输出。选一列 r 有 $`a_r<1`$（否则均匀），取实现它的输入 $`x_r`$。必有另一列 z 满足 $`W_{x_r}(z)>0`$。为其他各列也选一个取到最大值的输入。将
$$
                      \tfrac12\log n\le u\le\log n
$$
分成宽度为一个充分大固定数 B 的整段，弃尾。每段 $`[j,j+B)`$ 中保留至少有 $`nq_*(z)/2`$ 个 z 的输出串，称为叶。该段有
$$
                  \asymp N e^j/\sqrt n                             \tag{20}
$$
片叶，因为局部估计给该段 $`q_*^n`$ 质量 $`\asymp1/\sqrt n`$，删去的概率指数小。半开端点可用段内较短的闭区间取下界。

把每片叶的任一个 z 改为 r 产生中心，叶与中心相连。这些中心的 u 只平移一个常数，故中心数也至多常数乘 (20)。每片叶有 $`\gg n`$ 个邻居。只要本段还有至少一半叶未用，总边数除以中心数表明，存在一个中心连接 $`\gg n`$ 片未用叶。取其中
$$
                    \left\lceil c_6\,e^j(\log n)/\sqrt n\right\rceil
$$
片作为一组，移去它们，重复此过程。常数 $`c_6>0`$ 稍后选取。组大小至多 $`O(\sqrt n\log n)=o(n)`$，同一中心允许复用。以组的中心逐位配上述最大输入，每组的这条码字对各叶的概率恰为 $`a(y^n)W_{x_r}(z)/a_z`$。故该组总成功质量 $`\gg c_6 p_n(\log n)/\sqrt n`$。

每段产生 $`\gg N/(c_6\log n)`$ 组，隐常数对充分大的 n 独立于 $`c_6`$，因为取整前最小组长也趋于无穷。共有 $`\asymp\log n`$ 段，先取 $`c_6`$ 足够小，便有至少 $`\lceil N\rceil`$ 组。每组赋给至多 d 条消息，在该组叶子上列出它们；各组叶子互不相交。得到 (7)。

## 8. 输出太粗时

最后设 $`H_*<R<\log|\mathcal Y|`$，此时 $`a_y`$ 不全相同。由于
$$
 \frac{d}{d\beta}H(q_\beta)=-\beta\operatorname{Var}_{q_\beta}J<0 ,
$$
(8) 所用的 $`\beta`$ 存在且唯一。写 $`J(y^n)=\sum_i J_{y_i}`$。对 $`J(y^n)=nj_\beta+u`$，有
$$
                     q_\beta^n(y^n)=e^{-nR-\beta u}.
$$
因此对 $`|t|=O(\log n)`$，
$$
 \begin{split}
 \#\{J\le nj_\beta+t\}&\asymp n^{-1/2} e^{nR+\beta t},\\
 \sum_{J>nj_\beta+t} a(y^n)&\ll n^{-1/2}e^{n(R-j_\beta)-(1-\beta)t}.
 \end{split}                                                       \tag{21}
$$
两上界对各自方向分单位段，用 $`q_\beta^n`$ 下的局部估计再求几何级数；下界只取紧靠 t 左边的一个充分大固定宽度的区间。

取 $`t=(\log n)/(2\beta)-B_1`$，固定 $`B_1`$ 足够大，第一行计数至多 $`N/2`$。这些输出至多服务 $`M/2`$ 个消息。对其余消息，第二行乘 $`2/N`$ 即给最小成功的上界。反之改为 $`t=(\log n)/(2\beta)+B_1`$，有至少 $`\lceil N\rceil`$ 个输出，各自的最大概率至少 $`e^{-nj_\beta-t}`$。仍按每个输出配至多 d 条消息，给出 (8) 的下界。

若 $`N>|\mathcal Y|^n`$，全部名单容量不足；若等号，每条消息要有正成功率就必须恰好占一个位置，且每个输出恰有 d 项。取到最小 $`a(y^n)`$ 的输出给出上界，逐串配最佳输入取等。由此也看清为何高率端必须明确译码是否允许随机化：若允许共享随机消息置换，任何平均成功保证都能转成每条消息相同的保证，(7) 与 (8) 的损失便不会发生。
