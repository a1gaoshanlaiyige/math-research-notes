# 正色散下，第三项可以是四分之一个对数
## Three logarithmic terms in the normal approximation for channel coding

*纸面研究稿。以下为候选证明，未经外部评审或机器形式化，不作优先权断言。*

**Abstract.** Consider any fixed finite discrete memoryless channel, without feedback or cost constraint. At fixed error with positive error-dependent dispersion the logarithm of the optimal code size, after the capacity and square-root terms are removed, is one of $`0,\tfrac14\log n,\tfrac12\log n`$ up to a bounded error. The test first restricts to rows usable by the dispersion-optimal capacity-achieving input laws. If these rows are singular, one must still inspect the other rows meeting the capacity radius. A nine-input, seven-output channel has identical information laws in all its rows and strictly positive dispersion, yet gives the middle term at **every** fixed interior error. We allow general codeword compositions, both average and maximal error, and arbitrary finite list sizes, subtracting the log list size.

**导读。** 一张信道表里，加上一行永远不会被最优输入分布使用的行，有何影响？第 2 节给出三张表：容量不动，色散不动，甚至每一行的信息量都服从同一个分布。可是最优消息数依次相差 $`n^{1/4}`$ 量级的倍数。新行可用约 $`\sqrt n`$ 次，输出频率的改变这时还不太显眼。知道输出后，若新行带来的剩余得分均值为零，起伏只有 $`n^{1/4}`$ 量级；若均值不零，就可以在整条码字开始前随机选取用量，把得分摊到 $`\sqrt n`$ 的宽度。反过来的难点是给**整本码**一个共同的上界，不因输入类型多而另付对数。

## 1. 结论与判据

固定有限离散无记忆信道 $`W`$，无反馈、无输入约束，使用恰好 $`n`$ 次。删掉从不出现的输出。$`M`$ 条等概率消息，编码器给每条消息选一条输入串，允许重合；译码器根据输出串报至多 $`d`$ 个候选，未列入真消息算错。取平均错误或最大逐消息错误都可以。给定整数 $`d\ge 1`$、固定 $`0<\varepsilon<1`$，错误不超过 $`\varepsilon`$ 时的最大消息数记作 $`M^*(n,\varepsilon,d)`$。下界用确定性码；上界对允许独立于消息和信道的随机种子也成立，因为可先固定全部随机性给平均成功率作上界。所有对数为自然对数。

记 $`C`$ 为容量，$`Q`$ 为达容量输出分布，$`W_x`$ 为第 $`x`$ 行。令
$$
 \begin{aligned}
 I_x(y)&=\log(W_x(y)/Q(y)),&
 d_x&=C-\mathbb E_x I_x,\qquad v_x=\operatorname{Var}_x I_x,\\
 \mathcal A&=\{x:d_x=0\},&
 \Pi&=\{P:P\text{ 为输入分布},\ PW=Q,\ P(\mathcal A)=1\}.
 \end{aligned}                                                     \tag{1}
$$
$`\mathbb E_x`$ 用 $`W_x`$；零转移不参与计算。$`Q`$ 唯一、满支撑，所有 $`d_x\ge0`$，$`\Pi`$ 正好是达容量输入分布的集合。这些事实可直接由 $`I(P,W)=H(PW)-\sum_x P_x H(W_x)`$ 看出：输出唯一由严格凹性；向使用未覆盖输出的任一行掺入质量 $`t`$ 会使熵增加一个正系数乘 $`t\log(1/t)`$ 加 $`O(t)`$，故没有这种输出。再向单行求单侧导数得 $`d_x\ge0`$，最后用
$$
                  I(P,W)=C-Pd_x-D(PW\Vert Q).
$$
这里及下文 $`Pd_x=\sum P_xd_x`$，$`Pv=\sum P_xv_x`$。

写 $`\Phi`$ 为标准正态分布函数，令
$$
 z=\Phi^{-1}(\varepsilon),\quad
 V_{\min}=\min_{\Pi}Pv,\quad V_{\max}=\max_{\Pi}Pv,\qquad
 V_\varepsilon=
 \begin{cases}
 V_{\min}&z<0,\\
 V_{\max}&z\ge0 .
 \end{cases}
$$
取 $`\Pi_z`$ 为在 $`\Pi`$ 上最大化 $`zPv`$ 的全体输入分布。**$`z=0`$ 时取整个 $`\Pi`$**，不是只取方差最大的分布。用
$$
           E=\bigcup_{P\in\Pi_z}\operatorname{supp}P
$$
表示在这个面上可用的输入。注意 $`E\subseteq\mathcal A`$，包含可以严格。

**定理 1。** 若 $`V_\varepsilon>0`$，则
$$
 \boxed{\displaystyle
  \log\frac{M^*(n,\varepsilon,d)}d
       = nC+z\sqrt{nV_\varepsilon}+\delta\log n+O_{W,\varepsilon}(1).
 }                                                                   \tag{2}
$$
对全部整数 $`d\ge1`$ 一致。系数 $`\delta`$ 由以下有限步骤确定。

1. 若某输出列在 $`E`$ 内有两个不同的正值，取 $`\delta=1/2`$。
2. 否则称 $`E`$ 上的信道奇异。每列在 $`E`$ 中至少有一个正值，令 $`g(y)`$ 为这些正转移的共同信息量 $`I_x(y)`$。对 $`x\in\mathcal A`$ 定义
$$
      D_x(y)=I_x(y)-g(y),\qquad \mu_x=\mathbb E_x D_x=C-W_xg .     \tag{3}
$$
若有一个 $`\mu_x\ne0`$，仍取 $`\delta=1/2`$。
3. 若每个 $`\mu_x=0`$，但某个 $`D_x`$ 在某个正转移上不为零，取 $`\delta=1/4`$。
4. 剩下情形取 $`\delta=0`$。也就是 $`\mathcal A`$ 上的信道奇异。

这里奇异指逐列比较正值，不指矩阵的秩。$`E`$ 由线性规划给出。**严格次优行 $`d_x>0`$ 不进入 (3)**，但上界不能事先删掉它们。

**已有结果与问题。** [Tomamichel–Tan，定理 1 与备注 1](https://arxiv.org/pdf/1212.3689#page=4) 给出正色散下的半对数上界；其第 5 页还说明了由正反向条件方差给出的匹配下界。[Altuğ–Wagner 2013，第 1 页与定理 1](https://arxiv.org/pdf/1309.5126#page=1) 提出两个极端是否为仅有的可能，并对对称信道证得二分；该文还讨论了非对称奇异信道的固定组成限制。另见[两位作者 2019 年的对称信道工作](https://arxiv.org/pdf/1908.11419#page=3)。以下正色散例回答**上述 2013 年引言提出的两端是否穷尽**这个问题，不反驳对称信道结论，也不以问题在当时的状态推断此后的优先权。证明不给组成加限制，尤其不把逐类型界相加。

## 2. 七个输出，三种系数

输出分成 $`B_0,B_1,B_2`$，大小依次为 $`1,2,4`$，$`Q`$ 为七点等概率分布。先取全部八行：每行从每组各选一点，在三个选中点给概率 $`1/7,2/7,4/7`$，其余为零。均匀选行得到 $`Q`$。再考虑以下两种各添一行的办法：

- **表甲**：不添行。
- **表乙**：添一行，把 $`2/7`$ 放在 $`B_0`$ 的一点，把 $`1/7,4/7`$ 放在 $`B_2`$ 的两个不同点。
- **表丙**：改为添一行，把 $`1/7,2/7,4/7`$ 全放在 $`B_2`$ 的三个不同点。

三张表的每一行都有同一个 $`I_x`$ 分布：以 $`1/7,2/7,4/7`$ 的概率取 $`0,\log 2,2\log 2`$。故
$$
              C=\tfrac{10}{7}\log 2,\qquad
              V_{\min}=V_{\max}=\tfrac{26}{49}(\log 2)^2>0 .
$$
确实各行对 $`Q`$ 的散度相同，$`Q`$ 可实现，故容量如上。新增行决不在达容量输入里出现：它不给 $`B_1`$ 质量，而全部老行在这组的总质量已恰为 $`Q(B_1)=2/7`$。于是 $`E`$ 都是老行，$`\mathcal A`$ 都含全部行，$`g`$ 在 $`B_i`$ 上为 $`i\log 2`$。乙的新增行有 $`W_xg=(10/7)\log 2`$，而 $`D_x`$ 不恒为零；丙的新增行有 $`W_xg=2\log 2`$。所以甲、乙、丙依次给
$$
                         \delta=0,\quad 1/4,\quad 1/2 .
$$
从乙看，整张表不奇异，不代表存在具有正反向条件方差的容量实现输入。这里的 $`1/4`$ 也不是零色散或错误率恰为一半造成的。

乙在 [Altuğ–Wagner 的定义 2](https://arxiv.org/pdf/1309.5126#page=2) 下不对称。要把输出列分块，使每块各列彼此为排列、各行也彼此为排列，含 $`B_1`$ 中某列的块只能由 $`B_1`$ 中的列组成（这些列恰有四个非零项，均为 $`2/7`$）。但新行在该块全零，有些老行则非零。若普通码的定义另要求码字互不相同，取 $`d=1`$，第 6 节的最大错误构造中每种码字的重数至多 $`1/(1-\varepsilon)`$，因为同串消息的成功概率之和至多一。每组只留一条，最大错误不增加，对数码量只损失 $`O(1)`$。

## 3. 输入面的代价与局部估计

以下小写 $`c`$ 和大写 $`K`$ 表示只依赖固定信道、错误率的正数，可逐行改变。对任一长度 $`n`$ 输入串，记 $`P`$ 为经验分布，置
$$
 \begin{split}
 h&=nPd_x,\qquad \Delta=\sqrt n\|PW-Q\|_1,\qquad s^2=nPv,\\
 k&=nP(\mathcal A\setminus E), \qquad s_*=\sqrt{nV_\varepsilon}.
 \end{split}
$$
严格次优位置数至多 $`K h`$。固定任意小常数 $`a>0`$，有
$$
        h+z(s_*-s)+a\Delta^2
             \ge c(h+\Delta^2+k/\sqrt n)-K .                       \tag{4}
$$
此式的常数也可依赖 $`a`$。

为证 (4)，写 $`\eta=\operatorname{sgn}z`$，包括零。对任一分布 $`P`$ 有
$$
  \eta(V_\varepsilon-Pv)
      \ \ge\ c\,P(\mathcal A\setminus E)
                       -K\big(\|PW-Q\|_1+Pd_x\big).
$$
事实上按照 $`PW-Q`$ 各分量的符号切开输入单纯形，在有限多个所得多面体顶点上验证即可。括号为零的顶点在 $`\Pi`$ 上，若左边还为零，则其支撑包含于 $`E`$，否则左边严格正。先选小 $`c`$，再选大 $`K`$ 处理其余顶点。每个多面体内各项都是仿射函数，从而有全局不等式。$`z\ne0`$ 时将其乘以 $`|z|\sqrt n/(\sqrt{V_\varepsilon}+\sqrt{Pv})`$，因 $`V_\varepsilon>0`$，再用 $`a\Delta^2`$ 和 $`h`$ 吸收 $`O(\Delta+h/\sqrt n)`$，即得 (4)。$`z=0`$ 时直接用 $`k/\sqrt n\le K(\Delta+h/\sqrt n)`$。有限个小 $`n`$ 只改变常数。

固定一条输入串，输出各位置独立。令
$$
       Z=\sum_{i=1}^n I_{x_i}(Y_i),\qquad
       T=\sqrt n\|\widehat Q-PW\|_1,\qquad
       U=\sqrt n\|\widehat Q-Q\|_1 ,
$$
$`\widehat Q`$ 为输出经验分布。$`Z`$ 均值 $`nC-h`$、方差 $`s^2`$。若 $`s^2\ge c_0 n`$，对每个长为一的区间 J 和 $`u\ge0`$，
$$
 \Pr_x(Z\in J,\ T\ge u)\le K n^{-1/2}e^{-c u^2}.                  \tag{5}
$$
下标 $`x`$ 也用于整串。还可把 $`T`$ 换成下式（或取两者最大）：
$$
        T'=\frac{|\sum_{i\in L}f_i(Y_i)|}{\sqrt{|L|}},
$$
其中 $`L`$ 是任一非空固定位置集，$`f_i`$ 一致有界且各自在本行均值为零。空集则取 $`T'=0`$。常数可依赖 $`c_0`$ 和函数界。

证明：将位置分成两部分，每部分得分方差至少 $`c_0n/3`$。这对充分大 $`n`$ 可行，因为各行方差有界。若偏差大，则在某部分相应中心化和已大，按原总长计至少达到阈值的一半，输出频率可逐列处理。对该部分用有界独立和的指数尾界，再固定它，由另一部分的 Berry–Esseen 不等式给单位区间 $`O(n^{-1/2})`$。同理，在独立同分布 $`Q`$ 的输出下，若 $`\operatorname{Var}_Q g>0`$，取 $`G=\sum_i g(Y_i)`$，则
$$
           Q^n\{G\in J,\ U\ge u\}\le K n^{-1/2}e^{-cu^2}.          \tag{6}
$$
$`E`$ 奇异时，混合任一 $`P_0\in\Pi_z`$ 可知 $`Q g=C`$，$`\operatorname{Var}_Q g=P_0v`$。特别地 $`z=0`$ 时取到 $`V_{\max}`$，且这时奇异意味着所有 $`P\in\Pi`$ 的方差相同。

## 4. 同一个名单只能花一次

令 $`b=n^\delta`$，$`N=M/d`$，固定一个稍后选大的常数 $`B>0`$，置
$$
                      \tau=nC+zs_*+B .
$$
若 $`\delta<1/2`$，在正概率路径上定义
$$
          \Lambda=4\log(1+|Z-G|/b).
$$
若 $`\delta=1/2`$，直接置 $`\Lambda=0`$，不需定义 $`G`$。选一固定的小常数 $`a>0`$。一对消息和输出称为低分，若
$$
                         Z\le\tau+a U^2-\Lambda .                 \tag{7}
$$
给定输出时，$`G,U`$ 不依赖消息，$`Z`$ 则依赖。对任一码本及名单，平均后有
$$
             \Pr\{\text{成功且低分}\}
                           \le K e^\tau N^{-1} b/\sqrt n .         \tag{8}
$$
这一步不限制真实输入类型。

当 $`b=\sqrt n`$，对每个输出最多 $`d`$ 项，按 $`Q^n`$ 换测度即可，因为 $`Q^n`$ 下 $`\mathbb E e^{aU^2}`$ 一致有界。其余情况写 $`A=\tau+aU^2`$。对低分项，
$$
  e^Z\le K e^A(1+|G-A|/b)^{-2}
       \le K e^\tau e^{2aU^2}(1+|G-\tau|/b)^{-2}.                 \tag{9}
$$
第一步用 $`1+|G-A|/b\le(1+|G-Z|/b)(1+A-Z)`$，其中 $`A-Z\ge4\log(1+|G-Z|/b)`$；第二步只吸收 $`(1+aU^2)^2`$。右端对所有消息相同。$`a`$ 足够小时，(6) 表明 $`Q^n`$ 下在任一长为一的 $`G`$ 区间上，$`e^{2aU^2}`$ 的积分为 $`O(1/\sqrt n)`$。求和得到 (8)。这里并未按消息或类型分别分配 $`d`$ 个名额。

**真路径的高分概率。** 先取 $`s^2\ge c_0 n`$，其中 $`c_0>0`$ 稍后固定。对 $`\delta=1/4`$，(3) 中的差在 $`k`$ 个位置内各自均值为零，在 $`E`$ 内为零，严格次优位置的总绝对贡献至多 $`K h`$（仍按 $`I_x-g`$ 读差）。所以
$$
      |Z-G|\le K h+\sqrt k\,T',
$$
其中 $`T'`$ 属于 (5) 的情形。对 $`\delta=0`$，右端可删去第二项。由 $`\Delta\le U+T`$，非低分蕴涵
$$
 \begin{split}
  Z &> \tau+\tfrac a2\Delta^2
       -K-4\log(1+h+\sqrt{k/\sqrt n})-K(T^2+T'^2)\\
    &\ge nC-h+zs+B-K_1-K_2(T^2+T'^2).                              \tag{10}
 \end{split}
$$
第一行在 $`\delta=1/2`$ 时可直接取 $`T'=0`$；在 $`\delta=0`$ 时多减了一项而已。第二行用 (4)，将对数吸收。常数与 $`B`$ 无关。由 (5)，最后的随机损失只使上尾的概率上界增加 $`O(1/\sqrt n)`$：在固定门槛之下按距门槛的整数部分 $`j\ge0`$ 分段，代价为 $`O(e^{-c j}/\sqrt n)`$。再用一次 Berry–Esseen，
$$
           \Pr_x\{\text{非低分}\}
              \le\Phi\big(-z-(B-K_1)/s\big)+K_3/\sqrt n .          \tag{11}
$$
取 $`B`$ 足够大，$`n`$ 充分大后这不超过 $`1-\varepsilon-2/\sqrt n`$，因为 $`s\le K\sqrt n`$，$`\varphi(z)>0`$。$`\varphi`$ 为标准正态密度。

**避免方差下界的漏洞。** 还要统一处理 $`s^2<c_0 n`$。

- 若 $`V_{\min}>0`$，取 $`c_0<V_{\min}/2`$。紧性给 $`h+\Delta^2\ge c n`$，否则 $`P`$ 的某极限在 $`\Pi`$ 内且方差至多 $`c_0`$。由 (7)、$`\Lambda=O(\log(2n))`$、$`U^2\ge\Delta^2/2-T^2`$，非低分要求 $`Z`$ 超过其均值一个线性量，或 $`T\gg\sqrt n`$，概率指数小。
- 若 $`V_{\min}=0`$，则在本定理范围 $`z\ge0`$。$`z>0`$ 时，即使删去 $`aU^2`$，真分数要超均值至少 $`z s_*/2`$；Chebyshev 界在 $`c_0`$ 足够小时小于 $`(1-\varepsilon)/2`$。若 $`z=0`$，由第 3 节末尾 $`E`$ 不可能奇异，所以 $`\delta=1/2,\ \Lambda=0`$。只需估计 $`Z`$ 超均值 $`B`$ 的概率。若 $`s\le B/2`$，Chebyshev 给 $`1/4`$。若 $`s>B/2`$，因逐行中心三阶绝对矩至多常数乘本行方差，Berry–Esseen 给 $`\Phi(-B/s)+K/s`$。由 $`B/s<2`$ 及 $`s\le K'\sqrt n`$ 可取 $`B`$ 足够大使其至多 $`1/2-2/\sqrt n`$。

按此先定 $`c_0`$ 再定 $`B`$。若 $`\log N\ge\tau+\delta\log n+B'`$，再取固定 $`B'`$ 足够大，(8) 的代价不超过 $`1/\sqrt n`$。所有消息平均以后成功率严格小于 $`1-\varepsilon`$。这就是 (2) 的上界。

## 5. 反向看竞争者

取 $`P_0\in\Pi_z`$ 对 $`E`$ 各点都正，由有限多个见证取平均即可。令 $`v_0=P_0v>0`$；$`z\ne0`$ 时 $`v_0=V_\varepsilon`$，$`z=0`$ 时 $`E`$ 含有某个正方差行。下列分布用于独立产生每条码字：

- 第 1 节步骤 1 和 4 都直接用 $`P_0^{\otimes n}`$。
- 步骤 2 取 $`\mu_{x'}\ne0`$ 的行，步骤 3 取 $`D_{x'}`$ 不恒为零的行。它们均在 $`\mathcal A\setminus E`$。用
$$
       P_\lambda=(1-\lambda/\sqrt n)P_0+(\lambda/\sqrt n)\delta_{x'},
       \qquad Q_\lambda=P_\lambda W .                              \tag{12}
$$
步骤 3 固定 $`\lambda=1`$。步骤 2 在 $`[1,2]`$ 均匀抽一次 $`\lambda`$，再给整条串用 $`P_\lambda^{\otimes n}`$。**每个码字一次**，不对每一位重抽用量。以下取 $`n`$ 充分大。

对于固定的输出串 $`y^n`$，仍用 $`Z`$ 表示候选码字在它上面的得分，不可能转移记 $`-\infty`$。令 $`U=\sqrt n\|\widehat Q-Q\|_1`$。称输出典型，若 $`\|\widehat Q-Q\|_1\le c_1`$，其中 $`c_1>0`$ 足够小。我们将证对每个典型的输出、任意实数 $`u`$，独立竞争者满足
$$
             \Pr_{\rm code}\{Z\ge u\}
                         \le K b^{-1} e^{-u+K U}.                  \tag{13}
$$
对每个给定的输入抽样分布 $`P_\lambda`$，输出 $`y^n`$ 的后验使各位输入条件独立，单个字母的概率为
$$
                  P_\lambda(x)W_x(y)/Q_\lambda(y).
$$
此处直接使用 $`P_0`$ 的情形，也约定 $`Q_0=Q`$。换回先验，正得分支的权重乘子为
$$
           e^{-Z}\frac{Q_\lambda^n(y^n)}{Q^n(y^n)}
                         \le e^{-Z+K U}.                          \tag{14}
$$
这是用 $`\log(1+u)\le u`$ 及 $`\sum_y(Q_\lambda(y)-Q(y))=0`$ 得到的。这里正得分支指似然为正，非要求 $`Z>0`$。在 $`[u,\infty)`$ 上逐个单位区间求和，故只需证明后验给任意单位区间的质量至多 $`K/b`$。有混合时是将**各自的后验按原来的 $`\lambda`$ 测度平均**，因为已经逐项提取了 (14) 的上界。

步骤 4 的 $`b=1`$ 无须估计。步骤 1 中某输出下后验得分方差严格正，典型串上该输出至少出现 $`cn`$ 次，故条件方差至少 $`cn`$，Berry–Esseen 给 $`K/\sqrt n`$。余下两个步骤中，以 $`G`$ 为基准，后验得分为
$$
 Z=G+\sum_i D_{x'}(y_i) B_i,\qquad
 \Pr(B_i=1)=\frac{\lambda W_{x'}(y_i)}{\sqrt n\,Q_\lambda(y_i)},   \tag{15}
$$
其中 $`B_i`$ 独立，若 $`W_{x'}(y_i)=0`$，该项定义为零。至少有一类输出出现 $`cn`$ 次、差非零且后验概率介于 $`c/\sqrt n`$ 与 $`K/\sqrt n`$ 之间。总方差因此在 $`[c\sqrt n,K\sqrt n]`$，Berry–Esseen 给单位区间概率 $`O(n^{-1/4})`$，足够处理步骤 3。

步骤 2 还需再省一半对数宽度。写 $`m_\lambda`$ 为 (15) 的条件均值，直接求导有
$$
 \frac{d m_\lambda}{d\lambda}
  =\sqrt n\sum_{y:W_{x'}(y)>0}
      \widehat Q(y)D_{x'}(y)\frac{W_{x'}(y)Q(y)}{Q_\lambda(y)^2}
  =\sqrt n\big(\mu_{x'}+O(c_1+n^{-1/2})\big).
$$
取小 $`c_1`$，此导数不换号且绝对值至少 $`c\sqrt n`$。在典型串中把上面那类输出等分到两组，其他位置任意分配。每组单位区间概率都是 $`O(n^{-1/4})`$，方差至多 $`K\sqrt n`$。若 $`Z\in J`$，某一组离其均值至少 $`\operatorname{dist}(m_\lambda,J)/2`$。对它用 Chebyshev，对另一组用单位区间界，故
$$
 \Pr_{\rm post,\lambda}(Z\in J)
     \le \frac{K n^{-1/4}}{1+n^{-1/2}\operatorname{dist}(m_\lambda,J)^2}.
$$
对 $`\lambda`$ 积分并换元到 $`m_\lambda`$，即得所需的 $`O(n^{-1/2})`$。由此 (13) 全部成立。

## 6. 真消息与删码

现取 $`\tau=nC+zs_*-B`$，其中 $`B>0`$ 是待定的大常数。固定一条真码字，信道平均后的过线率记作 $`p(x)=\Pr_x\{Z\ge\tau\}`$。按上节的抽样分布，对码字取期望后有
$$
   \mathbb E_{\rm code}\left|p(x)-
             \Phi\!\left(\frac{nC-\tau}{\sqrt{n v_0}}\right)\right|
                                  \le K/\sqrt n .                 \tag{16}
$$
事实上，条件于抽样参数，所有可能的真输入都在 $`\mathcal A`$ 内，故固定码字后的真得分均值恒为 $`nC`$。经验方差参数 $`Pv`$ 离 $`v_0`$ 的期望绝对差是 $`O(1/\sqrt n)`$，其中 (12) 的均值变化也只有这个量级。$`Pv<v_0/2`$ 的概率指数小。其余串用 Berry–Esseen 及高斯分布函数对方差参数的一致 Lipschitz 界即可。这里及下面的误差常数独立于固定的 $`B`$，充分大的 $`n`$ 可依赖 $`B`$。

抽 $`2M`$ 条独立的码字。解码器列出得分最高的 $`d`$ 条消息，平手按固定顺序。取
$$
                     M=\left\lfloor d e^\tau b\right\rfloor .
$$
由于 $`V_\varepsilon>0`$，有 $`C>0`$，故对充分大 $`n`$，$`M\ge d`$。每条消息只算过线以后仍未入选的概率，称此为竞争损失。对真输入、竞争者和输出平均后，输出不典型的概率指数小，因为给定真输入的抽样参数，输出为独立同分布且分布距 $`Q`$ 为 $`O(n^{-1/2})`$。在典型输出上，按 (13) 计超过或追平的竞争者，再除以 $`d`$，得到期望竞争损失的上界
$$
        K \mathbb E_{\rm true}
              [ e^{K U-(Z-\tau)};\ Z\ge\tau]+O(e^{-c n})
                                  =O(1/\sqrt n).                  \tag{17}
$$
最后一步，在给定真输入抽样参数下，输入输出对逐位独立同分布，$`Z`$ 的逐位方差一致远离零。与 (5) 同样分两半，对输出频率以 $`Q_\lambda`$ 为中心作浓缩，而 $`\sqrt n\|Q_\lambda-Q\|_1=O(1)`$。所以 $`Z`$ 在任一长为一区间内时，连同 $`e^{K U}`$ 的期望也为 $`O(1/\sqrt n)`$，逐段求和即得。这是**真路径**的估计，不是把 (13) 的后验再用一次。

将每条消息的竞争损失和 (16) 中的绝对差相加。存在一个确定的码本使合计代价的消息平均不大于 $`K/\sqrt n`$，其中至少 $`M`$ 条消息的代价不大于 $`2K/\sqrt n`$。只留这些消息中的 $`M`$ 条，重新在保留者中依原顺序选前 $`d`$ 名，竞争损失不会增加。最小成功率因此至少为
$$
            \Phi\big(-z+B/\sqrt{n v_0}\big)-2K/\sqrt n .
$$
$`z=0`$ 时这里不要求 $`v_0=V_{\max}`$。取 $`B`$ 足够大，使上式不低于 $`1-\varepsilon`$。这给出 (2) 所需下界。

## 7. 色散为零的边界

为明确判据没有漏掉哪个固定错误率，把 $`V_\varepsilon=0`$ 的位置也列出。

若 $`\varepsilon<1/2`$，或者 $`V_{\max}=0`$ 且 $`\mathcal A`$ 中每一行的 $`v_x=0`$，则
$$
                        \log(M^*/d)=nC+O(1).                       \tag{18}
$$
这里前提仍是 $`V_\varepsilon=0`$。下界选一份 $`Pv=0`$ 的达容量输入律，独立抽码字。真得分恒为 $`nC`$，固定输出上的竞争者过线概率至多 $`e^{-nC}`$，因为其似然比对随机输入的均值为一。取 $`M=\lfloor c d e^{nC}\rfloor`$，先取 $`2M`$ 条消息、计竞争者再删半；$`c`$ 足够小即可。若 $`C=0`$，直接取 $`M=d`$。

上界：对任意真输入串，得分均值 $`nC-h`$。固定充分大 $`B`$，若 $`\varepsilon<1/2`$，$`Z>nC+B`$ 的真概率一致低于 $`1-\varepsilon`$ 一个正常数：$`s\le B/2`$ 时用 Chebyshev，其余用 $`\Phi(-B/s)+K/s`$。第二种情形 $`s^2\le K h`$，所求概率至多 $`Kh/(B+h)^2`$，可小于任意固定正数。剩下的低分成功率按名单计数至多 $`e^{nC+B}/N`$，得到 (18)。

唯一未由本篇独立证明覆盖的是 $`V_{\max}=0`$、存在 $`x\in\mathcal A`$ 有 $`v_x>0`$，且 $`\varepsilon\ge1/2`$。这是通常所称的 exotic 情形的后半段。直接接用同系列 [A quarter logarithm at half error，定理 1](a-quarter-logarithm-at-half-error.md)，写
$$
       \rho=\min_{t_x\ge0,\ \sum_{x\in\mathcal A}t_xv_x=1}
       \left\|\sum_{x\in\mathcal A}t_x(W_x/Q-1)\right\|_{L^2(Q)}^2 .
$$
则平均或最大列表错误下
$$
 \log(M^*/d)-nC=
 \begin{cases}
    \tfrac14\log n+O(1),& \varepsilon=1/2,\\
    \tfrac34 z(nz/(2\rho))^{1/3}+\tfrac13\log n+O(1),&
                                            \varepsilon>1/2 .
 \end{cases}                                                       \tag{19}
$$
此处只转述所引结果，不把它作定理 1 的输入。特别应区分两个来源不同的四分之一：式 (19) 的半错特例与表乙的正色散全内点现象。本文不讨论误差随块长趋近端点、反馈、输入费用或常数项的极限。
