# 把码长平均掉：格点消失以后，哪些信道还会跳？
## When logarithmic averaging erases the lattice and when the limit jumps

*纸面候选证明。未经外部评审或机器形式化，不作优先权判断。*

**Abstract.** Above the entropy of the normalized column maxima we normalize a power of the optimal worst-message success probability. Its logarithmic average gives the same continuous packing functional whether the channel is lattice or nonlattice. The identity is exact at the level of profiles: one has to average the inverse of the count, not invert its mean. We give the full limiting law, the resonant alternatives for ordinary averaging and the polynomial prefactor that cancels the phase drift. As a function of the channel the recovered functional is lower semicontinuous, with a pointwise one-sided Hölder bound. We characterize all jumps by the incidence of simultaneous maximizers and a finite capacity test. At every jump, nonlattice rational perturbations can reach the full truncation bound.

**问题。** 两种极限都很自然。把同一张信道表越用越长，可以让不同的码长按对数尺度平均；把表本身多写几位，则是在逼近它的转移概率。这两种操作并不总能互换。

例如给三个输入分别分配互不相交的 1、2、3 个输出，在各自的支撑上均匀。即使输出串的对数概率差已经没有共同格距，上界仍差一个常数因子。把第三行改得稍微不均匀，反而能让这个因子变成一。问题并不在有理数与无理数之别，三行都可以用有理数。

下面先求哪一种平均恰好恢复连续模型，再确定这个模型在哪里不连续。

## 1. 归一化与主结果

固定有限离散无记忆信道 W，无输入约束，无反馈。输入串由消息确定，允许重名；每个输出串确定一张至多含 d 个不同消息的名单。长 n、M 条消息，$`1\le d\le M`$，用 $`P_n`$ 表示最优码在**最差消息**上的正确入列概率。输出有 m 列，假设每列有正转移。以自然对数写
$$
     a_i=\max_x W_x(i),\quad J_i=-\log a_i,\quad q_i=a_i/\sum_j a_j .
$$
假设 q 不均匀。固定斜率 $`0<\beta<1`$，置
$$
 \pi_i=\frac{e^{-\beta J_i}}{\sum_j e^{-\beta J_j}},\quad
 R=H(\pi),\quad \mu=\sum_i\pi_i J_i,\quad
 \sigma^2=\sum_i\pi_i(J_i-\mu)^2 .
$$
这恰好给出 $`H(q)<R<\log m`$，斜率由速率唯一确定。令 $`N_n=M/d`$，取任意满足下式的整数码量和名单大小：
$$
 \log N_n=nR+\gamma\log n+\xi+o(1),
 \qquad \gamma,\xi\in\mathbb R\ \text{固定}.
                                                                    \tag{1}
$$
特别可取 $`d=1,\ M=\lfloor e^{nR}\rfloor`$。研究
$$
             Y_n=\sqrt{2\pi n}\,\sigma\, N_n e^{-nR}
                                      e^{n\beta\mu} P_n^\beta .       \tag{2}
$$
这里公式中圆周率 $`\pi`$ 与字母分布由上下文区别。

称两不同列为**共行对**，若某一输入在这两列同时取到列最大值。E 为全部这样的无序对。设
$$
 \Omega=\langle J_i-J_j:\text{所有列对}\rangle_{\mathbb Z},\qquad
 \Lambda=\langle J_i-J_j:\{i,j\}\in E\rangle_{\mathbb Z}.
$$
$`\Omega`$ 稠密时称非格型，否则 $`\Omega=h\mathbb Z,\ h>0`$，称格型。后一个群 $`\Lambda`$ 允许是零群。

第 2 节的 $`\mathcal F(W,\beta)`$ 是在实线上装包的值，**即使 W 有格距，也仍用连续资源**。另置
$$
         \mathcal L(W,\beta)=
             [\beta(1-\beta)\mathcal F(W,\beta)]^{1/\beta}
                           \ \in(0,1].
$$
非格型的 $`\mathcal L`$ 正是 $`P_n`$ 除以逐输出截断上界的极限。格型则由下面的平均恢复。

**定理 1（消去格点）。** 非格型时 $`Y_n\to\mathcal F(W,\beta)`$。格型时设
$$
    \omega=(J_1-\mu)/h,\qquad \lambda=(\gamma+1/2)/\beta .
$$
只要 $`\omega`$ 无理或 $`\lambda\ne0`$，就有
$$
          \lim_{B\to\infty}\frac1{\log B}
                         \sum_{n\le B}\frac{Y_n}n
                         =\mathcal F(W,\beta).                       \tag{3}
$$
对任意 W，未修正的指数码量 $`\gamma=0`$ 总符合结论。第 3 节给出整个分布。若 $`\omega`$ 有理而 $`\lambda\ne0`$，普通算术平均一般不能代替 (3)；若 $`\omega`$ 有理且 $`\gamma=-1/2`$，则连对数平均也改为有限相位平均。两类差别都能在同一张只有两行的表上出现。

**定理 2（恢复出的极限何时跳跃）。** 在同样大小的随机矩阵空间中，取逐项最大范数，允许零转移变正。固定斜率。每张 W 都有 $`C,c>0`$，使对充分近的 $`W'`$ 有
$$
      \mathcal L(W',\beta)
         \ \ge\ \mathcal L(W,\beta)-C\|W'-W\|^c .                   \tag{4}
$$
不连续的充要条件是下列两条**同时**成立：

* E 至少有两个不同的对，或有一对满足 $`a_i=a_j`$；
* $`\mathcal L(W,\beta)<1`$，等价的有限检验见第 4 节。

每个连续点都有与 (4) 对应的双侧 Hölder 估计。每个不连续点都有趋于它的**有理、非格型**信道，其 $`\mathcal L`$ 全等于一。正则性也适用于 $`\mathcal F`$，惟满值换成 $`1/[\beta(1-\beta)]`$。各 Hölder 断言是以所给 W 为中心，并非对整个邻域中任意两点给共同常数。

**定理 3（改变速率）。** 固定 W，若某斜率下 $`\mathcal L=1`$，则每个更大而小于一的斜率下也是一。若 $`\Lambda=0`$ 则从不为一；若 $`\Lambda\ne0`$，则至少在靠近一的整段斜率上为一。也就是说，满值对应的速率在本区间中一定与熵端相接。对格型逐个固定的截断相位，达到一也随斜率增大而保持。

下文只用两篇前件。为明确其接口：

* [A · A singular staircase in the minimum success of list codes](a-singular-staircase-in-the-minimum-success-of-list-codes.md)，定理 1 与 §2 给出极限值函数，定理 3 用于平均的反例。
* [T · When the truncation bound is sharp above entropy](when-the-truncation-bound-is-sharp-above-entropy.md)，§2 (5)–(8) 是局部计数，定理 1 是逐相位的取满判据。

## 2. 为什么平均的是这个幂？

用 $`J(Y)`$ 记串 Y 的各位 J 之和。设
$$
    b(z)=\min(1,e^{-z}),\qquad
    \sum_{|Y|=n} b(J(Y)-x_n)=N_n,\qquad
    \widehat P_n=e^{-x_n}.
$$
充分大时根唯一，且 $`P_n\le\widehat P_n`$，因为每条消息要达到一个门槛，给它的全部输出串的列最大值乘积除以门槛、逐项截在一以后，总和仍至少为一。

对连续标号 0 或正格距 h，写
$$
 \nu_0(dz)=e^{\beta z}dz,\qquad
 \nu_h=h\sum_{j\in\mathbb Z}e^{\beta jh}\delta_{jh}.
$$
模式 p 由一条输入串 X 和若干条两两不同、与 X 等长的输出串 $`Y_j`$ 组成；长度至少一，转移 $`w_j=W^{|X|}(Y_j\mid X)`$ 皆正。以平移 s 放这个模式，各角色消耗坐标 $`z_j=s+J(Y_j)`$ 上各一份资源，重复照计；得分 $`e^{-s}w_j\le e^{-z_j}`$。写
$$
 \begin{split}
 F_h(t)&=\sup\sum_p\alpha_p(\mathbb R),\qquad
 T_h(c)=\sup\{t>0:F_h(t)\ge c\},\\
 \alpha_p&\ge0,\quad e^{-s}\sum_jw_j\ge t\quad
          (\alpha_p\text{ 几乎处处}),\qquad
 \sum_{p,j}(\tau_{J(Y_j)})_*\alpha_p\le\nu_h ,
 \end{split}                                                        \tag{5}
$$
$`\alpha_p`$ 为 Borel 测度，$`\tau_u(s)=s+u`$。下标取零时不论 W 是否格型，均以同一套模式、连续资源做 (5)，得到
$$
       \mathcal F=F_0(1),\qquad F_0(t)=t^{-\beta}\mathcal F.
$$
后式由平移即得。单项精确取得列最大值、逐项截断收费，分别给出
$$
            1/\beta\le\mathcal F\le C_0:=1/[\beta(1-\beta)].
$$
格型的 $`F_h(t)\asymp t^{-\beta}`$，且
$$
       F_h(e^ht)=e^{-\beta h}F_h(t),\qquad
       T_h(e^{-\beta h}c)=e^h T_h(c).                               \tag{6}
$$
这里与 [A] 相比，格点的资源和需求一起乘了 h。

在格型置
$$
 \delta_n=nJ_1-x_n\bmod h\in[0,h),\qquad
 C_h(\delta)=\int b(z+\delta)\,d\nu_h
   = h\left(\frac1{e^{\beta h}-1}
         +\frac{e^{-\delta}}{1-e^{-(1-\beta)h}}\right)
           \quad(0\le\delta\le h).
$$
非格型取 $`h=\delta_n=0`$。由 [A] 定理 1，利用斜率随速率连续且极限函数联合连续，
$$
    e^{x_n}P_n=L(\delta_n)+o(1),\qquad
    L(\delta)=e^{-\delta}T_h(C_h(\delta)).                          \tag{7}
$$
这里和以下，固定的 $`\beta`$ 在符号中省去；非格型 $`L(0)=\mathcal L`$。格型的 L 两端相等。

令 $`y_n=x_n+\delta_n`$。用固定的 $`\pi`$ 换测度：
$$
 N_n e^{-nR}=e^{\beta(y_n-n\mu)}
                 \mathbb E_\pi\left[e^{\beta(J(Y)-y_n)}
                                      b(J(Y)-y_n+\delta_n)\right].
$$
由 [T] §2，$`y_n=n\mu+O(\log n)`$：在该节 (6) 中用对应 $`N_n`$ 的斜率，均值改变 $`O((\log n)/n)`$ 即可。期望乘 $`\sigma\sqrt{2\pi n}`$ 等于 $`C_h(\delta_n)+o(1)`$；确实，[T] (8) 应用于固定中心窗，单位段上界与两端指数尾使窗可任意扩大；格型时 $`y_n`$ 恰在实际格上。故
$$
 \begin{split}
     Y_n&=C_h(\delta_n)\,T_h(C_h(\delta_n))^\beta+o(1),\\
     y_n-n\mu&=\lambda\log n+\xi/\beta
       +\beta^{-1}\log\left(\sigma\sqrt{2\pi}/C_h(\delta_n)\right)+o(1).
 \end{split}                                                       \tag{8}
$$
非格型首式即给定理 1。以下本节假设格型。

**连续资源的分解。** 真正把对数平均与连续值接起来的是恒等式：对任意 $`c_*>0`$，
$$
 \mathcal F=\frac1h\int_0^h e^{\beta s}F_h(e^s)\,ds
     =\frac1{\beta h}\int_{e^{-\beta h} c_*}^{c_*}T_h(c)^\beta\,dc .
                                                                    \tag{9}
$$
证明第一式。组内任两坐标相差 h 的整数倍。连续方案里每个非零模式的平移测度都有密度，因为取任一角色，其坐标测度受连续资源所控。按坐标模 h 的余数 $`s\in[0,h)`$ 分开。对几乎每个 s，平移减 s 后，各格点可用量是格型标准量的 $`e^{\beta s}/h`$ 倍，门槛变为 $`e^s`$。可数个模式、格点只产生一个零测例外集。积分即给上界。反过来把余数区间细分，在每段用右端所需门槛的近优格方案，各 s 处乘 $`e^{\beta s}/h`$ 再平移回去，积分即可。用单调函数的可积性令网格和取优误差趋零。

证明第二式。写 $`t=e^s`$，在积分中把 $`F_h(t)`$ 写成对 $`0<c<F_h(t)`$ 的长度。改用 $`0<t<T_h(c)`$，两集合只差沿单调图的零测部分。把 c 轴分成
$$
       e^{-j\beta h}(e^{-\beta h}c_*,c_*],\quad j\in\mathbb Z.
$$
每段作 $`c=e^{-j\beta h}c',\ t=e^{jh}t'`$ 的换元，(6) 使约束变为 $`t'<T_h(c')`$，而 $`t^{\beta-1}dt\,dc`$ 的缩放因子正好抵消。原来 $`1\le t<e^h`$ 的区间现在随 j 铺满正半轴。对 $`t'`$ 积分即得。

特别地，取 $`c_*=C_h(0)`$，以 $`\delta`$ 换元，
$$
        \mathcal L^\beta=
        \frac{1-\beta}{1-e^{-(1-\beta)h}}
             \int_0^h e^{-(1-\beta)\delta}L(\delta)^\beta\,d\delta .
                                                                    \tag{10}
$$
这说明连续模型并非把相位等概率抽取后直接平均相对成功率。也说明 $`\mathcal L=1`$ 当且仅当全部相位均有 $`L(\delta)=1`$。

## 3. 分布、共振和删不掉的振荡

以下仍是格型。以
$$
   c(s)=\sigma\sqrt{2\pi}\,e^{-\beta s},\qquad
   g(s)=c(s)\,T_h(c(s))^\beta
$$
定义一个周期 h 的连续函数。周期性由 (6)，连续性由 (7) 中 L 连续、$`C_h`$ 严格单调且扫过整整一个乘法周期得到。由 (8)，
$$
    Y_n=g\left(nh\omega-\lambda\log n-\xi/\beta\right)+o(1).
                                                                    \tag{11}
$$
确实，$`y_n\equiv nJ_1\bmod h`$。这一步说明对数漂移来自何处：局部概率有 $`1/\sqrt n`$，而逆指数的导数给出 $`1/\beta`$。

**对数权。** 对任意连续测试函数 $`\psi`$，若 $`\omega`$ 无理或 $`\lambda\ne0`$，则
$$
       \frac1{\log B}\sum_{n\le B}\frac{\psi(Y_n)}n
           \longrightarrow \frac1h\int_0^h\psi(g(s))\,ds .          \tag{12}
$$
因为对周期连续函数 $`\psi\circ g`$ 只需检查各非零整数频率 j。若 $`j\omega`$ 不为整数，指数和
$`\sum_{n\le B}e^{2\pi ijn\omega}n^{-1-2\pi ij\lambda/h}`$
由分部求和一致有界。若 $`j\omega`$ 为整数，必有 $`\lambda\ne0`$，与从一到 B 的积分相差 $`O(1)`$，积分本身也有界。这里使用三角多项式的一致逼近。取恒等测试，变量换成 $`c(s)`$，(9) 给出 (3)。

**算术权。** 若 $`\omega`$ 无理，再由分部求和，(12) 左侧换成普通算术平均也成立：去掉 $`1/n`$ 后非零频率部分和为 $`O_j(1+\log B)`$。若 $`\omega`$ 是分母为 l 的既约有理数，置
$$
       g_\psi(s)=\frac1l\sum_{j=0}^{l-1}\psi(g(s+jh/l)).
$$
则
$$
 \frac1B\sum_{n\le B}\psi(Y_n)=
       \int_0^\infty e^{-u}g_\psi(-\lambda\log B-\xi/\beta+\lambda u)\,du
          +o(1).                                                    \tag{13}
$$
按模 l 分解 n，在 $`n/B\in[\epsilon,1]`$ 上是等度连续的一族 Riemann 和；再取 $`u=-\log(n/B)`$，最后放掉任意小的 $`\epsilon`$。$`\lambda=0`$ 时两种平均都是 $`g_\psi(-\xi/\beta)`$，对数权一侧只须对每个剩余类求调和和。

$`\lambda\ne0`$ 时 (13) 的极限点恰为右侧积分把初相遍历一周的全部取值，因为 $`\log B`$ 趋于无穷而相邻差趋于零。积分为常数当且仅当 $`g_\psi`$ 为常数：每个傅里叶系数只乘以非零因子 $`(1-2\pi ij\lambda/h)^{-1}`$。尤其，算术权的**分布**收敛当且仅当 g 为常数。若每个测试下 $`g_\psi`$ 都为常数，则各 s 所见的 l 元多重集不变，连续的 $`g(s)`$ 一直取值于同一有限集合，故恒定。反向立即成立。

**两行反例。** 取两个支撑不交的均匀输入行，支撑大小 2、4。此时 $`h=\log2`$。取 $`\beta=\log(4/3)/\log2`$，较大支撑在 $`\pi`$ 下的总概率为 $`3/5`$。以较小支撑中的列为第一列，得 $`\omega=-3/5`$。[A] 定理 3 表明 $`T_h(C_h(\delta))`$ 在满测度的开集上局部常值，且 $`C_h`$ 在一周上双 Lipschitz。因此
$$
               g'(s)=-\beta g(s)<0\quad\text{几乎处处}.
$$
取 $`\psi`$ 恒等，$`g_\psi`$ 也满足同一微分式几乎处处，故非常数。于是 $`\gamma=0`$ 时连**均值**的普通极限也不存在；$`\gamma=-1/2`$ 时均值存在却依赖 $`\xi`$，不能全等于 (3)。两种情形都能取普通码：只须将 $`\exp(nR+\gamma\log n+\xi)`$ 取整即可。上述微分式不是绝对连续意义下的方程，不能从它错误推出 g 在整周上递减。

## 4. 连续模型的满值检验和斜率单调性

若 $`\Lambda=0`$ 则 $`\mathcal L<1`$；若 $`\Lambda`$ 稠密则 $`\mathcal L=1`$。其余情形写 $`\Lambda=D\mathbb Z,\ D>0`$，令
$$
  r=e^{-D},\quad t=r^{1-\beta},\quad
  K=\lceil(1-\beta)/\beta\rceil .
$$
此处 t 为几何比，不是 (5) 的门槛。$`\mathcal L=1`$ 的充要条件为：对每个 $`1\le w\le 1/r`$ 都有
$$
  \left((1-t)w r^{-\beta j}\right)_{0\le j<K}
    \in\operatorname{conv}
    \left\{z\in\mathbb Z_{\ge0}^{K}:\sum_{j<K} z_j r^j\le w\right\}.
                                                                    \tag{14}
$$
这正是 [T] 定理 1 的整圆版本，$`w=e^\delta`$。为说明接口，在非格型直接用 [T] 和 (7)。格型由 (10) 须且只须所有相位取满，每个相位都能实现为子列极限，例如 (11) 之前的相位式取 $`\gamma=0`$，相位在圆上稠密，且 $`C_h`$ 从一端到另一端恰变 $`e^{-\beta h}`$ 倍。将 [T] 的相位集并起来便得整圆。此时 $`\Lambda=0`$ 即使有共行对也不能在整圆上通过整数条件。端点 $`w=1/r`$ 可由左极限和闭的容量约束得到。检验是有限的：只需在坐标 $`z_j\le r^{-j-1}`$ 内列出向量，按其占用量切成有限段，每段检验线性左侧的两个端值，区分左极限和含等号的档。

给出 (14) 关于 $`\beta`$ 的一个后果。对固定 $`w\ge1`$，称一列非负随机整数 $`Z_j`$ 为满装，若
$$
   \sum_{j\ge0}r^j Z_j=w\quad\text{几乎必然},\qquad
   \mathbb E Z_j=(1-t) w r^{-\beta j}\quad(j\ge0).
                                                                    \tag{15}
$$
(14) 对这个 w 成立当且仅当有满装。将满装截到前 K 档，取期望就得 (14)。反过来，先取凸组合给出的头部，若已经分配了前 j 档，空容积 V 的期望为 $`wt^j`$。对 $`j\ge K`$，
$$
             \mathbb E\lfloor V/r^j\rfloor
              \ge wt^j/r^j-1\ge (1-t)wt^j/r^j ,
$$
因为 $`wt^{j+1}\ge r^j`$。按固定比例随机取整份上限或取零，恰能做到所需期望。逐步续接，最终空容积非负而期望为零。另若 $`w\ge1/r`$，此论证从第零档就可开始，满装自动存在。

取 $`\beta'>\beta,\ t'=r^{1-\beta'}>t`$。几何概率列 $`(1-t')t'^i`$ 是 $`(1-t)t^i`$ 与下列移位概率的卷积：
$$
      p_0=\frac{1-t'}{1-t},\qquad
      p_j=\frac{1-t'}{1-t}(t'-t)t'^{j-1}\quad(j\ge1).
$$
按这个概率抽 j，取容量 $`w/r^j`$ 在旧斜率的满装，将全部档号加 j。$`j=0`$ 时有原假设，$`j\ge1`$ 时自动存在。新装仍满，按每档占总容积的期望比例作卷积，正得 (15) 对新斜率的要求。这不但对整圆成立，对每个 w 都成立，所以 [T] 中只检验某个相位集时也适用。零群时逐相位判据与斜率无关。最后，$`\beta\ge1/2`$ 时只验首档，只要 $`t\ge1/2`$ 就有 $`(1-t)w\le\lfloor w\rfloor`$，所有 w 都通过。非零群因此总有一段满值，定理 3 得证。

特别地，斜率留在内紧段时，若 $`\Lambda`$ 中有一个充分小的非零元素则 $`\mathcal L=1`$：稠密时已知，离散时 $`D`$ 足够小，K 有界，(14) 左边的坐标和不超过一，用空向量与单位向量即可。

## 5. 近优模式可以有多长？

剩下要证定理 2。以下只用连续资源。常数可依 W 与固定斜率；在需要控制长度时，用 $`\operatorname{poly}(1/\epsilon)`$ 表示存在固定 $`C,A>0`$ 使长度不超过 $`C\epsilon^{-A}`$。这里不要求从实数输入高效找出模式。

**引理 4。** 对每个固定 W 和充分小的 $`\epsilon>0`$，存在门槛至少 $`1-2\epsilon`$、总组量至少 $`\mathcal F-O(\epsilon)`$ 的可行方案，全部模式的长度为 $`\operatorname{poly}(1/\epsilon)`$。

先说两个可复用的操作。

**精确改差。** 若一个共行对给出 $`J_i-J_j`$，在一个新位置上填其取最大值的行，指定角色用 i，其余用 j，就可给这个角色单独加上该差，其他角色间的差不变，所有角色该位都是精确转移。交换 i、j 可以减。只要有共行对，另给每个角色两个新位置，指定者用 ij，其他用 ji，可保互异而不改相对坐标。给定各角色坐标的差后，由一次共同平移对准基准角色，即全部对准。若新旧串中各个角色的转移与名义概率之比相同，得分也就相同。

**截短清单。** 对门槛一的任意方案，取 $`K_0=C_1\log(1/\epsilon)`$，常数足够大。丢掉用到 $`z<-K_0`$ 的组，除去 $`z>K_0`$ 的各项，再除去单项得分 $`<e^{-2K_0}`$ 的项。第一步损失的组量至多 $`e^{-\beta K_0}/\beta`$。后两步除去的总得分至多
$$
        e^{-(1-\beta)K_0}/(1-\beta)+e^{-(2-\beta)K_0}/\beta .
$$
再丢掉因此损失得分超过 $`\epsilon`$ 的组。整个过程损失 $`O(\epsilon)`$ 组量，所留组只取首次够 $`1-\epsilon`$ 的前缀，故各有至多 $`B=2e^{2K_0}`$ 个角色，每个角色的转移与名义概率之比不少于 $`e^{-3K_0}`$。所有删取按预先固定的次序做即可，保留 Borel 可测。

**证明引理，离散或零群。** 在近优方案上先截短清单。一处转移若没有取得列最大，就要损失一个固定正的对数代价，因为 W 固定。故任一角色中此类位置至多 $`C_W K_0`$。对每一组，把全部此类位置的并集 U 照抄，至多 $`C_W B K_0`$ 位。余下位置每一位都精确，各角色与首角色在这些位置给出的 J 总差都在 $`\Lambda`$ 中，其绝对值至多 $`2K_0+2|U|\max_i J_i`$。若 $`\Lambda=D\mathbb Z`$，固定用各共行差写 D 的一种整数表示。按上述精确改差，至多再用 $`O_W(B^2 K_0+B)`$ 位即可保留全部总差与互异性。零群时无需改差；若连共行对也没有，U 之外每一位各角色本来就相同，U 已保互异。空串情形补一个共同的取最大位置。对准基准后得分和所用资源全不变。这证明这一支。

**证明引理，稠密群。** 这里若对原模式中出现的任意差逐个做精确重建，无法假定有任何多项式界。改为从头装。固定一个充分小的正数 $`D\in\Lambda`$，以及它的一种共行差整数表示，只让同组坐标沿 D 的整倍数变化。重项 $`z<0`$ 各自精确取满作单项组；轻项以 $`z=s+jD`$ 分解，$`0\le s<D,\ j\ge0`$。用第 4 节的 $`r,t,K`$，以及 $`w=e^s`$。即使 D 不是生成元，(14) 的单位向量方案也成立，因为只用 D 足够小。

对每个 s 取 (15) 的满装。每单位 $`ds`$ 给这些箱总组量
$$
                        e^{\beta s}/[(1-t)w].
$$
第 j 档消耗正是 $`e^{\beta(s+jD)}`$，每箱实际名义得分为 $`\sum_jZ_jr^j/w=1`$。只用前 $`L_0=C_2\log(1/\epsilon)`$ 档（取整），尾部平均损失 $`t^{L_0}\le\epsilon^2`$；舍掉损失大于 $`\epsilon`$ 的箱，至多损失 $`\epsilon`$ 比例。上述有限随机规则可测：头 K 档以各自期望为概率选一个单位向量，或留空，其后每档以目标期望除以上限期望作为取整份的概率，只有有限次 Borel 运算。所留每箱角色数至多 $`w r^{-L_0}`$，坐标差为 D 的整数倍且至多 $`L_0D`$，可用精确改差保证每个角色都精确、互异，耗用多项式长度。将可测的串和平移按 s 积分即为 (5) 的方案。初始轻组量积分为 $`1/(1-\beta)`$，重组量为 $`1/\beta`$，故损失 $`O(\epsilon)`$ 后足够。这完成引理。

## 6. 微扰与共同平移

记 $`\Delta=\|W'-W\|>0`$。所有旧正转移在相邻的表中仍有固定正下界，J 和旧正转移的对数只改 $`O_W(\Delta)`$。

**平移估计。** 若原方案搬到新表后，每个角色的坐标至多错 $`\kappa\in(0,1)`$，则给每个新组的共同平移再加一个在 $`[-\sqrt\kappa,0]`$ 上的均匀量。这样不降得分。在 y 处的新资源密度至多为
$$
  \frac1{\sqrt\kappa}
      \int_{y-\kappa}^{y+\sqrt\kappa+\kappa}e^{\beta z}\,dz
                   \le (1+C\sqrt\kappa)e^{\beta y}.                 \tag{16}
$$
因为一项能覆盖 y 时，原坐标必在这个扩大区间内，而每份新资源贡献的密度不超过 $`1/\sqrt\kappa`$。故统一缩小权重至多损失 $`O(\sqrt\kappa)`$ 的比例。这里只用各项平移的边缘分布，同组各角色的相对坐标必须原封不动。

先由 W 到 $`W'`$。用引理 4 的方案，长度上界 $`C\epsilon^{-A}`$。保留串与平移不动，坐标、单项对数得分至多各改 $`\kappa=C'\epsilon^{-A}\Delta`$。取 $`\epsilon=\Delta^{1/(A+2)}`$，则 $`\kappa=O(\epsilon^2)`$。用 (16)，门槛仍有 $`1-O(\epsilon)`$，总组量至少 $`\mathcal F(W,\beta)-O(\epsilon)`$。由 $`F_0`$ 的幂律，$`\mathcal F(W',\beta)\ge\mathcal F(W,\beta)-O(\epsilon)`$，这也给 (4)。

当 $`\mathcal L=1`$，这已经给出两侧。否则先考虑 E 为空或 E 只有一对 $`\{i,j\}`$ 且 $`J_i-J_j\ne0`$。需要把 $`W'`$ 的方案反过来搬回 W。**不能**直接对 $`W'`$ 用引理 4，因为它的常数可能发散。

对 $`W'`$ 的近优方案仅作截短清单。此步的常数与表无关。称 W 中未达列最大值的位置为坏位置，包括 W 的零格。所有坏位置在 $`W'`$ 下的实际与名义之比至多为统一 $`\rho<1`$；旧零格的比更只有 $`O_W(\Delta)`$。先取 $`\epsilon=\Delta^c`$，其中 c 为足够小的固定正数，使 $`e^{-3K_0}\gg\Delta`$（比值趋于无穷）。故任何所留角色都不会碰到旧零格。照抄坏位置并集 U 到 W，$`|U|=O_W(BK_0)`$，其中每位的对数比至多错 $`O_W(\Delta)`$。

在 U 之外，若无共行对则所有角色逐位相同。若只有上述一对，则对每个角色，这些位置相对首角色的 J 总差在 $`W'`$ 下形如
$$
                 n_l(J_i'-J_j'),\qquad
                 |n_l|\le C_W B K_0.                                \tag{17}
$$
这里 l 标识角色；右边括号用的是固定两列。界来自总差至多 $`2K_0`$、U 上的差至多 $`O_W(BK_0)`$，且固定两列的差离零。即使其中有些位置不再是 $`W'`$ 的精确位置，(17) 仍是列最大值的差，不能改用实际转移计算。在 W 按同一整数重建，保证互异性如引理 4。对准基准后，各坐标误差与每项对数得分的**下降量上界**均为 $`O_W(BK_0\Delta)`$：U 外原来付出的非负损失现在清零，不必求上界。转化规则对每个旧模式及其保留前缀可固定，重建时的平移只加常量。

进一步减小 c，使 $`BK_0\Delta=O(\epsilon^2)`$。再用 (16) 与连续幂律得
$$
           \mathcal F(W',\beta)\le
                      \mathcal F(W,\beta)+O_W(\Delta^c).
$$
这给出所需的另一个方向。

## 7. 一直跳到顶的有理表

只剩 E 有至少两对，或有一对等大的情形；此时 $`m\ge3`$（若仅两列且这一对等大，则 q 均匀）。我们可以在任意邻域内保留 E 而使**任两不同列对**的对数差在有理数上无关，并且保持全表有理。

先设没有一行同时取满全部列。为每列 i 选一个不同的素数 $`p_i`$。在每个 $`a_i`$ 的下方充分近处选正有理数 $`a_i'`$，使它在 $`p_i`$ 的赋值为一，在其他所选素数的赋值为零。为此只需取任意大的与全部这些素数互素的分母，让分子满足模各 $`p_j^2`$ 的固定合同条件。旧最大位置全填 $`a_i'`$，其余每行至少留有一格，把减去的质量补到非最大格中，仍有严格余量。用有理数分配这些格：先把保留格以外的非最大格向下近似，最后用保留格补齐行和。由于全部旧非最大格都有固定正的上方余量，充分近时确实可行。

若有一行取满全部列，$`\sum_i a_i=1`$，于是每行都相同。按上述办法先选有理正数，再以其总和归一，用作每一行。两列的比值不因归一改变。

在所选各素数处看赋值，每个列比给出的向量为两个不同单位向量之差。不同无序对给出的向量不成比例。因此两对的对数差有理无关，特别 $`\Omega'`$ 稠密。有两对共行时 $`\Lambda'`$ 也稠密，故 $`\mathcal L(W',\beta)=1`$。若只有一个共行对且原来等大，则新共行差非零且可任意小，由第 4 节末尾仍得同一结论。连同第 6 节，定理 2 得证。

**例。** 开头的三行表有 $`\log 2,\log 3\in\Omega`$，而 $`\Lambda=0`$。在每个坐标 z，需 $`\lceil e^z\rceil`$ 条完全等重的角色凑满一组；第二行重复使用总能给足互异角色。因此
$$
           \mathcal F=\int_{\mathbb R}\frac{e^{\beta z}}{\lceil e^z\rceil}\,dz
                                      < C_0 .
$$
这里甚至不必改变原有支撑。只把第三行改为
$$
              \left((1-2^{-j})/3,\ 1/3,\ (1+2^{-j})/3\right)
$$
（仅列出该行原来的三格），仍有 $`\log 2,\log 3\in\Omega'`$，且 $`\Lambda'`$ 含非零的任意小差。因此固定斜率后，对充分大的 j，极限相对值已是一。这与第 3 节两行例是不同的现象：前者的跳跃来自同组条目可以怎样改变重量；后者的振荡来自可用资源本身位于格点。
