# 熵门槛上的调和取整项
## The harmonic rounding term at the entropy threshold

*纸面候选证明。未经外部评审或机器形式化，不作优先权断言。*

**Abstract.** At the entropy threshold of the normalized column maxima of a finite channel, a single shared pair with unequal maxima gives exponentially small relative loss from truncation for deterministic worst-message list success, on an open interval of rates. When only equal maxima are shared, grouping equal items gives a universal rounding bound. Its nonlattice correction replaces one by Euler's constant. A finite witness characterizes whether this correction improves strictly, with no restriction on the speed of approach to the threshold. We also give a one-dimensional rule through lattice jumps for a class of channels.

**先看结论。** 每条输出有自己能达到的最大概率。把大小为门槛 $`P`$ 的 $`1/3`$ 的串三条一组不会损失，把略小于 $`1/3`$ 的串四条一组却一下子损失近一份串的价值。将所有档的损失加起来，得到 $`1-\gamma`$，其中 $`\gamma`$ 是欧拉常数。并不是所有信道都要付足这笔损失。哪怕有些转移根本达不到列最大值，也可能靠它们把差额补齐一部分。

## 1. 两个只看列最大值的函数

固定有限离散无记忆信道 $`W`$，无费用或组成约束、无反馈。删去不可能的输出，记余下的字母数为 $`m`$。每个消息确定地编码为一条长度 $`n`$ 的输入串，不同消息允许同码字。每个输出串确定地列出至多 $`d`$ 个不同消息。记最优逐消息最小正确入选概率为 $`P_{\min}`$，消息总数为 $`M`$，$`1\le d\le M`$，$`N=M/d`$。对数自然。置
$$
 a_i=\max_x W_x(i),\qquad J_i=-\log a_i,\quad
 C_\infty=\log\sum_i a_i,\quad q_i=e^{-C_\infty}a_i,\quad H=H(q).
$$
假设 $`q`$ 不均匀，且有一对不同的列 $`i,j`$ 能在同一行同时取到最大值，称为**共行对**。$`H`$ 严格大于容量，因为每行对 $`q`$ 的相对熵至多 $`C_\infty`$，而 $`H=C_\infty+\mathbb E_q J_i>C_\infty`$。

对一条输出串 $`Y`$ 写 $`J(Y)=\sum_j J_{Y_j},\ w(Y)=e^{-J(Y)}`$。定义
$$
 U(P)=\sum_Y \min(1,w(Y)/P),\qquad
 V(P)=\sum_Y\frac{1}{\lceil P/w(Y)\rceil},\qquad U(\widehat P)=N .      \tag{1}
$$
本文总有 $`N<m^n`$（充分大时），故正根唯一。若一个消息的成功率至少为 $`P`$，它入选各串的截断值之和至少为一。每条串最多用 $`d`$ 次，所以 $`P_{\min}\le\widehat P`$。第二个函数按同一权重成组，分母是需要的条数。记
$$
          R_n=\frac{\log N}{n},\qquad x=-\log \widehat P,\qquad
          t_n=\log(\widehat P/P_{\min}).
$$

**定理 1（异值共行）。** 若有一共行对满足 $`a_i\ne a_j`$，则存在只依赖信道的 $`\eta,c>0`$，使
$$
              |R_n-H|\le\eta\quad\Longrightarrow\quad
                  0\le t_n\le e^{-cn}                               \tag{2}
$$
对充分大 $`n`$ 及任意 $`d`$ 成立。这里不仅是中央极限定理量级的窗。

其余主要结论假定
$$
                              R_n\to H .                              \tag{3}
$$
设 $`\pi_b(i)\propto e^{-bJ_i}`$，$`\mu_b,\sigma_b^2`$ 为这个分布下 $`J_i`$ 的均值和方差。以 $`\mu_\alpha=x/n`$ 定义 $`\alpha`$，并置
$$
       a_n^{\circ}=\frac{\exp(nH(\pi_\alpha)-\log N)}
                            {\sigma_\alpha\sqrt{2\pi n}} .            \tag{4}
$$
第 2 节将证 $`\alpha\to1`$，$`a_n^\circ\to0`$ 且 $`\log a_n^\circ=o(n)`$。称字母代价 $`J_i`$ 为格型，若其全部差是某正数的整数倍；此时取最大格距 $`h`$。否则称非格型。

**定理 2（非格型）。** 设 (3) 成立，$`J_i`$ 非格型。以 $`\gamma`$ 记欧拉常数，则
$$
             0\le t_n\le(1-\gamma+o(1))a_n^\circ .                   \tag{5}
$$
有下列二选一。检查是否有**任何有限长度** $`l`$、一条输入串 $`X`$、一组互异的同长输出串 $`Y_1,\ldots,Y_k`$ 及 $`P>0`$ 满足
$$
       \sum_{j=1}^k W^l(Y_j\mid X)\ge P,\qquad
       \sum_{j=1}^k\frac1{\lceil P/w(Y_j)\rceil}<1 .                  \tag{6}
$$
若不存在，则 $`t_n/a_n^\circ\to1-\gamma`$。若存在，则 $`\limsup t_n/a_n^\circ<1-\gamma`$。这里并没有给搜索长度上界。

此外，当所有共行对均等值时，有 $`\liminf t_n/a_n^\circ>0`$。所以在非格型下，异值共行、只补回一部分损失、损失恰为调和项三种情况都能区分。第 6 节将给后两种的具体例子。

**定理 3（格型）。** 设 (3) 成立，$`J_i`$ 在格上。定义
$$
 \begin{split}
    D(v)&={\bf1}_{v>0}\left(1-\frac{e^v}{\lceil e^v\rceil}\right),\\
    F_h(z)&=h\sum_{j\in\mathbb Z}D(z+jh),\\
    \Delta_n&=nJ_1-x,\qquad
    t_n^{\circ}=\inf\{t\ge0:t\ge a_n^\circ F_h(\Delta_n-t)\}.
 \end{split}                                                        \tag{7}
$$
则 $`t_n\le t_n^\circ+o(a_n^\circ)`$。若不存在 (6)，则 $`t_n=t_n^\circ+o(a_n^\circ)`$。式中不能把所有 $`t`$ 直接替成零：恰好在一个整数组位上时，费用与越过它以后的费用不同。若全为等值共行且 $`e^h`$ 非整数，仍有 $`\liminf t_n/a_n^\circ>0`$。

本文加强 [One shared row and the indivisibility of decoding slots](one-shared-row-and-the-indivisibility-of-decoding-slots.md) 中央窗的分组估计。只在最后说明中央窗的展开式时用到该文定理 2。

## 2. 随门槛移动的局部尺度

设 $`Q=q^{\otimes n}`$，$`p_n=e^{nC_\infty}/N`$，$`S=\widehat P/p_n`$。由 (1)
$$
    S\le1,\qquad
    \frac{s}{N}U(sp_n)
       =\Pr_Q\{J(Y)+E\ge\log N-nC_\infty-\log s\},                    \tag{8}
$$
其中 $`E`$ 是独立的均值一指数变量。由于 $`\mu_1=H-C_\infty`$，只要 $`R_n`$ 充分接近 $`H`$，$`x/n`$ 就任意接近 $`\mu_1`$。详细说，对任意充分小的固定 $`\eta>0`$，在 $`|R_n-H|\le\eta`$ 下取 $`s=e^{-\eta n}`$。右侧至少为 $`\Pr_Q\{J\ge n(\mu_1+2\eta)\}\ge e^{-C\eta^2 n}`$，故 $`\widehat P\ge sp_n`$。最后一个下界可在均值 $`\mu_1+3\eta`$ 的 $`\pi_b`$ 下取距均值不超过 $`n\eta`$ 的带再换回；因 $`\mu_b'=-\sigma_b^2`$，有 $`1-b=O(\eta)`$，每个字母的相对熵是 $`O(\eta^2)`$，带内的额外对数似然也只花 $`O(n\eta^2)`$。这就有
$$
            -\eta\le x/n-\mu_1\le2\eta .                             \tag{9}
$$

在 (3) 下，$`\alpha`$ 因而存在且趋于一，(4) 的对数为 $`o(n)`$。有精确换测度
$$
   \frac1N=\sigma_\alpha\sqrt{2\pi n}\, a_n^\circ
                 e^{\alpha v}\pi_\alpha^{\otimes n}(Y),\qquad
                 v=J(Y)-x .                                         \tag{10}
$$
对每个单位区间，$`v`$ 在 $`\pi_\alpha^{\otimes n}`$ 下的概率为 $`O(n^{-1/2})`$，由 Berry–Esseen 即得。在任意固定的有界区间上，计数测度除以 $`Na_n^\circ`$，非格型时趋于 $`e^v\,dv`$；格型时在每个实际格点 $`\Delta_n+jh`$ 上为 $`he^v+o(1)`$。这里及下文的有界区间均可包含端点。

回忆证明。以 $`\psi`$ 为单字母 $`J`$ 在 $`\pi_\alpha`$ 下的特征函数，取一个非零差 $`h'`$。有 $`|\psi(t)|^n\le\exp(-c n\,{\rm dist}(h't,2\pi\mathbb Z)^2)`$，常数对当前参数一致。格型在基本周期上反演，非格型先对光滑紧支撑测试函数反演。零点附近去中心，按标准差变元得到正态密度在零点的值，因单字母有界且方差一致正。非格型时按最近的 $`2\pi j/h'`$ 分段，乘上 $`\sqrt n`$ 后来自各段的贡献由 $`C/(1+j^2)`$ 控制，每个固定非零段指数小，故其和趋零。再用光滑函数夹区间。代入 (10) 即得上述断言。

用 $`0<v<B`$ 部分的串，每条对 (1) 的贡献为 $`e^{-v}`$。非格型时合计为 $`(B+o(1))Na_n^\circ`$；格型时至少为 $`(B-2h+o(1))Na_n^\circ`$。令 $`B`$ 任意大，得 $`a_n^\circ\to0`$。用单位区间界及 (10) 向左求和，还得
$$
                  \#\{Y:v\le1\}=O(Na_n^\circ).
$$
从而对 $`0\le t\le C'a_n^\circ`$，$`U(\widehat P e^{-t})`$ 除以 $`N`$ 的增量是 $`t+O(t a_n^\circ+t^2)`$：除去上面这批串，其余各项都精确乘以 $`e^t`$，上面这批的改变量至多 $`O(t)`$ 乘其条数。

## 3. 一对共行列怎样给出整组？

固定共行对 $`i,j`$。把这一对合并为同一个字母，按合并串划类。每个类都有一条输入串逐位对全类达到 $`w(Y)`$，称其模板。每组互不相交的输出串若都用同一条模板，且权重之和至少为 $`P`$，就能给 $`d`$ 个消息确定地保证 $`P`$。有至少 $`\lceil N\rceil`$ 组即可，末组删去多余消息。

合并后 $`q`$ 的熵比 $`H`$ 小一个正常数。用独立有界和的指数尾估计，对任意固定小的 $`\epsilon_0>0`$，可保留一批类 $`B`$，使某 $`c_0>0`$ 满足

* 每类的 $`Q`$ 概率至少为 $`\exp[-n(H-c_0)]`$，因此类数至多 $`e^{n(H-c_0)}`$；
* 未保留的类总概率至多为 $`e^{-c_0 n}`$；
* 保留类内合并字母有至少 $`c_0 n`$ 个，且 $`|\mathbb E_Q[J\mid B]/n-\mu_1|\le\epsilon_0`$。

最后一条的条件期望也是合并字母上的独立和。用 (8)–(9)，只要 $`|R_n-H|\le\eta`$ 且 $`\eta`$ 取得足够小，在 $`\widehat P/2\le P\le\widehat P`$ 时，未保留类的总截断值至多 $`2N e^{-(c_0-\eta)n}`$。保留类数乘以任意固定多项式也比 $`N`$ 指数小。

在每个保留类中再按 $`i`$ 的个数细分，各小类的 $`w`$ 相等。若小类有 $`s`$ 条，每 $`\lceil P/w\rceil`$ 条作一组，所得组数至少 $`s/\lceil P/w\rceil-1`$。因此有一个同层分组下界：
$$
     \text{能保证 }P\text{ 的不交组数}\ \ge\ V(P)-N e^{-cn}.             \tag{11}
$$
更一般，若先取任意一批不交的组，每组有自己的输入串且实际概率和达到 $`P`$，则在剩下的输出上仍可用 (11)，右边的 $`V`$ 只对余串求和。原来给类的模板不变，不要求先取的组和类相容。

### 异值共行时不用按同层分开

设 $`a_i\ne a_j`$，交换标号使 $`h'=J_j-J_i>0`$。在保留类中 $`J`$ 的条件分布是一个平移加上 $`h'`$ 乘二项变量，后者试验次数 $`l\ge c_0 n`$，成功率 $`p=q_j/(q_i+q_j)`$。以下选常数时要避免让 $`l/n`$ 的下界随 $`\epsilon_0`$ 缩小。可直接额外要求 $`l\ge n(q_i+q_j)/2`$，这仍只舍去指数小质量。

按 $`\widehat P`$ 作归一化。每条权重大于一的串单独成组。其余轻串大小依次为
$$
     v_j=u e^{-h'j},\qquad e^{-h'}<u\le1,\qquad j=0,1,\ldots ,
$$
这里用 $`j`$ 作档号。门槛 $`x`$ 离条件均值至多 $`(\epsilon_0+2\eta)n`$，故首档所在二项指标 $`k_0`$ 与 $`lp`$ 的差至多 $`(\epsilon_0+2\eta)n/h'+1`$。两端均离它线性远，首档确存在。记 $`m_j`$ 为各档的**归一化权重总和**，还可对负 $`j`$ 记重档的同一总和。$`m_j`$ 与相应的二项概率成比例，因为 $`w=e^{nC_\infty}Q`$。记 $`L_j=\sum_{s\ge j}m_s`$。选固定 $`0<\kappa<h'/8`$ 充分小，使 $`1-e^{-2\kappa}<e^{-h'}/4`$。

可选常数 $`\epsilon_0,\eta,c_1>0`$ 充分小，使对 $`0\le j\le 2c_1 n`$，
$$
                     e^{-\kappa}\le m_{j+1}/m_j\le e^\kappa .
$$
这是二项相邻比 $`(l-k)p/((k+1)(1-p))`$ 在 $`k/l=p`$ 附近的连续性。先用固定的 $`l/n`$ 下界选 $`\epsilon_0,c_1`$，再缩 $`\eta`$ 即可。写 $`J_0=\lfloor c_1 n\rfloor`$。对 $`j\le J_0,\ j\ge0`$，以其后至少 $`J_0`$ 档的下侧几何和估计，
$$
              m_j\le (1-e^{-2\kappa})L_j,\qquad
              L_j\ge e^{-2\kappa j}L_0 .                             \tag{12}
$$
反向用二项相邻比的单调性，重档的条数总和至多
$$
             \frac{m_0}{u}\sum_{s\ge1} e^{\kappa s-h's}\le C L_0 .
$$
因此保留类的 $`L_0`$ 合计至少是 $`N`$ 的一个固定正倍数。

再去掉 $`L_0<e^{c_0 n/4}`$ 的小类，因每类贡献至多为 $`(1+C)L_0`$，把 $`\eta`$ 取得小于 $`c_0/4`$，其损失仍比 $`N`$ 指数小。取
$$
 \delta=e^{-c_2 n},\qquad J_1=\lceil 2c_2 n/h'\rceil,\qquad
 \zeta=e^{-2\kappa J_1}.
$$
常数 $`c_2>0`$ 选得充分小，使 $`J_1\le J_0`$，所舍各类的截断值之和为 $`o(N\delta\zeta)`$，且 $`\delta\zeta e^{c_0 n/4}\to\infty`$。由 $`\kappa<h'/8`$，有 $`e^{-h'J_1}\le\delta^2=o(\delta\zeta)`$。

在每个余下的类中，所有重串仍各自成组。对轻串备
$$
                   B=\lfloor(1+\delta\zeta/4)L_0\rfloor              \tag{13}
$$
个箱，目标是每箱装到 $`1-\delta`$。有 $`B\ge(1+\delta\zeta/5)L_0`$。首档条数 $`m_0/u\le L_0/4`$，逐件放入不同箱。对第 $`1`$ 至 $`J_1-1`$ 档，大到小逐件给当前总量最少的箱。放第 $`j`$ 档任一件之前，相对于一的总空量至少为 $`B-L_0+L_{j+1}`$，因而空量最多的箱的空量至少为
$$
            1-\frac{L_0-L_{j+1}}{B}
                  \ge \frac{L_{j+1}}{L_0}
                  \ge e^{-2\kappa(j+1)}\ge v_j .
$$
所以没有一箱超过一。这里不必要求每次都不超过 $`1-\delta`$。

设此时各箱已有重量 $`b_i`$，剩余总量 $`L_{J_1}\ge\zeta L_0`$。由 $`0\le b_i\le1`$，
$$
 \sum_i(1-\delta-b_i)_+\le (1-\delta)\sum_i(1-b_i)
   =(1-\delta)(B-L_0+L_{J_1})
   \le L_{J_1}-\tfrac34\delta\zeta L_0 .                              \tag{14}
$$
按箱依次用余下的串补到目标，至多每箱多用 $`\delta^2`$，所以一定补得完。合计超过 $`N`$ 个不交组，按本节开头的方法得到 $`P_{\min}\ge(1-\delta)\widehat P`$。适当降低指数常数，即得定理 1。

## 4. 取整损失怎样反解？

以下假设 (3)，简记 $`a=a_n^\circ`$。对任意固定 $`C>0`$ 和 $`0\le t\le Ca`$，令 $`P=\widehat P e^{-t}`$。由 (1)、(7)，
$$
            U(P)-V(P)=\sum_{v>t} e^{t-v}D(v-t),                     \tag{15}
$$
右边依串求和，$`v=J(Y)-x`$。由于 $`0\le D(s)\le e^{-s}`$ 对 $`s\ge0`$ 成立，(10) 和单位长区间界给出 $`v>B`$ 部分至多为 $`C_1Na e^{-B/2}`$，其中 $`B\ge1`$。

在固定有界区间上，非格型用第 2 节的局部极限，除以 $`Na`$，得极限积分 $`\int D(v)\,dv`$。这是对上述 $`t`$ 一致的：有界区间上跳点仅有限个，可先用小固定邻域覆盖所有极限跳点，邻域外则一致收敛。格型须保留移动的跳点，仍由 (10) 得到 $`F_h(\Delta_n-t)+o(1)`$，因乘子 $`e^t=1+o(1)`$，尾和同样可截。对整数 $`K\ge2`$，
$$
          \int_0^{\log K}D(v)\,dv
            =\log K-\sum_{j=2}^K\frac1j\longrightarrow1-\gamma .
$$
结合第 2 节末的增量估计，这就证明
$$
 \frac{V(P)}N=1+t-aF(t)+o(a),\qquad
 F(t)=
  \begin{cases}
    1-\gamma,&\text{非格型},\\
    F_h(\Delta_n-t),&\text{格型}.
  \end{cases}                                                       \tag{16}
$$

两种情形均有 $`0\le F(t)\le C_2`$，且
$$
                  F(t+s)\le F(t)+o(1)\quad(s\downarrow0)
$$
对 $`n,t`$ 一致。事实上，$`D`$ 的每个跳点从右侧向左过时只有向下的跳跃，且点值等于左极限。截断到由初始相位选定的有限个格点，光滑段的导数有界，远尾统一小，即得所需的单侧估计。不能改为双侧。

置 $`t^\circ=\inf\{t\ge0:t\ge aF(t)\}`$，非格型时即 $`(1-\gamma)a`$。固定任意 $`0<\epsilon<1`$。在 $`t=t^\circ+\epsilon a`$ 时，选取满足不等式、离下确界不超过 $`\epsilon a/4`$ 的点，由单侧估计和 (16) 知 $`V(P)/N\ge1+\epsilon a/2`$。若 $`0\le t\le t^\circ-\epsilon a`$，则 $`t-aF(t)<-\epsilon a/3`$，否则 $`t+\epsilon a/2`$ 已满足不等式。因此在这些点 $`V(P)<N`$。这里在 (16) 中只需取 $`C>C_2+1`$。

由于 $`a=e^{-o(n)}`$，前一估计与 (11) 组合给出 $`t_n\le t^\circ+o(a)`$。若 (6) 不存在，则任何达到成功率 $`P`$ 的消息在它的输出中共耗至少一单位的倒数费用。加总所有消息，得到必要条件 $`V(P)\ge N`$，所以有 $`t_n=t^\circ+o(a)`$。注意必要性并没有把任意名单拆成 $`d`$ 份不交的分组。

## 5. 比调和损失更小，或比零更大

**有限见证可以在整段重复使用。** 在非格型下，若 (6) 成立，将该处门槛稍微降低，使成功严格大于门槛，而且各个向上取整不变。这是可能的，因为向上取整在左侧连续。因此有一个固定开区间 $`I`$，闭包在 $`(0,\infty)`$ 内，以及常数 $`\delta_0>0`$，使对一切 $`p'\in I`$，同一组在门槛 $`p'`$ 下成功，倒数费用至多 $`1-\delta_0`$。

仍按 (16) 的 $`P`$，每取一个长度 $`n-l`$ 的后缀 $`Z`$，若 $`P/w(Z)\in I`$，则把 $`Y_1 Z,\ldots,Y_k Z`$ 合成一组，模板为 $`X`$ 后接任一对 $`Z`$ 达到最大值的尾串。各组互不相交，且相对于 $`V(P)`$ 各多得至少 $`\delta_0`$。合条件的后缀数至少为 $`c_3Na`$，常数对 $`0\le t\le Ca`$ 一致。确实，此时 $`J(Z)-x`$ 落在 $`t+\log I`$，而 $`\pi_\alpha`$ 下的中心为 $`x-l\mu_\alpha`$。只须在 $`\log I`$ 中取一个闭子区间，按 (10) 对 $`n-l`$ 位同样换测度，归一化时额外出现的因子
$$
         \sqrt{\frac n{n-l}}\exp[-lH(\pi_\alpha)+\alpha l\mu_\alpha]
                \longrightarrow e^{-l C_\infty}
$$
严格为正。在余串上使用 (11)。因此在 $`t=(1-\gamma-c_4)a`$，只要固定的 $`c_4>0`$ 足够小，就已有至少 $`N`$ 组。这证明了严格改善。反过来，没有有限见证时已由第 4 节得到等号。

**等值共行不能把损失消尽。** 假设每一对共行均等值。取 $`P=P_{\min}`$，由第 4 节知 $`t_n=O(a)`$。对每条输出记 $`b=w(Y)/P`$。在非格型，或在格型且 $`e^h`$ 不是整数时，都存在 $`c>0`$，使至少 $`cNa`$ 条串满足
$$
             c\le b\le1-c,\qquad {\rm dist}(1/b,\mathbb Z)\ge c .    \tag{17}
$$
非格型只须对 $`J(Y)-x-t_n`$ 取一段固定正区间。格型下，$`1/b`$ 在轻档从 $`u\in[1,e^h]`$ 起，按 $`r=e^h`$ 作几何递增。对每个这样的 $`u`$，必有 $`j\ge1`$ 使 $`ur^j`$ 不是整数；否则 $`r`$ 有理，约分后分母的任意次幂整除整数 $`ur`$，迫使 $`r`$ 为整数。由紧性可选有限多个 $`j`$ 和一致的正距离。局部格点估计给出 (17)。

称 (17) 中的串为标记串。在任一消息的全部入选串上，记截断费用和为 $`F_*=\sum\min(1,b)\ge1`$，标记数为 $`k`$。称相对该消息的输入恰取到最大值的串为精确串。所有精确串权重相同；非精确串实际概率至多为最大值的 $`\rho`$ 倍，其中 $`\rho<1`$ 只取决于信道，包含零转移。

若 $`k>0`$ 且有重串（$`b\ge1`$），则 $`F_*\ge1+c`$。若无重串且某个标记串不精确，因实际成功率至少为 $`P`$，有 $`F_*\ge1+(1-\rho)c`$。最后，若无重串且所有标记串精确，则全部精确串的费用为某个整数倍 $`lb`$，满足 $`|lb-1|\ge c^2`$。若低于一，非精确部分的截断费用至少为 $`c^2`$，实际及最大之间又损失至少 $`(1-\rho)c^2`$。若高于一则已有正损失。所以 $`k>0`$ 时总有 $`F_*\ge1+c'`$。再用 $`F_*\ge ck`$，即有 $`F_*-1\ge c''k`$。未用的每个标记名额也要损失至少 $`c`$。加总并除以 $`d`$，即得
$$
                             U(P)-N\gg Na .
$$
由第 2 节末，$`t_n\gg a`$。这也完成了三个定理的证明。

## 6. 两种损失与格跳例子

一个易查的无见证条件是
$$
                 \max_i W_x(i)\le\min_{j:W_x(j)>0}a_j
                           \quad\text{对每个输入 }x .                 \tag{18}
$$
事实上，长度 $`l`$ 取定输入串，各位置行最大值之积记为 $`A`$。成功至少为 $`P`$ 须有至少 $`\lceil P/A\rceil`$ 条正概率的输出，而其中每一条的倒数费用都至少为 $`1/\lceil P/A\rceil`$。因此 (6) 不可能成立。这个条件包括每行都在各自的支撑上均匀的情形。取三个不交支撑，大小分别为一、二、三，各在支撑上均匀。这里有等值共行，且非格，因为 $`\log 2/\log 3`$ 无理。所以 (5) 的系数恰好达到。

另一方面，取
$$
       W=\frac1{20}\begin{pmatrix}
           9&9&2&0&0\\
           0&0&4&16&0\\
           0&0&0&2&18
         \end{pmatrix}.
$$
仍只有等值共行，且代价差中有 $`\log 2,\log(9/4)`$，故非格。取第一行的第一、三列，$`P=1/2`$，成功率为 $`11/20`$，倒数费用却只有 $`1/2+1/3`$。所以它的损失严格夹在零和调和项之间：这是没取到最大值的那个第三列转移起作用。

再取格型的两行 $`(1,0,0),(0,1/2,1/2)`$。有 $`h=\log 2`$，满足 (18)。给出一例说明 (7) 中的反解不可忽略。取偶数 $`n`$，$`k=n/2`$，先令 $`x_*=kh`$，$`N_*=U(e^{-x_*})`$，并按 (4) 计算 $`a_*`$。这里 $`\pi_1=q=(1/2,1/4,1/4)`$，$`\mu_1=h/2`$，由 (8) 的平滑式或直接计数，
$$
   N_* e^{-nH}\to1/2,\qquad a_*\asymp n^{-1/2}.
$$
取 $`0<\lambda<h/4`$，把 $`x_*`$ 减少 $`\lambda a_*`$，再取 $`d=1`$，$`M`$ 为该点 $`U`$ 的最近整数。由于在 $`|x-x_*|\le1`$，$`J>x_*+1`$ 部分对 $`U(e^{-x})`$ 的导数贡献一直与 $`N_*`$ 同阶（由二项分布中心极限定理），故实际
$$
                 x=x_*-\lambda a_*+O(1/N_*),\qquad a_n^\circ\sim a_* .
$$
后一式由 (4) 中的光滑参数变动即得。因此 $`\Delta_n`$ 模 $`h`$ 的代表元 $`\delta_n\in(0,h)`$ 满足 $`\delta_n\sim\lambda a_n^\circ`$。此时 $`F_h(\delta_n)`$ 只用首项便有下极限至少 $`h/2`$，而 $`F_h(0)=0`$，因为 $`e^{jh}=2^j`$ 在 $`j\ge0`$ 全为整数。于是 (7) 的 $`t_n^\circ\le\delta_n`$，与直接代零的结果相差至少一个固定正倍的 $`a_n^\circ`$。

## 7. 同一个尺度在门槛两边什么样？

仍假设 (3)。写 $`\sigma=\sigma_1`$，$`\kappa_3=\mathbb E_q(J_i-\mu_1)^3`$，$`\varphi,\overline\Phi`$ 分别为标准正态密度与右尾。由 (4) 及 $`x=\log N-nC_\infty-\log S`$ 有恒等式
$$
                 a_n^\circ=\frac{e^{-nD_{\rm KL}(\pi_\alpha\Vert q)}}
                                {S\sigma_\alpha\sqrt{2\pi n}} .        \tag{19}
$$

**中央。** 若 $`\log N=nH+\sigma c\sqrt n`$、$`c`$ 有界，由 (8) 和中心极限定理，$`S=\overline\Phi(c)+o(1)`$，且 $`\mu_\alpha=\mu_1+\sigma c/\sqrt n+O(1/n)`$。由 $`\mu_b'=-\sigma_b^2`$ 和相对熵的二次展开，
$$
                a_n^\circ\sim\frac{\varphi(c)}{\sigma\sqrt n\,\overline\Phi(c)}.
$$
特别是非格型、无 (6) 时，结合前引 *One shared row* 定理 2 的非格展开，得
$$
 \frac{P_{\min}}{p_n}=
 \overline\Phi(c)+\frac{\varphi(c)}{\sigma\sqrt n}
  \left(\log\overline\Phi(c)+\frac{\kappa_3}{6\sigma^2}(c^2-1)+\gamma\right)
                  +o(1/\sqrt n).                                    \tag{20}
$$
截断上界相应的常数是一；调和取整将其换成了欧拉常数。

**较低一侧。** 若 $`(H-R_n)\sqrt n\to\infty`$，对任意固定 $`s<1`$、$`s>0`$，(8) 的右端趋于一，故 $`S\to1`$。以 $`\mu_{\alpha_0}=R_n-C_\infty`$ 解出 $`\alpha_0`$，则 $`n|\alpha-\alpha_0|=o(1)`$。于是
$$
                 a_n^\circ\sim\frac{e^{-nD_{\rm KL}(\pi_{\alpha_0}\Vert q)}}
                                {\sigma\sqrt{2\pi n}} .
$$
保留了完整的偏差指数，不需要把三次项当作小量。

**较高一侧。** 若 $`(R_n-H)\sqrt n\to\infty`$，由 $`S\le1`$ 有 $`1-\alpha>0`$ 且 $`\sqrt n(1-\alpha)\to\infty`$。由 (10) 与 (1)，
$$
 1=a_n^\circ \sigma_\alpha\sqrt{2\pi n}\,
     \mathbb E_{\pi_\alpha^{\otimes n}}
        [e^{\alpha v}{\bf1}_{v\le0}+e^{-(1-\alpha)v}{\bf1}_{v>0}].
$$
方括号为总变差有界的函数，换成均值零、方差 $`n\sigma_\alpha^2`$ 的正态变量，期望误差为 $`O(1/\sqrt n)`$。第一半的正态积分同阶至多为 $`O(1/\sqrt n)`$，第二半作变换 $`u=(1-\alpha)v`$ 后用支配收敛即得
$$
 a_n^\circ\sim1-\alpha,\quad
 n(H(\pi_\alpha)-R_n)=\log\!\left((1-\alpha)\sigma_\alpha\sqrt{2\pi n}\right)+o(1).
$$
因为 $`H(\pi_b)'=-b\sigma_b^2`$，这也给出 $`a_n^\circ\sim(R_n-H)/\sigma^2`$。若改用 $`H(\pi_\beta)=R_n`$ 在一附近解出 $`\beta`$，则 $`|\beta-\alpha|=O(\log n/n)`$ 且 $`(1-\beta)/(1-\alpha)\to1`$，并由 $`dH/d\mu=b`$ 得
$$
          x=n\mu_\beta+
             \frac{\log((1-\beta)\sigma_\beta\sqrt{2\pi n})}{\beta}
             +o(1).                                                   \tag{21}
$$
(21) 的余项只到 $`o(1)`$。在格跳中使用 (7)，仍应从 (1) 取实际门槛，不应用 (21) 丢掉相位所需的精度。
