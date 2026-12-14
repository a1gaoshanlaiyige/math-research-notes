# 名单最小成功率里的奇异阶梯
## A singular staircase in the minimum success of list codes

*纸面候选证明。未经外部评审或机器形式化，未作优先权判断。*

**Abstract.** For deterministic list codes over a fixed finite memoryless channel without feedback, consider the rate region strictly between the entropy of the normalized column maxima and the logarithm of the output alphabet size. We give a relative equivalent for optimal worst-message success in terms of a packing value on a line or a lattice, including when the output truncation bound is not sharp. The equivalent is continuous in the rate and lattice phase. After removing a simple exponential factor the lattice profile is monotone. We characterize when it has a plateau. The universal Hölder exponent in phase is sharp: for disjoint uniform rows the profile after rescaling is a singular staircase whose set of variation has Hausdorff dimension exactly that exponent.

**从最简单的表说起。** 第一行等概率给两个输出，第二行等概率给另外四个输出。码块长 n，消息数 M，每个输出串至多列出 d 条消息，考察最差的一条有多大概率出现在名单里。这个表不难理解：输入字母其实被完整地传了出去，还额外给了一份随机性。问题出在消息数比直接传的本领大很多，而每条消息都得分到一点。

把输出按概率分档，某一档的整数份额常常恰好用完，门槛再抬一点就不够了。许多档叠在一起，出现一条连续阶梯。若选相应的速率使相邻两档在局部的数量比为 $`\sqrt 2`$，这条阶梯变化的那部分恰有 Hausdorff 维数 $`2/3`$；在其余开区间上完全不动。即使每档有指数多条串，这个现象也不会消失。

## 1. 结论

固定有限离散无记忆信道 W，不加输入约束或反馈。去掉不可能的输出，余 m 列。对数自然。记
$$
  a_i=\max_x W_x(i)>0,\qquad J_i=-\log a_i,\qquad
  q_i=\frac{a_i}{\sum_j a_j}.
$$
设 q 不均匀，$`N=M/d`$，$`1\le d\le M`$。要求
$$
             R_n=\frac{\log N}n\in I\subset(H(q),\log m),             \tag{1}
$$
其中 I 为固定紧区间。确定性编码允许不同消息用同一输入串，每条输出串有一张至多含 d 个不同消息的确定性名单。$`P_{\min}`$ 为把每条消息正确列入的概率之最小值对码取最大所得的数。

写 $`J(Y)`$ 为输出串各字母 J 之和，$`w(Y)=e^{-J(Y)}`$，$`b(z)=\min(1,e^{-z})`$。定义
$$
     \sum_{Y\text{ 长 }n} b(J(Y)-x)=N,\qquad
                     \widehat P=e^{-x}.                              \tag{2}
$$
因 $`N<m^n`$，x 唯一。每条消息要保证成功率 $`\widehat P`$，其名单位置对应的截断量之和至少为一；换成任何更高门槛，总量就会不够。故 $`P_{\min}\le\widehat P`$。

下列两篇分别给出有限码长的分数估计和达到上界的判定。本篇求完整的**极限值函数**，不是只判是否取一。

* [B · A polynomial list of bundles for minimum success above entropy](a-polynomial-list-of-bundles-for-minimum-success-above-entropy.md)。用其 §5 引理 4 的小共度取整。
* [T · When the truncation bound is sharp above entropy](when-the-truncation-bound-is-sharp-above-entropy.md)。用其 §2 (5)–(8) 的计数和局部界。

以 $`\pi_\beta(i)=e^{-\beta J_i}/Z_\beta`$，$`Z_\beta=\sum_i e^{-\beta J_i}`$，解
$$
                 H(\pi_{\beta_n})=R_n,\qquad 0<\beta_n<1 .
$$
熵导数是 $`-\beta\operatorname{Var}_{\pi_\beta}J`$，故 $`\beta_n`$ 唯一且留在 $`(0,1)`$ 的紧子段内。

若所有 $`J_i-J_j`$ 的整数生成群稠密，称为非格型；否则称为格型，写群为 $`h\mathbb Z`$，$`h>0`$。格型的相位为
$$
                 \delta_n=nJ_1-x\bmod h\ \in[0,h).
$$
非格型令 $`\delta_n=0`$。相位总取自 (2) 的实根，而非只定到常数因子的估计。

**定理 1。** 对每个固定信道，有第 2 节明确给出的函数 $`0<L(\beta,\delta)\le1`$，在 $`0<\beta<1`$ 与相位上联合连续；格型时以 h 为周期。对 (1) 的所有 M、d 一致有
$$
                    \frac{P_{\min}}{\widehat P}
                    =L(\beta_n,\delta_n)+o(1).                        \tag{3}
$$
右侧主项在这些参数上有正下界，故亦为相对等价。不需要任何两列共享最大行。非格型无相位，只需知道 $`\beta`$。

**定理 2。** 格型时，固定 $`\beta\in(0,1)`$，写
$$
                   G(\delta)=e^\delta L(\beta,\delta)
                    \qquad(0\le\delta\le h).
$$
G 连续、非降，满足 $`G(h)=e^hG(0)`$，且
$$
     |G(\delta)-G(\delta')|
          \le C_\beta |\delta-\delta'|^{1/(2-\beta)} .                \tag{4}
$$
它严格递增的充要条件是存在一行 x 和两列 i、j，使
$$
                 W_x(i)=a_i,\qquad 0<W_x(j)\le a_j<a_i .              \tag{5}
$$
否则它有非空的常值开区间。

**定理 3。** 若每行在自己的非空支撑上均匀，且不同行的支撑不交，仍假设 q 不均匀且为格型，则 G 的常值开区间之并有全测度。记去掉这些开区间后剩余的闭集为 E，则
$$
                       \dim_{\rm H} E=\frac1{2-\beta}.                 \tag{6}
$$
所以 (4) 的指数不能提高。开头两行表的 $`h=\log2`$，取 $`\beta=1/2`$ 就给出所说的 $`2/3`$。

文中阶梯指乘过 $`e^\delta`$ 的 G，不是未经缩放的成功率。对任意内点 $`\beta`$ 和任意格相位，可以实际选择消息数列趋近这些参数，见第 5 节。

## 2. 一个不用 n 的变分值

给定 $`\beta`$。资源坐标 z 在非格型取整个实轴，格型取 $`h\mathbb Z`$，资源测度及归一量为
$$
  \begin{split}
    \nu_\beta(dz)&= e^{\beta z}dz\quad\text{或}\quad
                    \sum_{k\in\mathbb Z} e^{\beta kh}\delta_{kh},\\
    C_\beta(\delta)&=\int b(z+\delta)\,\nu_\beta(dz)\\
    &=\begin{cases}
       1/(\beta(1-\beta)),&\text{非格型},\\
       \displaystyle\frac1{v-1}+\frac{e^{-\delta}}{1-v/r},
              &\text{格型},\quad v=e^{\beta h},\quad r=e^h .
       \end{cases}                                                     \tag{7}
  \end{split}
$$
格型公式用于 $`0\le\delta\le h`$，$`\delta_{kh}`$ 是点质量。资源坐标是**扣掉相位**后的坐标，故相位暂不进测度。

枚举所有有限模式 p：一条长度 $`l\ge1`$ 的输入串 X 和若干条相同长度、两两不同的输出串 $`Y_1,\ldots,Y_k`$，满足
$$
                w_j=W^l(Y_j\mid X)>0,\qquad d_j=J(Y_j).
$$
在任意实数 s 上，这份模式用掉每个 $`z_j=s+d_j`$ 的一份资源，重复坐标照计。单项得分与总分分别为
$$
          u_j=e^{-s}w_j\le e^{-z_j},\qquad U_p(s)=\sum_j u_j.
$$
给定门槛 t，定义
$$
  \begin{split}
    F_\beta(t)=\sup\ &\sum_p\lambda_p(\mathbb R),\\
    &\lambda_p\ge0,\qquad U_p(s)\ge t\quad\lambda_p\text{-几乎处处},\\
    &\sum_{p,j}(\tau_{d_j})_*\lambda_p\le\nu_\beta,\quad
                       \tau_{d_j}(s)=s+d_j .                          \tag{8}
  \end{split}
$$
$`\lambda_p`$ 是 Borel 测度。所有模式连同各自的一维平移共同竞争同一份资源。格型下每种模式只用一个格陪集上的 s，因为所有 $`d_j`$ 模 h 相同。写
$$
 T_\beta(c)=\sup\{t>0:F_\beta(t)\ge c\},\qquad
 L(\beta,\delta)= e^{-\delta} T_\beta(C_\beta(\delta)).               \tag{9}
$$

对 $`t>0`$，把每项名义得分 $`e^{-z}`$ 除以 t 再截在一，能付清每组的一单位。只取单条模式又给出下界。因此
$$
       \nu_\beta\{e^{-z}\ge t\}\le F_\beta(t)
       \le \int b(z+\log t)\,d\nu_\beta\asymp t^{-\beta}.             \tag{10}
$$
下界本身也与 $`t^{-\beta}`$ 同阶。常数可取为 $`\beta`$ 在任意内紧区间上的共同常数。尤其 (9) 有限且为正，且 $`L\le1`$，因为 (10) 右端的积分关于 t 严格递减，代 $`t=e^\delta`$ 恰为 (7)。

把 s 降低 y，并把权重乘以 $`e^{-\beta y}`$，每份资源仍可容纳，门槛可提高 $`e^y`$ 倍。反向同理。非格型 y 任意，格型只取 h 的整倍数，故
$$
 F_\beta(t e^y)=e^{-\beta y}F_\beta(t),\qquad
             T_\beta(e^{-\beta y}c)=e^y T_\beta(c).                  \tag{11}
$$
特别是非格时
$$
                L(\beta,0)=[\beta(1-\beta)F_\beta(1)]^{1/\beta}.
$$
格型由 (7)(11) 得 (9) 的两端一致，可以周期延拓。

## 3. 降价时，多出来的份额有多大？

(8) 中门槛提高，某些模式可以一下子全部不合法。我们不要求 $`F_\beta`$ 连续，而是定量地控制它不会变得太平。

**引理 1。** 在任意正紧段 $`t_0\le t\le t_1`$ 上，对充分小的 $`\epsilon>0`$ 有
$$
                  F_\beta(t-\epsilon)\ge F_\beta(t)
                                 +c_0\epsilon^{2-\beta}.             \tag{12}
$$
常数对 $`\beta`$ 的内紧区间一致。

**证明。** 取任意门槛为 t 的可行方案。每组若有单条已够，就只留该条；否则顺次累计到第一次够就停。因此多条组的总分不超过 $`2t_1`$。舍掉条目时不改 X 和 s。

选一个常数 $`D>2`$，格型要有 $`\log(D/2)>h`$。看储备带
$$
              \epsilon/D\le e^{-z}\le\epsilon/2 .
$$
其中的资源总量至少为 $`c_1\epsilon^{-\beta}`$，格型时一档即可。对每个多条组，把本组所有分数首尾相接排成一些小段，放到周长 $`2t_1`$ 的圆上，未占的位置留空。均匀选一条长 $`\epsilon`$ 的弧，删去处在储备带且小段完全落入该弧内的条目。任何删法总损失都不超过 $`\epsilon`$，每个带中条目被删概率至少为
$$
                          \lambda=\epsilon/(4t_1).
$$
单条组不含带中条目。这里是按概率分摊各组的权，不必协调不同组。所得方案在带内的消耗至多为原资源的 $`1-\lambda`$ 倍；所有子方案都能归入 (8)，因为删法只涉及有限条目的可测比较。

任一 z 上都能把 k 份相同坐标的资源实现为同组的 k 条互异输出，每条得分至少为 $`\theta e^{-z}`$，$`\theta>0`$ 与 k、z 无关。事实上选 $`a_i<1`$ 的列及取到它的行 x，再选该行上正转移的另一列 j。取输入 $`x^k`$，输出都由 $`k-1`$ 个 i 和一个 j 组成，移动 j 的位置，取 $`\theta=W_x(j)/a_j`$。所有 $`d_j`$（此处指模式内的代价）相同，平移至 z 即可。这一办法不需要有共行对。

令 $`k=\lceil Dt_1/(\theta\epsilon)\rceil`$，以带内测度的 $`\lambda/k`$ 倍放这些新组。门槛有余，新增组数至少为 $`c_0\epsilon^{2-\beta}`$，给出 (12)。$`\square`$

由此 $`F_\beta`$ 严格递减，而逆函数按 (9) 的定义满足
$$
        |T_\beta(c)-T_\beta(c')|
                       \le C |c-c'|^{1/(2-\beta)}                    \tag{13}
$$
对 c 在任意正紧段成立。确实，若 $`c<c'`$ 且两逆值相异，在二者之间由左向右取两点，两点处的 F 都在 $`[c,c']`$ 中。先用于相距充分近的点，再趋近两端即可；相距不小时用 (10) 调常数。由 (7) 得到 (4) 及 G 非降。

**参数连续性。** 我们还要用 (9) 对 $`\beta,c`$ 的联合连续性。两种测度都有一致的尾估计
$$
 \nu_\beta\{z<-K\}+\int_{z>K}e^{-z}\,d\nu_\beta
                              \le C e^{-c_2 K}.                      \tag{14}
$$
固定 $`\xi>0`$，将一个方案中碰到 $`z<-K`$ 的组全丢掉，删去 $`z>K`$ 的条目，再丢掉分数降幅超过 $`\xi`$ 的组。总组数至多损失 $`C(1+1/\xi)e^{-c_2K}`$，余下门槛至多下降 $`\xi`$。这些操作对可数个模式及连续 s 同样成立，可按原模式分摊到它的各子模式。

若 $`\beta_j\to\beta`$，截后的资源在两参数间只差一个介于 $`e^{-K|\beta_j-\beta|}`$ 与 $`e^{K|\beta_j-\beta|}`$ 的因子。在 $`t>\xi>0`$，固定 K 过极限，再令 K 趋于无穷即可得
$$
 F_\beta(t+\xi)\le\liminf_j F_{\beta_j}(t)
      \le\limsup_j F_{\beta_j}(t)\le F_\beta(t-\xi).
$$
对 $`t<T_\beta(c)`$ 和 $`t>T_\beta(c)`$，分别取足够小的 $`\xi`$，由严格递减，左界严格大于 c 或右界严格小于 c。于是 $`c_j\to c`$ 时 $`T_{\beta_j}(c_j)\to T_\beta(c)`$。这也证明了 L 的连续性。

## 4. 一个给定相位上的极限

取子列使 $`\beta_n\to\beta,\ \delta_n\to\delta`$，允许 $`\delta=h`$。下文写 $`C=C_\beta(\delta)`$，$`x'=x+\delta_n`$。在本节我们将证明
$$
                 e^{x'} P_{\min}\longrightarrow T_\beta(C).          \tag{15}
$$

**局部资源量。** 对长度 n 输出串，在 $`z=J(Y)-x'`$ 各放一份，按串计数，得到
$$
        \nu^{(n)}=\frac CN\sum_Y\delta_{J(Y)-x'} .
$$
它们在有界区间上趋于 $`\nu_\beta`$，即对所有连续紧支撑函数积分收敛；格型时在每个固定格点的质量收敛，且不在格外取值。还满足 (14) 的统一尾估计。更一般，固定 $`l\ge0`$，换成长度 $`n-l`$ 的输出但保持同一 $`x'`$，定义 $`\nu_\beta^{[l]}`$ 在非格型时仍为 $`\nu_\beta`$，格型时为在 $`-lJ_1+h\mathbb Z`$ 上给每个 s 赋质量 $`e^{\beta s}`$ 的测度。则
$$
       \frac CN\sum_{Z\text{ 长 }n-l}\delta_{J(Z)-x'}
                                  \ \longrightarrow\ Z_\beta^{-l}\nu_\beta^{[l]}.
                                                                        \tag{16}
$$
这里在格型时只改变格点的位置，赋权仍使用实际坐标 s。

说明归一化。设 $`\mu_n,\sigma_n`$ 为 $`\pi_{\beta_n}`$ 下 J 的均值和标准差。由 [T] §2，
$$
         x'=n\mu_n+\frac{\log n}{2\beta_n}+O(1).
$$
将 $`n-l`$ 次独立 $`\pi_{\beta_n}`$ 的概率改成计数再除以 N，乘数恰为
$$
      Z_{\beta_n}^{-l}e^{\beta_n(x'-n\mu_n)}e^{\beta_n s},
                     \qquad s=J(Z)-x' .
$$
由 [T] (8)，有界段的局部因子是 $`1/(\sigma_n\sqrt{2\pi n})`$，格点则另乘 h。单位长区间的概率一致为 $`O(n^{-1/2})`$，故有 (14)。在 $`l=0`$ 时，由 (2) 对 $`b(z+\delta_n)`$ 的积分等于 C，得到趋于 (7) 的资源测度所需的公共系数一。此论证可沿任何收敛子列作，系数有正上下界；$`l>0`$ 唯一多出的因子就是 $`Z_\beta^{-l}`$，得 (16)。

**上界。** 假设沿子列有 $`e^{x'}P_{\min}\ge t>0`$。把每个消息和所有将它列入且有正转移的输出串做成一个模式，取 $`s=-x'`$，赋权 $`C/(dN)`$。于是有总量 C 的方案，门槛 t，资源受 $`\nu^{(n)}`$ 约束。固定 $`0<\xi<t`$，按 (14) 后的办法截到 $`[-K,K]`$，只损失 $`C'(1+1/\xi)e^{-c_2 K}`$，门槛降为 $`t-\xi`$。

格型时直接把方案移到 (8)，因为同一组有限格点的资源比皆收敛到一。模式自身仍可很长；(8) 本来就允许任何有限长度。非格型时，固定 $`\eta>0`$，在所有模式上把 s 统一用 $`[-\eta,0]`$ 的均匀测度卷积。每次向下移动只提高分数。用量密度在 $`[-K-\eta,K]`$ 内至多为
$$
        \frac{\nu^{(n)}([z,z+\eta])}{\eta}
                           \le (e^{\beta\eta}+o(1))e^{\beta z},
$$
一致性由无原子的局部极限和固定紧段上的有限网给出。缩小相应权重即得 (8) 的方案。先令 n 趋于无穷，再趋 $`\eta`$ 于零、K 于无穷，两种情形都有 $`F_\beta(t-\xi)\ge C`$。由 $`\xi`$ 任意，上界得证。这里不要求长模式本身有任何紧性。

**下界。** 取 $`0<t<T_\beta(C)`$，再取严格夹在其中的 $`t'`$。由 (12) 有 $`F_\beta(t')>C`$。先取总量严格大于 C 的可行方案，只留有限多种模式及有界的 s，仍保留严格余量。格型时每个模式只剩有限个 s，直接把点质量记为 $`f_p(s)`$。非格型时可令每个模式有连续紧支撑密度 $`f_p`$：取支撑于 $`[-\eta,0]`$ 的光滑概率核卷积，再乘 $`e^{-\beta\eta}`$，$`\eta`$ 足够小。这个操作保留 $`t'`$，且仍有严格余量。于是两种情况下都有
$$
                \sum_{p,j} f_p(z-d_j)\le e^{\beta z}.                  \tag{17}
$$
在格型的非许可点补零，(17) 只在格上使用。

对长度 l 的每个保留模式和每条长 $`n-l`$ 的后缀 Z，令 $`s=J(Z)-x'`$，给所有角色接上同一个 Z，输入接上达到 Z 的最大值的尾串。若 $`f_p(s)>0`$，这是实得分至少 $`t'e^{-x'}`$ 的组。把它视为一条超边，边权取
$$
                        f_p(s)Z_\beta^l e^{-\beta s} .               \tag{18}
$$
将这份权平均分到 n 个位置的一切同步置换上。不同角色本来就互异。按 (16)，总边权除以 $`N/C`$ 趋于所用的总量，故总边权大于 $`(1+c_3)N`$，$`c_3>0`$。

只保留每个角色的各字母频率距 $`\pi_{\beta_n}`$ 都在 $`n^{-1/4}`$ 以内的边。用 (16) 的换测度，对应的不典型后缀概率 $`O(e^{-c_4\sqrt n})`$ 只多付 $`O(\sqrt n)`$，总损失为 $`o(N)`$。顶点取所用的所有典型串，因为 z 在固定紧段内，顶点数为 $`O(N)`$。

在一个顶点上反读某模式的某角色，相当于从顶点串中按序无放回地抽 l 个字母作前缀。的确，给定置换后若抽到指定前缀，后缀就唯一，且必有 $`s=z-d_j`$。把所有后缀合计，抽中率为
$$
           (1+o(1))\pi_\beta^{\otimes l}(Y_j)
                  =(1+o(1))e^{-\beta d_j}Z_\beta^{-l},
$$
对典型串一致。故乘 (18) 再加总，由 (17) 得最大度至多 $`1+o(1)`$。若还须包含另一指定串，两串至少有一处不同。给定所需前缀，这个指定位置在前缀的概率至多为 $`O(1/n)`$，因为每个字母在典型串中有线性多个副本，故共度为 $`O(1/n)`$。这两次上界均可恢复删去的边来算。

最大边长固定。稍缩小全部边权使最大度不过一，应用 [B] §5 引理 4，得至少 $`\lceil N\rceil`$ 个输出互不相交的组。每组可供 d 条消息使用，故 $`e^{x'}P_{\min}\ge t`$。这证明了 (15)。由子列任意及第 3 节的连续性，得到一致的 (3)。

## 5. 相位的实现及平台判据

**相位不是形式变量。** 固定 $`0<\beta<1`$，取 $`R=H(\pi_\beta)`$，记 $`\mu=\mathbb E_{\pi_\beta}J`$。在
$$
                  n\mu+\frac{\log n}{2\beta}+O(1)
$$
中取一个数 $`x_0`$ 使 $`nJ_1-x_0`$ 为所需相位模 h。把 (2) 左端在 $`x_0`$ 处的值取最近整数作 M，取 $`d=1`$。由 [T] (5)–(8)，取整前的值与 $`e^{nR}`$ 同阶；而 $`J(Y)>x_0+1`$ 的部分单独看，就在 $`|x-x_0|\le1`$ 上给出至少 $`c e^{nR}`$ 的导数。后一点也可只取 $`J`$ 介于 $`x_0+2`$ 与 $`x_0+2+B`$ 的一段，B 足够大且固定。因此实际根与 $`x_0`$ 相差 $`O(e^{-nR})`$，且 $`\beta_n\to\beta`$，在相位圆上就实现了任意指定的点。

以下只考虑格型，省去 F 的下标。注意 $`C_\beta(\delta)`$ 在 $`[0,h]`$ 上严格递减，其值域是 $`[e^{-\beta h}C_\beta(0),C_\beta(0)]`$。这段值域乘以各个 $`e^{j\beta h}`$，$`j\in\mathbb Z`$，覆盖正半轴。因此只要 F 在某处有跳跃，(11) 就会使某个跳跃跨过上述值域的一段非空开区间；其间逆函数恒定，G 就有平台。若 F 连续，它由 (10)(12) 严格递减且值域为整个正半轴，G 必严格递增。

### 有 (5)：补进一条几乎不占资源的输出

记
$$
     \lambda=W_x(j)/a_i\in(0,1),\qquad
     \ell=\log(a_i/a_j)>0 .
$$
注意 $`\ell\in h\mathbb Z`$。在任意正紧段的门槛 t，取 (8) 的一份方案。丢弃所有没有单项得分达到 $`\omega`$ 的组，损失的组数至多为
$$
        \frac1t\int\min(\omega,e^{-z})\,d\nu_\beta
                                \le C\omega^{1-\beta},               \tag{19}
$$
由分档几何和即得。各余组任选一项得分至少 $`\omega`$ 的角色。

对一个正整数 D，给每组输入接 $`x^D`$，所有旧输出接 $`i^D`$，把 $`e^s`$ 乘以 $`a_i^D`$。所有旧坐标和旧得分完全不变。再复制选定角色的旧串，但把它的新尾改为 $`j^D`$，得到一个不同的新输出。其坐标比选定角色大 $`D\ell`$，得分至少为 $`\omega\lambda^D`$。全部新增需求至多为将资源平移 $`D\ell`$ 的结果，即 $`e^{-\beta D\ell}\nu_\beta`$。同除以 $`1+e^{-\beta D\ell}`$ 后仍可行，故
$$
        F(t+\omega\lambda^D)\ \ge\
                   \frac{F(t)-C\omega^{1-\beta}}{1+e^{-\beta D\ell}} .
                                                                        \tag{20}
$$
例如取 $`\omega=\sqrt{\epsilon}`$，$`D=\lfloor\log(1/\epsilon)/(2\log(1/\lambda))\rfloor`$，对小 $`\epsilon>0`$ 有 $`\omega\lambda^D\ge\epsilon`$。于是 $`F(t)-F(t+\epsilon)=o(1)`$ **对 t 的正紧段一致**，同时排除了左右跳。单个新条目所取的不是所在列的最大值也无妨。

### 没有 (5)：门槛一上必有跳跃

取 $`\rho<1`$ 大于或等于全部严格未达列最大值的正转移与该列最大值之比，若无此类转移可取 $`1/2`$。称 $`z\le0`$ 的条目为重条目，$`z=0`$ 者另称标记，余下 $`z>0`$ 称轻条目。取任意 $`t>1`$ 的方案。把所有未用的标记在新门槛一处单独成组。对用到标记的每组做以下替换：

1. 若有 k 个重条目且 $`k\ge2`$，就把它们拆成 k 个单条组。它们在新门槛一处一律够用：**换取达到最大值的输入**即可。组数增加 $`k-1`$，至少为原标记数的一半。
2. 若只有一个重条目，它就是标记。它不可能在每个位置都精确。否则其余所有正转移串按没有 (5)，逐位列最大值都不低于它的列最大值，故只能是重条目。单靠这一个标记又到不了 $`t>1`$。因此标记的实际得分至多为 $`\rho`$。单独使用该标记后，释放出的轻条目的 $`e^{-z}`$ 总和至少为 $`1-\rho`$。

第 2 类释放的轻资源，可以逐坐标用第 3 节的办法重装：每 $`\lceil e^z/\theta\rceil`$ 份做一组，组数至少为释放的 $`e^{-z}`$ 总和乘 $`\theta/2`$。这是分数装包，不须等待凑足一个整数个组。各替换都只占原来的资源，未含标记的组不动。因标记总量为一，得到
$$
               F(1)\ge F(t)+\min(1/2,\theta(1-\rho)/2)
                    \qquad(t>1).                                    \tag{21}
$$
这就证明了定理 2 的充要条件。

## 6. 一条真正的奇异阶梯

现在假设定理 3 的支撑条件。对任意输入串，其所有正概率输出都取到各自的最大值，且同时等重。在一个坐标 z 上，恰需 $`\lceil t e^z\rceil`$ 份才能成组，而这个数目的互异等重角色总能造出：至少有一行的支撑大小大于一，反复用该行，再平移 s 即可。故
$$
                   F(t)=\sum_{k\in\mathbb Z}
                           \frac{e^{\beta kh}}{\lceil t e^{kh}\rceil}.
                                                                        \tag{22}
$$
这里没有格点间的分配自由，仍有非平凡的逆函数。

只看能覆盖 $`G([0,h])`$ 且两端略有余量的正紧段 $`[u_0,u_1]`$。在这段上，每个充分小的负整数 k 所给的项都是常数。所有 $`k>K`$ 的项合计至多
$$
                                C e^{-(1-\beta)Kh}.                   \tag{23}
$$
余下的阶梯至多有 $`C e^{Kh}`$ 个不同跳点，因为第 k 项的跳点是 $`j e^{-kh}`$，$`j=1,2,\ldots`$。

说明如何把这些跳点变成对 E 的覆盖。给定一个所留的跳点 t，F 在该点有正跳幅，且 $`F(t-)=F(t)`$，后者由 (23) 及有限和的左连续性成立。从 c 轴上剪去所有对应开区间
$$
                           (F(t+),F(t)).
$$
它们两两不交。其上 $`T_\beta(c)`$ 恒为 t，故在 (7) 的变换下，E 不会落在这些开区间的原像中。在 $`[F(u_1),F(u_0)]`$ 内剪去 $`u_0\le t<u_1`$ 的这些区间后，余集由至多 $`1+C e^{Kh}`$ 个闭区间组成，允许单点；总长度至多 (23)。事实上已剪去的长度至少等于所有保留项在这个紧段上的总下降量，未保留项的下降量只会增加，且其和受 (23) 控制。取紧段两端时可由 (10)(12) 保证它含住所需的全部 c 值。

回到 $`\delta`$ 轴，由 (7) 其逆变换在这段相位上 Lipschitz，故 E 有相同数量级的区间覆盖，总长度仍为 $`O(e^{-(1-\beta)Kh})`$。这先证明了零测度。进而对 $`1/(2-\beta)<s<1`$，各区间长度的 s 次方和至多为
$$
          C_s(e^{Kh})^{1-s}(e^{-(1-\beta)Kh})^s
                                \longrightarrow0,
$$
给出 (6) 的上界。反向，由 (4)，E 的像的维数至多为 $`(2-\beta)\dim_{\rm H}E`$；这是将任一小区间覆盖按 (4) 推到像上即得。可是 $`G([0,h])`$ 是非退化区间，补去 E 的开集只有至多可数个连通分支，各自映成一个点。因此 $`G(E)`$ 有维数一，得到相反不等式。

这里说的是一整条极限函数的变化集，不是说一列固定消息数的相位本身有这个维数。无论整数名单多大，(3) 和第 5 节的相位实现都用同一条函数。
