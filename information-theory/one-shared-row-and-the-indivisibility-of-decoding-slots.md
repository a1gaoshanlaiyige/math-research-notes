# 一行同时取到两个列最大值，译码名额还分得开吗？
## One shared row and the indivisibility of decoding slots

*纸面候选证明，未经外部评审或机器形式化，不主张优先权。*

**Abstract.** Near the entropy of the normalized column maxima of a finite channel, even one pair of columns that share a maximizing row makes the normalized average success exponentially close to one. Worst-message success for deterministic lists has a Gaussian transition instead. A scalar truncation bound has a first-order correction including a continuous lattice term. If any shared pair has different maxima, deterministic lists attain that bound to smaller error than the correction. If every shared pair has equal maxima, the loss has the order of the correction, except possibly at integer lattice ratios. We exhibit exact equality at such a ratio. We also give a rank estimate for minimum success all the way to the last possible deterministic list size.

**先看一个差别。** 一条输出串若有概率 $`0.6P`$，为保证每个消息至少有成功率 $`P`$，理想中可以用五条这样的串服务三个消息。实际每条串只给一个译码名额时，同样大小的串必须两两成组，五条只能服务两个消息。多出的一条能不能和许多很小的串合在一起用？同一条输入串能否同时把这些不同大小的概率实现出来，是下文要分开的两种情形。即使名单很大，同一个消息对同一条输出也只能入选一次。

## 1. 三个尺度

固定有限离散无记忆信道 $`W`$，没有费用、组成限制或反馈。删去不可能出现的输出，记所余字母数为 $`m`$。确定性编码把每个消息送到一个长度 $`n`$ 的输入串，允许重名，即不同消息用同一串。确定性译码对每条输出串给出至多 $`d`$ 个消息的名单。$`1\le d\le M`$，其中 $`M`$ 为消息总数。分别记对码取最优的等概平均成功率、最差消息成功率为 $`P_{\rm av},P_{\min}`$。用自然对数。设
$$
 \begin{split}
 N&=M/d,\quad a_i=\max_x W_x(i),\quad A_i=\{x:W_x(i)=a_i\},\\
 J_i&=-\log a_i,\quad C_\infty=\log\sum_i a_i,\quad q_i=e^{-C_\infty}a_i,\quad
 p_n=e^{nC_\infty}/N,\\
 T_i&=-\log q_i,\qquad H=H(q),\qquad
 \sigma^2=\operatorname{Var}_q T_i,\qquad
 \kappa=\mathbb E_q(T_i-H)^3 .
 \end{split}                                                        \tag{1}
$$
全篇假设 $`q`$ 不均匀，即 $`\sigma>0`$。对输出串 $`Y`$ 记
$$
   w(Y)=\prod_j a_{Y_j},\qquad J(Y)=-\log w(Y),\qquad
   T(Y)=J(Y)+n C_\infty,\qquad Q(Y)=e^{-T(Y)}.
$$
$`w(Y)`$ 是它的最大概率。每条串只计 $`d`$ 次即给 $`P_{\min}\le P_{\rm av}\le p_n`$。不均匀保证 $`H=C_\infty+\mathbb E_q J_i>C_\infty`$。

称 $`A_i\cap A_j\ne\varnothing`$ 的两列 $`i\ne j`$ 为**共行对**。这使熵门槛严格高于强逆指数进入直线段的临界点：按 [Joudeh–Tan，式 (9)–(15)、引理 3、定理 1(a)](https://arxiv.org/pdf/2610.05791#page=3)，该点是输出边缘为 $`q`$、每个输出只选其最大行时的最小互信息。有共行对时两列选同一行，其余列各选一行便得严格不等式。无共行对时输入决定输出。下述中央窗结果要求至少有一个共行对；最后一节的高端估计不要求。

定义截断上界 $`\widehat P`$：
$$
   U(P)=\sum_Y\min(1,w(Y)/P),\qquad U(\widehat P)=N .                  \tag{2}
$$
$`1\le N<m^n`$ 时取唯一正根，$`N=m^n`$ 时取最大根 $`\min w`$。不要求 $`N`$ 为整数。记 $`S=\widehat P/p_n`$，$`\Phi,\varphi`$ 为标准正态分布函数和密度，$`\overline\Phi=1-\Phi`$。

**定理 1。** 有共行对，且
$$
              \log N=nH+z\sqrt n,\qquad c=z/\sigma
$$
时，以下结果对任一有界的 $`z`$ 区间以及所有名单大小一致。某常数 $`\eta>0`$ 给
$$
 \begin{split}
 0&\le1-P_{\rm av}/p_n\le e^{-\eta n},\\
 S&=\overline\Phi(c)+O(1/\sqrt n),\\
 0&\le S-P_{\min}/p_n=O(1/\sqrt n).
 \end{split}                                                        \tag{3}
$$
在最后一个尺度上有下列区别：

1. 若存在 $`a_i\ne a_j`$ 的共行对，则 $`S-P_{\min}/p_n=o(1/\sqrt n)`$。
2. 若每个共行对都有 $`a_i=a_j`$，则 $`S-P_{\min}/p_n=\Theta(1/\sqrt n)`$，但下列情形除外：$`T_i`$ 在格上，最大格距 $`h>0`$ 满足 $`e^h`$ 为整数。这个例外不能删去。

**定理 2。** 无需共行条件，在同一中央窗记
$$
                 x_0=\log N-\log\overline\Phi(c).
$$
非格点情形置 $`D=1`$。格点情形令 $`\delta\in(0,h]`$ 为 $`x_0-nT_1`$ 模 $`h`$ 的代表元，置
$$
                D=\delta-h/2+\frac{h e^{-\delta}}{1-e^{-h}} .
$$
则有
$$
 S=\overline\Phi(c)+\frac{\varphi(c)}{\sigma\sqrt n}
    \left(\log\overline\Phi(c)+\frac{\kappa}{6\sigma^2}(c^2-1)+D\right)
    +o(1/\sqrt n).                                                  \tag{4}
$$
所以在定理 1 第一种情形，把 (4) 左边换为 $`P_{\min}/p_n`$ 仍成立。这里的格点项是连续的周期函数；不必先删去门槛落在格点附近的子列。

**定理 3。** 固定 $`\epsilon>0`$。若 $`n(H+\epsilon)\le\log N\le n\log m`$，按输出串计重数，记第 $`\lceil N\rceil`$ 小的 $`J(Y)`$ 为 $`j`$，则
$$
                       e^{-j}\le P_{\min}\le C_\epsilon e^{-j}.      \tag{5}
$$
无需共行条件，常数可依赖信道。$`N>m^n`$ 时 $`P_{\min}=0`$。这是常数倍估计，连逼近最终一条可用输出的情形也包括，并非相对等价。

## 2. 截断与指数平滑

假如一个消息的成功率至少为 $`P`$，那么在所有把它列入的输出上，$`\min(1,w(Y)/P)`$ 之和至少是一。把这些不等式相加，并用每条串的 $`d`$ 个名额即得
$$
                              N\le U(P).
$$
所以 $`P_{\min}\le\widehat P`$。设 $`Y`$ 按 $`Q=q^{\otimes n}`$ 分布，$`E`$ 为独立的均值一指数变量。对 $`s>0`$ 有
$$
   \frac{s}{N}U(sp_n)
     =\mathbb E_Q\min(1,s e^{T(Y)-\log N})
     =\Pr(T(Y)+E\ge\log N-\log s).                                   \tag{6}
$$
在中央窗，$`s`$ 取固定正紧区间中的值，右侧由 Berry–Esseen 和 $`\mathbb E E=1`$ 等于 $`\overline\Phi(c)+O(n^{-1/2})`$。先代一个比该正态尾概率的下界小一半的正常数，再用 $`S\le1`$，可知 $`S`$ 也在这样的区间中。代入 $`s=S`$ 得 (3) 的第二行。

后面用到两条简单估计。记
$$
       x=\log N-\log s,\qquad b(Y)=w(Y)/(sp_n)=e^{x-T(Y)} .
$$
其一，任意长度一的区间带有 $`O(n^{-1/2})`$ 的 $`T(Y)`$ 概率。特别地，按 $`T-x`$ 的非负整数部分求和，
$$
     \sum_{b<1}b^2=\frac{N}{s}\mathbb E_Q[e^{x-T}{\bf1}_{T>x}]
                           \ll N/\sqrt n .                            \tag{7}
$$
其二，在上述 $`s`$ 区间（必要时扩大一点，但不碰零），$`U(sp_n)`$ 随 $`s`$ 减小的增加量与 $`N`$ 乘上改变量同阶。确实，单侧斜率的绝对值为 $`N/s^2`$ 乘上 $`Q\{T>x\}`$ 或 $`Q\{T\ge x\}`$，二者均有正的统一下界。因此，为使 (2) 的上界成为码的保证，只要能把损失的名额数估到相应尺度即可。

## 3. 截断上界的精细项

给出 (4) 的证明，也记下后面用的局部估计。记 $`\psi(t)=\mathbb E_q e^{itT_i}`$。由 (6)，须算
$$
 \Pr(T+E\ge x)=\frac12+\frac1\pi\int_0^\infty
  \Im\left(e^{-itx}\psi(t)^n\frac1{1-it}\right)\frac{dt}{t}.          \tag{8}
$$
这是连续点的反演式，也可先在积分中乘 $`e^{-\epsilon t}`$，交换次序用反正切，再令 $`\epsilon\downarrow0`$。下文 $`v=(x-nH)/(\sigma\sqrt n)`$ 有界。

格点情形取 $`h`$ 为最大格距，非格点情形暂令 $`h`$ 为任一非零字母差的绝对值。两种情形都有
$$
             |\psi(t)|\le\exp[-c_0\,{\rm dist}(ht,2\pi\mathbb Z)^2] . \tag{9}
$$
非格点只要把那一对取进 $`1-|\psi|^2`$；格点时各整数差的最大公因数为一，在一个周期内只须再用零点的二阶展开和紧性。令 $`t_j=2\pi j/h`$，按最近的 $`t_j`$ 切积分。

在 $`t_0`$ 一段令 $`u=t\sigma\sqrt n`$。去掉 $`e^{-iuv}`$ 后的因子为
$$
   e^{-u^2/2}
   \left(1+\frac{iu}{\sigma\sqrt n}
            -\frac{i\kappa u^3}{6\sigma^3\sqrt n}\right)
       +O\left(n^{-1}(u^2+u^6)e^{-u^2/4}\right)
$$
对 $`0\le u\le n^{1/16}`$ 成立，其余部分由 (9) 可略。积分后的零点贡献（含 $`1/2`$）为
$$
        \overline\Phi(v)+
       \frac{\varphi(v)}{\sigma\sqrt n}
             \left(1+\frac{\kappa}{6\sigma^2}(v^2-1)\right)+O(n^{-1}).
$$
这里用到高斯密度及其二阶导数的傅里叶变换。

由 (9)，其余每段乘上 $`\sqrt n`$ 后的绝对值至多 $`C/j^2`$。非格点时对于每个固定 $`j\ge1`$，在该闭段上 $`|\psi|`$ 最大值严格小于一，所以这些段之和是 $`o(n^{-1/2})`$。格点时用 $`\psi(t_j+t)=e^{it_jT_1}\psi(t)`$，同样换元，令 $`\delta_x=x-nT_1\bmod h`$，得到所有非零段之和为
$$
  \frac{\varphi(v)}{\sigma\sqrt n}
       2\sum_{j\ge1}\Im\frac{e^{-it_j\delta_x}}{t_j(1-it_j)}
                           +o(n^{-1/2}).
$$
误差对 $`v`$ 有界一致，可先截有限段，再用可和界。此级数恰为定理中的 $`D(\delta_x)-1`$：后者均值零、两端值相同，$`e^{-it_j\delta}`$ 的系数直接积分为 $`1/[it_j(1-it_j)]`$。代 $`x=\log N-\log S`$，由第 2 节可把次项中的 $`v`$ 换成 $`c`$，$`\delta_x`$ 换成 $`\delta`$。首项再展开一次，给额外的 $`\log\overline\Phi(c)`$，即证 (4)。

另外，在 $`|x-nH|\le C\sqrt n`$ 内，格点情形每个这样的格点所占概率一致为
$$
                  \frac{h\varphi(v)}{\sigma\sqrt n}+o(n^{-1/2}) ;
$$
非格点时 $`T\in x+I`$ 的概率对任一固定有界区间 $`I`$ 为
$$
                  \frac{|I|\varphi(v)}{\sigma\sqrt n}+o(n^{-1/2}).    \tag{10}
$$
前者在一个基本周期上用反演和 (9) 即得。后者先对光滑紧支撑函数作相同反演，非零段由变换的二次衰减和 (9) 控制；再用积分差任意小的两条光滑函数夹区间指示即可。

## 4. 合并两列与分组

固定一对共行列 $`i,j`$。把它们换成同一符号，其他符号不动，按换过的输出串将所有原串分为若干类。每一类 $`\mathcal B`$ 都有一个共同的输入串逐位取得该类全部输出串的最大概率。称它为该类的模板。合并后的字母熵严格小于 $`H`$；由独立有界和的大偏差估计，存在 $`\eta>0`$ 及一批类使得：

- 这批类的个数至多 $`\exp(n(H-2\eta))`$；
- 类的并有 $`Q`$ 概率不低于 $`1-e^{-2\eta n}`$；
- 每个类中合并符号的位置数 $`m_{\mathcal B}`$ 至少为 $`n(q_i+q_j)/2`$。

事实上可要求合并串的负对数概率不超过其均值加一个小的固定比例 $`n`$，再要求最后一条。必要时减小 $`\eta`$。以后只保留这批类。为每类备 $`d`$ 个消息都用该类模板，整个类的译码名单给这 $`d`$ 个消息，其他消息随意编码。所需消息数小于 $`M`$，这就得到 (3) 的平均成功率估计。

要保证最差消息，以下统一以**一组**计 $`d`$ 个消息。每组使用同一模板，给它分若干条输出串；不同组的输出不交。只要有 $`\lceil N\rceil`$ 组，就能删去多余消息。仍以 $`P=sp_n`$ 为目标。一条输出串按已选模板所给的归一化成功量就是 $`b=w/P`$。于是每条 $`b\ge1`$ 的串单独成组。对 $`b<1`$ 的串，在每个类里按原字母 $`i`$ 的个数细分，至多增加 $`n+1`$ 倍类数，每个小类内 $`b`$ 完全一样。每 $`\lceil1/b\rceil`$ 条为一组。若小类有 $`l`$ 条，组数为
$$
  \left\lfloor l/\lceil1/b\rceil\right\rfloor\ge lb-lb^2-1 .
$$
类数乘多项式仍比 $`N`$ 指数小，舍去的类的 (2) 值也至多 $`N e^{-2\eta n}/s`$。所以 (7) 表明能得到至少
$$
                              U(P)-O(N/\sqrt n)
$$
组。由第 2 节的斜率下界，取 $`s=S-C_1/\sqrt n`$ 且 $`C_1`$ 足够大便够。这完成 (3)。

## 5. 不同大小的串能否真补缺？

先设有一对共行列 $`i,j`$ 满足 $`a_i\ne a_j`$，就用这一对作第 4 节的合并。按 $`Q`$ 给定类 $`\mathcal B`$ 后，$`T`$ 是一个平移并缩放了的二项变量：试验 $`m_{\mathcal B}`$ 次，成功率 $`q_i/(q_i+q_j)`$，相邻档差的绝对值 $`h_0=|J_i-J_j|>0`$。其任意单位区间的条件概率都是 $`O(n^{-1/2})`$，常数与类无关。故 (7) 可逐类使用：
$$
              \sum_{Y\in\mathcal B:\ b<1} b^2
                       \ll N Q(\mathcal B)/\sqrt n .                  \tag{11}
$$

固定大常数 $`K`$。条件均值 $`\mathbb E[T\mid\mathcal B]`$ 距 $`nH`$ 超过 $`K\sqrt n`$ 的类合计概率至多 $`\sigma^2/K^2`$，由全方差公式即得。对这些类沿用第 4 节的办法，误差由 (11) 控制。对剩余的类，令
$$
     L=\sum_{Y\in\mathcal B:\ b<1} b
       =\frac{N}{s}Q(\mathcal B)\Pr(T>x\mid\mathcal B)
       \gg_K N Q(\mathcal B) .
$$
最后一步用条件方差与 $`n`$ 同阶及 Berry–Esseen。只讨论 $`b<1`$ 的串；较大的串照旧单独成组。

称 $`1/n<b<1`$ 的串为中串，其他的为小串。中串的 $`b`$ 之和至多
$`O(NQ(\mathcal B)\log n/\sqrt n)=o_K(L)`$，因为 $`0<T-x<\log n`$。其中最大的一档中串的**条数**也是 $`o_K(L)`$：若有中串，轻于一的首档至少为 $`e^{-h_0}`$，因条件均值接近门槛而二项的两端距均值都为线性量级。这一档的条数由其质量控制。

备 $`\lfloor L/(1+1/n)\rfloor`$ 个组位。若 $`L<4`$，直接全丢，损失小于四。否则组位数至少为 $`L/2`$（$`n`$ 足够大）。把最大档中串逐条放进不同组位。余下每条中串大小至多 $`e^{-h_0}<1`$，每次放入当前总量最小的一组。因全体中串的总量是 $`o_K(L)`$，放之前总能找到一个总量为 $`o_K(1)`$ 的组位，放后不超过一。接下来只用小串把每组补到至少一，至多超过 $`1/n`$，由组位数的选择总量必够。于是此类损失至多 $`L/n+4`$。

合并上述估计，组数下界为
$$
                  U(P)-O(N/(K^2\sqrt n))-O(N/n)-o(N/\sqrt n).
$$
第一项误差的常数不依赖 $`K`$。先令 $`n`$ 增大，再令 $`K`$ 增大，利用第 2 节的斜率即得定理 1 第一项。这里没有假设每一条轻串都能任意拆开，也没有给译码器外加随机数。

## 6. 所有共行对都等大时

假设每个共行对的两个最大值都相等。对固定输入串 $`X`$，所有使 $`W^n(Y\mid X)=w(Y)`$ 的输出串必有同一 $`w(Y)`$。称它们为精确串，其他串的概率至多为 $`\rho w(Y)`$，其中 $`\rho<1`$ 是单表上未达最大值的比值的最大值（空集取零）。

令 $`P=P_{\min}`$，由 (3)，$`s=P/p_n`$ 仍在固定正紧区间内。标出一组输出串 $`\mathcal L`$，使在这些串上
$$
          \alpha\le b=w/P\le \alpha'<1,\quad
          {\rm dist}(1/b,\mathbb Z)\ge\alpha                         \tag{12}
$$
对某些固定 $`0<\alpha<\alpha'<1`$ 成立。下面证明
$$
                           U(P)-N\gg |\mathcal L| .                   \tag{13}
$$
看达到保证的一份码。对每个消息，把列入它的所有输出串的 $`\min(1,b)`$ 相加为费用 $`F`$，有 $`F\ge1`$。若其中有标记串，则 $`F-1`$ 至少是一个固定正常数。确实：

- 有 $`b\ge1`$ 的串时，光这条和一条标记就给 $`F\ge1+\alpha`$。
- 否则若有一条标记不是精确串，损失至少为 $`(1-\rho)\alpha`$。
- 剩下时所有精确串的 $`b`$ 都等于标记的那个值。若其条数为 $`k`$，则 $`|kb-1|\ge\alpha^2`$。若已超过一便足够；若尚不足一，则还要从非精确串得到至少 $`\alpha^2`$ 的成功量，费用与成功量之差至少为 $`(1-\rho)\alpha^2`$。

因每个标记的费用至少为 $`\alpha`$，所以有标记时 $`F-1`$ 还至少是标记条数的一个固定正倍数。再把标记串上没有用到的名单名额也按其费用计入，合计 $`dU(P)-M\gg d|\mathcal L|`$，证明 (13)。

若非格点，可把 $`T-x`$ 取在一个固定正区间内，使其指数与各整数分离。由 (10) 得该带 $`Q`$ 概率 $`\gg n^{-1/2}`$，转换到条数即为 $`\gg N/\sqrt n`$。若在格上，记 $`r=e^h`$，则从首个严格小于一的 $`b`$ 档起，各档的 $`1/b`$ 依次为 $`u,ur,ur^2,\ldots`$，$`1<u\le r`$。当 $`r`$ 不是整数时，对任一 $`1\le u\le r`$ 不可能所有这些数都为整数，否则前两项迫 $`r`$ 有理，而既约分母的任意次幂都须整除 $`u`$。紧性给出一个固定的档数与分离距离，使首若干档内总有一个与整数有此距离的档。格点局部估计保证这些有界位移的档在充分大的 $`n`$ 都存在，所选一档仍给 $`\gg N/\sqrt n`$ 条标记。因此由 (13) 和第 2 节的斜率上界，$`S-s\gg1/\sqrt n`$，证毕。

**恰好无损的例子。** 两行分别在互不相交的一个、两个字母上均匀分布，即
$$
                  W=\begin{pmatrix}1&0&0\\0&1/2&1/2\end{pmatrix}.
$$
于是 $`q=(1/2,1/4,1/4)`$，$`r=2`$。令 $`k_0=\lfloor n/2\rfloor`$，$`P=2^{-k_0}`$，$`d=1`$，取
$$
          M=U(P)=\sum_{k=0}^n\binom nk 2^{\min(k,k_0)} .
$$
恰有 $`k`$ 个第二行位置的每个模板有 $`2^k`$ 条精确输出。若 $`k\le k_0`$ 则一条一组；否则每 $`2^{k-k_0}`$ 条一组。不同模板的输出不交，所以 $`P_{\min}=\widehat P=P`$。右半二项尾与全和上界给 $`M\asymp 2^{n+k_0}`$，确有 $`\log M=nH+O(1)`$。相反，分别在二、三个不同字母的两不交集合上均匀分布的两行，给 $`r=3/2`$，便有定理 1 第二项的严格量级。

## 7. 从熵右侧到最后一条输出

证明 (5)。取最轻代价的 $`\lceil N\rceil`$ 条输出，每条单配至多 $`d`$ 条消息，逐位选最大行，给出下界。$`N>m^n`$ 时至少有一个消息没有名额。下设 $`N\le m^n`$。

给定常数 $`B>0`$。对任意码，删去所有被 $`J(Y)<j-B`$ 的串列入的消息。剩余消息数至少为
$$
                   d\cdot\#\{Y:j-B\le J(Y)<j\},
$$
因为严格小于 $`j`$ 的串数至多为 $`\lceil N\rceil-1<N`$。这条带中每条输出至多贡献 $`d e^{B-j}`$ 的总成功量。因此取大而固定的 $`B`$，只要证明
$$
         \sum_{J(Y)\ge j} e^{j-J(Y)}
                    \ll \#\{Y:j-B\le J(Y)<j\},                        \tag{14}
$$
就有剩余消息的平均成功至多 $`C_\epsilon e^{-j}`$，从而有最小成功上界。

先记 $`\mu_\beta`$ 为单字母分布 $`\pi_\beta(i)\propto e^{-\beta J_i}`$ 下的 $`J_i`$ 均值。它关于 $`\beta`$ 严格递减，导数是负方差。因为
$$
            N\le\#\{J\le j\}\le e^{j+n C_\infty},
$$
故 $`j/n\ge\mu_1+\epsilon`$。取固定小 $`\delta>0`$ 使 $`\mu_0+\delta<\max J_i`$。若 $`j/n\le\mu_0+\delta`$，取使 $`\mu_\beta=j/n`$ 的 $`\beta`$，它在一个上端严格小于一的紧区间内，方差一致正。两侧除以共同因子 $`(\sum_i e^{-\beta J_i})^n e^{\beta j}`$ 后，左侧为 $`\pi_\beta^{\otimes n}`$ 下 $`J\ge j`$ 部分的 $`e^{-(1-\beta)(J-j)}`$ 积分，按单位间隔由 Berry–Esseen 得 $`O(1/\sqrt n)`$。右侧是左邻带上的 $`e^{\beta(J-j)}`$ 积分，权有正常数下界，取 $`B`$ 足够大由同一定理得 $`\gg1/\sqrt n`$。不用假定格点有多密。

余下 $`j/n>\mu_0+\delta`$。令 $`\mathcal A=\{Y:J(Y)\ge j\}`$。对每条串均匀随机选一位换为均匀随机字母，这个转移矩阵对称。从 $`\mathcal A`$ 内任一串出发，期望代价降幅至少为 $`\delta`$。把这个期望对 $`\mathcal A`$ 求和，内部有向边两两抵消，故至少有 $`\delta|\mathcal A|`$ 的总降幅来自离开的边。把 $`B`$ 取到不小于单字母极差，每条这样的边落在右边的带内，降幅至多 $`B`$，而每个终点的总入边权重至多一。于是右边的条数至少为 $`\delta|\mathcal A|/B`$，充分证明 (14)。这一步也包括 $`j=n\max J_i`$ 时可能有很多条串同分的情形。

以上给的是确定性名单的结果。允许对消息做共享随机置换会改变逐消息准则，不能再用本文关于不可分名额的论证。
