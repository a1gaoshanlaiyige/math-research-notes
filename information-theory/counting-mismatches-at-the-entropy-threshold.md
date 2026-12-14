# 强逆的熵门槛上，错几位才合算？
## Counting mismatches at the entropy threshold

*纸面候选证明。未经外部评审或机器形式化，不作优先权断言。*

**Abstract.** Consider a fixed finite channel with nonconstant column maxima, such that no row attains two column maxima. We study deterministic list decoding, without feedback and without a composition constraint. At the entropy of the normalized maxima, the ratio of average to worst-message success has order $`\sqrt n/\log n`$. We give the two leading terms for average success and a relative equivalent for worst-message success in the central window. A wider transition has a sum indexed by the number of off-maximum uses. Its index changes scale twice near the edge of the geometric regime. Outside the transition on the lower-rate side we give a log equivalent for the correction to the exponent.

**从一张小表看问题。** 看信道
$$
                   W=\begin{pmatrix}1&0\\1-p&p\end{pmatrix},
                   \qquad 0<p<1 .
$$
输出串中每个 1 必须由第二行产生。为了最大化这条串的概率，其他位置全部用第一行。现在想让同一条输入串同时服务许多输出串，可以让若干个原来预期为 1 的位置变为 0：每变一处，概率相对于新串自己的最大值打一个 $`1-p`$ 的折扣。多变一处却可能把可选的串数放大近 $`n`$ 倍。问题是把这个收益转成**所有消息**同时得到的保证，同时不能把同一份译码名额借给两个组。

下文中第一档的答案并不只是打一次折：在正中央，恰有 $`k`$ 处偏离的各档贡献按 $`(1-p)^k`$ 相加，从 $`k=1`$ 开始。平均成功还可以取 $`k=0`$ 那一档，它比后面的各档大一个量级。

## 1. 模型和最靠近门槛的公式

固定有限无费用离散无记忆信道 $`W`$，输入行记为 $`W_x`$。删去恒不出现的输出，输出集记为 $`\mathcal Y`$，大小为 $`m`$。编码把 $`M`$ 个消息各送到长度 $`n`$ 的一个输入串，**允许重名码字**，不使用反馈。译码对每条输出串给一份至多含 $`d`$ 个消息的名单，$`1\le d\le M`$。两端均为确定性。写
$$
 N=M/d,\qquad
 P_{\rm av}=\max_{\rm code} M^{-1}\sum_{j=1}^M P_j,\qquad
 P_{\min}=\max_{\rm code}\min_j P_j ,
$$
其中 $`P_j`$ 是给定消息 $`j`$ 的正确入选概率。不同消息即使用同一串，也各占名单上一个名额。所有对数自然。

定义
$$
 a_i=\max_x W_x(i),\quad A_i=\{x:W_x(i)=a_i\},\quad J_i=-\log a_i,
 \qquad C_\infty=\log\sum_i a_i,\quad q_*(i)=e^{-C_\infty}a_i .
$$
全文假设
$$
    a_i\text{ 不全相等},\qquad A_i\cap A_j=\varnothing\quad(i\ne j).       \tag{1}
$$
第二条不要求每列的最大值只由一行取得，也允许从未取到最大值的额外行。令
$$
 \begin{split}
 H_*&=H(q_*),\quad \sigma_*^2=\operatorname{Var}_{q_*}J,\qquad
 p_n=e^{nC_\infty}/N,\\
 r&=\max_{i,\ x\in A_i,\ j\ne i}\frac{W_x(j)}{a_j},\qquad
 \lambda_0=\log(1/r).
 \end{split}
$$
这里 $`\sigma_*>0`$，且 $`0<r<1`$：有一列最大值小于一，实现它的行必须还在别处有正质量。逐输出把名单的 $`d`$ 个位置都按该串最大概率计价即得 $`P_{\rm av}\le p_n`$。

[Joudeh–Tan，式 (9)–(15)、引理 3 和定理 1(a)](https://arxiv.org/pdf/2610.05791#page=3) 描述了强逆指数何时开始沿直线 $`R-C_\infty`$ 走。按其记号，在指定输出律为 $`q_*`$ 且每个正联合坐标均取到列最大值的联合分布中，取最小的互信息。由 (1)，输入决定输出，故该最小值就是 $`H_*`$。反之若有行在两列取到最大值，选这行匹配这两列，其他列任选匹配行，就有互信息严格小于 $`H_*`$。本篇仅处理 (1) 的门槛；它严格超过容量，因为容量不超过 $`C_\infty`$（以 $`q_*`$ 测每行相对熵），而 $`H_*=C_\infty+q_*J>C_\infty`$。下述证明不依赖已知指数公式。相关的常数倍界见 [Three prefactors above capacity，第 7 节](three-prefactors-above-capacity.md)。

**定理 1。** 令 $`\log N=nH_*+z\sqrt n`$，允许 $`z`$ 在任一固定有界区间内变动。写 $`\Phi,\varphi`$ 为标准正态分布函数和密度，$`\ell=\log n`$。则
$$
 \begin{split}
 \frac{P_{\min}}{p_n}
   &=\frac{r}{1-r}\,\frac{\ell}{\sigma_*\sqrt n}
                       \varphi(z/\sigma_*)+o(\ell/\sqrt n),\\
 \frac{P_{\rm av}}{p_n}
   &=\Phi(z/\sigma_*)+
       \left(\frac12+\frac r{1-r}\right)
       \frac{\ell}{\sigma_*\sqrt n}\varphi(z/\sigma_*)+o(\ell/\sqrt n).
 \end{split}                                                        \tag{2}
$$
首式因此是相对等价。不会要求 $`J`$ 非格点。开头的例子有 $`q_*=(1,p)/(1+p)`$，$`r=1-p`$。

## 2. 从有界错位到越来越多的错位

以下只要求 $`\log N/n\to H_*`$。引入
$$
 q_\beta(i)=a_i^\beta/\sum_j a_j^\beta,\quad
 j_\beta=q_\beta J,\qquad \sigma_\beta^2=\operatorname{Var}_{q_\beta}J.
$$
因 $`H(q_\beta)'=-\beta\sigma_\beta^2<0`$（$`\beta>0`$），对充分大的 $`n`$，有唯一正数 $`\beta`$ 满足 $`nH(q_\beta)=\log N`$，且 $`\beta\to1`$。以下 $`\beta`$ 均指这个数。定义
$$
 \begin{split}
 p_0&=e^{-nj_\beta}=p_n e^{-nD(q_\beta\Vert q_*)},\quad
 \theta=1-1/\beta,\quad \lambda=\theta\ell,\qquad
 K_*=\begin{cases}n r^{1/\theta},&\theta>0,\\0,&\theta\le0,\end{cases}\\
 b_i&=\max_{x\in A_i}\#\{j\ne i:W_x(j)=r a_j\},\qquad
 c_\beta=\sum_i q_\beta(i)b_i,\qquad c_*=c_1 .
 \end{split}                                                       \tag{3}
$$
特别地 $`c_\beta`$ 上下有正的常数界。对输出串 $`y`$ 写
$$
 u(y)=\sum_{s=1}^n J_{y_s}-nj_\beta,\qquad
 Q=q_\beta^{\otimes n},\qquad Q(y)=N^{-1}e^{-\beta u(y)}.
$$
再置
$$
 t_0=\ell/(2\beta),\qquad
 B_n=\int_{u\le t_0}e^{(\beta-1)u}\,dQ.
$$
只有平均准则用 $`B_n`$。其确切意义是把 $`u\le t_0`$ 的各输出概率按列最大值计入，除以 $`Np_0`$。

**定理 2。** 在 (1) 下，任意 $`d`$ 都适用以下结论。

(i) 若 $`\lambda`$ 有固定下界、$`K_*\le\ell^3`$，置
$$
 L_k=\frac{(nc_\beta)^k}{k!},\qquad
 A(k)=r^k L_k^\theta,\qquad
 S_n=\frac{\ell}{\sigma_\beta\sqrt{2\pi n}}\,
       \frac{2\sinh(\lambda/2)}{\lambda}\sum_{k=1}^n A(k),            \tag{4}
$$
其中双曲正弦的比值在零处取一。则
$$
              P_{\min}/p_0=(1+o(1))S_n,\qquad
              P_{\rm av}/p_0=B_n+(1+o(1))S_n .                    \tag{5}
$$
即使 $`B_n`$ 很大，第二式也是对剩余量的估计。

(ii) 若 $`\lambda\to-\infty`$，则 (5) 仍成立，但换用
$$
                S_n=\frac{r n^{-1/(2\beta)}}{(1-\beta)\sigma_\beta\sqrt{2\pi}} .
                                                                        \tag{6}
$$

(iii) 若 $`\theta>0,\ K_*\ge\ell^3`$，则
$$
       \log(P_{\min}/p_0)\ \sim\ \log(P_{\rm av}/p_0)
                     \ \sim\ c_\beta\theta K_* .                    \tag{7}
$$
这是**对数**等价，不是成功率相对等价。分界用 $`\ell^3`$ 是为方便估计；三部分允许按子列使用。真正的过渡尺度见第 7 节。

## 3. 分账与分组

对一条输入串 $`x`$ 和一条输出串 $`y`$，写
$$
 R_{xy}=\prod_{s=1}^n \frac{W_{x_s}(y_s)}{a_{y_s}},
 \qquad W^n_x(y)=p_0 e^{-u(y)} R_{xy}.
$$
输入的一个位置若在某个 $`A_i`$ 中，称其标号为 $`i`$；否则无标号。后者的个数记 $`l`$，有标号但与输出不符的个数记 $`k`$。由有限性，存在固定 $`0<r_0<1`$ 使
$$
                        R_{xy}\le r_0^l r^k .
$$
每条消息与列出它的每条输出配成一对，下文对任意一部分这样的对 $`\mathcal B`$ 记
$$
 T(\mathcal B)=\frac1M\sum_{(j,y)\in\mathcal B}e^{-u(y)}R_{x(j)y}.
$$
它是平均成功中这部分的贡献除以 $`p_0`$。若在每个输出上 $`R_{xy}\le w(y)`$，则按名单计数有
$$
 T(\mathcal B)\le \int_{Y(\mathcal B)}e^{(\beta-1)u}w(y)\,dQ ,
                                                                        \tag{8}
$$
其中 $`Y(\mathcal B)`$ 为涉及的输出集。若 $`\theta>0`$，对均值用 Hölder 不等式，按每个输出至多 $`d`$ 项，有
$$
 T(\mathcal B)\le Q(Y(\mathcal B))^{1/\beta}
       \left(\frac1M\sum_{(j,y)\in\mathcal B} R_{x(j)y}^{1/\theta}\right)^\theta .
                                                                        \tag{9}
$$
第二因子可先固定每条输入，对一切符合条件的输出求和。

**切开零错位档。** 在 (i)、(ii) 中分别取
$$
 H=\sqrt\ell,\qquad H=(1-\beta)^{-1/2}.
$$
两者均有 $`H\to\infty,\ H=o(\ell),\ |\beta-1|H=o(1)`$；在 (i) 用到了 $`K_*\le\ell^3`$ 使 $`\lambda`$ 有上界。下文称 $`u<t_0-H`$ 的输出为重输出。由 Berry–Esseen 不等式，$`Q`$ 下任一单位段的概率至多 $`C/\sqrt n`$，常数一致，因为字母有限且 $`\sigma_\beta\to\sigma_*>0`$。向左分段得
$$
 \#\{u<t_0-H\}=N\int_{u<t_0-H} e^{\beta u}\,dQ
                         =O(N e^{-\beta H})=o(N).                    \tag{10}
$$
每个重输出最多触及 $`d`$ 个消息。对最小准则，去掉被这些输出触及的所有消息，余下仍有 $`(1-o(1))M`$ 条，取其平均即给最小值的上界。因此只须把其余输出对 $`T`$ 的贡献上界证到 $`(1+o(1))S_n`$。对平均准则，重输出贡献至多 $`B_n`$。零档边缘 $`|u-t_0|\le 2H`$ 的 (8) 上界是
$$
 O(H e^{(\beta-1)t_0}/\sqrt n)=o(S_n);
$$
在 (i) 用 $`A(1)`$ 有正下界，在 (ii) 用 $`(1-\beta)H\to0`$。故重输出的全额价值除以 $`Np_0`$ 已是 $`B_n+o(S_n)`$。

反过来，若能只用 $`u>t_0`$ 的输出得到 $`M`$ 条消息、每条至少 $`(1-o(1))p_0 S_n`$，就已给最小准则的下界。平均准则另造一份码：从刚才的码中仅留相应数量的达标消息，腾出 $`d\cdot\#\{u<t_0-H\}`$ 条消息，给每个重输出配 $`d`$ 个取逐列最大值的编码，且在该输出上列出它们。这给 $`B_n+ S_n+o(S_n)`$ 的下界，没有把每条消息的保证也抬到这个数。

**同型输出的分组。** 这里给一条会在三个区间使用的计数。对每个 $`i`$ 选一行 $`x_i\in A_i`$ 实现 $`b_i`$，称 $`i\to j`$ 为准许的替换，若 $`i\ne j,\ W_{x_i}(j)=r a_j`$。在准许的有向对上以 $`q_\beta(i)/c_\beta`$ 为概率作 $`k`$ 次独立选择。固定一组概率最大的计数 $`m_{ij}`$，其多项式概率至少 $`(k+1)^{-m^2}`$。令 $`s_i=\sum_j m_{ij}`$。

固定目标输出类型，其各字母的个数记为 $`n_i`$，令 $`\delta=\max_i|n_i/n-q_\beta(i)|`$。假设 $`k=o(n),\ \delta=o(1)`$。以这些输出串为叶，以计数
$$
                    \widetilde n_i=n_i+s_i-\sum_j m_{ji}
$$
的字母串为中心。每个中心把 $`m_{ij}`$ 个 $`i`$ 换成 $`j`$ 得到叶，所有这类点对连边。中心按标号逐位编码为 $`x_i`$，故对每个相邻叶子都有 $`R_{xy}=r^k`$。坐标置换在每一侧分别传递，所以这是双正则图。中心度数为
$$
 D_k=\frac{\prod_i(\widetilde n_i)_{s_i}}{\prod_{ij}m_{ij}!}
 \ \ge\ L_k (k+1)^{-m^2}
         \exp[-C(k\delta+k^2/n)],                                  \tag{11}
$$
其中 $`(b)_s`$ 是下降阶乘。确实逐因子用 $`nq_\beta(i)`$ 替换，累计对数误差如上，再用所选多项式概率下界。

若尚有比例 $`\xi`$ 的叶子未用，则平均每个中心仍连到 $`\xi D_k`$ 片未用叶。因此可反复挑一个中心，取定量相邻叶作一组，只删除这组叶，**不删中心**。一组可服务至多 $`d`$ 条同码字消息，每条均享受相应叶子的总概率。不同组叶子不相交就满足名单约束，中心重复无碍。不同目标类型亦不相交，故在各类型中独立分组合法。

## 4. 宽度约为一个对数的各档

本节证明 (i)。记
$$
 K=\lceil e^3 m\ell^3\rceil,\qquad
 t_k=\frac{\log L_k+\ell/2}{\beta}\quad (0\le k\le K),\qquad
 \mathcal S=\sum_{k=1}^n A(k).
$$
有 $`t_k-t_{k-1}=(\ell+\log c_\beta-\log k)/\beta\sim\ell`$ 一致成立，且 $`t_K=O(\ell^4)`$。下文常数可以依赖于 $`\lambda`$ 的固定下界和信道。

先注意 $`\sum_{k>K}A(k)=o(1)`$。当 $`\theta\le0`$，用 $`L_k\ge c_\beta^k`$ 得几何界；当 $`0<\theta\le\lambda_0/(2\ell)`$，用 $`L_k\le(mn)^k`$ 亦同。其余情形用
$$
                  A(k)\le(e mK_*/k)^{\theta k}\le e^{-2\theta k}
                          \qquad (k>K).
$$
而 $`\mathcal S`$ 至少为正常数。对任一 $`1\le k\le K`$，将区间 $`(t_{k-1},t_k]`$ 两端各任意移动 $`O(H)`$ 得 $`I_k`$，则一致地
$$
       r^k\int_{u\in I_k}e^{(\beta-1)u}\,dQ
        =(1+o(1))\frac{\ell A(k)}{\sigma_\beta\sqrt{2\pi n}}
                                \frac{2\sinh(\lambda/2)}{\lambda}.   \tag{12}
$$
事实上，区间在 $`o(\sqrt n)`$ 内，正态密度可换成中央密度。由 Berry–Esseen 再分部积分，误差为 $`O(A(k)/\sqrt n)`$，因 $`r^k e^{(\beta-1)t_k}=A(k)e^{\lambda/2}`$，且
$`(\beta-1)(t_k-t_{k-1})=\lambda+O(\log\ell/\ell)`$。指数积分就给 (12)。端点如何纳入均无妨。还可只保留 $`\delta\le n^{-1/3}`$ 的典型叶，因 $`Q`$ 的非典型概率至多 $`C e^{-c n^{1/3}}`$。

### 4.1 上界：低代价的错位能伸到多远

以下限制在 $`u\ge t_0-H`$。先剔除非典型叶、$`l>K`$ 或 $`k>K`$ 的对，损失指它们对 $`T`$ 的贡献，总计 $`o(S_n)`$。若 $`\theta\le0`$，这是 (8) 与 $`e^{(\beta-1)u}\le1`$ 的直接结果。若 $`\theta>0`$，在 (9) 中任一有标号位置的幂和至多 $`1+m r^{1/\theta}`$，无标号的至多 $`m r_0^{1/\theta}=o(1)`$。故乘积至多 $`e^{mK_*}`$，足以排掉非典型叶。若 $`0<\theta\le\lambda_0/(2\ell)`$，对多于 $`K`$ 个错位或无标号位置先抽出 $`R_{xy}^{1/2}\le\max(r,r_0)^{K/2}`$，剩余因子的相应幂和乘积至多 $`e^m`$。若 $`\theta>\lambda_0/(2\ell)`$，$`l>K`$ 由
$$
                     e^{mK_*}(m r_0^{1/\theta})^K
$$
取 $`\theta`$ 次幂后排掉；对 $`k>K`$ 先在有标号位置求和，不计无标号位置的收缩，幂和至多
$$
                \sum_{j>K}(mK_*)^j/j!\le C e^{-2K}.
$$
取 $`\theta`$ 次幂后为 $`e^{-\Omega(\ell^2)}`$，足够。

剩下的对中，记 $`h`$ 为 $`k`$ 个错位中单点比值严格小于 $`r`$ 的个数。有限性给某 $`c>0`$ 使
$$
       R_{xy}\le r^k e^{-c(h+l)} .
$$
对每一固定码字，给定 $`k,h,l`$，可能的典型输出数目至多
$$
  m^l\frac{(mn)^h}{h!}\,
      \frac{[nc_\beta(1+O(n^{-1/3}))]^{k-h}}{(k-h)!}
          \ \le\ L_k\exp\{C[1+l+h\log(K+2)]\}.                      \tag{13}
$$
确实有标号位置各标号的频率与典型叶差 $`O(K/n)`$；故所有恰付 $`r`$ 的可选单点替换总数不超过 $`nc_\beta+O(n^{2/3})`$。忽略重复占位置的限制只会增大上界，且 $`K n^{-1/3}=o(1)`$。

取固定 $`C'>C+1`$。可以再丢掉
$$
                 u> t_k+H+C'[l+h\log(K+2)]                        \tag{14}
$$
的对：按 (13) 逐条码字估算，每一组指标至多贡献
$`C L_k r^k e^{-t_k-H}\le C'' A(k)e^{-H}/\sqrt n`$，
因为 $`\lambda`$ 有界。指标数只有对数的固定次幂，故总计 $`o(S_n)`$。

对 $`t_{j-1}+2H<u\le t_j+2H`$，$`1\le j\le K`$，每个留下的比值都满足 $`R_{xy}\le r^j`$。在 $`k\ge j`$ 时显然；$`k<j`$ 时，由未触发 (14) 可知
$$
     C'(l+h\log(K+2))\ge H+(j-1-k)\ell/2 .
$$
从而 $`c(h+l)\ge(j-k)\lambda_0`$，因为 $`H/\log(K+2)\to\infty`$。所以 (8)、(12) 对每档都给出所需上界。

仍须处理最后一档以外的叶。设 $`u=t_K+2H+v,\ v>0`$。同理
$$
      C'(l+h\log(K+2))\ge H+v+(K-k)\ell/2
$$
给出 $`R_{xy}\le r^K\exp(-c' v/\log(K+2))`$。因 $`\beta-1=O(1/\ell)`$，用 (8) 逐单位段相加花
$`O(A(K)\log(K+2)/\sqrt n)=o(S_n)`$。再用第 3 节处理最左边缘，完成上界。

### 4.2 下界：在每档内分完几乎所有叶子

用 $`1\le k\le K`$ 中满足 $`A(k)\ge\mathcal S e^{-H/3}`$ 的档。各取典型的
$$
                    t_{k-1}+H<u<t_k-H
$$
上的叶子。按 (12)，它们的总质量 $`\sum_k\sum_y r^k e^{-u(y)}`$ 为 $`(1+o(1))N S_n`$，因为舍弃档权重的和是 $`o(\mathcal S)`$。固定小常数 $`\varepsilon>0`$，置 $`S=(1-\varepsilon)S_n`$。在每个目标类型上用 (11) 分组，组长取
$$
                         \left\lceil S e^u r^{-k}\right\rceil .
$$
取整前的量一致趋于无穷，因为 $`u>t_0+H`$ 且 $`S\gg\ell/\sqrt n`$。另一方面由 $`u<t_k-H`$，
$$
 \frac{S e^u r^{-k}}{L_k}\le C\ell e^{-H}\frac{\mathcal S}{A(k)}
                       \le C\ell e^{-2H/3}.
$$
此式比任何固定负次的 $`\ell`$ 都小，因此 (11) 保证只要未用叶比例至少为 $`1/\ell`$，就仍能取出一组。每组的归一化质量为 $`(1+o(1))S`$ 且至少为 $`S`$。各类型仅损失 $`o(1)`$ 比例的质量，于是组数至少为 $`(1-o(1))N/(1-\varepsilon)`$，超过 $`N`$。每组配至多 $`d`$ 条消息足够。由 $`\varepsilon`$ 任意及第 3 节的分账，得 (5)。

## 5. 速率稍高一侧

现在 $`\lambda\to-\infty`$，即 $`\beta<1`$ 且 $`\gamma=1-\beta`$ 满足 $`\gamma\ell\to\infty`$，同时 $`\gamma\to0`$。仍按 (10) 只管 $`u\ge t_0+H`$。对所有 $`k\ge1`$，(8) 可取 $`w=r`$；$`k=0`$ 且 $`l`$ 大于充分大的固定常数也可。余下 $`k=0`$ 且 $`l`$ 有界，每条码字只能对应有界个输出，贡献 $`O(e^{-t_0-H})=o(S_n)`$。

按 Berry–Esseen 分部积分，
$$
 \int_{u\ge t_0+H}e^{-\gamma u}\,dQ
       \sim \int_{t_0+H<u<t_0+\ell/2} e^{-\gamma u}\,dQ
       \sim \frac{e^{-\gamma t_0}}{\gamma\sigma_\beta\sqrt{2\pi n}} .
                                                                        \tag{15}
$$
确实，短窗上正态密度可用中央值，指数积分由 $`\gamma H\to0,\ \gamma\ell\to\infty`$ 算出，分部积分误差为 $`O(e^{-\gamma t_0}/\sqrt n)`$；窗后分单位段是几何尾。因 $`e^{-\gamma t_0}/\sqrt n=e^{-t_0}`$，上界即 (6)。

下界在 (15) 的短窗内留典型叶，所损仍是相对 $`o(1)`$。只用 $`k=1`$，(11) 给中心度数 $`\gg n`$。按上节组长取 $`S=(1-\varepsilon)S_n`$；取整前组长至少为常数乘 $`e^H/\gamma`$，至多为常数乘 $`\sqrt n/\gamma=o(n/\ell)`$。故分组仍能用完 $`1-o(1)`$ 比例，质量足够。重输出照旧分账，证得 (ii)。

## 6. 速率稍低一侧，错位数已超过对数的幂

现设 $`\theta>0,\ K_*\ge\ell^3`$。写 $`w=r^{1/\theta}=K_*/n\to0`$，则 $`\theta\ge\lambda_0/\ell`$ 且 $`w`$ 比 $`\theta`$ 的任一固定正次幂更小。

**上界。** 在 (9) 中，不分重、轻输出。幂和的乘积界仍为 $`e^{m K_*}`$。令 $`\delta_0=w^{1/4}`$。目标类型偏差 $`\delta>\delta_0`$ 的对可忽略，因为 $`Q`$ 下该概率至多 $`C e^{-c n\sqrt w}`$。若 $`l> n\delta_0`$，用额外因子 $`(m r_0^{1/\theta})^l`$ 即可。若 $`k>n\delta_0`$，用
$$
             \sum_{j>n\delta_0}(mK_*)^j/j!
                       \le \exp[-c n\delta_0\log(1/w)]
$$
再取 $`\theta`$ 次幂，也趋于零。

对剩余各对，其输入的标号频率逐个距 $`q_\beta`$ 至多 $`3\delta_0`$。对标号 $`i`$ 的任一位置，其幂和至多 $`1+b_i w+o(w)`$，这是有限表上严格小于 $`r`$ 的比值的贡献为 $`o(w)`$。无标号位置记一作上界。故逐码字的幂和乘积至多 $`\exp[(c_\beta+o(1))K_*]`$。由 (9) 得
$$
                P_{\rm av}/p_0\le o(1)+\exp[(c_\beta+o(1))\theta K_*].
$$

**下界。** 取 $`k`$ 为最接近 $`c_\beta K_*`$ 的整数；$`k=o(n)`$ 且 $`k\gg\ell^3`$。此处及下文 $`\gg`$ 表示大于一个正常数倍。由 Stirling 公式，
$$
       \log L_k=k(1+\lambda_0/\theta)+O(\ell),\qquad
       \ell+\frac{k^2}{n\theta^2}=o(\theta k).                       \tag{16}
$$
取一个类型，使 $`u=\beta^{-1}\log L_k+O(1)`$，且 $`\delta=O(k/(n\theta))`$。可行性来自 $`J`$ 至少有两个不同值：先将 $`nq_\beta`$ 取整到总数 $`n`$，再把 $`O(k/\theta)=o(n)`$ 个位置从较低值挪到较高值；每一步的常差足够使末端误差有界。

该类型的 $`Q`$ 概率至少 $`\exp[-C(\ell+n\delta^2)]`$，由多项式计数和满支撑邻域内相对熵的二次上界。每条叶子 $`Q`$ 概率为 $`N^{-1}e^{-\beta u}`$。故叶数至少为
$$
       N L_k\exp[-C'(\ell+k^2/(n\theta^2))],
$$
而 (11) 的中心度数至少为 $`L_k\exp[-C'(\ell+k^2/(n\theta^2))]`$，适当放大同一个 $`C'`$。取后一界的四分之一向下取整为组长，直到用掉至少一半的叶子，至少得到 $`N`$ 组。每一组的归一化成功率对数至少
$$
       \log L_k-u-k\lambda_0-o(\theta k)
               =\theta\log L_k-k\lambda_0-o(\theta k)
               =\theta k+o(\theta k).
$$
这里最后等式按 (16) 计算，误差不指定符号。得 (7)。

## 7. 两个内层尺度与中央公式

先从 (4) 看是哪一档贡献最多。若 $`\lambda\to L<\lambda_0`$，$`L`$ 有限，则
$$
             \mathcal S\longrightarrow
                       \frac{r e^L}{1-r e^L}.
$$
确实每一项趋于 $`(re^L)^k`$，且有可和几何上界。随着 $`\lambda`$ 接近 $`\lambda_0`$，这不能直接外推。精确地，$`c_*=c_1`$ 如 (3)，有
$$
 \begin{array}{ll}
 \lambda=\lambda_0+(s+o(1))(\log\ell)/\ell,\ s<\lambda_0:
       &\displaystyle\mathcal S\sim\frac{\ell}{(\lambda_0-s)\log\ell},\\[5pt]
 \lambda=\lambda_0+\lambda_0(\log\ell+t+o(1))/\ell,\ t\in\mathbb R:
       &\displaystyle\frac{\mathcal S}{\ell}\to
       \int_0^\infty\exp\{\lambda_0 x(1+t+\log c_*-\log x)\}\,dx .
 \end{array}                                                       \tag{17}
$$
两者均有 $`K_*\le\ell^3`$。用
$$
     \log A(k)=(\lambda-\lambda_0)k+
                       \theta(k\log c_\beta-\log k!)
$$
即可：第一行按 $`k/(\ell/\log\ell)\to x>0`$ 取极限得 $`(s-\lambda_0)x`$，第二行按 $`k/\ell\to x>0`$ 得积分中的指数。由 $`\log k!\ge k\log k-k`$，第一种在 $`k\ge \ell/\log\ell`$ 时有 $`A(k)\le\exp[-c k\log\ell/\ell]`$，此前一致有界。第二种令 $`x=k/\ell`$，则 $`A(k)\le\exp[C+C x-c x\log^+ x]`$，这里对 $`x<1`$ 用了 $`x\log(1/x)\le1/e`$。由此两次 Riemann 求和均合法。这两个尺度标记的是偏离列最大值的坐标数，而非译码错误次数。

最后令 $`\log N=nH_*+z\sqrt n`$，$`z`$ 有界。由熵导数及指数族微分，
$$
 \beta=1-\frac{z}{\sigma_*^2\sqrt n}+O(n^{-1}),\quad
 n(j_\beta-j_1)=z\sqrt n+O(1),\quad
 nD(q_\beta\Vert q_*)=\frac{z^2}{2\sigma_*^2}+O(n^{-1/2}).
$$
此时 $`\lambda\to0`$，故 (4) 乘 $`p_0/p_n`$ 就给 (2) 的第一行。而
$$
 \frac{p_0}{p_n}B_n
  =q_*^{\otimes n}\{\textstyle\sum_i J_{y_i}\le nj_\beta+t_0\}
  =\Phi(z/\sigma_*)+\frac{\ell}{2\sigma_*\sqrt n}\varphi(z/\sigma_*)
        +o(\ell/\sqrt n)
$$
由 Berry–Esseen 和 $`t_0=\ell/2+o(1)`$ 得到。这解释了平均准则中恰好多出的半个对数位移，也完成定理 1。
