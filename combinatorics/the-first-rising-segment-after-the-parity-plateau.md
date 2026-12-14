# 偶校验平台后的第一段斜率
## The first rising segment after the parity plateau

*内部候选证明，未外审，未形式化。第 7 节附有限部分的纯整数与有理数证书。*

**Abstract.** Every $`n-2`$ rows of a random binary table with $`n`$ rows and $`b`$ columns must be jointly uniform. With $`N=2^n`$, restrict to laws supported on even columns. For $`5N/16\le b\le 3N/8`$ the minimum possible worst-support number of distinct columns is $`3N/32+b/2+o(N)`$. The upper bound does not require the restriction and we also improve it between $`3N/8`$ and $`N/2`$. We assign repairs uniformly among the triples in a plane. We keep the pattern of a fixed observer in an outside plane even after conditioning on the size of the repair, and charge a different local factor for a displaced repair.

在只用偶校验列的模型里，[平台稿][P] 已找到支撑最坏值刚开始增加的位置。现在可以跟踪它增加的速度。与只挑最前面一批三列组不同，这里要在所有等大的批次中取平均。第二个改动是，两个平面竞争时，胜方与被挤掉的一方不能再用同一个逐点上界估计。

## 1. 问题

记 $`L=2^{n-2}`$、$`N=4L`$、$`x=b/L`$。随机 $`n\times b`$ 二进制表的任意 $`n-2`$ 行要求在所有长 $`b`$ 的行串组成的子表中等概率。记 $`D`$ 为全表不同列数。在满足要求的分布中，记支撑内最大 $`D`$ 的最小值为 $`d`$；再要求每列比特和为偶数，得 $`d_+`$。概率可以不等。

定义两个仿射函数
$$
 H_0(s)=\frac34+\frac{s}{2},\qquad
 H_1(s)=\frac{51+31s}{64}=H_0(s)+\frac{3-s}{64}.
$$

**定理 1.** 当 $`n\to\infty`$，一致地有
$$
 \begin{array}{cl}
 5/4\le x\le3/2 &: \displaystyle d_+=\frac L2 H_0(2x)+o(L),\\
 3/2\le x\le 2 &: \displaystyle d_+\le\frac L2 H_1(2x)+o(L).
 \end{array}                                                       \tag{1}
$$
两条上界均适用于 $`d`$。这里不判定 $`d`$ 的平台右端，也不说第二段是精确值。当 $`n=2^m`$ 时，按 [修复稿][R] §1，同样的首项适用于每张表单独实现、输出接线和扇出免费的二输入门数。这里不计算抽样。

第一条下界见 [R] §7：指定前 $`n-3`$ 行，使各个词出现二或三次。每组任意两列相等的条件概率为 $`1/4`$，因为差的三个非平凡字符都在最后三行中逐行可见。组内不同列数期望因此至少为 $`s-\binom{s}{2}/4=H_0(s)`$。上界的第二段把 [R] 的插值 $`f(s)=4[1-(3/4)^s]`$ 在 $`s=3`$ 的高度从 $`37/16`$ 降到 $`9/4`$，在 $`s=4`$ 接回原值。

下文只证上界。按区间取 $`H=H_0,H_1`$ 之一，记总预算为 $`B=LH(2x)/2`$，所以 $`B\ge L`$。

## 2. 平面上的平均

沿用 [P] §§1–2 的偶字空间 $`E`$ 和各列独立均匀的底测度。线 $`U`$ 由翻转两位的向量生成，平面 $`W`$ 是两条不同线之和。记 $`P_U,P_W`$ 为给定各列模相应子空间之像后的条件期望。这些投影是子群平均，故交换。模 $`U`$ 的读数就是查到的 $`n-2`$ 行。

固定模 $`W`$ 的读数，$`L/2`$ 个四元组中各有 $`s`$ 列，含空组；记重数为三的组数为 $`a`$。令
$$
 M_W=\left\lceil 16\left(\sum_s f(s)-B\right)_+\right\rceil,\qquad
 f(s)=4[1-(3/4)^s],                                                 \tag{2}
$$
求和逐组进行。因为
$$
 f(s)-{\bf1}_{s=3}/16\le H(s)
$$
（检查至四，以后看斜率），且 $`\sum H(s)=B`$，有 $`0\le M_W\le a`$。在所有三列组中**均匀选一个大小恰为 $`M_W`$ 的子集** $`I`$，下标 $`I`$ 的平均一律是这个平均。

对选中组乘密度 $`g`$：按不同标签数是一、二、三，分别乘 $`0,4/3,2/3`$。令乘积为 $`g_{WI}`$。在平面中任选两线性坐标，将三个标签的第一、第二坐标读作三比特串 $`A,B'`$，各自模去整体取反。读数的类属于四元空间 $`\mathbb F_2^3/\langle111\rangle`$。在给定第一类后，第二类的条件律是：

- 若 $`A=0`$，则 $`B'`$ 在三个非零类中均匀；
- 若 $`A\ne0`$，则 $`B'=0,A`$ 各占 $`1/3`$，另两类各占 $`1/6`$。

取反方向仍公平，第三读数为 $`A+B'`$。这里与下文用等号表示相应类相等。

由 [P] 引理 2，对每个选择有一个线性提升 $`T_{WI}`$，满足
$$
 T_{WI}1=g_{WI},\qquad P_U T_{WI}=P_U\quad(U\subset W),\qquad
 |T_{WI}h|\le C_0 L g_{WI}\|h\|_\infty.                             \tag{3}
$$
这里固定模 $`W`$ 的读数，在该纤维上取提升即可；原证明只用选中组的数目，不用次序。空选择时用恒等。以横线表示平均，如 $`\bar T_W,\bar g_W`$。

## 3. 一条线的倾斜费用

给定模 $`U`$ 的读数与含 $`U`$ 的平面 $`W`$，各组和 $`I`$ 的可选范围都已知。令 $`y=e^{-\theta}`$，$`\theta\ge0`$。我们给每个固定 $`I`$ 构造条件密度
$$
       K_{UWI,y}=y^D F_{UWI,y},\qquad P_U K_{UWI,y}=1.
$$
各组分别独立，组内可见第一比特，补第二比特。普通组用底测度按 $`y^{\#\text{不同标签}}`$ 倾斜再归一。第一比特把该组分为 $`j,s-j`$ 时，$`F`$ 的组因子为 $`T_j T_{s-j}/y^2`$，其中标量
$$
 T_0=y,\qquad T_j=\frac{2^{j-1}}{1+(2^{j-1}-1)y}\quad (j\ge1),\qquad
 A_s=2^{-s}\sum_{j=0}^s\binom sj T_j T_{s-j}.                        \tag{4}
$$
对同平面另一条线取条件期望时，普通组因子均值就是 $`A_s/y^2`$。

**改组。** 记 $`z=y^{1/4}`$。取多项式
$$
 g_0(z)=2z^8-4z^7-4z^6-4z^5+7z^4-z^3-z^2-z+2.
$$
它在 $`(0,1)`$ 中只有一个根 $`z_0`$，在 $`4/5`$ 与 $`5/6`$ 之间。两端异号，代换 $`z=v/(1+v)`$ 并乘 $`(1+v)^8`$ 后只有最高项的系数为负。由 (4)
$$
 A_2=\frac{1+3y}{2+2y},\qquad A_3=\frac3{2(1+y)}+\frac y{1+3y},
 \qquad z A_3-1=\frac{(z-1)g_0(z)}{2(1+z^4)(1+3z^4)}.
$$
当 $`z\le z_0`$，所有组包括选中组都用普通律。当 $`z\ge z_0`$，选中组改用
$$
 p=\frac{(1-z)(2+z-z^3)}{z^5(1+z)(1+z^2)},\qquad
 h_*=\frac{3+y-py(1+3y)}{6(1+y)}.                                   \tag{5}
$$
若 $`A=0`$，$`B'=0`$ 概率为 $`p`$，其余均分；若 $`A\ne0`$，$`B'=0,A`$ 概率各为 $`h_*`$，其余均分；方向位公平。这里 $`0\le p\le1/(1+3y)`$，上界清分母即 $`g_0(z)\le0`$，故 $`0<h_*<1/2`$。在 $`z=z_0`$ 与普通律相接，在 $`z=1`$ 是上节密度。

在另一种读数下取期望，由 $`B', A+B'`$ 对称，只须固定 $`B'`$。按其类为零、非零，$`y^2`$ 乘组因子均值分别为
$$
 py+3h_*=\frac{1-p}{3}+h_*+\frac{1-2h_*}{y}
      =\frac{3+y+py(1-y)}{2(1+y)}=z^{-1}.                           \tag{6}
$$
即把这一组在对侧的指数代价**精确**改成 $`H(3)=9/4`$。

**引理 2.** 对每个选择及 $`V\subset W,\ V\ne U`$，
$$
                         y^B P_V F_{UWI,y}\le1 .                    \tag{7}
$$
$`z\le z_0`$ 时同式对任意 $`V\ne U`$ 成立。

**证明。** 先设 $`z\ge z_0`$。对 $`s\ne3`$ 有 $`\log A_s\le\theta(f(s)-2)`$：$`s=0,1`$ 显然，$`s=2`$ 由 $`-4\log A_2\ge\theta`$，其导数比较为 $`8y\ge(1+y)(1+3y)`$（此处 $`y\ge(4/5)^4>1/3`$）。$`s\ge4`$ 与未改的 $`s=3`$ 均用 [R] §§5–6。改组按 (6) 另省 $`\theta/16`$ 的上界。逐组相乘用 (2) 即得。

$`z\le z_0`$ 时，$`\log A_s`$ 离散凹，见 [R] 引理 1。平均重数在 $`[5/2,4]`$，在 $`s=3`$ 有 $`A_3\le z^{-1}`$，在 $`s=4`$ 仍用上式。在 $`s=5/2`$ 用对数线性插值，$`A_2A_3\le1`$ 因 $`y\le(5/6)^4<1/2`$。在两个区间分别插值即得。此时普通组乘积只依赖 $`U`$，故对任意别的线可在 $`U+V`$ 做计算。$`\square`$

## 4. 平面之外：保留四种颜色

**引理 3.** 对 $`U\subset W,\ V\not\subset W,\ z\ge z_0`$，有绝对常数 $`c_1>0`$，使
$$
      y^B P_V({\bf1}_{M_W>0}\bar F_{UW,y})\le e^{-c_1 L}.           \tag{8}
$$
特别在 $`y=1`$ 得 $`P_V({\bf1}_{M_W>0}\bar g_W)\le e^{-c_1L}`$。

给定模 $`V`$ 的读数，看 $`W+V`$ 的各个八元组。用 $`W`$ 的两个坐标给每一列着色：第一位沿 $`U`$ 不变，第二位沿 $`U`$ 改变，两位沿 $`V`$ 均不变。原点在每个八元组内统一选取。这四种颜色已知；每列另有一个沿 $`V`$ 的公平比特，独立决定它落到哪个 $`W`$ 四元组。

一个八元组中有 $`m=s+t`$ 列，按第一位分成 $`s,t`$，再按公平比特分到左右两半，左半在两类中分别有 $`j,k`$ 列。若全部用普通组，$`y^B F`$ 的本地因子是
$$
 y^{H(s)+H(t)-4}T_j T_{s-j}T_k T_{t-k}.
$$
第一段指数为 $`(m-5)/2`$；第二段要另加 $`(6-m)/64`$。记
$$
 d(i,m)=16[f(i)+f(m-i)-H(s)-H(t)],\qquad i=j+k.                    \tag{9}
$$
因为 $`H`$ 仿射，$`d`$ 只依赖 $`i,m`$。在 $`M_W>0`$ 时，$`M_W`$ 即所有八元组的 $`d`$ 之和取上整。

每一半若有三列，记其改组的因子与普通因子之比为 $`r_\nu`$，按下列四种颜色情形编号：
$$
\begin{array}{c|l|c}
 \nu & \text{三列的颜色} & r_\nu\\ \hline
 0 & A=0,\ B'=0 & p(1+3y)\\
 1 & A=0,\ B'\ne0 & (1-p)(1+3y)/(3y)\\
 2 & A\ne0,\ B'\in\{0,A\} & 2(1+y)h_*\\
 3 & A\ne0,\ B'\notin\{0,A\} & (1-2h_*)(1+y)/y .
\end{array}                                                        \tag{10}
$$
这是 (5) 对普通倾斜条件律的概率比。$`A\ne0`$ 时，只要看第一位相同的那一对，第二位是否相同。若非三列，编号为 4，后面的修正因子恒取一。

这里最重要的是**不把所有比都换成最大值**。令 $`\alpha=M_W/a`$，取常数 $`C>1`$。对每半定义
$$
       w_\nu=1+\alpha(r_\nu/C-1)\quad(\nu<4),\qquad w_4=1.
$$
则改组相对普通组的总比经选择平均后，至多为
$$
               (a+1)C^{M_W}\prod w_\nu .                           \tag{11}
$$
确实，以独立概率 $`\alpha`$ 选三列组，乘选中各项的 $`r_\nu/C`$。条件于恰有 $`M_W`$ 个才是所要的平均；这个条件事件是二项分布的一处众数，概率至少 $`1/(a+1)`$。所有项非负，这就给出 (11)。

按下列对应选 $`C`$，交端任选：
$$
\begin{array}{c|cccc}
 20\alpha &[0,3]&[3,8]&[8,13]&[13,20]\\
 C&43/40&11/10&29/25&5/4 .
\end{array}
$$
单个八元组中，$`\nu,\nu'`$ 分别为两半编号。对任何固定着色和固定 $`\alpha`$，我们有
$$
 E\left[y^{H(s)+H(t)-4}T_jT_{s-j}T_kT_{t-k}
                   C^{d(i,m)}w_\nu w_{\nu'}\right]\le0.9999 .       \tag{12}
$$
$`m\le8`$ 的证明在第 7 节。若 $`m\ge9`$，$`d`$ 在平分时最大，两种 $`H`$ 下均不超过 $`-5/2`$：在 $`m=9`$ 时分别为 $`-55/16,-43/16`$，随后每次增加一列，$`f`$ 的增量至多 $`(3/4)^4<31/64`$。至多一半可有三列；由 (10) 有 $`r_\nu\le7/5`$（第 7 节亦核此项），各段均有 $`w_\nu\le C^2`$，故两项费用合计至多 $`1/\sqrt C<0.9999`$。剩下普通项的期望为 $`y^{H(s)+H(t)-4} A_s A_t`$，因对数凹只须看 $`s,t`$ 尽量相等，这时都至少四，由第 3 节不超过一。

实际 $`\alpha`$ 并非事先固定。但只需对 $`a,M_W`$ 的 $`O(L^2)`$ 种取值求和，在每项中用 (11)，用 $`C\prod C^{d(i,m)}`$ 控制 $`C^{M_W}`$，再去掉该项的事件限制。这才使各八元组按固定 $`\alpha`$ 分离。连乘 $`L/4`$ 个 (12) 足以吸收全部多项式，证明 (8)。

## 5. 被挤掉的平面

逐表取 $`M_W`$ 最大的平面 $`W_*`$，同分按预置次序。对每条线 $`U`$，只在含它的平面中用同一规则取 $`W_U`$；此选择由模 $`U`$ 的读数确定。逐表按这两个选择使用 $`\bar T`$，记作 $`T_*`$ 和 $`T^{[U]}`$。

**引理 4.** 对某绝对常数 $`c_2>0`$，
$$
         \|P_U|T_*h-T^{[U]}h|\|_\infty\le e^{-c_2 L}\|h\|_\infty.    \tag{13}
$$

若两值不同，则有不含 $`U`$ 的 $`W`$ 胜出，$`M_W>0`$ 且 $`M_W\ge M_{W_U}`$。胜出一项由 (3) 和 (8) 的特例解决，平面数为 $`O(n^4)`$。对被挤掉的一项，固定模 $`U`$ 的读数及 $`W_U`$ 上的任一选择，记选择数为 $`a_0=M_{W_U}`$。以 $`c=9/8`$ 计，在该事件上有
$$
               1\le c^{1-a_0}\prod c^{d(i,m)} .                    \tag{14}
$$
这里按 $`U+W`$ 的八元组分，每列的公平比特这次沿 $`U`$，$`i`$ 是分到左半的列数。

按被挤掉的密度 $`g_{W_U I}`$ 看这些比特。每个改组有两种情形：

* 可见位全同，三列在同一个模 $`U`$ 的组内，补的三个比特均匀取非恒定串。它们贡献给 $`i`$ 的生成多项式是 $`(X+X^2)/2`$。
* 可见位不全同，可见位相同的那两列在同一个模 $`U`$ 的组内。补的两位相同的概率为 $`2/3`$，贡献 $`(1+X+X^2)/3`$。第三位独立公平。

第二种中独立性直接来自密度只看这一对。两种中的成对或成三列的部分均完整地落在某个八元组中，且同一模 $`U`$ 组的左右标号至多整体取反，不改生成多项式。第三位即使落到别的八元组也没有关系。所有其余位都是独立的普通位。

因而对于有 $`p_2`$ 对、$`p_3`$ 三列的八元组，按上述生成多项式和普通位取期望，所需的是
$$
                  E c^{d(i,m)-p_2-p_3}\le19/20 .                   \tag{15}
$$
$`m\ge9`$ 已由 $`c^d\le c^{-5/2}<19/20`$ 成立，余见第 7 节。现在 $`\sum(p_2+p_3)=a_0`$，故 (14) 的期望至多 $`c(19/20)^{L/4}`$。平均选择并对可能的胜方求和，由 (3) 得 (13)。

## 6. 只补偿被删去的质量

这里说明 [P] §5 的修复如何适应选择平均，以免在一个读数上把不同的倾斜参数混在一起。固定 $`\varepsilon>0`$，令 $`G=\{D\le B+4\varepsilon L\}`$。对每条线 $`U`$，固定模 $`U`$ 的读数，用 $`W=W_U`$，对**每个**选择 $`I`$，若
$$
           P_U(g_{WI}D)>B+3\varepsilon L
$$
称为例外。否则 $`P_U(g_{WI}{\bf1}_{G^c})\le e^{-c_\varepsilon L}`$，因为条件下按四元组独立，每组贡献至多四。

例外时，在第 3 节的密度中选择 $`\theta`$ 使条件均值为 $`B+2\varepsilon L`$。理由与 [P] §5 相同：均值连续，初始是上式，充分大时普通倾斜均值至多 $`L+b\log(2)/\theta`$；均值关于 $`\theta`$ 的分段导数为 $`O(L)`$，故可将 $`\theta`$ 限制在只依 $`\varepsilon`$ 的正紧段。把所得密度限制到
$$
                  B+\varepsilon L\le D\le B+3\varepsilon L
$$
并重新归一，得 $`\xi_{UI}`$；非例外时令它为零。该带的例外条件概率至少为 $`1/2`$，因此在例外上
$$
                  \xi_{UI}\le 2y^{B+\varepsilon L}F_{UWI,y}.
$$
如 [P] 将正紧段两侧各取 $`1/L`$ 网，含接点，改用网点只损常数倍。确实唯一会消失的概率 $`p`$ 在离开 $`\theta=0`$ 的改组段有正下界，所有对数导数逐组有界。

对 $`V\ne U`$，先按平面和网点求和，再在每项内放掉例外条件及选该网点的条件，对 $`I`$ 取平均。若 $`V\subset W`$ 用 (7)；否则在 $`z\ge z_0,M_W>0`$ 用 (8)。在 $`z\le z_0`$ 直接用普通组的 (7)。若 $`M_{W_U}=0`$，则 $`M_{U+V}=0`$，所有普通组的乘积可换成平面 $`U+V`$ 的乘积，仍用 (7)。由 $`y^{\varepsilon L}`$ 抵消多项式，得
$$
                   \|P_V E_I \xi_{UI}\|_\infty\le e^{-c'_\varepsilon L}.
$$

定义
$$
 \mathcal L h={\bf1}_G T_*h+
  \sum_U E_I\left[\xi_{UI}\,P_U({\bf1}_{G^c}T_{W_U I}h)\right].        \tag{16}
$$
这里的 $`E_I`$ 逐个模 $`U`$ 的读数进行。对于 $`\|h-1\|_\infty\le1/(2C_0 L)`$，每个被用的提升均非负，故 (16) 非负且只支撑在 $`G`$。对任意 $`h`$，用 (13) 把第一项中的 $`T_*`$ 换成 $`T^{[U]}`$ 后，再取 $`P_U`$；由 (3)，本线的补项对每个例外选择恰补回被删量，非例外只少指数小量。其他线的补项中，乘在 $`\xi`$ 后的量绝对值至多 $`C_0L\|h\|_\infty`$。因此
$$
           \|P_U(\mathcal L-1)\|_{\infty\to\infty}\le e^{-c''_\varepsilon L}.
$$
取 $`P=1-\prod_U(1-P_U)`$，$`A=P(1-\mathcal L)`$。由投影交换，$`\|A\|\le2^{\binom n2}e^{-c''_\varepsilon L}`$。故 $`h=(1-A)^{-1}1`$ 满足所需邻域条件，且 $`P_U\mathcal Lh=1`$ 对所有 $`U`$ 成立。令 $`\varepsilon\downarrow0`$ 得 (1)。

## 7. 八列以内的有理证书

先用 $`H_0`$ 算 (9)，得到
$$
           104-8m-64[(3/4)^i+(3/4)^{m-i}].
$$
换成 $`H_1`$ 加 $`(m-6)/4`$。所以 (12) 整个乘数补上 $`(27/25)^{(m-6)_+}`$ 即同时管两段，因为 $`C^{1/4}y^{-1/64}\le(5/4)^{5/16}<27/25`$；(15) 补上 $`(26/25)^{(m-6)_+}`$ 即可。对所有 $`C`$（含 $`c`$），$`C^d`$ 的整数幂精算；小数幂把 $`(1+x)^\gamma`$ 在零点展到七次，$`x=C-1`$，$`0\le\gamma<1`$，八阶导数非正。再上取整到 $`10^{-8}`$。

下列 Python 3.10 以上代码只使用标准库，开断言运行。对 (12)，固定两种第一位各有 $`s,t`$ 列，$`s\le t`$。每类中第二位可整体独立取反，故只枚举到各自半数。函数 `outcomes` 按四种颜色的计数枚举向左分配，权为四个二项系数之积，合并左右互换等同项。对于 $`\alpha`$ 的每一段，(12) 是至多二次多项式，核对两个端点和把两个端点分别代入两因子的对称平均即可；这是其三个 Bernstein 系数。

用 $`z=(a+bv)/(100+100v)`$，$`v\ge0`$ 分四段覆盖 $`[4/5,1]`$。把 (10) 通分至 $`Q=3z^9(1+z)(1+z^2)`$，分子分母齐次化到十六次；(4) 的各单项通分前齐次化到四次。在 $`H_0`$ 下还有 $`z^{2m}/z^{10}`$，都齐次化到十六次。程序对多项式通分后逐系数比较；分母系数严格正，故也覆盖端点。$`7/5`$ 的比率界也在此验证。浮点数只用于打印。

```python
from fractions import Fraction as F
from functools import cache
from collections import Counter
from itertools import product
from math import comb, prod

D=10**8
@cache
def cost(C,m,i):
    e=104-8*m-64*(F(3,4)**i+F(3,4)**(m-i))
    k=e//1
    v=t=C**k
    for a in range(7):
        t*= (e-k-a)*(C-1)/(a+1)
        v+=t
    return -((-v*D)//1)

def add(*ps): return [sum(z) for z in zip(*ps,strict=True)]
def sc(t,p): return [t*x for x in p]
def mul(*ps):
    p=[1]
    for q in ps:
        r=[0]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q): r[i+j]+=x*y
        p=r
    return p

def coupons():
    peak=0
    c=F(9,8)
    for m in range(9):
        for i in range(m//2+1):
            for j in range((m-2*i)//3+1):
                a=mul(*([[1,1,1]]*i+[[0,1,1,0]]*j+[[1,1]]*(m-2*i-3*j)))
                z=sum(w*cost(c,m,l) for l,w in enumerate(a))/(D*sum(a)*c**(i+j))
                peak=max(peak,z*F(26,25)**max(0,m-6))
    assert peak<F(19,20)
    print('coupons',float(peak))

@cache
def outcomes(s,t,b,d):
    h=Counter()
    def typ(v):
        i,j,l,r=v
        if i+j+l+r!=3:return 4
        if not i+j or not l+r:return int((i+l)*(j+r)>0)
        return 3 if i*j+l*r else 2
    A=s-b,b,t-d,d
    for B in product(*(range(z+1) for z in A)):
        L=tuple(x-y for x,y in zip(A,B))
        p,q=sorted([typ(B),typ(L)])
        j,k=B[0]+B[1],B[2]+B[3]
        h[min(j,s-j),min(k,t-k),min(j+k,s+t-j-k),p,q]+=prod(comb(x,y) for x,y in zip(A,B))
    return h

def check(a,b):
    U,V=[a,b],[100,100]
    def P(d,*cs):
        return add(*(sc(c,mul(*([U]*i+[V]*(d-i)))) for i,c in enumerate(cs) if c))
    T=P(4,1,0,0,0,1)
    Q=mul(P(9,*([0]*9+[3])),P(1,1,1),P(2,1,0,1),P(4,1))
    R=[mul(P(4,0,0,0,0,3),P(1,-1,1),P(4,1,0,0,0,3),P(3,-2,-1,0,1),P(4,1)),
       mul(T,P(4,1,0,0,0,3),P(4,-2,1,1,1,1),P(4,1)),
       mul(P(8,*([0]*8+[-2])),T,P(4,1,-2,-2,-2,1)),
       mul(P(4,0,0,0,0,1),T,P(4,2,-1,-1,-1,5),P(4,1)),Q]
    assert all(max(5*x-7*z for x,z in zip(r,Q))<0 for r in R)
    @cache
    def half(s):
        d=[P(4,1)]+[P(4,1,0,0,0,2**i-1) for i in range(s)]
        n=[P(4,0,0,0,0,1)]+[P(4,2**i) for i in range(s)]
        h=[mul(*d[:i],x,*d[i+1:]) for i,x in enumerate(n)]
        return mul(*d,*d),[mul(h[i],h[s-i]) for i in range(s//2+1)]
    peak=(0,)
    for c,e,w,z in [(43,40,0,3),(11,10,3,8),(29,25,8,13),(5,4,13,20)]:
        C=F(c,e)
        assert C**2>1+F(z,20)*(F(7,5)/C-1)
        def v(i,h):return sc(20*c,Q) if i==4 else add(sc((20-h)*c,Q),sc(h*e,R[i]))
        for lo,hi in [(w,w),(w,z),(z,z)]:
            @cache
            def num(i,j):return add(mul(v(i,lo),v(j,hi)),mul(v(i,hi),v(j,lo)))
            for m in range(9):
                for s in range(m//2+1):
                    t=m-s
                    ds,ps=half(s);dt,pt=half(t)
                    rhs=sc(2*D*2**m*(20*c)**2,mul(ds,dt,Q,Q,P(16,*([0]*10+[1]))))
                    @cache
                    def term(i,j,p,q):
                        return mul(ps[i],pt[j],num(p,q),P(16,*([0]*(2*m)+[1])))
                    for f in range(s//2+1):
                        for g in range(t//2+1):
                            lhs=add(*(sc(n*cost(C,m,k),term(i,j,p,q)) for (i,j,k,p,q),n in outcomes(s,t,f,g).items()))
                            assert len(lhs)==len(rhs)
                            r=max(F(l,h) for l,h in zip(lhs,rhs))*F(27,25)**max(0,m-6)
                            peak=max(peak,(r,c,e,lo,hi,m,s,f,g))
    print(a,b,float(peak[0]),peak[1:])
    assert peak[0]<F(9999,10000)
coupons()
for a in range(80,100,5):check(a,a+5)
```

(15) 的最大上界小于 $`0.935`$，(12) 的最大系数比小于 $`0.99967`$，发生在 $`m=6,s=3`$。至此证明完毕。$`\square`$

[P]: two-hidden-rows-and-a-sharp-parity-plateau.md
[R]: repairing-rare-projections-at-the-last-orders-of-independence.md
