# 少查两行：偶校验平台的精确右端
## Two hidden rows and a sharp parity plateau

*内部候选证明。未经外部评审或机器形式化。第 6 节有一段只用有理数的可复算证书。*

**Abstract.** Require every $`n-2`$ rows of a random $`n\times b`$ binary table to be jointly uniform. We control the number of distinct columns in **every** member of the support. For $`N=2^n`$ the lower bound $`N/4`$ is asymptotically attainable up to $`b=5N/16`$. This endpoint is sharp among laws using only even columns. The construction repairs rare fibers of two successive ranks. A local density on triples has exactly uniform line marginals. Its tilted version is paid for in two different ways, according as the observer is inside or outside the same plane.

把 $`n`$ 个输入对应的随机输出逐行排开，允许少查两行。如果列少，最坏的表当然可以每列都不同。列数超过 $`2^{n-2}`$ 以后，能否仍保证**每张表**只出现约这么多种列？这不等于控制一张典型表。困难来自概率极小、但必须原封不动保留的投影。

[修复最罕见的投影][R] 给出的平台到 $`11N/36`$。旧办法中，两种投影会同时看见的东西是最难付费的部分。这次先在它们共同看见的层上做一次独立修正。遇到几个修正挤在一起时，选一笔最贵的，而不是把它们相乘。

## 1. 范围与结论

$`n\to\infty`$，记 $`L=2^{n-2}`$，$`N=4L`$。一个分布合格，指任给 $`n-2`$ 行，所得整张子表在 $`2^{(n-2)b}`$ 种可能性中等概率。$`D`$ 为全表中不同列的个数。记 $`d`$ 为合格分布中支撑最大 $`D`$ 的最小值，$`d_+`$ 再限每列都是偶校验字。权重可任意。

**定理 1.** 一致于 $`L\le b\le5L/4`$，
$$
             L\le d\le d_+\le L+o(L).                              \tag{1}
$$
固定 $`x>5/4`$ 时，$`b/L\to x`$ 蕴含 $`\liminf d_+/L>1`$。后一结论**不**断言 $`d`$ 的平台也在此结束。

第一处下界只看一张所有字都出现的子表。右端的障碍见 [R] §7：$`1\le b/L\le3/2`$ 时固定 $`n-3`$ 行，使每个词重数二或三。最后三行中每一行分别都是独立公平的整串；两列在同组内的差是均匀偶字，因为三个非平凡字符各由一行读出。故一组 $`s=2,3`$ 列的不同列数期望至少为 $`s-\binom{s}{2}/4`$，得 $`d_+/L\ge 7/8+(b/L-1)/2`$。更大 $`b`$ 删列即可。$`n=2^m`$ 时，按 [R] §1，每张表单独实现的二输入布尔门数和 $`D`$ 相差至多 $`O(\sqrt N+n)`$。这给同一平台，不计采样电路。

以下只证明上界。$`b`$ 可取 $`5L/4`$，但估计均按 $`b\le5L/4`$ 书写。底测度为每列独立均匀取自偶字空间 $`E`$。令
$$
 \mathscr U=\{\langle e_i+e_j\rangle:1\le i<j\le n\},\quad
 \mathscr W=\{U+V:U,V\in\mathscr U,\ U\ne V\}.
$$
称之为线与平面。$`P_U,P_W`$ 分别为逐列给定模掉相应子空间的像后的条件期望。$`P_U`$ 正是给定查到的 $`n-2`$ 行；各 $`P`$ 都是子群平均，故交换。一个平面里的三条线即使有一条不在 $`\mathscr U`$ 中，做局部计算时也计入。

## 2. 给平面定价

平面 $`W`$ 把 $`E`$ 分为 $`L/2`$ 个四元组。给定模 $`W`$ 的子表，令 $`s`$ 遍历各组内列的重数，空组照算。定义
$$
 f(s)=4[1-(3/4)^s],\qquad
 M_W=\left\lceil16\left(\sum f(s)-L\right)_+\right\rceil.             \tag{2}
$$
因 $`f(s)-{\bf1}_{s=3}/16\le3/4+s/2`$（检查至四，再用斜率递减），$`M_W`$ 至多等于三列组的个数。按事先固定的次序选最前 $`M_W`$ 个三列组，称为改组。给改组中三列的四元标签乘密度
$$
      g=0,\quad4/3,\quad2/3
       \quad\text{分别对应一种、两种、三种不同标签}.                    \tag{3}
$$
各改组密度相乘成 $`g_W`$。每种一比特线投影的条件均值均为一。具体地，在四元组上读出两个独立的线性坐标，所得三比特串分别记为 $`A,B`$；第三种读数是 $`A+B`$。各串模去整体取反，成为四元空间 $`J=\mathbb F_2^3/\langle111\rangle`$ 中的类。若 $`A`$ 的类为零，给定它后 $`B`$ 的类在三个非零类上均匀。若 $`A`$ 的类为 $`a\ne0`$，则 $`B`$ 取 $`0,a`$ 各 $`1/3`$，取其余两类各 $`1/6`$。给定类的方向比特仍公平。于是 $`P_U g_W=1`$ 对所有 $`U\subset W`$ 成立。一次改组把组内不同标签数期望从 $`37/16`$ 降至 $`9/4`$。

**引理 2（平面内的线性提升）.** 有线性算子 $`T_W`$ 使得
$$
 T_W1=g_W,\qquad P_U T_W=P_U\ (U\subset W),\qquad
 |T_W h|\le C L g_W\|h\|_\infty .                                    \tag{4}
$$
$`T_W`$ 不要求保正。$`M_W=0`$ 时取恒等算子。

**证明。** 固定模 $`W`$ 的子表，并给每个四元组固定一个原点。三种单比特读数都是均匀的 $`b`$ 比特串。密度 $`g_W`$ 下，由任一种到另一种的条件算子是同一个矩阵 $`K`$：非改组完全刷新，改组刷新方向比特，类之间用 (3) 后的四态转移。该转移对称，去掉常数后的特征值是 $`-1/3,1/6,1/6`$。所以对任何均值零的 $`h_0`$ 及 $`j\ge1`$，
$$
 \|K^j h_0\|_\infty\le C M_W 3^{-j}\|h_0\|_\infty .
$$
确实，单组由四态谱分解，多组对乘积分布作望远镜。

令 $`\bar h=P_W h`$。在三个均值零函数的直和上，将 $`P_U h-\bar h`$ 排成向量。解出三个函数 $`u_U`$ 使
$$
           u_U+\sum_{V\ne U}K u_V=P_U h-\bar h .
$$
非对角算子第 $`j`$ 次幂的范数至多为 $`C M_W(2/3)^j`$，故交错级数给逆，范数 $`O(L)`$。取 $`T_W h=g_W(\bar h+\sum u_U)`$ 即得 (4)。$`\square`$

## 3. 从一条线再补一个比特

给定模 $`U`$ 的读数，并给定一个包含它的平面 $`W`$。所有改组已知。在每个四元组里，记可见位为 $`A`$，待补位为 $`B`$，这个组的不同标签数为 $`d_s`$。构造依参数 $`0<y\le1`$ 的条件概率密度 $`K_{U,W,y}`$，全表按组相乘。把组的因子写作 $`y^{d_s}h_s`$，记 $`H_{U,W,y}=\prod h_s`$，于是
$$
          K_{U,W,y}=y^D H_{U,W,y},\qquad P_U K_{U,W,y}=1 .
$$
这里最后一个等式按每个固定 $`y`$ 成立。

**普通组。** 取底分布按 $`y^{d_s}`$ 倾斜再归一。若 $`A`$ 将该组分成 $`j,s-j`$，则 $`h_s=R_j R_{s-j}`$，其中 $`R_j`$ 是 $`j`$ 球投两盒的 $`E y^{\#\text{非空盒}}`$ 的倒数。放
$$
 T_j=yR_j,\qquad T_0=y,\qquad
 T_j=\frac{2^{j-1}}{1+(2^{j-1}-1)y}\quad(j\ge1),\qquad
 A_s=2^{-s}\sum_{j=0}^s\binom sj T_j T_{s-j}.                         \tag{5}
$$
这里的标量 $`T_j`$ 和有平面下标的算子不同。给定同一平面内的另一种线读数，$`A`$ 在底测度下仍完全均匀，所以 $`y^2h_s`$ 的条件均值为 $`A_s`$。

**改组。** $`y\le1/2`$ 时也按普通组做。$`1/2\le y\le1`$ 时，若 $`A`$ 类非零，仍按 (3) 后的条件律；若 $`A`$ 类零，则 $`B`$ 的零类概率改为
$$
                   p=\frac{1-y}{y(1+3y)}
$$
其余均分，方向位始终公平。在 $`y=1/2`$ 两种定义一致。在 $`y=1`$ 正是 (3)。固定另外任一线读数，在底测度下 $`y^2 h_3`$ 的条件均值，无论该读数为零类与否，都等于
$$
    1+py=(2-p+1/y)/3=1/A_2,\qquad A_2=\frac{1+3y}{2+2y}.             \tag{6}
$$
这是因为 $`B`$ 与 $`A+B`$ 的地位对称，可以固定 $`B`$ 对四种 $`A`$ 类直接相加。

改组的 $`h_3`$ 还满足逐点上界，在 $`1/2\le y\le1`$，
$$
 h_3\le C_y R_jR_{3-j},\qquad
 C_y=1+\frac{2y-1}{3y^2}.                                             \tag{7}
$$
两者的比就是新条件律对普通倾斜律的比。零类 $`A`$ 下最大的比为 $`(1-p)(1+3y)/(3y)=C_y`$；非零类 $`A`$ 下最大的比为 $`2(1+y)/3\le C_y`$。

**引理 3（平面内的费用）.** 对 $`V\subset W,\ V\ne U`$，
$$
                  P_V H_{U,W,y}\le y^{-L}.                         \tag{8}
$$
若 $`y\le1/2`$，无论平面怎么选，$`H`$ 都只依赖 $`U,y`$，对任意另一条线 $`V`$ 均有此界。

**证明。** 设 $`\theta=-\log y`$。由 [R] 引理 1，$`\log A_s`$ 离散凹。若 $`y\le1/2`$，由
$$
 A_3=\frac3{2(1+y)}+\frac y{1+3y},\qquad
 \Delta=\log(A_2 A_3)=\log\frac{3+11y+2y^2}{4(1+y)^2}\le0
$$
以及 $`s`$ 的平均不超过 $`5/2`$，$`\sum\log A_s\le0`$（$`A_3\ge A_2`$）。对任意 $`V`$ 在 $`U+V`$ 上推得结论。

若 $`y\ge1/2`$，放 $`u=16\Delta\ge0,\ l=-2\log A_2-u/2`$。有
$$
        (\theta-u)/2\le l\le 2(\theta-u)/3 .
$$
左式即 $`-4\log A_2\ge\theta`$，对 $`\theta`$ 求导比较等于 $`8y\ge(1+y)(1+3y)`$。右式即 $`\theta+3\log A_2-4\Delta\ge0`$，左端关于 $`\theta`$ 的导数是
$$
 \frac{(1-y)(3+28y+49y^2-6y^3)}{(1+y)(1+3y)(3+11y+2y^2)}\ge0.
$$
特别 $`u\le\theta`$。逐个 $`s`$ 有
$$
       \log A_s\le u(f(s)-2)+l(s-5/2).                             \tag{9}
$$
$`s=2,3`$ 是等号；其余由 [R] §§5–6 的 $`\log A_s\le\theta(f(s)-2)`$ 得到（$`s=0,1`$ 直接看）。对 $`s\ge4`$ 用 $`f(s)-2\le (s-5/2)/2`$，对 $`s=0,1`$ 用 $`f(s)-2\le2(s-5/2)/3`$。故 (9) 的和至多为 $`M_W\Delta`$。而每个改组由 (6) 恰扣去 $`\Delta`$，所以 $`y^L P_V H\le1`$。$`\square`$

## 4. 当观察者不在平面内

**引理 4（平面外的费用）.** 设 $`U\subset W`$ 而 $`V\not\subset W`$。存在绝对常数 $`c>0`$，使
$$
 \begin{split}
 P_V\big[{\bf1}_{M_W>0}(4/3)^{M_W}\big]&\le e^{-cL},\\
 P_V\big[{\bf1}_{M_W>0}H_{U,W,y}\big]&\le y^{-L}e^{-cL}
                               \qquad (1/2\le y\le1)
 \end{split}                                                       \tag{10}
$$
当 $`L`$ 充分大时一致成立。

**证明。** 给定模 $`V`$ 的读数，按 $`W+V`$ 的陪集分为 $`L/4`$ 个八元组。每个八元组可以看成两个 $`U+V`$ 的四元组，分别有 $`s,t`$ 列。补上 $`V`$ 方向后，每一列以公平比特决定落在哪一个 $`W`$ 四元组。两个 $`U+V`$ 组中落入第一个 $`W`$ 组的个数分别为独立二项变量 $`j,k`$，参数 $`s,1/2`$ 和 $`t,1/2`$。模 $`U`$ 后，两个 $`U+V`$ 组各自的重数对就是 $`(j,s-j)`$ 和 $`(k,t-k)`$。这是因为两平面交于 $`U`$。

用下面分段的常数 $`C,z`$：
$$
 (C,z)=
 \begin{cases}
 (5/4,10),&1/2\le y\le13/20,\\
 (4/3,16),&13/20\le y\le1 .
 \end{cases}
$$
两种取法都有 $`C\ge C_y`$。在 $`M_W>0`$ 时，(2) 给
$$
         C^{M_W}\le C\prod_{\text{八元组}}
             C^{16[f(j+k)+f(s+t-j-k)-4]} .
$$
由 (7)，把 $`y^L H`$ 按所有普通组的因子相乘再乘 $`C^{M_W}`$ 即可上界。这里普通因子只依每一模 $`U`$ 的重数，故可在八元组内改按 $`U+V`$ 配对。所需的单组不等式是
$$
 E\left[T_j T_{s-j} T_k T_{t-k}
       C^{16[f(j+k)+f(s+t-j-k)-4]}\right]\le
                             \frac{99}{100}z^{s+t-5}.                \tag{11}
$$
第 6 节给出有理数证明。因所有组 $`\sum(s+t)=b\le5L/4`$，连乘得 (10) 第二式。第一式在 $`y=1`$ 用相同估计，此时四个 $`T`$ 都为一。$`\square`$

## 5. 把两层修正合在一起

在 $`\mathscr W`$ 上固定破同分次序。每张表取 $`M_W`$ 最大的平面 $`W_*`$，同分照固定次序取。对每条 $`U\in\mathscr U`$，另在包含它的平面中用相同规则选 $`W_U`$。第二个选择只依模 $`U`$ 的读数，第一个不必。记 $`T_*h`$ 为逐表取 $`(T_{W_*}h)`$ 的值，$`T^{[U]}h`$ 类似地用 $`W_U`$。

由 (4)，$`P_U T^{[U]}h=P_U h`$。而且
$$
  \|P_U |T_*h-T^{[U]}h|\|_\infty\le e^{-c_1 L}\|h\|_\infty .           \tag{12}
$$
事实上若两值不同，必是某个不含 $`U`$ 的平面胜出，且其 $`M_W>0`$。两项的绝对值都至多为 $`C' L(4/3)^{M_W}\|h\|_\infty`$，用 (10) 第一式对 $`O(n^4)`$ 个平面求和即得。这就是按费用择一的用处：无需去估计两个有公共线的平面**同时**例外的概率。

令 $`\varepsilon>0`$ 固定。写
$$
 G=\{D\le (1+4\varepsilon)L\},\qquad
 E_U=\{P_U(g_{W_U}D)>(1+3\varepsilon)L\}.
$$
在 $`E_U`$ 外，$`P_U(g_{W_U}{\bf1}_{G^c})\le e^{-c_2 L}`$，因为给定模 $`U`$ 的读数后，按 $`g_{W_U}`$ 补的各组独立，每组贡献在 $`[0,4]`$。现在只须对 $`E_U`$ 造一个**另加上去**的密度 $`\xi_U`$，满足
$$
 \begin{gathered}
  \xi_U\ge0,\qquad \xi_U=0\quad\text{在 }G^c,\qquad
  P_U\xi_U={\bf1}_{E_U},\\
  \|P_V\xi_U\|_\infty\le e^{-c_3 L}\qquad(V\ne U).                  \tag{13}
 \end{gathered}
$$

固定 $`E_U`$ 的一个模 $`U`$ 读数，以下用 $`W=W_U`$。令 $`y=e^{-\theta}`$。在 $`\theta=0`$，$`K_{U,W,y}`$ 正是基准 $`g_W`$。在 $`\theta`$ 足够大时按普通组处理，最小值至多为 $`L`$，底概率至少 $`2^{-b}`$。普通倾斜后的均值由对数矩的凸性至多为 $`L+b\log(2)/\theta`$。在两段上，均值都关于 $`\theta`$ 连续，包括接点。故可选 $`\theta`$ 使条件均值等于 $`(1+2\varepsilon)L`$，并有
$$
  0<\theta_0(\varepsilon)\le\theta\le\theta_1(\varepsilon)<\infty .
$$
下端来自均值导数为 $`O(L)`$：普通组按方差计，改组在 $`[1/2,1]`$ 上由显式概率求导。仍由组独立，带 $`(1+\varepsilon)L\le D\le(1+3\varepsilon)L`$ 的条件概率至少 $`1/2`$。取 $`\xi_U`$ 为 $`K`$ 限于此带再归一，在非例外纤维上令它为零。于是
$$
             \xi_U\le2y^{(1+\varepsilon)L} H_{U,W,y}.               \tag{14}
$$

对 $`\theta`$ 在两段分别取间距至多 $`1/L`$ 的网，含接点。网点代替 (14) 中的参数只损固定倍数。具体地，普通组因子 $`\log h_s`$ 的导数绝对值至多为四。改组在 $`[1/2,1]`$ 上唯一可能消失的因子来自 $`p`$，只在 $`\theta=0`$ 消失，而我们只取到 $`\theta_0`$；其余也由公式有界。可在网下端取 $`\theta_0`$，上端取 $`\theta_1`$，必要时放宽先前的常数使区间跨过接点。

现在固定一个网点，考虑 $`P_V`$。若 $`W`$ 是固定且含 $`V`$ 的平面，用 (8)。若 $`W`$ 不含 $`V`$，而 $`M_W>0`$，则 $`y\ge1/2`$ 用 (10)，$`y\le1/2`$ 用普通组的 (8)。最后，若 $`M_{W_U}=0`$，则 $`M_{U+V}=0`$，此时所有组都普通，可以直接改用 $`U+V`$ 的 (8)。因此保留所需的指示函数后，按平面和网点求和，代价至多
$$
             O_\varepsilon(n^4 L)\exp(-\theta_0\varepsilon L).
$$
这证明 (13)，没有把依读数而选的参数当常数。

最后定义线性算子
$$
 \mathcal Lh={\bf1}_G T_*h+
       \sum_{U\in\mathscr U}\xi_U P_U({\bf1}_{G^c}T^{[U]}h).
$$
由 (4)，某绝对常数 $`c_4>0`$ 下，只要 $`\|h-1\|_\infty\le c_4/L`$，所有 $`T_W h`$ 均非负，故 $`\mathcal Lh`$ 非负且支撑于 $`G`$。又
$$
      \|P_U(\mathcal L-1)h\|_\infty\le e^{-c_5 L}\|h\|_\infty .
$$
确实，把首项中的 $`T_*`$ 换成 $`T^{[U]}`$ 仅花 (12)。在 $`E_U`$ 上对应补项恰补足删去量，在其外删去量由 (4) 和带外概率控制。其他线的项用 (13)，其所乘的条件均值由 (4) 至多是 $`O(L)\|h\|_\infty`$。

令 $`P=1-\prod_{U\in\mathscr U}(1-P_U)`$，$`A=P(1-\mathcal L)`$。展开并用投影交换，$`\|A\|_\infty\le 2^{\binom n2}e^{-c_5 L}`$。取 $`h=(1-A)^{-1}1`$，则充分大 $`n`$ 时满足上述邻域条件。由 $`P_U P=P_U`$ 得 $`P_U\mathcal Lh=1`$。这给精确的合格分布，令 $`\varepsilon\downarrow0`$ 便得 (1)。

## 6. 八元组不等式的有限证明

记 $`m=s+t`$。若 $`m\ge13`$，每个 $`T_j\le2`$，故 (11) 左端至多 $`16 C^{64}`$；两套参数均小于 $`0.99z^8`$。以下验 $`m\le12`$。

在任一段 $`[a,b_0]`$ 代入 $`y=(a+b_0 v)/(1+v)`$，$`v\ge0`$。$`T_j`$ 都是两项一次式之比，分母系数严格为正。对 $`j=0,\ldots,s`$ 把 $`T_j T_{s-j}`$ 通分至全部分母乘积的平方，对 $`t`$ 也这样做。又指数
$$
 e=64[1-(3/4)^{j+k}-(3/4)^{m-j-k}]
$$
未必是整数。写 $`e=d+q`$，$`d`$ 整数，$`0\le q<1`$，用 $`(1+w)^q`$ 在 $`w=C-1`$ 的三次 Taylor 上界，四阶导数非正。于是只须对通分后的每个系数做一次有理数比较。下列标准库 Python 代码逐个完成；开断言运行，两段内最大系数比均在 $`(s,t)=(2,3)`$，分别小于 $`0.980,0.989`$，浮点数只用于打印。端点 $`v=\infty`$ 由连续性可取。


```python
from fractions import Fraction as F
from math import comb
from functools import cache
def mul(*args):
    p=[1]
    for q in args:
        r=[0]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q):
                r[i+j]+=x*y
        p=r
    return p
def cert(a,b,C,z):
    @cache
    def price(i,j):
        e=64*(1-F(3,4)**i-F(3,4)**j)
        d=int(e//1); q=e-d; x=C-1
        return C**d*(1+q*x+q*(q-1)*x*x/2+q*(q-1)*(q-2)*x*x*x/6)
    @cache
    def block(s):
        A=[[a,b]]; B=[[1,1]]
        for j in range(1,s+1):
            c=2**(j-1)
            A.append([c,c]); B.append([1+(c-1)*a,1+(c-1)*b])
        L=[]
        for j in range(s+1):
            U=A[j:j+1]+B[:j]+B[j+1:]
            L.append(mul(*U))
        return mul(*B,*B), [mul([F(comb(s,j),2**s)],L[j],L[s-j]) for j in range(s+1)]
    peak=(0,)
    for u in range(13):
        for s in range(u//2+1):
            t=u-s
            ds,ps=block(s);dt,pt=block(t)
            d=mul([F(z)**(u-5)],ds,dt); p=[0]*len(d)
            for j,row in enumerate(ps):
                for k,col in enumerate(pt):
                    for l,g in enumerate(mul(row,col)):
                        p[l]+=g*price(j+k,u-j-k)
            peak=max(peak,(max(x/y for x,y in zip(p,d)),s,t))
    print(float(peak[0]),peak[1:])
    assert 100*peak[0] < 99
cert(F(1,2),F(13,20),F(5,4),10)
cert(F(13,20),F(1),F(4,3),16)
```

这样证明了 (11)，也就完成定理 1。$`\square`$

这两个修正层中，平面提升不直接追求把坏表清零，只负责让各线在大多数读数下有余地；单线的补项又不替换整个纤维，只偿还被删掉的量。以后一种方式做，才不必控制一个罕见读数在另一个罕见读数下有多常见。

[R]: repairing-rare-projections-at-the-last-orders-of-independence.md
