# 同一句算术式，只改进制：一次取值的指数谱

**私人研究稿。** 给一个二进制整数 $B\ge2$，把它当作算术结构的进制。公式一次写定，没有自由变量，也不随输入换常数。它只问一次：“整除 $Z$ 的最大 $B$ 幂 $P$ 是多少？”我们从接受赋值中读出 $P=B^h$ 的指数 $h$。

这里有三种不同的计算任务。**给一个指数，查它能不能出现**，对每个固定公式都能用多项式时间完成。**问有没有这样的指数**，某一个固定公式就能做到 NP 完全。**数一数一个周期里出现了多少个不同指数**，同一个公式可以做到 #P 完全。下面把这个周期写成一个只依赖 $B$ 的显式整数，不必通过求最小周期来定义计数任务。

### Abstract

Fix a primitive positive sentence over the naturals with addition, multiplication by the radix, and a single occurrence of the radix valuation. For each supplied radix we observe the exponents of the valuation output. We give linear-in-input-scale preperiod and singly exponential period bounds, both tight in order, and a polynomial-time membership test for binary radix and exponent at every fixed sentence. For one fixed sentence, with the radix as the only input, nonemptiness and infinitude are NP-complete. Counting distinct exponents in its explicit first period is parsimoniously #P-complete. The reduction identifies subsets with idempotents in a weighted modular interval, then uses one valuation to encode a product table and a canonical exponent simultaneously.

## 1. 问的不是哪些底通过，而是给定底后哪些指数通过

所有变量取自然数，含零。只用存在量词和下列原子的合取：

    x=0,  x=1,  x=y,  x+y=z,  D(x,y),  V(Z,P).

$D(x,y)$ 读作 $y=Bx$；$V$ 恰出现一次，要求

$$
Z=Pq,\qquad P=B^h,\qquad q\ge1,\quad B\nmid q,\qquad h\ge0. \tag{1}
$$

这是语义，$q,h$ 不是额外给公式的操作。特别地，合数底也可以用，不能把 $B\nmid q$ 换成 $\gcd(B,q)=1$。若原语言另承认 $V(0,0)$，加 $Z>0$ 即可。严格小于用一个松弛量和加一展开；$B$ 本身用 $D(1,B)$ 定出。复合项都可逐项命名，$D$ 可重复，禁止一般乘法。对闭句 $\psi$ 定义其**指数谱**

$$
E_\psi(B)=\{h\in\mathbb N:\text{存在满足矩阵的赋值且 } P=B^h\}.
$$

不数同一指数下的多个赋值。底 $B$ 和算法输入的指数或截点都用二进制表示。下文的“固定句”连变量个数、原子总数和所有常量一起固定。复杂度对标准二进制串计，不按 $B$ 的数值计。若有无效编码，判否或返回零。

**定理 1（一般上界）。** 展开为上述原子后共有 $n$ 个原子的句子，其指数谱有起点 $O(n\log B)$、正周期 $B^{O(n)}$ 的最终周期描述，绝对隐常数不依赖句子。两项分别有同阶下界族。对每个固定句：

1. 给 $(B,h)$ 判 $h\in E_\psi(B)$ 属于 P。
2. 只给 $B$，判非空、判无限都属于 NP。给 $(B,C)$ 数 $[0,C)$ 中的不同谱点属于 #P。
3. 谱的自然密度存在、为有理数；其精确值用一个 #P 预言机在多项式时间内可算。

**定理 2（同一个闭句的下界）。** 存在一个固定句 $\Psi$，其每个指数谱从零起就是周期集。令

$$
Q_B=202(B^{202}-1).
$$

非空时 $Q_B$ 是**最小最终正周期**，空时仍是周期。只给 $B$，判非空、判无限、判密度为正均 NP 完全。函数

$$
C_\Psi(B)=|E_\Psi(B)\cap [0,Q_B)|
$$

在保解数的多项式时间归约下 #P 完全。精确密度 $C_\Psi(B)/Q_B$ 在多项式时间图灵归约下为 $\mathrm{FP}^{\#\mathrm P}$ 完全。判最小最终正周期是否大于 1 亦 NP 完全。

这里的下界没有把实例塞进多个自由变量或另加一串输入常量。例如给定任意两个**有编号**、权重都为 1 的物品，要取权重和 1。第 5 节会构造一个进制 $B$，第一周期内恰有两个可接受的指数。两份物品数值相同，也没有合并成一个解。

## 2. 把所有线性见证投影到同一个二维锥

从句子里拿走唯一的 $V$。剩下的是非负整数线性系统 $Ay=b$；$y$ 有 $N\le3n$ 个实际用到的坐标，包括 $P,Z$。允许 $P,Z$ 是同一坐标，此时投影重复读一次即可。记

$$
H=(B+3)^{n+1},\qquad R=(N+1)H^3.
$$

考虑实锥 $\{(y,t)\ge0:Ay-bt=0\}$。每条支撑极小非零射线可取本原整数向量，各坐标不超过 $H$。事实上，在该支撑上的核为一维，否则用一个不成比例的核方向从正向量走到边界，得到更小非零支撑。取足够多的线性无关行后，带符号余子式给出这条射线；单列零向量取单位向量。每行的绝对值和至多 $B+3$，故行列式界给出所称估计。下文说的生成元均指这种向量。

锥里任何点可写成至多 $N+1$ 个生成元的非负实组合：在现有支撑内找一个极小支撑，沿其射线减到至少一个坐标归零，再重复。称 $t=0$ 的生成元为齐次生成元。只看它们在 $(P,Z)$ 平面中的非零投影，有下面三种情形：

* 没有非零投影。取 $\Delta=1$。
* 仅张成一条射线。取一个投影 $u=(u_p,u_z)$，令 $\Delta=u_p$ 若 $u_p>0$，否则取 $u_z$。
* 张成二维锥。取两条边界射线上的投影 $u,v$，按 $\Delta=u_pv_z-u_zv_p>0$ 排序。

都有 $1\le\Delta\le H^2$。每个齐次投影 $g$ 的 $\Delta g$ 都是所选边界向量的**非负整数**组合：一维用选定坐标，二维用克拉默法则；零投影无须生成元。写 $\mathcal M$ 为这些边界向量的非负整数张成，无向量时取 $\{0\}$。

**共同平移式。** 所有整数解在 $(P,Z)$ 上的投影恰是

$$
\bigcup_{\substack{Ay_0=b,\ y_0\in\mathbb N^N\\ 0\le(y_0)_i\le R}}
\big((r_p,r_z)+\mathcal M\big),\qquad (r_p,r_z)=\operatorname{proj}(y_0). \tag{2}
$$

证明：分解任一整点 $(y,1)$。非齐次生成元末坐标至少为 1，故其系数至多 1。每个齐次生成元的实系数 $\lambda$ 则扣去 $\Delta\lfloor\lambda/\Delta\rfloor$。余下的点仍为整点、末坐标为 1，每个坐标不超过 $(N+1)H\Delta\le R$。扣掉的部分在投影后属于 $\mathcal M$。反之，边界向量是实际齐次生成元的投影，能按任意非负整数次数加回。这里从未要求不同的齐次生成元在投影前有相同的提升。式 (2) 的关键是所有平移共享同一组边界向量，而不是有界解数目小。

## 3. 指数可能写得很短，但对应的幂写不下来

令 $\operatorname{bits}(m)$ 为正整数 $m$ 的二进制长度，取

$$
J=1+\operatorname{bits}(2RH+R).
$$

若 $h\ge J$，则 $P=B^h>2RH+R$。考察 (2) 的一个平移，要求它含有 $(P,Pq)$，其中 $q\ge1$ 且 $B\nmid q$。

若无非零方向，或唯一方向竖直，不可能。若唯一方向 $u$ 满足 $u_p>0$，必要且充分的条件是

$$
P\equiv r_p\pmod{u_p},\qquad
P(q u_p-u_z)=r_z u_p-r_p u_z.
$$

此时 $P>r_p$，且最后的等式等价于两边分别为零，因为右边的绝对值小于 $P$。

二维情形要求两个量

$$
\begin{split}
P(v_z-v_p q)+r_zv_p-r_pv_z,\qquad
P(u_p q-u_z)+r_pu_z-r_z u_p
\end{split} \tag{3}
$$

均为非负的 $\Delta$ 倍数。它们恰是两项非负整数系数乘 $\Delta$。两式的常数项绝对值小于 $P$，故 $P d+c$ 的非负性只须判 $d>0$ 或 $d=0,\ c\ge0$。要求整除时，只须知道 $P\bmod\Delta$。关键是所有候选 $q$ 都是整数，哪怕它没有预设上界，斜率的非零绝对值也至少为 1。

所以从 $J$ 起，成员资格只依赖于 $B^h\bmod\Delta$。把 $\Delta$ 分成素因子都整除 $B$ 的部分及与 $B$ 互素的部分。前者在 $h\ge\operatorname{bits}(\Delta)$ 时已经整除 $B^h$；后者上，幂序列从零起就有不超过该部分的正周期。模 1 的周期取 1。由 $J\ge\operatorname{bits}(\Delta)$，有最终正周期至多 $H^2$，而 $J=O(n\log B)$。

### 数据复杂度

固定句时可以枚举常数多个支撑集，由线性代数求生成元、投影和 $\Delta$。不必枚举 (2) 中所有有界平移。若 $h<J$，直接算出 $P=B^h$，位长为多项式量级。在线性系统里钉住这个坐标，写 $Z=Pq$；$P$ 在该式中是算出的常量。另写 $q=Bk+j$，要求 $k\ge0$ 且 $1\le j<B$。

若 $h\ge J$，用二进制模幂算出 $P\bmod\Delta$。让 $y_0$ 作为未知量，约束 $Ay_0=b$ 和坐标上下界。再加入前述一维或二维检验。每项的符号只需常数个线性分支，每个同余用一个整数商展开，其中的 $P$ 换成已算出的模幂余数。若商有负值，可用两个非负整数的差表示。两种规模下都只需常数次固定变量数的整数线性可行性测试，系数位长为输入总长的多项式。由 [Lenstra] 得多项式时间。分支只在算法里使用，不改变被判定的语法。

非空性可以猜 $0\le h<J+H^2$；无限性可以猜 $J\le h<J+H^2$。这证明两个 NP 上界，并且无限等价于密度为正。计数时用固定宽度猜 $h$，用确定性测试检查 $h<C$ 和成员资格，每个合法整数只有一条猜测分支。密度计算也无须分解 $\Delta$：用 NP 查询和二分查找，求最小的 $1\le d\le H^2$ 使

$$
B^{J+d}\equiv B^J\pmod \Delta.
$$

这里查询的是不超过当前截点是否存在合格的 $d$。此 $d$ 是可用周期，不必是谱的最小周期。用两次截点计数之差求 $[J,J+d)$ 的谱点数并除以 $d$；用 #P 预言机测试计数是否正，也就能做上述 NP 查询。

### 两个界为什么不能同时指望很小

* 让 $V(P,P)$，并要求 $(B+2)^k$ 整除 $P$。用 $k$ 次“乘底再加两次原值”串联即可。取 $B=2^\ell-2,\ \ell\ge2$，则 $B$ 的 2 进赋值恰为 1，指数谱恰是 $[k\ell,\infty)\cap\mathbb N$。起点不可能更早，否则最末的缺项也要周期性再现。
* 仍用 $V(P,P)$，令 $L=B^d-1,\ d\ge2$，要求 $P=1+L^2 t$。一次 $w=Lv$ 可写 $w+v=B^dv$，右端只有 $d$ 次乘底。模 $L$ 看，$B^h\equiv1$ 迫使 $d\mid h$：若 $h=dj+r,\ 0\le r<d$，则 $0\le B^r-1<L$。模 $L^2$ 再看，$(1+L)^j\equiv1+jL$，故 $L\mid j$。反向同样成立。所求谱恰是 $d(B^d-1)$ 的非负整倍数，其最小最终正周期就是这个数。

两族展开后的原子数分别为 $\Theta(k)$ 和 $\Theta(d)$。这就给出两个量级的分别最优性，完成定理 1。

## 4. 一句话同时验算所有乘法，并为解编上互不重复的号码

开始构造下界句。先给十个寄存器 $g_i$，$0\le i<10$，要求 $g_i<B$；另设一百个 $r_{ij}<B^2$。下面的**整张乘法表只用一次取值**。定义

$$
\begin{aligned}
X&=\sum_{i<10} g_i B^{2i},\qquad
Y=\sum_{j<10} g_j B^{20j},\qquad R'=\sum_{i,j<10}r_{ij} B^{2(i+10j)},\\
W&=1+BY,\qquad H'=X+BR',\qquad L=B^{202}-1.
\end{aligned}
$$

取新变量 $P,Z,t,u'$ 并要求

$$
P=1+LX+L^2t,\quad Z=W+LH'+L^2u',\quad Z<LP,\quad V(Z,P). \tag{4}
$$

移项后每个含 $L$ 的乘积都能用第 3 节的固定移位法写出。其余各项也只有加法、乘底和界。没有把 $XW$、一般的变量乘变量、指数 $h$ 或“取余”当作语法。

**恰好可达的指数。** 对任意给定寄存器和表，带上述界的 (4) 在观察值 $h$ 上可接受，当且仅当界成立且

$$
r_{ij}=g_i g_j\quad(0\le i,j<10),\qquad h=202X+Q_B v\quad(v\in\mathbb N). \tag{5}
$$

事实上 $X,Y,R'<U=B^{200}$。把 $XY$ 看作 $B^2$ 进制的整数，位 $i+10j$ 只有一个乘积 $g_i g_j<B^2$，所以无进位且 $XY<U$。因 $L=B^2U-1$，

$$
0<W<L,\qquad H',XW\le(B+1)(U-1)<L,\qquad 2X<L.
$$

由 $V(Z,P)$ 得整数商 $Z/P$。它严格介于 0 和 $L$ 之间，模 $L$ 恰是 $W$，故等于 $W$。再由 $Z=PW$ 模 $L^2$ 得 $H'\equiv XW\bmod L$，两边都在同一短区间，故 $R'=XY$。数码唯一性给出整张表。最后由 $P=B^h\equiv1\bmod L$ 得 $h=202j$，由 $P\bmod L^2$ 得 $j\equiv X\bmod L$。因 $0\le X<L$，正好是 (5) 中的指数。

反过来，令 $j=X+Lv$，$P=(1+L)^j$。展开有 $P=1+LX+L^2t$，其中 $t=v+\sum_{a=2}^{j}\binom ja L^{a-2}\ge0$。取 $Z=PW,\ u'=tW$；真表给出 $H'=XW$，且 $W\equiv1\bmod B$，故 (4) 全成立。此论证也覆盖 $X=0,\ v=0$。这里使用的乘法表原理与《一次取值就够了》相同，证明在本节已写全。

### 十个寄存器究竟算什么

定义 $\eta(i,j)=(i+j)^2+i$。它单射，且不小于两个输入：固定 $i+j=d$ 时值域为 $[d^2,d^2+d]$ 的整数，各层两两不交，层内可读回 $i$。依次命名

$$
(g_0,\ldots,g_9)=(M,b,H,T,u,v,x,q,w,c).
$$

以下 $H$ 是新寄存器，与第 2 节的行列式界无关。把 (4) 连同各界，与下列条件合取：

$$
\begin{aligned}
 &0<M,\quad b<M,\quad T<H,\\
 &u=\eta(M,b),\qquad v=\eta(u,H),\qquad B=2+\eta(v,T),\\
 &x<M,\quad w<M,\qquad x^2=x+Mq,\qquad bx=w+Mc,\\
 &TM\le Hw<TM+M.
\end{aligned} \tag{6}
$$

每个 $g_i g_j$ 必须换成 $r_{ij}$，特别是 $\eta(g_i,g_j)$ 用 $r_{ii}+r_{ij}+r_{ji}+r_{jj}+g_i$。所有变量加存在闭包，得到**一个**固定句 $\Psi$，其中唯一的 $V$ 在 (4)。下文仍用等价的算术式推理。

设

$$
B=\operatorname{code}(M,b,H,T)
 :=2+\eta(\eta(\eta(M,b),H),T),\quad b<M,\quad T<H.
$$

从该底只能读回这一组四元组。满足 (6) 的寄存器表与下列 $x$ 一一对应：

$$
0\le x<M,\quad x^2\bmod M=x,\quad
\left\lfloor\frac{H(bx\bmod M)}M\right\rfloor=T. \tag{7}
$$

因为 $q=\lfloor x^2/M\rfloor,\ w=bx\bmod M,\ c=\lfloor bx/M\rfloor$ 被唯一确定，并且都小于 $M$。由配对函数的界，全部十个寄存器确实都小于 $B$。不满足任何此种编码的底上，谱为空。

由 (5)，指数谱就是从每一张合格寄存器表的 $202X$ 出发，以 $Q_B$ 为公差的无限等差数列的并。各张表的首项都严格小于 $Q_B/2$，且不同表的首项互异，因为 $X$ 的数码逐个唯一。故第一周期与 (7) 的解双射，$Q_B$ 从零起就是周期。

只要谱非空，就不能有更小的最终正周期 $d$。否则先平移足够多个 $Q_B$，可知 $d$ 也是从零起的周期。若 $d>Q_B/2$，则 $Q_B-d$ 也为周期，因为在 $h+Q_B-d$ 处加 $d$ 的结果与 $h$ 等价。这样总有一个正周期 $d'\le Q_B/2$。从第一周期前半段的某个谱点开始不断加 $d'$，首次达到 $Q_B/2$ 时仍然小于 $Q_B$，矛盾。

## 5. 一道模乘法的区间检验读出整个子集和

给定 $n\ge1$ 个有编号的非负整数 $a_1,\ldots,a_n$ 和非负目标 $T$，取

$$
H>\max\left(T,\sum_i a_i\right).
$$

选 $n$ 个两两互素的素数幂 $d_i>nH$。把输入压成两个整数

$$
M=\prod_i d_i,\qquad
b=\sum_i \left\lceil\frac{a_i d_i}{H}\right\rceil\frac M{d_i}. \tag{8}
$$

输出进制 $\operatorname{code}(M,b,H,T)$。这些乘除和上取整只是归约算法，不是给公式增加操作。

取一个选择向量 $f\in\{0,1\}^n$。令 $S_f=\sum_i a_i f_i$，把 (8) 中每项乘上 $f_i$ 后的和记作 $V_f$。则

$$
0\le \frac{HV_f}M-S_f
=\sum_i f_i\left(\left\lceil\frac{a_i d_i}{H}\right\rceil-\frac{a_i d_i}{H}\right)\frac H{d_i}
<1. \tag{9}
$$

每一项严格小于 $1/n$。因此 $0\le V_f<M$；特别地，取全 1 向量即得 $b<M$。

在每个素数幂 $d_i$ 上，$x(x-1)\equiv0$ 只允许 $x\equiv0,1$，因为两个相邻整数互素。中国剩余定理遂把 $0\le x<M$ 内的幂等元与所有选择向量一一对应：$x\bmod d_i=f_i$。而 (8) 的第 $i$ 个系数乘以 $x-f_i$ 时，结果被 $M$ 整除。故

$$
bx\bmod M=V_f,\qquad
\left\lfloor H(bx\bmod M)/M\right\rfloor=S_f. \tag{10}
$$

于是第一周期中的每个指数只对应一个和为 $T$ 的子集，反之每个这样的子集也恰给出一个指数。重复权重和零权重都保留编号。

前述例子中取 $(a_1,a_2)=(1,1),T=1,H=3$，可用 $d_1=8,d_2=9$，得 $M=72,b=51$。四个幂等元为 $0,1,9,64$，相应的 $bx$ 余数为 $0,51,27,24$，(10) 的四个结果依次为 $0,2,1,1$。通过的是 $x=9$ 和 $64$。不需要真的写出这两个解对应的巨大幂 $B^h$。

### 进制能在多项式时间内写出

取 $H=1+T+\sum a_i$。对前 $n$ 个素数中的每一个，选其严格超过 $nH$ 的最小正整数次幂。找这些素数只须筛到 $O(n^2)$：令 $\pi$ 为素数计数函数，对 $m\ge1$ 有

$$
\frac{4^m}{2m+1}\le\binom{2m}m\le(2m)^{\pi(2m)}.
$$

右式来自阶乘素因子公式：每个素数幂层对中心二项式系数的相应赋值贡献至多 1；左式用最大的二项式系数不小于平均值。可用倍增筛，达到 $n$ 个素数即停。每个 $d_i$ 至多是 $nH$ 乘相应素数。故 $M,b$ 及其配对所得 $B$ 位数为输入位数的多项式；定次配对只把位长放大常数倍。构造不需要分解任何输入整数。

### 为什么这里确实是保解数的完全性

简述从任意 #P 计数到上述子集和的完整途径。以固定多项式长度的猜测串和确定性多项式时间验证器来定义 #P。把验证器按时间逐步展开为多项式大小的布尔电路：每一时刻、每一可能访问位置用常数个位记录符号、读写头和有限控制，下一层由相邻三格的固定真值表计算，停机后复制终态。对每个二输入与门和非门引入一个输出变量，用宽度至多 3 的子句写成双向等价，并要求最终输出真。输入实例比特用单位子句固定，猜测比特保留。每个接受串对应唯一扩展；即使某个猜测位从未被读取，也保留它作为变量。必要时附一个强制为真的哑变量。

用十进制表示物品，每个变量和每个子句各占一位。每个变量有两个物品，代表真、假，各自变量位为 1，其余变量位为 0；每个子句位填这种取值使该子句中多少个文字出现为真。每个子句另给两个物品，仅在对应位为 1、2。目标的各变量位为 1，各子句位为 4。即使取全部物品，变量位至多 2，子句位至多 $3+1+2=6$，无进位。故必须每个变量选一种取值。某子句有 $j=1,2,3$ 个真文字时，补足 $4-j$ 恰有一种方法；$j=0$ 则无法补足。这就保留了每个解及其唯一性，且十进制表和转成的二进制整数都只有多项式长度。同一构造忘记计数便给出判定版本的 NP 困难性。

结合 (5)、(10)，第一周期计数是保解数的 #P 困难问题。$Q_B$ 本身可在多项式时间内写出，所以由定理 1 得 #P 完全。该谱非空等价于无限、正密度或最小最终正周期大于 1，后三者和非空性遂均 NP 完全。精确密度乘以 $Q_B$ 即得计数，故可用一次精确密度查询模拟一次 #P 查询；反向已由定理 1 给出。定理 2 证毕。

## 6. 对照、复核与边界

[GHW] 定理 1 给出存在 Büchi 算术的 NP 完全性，那里公式可随实例变化，底也可二进制给出。对给定 $B$，每个 $D$ 可以用 $O(\log B)$ 次倍加展开，所以该文已能推出此处非空性的 NP 上界。我们的困难性构造把公式连同所有常量都固定，**只改变底**，并且保留不同指数的个数。若删去唯一的 $V$，固定句在给定底上的判定就是固定变量数的整数线性规划，直接在 P 中。

[KMS] 讨论的底谱是使句子为真的那些进制，不是这里的指数谱。其无乘底映射的最终周期定理不直接适用于 (4)；这里允许乘底而没有逐位最小函数。给定一个底的复杂度下界不宣称在任何固定数值的底上有不可判定性，也不宣称一个固定句就能表达全部 NP 语言而无须归约。这不是 PA 或 ZFC 一致性的结果。不作优先权或外部评议声明。

### 可复算的范围

本页纸面证明自足。另存的 Lean 4.26.0 源码只依赖标准库，依次为下列三份。以下是声明名，不是假设读者已经取得源码的链接：

* **OneValuation.lean**：OneValuation.matrix_spectrum 为任意固定表长和标度的双向乘法表与指数公式，§4 用表长 10、标度 1。表的大小不随输入改变。
* **FixedSpectrum.lean**：FixedSpectrum.one 在固定语法树上数 $V$，结果是 1；classified、admissible、complete_bucket、distinguish 给出 (5)–(7) 和第一周期双向唯一编码；full_period、least_eventual 给出全局周期及非空时的最小最终周期。
* **PrimeAssignment.lean**：PrimeAssignment.prime_powers 把给定的两两互素素数的正整数次幂转成局部假设；parsimonious 对满足这些局部条件和大小界的任意输入证明四条关系：每个合格子集有指数，每个第一周期指数有合格子集，双方都单值。含局部幂等元、贝祖构造、整合余数和取整界。素数条件写作 $p>1$ 且每个自然数要么被 $p$ 整除、要么与 $p$ 互素。

语法树允许嵌套加法、固定次乘底和严格小于。取一组满足矩阵的赋值就是对其中出现的有限多个名字作存在闭包，未用名字无效；观察 $h$ 不是给对象语言添一个指数原子。逐项拆成只含变量的原子、第 2–3 节的一般上界、高效生成素数及复杂度归约的多项式时间和完全性论证为**纸面证明**。Lean 核验的是固定句和保解数双射的算术内容，不是复杂度类本身。

### 参考

* [Lenstra] H. W. Lenstra, Jr., [Integer Programming with a Fixed Number of Variables](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=2), Mathematics of Operations Research 8 (1983), 538–548。使用固定变量数而非常数大小系数的整数线性可行性定理。
* [GHW] F. Guépin, C. Haase, J. Worrell, [On the Existential Theories of Büchi Arithmetic and Linear p-adic Fields](https://discovery.ucl.ac.uk/id/eprint/10089190/1/Haase_ghw-19%20%28002%29.pdf#page=2)，定理 1 和底的输入约定。
* [KMS] J. Kaszycki, A. Mansutti, M. Starchak, [Parametric Recognizability over the Integers](https://arxiv.org/pdf/2611.41371)，定理 1.3；[第 17–18 页](https://arxiv.org/pdf/2611.41371#page=17)的语言区分和[第 21 页](https://arxiv.org/pdf/2611.41371#page=21)的推论 4.3。
