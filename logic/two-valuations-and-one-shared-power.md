# 两个取值原子，共用一个幂：指数谱的双指数周期

**私人研究稿。** 一个二进制数里，最低的 1 在第几位？把这个位置记作 $h$，相应的幂记作 $P=2^h$。给若干个自然数加上线性等式，再要求其中两个数的最低非零位都落在 $P$。若只记录可能的 $h$，得到的集合最终会周期重复。这里问：**最短的周期能有多长？**

只问一个数，含 $n$ 个基本原子的式子最多产生单指数周期。问两个数，即使不准它们的最低位错开，最短周期也能达到双指数。构造中每个通过的 $h$ 甚至只有一组见证。另一方面，若只问两个数自身是不是幂，而不读取一般数的取值，周期仍只有单指数；此时隐藏其中一个指数却能把周期开始前的等待时间推到单指数。

### Abstract

For a primitive positive sentence in radix arithmetic, observe the exponents of its positive valuation outputs. At radix two the worst least eventual period of one observed exponent jumps from singly to doubly exponential in the number of atoms at the second valuation. The lower bound already holds with a common output power, no radix multiplication, and a unique satisfying assignment per accepted exponent. Its mechanism is a parabolic reflection system in which a second, unscaled register must follow each tight reflection. We also give a simultaneous period bound polynomial in the radix for every fixed sentence, a linear threshold for the ordered gaps, and a sharp exponential transient after projecting away one pure power.

## 1. 语法与界

所有变量取自然数（含零）。在底 $B\ge2$ 上，只用存在量词和下列原子的合取：

    x=0,  x=1,  x=y,  x+y=z,  D(x,y),  V(Z,P).

$D(x,y)$ 表示 $y=Bx$。$V(Z,P)$ 表示 $Z>0$ 且整除 $Z$ 的最大 $B$ 幂为 $P$，即

$$
   P=B^h,\qquad Z=Pq,\qquad q>0,\quad B\nmid q. \tag{1}
$$

$h,q$ 是语义中的量，不是给对象语言的乘法或指数操作。特别地，$V(P,P)$ 只要求 $P$ 自身是幂，称为**纯幂**。若另采纳 $V(0,0)$，可用正数守卫排除这一例。含取值的每个闭句的**联合指数谱**记录所有通过的指数向量；**单坐标谱**只读一个指定原子的输出指数，忽略其余坐标和赋值重数。两原子可共享同一输出变量。

计 $n$ 为彻底拆开后的原子个数。比较由非负松弛量、加一和等式展开，固定倍数由加法链展开，既不免费使用长常量，也不把变量编号所占的文字位数算作原子。所有句子只保留实际使用的变量。说 $(T,d)$ 是周期描述，是指 $d\ge1$ 且所有 $h\ge T$ 都有 $h$ 与 $h+d$ 同时通过或同时不通过。“最小周期”均对所有有限起点取最小的正周期；研究起点下界时则允许任意大的周期。

**定理 A（原子数的跳跃）。**

1. 唯一一次 $V$ 的单坐标谱有周期 $B^{O(n)}$、起点 $O(n\log B)$ 的描述。若是两次纯幂，单坐标谱仍有周期 $B^{O(n)}$。
2. 底固定为 2，不用 $D$，对每个充分大的 $k$，有一个 $O(k)$ 原子的闭句，只有两次 $V(Z,P),V(Z',P)$。单坐标谱从零起周期，最小最终周期至少为 $2^{2^{ck}}$，其中 $c>0$ 绝对。对每个接受指数，全部变量只有一种赋值。
3. 任意次 $V$ 的单坐标谱有周期不超过 $B^{2^{O(n)}}$、起点不超过 $B^{O(n)}$ 的描述。起点的单指数规模用两个纯幂即可达到。因而在 $B=2$ 时，第二项的两层指数以及最内层关于原子数的线性阶均不能改小量级。

**定理 B（先不隐藏任何指数）。** 按大小和相等关系给指数分组。不同组的值为 $h_1<\cdots<h_s$；定义空档

$$
     k_1=h_1,\qquad k_j=h_j-h_{j-1}-1\quad (2\le j\le s).
$$

存在 $T=O(n\log B)$、$1\le D_*\le B^{2^{O(n)}}$，适用于**所有**分组及次序。对每一个空档，都能在该档不小于 $T$ 时独立加上 $D_*$，保持联合谱的成员资格不变。若全部输出绑在一个幂上，起点因此仍为 $O(n\log B)$。固定句子、给定二进制的底和全部指数，联合谱成员资格在 P 中；只给部分指数时在 NP 中。这里的共同周期界对每个固定句子只是底的多项式。

先证跳跃的下界。上界从第 5 节开始，可独立阅读。

## 2. 同一个幂读两次，得到三个乘积

取 $k\ge1$，令 $M=2^k$，选一个 $2k+3<\ell<4k+6$ 的素数（伯特兰定理），记

$$
   L=2^\ell-1,\qquad C_j=2^j-1\quad(0\le j\le k).
$$

在底 2 下要求

$$
\begin{aligned}
 &1\le m<M,\qquad 0\le r<M^2,\\
 &P=1+Lm+L^2a,\\
 &Z=1+2m+L(m+2r)+L^2b,\qquad Z<LP,\qquad V(Z,P),\\
 &Z'=1+2r+Lc,\qquad Z'<LP,\qquad V(Z',P),\\
 &Z=P+2x_k,\qquad Z'=P+2y .
\end{aligned} \tag{2}
$$

$a,b,c$ 是自然数。任意变量 $w$ 的 $Lw$ 用 $w+Lw=2^\ell w$ 定出；$L^2$ 只是做两次。这几个定长链总共只花 $O(k)$ 次加法，不需要变量乘变量。

**读出。** 主张 (2) 等价于下列条件并唯一确定辅助量：

$$
 h=\ell(m+Lv),\quad v\in\mathbb N,\qquad P=2^h,\qquad
 r=m^2,\quad x_k=mP,\quad y=m^2P, \tag{3}
$$

其中保留 $1\le m<M$。确实，$P\equiv1\bmod L$，而 $2$ 在模 $L$ 下的阶恰为 $\ell$（更小正次幂严格介于 $1,L$ 之间），故 $h=\ell j$。由
$(1+L)^j\equiv1+Lj\bmod L^2$
得 $j\equiv m\bmod L$，且 $m<L$。另一方面，(1) 中的商都正且小于 $L$。模 $L$ 读取两式，商恰为 $1+2m,1+2r$，所以 $x_k=mP,\ y=rP$。再由 $Z=P(1+2m)$ 的模 $L^2$ 项得

$$
     m+2r\equiv m(1+2m)\pmod L .
$$

两边都非负且小于 $L$，故 $r=m^2$。反之取 (3) 的 $h$，二项展开给所需非负 $a$；置 $Z=P(1+2m),\,Z'=P(1+2r)$，则 $b=a(1+2m)$ 且 $c=((P-1)/L)(1+2r)$。两个商皆奇且小于 $L$。各辅助量由等式唯一确定。

现在手中有一个被放大 $P$ 倍的抛物线点 $(mP,m^2P)$。我们要用它再验证一个**无固定上界**的乘积 $mt=P-1$。直接把 $t$ 作为有界乘表的输入并不行。

## 3. 反射：一个尺度上的等号，控制另一个尺度上的乘法

加上自然数变量 $x_0,\ldots,x_{k-1}$ 和 $r_j,s_j$（$1\le j\le k$），要求

$$
  x_0=0,\qquad x_j=x_{j-1}+r_j,\qquad
  x_j+x_{j-1}+s_j=C_jP,\qquad
  y=\sum_{j=1}^k C_j r_j. \tag{4}
$$

各 $C_j P$ 由 $D_0=0,\ D_j=2D_{j-1}+P$ 共享计算。最后一个加权和不逐项乘：由 $U_{k+1}=0,\ U_j=2U_{j+1}+r_j$ 倒读，要求 $2U_1=y+x_k$ 即可，因为 $\sum r_j=x_k$。至此仍为 $O(k)$ 个原子。

把 (4) 末式乘以 $P$，减去 $x_k^2$，按平方差展开，恰得

$$
    0=Py-x_k^2
      =\sum_{j=1}^k r_j(C_jP-x_j-x_{j-1})
      =\sum_{j=1}^k r_j s_j. \tag{5}
$$

这是证明中的恒等式，不是公式中的测试。非负性迫使每级至少有一个松弛量为零。给定 $x_j$，(4) 的前两条递推于是唯一确定

$$
   x_{j-1}=\min(x_j,C_jP-x_j).
$$

从 $m_k=m$ 开始向下折叠，写 $m_{j-1}=\min(m_j,C_j-m_j)$。因为 $C_j=2C_{j-1}+1$，每个 $m_j$ 都在 $[0,C_j]$，$m_0=0$，且 $x_j=m_jP$。两个候选整数从不相同。反之如此定义 $x_j$，则每一项 $r_js_j$ 为零，(5) 反过来给出 (4) 末式，因为 $P>0$。

取另一组自然数变量 $v_0,\ldots,v_k,t$，施加

$$
\begin{aligned}
 &t\le P,\qquad v_0=0,\qquad v_k+1=P,\\
 &|v_j-v_{j-1}|\le r_j,\qquad
       |v_j+v_{j-1}-C_j t|\le s_j \qquad(1\le j\le k).
\end{aligned} \tag{6}
$$

绝对值比较拆成两个线性不等式，$C_jt$ 同样共享递推。每级必有一个等号：$r_j=0$ 时复制，$s_j=0$ 时反射。由 $v_0=0$ 向上归纳，强制 $v_j=m_jt$。反过来，代入该值后两个绝对差分别为 $(r_j/P)t$ 与 $(s_j/P)t$，在 $t\le P$ 时都合格。故 (6) 可行当且仅当 $m\mid P-1$，且 $t=(P-1)/m$ 及所有 $v_j$ 唯一。整个构造只用了线性长度的加法、存在合取及 (2) 的两个取值原子。

反射几何可参照 [BFMP] 引理 1 的抛物线多边形扩展。这里用到的额外步骤是 (5) 在**每一层**都强制达到边界，再把同一层的两个松弛量交给 (6) 的另一组变量，并用共享加法链控制总原子数。

例如 $k=3,m=5$，从上向下折叠为 $5,2,1,0$。自下而上则反射、反射、反射，另一组从 0 到 $t,2t,5t$。不同 $h$ 可能允许不同的 $m$，但同一 $h$ 唯一决定 $m$，因为 $1\le m<M<L$ 及 (3)。所有算术定义和不等式按上述方法展开时也只引入唯一确定的变量。

## 4. 最小周期恰由哪些乘法阶贡献

令 $X=M-1$，对奇数 $1\le m\le X$ 置

$$
 d_m=\operatorname{ord}_m(2^\ell),\qquad d_1=1,\qquad
 \mathcal A=\{m\le X:m\text{ 为正奇数},\ \gcd(d_m,L)\mid m\}.
$$

由 (3)、(6)，整个谱恰为

$$
   \big\{\ell j:j\ge0,\ \exists m\in\mathcal A,\quad
        j\equiv m\pmod L,\quad j\equiv0\pmod{d_m}\big\}. \tag{7}
$$

偶数不可能整除 $2^h-1$，这里 $h>0$。集合 $\mathcal A$ 用的是两个同余式的准确相容条件；每个 $m\in\mathcal A$ 都出现无穷次。

**精确公式。** 最小最终正周期为

$$
   \ell\,\operatorname{lcm}\big(L,\{d_m:m\in\mathcal A\}\big). \tag{8}
$$

此数显然从零起就是周期。设 $D$ 是任一最终正周期。$m=1$ 给出无穷多谱点，故 $\ell\mid D$。取足够大的一个谱点，反复加 $D$，则 $j\bmod L$ 的整个平移轨道都要留在 $[1,X]$ 内。然而非平凡轨道在 $[0,L)$ 的代表元是一条公差 $g=\gcd(D/\ell,L)$ 的等差数列，跨度 $L-g\ge L/2>X$。于是 $L\mid D/\ell$。再对每个可行 $m$ 取足够大的对应谱点；一次平移后模 $L$ 的代表仍是它，因而 $d_m\mid D/\ell$。这就证明了 (8)，没有把一族周期的最小公倍数直接当成并集的最小周期。

### 为什么 (8) 的位数本身已有指数级

以下只用初等 Chebyshev 界和 [MV] 的 Brun–Titchmarsh 不等式。对于 $2\le d\le\sqrt X$，

$$
        \pi(X;d,1)\ll \frac{X}{\varphi(d)\log X}. \tag{9}
$$

例如用 [MV] 定理 2 的区间 $(1,1+X]$ 即可。记 $\mathcal P$ 为不超过 $X$、满足 $\gcd(p-1,L)=1$ 且 $\operatorname{ord}_p2>X^{1/3}$ 的奇素数。

先看被排除的素数。每个素因子 $q\mid L$ 满足 $\operatorname{ord}_q2=\ell$，因为 $\ell$ 是素数而 $q\nmid 2-1$。故 $q\ge\ell+1$，且不同 $q$ 至多 $O(\ell/\log\ell)$ 个。对 $q\le\sqrt X$ 用 (9)，余下用 $\pi(X;q,1)\le X/q$，得

$$
 \sum_{q\mid L,\ q\ \mathrm{prime}}\pi(X;q,1)
  \ll \frac X{\log X}\cdot \frac1{\log\ell}
      +\sqrt X\,\frac{\ell}{\log\ell}
  =o(X/\log X).
$$

而阶不超过 $X^{1/3}$ 的奇素数都整除 $\prod_{1\le a\le X^{1/3}}(2^a-1)$，数量 $O(X^{2/3})$。所以 $|\mathcal P|\gg X/\log X$。这些素数均属于 $\mathcal A$，且 $d_p\ge\operatorname{ord}_p2/\ell$，故存在绝对 $c_0>0$ 使

$$
      \sum_{p\in\mathcal P}\log d_p\ge c_0X
$$

对充分大的 $X$ 成立。

固定小常数 $0<\delta<1/4$。由于 $d_p\mid p-1$，这笔总和中来自 $q\le X^\delta$ 的全部素数幂层至多

$$
 \sum_{\substack{q\le X^\delta,\ a\ge1\\q^a\le X}}
      \pi(X;q^a,1)\log q
 \ll \frac X{\log X}(1+\delta\log X)
      +X^{1/2+\delta}\log X. \tag{10}
$$

这里及下文 $q$ 均取素数。对 $q^a\le\sqrt X$ 用 (9)，再用 $\sum_{a\ge1}1/\varphi(q^a)=q/(q-1)^2$ 与 $\sum_{q\le z}(\log q)/q\ll 1+\log z$；后者由 Chebyshev 上界分部求和即得。对每个 $q$ 余下的幂层用 $X/q^a$ 求几何尾，得到第二项。隐常数与 $\delta$ 无关。

令 $R=\operatorname{lcm}_{p\in\mathcal P}d_p$。选取足够小但固定的 $\delta$ 后，余下的 $q>X^\delta$ 至少贡献 $c_0X/2$。每个 $q^a\mid R$ 在相应的和中被记至多 $X/q^a\le X^{1-\delta}$ 次。因此

$$
       c_0X/2\le X^{1-\delta}\sum_{q^a\mid R,\ a\ge1}\log q
                 =X^{1-\delta}\log R.
$$

即 $\log R\gg X^\delta$。由于 $X=2^k-1$，(8) 至少为 $2^{2^{ck}}$，证明定理 A 的第二项。这个论证不要求原根猜想，也不假定不同的乘法阶近似互素。

## 5. 空档只用一个整数线性系统

现在任取 $B\ge2$ 和 $n$ 个原子的句子。给每次 $V$ 的两个参数各分配独立副本，用等式连回原变量，即使本来是同一参数也如此。抽去 $V$ 后，余下为 $Ay=b$；矩阵有 $r=O(n)$ 行、$N=O(n)$ 列，行绝对值和不超过 $B+3$，$b$ 各坐标为 0 或 1。

从低位向高位同时读取所有变量的 $B$ 进制数码，记一列数码向量为 $e$，进位向量更新为

$$
       c'=(Ae+c)/B,\qquad c_{\rm init}=-b. \tag{11}
$$

只接受整数更新。每项的绝对值始终不超过 $B+3$，因为每位至多 $B-1$。最终必须能到达全零进位。一次标记代表该取值的输出 $P$ 在这一位为 1，其余位为 0；对应的 $Z$ 先全零、标记位为 $1,\ldots,B-1$ 之一、此后任意。这对合数底也恰好等价于 (1)。其余列的数码自由；原变量相等的限制已在矩阵行内。这里是通常线性算术数码自动机的低位先行写法，可比较 [GHW] 命题 5 和引理 6。

给定指数顺序和相等分组，在一个不含标记的空档中，有一个固定的自由坐标集 $F$，其余坐标都强制为零。设空档长度为 $k$，$W=B^k$；从 $c$ 到 $c'$ 可行当且仅当存在整数向量

$$
         A_F x=Wc'-c,\qquad 0\le x_i\le W-1. \tag{12}
$$

必要性是 (11) 连用 $k$ 次。反之将 $x$ 写成 $k$ 位（可补零），从 (12) 模 $B^j$ 即知读完前 $j$ 位时进位为整数；上述界自动保持。$k=0$ 时只有 $x=0,\ c'=c$。标记列只须按 (11) 检查一次；最后一个标记之后能否结束等价于 $A_{F_{\rm end}}z=-c$ 有非负整数解，其中所有 $P$ 副本必须为零，已标记的 $Z$ 均自由。它不需要额外的指数参数。

### 一个控制所有档的行列式清单

给 (12) 加松弛量，得到

$$
   M_F u=W d+e_0,\quad u\ge0,\qquad
   M_F=\begin{pmatrix} A_F & 0\\ I&I\end{pmatrix},
   \quad d=(c',\mathbf 1),\quad e_0=(-c,-\mathbf 1).
$$

任一非零方子式的绝对值都是 1 或 $A$ 的非零方子式的绝对值：先沿选中的松弛列展开，再沿剩余的单位行展开。令 $H=(B+3)^{r+1}$，则这些绝对值均不超过 $H$。记 $\Delta$ 为 1 和所有这些 $A$ 的非零子式绝对值的最小公倍数，因而

$$
           \Delta\le H^{\,2^{r+N}}\le B^{2^{O(n)}}. \tag{13}
$$

如果有解，取字典序最小的非负整数解。坐标值至少 $H$ 的那些列必线性无关：否则选其中一个极小相关子集，用带符号的余子式得非零整数关系，所有系数绝对值不超过 $H$（单列零时用系数 1）。取首个非零系数为正，从解减去关系后仍非负，矛盾。

反过来可枚举这些大坐标的独立列集 $U$，再选同样多行使对应方阵可逆，行列式绝对值为 $D$；空集按 $D=1$ 处理。其余坐标记为 $z$，取 $0\le z_i<H$。克拉默法则给大坐标的分子向量

$$
           D u_U=\alpha W+\beta(z) . \tag{14}
$$

这里 $\alpha$ 对 $c'$ 线性或仿射，$\beta$ 对 $c,z$ 线性或仿射；行列式的符号已经吸收。要求分子逐项被 $D$ 整除且至少为 $DH$，并使未选的所有行在清掉分母后成立。除了同余条件，这些测试都是 $aW+b'\ge0$ 或 $aW+b'=0$，其中系数都是整数，绝对值至多 $B^{O(n)}$，一致于所有进位、$F,U$ 和 $z$。具体地，秩至多 $2N$，每个余子式至多 $H$，扣掉 $z$ 后每行常数项至多 $(B+3)(H+1)$；再代回余行只多一次行和、乘 $D$ 和加减。因此例如 $(4N+4)^2(B+3)^3H^3$ 已足够。

当 $B^k$ 大于这个界时，非零斜率的符号决定非负性，斜率为零时只看常数项；等式要求两项都为零。剩余的同余只须知道 $B^k\bmod D$。因而在一个 $O(n\log B)$ 阈值之后，(12) 的真值完全由 $B^k\bmod\Delta$ 决定。

把 $\Delta$ 写成与 $B$ 互素的部分 $\Delta_0$ 和素因子都整除 $B$ 的部分之积。虽然后者可能很大，其中任何单个素数的赋值都不超过 $\log_2 H$，因为取的是最小公倍数。故在 $k\ge\lceil\log_2 H\rceil$ 时相应余数已固定为零。取 $D_*=\operatorname{ord}_{\Delta_0} B$（模 1 取 1），就有 $D_*\le\Delta$，并得定理 B 的共同周期结论。证明保留了原先的进位端点，所以其它档的任何见证都不用变。

### 指数用二进制给出

固定句子后，列集、行集和排序分组的种类均为常数，但不能逐个枚举进位或 $z$。保留它们为有界整数变量。小档直接用 (12)，$W$ 的位数为多项式。大档用 (14)，符号测试只分常数多个线性情形，同余用 $W\bmod D$ 取代 $W$，以二进制模幂算出该系数；同余的商可用两个非负数之差表示。此时行列式及矩阵系数只由已知 $B$ 和选定子式决定，绝无两个未知量的乘积。所有档、标记列和终端合并成常数维整数线性可行性问题，故由 [Lenstra] 可在多项式时间内检查。无需因子分解。

只给部分指数时，若有解，在最大的已给指数之后的各空档均可缩到 $T+D_*$ 以内；其它档不超过已给最大指数。未给任何指数时全部可缩。固定句下由 (13) 可见隐藏指数总有多项式位长的见证，猜出后用上面的算法即可。这证明定理 B。

## 6. 隐藏指数后，周期与起点要分别处理

对一个指定指数 $h$，若其标记在第 $j$ 组，则
$h=k_1+\cdots+k_j+j-1$。
当 $h\ge n(T+D_*+1)$，任何通过的见证都在前 $j$ 档里有一档至少为 $T+D_*$。增减该档的 $D_*$ 即可。对 $h$ 与 $h+D_*$ 分别取见证，得单坐标谱的最终周期 $D_*$。此法保证了周期，但直接给的起点可能太大。

重用 (11)，把进位和每个取值是否已经做过标记记录在一个状态中，共至多
$S=(2B+7)^r2^n=B^{O(n)}$
个状态。暂不许做指定的标记，其余标记自由；只要存在一列合法数码和合法的其他标记安排，就在两个状态之间画一条边。把“下一列能做指定标记（可与其它标记同列），而后可以走到全部完成且进位为零”作为终点条件。则从初始状态到这批终点的路径长度恰是指定指数的谱。

对任意 $S$ 个顶点的这种图，所有可接受长度从 $2S^2$ 起已有周期。简证如下。长度至少为 $S$ 的接受路里有一段长 $1\le d\le S$ 的非空闭路。固定它的起点 $w$，把前面到 $w$、后面从 $w$ 出发的两段各自缩短到同端点、同长度模 $d$ 的最短路；在“顶点与长度模 $d$”的积图中消圈，每段都小于 $Sd$。两段直接拼接以及在中间插入任意多次该闭路都合法。这给一条起点小于 $2S^2$、公差 $d$、含原长度的等差数列。故除长度小于 $S$ 的有限例外外，集合是这类数列的并，可用周期 $\operatorname{lcm}(1,\ldots,S)$。参见 [To] 讨论的更精细一元自动机分解；这里没有假定原路中的多个圈能任意交换。

若集合从 $T_0$ 起有周期 $p$，并在更远处有周期 $q$，那么它从 $T_0$ 起也有周期 $q$：把 $h,h+q$ 一起向后平移足够多次 $p$ 再比较。因此最初的 $D_*$ 也从 $2S^2$ 起适用。

### 两个纯幂就能拖长等待时间

取 $d\ge2$，写 $L_i=B^i-1$。用 $O(d)$ 个原子要求

$$
      V(P,P),\quad V(Q,Q),\quad
      P=1+L_d^2 x,\qquad Q=P+L_{d+1}^2 y .
$$

写 $P=B^u,\ Q=B^h$，从最后一式得 $h\ge u$。模 $L_i$ 和模 $L_i^2$ 的两步计算与 (3) 相同，给出
$B^z\equiv 1\bmod L_i^2\iff iL_i\mid z$。
且 $P$ 与 $L_{d+1}$ 互素。于是隐藏 $u$ 后，$h$ 的谱是

$$
       a\mathbb N+b\mathbb N,\qquad a=dL_d,\quad b=(d+1)L_{d+1}.
$$

令 $g=\gcd(a,b)$。其中缺少的最大非负 $g$ 倍数为 $ab/g-a-b$（对充分大的 $d$）。事实上除以 $g$ 后，按模 $a/g$ 分类，每个余类首次出现于 $j b/g,\ 0\le j<a/g$，此后每隔 $a/g$ 就出现一次。任何最终正周期必为 $g$ 的倍数，所以起点必须越过最后一个缺失的 $g$ 倍数。又
$g\le d(d+1)(B-1)$，
因为 $\gcd(L_d,L_{d+1})=B-1$。故最小可能起点至少为 $B^{\Omega(d)}$，即使 $B=2$ 也如此。这完成定理 A 的第三项。

## 7. 为什么一次取值或两次纯幂都不够

补证单指数周期上界。删掉取值后，在非负线性系统 $Ay=b$ 中选两个坐标做投影。一次取值情形看 $(P,Z)$，两次纯幂看 $(P,Q)$。把同一坐标读两次也无妨。

**共同边界。** 这些整点的投影是若干有界平移加上**同一个**至多双生成的非负整数幺半群。所有平移坐标和这两个生成元的坐标都有 $B^{O(n)}$ 界。

为证此说，齐次化为 $\{(y,t)\ge0:Ay-bt=0\}$。支撑极小的非零射线可取坐标不超过 $H=(B+3)^{r+1}$ 的本原整数向量：支撑上的核是一维，否则可以沿独立方向移到边界；再取余子式。任一点可分解为至多 $N+1$ 个这类向量的非负实组合，每次取支撑内的一条这样的射线，减到支撑缩小。

只看末坐标为零的生成元的非零投影。二维时选锥的两个边界投影 $u,v$，正向排列，令 $\Delta=\det(u,v)$；一维时选一个非零投影 $u$，令 $\Delta$ 为它的某个正坐标；零维时取 $\Delta=1$。任一末坐标为零的生成元在投影后乘 $\Delta$，均为选定边界投影的非负整数和。二维用克拉默法则，一维直接比较正坐标。对 $(y,1)$ 的实组合，末坐标为正的项系数至多为 1，其余系数 $\lambda$ 各扣掉 $\Delta\lfloor\lambda/\Delta\rfloor$。余下仍为非负整点且末坐标为 1，所有坐标至多 $(N+1)H\Delta$。投影后，扣掉的部分已在所选的幺半群中。反向可以任意加回，因为边界投影都来自真正的齐次整点。这就证明了共同边界。

对二维幺半群，扣掉一个平移后，属于该幺半群等价于两个线性分子非负且均被 $\Delta$ 整除；一维用一个线性分子非负、被 $\Delta$ 整除外加共线等式；零维直接判两坐标等式。所有系数和常数的绝对值都不超过某个共同的 $R=B^{O(n)}$。

* 一次取值时，代入 $(B^h,B^h q)$，$q\ge1,\ B\nmid q$。当 $B^h>R$ 时，每个分子形如 $B^h(a+bq)+c$。若整数斜率不为零，它决定符号；等式仅在斜率和常数同时为零时成立。同余只看 $B^h\bmod\Delta$。这一点一致于所有 $q$，无须给商设上界。故约 $O(n\log B)$ 步后可取周期至多 $\Delta$。
* 两个纯幂时，按较小指数 $u$ 和差 $v$ 排序，允许 $v=0$，分子形如 $B^u(a+b B^v)+c$。取 $B^T>2R+1$ 且 $T\ge\lceil\log_2\Delta\rceil$。当 $u\ge T$，同样由整数斜率控制；当 $v\ge T$，若 $b\ne0$ 则符号由 $b$ 决定，若 $b=0$ 则不依赖 $v$。因此任一参数在超过阈值后可按 $B$ 在 $\Delta$ 互素部分的阶独立平移，另一个参数不动。小指数 $u$ 的投影直接继承这个周期，大指数 $u+v$ 的投影由第 6 节的加减法也继承它。两种次序共享同一 $\Delta$。

这里 $T$ 可取为 $O(n\log B)$，只是隐藏一个纯幂后起点不必保留这个量级。这就完成定理 A。一次取值的单指数周期也可实现：上节只保留 $P=1+L_d^2 x$ 和 $V(P,P)$，谱恰为 $dL_d$ 的非负整数倍。空档阈值的 $n\log B$ 量级也有例子：在纯幂上要求 $(B+2)^d\mid P$，用 $d$ 次乘底再加两次原值即可；对 $B=2^a-2,\ a\ge2$，谱恰为 $h\ge ad$。

## 8. 文献位置与范围

[Haase] 定理 2 已讨论单自由变量存在 Presburger 算术的双指数周期现象，命题 9 用可变小除数编码。这里的自变量不是一个在线性约束中自由出现的整数，而是幂的指数；句子也只有正原子合取。把自由变量换成 $2^h$ 不会自动保留下界，许多不同的除数可能给幂序列相同的阶。[GHW] 处理存在 Büchi 算术可满足性，给出数码路径的算术刻画；[KMS] 的底谱则记录使句子成立的进制，不是这里在给定底后记录的位置。

本文给的是两次共享输出取值的下界，以及一次取值、两次纯幂和一般式的上界。没有为所有其他受限片段给出分类，例如两次取值中一次纯幂、一次一般取值且输出不绑定时的精确最坏周期不在定理内。不是关于 PA 或 ZFC 一致性的结论。不作优先权、外部评议或整篇形式化声明。

### 参考

* [BFMP] Y. Bogomolov, S. Fiorini, A. Maksimenko, K. Pashkovich, [Small Extended Formulations for Cyclic Polytopes](https://arxiv.org/pdf/1401.8138#page=3)，引理 1 的反射构造。
* [MV] H. L. Montgomery, R. C. Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)，Mathematika 20 (1973), 119–134，定理 2、(1.10)。
* [GHW] F. Guépin, C. Haase, J. Worrell, [On the Existential Theories of Büchi Arithmetic and Linear p-adic Fields](https://discovery.ucl.ac.uk/id/eprint/10089190/1/Haase_ghw-19%20%28002%29.pdf#page=3)，命题 5、引理 6。
* [Lenstra] H. W. Lenstra, Jr., [Integer Programming with a Fixed Number of Variables](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=2)，Math. Oper. Res. 8 (1983), 538–548。
* [To] A. W. To, [Unary finite automata vs. arithmetic progressions](https://arxiv.org/pdf/0812.1291#page=3)，关于 Chrobak 定理的修正。
* [Haase] C. Haase, [Subclasses of Presburger Arithmetic and the Weak EXP Hierarchy](https://arxiv.org/pdf/1401.5266#page=2)，定理 2 与[命题 9](https://arxiv.org/pdf/1401.5266#page=8)。
* [KMS] J. Kaszycki, A. Mansutti, M. Starchak, [Parametric Recognizability over the Integers](https://arxiv.org/pdf/2611.41371#page=5)，参数进制问题与[具体语言](https://arxiv.org/pdf/2611.41371#page=17)。
