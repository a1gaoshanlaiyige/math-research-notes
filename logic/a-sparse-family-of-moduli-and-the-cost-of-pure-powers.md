# 几个幂能把指数周期拖多长？稀疏模数的下界

**私人研究稿。** 取一个幂 $P=B^h$，用加法、乘底和若干个“这个数也是幂”的条件限制它。只记录可行的 $h$。若总共用了三个幂，线性长度的约束就能让最小周期有二次多位。换一种做法，允许问一个一般整数的最低非零位在哪里，再给一个纯幂，也能做到同样的事。

这里的关键不是造出一个特别大的模数，而是让**同一个短句**在许多模数间选择，同时强迫最终周期记住所有可行模数的贡献。表面上的难处是：已知 $Q=B^jP$，怎样只用加法和乘底把另一个未知数 $t$ 变成 $B^jt$？下面用一组严格接触的不等式和一个共用的总和解决它。

### Abstract

We give lower bounds on the least eventual period of one exponent in primitive positive radix arithmetic. With $r\ge2$ valuation atoms in total, the binary lower bounds are $2^{\Omega_r(n^{r-1})}$ for pure powers and $2^{\Omega_r(n^r)}$ if one atom is allowed a general input. The size $n$ counts expanded atoms. A uniform version allows $r$ to grow and gives a doubly exponential lower bound using only pure powers. For three pure powers or a general valuation plus one pure power, an explicit construction at every radix gives an exact period and an elementary quadratic lower bound on its radix length. No Boolean choice is needed.

## 1. 约定与结论

变量在 $\mathbb N=\{0,1,\ldots\}$ 取值。固定一个底 $B\ge2$，只用存在量词和下列原子的合取：

    x=0,  x=1,  x=y,  x+y=z,  D(x,y),  V(Z,P).

$D(x,y)$ 表示 $y=Bx$，而 $V(Z,P)$ 表示

$$
    P=B^h,\qquad Z=Pq,\quad q\ge1,\quad B\nmid q.
$$

这包括合数底。$V(P,P)$ 称为纯幂；另一个输入为一般数时称为一般取值。指数和商是语义记号，不提供给原子语言。若采用另许 $V(0,0)$ 的约定，对每次取值加上输入严格为正的守卫即可。

指定一次取值的输出 $P$，**指数谱**是允许其余变量自由选择时所有可行 $h$ 的集合。最小最终周期 $\pi$ 是使得从某处起 $h$ 与 $h+\pi$ 的成员资格相同的最小正整数。下文的所有大周期例子都从零起周期，且每个可行 $h$ 唯一确定全部见证。复杂度 $n$ 按完全展开的原子个数计，允许由变量名共享中间值，不计下标的文本编码。比较用非负松弛量、加一和等式；一个二进制 $b$ 位常数乘未知数用 $O(b)$ 次加法；$B^a$ 乘未知数用 $a$ 次 $D$。所有中间值都要求由等式给出，不引入闲置变量。

**定理 1（任意底的显式构造）。** 对每个 $k\ge1$ 有两种 $O(k)$ 原子的句子，句子本身不随底改变。一种用三个纯幂，另一种用一个一般取值和一个纯幂。两者的谱相同，对所有 $B\ge2$ 都有

$$
       B^{\lfloor k^2/4\rfloor}\le \pi \le B^{O(k^2)} .
$$

第 3 节给出最小周期的精确公式，选取一个素数只用伯特兰定理，余下是初等整除运算。

**定理 2（更多幂）。** 在底 2，取整数 $s\ge1,\ k\ge2$。当 $sk$ 充分大时，有以下两类只用 $O(sk)$ 个原子且不用 $D$ 的句子，隐常数均为绝对常数：

$$
\begin{array}{c|c|c}
 &\text{取值原子总数}&\log_2\pi\text{ 的下界}\\ \hline
 \text{全是纯幂} & s+1 & c\,s k^s\\
 \text{一个一般取值，其余纯幂} & s+1 & c\,s k^{s+1}
\end{array} \tag{1}
$$

故固定 $r=s+1$，若允许至多 $n$ 个原子，最坏的最小周期分别至少为 $2^{\Omega_r(n^{r-1})}$ 和 $2^{\Omega_r(n^r)}$。让 $k=2$ 而 $s$ 增大，纯幂本身也足以给出 $2^{2^{\Omega(n)}}$。证明用一个随机选择的固定整数，它不是句子的额外自由参数；不主张可在多项式时间内确定一个好整数。

本文独立证明下界。固定取值个数的上界是另一个问题，不作为输入。

## 2. 把同一个指数差用到别处

给一个正整数 $\ell$ 与 $L=B^\ell-1$。下面要用的主幂 $P=B^h$ 都会满足 $P\equiv1\bmod L$。另给 $s$ 个纯幂和固定的非负上界 $J_i$，令

$$
     V(Q_i,Q_i),\qquad P\le Q_i<B^{J_i+1}P ,
     \qquad Q_i=B^{j_i}P\quad(0\le j_i\le J_i).
$$

最后一式只是解释前两个条件。取 $\ell$ 足够大，使 $B^{J_i}<L$ 且 $1+B\sum_i J_i<L$。下文对 $Lw$ 的写法一律指按 $Lw+w=B^\ell w$ 展开。

### 2.1 读出差值和总量

设 $d_i=\sum_{a<i}(J_a+1)$，$W=\sum_i(J_i+1)$。把上述大小条件加强为 $W<\ell$、$1+B\sum_iJ_i<L$。用单个同余读取所有 $j_i$：

$$
\begin{aligned}
  &\sum_{i=1}^s B^{d_i}Q_i=A+Lz,\qquad A<L,\\
  &\sum_{j=0}^{J_i}b_{ij}=1\quad(1\le i\le s),\\
  &A=\sum_{i,j}B^{d_i+j}b_{ij},\qquad
  u_i=\sum_{j=0}^{J_i}j b_{ij},\qquad K=\sum_i u_i .
\end{aligned} \tag{2}
$$

左边的大数模 $L$ 后等于 $\sum_i B^{d_i+j_i}$，因数位不重合且 $W<\ell$，这已是最小非负代表。每行的 $b_{ij}$ 都是自然数且和为 1。进制展开唯一，所以恰好 $b_{i,j_i}=1$，$u_i=j_i$，$K=\sum_i j_i$。反向，给定这些幂，相应的 $z$ 存在且非负。

两次以 $B$ 的幂为权的求和都按数位从高到低用霍纳法，只需 $O(W)$ 步；$u_i$ 用后缀和之和，同样是线性费用。对全部坐标只做一次乘 $L$，不是每行各花 $\ell$ 步。

还需要 $KP$。有两种办法。

* **纯幂情形。** 用 $V(P,P)$，把 $K$ 固定为事先选好的常数。于是用加法链得到 $KP$。
* **一般取值情形。** 允许 $K$ 变动。用以下条件代替 $V(P,P)$：

$$
     Z=1+BK+Lc,\qquad Z<LP,\qquad V(Z,P),\qquad Z=P+BH. \tag{3}
$$

写 $Z=Pq$，得 $0<q<L$ 且 $q\equiv1+BK\bmod L$。由严格界 $1+BK<L$，恰有 $q=1+BK$，所以 $H=KP$。反向取此 $q$，它与 $B$ 互素且 $c=(P-1)q/L$ 是自然数，四个条件均成立。这里没有另用一次纯幂来保证 $P$ 是幂。

### 2.2 一条接触线把和拆开

引入自然数 $\eta_i$，令其和为刚才得到的 $KP$。对所有 $0\le j\le J_i$ 要求

$$
 S_{ij}=2(B-1)B^j(jP-\eta_i)+(B+1)(Q_i-B^jP)\ge0 . \tag{4}
$$

这些都是展开后的线性约束：负项移边，乘 $B\pm1$ 用 $D$ 和加法，依序计算 $B^jP,B^j\eta_i$ 以及 $F_j=jB^jP$，其中
$F_0=0,\ F_{j+1}=BF_j+B^{j+1}P$。总费用仍是 $O(W)$。在 $j=j_i$ 的式子给 $\eta_i\le j_iP$；因总和相等，每个都必须取等。

反过来，取 $\eta_i=j_iP$ 后 $S_{i,j_i}=0$，其余每项至少为 $P$。若 $j_i-j=d>0$，将 $S_{ij}$ 除以 $B^jP$ 得

$$
      (B+1)(B^d-1)-2(B-1)d\ \ge\ d(B-1)^2.
$$

若 $j-j_i=d>0$，除以 $B^{j_i}P$ 得

$$
     2d(B-1)B^d-(B+1)(B^d-1)
       =(B-1)\left(2dB^d-(B+1)\sum_{a<d}B^a\right)
       \ \ge\ d(B-1)^2B^{d-1}.
$$

于是给任意未知量 $t\le P$，加上

$$
     \sum_{j=0}^{J_i}w_{ij}=t,\qquad t\le w_{ij}+S_{ij}. \tag{5}
$$

接触处迫使 $w_{i,j_i}=t$，其余全为零；上面的严格余量保证反向可行。因此 $\sum_j B^jw_{ij}=B^{j_i}t$，$\sum_j B^{2j}w_{ij}=B^{2j_i}t$。这两种量都是霍纳法输出。这里没有把“若 $b_{ij}=1$ 则……”当作一个允许的原子，也没有乘两个变量。

整个装置的费用为 $O(\ell+W)$。当 $t=0$，(5) 仍唯一；当 $j_i=0$，相应的接触在首项，不需特判。只要给出 $P$、各 $j_i$ 和 $t$，装置中的其余变量全部唯一。

## 3. 平方模数：任意底的精确例子

取素数 $2k+3<\ell<4k+6$，由伯特兰定理可选。令

$$
     L=B^\ell-1,\qquad S=1+B+\cdots+B^{\ell-1}.
$$

有 $S>2\ell k$，例如用 $S\ge 2^\ell-1$ 及 $\ell>2k+3$ 即得。用第 2 节的装置，令 $J_i=k,\ j=j_1\in[1,k]$。一般取值版本只取 $s=1$；纯幂版本取 $s=2$，固定 $K=k$，所以第二行恰好选 $k-j$。两版本都要求

$$
     P=1+L(\ell u_1+S v),\qquad
     1+t+\sum_{a=0}^k B^{2a}w_{1a}
        =P+2\sum_{a=0}^k B^a w_{1a}. \tag{6}
$$

第一个等式提供所需的 $P\equiv1\bmod L$。$Sv$ 依次从 0 做 $\ell$ 次“乘底再加 $v$”；$\ell u_1$ 是固定系数。第二式就是 $(B^j-1)^2t=P-1$；满足它的 $t$ 自动在 $[0,P]$ 内。全部 $\ell,W$ 都是 $O(k)$。

**指数的同余条件。** 由 $B^h\equiv1\bmod L$ 可知 $\ell\mid h$：除以 $\ell$ 后的余指数若介于 1 与 $\ell-1$ 之间，相应的幂减一严格在 0 与 $L$ 之间。写 $h=\ell a$，则

$$
      \frac{P-1}{L}=\frac{(1+L)^a-1}{L}\equiv a\pmod S.
$$

因此 (6) 第一式等价于 $a\equiv\ell j\bmod S$；反向非负性来自 $0<\ell j<S$。另一方面

$$
       \operatorname{ord}_{(B^j-1)^2} B=j(B^j-1)=:d_j .
$$

确实，先模 $B^j-1$ 得指数是 $j$ 的倍数，再模平方作一次二项式展开即可。若 $B=2,\ j=1$，约定模 1 的阶为 1，仍成立。置 $D_j=d_j/\gcd(d_j,\ell)$，于是两个版本的谱同为

$$
    \left\{\ell a:a\ge0,\ \exists\,1\le j\le k,\quad
            a\equiv\ell j\pmod S,\quad D_j\mid a\right\}. \tag{7}
$$

**每个 $j$ 都出现。** 若素数 $q\mid S$ 且 $B\not\equiv1\bmod q$，有 $\operatorname{ord}_q B=\ell$，故 $q>\ell$ 且 $q\nmid j(B^j-1)$。若 $B\equiv1\bmod q$，则 $q=\ell$。后一情形下 $S\equiv\ell\bmod\ell^2$，这是在 $B=1+(B-1)$ 处按二项式展开并用 $\ell$ 为奇素数所得。因此 $\gcd(S,D_j)\mid\ell$。广义中国剩余定理保证 (7) 中每对同余都给无穷多个 $a$。

**最短性。** 由此最小最终周期恰为

$$
       \pi=\ell\,\operatorname{lcm}(S,D_1,\ldots,D_k). \tag{8}
$$

右侧从零起就是周期。任意最终周期 $d$ 一定被 $\ell$ 整除。从一个充分大的谱点反复加 $d$，则 $a\bmod S$ 的代表必须一直留在 $[1,\ell k]$。非平凡轨道是一个模 $\gcd(S,d/\ell)$ 的同余类，其代表在 $[0,S)$ 内的跨度至少为 $S/2$，不可能。因此 $S\mid d/\ell$。这又固定了 $j$，从每个 $j$ 取一个足够大的谱点便得 $D_j\mid d/\ell$。同一论证说明，给定通过的 $h$，所有变量都唯一。

**下界。** (8) 被每个 $d_j$ 整除，因而至少为 $\operatorname{lcm}_{j\le k}(B^j-1)$。写 $b=\lfloor k/2\rfloor$，考虑

$$
    G=\prod_{i=1}^{b}\frac{B^{k-b+i}-1}{B^i-1}.
$$

对不整除 $B$ 的任一素数 $p$，逐个 $p^\nu$ 层计算其在 $G$ 中的贡献。置 $d=\operatorname{ord}_{p^\nu}B$，贡献是

$$
    \lfloor k/d\rfloor-\lfloor(k-b)/d\rfloor-\lfloor b/d\rfloor\in\{0,1\}.
$$

非零贡献要求 $d\le k$，此时 $p^\nu$ 已整除某个 $B^j-1,\ j\le k$。故 $G$ 为整数并整除上述最小公倍数。每个比值至少为 $B^{k-b}$，从而 $G\ge B^{b(k-b)}$。反向用 (8) 的乘积界即得 $\pi\le B^{O(k^2)}$。定理 1 得证。

## 4. 从许多指数差得到稀疏的模数族

余下固定 $B=2$。令 $c_*$ 是稍后选定的充分大的绝对正整数，设

$$
   X=2^{c_*sk},\qquad 2\log_2 X<\ell<4\log_2 X,\quad
   \ell\ \text{为素数},\quad L=2^\ell-1.
$$

选一个奇整数 $C\in[X,2X)$；它的二进制位数为 $O(sk)$。先对任意这样的 $C$ 写出整个句子。

* 用一个一般取值时，取 $J_i=k$，使每个 $1\le j_i\le k$ 任意。共有 $N=k^s$ 个选择。
* 全为纯幂时，前 $s-1$ 个指标仍可在 $[1,k]$ 自由选择。最后取 $J_s=sk$ 并固定 $K=sk$，所以 $j_s=sk-\sum_{i<s}j_i\in[1,sk]$。共有 $N=k^{s-1}$ 个选择，包括 $s=1$ 时的单个选择。

指标下界只需令 $b_{i0}=0$。总位数 $W\le3sk$，所以第 2 节的条件成立。每个选择给出 (2) 中的一个整数 $A$，它是正偶数，小于 $2^W<X^{1/8}$；不同选择给出不同的 $A$。要求

$$
 \begin{aligned}
    m&=C+A,\quad P=1+L(m+Lv),\\
    P&=1+Ct+\sum_{i,j}2^{d_i+j}w_{ij}.
 \end{aligned} \tag{9}
$$

于是第二式就是 $mt=P-1$。反向 $t$ 自动合界。与 (2) 一样，末式只需按连续数位计算一次，乘 $C$ 用其固定的二进制展开；所有乘 2 均改写成加法。故总原子数 $O(sk)$，与 $N$ 无关。

写 $\mathcal M_C$ 为这些 $N$ 个不同的正奇数 $m$。对每个 $m$ 置

$$
    D_m=\operatorname{ord}_m(2^\ell),\qquad
    \mathcal A_C=\{m\in\mathcal M_C:\gcd(D_m,L)\mid m\}.
$$

由 (9) 的两式，谱恰为

$$
   \{\ell a:a\ge0,\ \exists m\in\mathcal A_C,\quad
          a\equiv m\pmod L,\quad D_m\mid a\}. \tag{10}
$$

第一同余仍用二项式展开，此处模 $L$ 而非模 $S$。所有 $m\le3X<L/2$，故 $a\bmod L$ 唯一确定 $m$，进而确定 $A$、所有 $j_i$ 和全部见证。可行性条件 $\gcd(D_m,L)\mid m$ 正是两同余的相容条件。只要 $\mathcal A_C$ 非空，与 (8) 同样的平移轨道证明给出

$$
     \pi=\ell\,\operatorname{lcm}\big(L,\{D_m:m\in\mathcal A_C\}\big). \tag{11}
$$

现在只需证明：能选同一个 $C$，使正比例的 $m$ 都可行，而且能从它们各自的 $D_m$ 中各取一个**互不相同**的大素因子。仅仅知道有许多大阶还不够。

## 5. 供抽取的素数

以下 $p,q$ 均表示素数，$\log$ 无下标时为自然对数。只用初等 Chebyshev 界和 [MV] 定理 2 的 Brun–Titchmarsh 不等式。后者在这里用作

$$
    \pi(y;d,1)\ll\frac{y}{\varphi(d)\log y}
      \qquad(2\le d\le\sqrt y). \tag{12}
$$

**引理。** 有绝对常数 $\delta>0$，使对所有充分大的 $X$，可在 $[X^{1/4},X^{1/3}]$ 内选一组素数 $\mathcal P$，并为每个 $p\in\mathcal P$ 预先固定一个素数 $q_p$，满足

$$
     \sum_{p\in\mathcal P}\frac1p\gg1,\qquad
     q_p>X^\delta,\quad q_p\mid\operatorname{ord}_p 2 .
$$

**证明。** 先看固定大常数 $R>1$ 对应的区间 $(y/R,y]$。由 Chebyshev 上下界可选 $R$ 使其中有 $\gg y/\log y$ 个素数。阶不超过 $y^{1/3}$ 的奇素数都整除
$\prod_{1\le a\le y^{1/3}}(2^a-1)$，只有 $O(y^{2/3})$ 个。所以这一区间的 $\sum_p\log\operatorname{ord}_p 2\gg y$。

任取 $0<\epsilon<1/4$。由于阶整除 $p-1$，小素数 $q\le y^\epsilon$ 的全部幂层在此和中的总贡献至多为

$$
 \sum_{\substack{q\le y^\epsilon,\ a\ge1\\q^a\le y}}
       \pi(y;q^a,1)\log q
   \ll\frac{y}{\log y}(1+\epsilon\log y)
       +y^{1/2+\epsilon}\log y.
$$

对 $q^a\le\sqrt y$ 用 (12)、$\sum_{a\ge1}1/\varphi(q^a)=q/(q-1)^2$ 和由 Chebyshev 上界分部求和得到的 $\sum_{q\le z}(\log q)/q\ll1+\log z$；对每个 $q$ 的其余幂层用 $y/q^a$ 求几何尾。隐常数与 $\epsilon$ 无关。

固定足够小的 $\epsilon$，余下素数贡献 $\gg y$。每个 $p$ 最多贡献 $\log y$，故有 $\gg y/\log y$ 个 $p$ 可取 $q_p>y^\epsilon$。在题设范围从上往下放进 $\asymp\log X$ 个不交的完整区间 $(y/R,y]$；每段贡献的倒数和 $\gg 1/\log X$。取 $\delta=\epsilon/5$ 即可。证毕。

## 6. 同一平移取得许多互异的大因子

令 $C$ 在 $[X,2X)$ 的奇数中均匀选取。只对构造句子时的这个选择取概率；最终得到的是一条固定句子。

**第一步：单个位置有正概率成功。** 对任意已定的 $A$，写 $m=C+A$。每个 $p\in\mathcal P$ 有 $\Pr(p\mid m)\ge1/(2p)$，因为 $C$ 遍历公差为 2、长度为 $X/2$ 的数列，且 $p\le X^{1/3}$。而 $m\le3X$ 最多有四个不同的 $\mathcal P$ 因子。因此存在这样的因子的概率 $\gg1$，下界与 $A$ 无关。一旦 $p\mid m$，则 $q_p\mid D_m$：一方面模 $p$ 的阶整除模 $m$ 的阶，另一方面 $q_p>X^\delta>\ell$，改为 $2^\ell$ 不会丢掉它。

**第二步：排除不相容，代价为 $o(1)$。** 足以使 $\gcd(\varphi(m),L)=1$。若失败，则有 $q\mid L$，使得 $q\mid m$ 或某个 $p\mid m$ 满足 $p\equiv1\bmod q$。对于所有奇素数 $p\le3X$ 都有 $\Pr(p\mid m)\ll 1/p$，从计数上界 $1/p+2/X$ 可见。所以每个固定位置的不相容概率至多为常数乘

$$
 \sum_{q\mid L}\left(\frac1q+
           \sum_{\substack{p\le3X\\p\equiv1\bmod q}}\frac1p\right)
 \ll \sum_{q\mid L}\frac{1+\log q+\log\log(3X)}{q}
 \ll \frac{(\log\ell)^2}{\ell}=o(1). \tag{13}
$$

第一步到 $q^2$ 为止按整数 $1+aq$ 求和，再在 $q^2$ 以上用 (12) 分部求和。第二步用 $\operatorname{ord}_q2=\ell$，故每个 $q\equiv1\bmod\ell$。按大小排列，第 $i$ 个至少为 $1+i\ell$，总数不超过 $\ell$。将递减的 $(\log x)/x$ 和 $1/x$ 代入，即得所示估计；这里 $\log\log(3X)=O(\log\ell)$。并不要求所有位置同时相容。

**第三步：不同位置的碰撞。** 两个不同的 $A,A'$ 不可能令同一个 $p\in\mathcal P$ 同时整除 $C+A,C+A'$，因为 $0<|A-A'|<X^{1/8}<p$。对两个不同的 $p,p'\in\mathcal P$，中国剩余定理给出两次整除同时成立的概率 $\ll1/(pp')$，因为 $pp'\le X^{2/3}$。若 $q_p=q_{p'}=q$，则 $p,p'\equiv1\bmod q$。每对位置发生这种碰撞的概率估计为

$$
 \ll\sum_{q>X^\delta}
      \left(\sum_{\substack{p\le X^{1/3}\\p\equiv1\bmod q}}\frac1p\right)^2
 \ll\sum_{q>X^\delta}\frac{(\log X)^2}{q^2}
 \ll\frac{(\log X)^2}{X^\delta}. \tag{14}
$$

这里只按整数求和就够了。选绝对常数 $c_*>24$ 且 $c_*\delta>4$。因为 $N\le k^s\le2^{sk}$，乘上 $N^2$ 后 (14) 仍为 $o(1)$，一致于 $sk\to\infty$，不要求 $s$ 固定。

由前两步，可行且有 $\mathcal P$ 因子的位置数期望 $\gg N$。把任一碰撞发生时这笔计数改为零，第三步说明期望只损失 $o(N)$。于是有一个 $C$ 给出 $\gg N$ 个这样的位置且无碰撞，事实上这种 $C$ 占正比例。每个成功位置选一个 $p$ 后，所有 $q_p$ 互异且都整除 (11)。从而

$$
        \log_2\pi\gg N\log_2 X\gg Nsk .
$$

代入 $N=k^{s-1}$ 或 $k^s$ 即得 (1)。

## 7. 范围与出处

这里计数的是固定进制中某个取值输出的**指数**，不把进制作为自由变量，也不把指数作为可供线性约束读取的对象变量。[GHW] 讨论存在 Büchi 算术的可满足性；[KMS] 的参数问题记录哪些进制使句子成立。[Haase] 的单自由变量存在 Presburger 算术给出另一种双指数周期机制，但未知指数在本文只能通过幂进入线性系统。这里的接触约束、短区间的最小周期检验以及一次平移的稀疏模数构造都在文中给出证明。定理 2 是底 2 的下界，不据此给出随进制一致的高维下界。未主张优先权、外部评议或全篇形式化。

* [MV] H. L. Montgomery, R. C. Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)，Mathematika 20 (1973), 119–134，定理 2、(1.10)。
* [GHW] F. Guépin, C. Haase, J. Worrell, [On the Existential Theories of Büchi Arithmetic and Linear p-adic Fields](https://discovery.ucl.ac.uk/id/eprint/10089190/1/Haase_ghw-19%20%28002%29.pdf#page=3)，命题 5、引理 6。
* [KMS] J. Kaszycki, A. Mansutti, M. Starchak, [Parametric Recognizability over the Integers](https://arxiv.org/pdf/2611.41371#page=5)，参数进制问题与[具体语言](https://arxiv.org/pdf/2611.41371#page=17)。
* [Haase] C. Haase, [Subclasses of Presburger Arithmetic and the Weak EXP Hierarchy](https://arxiv.org/pdf/1401.5266#page=2)，定理 2 与[命题 9](https://arxiv.org/pdf/1401.5266#page=8)。
