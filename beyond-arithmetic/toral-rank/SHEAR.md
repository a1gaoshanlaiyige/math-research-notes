# 奇数阶铅笔的有源反演

沿用 [PENCIL.md](PENCIL.md) 的记号。本页给出其式 (2) 第二行的显式反演。**把 $U_\alpha,U_\beta$ 暂时当作给定量，方程在整个源空间至多有一个解。** 此结论无需剪切不变性或迹条件。反演后仍须检查源项等于解的两个收缩，故这里没有证明原铅笔全阶单射。

## 1　把移位递推拆成一维递推

在双次数 $0\le a\le k-1$ 上，先允许任意右端 $W_j$，考察

$$
\beta\wedge X_j+\alpha\wedge X_{j+1}=W_j,
\qquad 0\le j<k. \tag{1}
$$

在原问题中，$W_j=-(a_j\wedge U_\beta+a_{j+1}\wedge U_\alpha)/2$。按 [PENCIL.md 第 4 节](PENCIL.md) 作多项式表示。取 $2a+1$ 个代数独立的变量组成集合 $S$，记

$$
f_j(T)=\frac{X_j(T;S\setminus T)}{\Delta(T,S\setminus T)},\quad |T|=a,
\qquad
w_j(H)=\frac{W_j(H;S\setminus H)}{\Delta(H,S\setminus H)},\quad |H|=a+1 .
$$

这里允许有理函数。两组内分别交替，故比值与组内排序无关。用 $E$ 表示把下标 $j$ 换成 $j+1$ 的移位，只在所需项均已定义时使用。则 (1) 变为

$$
\sum_{t\in H}(E+t) f_j(H\setminus\{t\})=w_j(H).
\tag{2}
$$

事实上，左乘 $b_i$ 先越过 $a$ 个 $A^*$ 因子，再在第二组最前面插入求值。若 $t$ 是 $H$ 中的第 $l$ 项，外乘 $a_i$ 的展开给出 $(-1)^{l-1}$，Vandermonde 重排给出 $(-1)^{a+1-l}$，三者相乘恰为正号。

令 $I_{H,T}=\mathbf1_{T\subset H}$，$Q_R(u)=\prod_{s\in R}(u+s)$。在 (2) 的第 $H$ 行施加 $Q_{S\setminus H}(E)$，每个非零项的乘子就变成只依赖列的 $Q_{S\setminus T}(E)$。故

$$
Q_{S\setminus T}(E)f_j(T)=
d_j(T):=\sum_H C_{T,H}Q_{S\setminus H}(E)w_j(H),
\qquad 0\le j<k-a, \tag{3}
$$

其中 $C=I^{-1}$ 有显式公式

$$
C_{T,H}=\frac{(-1)^l}{(a+1)\binom al},\qquad l=|T\setminus H|.
$$

确实，计算 $(CI)_{T,T'}$，若 $|T\setminus T'|=b$，则在 $H\supset T'$ 的 $a+1$ 种选择中，有 $b$ 种使 $l=b-1$，其余使 $l=b$。当 $b>0$ 两项抵消，当 $b=0$ 总和为一。

## 2　从两端的次数界恢复解

固定 $T$，置 $Z=S\setminus T$，$m=k-a$。对每个 $z\in Z$，设

$$
P_T(z)=\prod_{t\in T}(z-t),\quad
g_j(z)=P_T(z)Q_{Z\setminus\{z\}}(E)f_j(T),\quad 0\le j\le m.
$$

把 $S$ 中除 $z$ 外的变量视为系数。对任何合法输入，$g_j(z)$ 都是次数小于 $m$ 的多项式。因为 $X_i$ 在第二组交替，已含 $\Delta(Z)$，剩下与 $z$ 有关的分母恰由 $P_T(z)$ 消去。分子原来关于 $z$ 的次数至多 $k-1$，除去 $\Delta(Z)$ 后至多 $k-1-a=m-1$。这里完全没有用跨组整除性。

由 (3) 得

$$
g_{j+1}(z)+z g_j(z)=h_j(z):=P_T(z)d_j(T),\qquad
R(z):=\sum_{j=0}^{m-1}(-z)^{m-1-j}h_j(z)
=g_m(z)-(-z)^m g_0(z).
$$

因两个端点次数均小于 $m$，高低次项没有重叠。若有解，$R$ 必为次数小于 $2m$ 的多项式，且

$$
g_0(z)=(-1)^{m+1}\sum_{i=m}^{2m-1}[z^i]R(z)\,z^{i-m}.
\tag{4}
$$

再用一阶递推恢复全部 $g_j$。令 $z$ 遍历 $Z$，$Q_{Z\setminus\{z\}}(u)$ 在 $u=-z$ 非零，在其余 $-z'$ 为零，故构成次数至多 $a$ 的多项式空间的一组基。插值立得

$$
f_{j+l}(T)=\sum_{z\in Z}
\frac{(-z)^l g_j(z)}
{P_T(z)Q_{Z\setminus\{z\}}(-z)},
\qquad 0\le l\le a,\quad 0\le j\le m .
\tag{5}
$$

这些下标覆盖 $0,\ldots,k$。特别地，$W=0$ 时所有 $g_j$ 和 $X_i$ 都为零。这也给出 [PENCIL.md 第 5 节](PENCIL.md) 中无源递推的另一证明，且不依赖该节的谱计算。若 $a=k$，$X$ 部分本来就是零。

式 (3) 对行施加过移位多项式，因此对随意指定的 $W$，不能仅用 (4)、(5) 就断言有解。须检验恢复结果乘回 Vandermonde 后具有所需交替性与次数界，并代回 (1)。实现时可直接取每个下标的一种分解 $j+l$，以代回检验为准。

## 3　只对两个收缩量列方程

写 $U=(U_\alpha,U_\beta)$，令 $\mathcal U$ 表示 [PENCIL.md 第 3 节](PENCIL.md) 中从 $x$ 取这两个量的线性映射。对给定 $U$，(1) 唯一决定可能的 $X$。另一个方程为

$$
(\beta+s\alpha)\wedge Y(s)=-\tfrac12 b(s)\wedge(U_\beta+sU_\alpha).
$$

当 $a=0$ 时没有 $Y$。当 $a\ge1$ 时，还可用第 1 节的同一个矩阵显式求解。取 $2a-1$ 个独立于 $s$ 的变量组成集合 $R$。对 $|T|=a-1$ 和 $|H|=a$，令

$$
y(T)=\frac{Y(s;T;R\setminus T)}{\Delta(T,R\setminus T)},\qquad
v(H)=\frac{(-1)^{a+1} U(s;H;s,R\setminus H)}
{2\Delta(H,R\setminus H)},\qquad U(s)=U_\beta+sU_\alpha .
$$

这里 $U(s;H;s,R\setminus H)$ 的第二组以 $s$ 开头，插入 $s$ 对应外乘 $b(s)$，越过 $a$ 个 $A^*$ 因子产生 $(-1)^a$。与 (2) 同样展开，得到
$\sum_{t\in H}(s+t)y(H\setminus\{t\})=v(H)$。这次把 $E$ 换成标量 $s$，$a$ 换成 $a-1$，故

$$
y(T)=\frac{\sum_H C_{T,H}\, Q_{R\setminus H}(s)\,v(H)}
{Q_{R\setminus T}(s)},\qquad
C_{T,H}=\frac{(-1)^{|T\setminus H|}}{a\binom{a-1}{|T\setminus H|}} .
$$

因分母在有理函数域中非零，解至多有一个。乘回 Vandermonde 后须检验所得 $Y$ 是多项式，关于 $s$ 的次数小于 $k$，两组内分别交替且单变量次数上界分别为 $k,k-1$。如果满足这些条件，逆矩阵恒等式已保证 $Y$ 方程成立。

还可提前排除一些 $U$。固定 $z\in R\setminus T$，上式分子在 $s=-z$ 必须消失。此时只有 $z\in H$ 的项可能非零，得到必要条件

$$
\sum_{H\ni z}C_{T,H}\,Q_{R\setminus H}(-z)\,v(H)\big|_{s=-z}=0 .
$$

这些条件合起来恰好保证关于 $s$ 的分母消尽，因为分母的各因子互异。分子的 $s$ 次数至多为 $(a-1)+k$，分母次数为 $a$，故消去后 $s$ 的次数界也自动满足。
事实上这也**足以保证整个 $Y$ 方程可解**。把分子乘回 $\Delta(T,R\setminus T)$ 后，各项中的 Vandermonde 之比只是正负号，所得分子是所有变量的多项式。上面的消失条件使它在多项式环中被每个 $s+z$ 整除，故被其乘积整除。对 $r\in R$，若 $r\in H$，对应项关于 $r$ 的次数至多为 $k$。若 $r\notin H$，$U$ 贡献至多 $k-1$ 次，$Q_{R\setminus H}$ 再贡献一次。故除以分母后，第一组变量的次数至多为 $k$，第二组至多为 $k-1$。最后，$y(T)$ 在两组内部对称，因为分子与分母的每个集合求和或乘积均与组内顺序无关。乘回 Vandermonde 给出所需的交替性。这样，检验 $Y$ 的存在性只用上述在 $s=-z$ 的线性条件。

记通过两组代回检验的参数空间为 $\mathcal C$，恢复出的张量为 $T(U)$。所有运算均线性。于是

$$
\ker D\ \cong\ \{U\in\mathcal C:\ \mathcal U(T(U))=U\}.
$$

在此对应下，$Jh$ 的像是 $(-2\alpha\wedge h,-2\beta\wedge h)$，直接用 $\sum_i\gamma(e_i,-)\wedge e^i=-2\gamma$ 即得。因此可直接除去这部分，也可检查 $\tau T(U)=0$。上述单射性还说明，只要 $U$ 是共同剪切不变量，恢复的解也自动是共同剪切不变量，因为变换后解同一组方程。

结合该文第 3、4 节，只须在 $1\le a<k/2$ 检查共同剪切不变的 $U$。这给出一个明确的未知数上界。置 $d=k-2a$，每个 $U_\gamma$ 除去 $\Delta(T,Z)$ 后，在各 $a$ 个变量的两组内分别对称，单变量次数上界分别为 $d+1,d$。用各组非降指数序列计数，两个量共有

$$
2\binom{k-a+1}{a}\binom{k-a}{a}
$$

个参数。还可在开始时就除去剪切不变的 $Jh$ 所给的参数。此时 $h$ 的变量组大小为 $a-1,a+1$，次数上界仍为 $d+1,d$，且 $h\mapsto\alpha\wedge h$ 单射，故剩余参数数目为

$$
2\binom{k-a+1}{a}\binom{k-a}{a}
-\binom{k-a}{a-1}\binom{k-a+1}{a+1}.
$$

这项减法可以在不加迹条件时使用。若选择加迹条件，则保留全部参数。这里的计数仅给出待检查空间的大小，未断言其中任一非零参数通过代回和收缩检验。

把上式对 $1\le a<k/2$ 求和，所得未知数至多为 $2F_{k+2}F_{k+1}$，其中 $F_0=0,F_1=1$ 为 Fibonacci 数列。确实，$\sum_a\binom{k-a}a=F_{k+1}$ 可由 Pascal 公式归纳得到，而各项非负。以 $k=10$ 为例，按上式逐项相加只余 $4559$ 个参数，原商空间维数为 $5\,969\,040$。这是未知数的比较，未估计产生各检验方程的代价。

## 4　复核

运行 `python3 shear_check.py`。脚本在模 $1009$ 下用分组交替且不要求跨组整除的多项式构造 (2) 的非零右端。对每个 $z$，用 $2m$ 个互异值插值 $R$，由 (4)、(5) 恢复原输入。还逐行核对了第 3 节用标量代替移位的反演。该检查只核对反演恒等式，不能代替原铅笔的秩证书。
