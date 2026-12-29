# 第四列杯积可以分散到多少个方向

沿用[中央区间稿](BALANCE.md)的主环面丛、十维有理对偶与 $H^1(B;\mathbb Q)=0$ 的假设。写 $n=b_2(B),m=b_3(B),\ell=b_4(B)$，取 $W=H^2(B;\mathbb C)$，令 $n\to\infty$。先补齐陈类，记补齐后的总 Betti 数除以 $2^n$ 为 $b$，原丛有 $b(X)/2^u\ge b$。

考虑对称矩阵族
$$
 \mu(w)(x,y)=\int_B wxy,\qquad x,y\in H^4(B;\mathbb C),\quad w\in W.
$$
允许一个固定的系数分解 $H^4(B;\mathbb C)=\bigoplus_j A_j$，使每个 $\mu(w)$ 都在不同块之间为零。第 $j$ 块只用到
$$
 d_j=\dim\operatorname{im}\big(W\longrightarrow\operatorname{Sym}^2 A_j^*\big)
$$
个方向。各块所用方向可以重叠。块数可以增长，也允许只取整个空间这一个块。记 $v_j$ 为该块张量外代数收缩后的秩除以 $2^n$，$v=\sum v_j$。零块的 $v_j=0$，求和时略去。

**定理（工作稿）。** 不限制奇次总维数或原陈类秩。

1. 若每个 $d_j\le10$，则
   $$
    \boxed{\displaystyle \liminf b(X)/2^u\ge 1.261 .} \tag{1}
   $$
   即使各块合起来用到全部 $n$ 个方向也适用。
2. 若 $\ell=o(n)$ 且 $\sum_j v_j\sqrt{d_j}=o(n)$，则
   $$
    \boxed{\displaystyle \liminf b(X)/2^u\ge13.71 .} \tag{2}
   $$
   例如 $\ell=O(n^{2/3})$ 且 $\max_j d_j=o(n^{2/3})$ 即可。
3. 若 $b\le1.01$ 且 $\ell=o(n)$，则
   $$
   \liminf\frac1n\sum_j v_j\sqrt{d_j}>10.54 .
   $$
   若还有 $\max_j d_j=o(n)$，右端可换成 $18.5$。特别地，整个矩阵族只用 $d=o(n)$ 个方向时，在同样反设下必须有 $\ell\sqrt d>18.5 n$（充分大的 $n$）。

## 1　中央区间所要求的秩

令 $a=27/40$，$\varphi$ 为标准正态密度，$p=\int_{-a}^a\varphi(x)\,dx>1/2$，$A=a\varphi(a)$。取[中央区间稿第 2 节](BALANCE.md)的 $\psi=\mathbf1_I-p_n$，$I$ 是 $|2q-n|\le a\sqrt n$ 的整数区间，$p_n$ 是公平二项分布落入 $I$ 的概率。记 $\langle Z\rangle=2^{-n}\sum_q Z_q$，$V_q$ 是第四列在外次数 $q$ 的出射秩。

为证明下极限，只需计算 $b$ 有界的子列。[连续界](LIMIT.md)第 1 节代入任意固定上界仍给出 $E+h=O(n^2)$、$\ell\le3n+o(n)$。同一阶矩不等式给出 $v/2\le n+o(n)$。由中央区间稿式 (5) 后的加权不等式，$c_2=o(n)$ 且 $m-c_3\ge0$，故
$$
 \langle\psi V\rangle\ \ge\
 A(16-4\ell/n)-p b/2-o(1). \tag{3}
$$
这里直接略去 $(m-c_3)\Delta_1$，不需要 $m/n$ 有界。

## 2　一个块的最集中秩表

暂记单块的方向数为 $d\ge1$。先只在去掉零方向后的 $d$ 维空间上计算，记逐次秩为 $r_j$。原来的秩表是 $r$ 与第 $n-d$ 行二项式系数的卷积。坐标可以逐块选择，因为全部秩都是各块之和。写 $M=d+1$，有
$$
 r_j=r_{M-j},\qquad r_j/\binom dj\ \text{随 }j\text{ 非减}\quad(0\le j\le d).
$$
第一式来自对称矩阵的转置与互补外次数，第二式来自核对收缩封闭。于是相对下表的比值从中央往外非减，
$$
 t_j=\min\{\binom dj,\binom d{j-1}\}
     =\tfrac12\binom Mj(1-|2j-M|/M),\qquad 1\le j\le d .
$$

令 $g(j)=\mathbb E\,\psi(j+Y)$，$Y\sim\mathrm{Bin}(n-d,1/2)$。对称的二项分布在中央区间内的质量随偏离中心的距离非增，故 $g$ 关于 $d/2$ 对称，往外非增。这也可由相邻区间作差、只留两个端点得到。对 $j\ge M/2$，$\big(g(j)+g(M-j)\big)/2=(g(j)+g(j-1))/2$ 也非增。由反向单调的加权协方差非正，
$$
 \frac{\sum r_j g(j)}{\sum r_j}\le
 \frac{\sum t_j g(j)}{\sum t_j}=:\mathcal C_{n,d}. \tag{4}
$$
因此 $\langle\psi V\rangle\le\sum_j v_j\mathcal C_{n,d_j}$。式 (4) 只给上界，不要求存在实现此表的特定杯积。

## 3　用对称符号函数计算卷积

取 $N=n+1$ 个独立公平符号，前 $k$ 个之和记为 $S_k$，正号个数为 $J_k$。令
$$
 F_M=|S_M|/M,\quad \alpha_M=\mathbb EF_M,\qquad
 G_N=\tfrac12\big(\psi(J_N)+\psi(J_N-1)\big).
$$
按符号全部反转取平均不会改变 $F_M$，因而
$$
 \mathcal C_{n,d}=\frac{\mathbb E[(1-F_M)G_N]}{1-\alpha_M}
  =\mathbb E G_N-\frac{\operatorname{Cov}(F_M,G_N)}{1-\alpha_M}. \tag{5}
$$
其中 $J_N-J_M$ 即 (4) 的 $Y$。把 $J_N$ 拆成前 $n$ 个正号数加最后一位，得 $\mathbb E G_N=-\Delta_1/2$，故 $n\mathbb E G_N\to-2A$。

对 $k$ 个符号，将所有 $i$ 个不同坐标的乘积相加并除以 $\sqrt{\binom ki}$，记为 $P_{k,i}$。不同坐标集的单项式正交，所以这些函数构成对称函数的标准正交基。由定义，若 $i\le M$，则
$$
 \mathbb E[P_{M,i}P_{N,l}]=
 \mathbf1_{i=l}\sqrt{\binom Mi/\binom Ni}.
$$
$F_M,G_N$ 都是偶函数，协方差只保留偶数 $i\ge2$。令 $B_M=\sqrt{1/M-\alpha_M^2}$。这是 $F_M$ 的标准差，$G_N$ 的标准差至多为 $1/2$。由 Cauchy 不等式及二项式比值随 $i$ 非增，
$$
 |\operatorname{Cov}(F_M,G_N)|\le
 \frac{B_M}2\sqrt{\frac{M(M-1)}{N(N-1)}} . \tag{6}
$$
若扣掉二次项，则余项不超过 $B_M(M/N)^2/2$，因为剩下的最低次数是四。$M<4$ 时余项为零。

二次项本身也可精确计算。写 $\epsilon_M=M\bmod 2$，则
$$
 \begin{aligned}
 P_{M,2}&=\frac{S_M^2-M}{\sqrt{2M(M-1)}},\qquad
 \alpha_M=2^{1-M}\binom{M-1}{\lfloor(M-1)/2\rfloor},\\
 \mathbb E|S_M|^3&=(2M-\epsilon_M)\mathbb E|S_M|,\qquad
 \mathbb E(F_M P_{M,2})=
 \frac{(M-\epsilon_M)\alpha_M}{\sqrt{2M(M-1)}} .
 \end{aligned}
$$
第一绝对矩从 $M$ 到 $M+1$ 增加 $\Pr(S_M=0)$，第三绝对矩增加 $3\mathbb E|S_M|+\Pr(S_M=0)$。从 $M=1$ 归纳即得两式。由中心极限定理，
$$
 \mathbb E(G_N P_{N,2})\ \longrightarrow\
 \int_{-a}^a (z^2-1)\varphi(z)\,dz/\sqrt2=-\sqrt2\,A .
$$
这里可扣去 $G_N$ 中的常数，余下仅在有界的标准化区间内非零，极限端点没有原子。

## 4　常数与推论

固定 $d$ 时代入 (5) 得
$$
 n\mathcal C_{n,d}\longrightarrow A\,\kappa_d,\qquad
 \kappa_d=\frac{(M-\epsilon_M)\alpha_M}{1-\alpha_M}-2 .
$$
$d=1,\ldots,10$ 的最大值是 $\kappa_{10}=630/193-2$（见下方复算）。结合 (3)、(4) 及 $\ell\le3n+o(n),\ v\le2n+o(n)$ 得
$$
 \liminf b\ge \frac{2A}p(4-2\kappa_{10})>1.261 .
$$
在这里可以对块数求和，因为只有有限种 $d$，且 $v/n$ 有界。

对任意 $d$，由 (5)、(6)，
$$
 n\mathcal C_{n,d}\le
 \frac{\sqrt{M(M-1)} B_M}{2(1-\alpha_M)}=O(\sqrt d).
$$
故 (2) 的条件下 $\langle\psi V\rangle\le o(1)$，再用 (3) 即得 $\liminf b\ge32A/p>13.71$。这包含 $\ell=o(\sqrt n)$ 的情形，因为各 $d_j\le n$ 且 $v\le\ell$。

最后设 $b\le1.01$、$\ell=o(n)$。Stirling 公式给出 $\alpha_M\sqrt M\to\sqrt{2/\pi}$。当 $d\to\infty$ 时，上一个上界除以 $\sqrt d$ 趋于 $C=\sqrt{1-2/\pi}/2$。若还有 $d=o(n)$，则二次以上的余项在乘 $n/\sqrt d$ 后为 $O(d/n)$。故在这后一种情形可取更小的 $C=A\sqrt{2/\pi}$ 作为上极限。对每个固定的方向数上限，所涉及块的总贡献为 $O(v/n)=o(1)$。超过上限的块，用上述 $C$ 加任意给定正误差作一致上界，只需先把上限取得够大，再令 $n$ 足够大。由 (3) 得
$$
 \liminf\frac{\sum_j v_j\sqrt{d_j}}n\ge \frac{16A-1.01p/2}{C}.
$$
两种取值分别给出第 3 项。所有下界均先对 $b$ 有界的子列证明，若原丛比值有有界子列，则补齐后也有界。

[复算程序](windowblock_check.py)用有理数比较常数、检验绝对矩递推并核对卷积和二次投影公式。此稿是谱序列方法的工作稿，未外审。

## 5　源和靶可以独立分块，也允许小的秩误差

第一个推广有实际用途。允许对源 $R^4$ 和靶 $R^6$ 分别选基，把 $\mu$ 写成矩形块的直和。每块的方向数取该矩形矩阵族的像维数。块本身无须对称。事实上，在全局 $V_q=V_{n+1-q}$ 的等式中逐块取原表与反射表的平均。反射恰给出转置矩阵族的秩表，因为外幂对偶将收缩转为带符号的收缩。零方向的卷积与反射相容。因此每块可用
$$
 \bar r_j=(r_j+r_{d+1-j})/2 .
$$
平均表既对称又有单调的归一化秩，总质量未变。第 2 至 4 节逐字适用。

更一般地，在同一源和靶上另取有这种分块的线性矩阵族。令 $X_q,Y_q$ 分别为真实矩阵族与比较族在外次数 $q$ 的收缩像，定义
$$
 \delta_n=2^{-n}\sum_q
 \big(\dim(X_q+Y_q)-\dim(X_q\cap Y_q)\big).
$$
这是按层相加的子空间距离。可进一步以
$2^{-n}\sum_q|\dim X_q-\dim Y_q|$ 代替 $\delta_n$，后者只要求各层秩接近。原因是 $|\dim X_q-\dim Y_q|$ 不超过两个方向的商维数之和，且等式 (3) 中的真实秩可以先乘对称化的权重 $\Psi(q)=(\psi(q)+\psi(q-1))/2$，再与比较秩相减。误差至多 $p_n\delta_n$。比较秩用 $\Psi$ 加权正好等于其平均表用 $\psi$ 加权。当 $\delta_n=O(1)$ 时，比较总秩除以 $2^n$ 至多为 $2n+o(n)$。故若比较族每块 $d_j\le10$，
$$
 \boxed{\displaystyle \liminf b(X)/2^u
 \ \ge\ \frac{2A}{p}(4-2\kappa_{10})-2\limsup\delta_n .} \tag{7}
$$
尤其当 $\limsup\delta_n\le1/8$ 时，右端超过 $1.011$。

当矩阵族保持源、靶上的两个有限递增过滤时，可以用伴随分次作为比较族，逐层计算后一种误差。过滤均从零开始，并覆盖所在空间。在固定外次数，记实际矩阵为 $D$，源、靶过滤为 $U_i,V_i$（已张量上相应的外幂），令 $Z_i=\operatorname{im}D\cap V_i$。则
$$
 \operatorname{rank}D-\operatorname{rank}(\operatorname{gr}D)
 =\sum_i\dim\big(Z_i/(Z_{i-1}+D U_i)\big)\ge0.
$$
因为 $Z_i/Z_{i-1}$ 中由本层源产生的像正是 $(Z_{i-1}+DU_i)/Z_{i-1}$。这解释了为何块三角形式本身还不足以使用 (1)，需要控制新产生的秩。

例如取标准两步过滤，矩阵 $\left(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\right)$ 的实际秩为 1，伴随分次的秩为零，第一层恰好多出一个维数。[复算程序](windowblock_check.py)还枚举了 $\mathbb F_2^3$ 的全部子空间对和全部上三角矩阵，检查距离不等式及上述商维数公式。这里只用有限域检查线性代数恒等式。

## 6　允许少数块用到任意多个方向

仍可使用第 5 节的矩形比较族，若直接使用真实分块则令 $\delta_n=0$。给定固定正整数 $k$，记
$$
 \lambda=\min\{3,\limsup\ell/n\},\qquad K_k=\max_{1\le d\le k}\kappa_d,\qquad
 \rho_k=\limsup\frac1n\sum_{d_j>k} v_j\sqrt{d_j},\qquad
 C=\frac{\sqrt{1-2/\pi}}2 .
$$
这里 $v_j$ 在使用比较族时也对比较族计算。若误差及 $\rho_k$ 的上极限有限，则有
$$
 \boxed{\displaystyle
 \liminf\frac{b(X)}{2^u}
 \ge \frac2p\left[A\left(16-\left(4+\frac{2K_k}3\right)\lambda\right)-C\rho_k\right]
       -2\limsup\delta_n .} \tag{8}
$$
例如，取真实分块可得下表。表中超过 $k$ 的块数没有单独上限。

| $k$ | $\lambda$ 上界 | $\rho_k$ 上界 | $b(X)/2^u$ 的下极限严格大于 |
|---:|---:|---:|---:|
| 10 | 3 | $1/5$ | 1.020 |
| 12 | 2.96 | 0 | 1.036 |
| 16 | 2.8 | 0 | 1.058 |
| 30 | 2.45 | 0 | 1.022 |

第一行尤其允许将任意矩阵族作为一个例外块，只要该块的源维数至多为 $(1/5+o(1))\sqrt n$，其余块各用至多 10 个方向。这由 $v_j\le\dim A_j$ 和 $d_j\le n$ 直接得到。若只要求每块源和靶相同且维数至多 4，则 $d_j\le\dim\operatorname{Sym}^2\mathbb C^4=10$，可直接用 (1)。

**证明。** 先说明一个关于方向数的一致估计，
$$
 n\mathcal C_{n,d}\le (C+o(1))\sqrt d\qquad(1\le d\le n).
$$
沿 $d\to\infty$ 的序列，第 4 节已证。沿固定 $d$ 的子列只需 $A\kappa_d\le C\sqrt d$。这里 $A<C$ 且 $\kappa_d\le\sqrt d$。事实上 $\alpha_M\le1/\sqrt M$ 由 Cauchy 不等式给出。若 $M\ge9$，
$$
 \kappa_d\le\frac M{\sqrt M-1}-2=\sqrt M-1+\frac1{\sqrt M-1}
 \le\sqrt{M-1}.
$$
最后一步用 $1/(\sqrt M-1)\le1/2$ 及 $\sqrt M-\sqrt{M-1}\le1/2$。较小的 $M$ 代入第 4 节的公式即可。这两个子列情形证明一致性。

再次限制到 $b$ 有界的子列。在完整方向空间上记第二列的归一化杯积秩为 $t$，则[中央区间稿第 5 节](BALANCE.md)所用的一阶矩及体积关系给出
$$
 v/2\le t+o(n),\qquad t+v\le\ell,\qquad v\le 2\ell/3+o(n).
$$
这里 $v$ 为真实秩。比较族的总秩与它至多相差 $\delta_n=O(1)$。将 (4) 对 $d_j\le k$ 的块求和，用 $K_k\ge0$ 和这个总秩上界。对其余块用刚证的一致估计。计入第 5 节的比较误差，得到
$$
 \langle\psi V\rangle\le
 \frac{2AK_k\ell}{3n}+(C+o(1))\frac1n\sum_{d_j>k}v_j\sqrt{d_j}
 +p_n\delta_n+o(1).
$$
与 (3) 合并即得 (8)。最后一列用[同一程序](windowblock_check.py)的有理区间下界比较，未对中间系数作四舍五入。
