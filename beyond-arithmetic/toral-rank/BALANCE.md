# 第五列的中央区间与五块杯积的平方根下界

设 $T^u\to X\to B$ 为主环面丛，底为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。记
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),\quad
 E=2+2n+2\ell,\quad h=2m+s .
$$
按[补齐比较](JOINT.md)补齐到 $W=H^2(B;\mathbb C)$ 的一组基，写 $b=b(X_n)/2^n\le b(X)/2^u$。用[连续渐近稿](LIMIT.md)第 2 节的 $L_3$，即在余维至多三的复子空间上取从第 2 至 6 列发出的五块杯积收缩的归一化总秩的最小值。记第四列单独在 $P\subseteq W$ 上的归一化秩为
$$
 v(P)=2^{-\dim P}\operatorname{rank}
 \big(R^4\otimes\Lambda P\longrightarrow R^6\otimes\Lambda P\big),
 \qquad R=H^*(B;\mathbb C).
$$

**定理（工作稿）。** 设 $n\to\infty$ 且 $b\le1.01$。则最终必有
$$
 \boxed{L_3>14.3\sqrt n.} \tag{1}
$$
若 $\ell=o(n)$，则最终同时有
$$
 \boxed{v(W)>17.9\sqrt n,\qquad
 \min_{\operatorname{codim}P\le3}v(P)>14.3\sqrt n.} \tag{2}
$$
特别地，若 $\limsup\ell/\sqrt n\le17.9$，则对充分大的 $n$ 有 $b(X)>1.01\cdot2^u$，不限制 $h$。这里将证明稍强于 (2) 的下极限，因此允许取等的上极限。更小的第四列还给出
$$
 \boxed{\ell=o(\sqrt n)\quad\Longrightarrow\quad
 \liminf b(X)/2^u\ge13.71.} \tag{2a}
$$

在 $m=0,\ s=2n,\ \ell=o(n)$ 时，连续渐近稿中的 $P_0$ 为零。本稿用第五列对称的两个平移与中央二项式质量之差，在这个范围仍得到非零约束。所得下界为平方根量级，尚未给出 $L_3/(E+h)$ 的统一正常数下界。

## 1　两列偏离常数密度的总量

在完整的 $W$ 上记 $C_q=\binom nq$，$Q=2^n$，$\langle A\rangle=Q^{-1}\sum_q A_q$，$f_i=\langle F_i\rangle$，其中 $F_i(q)$ 为永久格维数。各列在 $0\le q\le n$ 以外补零。沿用[一阶矩稿](ASYMPTOTIC.md)式 (5)、(6) 的微分秩 $T,U,V,X,W',Y,Z,G,H$，其中 $W'$ 表示该稿第三列的第三页出射秩，以免与方向空间混淆。置
$$
 \begin{aligned}
 D_2(q)&=nC_q-T_q-X_q-Y_q=C_{q+1}+G_q+H_q+F_2(q),\\
 D_3(q)&=mC_q-U_q-W'_q=Z_q+G_{n+4-q}+F_3(q).
 \end{aligned} \tag{3}
$$
右边第一行仅在 $0\le q\le n$ 写出。$H,Z$ 分别关于 $(n+5)/2,(n+3)/2$ 对称。由两列通过相应各页的核对单收缩封闭，$D_i(q)/C_q$ 非增。令 $c_i$ 为其在 $\lfloor n/2\rfloor$ 的值，$B_i=D_i-c_i C$。则
$$
 \langle |B_2|+|B_3|\rangle\le f_2+f_3+O(n^{-1/2}). \tag{4}
$$

**证明。** 对每个 $i$，左边相应一项恰为 $D_i$ 在 $q<n/2$ 的质量减去在 $q>n/2$ 的质量。因为中心两侧的误差符号相反且二项式项等量，奇数 $n$ 时也成立。$G$ 及其反射之和、$H,Z$ 都关于 $n/2$ 右边的点对称，故对这个差的贡献非正。$C_{q+1}$ 的贡献至多为两倍中央二项式概率。其余两项用总质量，得到 (4)。

还需要 $c_2=o(n)$ 及 $0\le c_3\le m$。后者直接由定义得到。由[连续渐近稿](LIMIT.md)第 1 节有 $E+h=O(n^2)$。由该节的指数矩估计及[一阶矩稿](ASYMPTOTIC.md)式 (8)，
$$
 \tfrac52\langle H\rangle+4\langle G\rangle+\tfrac32\langle Z\rangle
 \le 1-A(F_2+F_3)=O(\sqrt{n\log n}).
$$
所以由 (3)、(4) 得 $c_2\le\langle D_2\rangle+\langle |B_2|\rangle=o(n)$。

## 2　第二列的杯积秩相消

令 $J_q=X_{q+2}+U_{q+1}$。第五列的等式为
$$
 sC_q=J_q+J_{n-q}+F_5(q).
$$
把第四列的等式写在外次数 $n-q+1$，得到
$$
 \ell C_{q-1}=T_{n-q+2}+V_q+W'_{q+1}+Y_{q+2}+F_4(n-q+1).
$$
用到了 $V_{n-q+1}=V_q$。代入 (3) 得到
$$
 \begin{aligned}
 J_q={}&(n-c_2)C_{q+2}+(m-c_3)C_{q+1}-\ell C_{q-1}\\
 &+V_q+T_{n-q+2}-T_{q+2}+F_4(n-q+1)-B_2(q+2)-B_3(q+1).
 \end{aligned} \tag{5}
$$
这些等式在所有整数 $q$ 上都成立。越界时只有写出的源、靶均存在的箭头才有非零秩。对 $q\mapsto n-q$ 对称的任何权重，两个 $T$ 项的和为零。

固定 $a=7/4$，取 $k=\lceil(n-a\sqrt n)/2\rceil$，令
$$
 I=[k,n-k]\cap\mathbb Z,\quad
 p_n=Q^{-1}\sum_{q\in I}C_q,\quad
 \psi(q)=\mathbf1_I(q)-p_n,\qquad
 \Delta_j=-Q^{-1}\sum_q\psi(q)C_{q+j}.
$$
记 $\varphi(x)=e^{-x^2/2}/\sqrt{2\pi}$，$p=\int_{-a}^a\varphi(x)\,dx$。则 $p_n\to p>1/2$，对每个固定正整数 $j$ 有
$$
 \Delta_{-j}=\Delta_j\ge0,\qquad
 n\Delta_j=\frac nQ\sum_{i=0}^{j-1}(C_{k+i}-C_{k-1-i})
 \ \longrightarrow\ 4j^2a\varphi(a).
$$
实际只在 $n$ 充分大时使用。极限由 Stirling 公式给出的 $C_{k+i}/Q\sim2\varphi(a)/\sqrt n$ 及相邻项比值直接得到。

以 $\psi$ 加权第五列等式并代入 (5)，因 $\|\psi\|_\infty=p_n$，由 (4) 得
$$
 \langle\psi V\rangle\ge
 (n-c_2)\Delta_2+(m-c_3-\ell)\Delta_1
 -p_n(f_2+f_3+f_4+f_5/2)-o(1).
$$
注意 $2(f_2+f_3+f_4)+f_5\le b$。若 $\ell=o(n)$，则
$$
 \boxed{\displaystyle
 \liminf\langle\psi V\rangle\ \ge\
 16a\varphi(a)-1.01\,p/2.} \tag{6}
$$
此处没有估计 $T$ 的分布，$U$ 也已通过第三列等式消去。

## 3　只在补空间上消元

任取 $W=P\oplus B'$，$c=\dim B'\le3$，$r=n-c$。本节对第四列的出射矩阵 $M=M_{B'}+M_P$ 工作，下标表示只在对应方向收缩。$M$ 的源和靶分别为 $R^4,R^6$ 张量上全部外代数。令 $A_q$ 为 $M_{B'}$ 在外次数 $q$ 的秩，置 $S_q=V_q-A_q$。两个秩都关于 $(n+1)/2$ 对称，因为底与外代数分别有完美配对，且杯积在两个四次系数之间对称。

若 $b_j$ 是 $M_{B'}$ 在 $\Lambda^j B'$ 上的秩，则 $A_q=\sum_j b_j\binom r{q-j}$。因此
$$
 |\langle\psi A\rangle|=O(\ell/n). \tag{7}
$$
事实上 $\Pr(\operatorname{Bin}(r,1/2)+j\in I)$ 在 $0\le j\le c$ 上相差 $O(1/n)$。相邻之差是左右两端各一个概率之差，按反射对称后两个下标只差有界步，相邻二项式系数的比值给出所需估计。按 $\operatorname{Bin}(c,1/2)$ 对 $j$ 平均即得 $p_n$，而 $2^{-c}\sum b_j\le\ell$。

**剩余秩的分解。** 有 $S_q=\sum_{j=0}^c S_q^{(j)}$，满足
$$
 \begin{aligned}
 0\le S_q^{(j)}&\le \binom cj V_{q-j}(P),\\
 S_q^{(j)}\big/\binom r{q-j}&\quad\text{在 }j\le q\le r+j\text{ 上非减}.
 \end{aligned} \tag{8}
$$
这里 $V_i(P)$ 是仅在 $\Lambda^i P$ 上的第四列出射秩，故 $\sum_i V_i(P)=2^r v(P)$。

**证明。** 先在 $B'$ 的外幂上逐次取源分裂为 $\ker M_{B'}$ 和补空间，靶分裂为 $\operatorname{im} M_{B'}$ 和补空间，张量上 $\Lambda P$。令 $G$ 是从像回到源补空间的逆，延拓到靶补空间为零。它把 $B'$ 次数升一，故 $1+G M_P$ 可逆。取 $\pi=1-M_{B'}G$。消去源补空间到像的可逆块后，余下的映射为
$$
 N=\pi M_P(1+G M_P)^{-1}\big|_{\ker M_{B'}} .
$$
确实，若 $x\in\ker M_{B'}$，则 $y=(1+G M_P)^{-1}x$ 与 $x$ 的差落在源补空间，且 $GMy=0$。因此 $N$ 的逐次秩就是 $S_q$。

将 $\Lambda B'$ 放在 $\Lambda P$ 的前面。沿 $P$ 的各单收缩与 $G$ 及 $M_P$ 反交换，与 $\pi$ 和 $(1+GM_P)^{-1}$ 交换。按 $B'$ 次数 $j$ 依次加入 $N$ 的源，每步将靶模去此前的像，所得秩增量记为 $S_q^{(j)}$。在每步的源上，$M_Px=0$ 蕴含 $Nx=0$，给出 (8) 第一项。此前的像对沿 $P$ 的单收缩稳定，这一步的核也稳定。在固定 $j$ 的系数空间张量 $\Lambda^{q-j}P$ 上，稳定核的维数除以 $\binom r{q-j}$ 非增，见[混合次数稿](MIXED.md)式 (4) 的证明。这给出第二项。

## 4　中央区间能多容纳多少秩

置
$$
 \Psi(q)=\tfrac12(\psi(q)+\psi(q-1)),\quad
 b_0=(n+1)/2,\qquad
 \omega_q=\mathbf1_{\{q>b_0\}}+\tfrac12\mathbf1_{\{q=b_0\}} .
$$
$\Psi$ 关于 $b_0$ 对称，且在右半边非增。由 $S_q=S_{n+1-q}$，
$$
 \langle\psi S\rangle=\langle\Psi S\rangle
 =\sum_{j=0}^c 2\langle\omega\Psi S^{(j)}\rangle .
$$
对每个 $j$ 写
$$
 u_j=2\langle\omega S^{(j)}\rangle,\qquad
 e_j=\frac{\sum_q\omega_q\Psi(q)\binom r{q-j}}
            {\sum_q\omega_q\binom r{q-j}}.
$$
由 (8) 的单调性，在右半边以 $\omega_q\binom r{q-j}$ 为测度，$\Psi$ 与归一化秩反向单调，协方差非正。所以
$$
 \langle\psi S\rangle\le\sum_{j=0}^c u_j(e_j)_+,\qquad
 0\le u_j\le 2^{-c}\binom cj v(P)(1+O(n^{-1/2})). \tag{9}
$$
第二式由 (8) 第一项及 $V_i(P)$ 关于 $(r+1)/2$ 对称得到。右半边起点相对其中心只偏移有界步，每个中心附近的格子质量均为 $O(v(P)/\sqrt n)$。这是因为 $V_i(P)/\binom ri$ 非减，中心附近每项的归一化秩至多为 $v(P)$ 除以一个趋于 $1/2$ 的右尾概率。

令
$$
 \sigma=2\varphi(a)-2\varphi(0)(1-p)>0 .
$$
则
$$
 \sqrt n\,e_j\ \longrightarrow\ (c+1-2j)\sigma. \tag{10}
$$
下面给出推导，以避免半整数端点带来误差。置 $d=c+1-2j$，$B_q=\binom r{q-j}$，$B'_q=B_{n+1-q}=\binom r{q-j-d}$。由 (7) 中的平移比较，$\sum_q\Psi(q)B_q=O(2^r/n)$，因为在该比较中多移一步仍有同样的误差。由对称性
$$
 2\sum_q\omega_q\Psi(q)B_q
 =\sum_q\Psi(q)B_q+\sum_{q>b_0}\Psi(q)(B_q-B'_q).
$$
对右半边的区间 $b_0<q\le n-k$ 求和，$B_q-B'_q$ 的和只留两端各 $|d|$ 项。乘 $\sqrt n/2^r$ 后，极限为 $2d(\varphi(a)-\varphi(0))$，其中负 $d$ 时两端符号互换。对整个右半边求和，极限为 $-2d\varphi(0)$。在右半边 $\Psi$ 的区间指示只在右端点附近与上述区间相差一步，该处 $|B_q-B'_q|=O(2^r/n)$。扣去 $p_n$ 的贡献再用 $2\sum_q\omega_q B_q\sim 2^r$，即得 (10)。

合并 (7)、(9)、(10)，得到一致估计
$$
 \langle\psi V\rangle\le
 O(\ell/n)+(\sigma M_c+o(1))\,v(P)/\sqrt n,\qquad
 M_c=2^{-c}\sum_{j=0}^c\binom cj(c+1-2j)_+ .
$$
$c=0,1,2,3$ 时 $M_c$ 依次为 $1,1,5/4,5/4$。所以当 $\ell=o(n)$ 时由 (6) 得
$$
 \liminf\frac{v(P)}{\sqrt n}\ \ge\
 \frac{16a\varphi(a)-1.01\,p/2}{\sigma M_c}.
 \tag{11}
$$
这里可沿子列固定 $c$，$P$ 无需处于一般位置。右边在 $c=0$ 时大于 $17.9$，在所有四种余维下均大于 $14.3$。

## 5　五块共用同一方向空间

若 (1) 失败，取一条子列，每次都取使 $L_3$ 最小的 $P$。特别地，在 $P$ 上有 $t(P),v(P)=O(\sqrt n)$。由[连续渐近稿](LIMIT.md)第 1、2 节在余维至多三的模型上的体积与一阶矩估计，
$$
 \ell=t(P)+v(P)+w(P)+y(P)+f_4(P),\qquad
 2w(P)+3y(P)+v(P)/2\le t(P)+o(n),
$$
且 $f_4(P)=O(1)$。故 $\ell=o(n)$，由 (11) 得到矛盾。反过来，$v(W)\le\ell$ 由源维数得到，结合 (11) 的严格常数即得关于原丛的推论。

## 6　第四列比平方根更小时

证明 (2a)。只需考虑 $b$ 有界且收敛的子列，记极限为 $b_\infty$。第 1 节的论证仍成立。事实上，按[四方向稿](FOUR.md)第 5 节未代入常数前的估计，
$$
 \kappa s\le 2n+2+nb/2+(\sqrt n/2+1)b,\qquad
 m\le s/2+\tfrac23(n+1+nb/4)+b/2,
 \qquad \kappa=Q^{-1}\binom n{\lfloor n/2\rfloor}.
$$
因 $\kappa\ge1/(n+1)$，仍有 $E+h=O(n^2)$，故相同的指数矩估计适用。

将第 2、4 节的 $a$ 改为 $27/40$，仍有 $p>1/2$。取 $P=W$，此时 $v(P)\le\ell=o(\sqrt n)$。由 (9)、(10) 得 $\limsup\langle\psi V\rangle\le0$，而 (6) 中 $1.01$ 可换为 $b_\infty$。故
$$
 b_\infty\ge 32a\varphi(a)/p>13.71 .
$$
由补齐比较即得推论。

[标准库复算程序](balance_check.py)以有理区间核对 (11) 与 (2a) 的常数，并检查 (5) 的消元、中央窗平移、(10) 的反射等式及一批对称矩阵上的补空间分解 (8)。后者在有限域上直接消元，作为线性代数推导的有限检验。渐近估计和一般过滤论证仍需独立审阅。
