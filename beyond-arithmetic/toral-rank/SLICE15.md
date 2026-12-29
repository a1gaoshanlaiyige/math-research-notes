# 不要求分块的第四列估计与对数多个方向

沿用[中央区间稿](BALANCE.md)的主环面丛 $T^u\to X\to B$、十维有理 Poincaré 对偶与 $H^1(B;\mathbb Q)=0$ 假设。令
$$
 W=H^2(B;\mathbb C),\quad n=\dim W,\quad m=b_3(B),\quad\ell=b_4(B),\quad
 s=b_5(B),\quad A_0=\ell-n-m+s/2.
$$
考虑杯积 $\mu:W\otimes H^4(B;\mathbb C)\to H^6(B;\mathbb C)$。对 $P\subset W$，$v(P)$ 表示在 $P$ 上的外代数杯积收缩秩除以 $2^{\dim P}$。不限制陈类秩或奇次总维数。

## 1　结论

令 $n\to\infty$，$c\to\infty$，取任意余维为 $c$ 的 $P\subset W$。定义
$$
 \tau=\limsup\frac{(c+1)\sqrt c\,2^c}n,\qquad
 \rho=\limsup v(P)\sqrt{c/n}.
$$
若两者有限，任取固定 $a>0$ 满足 $p=\int_{-a}^a\varphi(t)\,dt>1/2$，其中 $\varphi$ 是标准正态密度。记 $A=a\varphi(a)$，$\sigma=2\varphi(a)-2\varphi(0)(1-p)$。

**定理（工作稿）。** 有
$$
 \boxed{\displaystyle
 \liminf\frac{b(X)}{2^u}\ge
 \frac{24 A-2\sigma\varphi(0)\rho}{p+2A\varphi(0)\tau}.} \tag{1}
$$
这条估计允许 $P$ 上的矩阵及其余方向上的矩阵任意交织。取
$$
 c_*(n)=\left\lfloor\log_2 n-\tfrac32\log_2\log_2 n\right\rfloor .
$$
以下各行条件分别足够。最后两列表示 $\rho=0$ 时的下界，以及能保证下极限严格大于 $1.01$ 的 $\rho$ 上界。

| 余维 | $\tau$ 上界 | $\rho=0$ 时下极限至少 | 可取的 $\rho$ 上界 |
|---|---:|---:|---:|
| $c\to\infty,\ c\le(1-\epsilon)\log_2 n$，固定 $\epsilon>0$ | 0 | 10.285 | 31.33 |
| $c=c_*(n)$ | 1 | 7.664 | 30 |
| $c=c_*(n)+4$ | 16 | 1.589 | 9.99 |

例如对最后一行，若存在 $K\subset H^4(B;\mathbb C)$ 使
$\operatorname{codim}K+\dim\mu(P,K)\le9.99\sqrt{n/c}$，即可取该行的上界。原因是先限制源再对靶取商，两个维数损失之和控制 $v(P)$。

更具体地，若第四列的复切片秩
$$
 \min_{P,K}\big(\operatorname{codim}P+\operatorname{codim}K+\dim\mu(P,K)\big)
 \le c_*(n)+4 ,
$$
则下极限至少为 $1.589$。事实上可以将 $P$ 再缩小到恰有上述余维，此时 $v(P)=O(\log n)$，所以 $\rho=0$。反过来，如果原丛的比值至多 $1.01$，则最终对所有余维 $c_*+4$ 的 $P$ 均有 $v(P)>9.99\sqrt{n/c}$，否则取违反下界的子列即可。

## 2　比较删方向前后的第四列体积

只须研究原丛比值有界的子列，先按[补齐比较](JOINT.md)补齐到 $W$，记 $b=b(X_n)/2^n\le b(X)/2^u$，进一步取 $b\to b_\infty$。记 $b_P$ 为 $P$ 上复 Hirsch 模型的总上同调维数除以 $2^{n-c}$。由[秩分布稿式 (2)、(4)](PROFILE.md)，
$$
 |v(W)-A_0|=O(\sqrt n),\qquad
 A_0\le v(P)+b_P/2 . \tag{2}
$$
具体地，$v(W)=A_0+\nu-f_4-f_5/2$，这里 $\nu\ge0$，且 $\nu=O(\sqrt n)$，故 $A_0\ge-O(\sqrt n)$。在 $P$ 上只用 $\nu(P)\ge0$，不要求 $b_P$ 有界。

按[有限阈值稿式 (4)、(5)](THRESHOLD.md)的逐步删方向证明，
$$
 b_P\le(c+1)2^c b+c(c+3)2^{c-n}.
$$
所用不等式在代入固定上限之前对任意 $c<n$ 都成立。由 $\tau<\infty$ 得 $c=O(\log n)$，故
$$
 A_0=o(n),\qquad
 \limsup\frac{\sqrt c}n v(W)\le b_\infty\tau/2 . \tag{3}
$$

沿用[扰动稿第 3 节](PERTURB15.md)的 $I,p_n,\psi,\Psi,\omega$ 和平均记号 $\langle\cdot\rangle$。令 $V_q$ 为全方向第四列在外次数 $q$ 的出射秩。由[秩分布稿式 (6)](PROFILE.md)取权重 $\psi$，或者在[中央区间稿](BALANCE.md)式 (5) 后保留 $m$ 项，得
$$
 \langle\psi V\rangle\ge n\Delta_2+(m-\ell)\Delta_1-p_n b/2-o(1)
 \ge 12A-pb/2-o(1). \tag{4}
$$
这里 $\Delta_j=-2^{-n}\sum_q\psi(q)C(n,q+j)$，$C(r,i)=\binom ri$，越界取零。用了 $n\Delta_j\to4j^2 A$、$\Delta_1\ge0$ 及 $m-\ell=s/2-n-A_0\ge-n-o(n)$。这个代入避免对可能很大的 $s$ 乘一个未定号误差。

## 3　补空间的秩与其余的秩

任取 $W=B'\oplus P$，写 $r=n-c$。将仅用 $B'$ 方向的杯积收缩张量上 $\Lambda P$，其秩表记为 $T_q$。由[中央区间稿第 3 节](BALANCE.md)的有限消元，
$$
 S_q=V_q-T_q=\sum_{j=0}^c S_q^{(j)},\quad
 0\le S_q^{(j)}\le C(c,j)V_{q-j}(P),\qquad
 S_q^{(j)}/C(r,q-j)\ \text{在分母非零处非减}. \tag{5}
$$
$V_i(P)$ 是仅在 $P$ 上计算的秩。这里用的是消元及沿 $P$ 收缩的封闭性，二者对任意 $c$ 都成立。

先估 $T$。按[分块稿式 (4) 至 (6)](WINDOWBLOCK.md)将 $B'$ 的 $c$ 个方向作为一个块，允许包含零方向，得
$$
 \langle\psi T\rangle\le \mathcal C_{n,c}\, v(B'),\qquad
 \lim_{n\to\infty}\frac n{\sqrt c}\mathcal C_{n,c}=A\sqrt{2/\pi}.
$$
为核对后一极限，置 $M=c+1,N=n+1$。该稿的均值项为 $O(1/n)$，四次以上的协方差余项为 $O(M^{-1/2}(M/N)^2)$。二次项的三个因子依次为
$\mathbb E(F_M P_{M,2})\sim1/\sqrt{\pi M}$、
$\sqrt{M(M-1)/(N(N-1))}\sim M/N$ 和
$\mathbb E(G_NP_{N,2})\to-\sqrt2 A$。
协方差在该稿式 (5) 中带负号，分母趋于 1。由 (5) 此处 $v(B')\le v(W)$，结合 (3) 得
$$
 \limsup\langle\psi T\rangle\le A\varphi(0)b_\infty\tau. \tag{6}
$$

剩余秩表 $S$ 也关于 $(n+1)/2$ 对称。设
$$
 B_{j,q}=C(r,q-j),\qquad
 e_j=\frac{\sum_q\omega(q)\Psi(q)B_{j,q}}{\sum_q\omega(q)B_{j,q}},
 \qquad u_j=2\langle\omega S^{(j)}\rangle.
$$
与中央区间稿第 4 节一样，右半边的反向单调性给出
$$
 \langle\psi S\rangle\le\sum_j u_j(e_j)_+,\qquad
 u_j\le2^{-c} C(c,j)v(P)(1+O((c+1)/\sqrt n)).
$$
事实上右半边相对 $V_i(P)$ 的对称中心只平移了 $O(c+1)$ 步。这些格子各自的归一化质量均为 $O(v(P)/\sqrt n)$，因为 $V_i(P)/C(r,i)$ 非减，且这些格子以右的二项尾质量一致趋于 $1/2$。

## 4　同时估计所有平移

令 $l=c+1$，$d_j=l-2j$，$z_q=(2q-N)/\sqrt N$。对 $0\le j\le c$ 一致地有
$$
 \sqrt n\,e_j=d_j(\sigma+o(1))+o(1). \tag{7}
$$
证明中以 $Q\sim\operatorname{Bin}(N,1/2)$ 为参照。写 $(x)_k=x(x-1)\cdots(x-k+1)$，有
$$
 \frac{2^{-r}B_{j,q}}{2^{-N}C(N,q)}
 =\frac{2^l(q)_j(N-q)_{l-j}}{(N)_l}
 =1-d_j z_q/\sqrt N+O(\log^4 n/n).
$$
最后一式只在 $|z_q|\le\log n$ 使用。它来自把分子各项除以 $N/2$、分母各项除以 $N$，展开 $O(\log n)$ 个因子。单项的一次误差为 $O(\log n/\sqrt n)$，下标平移的一次误差之和为 $O(l^2/n)$，二次以上合计 $O(\log^4 n/n)$。区间外两种二项分布质量均比任何固定负幂小，因平移最多 $O(\log n)$。

由反射对称性，$\mathbb E[2\omega(Q)]=1$，$\mathbb E[2\omega(Q)\Psi(Q)]=\mathbb E\Psi(Q)=-\Delta_1/2=O(1/n)$。由中心极限定理与二阶矩一致有界，
$$
 \mathbb E[2\omega(Q)z_Q\Psi(Q)]
 \ \longrightarrow\ 2\int_0^\infty t(\mathbf1_{\{t\le a\}}-p)\varphi(t)\,dt=-\sigma.
$$
因此将密度比代入 $e_j$，分母按 $2^{1-r}$ 归一化后为 $1+O(l/\sqrt n)$，分子按同一方式归一化后为 $d_j(\sigma+o(1))/\sqrt N+O(\log^4 n/n)$，得到 (7)。

令 $J_c\sim\operatorname{Bin}(c,1/2)$。同样由中心极限定理与二阶矩，
$$
 c^{-1/2}\mathbb E(c+1-2J_c)_+\longrightarrow \varphi(0).
$$
结合第 3 节得 $\limsup\langle\psi S\rangle\le\sigma\varphi(0)\rho$。与 (4)、(6) 合并即得 (1)。下极限采用补齐比较，故这也适用于原丛。表中第三列取 $a=27/40$，第四列取 $a=8/5$。

[有理复算](slice15_check.py)检验密度比、二项平移、正态常数及取整，并在不同余维的矩阵上重测消元。证明中的渐近结论尚待独立审阅。
