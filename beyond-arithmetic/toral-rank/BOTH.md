# 十维主环面丛在奇次上同调占优时的下界

设 $T^r\to X\to B$ 为主丛。底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。写 $b_i$ 为有理 Betti 数，$b$ 为其总和，令

$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),\quad
 h=2m+s,\quad E=2+2n+2\ell.
$$

即 $h,E$ 分别是奇次和偶次总维数。$s$ 为偶数，因中次配对是非退化交替型。下文不要求陈类独立。

第 7 节式 (9) 给出本轮可用的具体范围。

**定理（工作稿）。** 设 $C\ge 10^5$ 是第 1 节的矩阵引理常数。对 $n\ge6$ 有

$$
\boxed{\begin{aligned}
 h\ge 400 C n\quad &\Longrightarrow\quad b(X)/2^r>1+1/(50 C),\\
 0<h\le n/(18 C)\quad &\Longrightarrow\quad b(X)/2^r>1+1/(1000 C),\\
 h=0\quad &\Longrightarrow\quad b(X)/2^r>1+1/(10^6 C).
\end{aligned}}\tag{1}
$$

即使只代入[上一轮的矩阵引理](LINEAR.md) $C=168396360$，第一行也给出此前未覆盖的增长区间。特别地，若 $n\to\infty$，$h/n\to\infty$ 或 $h/n\to0$，则最终都有统一的严格余量。若存在一列独立陈类秩趋于无穷的反例，则 $h$ 必须与 $n$ 同阶。这把[一阶矩估计](ASYMPTOTIC.md)的 $h=o(n\sqrt r)$ 收紧到 $h=O(n)$，这里要求的是反例或足够接近取等的序列。

$0<n\le5$ 的非严格环面秩界已知于本系列[小秩结果](FRONTIER.md)。若 $n=0$，陈类全为挠类，直接按[有限覆盖](JOINT.md)处理。第 6 节说明第一行还可以怎样读成对 $b_3,b_5$ 的同时限制。

## 1　让同一个估计分别作用在第二和第三列

按[补齐陈类的比较](JOINT.md)第 1 节，证明 (1) 时可以先令 $r=n$，所有陈类构成 $W=H^2(B;\mathbb R)$ 的基 $e_i$。暂记 $N=2^n$，$H=H^*(X;\mathbb R)$，$b_X=\dim H/N$，$R=H^*(B;\mathbb R)$，$I_i$ 为对应环面作用的一次收缩。

给定线性映射 $\mu:W\to\operatorname{Hom}(A,D)$，置

$$
 \mathcal M=\sum_i\mu(e_i)\otimes I_i,\qquad
 \rho_P(\mu)=2^{-\dim P}\operatorname{rank}\sum_j\mu(p_j)\otimes\iota_j
$$

其中 $p_j$ 是子空间 $P$ 的基，$\iota_j$ 为 $\Lambda P$ 上的相应收缩。所谓常数 $C$ 指下述结论成立。若存在 $\lambda_1,\ldots,\lambda_6\in W$ 和 $v_1,\ldots,v_k\in A$ 使 $\mu(\lambda_i)v_j$ 全部 $6k$ 个像独立，则

$$
 k\dim H\le C\operatorname{rank}\mathcal M. \tag{2}
$$

如果每个余维 5 的 $P$ 都有 $\rho_P(\mu)\ge L>0$，则可取 $k=\lfloor L/12\rfloor$。这里用到[切空间与共同源向量的选取](LINEAR.md)第 5 节，复述如下。若 $\operatorname{rank}\mu(w)=u<L/2$，秩不超过 $u$ 的子式方程在 $w$ 处的线性化要求 $\mu(v)\ker\mu(w)\subseteq\operatorname{im}\mu(w)$。若这些线性条件至多五个独立，可在解空间内取相对 $W$ 余维 5 的 $P$。按核和像分块，便有 $\rho_P\le2u$，矛盾。因此各低秩层局部包含在余维至少 6 的光滑子流形中。组合系数在 $\mathbb{RP}^5$ 上变化，选取六元组到其给定非零组合是满秩映射，故一般六元组的所有非零组合秩均至少为 $L/2$。

逐次加入源向量。模掉此前 $6(j-1)$ 个像后，每个非零组合仍有秩至少 6。若六列 $\mu(\lambda_i)v$ 对每个 $v$ 均相关，在最大秩点取一个非零列关系，对该点的秩子式条件线性化，就得到该固定组合的整幅像落在维数小于 6 的列空间内，矛盾。这也说明 $L$ 不受 $n$ 的限制，特别是第三列可以取 $L\gg n$。

令 $Y=(X\times X)/T^n_{\rm diag}$。由[交换迹及伴随丛的第二页](MODULES.md)第 1 和 4.2 节，有

$$
 |E-h|\,N\le b(Y)\le(E+h)b(X)-2D_Y ,
$$

其中 $D_Y$ 是 $Y\to B$ 的 $d_2$ 总秩。若 $\mu$ 是 $R^i\to R^{i+2}$ 上的杯积，$i=2$ 或 3，则 $\mathcal M$ 是这个微分的一块。对偶块分别来自第 6 或 5 列，互为带符号转置。因此 $D_Y\ge2\operatorname{rank}\mathcal M$，从而

$$
 \boxed{(E+h)b_X\ge |E-h|+4k b_X/C.}\tag{3}
$$

当 $b_X\le 1+\eta$ 时，可改写为
$$
 4k b_X/C\le 2\min(E,h)+\eta(E+h).
 \tag{4}
$$
使用绝对值的两个符号是本篇的关键。

## 2　删去方向时的四次幂控制

任给陈类子空间 $P\subseteq W$，$p=\dim P\ge1$，设 $H_P$ 是仅保留 $P$ 后实 Hirsch 复形的上同调，$b_P=2^{-p}\dim H_P$。关于实方向模型、对偶和 Gysin 公式见[小切片秩第 1 节](LOWSLICE.md)。若 $e\notin P$，令 $P'=P+\mathbb R e$。有

$$
 b_P\le4 b_{P'}+2^{1-p}. \tag{5}
$$

事实上，在 $H_P$ 上乘 $e$ 是幂零算子，添加这一方向后总上同调维数等于其 Jordan 链条数的两倍。长度为 $j$ 的链只在 $j>4$ 时超出 4，超出部分恰等于乘 $e^4$ 在该链上的秩。

按底次数递减过滤。第零列在 $d_2$ 后仅余单位，第十列仅余顶格，这是陈类独立及对偶的结果。第一、九列均为空。因此除去单位后，所有上同调均有过滤至少为 2。乘 $e^4$ 将过滤提高 8，故这部分的像至多是第十列中的一维，再计入单位至多两维。对 Jordan 链求和即得 (5)。这个证明允许乘法的实际过滤升幅大于 8。

若 $b_X\le 1+10^{-6}$ 且 $P$ 在 $W$ 中余维 5，则迭代 (5) 得

$$
 b_P\le 4^5 b_X+ 2^{1-p}\sum_{j=0}^4 2^j\le 1056 .
 \tag{6}
$$

当 $p\ge6$ 时右端还可换成 1025。此处只使用十维对偶、$H^1(B)=0$ 及独立性。公式 (5) 也适用于未补齐的独立陈类空间中的子空间。

## 3　反例中必须有的第三列微分

对任意上述 $P$，下面的秩和维数都在其谱序列上计算，除以 $2^p$ 归一化。沿用[一阶矩等式 (7) 至 (9)](ASYMPTOTIC.md)，将其中名为 $h$ 的第六页秩记作 $h_6$。特别地，$t,u,v$ 是 $d_2$ 从第 2、3、4 列出发的秩，$x,w$ 是 $d_3$ 从第 2、3 列出发的秩，$y,z$ 是 $d_4$ 从第 2、3 列出发的秩，$g,h_6$ 是 $d_5,d_6$ 从第 2 列出发的秩。$f_i$ 是最终第 $i$ 列维数。记 $F$ 为最终第 2、3、4 列按外次数相加的序列，$A(F)=2^{-p}\sum_j (j-p/2) F_j$。有

$$
\begin{aligned}
 n-1+2^{-p}&=t+x+y+g+h_6+f_2,&
 \ell &=t+v+w+y+f_4,\\
 m&=u+w+z+g+f_3,&
 s/2&=u+x+f_5/2,\\
 2(f_2+f_3+f_4)+f_5&\le b_P,&
 -A(F)&\le p b_P/4,\\
 v/2+2w+3y+4g+\tfrac52 h_6+\tfrac32 z
 &\le t+1-A(F).
\end{aligned}\tag{7}
$$

先对完整的 $W$ 使用 (7)。若 $b_X\le1+10^{-6}$，粗估 $b_X\le2$ 已有 $\ell\le4n+3$，所以 $E\le10n+8\le12n$。

再对余维 5 的每个 $P$ 使用 (7)。由 $x\le n-t$，$w+z+g\le\tfrac23(t+1-A(F))$，得

$$
\begin{aligned}
 h-4u
 &=2(w+z+g+x)+2 f_3+f_5\\
 &\le 2n+\tfrac43(1-A(F))+b_P\\
 &\le 2n+\tfrac43+(p/3+1)b_P \le 540 n .
\end{aligned}\tag{8}
$$

最后用 (6)、$p\le n$、$n\ge6$。这一步没有对 $h$ 的增长率作任何预设。

## 4　奇次占优一侧

反设 $h\ge400 Cn$ 且 $b_X\le1+1/(50C)$。因 $C\ge10^5$，以上对 $b_X$ 的粗上界成立。令 $\mu$ 是 $R^3\to R^5$ 上的杯积。由 (8)，每个余维 5 的 $P$ 都有 $\rho_P(\mu)=u\ge (h-540n)/4$。因此 (2) 可以取

$$
 k=\left\lfloor\frac{h-540n}{48}\right\rfloor,\qquad
 4k\ge\frac{h-548n}{12} .
$$

又 $E\le12n$，由 (3) 得 $b_X\ge(h-E)/(h+E)\ge0.99$。将 (4) 乘 $C/h$，则

$$
 \frac{0.99}{12}\left(1-\frac{548}{400C}\right)
 \le \frac{24}{400}+\frac1{50}\left(1+\frac{12}{400C}\right).
$$

左边大于 $0.082$，右边小于 $0.081$，矛盾。这证明 (1) 第一行。

## 5　奇次稀少一侧

先设 $0<h\le n/(18C)$，反设 $b_X\le1+1/(1000C)$。由 $h\ge2$，得 $n\ge36C\ge3600000$。令 $\mu$ 是 $R^2\to R^4$ 上的杯积。对余维 5 的 $P$ 有 $b_P\le1025$，$n+m+\ell\le6n$。从而 $F_j\le6n\binom pj$ 且 $d=2^{-p}\sum_j F_j\le512.5$。取 $\lambda=\sqrt{8\log(6n)/n}$。当 $d>0$ 时，以 $F_j/(2^p d)$ 为概率权重，对 $\exp(\lambda(p/2-j))$ 用 Jensen 不等式，得到

$$
 -A(F)\le \frac d\lambda(\log(6n)-\log d+n\lambda^2/8)
 \le 514\sqrt{n\log(6n)/2}<0.82n .
$$

这里用 $\cosh(\lambda/2)^p\le\exp(n\lambda^2/8)$、$-d\log d\le1$，以及 $\log(6n)/n$ 在该区间递减，起点处 $\log(6n)<18$。$d=0$ 时同样成立。

(7) 最后一行给出 $h_6\le\tfrac25(t+1-A(F))$ 以及
$$
 3(y+g+h_6)\le t+1-A(F)+h_6/2 .
$$
代入第一行并使用 $x\le s/2$，得
$$
 \tfrac{21}5t\ge 3n-3-\tfrac32 s-3 f_2-\tfrac65(1-A(F))>2n.
$$
最后一步用 $f_2\le512.5$ 及 $s\le n/(18 C)$。所以 $\rho_P(\mu)=t>0.47n$。可取 $k=\lfloor 0.47n/12\rfloor\ge n/26$，且 $b_X\ge(E-h)/(E+h)>0.99$。由 (4)，

$$
 \frac{4\cdot0.99}{26}\le \frac1{9}+\frac{13}{1000},
$$

矛盾。

最后令 $h=0$，反设 $b_X\le1+1/(10^6 C)$。此时 $b_X\ge1$。若 $6\le n<10^5$，[六方向引理第 7 节](SIX.md)给出伴随丛外侧 $0\to2$ 块秩至少为 $b(X)/(6\cdot31752)$。连同对偶块，得 $4/(6\cdot31752)\le12 n/(10^6 C)$，右端至多为 $12/10^6$，矛盾。

若 $n\ge10^5$，仍用第二列。此时可直接用[最大子式比较](MINORS.md)，简述所需常数以便核查。对完整 $W$，上面的 Jensen 估计可把 514 换成 2，得 $-A(F)<0.02n$。因此 $\ell\le3.04n+3$，$E\le9n$。任取余维 5 的 $P$ 及五维补空间 $U$。$U$ 的第二列在外次数 $0,1$ 处至少留下 $n-5,5n-10-\ell$ 维，两格都无更高微分，计入对偶格可得

$$
 \frac{5.92n-36}{32}\le b_U
 \le b_X+8\rho_P(\mu)+16+2b_X\sqrt{n\log(E/b_X)/2}
 \le 18+8\rho_P(\mu)+0.018n .
$$

最后一步只用 $1\le b_X\le1+10^{-6}$ 和 $\log(13\cdot10^5)<15$。故 $\rho_P(\mu)>0.02n$，可取 $k=\lfloor n/600\rfloor\ge n/610$，(4) 迫使 $4/610\le 9/10^6$，矛盾。

## 6　反例序列的形状

若存在独立陈类数 $a\to\infty$ 且 $b(X)\le 2^r$ 的序列，补齐后对每项在 $W$ 上用 (7)。由 (1)，$n/(18C)<h<400 C n$。于是 $n+m+\ell=O(n)$。如第 5 节，$-A(F)\le O(\sqrt{n\log n})$。再用一阶矩对第五、六页的单独估计，可得

$$
 m-\frac s2=w-x+O(\sqrt{n\log n}),\qquad
 -n-O(\sqrt{n\log n})\le m-\frac s2\le n/2+O(\sqrt{n\log n}).
$$

这里 $w\le(t+1-A(F))/2$，$z+g$ 的低阶界使用[一阶矩式 (8)](ASYMPTOTIC.md)，其中 $F_2+F_3$ 满足同样的 Jensen 估计。故当 $h/n$ 很大时，$m$ 和 $s/2$ 必须同时接近 $h/4$，误差量级为 $n$。特别地，结论未排除 $h/n$ 取固定中间值时的反例。

[复算程序](both_check.py)检验 Jordan 链计数、秩消元和各段数值余量。链模型、定量矩阵引理与一般维数的选取论证仍需数学审阅。


## 7　本轮常数的代入

除了第 1 节的通用版本，本节还可把两侧的比例再往中间推。使用[五次式上的选取](ISOTROPIC.md)及[五次幂的端点修正](INDIVIDUAL.md)，得到

$$
\boxed{\begin{aligned}
 n\ge6,\quad h\ge 2\cdot10^6 n &\ \Longrightarrow\ b(X)/2^r>1+10^{-6},\\
 n\ge6,\quad 0<h\le 5\cdot10^{-6} n &\ \Longrightarrow\ b(X)/2^r>1+2\cdot10^{-8},\\
 n\ge6,\quad h=0 &\ \Longrightarrow\ b(X)/2^r>1+10^{-8}.
\end{aligned}}\tag{9}
$$

以下仍按第 1 节先补齐。用到的新估计为
$$
 \frac{\operatorname{rank}\mathcal M}{\dim H}
 \ \ge\ \frac{L-17}{94291},\qquad
 L=\min_{\operatorname{codim} P=5}\rho_P(\mu),
 \tag{10}
$$
其中 $P$ 取复子空间。端点修正要求至少六个独立陈类，这由补齐后 $n\ge6$ 保证。若改取余维至多 5，最小值不变。沿补方向分成两块后，Koszul 矩阵在对角线上复制原矩阵两次，归一化秩随子空间扩大非减。第 2、3 节的证明包括 Gysin 比较、对偶性和各页的收缩都可把底复形扩域到复数再选取 $P$，所用的维数估计不变。计算 (7) 的收缩不等式时给外幂基指定标准 Hermite 内积即可。故在 (4) 中可把左侧换成 $4(L-17)b_X/94291$。

**奇次占优。** 反设 $b_X\le1+10^{-6}$。对完整的 $W$ 用 (7)，
$$
 \ell\le3(n-1+2^{-n})+2+(n+1)b_X/2,\qquad E\le9.2 n .
$$
后一式在 $n=6$ 处只须核对 $1+6/64+7\cdot 10^{-6}<0.2\cdot6$，此后余量增加。此时 $b_X\ge(h-E)/(h+E)>0.99$。对第三列用 (8)，(4) 除以 $h$ 后要求
$$
 \frac{0.99}{94291}\left(1-\frac{552}{2\cdot10^6}\right)
 \le\frac{18.4}{2\cdot10^6}+10^{-6}\left(1+\frac{9.2}{2\cdot10^6}\right).
$$
左边大于 $10.49\cdot10^{-6}$，右边小于 $10.21\cdot10^{-6}$。这里 $540n+4\cdot17\le552n$。

**奇次稀少且非零。** 此时 $n\ge400000$。反设 $b_X\le1+2\cdot10^{-8}$，仍有 $b_X>0.99$。重复第 5 节，对 $P$ 用 $d\le 512.5$。对每个 $d>0$ 单独优化 Jensen 式中的 $\lambda$，得到
$$
 -A(F)\le d\sqrt{n\log(6n/d)/2}
 \le 513\sqrt{n\log(6n/513)/2}<1.67n.
$$
右侧第二步用 $d^2\log(6n/d)$ 在该区间递增，最后一步在起点用 $\log(6n/513)<8.46$，其后 $\log(6n/513)/n$ 递减。$d=0$ 的结论显然。还须把第 5 节的估计稍加收紧。对 $F_2+F_3$ 也有同一个 Jensen 上界，故由[一阶矩式 (8)](ASYMPTOTIC.md) 得 $\tfrac52 h_6\le1+1.67n$，这一步右侧没有 $t$。因此
$$
 3(y+g+h_6)\le t+1-A(F)+h_6/2\le t+\tfrac65(1+1.67n).
$$
于是 $4t\ge3n-3-3s/2-3f_2-\tfrac65(1+1.67n)$。用 $f_2\le512.5$ 及 $s\le5\cdot10^{-6}n$ 得
$$
 L\ge0.247n,\qquad
 \frac{4(0.247-17/400000)\cdot0.99}{94291}
 > 10^{-5}+13\cdot2\cdot10^{-8}.
$$
这与 (4) 矛盾。

**纯偶。** 反设 $b_X\le1+10^{-8}$。若 $n<10^5$，由[端点修正式 (1)](INDIVIDUAL.md)，$0\to2$ 块的联合秩至少为 $b(X)/314$。因此 $4/314\le 12\cdot10^5\cdot10^{-8}$，矛盾。若 $n\ge10^5$，第 5 节最后的最大子式比较只用了 $1\le b_X\le1+10^{-6}$，在复数域给同样的 $L>0.02n$。该比较中采用 Hermite 内积及共轭转置，Cauchy–Binet 的权重仍是绝对值平方。由 $4(0.02-17/10^5)/94291>9\cdot10^{-8}$ 再得矛盾。

数值估计只说明这些区间内有一致的正余量。两条通用证明 (1) 与 (9) 可以分别核查，前者不依赖等方子空间的存在性论证。
