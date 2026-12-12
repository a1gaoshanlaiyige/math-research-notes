# 十维主环面丛的统一渐近下界

设 $T^r\to X\to B$ 是主丛，$B$ 是连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。用 $b_i$ 表示有理 Betti 数，$b$ 表示总和。写
$$
 n=b_2(B),\qquad h=2b_3(B)+b_5(B)=\dim H^{\rm odd}(B;\mathbb Q).
$$

**定理（工作稿）。** 沿任意 $n\to\infty$ 的此类主丛序列，若 $h=O(n^{0.32})$，则
$$
\boxed{\displaystyle
 n^{0.68}\left(\frac{b(X)}{2^r}-1\right)\longrightarrow+\infty .}
$$
尤其对充分大 $n$，若 $h\le n^{0.32}$，则 $b(X)>(1+n^{-0.68})2^r$。这里不限制 $r$、第四次上同调维数和陈类秩。没有给出有效起始值，因此不能据此填补所有有限秩空档。

一般地，令 $\lambda_*>1$ 为 $2\lambda^5-6\lambda^3+3\lambda^2-2\lambda-1=0$ 的唯一此类根，$t_*=1/(1+\lambda_*)$，记
$$
H(t)=-t\log t-(1-t)\log(1-t),\qquad
\gamma_*=\frac{H(t_*)}{3\log 2}=0.3202596\ldots .
$$
对任意固定 $0\le\gamma<\gamma_*$，若 $h=O(n^\gamma)$，则上式的 $0.68$ 可以换成 $1-\gamma$。所有对数均为自然对数。常数 $\gamma_*$ 是下列参数选择的极限，不主张是最优值或可以取到。

后续的[加权估计](WEIGHTED.md)将指数提高到了 $0.48$。本文保留外代数行列式的独立论证，其第 1 节也供后续使用。

**证明的结构。** 在[补齐陈类](JOINT.md)以后，若总空间的上同调过小，交换迹就限制了每个由杯积选取的收缩矩阵的秩。我们用两种办法制造大秩。乘法的切片秩很大时，用[外代数行列式](DET.md)取得大批独立的同时零化条件。切片秩小时，用[最大秩点](ACTIVE.md)尝试复制同一组收缩。若复制失败，只保留约 $\log_2 n$ 个方向就能保持足够小的归一化总维数。这与[第四列的分布限制](PROFILE.md)冲突。与[幂次初版](ACTIVE.md)相比，删方向的损失改由[极端子式](MINORS.md)控制。本篇第 2 节还给出不经过高阶迹估计的低次列证明。

## 1　允许一个小的正余量

设结论不成立。取子列及常数 $C>0$，使 $b(X)/2^r\le 1+C n^{\gamma-1}$。由[补齐比较](JOINT.md)第 1 节，换到陈类构成 $H^2(B;\mathbb R)$ 的基的主丛后，上界只会保留或改善。以下在新丛上记 $r=n$，$N=2^n$，$b_X=b(X)/N$，$R=H^*(B;\mathbb R)$，$W=R^2$，$m=b_3(B),\ell=b_4(B),s=b_5(B)$。

由[一阶矩手稿](ASYMPTOTIC.md)第 6 节对有界 $b_X$ 的结论，
$$
\ell\le 3n+o(n),\qquad b(B)=O(n).
$$
又 $b(B)\ge 2n+2$，$\chi(B)=b(B)-2h$。在 $Y=(X\times X)/T^n_{\rm diag}\to B$ 上应用[交换迹](MODULES.md)，得到
$$
1-o(1)\le b_X,\qquad
\frac{\operatorname{rank} d_2(Y)}{N}
\le h+\frac{(b_X-1)b(B)}2=O(n^\gamma).
\tag{1}
$$
这里允许 $b_X>1$。以下所有收缩矩阵都从这个微分限制源并投影目标得到，详见[有限维模型](HIGHSLICE.md)第 2、4.2 节。

选 $0<t<t_*$、$c>1/\log 2$ 和 $a>\gamma$，使
$$
\max(3a,1/2)<1-c(\log 2-H(t)).
\tag{2}
$$
这可以做到，因为当 $t$ 从下方趋于 $t_*$、$c$ 从上方趋于 $1/\log 2$ 时，右边趋于 $3\gamma_*$。例如 $\gamma=0.32$ 时可取 $t=0.3838,c=1.444,a=0.3201$。令 $z=(a+\gamma)/2$，于是 $\gamma<z<a$。

记 $d$ 为 $W\otimes R^2\to R^4$ 的实切片秩，即
$$
d=\min_{P,K\subseteq W}
(\operatorname{codim}P+\operatorname{codim}K+\dim PK).
$$

## 2　切片秩至少为 $n^{2a}$

沿用[有限维模型](HIGHSLICE.md)的 $H=H^*(X;\mathbb R)$、底过滤 $\mathcal F$ 以及
$\Delta=\dim(H/\mathcal F^4 H),\ G=\dim(\mathcal F^4H/\mathcal F^6H)$。有 $G\ge b(X)/2-\Delta$。取
$$
 k=\lceil n^z\rceil,\qquad L=\lceil 24\log n\rceil,\qquad b_0=2k^2 L .
$$
因为 $4k^2 L+2kL\le d$ 对充分大 $n$ 成立，按[矩阵选取引理](HIGHSLICE.md)第 1 节可以从乘法中取得 $2kL$ 行、$k$ 列、条目全部线性无关的方向矩阵。相应的收缩矩阵 $\mathcal M:H^k\to H^{2kL}$ 的秩至多为 $O(n^\gamma N)$。由[行列式手稿](DET.md)第 1.1、4 节，每块 $2k$ 行可构造一个 $M_i$，共 $L$ 个。每个算子在各自的自由外代数因子上秩比例至少为 $1/4$。$\ker\mathcal M$ 的每个分量都被这 $L$ 个算子在上同调上消去。

先控制低次数。记 $K_{\rm all}=\bigcap_i\ker [M_i]\subset H$，令 $u_0$ 为它在 $H/\mathcal F^4 H$ 中的像维数。则
$$
u_0\le1+L2^{b_0}+(n+m)N(3/4)^L.
\tag{3}
$$
事实上，对其中的类线性选择闭代表 $x$。因 $M_i x$ 是边界，其第二次分量在零列微分的像 $B_2$ 中，第三次分量为零。按[自由直和项](HIGHSLICE.md)第 3.2 节，至多施加 $L2^{b_0}$ 个标量条件使这些第二次分量落在 $B'_2$ 中。此时 $x$ 的第二、三次分量在自由模 $((R^2\otimes\Lambda W)/B'_2)\oplus(R^3\otimes\Lambda W)$ 中的像属于公共核。各块分别作用在独立因子上，给出 (3) 的末项。底次数零至多另给出单位一维。这些数据若都消失，减去一个零列边界后代表即从第四次开始。

把 $\ker\mathcal M$ 投到 $(H/\mathcal F^4H)^k$，得到 $k\Delta-O(n^\gamma N)\le k u_0$。由于 $b_0=o(n)$ 且 $(3/4)^L\le n^{-6}$，
$$
\Delta/N=O(n^{\gamma-z}+n^{-5}),\qquad L^2\Delta/N=o(1).
$$
再对 $\ker\mathcal M\cap(\mathcal F^4 H)^k$ 用[行列式手稿式 (5)](DET.md)，每个分量在第四、五列的像维数至多为
$$
\binom L2(\Delta+2^{b_0})+L(3/4)^{L-1}(n+m)N+(\ell+s)(3/4)^L N=o(N).
$$
于是 $\operatorname{rank}\mathcal M\ge k(G-o(N))\ge(1/2-o(1))kN$，与 (1) 和 $z>\gamma$ 矛盾。

## 3　切片秩小于 $n^{2a}$

取 $J=\lceil n^z\rceil$，$q=\lceil c\log n\rceil$。按[最大秩点分解](ACTIVE.md)第 2 节，得子空间 $P,K\subset W$、$I\subset R^4$ 和 $J$ 个二次类，使
$$
 PK\subset I,\qquad
 \delta:=\operatorname{codim}K+\dim I\le (1+J)d=O(n^{2a+z}).
$$
若 $\operatorname{codim}P\ge q$，同一分解就在伴随丛中给出 $J$ 份相同的 $q$ 方向联合收缩，秩各为 $\rho=O(n^{\gamma-z}N)$。由[复制收缩的估计](ACTIVE.md)第 3 节，换成这里的 $q$ 有
$$
\begin{aligned}
\Delta&\le \rho+1+q2^q+(n+m)N2^{-q},\\
G-\rho&\le \left(q+\binom q2\right)(\Delta+2^q)+(\ell+s)N2^{-q}.
\end{aligned}
$$
由 $c\log 2>1$，第一式给出 $q^2\Delta/N\to0$。第二式与 $G/N\ge1/2-o(1)$ 矛盾。

故 $\operatorname{codim}P<q$。在 $P$ 中再取 $P'$，使 $\operatorname{codim}_W P'=q$。将 $W$ 分成 $P'\oplus U$。以 $U$ 代替 $W$ 构造 Hirsch 复形，记其总上同调维数除以 $2^q$ 为 $b_U$。这里 $U$ 可为实子空间，下面只使用过滤复形。由于 $P'K\subset I$，$P'$ 上的第二列乘法微分秩除以 $N$ 至多为 $\delta$。由[极端子式估计](MINORS.md)，
$$
 b_U=O\left(1+\delta+h+\sqrt{n\log n}\right)
 =O\left(n^{2a+z}+\sqrt{n\log n}\right).
\tag{4}
$$

另一方面，照[少数方向手稿第 5 节](ACTIVE.md)的两个相邻格检验，将 $1/3$ 换成 $t$，有
$$
 b_U\ \gg_t\ n q^{-3/2}\exp\big[-q(\log 2-H(t))\big].
\tag{5}
$$
具体地，$\ell-n-m+s/2\le 2n+o(n)$ 由完整丛给出，$s=o(n)$。因此[分布手稿第 5.2 节](PROFILE.md)中 $G'(t)/n$ 的下界严格为正，因为 $t<t_*$。固定 $t$ 对应二项质量指数小，前缀条件对充分大 $q$ 均成立。把 $2^{-q}\binom q{\lfloor tq\rfloor}\asymp_t q^{-1/2}\exp[-q(\log2-H(t))]$ 代入该文式 (13)，有界的加法损失被主项吸收。此处不假定 $b_U$ 有界。

(5) 右边至少为常数乘 $n^{1-c(\log2-H(t))}/(\log n)^{3/2}$。由 (2)，这与 (4) 矛盾。两种切片秩分支均已排除，定理得证。

[参数检查](power_check.py) 用有理数验证文中给出的指数选择和根的区间。该计算不验证拓扑模型，也不给出 $n_0$。

