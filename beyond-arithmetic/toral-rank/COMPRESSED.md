# 投掉一个乘法像以后，剩下多少个有效方向？

沿用[跨层密度分层](TRANSFER.md)的十维主丛设定。设底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。记 $a$ 为陈类的有理秩，$b(X)$ 为总有理 Betti 数。

**命题（工作稿）。** 当底空间的奇次总有理 Betti 数为 2 且 $a=70$ 时，主 $T^r$ 丛满足 $b(X)>2^r$。结合[前稿](SYMMETRIC.md)，此奇次维数下 $a\le70$ 均有 $b(X)\ge 2^r$。这仍依赖前稿的拓扑及线性代数引理，未作外部审稿。

以下按[独立化](EIGHT.md)后把 $a$ 改记为 $r$。记 $R=H^*(B;\mathbb R)$，$W\subset R^2$ 为陈类空间，$n=\dim R^2$，$C_j=\binom rj$。前两节不限制奇次维数或独立秩。

## 1　对称映射的压缩上界

设 $M:W\times W\to D$ 为对称双线性映射。取 $y$ 使 $M(y,-)$ 的秩最大，记这个秩为 $c$。令 $\bar M$ 为模掉 $M(y,W)$ 后的映射。若 $c>0$，可把 $y$ 选成同时满足 $M(y,y)\ne0$，因为由极化，这两个非空 Zariski 开集相交。此时
$$
 \ker M(y,-)+\langle y\rangle \subseteq \operatorname{rad}\bar M,
 \qquad b:=\dim(W/\operatorname{rad}\bar M)\le c-1.
$$
确实，对任意 $z$，将矩阵 $M(y,-)$ 化成单位块与零块以后，$M(z,-)$ 的右下块必须为零。这由 $M(y+tz,-)$ 的 $c+1$ 阶子式一次项得到。因而 $M(z,\ker M(y,-))\subseteq M(y,W)$。对称性使这两个因子可以交换。$c=0$ 时取 $b=0$ 即可。

记 $D_j(\bar M)$ 为 $W\otimes\Lambda^jW\to (D/M(y,W))\otimes\Lambda^{j-1}W$ 上相应的 Koszul 收缩。若 $c\le d$ 且 $1\le d\le r$，则
$$
 \boxed{\quad \operatorname{rank}D_j(\bar M)\le
 A_j(r,d-1),\qquad
 A_j(r,u)=\sum_{i=0}^{\min(u,j)}
 \binom{r-u}{j-i}\left(u\binom ui-\binom u{i+1}\right).\quad} \tag{1}
$$
取根基中的一个 $r-u$ 维子空间 $K$，$u=d-1$，分解 $W=U\oplus K$。源系数只需保留 $U$。固定外幂中来自 $K$ 的 $j-i$ 个基向量，剩下的 $U\otimes\Lambda^iU$ 含有从 $\Lambda^{i+1}U$ 交替插入的子空间。这张插入映射再外乘回去等于 $(i+1)I$，故单射。由于 $\bar M$ 对称，这个子空间落在核里。分块相加即为 (1)。每个 $u$ 的上界都可以由 $U$ 上的普通对称乘法 $U\times U\to\operatorname{Sym}^2 U$ 达到。事实上 Koszul 复形在 $U\otimes\Lambda^iU$ 这一项正合，也可用对称多项式的偏导数乘以对应方向的外乘作同伦，其反交换子在此处为 $(i+1)I$。

## 2　与相邻列投影结合

按[第三个乘法元](CONEPAIR.md)的记号，取 $t=1,2$，令 $L_t=\sum_{i=1}^t W y_i$，$y_i\in R^2$ 按逐次最大秩选取，$d_{2,t+1}$ 为下一次最大秩。假设 $d_{2,t+1}\le d$，将第 1 节用于 $M(w,u)=wu\bmod L_t$，两个因子均只取 $W$。此映射的最大单方向秩 $c\le d$。取第 1 节的 $y\in W$，令 $P=L_t+Wy$。无需假定 $y$ 也在整个 $R^2$ 上实现下一次最大秩。由前稿第 1 节，
$$
 \dim P\le p,\qquad
 p=\begin{cases}
 r+d & t=1,\\
 2r-1+(n-r)+d & t=2.
 \end{cases}
$$

记 $T_j$ 为原丛第二页从 $(2,j)$ 出发的微分秩，$z_{j-1}(P)$ 为第四列核在 $P$ 上的归一化维数。把微分的靶系数模掉 $P$，损失不超过 $C_{j-1}z_{j-1}(P)$。再将源系数限制到 $W$，至多损失 $(n-r)C_j$。余下的映射正是 (1) 的算子，由此得到
$$
 \boxed{T_j\le (n-r)C_j+C_{j-1}z_{j-1}(P)+A_j(r,d-1).}\tag{2}
$$
在 $i=j-1\ge1$ 时，$z_i(P)$ 可分别用 $p$、$h_i$ 和[跨层密度分层](TRANSFER.md)第 2 节的每个第一类上界 $a_0p+B$ 代替。最后一组上界的参数取 $e=v=i$ 和任一 $2\le k\le i$ 的入射层。程序同时使用这些线性约束。式 (2) 控制的是投掉额外乘法像以后的全部外次数，适用于 $M$ 的像空间维数就等于 $c$ 的情形。

## 3　十一份整数对偶证书

现在令 $r=70$，奇次总维数为 2。反设 $b(X)\le2^r$。按[跨层密度分层](TRANSFER.md)第 5 节的八步，在这个秩上重新证明
$$
 (d_{2,1},d_{2,2},d_{4,1},d_{6,1},d_{4,2})\ge (24,14,16,13,10).
$$
保留这五项给出的[交换迹约束](PAIRS.md)式 (6)，再做三步。

1. 用 $(t,d)=(1,19)$ 的 (2) 排除 $d_{2,2}\le19$。
2. 将第二个下界提高为 20，加入相应的交换迹约束。再用 $(t,d)=(2,9)$ 的 (2) 排除 $d_{2,3}\le9$。
3. 加入 $d_{2,3}\ge10$ 后，再用一次交换迹约束，得到矛盾。

式 (2) 的外次数取 $2\le j\le38$。交换迹中的下界 10 均用[支撑估计](PAIRS.md)式 (1)，子空间维数取 60，截止外次数 28。其余各项 $u$ 用 $(n+b_3(B))2^{70-u}$ 控制，顶次项向下取整到 $1/50$ 的整数倍。

在仓库根目录运行 `python3 -S beyond-arithmetic/toral-rank/rank_replay.py 70`，只需 Python 标准库。另可运行 `python3 beyond-arithmetic/toral-rank/compressed_check.py` 重新搜寻乘子。复算沿用 [dual_check.py](dual_check.py) 的逐坐标整数下整和非负余项检查。默认接口使用 NumPy、SciPy。本次本地以独立单纯形程序提供浮点候选，最终验算使用相同的整数检查。不同候选只要通过检查，即可证明严格下界。此次共 11 份，最紧一份在最后一步，给出
$$
 \frac{4503773163226821884414751479431168}{3814697265625}>2^{70}.
$$
这个数是反设下的矛盾证书，不表示实际丛具有同样的统一余量。
