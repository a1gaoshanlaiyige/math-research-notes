# 十维底空间的统一幂次下界

设 $T^r\to X\to B$ 为主丛，$B$ 为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。以下 $b_i$ 为有理 Betti 数，$b$ 为总和，写

$$
 n=b_2(B),\qquad h=2b_3(B)+b_5(B)=\dim H^{\rm odd}(B;\mathbb Q).
$$

**定理（工作稿）。** 置 $t=0.4179$，令

$$
 H(t)=-t\log t-(1-t)\log(1-t),\qquad \beta=\frac{H(t)}{\log 2}.
$$

对任意固定 $0\le\gamma<\beta$，沿 $n\to\infty$ 的任意上述主丛序列，若 $h=O(n^\gamma)$，则

$$
\boxed{\displaystyle n^{1-\gamma}\left(\frac{b(X)}{2^r}-1\right)\longrightarrow+\infty .}
\tag{1}
$$

由[五个投影节点的计算](SHADOWS.md)，$0.9804629<\beta<0.9804630$。因此存在 $n_0$，使 $n\ge n_0$、$h\le n^{0.98}$ 时，

$$
 b(X)>(1+n^{-0.02})2^r .
$$

这里没有对环面维数、陈类的秩、第四次上同调或底空间的形式性另加限制。本条证明没有给出有效的 $n_0$，也没有处理 $\gamma=\beta$。[后续的矩阵代入证明](LINEAR.md)允许 $h$ 随 $n$ 按固定小比例增长，因而也覆盖这里的端点。所有对数均为自然对数。

**为什么指数能超过一半。** 在[早期估计](WEIGHTED.md)里，需要从乘法中挑出多份独立的收缩条件。现在把同一组矩阵放到不同的辅助张量因子上，允许所有副本共用同一批外代数变量。[张量放大引理](TENSOR.md)证明这种复制仍能侦测到大秩。因此只需证明两件事同时发生，即缩放后的乘法保有足够大的总量，而且该总量不能集中在几个陈类方向上。若做不到这两点，就可以删去大部分陈类而只付出很小的维数损失。恰在剩下约 $\log_2 n$ 个方向时，[第四列密度估计](SHADOWS.md)会迫使这个损失很大。

## 1　带两个独立门槛的缩放

设 $T:W\otimes A\to D$ 是有限维实向量空间之间的双线性映射。给定整数 $q\ge1$ 和实数 $M>0$。以下两个结论至少成立一个。

- 存在 $P\subset W,K\subset A$，使
  $$
   \operatorname{codim} P<q,\qquad
   \operatorname{codim} K+\dim T(P\otimes K)<2M.
   \tag{2}
  $$
- 可独立选取三个空间的基，使得对 $W$ 的基 $e_i$ 记 $\mu_i=T(e_i,-)$，有
  $$
  \begin{gathered}
   \sum_i\mu_i^*\mu_i\le I,\qquad \sum_i\mu_i\mu_i^*\le I,\qquad
   \operatorname{tr}(\mu_i^*\mu_j)=\alpha_i\mathbf1_{i=j},\\
   \sigma=\sum_i\alpha_i\ge M,\qquad 0\le\alpha_i\le\sigma/q .
  \end{gathered}\tag{3}
  $$

**证明。** 在 $W^*\otimes A^*\otimes D$ 上使用[加权缩放证明](WEIGHTED.md)第 2 节，权重为 $(w_1,w_2,w_3)=(M/q,1,1)$。该极小化只要求权重为正。具体地，在三个可逆正定对称收缩 $S_i$ 上极小化

$$
 \big\|(\bigotimes_i S_i)T\big\|^2-2\eta\sum_i w_i\log\det S_i .
$$

记 $L_i$ 为 $S_i$ 的特征值小于 1 的谱空间。将变换后的张量除以 $\sqrt\eta$，其三个展开的行 Gram 矩阵 $G_i$ 满足 $G_i\le w_i I$，在 $L_i$ 上取等。三者的迹是同一个数 $\sigma$。所以

$$
 \dim L_1\le q\sigma/M,\qquad \dim L_2,\dim L_3\le\sigma .
$$

只要某个 $\eta>0$ 给出 $\sigma\ge M$，对第一因子正交对角化便得 (3)。特别地，这里对第一因子单独取迹，保留了 $q$ 的系数。

否则沿 $\eta\downarrow0$ 取子列使每个 $L_i$ 维数固定并收敛到 $L_i^\infty$。在 $\bigotimes_i L_i^\perp$ 上，原张量的正交投影与变换后、尚未除以 $\sqrt\eta$ 的投影相同，其范数至多为 $\sqrt{\eta M}$。故原张量在极限的三个正交补上投影为零。取 $P,K$ 分别为 $L_1^\infty,L_2^\infty$ 在原空间中的零化子，则 $T(P\otimes K)\subset L_3^\infty$。维数固定保留了严格不等式，得到 (2)。

## 2　从主丛得到两条相反的秩要求

若 (1) 失败，沿子列有 $b(X)/2^r\le1+C n^{\gamma-1}$，其中 $C>0$ 固定。按[补齐陈类](JOINT.md)第 1 节，换成一个陈类为 $W=H^2(B;\mathbb R)$ 的基的 $T^n$ 主丛，仍满足该上界。用 $X$ 记新总空间，$R=H^*(B;\mathbb R)$，$N=2^n$，$\ell=b_4(B)$，$Y=(X\times X)/T^n_{\rm diag}$。由[一阶矩及交换迹的归约](POWER.md)第 1 节，

$$
 b(B)=O(n),\qquad \ell\le3n+o(n),\qquad b(X)/N=1+o(1),\qquad
 \operatorname{rank}d_2(Y\to B)=O(n^\gamma N).
 \tag{4}
$$

这里的秩指整个第二页微分。特别地，若在外侧底次数 $2\to4$ 上限制源和投影目标，所得矩阵的秩也服从最后一项的上界。

令 $\mathcal I(t)=\log2-H(t)$。选择固定 $c>1/\log2$ 和 $a$ 满足

$$
 \max(\gamma,1/2)<a<1-c\mathcal I(t).
 \tag{5}
$$

存在性由 $1-\mathcal I(t)/\log 2=\beta$ 给出。例如 $\gamma=0.98$ 时，可用 $c=1.444$、$a=0.9803$。令 $q=\lceil c\log n\rceil$，$M=n^a$，对杯积 $W\otimes R^2\to R^4$ 使用第 1 节。若有 (3)，则 $\alpha_i\le\sigma/(c\log n)$、$\sigma\ge n^a$，与 (4) 和[张量放大引理](TENSOR.md)矛盾。因而充分大的项都满足 (2)。

## 3　只保留对数个陈类

由 (2) 取 $P'\subseteq P$，使 $P'$ 在 $W$ 中的余维为 $q$。选补空间 $U$，只保留 $U$ 的基作为陈类。它们可以是实类，取[有限维模型](HIGHSLICE.md)第 2 节给出的 Hirsch 复形，记其总上同调维数除以 $2^q$ 为 $b_U$。

由 $P'K\subseteq PK$，在 $P'$ 的外代数上，第二至第四列的乘法微分秩除以 $2^{n-q}$ 后小于 $2M$。这是因为系数限制到 $K$ 后，像的系数都在 $PK$ 中，其余源的系数维数至多为 $\operatorname{codim}K$。由[删除陈类的极端子式估计](MINORS.md)及 (4)，

$$
 b_U=O\big(1+M+h+\sqrt{n\log n}\big)=O(n^a).
 \tag{6}
$$

另一方面，$q\to\infty$，底空间仍有 $n\ge q,\ell\le3n+o(n),h=o(n)$。因此[中间外次数估计式 (1)](SHADOWS.md)给出

$$
 b_U\gg n q^{-3/2}\exp(-q\mathcal I(t))
 \gg \frac{n^{\,1-c\mathcal I(t)}}{(\log n)^{3/2}} .
 \tag{7}
$$

式 (7) 只用所保留的 $q$ 个方向，不预设 $b_U$ 有界。由 (5)，其下界与 (6) 矛盾。这就证明了 (1)。

**两组可独立复算的参数。** 若只使用[第四列分布第 7 节式 (16)](PROFILE.md)，可把上文的 $t$ 换成 $0.4065$。同一推导给出 $\beta>0.9746$，取 $c=1.444,a=0.9745$ 即覆盖 $\gamma=0.974$。这组参数由[区间算术](power_check.py)验证。

**复核入口。** [五节点的指数区间](shadows_check.py)和[相邻列不等式](profile_check.py)可用有理数复算。[张量算例](tensor_check.py)核查辅助复形中的矩阵恒等式。它们不代替一般情形的证明。
