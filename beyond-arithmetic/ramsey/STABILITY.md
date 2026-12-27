# 均匀辛配对着色的最优稳定性尺度

沿用[完整分类](CLASSIFICATION.md)的模型。取 $k\ge5,d\ge1$，或 $k=4,d\ge4$。设 $p_*$ 是单色团概率的最小值，$e$ 是与最近椭圆规则（允许整体反转）的单点错配概率。记 $s=2^d$，$N=s^2$，令
$$
 \mu=\min(1,2^k/s),\qquad u=\min(1,ke).
$$

**定理（工作稿）。** 存在与 $k,d,e$ 无关的绝对常数 $c>0$，使每个 $e\in[0,1/2]$ 都满足
$$
 \boxed{\displaystyle
 c\mu u\le \min_{\text{错配概率为 }e}
 \left(\frac{p_M(k)}{p_*}-1\right)\le 5000\mu u.}\tag{1}
$$
上界由给椭圆规则的每个位再独立地以概率 $e$ 翻转达到该量级。对 $k\ge80,d\ge8$，下界可用 $c=1/3000000$。所有参数的共同下界常数在最后一步用到有限维紧性，未数值优化。

当 $e\ll1/k$ 时损失与错配率成正比，达到 $1/k$ 的量级后，最小损失与一般距离下同阶。另一个变化发生在 $d$ 越过 $k$ 时，此后半维数每增加一，损失尺度减半。结论只约束给定错配率下的最小损失。

## 1　统一归一化与固定的误差模式

记 $K=\binom k2$，$R=2^Kp_R$，$P=2^Kp_B$，星号表示椭圆值。按 [COUPLING §1](COUPLING.md)，置
$$
 C=2^{K-(d+1)(k-1)}\prod_{i=1}^d(2^i+1),\quad
 g_j=\prod_{i=1}^{d-j}(2^i+1)^{-1},\quad l=\min(k-1,d),\quad W=Cg_l .
$$
$W\ge1$。确实，$k\le d$ 时 $W=\prod_{i=d-k+2}^d(1+2^{-i})$，$k>d$ 时 $W=2^{\binom{k-d-1}2}\prod_{i=1}^d(1+2^{-i})$。

先固定误差向量 $\epsilon\in\mathbb F_2^k$，令 $S_i=Q(X_i)+\epsilon_i$，其中 $Q$ 为椭圆型。全红、全蓝的归一化概率记为 $R_\epsilon,P_\epsilon$。令 $r$ 为 $k-2$ 个均匀独立的 $\mathbb F_2^{d-1}$ 向量之秩。若 $\epsilon$ 非恒定，则
$$
 R_\epsilon=C\mathbb E g_{r+1},\qquad
 D_R:=R_\epsilon-R_*
 =C\mathbb E\big[2^{r-d+1}(g_{r+1}-g_r)\big]\le W\mu .\tag{2}
$$
的确，在拉格朗日陪集内调整后的椭圆符号是一个非平凡仿射字符。固定共同符号，依误差把样本分配到其两个平行超平面。在各自的超平面内均匀抽点，每块取一个锚点，两锚点间的差贡献一个独立方向，其余差向量独立均匀。若所有误差相同，则所有点取自同一个超平面，仿射秩只需在 $r$ 上再试加一个均匀向量。每个共同符号的质量不变，由 [SPAN §1–2](SPAN.md) 的计数即得 (2)。同一论证给出
$$
 W/12\le R_*\le W ,
$$
因为前 $\min(k-1,d-1)$ 个差向量独立的概率至少为 $\prod_{j=1}^{d-1}(1-2^{-j})\ge1/4$，且 $g_{\min(k-1,d-1)}\ge g_l/3$。

蓝团所需差向量 $Y_i=X_i-X_1$ 相互配对为一，型值为 $Q(Y_i)=1+\epsilon_i+\epsilon_1$。按 [COUPLING §3.1](COUPLING.md) 只计可继续延拓的前缀。给定 $j$ 点前缀后，候选仿射空间上二次型符号均值绝对值至多 $\sigma_j=2^{\lfloor j/2\rfloor}/s$，由该文 §3.2 的平方求和得到。若还要继续延拓，奇数 $j$ 时至多多删一个点。故每个归一化延拓因子介于 $1-\sigma_j-2\sigma_j^2$ 与 $1+\sigma_j$ 之间。$k\ge2d+3$ 时蓝团不可能，其余情形 $\sum_{j<k}\sigma_j\le4$，所以
$$
 0\le P_\epsilon\le \exp(4)<55,\qquad W/12\le R_*+P_*\le56W .
$$
当 $d\ge k$ 时，$\sum_{j<k}\sigma_j\le4\cdot 2^{\lfloor(k-1)/2\rfloor}/s\le \mu$，且 $\sigma_j\le1/2$，故 $1-2\mu\le P_\epsilon\le \exp(\mu)\le1+2\mu$。总之 $|P_\epsilon-P_*|\le55\mu$。

给位加独立噪声后条件符号为 $(1-2e)(-1)^Q$，最大绝对椭圆相关恰为 $1-2e$。非常量误差模式的概率为 $1-(1-e)^k-e^k\le u$，由以上各界得 (1) 上界。

## 2　陪集内的定量缺口

以下先设 $k\ge80$。取均匀拉格朗日子空间 $U$ 与均匀陪集 $A=v+U$。记 $z(x)=\mathbb E[(-1)^S\mid X=x]$，令 $c_\xi$ 为 $\chi_v z$ 在 $A$ 上的归一化 Fourier 系数，$\chi_v(x)=(-1)^{B(v,x)}$。写
$$
 b=|c_0|,\quad L=1-\max_{\xi\ne0}|c_\xi|,\qquad \Psi(b)=(1+b)^k-1-kb .
$$
因为调整后的两种位概率非负，有 $b\le L$。按 [SPAN (2)](SPAN.md) 记 $T_A$ 为陪集对红团的贡献，即 $R=\mathbb E T_A$。我们证明
$$
 T_A-R_*\ge W\left(\frac{\Psi(b)}{60}+
             \frac{\mu}{1200}\min(kL,1)\right).\tag{3}
$$

先用 [COUPLING §1.1](COUPLING.md) 的比较链，写 $x=1\pm b$ 为两种位的两倍质量。首次到达 $a=\min(k-1,d-1)$ 且此前未停留的尾概率，给出至少 $C(g_a-g_{a-1})\Psi(b)/8\ge W\Psi(b)/30$ 的凸性余量。若 $a=0$，直接用常数项 $Cg_0$ 乘两种 $x^k$ 的平均，仍有此界。下述两项估计都能与这份余量相加。

**当 $k\le2d$。** 取 $x=1+b$，保留前 $l$ 个点仿射无关时第 $l+1$ 步的额外上升概率。只取大小为奇数 $h$，$l/4\le h<l$ 的子集。这样的子集至少有 $2^{l-2}$ 个，因为 $l\ge40$，均匀随机子集大小小于 $l/4$ 的概率由方差估计至多为 $4/l$。按 [COUPLING §1.2–1.3](COUPLING.md)，每个这样的子集贡献至少
$$
 \frac{C(g_l-g_{l-1})}{8s}\,
 x^{l-h}\left[x^{h-1}(1-b^2)-\sum_{\xi\ne0}c_\xi^{h+1}\right].
$$
这里加权独立因子统一取 $1/4$，余下 $k-1-l$ 步的比较链期望差已计入。用 Parseval，方括号至少为 $(1-b^2)[1-(1-L)^{h-1}]$。因 $h-1\ge k/10$，后一个方括号至少为 $\min(kL,1)/11$。再用 $C(g_l-g_{l-1})\ge2W/3$ 及 $2^l/s\ge\mu/2$，合计至少为 $W\mu(1-b^2)\min(kL,1)/1056$。从凸性余量中支付 $b^2$ 的损失即得 (3)。

**当 $k>2d$。** 这里 $\mu=1$。保留 $g_d-g_{d-1}$ 的满秩尾项，它在椭圆规则处为零。取 $x=1+b$，前 $d$ 个点仿射无关的概率至少为 $1/4$。给定所得超平面，下一点仍落在其中的概率至多为
$$
 \frac{x+1-L}{2x}=\frac{1-(L-b)/2}{x},
$$
因为超平面质量只涉及一个非零频率。令 $m=k-d$。乘回 $x^k$ 后，满秩尾项的贡献至少为
$$
 \frac W{12}\left[x^m-(1-(L-b)/2)^m\right]\ge
 \frac W{60}\min(kL,1).
$$
最后一步用 $x^m-1\ge kb/2$ 和 $1-(1-(L-b)/2)^m\ge\min(k(L-b),1)/5$。这也证明了 (3)。

## 3　从陪集内恢复全局距离

先取 $d\ge8$。在所有 $\pm\chi_w$、$\pm(-1)^Q\chi_w$ 中选与 $z$ 相关最大的 $p$，记 $\ell=\mathbb E pz,\ \delta=1-\ell$，尽可能选椭圆规则。若 $\delta\ge1/10$，由 [COUPLING (2)](COUPLING.md) 的两项分段估计（在 $2/5$ 分开），
$$
 4\mathbb E L\ge\mathbb E(1-\sum_\xi c_\xi^4)\ge1/5 .
$$
下面取 $\delta<1/10$。写 $v_0=1-pz$，$a_A=\mathbb E_A v_0$。有 $\mathbb E a_A=\delta$，$\mathbb E a_A^2\le\delta^2+2\delta/s$。当 $a_A\le1/2$ 时，调整后的 $p$ 给出一个绝对值 $1-a_A$ 的系数，其余系数至多为 $a_A$，故 $L\ge a_A$。于是 $\mathbb E[a_A\mathbf1_{a_A\le1/2}]\ge\delta-2\mathbb E a_A^2\ge 3\delta/4$。Cauchy 不等式给出（$\delta>0$）
$$
 \mathbb E\min(kL,1)\ge
 \frac{\delta^2/2}{\delta/k+\mathbb E a_A^2}.\tag{4}
$$

若 $p$ 是椭圆规则，$\delta=2e$，可用一个对极稀疏误差也有效的二阶矩关系
$$
 \mathbb E a_A^2\le\mathbb E b^2+2\delta^2.\tag{5}
$$
事实上调整后的 $p$ 在每个 $A$ 上均值为零，故 $b=|\mathbb E_{x\in A}\chi_v(x)p(x)v_0(x)|$。对同一陪集内两次独立抽样，点相同的概率是 $1/s$，其余为全空间均匀不同点对。设 $p=\pm q'$，$q'$ 为相应二次型符号。调整后符号在两点的乘积为 $q'(x+y)$，故
$$
 \mathbb E b^2=\frac{\mathbb E v_0^2+s\,\mathbb E_{x,y}v_0(x)v_0(y)q'(x+y)}{s+1},
 \qquad
 \mathbb E a_A^2=\frac{\mathbb E v_0^2+s\delta^2}{s+1},
$$
其中右边 $x,y$ 在全空间独立均匀。由 $v_0\ge0$ 即得 (5)。若 $\mathbb E b^2>\delta/k+\delta^2$，则 $\mathbb E\Psi(b)\ge k\delta/3$。否则 (4) 给出 $\mathbb E\min(kL,1)\ge\min(k\delta,1)/10$。

若 $p$ 不是椭圆规则且 $\delta\ge\max(1/k,1/s)$，由 (4) 得 $\mathbb E\min(kL,1)\ge1/8$。余下情形用 [COUPLING (4)](COUPLING.md)。置 $j=\min(k,s)\ge80$，有
$$
 \mathbb E\Psi(b)\ge\frac{(2-3/j)^j-1-j}{s}\ge \frac{2^j}{6s}\ge\mu/6 .
$$
这里先将 $\Psi$ 中的指数及线性项系数一并减小至 $j$，再用 $(1-3/(2j))^j$ 随 $j$ 递增。

合并以上情形得 $R-R_*\ge W\mu u/24000$。若 $k-d\le k/5$，由 [COUPLING §4.2](COUPLING.md)，
$$
 P_*-P\le40\cdot 2^{\lfloor(k-2)/2\rfloor-d}u
 \le 40\cdot2^{-3k/10-1}\mu u < W\mu u/100000 .
$$
若 $k-d>k/5$，有 $W\ge2^{120}$，用 $P_*-P\le P_*u\le55u$ 即可。除以 $R_*+P_*\le56W$ 得到所称显式常数。

若 $d<8$，$k\ge80$ 时蓝团已消失。固定 $d$，所有陪集数量有限。若 $\mathbb E L=0$，调整后的规则在每个陪集上都是非平凡仿射字符，故红团计数与椭圆规则相同，由 [NOTE §3.4](NOTE.md) 知 $e=0$。在 $e\le1/(4s)$ 时，改取最近椭圆规则作 $p$，则 $a_A\le 2se\le1/2$，因而 $L=a_A$ 且 $\mathbb E L=2e$。故 $\mathbb E\min(kL,1)\ge\min(2ke,1/s)$。在 $e\ge1/(4s)$ 上由紧性 $\mathbb E L$ 有严格正的下界。对七个维数取最小常数，由 (3) 即得。

## 4　有界团阶与一阶变分

对 $10\le k<80,\ d\ge k+10$，直接用 [PIVOTS](PIVOTS.md)。对 $4\le k\le9,\ d\ge k+40$，用 [UNIFORM §1–3](UNIFORM.md) 的图展开。令 $u'=\min(1,2ke)$。在 $2^{K-1}(p_M-p_*)$ 中，一个完全四图贡献至少 $(1-(1-2e)^2)/s\ge u'/(ks)$，其余完全图的贡献非负。其余依赖规则的图若最大割秩至少二，则各自损失至多 $2u'/s^2$，若最大割秩为一则只剩偶数条边的星形，中心为偶度，消去中心给出所有叶标签和为零的约束，故同样有此界。这些图至多 $2^{36}$ 个，合计损失小于 $u'/(2ks)$。两种高维下界均结合 $W\le\prod_{i\ge1}(1+2^{-i})\le\exp(1)$ 即得 (1)。

只剩 4015 组参数。为证明紧性给出的是线性而非更弱的界，固定一组 $(k,d)$，在任一椭圆规则附近写错配概率函数 $f(x)$，$\mathbb E f=e$。对 $e\to0$ 展开，得
$$
 R+P-R_*-P_*=ke(D_R+P_1-P_*)+O_{k,d}(e^2).\tag{6}
$$
$P_1$ 是只翻第一个位置的归一化蓝团概率。一次项只与 $e$ 有关，因为全部标签同时平移不改变椭圆边色或固定误差模式的边色，故固定任一点标签后事件概率仍相同。高次项含至少两个不同位置的 $f(X_i)$，由独立性其贡献为 $O_{k,d}(e^2)$，对所有错配函数一致。

为精确计算 $P_1$，在 [SECOND §4](SECOND.md) 的蓝团差向量计数中将型值全部改为零，配对仍为一。因此 $2m$ 个向量张成空间上的型只取决于坐标重量 $j$，为 $\binom j2$ 模二。对应的符号和为 $2^m\varepsilon_m$，其中 $\varepsilon_m$ 按 $1,1,-1,-1$ 循环，由 $(1+\mathrm i)^{2m}$ 的实部加虚部得到。旧向量之和的型值为 $m\bmod2$。所以该文逐对递推只需代入新的 $\varepsilon_m$ 和 $b=m\bmod2$。若最后再加第 $2d+1$ 个差向量，必须是原有向量之和，故恰在 $d$ 为偶数时可以加入。红团使用 (2)。

[整数复算](stability_check.py)对所有剩余参数验证
$$
 D_R+P_1-P_*\ \ge\ \frac{\mu}{20}(R_*+P_*).
$$
因此每组在 $e=0$ 的邻域有正的线性下界。去掉该邻域后由[完整分类](CLASSIFICATION.md)的取等条件和参数立方体的紧性，比值 $(p_M/p_*-1)/(\mu u)$ 有正的最小值。最后对有限组取最小常数，完成证明。复算只用于一阶项，不替代前稿的分类证明。
