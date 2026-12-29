# 长度可以增长的联合收缩

沿用[共同核稿](UNIFORM2.md)的十维设定、独立化及记号。$H$ 是独立部分的上同调，$L=\dim H$，$\beta=b(B)2^r/L$。对 $D$ 维的 $A\subset W^*$ 定义
$$
 S_j(A)=\{v\in H:I_{\xi_1}\cdots I_{\xi_j}v=0
                  \text{ 对所有 }\xi_1,\ldots,\xi_j\in A\}.
$$

**定理（工作稿）。** 设 $D\to\infty,\ \log\beta=o(D)$，令
$$
 R=\frac D{\log(\beta D)},\qquad d=\lfloor(\log_2 R)/8\rfloor .
$$
则 $d\to\infty$。对整数 $j\ge1$ 满足 $j^3\log d=o(d)$，有
$$
 \boxed{\displaystyle
 \sup_{\dim A=D}\frac{\dim S_j(A)}L
   =O\left(\sqrt{\frac{j^3\log d}{d}}\right)=o(1).} \tag{1}
$$
特别地，同时要求全部二重或三重收缩消失，仍只能得到可忽略的子空间。$j$ 也可以趋于无穷。该结论控制一组算子的共同核，单个乘积的秩一般至多 $2^{-j}L$。

## 1　保留抽样误差

以下只看充分大的 $D$，取 $u=\log(\beta D)$、$K=\lceil D/2-\sqrt{Du}\rceil$。选取 $A$ 内的 $d$ 个坐标并记其外代数为 $E$，正次理想为 $J$。沿用共同核稿式 (3) 的投影平均。对 $V=H/\mathcal F^4H$ 可使 $z=\dim\ker(J|_V)$ 满足
$$
 z\le\frac{\binom{D-K+2}d}{\binom Dd}\dim V+
      \beta e^{-2u}L .
$$
这里共同核记为 $\ker(J|_V)$。未计格子的活跃外次数至多为 $d<K$，故同一证明允许 $d$ 变化。第一个系数至多是 $(1/2+1/\sqrt R+2/D)^d$，第二个系数至多为 $D^{-2}$。因 $d/\sqrt R\to0$，有
$$
 0\le\delta=2^dz-\dim V=O\left((d/\sqrt R+2^d/D^2)L\right).
$$
于是共同核稿式 (4) 的分解 $H=F\oplus M$ 可以使 $e\le2^d\delta$。其第 3、4 节的分块相似变换和 Laurent 恒等式只用有限阶系数。保留该稿对 $b'\ge2$ 的显式秩上界，有
$$
 \frac{C_d(2e+2)}L=O\big(d^{11} R^{-1/4}\big),\qquad
 C_d=2^d\binom{d(d+4)+5}{5}. \tag{2}
$$
事实上 $4^d\le R^{1/4}$，$R\le D$，且 $1/L\le\beta 2^{-r}$ 指数小。这里允许 $D$ 远小于 $r$。

## 2　根基层的一个延伸

对任意有限维 $E$ 模 $M$，写 $S_j(M)=\{v:J^j v=0\}$，$c_i=\binom di$，$H_i=\sum_{\ell\le i} c_\ell$，$c_\ell$ 在区间外为零。若 $k+j\le d$，则
$$
 \dim(S_j(M)\cap J^kM)\le j\frac{c_k}{H_k}\dim M . \tag{3}
$$
按 $J$ 的幂取伴随分次 $G$，令 $a_i=\dim G_i/c_i$，$i>d$ 时取零。$a_i$ 非增。设 $s_i=\dim(S_j(G)\cap G_i)$。在自由源 $\Lambda^i\mathbb C^d\otimes G_0$ 中取该子空间的原像，乘任意 $j$ 个生成元后均在第 $i+j$ 层的核内。逐步使用[共同核稿第 1 节](UNIFORM2.md)的外乘维数估计，得
$$
 s_i\le c_i(a_i-a_{i+j}).
$$
当 $i+j>d$ 此式自动成立。对 $i\ge k$ 求和，固定 $a_t-a_{t+1}$ 的系数至多为
$\sum_{\max(k,t-j+1)\le i\le t}c_i\le j(c_k/H_k)H_t$，
因为 $c_i/H_i$ 非增。再用 $\sum_t H_t(a_t-a_{t+1})=\dim M$ 及共同核的伴随分次嵌入对应核，得到 (3)。

## 3　统计非线性因子之前的短乘积

记 $B_j=\sum_{i=0}^{j-1}c_i$。在共同核稿式 (5) 限制源到 $S_j(M)$，靶投影到 $M/J^kM$。若 $k+j<d$，则有
$$
 \begin{aligned}
 \dim S_j(M)\le{}&
 \left[j\frac{c_k}{H_k}+
 \frac{d(d+1)}2 B_j
 \left(2^{-\lfloor(d-j)/2\rfloor}+2^{-d}H_{k+j}\right)\right]\dim M\\
 &+C_d(2e+2). \tag{4}
 \end{aligned}
$$

先用 (3) 扣去投影损失，用 (2) 处理总非线性次数至少 2 的项。若全为线性收缩，右侧达到 $j$ 个即消去输入，否则左侧至少有 $k$ 个，投影为零。剩下恰有一个一次修正系数，共有 $d(d+1)/2$ 种。固定该系数后中间矩阵可按共同核稿第 5 节合并。

- 修正在左侧时，右侧至多有 $j-1$ 个收缩，共 $B_j$ 种位置选择。左侧至少有 $d-j$ 个收缩，分成两段。固定一段长度为 $a$ 的乘积秩至多为 $2^{-a}\dim M$，取较长者。
- 修正在右侧时，先作用于输入的至多 $j-1$ 个收缩也只有 $B_j$ 种选择。固定这段有序乘积和修正系数，若左侧少于 $k$ 个，则修正之后右侧至少还要作用 $d-k-j$ 个收缩。所有这类项的和都经由这一步的全体长度 $d-k-j$ 的联合收缩分解。共同核稿式 (2) 给出秩至多 $2^{-d}H_{k+j}\dim M$。后半段不再按子集付费。

这证明 (4)。自由部分上 $\dim S_j(F)=2^{-d}B_j\dim F$，由外单项式直接可见。全部 $D$ 个方向的共同核包含于这 $d$ 个方向的共同核。

## 4　选择长度

取 $t=\sqrt{3d(j+1)\log d}$，$k=\lfloor d/2-t\rfloor-j$。最终 $k>0$，$k+j<d$，且 $B_j\le (d+1)^j$。二项尾界给出
$$
 2^{-d} H_{k+j}\le e^{-2t^2/d}=d^{-6(j+1)}.
$$
因此 (4) 中方括号的第二部分为 $o(d^{-1})$。又 $c_k/H_k=O(t/d)$。具体地，取 $0\le l\le\lfloor d/(16t)\rfloor$。比值 $c_{k-l}/c_k$ 是 $l$ 个相邻比值之积。每项为 $(k-i)/(d-k+i+1)\ge1-O(t/d)$，因为 $j+d/t=O(t)$。故这些乘积均有统一正下界。对 $l$ 求和即得所需估计。于是 $j c_k/H_k=O(\sqrt{j^3\log d/d})$，结合 (2) 得 (1)。

[有限检验](powers14_check.py)枚举小维下闭单项式基，并检查 (3)、(4) 中的组合计数。证明仍依赖共同核稿中的链模型与相似变换。
