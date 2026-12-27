# 蓝团两点延拓的系数改进

沿用 [COUPLING §3](COUPLING.md) 的记号，假设 $P_*>0$ 且 $\sigma_{k-2}\le 1/4$。以下系数用于较小的团阶。

记 $\sigma=\sigma_j$。对奇数 $j$ 保留 $U_j=\sigma-\sigma^2$。对偶数 $j$ 改取
$$
 U_j=\sigma .
$$
仍取 $M_j=U_j-(r_j^2-c_j)$，$B_j=M_j/c_j$。将 (7) 中的 $E_j$ 改成
$$
 E_j=\min\{B_j,(jB_j+W_j/c_j)e\}.
$$
若 $M_j=0$，取 $W_j=0$。其他情形用下表，其中 $g$ 如 [COUPLING (5)](COUPLING.md)，$\tau=\mathbf1_{j+2<k}$。

| 条件 | $W_j$ |
|---|---:|
| $j=2i+1$ | $4(\sigma-g)+8\sigma^2\mathbf1_{i\ {\rm odd}}$ |
| $j\equiv2\pmod4$ | $2\sigma+4\sigma^2\tau$ |
| $j\equiv0\pmod4$ | $8\sigma+8\sigma^2\tau$ |

初值还可改成 $x_2\ge-\min(2,8e)/(s+1)$。事实上 $b_2^*=1+1/s$，$|b_2-1|\le1/s$，而 [COUPLING](COUPLING.md) 对 $b_2^*-b_2$ 的估计为 $8e/s$。

## 偶数前缀的统一上界

令 $p=(v+T_av)/2$、$u=(v-T_av)/2$，其中 $a$ 为旧差向量之和，$T_a$ 为平移 $a$。由 $HT_a=-H$，配对矩阵只作用在反对称部分。又 $0\le v\le2$ 给出 $|u|\le1$ 和 $|u|\le p\le2-|u|$。因此
$$
 G_j(v)\le\sigma\mathbb E u^2+\sigma^2\mathbb E(p^2-u^2)
 \le\mathbb E\big[\sigma u^2+4\sigma^2(1-|u|)\big]\le\sigma.
$$
最后一步对 $|u|$ 的凸函数比较两个端点。这也允许 $\tau=0$。

## 全匹配前缀

记 $D=v-v_*$，$\|D\|_1=\mathbb E_W|D|$。需要证明 $G_j(v)-G_j(v_*)\le W_j\|D\|_1/2$。当 $M_j=0$ 时由统一上界即得。当 $j\equiv0\pmod4$ 时直接照用 [COUPLING (6)](COUPLING.md)，若 $\tau=0$ 则没有平移项。

当 $j=2i+1$ 时，旧差向量张成的空间 $U$ 非退化，$W=a+U^\perp$。把 $q_*$ 限制到 $W$，记作 $q_W$。在正交补坐标下 $H$ 是该正交补的配对矩阵，$q_W$ 是其二次型符号乘一个常符号。正交补的归一化符号和为 $g$，因而 $Hq_W/L=g q_W$。旧差向量的型值及两两配对为一，故 $Q_*(a)=i\bmod2$。于是
$$
 v_*=1-q_W-2\mathbf1_{i\ {\rm odd}}\mathbf1_{\{a\}}.
$$
注意 $D(a)=0$，且 $Dq_W=|D|$，因为其余位置 $v_*$ 非零时恰等于二。对 $G_j(v)-G_j(v_*)$ 展开，交叉项至多为 $(-2g+4\sigma^2\mathbf1_{i\ {\rm odd}})\|D\|_1$，平方项至多为 $\sigma\mathbb E D^2\le2\sigma\|D\|_1$，合并即得表中系数。

当 $j\equiv2\pmod4$ 时，$Q_*(a)=\binom j2\bmod2=1$。对 $y\in W$，$B(a,y)=1$，故 $q_*(y+a)=q_*(y)$。因此 $v_*$ 在平移下不变，其值为零或二，$D(y),D(y+a)$ 同号或有零。令 $D_-=(D-T_aD)/2$，可得
$$
 \mathbb E D_-^2\le \tfrac12\mathbb E D^2\le \|D\|_1 .
$$
配对项之差至多 $\sigma\mathbb E D_-^2$。平移项之差至多
$\tau\sigma^2\mathbb E(v^2-v_*^2)\le2\tau\sigma^2\|D\|_1$，因为 $v_*$ 在平移下不变且取端点值。合并即证。

对每个前缀积分后，$W_j$ 取代 [COUPLING](COUPLING.md) 中的 $8\sigma+8\sigma^2$。其余倒推和权重非负要求全部保留。[系数计算](blue_bounds.py)使用有理数。
