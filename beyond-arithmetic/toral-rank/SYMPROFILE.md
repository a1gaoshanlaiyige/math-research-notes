# 对称乘法在两个外次数之间的非线性秩界

取 $r$ 维实或复空间 $W$ 和对称双线性映射 $M:W\times W\to B$。记
$$
 D_j(x\otimes\omega)=\sum_a M(x,e_a)\otimes\iota_{e_a^*}\omega,
 \qquad C_j=\binom rj,\qquad v_j=\operatorname{rank}(D_j)/C_j.
$$
以下估计只用到两条性质。$Z_j=\ker D_j$ 对所有坐标收缩稳定，并且包含交替插入 $\delta\Lambda^{j+1}W$。所以也可对满足这两条性质的任意 $Z_j\subset W\otimes\Lambda^j W$ 取 $v_j=r-\dim Z_j/C_j$。

**命题（工作稿）。** 设 $1\le i<q<r$，记
$$
 Q=\frac{i(r-q)}{q(r-i)},\qquad
 A_q(t)=\frac{C_{q+1}-\binom{r-t}{q+1}}{C_q}\quad(0\le t\le r,\ t\in\mathbb Z).
$$
在相邻整数间线性插值。函数 $t-A_q(t)$ 严格递增，其值域为 $[0,r-C_{q+1}/C_q]$。令 $v=v_q>0$，取唯一的 $t_*$ 使
$$
 t_*-A_q(t_*)=v,\qquad y=A_q(t_*)/t_*.
$$
则
$$
 \boxed{\displaystyle v_i\le\frac{Qv}{Q+(1-Q)y}.}\tag{1}
$$
若 $v_q=0$，则 $v_i=0$，由 $Z_q$ 的全部收缩已张成低层直接得到。特别地，$i=q-1$ 时令 $c=r/(q(r-q+1))$，有
$$
 v_q-v_{q-1}\ge
 \frac{c v_q A_q(t_*)}{A_q(t_*)+(1-c)v_q}. \tag{2}
$$

## 1　投影交替插入

写 $h_j=\dim Z_j/C_j$，$z_j(P)=\dim(Z_j\cap(P\otimes\Lambda^jW))/C_j$。对余维为 $t$ 的系数子空间 $P\subset W$，
$$
 h_q-z_q(P)\ge\max\{A_q(t),\ t-v\}. \tag{3}
$$
第一项来自将 $\delta\omega=\sum_a e_a\otimes\iota_{e_a^*}\omega$ 的首因子投到 $W/P$。选适配 $P$ 的基，投影后为零当且仅当外积只用 $P$ 中的方向，因此核是 $\Lambda^{q+1}P$。第二项来自 $z_q(P)\le r-t$。又
$$
 A_q(t+1)-A_q(t)=\binom{r-t-1}q/C_q
$$
非负、非增，首项为 $(r-q)/r<1$。这证明 $A_q$ 凹和上面的存在唯一性，$v_q$ 的上界来自交替插入的单射性。

## 2　为每个已知的秩选一个节点

在第 $q$ 层用[跨外次数的密度分层](TRANSFER.md)第 1 节。令 $a_j,u_j$ 为旗标各段的系数维数与密度，$u_j$ 非增，$\sum a_j=r$，$\sum a_j u_j=h_q$。取所有 $u_j>y$ 的前段末端 $P$，记 $t=\operatorname{codim}P$，允许空前段和全前段。由 (3)，
$$
 \begin{aligned}
 D(y)&=\sum_j a_j(\min(u_j,y)-y u_j)\\
 &=y(v-t)+h_q-z_q(P)\\
 &\ge\max\{y(v-t)+A_q(t),\ (1-y)(t-v)\}.
 \end{aligned}
$$
若 $t\le t_*$，第一项作为 $t$ 的凹函数在 $0,t_*$ 两端都等于 $yv$。若 $t\ge t_*$，第二项至少为 $(1-y)(t_*-v)=yv$。所以 $D(y)\ge yv$。

记 $f(u)=u/(Q+(1-Q)u)$。由跨层分层式 (1) 得 $h_i\ge\sum a_j f(u_j)$。将凹函数 $f(u)-u$ 在 $0,y,1$ 三点间用弦作下界，
$$
 h_i-h_q\ge
 \frac{1-Q}{Q+(1-Q)y}D(y)
 \ge\frac{(1-Q)yv}{Q+(1-Q)y}.
$$
左端等于 $v_q-v_i$，即得 (1)。

## 3　和原线性比值比较

写 $m_j=r-C_{j+1}/C_j$。由凹性 $y\ge A_q(r)/r$。以较小的 $A_q(r)/r$ 替换 (1) 中的 $y$，右端恰为 $v_q m_i/m_q$。这给出扣掉零列入射之后的通常线性比值。当 $0<v_q<m_q$ 时，因 $A_q$ 在第一和第二个单位区间的斜率已严格下降，$A_q(t_*)/t_*>A_q(r)/r$，故 (1) 严格加强这个线性估计。

两个端点例子可以直接核对。取 $M(x,z)=\lambda(x)\lambda(z)$，$\lambda\ne0$，有 $v_j=j/r$，此时 $t_*=1$，(1) 处处取等。取 $M$ 为到 $\operatorname{Sym}^2W$ 的自然乘法，则 $v_j=m_j$，$t_*=r$，也处处取等。对其他秩值不主张最优。更一般的测试族将自然乘法限制在一个 $b$ 维商空间上，[压缩上界](COMPRESSED.md)式 (1) 的分块等号给出 $v_j=b-A_j(b)$，故 $t_*=b$。

运行 `python3 -S beyond-arithmetic/toral-rank/symprofile_check.py` 可用二项式卷积和有理数复算这个测试族，包括两个等号例子及与线性比值的严格比较。正文的证明不依赖这项检查，秩 70 至 72 的整数证书也未使用本篇的非线性估计。
