# 十维底空间只有两个奇次类时，独立秩 36 至 48 的下界

**命题（工作稿）。** 设 $T^r\to X\to B$ 是主丛，底空间是连通有限 CW 复形，满足十维有理 Poincaré 对偶和 $H^1(B;\mathbb Q)=0$。若底空间奇次有理上同调的总维数为 2，且陈类张成的空间维数 $a$ 满足 $36\le a\le48$，则

$$
\boxed{\dim H^*(X;\mathbb Q)>2^r.}
$$

较小秩见[相邻列的密度估计](DENSITY.md)及其所引各篇。以下用[有限覆盖归约](EIGHT.md)将 $r$ 改记为独立秩。记 $R=H^*(B;\mathbb Q)$，$W\subset R^2$ 为陈类空间，$(n,m,\ell,s)=(b_2,b_3,b_4,b_5)(B)$。由对偶，$2m+s=2$ 且 $s$ 为偶数，故 $(m,s)$ 只能为 $(1,0)$ 或 $(0,2)$。两种情形都有 $d_2^{3,q}=0$。我们只将这个消失条件和 $2m+s=2$ 代入同一个松弛问题。这样可以用一份证书同时处理两种情形。

## 1　按纤维次数控制支撑

沿用[旗标估计第 2、5 节](FLAG.md)。写 $F_{p,q}=\dim E_\infty^{p,q}(X)$，$\mathcal I=\{(2,q):2\le q\le r\}\cup\{(3,q):1\le q\le r\}$，令

$$
F=\sum_{(p,q)\in\mathcal I}F_{p,q},\qquad
J=\sum_{(p,q)\in\mathcal I}
\frac1{50}\left\lfloor 50\frac{q-\mathbf1_{\{p=2\}}/q}{r-q+1}\right\rfloor F_{p,q}.
$$

$J$ 向下取整以后仍可作单收缩像的下界。令 $S$ 为这组永久格的联合收缩像，视为 $W\otimes A$ 中的子空间，其中 $A$ 是各目标格的直和。联合收缩在这些格子上单射，故 $\dim S=F$。对 $t$ 维子空间 $U\subset W$ 记 $S_U=S\cap(U\otimes A)$。有

$$
\dim S_U\le
\sum_{q=2}^r\min\left(F_{2,q},n\binom tq-\binom t{q+1}\right)
+\sum_{q=1}^r\min\left(F_{3,q},m\binom tq\right).
\tag{1}
$$

证明可从[投影收缩的核](FRONTIER.md)直接得到。不同 $(p,q)$ 的目标格互异。若在第二列将首因子投到 $W/U$ 后联合收缩为零，便可将原类写成 $R^2\otimes\Lambda^q U$ 中的代表元。这个空间映到 $(R^2\otimes\Lambda^qW)/\delta\Lambda^{q+1}W$ 时，核至少包含 $\delta\Lambda^{q+1}U$，故可再扣去 $\binom t{q+1}$。第三列没有入射，用 $R^3\otimes\Lambda^q U$ 的维数即可。每一项同时受原格的维数限制，得到 (1)。

设 $\bar R=R/R^{10}$，取 $\alpha=12,\ \beta=9r-83$。先假设

$$
\dim\bar R U\ge\alpha\dim U-\beta\qquad(U\subset W). \tag{2}
$$

设 $Q=2^r$，目标 $L=b(X)$。若 $L\le Q$，则由旗标估计、交换迹、$b(B)-\chi(B)=4$ 和 $b(B)\ge2r+2$，有

$$
(2r+2)(L-Q)+4Q\ \ge\ 4\alpha F+4J-4\beta h,\qquad
h=\max_{U\ne0}\frac{\dim S_U}{\dim U}. \tag{3}
$$

以下七个量中至少有一个大于或等于 $h$。

- 当达到最大值的 $t\ge r-3$ 时取 $F/(r-3)$。
- 当 $1\le t\le r-9$ 时取 $(n+m)2^{r-9}/(r-9)$，因为 $2^t/t$ 非减。
- 对 $r-8\le t\le r-4$ 的五个整数，在 (1) 的每个最小值中，$q\le c$ 时用二项式项，$q>c$ 时用永久格项，将和除以 $t$。其中
  $$
  c=\lfloor r/4\rfloor+
  \begin{cases}
  0,&r<44,\\
  \min(4,2(r-4-t)),&r\ge44.
  \end{cases}
  $$

用相应量替换 (3) 中的 $h$ 会放宽必要条件。切分的作用在于同时排除两种过高估计。低纤维次数的格子可能很大，支撑在 $U$ 内的部分仍然很小。高次数时，原格本身常已缩小到比支撑上界还低。

## 2　小理想分支与精确检查

若 (2) 失败，依照[旗标估计第 3 节](FLAG.md)取 $U$ 与三个乘法像维数 $a',b',c'$。因为已经从目标中去掉了顶次，整数性给出

$$
a'+b'+c'\le (\alpha-1)t-\beta-1.
$$

故只需取 $\lfloor\beta/(\alpha-1)\rfloor+1\le t\le r$。用[小理想的四条上界](FRONTIER.md)及[零化子的外幂分层](FLAG.md)估计 $d_2^{2,q}$ 与 $d_2^{4,q}$。对第六列也使用同一分层。此时零化子的源、目标维数分别为 $\ell-a'$ 与 $n-t$，因为 $R^8$ 与 $R^2$ 完美配对。于是每个 $0\le j\le\min(q,r-t)$ 对应的约束为

$$
\begin{aligned}
d_{2,r+1-q,2}=d_{6,q,2}
&\le\ell\left(\binom rq-M_j\right)+a'M_j+(n-t)N_j,\\
M_j&=\sum_{i=0}^j\binom t{q-i}\binom{r-t}i,\qquad
N_j=\sum_{i=1}^j\binom t{q-i}\binom{r-t}{i-1}.
\end{aligned}
$$

左边按[秩表记号](RELAXATION.md)表示秩。对 $j=r-t$ 或 $M_j=0$，程序省去这一行。

两类分支共同使用[前二十三秩第 4 节](RELAXATION.md)的秩表约束及[相邻列的密度不等式](DENSITY.md)，后者由 [density_check.py](density_check.py) 中的 `strengthen` 生成。表中分别取两类分支的最小证书下界，乘 $10000/Q$ 后向下取整。

| $r$ | 证书数 | (2) 成立 | 小理想 |
|---:|---:|---:|---:|
| 36 | 22 | 10413 | 10624 |
| 37 | 22 | 10273 | 10660 |
| 38 | 22 | 10223 | 10594 |
| 39 | 22 | 10166 | 10439 |
| 40 | 22 | 10143 | 10568 |
| 41 | 22 | 10076 | 10380 |
| 42 | 23 | 10076 | 10426 |
| 43 | 23 | 10025 | 10314 |
| 44 | 23 | 10094 | 10387 |
| 45 | 23 | 10071 | 10294 |
| 46 | 23 | 10031 | 10306 |
| 47 | 24 | 10015 | 10255 |
| 48 | 24 | 10003 | 10190 |

295 个分支均严格超过 10000，与 $L\le Q$ 矛盾。这就完成了证明。最接近目标的是 $r=48,t=44$ 的支撑估计分支。由于 (3) 用了反设，表内的系数不能直接乘回 $Q$ 当作实际主丛的统一余量。

## 3　如何检查对偶证书

运行 `python3 beyond-arithmetic/toral-rank/pairs_check.py`，可在命令末尾附加若干个秩，例如 `47 48`。本次复算使用 NumPy 2.3.5 与 SciPy 1.17.0。浮点算法只负责推荐权重。不同版本可以推荐不同权重，表中末位读数不保证相同。程序用整数运算验证所推荐权重给出的严格下界。

具体地，[dual_check.py](dual_check.py) 中的输入约束为 $G_i(x)\ge0$，目标为 $L(x)$，系数均已通分为整数。$x_0=1$ 表示常数，其余坐标均非负。把秩坐标写成 $x_j=\binom rq z_j$，其中 $q$ 为源纤维次数。其他坐标取 $x_j=z_j$。记换元后的系数为 $G_{ij}$ 与 $L_j$，以及 $s_i=\max_j|G_{ij}|$，零行取 $s_i=1$。

用归一化行 $G_i/s_i$ 和目标 $L/Q$ 向线性规划求解器索取权重。搜索时可略微降低 Betti 数的目标系数，给舍入保留余地。验证始终使用原目标。取 $D=10^{18}$，把权重乘 $D$ 取整后截到非负，得整数 $u_i$。计算

$$
c_j=\left\lfloor\frac{DL_j}{Q}\right\rfloor
+\sum_i\left\lfloor-\frac{u_i G_{ij}}{s_i}\right\rfloor .
$$

由 $z_j\ge0$ 及 $u_iG_i\ge0$，逐坐标向下取整直接给出

$$
\frac{D L(x)}Q
\ \ge\ \sum_i \frac{u_i G_i(x)}{s_i}+\sum_j c_j z_j
\ \ge\ \sum_j c_j z_j .
$$

若某个秩坐标的 $c_j<0$，就在最后一项使用 $z_j\le b_p(B)$，其中 $p$ 是该箭头的源底次数。三个辅助像维数若出现负系数，分别用 $a',b'\le\ell,\ c'\le n$。这一步仅将负项转移到常数和相应 Betti 数坐标，注意 $n=r+(n-r)$。程序随后必须检查除常数外的每个剩余系数都非负。若修正后的常数为 $c'_0$，有 $L\ge Qc'_0/D$。只有整数比较 $c'_0>D$ 时才接受该分支。这个方法不需要原始最优解，也不把舍入误差当作证明容差。
