# 三点符号积与临界二阶矩

沿用 [CRITICAL](CRITICAL.md) 的记号。设最近椭圆规则的二次型符号为 $q=(-1)^Q$（去掉整体符号），$f$ 为错配概率，$e>0$。置 $\rho(x)=f(x)/(s^2 e)$，这是 $V$ 上的概率质量函数。下文的随机点 $A,B,C$ 都依分布 $\rho$ 独立抽取。定义
$$
 R=s\sum_x\rho(x)^2,\qquad h=-\mathbb E q(A+B),\qquad w=R-h .
$$
本篇 $R$ 表示缩放后的碰撞概率。由 [STABILITY (5)](STABILITY.md) 后的二阶矩等式，[CRITICAL](CRITICAL.md) 的 $X,Y$ 满足
$$
 \frac{\mathbb E X^2}{(ke)^2}=\frac{s}{s+1}(1+R),\qquad
 \frac{\mathbb E Y^2}{(ke)^2}=\frac{s}{s+1}w .
$$

**命题（工作稿）。** 有 $w\ge0$。若 $h\ge1/2$，则
$$
 \boxed{\displaystyle (2h-1)^2(1+h)\le Rw,\qquad (2h-1)(1+h)\le(2+h)w.}\tag{1}
$$
无论 $h$ 大小，均有 $R\le1/2+11w/6$。特别地，$w=0$ 时 $R\le1/2$。[NOISE §6](NOISE.md) 中正交补上的均匀质量恰好有 $R=h=1/2$。

## 1　三角形的两个平均

置 $q_{AB}=q(A+B)$，定义
$$
 T=\mathbb E q_{AB}q_{BC}q_{CA},\qquad
 T'=\mathbb E q_{BC}q_{CA}\ge h^2.
$$
最后的不等式由固定 $C$ 后独立并用 Jensen 得到。令 $p=(1-h)/2$ 是 $q_{AB}=1$ 的概率，$p_2,p_3$ 分别是指定两边及全部三边的符号都为一的概率。有 $p_3\le p_2$ 且 $p_2\ge p^2$。将每个符号写成两倍指示量减一，即得
$$
 T=-1+6p-12p_2+8p_3\le-1+6p-4p^2,\qquad
 T'-T\ge(1+h)(2h-1).\tag{2}
$$

## 2　计算两个平均之差

令 $\chi_u(x)$ 为辛配对字符，$\widehat\rho(u)=\sum_x\rho(x)\chi_u(x)$。由椭圆符号和 $\sum_x q(x)\chi_u(x)=-s q(u)$ 及 Parseval，
$$
 \sum_u\widehat\rho(u)^2=sR,\qquad
 \sum_u q(u)\widehat\rho(u)^2=sh,\qquad
 \sum_{q(u)=-1}\widehat\rho(u)^2=sw/2 .
$$
这也给出 $w\ge0$。固定 $A,B$ 后，对 $C$ 求平均给出 $\mathbb E_C q_{BC}q_{CA}=q(A)q(B)\widehat\rho(A+B)$。所以
$$
 T'-T=2\sum_{q(u)=-1}\widehat\rho(u)J(u),\qquad
 J(u)=\sum_x\rho(x)\rho(x+u)q(x)q(x+u).
$$
记 $P(u)=\Pr(A+B=u)$。由 $|J(u)|\le P(u)\le R/s$，后者是 Cauchy 不等式，得到
$$
 \sum_{q(u)=-1} J(u)^2\le \frac Rs\sum_{q(u)=-1}P(u)
 =\frac{R(1+h)}{2s}.
$$
再用 Cauchy 得 $(T'-T)^2\le R(1+h)w$，结合 (2) 即得 (1) 的第一式。

## 3　用三次矩保留线性余量

置 $U(z)=\mathbb E q(z+A)$，$V=\operatorname{Var}_\rho U(A)=T'-h^2$。有 $p_2=p^2+V/4$，所以在 (2) 中保留方差得
$$
 T'-T\ge (1+h)(2h-1)+2V .\tag{3}
$$
另一方面，$U(z)^2=\sum_u J(u)\chi_u(z)$，故
$$
 T=\sum_u q(u)\widehat\rho(u)J(u)=-\frac1s\sum_z U(z)^3 .
$$
最后一步由 $\sum_z U(z)\chi_u(z)=-s q(u)\widehat\rho(u)$ 给出。令 $D=U+s\rho$，则
$$
 \sum_z U^2=sR,\qquad
 \sum_z D^2=2sw,\qquad \sum_z DU=sw .
$$
第一式由 $U^2$ 的常数项即得，后两式用 $\sum_z \rho U=-h$。因此
$$
 T'-T=\frac1s\sum_z DU^2
 =-hw+\frac1s\sum_z DU(U+h).
$$
逐点有 $U^2\le2s\rho+D^2$，因 $2s\rho+D^2-U^2=2s\rho(1+U)+s^2\rho^2\ge0$。当 $h\ge1/2$ 时，$|U+h|\le1+h$，所以
$$
 \sum_z U^2(U+h)^2\le2sV+2s(1+h)^2w.
$$
由 Cauchy 和算术几何平均，
$$
 T'-T\le-hw+2\sqrt{w(V+(1+h)^2 w)}
 \le (2+h)w+\frac{V}{1+h}.
$$
与 (3) 合并得到 (1) 的第二式。于是 $h-1/2\le (2+h)w/(2+2h)\le5w/6$，即 $R\le1/2+11w/6$。当 $h<1/2$ 时由 $R=h+w$ 直接成立。

## 4　零失衡时的等号刻画

若 $w=0$ 且 $R=1/2$，则 $\rho$ 恰是一个最大全奇异子空间的正交补的某个陪集上的均匀分布。

事实上 $h=1/2$，$D=0$，故 $T'-T=0$。由 (3) 得 $V=0$，且式 (2) 的推导中必须有 $p_3=p_2$。因此在支撑集 $S$ 上，$U=-1/2$。由 $U=-s\rho$ 得每个支撑点质量为 $1/(2s)$，$|S|=2s$。关系 $x\sim y$ 定义为 $q(x+y)=1$。在 $S$ 上它是等价关系，传递性正来自 $p_2-p_3=0$，因为每个支撑点都具有严格正的质量。由 $U=-1/2$，每个等价类恰有 $s/2$ 个点。

平移后取含零的一类 $U_0$。其元素都是奇异向量，两两辛配对为零，故其张成空间全奇异。由 [NOTE §3.4](NOTE.md)，椭圆型不允许 $d$ 维全奇异子空间，所以 $|U_0|=2^{d-1}$ 已迫使该类就是一个最大全奇异子空间。每个其余点 $z$ 都满足 $Q(z+u)=1$ 对全部 $u\in U_0$ 成立，特别是 $Q(z)=1$。极化后有 $z\in U_0^\perp$，故 $S\subseteq U_0^\perp$。两者均有 $2s$ 个点，必相等。

反过来，最大全奇异子空间 $U_0$ 的正交商 $U_0^\perp/U_0$ 为二维椭圆型，因而对该正交补及其任一陪集上的均匀分布，有 $R=h=1/2$。这说明 [NOISE §6](NOISE.md) 构造在零失衡条件下恰好最大化二阶矩。此等号刻画不直接给出完整的临界极小规则。
