# 十维主环面丛的连续渐近下界

设 $T^u\to X\to B$ 为主丛，底为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。取有理 Betti 数
$$
 n=b_2(B),\quad m=b_3(B),\quad \ell=b_4(B),\quad s=b_5(B),\quad
 E=2+2n+2\ell,\quad h=2m+s .
$$
$E,h$ 分别是偶次和奇次总维数。令 $z_+=\max(z,0)$，并置
$$
 \begin{aligned}
 U&=\max\{0,(h-2n)/4,\ s/2-n,\ m-2n/3\},\\
 T&=\tfrac34(n-s/2+U)_+,\qquad
 V=\max\{0,\ell-n-m,\ (4\ell-6n)/3\},\\
 P_0&=T+U+V/2,\qquad \gamma=2015/10^6 .
 \end{aligned}
$$

**定理（工作稿）。** 对 $n\to\infty$ 的任意主丛序列，陈类秩任意，有
$$
 \boxed{\displaystyle
 \liminf\left[\frac{b(X)}{2^u}
       -\frac{|E-h|}{E+h-2\gamma P_0}\right]\ge0 .} \tag{1}
$$
特别地，以下两种情况对充分大的 $n$ 均给出 $b(X)>(1+4\cdot10^{-6})2^u$，
$$
 h\le0.0015n\qquad\text{或}\qquad h\ge16000n. \tag{2}
$$
两侧的极限还满足
$$
 \begin{aligned}
 h=o(n)&\quad\Longrightarrow\quad
 \liminf b(X)/2^u\ge(1-3\gamma/8)^{-1},\\
 h/n\to\infty&\quad\Longrightarrow\quad
 \liminf b(X)/2^u\ge(1-\gamma/2)^{-1}.
 \end{aligned} \tag{3}
$$
式 (2) 可取[显式起点](LIMIT10.md) $n\ge10^{10}$。需要较小起点时仍可用[有限阈值稿](THRESHOLD.md)。例如 $n\ge10^6$ 且 $h\le0.00145n$ 已有该稿的界。式 (1) 也可用于中间比例，但当 $E=h$ 时右侧的分式为零，不能以此证明一般情形。

## 1　补齐与矩估计

按[补齐比较](JOINT.md)，取陈类补齐到二次上同调一组基的丛 $X_n$，记 $Q=2^n$，$H=H^*(X_n;\mathbb C)$，$b=(\dim H)/Q$。有 $b\le b(X)/2^u$。对 $Y=(X_n\times X_n)/T^n_{\rm diag}$，记伴随丛第二页微分总秩除以 $Q$ 为 $R_Y$。[交换迹](MODULES.md)给出
$$
 (E+h)b\ge |E-h|+2R_Y. \tag{4}
$$
由于 $U\le h/2$，$T\le3(n+h/2)/4$，$V\le4\ell/3$，有 $P_0\le E+h$。故 (1) 的分式不超过 $(1-2\gamma)^{-1}<1.01$。可以只研究 $b\le1.01$ 的子列。若再有 $b\to0$，由 (4) 分式也趋于零。其余情形按子列准则只需研究 $b$ 有正下界的情形。

下面写出允许 $b$ 达到 1.01 后所需的统一估计。按[四方向稿第 5 节](FOUR.md)取代入数值常数前的不等式，记 $\kappa=2^{-n}\binom n{\lfloor n/2\rfloor}\ge1/(n+1)$，有
$$
 \begin{aligned}
 \ell&\le3(n-1+2^{-n})+2+(n+1)b/2,\\
 \kappa s&\le 2n+2+nb/2+(\sqrt n/2+1)b,\\
 m&\le s/2+\tfrac23(n+1+nb/4)+b/2 .
 \end{aligned}
$$
因此 $E+h=O(n^2)$。对于 $W=H^2(B;\mathbb C)$ 中余维至多 3 的任意复子空间 $P$，$p=\dim P$，相应外代数模型的归一化总维数由[删方向引理](BOTH.md)式 (5) 满足 $b_P\le64b+14\cdot2^{-p}=O(1)$。以下所有带 $P$ 的量都按 $2^p$ 归一化。

对最终第 2、3、4 列或其任一子集的外次数分布 $F(j)$，有 $F(j)\le(E+h)\binom pj$，质量 $d\le b_P$。由[指数矩估计](BOTH.md)第 7 节，
$$
 -A(F)=-2^{-p}\sum_j(j-p/2)F(j)
 \le d\sqrt{p\log((E+h)/d)/2}=O(\sqrt{n\log n})=o(n).
$$
质量为零时右端按零计。误差一致，因为 $d$ 有界。代回完整 $W$ 上 $\ell\le3(n-1+2^{-n})+2-2A(F)+b/2$，得到
$$
 \ell\le3n+o(n),\qquad E\le8n+o(n). \tag{5}
$$
另由初页的二项式尾部估计，$b_*=Q^{-1}\sum_{13\le j\le n-3}\dim H^j$ 和 $b_\circ=Q^{-1}\sum_{0.4n\le j\le0.6n}\dim H^j$ 都等于 $b-o(1)$。底次数至多偏移 10，固定比例的二项式尾部乘 $O(n^2)$ 仍趋于零。

## 2　五块杯积共用一个方向空间

在 $P$ 的模型上，以 $t,u',v$ 表示第二页从第 2、3、4 列发出的归一化秩。其余 $x,w,y,z,g,h_6,f_i$ 的记号同[两侧稿](BOTH.md)式 (7)。令 $F$ 为最终第 2 至 4 列之和。该式给出
$$
 v/2+2w+3y+4g+\tfrac52 h_6+\tfrac32 z\le t+o(n).
$$
因此 $w+z+g\le2t/3+o(n)$。由 $m=u'+w+z+g+f_3$ 和 $s/2=u'+x+f_5/2$，用 $t+x\le n$ 得
$$
 u'\ge m-2n/3-o(n),\quad u'\ge s/2-n-o(n),\quad
 h-4u'\le2n+o(n).
$$
这证明 $u'\ge U-o(n)$。按[四方向稿式 (13)](FOUR.md)的证明，另一矩估计给出 $5h_6/2\le1-A(F_2+F_3)=o(n)$，从而 $3(y+g+h_6)\le t+o(n)$。代入第二列的体积等式，得到
$$
 t\ge\tfrac34(n-x)-o(n)\ge T-o(n).
$$
最后，$\ell=t+v+w+y+f_4$，其中 $t+y\le n,\ w\le m$。又 $w+y\le t/2-v/4+o(n)$，所以 $v\ge V-o(n)$。

取一次矩阵族
$$
 \mu(w)=\bigoplus_{i=2}^6(w\smile-):\bigoplus_{i=2}^6 H^i(B)\to\bigoplus_{i=2}^6 H^{i+2}(B).
$$
对于同一个 $P$，外收缩矩阵在五个块上的归一化总秩为 $2t+2u'+v$，其中第 5、6 列的秩由底与外代数对偶得到。按[逐次代入稿](CASCADE.md)第 1 节记
$$
 L_c=\min_{\operatorname{codim}P\le c}2^{-p}
       \operatorname{rank}\sum_a\mu(p_a)\otimes\iota_{p_a^*},\qquad
 R=\operatorname{rank}\sum_i\mu(e_i)\otimes I_i .
$$
前式在 $\Lambda P$ 上收缩，后式的 $I_i$ 作用在实际的 $H$ 上。$p_a,e_i$ 分别为 $P,W$ 的基。故
$$
 L_3\ge2P_0-o(n),\qquad L_3\le E+h,\qquad R_Y\ge R/Q . \tag{6}
$$
最后一式只用到伴随丛上相应的五个块。外侧分次引入的符号可以逐块消去。

## 3　从外代数回到上同调

证明对上节的矩阵族有
$$
 2R/Q\ \ge\ \gamma b L_3-o(E+h). \tag{7}
$$
这里对五块的直和一次缩放，以免把同一个对偶块重复计数。令 $f=f_2(W)+f_3(W)$。按[两方向稿](TWOSTEP.md)第 5 节去掉第二列外次数 0、1 以及第三列外次数 0 三个永久格，余下的空间为 $V_{\rm low}$，记 $f'=\dim V_{\rm low}/Q=f-o(1)$。置
$$
 z_0=237/10000,\qquad \tau=(1+950z_0)^{-1}.
$$

**低列较小。** 若 $f'<z_0 b$，由[两方向稿式 (2)](TWOSTEP.md)对任意矩阵族的估计，
$$
 2R/Q\ge 2(L_1-4)_+(b_*-22.4f)_+/464 .
$$
用 $L_1\ge L_3$、$b_*=b-o(1)$ 和 $2(1-22.4z_0)/464>\gamma$ 即得 (7)。

**低列较大。** 以下 $f'\ge z_0 b$。$L_3=0$ 时无需证明。否则在[加权缩放引理](THRESHOLD.md)中取 $q=\lceil0.38n\rceil$，$D=\tau L_3$。杯积族有实形式，基变换后可复化。

* 若发生该稿式 (1)，限制源并对靶取商，使新矩阵族在余维至多 $q$ 的方向空间上为零。新秩不增，每个外收缩归一化秩损失至多 $D$。该稿式 (6) 中三个分母均不超过 5，且 $L_c\ge L_3$。故
  $$
  2R/Q\ge 2 b_\circ\big((1-\tau)L_3-10\big)_+/950 .
  $$
* 若发生该稿式 (2)，切片满足两侧算子上界 $I$、Gram 矩阵上界 $(\sigma/q)I$ 及 $\sigma\ge D$。在原丛底过滤的伴随分次上，限制内侧到 $V_{\rm low}$，外侧保留全部五块。记这一映射为 $C$。由[四阶迹稿](TRACES.md)第 3、6 节和[有限阈值稿](THRESHOLD.md)式 (7) 的单块计算，令 $N=n+m$，$g=\lceil\log n\rceil$，有
  $$
   \frac{\|C\|_{\rm HS}^2}{\dim V_{\rm low}}\ge\sigma r_0,\qquad
   \frac{\operatorname{tr}((C^*C)^2)}{\dim V_{\rm low}}\le\sigma t_0,
  $$
  $$
  \begin{aligned}
   r_0&=\left(\tfrac12-\sqrt{\log(N/f')/(2q)}-1/(2q)\right)_+,\\
   t_0&=\tfrac12+(N/f')^{1/(2g)}
     \sqrt{\big((2g-1)^2+(2g-1)^4\big)/(4q)} .
  \end{aligned}
  $$
  此处部分迹已对外侧的整个系数空间求和。计算只用切片的三个矩阵上界。第二列投影损失至多 $\sigma/(2q)$，第三列没有这项。故在外侧任意可逆变基后仍可应用，亦可在得到秩界后还原原基。$N=O(n^2)$ 且 $f'$ 有正下界，因而 $r_0,t_0\to1/2$。

  Cauchy 不等式给出 $\operatorname{rank}C\ge\sigma f' Q\,r_0^2/t_0$。还原原基后，底上第 $i$ 块的转置是第 $8-i$ 块，内侧收缩在对偶下相差次数符号，见[三方向稿](BRIDGE.md)第 4 节。因此在内侧第 8、7 列含有与 $C$ 等秩的对偶子块。两组的内侧源、靶分别互异，伴随分次秩不超过实际秩。外侧的 $4\to6$ 只在每组内计一次。于是
  $$
   2R/Q\ge 4\sigma f'r_0^2/t_0\ge (2-o(1))\tau L_3 z_0 b .
  $$

两种估计给出的系数相同，
$$
 2(1-\tau)/950=2\tau z_0=\frac{2z_0}{1+950z_0}>\gamma .
$$
这证明 (7)。结合 (4)、(6) 得
$$
 b(E+h-2\gamma P_0)\ge |E-h|-o(E+h).
$$
分母至少为 $(1-2\gamma)(E+h)$，故 (1) 成立。

## 4　两端的常数

记 $x=h/n$，$y=\ell/n$。在 $x\le0.0015$ 一侧，用
$$
 P_0/n\ge p(x,y)=\tfrac34-\tfrac38x+\tfrac12(y-1-x/2)_+ .
$$
分式减去 1 的下界为
$$
 \frac{2(\gamma p(x,y)-x)}{2+2y+x+2/n-2\gamma p(x,y)} . \tag{8}
$$
在 $y\le1+x/2$ 上分子为正，最小值在右端。在右端以外，分子与分母随 $y$ 增加的斜率比为 $\gamma/(2-\gamma)$，故比值至少是端点值与斜率比的较小者。端点分子随 $x$ 递减，分母递增。在 $x=0.0015$ 和 $1/n=0$ 代入，端点值超过 $5\cdot10^{-6}$，斜率比更大。若 $x\to0$，代入 $x=0$ 后端点增量为 $3\gamma/(8-3\gamma)$，给出 (3) 第一行。

在 $x\ge16000$ 一侧仍只研究 $b\le1.01$ 的子列，由 (5) 有 $E/n\le8+o(1)$。用 $P_0\ge (h-2n)/4$，将分式减 1 得下界
$$
 \frac{2(\gamma(x-2)/4-8)}{x+8-2\gamma(x-2)/4}-o(1).
$$
分母为正，主项递增，$x=16000$ 时超过 $6\cdot10^{-6}$。令 $x\to\infty$ 得 (3) 第二行。这也证明 (2)，因为任何违反该结论的无界序列都有无穷多项落在同一侧。

[有理数复算程序](limit_check.py)检查上述常数、斜率和矩估计中的线性组合。本文的同伦代入、加权缩放和四阶迹依赖所引各稿，未完成独立外审。
