# 第四列逐次秩的二次近似与单个杯积的秩

设 $T^u\to X\to B$ 为主环面丛，底为连通有限 CW 复形，满足十维有理 Poincaré 对偶及 $H^1(B;\mathbb Q)=0$。记
$$
 n=b_2(B),\qquad m=b_3(B),\qquad \ell=b_4(B),\qquad s=b_5(B).
$$
按[补齐比较](JOINT.md)补齐陈类到 $W=H^2(B;\mathbb C)$ 的一组基，写 $b=b(X_n)/2^n\le b(X)/2^u$。以下令 $n\to\infty$，假定 $b$ 有界。所有矩阵均在复数域上计算。记
$$
 \begin{aligned}
 M(w)&=(w\smile-):H^4(B)\longrightarrow H^6(B),\qquad
 d=\max_{w\in W}\operatorname{rank} M(w),\\
 V_j&=\operatorname{rank}\left(\sum_i M(e_i)\otimes\iota_{e_i^*}
 \ \bigg|_{H^4(B)\otimes\Lambda^j W}\right),\qquad
 v=2^{-n}\sum_j V_j,\qquad
 \lambda=6+\frac{s-v}{n}.
 \end{aligned}
$$
$e_i$ 为 $W$ 的一组基。无须对 $M$ 假设任何系数分块。

**定理（工作稿）。** 取 $j=0,\ldots,n+1$，令
$$
 x_j=\frac{2j-n-1}{\sqrt n},\qquad
 F(x_j)=\frac{2V_j}{\binom{n+1}j}.
$$
在相邻点间线性插值，两端以外取零。此函数在 $[-(n+1)/\sqrt n,(n+1)/\sqrt n]$ 上为偶凹函数。以下 $\varphi$ 为标准正态密度。

1. 有 $\lambda\ge4+s/n-o(1)$，存在常数 $C=C(n)$，$|C-v|\le b/2+o(1)$，使
   $$
    \boxed{\displaystyle
    \int_{\mathbb R}\big|F(x)-C-\lambda(1-x^2)\big|\varphi(x)\,dx
      \le b/2+o(1).} \tag{1}
   $$
2. 若 $b\le1.01$，则充分大时
   $$
    \boxed{\displaystyle d>\frac v2+4.24+1.30\,s/n .} \tag{2}
   $$
   此时在 $0.1<x_j<4$ 内必须至少有一处严格斜率下降。第 3 节给出下降总量的下界。
3. 若 $s/n\to\infty$，则 $\lambda\sim s/n$，且
   $$
    \boxed{\displaystyle
     \liminf\frac{d-v/2}{\lambda\log\lambda}\ge1 .} \tag{3}
   $$
   若 $b\le B_0$，$B_0>0$ 固定，还满足
   $$
    \boxed{\displaystyle\liminf\left[\frac{v^2}{4n\lambda^2}-2\log\lambda+3\log\log\lambda\right]
    \ge\log\frac{8(\log 2)^2}{\pi B_0^2}.}\tag{3a}
   $$
   在每个固定正长度的正半轴区间中，严格斜率下降点的个数至少为 $\lambda^{1/2}$ 的正常数倍。第 4 节还给出长度随 $\sqrt{\log\lambda}$ 增加的区间上的斜率变化。

[秩分布稿](PROFILE.md)用两段权重给出总秩和奇次维数限制。这里保留每个外次数，将同一个有界总误差放在整条折线上。这样既能考察秩锥里各条极射线的位置，也能估计[单个矩阵秩下界](SAMPLING.md) $d\ge v/2$ 的余量。

## 1　对称化与中心值

令 $C_q=\binom nq$，$\langle Z\rangle=2^{-n}\sum_q Z_q$，越界格记零。由[中央符号稿](MOMENT15.md)第 1 节及[四方向稿](FOUR.md)第 5 节代入数值前的估计，
$$
 \ell\le3n+o(n),\quad v\le2n+o(n),\quad m+s=O(n^{3/2}).
$$
其中第二项也可从中央符号稿式 (6) 与 $t\le n$ 直接得到。最后一项只用 $\kappa s=O(n)$、$m\le s/2+O(n)$ 和 $\kappa\sim\sqrt{2/(\pi n)}$。因此 $\lambda=O(\sqrt n)$ 且有定理中的下界。

取[秩分布稿](PROFILE.md)的 $P_2,P_3,\nu,f_i$ 及
$$
 A=\ell-n-m+s/2,\qquad c_i=P_i(\lfloor n/2\rfloor)/C_{\lfloor n/2\rfloor},
 \qquad C=A+c_2+c_3 .
$$
由该稿式 (2)、(4)、(5)，
$$
 \nu=O(\sqrt n),\quad v=A+\nu-f_4-f_5/2,\qquad
 D_0=\sum_{i=2,3}\langle|P_i-c_i C_\bullet|\rangle\le f_2+f_3+o(1).
$$
特别地，$c_2+c_3=O(\sqrt n)$ 且 $|C-v|\le b/2+o(1)$。

置 $p_q=2^{-n}C_q$，$z_q=(2q-n)/\sqrt n$。对 $0\le q\le n$，写
$$
 R_q=\frac{V_q+V_{q+1}}{2C_q},\quad
 B_i(q)=\frac{C_{q+i}+C_{q-i}}{2C_q},\quad
 T_q=-(n-c_2)B_2(q)+(\ell-m+c_3)B_1(q)+s/2 .
$$
对任意关于 $n/2$ 对称且绝对值不超过 1 的权重，取区间 $[0,n]$ 外为零。在秩分布稿式 (1) 中用 $c_i C_\bullet$ 替换 $P_i$，误差至多 $D_0$。因 $V_q=V_{n+1-q}$，其加权和正是 $R_q$ 关于 $p_q$ 的加权和，得到
$$
 \boxed{\displaystyle \sum_{q=0}^n p_q|R_q-T_q|\le b/2+o(1).} \tag{4}
$$
事实上在等式中取 $R_q-T_q$ 的符号即可，它本身对称。未计入的永久格项至多为 $f_4+f_5/2$。这里权重无须具有零均值。

## 2　连续折线的误差

由对偶及[秩锥稿](RANKCONE.md)式 (1)，$F$ 在所述区间为偶凹函数。具体地，每个生成项 $\min(j/(n+1-j),\beta)$ 乘以 $2(n+1-j)/(n+1)$ 后为两个仿射函数的最小值。又 $0\le F\le 2\ell=O(n)$，故在 $|x|\le2\log n$ 上斜率为 $O(\sqrt n)$，总斜率降幅也为 $O(\sqrt n)$。这是通过比较到两端的割线得到的。

在 $|z_q|\le\log n$ 上，对固定 $i=1,2$ 有一致展开
$$
 B_i(q)=1+\frac{2i^2(z_q^2-1)}n+
 O\left(\frac{1+|z_q|^4}{n^2}\right).
$$
直接展开相邻二项式比值的乘积即可。两侧平均消去 $n^{-1/2}$ 的奇数次项，因为用 $-n^{-1/2}$ 替换 $n^{-1/2}$ 在比值中恰好交换两侧。因此
$$
 T_q=C+\left(8+\frac{2(m-\ell)}n\right)(1-z_q^2)+o(1). \tag{5}
$$
$m=O(n^{3/2})$ 仍使余项一致趋于零。

另一方面，
$$
 R_q=\frac{n+1}4\left(\frac{F(x_q)}{n+1-q}
                         +\frac{F(x_{q+1})}{q+1}\right).
$$
$z_q$ 是 $x_q,x_{q+1}$ 的中点。括号两项在计入前因子后，系数之差为 $O(|z_q|/\sqrt n)$，而 $F$ 的相邻值相差 $O(1)$。两系数之和为
$$
 \frac{(n+1)(n+2)}{(n+2)^2-nz_q^2}
 =1+\frac{z_q^2-1}{n}+O\left(\frac{1+|z_q|^4}{n^2}\right).
$$
由斜率界及 $v=\sum_j 2^{-n-1}\binom{n+1}j F(x_j)$，有 $F(z_q)-v=O(\sqrt n\log n)$。这里落在 $|x|>2\log n$ 的二项尾部乘 $O(n)$ 仍趋于零。故
$$
 R_q=F(z_q)+\frac vn(z_q^2-1)+o(1). \tag{6}
$$
由 $v=A+O(\sqrt n)$，
$$
 8+\frac{2(m-\ell)}n+\frac vn
 =6+\frac{s-v}n+O(n^{-1/2}).
$$
这解释了式 (1) 中的系数。代入 (4) 至 (6) 即得式 (1) 的离散版本，权重为 $p_q$、节点为 $z_q$，可只取 $|z_q|\le\log n$。

**从格点到积分。** 令 $\delta=2/\sqrt n$。将 $F$ 在中点 $z_q$ 上的值重新线性插值。在每对相邻中点间至多有一个旧折点，故原函数和新插值之间的面积差至多为 $\delta^2$ 乘该处的斜率降幅。求和得 $O(n^{-1/2})$。对二次式作相同的插值，逐点误差为 $O(\lambda\delta^2)=o(1)$。插值后的绝对误差由两端绝对误差的线性插值控制。每个节点的三角形权重对 $\varphi$ 的积分至多为 $(1+o(1))\delta\varphi(z_q)=(1+o(1))p_q$，这里使用 Stirling 公式在 $|z_q|\le\log n$ 上的一致相对误差 $O((1+|z_q|^4)/n)$。所取中点覆盖区间外由正态尾界可忽略。这样证明了 (1)。

## 3　把严格斜率下降转成单个矩阵的秩

令 $Y=(n+1)/\sqrt n$，在 $(0,Y)$ 内定义正测度
$$
 \mu=\sum_{0<x_j<Y}\big(F'_-(x_j)-F'_+(x_j)\big)\delta_{x_j}.
$$
这里不包括原点可能出现的折角。由[秩锥稿](RANKCONE.md)式 (3)，
$$
 \begin{aligned}
 d&\ge\frac1n\sum_{j=1}^n F(x_j)
   =\frac1{\sqrt n}\int_0^Y F(x)\,dx\\
  &=\frac{n+1}{2n}F(0)+
   \frac1{2\sqrt n}\int_{(0,Y)} t(Y-t)\,d\mu(t).
 \end{aligned}\tag{7}
$$
第一处等号是梯形求积，第二处是减去端点连线后逐折点求积。斜率在 $t$ 下降 1 对应一个两端为零、高为 $t(Y-t)/Y$ 的三角形。由二项分布平均，$F(0)\ge v$。

**中心高度。** 由 (6) 和 $\sum p_q z_q^2=1$，有 $\sum p_q F(z_q)=v+o(1)$，这里 $\sum p_qR_q=v$，且尾部 $R_q\le(n+1)\ell$。取 $a=27/40$，$p_n=\sum_{|z_q|\le a} p_q$。记 $\Phi$ 为标准正态分布函数，则 $p_n\to 2\Phi(a)-1>1/2$。对 (1) 的离散版本用权重 $\mathbf1_{|z_q|\le a}-p_n$，其绝对值至多为 $p_n$，加权后的 $F$ 项至多为 $p_n(F(0)-v)+o(1)$。而 $1-z_q^2$ 加权后求和趋于 $2a\varphi(a)$，从而
$$
 F(0)-v\ge
 \left(\frac{2a\varphi(a)}{2\Phi(a)-1}+o(1)\right)\lambda-b/2-o(1)
 \ge .856\lambda-b/2-o(1). \tag{8}
$$
最后一步利用极限系数严格大于 $.856$，不要求 $\lambda$ 有界。

**去掉原点折角后的斜率变化。** 取 $L=1/10$，$U=4$。在 $[L,U]$ 上令 $g$ 的两端为 $+1$，在 $(p,q)$ 上为 $-1$，区间以外为零，选取
$$
 2(\Phi(q)-\Phi(p))=\Phi(U)-\Phi(L),\qquad
 2(\varphi(p)-\varphi(q))=\varphi(L)-\varphi(U).
$$
于是 $g$ 关于 $\varphi(x)\,dx$ 的零阶和一阶矩均为零。由首式解出递增函数 $q(p)$，代回第二式，左边导数为 $2(q-p)\varphi(p)>0$。在 $.4775614$ 和 $.4775616$ 处跨过右端值，此时 $1.36319228<q<1.36319274$。分部积分给出
$$
 \theta=2\int_L^U x^2g(x)\varphi(x)\,dx
 =2\big(L\varphi(L)-U\varphi(U)-2p\varphi(p)+2q\varphi(q)\big)>.2573.
$$
令
$$
 K(t)=2\int_L^U (x-t)_+g(x)\varphi(x)\,dx
     =2\int_L^U (t-x)_+g(x)\varphi(x)\,dx.
$$
$K$ 在 $(L,U)$ 外为零。区间内 $(K(t)/t)'=2t^{-2}\int_L^t xg(x)\varphi(x)\,dx$，先正后负。最大值点 $\tau\in(p,q)$ 满足 $\varphi(\tau)=2\varphi(p)-\varphi(L)$，有
$$
 0\le K(t)/t\le 2\big(2\Phi(p)-\Phi(L)-\Phi(\tau)\big)<.1462 \qquad(t>0).
$$
在正半轴内部把 $F$ 写成仿射项减去 $\int(x-t)_+\,d\mu(t)$。对 (1) 用偶权重 $g(|x|)$，得
$$
 .1462\int_{(L,U)}t\,d\mu(t)\ge\int K(t)\,d\mu(t)
 =-2\int_L^U Fg\varphi\,dx\ge\theta\lambda-b/2-o(1). \tag{9}
$$
若 $b\le1.01$，则右边为正，严格折点必存在。将 (8)、(9) 代入 (7)，用 $(Y-U)/\sqrt n\to1$ 及 $\theta>.2573$，可得
$$
 d-v/2\ge\frac v{2n}+\gamma\lambda-c-o(1),\qquad
 \gamma=\frac{.856}2+\frac{.2573}{2\cdot .1462},\qquad
 c=\frac{.505}2+\frac{.505}{2\cdot .1462}.
$$
因为 $\gamma>1.30$，$v/n\le2+o(1)$，右边至少为 $1+4\gamma-c+\gamma s/n-o(1)$。常数项大于 $4.24$，证明 (2)。

## 4　折点个数与增长区间上的极限

设 $I=[\alpha,\beta]\subset[0,\infty)$ 固定，$\alpha<\beta$，其中有 $k$ 个内点为严格折点。在长为 $h$ 的任一仿射区间上，$F-C-\lambda(1-x^2)$ 的绝对值积分至少为 $\lambda h^3/16$。只要用两端各四分之一为 $+1$、中间一半为 $-1$ 的权重积分即可。将 $I$ 分为 $k+1$ 段，应用凸性后再计入负半轴，由 (1) 得
$$
 (k+1)^2(b+o(1))\ \ge\
 \frac{\lambda\varphi(\beta)}4(\beta-\alpha)^3. \tag{10}
$$
这在 $\lambda\to\infty$ 时给出定理中的个数下界。

现在设 $s/n\to\infty$，则 $\lambda\sim s/n$。取 $T=\sqrt{2\log\lambda}$，令
$$
 G(y)=\frac{C+\lambda-F(Ty)}{\lambda T^2}.
$$
对每个固定 $0<\rho<1$，由 (1) 在 $|x|\le \rho T$ 上取密度的最小值，
$$
 \int_{-\rho}^\rho|G(y)-y^2|\,dy=O(\lambda^{\rho^2-1}/T^3)=o(1).
$$
$G$ 在所考察区间内为凸函数，因此它及左右导数分别在 $(-1,1)$ 的紧子区间上一致趋于 $y^2$ 和 $2y$。具体地，在略大的紧区间上，取 $h$ 在 $[\epsilon,2\epsilon]$ 均匀平均，利用
$$
 2G(y+h)-G(y+2h)\le G(y)\le (G(y-h)+G(y+h))/2.
$$
先令 $n\to\infty$，再令 $\epsilon\downarrow0$ 就得到函数值的一致收敛。左右导数再用两侧割线夹逼。

故对任意 $0<\alpha<\beta<1$，比较端点左右斜率后分段求和，得到
$$
 \frac{\mu([\alpha T,\beta T])}{\lambda T}\to 2(\beta-\alpha),\qquad
 \frac{\int_{[\alpha T,\beta T]}t\,d\mu(t)}{\lambda T^2}
 \to \beta^2-\alpha^2 . \tag{11}
$$
第二式只须在第一式中分段用端点夹住 $t/T$，端点原子单独归一化后趋于零。若改取 $T=1$，则由 (1) 同理得 (11) 对一切固定 $0<\alpha<\beta<\infty$ 成立。

回到 $T=\sqrt{2\log\lambda}$。由于 $T=o(\sqrt n)$，将 (7) 中的积分限制在 $[\alpha T,\beta T]$ 并用 $F(0)\ge v$，即得
$$
 \liminf\frac{d-v/2}{\lambda\log\lambda}\ge\beta^2-\alpha^2.
$$
令 $\alpha\downarrow0,\ \beta\uparrow1$，即得 (3)。这个估计控制的是单杯积秩超过 $v/2$ 的量，不能直接推出 $v$ 与 $n$ 成正比。

## 5　总秩与奇次维数的次阶限制

继续假定 $s/n\to\infty$，$b\le B_0$。式 (11) 前的函数及导数收敛，在固定尺度和增长尺度分别给出
$$
 F(0)=v+\lambda+o(\lambda),\qquad
 -F'_+(\beta T)=(2\beta+o(1))\lambda T\quad(0<\beta<1).
$$
设 $a=F(0)/(2\lambda Y)$。对 $0<x<Y$，凹性给出
$$
 -F'_+(x)\le\frac{F(x)}{Y-x}\le \frac{2\lambda a}{1-x/Y}.
$$
取 $x=\beta T$ 再令 $\beta\uparrow1$，即得 $\liminf a/T\ge1$。这已给出 $v\ge(2-o(1))\lambda\sqrt{2n\log\lambda}$。为证 (3a) 只须考虑 $a\le T$ 的子列，因
$$
 \frac{v}{2\lambda\sqrt n}=a(1+1/n)+O(1/\sqrt n).
$$
在所考虑的子列上 $a\sim T$。取 $u_0=(\log 2)/2$ 及任意固定 $R>1$，写
$$
 E(y)=\frac{a^2}{\lambda}
 \left[F(a+y/a)-C-\lambda\left(1-(a+y/a)^2\right)\right]
 \qquad (-u_0\le y\le R).
$$
由上述割线界，$E'_+(y)\ge 2y-O_R(a^3/Y)=2y-o(1)$。因此 $E(y)-y^2+\epsilon_n y$ 非减，其中 $\epsilon_n\to0$。令 $m_R$ 为测度 $e^{-y}\,dy$ 在 $[-u_0,R]$ 上的中位数。对这个非减函数乘 $\operatorname{sgn}(y-m_R)$ 积分，结果非负，于是
$$
 \int_{-u_0}^R|E(y)|e^{-y}\,dy
 \ \ge\ \int_{-u_0}^R y^2\operatorname{sgn}(y-m_R)e^{-y}\,dy-o(1).
$$
在 (1) 中只取 $|x|\in[a-u_0/a,a+R/a]$，此处 $\varphi(a+y/a)=\varphi(a)e^{-y}(1+o(1))$，得到
$$
 B_0+o(1)\ge\frac{4\lambda\varphi(a)}{a^3}
 \left(\int_{-u_0}^R y^2\operatorname{sgn}(y-m_R)e^{-y}\,dy-o(1)\right).
$$
令 $R\to\infty$ 时，$m_R\to -u_0+\log2=u_0$。这解释了左端点 $-u_0$ 的选择，极限符号在此区间上恰好与 $y^2-u_0^2$ 的符号相同。括号中积分趋于
$$
 I=2(u_0^2+2u_0+2)e^{-u_0}-(u_0^2-2u_0+2)e^{u_0}
   =2\sqrt2\log 2,
$$
这由 $\int_m^\infty y^2 e^{-y}\,dy=e^{-m}(m^2+2m+2)$ 得到。先对充分大且固定的 $R$ 取对数并取下极限，再令 $R\to\infty$，利用 $6\log a=3\log\log\lambda+3\log 2+o(1)$，得到
$$
 \liminf (a^2-2\log\lambda+3\log\log\lambda)
 \ge 2\log(4I/B_0)-\log(2\pi)-3\log 2 .
$$
这就证明了 (3a)。

**对五块总秩的推论。** 按[中央符号稿](MOMENT15.md)的定义，$L_3$ 是在余维至多三的方向子空间上，第二至六列发出的五块杯积收缩归一化总秩的最小值。由该稿式 (2) 及 $A=v+O(\sqrt n)$，
$$
 \ell\ge \tfrac32v-O(\sqrt n),\qquad L_3\ge 2v-O(\sqrt n).
$$
因此只要 $s/n\to\infty$，保持 $\lambda$ 的原定义，上式 (3a) 中仅把分子里的 $v$ 换成 $2\ell/3$ 或 $L_3/2$ 仍然成立。确实，取平方前归一化的误差为 $O(1/\lambda)$，而所需的比较值只有 $O(\sqrt{\log\lambda})$。特别地，
$$
 L_3\ge (4-o(1))\frac{s}{\sqrt n}\sqrt{2\log(s/n)}.
$$

**对奇次维数的推论。** 在相同条件下，
$$
 \boxed{\displaystyle
 \liminf\left(\frac{n^3}{s^2}-\log n+4\log\log n\right)
 \ge\log\frac{8I^2}{\pi B_0^2}.}\tag{12}
$$
事实上，[中央符号稿](MOMENT15.md)式 (6) 给出 $v\le 2n+O_{B_0}(\sqrt n)$，故由上述主项估计或[秩分布稿](PROFILE.md)第 5 节知 $s\sqrt{\log n}/n^{3/2}$ 的上极限至多为 1。只须考虑该比例趋于 1 的子列，其余任何与 1 保持正距离的子列上 (12) 左边趋于正无穷。这时
$$
 \frac{v^2}{4n\lambda^2}\le \frac{n^3}{s^2}+o(1),\quad
 2\log\lambda=\log n-\log\log n+o(1),\quad
 \log\log\lambda=\log\log n-\log2+o(1).
$$
代入 (3a) 即得 (12)。当 $B_0=1.01$ 时，(3a) 与 (12) 的右端分别大于 $.181$ 和 $2.261$。

[复算程序](central16_check.py)用有理数包住正态密度和积分，检验第 3 节的数值及第 4 节的局部积分常数、第 5 节的两个对数下界，并在若干维数的对称生成项上核对 (7) 中的面积等式。
