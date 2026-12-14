# 占盒问题：只告诉你每个球落在哪一半
## Conditioning on one bit in the occupancy problem

*候选证明，未经外审或形式化。第 5 节含一段标准库整数与分数复算。*

**Abstract.** Throw $`s`$ balls into $`2q`$ equal boxes and count empty boxes. Reveal for each ball the half containing its box. For $`q\ge2`$ and $`s\ge3`$, the **harmonic mean** across these observations of the conditional exponential moment, at any positive argument, is at least the exponential of the unconditional mean times that argument. This fails for two balls. The result evaluates the entire upper profile from rare-projection repair for binary tables. The bound is the ordinary one for one *more* missing row, clipped at the unavoidable floor.

这个问题的反常之处是：先在每个条件分布里取指数矩，最后用的是调和平均。如果揭露全部落点，所需不等式的方向正好倒转。只告知每个球在左半还是右半时，答案取决于至少有几个球。证明中要比较两笔波动：揭晓左右以后还剩下的条件方差，以及刚刚揭晓的条件均值的方差。

## 1. 门槛恰为三个球

$`s`$ 个球独立均匀落在 $`2q`$ 个盒子，$`Z`$ 为**空盒**数，$`J`$ 为左半区的球数。给定每球的半区后，$`Z`$ 的条件律只依赖 $`J`$。所有对数为自然对数。

**定理 1.** 对整数 $`q\ge2,s\ge3`$ 和实数 $`\theta>0`$，
$$
 \boxed{\displaystyle
 \left(E\frac{1}{E(\exp(\theta Z)\mid J)}\right)^{-1}
          \ge \exp(\theta E Z).}                                      \tag{1}
$$
$`s=0,1`$ 时恒等；$`s=2`$ 时对充分大 $`\theta`$ 不成立。

为看应用，令 $`D_q(j)`$ 是 $`j`$ 个球在 $`q`$ 盒的非空数，$`R_j=1/E\exp(-\theta D_q(j))`$。写
$$
 M_s=E_{J\sim{\rm Bin}(s,1/2)}R_J R_{s-J},
 \qquad f_p(s)=p[1-(1-1/p)^s].
$$
非整数 $`s`$ 按相邻整数点线性插值 $`\log M_s`$ 和 $`f_p(s)`$。因 $`E Z=2q-f_{2q}(s)`$，(1) 即
$$
              \log M_s\le\theta f_{2q}(s).                            \tag{2}
$$
两个球分别落在两半的概率为 $`1/2`$，此时必占两盒；故 $`M_2\ge e^{2\theta}/2`$ 而 $`f_{2q}(2)<2`$。下文用 [R，修复最罕见的投影](repairing-rare-projections-at-the-last-orders-of-independence.md) §§5–6 已证的两种情形：$`s=3`$ 的导数证书对任意整数 $`q\ge2`$ 成立；$`q=2`$ 的递推从 $`s=3`$ 起一直有效。故只剩 $`s\ge4,q\ge3`$，这里不要求 $`q`$ 为二的幂。

**推论 2.** [R] 的整条修复上界精确为
$$
 B_q(x):=\sup_{\theta>0}\frac{\log M_{2x}}{2\theta}
        =\max\{1,\tfrac12 f_{2q}(2x)\}\qquad(x\ge1).                  \tag{3}
$$
确实，$`2x\le3`$ 是 [R] §5，其余用 (2) 插值以及 $`\theta\downarrow0`$ 的极限。特别，固定 $`r\ge2`$，记 $`L=2^{n-r},q=2^{r-1}`$。$`n\times b`$ 随机二进制表要求任意 $`n-r`$ 行联合精确均匀，在支撑中最坏的一张也可把不同列数控制在
$$
          \max\{L,\ (L/2) f_{2q}(2b/L)\}+o(L)
$$
以内，$`b/L`$ 在 $`[1,\infty)`$ 任一紧段。这由 [R] 定理 1 直接给出。若 $`n=2^m`$，同一上界适用于每张表单独实现的二输入布尔门数，导线与扇出免费。这里算准的是**修复法的上界函数**，并未把最坏支撑的最优值等同于它。

## 2. 一个截点，两个检验

在 $`q`$ 盒时记空盒数为 $`Z_j=q-D_q(j)`$，置
$$
 a=1-1/q,\quad b_0=(1+a)/2,\quad
 F_j(z)=E(1+z)^{Z_j}=\sum_{i=0}^q\binom qi z^i(1-i/q)^j .
$$
末式按一组指定空盒展开，含 $`0^0=1`$。固定 $`z=e^\theta-1`$ 后 $`\log F_j(z)`$ 关于 $`j`$ 离散凸，由 Cauchy 不等式立得。又 $`F_{j+1}=F_j-zF'_j/q`$，所以
$$
               u^q F_{j+1}(1/u)=\frac uq (u^q F_j(1/u))'.
$$
由 $`F_0=(1+z)^q`$ 和 Rolle 定理，左端多项式的根均在 $`[-1,0]`$。故 $`F_j(z)=\prod_{i=1}^q(1+p_i z)`$，其中 $`0\le p_i\le1`$，$`Z_j`$ 可按独立 Bernoulli 之和计算。单项在 $`\theta`$ 处的对数矩二阶导为
$$
 \frac{p_i(1-p_i)e^\theta}{(1-p_i+p_i e^\theta)^2}
                   \ge p_i(1-p_i)e^{-\theta}.
$$
置 $`\psi(u)=u-1+e^{-u}`$。两次积分给出
$$
  \log F_j(e^\theta-1)\ge \theta q a^j+\psi(\theta) v_j,\qquad
  v_j={\rm Var}(Z_j)
      =q a^j+q(q-1)(1-2/q)^j-q^2 a^{2j}.                              \tag{4}
$$
方差由一盒和两盒事件直接计算。还有一个有用的下界
$$
       v_j\ge q a^j\Pr\{{\rm Bin}(j,1/q)\ge2\}.                        \tag{5}
$$
将 (4) 除以 $`q a^j`$，得
$`1-a^j[1+(q-1)(1-(1-(q-1)^{-2})^j)]`$，方括号不超过 $`1+j/(q-1)`$。

在两半中记
$$
 \begin{split}
 Y_j&=q(a^j+a^{s-j}),\quad V_j=v_j+v_{s-j},\quad
 c=\lfloor s/2\rfloor,\\
 \mu&=E Y_J=2q b_0^s,\quad \Delta=\mu-Y_c,\qquad
 W={\rm Var}(Y_J)=2q^2[((1+a^2)/2)^s+a^s]-\mu^2.
 \end{split}
$$

**引理 3.** 取 $`T>0`$。设在一个以 $`s/2`$ 为中心的闭区间内，$`V_J\ge v\ge0`$，该区间的概率至少为 $`p`$。若
$$
 \tfrac12 T^2 e^{T\Delta} W\le p(1-e^{-\psi(T)v}),                    \tag{6}
$$
并且以下两式至少有一个成立：
$$
 \psi(T)V_c\ge T\Delta,\qquad
      \log(1+(e^T-1)Y_c)\ge T\mu ,                                 \tag{7}
$$
则 (1) 对所有 $`\theta>0`$ 成立。

**证明。** 令 $`A_j=\log[F_j(e^\theta-1)F_{s-j}(e^\theta-1)]`$。由于离散凸性，$`A_j\ge A_c`$。对 $`\theta=T`$，(7) 保证 $`A_c\ge T\mu`$：前一式用 (4)，后一式只留两个 $`F`$ 乘积的常数项和一次项。

对 $`\theta\ge T`$，$`A_c/\theta`$ 关于 $`\theta`$ 不减，因为 $`A_c`$ 是原点为零的对数矩函数。于是 $`A_J\ge\theta\mu`$。对 $`0<\theta\le T`$，置 $`B=e^{-\theta(Y_J-\mu)}`$。由 (4)，
$$
  E e^{\theta\mu-A_J}
    \le E B-E[B(1-e^{-\psi(\theta)V_J})]
    \le 1+\tfrac12\theta^2 e^{\theta\Delta} W
                       -p(1-e^{-\psi(\theta)v}).
$$
正误差按 Taylor 二阶余项，因为 $`Y_J\ge Y_c`$；负项用了 $`B`$ 在中间区间的条件均值不小于全均值，后者至少一。最后 $`\psi(\theta)/\theta^2`$ 递减（写成 $`\int_0^1(1-u)e^{-\theta u}\,du`$），$`(1-e^{-w})/w`$ 亦递减，故 (6) 对所有较小参数仍成立。证毕。

## 3. 至少 64 盒、每盒平均至多八球

令
$$
 t=\frac{s}{2q},\quad \delta=(2q-1)^{-2},\quad
 C=2q^2\delta,\quad A=-q\log a.
$$
用到的估计是
$$
 \begin{split}
 Y_c&=\mu(1-\delta)^{\lfloor s/2\rfloor}\ge 2q e^{-At},\\
 \Delta&\le C t e^{-t},\qquad
 \mu/Y_c\le\exp\{t/(4(q-1))\},\\
 W&=\mu^2[( (1+\delta)^s+(1-\delta)^s )/2-1]
             \le 2 C^2 t^2 e^{-(2-2q\delta)t}.                     \tag{8}
 \end{split}
$$
首式由 $`a/b_0^2=1-\delta`$ 与算、几何均值给出；第二行用 $`\mu\le2q e^{-t}`$ 及 $`-\log(1-\delta)\le\delta/(1-\delta)`$。末式取二项展开的二次以上部分，以 $`(s\delta)^2 e^{s\delta}/2`$ 估计。

在本节设 $`q\ge32,t\le8`$，取 $`T=2`$。此时
$$
   C<0.52,\qquad 2q\delta<0.02,\qquad A<1.02,\qquad \psi(2)>9/8.
$$
第三式也可用 $`A\le1+1/(2(q-1))`$。取中心区间 $`s/4\le J\le3s/4`$，其概率至少 $`5/8`$：$`s\ge11`$ 用 Chebyshev，$`4\le s\le10`$ 用二项分布直接相加。

置 $`u=t^2 e^{-1.98t}<0.14`$。由 (8)，(6) 左端小于 $`1.6u`$。我们验证区间内
$$
                            V_j\ge 5u.                               \tag{9}
$$
若 $`t\le1`$，在 (5) 只数恰中两次一项，则
$$
 \begin{split}
 V_j &\ge \frac{\binom j2+\binom{s-j}2}{q}a^{3s/2}
      \ge \frac{q}{2} t^2 e^{-3.06t}
      \ge 16 e^{-1.08}u>5u .
 \end{split}
$$
若 $`t\ge1`$，两个半区各有至少 $`\lceil q/2\rceil`$ 个球，这么多次以 $`1/q`$ 为概率的试验至少中两次的概率不小于
$`(1/8-1/(4q))e^{-1.02/2}>0.07`$，仍是只数两次。因此
$$
      V_j\ge0.07Y_j\ge 0.14q e^{-1.02t}\ge5u
$$
（$`e^{0.96t}/t^2`$ 在 $`2/0.96`$ 取极小）。由 (9)，(6) 右端至少
$`(5/8)5u/(1+5u)>1.6u`$。

验 (7) 第一式即可。若 $`t\le1`$，在中心 $`c`$ 把上面的恰中两次估计中 $`a^{3s/2}`$ 换成 $`a^s`$，因为实际指数为 $`2j-2`$。故
$$
 \psi(2)V_c\ge(9/16)qt^2e^{-2.04t}
                      >1.04te^{-t}\ge2\Delta .
$$
中间严格号只需在 $`t=2/q,1`$ 两端检查 $`qt e^{-1.04t}`$ 的较小值。若 $`1\le t\le8`$，由 (8)，$`2\Delta/Y_c\le2(e^{8/124}-1)<0.14`$；而中心两半都至少有 $`q`$ 球，由 (5)
$$
              V_c/Y_c\ge 1-e^{-1}(1+q/(q-1))>0.24 .
$$
这就证明了本节范围的 (1)。

## 4. 大球数

本节处理 $`q\ge4,t\ge8`$ 以及 $`q=3,t\ge16`$。取 $`T=t`$，中心区间不变。由 (5)，区间内 $`V_j\ge 0.8 Y_c`$，因为半区各至少有 $`4q`$ 球，而
$`e^{-4}(1+4q/(q-1))<0.2`$。

先看 (7)。若 $`q\ge2t+1`$，则 $`\Delta/Y_c\le e^{1/8}-1`$，用 $`\psi(t)\ge t-1`$ 即得第一式。若 $`q<2t+1`$，则
$$
 t\mu\le 2t(2t+1)e^{-t}<0.1,\qquad
 (e^t-1)Y_c\ge 2q(e^t-1)e^{-1.22t}\ge 2t\mu ,
$$
因为 $`A\le3\log(3/2)<1.22`$ 且 $`(e^t-1)e^{-0.22t}\ge 2t`$。由 $`\log(1+w)\ge w/(1+w)`$ 和单调性得第二式。

为便于核验 (6) 中的指数，列出两组余量。取 $`v=0.8Y_c,p=1/2`$。记 $`U`$、$`L`$ 分别为 (6) 左右两端，则
$$
\begin{array}{c|c|c}
    & U\text{ 的上界}& L\text{ 的下界}\\ \hline
 q\ge4,\ t\ge8 &0.45t^4e^{-1.83t} &11.2e^{-1.16t}\\
 q=3,\ t\ge16 &0.53t^4e^{-1.76t} &18e^{-1.22t}.
\end{array}                                                        \tag{10}
$$
第一行用 $`C\le0.66,\ 2q\delta\le0.17,\ A\le4\log(4/3)<1.16`$；第二行用 $`C=0.72,\ 2q\delta=0.24,\ A<1.22`$。由 (8)，两行均有 $`e^{t\Delta}\le1.02`$。下界用
$$
 L\ge \tfrac14\min\{1,0.8(t-1)2q e^{-At}\},
$$
再分别将前面因子中的 $`t-1`$ 取为 7 和 15。表中上界除以下界在两行的左端点均小于一，且随后递减。由引理 3 完成本节。

## 5. 剩余有限区间的有理数证书

只有 $`3\le q<32`$ 且 $`4\le s\le16q`$，以及 $`q=3,49\le s\le96`$ 需另验，边界略有重叠。第一段取 $`T=2,H=9/8,B=6`$，第二段取 $`T=4,H=3,B=48`$，使得 $`\psi(T)\ge H`$ 且 $`e^T-1\ge B`$。式 (7) 只要
$$
             HV_c\ge T\Delta\quad\text{或}\quad
                 B Y_c/(1+B Y_c)\ge T\mu .
$$
对 (6)，从中心起逐对扩大区间，用该区间上的最小 $`V_j`$ 及二项概率，直到通过。由 $`e^{T\Delta}\le(1-T\Delta/4)^{-4}`$（$`T\Delta<4`$）及 $`e^u\ge1+u+u^2/2`$，以下检查全在整数与有理数上进行，没有按 $`\theta`$ 取网格。

```python
from fractions import Fraction as F
from math import comb

checked = 0
for q in range(3,32):
    a = 1-F(1,q)
    b = (1+a)/2
    h = 1-F(2,q)
    end = 96 if q==3 else 16*q
    var = [q*a**i+q*(q-1)*h**i-q*q*a**(2*i)
           for i in range(end+1)]
    for s in range(4,end+1):
        j = s//2
        mu = 2*q*b**s
        Y = q*(a**j+a**(s-j))
        D = mu-Y
        W = 2*q*q*(((1+a*a)/2)**s+a**s)-mu*mu
        T,H,B = (4,3,48) if q==3 and s>48 else (2,F(9,8),6)
        assert 0 <= T*D < 4
        assert (H*(var[j]+var[s-j]) >= T*D or
                B*Y/(1+B*Y) >= T*mu)
        count, v = 0, q
        for i in range(j,-1,-1):
            count += comb(s,i)*(1 if 2*i == s else 2)
            v = min(v,var[i]+var[s-i])
            u = H*v
            if T*T*W/2 <= (1-T*D/4)**4 * F(count,2**s) * (1-1/(1+u+u*u/2)):
                break
        else:
            raise ValueError(q,s)
        checked += 1
print(checked)
```

标准 Python 3（不关闭断言）实跑输出 7849，恰为上述整数参数对的总数。至此 (1) 及推论 2 得证。$`\square`$

## 6. 条件方差为什么重要

若把 (4) 的条件方差项删掉，只留 $`A_j\ge\theta Y_j`$，则要证的充分条件会变成 $`E e^{-\theta(Y_J-\mu)}\le1`$；而只要 $`s\ge2`$，严格凸性就给出反例。这里不需要每个半区都能单独支付揭晓左右产生的波动。只要在中心一带收回够多就行，因为指数权偏向的恰是中心。这个方向也解释了为什么可以用短的有理数证书同时覆盖所有的正实参数。
