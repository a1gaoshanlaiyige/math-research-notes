# A logarithmic scale between the fifth and sixth feedback terms
## Compensation in a Gaussian tail and a moving transition

*Research draft using [D] for projection estimates and [F] for a channel realization. No external review or priority claim.*

> **导读**　四次损失以后，五次系数为零，剩下的是否就只有六次大小？不一定。这里最便宜的修正要等到得分非常大时再做。越往远处，每单位修正越便宜，但能用的机会也越少。两者平衡的位置在 $`\sqrt{2\log(1/\lambda)}`$ 附近。
>
> 我们把整个二阶修正化为一个确定性分数背包，所需的量是一个高斯变量的绝对值。近似误差小到足以看见任意固定次的逆对数修正。得到的严格正解析信道例子中，余项等价于一个正常数乘 $`|\lambda|^5/\sqrt{2\log(1/|\lambda|)}`$。再轻推一个相关坐标，最佳修正区间就从尾端移向内部；转折点自身还有一层更窄的过渡窗。
>
> 这里的“四次、五次、六次”说的是改变信道时，对数项系数如何变化。码长的极限已经先取完。

### 1. Main statements

Use the following triangle in $`\mathbb R\times\mathbb R^2`$:

```math
 \mathcal B_\eta=
       \operatorname{conv}\big\{(b_-,(0,1)),(b_+,(1,\eta)),(b_+,(2,\eta))\big\},
 \qquad b_-<b_+,\quad 0\le\eta\le\eta_0<1.                           \tag{1}
```

The b values and $`\eta_0`$ are fixed; all error estimates in the main approximation are uniform on this closed parameter interval. We give the continuous experiment first.

Use $`X_0\sim\gamma`$, scalar Brownian motion B and standard two-dimensional Brownian motion W in a common filtration; $`\gamma,\varphi,\Phi`$ are standard normal law, density and CDF. For small real $`\lambda`$ allow arbitrary predictable $`(b_t,u_t)\in\mathcal B_\eta`$ with

```math
 dX_t=-X_t\,dt/2+dB_t,\qquad
 dY_t=dW_t-\lambda X_t u_t\,dt,\quad Y_0=0,\qquad
 d[W,B]_t=\lambda u_t\,dt .
```

Only Y is public. A hat at t denotes conditional expectation given its history through t. Write

```math
 \begin{split}
 g(x)&={\bf1}_{|x|<1},\qquad b^0(x)=b_-g(x)+b_+(1-g(x)),\\
 \langle f\rangle&=T^{-1}\int_0^T E f_t\,dt,\qquad
 \|f\|^2=\langle |f|^2\rangle,\qquad m_t=\widehat{X_tu_t}_t,\\
 D_b&=\langle |b_t-b^0(X_t)|\,|1-X_t^2|\rangle,\qquad
 D_T=D_b+\lambda^2\|m\|^2/2,\qquad
 \Delta(\lambda,\eta)=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                          \tag{2}
```

As in [D, *Which output directions determine the fourth-order feedback cost?*](which-output-directions-determine-the-fourth-order-feedback-cost.md), the infimum is over experiments and the limit is the supremum in T. By reflection of Y take $`\lambda>0`$; for signed parameters replace it in the conclusions by its absolute value.

For $`w>0,\ a=e^{-w/2}`$, let

```math
 \begin{split}
 T_w f(x)&=E f(ax+\sqrt{1-a^2}\,N),\qquad N\sim\gamma,\qquad
 K_w^f=(\partial_x-x)T_w f,\\
 f_i(x)&=x g(x),\qquad f_o(x)=x(1-g(x)),\qquad H=f_i+\eta f_o,\\
 q_w(f)&=2\varphi(1)(T_w f)(1),\qquad q_w=q_w(H),\\
 C_4(\eta)&=\frac{1+(1-\eta)^2}{2}\int_0^\infty q_w^2\,dw,\qquad
 \sigma_\eta^2=(1+(1-\eta)^2)\int_0^\infty q_w(f_o)^2\,dw,\\
 D_\eta(x)&=-\int_0^\infty q_w K_w^H(x)\,dw,\qquad
                  r_\eta(x)=D_\eta(x)/x \quad (x\ge1).
 \end{split}                                                          \tag{3}
```

The letters i and o mean inside and outside. On the positive half of the outer region form the fractional knapsack

```math
 \mathcal K_\eta(h)=\min_{0\le v\le1}
       \left\{\int_1^\infty D_\eta(x)v(x)\,d\gamma(x):
                                    \int_1^\infty xv(x)\,d\gamma(x)=h\right\},
          \quad 0\le h\le h_*:=\varphi(1)/2 .                        \tag{4}
```

Use measurable v and extend the value constantly for $`h>h_*`$. Which slots to fill is decided by the **ratio** $`r_\eta`$.

**Theorem 1.** For $`\delta=1/32`$,

```math
 \boxed{\displaystyle
 \Delta(\lambda,\eta)=C_4(\eta)\lambda^4+
     \lambda^4 E\,\mathcal K_\eta(\lambda\sigma_\eta |N|)
                          +O(\lambda^{5+\delta}).}                  \tag{5}
```

In particular, setting $`R=\sqrt{2\log(1/\lambda)}`$,

```math
 \Delta(\lambda,\eta)-C_4(\eta)\lambda^4
       \sim \lambda^5\sigma_\eta\sqrt{2/\pi}\,
                                 \min_{1\le x\le R}r_\eta(x)         \tag{6}
```

uniformly in $`\eta`$. We do not have to solve a filtering equation to evaluate the expectation in (5).

Use constants

```math
 \mu=\int_{-1}^1 x^2\,d\gamma(x),\quad c=\varphi(1),\quad
 D=4c^2\mu,\quad E_2=\tfrac{4c^2}3(\mu+4c),\quad
 k_\eta=\int_0^\infty e^{-w/2}q_w\,dw .
```

These are strictly positive. In particular at $`\eta=0`$, with $`S=\sigma_0 |N|`$,

```math
 \begin{split}
 \Delta(\lambda,0)-C_4(0)\lambda^4
  =\lambda^5\left[
     \frac{D\,E S}{R}
    +\frac{E[S\{D\log(S/\varphi(0))+E_2-D\}]}{R^3}
    +O(R^{-5})\right].
 \end{split}                                                          \tag{7}
```

The value of the logarithmic integrand at zero is interpreted by continuity. If $`\eta\to0`$ and $`\eta R^2\to c_0<\infty`$, then

```math
 R \min_{1\le x\le R}r_\eta(x)
       \longrightarrow
 \begin{cases}
 D+k_0 c_0,& k_0 c_0\le D,\\
 2\sqrt{D k_0 c_0},& k_0 c_0>D .
 \end{cases}                                                          \tag{8}
```

For $`\eta\to0`$ and $`\eta R^2\to\infty`$ the minimum is equivalent to $`2\sqrt{D k_0\eta}`$.

There is a second transition within (8). We give its scale via the slope of the actual price; an equivalent centering in $`\eta`$ is given in §7.

**Theorem 2.** Suppose $`\eta\to0`$ with $`R^4 r_\eta'(R)\to\xi\in\mathbb R`$. Then

```math
 \frac{R^5}{\lambda^5}
       \left(\Delta(\lambda,\eta)-C_4(\eta)\lambda^4
                    -\lambda^5 \sigma_\eta\sqrt{2/\pi}\, r_\eta(R)\right)
                  \longrightarrow E\,J_\xi(\sigma_0|N|),             \tag{9}
```

where

```math
 \begin{split}
 v&=-\xi/(2D),\qquad
 l(s)=\operatorname{arsinh}\big(se^v/(2\varphi(0))\big),\\
 J_\xi(s)&=\varphi(0)\int_{v-l(s)}^{v+l(s)}
                                     (D y^2+\xi y)e^{-y}\,dy .
 \end{split}
```

The signed correction in (9) is relative to the price at R, not to the unconstrained minimum.

**Coding consequence.** In [F, *A fifth-order cusp in the logarithmic feedback gain*](a-fifth-order-cusp-in-the-logarithmic-feedback-gain.md), §7, the three-type construction works without change for the three pairs in (1). In detail, keep its starting law $`p_*=(4,3,2,1)/10`$, its C and V, take the lower b from this law and the upper one a fixed sufficiently small increment above it. For each type and each of three equally likely output indices j, solve the three moment equations [F, (26)] with the corresponding $`(b,u)`$ in (1). These are analytic local coordinates with invertible Vandermonde Jacobian. Retain all four cyclic input shifts per type and the extra unit shift at index 2 for type 2 and index 3 for type 3. The rank-ten minor at zero increment and zero $`\lambda`$ is unchanged, so by compactness the same argument applies on the entire $`\eta`$-interval. The two centered orthonormal functions of j are the whole public nullspace. This gives jointly real analytic strictly positive $`12\times12`$ tables near $`\lambda=0`$ with rank ten, fixed capacity C, common variance $`V>0`$ and fixed extreme third moments.

Thus the coding input in [D, §1] gives for these memoryless channels, with no cost and with noiseless feedback,

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
      +\big(\tfrac12+2\varphi(1)(b_+-b_-)-\Delta(\lambda,\eta)\big)
                                                 \log n+o(\log n).
```

Here $`M^*`$ is the optimal number of equiprobable messages, with average or maximal error at most $`\varepsilon`$ and list bound d, using natural logarithms. The limit is for each **fixed channel**, arbitrary positive integer lists and compact interior ranges of error. At $`\lambda=0`$ the deficit is zero. In (7) the fifth coefficient vanishes but the remainder after the fourth term is not $`O(\lambda^6)`$; in fact it dominates every power $`5+\epsilon,\ \epsilon>0`$. We make no differentiability claim on a punctured neighborhood.

### 2. The prices and the bounds for near minimizers

In [D, (1)] the movable subspace is the first axis (identified with coordinate 1), and the fixed projection is the second axis. Try the baseline

```math
                    v(x)=(1-g(x),\,g(x)+\eta(1-g(x))).
```

For any of $`f=f_i,f_o,H`$, integration by parts on the inner interval and its complement gives

```math
                  \int K_w^f(x)v(x)\,d\gamma(x)
                                  =q_w(f)(-1,1-\eta).
```

In particular $`C_4`$ in (3) is the objective of [D, (4)] there and $`D_\eta`$ the first component of its gradient (10).

We verify $`D_\eta(x)>0`$ for $`|x|\ge1`$. Both $`q_w(f_i),q_w(f_o)`$ are positive by reflection. For $`x>0`$, $`(T_w f_i)(x)/(ax)`$ equals the probability that a three-dimensional normal with mean $`(ax,0,0)`$ and covariance $`(1-a^2)I`$ belongs to the unit ball. This follows by subtracting [F, (25)] from one, or integrating the radial normal density. The probability has strictly negative derivative by conditioning on the last two coordinates. Thus $`K_w^{f_i}<0`$ on $`[1,\infty)`$, while $`K_w^{x}=a(1-x^2)`$ there, using x in the superscript for the identity function. The result follows by evenness and $`\eta\le\eta_0<1`$. Therefore v minimizes by the first variation. In fact uniformly on $`|x|\ge1`$,

```math
                 c_1\le D_\eta(x)\le C(1+x^2)                        \tag{10}
```

for some $`c_1>0`$. The upper bound and continuity follow from [D, (9)]. For the lower bound use $`D_\eta\ge (1-\eta)^2D_0`$ there and $`D_0(x)\to D>0`$, proved directly in §5.

Write $`dV_t=dY_t+\lambda m_tdt`$ for the public innovation, a standard Brownian motion in the public filtration of Y. For $`f=f_o,H`$ use

```math
 N_t^f=\int_0^t q_{t-l}(f)(-1,1-\eta)\cdot dV_l,\qquad
                  \mathcal R^2=\|m_2-\lambda N^H\|^2+\|m_1\|^2 ,
```

with $`m_1,m_2`$ denoting the component processes. In particular $`N_t^{f_o}`$ has a centered normal law with variance tending to $`\sigma_\eta^2`$, the variance error $`O(e^{-t})`$ uniformly.

For general actions project u to the correct face, obtaining $`u^\#=v(X)+(h,0)`$ with $`0\le h\le1-g(X)`$. Use $`e=u-u^\#`$. We have, by [D, (15)–(16), (19)],

```math
 \begin{split}
  \|Xe\|^2+\langle |e|\rangle&\le C\sqrt{D_b},\\
 D_T&\ge\lambda^4 C_4+\lambda^4\langle D_\eta(X) h\rangle
                   +D_b/2+\lambda^2\mathcal R^2/4
                   -C(\lambda^{11/2}+\lambda^4/T),\\
 D_T&=\lambda^4 C_4+\lambda^4\langle D_\eta(X) h\rangle
                  +\lambda^2\mathcal R^2/2
          +O(\lambda^5\|m\|+\lambda^4/T)\qquad(b=b^0(X)).
 \end{split}                                                          \tag{11}
```

Uniformity here is direct: the bounds in [D, (9)] hold with common constants by linearity, the controls have a common bound, and the distance to the correct face is at most $`C|b-b^0|`$ with a constant from the fixed b gap.

We specify the probabilistic inputs to our estimates. Use $`\|\cdot\|_p`$ for ordinary probability norms, distinct from (2). By [D, (12)–(13)], for f above,

```math
 \begin{split}
 \widehat{f(X_t)}_t
 &=\lambda\int_0^t\left(\widehat{K_w^f(X_l)u_l}_l+
                   \widehat{T_wf(X_l)}_l m_l\right)\cdot dV_l,
                       \qquad w=t-l,\\
 \|\widehat{a(X_t)}_t-\gamma a\|_p
   &\le C_p\lambda\|a\|_{L^{2p}(\gamma)},\qquad p\ge2\text{ fixed}.
 \end{split}                                                          \tag{12}
```

For fixed tests of polynomial growth these projections are continuous in second norm in time, uniformly over policies. The term containing $`m_l`$ has second norm $`O(\lambda e^{-w/2})`$ inside the integrand by fourth moments. The deviation on replacing $`\widehat{K_w^f v}_l`$ by its normal mean is bounded in second norm by

```math
             C\lambda B(w),\qquad B(w)=e^{-w/2}(1+w^{-3/8}),
                    \qquad \|K_w^f\|_{L^4(\gamma)}\le C B(w),        \tag{13}
```

by (12) at $`p=2`$ and the two jump masses in the distributional derivative of f as in [D, (9)]. In particular $`B^2`$ is integrable. None of the estimates conditions on the future innovation path.

### 3. A grid of small substitutions

For $`0<q\le h_*`$ the solution to (4) has the following form. Let $`y\ge0`$ be a q-quantile of $`r_\eta(x)`$ for the measure $`x\,d\gamma(x)`$ on $`x\ge1`$, that is, the measure strictly below y is at most q and the measure up to y is at least q. Use all entries strictly below, and a constant fraction of the tied entries to reach q. Denote this choice by $`\psi_q`$, extended by zero outside $`[1,\infty)`$. It is optimal by the identity

```math
          \mathcal K_\eta(q)=yq-\int_1^\infty
                                      (yx-D_\eta(x))_+\,d\gamma(x), \tag{14}
```

whose right side is a lower bound for any nonnegative y by pointwise comparison. The quantiles used can be bounded by a common constant, using a fixed compact interval with more than $`h_*`$ mass and (10). At zero take $`y=0,\ \psi_0=0`$. Thus $`\mathcal K_\eta`$ is nonnegative and uniformly Lipschitz, including with our extension. We have

```math
        \int \psi_q\,d\gamma\le q,\qquad
       \gamma\{x\ge1:yx>D_\eta(x)\}\le q.
```

Take a grid of multiples of $`\lambda^{1+\delta}`$ from zero up to and just including the first at least $`\lambda^{1-\delta}`$. All are below $`h_*`$ for small $`\lambda`$, and there are $`O(\lambda^{-2\delta})`$ of them. Use both signs: for $`\tau=\pm1`$, keep the following deterministic tests at all grid points q, with their corresponding y:

```math
 \begin{split}
 &|x|\psi_q(\tau x),\qquad D_\eta(x)\psi_q(\tau x),\qquad
   {\bf1}_{\tau x\ge1}(y|x|-D_\eta(x))_+,\\
 &K_w^f(x)\psi_q(\tau x)\qquad(f=f_o,H;\ w>0).
 \end{split}
```

For the three tests on the first line the maximum absolute difference between the public projection and the normal mean, over all grid points and signs, has second norm bounded by

```math
             C\lambda^{1+(1-\delta)/8-\delta}
                              \le C\lambda^{1+\delta}.              \tag{15}
```

Indeed, for each test its fourth norm is $`O(q^{1/8})`$, by the bounded eighth moments of the polynomial envelopes and the small mass under either the substitution weight or the strict inequality. Apply (12) and take the square root of the sum of squares. For the last test, at every fixed w,

```math
 \left\|\max_{q,\tau}
    \left|\widehat{K_w^f(X_l)\psi_q(\tau X_l)}_l\right|\right\|_2
     \le C B(w)
          \left(\lambda^{3(1-\delta)/4}+\lambda^{1-\delta}\right).  \tag{16}
```

Here the means cost only $`O(B(w)q^{3/4})`$ by Hölder, whereas for the deviations we just use (12)–(13) and the same cardinality bound. These estimates permit selection using the actual public record.

**Lower estimate in (5).** Take $`T\ge\lambda^{-2}`$. It suffices to consider policies with $`D_T\le\lambda^4 C_4+C_0\lambda^5`$ for a sufficiently large fixed constant, since the expectation in (5) is $`O(\lambda)`$. Then (10)–(11) give

```math
       \mathcal R=O(\lambda^{3/2}),\quad D_b=O(\lambda^5),
            \qquad \langle h\rangle=O(\lambda).
```

Consequently

```math
 \left\|\widehat{f_o(X)}-\lambda N^{f_o}\right\|
                            \le C\lambda^{5/4}.                      \tag{17}
```

To see this, apply (12) with $`u-v(X)`$ in the first term and use (13) for the rest. The averaged fourth power of the bounded difference $`u-v(X)`$ is $`O(\lambda)`$ by (11). For each lag w, conditional Jensen and Hölder thus bound the time-averaged squared error in this part of the integrand by $`C B(w)^2\lambda^{1/2}`$, where averaging over a shorter interval still divides by T. Isometry, integrating in w, gives (17).

Set $`A_t=\widehat{X_th_t}_t`$, so $`\|A+\lambda N^{f_o}\|\le C\lambda^{5/4}`$ by (17), the bound on $`\mathcal R`$, and $`\|Xe\|=O(\lambda^{5/4})`$. At time t take $`q`$ rounded down from $`\lambda |N_t^{f_o}|`$, capped at the grid maximum, and $`\tau`$ the sign of A (arbitrary at zero). By the pointwise bound behind (14),

```math
       D_\eta(X_t)h_t\ \ge\
       y\,\tau X_th_t-
            {\bf1}_{\tau X_t\ge1}(y|X_t|-D_\eta(X_t))_+ .
```

Projecting onto the current public history turns the first term into $`y|A_t|`$. By (15) we may pay the deterministic Gaussian mean for the second term with mean error $`O(\lambda^{1+\delta})`$. Replacing $`|A_t|`$ in the first by q costs the same order in time-averaged absolute mean by (17), the grid size and the normal tail (variance uniformly bounded for $`N_t^{f_o}`$). Thus

```math
       \langle D_\eta(X)h\rangle\ge
                 E\mathcal K_\eta(\lambda\sigma_\eta|N|)
                         -C(\lambda^{1+\delta}+\lambda/T).           \tag{18}
```

Here we used (14), Lipschitz continuity to remove rounding, and the exponentially fast convergence of the Gaussian standard deviation to its limit, with bounded error at small times. Insert (18) into (11) to obtain the requisite lower estimate.

### 4. Filling the grid without a residual drift

For the upper bound it is not enough merely to choose q to within one grid interval. In (11) the residual is squared but charged with only two powers of $`\lambda`$. We use the actual public projections to remove this error.

Proceed on a deterministic mesh as in [D, §5]. At the left endpoint l of a cell compute

```math
       p_l=\widehat{f_o(X_l)}_l,\qquad
       F_l^\tau=\widehat{|X_l|{\bf1}_{\tau X_l\ge1}}_l,\quad\tau=\pm1 .
```

Require $`|p_l|\le\lambda^{1-\delta}`$ and both full capacities $`F_l^\tau\ge h_*`$. Failure has probability $`O_j(\lambda^j)`$ for every fixed j by (12) with sufficiently large fixed moments, since each capacity has mean $`2h_*`$. In case of failure take u equal to v at the current score. Otherwise take the sign $`\tau`$ opposite to $`p_l`$ and the first grid point $`q\ge|p_l|`$. Write

```math
                     D_l^\circ=\widehat{|X_l|\psi_q(\tau X_l)}_l .
```

Use $`u_t=v(X_t)+(h_t,0)`$, with $`h_t`$ a function of the current score selected at the left endpoint:

* If $`D_l^\circ\ge|p_l|`$, take $`\psi_q(\tau X_t)`$ multiplied by $`|p_l|/D_l^\circ`$, using zero if both vanish.
* Otherwise mix $`\psi_q(\tau X_t)`$ and $`{\bf1}_{\tau X_t\ge1}`$, giving the latter weight

```math
           \omega_l=\frac{|p_l|-D_l^\circ}{F_l^\tau-D_l^\circ}
                       \le C|p_l| .
```

Set $`\omega_l=0`$ when no full half-axis is mixed in. Always use $`b_t=b^0(X_t)`$. These are feasible predictable controls, as the public computations use the experiment only through l; after constructing X one forms the driving W on the cell from B and independent noise using the specified bracket and complementary matrix square root. The innovation in (12) need not be constructed in advance.

The weight $`\omega_l`$ has fourth norm $`O(\lambda)`$; in fact it has second norm $`O(\lambda^{1+\delta})`$ by (15), because $`q\ge|p_l|`$ and the denominator in the second case stays bounded below. By (12) and temporal continuity we may make the mesh so fine for fixed parameters that replacing left-endpoint projections by current ones, for all the finitely many tests used in the capacity and price computations, costs at most $`\lambda^3`$ in second norm even after taking the maximum. On each successful cell the projected first drift computed at l cancels exactly. On failed cells use Hölder, the bounded fourth moments of m and the failure probability. Hence $`\|m_1\|\le C\lambda^3`$.

For the price, scaling down does not increase it. Apply (15) to the price of the grid substitution, and bound the full half-axis correction by Cauchy using the second norm of $`\omega_l`$ and (10). Failed cells have zero price. By Lipschitz continuity and the mesh estimate,

```math
       \langle D_\eta(X)h\rangle\le
               \left\langle\mathcal K_\eta
                           \big(|\widehat{f_o(X)}|\big)\right\rangle
                                      +C\lambda^{1+\delta}.         \tag{19}
```

All decisions in this argument, including the selected sign, are public on the cell; the item being assigned may of course depend on the hidden score.

For the second drift $`m_2=\widehat{H(X)}`$ and for the predictor of $`f_o`$, use the last line of the grid estimates. At the actual time of the integrand of (12), a coefficient of a selected test is already public. The contribution of the full half-axis with coefficient $`\omega_l`$ inside that integrand, before the factor $`\lambda`$, is at most $`C\lambda B(w)`$ in second norm by fourth moments. For the other correction use (16). The baseline error is handled in (13). By isometry, for $`f=f_o,H`$,

```math
        \|\widehat{f(X)}-\lambda N^f\|
                  \le C\lambda^{1+3(1-\delta)/4}.                    \tag{20}
```

No time discretization of the lag w was used. It follows that (19) is at most the expectation in (18) plus $`C(\lambda^{1+\delta}+\lambda/T)`$. Also $`\|m\|=O(\lambda)`$ and

```math
           \lambda^2\mathcal R^2=O(\lambda^{4+3(1-\delta)/2})
                                        =O(\lambda^{5+\delta}).
```

The equality in (11) gives the desired upper estimate for arbitrarily large T. Together with §3 this proves (5).

### 5. Price at a large score

Uniformly for $`0\le\eta\le\eta_0`$ the expansion is

```math
 \begin{split}
    r_\eta(x)&=B_\eta x+A_\eta/x+E_\eta/x^3+O(x^{-5}),\\
    B_\eta&=\eta k_\eta,\qquad
    A_\eta=4c^2(1-\eta)\big[(1-\eta)\mu+\eta\big]-\eta k_\eta,
               \qquad E_\eta=(1-\eta)^2 E_2 .                        \tag{21}
 \end{split}
```

This expansion can be differentiated twice with each derivative improving the error by one power. In particular $`D_0(x)\to D`$.

Here are details of the calculation. With $`\varphi_{\sqrt v}`$ the normal density of variance v, write

```math
 M(y,v)=\int_{-1}^1 t\varphi_{\sqrt v}(t-y)\,dt,\qquad M(y)=M(y,1).
```

Then $`\partial_v M=\partial_y^2 M/2`$. The function $`q_w/a=\alpha_\eta(a)`$ has, at $`a=e^{-w/2}\downarrow0`$, the expansion

```math
    \alpha_\eta(a)=2c\left[(1-\eta)\mu+\eta+
                                (1-\eta)\tfrac{2c}3 a^2+O(a^4)\right].
```

Indeed $`M'(0)=\mu,\ M'''(0)=\int_{-1}^1(t^4-3t^2)d\gamma(t)=-2c`$, and
$`M(a,1-a^2)=a\mu-a^3 M'''(0)/3+O(a^5)`$.
The identity part of H gives $`\eta k_\eta(x^2-1)`$ in $`D_\eta(x)`$. The remaining part, after changing variable $`y=ax`$, is

```math
 2(1-\eta)\int_0^x\alpha_\eta(y/x)
      \left[M(y,1-y^2/x^2)-\frac{y}{x^2}M_y(y,1-y^2/x^2)\right]dy.   \tag{22}
```

The two second-order terms from the brackets integrate to zero:

```math
                \int_0^\infty (y^2 M''(y)/2+yM'(y))\,dy=0 .
```

Finally

```math
 \int_0^\infty M(y)\,dy=c,\qquad
 \int_0^\infty y^2 M(y)\,dy=\mu/2+2c .
```

For the first integrate $`t\Phi(t)`$ over $`[-1,1]`$; for the second integrate $`t[(t^2+1)\Phi(t)+t\varphi(t)]`$ there, using integration by parts. These give exactly (21).

To justify the expansion with derivatives, on $`a\ge1/2`$ return to a as integration variable. For large x the interval $`[-1,1]`$ is far from $`ax`$; each fixed derivative of the density costs at most polynomial factors in x and $`1/(1-a^2)`$ times $`\exp(-c_2 x^2/(1-a^2))`$, for some $`c_2>0`$. This part and its first two x derivatives are exponentially small. On $`y\le x/2`$ expand the integrand of (22) in $`x^{-2}`$; $`\alpha_\eta`$ is smooth and even on $`[-1/2,1/2]`$, and the variance of M is at least $`3/4`$. The derivatives in $`x^{-2}`$ up to any fixed order are bounded by an integrable polynomial times a Gaussian tail in y. The moving boundary contributes only exponentially small terms. This proves the stated remainder and allows termwise differentiation.

### 6. An output price at infinity

First take $`\eta=0`$. The ratio $`r_0`$ is eventually strictly decreasing to zero by (21), and is bounded below on every compact interval by (10). Hence for sufficiently small q the optimal rule in (4) fills just $`x\ge x(q)`$, where

```math
                 x(q)=\sqrt{2\log(\varphi(0)/q)}
                     \qquad\bigg(\int_{x(q)}^\infty x\,d\gamma=q\bigg).
```

Integrating $`D_0(x)=D+E_2/x^2+O(x^{-4})`$ gives

```math
       \mathcal K_0(q)=q\left[
           \frac D{x(q)}+\frac{E_2-D}{x(q)^3}+O(x(q)^{-5})\right].
```

For example integrate by parts using $`\varphi'=-x\varphi`$. At $`q=\lambda S`$ one has $`x(q)^2=R^2-2\log(S/\varphi(0))`$. Restrict to $`|\log(S/\varphi(0))|\le R^2/4`$ and expand with quadratic remainder in the ratio of that logarithm to $`R^2`$. The integral of $`S(1+|\log S|^2)`$ is finite. The discarded parts contribute exponentially little in $`R^2`$ after division by $`\lambda`$, by the uniform Lipschitz bound and normal tails. Substitution into (5) proves (7).

For the general equivalent put $`p_\eta(R)=\min_{1\le x\le R}r_\eta(x)`$. It is at least $`c_1/R`$. We verify that

```math
     E\mathcal K_\eta(\lambda\sigma_\eta|N|)
               \sim \lambda p_\eta(R)\sigma_\eta\sqrt{2/\pi}.         \tag{23}
```

Pass to an arbitrary subsequence on which $`\eta`$ converges. If the limit is positive, (21) places all minimizers in a common compact interval, and the price outside it is higher. The lower bound is immediate except for the negligible tail where the cap $`h_*`$ is used. For an upper bound take an interval of fixed positive length about a minimizing point of the limiting ratio, on which the price is within any fixed positive tolerance of the minimum for all sufficiently late parameters. It has fixed positive item capacity and suffices except for a negligible normal tail. Sending the tolerance to zero proves this case.

If $`\eta\to0`$, (21) gives

```math
          p_\eta(R)\sim\min_{0<x\le R} (D/x+\eta k_0 x).             \tag{24}
```

Indeed the right side tends to zero, with its minimum at
$`x_*=\min(R,\sqrt{D/(\eta k_0)})`$, using infinity at $`\eta=0`$. Both minimizing locations tend to infinity by (10) and the bound at $`x_*`$, and the two ratios are relatively close at all diverging locations. This proves (24) and the alternatives of (8).

For fixed $`0<\epsilon<1/4`$, the item capacity above $`(1+\epsilon)R`$ is $`o(\lambda)`$. On the rest the ratio is at least $`(1-o(1))p_\eta(R)/(1+\epsilon)`$ by (24). This gives the lower bound in (23) after $`\epsilon\downarrow0`$. Conversely the interval

```math
            [(1-\epsilon)x_*,(1-\epsilon/2)x_*]
```

has item capacity much larger than $`\lambda`$, by a factor at least exponential in $`R^2`$ with a constant depending on $`\epsilon`$: use the normal density difference and $`x_*\le R,\ x_*\to\infty`$. Its price is at most $`(1+o(1))p_\eta(R)/(1-\epsilon)`$. This proves the upper estimate, since on the exceptional large values of $`|N|`$ one may use the uniform Lipschitz bound and $`p_\eta(R)\ge c_1/R`$. Thus (23) holds along all subsequences. The polynomial error in (5) is negligible on the resulting scale, proving (6).

### 7. The thinner transition

The parameter of Theorem 2 has the equivalent form

```math
       R^4\eta k_\eta-R^2 A_\eta-3 E_\eta\longrightarrow\xi          \tag{25}
```

by (21). In particular $`\eta R^2\to D/k_0`$, and this is a window of width $`R^{-4}`$ in $`\eta`$ about $`D/(k_0R^2)`$. More explicitly if
$`\eta=D/(k_0R^2)+b/R^4+o(R^{-4})`$, then

```math
             \xi=k_0 b+k'_0(D/k_0)^2-A'_0 D/k_0-3E_2 ,
```

where primes on the parameters on the right denote $`\eta`$-derivatives at zero. Conversely (25) forces this expansion.

Use

```math
       y=(x^2-R^2)/2,\qquad
       x\,d\gamma(x)=\lambda\varphi(0)e^{-y}\,dy,\qquad
       L_R(y)=R^5\big(r_\eta(\sqrt{R^2+2y})-r_\eta(R)\big)
```

on $`y\ge(1-R^2)/2`$. Uniformly on bounded y intervals,

```math
                         L_R(y)\longrightarrow D y^2+\xi y.           \tag{26}
```

Indeed $`x-R=y/R+O(R^{-3})`$ and $`r_\eta''(x)\sim 2D/R^3`$ there. In addition $`L_R`$ is uniformly bounded below and its sublevel sets at any fixed height are contained in a fixed compact interval for all large R. For verification, on $`x\in[R/2,2R]`$ one has $`r_\eta''(x)\ge c_3/R^3`$, and $`r_\eta'(R)=O(R^{-4})`$. This gives a lower bound of the form $`c_4 y^2-C|y|`$ there. For all sufficiently large x the ratio is convex by (21) and $`A_\eta\to D>0`$; the derivatives at $`R/2,2R`$ have opposite signs, negative then positive. Thus the bound at those endpoints excludes the remaining large x. Every fixed compact part of $`x\ge1`$ is excluded by (10).

Consequently for $`s_R\to s\ge0`$,

```math
     R^5\big[\lambda^{-1}\mathcal K_\eta(\lambda s_R)
                              -s_R r_\eta(R)\big]\longrightarrow J_\xi(s)
                                                                     \tag{27}
```

for nonnegative $`s_R`$. Indeed we minimize the integral of $`L_R`$ at mass $`s_R`$ in the measure $`\varphi(0)e^{-y}\,dy`$. A fixed bounded interval can supply strictly more than all the required masses with bounded price. By the sublevel assertion it suffices to optimize on a single compact set for the sequence and for the limit. Uniform convergence there bounds the change of value by the maximum price change times the mass; changing the mass costs at most a constant times its change. The limiting cheapest interval is centered at the vertex of the quadratic in (26) and its mass equation is $`2\varphi(0)e^{-v}\sinh l=s`$, giving exactly (9).

To pass to expectations let $`s_R=\sigma_\eta|N|`$. For $`0\le s_R\le e^{R^2/8}`$ one can buy the required mass on
$`[-\log(1+s_R/\varphi(0)),0]`$.
It has $`x\ge R/2`$ for large R, so the second derivative upper bound and the slope estimate give an upper bound $`C s_R[1+\log^2(1+s_R)]`$ in (27). The lower bound is $`-C s_R`$. On the remaining tail the absolute value is at most $`C R^5s_R`$ by Lipschitz continuity, whose integrated contribution tends to zero. Thus (27) passes to the expectation, and (5) finishes the proof since $`R^5\lambda^\delta\to0`$.
