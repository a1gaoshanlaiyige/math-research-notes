# The shape of the most expensive perturbation in a feedback budget
## A fourth-order coefficient and the difference between changing amplitude and changing direction

*Research draft. We use the tree formulation and deterministic estimates of [S]. No external review, formal verification or priority claim.*

> **导读**　上一份估计把指数常数算到三次项。这一阶的最坏扰动很好猜：把一个核倒过来播放，再放大一点。再往后算一项，就必须改变它的形状。
>
> 本文给出四次项的积分公式，并分出一项严格的形状收益。对手一条路就能得到这个收益。反过来，即使让对手在树上分岔，我们也能守住同一个系数。这里不能给每个可能的终点配一套不同的控制。我们只从一小段过去估计离终点有多远，再利用每次选择的最优性，把滞后的估计误差消到所需精度。

### 1. Budgets

Use the notation of [S, *The slope of a rare-event budget for feedback coding*](the-slope-of-a-rare-event-budget-for-feedback-coding.md). Write $`(f,h)`$ for integration of the product under standard Gaussian law $`\gamma`$ with density $`\varphi`$; use $`\|\cdot\|_p`$ under this law. Write $`\langle\ ,\ \rangle`$ and $`\|\cdot\|`$ for the pairing and norm in real $`L^2(0,\infty)`$ of **time**. Set

```math
 \begin{split}
 {\cal L}f&=(f''-xf')/2,\qquad D f=f'-xf,\qquad T_y=\exp(y{\cal L}),\\
 g&={\bf1}_{|x|<1},\quad H=xg,\quad U=|H|/2,\quad A=\gamma U=\varphi(0)-\varphi(1).
 \end{split}
```

Put a positive duration and a constant real input $`\beta`$ on each edge of a finite rooted tree. Starting with $`\rho_0=1`$ along each path, seek probability densities $`\rho_t`$ relative to $`\gamma`$, bounded in second norm, and measurable selectors satisfying

```math
 \begin{split}
 |u_t|\le g/2,\qquad j_t=(g+a u_t)\rho_t,\quad (x,j_t)=0,\qquad
 \frac d{dt}(f,\rho_t)=({\cal L} f,\rho_t)+a\beta_t(D f,j_t).
 \end{split}   \tag{1}
```

Here $`0<a<2`$; flux constraints hold almost everywhere and the equation in integrated form for all polynomials, including endpoints. Each common prefix has just one witness, its end state shared by all its children.

Let $`S(a)`$ be the supremum of radii S for which a witness exists on every tree with $`\int\beta^2\le S^2`$ on each path. Let $`S_{\rm path}(a)`$ use only trees with no branching. Thus the latter allows a separate witness for every piecewise constant input, knowing the entire input from the start.

The constants from [S, (2)] are

```math
 \begin{split}
 K_y&=D T_y H,\qquad q_y=(K_y,g)=2\varphi(1)T_yH(1),\qquad
 \sigma=\|q\|,\qquad c=A/\sigma^2,\qquad k=c q,\\
 S_0&=A/\sigma=\|k\|,\qquad R(y)=\sigma^{-2}\int_0^\infty q_z q_{z+y}\,dz,\\
 P(y)&=-\min\{(K_y,u): |u|\le g/2,\ (x,u)=-A R(y)\},\qquad
 \chi=\langle q,P\rangle/\sigma^2>0 .
 \end{split}   \tag{2}
```

Negating the selector interchanges this minimum and the maximum used in [S].

**Theorem 1.** For an explicit constant $`s_2`$ below, as $`a\downarrow0`$,

```math
 \boxed{\begin{aligned}
 S(a)&= S_0(1+\chi a)+s_2a^2+o(a^2),\\
 S_{\rm path}(a)-S(a)&=o(a^2).
 \end{aligned}}                                                    \tag{3}
```

In particular the small-observation rate of [S, (4)] satisfies

```math
 J(a)=\tfrac12 S_0^2 a^2+S_0^2\chi a^3+
                   (\tfrac12 S_0^2\chi^2+S_0s_2)a^4+o(a^4).
```

We recall the order of limits. For the triangular action set with lower endpoints $`(b_-,\lambda(1\pm a/2))`$ and upper vertex $`(b_+,0)`$, $`b_-<b_+`$, [S] gives
$`J(a)=\lim_{\lambda\downarrow0}-\lambda^2\log\Delta(\lambda,a)`$
for every sufficiently small **fixed** positive width. Here $`\Delta`$ is the cost subtracted from the ideal logarithmic gain for fixed-length coding with noiseless feedback, defined at fixed channel before taking those limits. We do not estimate coding remainders or a simultaneous limit in $`a,\lambda`$.

To give $`s_2`$, denote the minimizer in (2) by $`u_*(y)`$ and its multiplier by $`d(y)`$:

```math
 u_*(y,x)=-\tfrac12g(x)\operatorname{sign}(K_y(x)+d(y)x).
```

Both are unique for $`y>0`$, with equality of selectors understood almost everywhere. On reversed time use the following linear response, with subscripts i denoting orthonormal Hermite coefficients in the space variable:

```math
 ({\cal W}F)_i(y)=-\sqrt{i+1}\int_y^\infty e^{-i(z-y)/2}F_{i+1}(z)\,dz
             \quad(i\ge1),\qquad ({\cal W}F)_0=0 .
```

For any reversed input p and selectors u use pointwise products to put

```math
 \begin{split}
 Z_0&={\cal W}[p g],\qquad Z_1={\cal W}[p(u+gZ_0)],\qquad
 Z_2={\cal W}[p(u Z_0+g Z_1)],\\
 G_y&=(H,Z_1(y)).
 \end{split}                                                       \tag{4}
```

A star on these quantities means use $`p=k,\ u=u_*`$. Define the time function L and scalar $`\Xi`$ by

```math
 \begin{split}
 L(s)&=-P(s)+\int_0^s k(y)d(y)q_{s-y}\,dy,\\
 \Xi&=(H,Z_2^*(0))-(U,Z_1^*(0))\\
    &\quad+\int_0^\infty k(y)d(y)
            \left[G_y^*+(x u_*(y), Z_0^*(y))\right]\,dy .
 \end{split}                                                       \tag{5}
```

With $`\perp`$ the projection perpendicular to q in time,

```math
 \boxed{\displaystyle s_2=-\frac1{\sigma}
       \left(\Xi+\chi\langle L,k\rangle+\frac c2\|L^\perp\|^2\right),
                   \qquad \|L^\perp\|>0 .}                         \tag{6}
```

The last square in (6) is the extra terminal pressure achievable by a change of shape. At a reversed terminal time the optimal first perturbation of k is $`\chi k+cL^\perp`$, not $`\chi k`$. The comparison is made precise in §§5–7. The theorem does not assert exact equality of the two budgets at positive width.

### 2. Two facts about the multiplier

We collect estimates for y positive. Write $`h_y=\min(y,1)`$. By [S, §3],

```math
 \begin{gathered}
 q_y\asymp e^{-y/2},\qquad q_{0+}=\varphi(1)=:q_0,\qquad q'\in L^1,\qquad
 1-R(y)\asymp h_y,\qquad \|K_y\|_1\le C e^{-y/2},\\
 \sup_{|x|\le1}(|K_y|+h_y|\partial_y K_y|)
       \le C e^{-y/2}h_y^{-1/2},\qquad
 \sup_{|x|\le1/2}(|K_y|+|\partial_y K_y|)\le C e^{-y/2}.
 \end{gathered}   \tag{7}
```

In particular if $`|v|\le g/2,\ A-|(x,v)|\le C h_y`$, then for $`|y'-y|\le\min(y/2,1)`$

```math
 |(K_y,v)|\le C'e^{-y/2}\sqrt{h_y},\qquad
 |(\partial_{y'}K_{y'},v)|\le C'e^{-y/2}/\sqrt{h_y}.                \tag{8}
```

Indeed subtract the odd extremizer $`u^\pm=\pm g\operatorname{sign}(x)/2`$ with nearer moment, as in [S, (10)].

The even analytic function $`K_y`$ is positive at 0 and negative at 1. For the latter fact put $`m=e^{-y/2},\ V=1-m^2`$. The ratio $`T_yH(x)/(mx)`$, $`x>0`$, is the ratio of integrals over $`[0,1]`$ and $`[0,\infty)`$ of
$`z e^{-z^2/(2V)}\sinh(zmx/V)`$.
Its derivative is strictly negative: the logarithmic derivative of the integrand in x is strictly increasing in z, since $`w\coth w`$ increases on $`w>0`$. Evaluation at 1 gives the sign for $`D T_yH`$, and positivity at zero follows by differentiating the Gaussian integral there.

For a nonnegative multiplier d use $`E_y(d)=\{0<x<1: |K_y(x)|>d x\}`$. Direct pairing at $`x,-x`$ shows that the moment condition and objective are

```math
 A(1-R(y))=\int_{E_y(d(y))} x\varphi(x)\,dx,\qquad
 P(y)=\int_{E_y(d(y))} |K_y(x)|\varphi(x)\,dx.                     \tag{9}
```

The first integral decreases continuously and strictly from A to 0 as d increases from zero to infinity, by analyticity and the range of $`K_y(x)/x`$. This proves existence, uniqueness and continuity of $`d(y)>0`$. Minimizing the integrand with multiplier d proves the assertion about $`u_*`$, since the zero set is null. In addition

```math
                     d(y)\le C e^{-y/2}/\sqrt{h_y}.                \tag{10}
```

For small y, above a large multiple of this bound only $`0<x<1/2`$ can contribute, and that contribution to the first integral is $`O(1/d^2)`$, too small by (7). For $`y\ge1`$ the same argument uses $`O(e^{-y}/d^2)`$. In particular $`kd\in L^1`$ and L in (5) is in $`L^2`$.

Here is the stricter fact needed in (6):

```math
 \begin{split}
 M&=\frac{Aq_0^2}{2\sigma^2},\qquad d_0=\sqrt{\varphi(0)/(2M)},\\
 d(y)&\sim d_0 y^{-1/2},\qquad L(y)\sim 2M d_0\sqrt y
                         \quad (y\downarrow0).
 \end{split}   \tag{11}
```

First $`A(1-R(y))\sim My`$, since $`\int q q'=-q_0^2/2`$ and translation is continuous in first norm on $`q'`$. Also $`d_0>\varphi(0)`$. To see this last inequality note

```math
   \int_0^\infty e^{-y/2} K_y\,dy=(1-x^2)_+-2\varphi(1).
```

Indeed the coefficient at $`i\ge1`$ on the left is $`-2H_{i-1}^{\rm coeff}/\sqrt i`$, where $`H_{i-1}^{\rm coeff}`$ means the coefficient of $`H=xg`$ at index $`i-1`$; the derivative of the right side is $`-2H`$, and both means vanish. The identity holds in second norm by the response bound below. Pairing with g yields
$`\sigma\ge 2\varphi(1)(1-\gamma g)`$.
Thus $`M\le A/[8(1-\gamma g)^2]<1/[2\varphi(0)]`$, since $`A<\varphi(0)<2/5,\ \gamma g\le2\varphi(0)`$.

On $`0\le x\le1/2`$, $`K_y(x)\to1-x^2`$ uniformly. In particular $`d(y)\to\infty`$, and this portion of the first integral in (9) is asymptotic to $`\varphi(0)/(2d(y)^2)`$, by rescaling x by $`1/d(y)`$. Hence $`\liminf\sqrt y\,d(y)\ge d_0`$. On $`1/2\le x\le1`$ the distributional derivative of H gives

```math
 K_y(x)=-\frac{m}{\sqrt V}\varphi\left(\frac{1-mx}{\sqrt V}\right)+O(1)
```

uniformly as $`y\downarrow0`$; the jump at $`-1`$ is exponentially small there. Thus the limsup of the supremum of $`\sqrt y\,|K_y(x)|/x`$ on this interval is at most $`\varphi(0)`$, by first restricting to a neighborhood of 1 and then shrinking it. This part is absent from (9) for all sufficiently small y. We obtain the claimed equivalent for d and $`P(y)\sim\varphi(0)/d(y)\sim 2M d_0\sqrt y`$. The convolution in (5) is asymptotic to $`2c q_0^2 d_0\sqrt y=4M d_0\sqrt y`$. This proves (11). Since $`q_0>0`$, L cannot be a multiple of q.

### 3. Expansion at one terminal time

We work with paths of input norm at most $`2S_0+1`$, with constants independent of their durations. On such a path ending at t put $`p(y)=\beta_{t-y}`$ and use reversed notation for all functions along it. Extend p and u by zero beyond t and $`\rho`$ by one. It is convenient to solve a signed equation, imposing only the nonconstant modes. With $`Z=(\rho-1)/a`$ this is

```math
 Z={\cal W}[p(g+a u)(1+a Z)] .
```

The elementary estimates in [S, §2], from Cauchy on the Hermite modes, are

```math
 \begin{split}
 \|{\cal W}F\|_*&:=\sup_y\|({\cal W}F)(y)\|_2
                      \le\sqrt{2\int\|F(y)\|_2^2dy},\\
 (H,{\cal W}F(y))&=\int_y^\infty (K_{r-y},F(r))\,dr,\qquad
                   \int_0^\infty\|K_y\|_2^2dy\le2\|H\|_2^2 .
 \end{split}                                                       \tag{12}
```

They apply on the infinite half-line by truncation; the responses are continuous in second norm. In particular all the quantities in (4) have bounded path norm, and the integrals in (5) converge. Absorption of $`C a\|Z\|_*`$ gives

```math
 \begin{split}
 Z&=Z_0+a Z_1+a^2 Z_2+O_*(a^3),\\
 B_y&=(H,Z(y)),\qquad A_y=(U,\rho(y))=A+a^2(U,Z_1(y))+O(a^3),\\
 (H,Z_0(y))&=\int_y^\infty p(r) q_{r-y}\,dr,\qquad
 G_y=\int_y^\infty p(r)(K_{r-y},u(r))\,dr .
 \end{split}   \tag{13}
```

Indeed $`Z_0`$ is odd, so $`(U,Z_0)=0`$ and $`(K_{r-y},g Z_0(r))=0`$. Expansion is for the very selectors being used, even if they depend on a and the state. We use $`A_y`$ with a lag subscript only in reversed notation here; in particular $`A_0`$ is the terminal value.

The moment constraint is $`B_y+(x u(y),\rho(y))=0`$. If it holds almost everywhere, the signed solution on a finite path is positive and solves the entire equation: freeze the selector, change the drift of a stationary OU process by $`a\beta(g+a u)`$, and weight by $`\exp[-\int a\beta X(g+a u)dt]`$. This positive solution agrees by uniqueness including the constant mode, exactly as in [S, §2]. Thus a witness satisfies $`|B_y|\le A_y`$ also at every endpoint by continuity.

We analyze the positive terminal test $`B_0-A_0`$; the negative one follows by reflecting $`x\mapsto-x`$ in the states and selectors and negating p. At the reference input k one has $`(H,Z_0^*(y))=AR(y)`$. Define

```math
 \ell_y=(K_y+d(y)x,u(y)-u_*(y))
         =\int |K_y+d(y)x|\,|u(y)-u_*(y)|\,d\gamma\ge0 .
```

The moment constraint and (13) imply

```math
 \begin{split}
 (K_y,u(y))=-P(y)+\ell_y+d(y)\bigg[
      &\int_y^\infty (p(r)-k(r))q_{r-y}\,dr\\
      &+a G_y+a(x u(y),Z_0(y))+O(a^2)\bigg].
 \end{split}   \tag{14}
```

The bracket error is uniform. The identity holds also on the zero extension. All uses of (14) integrate the multiplier against k, not against an arbitrary $`L^2`$ input.

Suppose now $`p=k+a r,\ \|r\|\le C`$. Put $`I=\int_0^\infty k(y)\ell_y\,dy`$. Then

```math
 B_0-A_0=\langle q,p\rangle-A-a A\chi+a I+O(a^2).                  \tag{15}
```

This follows from (13) by splitting $`G_0`$ into k and $`a r`$ terms, using (14) on the former and (7) on the latter. Along any sequence with $`I\to0`$ we have the sharper identity

```math
 B_0-A_0=\langle q,p\rangle-A-a A\chi+a I
                            +a^2(\langle L,r\rangle+\Xi)+o(a^2).  \tag{16}
```

In fact $`u\to u_*`$ in measure on every compact interval of positive lags times $`\gamma`$, since $`k|K_y+d(y)x|`$ is positive almost everywhere and the selectors are bounded. Consequently $`Z_j\to Z_j^*`$ in path norm for $`0\le j\le2`$. For example, $`\int k^2\|(u-u_*) Z_0^*\|_2^2dy\to0`$ by boundedness of the factors $`u-u_*`$ and integrability against the fixed weight; the terms with $`p-k`$ use the uniform path bounds. Apply (12) successively. Likewise $`(K_y,u(y))\to-P(y)`$ in second norm in y, by (7) and convergence on compact intervals. Hence the $`a r`$ term in $`G_0`$, divided by a, equals $`-\langle P,r\rangle+o(1)`$ even for moving r. The first term of the bracket in (14) gives the convolution part of L by Fubini; this exchange is absolutely bounded by $`a\|r\|\sigma\int k d`$. The other terms, integrated with weight $`k d`$, converge after division by a to the integral in (5). This proves (16) without requiring a rate of convergence to the reference selectors.

### 4. The single-path obstruction

Fix a real s and put

```math
       S_s=S_0(1+\chi a)+s a^2,\qquad
       r_*=\chi k+cL^\perp,\qquad
       F_s=\sigma s+\Xi+\chi\langle L,k\rangle+\tfrac c2\|L^\perp\|^2 .
```

For $`\|p\|\le S_s,\ p=k+a r,\ \|r\|=O(1)`$, orthogonal decomposition gives

```math
 \langle q,p\rangle
    \le \sigma\sqrt{S_s^2-a^2\|r^\perp\|^2}
    =\sigma S_s-\frac{a^2}{2c}\|r^\perp\|^2+o(a^2).               \tag{17}
```

When $`\langle q,r\rangle=A\chi+o(1)`$, combining (16) and (17) yields, if $`I\to0`$,

```math
 B_0-A_0\le a I+a^2\left[F_s-\frac1{2c}\|r^\perp-cL^\perp\|^2\right]+o(a^2).
                                                                    \tag{18}
```

Equality to the indicated error holds when $`\|p\|=S_s+o(a^2)`$.

If $`s>s_2`$, choose p at distance $`o(a^2)`$ from
$`S_s(k+a r_*)/\|k+a r_*\|`$, of norm at most $`S_s`$, a step function of bounded support. This is possible by density with rescaling. The support need not have uniformly bounded length. Then $`r=r_*+o(1)`$ in second norm. Reverse this input to obtain a single finite path. If there were witnesses along a sequence $`a\downarrow0`$, their terminal tests would be nonpositive. By (15) we would have $`I=O(a)`$, since $`\langle q,p\rangle=A+a A\chi+O(a^2)`$. Hence (18) with equality gives a contradiction to $`F_s>0`$. This proves the upper bound in (3) even for $`S_{\rm path}`$.

The opposite bound requires constructing a common witness with $`I=o(a)`$ at each putative first exit. Having $`I=O(a)`$ would not give the coefficient.

### 5. A rule using only the past

Use forward time l on a tree, and write $`Z=(\rho-1)/a,\ B=(H,Z),\ A_{\rm cur}=(U,\rho)`$ at the current state. Fix $`\kappa>0`$. We construct a rule satisfying the moment and, for a lag estimate $`\widehat y`$ to be specified,

```math
 (K_{\widehat y},u)\le
 \inf_{\substack{|v|\le g/2\\(xv,\rho)=-B}}(K_{\widehat y},v)+O_\kappa(a^4)
            \quad\text{when } |B|\le A_{\rm cur}-\kappa a^2.       \tag{19}
```

The rule will be defined outside this region as well, so we may first solve the signed equation. In this construction we need only $`\rho u`$, not u itself, locally Lipschitz in second norm.

Here are details. Write $`[v]_J`$ for scalar clipping to an interval J. Let $`\rho^\flat=[\rho]_{[-a^{-8},a^{-8}]}`$, so $`\|\rho^\flat-\rho\|_1=O(a^8)`$ on the bounded states in (13). Put

```math
 u_\mu=-\tfrac12 g\left[\frac{K_{\widehat y}+\mu x\rho^\flat}{a^4}\right]_{[-1,1]},
 \qquad B+(x u_\mu,\rho^\flat)-a^{16}\mu=0 .                       \tag{20}
```

The left side decreases at rate at least $`a^{16}`$ and crosses zero. Its root is locally Lipschitz in Z, since for bounded $`\mu`$ the dependence of the left side on Z is locally Lipschitz, and $`|\mu|\le a^{-16}(|B|+\|\rho\|_1)`$. For fixed $`\mu`$, the pointwise dependence of $`\rho u_\mu`$ on $`\rho`$ has bounded slopes: where the inner truncation varies, $`|\rho|\le a^{-8}`$. For changes of $`\mu`$, the truncation gives uniform Lipschitz dependence of $`u_\mu`$, which we can multiply by $`\rho`$ in second norm. These facts give the required property at fixed a, without uniform Lipschitz constants as a decreases.

Within the region of (19), comparing the pointwise quadratic minimization in (20) with any $`|v|\le g/2`$ gives

```math
 (K_{\widehat y},u_\mu)+a^{16}\mu^2
       \le (K_{\widehat y},v)+\mu[B+(x v,\rho^\flat)]+O(a^4).
```

Take $`v=-\operatorname{sign}(\mu)u^+`$. By (7) and the slack, $`|\mu|=O_\kappa(a^{-2})`$. Thus $`e=B+(x u_\mu,\rho)=O_\kappa(a^8)`$, and taking v with exact moment proves the objective bound for $`u_\mu`$. To correct the residual, mix toward $`u^-`$ for positive e and $`u^+`$ for negative e. Use proportion

```math
 \min\!\left(1,\frac{|e|}{\max(\kappa a^2/4,\ A_{\rm cur}+
                        \operatorname{sign}(e)(x u_\mu,\rho))}\right).
```

It is zero at zero. This retains the local Lipschitz property for the product with the density, by taking the two signs separately with positive parts. In the slack region the true denominator is at least $`\kappa a^2`$, so the correction is exact and has size $`O_\kappa(a^6)`$. This proves (19).

As in [S, §3], choose a fixed large $`L_0`$ so that

```math
 Q(y)=c\int_{L_0}^{L_0+1}q_{y+r}\,dr,\qquad Q(y),-Q'(y)\asymp e^{-y/2}
                                  \quad (y\ge0).
```

At time l use the nearest $`Q(\widehat y)`$ to
$`\left|\int_{L_0}^{L_0+1}\beta_{l-r}\,dr\right|`$
on a deterministic grid of lags from a to $`2\log(1/a)+1`$ of mesh at most a, breaking ties deterministically and using zero input before the root. This estimate is measurable and uses only past inputs. With (20) and the correction just given, solve the signed equation on the whole tree. In forward time (12) is [S, (5)]; the Lipschitz property of $`\rho u`$ gives contraction on intervals of small input second norm, and absorption in (13) gives a uniform bound for continuation. This argument does not require that the selector be continuous in the estimated lag. It gives compatible choices on shared edges. Under simultaneous sign reversal of the input and reflection of x, the estimate stays fixed, the root in (20) changes sign and the rule is reflected.

### 6. Integrated loss at an almost critical endpoint

End the branch at any t up to which the rule satisfies (19) and the moments. Use reversed time as in §3 and orient by reflection if necessary so $`B_0\ge0`$. We need two estimates, writing $`b=\|p-k\|`$:

```math
 \begin{array}{ll}
 G_0\le -A\chi+C_\kappa (b+a), &\\
 I=o(a) &\text{if } b=O(a).
 \end{array}                                                       \tag{21}
```

They hold along arbitrary sequences of such endpoints, with no compactness condition on t. We give details especially for the second, where a first-order estimate of the error of $`\widehat y`$ is not by itself enough.

By (13),

```math
 B_y=AR(y)+O(b+a),\qquad (x,u(y))=-AR(y)+O(b+a).                   \tag{22}
```

Suppose $`b+a`$ small, since otherwise the first bound in (21) is immediate. Keep lags

```math
        y\ge C_1(b+a),\qquad e^{-y/2}\ge C_1(b+a)                  \tag{23}
```

for a sufficiently large fixed $`C_1`$. All these lags are within the observed path since $`b\ge\|k{\bf1}_{(t,\infty)}\|\gtrsim e^{-t/2}`$. At forward time $`t-y`$, the statistic of §5 differs from $`Q(y)`$ by at most b. It follows that

```math
            |\widehat y-y|\le C(b+a)e^{y/2}\le\min(1,y/2).
```

Indeed the nearest grid choice costs $`O(a)`$ in Q and the slope estimate first localizes to a unit interval, then gives this bound.

At each such y, make $`u_*(y)`$ feasible at the current state by mixing with $`u^\pm`$. By (7), (22) and $`\|\rho-1\|_2\le Ca`$, the required fraction is $`O((b+a)/h_y)`$, as the distance of the ideal moment from both endpoints is at least a constant times $`h_y`$. The effect on the objective with kernel $`K_y`$ is at most $`C(b+a)/\sqrt{h_y}`$ by (8). Both the resulting v and the actual selector u have their Gaussian moment within $`C h_y`$ of the negative endpoint. Changing $`K_y`$ to $`K_{\widehat y}`$ costs at most the same order by (8). Therefore (19) shows

```math
 (K_y,u(y))\le-P(y)+C_\kappa(b+a)/\sqrt{h_y},\qquad
                0\le\ell_y\le C_\kappa(b+a)/\sqrt{h_y}.           \tag{24}
```

For the latter bound we used (10) and (22). These statements at individual lags apply almost everywhere. Replacing p by k in $`G_0`$ costs $`O(b)`$ by (7). Lags excluded by (23) cost $`O(b+a)`$ in the integral against k by the first norm bound in (7). Integrating (24) proves the first claim in (21).

Now suppose $`b=O(a)`$. On the small-lag part $`y<C_1(b+a)`$, subtract $`u^-`$ from the selector. By (7) and (22) the resulting objective has size $`O(\sqrt a+a/\sqrt y)`$: the integral of $`|x||u-u^-|`$ is $`O(a)`$, and one splits near zero at $`\sqrt a`$ and uses the bounded kernel on $`[-1/2,1/2]`$. The same bound applies to $`u_*`$. Since the multiplier term is $`O(a/\sqrt y)`$, this costs $`O(a^{3/2})`$ in I. On the far part $`e^{-y/2}< C_1(b+a)`$ we have $`\ell_y=O(e^{-y/2})`$ by (7), (10), including beyond t, so the cost is $`O(a^2)`$.

For the retained lags $`k\ell/a`$ has a fixed integrable majorant by (24). Fix a positive y, omitting the union of null sets along the sequence being considered. By (24), $`u(y)\to u_*(y)`$ in second norm: the positive multiplier weight in the definition of $`\ell_y`$ vanishes on a null set only. For each $`\epsilon>0`$ there is a feasible competitor v at this lag such that

```math
    \|v-u_*(y)\|_2=O_{y,\epsilon}(a),\qquad
        0\le (K_y+d(y)x,v-u_*(y))\le C\epsilon a .                  \tag{25}
```

To see this, the residual at $`u_*(y)`$ in the actual moment is $`O(a)`$. There are two sets of strictly positive measure, away from zero on $`(-1,0)`$, with opposite strict signs of $`K_y(x)+d(y)x`$ and with $`|K_y(x)+d(y)x|\le\epsilon |x|`$. Indeed this continuous function is positive at zero and negative at $`-1`$, and is analytic. On these sets flipping $`u_*`$ gives moment changes of either sign, of magnitude at least half their respective Gaussian absolute x-moments when a is small, since $`\rho\to1`$ in second norm. Use a fraction of the flip on the appropriate set. The first constant in (25) may depend on that set; the last bound uses only twice the absolute residual times $`\epsilon`$.

Compare u and v in (19). At fixed y the change of kernel in the **difference** of objectives costs $`O_y(a)\|u-v\|_2=o(a)`$. Moreover

```math
         (x,u-v)=-a(x(u-v),Z(y))=o(a)
```

because the two weighted moments agree. Thus $`\ell_y\le C\epsilon a+o(a)`$ for every $`\epsilon>0`$, proving $`\ell_y=o(a)`$. Taking the integral by dominated convergence, with the two tail estimates, proves (21).

### 7. Closing the budget and interpreting the square

Fix $`s<s_2`$ so $`F_s<0`$, and choose $`0<\kappa<-F_s`$. Run §5 on any tree with input norms at most $`S_s`$. If on some branch the gap $`A_{\rm cur}-|B|`$ ever reaches $`\kappa a^2`$, end it at the first such time. On the resulting path all previous moments are exact. By reflection let $`B_0\ge0`$ as before.

If such endpoints exist for arbitrarily small a, take a sequence. The input distance b satisfies

```math
 \langle q,p\rangle
 =(\|p\|^2+S_0^2-b^2)/(2c)
 \le A+aA\chi+C a^2-b^2/(2c).
```

Using (13), (21) and the terminal equality,

```math
 -\kappa a^2=B_0-A_0\le -b^2/(2c)+C_\kappa(a^2+ab),
```

hence $`b=O(a)`$. Now (21) gives $`I=o(a)`$, and (15) implies $`\langle q,r\rangle=A\chi+O(a)`$ for $`r=(p-k)/a`$. By (18) the terminal test is at most $`a^2 F_s+o(a^2)`$, impossible. There is no such exit for all sufficiently small a. The rule imposes all the moments, and positivity follows from §3 on each branch. This proves the lower bound in (3) and completes the theorem.

More explicitly, take inputs with $`\|p\|=S_s+o(a^2)`$, $`p=k+a r`$, $`\|r\|=O(1)`$. For any feasible selectors up to the terminal point, (15) and $`B_0-A_0\le0`$ imply $`I=O(a)`$, so the terminal test divided by $`a^2`$ is bounded **below** by

```math
                  F_s-\frac1{2c}\|r^\perp-cL^\perp\|^2+o(1).
```

For $`s<s_2`$, our common rule attains this bound up to $`o(1)`$ on inputs of norm at most $`S_s`$ in this class, by (21). Thus even against optimal compensation, the amplitude-only direction $`r^\perp\to0`$ and the adjusted direction $`r^\perp\to cL^\perp`$ give different pressures. Both are realized to the stated precision by finite step approximations. The loss in using amplitude alone is precisely $`c\|L^\perp\|^2/2`$ at the terminal test scale. Conversely, when $`s\to s_2`$ with bounded s, for paths of norm at most $`S_s`$, any first exits with gap $`o(a^2)`$ under rules for which (21) holds with uniform constants and the stated little-oh must satisfy $`r^\perp\to cL^\perp`$, by the same distance estimate and (18). This last observation is a stability implication, not an existence assertion about first exits. $`\square`$
