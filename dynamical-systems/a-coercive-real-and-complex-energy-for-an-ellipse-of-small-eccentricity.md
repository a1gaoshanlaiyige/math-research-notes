# A coercive real and complex energy for an ellipse of small eccentricity
## Moving Jacobi intervals, a singular weight, and a fourth-order limit modulo rotation

*Research draft. Candidate proof, not externally refereed or formally verified. No priority claim.*

> **导读**　只看一张凸台球桌的最长直径附近，复延拓得到的二次型有一个负方向。若同时利用穿过焦点的实轨道，可以从另一边补偿这个损失。本篇单独证明所需的能量不等式。困难在于，把椭圆压向圆时，头两阶抵消；即使把下一阶算对，仍要防止扰动一边变得越来越快，一边集中到直径端点。
>
> 解法是先对每个有限偏心率做精确拆分。一个移动端点公式把无穷多个误差项变成正平方加低阶项。最危险的指数权在频率零点精确消失。最后把极限写回角度变量，出现 $`(\partial_\theta^2+4)(\partial_\theta^2+6)`$。奇函数的第一个模态是旋转，其余模态都有严格代价。文中不需要预设扰动的频率截断。

### 1. The form

Use semiaxes $`1,b`$, eccentricity $`e>0`$, and write
```math
 h=e^2,\quad b^2=1-h,\quad A=\operatorname{arctanh}e,\quad
 u=\operatorname{sech}t,\quad p=\tanh t,\quad
 D=b^2+hu^2,\quad M=u^{-2}.
```
On the line let $`F`$ be smooth, real, odd and compactly supported. Define
```math
 W(t)=\int_{t-A}^{t+A} F(y)\,dy,\qquad
 U_t(t)=F(t+A)+F(t-A).
```
Thus for the primitive $`G`$ vanishing at infinity, $`G`$ is even, $`W=G_+-G_-`$ and $`U=G_++G_-`$, where the shifts are by $`\pm A`$.

For $`0<s<1`$ use elliptic **parameter** s in
```math
 \lambda^2=b^2+hs,\quad K=K(s),\quad k=2K/\pi,\qquad
 B=\int_0^e\frac{dx}{\sqrt{(1-x^2)(1-(1-s)x^2)}},\quad T=B/k.
```
Here $`K(s)`$ is the complete elliptic integral of the first kind, and $`B`$ is the incomplete integral at amplitude $`\arcsin e`$ and parameter $`1-s`$. We use two real coordinates on a quarter period:
```math
 0\le\varphi\le\varphi_*=\arcsin\sqrt{s},\quad
 r=\sqrt{s-\sin^2\varphi},\quad
 d\xi=\frac{d\varphi}{r},\quad 0\le\xi\le K,\qquad
 \sin\varphi=\sqrt{s}\operatorname{sn}(\xi\mid s).
```
Read a function $`W`$ of $`t>0`$ as a function of $`\varphi`$ by $`u=\sin\varphi`$, so $`p=\cos\varphi`$ and $`d\varphi=-u\,dt`$. Thus the **same function of angle** is used on all the intervals. Extend $`W`$ in $`\xi`$ oddly across 0 and evenly across K, obtaining a function of period $`4K`$. Write $`W_{s,n}`$ for the Fourier coefficients on the circle with argument $`\xi/k`$, with normalized measure. Set
```math
 \begin{aligned}
 E_s(W)&=\sum_{n\ne0}|n|\coth(T|n|)\,|W_{s,n}|^2,\\
 N_e(W)&=\frac{2b}{e}\int_0^1
         \frac{\partial_s(\lambda^2 E_s(W))}{\lambda s\sqrt{1-s}}\,ds,\\
 \mathcal J_e(F)&=4\int_{\mathbb R} M F^2\,dt
         +2e\int_{\mathbb R} U_t W\,dt
         +h\int_{\mathbb R}\frac{u}{\sqrt D} W^2\,dt-N_e(W).
 \end{aligned}                                                        \tag{1}
```
In these normalizations $`E_s`$ is the upper-boundary energy of harmonic extension across height T with zero lower data, divided by $`2\pi`$. The $`s`$ derivative is taken **before** mixing over s.

**Theorem A.** There are absolute $`c>0`$ and $`e_0>0`$ such that for $`0<e<e_0`$ the form (1) extends continuously to the completion in
```math
 \|F\|_{\mathcal H}^2=\|F\|_2^2+
           \sum_{\sigma=\pm1}\|(\exp(\sigma t)F)_t\|_2^2,
```
and
```math
 \mathcal J_e(F)\ \ge\ c e^4
            \inf_{\alpha\in\mathbb R}\|F-\alpha up\|_2^2.             \tag{2}
```
The nullspace is exactly the span of $`up`$. The extension agrees with (1) on smooth odd functions with $`F`$ and all its derivatives $`O(u^3)`$ at the ends. On $`up`$ the separate integrals in (1) must **not** be used: their divergences cancel in the extension.

The motivation is the negative sector of the [diameter annulus](a-complex-annulus-from-the-diameter-germ-of-an-elliptic-billiard.md), §6. The estimate is an independent analytic result. In particular it does not on its own identify a table from a marked-length spectrum. We give the connection to the real and complex billiard variations separately.

### 2. Differentiating a resolvent with a moving endpoint

Let $`L=-\partial_\xi^2`$ have Dirichlet data at zero and Neumann data at K. Write primes on angle functions for $`\partial_\varphi`$, dots for $`\partial_s`$ at fixed angle when relevant, and set
```math
 \mu=\mu_m=(\pi m/B)^2,\qquad z=z_m=\mu(L+\mu)^{-1}W,\quad v=W-z,
 \quad Z_m=\int_0^K r^2 W'v'\,d\xi .
```
Then
```math
 \begin{split}
 Z_m&=\int_0^K(r^2 v'^2+\mu v^2)\,d\xi,\\
 E_s(W)&=\frac2\pi\left[
   B^{-1}\int_0^K W^2\,d\xi+\frac B3\int_0^K r^2 W'^2\,d\xi
                        -2B\sum_{m\ge1}\frac{Z_m}{(\pi m)^2}\right].
 \end{split}                                                          \tag{3}
```
Indeed $`Lz=\mu v`$, and the frequencies in $`\xi`$ are the odd multiples of $`1/k`$. Apply
```math
 x\coth x=1+2\sum_{m\ge1}\frac{x^2}{x^2+\pi^2 m^2}
```
to $`x=B\sqrt L`$. This scalar identity follows by evaluating the cosine series of $`\cosh(x y)`$ on $`0\le y\le1`$ at $`y=1`$. Comparison at zero gives $`\sum(\pi m)^{-2}=1/6`$ and $`\sum(\pi m)^{-4}=1/90`$. The change of scale in (3) uses $`k/K=2/\pi`$.

**Lemma 1 (moving endpoint).** One has
```math
 \dot Z_m=\int_0^K
   \left[\frac12 v'^2+
         \frac{3r^2 z''^2+\cos(2\varphi) z'^2}{2\mu}
                    -\dot\mu v^2\right]\,d\xi.                       \tag{4}
```

*Proof.* At fixed interior s all the functions inside the integrals are smooth in angle through the moving right endpoint. Indeed in $`\xi`$ the input and the solution extend evenly about K; $`\varphi_*-\varphi`$ vanishes quadratically there with nonzero coefficient. The same assertion holds jointly in the parameter locally by rescaling to a fixed interval and solving the ordinary differential equation. At the lower end both functions extend oddly.

We use finite parts only in intermediate formulas. Differentiating an integral of a smooth numerator times $`1/r`$ gives the finite part of its derivative at fixed angle. To see this, cut off at $`\varphi_*-\delta`$, expand in the distance to the endpoint, then take the constant term after differentiation. The moving boundary contributes only half-integral powers, and the omitted integral is $`\sqrt\delta`$ times a function smooth in $`\delta,s`$. The same observation applies when integrating by parts terms with odd powers of r at this endpoint.

Use the stationary expression
```math
 Z_m=\int_0^{\varphi_*}
       \big[r(2W'v'-v'^2)-\mu v^2/r\big]\,d\varphi .
```
The variation through v disappears by $`Lz=\mu v`$, since $`\dot v(0)=0`$ and $`rz'=0`$ at the right endpoint. This gives the finite part
```math
 \dot Z_m=\int_0^K\left[
       \tfrac12v'^2+z'v'+\frac{\mu v^2}{2r^2}-\dot\mu v^2\right]d\xi .
```
Put $`a=\sin\varphi\cos\varphi`$, so $`\mu v=-r^2 z''+a z'`$. Substitution and integration by parts give
```math
 \begin{aligned}
 \mu\int z'v'\,d\xi
   &=\int\left[r^2 z''^2-\frac{a^2}{r^2} z'^2\right]d\xi,\\
 \frac{\mu^2}2\int v^2/r^2\,d\xi
   &=\frac12\int\left[r^2 z''^2+
                    \left(a'+\frac{2a^2}{r^2}\right)z'^2\right]d\xi.
 \end{aligned}
```
For the first line use $`\mu v'=-r^2z'''+3az''+a'z'`$, then $`(a/r)'=a'/r+a^2/r^3`$. Boundary terms at zero vanish by $`a(0)=z''(0)=0`$. The singular terms cancel, proving (4) with ordinary integrals. $`\square`$

Set $`g=h/\lambda^2`$, $`d=\dot B/B`$, and
```math
              Y=v'-W'/(1+\mu).
```
The contribution of $`Z_m`$ to the derivative in (1) has a useful completion of squares:
```math
 \begin{aligned}
 \frac{\partial_s(\lambda^2 B Z_m)}{\lambda^2 B}
    &=\int_0^K\left[\frac{W'^2}{2(1+\mu)}+\mathcal R_m\right]d\xi,\\
 \mathcal R_m&=\frac12(1+\mu^{-1})Y^2
      -\frac{u^2}{\mu}z'^2+\frac{3r^2}{2\mu}z''^2
      +(g+d)r^2v'^2+(g+3d)\mu v^2 .                                  \tag{5}
 \end{aligned}
```
This is (4), using $`\dot\mu=-2d\mu`$. Here $`d=-h/6+O(h^2)`$ uniformly and the last two coefficients are positive for small e. Since $`z'=\mu W'/(1+\mu)-Y`$, the inequality $`(a+b)^2\le(1+e)a^2+(1+e^{-1})b^2`$ absorbs the Y cost of the negative term, giving
```math
             \mathcal R_m\ge
          \frac{3r^2}{2\mu}z''^2-(1+e)\frac{u^2}{\mu}W'^2 .           \tag{6}
```

### 3. Uniform estimates and the local coefficients

All constants in this section may be chosen independent of $`s,m`$ and of sufficiently small positive e. With norms in $`d\xi`$ on $`[0,K]`$ we have, for any constant q,
```math
 \begin{split}
 \|z'\|_2+\mu^{-1/2}\|r z''\|_2&\le C\|W'\|_2,\\
 \|Y\|_2+\mu^{-1/2}\|r z''\|_2
      &\le C\left(\|W'-q\|_2+\frac{s}{\mu}\sqrt K\,|q|\right),\\
 \|r v'\|_2^2+\mu\|v\|_2^2&\le\|r W'\|_2^2.                          \tag{7}
 \end{split}
```

To prove these bounds differentiate the resolvent in $`\xi`$. Then $`r z'`$ is the Neumann–Dirichlet resolvent with numerator $`\mu`$, applied to $`r W'`$; the conditions are reversed since $`Lz=\mu v`$. Its kernel, with $`a_0=\sqrt\mu`$, at coordinates x and y in $`[0,K]`$ is
```math
       a_0\frac{\cosh(a_0\min(x,y))\sinh(a_0(K-\max(x,y)))}
                          {\cosh(a_0K)} .
```
For $`z'`$ multiply this by $`r(y)/r(x)`$. The resulting kernel and its x derivative divided by $`a_0`$ are bounded in absolute value by $`C a_0\exp(-a_0|x-y|/2)`$ for $`a_0\ge4`$. Here are details for the endpoint. We have $`r_\xi=-\sin\varphi\cos\varphi`$ and $`-r_{\xi\xi}=\cos(2\varphi)r`$. For $`R(l)=r(K-l)`$,
```math
                0\le R'/R\le\coth l,\qquad
                R'/R=1/l+O(l)\quad (0<l<1).
```
These follow by Wronskian comparison with $`\sinh l`$ and near zero also with $`\sin l`$. If $`y<x`$, put $`l=K-x`$. The ratio is bounded by $`\exp(x-y)(1+(x-y)/l)`$, canceled at small l by the extra factor $`\min(1,a_0 l)`$ from the kernel. The logarithmic derivative in x has size at most $`C a_0`$ since $`a_0\coth(a_0 l)-R'/R=O(a_0)`$. For $`y>x`$ the ratio is at most one and the factor $`\min(1,a_0(K-y))`$ absorbs the logarithmic derivative cost $`O(1/l)`$ of the denominator after division by $`a_0`$. This proves the kernel bounds, hence the first inequality of (7) by integration in either variable.

To handle the constant q, compare $`r z'`$ for $`W'=q`$ with $`\mu r q/(1+\mu)`$. Their difference is the same resolvent applied to $`2\sin^2\varphi\, r q/(1+\mu)`$ by the equation for r. This proves the second line. The last line follows from (3) and Cauchy–Schwarz. In particular (4)–(5) can be summed with the weights of (3) by local uniform convergence. For bounded $`W,W'`$ on $`[0,\pi/2]`$ with $`W(0)=W(\pi/2)=0`$ in angle coordinates, one has
```math
 |\partial_s(\lambda^2 E_s(W))|
      \le C_e K\big(\|W\|_\infty+\|W'\|_\infty\big)^2\qquad(1/2<s<1). \tag{8a}
```
Indeed for $`\int W^2\,d\xi`$ set $`\sin\varphi=\sqrt s\sin\beta`$. Its integrand on the fixed interval is $`W^2/\cos\varphi`$, whose derivative is bounded by $`C\|W'\|_\infty^2/\cos\varphi`$, using $`|W|\le C\|W'\|_\infty\cos\varphi`$. The second term of (3) has derivative $`\frac12\int W'^2\,d\xi`$ before its B factor. The others follow from (7). Similarly at $`s\le1/2`$, if $`|W|\le C_* u^3`$ and $`|W'|\le C_*u^2`$,
```math
             |\partial_s(\lambda^2 E_s(W))|
                          \le C_e C_*^2 s^2 .                       \tag{8b}
```
Use the same substitution, now $`|\partial_s\varphi|\le C/\sqrt s`$, and (7). These estimates also follow for differences by polarization. They prove the asserted direct interpretation of (1) on smooth cubic-decay data: cut off F smoothly outside $`[-R,R]`$ with bounded derivatives, then let R increase. Near angle zero the two displayed cubic bounds hold uniformly, at the opposite end oddness and smoothness suffice, and for each fixed s convergence in the angle $`C^1`$ norm justifies the limit. At the level of the norm $`\mathcal H`$ the cutoffs converge as well.

To isolate the singular terms put
```math
 \mathfrak A_u(H)=\frac1\pi\int_{u^2}^1
       \frac{H(s)\,ds}{\sqrt{(s-u^2)(1-s)}} .
```
In particular $`\mathfrak A_u(1/s)=1/u`$ and $`\mathfrak A_u(s)=(1+u^2)/2`$, by $`s=u^2+(1-u^2)\sin^2\beta`$. Equations (3),(5) give
```math
 \begin{aligned}
 N_e(W)&=\int_{\mathbb R}(N_0 W^2+N_1 W_t^2)\,dt-\mathcal P_e(W),\\
 N_0&=\frac{2bu}{e}
     \left[\mathfrak A_u\left(\frac{\partial_s(\lambda^2/B)}{\lambda s}\right)
        -\partial_{u^2}\mathfrak A_u\left(\frac{\lambda}{sB}\right)\right],\\
 N_1&=\frac{2b}{3eu}\mathfrak A_u\left(
        \frac{\partial_s(\lambda^2 B)(s-u^2)}{\lambda s}
                           +\frac{\lambda B}{2s}\right)
     -\frac{2b}{eu}\sum_{m\ge1}\mathfrak A_u
           \left(\frac{\lambda B}{s(\pi m)^2(1+\mu_m)}\right),\\
 \mathcal P_e(W)&=\frac{8b}{\pi e}
     \sum_{m\ge1}\frac{1}{(\pi m)^2}
       \int_0^1\frac{\lambda B}{s\sqrt{1-s}}\int_0^K\mathcal R_m\,d\xi\,ds .
 \end{aligned}                                                        \tag{9}
```
For the first term of (3) this interchange is conveniently justified without finite parts. If $`x=u^2`$, $`P(x)=W^2/(2\sqrt{x(1-x)})`$, then $`\int W^2 d\xi=\int_0^s P(x)(s-x)^{-1/2}dx`$. Its derivative uses $`P'`$ in place of P, since P vanishes near zero for compact data. Interchange, then integrate by parts in x, noting $`P=O(\sqrt{1-x})`$ at one. This gives the second term of $`N_0`$ with the indicated sign. All other terms follow by ordinary integration, with the factor two between the half line and the whole line. Absolute convergence for compact data follows from (7), the vanishing near angle zero, and $`K=O(1+|\log(1-s)|)`$ by its defining integral.

The coefficients have the uniform expansions
```math
 \begin{aligned}
 N_0&=a_0 M+7/3-h(37/45+3u/5)+O(h^2),\\
 N_1&=a_1 M+h(-5/9+2/(3u))+O(h^2/u),\\
 a_0&=\frac{b^2}{e A}=\frac1h-\frac43+\frac{11h}{45}+O(h^2),
        \qquad a_1=\frac{b^2}{h}-a_0 .                               \tag{10}
 \end{aligned}
```
It matters here that the $`M`$ coefficients are **exact**. For verification, in each average extract the $`1/s`$ pole at zero, retaining its full dependence on h. In $`N_0`$ only the differentiated pole term contributes $`M`$. In $`N_1`$ the first numerator with $`s-u^2`$ gives no $`M`$ term. The coefficient from the rest is
```math
 \frac{b^2 A}{e}
   \left(\frac13-2\sum_{m\ge1}
       \frac{1}{(\pi m)^2(1+(\pi m/A)^2)}\right)
   =\frac{b^2}{eA}(A\coth A-1)
```
by the same scalar series, and $`\coth A=1/e`$. For the remaining terms expand
```math
 B/e=1+\frac{2-s}{6}h+
            \frac{3+2(1-s)+3(1-s)^2}{40}h^2+O(h^3).
```
In $`N_0`$ the two expressions being averaged, after multiplying by $`be`$ to take out $`2u/h`$, are obtained by inserting this expansion in $`b\partial_s(\lambda^2/(B/e))/(\lambda s)`$ and $`b\lambda/((B/e)s)`$. Using the averages of $`s^{-1},1,s`$ gives the first line of (10). In $`N_1`$ the first average with prefactor gives
$`M/3+h(-5/9+2/(3u)-2M/9)`$ through order h; the subtracted series contributes $`hM/45`$ at that order. After extraction of the poles the integrands are analytic in h with uniform derivative bounds also in s, by the integral for B and uniform convergence of the series. The fixed-interval substitution for $`\mathfrak A_u`$ controls the derivative in $`u^2`$ on regular terms. This proves the stated remainder bounds.

Let $`\mathcal P_e^+`$ denote just the term in $`\mathcal P_e`$ with $`3r^2 z''^2/(2\mu)`$ in place of $`\mathcal R_m`$. From (6),
```math
             \mathcal P_e(W)\ge\mathcal P_e^+(W)
               -(2/45+O(e))h\int_{\mathbb R}W_t^2\,dt .             \tag{11}
```
Indeed $`\lambda B^3/e=e^2(1+O(h))`$, $`\sum(\pi m)^{-4}=1/90`$, and $`\int_0^1\int_0^K u^2W'^2\,d\xi\,ds/(s\sqrt{1-s})=(\pi/2)\int_{\mathbb R}W_t^2\,dt`$.

### 4. The part diagonal on the line

Set $`f=W/(2e)`$ and $`\Phi_e=\mathcal J_e/(4h^2)`$. In $`\Phi_e`$ collect
```math
 \mathcal Q_e=\frac1{4h^2}\int_{\mathbb R}
    \big[4M F^2-M(a_0W^2+a_1 W_t^2)+2e U_t W
                      -(7/3-37h/45)W^2\big]\,dt .
```
With unitary Fourier transform using $`\exp(-it\xi)`$, put
```math
 \begin{gathered}
 X_\sigma=\exp(\sigma t)F,\quad
 c_0=1/2,\quad c_1=c_{-1}=1/4,\qquad
 S(z)=\frac{\sin(Az)}{e z},\\
 \mathcal Q_e=\sum_{\sigma=0,\pm1} c_\sigma
               \int Q_\sigma(\xi)|\widehat X_\sigma(\xi)|^2\,d\xi,\\
 Q_\sigma(\xi)=\frac{1-h(a_0+a_1|z|^2)|S(z)|^2}{h^2}
   +{\bf1}_{\sigma=0}\frac2h
      \big[2\cos(A\xi)S(\xi)-(7/3-37h/45)S(\xi)^2\big],
           \qquad z=\xi+i\sigma.                                    \tag{12}
 \end{gathered}
```
This is Plancherel: $`S(\xi+i\sigma)`$ takes $`X_\sigma`$ to $`\exp(\sigma t)f`$, and $`M=\sum c_\sigma\exp(2\sigma t)`$. Exactly $`Q_{\pm1}(0)=0`$ by (10) and $`S(\pm i)=1/b`$.

**Lemma 2.** Locally uniformly in $`\xi`$ we have
```math
 Q_{\pm1}\longrightarrow (\xi^4+\xi^2)/15,\qquad
 Q_0\longrightarrow \xi^4/15-49\xi^2/45 .                            \tag{13}
```
In the first convergence one may first divide both sides by $`\xi^2`$. For all sufficiently small e, uniformly on the line,
```math
 Q_\sigma(\xi)\ge c D_h(\xi)-C{\bf1}_{\sigma=0},\qquad
 D_h(\xi)=\frac{\xi^2(1+\xi^2)}{1+h^2\xi^4}.                         \tag{14}
```

*Proof.* For (13) substitute
```math
 S(z)=1+h(1/3-z^2/6)+h^2(1/5-z^2/6+z^4/120)+O_z(h^3)
```
and (10). To check uniformity near the origin in scaled frequency, $`h^2 Q_\sigma`$ is analytic in $`h,y^2`$ there, $`y=e\xi`$: use $`A/e`$ analytic in h and pair the factors with arguments $`y+i\sigma e`$ and $`y-i\sigma e`$ in the scaled sine quotients. Its Taylor polynomials through degree two in $`(h,y^2)`$ from (13) are $`(y^4+hy^2)/15`$ for $`\sigma=\pm1`$ and $`y^4/15-49hy^2/45`$ for zero. In the former case the remainder is $`O(y^2(h+y^2)^2)`$ by the exact zero. In the latter it is $`O((h+y^2)^3)`$. This proves the assertions on $`|y|`$ small, absorbing the negative multiple of $`\xi^2`$ in the unweighted mode into part of $`\xi^4`$ and a constant.

On compact scaled intervals away from zero the common limit of $`h^2Q_\sigma`$ is
```math
              1-(1+y^2/3)(\sin y/y)^2>0.
```
For $`y^2>3/2`$ this follows from $`|\sin y|\le1`$, and up to $`3/2`$ use $`\sin^2 y\le y^2-y^4/3+2y^6/45`$. Finally at large $`|y|`$ use $`|\sin(Az)|\le\cosh A`$ and $`a_1\to1/3`$ to bound the subtracted product in the first term of (12) by $`1/3+O(h+y^{-2})`$. The correction to $`h^2 Q_0`$ is $`O(h)`$. This finishes (14). $`\square`$

**Continuity of the entire form.** For fixed small e, (12) gives $`|Q_{\pm1}|\le C_e\xi^2`$, $`|Q_0|\le C_e`$. In (10) the other terms cost at most $`C_e\int(W^2+u^{-1}W_t^2)\,dt`$. Indeed $`P=W/u`$ satisfies $`\|P_t\|_2\le C_e\|F\|_{\mathcal H}`$ by shifted convolution, so $`|P(t)|\le\sqrt{|t|}\,\|P_t\|_2`$ and $`W_t=u(P_t-pP)`$.

For $`\mathcal P_e`$ in (9), the terms with factors $`r^2v'^2,\mu v^2,u^2z'^2/\mu`$ are bounded after integration by $`C_e\|F\|_{\mathcal H}^2`$: use (7), $`u^2,r^2\le s`$ and $`|W'|=|pP-P_t|`$. In detail,
```math
     \int_0^1\int_0^K W'^2\,d\xi\,\frac{ds}{\sqrt{1-s}}
                   =\pi\int_0^\infty u\,|pP-P_t|^2\,dt .
```
For the Y and second derivative terms on $`s\ge1/2`$ use (7) with zero q. On $`s<1/2`$ set $`t_s=\operatorname{arcosh}(s^{-1/2})`$, $`q=P(t_s)`$. The second term of the second estimate (7) is square integrable against $`ds/s`$ by the growth estimate on P. For $`t=t_s+x`$, $`x>0`$, we have
```math
 d\xi=\frac{u}{\sqrt{s-u^2}}\,|dt|
       \le C \exp(-x)(1-\exp(-2x))^{-1/2}\,dx,\qquad
 |ds|/s\le 2|dt_s|.
```
This follows by comparing $`\cosh(t_s+x)/\cosh(t_s)=\cosh x+p(t_s)\sinh x`$ and $`p(t_s)\ge1/\sqrt2`$. In $`W'-q`$ the terms $`-P_t`$ and $`(p-1)P`$ thus cost $`C\|P_t\|_2^2`$ after squaring and integrating; for the remaining term use
```math
  \int_0^\infty |P(y+x)-P(y)|^2\,dy\le x^2\|P_t\|_2^2.
```
All bounds are summable with the outside weights of (9). This proves continuity, including the end at $`s=0`$, by (5) and (7).

### 5. The null direction is exact

Use the symmetric bilinear forms obtained by polarization. Take $`G_*=-eu/2`$, so
```math
       F_*=eup/2,\qquad U_*=-eb u/D,\qquad W_*=b h up/D .
```
Here $`F_*\in\mathcal H`$: cut off $`G_*`$ by a smooth even cutoff of scale R equal to one on $`[-R,R]`$, then differentiate; the derivatives of the weighted errors have $`L^2`$ norm $`O(R^{-1/2})`$. Against compact F we may evaluate the pairing in (1) directly. Indeed testing the cutoff fields against W, the mixed $`E_s`$ vanishes for all sufficiently small s uniformly since W vanishes near angle zero. Elsewhere the cutoff $`W_*`$ and its angle derivative are uniformly bounded and converge off zero, the latter also in $`L^2(d\xi)`$ at each s. Equations (3)–(7) and the argument of (8a) justify convergence of the mixed integral by domination, using W identically zero near angle zero in the first term of (3).

Here is a direct calculation of this pairing. In the argument $`x=\xi/k`$ the harmonic function given by the real part of
```math
            -i e\sqrt s\,\operatorname{cn}(k(x+i y)\mid s)
```
is zero at $`y=0`$, and at $`y=T`$ its real and imaginary components on a quarter period are
```math
                  -\lambda W_*/b,\qquad -e b r/D ,
```
respectively referring to the displayed holomorphic function. These values follow from the [Jacobi addition formula](https://dlmf.nist.gov/22.8#E2) and [imaginary transformation](https://dlmf.nist.gov/22.6#iv), using the complementary-parameter values $`e,b,\lambda`$ at B for sn, cn, dn. There is [no pole](https://dlmf.nist.gov/22.4#i) since $`B<K(1-s)`$. The real trace has the odd-even extensions prescribed in §1. Its outward derivative is minus the x derivative of the imaginary part. Equivalently the multiplier $`|n|\coth(T|n|)`$ applied to $`W_*`$ gives
```math
        \frac{e b^2 k}{\lambda}
             \frac{a(2\lambda^2-D)}{D^2},\qquad a=\sin\varphi\cos\varphi .
```
Consequently
```math
 \lambda^2 E_s(W,W_*)=
       \frac{2eb^2}{\pi}\lambda
       \int_0^{\varphi_*}\frac{W a}{D^2}
                     (2\lambda^2-D)\frac{d\varphi}{r}.               \tag{15}
```
To take its mixed derivative integral in (1) write $`2\lambda^2-D=D+2h r^2`$. By the interchange used for (9), the bracket multiplying $`2b^3 W a u/D^2`$ in the **whole-line** integral for $`N_e(W,W_*)`$ is
```math
  -D\partial_{u^2}\mathfrak A_u(1/s)
       +\mathfrak A_u\left(\frac h s+
                        \frac{h(2\lambda^2-D)}{2\lambda^2 s}\right)
       =\frac{D}{2u^3}+\frac{2h}{u}
                    -\frac{hD}{2b^2}\left(\frac1u-\frac h{\sqrt D}\right).
```
In this whole-line formula use $`a=up`$, and $`\mathfrak A_u(1/\lambda^2)=1/\sqrt D`$. Simplification gives
```math
 N_e(W,W_*)= b\int_{\mathbb R} W p\left[
   \frac1u+\frac{2hu}{D}-\frac{4h^2u^3}{D^2}
                         +\frac{h^2u^2}{D^{3/2}}\right]dt .
```
This is exactly the sum of the first three pairings in (1): use $`\int W\sinh t\,dt=2\sinh A\int F\sinh t\,dt`$ and $`\int U_t W_*\,dt=\int (U_*)_t W\,dt`$ by shifting and integration by parts. Thus $`\mathcal J_e(F,F_*)=0`$ against every compact input, hence against the entire completion. This identity accounts for the zero mode without discarding any divergent boundary terms.

### 6. Preventing escape in frequency and at the tips

It remains to establish a uniform lower bound for $`\Phi_e`$ on compact F with
```math
                 \|F\|_2=1,\qquad \int_{\mathbb R}Fup\,dt=0.          \tag{16}
```
These tests suffice by continuity, the exact null pairing, and density after correcting the orthogonality by a fixed compact odd function. Suppose to the contrary that $`e\downarrow0`$ along a sequence of such inputs with $`\limsup\Phi_e\le0`$. All inputs and their transforms in the following estimates may depend on e.

By (9)–(11),
```math
 \Phi_e\ge\mathcal Q_e+\frac{\mathcal P_e^+(W)}{4h^2}
   +\int_{\mathbb R}\left[
     \left(\frac85 u+O(h)\right)f^2
      +\left(\frac{23}{45}-\frac{2}{3u}+O(e/u)\right) f_t^2
                   \right]dt .                                      \tag{17}
```
In particular the only negative lower-order cost has weight at most $`C/u`$, not $`C/u^2`$. Put
```math
                \mathscr D=\sum_{\sigma=0,\pm1}
                         \int D_h|\widehat X_\sigma|^2\,d\xi .
```
From $`|S(\xi+i\sigma)|\le C\min(1,1/(e|\xi|))`$ we have
```math
      \|(\exp(\sigma t) f)_t\|_2^2\le C\mathscr D,\qquad
      \|f\|_2\le C,\qquad \|F-f\|_2^2\le C h^2(1+\mathscr D).         \tag{18}
```
For the last use $`|1-S(\xi)|\le C\min(1,h(1+\xi^2))`$. Since f is odd, $`|\exp(\sigma t)f(t)|\le C\sqrt{|t|\mathscr D}`$. Therefore for $`R>1`$
```math
     \int_{|t|>R}u^{-1}f_t^2\,dt\le C(1+R)\exp(-R)\mathscr D .
```
On $`[-R,R]`$ one can absorb the same weighted derivative cost with arbitrarily small relative bound as e decreases. In fact
```math
 \sup_{|\xi|\ge H}\frac{\xi^2|S(\xi)|^2}{D_h(\xi)}
                         \le C(H^{-2}+h)\qquad(H\ge1),               \tag{19}
```
by splitting at $`1/e`$. Use the unweighted estimate (19) with the factor $`\cosh R`$ and use (16) for bounded frequencies. Choosing R, then H, then small e in (17) and (14) shows that $`\mathscr D`$ and $`\mathcal P_e^+(W)/h^2`$ are bounded.

After passage to a subsequence, $`f`$ converges strongly in $`L^2`$ and its first derivative strongly in $`L^2(u^{-1}dt)`$ to a function $`F_\infty`$ and its derivative. Indeed take weak $`L^2`$ convergence; on bounded frequency intervals the Fourier cutoffs and their first derivatives converge locally uniformly in space by Cauchy–Schwarz and equicontinuity. Use (19) to remove the cutoffs locally and the preceding tails for the derivatives, and use (18) for the functions themselves. Thus $`F`$ has the same strong $`L^2`$ limit, retaining both conditions (16) and oddness.

The weighted derivatives $`(\exp(\pm t) f)_t`$ converge weakly in $`L^2`$ to the corresponding distributional derivatives of $`\exp(\pm t)F_\infty`$. Denote these weighted functions by $`X_{\pm,\infty}`$. On bounded frequency intervals
```math
       i\xi\widehat X_\sigma
          =\frac{\widehat{(\exp(\sigma t) f)_t}}
                         {S(\xi+i\sigma)}
```
for small e, and the denominator tends uniformly to one. Apply (13),(14) first on these intervals to $`Q_{\pm1}/\xi^2`$, and to $`Q_0+C`$ on the unweighted input, then increase the intervals. By weak lower semicontinuity and strong unweighted convergence,
```math
 \begin{aligned}
 \liminf\mathcal Q_e\ \ge\
    &\frac1{60}\sum_{\pm}\int_{\mathbb R}
               (|X_{\pm,\infty}''|^2+|X_{\pm,\infty}'|^2)\,dt\\
    &+\frac12\int_{\mathbb R}
         (|F_\infty''|^2/15-49|F_\infty'|^2/45)\,dt .                \tag{20}
 \end{aligned}
```
Primes here are t derivatives. In particular the displayed second derivatives are square integrable by boundedness from above in (17).

We retain rather than drop the positive part of (5). Write $`z_m(f)`$ for the resolvent applied to f, read in angle. Then
```math
 \frac{\mathcal P_e^+(W)}{4h^2}
  =\frac{12b}{\pi}\sum_{m\ge1}\frac{1}{(\pi m)^4}
      \int_0^1 \frac{\lambda (B/e)^3}{s\sqrt{1-s}}
                    \int_0^{\varphi_*}r\,|\partial_\varphi^2 z_m(f)|^2
                              \,d\varphi\,ds.                        \tag{21}
```
For each m the resolvent values converge to $`F_\infty`$ in local $`L^2(d\varphi\,ds)`$ in the open region $`0<s<1`$, $`0<\varphi<\varphi_*`$. One proof is that the integrated squared error from f on s intervals compactly inside $`(0,1)`$ is bounded by
```math
         C h\int_0^1\int_0^K r^2|\partial_\varphi f|^2\,d\xi\,ds
```
by (7). The double integral is bounded by $`C\int_0^\infty u^{-1} f_t^2\,dt`$ by interchanging, and on interior compact sets $`d\varphi`$ and $`dt`$ are comparable. Therefore second angle derivatives converge in distributions, and weakly in local $`L^2`$ by (21). On compact sets the factors $`b\lambda(B/e)^3`$ tend uniformly to one. Use lower semicontinuity first for finitely many m and compact interiors, then exhaustion and the series sum. Since
```math
 \int_{u^2}^1\frac{\sqrt{s-u^2}}{s\sqrt{1-s}}\,ds=\pi(1-u),
 \qquad
 \partial_\varphi^2 F_\infty=\frac{F_\infty''+p F_\infty'}{u^2},
```
this gives
```math
 \liminf\frac{\mathcal P_e^+(W)}{4h^2}\ge
    \frac1{15}\int_{\mathbb R}
             \frac{1-u}{u^3}(F_\infty''+p F_\infty')^2\,dt.          \tag{22}
```
The right side is finite. This is the extra derivative contribution which a low-frequency Taylor expansion alone would not justify.

### 7. The limiting operator

Write $`V=F_\infty`$. There is a useful identity for the weighted part of (20):
```math
 \frac14\sum_{\pm}\int (|X_{\pm,\infty}''|^2+|X_{\pm,\infty}'|^2)\,dt
       +\frac12\int (V''^2-V'^2)\,dt
                =\int M(V''+pV')^2\,dt .                            \tag{23}
```
For compact V the left side equals $`\int M(V''^2-V'^2)`$ by expanding the weighted derivatives. The final identity follows by integration by parts, since $`(Mp)'=M(1+p^2)`$. To justify (23) in general truncate V by a smooth cutoff on scale R. For $`X=\exp(\pm t)V`$ we have $`X',X''\in L^2`$ and $`X(t)=o(\sqrt{|t|})`$ at both ends by Cauchy–Schwarz on the tails. The first and second derivatives of the cutoff products thus converge in $`L^2`$. Apply the compact identity also to differences to obtain convergence in the right-hand norm, identifying the limit locally. This avoids any subtraction of two separately divergent integrals.

In (20) the difference from $`1/15`$ times the left side of (23) is $`-(23/45)\int V'^2\,dt`$. This cancels the corresponding term in (17). With (22) we have proved
```math
  \liminf\Phi_e\ \ge\
        \frac1{15}\int_{\mathbb R}\left[
             \frac{(V''+pV')^2}{u^3}
                   -\frac{10}{u}V'^2+24u V^2\right]dt .
```
Use $`\theta=\arcsin(\tanh t)`$, so $`d\theta=u\,dt`$. The bound becomes
```math
          \frac1{15}\int_{-\pi/2}^{\pi/2}
                (V_{\theta\theta}^2-10V_\theta^2+24V^2)\,d\theta .    \tag{24}
```
Here $`V\in H^2`$ in the angle by (18),(22),(23) and the weighted derivative bound. It vanishes at both endpoints because $`X_{\pm,\infty}=o(\sqrt{|t|})`$. It is odd. In the Dirichlet sine expansion on $`[0,\pi/2]`$ the eigenvalues, apart from $`1/15`$, are
```math
                       (4j^2-4)(4j^2-6),\qquad j\ge1 .
```
This follows by two integrations by parts and Parseval. The expression is nonnegative, and vanishes only on multiples of $`\sin(2\theta)=2up`$. The orthogonality in (16), taken in the original line measure, excludes every such multiple except zero. This contradicts $`\|V\|_2=1`$ on the line and $`\limsup\Phi_e\le0`$. The uniform lower bound, and therefore Theorem A, follow. $`\square`$

The proof gives no explicit maximum eccentricity. In particular the near-circle conclusion here is a statement for all sufficiently small **nonzero** e, not an assertion obtained by substituting zero into (1).
