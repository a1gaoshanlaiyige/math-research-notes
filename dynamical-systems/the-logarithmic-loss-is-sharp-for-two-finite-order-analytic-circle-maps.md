# The logarithmic loss is sharp for two finite-order analytic circle maps
## A pair of orders eight and twelve and a hyperbolic correlation test

*Research draft. Not externally refereed or formally verified. We use the circle estimate and the maximum-gap argument in [Every distinct pair of elliptic billiard clocks expands and acts minimally](every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) ([M]). This is a sharpness result for the general circle theorem, **not** for the geometric inequality on actual ellipses. No priority claim is made.*

> **导读**　上篇的对数会不会仅仅是证明留下的损失？对一般圆周作用，不能去掉，甚至不能换成更小次幂。这里只用两种走法：一种走十二次复位，另一种走八次复位，都解析、都与半转交换。联合轨道仍然稠密。
>
> 让一个最高频率为 $`N`$ 的函数每走一步尽量变成自己的相反数。单位均方范数下，能达到的最小联合误差正好是 $`1/\log N`$ 这个量级。上界来自双曲曲面上的测地线长时间平均，不是把群作用当成保 Lebesgue 测度的等距变换。

### 1. An explicit pair

On the circle of length $`2\pi`$ let
```math
 \begin{gathered}
   k=\sqrt3-\sqrt2,\qquad
   \tan\phi(x)=k\tan x,\qquad
   \phi(0)=0,\qquad\phi(x+\pi)=\phi(x)+\pi,\\
             R(x)=x+\pi/6,\qquad
             S(x)=\phi^{-1}(\phi(x)+3\pi/4).
                                                                    \tag{1}
 \end{gathered}
```
Use the continuous increasing lift, analytic also through the tangent poles. These maps commute with the half turn and have respective rotation numbers $`1/12,3/8`$. Use ordinary scalar composition, with no square-root Jacobian. For real trigonometric polynomials of degree at most $`N`$ put
```math
 \epsilon_N=\inf_{\|f\|_2=1}
        \left(\|f+f\circ R\|_2^2+\|f+f\circ S\|_2^2\right)^{1/2},       \tag{2}
```
where the norms use normalized Lebesgue measure.

**Theorem.** The pair generates a minimal expanding circle action, and
```math
             \frac{c}{\log(2+N)}\le\epsilon_N
                      \le \frac{C}{\log(2+N)} .                    \tag{3}
```
The same estimates hold if the infimum is restricted to functions of period $`\pi`$. Consequently the exponent one on the logarithm in [M, Theorem C] cannot be decreased, even for two fixed real analytic maps of finite order with both prescribed multipliers $`-1`$.

The lower bound follows from [M, (8)] once we check the dynamics. The geometric argument of [M, §2] applies verbatim to (1): $`\phi`$ is odd, commutes with a half turn and fixes $`\pi/2`$; its derivative $`k/(\cos^2 x+k^2\sin^2 x)`$ increases strictly with distance to $`\pi\mathbb Z`$. Moreover
```math
                     \phi(5\pi/12)>\pi/8,
```
since $`k(2+\sqrt3)>\sqrt2-1`$. These are precisely the clock conditions (6)–(7) there for the stated rotation numbers. Briefly, $`R`$ can put a point at distance at least $`5\pi/12`$ from $`\pi\mathbb Z`$, and in the second clock a power of $`S`$ can reduce that distance in phase two to at most $`\pi/8`$, giving expansion. The phase-two midpoint of any phase-one arc of length $`L<\pi`$ centered at $`x\in[0,\pi/2]`$ is at least $`\phi(x)`$ and at most $`\pi/2`$. The lower bound follows by integrating $`\phi'(x+t)\ge\phi'(x-t)`$ for $`0\le t\le L/2`$. For a fixed phase-two length below $`\pi`$, the phase-one length strictly decreases with the distance of the phase-two midpoint to $`\pi\mathbb Z`$, using the reverse derivative inequality for $`\phi^{-1}`$. Thus the same moves would enlarge a largest gap of a nonempty proper closed invariant set, impossible. A largest gap would have length at most $`\pi/6`$ by invariance under $`R`$. By Parseval the norm on the left of [M, (8)] is at least $`1/\log(\mathrm e+\sqrt{1+N^2})`$ for the polynomials in (2), proving the lower bound.

### 2. A compact surface with the required signs

Use the upper half-plane with curvature $`-1`$ and its boundary coordinate $`z=\tan x`$, so that the $`x`$ circle in (1) is a double cover of the boundary. A positive rotation about $`i`$ by angle $`2h`$ acts on $`z`$ by the matrix
```math
             M_h=\begin{pmatrix}\cos h&\sin h\\-\sin h&\cos h\end{pmatrix}.
```
Let $`B=M_{\pi/6}`$ and let $`A`$ be the rotation by $`\pi/2`$ about $`i/k`$, that is, $`M_{\pi/4}`$ conjugated by the change of variable $`z\mapsto kz`$ taking its center to $`i`$. Then $`R,S`$ project to $`B,A^3`$ respectively.

The group $`\Gamma`$ is the orientation-preserving hyperbolic triangle group
```math
                  \langle A,B\mid A^4=B^6=(AB)^2=1\rangle .          \tag{4}
```
For the triangle construction and presentation see [Jones, §6.1, PDF p. 13](https://www.icts.res.in/sites/default/files/1285058955JonesWshopGAC.pdf#page=13). Indeed the triangle has angles $`\pi/4,\pi/6,\pi/2`$. The distance $`d`$ of the first two vertices satisfies $`\cosh d=\cot(\pi/4)\cot(\pi/6)=\sqrt3`$ by the hyperbolic cosine rule. Equivalently multiplying the two rotation matrices with centers $`i,i e^d`$ gives trace zero for the product exactly at that distance. As $`e^{-d}=k`$, we have the claimed realization up to an isometry. The group is cocompact, with a fundamental region of two triangles. The nontrivial torsion is conjugate to nonidentity powers of the vertex rotations: a finite-order element fixes an interior hyperbolic point, whose stabilizer in the tessellation is trivial off the vertices for orientation-preserving elements.

To avoid orbifold spectral issues use the finite quotient
```math
 \Gamma\longrightarrow \mathfrak S_4\times\mathbb Z/2,\qquad
 A\mapsto (a,0),\quad B\mapsto (a^{-1}(12),1),\qquad a=(1234).
                                                                    \tag{5}
```
Take products right to left. The second permutation is a three-cycle and the product of the two permutations is $`(12)`$; thus the three orders $`4,6,2`$ are preserved. The cube of the image of $`B`$ gives the second factor, and $`a,(12)`$ generate the first. The kernel is torsion-free by the preceding description. We have a smooth compact connected surface $`Y`$ obtained from the hyperbolic plane by that kernel. The character
```math
                 \chi(\sigma,j)=\operatorname{sgn}(\sigma)(-1)^j
```
sends both $`A,B`$ and hence also $`A^3`$ to $`-1`$.

Take a real smooth Laplace eigenfunction $`u`$ on $`Y`$, of unit $`L^2`$ norm for normalized area, transforming by $`\chi`$. Such a function exists: the finite quotient acts by isometries, and its sign projection is nonzero by taking a small bump near a point with trivial stabilizer. This projection commutes with the Laplacian and so is nonzero on some eigenspace by the [compact spectral theorem, Canzani, Theorem 2](https://canzani.web.unc.edu/wp-content/uploads/sites/12623/2018/07/Spectral-Geometry-Laval-minicourse.pdf#page=30). The eigenvalue $`\lambda`$ of the nonnegative Laplacian is positive since constants are excluded. Continue to denote the lift by $`u`$; it and its hyperbolic gradient are bounded, and
```math
                  u(\gamma p)=\chi(\gamma)u(p),\qquad\gamma\in\Gamma.
                                                                    \tag{6}
```

### 3. Long averages with positive variance

For a point $`p`$ of the hyperbolic plane and endpoint $`\zeta`$ on its ideal boundary, let $`c_{p,\zeta}(t)`$ denote the complete unit-speed geodesic with $`c_{p,\zeta}(0)=p`$ and forward endpoint $`\zeta`$. For a real nonzero $`\psi\in C^\infty_c((1,2))`$ set
```math
                  V_{p,T}(\zeta)=\int_{\mathbb R}\psi(t/T)
                              u(c_{p,\zeta}(t))\,dt .                \tag{7}
```
Average in $`p`$ on a fixed compact fundamental polygon for $`Y`$, using normalized area $`dp`$, and let $`d\nu_p`$ on endpoints be the image of normalized angular measure of unit tangent directions at $`p`$. We claim
```math
      \int\!\int |V_{p,T}(\zeta)|^2\,d\nu_p(\zeta)\,dp
                    \sim c_\lambda T\int_{\mathbb R}\psi^2,\qquad
                                    c_\lambda>0 .                    \tag{8}
```

Here are details that avoid a mixing-rate or a nonzero-variance hypothesis. On the unit tangent bundle the area-times-angle probability is geodesic-flow invariant. For instance in upper half-plane coordinates $`(x,y)`$ and Euclidean direction angle $`\theta`$, the flow vector field is $`(y\cos\theta,y\sin\theta,-\cos\theta)`$ by the geodesic equations, and its divergence with density $`y^{-2}`$ vanishes. Thus the correlation of the two factors at times $`t,r`$ in (7) depends only on $`t-r`$. Averaging the lifted eigenfunction over directions at a fixed basepoint for time $`a`$ gives $`u(p)\Phi_\lambda(a)`$, where the even solution regular at zero is given by
```math
 \begin{gathered}
   \Phi_\lambda''+\coth(a)\Phi_\lambda'+\lambda\Phi_\lambda=0,\quad
   \Phi_\lambda(0)=1,\quad\Phi_\lambda'(0)=0,\\
   \Phi_\lambda(a)=
      \frac1{2\pi}\int_0^{2\pi}(\cosh a+\sinh a\cos\theta)^{-s}\,d\theta,
     \qquad s(1-s)=\lambda,\quad 0<\Re s<1 .                        \tag{9}
 \end{gathered}
```
Indeed the radial equation follows by averaging the hyperbolic Laplacian in polar coordinates. Regular uniqueness follows by integrating $`(\sinh a\,\Phi')'=-\lambda\sinh a\,\Phi`$. For the integral formula apply the same average to the eigenfunction $`y^s`$ about $`i`$ in the half-plane: height at time $`a`$ is $`(\cosh a+\sinh a\cos\theta)^{-1}`$ with angle measured from the downward vertical, as is also seen by the disk map taking $`i`$ to zero. Since $`u`$ has unit mean square, the correlation is exactly $`\Phi_\lambda(t-r)`$.

This correlation is absolutely integrable. In fact
```math
       \cosh a+\sinh a\cos\theta
          =|\sin\theta|\cosh(a+\operatorname{arctanh}(\cos\theta))
```
off the two axial directions, so absolute integrability of the double integral follows from $`0<\Re s<1`$. Integrating first in $`a`$ and using the beta integral gives
```math
      c_\lambda=\int_{\mathbb R}\Phi_\lambda(a)\,da
           =\frac{\Gamma((1-s)/2)\Gamma(s/2)}
                         {\Gamma(1-s/2)\Gamma((1+s)/2)}>0.          \tag{10}
```
This is positive either by the real arguments when $`0<s<1`$ or by the conjugate factors for $`\Re s=1/2`$. Substituting the correlation in the squared norm in (8) and dividing by $`T`$ gives
```math
              \int_{\mathbb R}\Phi_\lambda(a)
                 \left(\int_{\mathbb R}\psi(v)\psi(v-a/T)\,dv\right) da .
```
Dominated convergence proves (8). The same result applies with $`\psi'`$ in place of $`\psi`$.

### 4. Why each generator costs one derivative of the window

Lift the boundary functions (7) to $`v_{p,T}(x)=V_{p,T}(\tan x)`$ of period $`\pi`$. Normalized Lebesgue measure in $`x`$ pushes to $`\nu_i`$ since the rotations about $`i`$ act by translation on this coordinate. The endpoint measures $`\nu_p`$ are uniformly equivalent to $`\nu_i`$ for $`p`$ in the compact polygon: an isometry taking $`i`$ to $`p`$ acts by a smooth boundary diffeomorphism, and the isometries can be chosen in a compact family. In particular
```math
        \int\|v_{p,T}\|_2^2\,dp\asymp T,\qquad
        \int\|v^{[1]}_{p,T}\|_2^2\,dp=O(T),                          \tag{11}
```
where the superscript means replacing $`\psi`$ by its derivative, not differentiating in $`x`$.

For either $`\gamma=B,A^3`$ the generator applied to (7) yields
```math
        V_{p,T}(\gamma\zeta)
          =-\int\psi(t/T)u(c_{\gamma^{-1}p,\zeta}(t))\,dt             \tag{12}
```
by (6). The two geodesics with the same endpoint and starting points $`p,\gamma^{-1}p`$ coincide up to a bounded time shift and an exponentially small distance error as $`t\to+\infty`$. More precisely there exists $`a=a(p,\gamma,\zeta)`$ uniformly bounded with
```math
      d(c_{\gamma^{-1}p,\zeta}(t),c_{p,\zeta}(t+a))\le C e^{-t},
                            \qquad t\ge0.                            \tag{13}
```
Send $`\zeta`$ to infinity by a rotation about $`i`$, in a compact family. The starting points remain in a compact set. The two rays are vertical lines of heights $`y_2 e^t`$ and $`y_1 e^t`$, so take $`a=\log(y_2/y_1)`$ and compare along a horizontal segment, proving (13).

By the bounded hyperbolic gradient the error this causes in (12) is $`O(e^{-T})`$. Shift the integration variable and use
```math
        \psi(t/T)-\psi((t-a)/T)=\frac aT\,\psi'(t/T)+O(T^{-2}).
```
All terms are supported in an interval of length $`O(T)`$ independent of the endpoint, and $`u`$ is bounded. We obtain
```math
         V_{p,T}(\zeta)+V_{p,T}(\gamma\zeta)
               =\frac aT V^{[1]}_{p,T}(\zeta)+O(T^{-1}).
```
The shift can depend on the endpoint. Its uniform bound and (11) suffice to conclude
```math
    \int \left(\|v_{p,T}+v_{p,T}\circ R\|_2^2
                   +\|v_{p,T}+v_{p,T}\circ S\|_2^2\right)dp=O(1/T).
                                                                    \tag{14}
```
Crucially we estimated the squared norm of the derivative-window average in (11); a length-times-supremum bound there would give a different order.

### 5. A genuine finite Fourier cutoff

In hyperbolic polar coordinates the angular derivative at time $`t>0`$ has length $`\sinh t`$. Changing from $`x`$ to unit-tangent angle at $`p`$ costs a uniformly bounded derivative on the compact polygon. The bound on the hyperbolic gradient and (7) therefore give
```math
                      \|\partial_x v_{p,T}\|_\infty\le C e^{2T}.
```
Let $`\Pi_N`$ be the Fourier projection on $`|n|\le N`$. With $`T=(\log N)/3`$ we have uniformly
```math
                   \|(I-\Pi_N)v_{p,T}\|_2\le C N^{-1}e^{2T}=C e^{-T}.
```
Both fixed pullbacks are bounded on ordinary $`L^2`$. Therefore for $`f_{p,T}=\Pi_N v_{p,T}`$ the mean squared norm in (11) is still bounded below by $`cT`$, and the integral in (14) is still $`O(1/T)`$. Comparing the two integrals gives some $`p`$ with nonzero polynomial and squared joint error at most $`C/T^2`$ times its squared norm. Normalization proves the upper bound in (3) for all sufficiently large $`N`$, hence for all $`N`$ after changing the constant. Only even Fourier indices occur because of period $`\pi`$. $`\square`$

**Limits of the example.** The derivative monotonicity, phase-margin test, analyticity, rational step orders and half-turn symmetry used for minimality and expansion all hold here. We have not shown that the two charts arise from a common Euclidean ellipse. The example establishes sharpness of the general group estimate and a limitation of arguments based only on these clock properties.
