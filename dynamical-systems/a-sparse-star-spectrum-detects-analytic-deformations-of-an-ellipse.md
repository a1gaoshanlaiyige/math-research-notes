# A sparse star spectrum detects analytic deformations of an ellipse
## One-sided first variations and finite tests without reflection symmetry

*Research draft. Not externally reviewed or formally verified. The classification step uses Theorem 1.4 of Huang's preprint [H] as a mathematical input.*

> **导读**　椭圆里有无穷多个同样长的最长五角星。把桌边往某处推一下，最长周长的右导数只报告所有这些星形中最大的变化，而不是逐个报告每一个。为什么这样的一个数还能看出不对称形变？
>
> 这里用五角星、七角星、九角星……中任意无穷子列。把各个起点的变化分解为平均值和起伏。平均值里的对数项记录了桌边速度的双轴对称部分，起伏的极大值则不能产生这样的对数项。先分离平均值，再把稀疏星形给出的信息传给一整段有理转数，最后用已有的线性分类定理。结果是：只要桌边速度实解析，不对称形变也逃不过检测，除非它只是刚体运动。
>
> 非线性结论有范围：在事先固定的任意有限参数联合实解析族里，可以从指定子列挑有限个数，在局部把原椭圆认出来。没有证明在全体附近的实解析桌子中用同一组有限数据就够，也没有证明两张任意非椭圆桌子可以互相区分。

### 1. Data and claims

Fix a noncircular ellipse $E$ with semiaxes $a>b>0$. For a positively oriented strictly convex closed curve, $L_{p,q}$ is the maximum perimeter of an inscribed polygon with $q$ edges and winding $p$. In a period-$2\pi$ boundary coordinate we take successive lifted increments in $[0,2\pi]$ summing to $2\pi p$. We use just
```math
 L_q=L_{(q-1)/2,q}, \qquad q\ge 3\ \text{odd}.
```
Every datum is one *maximum*, not the set of critical lengths. The marking $q$ is known.

We write nearby boundaries in the elliptic graph chart
```math
 X(s,\phi)=((a\cosh s+b\sinh s)\cos\phi,\,
            (b\cosh s+a\sinh s)\sin\phi),\qquad
 \Gamma_\mu(\phi)=X(\mu(\phi),\phi).
```
Thus $N=\partial_sX(0,\phi)=(b\cos\phi,a\sin\phi)$ is an outward normal of squared length $D=b^2\cos^2\phi+a^2\sin^2\phi$. A velocity field $W$ has graph speed $v=W\cdot N/D$; tangential reparametrizations are immaterial. Put
```math
 \mathcal R=D^{-1}\operatorname{span}_{\mathbb R}\{\cos\phi,\sin\phi,\sin 2\phi\},
 \qquad
 \mathcal T=\mathcal R+D^{-1}\operatorname{span}_{\mathbb R}\{1,\cos 2\phi\}.
```
These are respectively the infinitesimal Euclidean motions and the tangent space to the five-parameter family of ellipses. Indeed an infinitesimal rotation has numerator $(a^2-b^2)\sin\phi\cos\phi$; the two semiaxis velocities have numerators $b\cos^2\phi$ and $a\sin^2\phi$.

**Theorem A (one-sided detection).** For real analytic real-valued $v$ the right derivative
```math
 d_q(v)=\lim_{t\downarrow0}\frac{L_q(\Gamma_{tv})-L_q(E)}{t}
```
exists. Let $\mathcal Q$ be *any* unbounded set of odd $q\ge3$. Then
```math
 \left[\,d_q(v)=O_A(e^{-Aq})\ \text{for every } A>0,\ q\in\mathcal Q\,\right]
       \quad\Longleftrightarrow\quad v\in\mathcal R.                 \tag{1}
```
In fact the derivatives on the right vanish for all $q$. Equivalently, for every $v\notin\mathcal R$ there is $C(v,E)>0$ such that $|d_q(v)|\ge e^{-C(v,E)q}$ for every sufficiently large odd $q$. To see the equivalence, a failure of the latter assertion gives a strictly increasing sequence $q_j$ with $|d_{q_j}(v)|<e^{-jq_j}$. The left derivative gives the same test by $v\mapsto-v$.

**Theorem B (phase variation).** Let $S_q(v)$ be the sum of $v$ at the vertices of a maximizing $q$-star in $E$, as a function of starting phase. Then
```math
 \left[\,\operatorname{osc}S_q(v)=O_A(e^{-Aq})\ \text{for every } A>0,\
 q\in\mathcal Q\,\right]
       \quad\Longleftrightarrow\quad v\in\mathcal T.                 \tag{2}
```
Oscillation is maximum minus minimum. It corresponds to the gap of the two one-sided derivatives, up to a positive bounded factor bounded away from zero for large $q$. The transfer of (2) to an entire interval of rational caustics in §4 does not use [H]'s classification theorem.

**Theorem C (finite tests in analytic families).** Let $\Gamma_x$ be a family of boundaries through $E$ jointly real analytic in a finite-dimensional real parameter $x$ near zero and a periodic boundary parameter, with regular parametrizations. There are a finite subset $F\subset\mathcal Q$, $c>0$, and a neighborhood of zero such that
```math
 \max_{q\in F}|L_q(\Gamma_x)-L_q(E)|\ \ge\ c\|\mu_x\|_{L^2}.           \tag{3}
```
Here $\mu_x$ is the graph height after a small Euclidean motion making it orthogonal to $\mathcal R$. In particular the finite list locally distinguishes the reference ellipse up to congruence, even for singular parameterizations of a family. Both the list and the neighborhood may depend on the family. No rank condition on the parameter derivative is imposed. An analytic one-parameter deformation through $E$ preserving the indicated sparse data is therefore locally trivial up to Euclidean motions, even if only positive parameter values are used.

The same finite-test inequality holds on the possibly infinite-dimensional cone of small real analytic heights $\mu\perp\mathcal R$ obeying, for fixed $\delta,M>0$,
```math
 \sup_{|\operatorname{Im}\phi|<\delta}|\mu(\phi)|
 \le M\|\mu\|_{L^2}.                                                \tag{4}
```
This is a **relative** extension bound. An absolute bound on a strip, independent of the size of the displacement on the real circle, does not imply (4).

**Context.** [Pinto-de-Carvalho and Ramírez-Ros](https://arxiv.org/abs/1108.5582) obtain the elliptic subharmonic Melnikov sum and a nonpersistence result for entire angular velocities at odd periods. We require only a neighborhood of the real angle circle, not an entire extension. The algebraic classification in [Corvaja and Zannier, Proposition 5.1](https://doi.org/10.1112/plms.12561) concerns rational observables with pole restrictions. Our input [H] is [Guan Huang, *Interior caustics and rigidity near noncircular ellipses*, arXiv:2610.24848v3](https://arxiv.org/pdf/2610.24848v3), especially Theorem 1.4, equations (2)–(6), Lemma 4.1 and Corollary 4.7. It gives a classification from *all* rational traces in an interior band. Its nonlinear sparse theorem requires integrable caustics, not just maximal values, and constructs a particular family accumulating at an interior rational number. For comparison, [Fierobe, Kaloshin and Sorrentino](https://doi.org/10.1007/s00039-026-00760-2) consider symmetric deformations and the length spectrum; [Fierobe](https://arxiv.org/abs/2603.09439) distinguishes two ellipses using two values of the Mather function. Neither symmetry nor persistence of caustics on the perturbed table is an input here. No priority claim is intended.

### 2. Maximal polygons and directional derivatives

We use Jacobi's **parameter** $m$, the square of the modulus. Write $K=K(m)$, $K'=K(1-m)$, where $K(m)=F(\pi/2\mid m)$ and
```math
 F(\alpha\mid m)=\int_0^\alpha (1-m\sin^2 t)^{-1/2}\,dt .
```
Put $e=\sqrt{1-b^2/a^2}$. For $0<\lambda<b$ the confocal caustic of semiaxes $\sqrt{a^2-\lambda^2}$ and $\sqrt{b^2-\lambda^2}$ has
```math
 m=\frac{a^2-b^2}{a^2-\lambda^2},\quad
 J=F(\arcsin(\lambda/b)\mid m),\quad
 \rho=\frac{J}{2K},\quad
 P_m(u)=\operatorname{sn}(u\mid m)-i\operatorname{cn}(u\mid m)=e^{i\phi}.
                                                                    \tag{5}
```
On the real oval $\phi=\operatorname{am}(u\mid m)-\pi/2$, the step is $u\mapsto u+2J$, the circumference in $u$ is $4K$, and the outgoing unit chord $w$ satisfies $-w\cdot N=\lambda$. The rotation number increases from $0$ to $1/2$ as $\lambda$ increases from $0$ to $b$; see [H, §2]. In the normalized angle $\theta$ of [H, (3)], $u=K+2K\theta/\pi$. The difference in origin in our Fourier computations changes only a phase, not constancy.

**Lemma 2.1 (envelope).** At each reduced $p/q\in(0,1/2)$ the maximizers are precisely the confocal polygons (5), with arbitrary initial phase and $\rho=p/q$. For $\mu_t/t\to v$ uniformly as $t\downarrow0$, the right derivative of $L_{p,q}$ is
```math
 2\lambda\max_{u\in\mathbb R}\sum_{j=0}^{q-1}
                  v(\arg P_m(u+4Kj/q)).                             \tag{6}
```
For the two-sided path with velocity $v$, the left derivative uses the minimum instead. Thus vanishing of both derivatives really does force every orbit sum to vanish. Vanishing of just the right derivative at one $q$ does not imply this.

*Proof.* For clarity, the calibration argument of [H, Lemma 4.1] can be used directly. Let $h(x,y)$ be minus the chord length with $x<y<x+2\pi$, $f$ the increasing lifted next-impact map on the confocal graph, and $H'(x)=-h_1(x,f(x))$. Reflection says $h_2(x,f(x))=H'(f(x))$. Thus $h(x,y)-H(y)+H(x)$ is constant on the graph, and its $y$-derivative is
```math
 h_2(x,y)-h_2(f^{-1}(y),y)=\int_{f^{-1}(y)}^x h_{12}(s,y)\,ds .
```
The negative-chord twist $h_{12}<0$ follows from strict convexity (the two positive incidence sines times both speeds, divided by minus the chord length). The derivative is negative before $y=f(x)$ and positive after; the unique minimum persists on the closed edge strip. Summing telescopes since $H'$ is periodic and the total increment is fixed. The graph orbits are admissible closed polygons, so equality holds exactly on them.

The parameter space of polygons is compact: choose an initial point on the circle and the $q$ nonnegative increments at most $2\pi$ with the prescribed sum. The perimeters converge uniformly on it. Every limit of perturbed maximizers is a reference maximizer, and a neighborhood of the latter compact set has reference chord lengths bounded below by a positive constant for this fixed $q$. There the perimeter expansion to order $t$ is uniform. At a reference maximizing vertex its differential is the incoming minus outgoing unit direction dotted with $v N$, which is $2\lambda v$ by reflection. Evaluating the perturbed maximum at any reference maximizer gives the lower bound in (6); evaluating at perturbed maximizers and passing to subsequences gives the upper bound. Coprimality permits replacing $jp$ by $j$ in the sum. The negative direction gives the other claim. For the last warning one can choose a nonconstant trace at a fixed $q$, for example a cosine of frequency $q$ in the caustic angle, and subtract its maximum in that angle. $\square$

### 3. A compact contour for the nonzero modes

The complement of the half-step has no logarithmic singularity:
```math
 A(m)=K-J=F(\arcsin(e/\sqrt m)\mid m),
 \qquad A(1)=\operatorname{arctanh} e>0.                             \tag{7}
```
Indeed $\operatorname{sn}(K-J)=\operatorname{cn}(J)/\operatorname{dn}(J)=e/\sqrt m$, with $0<K-J<K$. The incomplete integral in (7) is holomorphic near $m=1$. A general rational $p/q$ satisfies
```math
 A=K(q-2p)/q.
```
At the odd stars $m=m_q$ we have $K=qA$, and $m_q\uparrow1$. With $r=(1-m)/m$, $r_q=(1-m_q)/m_q$, the logarithmic expansion of $K$ ([DLMF 19.12.1](https://dlmf.nist.gov/19.12.E1), modulus $\sqrt m$) gives
```math
 \log(1/r_q)=2A(1)q+O(1).                                          \tag{8}
```
Indeed $K=\frac12\log(1/r)+O(1)$, so first $\log(1/r_q)\asymp q$, then $q(A(m_q)-A(1))=O(qr_q)=o(1)$. Hence superexponential smallness in $q$ is flatness to every power of $r_q$.

Extend $v$ as $V(e^{i\phi})=v(\phi)$ on a circular annulus about the unit circle, shrinking it as needed. Set
```math
 V_\sigma(z)=\tfrac12(V(z)+\sigma V(-z)),\qquad \sigma=\pm1.
```
For the stars use the phase $s=\pi u/(2A)$, so the orbit sum is $2\pi$-periodic in $s$. Its Fourier coefficient of index $\ell$ is
```math
 c_{\ell,q}=\frac1{4A}\int_{-K}^{3K} V(P_m(u))e^{-i\omega_\ell u}\,du,
 \qquad \omega_\ell=\frac{\pi\ell}{2A},\quad m=m_q.                 \tag{9}
```
Indeed (6) sums the $q$ translates by $4A$ and the exponential has that period. Here and below we mean coefficients of the sum itself, before the factor $2\lambda$.

**Lemma 3.1 (analytic interpolation of aliases).** There is one complex neighborhood of $m=1$ and holomorphic functions $c_\ell(m)$ there, $\ell\in\mathbb Z\setminus\{0\}$, satisfying $|c_\ell(m)|\le C e^{-\kappa|\ell|}$ with $\kappa>0$, such that:

* at every sufficiently large odd $q$, $c_{\ell,q}=c_\ell(m_q)$;
* at *any* reduced $p/q$ with real $m$ in this neighborhood, $0<p/q<1/2$, the coefficient of index $h\ne0$ of the orbit sum in phase $s_q=\pi q u/(2K)$ is
```math
            (q-2p)c_{(q-2p)h}(m).                                  \tag{10}
```
In (10) $q$ can be even.

*Proof.* Put $H=4K'$ and $\sigma=(-1)^\ell$. The common periods of $\operatorname{sn},\operatorname{cn}$ include $4K$ and $iH$, and $P_m(u+2K)=-P_m(u)$ ([DLMF §22.4](https://dlmf.nist.gov/22.4)). For real $m$ close to one, take a large **fixed** $R>0$ and define
```math
 c_\ell(m)=
 \frac{\displaystyle\int_{\partial([-R,R]+i[0,H])}
                   V_\sigma(P_m(u)) e^{-i\omega_\ell u}\,du}
      {2A(1-\exp(H\omega_\ell))},\qquad \ell\ne0.                   \tag{11}
```
Orientation is counterclockwise. This is an integral along a boundary, **not** an assertion that the integrand is meromorphic in the enclosed rectangle. We give the necessary domain checks.

**The side bands.** For real $R\le|x|\le K$ write $s_0,c_0,d_0$ for $\operatorname{sn},\operatorname{cn},\operatorname{dn}$ at $x$ with parameter $m$, and $S,C,D_0$ for the same functions at real $y$ with parameter $1-m$. Addition and the imaginary transformation ([DLMF §22.8](https://dlmf.nist.gov/22.8), [§22.6(iv)](https://dlmf.nist.gov/22.6#iv)) give
```math
 \begin{aligned}
 \operatorname{sn}(x+iy\mid m)&=(s_0 D_0+i c_0d_0SC)/B,\\
 \operatorname{cn}(x+iy\mid m)&=(c_0 C-i s_0d_0S D_0)/B,\\
 B&=C^2+m s_0^2 S^2=1-d_0^2 S^2 .
 \end{aligned}                                                      \tag{12}
```
The simplified identities include $C=0$ by continuity. Uniformly in $y$, $|S|,|C|\le1$ and $\sqrt m\le D_0\le1$. As $R$ is taken large and then $m$ sufficiently close to one, $|s_0|\ge\operatorname{sn}(R\mid m)$ is arbitrarily close to one since the limit at fixed $R$ is $\tanh R$; both $c_0,d_0$ are then uniformly small. Thus $P_m(x+iy)$ is as close as desired to $\operatorname{sign}x$, and $B$ stays bounded away from zero. Both whole side bands, including their edges, map inside the annulus of $V$. Only there will the width be changed.

**The fixed-width boundary.** At $m=1$, $H=2\pi$ and $P_1=\tanh u-i\operatorname{sech}u$. The limiting horizontal edges map to the unit circle and the vertical ones stay close to $\pm1$. These edges avoid the poles of the limiting functions. Joint holomorphy near them follows, for instance, by analytic dependence for the Jacobi system
```math
 s'=cd,\quad c'=-sd,\quad d'=-m s c,\quad (s,c,d)(0)=(0,1,1).
```
One can continue from the origin along the bottom edge and then the two sides and top; the limiting solution remains finite on these compact paths. Local continuations agree on overlaps by uniqueness for real $m<1$ and the identity theorem in $m$. Since $H(m)$ is holomorphic at 1, the parametrized edges with endpoints $\pm R$ and $\pm R+iH(m)$ therefore give a holomorphic numerator for complex $m$ near one. This procedure never crosses the central poles or asks for $V$ at their images.

**Evaluation at resonance.** In (9), $\exp(-2iK\omega_\ell)=(-1)^{q\ell}=\sigma$. Splitting into the two half periods therefore changes (9) to
```math
 \frac1{2A}\int_{-K}^{K} V_\sigma(P_m(u))e^{-i\omega_\ell u}\,du .
```
By Cauchy's theorem in the two side bands of (12), the numerator of (11) equals the same boundary integral with $K$ in place of $R$. On those vertical edges the integrands agree by precisely the same sign computation, and the orientations are opposite. The top integral is minus the bottom integral multiplied by $\exp(H\omega_\ell)$. This proves (9)–(11) at the stars with no residual term.

For general $p/q$, put $d=q-2p$ and $\ell=dh$. Then $\omega_\ell=\pi hq/(2K)$ and $\exp(-2iK\omega_\ell)=(-1)^{hq}=(-1)^\ell$, regardless of the parity of $q$. The prefactor $q/(4K)$ in the analogue of (9) is $d/(4A)$. The same calculation yields (10).

**Uniform coefficient bound.** Move the bottom and top edges inward to heights $\delta$ and $H-\delta$, respectively, for small fixed $\delta>0$, shortening the vertical sides accordingly. Only neighborhoods of the original horizontal edges are used, so the integral is unchanged, first for real $m$ near one and then by analytic continuation. For complex $m$ use the straight segments between $\pm R+i\delta$ and $\pm R+i(H(m)-\delta)$ and the corresponding horizontal edges. Put $\omega_1=\pi/(2A)$, $T=\operatorname{Re}(H\omega_1)$. At $m=1$ we have $0<\operatorname{Im}(\omega_1 u)<T$ on the shortened contour. By compactness, after shrinking the common complex neighborhood there is a fixed $\kappa>0$ with
```math
 \kappa\le\operatorname{Im}(\omega_1u)\le T-\kappa
```
on it, and $T$ stays positive and bounded away from zero. For $\ell>0$ the numerator is $O(e^{\ell(T-\kappa)})$ and $|1-e^{H\omega_\ell}|\ge e^{\ell T}-1$; for $\ell<0$ the numerator is $O(e^{-|\ell|\kappa})$ and the denominator factor has modulus at least $1-e^{-|\ell|T}$. This proves the bound. $\square$

### 4. From the sparse sequence to an interior band

If the left side of (2) holds, then each nonzero $c_\ell(m_q)$ is flat in $r_q$ along the prescribed subsequence, since subtracting the minimum does not change a nonzero Fourier coefficient. By holomorphy at $m=1$, each $c_\ell$ vanishes identically on the common disk. Equation (10) gives constant traces at **every** rational in some interval $(\rho_0,1/2)$; one may take a smaller nonempty open interval compactly contained in it.

Now apply [H, Theorem 1.4] to the real $L^2$ function $v$. Its input is constancy almost everywhere of the $q$-term sum in the normalized caustic angle for every reduced $p/q$ in the chosen interval. Our sums are constant everywhere; the changes of phase and the permutation of the vertices in (6) do not affect that condition. Its conclusion is precisely $v\in\mathcal T$ up to null sets, hence everywhere by continuity. The converse follows from [H, Corollary 4.7], or by varying the five ellipse parameters and differentiating the equal perimeters of the confocal family at fixed rational rotation (vertex motions along the reference boundary make no first-order contribution). This proves Theorem B.

### 5. The mean records the symmetric part

Write
```math
 v_0(\phi)=\tfrac14(v(\phi)+v(-\phi)+v(\pi-\phi)+v(\pi+\phi)).
```
This notation denotes averaging under both axis reflections, not averaging in the caustic angle. There are analytic germs $G_v(r),H_v(r)$, linear in $v$, with
```math
 c_{0,q}= G_v(r_q)\log r_q + H_v(r_q),\qquad
 G_v\equiv0\quad\Longleftrightarrow\quad v_0\equiv0.                 \tag{13}
```
In the latter case the mean vanishes at every caustic.

Indeed, suppressing the evaluation at $m_q$, (9) at frequency zero gives
```math
 \begin{aligned}
 \frac1{4A}\int_0^{2\pi}\frac{v(\phi)\,d\phi}{\sqrt{1-m\cos^2\phi}}
 &=\frac1{A\sqrt m}\int_0^1\frac{f(x)\,dx}{\sqrt{x^2+r}},\\
 f(x)&=\frac{v_0(\arcsin x)}{\sqrt{1-x^2}},\qquad m=(1+r)^{-1}.
 \end{aligned}                                                      \tag{14}
```
We used $d\phi/du=\operatorname{dn}(u\mid m)>0$ on the real circle. Near zero $f(x)=\sum_{j\ge0}f_j x^{2j}$ is even analytic. Choose $\epsilon>0$ strictly inside the convergence radius. The part of (14) from $\epsilon$ to one is analytic near $r=0$ by integrable domination. For the remainder let $I_j=\int_0^\epsilon x^{2j}(x^2+r)^{-1/2}\,dx$. Then for $r>0$
```math
 I_0=\log(\epsilon+\sqrt{\epsilon^2+r})-\tfrac12\log r,\qquad
 I_j=\frac{\epsilon^{2j-1}\sqrt{\epsilon^2+r}}{2j}
     -\frac{2j-1}{2j}r I_{j-1}\quad(j\ge1).
```
The analytic parts are $O_\epsilon(\epsilon^{2j})$ on $|r|\le\epsilon^2/2$ by the recurrence. Thus the sums converge normally and
```math
 G_v(r)=-\frac1{2A\sqrt m}\sum_{j\ge0} f_j
                   \frac{\binom{2j}{j}}{4^j}(-r)^j.                 \tag{15}
```
All multipliers are nonzero. Consequently the germ $G_v$ determines the germ of $v_0$ at the right-hand endpoint of the long axis and, by real analyticity, all of $v_0$. This proves (13).

### 6. Separating the maximum from the logarithm

Lemma 3.1 and (13) give a single jointly analytic $2\pi$-periodic function
```math
 B_v(r,s)=H_v(r)+\sum_{\ell\ne 0}c_\ell((1+r)^{-1})e^{i\ell s}
```
near $\{0\}\times\mathbb T$, with
```math
 S_q(v)(s)=G_v(r_q)\log r_q+B_v(r_q,s).                             \tag{16}
```
The series is real on real arguments: the coefficient reflection identities hold at the infinite sequence $m_q$ and hence as germs. Joint analyticity is important: an arbitrary smooth maximum would not justify the next argument.

**Lemma 6.1.** Let $B(r,s)$ be real analytic near $\{0\}\times\mathbb T$, and $G(r)$ analytic near zero. If
```math
 G(r_j)\log r_j+\max_s B(r_j,s)=O_N(r_j^N)\qquad\text{for every }N
```
along some positive $r_j\to0$, then $G\equiv0$. The same holds with the maximum replaced by the difference of maxima of two such functions.

*Proof.* It suffices to give, on an infinite subsequence, a monic polynomial $P(r,Y)$ of positive degree with analytic coefficients at zero that annihilates the indicated extremal value $Y_j$. If $B$ is independent of phase, use $Y-B(r,0)$. Otherwise write $\partial_s B=r^k D_*(r,s)$ with $D_*(0,\cdot)$ not identically zero. Pass to a subsequence with maximizing phases tending to $s_*$. Then $D_*(0,s_*)=0$ is a zero of finite order. On a small circle in the complexified local phase around this point, $D_*$ is nonzero for small complex $r$. Its zeros $\zeta$ inside, counted with multiplicity, are constant in number $n\ge1$. The power sums of $B(r,\zeta)$ are analytic in $r$ by
```math
 \sum_\zeta B(r,\zeta)^j=\frac1{2\pi i}\oint
        B(r,z)^j\,\frac{\partial_zD_*(r,z)}{D_*(r,z)}\,dz .
```
Newton's identities therefore give the required polynomial $\prod_\zeta(Y-B(r,\zeta))$; no branch of the extremizing phase was assumed analytic. For a difference of maxima take a common subsequence and the polynomial with roots all pairwise differences of the two lists, whose coefficients are symmetric in each list separately.

Now $P(r_j,-G(r_j)\log r_j)$ is flat, since replacing $Y_j$ by $-G(r_j)\log r_j$ changes it by a flat quantity (both arguments are bounded along the subsequence). But $P(r,-G(r)\log r)$ is a finite polynomial in $\log r$ with analytic coefficients and leading coefficient $(-G(r))^{\deg_Y P}$. If some coefficient is nonzero as a germ, take the least order of vanishing of the nonzero coefficients, and at that order take the greatest logarithmic power. Its nonzero leading term dominates as $r\downarrow0$. This contradicts flatness. $\square$

By (6), (8), (16), and $\lambda_q\to b>0$, the left side of (1) implies $G_v\equiv0$. Thus the mean of $S_q(v)$ is exactly zero. In particular its maximum $M_q$ is nonnegative. For every $\ell\ne0$,
```math
 |c_\ell(m_q)|\le \frac1{2\pi}\int_0^{2\pi}(M_q-S_q(v)(s))\,ds
                 =M_q.
```
The maximum is flat along the given sequence; §4 therefore gives $v\in\mathcal T$. Since $v_0=0$, the two semiaxis terms are absent and $v\in\mathcal R$. Conversely a Euclidean motion preserves all perimeters and has the indicated graph velocity, so (6) yields zero. This proves Theorem A.

**Additional information.** If instead $d_q(v)-d_q(w)$ is superexponentially small on the subsequence, the difference statement in Lemma 6.1 gives $v_0=w_0$. We are not asserting that $v-w$ must be rigid for arbitrary $v,w$: taking a maximum is not linear, and reflections of an asymmetric velocity already give ambiguities. If $w\in\mathcal T$, however, its orbit sums are constant; then $d_q(v)-d_q(w)=d_q(v-w)$, and $v-w\in\mathcal R$.

### 7. Finite tests and nonlinear consequences

First suppose (4) holds. Normalize nonzero heights by their real $L^2$ norm. Their closure in the uniform norm on the real circle is compact by normal-family compactness on a smaller strip, consists of real analytic functions, and has $L^2$ norm one and zero projection on $\mathcal R$. For every element $v$ of this closure there exists $q\in\mathcal Q$ with $|d_q(v)|>0$, by Theorem A. Each $d_q$ is continuous in the uniform norm by (6). A finite subcover gives a finite list $F$ and a common positive lower bound on $\max_{q\in F}|d_q(v)|$. The conclusion (3) follows for sufficiently small heights, with a possibly smaller constant: otherwise take a sequence tending to zero in $L^2$, pass to a uniformly convergent subsequence of normalized heights, and apply Lemma 2.1 for each of the finitely many $q$ with $t=\|\mu\|_{L^2}$. This uses no estimate uniform in $q$.

For a finite-parameter jointly analytic family through $E$, reparametrize near $E$ by the graph chart in §1. This is jointly analytic by the local analytic inverse function theorem and compactness of the circle. Apply a small translation and rotation to impose orthogonality to $\mathcal R$ by integrating the new height against a basis of $\mathcal R$. The derivative of these three equations in the three motion parameters at $E$ is invertible: it is a Gram pairing with the independent motion velocities in §1. The implicit function theorem therefore gives jointly real analytic adjusted heights $\mu_x(\phi)$, with $\mu_0=0$. The polygon lengths are unchanged.

It remains to check (4) even at singularities of the family. By joint analyticity and compactness, the adjusted heights extend holomorphically to a fixed slightly larger strip than $|\operatorname{Im}\phi|\le\delta$ for real $x$ near zero, analytically in $x$. The function
```math
 T(x)=\int_0^{2\pi}\mu_x(\phi)^2\,d\phi
```
is real analytic. If the relative bound failed in every neighborhood, there would be real $x_j\to0$, complex phases $z_j$ in the closed strip modulo $2\pi$, and $u_j\downarrow0$ with
```math
               0<T(x_j)<u_j^2|\mu_{x_j}(z_j)|^2 .
```
Take a limit point $z_*$. The conditions above, together with $u>0$ and $|\operatorname{Im}z|\le\delta$, define a semianalytic set in real coordinates near $(0,z_*,0)$. By the real analytic curve selection lemma (e.g. [Niederman, Theorem II.5](https://www.imo.universite-paris-saclay.fr/~biblio/ppo/2003/fic/ppo_2003_62.pdf#page=7)), they hold along an analytic arc $(x(t),z(t),u(t))$ converging to that point for $t\downarrow0$. On this arc,
```math
       \mu_{x(t)}(\phi)=t^k f(\phi)+O(t^{k+1}),\qquad f\not\equiv0
```
uniformly on the closed strip, for some finite $k$ since $T(x(t))>0$. Holomorphy implies $f$ is not identically zero on the real circle either. Then $T(x(t))\sim t^{2k}\|f\|_2^2$ while the upper bound is $o(t^{2k})$, a contradiction. This proves (4) and Theorem C.

**What has and has not been obtained.** The one-sided result controls the first nonrigid jet, not just the velocity of a two-sided path. If the first nonzero height in the motion-normalized chart is $t^k v$, the positive-parameter coefficient is (6) irrespective of the parity of $k$. The finite-test result is a local comparison *with the fixed ellipse*, not a pairwise embedding theorem. The size of the detected signal may depend strongly on the perturbation. In particular a sequence of directions escaping every bound (4) is not ruled out by the compactness argument. At a circle the argument genuinely fails: for a single fixed trigonometric harmonic in the radial velocity, all large regular star sums vanish by Fourier orthogonality.
