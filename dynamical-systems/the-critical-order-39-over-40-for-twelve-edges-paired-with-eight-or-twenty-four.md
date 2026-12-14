# The critical order 39/40 for a twelve-edge polygon paired with eight or twenty-four edges
## Cubic packets, a finite coloring over the integers modulo four, and an endpoint test

*Research draft. Not externally refereed or formally verified. The lower bounds and notation come from [When the lower-valuation polygon has an odd factor](when-the-lower-valuation-polygon-has-an-odd-factor.md) ([C]); geometric estimates use [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]) and [An odd prime changes the sharp polygon stability exponent](an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) ([O]). The elementary dual covering argument is in [Sharp polygon stability with a dyadic first denominator](sharp-polygon-stability-with-a-dyadic-first-denominator.md) ([F]). The finite calculation in this paper is supplied as executable exact arithmetic in the appendix. No priority claim is made.*

> **导读**　考虑两个凸多边形最大周长各自超过方向宽度预测值的量。一种有十二条边，另一种有八条或二十四条边，所有互素绕数都可选。我们证明共同控制的稳定阶上确界恰为 $`39/40`$。小于它都行，大于它都不行；端点本身仍未定。这和四边形配二十四边形的 $`11/12`$ 不同。
>
> 反例的关键不是搜一批接近圆的图形，而是给一大簇波包选出相容的相位。椭圆时钟作用在波包的位置上，前两阶决定它移到哪里，第三阶决定它变成什么相位。把位置标签按四取余，问题化为一个有 $`96`$ 或 $`256`$ 个状态的着色约束。附录用整数和有理数检查全部十二组绕数。最后一节把端点的两种可能和一组具体的根式逼近问题联系起来。

### 1. Result

Use a compact plane convex body with interior, support $`h`$ in normal angle $`\theta`$ and diameter $`D_B`$. Write $`L_\rho`$ for the maximal inscribed perimeter at reduced mark $`\rho=p/q\in(0,1/2)`$ with $`q`$ edges and winding $`p`$, as in [C, §1]. To fit an ellipse choose $`0<b\le1`$ and major direction $`\psi`$, with Jacobi parameter $`m`$ and data
```math
 \begin{gathered}
 K=K(m),\quad b=\operatorname{dn}((1-2\rho)K\mid m),\quad
 t=\operatorname{sn}(2\rho K\mid m),\quad \gamma=mt^2,\quad \eta=1-b^2,\\
 H=\sqrt{1-\eta\sin^2(\theta-\psi)},\qquad
 Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
 \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}h/Q_\gamma\,d\theta,\qquad
 r=h-P_1h-\langle h\rangle H/\langle H\rangle .
 \end{gathered}
```
Here $`\langle\cdot\rangle`$ is circular mean and $`P_1`$ projects to first harmonics. Label the marks and fits $`i=1,2`$ and consider
```math
   q_1=12,\qquad q_2\in\{8,24\},\qquad
   p_1\in\{1,5\},\qquad
   p_2\in\begin{cases}\{1,3\}&q_2=8,\\
                       \{1,5,7,11\}&q_2=24 .
          \end{cases}                                             \tag{1}
```

**Theorem A.** Fix any pair (1) and $`0<b_*<1`$. The supremum of orders $`s`$ for which
```math
          D_B(\delta_1+\delta_2)
               \ \ge\ c_s\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)    \tag{2}
```
holds with some $`c_s>0`$, uniformly in all bodies and independent fits $`b_i\ge b_*`$, is $`39/40`$. The same supremum holds at independently optimized fits for bodies containing a disk of radius $`\kappa D_B`$ for fixed $`0<\kappa<1/2`$. Every $`s>39/40`$ fails even with a common fit on the left and distance to the entire ellipse family on the right, on smooth positively curved examples approaching the circle in $`C^1`$.

The estimate for $`s<39/40`$ is [C, Theorem], since $`\operatorname{lcm}(q_1,q_2)=24`$ and $`\varphi(12)=4`$. We prove the converse. We do not claim the endpoint itself: §7 gives sufficient arithmetic tests in opposite directions.

### 2. The cubic coordinate change

Use a common unrotated ellipse and the increasing phases of [C],
```math
    x_i'=\frac{\pi}{2K_i H Q_{\gamma_i}},\quad x_i(-\pi/2)=-\pi/2,\quad
    x=x_2,\quad \phi=x_1 x_2^{-1},\quad R_\beta(x)=x+\beta .
```
In the $`x`$ coordinate the primitive steps are $`S=\phi^{-1}R_{\pi/6}\phi`$ and $`R=R_{2\pi/q_2}`$; the measured steps are their $`p_i`$-th powers. We first give an expansion with a parameter chosen to remove the extra cubic second harmonic:
```math
 \begin{gathered}
    \phi(x)=x+\tau\sin2x+\tau^2\lambda\sin4x+\tau^3\mu\sin6x
                                                  +O(\tau^4),\\
    g_i=\tan^2(\pi\rho_i),\qquad \sigma=\eta/(2-\eta),\qquad
    \tau=(g_1-g_2)\sigma/4+O(\sigma^3),\\
    \lambda=\frac{3g_1-g_2+2}{4(g_1-g_2)}
      =\frac14+\frac{1+\cos(2\pi\rho_2)}
                   {2(\cos(2\pi\rho_2)-\cos(2\pi\rho_1))},\qquad
    \mu=\lambda^2+\lambda/2-5/48 .                                  \tag{3}
 \end{gathered}
```
These are **displacement**, not flow, coefficients. All Taylor expansions are smooth in the angular variable with remainders in each fixed derivative norm. The value of $`\tau`$ may be chosen as the exact Fourier sine coefficient of order two of $`\phi-\mathrm{id}`$; it has nonzero derivative at zero, so sufficiently small values of the appropriate sign can be prescribed.

Here are details of (3). For one mark write $`g=\tan^2 p_0`$, $`p_0=\pi\rho`$. The Jacobi quarter-period identity for $`\operatorname{dn}`$ gives $`m=\eta+(1-\eta)\gamma`$ since $`b^2=(1-m)/(1-\gamma)`$; see [DLMF 22.4(iii), Table 22.4.3](https://dlmf.nist.gov/22.4#T3). To expand $`\gamma`$, the normalized incomplete integral as a function of amplitude $`y`$ is
```math
 \frac{\pi}{2K}\int_0^y(1-m\sin^2 t_0)^{-1/2}\,dt_0
   =y-\frac m8\sin2y +m^2\left(-\frac1{16}\sin2y
                                   +\frac3{256}\sin4y\right)+O(m^3).
```
This follows by the binomial expansion and normalization at $`\pi/2`$. Inverting at $`p_0`$ gives amplitude
$`p_0+(m/8)\sin 2p_0+m^2(\sin 2p_0/16+\sin4p_0/256)+O(m^3)`$.
Take $`m`$ times its squared sine and substitute for $`m`$ as above. The result is
```math
  \gamma=g\eta+\frac{g(1-g)}2\eta^2+
                 \frac{g(1-g)(11-5g)}{32}\eta^3+O(\eta^4),\qquad
  \frac{\gamma}{2-\gamma}=g\sigma+\frac{3g(1-g^2)}8\sigma^3+O(\sigma^4).
```
Therefore the phase derivative is the mean-one normalization of
$`(1+\sigma\cos2\theta)^{-1/2}(1-(\gamma/(2-\gamma))\cos2\theta)^{-1/2}`$.
Expanding and integrating gives the phase
```math
       \theta+\sigma A_g\sin2\theta+\sigma^2 B_g\sin4\theta+
         \sigma^3(C_g\sin2\theta+D_g\sin6\theta)+O(\sigma^4),
```
where $`C_g`$ is not needed and
```math
     A_g=(g-1)/4,\qquad B_g=(3g^2-2g+3)/64,\qquad
                            D_g=(g-1)(5g^2+2g+5)/384.
```
Writing $`A_i=A_{g_i}`$ etc., the corresponding leading coefficients of the relative phase follow by composing $`\phi x_2=x_1`$:
```math
    A=A_1-A_2,\qquad B=B_1-B_2-AA_2,\qquad
    D=D_1-D_2-A B_2-\tfrac12 A A_2^2-2B A_2 .
```
Then $`B/A^2=\lambda`$ and $`D/A^3=\mu`$ by simplification. The reparametrization changes no term of interest before degree four. This proves (3).

Set $`\xi=\tau/(2\sqrt2)`$, and choose the $`24`$ centers
```math
      x_j=\pi/8+j\pi/12,\quad
      s_j=2\sqrt2\sin(2x_j),\qquad p_j^*=2\sqrt2\cos(2x_j).
```
Here $`p_j^*`$ is a trigonometric coefficient, unrelated to the numerators in (1). Write $`\mathbf k=\mathbb Q(\sqrt3)`$ and $`\mathbf K=\mathbb Q(\sqrt3,\sqrt2)`$. Both $`s_j,p_j^*`$ are in $`\mathbf k`$, starting with $`(2,2)`$ and rotating by $`\pi/6`$ in the sine-cosine convention. Also $`\lambda,\mu\in\mathbf K`$ by (1), (3).

For a local jet $`x_j+\xi u+\xi^2 v+\xi^3 z`$, the map $`\phi`$ changes the three coefficients to
```math
 \begin{aligned}
     &u+s,\qquad v+2p u+2\lambda s p,\qquad z+H_j(u,v),\\
     &H_j(u,v)=2p v-2s u^2+4\lambda(p^2-s^2)u+\mu(3sp^2-s^3),
                            \qquad (s,p)=(s_j,p_j^*).              \tag{4}
 \end{aligned}
```
This follows from (3) by Taylor expansion. Thus $`S`$ advances $`j`$ by two and takes the labels $`u,v`$ to $`u',v'`$ with
```math
 \begin{gathered}
     e=s_j-s_{j+2},\qquad u'=u+e,\\
     v'=v+2(p_j^*-p_{j+2}^*)u+
             2\lambda(s_jp_j^*-s_{j+2}p_{j+2}^*)-2p_{j+2}^* e,\\
     z'=z+d_j(u,v),\qquad d_j(u,v)=H_j(u,v)-H_{j+2}(u',v').       \tag{5}
 \end{gathered}
```
Only the cubic increment needs phase compensation in the packet construction.

### 3. A finite arithmetic lemma

Use lattice labels $`A=(A_1,A_2)`$ and $`B=(B_1,B_2,B_3)`$ in $`\mathbb Z^2,\mathbb Z^3`$ respectively, unrelated to the phase-expansion coefficients. Put
```math
 u=2 A_1+(1+\sqrt3) A_2,\qquad
 v=4 B_1+4\sqrt3 B_2+12\lambda B_3,\qquad h_*=24/q_2 .
```
These are injective labelings because $`\lambda\notin\mathbf k`$ by [C, (11)] applied with the additive constant $`1/2`$ in passing to displacement coefficients. Let $`T_j`$ be the triangular map $`(A,B)\mapsto(A',B')`$ induced by (5). We use integer coordinates for the cubic increment in a basis $`c_1,\ldots,c_4`$ of $`\mathbf K`$ over $`\mathbb Q`$, with $`c_1,c_2`$ spanning $`\mathbf k`$.

**Lemma 1.** For each (1):

1. The maps $`T_j`$ are invertible integral affine maps with $`A'-A`$ constant and $`B'-B`$ affine in $`A`$, the third component of $`B'-B`$ constant. There is a basis as above so that
```math
           d_j(u,v)=\sum_{i=1}^4 c_i d_{j,i}(A,B) .                \tag{6}
```
   The coordinates are integer polynomials in $`1,A_1,A_2,A_1^2,A_1A_2,A_2^2,B_1,B_2,B_3`$. The last two coordinates use only $`1,A_1,A_2,B_3`$.
2. Form states $`(j\bmod h_*,A\bmod4,B\bmod4)`$ starting with the all-zero state. For every state include the directed edges induced by $`(j,A,B)\mapsto(j+2,T_j(A,B))`$ for **every** lift of its first entry to $`j\bmod12`$. Close under these edges. On this set of states $`\mathcal X`$ there are a coloring $`\chi:\mathcal X\to\mathbb Z/4`$ and $`\ell\in(\mathbb Z/4)^4`$ with
```math
     \chi(j+2,A',B')-\chi(j,A,B)
             +\sum_i\ell_i d_{j,i}(A,B)\equiv 2\pmod4.             \tag{7}
```
   The state and edge counts per pair of marks are respectively $`96,384`$ for $`q_2=8`$, and $`256,3072`$ for $`q_2=24`$.

**Exact verification.** The appendix supplies the full calculation for this lemma with only rational arithmetic, integer indexing and finite loops. To describe it precisely, write $`\mathbf K`$ in the ordered basis $`1,\sqrt3,\sqrt2,\sqrt6`$. Put $`s=s_j,p=p_j^*,S_0=s_{j+2},P=p_{j+2}^*`$ and $`e=s-S_0`$, $`b=2\lambda(sp-S_0 P)-2Pe`$. The row for the constant in $`d_j`$ is
```math
        -2P b+2S_0e^2-4\lambda(P^2-S_0^2)e+
                \mu(3sp^2-s^3-3S_0P^2+S_0^3).
```
The linear rows in $`u`$ come from $`-2P\cdot 2(p-P)u+(4S_0 e+4\lambda(p^2-s^2-P^2+S_0^2))u`$, the quadratic term is $`2(S_0-s)u^2`$ and the remaining linear term is $`2(p-P)v`$. These are (5) by expansion. Apply integer Euclidean elimination from last coordinate to first to the list of all these rows after clearing a common denominator, then divide back. This gives the triangular basis $`c_i`$ used by the code. Its four pivots and all coordinate and degree assertions are checked directly, including the two ordered cross terms in $`u^2`$. One can take the first valid $`\ell`$ in lexicographic order: (7) then propagates $`\chi`$ from zero and all repeated visits must agree. All twelve cases pass. The integer polynomial assertions mean this finite check implies the congruence for **every** integer lift. $`\square`$

Fix such a basis and coloring for each pair. Call a label at copy $`j`$ allowed when its state belongs to $`\mathcal X`$. Rotation by $`R`$ advances $`j`$ by the odd number $`h_*`$ and leaves its state unchanged. For every $`j`$, $`T_j`$ sends the allowed labels bijectively to the allowed labels at $`j+2`$. Indeed the finite map on all residue labels at fixed $`j`$ is bijective by the integral triangular form, hence injective on the allowed ones. The inclusion of their images, followed around the cycle $`j\mapsto j+2\bmod h_*`$, forces equal cardinalities; lift by the integral inverse. This also shows that the set is nonempty at every copy. We use the complex unit weight
```math
             \sigma_j(A,B)=(-1)^j i^{\chi(j,A,B)}
```
on these labels. It changes sign under $`R`$, and satisfies
```math
       \sigma_{j+2}(A',B')\exp\!\left(\frac{\pi i}{2}
                                    \sum_i\ell_i d_{j,i}\right)
                                                  =-\sigma_j(A,B).  \tag{8}
```
The shift by $`S^3`$ advances six copies, an even multiple of the $`R`$-step in both cases. This will give one extra cancellation.

### 4. Choosing the cubic phase

Fix an arbitrarily small $`\varepsilon_0>0`$. We first take
```math
       n\to\infty\ \text{integral},\quad
       L=n^{1/(40+\varepsilon_0)},\qquad \delta=L^{-1}.
```
We can choose the ellipse so that $`\Lambda=n\xi^3`$ has the prescribed sign of $`g_1-g_2`$, with
```math
 \begin{gathered}
     |\Lambda|\asymp L^{7+\varepsilon_0/4},\qquad
     |\xi|\asymp L^{-11-\varepsilon_0/4},\qquad
     n|\xi|^4 L^4\asymp1,\\
     \Lambda c_i\in(\pi/2)\ell_i+2\pi\mathbb Z+O(L^{-w_i}),\qquad
                        (w_1,w_2,w_3,w_4)=(3,3,2,2).              \tag{9}
 \end{gathered}
```
The two larger weights correspond exactly to the first two coordinates in (6). 

For the proof set $`\alpha_i=c_i/c_1`$ and choose $`\Lambda=2\pi(q+\ell_1/4)/c_1`$ with $`q`$ an integer. We need an inhomogeneous simultaneous return at $`\alpha_2,\alpha_3,\alpha_4`$ with weights $`3,2,2`$. Put $`X=L^{7+\varepsilon_0/4}`$. The lattice with coordinates
```math
           q/X,\qquad L^{w_i}(q\alpha_i-p_i')\quad(2\le i\le4)
```
for integers $`q,p_i'`$ has covering radius tending to zero. Indeed a bounded nonzero dual vector along a subsequence would give integers $`m_i`$, not all zero, with
```math
     |m_i|\le C L^{w_i}\ (2\le i\le4),\qquad
       |m_1+\alpha_2 m_2+\alpha_3 m_3+\alpha_4 m_4|\le C/X .          \tag{10}
```
The coefficients are rationally independent real algebraic numbers. The form on the left and the three coordinate forms have product $`O(L^{-\varepsilon_0/4})`$ and height $`O(L^3)`$ for their integer input. By [Schmidt's Subspace Theorem, Evertse Theorem 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3), an infinite sequence would have a subsequence in a fixed proper rational subspace. On that subspace retain the same linear form and complete it to a basis of forms by a subset of the three coordinate forms. This is possible by restriction of a spanning set, and the retained form does not vanish on a nonzero rational vector. The same product bound holds since the omitted weight costs are nonnegative. Choose an integral basis for the lattice of the rational subspace; heights are comparable up to a constant. Repeat down to dimension one, where (10) is impossible on nonzero integer vectors. Bounded inputs were already impossible by independence. This proves that the shortest nonzero dual vector tends to infinity, so the covering claim follows by the periodized-bump argument of [F, (15)].

Target the first coordinate at $`+1`$ or $`-1`$ according to the required sign, and the remaining coordinates at $`L^{w_i}(\ell_i-\ell_1\alpha_i)/4`$. The targets may vary since the covering statement is uniform. This gives (9), choosing $`\xi`$ and then the ellipse by (3).

In the sequel only the following consequences of (9) are used:
```math
     n|\xi|^4 L^4\asymp1,\qquad |\xi| L^9=o(1),\qquad
     \text{the four congruence estimates in (9)} .                 \tag{11}
```
We use packet width $`w=|\xi|^3 L^3`$. Thus $`nw\to\infty`$ and $`n|\xi|w\asymp L^{-1}`$.


### 5. A packet field and two cancellations

Let $`a`$ be a fixed smooth compactly supported real function on $`\mathbb R^5`$ and $`b_0`$ one on $`(-1,1)`$, both positive near the origin. Use scaled labels and local position
```math
     \mathbf a=(A_1/L,A_2/L,B_1/L^2,B_2/L^2,B_3/L),\qquad
         x=x_j+\xi u+\xi^2 v+y,\qquad y=wz .                       \tag{12}
```
On the patches (12) for allowed labels define
```math
       F(x)=\sigma_j(A,B)e^{iny} a(\mathbf a)b_0(z);
```
use zero elsewhere, with $`j\bmod24`$. Only labels and local variables within fixed bounded sets are ever used, and we allow any fixed enlargement of those sets.

The patches are disjoint even after such enlargements for large $`L`$. Indeed two different $`A`$ give $`u`$ separated by $`\gtrsim L^{-1}`$ by the norm in $`\mathbf k`$, whereas $`\xi v=O(|\xi|L^2)`$. With $`A`$ equal, two different $`B`$ give $`v`$ separated by $`\gtrsim L^{-6}`$: after a fixed denominator is cleared this follows from the nonzero integer norm in $`\mathbf K`$ and the three remaining conjugates $`O(L^2)`$. Now $`w/(|\xi|^2 L^{-6})=|\xi|L^9\to0`$. Distinct copies are macroscopically separated. The number of patches in a fixed box about zero is comparable to $`L^7`$ by the fixed residue restrictions. Put $`\mathcal V=L^7w`$. It follows that
```math
     \|F\|_2^2\asymp\mathcal V,\qquad
     \|\partial_x^k F\|_\infty=O_k(n^k),\qquad F\circ R=-F .         \tag{13}
```
Here $`nw\to\infty`$ and the rotation rule is exact, including off the patches.

Write $`P_S,P_R`$ for averaging functions along the full cycles of $`S,R`$, respectively. We claim
```math
   \begin{gathered}
      \|\partial_x^k(F+F\circ S)\|_\infty+
             \|\partial_x^k P_S F\|_\infty=O_k(n^k\delta),\\
                      \|P_R P_S F\|_\infty=O(\delta^2).             \tag{14}
   \end{gathered}
```
We detail the gain of a second power in the last estimate.

Apply $`S`$ to (12) and write $`y'`$ for the new position relative to copy $`j+2`$ and the new labels $`T_j(A,B)`$. Then
```math
       y'=y+\xi^3 d_j(u,v)+E,\qquad
                      E=O(|\xi|^4 L^3).                            \tag{15}
```
All the estimates on the smoothly varying parts here and below hold also in each fixed derivative norm with respect to $`\mathbf a,z`$ on bounded sets, extending the label formulas to real arguments. Indeed expand $`S=x+\pi/6+\xi G_1(x)+\xi^2 G_2(x)+\xi^3G_3(x)+O(\xi^4)`$ and substitute (12). The Taylor terms through degree three are (5); the largest discarded terms cost at most $`C(|\xi|^4 L^3+|\xi|w)`$, using $`u=O(L)`$ and $`v=O(L^2)`$ with all such derivatives. This is (15). Similarly $`T_j`$ changes $`\mathbf a`$ by $`O(\delta)`$, since the third coordinate increment of $`B`$ is constant. By (6),
```math
        d_{j,i}=O(L^2)\ \ (i=1,2),\qquad
        d_{j,i}=O(L)\ \ (i=3,4).
```
With integers $`m_i`$ chosen according to (9), set
```math
 \begin{gathered}
    Z_j=(y'-y)/w,\qquad
    \Psi_j=nE+\sum_{i=1}^4
       (\Lambda c_i-\pi\ell_i/2-2\pi m_i)d_{j,i},\\
                    Z_j=O(\delta),\qquad \Psi_j=O(\delta).
 \end{gathered}                                                    \tag{16}
```
These bounds use (11), in particular $`n|E|=O(L^{-1})`$. The expression for $`\Psi_j`$ is a smooth choice **on scaled variables** after subtracting the multiples of $`2\pi`$ separately for every integer coordinate of (6). This is needed to compare the cancellation errors between labels, not only to bound individual phases.

On integer labels, (8) now says that composition with $`S`$ on a packet with carrier $`\sigma_j e^{iny}`$ acts on its smooth amplitude by
```math
        B_{j+2}(\mathbf a,z)\longmapsto
                -e^{i\Psi_j} B_{j+2}(\mathbf a',z+Z_j),             \tag{17}
```
where $`\mathbf a'`$ uses $`T_j`$. Any bounded number of steps is legitimate: allowed labels correspond bijectively, and all changes in scaled variables are $`O(\delta)`$. In particular inverse images of the initially supported patches lie in a fixed enlargement. To see this also for the $`z`$ variable use (15) at $`z=0`$ and the uniform lower bound for $`S'`$; inverse label changes are triangular with the same bounds. All estimates may thus be made with fixed margins outside the supports, using zero amplitudes there.

The original amplitude in (13) does not depend on $`j`$. Formula (17) differs from a negative copy by $`O(\delta)`$ smoothly, proving the estimate for $`F+F\circ S`$ in (14) since $`w^{-1}\le n`$. Summing twelve powers with alternating signs shows that
```math
           P_SF=\sigma_j e^{iny} B_j(\mathbf a,z),\qquad
                         B_j=O(\delta)
```
with all fixed scaled derivatives, using the real-variable extensions of (17) to define the amplitudes. This gives the other derivative estimate. But $`P_SF`$ is exactly invariant under $`S^3`$. Applying (17) thrice on allowed labels, and using the $`O(\delta)`$ bounds on the amplitudes **and their derivatives**, gives
```math
                B_j(\mathbf a,z)+B_{j+6}(\mathbf a,z)=O(\delta^2).
```
Here the comparison uses the same original labels on both copies after removing the $`O(\delta)`$ argument change. The signs and allowed states at these two copies agree, since $`6/h_*`$ is an even integer. Rotation by $`R^{6/h_*}`$ precisely identifies the copies at unchanged labels and $`z`$. Thus averaging the last cancellation over $`R`$ gives the final estimate of (14).

### 6. The measured maxima

In the physical normal angle take
```math
       f(\theta)=H(\theta)^{-1}\Re\big((I-P_S)F\big)(x_2(\theta)).
```
Write $`U_i`$ for composition with the measured step $`M_i`$ (in the $`x`$ coordinate these are $`S^{p_1},R^{p_2}`$). By [D, (28)] the two operators we need are
```math
  \mathcal L_i z=2t_i\sum_{j=0}^{q_i-1}(Hz)\circ M_i^j,\qquad
  \mathcal A_i z=t_i(I+U_i)(Hz')
                 +\sqrt{1-b^2t_i^2}\,(I-U_i)(Q_{\gamma_i} z).
```
It follows that
```math
     \mathcal L_1 f=0,\quad \|\mathcal L_2 f\|_\infty=O(\delta^2),
     \quad \|\mathcal A_i f\|_\infty=O(n\delta),\qquad
                         \|f\|_{C^k}=O_k(n^k).                     \tag{18}
```
Indeed the averages are $`P_S,P_R`$ since the numerators are coprime, so the first two estimates use $`P_S(I-P_S)=0`$ and (13)–(14). Both numerators are odd, hence the approximate sign changes and their derivative bounds apply to the actual powers. Differentiating after return to $`\theta`$ costs at most an additional $`O(n\eta+1)=O(n\delta)`$ in the principal part since $`M_i'=1+O(\eta)`$, $`\eta\asymp|\xi|`$.

Use $`0\le P\le1`$ smooth, equal to one on the support of $`f`$, with derivatives bounded by $`C_k w^{-k}`$ and support of total length $`O(\mathcal V)`$. This is obtained by enlarged patch cutoffs and the uniformly smooth change of coordinate. Put
```math
       h=H+z,\quad z=\varepsilon(f-C_0\delta^2 P),\qquad
                            \varepsilon=c_0 n^{-2}.                \tag{19}
```
Take $`C_0`$ large fixed and then $`c_0>0`$ small fixed, so $`\|z\|_{C^2}`$ is small, $`h''+h>0`$ and $`h`$ is a smooth convex support. Recall [D, (30)]:
```math
 L_{\rho_i}(H+z)-L_{\rho_i}(H)
     \le\max_\theta\left\{\mathcal L_i z(\theta)+
                  C\sum_{j=0}^{q_i-1}|(\mathcal A_i z)(M_i^j\theta)|^2\right\}.
```
On every reference orbit meeting the support of $`f`$, (18) makes the linear term at most $`-\varepsilon\delta^2`$ after fixing $`C_0`$ large since $`2t_i H`$ stays bounded below. The quadratic term is $`O_{C_0}(\varepsilon^2n^2\delta^2)`$ and is absorbed by the choice of $`c_0`$. Otherwise only the negative platform contributes: $`|P'|^2\le 2\|P''\|_\infty P`$ bounds the quadratic term by $`C C_0^2\varepsilon^2\delta^4 w^{-2}\sum_j P(M_i^j\theta)`$, also absorbed. Neither maximum increases. Averaging $`\mathcal L_i z`$ in the $`x_i`$ coordinate gives $`q_i`$ times the width term of §1 for $`z`$. Since the visited set has length $`O(\mathcal V)`$ and the ellipse has zero deficits, we conclude
```math
               0\le\delta_i(h)\le C\varepsilon\delta^2\mathcal V.   \tag{20}
```

The carrier has
```math
       \|\partial_x(e^{-inx}F)\|_2\le C w^{-1}\sqrt{\mathcal V}
                                             =o(n\sqrt{\mathcal V})
```
by (12)–(13). Hence $`\Re F`$ has norm $`\gtrsim\sqrt{\mathcal V}`$ on the band $`n/2\le |k|\le2n`$ by projecting the envelope to $`|k|<n/3`$ and using disjoint conjugate bands. The $`P_S`$ correction and the platform cost $`O(\delta\sqrt{\mathcal V})`$ in $`L^2`$ after multiplying by $`H`$ and changing to the $`x`$ coordinate. Those operations are uniformly bounded on $`H^s`$ for $`0\le s\le1`$ by interpolation. Ellipse supports close to one in $`L^2`$ have bounded center and semiaxes with the smaller semiaxis bounded below, so even after the transformation they have uniform superpolynomial decay on this band, as in [D, (33)]. By (11), $`w\asymp n^{-3/4}`$, hence $`\varepsilon\sqrt{\mathcal V}`$ is at worst polynomially small. Since $`h\to1`$ in $`C^1`$, more distant ellipses do not affect the lower bound
```math
       \inf_{E\ {\rm ellipse}}\|h-h_E\|_{H^s}
                     \ge c_s\varepsilon n^s\sqrt{\mathcal V}
                                                  \quad(0\le s\le1).
```
Consequently the ratio of the left side of (2) to the **squared distance to all ellipses** is
```math
                             O\big((n^{1-s}/L)^2\big).              \tag{21}
```
With (9) it tends to zero for $`s>1-1/(40+\varepsilon_0)`$ up to one; higher orders follow by monotonicity. Since $`\varepsilon_0`$ is arbitrarily small and optimizing can only lower the deficits, this proves Theorem A, including the optimized version as the inradius to diameter ratio tends to $`1/2`$. $`\square`$

### 7. Two endpoint tests

The argument gives explicit arithmetic conditions that would settle the endpoint either way. Write $`\|x\|_{\mathbb R/\mathbb Z}`$ for distance to the nearest integer.

**A sufficient condition for the endpoint estimate** for every pair (1) is
```math
 \inf_{q\ge1,\ q\in\mathbb Z}\max\left\{
 q^{3/7}\|q\sqrt3\|_{\mathbb R/\mathbb Z},
 q^{2/7}\|q\sqrt2\|_{\mathbb R/\mathbb Z},
 q^{2/7}\|q\sqrt6\|_{\mathbb R/\mathbb Z}\right\}>0 .               \tag{22}
```
Indeed choose $`e_2=\sqrt3`$ in [C, §4]. There the four coefficients are $`1,\sqrt3,\lambda_f,\lambda_f\sqrt3`$ with $`\lambda_f=\lambda-1/2`$ by the flow convention. This is a rational basis of $`\mathbf K`$. At $`\epsilon_0=0`$ the shortest nonzero dual vector in [C, (16)] is then bounded below: otherwise $`|q|=o(L^7)`$, the $`\sqrt3`$ error is $`o(L^{-3})`$ and both remaining errors $`o(L^{-2})`$. Express $`\sqrt2,\sqrt6`$ in that basis and multiply $`q`$ by a fixed common denominator to contradict (22). The scaled primal covering radius is bounded, by the same periodized-bump argument with a sufficiently large fixed radius. Thus the approximation error in [C, (15)] can be taken $`O(L^{-7})`$, with the same coefficient budgets. In the mixed range of [C, §5] at $`\Gamma=40`$ the absolute target is at least a fixed positive multiple of $`c_1^{-3}L^{-7}`$, so choosing the upper transition constant $`c_1`$ sufficiently small makes this error relatively small and simultaneously controls the order-four remainder. All remaining estimates there include equality $`\Gamma=20D`$: in particular the degree-four budget is still at most $`L^4`$ and $`j^2D\ge\Gamma`$, $`j(j+1)(2D+1)\ge3\Gamma`$ for $`j\ge5`$. Hence (2) at $`39/40`$ follows under (22).

**A sufficient condition for failure** for a given (1) is the existence of a sequence $`t=q+\ell_1/4`$, $`q\in\mathbb Z`$, with $`|t|\to\infty`$, $`t/c_1`$ of the sign of $`g_1-g_2`$ (here $`c_i`$ denote the basis in (6)) and
```math
             \max_{2\le i\le4}|t|^{w_i/7}
                    \|t\alpha_i-\ell_i/4\|_{\mathbb R/\mathbb Z}
                                                   \longrightarrow0. \tag{23}
```
Choose $`L/|t|^{1/7}\to\infty`$ so slowly that the congruences of (9) hold for $`\Lambda=2\pi t/c_1`$, and $`L^5=o(|t|)`$. Take $`n`$ nearest to $`|\Lambda|^4 L^{12}`$ and $`\xi`$ the real cube root of $`\Lambda/n`$. This ensures (11), since $`|\xi|L^9\asymp L^5/|\Lambda|`$. The entire packet proof therefore applies, and $`n^{1/40}/L\asymp(|\Lambda|/L^7)^{1/10}\to0`$. Equation (21) gives failure at the endpoint itself.

Neither arithmetic condition is asserted here, and these sufficient conditions are not claimed to be a dichotomy.

### Appendix: exact check of Lemma 1

Run with Python 3.9 or newer, assertions enabled. Each line reports $`p_1,q_2,p_2`$ followed by the state count, edge count and character $`\ell`$.

```python
from fractions import Fraction as F
from itertools import product
from math import lcm

# a+b*sqrt(3)+c*sqrt(2)+d*sqrt(6)
class K(tuple):
    def __new__(cls,*x):
        if len(x)==1 and isinstance(x[0],K): return x[0]
        return tuple.__new__(cls,tuple(map(F,x))+(F(),)*(4-len(x)))
    def __add__(a,b): return K(*(x+y for x,y in zip(a,K(b))))
    __radd__=__add__
    def __neg__(a): return K(*(-x for x in a))
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return b+(-a)
    def __mul__(a,b):
        out=[0]*4
        for i,x in enumerate(a):
            for j,y in enumerate(K(b)):
                out[i^j]+=x*y*(1,3,2,6)[i&j]
        return K(*out)
    __rmul__=__mul__

def basis(U):
    d=lcm(*(x.denominator for u in U for x in u))
    rows=[tuple(int(d*x) for x in u) for u in U]
    out=[]
    for k in (3,2,1,0):
        while any(u[k] for u in rows):
            u=min((u for u in rows if u[k]),key=lambda u:abs(u[k]))
            rows.remove(u)
            if u[k]<0: u=tuple(-x for x in u)
            rows=[tuple(x-(v[k]//u[k])*y for x,y in zip(v,u)) for v in rows]
            if not any(v[k] for v in rows):
                out.append((k,K(*(F(x,d) for x in u))))
                break
            rows.append(u)
    return out[::-1]

def coord(U,t):
    a=[]
    for k,u in U[::-1]:
        x=t[k]/u[k]
        assert x.denominator==1
        a.append(int(x))
        t=t-u*x
    assert not any(t)
    return tuple(a[::-1])

def jets(m):
    mu=m*m+m*F(1,2)-F(5,48)
    s,p=K(2),K(2)
    w=[]
    for j in range(12):
        w.append((s,p))
        s,p=(s*K(0,1)+p)*F(1,2),(p*K(0,1)-s)*F(1,2)
    assert (s,p)==w[0]
    A=[(0,K(2)),(1,K(1,1))]
    B=[(0,K(4)),(1,K(0,4)),(max(i for i,x in enumerate(m) if x),12*m)]
    assert B[-1][0]>=2
    rows=[]
    for j,(s,p) in enumerate(w):
        S,P=w[(j+2)%12]
        e=s-S
        b=2*m*(s*p-S*P)-2*P*e
        bv=[2*(p-P)*a for _,a in A]
        c=-2*P*b+2*S*e*e-4*m*(P*P-S*S)*e+mu*(3*s*p*p-s*s*s-3*S*P*P+S*S*S)
        cv=[-2*P*t+(4*S*e+4*m*(p*p-s*s-P*P+S*S))*a for t,(_,a) in zip(bv,A)]
        cq=[2*(S-s)*a*a2 for _,a in A for _,a2 in A]
        cb=[2*(p-P)*b2 for _,b2 in B]
        rows.append((coord(A,e),[coord(B,t) for t in [b]+bv],[c]+cv+cq+cb))
    C=basis([t for e,b,c in rows for t in c])
    assert [k for k,_ in C]==[0,1,2,3]
    out=[]
    for e,b,c in rows:
        assert b[1][2]==b[2][2]==0
        z=[coord(C,t) for t in c]
        assert all(t[2:]==(0,0) for t in z[3:9])
        out.append((e,b,z))
    return out

def dot(v,W):
    return tuple(sum(x*y for x,y in zip(v,c)) for c in zip(*W))

def check(m,h):
    rows=jets(m)
    edges=[]
    states=[(0,0,0,0,0,0)]
    at={states[0]:0}
    for i,(r,x,y,a,b,c) in enumerate(states):
        for j in range(r,12,h):
            e,B,C=rows[j]
            db=dot((1,x,y),B)
            dz=dot((1,x,y,x*x,x*y,y*x,y*y,a,b,c),C)
            t=((r+2)%h,(x+e[0])%4,(y+e[1])%4,
               (a+db[0])%4,(b+db[1])%4,(c+db[2])%4)
            if t not in at:
                at[t]=len(states)
                states.append(t)
            edges.append((i,at[t],dz))
    assert len(states)==(96 if h==3 else 256)
    for ell in product(range(4),repeat=4):
        f={0:0}
        for i,j,d in edges:
            u=(f[i]+2-sum(x*y for x,y in zip(ell,d)))%4
            if f.setdefault(j,u)!=u: break
        else:
            assert len(f)==len(states)
            return len(states),len(edges),ell
    raise AssertionError('no character')

for p,q in product((1,5),(8,24)):
    for v in ([1,3] if q==8 else [1,5,7,11]):
        x=K(0,F(1 if p==1 else -1,2))
        if q==8:
            y=K(0,0,F(1 if v==1 else -1,2))
        else:
            y=K(0,0,F(1 if v in (1,7) else -1,4),F(1 if v in (1,5) else -1,4))
        # inverse by conjugates
        a,b,c,d=y-x
        g=K(a,-b,c,-d)*K(a,b,-c,-d)*K(a,-b,-c,d)
        norm=g*(y-x)
        assert not any(norm[1:]) and norm[0]
        m=K(F(1,4))+(1+y)*g*(F(1,2)/norm[0])
        print(p,q,v,check(m,24//q))
```
