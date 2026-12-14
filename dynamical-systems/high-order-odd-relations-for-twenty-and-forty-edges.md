# High-order odd relations for twenty and forty edges
## A finite certificate over a cyclotomic ring with a tracked two-adic precision budget

*Research draft. No claim of priority, independent external review or formal verification. We use [Odd-order rotation jets give high-order cancellation between two polygon clocks](odd-order-rotation-jets-give-high-order-cancellation-between-two-polygon-clocks.md) ([J]), specifically its sign extension in §2 and the passage from a single odd relation to a geometric estimate in §§5–7. The exact-arithmetic certificate for the new relations is included below.*

> **导读**　用二十边形和四十边形的最大周长，分别减去通过方向宽度算出的预测值。要问这两个差量能多精细地控制形状误差，最棘手的区域是趋近正圆的时候。原来的一般估计控制到任意小于 $`215/216`$ 的阶；这里推到任意小于 $`539/540`$ 的阶。如果两个绕数模五相同或互为相反数，还能推到任意小于 $`835/836`$ 的阶。后两项都是可保证的下界，并不是说两种绕法的真正临界阶一定不同。
>
> 关键是找一个奇数步的组合，让它作为完整的圆周变换在七阶或九阶以前连同该阶都没有位移。附录没有生成一串长得无法检查的变换，而是给出一个有限消元证书。它在模二的幂的算术里工作，明确扣除每一次除法所损失的精度。最后推出的是普通有限词的存在，而不只是小数值残差。

### 1. Result

Let $`q_1=20`$, $`q_2=40`$ and fix reduced marks $`\rho_i=p_i/q_i\in(0,1/2)`$. For a compact plane convex body with interior let $`D_B`$ be its diameter, $`h`$ its support in normal angle and $`L_\rho`$ the greatest perimeter of an inscribed $`q`$-gon of winding $`p`$, with nonnegative successive boundary increments at most one turn, as in [J]. Fit each mark with a possibly different ellipse, specified by axis ratio $`0<b\le1`$ and major direction $`\psi`$. Use the Jacobi parameter $`m`$ and set
```math
 \begin{gathered}
      K=K(m),\qquad b=\operatorname{dn}((1-2\rho)K\mid m),\qquad
      t=\operatorname{sn}(2\rho K\mid m),\qquad
      \gamma=mt^2,\qquad \eta=1-b^2,\\
      H=\sqrt{1-\eta\sin^2(\theta-\psi)},\qquad
      Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
      \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}h/Q_\gamma\,d\theta,
      \qquad r=h-P_1h-\frac{\langle h\rangle}{\langle H\rangle}H .
 \end{gathered}
```
Here $`P_1`$ is projection on first harmonics, brackets mean circular mean, and subscripts $`1,2`$ distinguish the fits.

**Theorem.** Put
```math
        J=\begin{cases}
            10 & p_2\equiv\pm p_1\pmod 5,\\
             8 & \text{otherwise}.
          \end{cases}                                             \tag{1}
```
For every fixed $`0<b_*<1`$ and
```math
                  s<1-\frac1{4(J+1)(2J-1)}
```
there is $`c_s>0`$ such that, uniformly over these bodies and independent fits $`b_i\ge b_*`$,
```math
      D_B(\delta_1+\delta_2)\ \ge\
                 c_s\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big).      \tag{2}
```
The same statement holds at independently optimized fits with no axis-ratio cutoff, on bodies containing a disk of radius $`\kappa D_B`$ for fixed $`\kappa>0`$.

This improves [J, Theorem B] at these denominators, where $`J`$ was five. It does not give an estimate from just two scalar perimeters. No endpoint, upper obstruction or genuine difference of critical orders between the two cases of (1) is asserted.

Here is the special dynamical input we will prove. Use one common fit with major direction zero and phases
```math
 \begin{gathered}
     x_i'=\frac{\pi}{2K_i H Q_{\gamma_i}},\qquad
     x_i(-\pi/2)=-\pi/2,\qquad \phi=x_1\circ x_2^{-1},\\
     R(x)=x+2\pi/40,\qquad S=\phi^{-1}R^2\phi
 \end{gathered}                                                     \tag{3}
```
in the coordinate $`x=x_2`$. These are primitive steps; the steps with the actual numerators are their odd powers.

**Proposition.** For each pair in (1) there is a fixed word of odd length in $`S^{\pm1},R^{\pm1}`$ that is the identity modulo $`\eta^J`$ at $`\eta=0`$ as an entire circle map.

The proposition implies the theorem by [J, §§5–7]. To spell out the use of this implication, $`D=\varphi(40/2)/2=4`$ there. The auxiliary frequency reduction and the two coefficient budgets in each degree depend on the same marks as before. The only input needed in place of [J, Theorem A] is an odd word at a common fit equal to the identity to error $`O(\eta^J)`$ in any fixed derivative norm. Analytic dependence near zero gives precisely that. Rotating the common direction conjugates the word. For independent fits [J, (10)–(12)] first have the additional shape error $`O(\Delta)`$ in the displacement, and then absorb it to give $`\Delta=O(\eta^{J(1+a)})`$ at $`s=1-a`$. The scale selection [J, (13)–(16)] only uses $`J\ge3`$ and $`1/a<(J+1)(2J-1)D`$ near the upper endpoint of $`1/a`$. Thus the replacement is legitimate without tying the two fitted ellipses together.

### 2. Angular coefficients without elliptic integrals in the certificate

Put
```math
 \sigma=\frac{\eta}{2-\eta},\qquad \chi=\frac{\gamma}{2-\gamma},
 \qquad T=\frac{\sigma}{8},\qquad p_0=\pi\rho,\qquad g=\tan^2 p_0 .
```
The variable $`T`$ has nonzero derivative at zero. For either mark we need the following expansion:
```math
 \begin{aligned}
 \chi={}&g\sigma+g(g^2-1)\left(
 -\frac38\sigma^3+\frac{93g^2+2g-123}{512}\sigma^5\right.\\
 &\hspace{12mm}
 -\frac{375g^4+22g^3-1018g^2-26g+735}{4096}\sigma^7\\
 &\hspace{12mm}\left.
 +\frac{97965g^6+10278g^5-404389g^4-26508g^3+584851g^2+16518g-302715}
              {2097152}\sigma^9\right)+O(\sigma^{11}).
 \end{aligned}                                                     \tag{4}
```

Here are derivation and short polynomial recurrence to check all coefficients. By the Jacobi quarter translation [DLMF 22.4(iii)](https://dlmf.nist.gov/22.4#T3), $`m=\eta+(1-\eta)\gamma`$. For the amplitude $`y`$ with $`\sin y=t`$, we have
```math
 \tan^2 y=\frac{\gamma}{\eta(1-\gamma)}
                  =\frac{\chi}{\sigma}\frac{1+\sigma}{1-\chi}.
```
In the incomplete integral and its quarter-period normalization, change the integration variable from amplitude $`v`$ to $`\alpha`$ by
$`\tan v=\sqrt{(1+\sigma)/(1-\chi)}\,\tan\alpha`$.
Indeed in $`w=\tan v`$ the density is
$`dw/\sqrt{(1+w^2)(1+(1-m)w^2)}`$. Up to a constant factor, the new density and upper limit are
```math
   \frac{d\alpha}{\sqrt{1-(\sigma\sin^2\alpha-\chi\cos^2\alpha)^2}},
   \qquad \beta=\arctan\sqrt{\chi/\sigma}.
```
The integral up to $`\beta`$ is $`2\rho`$ times its integral up to $`\pi/2`$. Set $`h_0=\tan\beta`$, so that $`\chi=\sigma h_0^2`$. In the variable $`s_0=\sigma^2`$ this is an analytic implicit equation for $`\beta`$ with solution $`\beta=p_0`$ at zero and derivative one in $`\beta`$ of the difference of the two integrals there. This proves the odd parity of $`\chi`$.

For $`0\le r\le4`$ write
```math
 \begin{gathered}
 H_{rj}(h_0)= [X^j]\frac{\binom{2r}r}{4^r}
   \left(\frac{1-h_0^2}2-\frac{1+h_0^2}4(X+X^{-1})\right)^{2r},\\
 A_r=H_{r0},\qquad
 B_r=\sum_{j=1}^{2r}\frac{H_{rj}}{j(1+h_0^2)^j}\Im(1+i h_0)^{2j}.
 \end{gathered}                                                     \tag{5}
```
These are polynomials since $`H_{rj}`$ is divisible by $`(1+h_0^2)^j`$. Integrating the Fourier terms $`X=e^{2i\alpha}`$ gives exactly
```math
  \sum_{r=0}^4 s_0^r\big((\beta-p_0)A_r(h_0)+B_r(h_0)\big)=0
                                                 \pmod{s_0^5}.
```
Start $`h_0(0)=\tan p_0`$; at each step $`l=1,\ldots,4`$ take
```math
 \begin{aligned}
   [s_0^l]\beta
      &=-\sum_{r=1}^l [s_0^{l-r}]
                      ((\beta-p_0)A_r(h_0)+B_r(h_0)),\\
   [s_0^l]h_0&=l^{-1}[s_0^{l-1}](1+h_0^2)\frac{d\beta}{ds_0}.
 \end{aligned}
```
For example $`16 A_1=3h_0^4-2h_0^2+3`$ and $`16 B_1=3(h_0^3-h_0)`$; the first step gives $`[s_0]h_0=-3(\tan p_0)(g^2-1)/16`$. Squaring the polynomial through $`l=4`$ and multiplying by $`\sigma`$ gives (4).

### 3. Coefficients and the sign

Write $`u=\exp(2\pi i/40)`$,
```math
       \mathbf K=\mathbb Q(u),\qquad
       \mathbf k=\mathbb Q(u^2),\qquad
       \mathcal O=\mathbb Z_2[u]=
       \mathbb Z_2[X]/(X^{16}-X^{12}+X^8-X^4+1).
```
We always extend **all rational coordinates** to $`\mathbb Q_2`$, using the last ring as lattice. Thus conjugation is the extension of $`u\mapsto u^{-1}`$; a superscript minus on a field indicates its anti-invariant space for this conjugation. Use the same symbols for the spaces after scalar extension when working two-adically.

Use $`z=2i\theta`$ for an angular variable, and similarly for transformed angles. A displacement with identity base rotation has the form
```math
          f(z)=\sum_{\ell=1}^9\sum_{\substack{|k|\le\ell\\k\equiv\ell\ (2)}}
                f_{\ell k}e^{kz}\frac{T^\ell}{\ell!},
          \qquad f_{\ell,-k}=-\overline{f_{\ell k}} .             \tag{6}
```
Always add $`z`$ to recover the map. Keep rotations on the original circle separately. For example $`F\mapsto [j]F=R^{-j}FR^j`$ multiplies coefficient $`(\ell,k)`$ by $`u^{2jk}`$.

For either phase the derivative in (3) is the mean-one normalization of
```math
             (1+\sigma\cos2\theta)^{-1/2}
                      (1-\chi\cos2\theta)^{-1/2}.
```
Both factors have ordinary coefficients integral in $`\mathcal O`$: indeed
```math
          g=-\left(\frac{1-v}{1+v}\right)^2,\qquad
          v=u^{2p_1}\ \text{or}\ u^{p_2}.
```
Here $`v^8`$ is a primitive fifth root, so $`(1+v)^{-1}`$ is integral via
```math
       \frac1{1+v}=
        \left(\sum_{a=0}^7(-v)^a\right)
                   \frac{\sum_{b=0}^3(4-b)v^{8b}}5 .
```
By (4), $`\chi(8T)/8`$ is integral through degree nine; the unnormalized derivative expands as
```math
 \sum_{a,b\ge0}(-1)^a\binom{2a}a\binom{2b}b
            T^a(\chi/8)^b(e^z+e^{-z})^{a+b}.
```
Divide by its constant Fourier coefficient, starting at one. Integrating the normalized nonconstant terms in $`z`$ and passing to (6) multiplies an ordinary coefficient by $`\ell!/k`$, integral for $`0<|k|\le\ell`$. The displacement is odd and vanishes at $`\theta=-\pi/2`$, giving exactly the prescribed phase. This explains the function named phase in the appendix.

For composition of maps with displacements $`f,g`$ the new displacement is $`f+g+\mathcal D_g f`$, where
```math
       \mathcal D_g f=f(z+g(z))-f(z).
```
In (6) multiplication uses binomial coefficients. If $`E_n`$ denotes the coefficient in this factorial basis of $`e^{kg}`$, with the angular variables still present, differentiation in $`T`$ gives
```math
         E_0=1,\qquad
         E_n=k\sum_{r=1}^n\binom{n-1}{r-1}g_r E_{n-r}.
```
Hence composition preserves integrality. Since $`\mathcal D_g`$ raises order, the inverse displacement is $`-g+\mathcal D_g g-\mathcal D_g^2g+\cdots`$, truncated after nine terms. This is the inverse of the substitution operator applied to $`z`$. These rules also prove the support and parity conditions in (6) for all our maps.

It suffices to treat
```math
               p_1=1,\qquad p_2=p\in\{1,3,7,9\}.                    \tag{7}
```
To see this, choose a unit $`t_0`$ modulo forty with $`t_0p_1\equiv1\bmod 20`$. Its two lifts differing by twenty give opposite choices modulo a shift by twenty for $`t_0p_2`$. Using also the evenness of the tangent square under changing the sign of the numerator, we obtain (7). On jets, the field automorphism $`u\mapsto u^{t_0}`$ applied to (6), together with multiplying each base rotation by $`t_0`$, preserves composition: the rotation factors transform precisely this way. It sends the phases to the corresponding new phases and $`S,R`$ to the new primitive steps raised to $`t_0`$. These generate the same group as the primitive steps with the same parity, since the orders are even and $`t_0`$ is a unit. Thus an odd relation transfers back. The two improved cases of (1) are $`p=1,9`$ in (7).

Fix (7), and first work at the required truncation $`n=J-1`$, carrying degree nine even if $`n=7`$ merely as extra computational coordinates. Suppose no odd relation exists at degree $`n`$. Then the group of these jets admits a character with both generators negative. By [J, §2] it extends continuously to the two-adic closure. That argument applies verbatim to (6), since changes of angular scale, power series parameter with invertible linear term, and factorial weights are invertible rational-linear coordinate changes on the finite spaces enlarged to $`\mathbf K`$. In particular any identity-base positive element can be raised to an arbitrary power in $`\mathbb Z_2`$, remaining in the group closure with positive sign. When $`n=7`$ all sign assertions refer to the projection to that order.

For our construction put
```math
                  W=R^{-2}S=([2]\phi^{-1})\phi,\qquad
                  W_j=[j]W .
```
All these have negative sign and identity base rotation. Let $`A=g_1-g_2`$ be the nonzero difference of the tangent squares. For all elements in the closed subgroup generated by the $`W_j`$, first-order coefficients belong to $`A\mathbf k`$, and the degree-two constant belongs to $`A^2\mathbf k^-`$. Indeed the first displacement of $`\phi`$ has coefficients rational multiples of $`A`$ by the derivative expansion; both $`\phi`$ and its inverse are odd and thus have no constant at degree two. Forming $`W`$ adds only a product of first-order terms to that constant, with rotation multipliers in $`\mathbf k`$. Products and inverses retain these properties by the composition rule and (6). These subspaces are closed. In particular the dimension bound on the degree-two constant is **four**, not eight, even though $`A`$ itself need not lie in $`\mathbf k`$.

### 4. Projection and a small group law

For an identity-base map define
```math
         \mathcal N(F)=([32]F)([24]F)([16]F)([8]F)F,\qquad
                 \Pi(F)=\mathcal N^5(F) .                          \tag{8}
```
The exponent five denotes iteration. Each operation preserves the sign. The first application of $`\mathcal N`$ kills the degree-one term by the fifth-root sum. If the displacement thereafter has order at least two and all modes not divisible by five have order at least $`h\ge2`$, applying $`\mathcal N`$ makes the latter order at least $`h+2`$. In fact the linear sum kills these modes and any nonlinear term with such an index needs one such factor and another factor of order at least two. Thus after five applications all indices through degree nine are $`0,5,-5`$.

Write a projected map as
```math
        z\longmapsto z+C+Y e^{5z}-\overline Y e^{-5z},
        \qquad C=(C_2,C_4,C_6,C_8),\qquad Y=(Y_5,Y_7,Y_9),
```
with subscripts in the factorial basis. The same description applies to products and powers. Products of two oscillatory displacements vanish at this precision, so
```math
       (C,Y)\circ(D,Z)=(C+D,\ Z+e^{5D}Y).
```
The operation $`L_C Y=(e^{5C}-1)Y`$ is
```math
 \big(0,\ 105 C_2Y_5,\
             180 C_2Y_7+126(5C_4+75 C_2^2)Y_5\big).
```
Since $`L_C^3=0`$, summing powers and extending by continuity gives
```math
   (C,Y)^a=\left(aC,\ aY+\binom a2 L_CY+\binom a3 L_C^2Y\right)
                 \quad(a\in\mathbb Z_2).                           \tag{9}
```
The binomial coefficients are integral by continuity from nonnegative integers.

Take negative target $`\Pi(W)`$. For the positive correcting rows use the maps
```math
  \begin{gathered}
       H_j=[W_0,W_j],\qquad H_{jk}=[W_k,H_j],\qquad
       H_{jki}=[W_i,H_{jk}],\\
       1\le j\le8,\qquad 0\le k\le1,\qquad 0\le i\le2,\qquad
       [F,G]=FGF^{-1}G^{-1}.
  \end{gathered}
```
For each listed $`H`$ include $`\Pi(H)`$ and $`[1]\Pi(H)`$, making $`144`$ rows. No generation assertion is needed. Each row and target is in the closed subgroup of §3 since rotations in this construction occur only as conjugations.

### 5. Why a finite elimination proves an exact odd relation

Process layers $`C_2,C_4,Y_5,C_6,Y_7`$ in this order, and then $`C_8,Y_9`$ for $`p=1,9`$. At a layer all lower layers are already exactly zero on the target and every surviving row. The current layer adds under composition. Use the sixteen coefficient coordinates on powers $`1,u,\ldots,u^{15}`$. The respective dimension bounds over $`\mathbb Q_2`$ are
```math
                         4,\ 8,\ 16,\ 8,\ 16,\ 8,\ 16 .             \tag{10}
```
The first bound was proved in §3, the other constant bounds are from $`\mathbf K^-`$, and the $`Y`$ bounds are from $`\mathbf K`$.

Here is the elimination in exact arithmetic. Choose an entry of minimal two-adic valuation $`d`$ among current-layer coordinates of the positive rows, using row labels and then column indices to break ties. Remove its row $`P`$ from the pool; call the pivot coordinate $`j`$. For each remaining row $`X`$ and the target, use the right correction
```math
                X\ \longleftarrow\ X\circ P^a,\qquad
                a=-X_j/P_j .                                     \tag{11}
```
The ratio is integral for rows and the target is tested to have valuation at least $`d`$ at $`j`$. Thus these exact operations are allowed in the closure; signs stay unchanged. Each successive pivot has zero entries at earlier pivot coordinates in this layer, so a number of pivots reaching the dimension bound gives that many linearly independent vectors. On the layer's allowed vector space the pivot coordinates then detect every vector by triangularity. The surviving rows and target have zero at each such coordinate by construction, hence are **exactly zero throughout this layer**. There is no inference of exact zero from being small two-adically.

The appendix certifies all pivot tests with the following loss rule. Keep residues of all rows and target modulo $`2^m`$ in $`\mathcal O`$, starting at $`m=60`$. If $`d<m`$, the minimum, pivot and required divisibilities are decidable from the residues. Write $`\mu`$ for the minimum valuation among all coordinates of the chosen row, including the higher layers; $`\mu\le d`$ so it too is known. In each case $`\mu\ge1`$. The exponent in (11) is determined modulo $`2^{m-d}`$. For a fixed representative of this exponent, (9) and composition have no precision loss on their map arguments. An exponent error divisible by $`2^{m-d}`$ makes a displacement error divisible by $`2^{m-d+\mu}`$: squaring a map congruent to the identity modulo $`2^b`$, $`b\ge1`$, gains at least one power of two, since nonlinear terms are divisible by $`2^{2b}`$ and the linear term doubles. The remaining power in $`\mathbb Z_2`$ and other compositions preserve the resulting congruence by continuity and the integral group law. We therefore retain precision
```math
                         m\ \longleftarrow\ m-d+\mu.                \tag{12}
```
The code keeps extra digits of representatives, but only the stated precision is used in decisions. Earlier pivot coordinates, known to be zero in exact arithmetic, accordingly cannot be selected again.

For clarity the output below lists the **largest pivot valuation** and **remaining precision** after each layer as pairs $`(d_{\max},m)`$; the individual pivot valuations are printed by the certificate.
```math
 \begin{array}{c|ccccccc}
 p & 2&4&5&6&7&8&9\\\hline
 1,9 &(8,60)&(18,56)&(18,56)&(22,46)&(22,46)&(28,40)&(29,40)\\
 3,7 &(9,60)&(19,58)&(19,58)&(22,50)&(23,50)&-&-
 \end{array}
```
All the target tests pass, with the numbers of pivots in (10) in each used layer. This reduces the negative target to the identity in the required truncation. It contradicts the character constructed under the assumption of no odd relation. Thus an ordinary finite odd word exists at that truncation by [J, §2]. This proves the proposition and (2). $`\square`$

The certificate does **not** give an efficient bound on the length of such a word, nor does a failure of a chosen pool of correcting rows imply nonexistence at higher order.

### Appendix. Exact certificate

Run with Python 3.9 or newer, assertions enabled; no external packages are needed. The integer packing is only for speed. Each coefficient modulo $`M=2^{60}`$ occupies a base-$`B=2^{130}`$ digit. Before reduction a product digit is at most $`16(M-1)^2`$. Fold powers at twenty using $`u^{20}=-1`$; each resulting signed digit has absolute value at most $`16M^2`$. Bias all twenty digits by $`B/8`$. After taking the unbiased block of four high digits, subtract its product with $`1-u^4+u^8-u^{12}`$ from the lower sixteen digits. Each resulting digit differs from the bias by at most $`32M^2<B/8`$; there is no spill. Masking out the low sixty bits removes the bias and reduces the coefficients. The other packed sums, differences and scalar products in the certificate also stay within their digits. Row labels in the elimination are the index tuples on $`H`$ followed by $`0`$ or $`1`$ for the conjugation.

```python
from math import comb as C, factorial as fac

# R = (Z/2^P)[u]/Phi_40; digit j represents the coefficient of u^j.
P = 60
M = 2**P
L = 2*P + 10
B = 1 << L
D = sum(B**j for j in range(16))
mask = D*(M-1)
carry = D*M
bias = sum(B**j for j in range(20))*(B//8)
cut = B**16
period = B**20
rel = 1-B**4+B**8-B**12

def mul(a,b):
    t = a*b
    t = bias + t%period - t//period
    return (t%cut - (t//cut - bias//cut)*rel) & mask

def sc(a,n):
    return (a*(n%M)) & mask

def sub(a,b):
    return (a+carry-b) & mask

def sm(*xs):
    return sum(xs) & mask

U = [1]
for _ in range(40):
    U.append(mul(U[-1],B))
assert U[40] == 1 and U[20] == sc(1,-1)

N = 9
def phase(j):
    # g = -((1-v)/(1+v))^2 for v=u^j.
    v = U[j]
    e = sm(*(sc(U[(j*h)%40],(-1)**h) for h in range(8)))
    a = sm(*(sc(U[(8*j*h)%40],4-h) for h in range(4)))
    inv = sc(mul(e,a),pow(5,-1,M))
    assert mul(inv,sm(1,v)) == 1
    x = mul(sub(1,v),inv)
    g = sc(mul(x,x),-1)
    # chi(8t)/8; coefficient lists in descending powers of g
    polys = {3:(-3,),5:(93,2,-123),
             7:(-375,-22,1018,26,-735),
             9:(97965,10278,-404389,-26508,584851,16518,-302715)}
    chi = [0]*(N+1)
    chi[1] = g
    for k,row in polys.items():
        y = 0
        for n in row:
            y = sm(mul(y,g),sc(1,n))
        chi[k] = sc(mul(mul(g,sub(mul(g,g),1)),y),
                    {3:8,5:8,7:64,9:8}[k])
    # Ordinary coefficients of the unnormalized density, k >= 0.
    Z = [[0]*(N+1) for _ in range(N+1)]
    h = [1]+[0]*N
    for b in range(N+1):
        for a in range(N-b+1):
            v = (-1)**a*C(2*a,a)*C(2*b,b)
            for l in range(a+b,N+1,2):
                if not h[l-a]:
                    continue
                for t in range((a+b)//2+1):
                    k = a+b-2*t
                    Z[l][k] = sm(Z[l][k],sc(h[l-a],v*C(a+b,t)))
        h = [sm(*(mul(chi[i],h[l-i]) for i in range(1,l+1,2)))
             for l in range(N+1)]
    out = {}
    for l in range(1,N+1):
        for k in range(l%2 or 2,l+1,2):
            y = sub(Z[l][k],sm(*(mul(Z[l-i][k],Z[i][0])
                                   for i in range(2,l,2))))
            Z[l][k] = y
            out[l,k] = sc(y,fac(l)//k)
            out[l,-k] = sub(0,out[l,k])
    return out

# A map is z -> z + sum f[l,k] exp(k z) t^l/l!.
def add(f,g):
    a = f.copy()
    for i,x in g.items():
        v = sm(a.get(i,0),x)
        if v:
            a[i] = v
        else:
            a.pop(i,None)
    return a

def shift(f,j):
    return {i:mul(x,U[(2*j*i[1])%40]) for i,x in f.items()}

def diff(f,g):
    if not f or not g:
        return {}
    out = {}
    # coefficients of exp(k*g) minus one
    cache = {}
    for (l,k),a in sorted(f.items()):
        if not k or l==N:
            continue
        if k not in cache:
            H = {0:{0:1}}
            for n in range(1,N-l+1):
                d = {}
                for (r,s),v in g.items():
                    if r>n:
                        continue
                    for j,u in H[n-r].items():
                        w = sc(mul(v,u),k*C(n-1,r-1))
                        d[s+j] = sm(d.get(s+j,0),w)
                H[n] = {j:y for j,y in d.items() if y}
            cache[k] = H
        for n in range(1,N-l+1):
            for j,v in cache[k][n].items():
                i = (l+n,j+k)
                out[i] = sm(out.get(i,0),sc(mul(a,v),C(l+n,n)))
    return {i:y for i,y in out.items() if y}

def comp(f,g):
    return add(add(f,g),diff(f,g))

def inverse(f):
    z = {}
    h = f
    for j in range(N):
        z = add(z,h if j%2 else {i:sub(0,x) for i,x in h.items()})
        h = diff(h,f)
        if not h:
            break
    return z

def avg(f,n):
    for _ in range(n):
        h = f
        for _ in range(4):
            h = comp(shift(h,8),f)
        f = h
    return f

def W0(p):
    f=comp(phase(2),inverse(phase(p)))
    h=comp(shift(inverse(f),2),f)
    assert comp(h,inverse(h))=={}
    return h

def vec(x):
    return [(x>>(L*j))%M for j in range(16)]

def val(x):
    return (x&-x).bit_length()-1 if x else P

def pack(f):
    assert all(k in (-5,0,5) for l,k in f)
    return tuple(f.get((l,5 if l%2 else 0),0)
                 for l in (2,4,6,8,5,7,9))

def act(f,g):
    c,d,_,_,_,_,_=f
    y,z,_=g
    return (0,sc(mul(c,y),105),
            sm(sc(mul(c,z),180),
               sc(mul(sm(sc(d,5),sc(mul(c,c),75)),y),126)))

def correct(x,p,n):
    if not n:
        return x
    h=act(p,p[4:])
    g=act(p,h)
    c=tuple(sc(y,n) for y in p[:4])
    v=act(c+(0,0,0),x[4:])
    return (tuple(sm(a,b) for a,b in zip(x[:4],c))+
            tuple(sm(a,b,sc(y,n),sc(z,C(n,2)),sc(t,C(n,3)))
                  for a,b,y,z,t in zip(x[4:],v,p[4:],h,g)))

def rows(p):
    w=W0(p)
    seed=pack(avg(w,5))
    a={}
    f=[shift(w,j) for j in range(20)]
    invw=inverse(w)
    g=[shift(invw,j) for j in range(20)]
    def comm(i,h):
        # [f_i,h]
        return comp(comp(comp(f[i],h),g[i]),inverse(h))
    def put(t,h):
        y=avg(h,5)
        for j in range(2):
            a[t+(j,)]=pack(shift(y,j))
    for j in range(1,9):
        y=comm(0,f[j])
        put((j,),y)
        for k in range(2):
            z=comm(k,y)
            put((j,k),z)
            for i in range(3):
                put((j,k,i),comm(i,z))
    return seed,a

dim=[4,8,8,8,16,16,16]
def elim(seed,a,order):
    m=P
    for l in order:
        info=[]
        for step in range(dim[l]):
            d,k,j=min((val(y),k,j) for k,row in a.items()
                            for j,y in enumerate(vec(row[l])))
            p=a.pop(k)
            mu=min(val(y) for x in p for y in vec(x))
            v=val(vec(seed[l])[j])
            if v<d or d>=m:
                print('fail',l,step,d,v,k,m,info)
                return False
            assert mu>=1
            inv=pow(vec(p[l])[j]>>d,-1,1<<(m-d))
            def red(x):
                n=(-inv*(vec(x[l])[j]>>d))%(1<<(m-d))
                return correct(x,p,n)
            seed=red(seed)
            a={k:red(x) for k,x in a.items()}
            m-=d-mu
            assert m>=40
            info.append(d)
        assert all(min(val(y) for y in vec(x[l]))>=m
                   for x in [seed]+list(a.values()))
        print((2,4,6,8,5,7,9)[l],m,info,flush=True)
    return True

for p in (1,3,7,9):
    seed,a=rows(p)
    print('case',p,len(a))
    order=(0,1,4,2,5)+( (3,6) if p in (1,9) else () )
    assert elim(seed,a,order)
```
