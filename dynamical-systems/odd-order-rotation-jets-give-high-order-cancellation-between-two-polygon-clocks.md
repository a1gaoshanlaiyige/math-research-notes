# Odd-order rotation jets give high-order cancellation between two polygon clocks
## A two-adic argument and a uniform Sobolev estimate through the circle

*Research draft. Not externally refereed or formally verified. Geometric and frequency inputs: [When the lower-valuation polygon has an odd factor](when-the-lower-valuation-polygon-has-an-odd-factor.md) ([C]), [An odd prime changes the sharp polygon stability exponent](an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) ([O]) and [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]). The argument about finite jets and their signs below is self-contained. No priority claim is made.*

> **导读**　同时拿十二条边和二十四条边，可以把宽度校准后的形状稳定阶推到任意小于 $`39/40`$。把两种边数同时改成二十和四十，之前的一般结果只给出小于 $`79/80`$；这里提高到小于 $`215/216`$。更一般地，对任意奇素数 $`p`$，用 $`4p`$ 和 $`8p`$ 条边，分母从关于 $`p`$ 的一次式提高到三次式。这里给的是保证，不断言新界最优。
>
> 几何问题的关键变成：两个接近旋转的有限阶变换，能否用奇数个字母拼出一个在很高阶以前看不出移动的词？我们在有限阶截断上换到二进数。这样能除以任何奇数而不破坏奇偶信息，于是两个变换的奇数阶部分可分别共轭进同一组真旋转。最后的矛盾发生在截断群里，保证存在一条真正的有限奇词，不是拿二进距离代替通常距离。

### 1. Two statements

For positive integers write
```math
 \begin{gathered}
        q_i=m_i d_i,\qquad m_i=2^{v_2(q_i)},\qquad d_i\ {\rm odd},
                          \qquad 4\le m_1<m_2,\quad d_1>1,\\
      d=\operatorname{lcm}(d_1,d_2),\quad Q=m_2d,\quad
      2D=\varphi(Q/2),\qquad J=\min\{d,2d_1,4d_2\}.                 \tag{1}
 \end{gathered}
```
Thus $`J\ge3`$. Write $`R_\alpha x=x+\alpha`$ on the circle of length $`2\pi`$. A **triangular angular jet** through degree $`n`$ is a map
```math
          x\mapsto x+\alpha+
                \sum_{l=1}^n \eta^l\sum_{|k|\le l} c_{lk}e^{2ikx}
                                             \pmod{\eta^{n+1}},     \tag{2}
```
with real-valued displacements and $`\alpha\in(2\pi/Q)\mathbb Z`$ modulo $`2\pi`$. Formal substitution and inversion stay within this class: degrees in $`\eta`$ add, Fourier indices add, and differentiation preserves the index. No parity restriction beyond the even frequencies in (2) is needed.

**Theorem A (odd relation).** Let $`S,R`$ be triangular angular jets through degree $`J-1`$ with limiting rotations by $`2\pi/q_1,2\pi/q_2`$, respectively, satisfying $`S^{q_1}=R^{q_2}=\mathrm{id}`$. Then there is a word of **odd length** in $`S,R,S^{-1},R^{-1}`$ which is the identity through degree $`J-1`$.

For the geometric application use a compact plane convex body with interior, support $`h`$ in normal angle $`\theta`$ and diameter $`D_B`$. Use any reduced marks $`\rho_i=p_i/q_i\in(0,1/2)`$ as in (1). Write $`L_\rho`$ for maximal inscribed perimeter with $`q`$ edges and winding $`p`$ as in [D]. For each mark independently fit an ellipse by axis ratio $`0<b\le1`$ and major direction $`\psi`$; set
```math
 \begin{gathered}
   K=K(m),\quad b=\operatorname{dn}((1-2\rho)K\mid m),\qquad
   t=\operatorname{sn}(2\rho K\mid m),\qquad \gamma=mt^2,\qquad \eta=1-b^2,\\
   H=\sqrt{1-\eta\sin^2(\theta-\psi)},\qquad
   Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
   \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}h/Q_\gamma\,d\theta,\qquad
   r=h-P_1h-\langle h\rangle H/\langle H\rangle .
 \end{gathered}
```
Here $`m`$ is a Jacobi parameter, distinct from the dyadic factors $`m_i`$ of (1), $`\langle\cdot\rangle`$ denotes circular mean and $`P_1`$ projects onto first harmonics.

**Theorem B (stability).** For fixed such marks, $`b_*>0`$ and any
```math
                       s<1-\frac1{(J+1)(2J-1)D},                   \tag{3}
```
one has
```math
     D_B(\delta_1+\delta_2)\ge c_s
                 \big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)           \tag{4}
```
uniformly for independent fits $`b_i\ge b_*`$, with $`c_s>0`$. For bodies containing a disk of radius $`\kappa D_B`$ with fixed $`\kappa>0`$, the same estimate holds at independently optimized fits with no lower cutoff on $`b_i`$.

The case $`J=3`$ recovers [C]. For a fixed odd prime $`p`$ and $`(q_1,q_2)=(4p,8p)`$ the denominator in (3) is $`(2p-1)(p^2-1)`$. Other examples are $`(20,8)`$ giving $`J=4`$, denominator $`140`$, and $`(12,40)`$ giving $`J=6`$, denominator $`616`$. We prove neither a matching upper obstruction in general nor an endpoint estimate. Theorem B uses widths; it is not an estimate from two perimeter numbers alone.

### 2. Preserving a sign in the two-adic closure

Let $`n=J-1`$. Suppose Theorem A fails. Then the jet group $`G=\langle S,R\rangle`$ has a character $`\chi:G\to\{1,-1\}`$ with $`\chi(S)=\chi(R)=-1`$: any two words for the same element have the same parity. We will contradict this in a compact group that still has the character. The extension of $`\chi`$ to that group matters; mere density without continuity would not suffice.

Let $`N`$ be the kernel of the rotation projection of $`G`$, and $`N_l`$ its subgroup starting at degree at least $`l`$ for $`1\le l\le n+1`$, with $`N_1=N`$, $`N_{n+1}=1`$. The leading coefficients identify $`N_l/N_{l+1}`$ with a finitely generated free additive group. Here is the finite-rank justification, also specifying the topology to be used. Let $`K_0'`$ be the cyclotomic field generated by $`i`$ and the $`Q`$-th roots of unity. At degree $`l`$ work in the finite-dimensional rational vector space of coefficients spanned over $`K_0'`$ by monomials of total **weighted** degree $`l`$ in the Fourier coefficients of the four letters, a coefficient of degree $`a`$ having weight $`a`$. Complex conjugation preserves the spaces, and their products respect addition of degrees. For each fixed degree all word coefficients lie in a finitely generated additive subgroup of this space: the assertion follows by induction, for at degree $`l`$ substitution adds the two degree-$`l`$ terms up to rotation and a polynomial in strictly lower coefficients. The finitely many rotation multipliers, derivative factors and Taylor denominators at each degree enlarge the generators only finitely (close the resulting list under the finite rotation group). This also works for transcendental coefficients.

Extend these rational coefficient spaces by scalars to $`\mathbb Q_2`$, retaining all rational linear operations and bilinear products in the allowed degrees. This means using a rational basis in each degree, **not** choosing one embedding of a number field into a local field, which could destroy independence over $`\mathbb Q_2`$. Keep the rotation component discrete. The jet laws are continuous polynomials on each component, and the original group is embedded. Every integral power of a jet in $`N`$ is polynomial in that exponent in these coordinates: at degree one this is addition, and at degree $`l`$ the first difference of the coefficient under multiplying by the fixed jet is polynomial by the lower degrees. Summing integer polynomials over consecutive integers gives rational polynomials in the endpoint, also for negative powers by the recurrence.

Choose in each $`N_l`$ lifts of an integral basis of $`N_l/N_{l+1}`$. In fixed order of increasing degree, products of powers of all these elements give unique coordinates on $`N`$ with integer exponents, by successive removal of the leading coefficient. Allowing exponents in $`\mathbb Z_2`$ gives a continuous map from a finite product of $`\mathbb Z_2`$ onto the closure $`\overline N`$: the image is compact and the integer tuples are dense. It is still injective by the same leading-coefficient removal, since each integral basis was rationally independent and remains independent after scalar extension in the indicated spaces. Thus it is a homeomorphism onto $`\overline N`$. The old sign is the product of the basis signs raised to the integer exponents, and extends by their parities. Extending over the finitely many rotation cosets gives a continuous character on $`\overline G`$ by density. We keep the notation $`\chi`$.

In particular, an element of $`\overline N`$ admits powers by any $`z\in\mathbb Z_2`$, using the same power polynomials and limits of ordinary integer exponents; the group laws for powers of a fixed element follow by continuity. Such powers preserve positive sign, and an odd exponent preserves any sign. All these facts concern finite jets; we need no infinite formal convergence.

### 3. Aligning the odd rotations

Lift the rotation by $`2\pi/d`$ to an element $`A`$ of $`G`$, possible since $`\operatorname{lcm}(q_1,q_2)=Q`$. Then
```math
             U=A (A^d)^{-1/d}\in\overline G,\qquad U^d=1.
```
Indeed $`A^d\in N`$, $`d`$ is odd and $`A`$ commutes with the displayed fractional power. Also $`\chi(U)=1`$.

We use the following elementary conjugacy fact in $`\overline G`$. Two elements $`T,T'`$ with the same limiting rotation, both killed by an odd integer $`a`$, are conjugate by an element of $`\overline N`$. Suppose they already agree below degree $`l`$, and let $`z`$ be the degree-$`l`$ term of $`T'T^{-1}`$. Denote by $`\mathcal T`$ the rotation action by conjugation with $`T`$ on leading terms of degree $`l`$. Then
```math
          \sum_{h=0}^{a-1}\mathcal T^h z=0,\qquad
          (1-\mathcal T)\left(\frac1a\sum_{h=0}^{a-1}
                             (a-1-h)\mathcal T^h z\right)=z.
```
The first identity follows by expanding $`T'^a T^{-a}`$, and the second by subtraction. The vector in parentheses is realized by products of the conjugates of $`T'T^{-1}`$ to the indicated powers in $`\mathbb Z_2`$. Conjugating $`T`$ by this product brings it into agreement through degree $`l`$. Induct to $`n`$.

Apply this to $`S^{m_1}`$ and $`U^{d/d_1}`$, and separately to $`R^{m_2}`$ and $`U^{d/d_2}`$. We obtain conjugates $`S',R'`$ of unchanged sign with
```math
             (S')^{m_1}=U^{d/d_1},\qquad (R')^{m_2}=U^{d/d_2}.
```
The conjugations are separate: we use these as two elements of the same group, not as a simultaneous change of coordinates. Now make the **single** coordinate change
```math
             x\mapsto \frac1d\sum_{h=0}^{d-1}
                         (U^h(x)-2\pi h/d),
```
using lifts with the indicated zeroth terms. It is a triangular jet tangent to the identity and turns $`U`$ into the pure rotation by $`2\pi/d`$, by cyclic permutation. Transport the whole group and its character. The corrected elements commute with the pure rotations by $`2\pi/d_i`$, respectively, so their Fourier indices $`k`$ in (2) are multiples of $`d_i`$ (the $`d_i`$ are odd). Indeed any nonzero cyclotomic multiplier used to exclude an index is invertible on the extended coefficient spaces.

Put
```math
            S_0=(S')^{d_1},\qquad B_0=(R')^{d_2} .
```
They have sign $`-1`$, orders $`m_i`$ and limiting rotations by $`2\pi/m_i`$. The first one has only indices $`0,\pm d_1`$ since $`n<2d_1`$. Before degree $`d_1`$ only constants are possible and they vanish by finite order. Products of the remaining displacements disappear in this truncation, so the constant part vanishes at every degree by the same argument.

It follows that the **pure** rotation
```math
                           E=R_{2\pi/m_1}
```
belongs to the transported group with sign $`-1`$. In fact write $`S_0=(\mathrm{id}+P) E`$. The product of $`U^a S_0 U^{-a}S_0^{-1}`$ for $`0\le a<d`$ equals $`\mathrm{id}-dP`$, since the translates sum to zero ($`n<d`$) and products of corrections vanish. It has positive sign; its $`1/d`$ power removes $`P`$ by left multiplication. If $`n<d_1`$ the same conclusion is immediate. The next step compares $`E`$ with the even power of $`B_0`$ with matching rotation.

### 4. Removing the remaining area term

Set
```math
             k=m_2/m_1,\qquad t_0=d/d_2.
```
Thus $`k`$ is even. If $`n<d_2`$, the element $`B_0`$ is already a pure rotation by its Fourier restriction and finite order. Then $`B_0^k=E`$ contradicts the signs. Suppose $`n\ge d_2`$; in particular $`t_0>1`$ is odd.

Work in the variable $`y=d_2x`$ for the displacements of $`B_0,E,U`$, whose indices are multiples of $`d_2`$ in $`x`$. Scale displacements as well, and keep the zeroth rotations in $`x`$ separately to avoid any ambiguity from this covering. In $`y`$, $`B_0`$ has base angle $`\beta`$, $`U`$ has angle $`\theta`$ and $`E`$ has angle $`k\beta`$, where
```math
     \beta=2\pi d_2/m_2,\qquad \theta=2\pi/t_0,\qquad
     v=e^{2i\beta},\qquad w=e^{2i\theta}.
```
Here $`v`$ has order $`m_2/2\ge4`$, and $`w`$ has order $`t_0`$.

Write $`B_0=R_\beta\exp X`$, with the exponential denoting the time-one flow of a formal scalar field in the $`y`$ coordinate. Such a field exists uniquely: at each successive degree the displacement is the field coefficient plus an expression in lower degrees, by integrating the flow equation. Use
```math
        V_z(y)=\Re(z e^{2iy}),\qquad
        C(\alpha)=\tfrac12\cot\alpha .
```
Real and imaginary parts, conjugation and $`|z|^2=z\bar z`$ here mean rational-linear operations or formal products as appropriate; no order or absolute value on the coefficient spaces is used. The bar is the scalar extension of complex conjugation.

There are no displacements of order below $`d_2`$, by the same finite-order argument as before. Because $`n<4d_2`$, the only indices of $`X`$ are $`0,\pm1,\pm2,\pm3`$ in $`y`$; index of magnitude $`j`$ starts in order at least $`j d_2`$. Write $`V_z`$ for its entire first harmonic. The constant part of $`X`$ starts at order $`2d_2`$, and in fact equals
```math
                             C(\beta)|z|^2 .                       \tag{5}
```
We give the calculation so it applies also if $`V_z`$ vanishes to higher order. When composing rotated copies of $`\exp X`$, the constant term in the flow field is the sum of the constants, plus
```math
                             \sum_{a<b}\Im(z_a\bar z_b)             \tag{6}
```
for first-harmonic coefficients in chronological order. Indeed two successive first harmonics give $`(V_{z_b}' V_{z_a}-V_{z_a}' V_{z_b})/2=\Im(z_a\bar z_b)`$ after subtracting the quadratic flow term for their sum. A first harmonic with a second or a constant gives no constant. Three first harmonics give no constant either, and all other terms exceed the truncation by the degree bounds. These statements also follow just by expanding the flows in the displacement and using addition of Fourier indices.

The coefficients for $`B_0^{m_2}`$ are $`zv^a`$, $`0\le a<m_2`$. For $`u=e^{2i\alpha}\ne1`$ and $`u^b=1`$ we have
```math
           \sum_{0\le a<c<b}\Im(u^{a-c})=-b C(\alpha)
```
by the differentiated geometric sum. Since $`B_0^{m_2}=1`$ this proves (5). In particular for $`B_0^k`$ after removing the limiting rotation on the left, the first harmonic starts with $`V_{G z}`$ and its constant field is $`C(k\beta)|Gz|^2`$, where
```math
                        G=\frac{1-v^k}{1-v}.
```
For the latter claim apply (5) to this power itself; $`v^k\ne1`$ since $`m_1\ge4`$. The first harmonic is $`V_{Gz}`$ modulo order $`3d_2`$, since pairs of first harmonics produce no first harmonic. This precision suffices in its square.

Form the element
```math
                    Y=U^{-t_0}(U E^{-1} B_0^k)^{t_0}.
```
It has trivial base rotation in $`x`$ and sign $`-1`$. Its displacements start at order $`2d_2`$ since the first-order sum over $`w`$ vanishes. Its constant displacement equals
```math
               t_0 |G|^2\big(C(k\beta)-C(\theta)\big)|z|^2 .        \tag{7}
```
Indeed in the inner power the finite sum (6) uses $`w`$ instead of $`v^k`$ while the one-step constant is unchanged. The flow field and displacement for $`Y`$ agree because $`4d_2>n`$.

Now take
```math
                    P=B_0^{-1}U^{-1}B_0U
```
whose first harmonic is $`V_{(w-1)z}`$ modulo order $`3d_2`$. For a conjugate $`P'`$ by powers of $`U,B_0`$, the first harmonic is multiplied to the same precision by a power product $`w^a v^b`$, allowing either sign of the exponents. In fact conjugation by the displacement of $`B_0`$ first contributes a bracket of first harmonics, which is constant. Thus the commutator of $`P,P'`$ starts at order $`2d_2`$ and has constant term, up to choice of sign,
```math
                  2 |1-w|^2 |z|^2\Im(w^a v^b).                   \tag{8}
```
The factor two compared with (6) is from the commutator. Again higher terms cannot give constant corrections through degree $`n`$.

Here is the arithmetic ensuring that (8) suffices. In $`\mathcal O=\mathbb Z[v,w]`$ allow division by odd integers, writing the resulting ring as $`\mathcal O_{(2)}`$. It contains $`i`$. Every real element $`A`$ of this ring is $`2\Im(i A B)`$ with
```math
          B=-\sum_{a=1}^{(t_0-1)/2} w^a,\qquad B+\bar B=1.
```
The real number
```math
 \begin{aligned}
       \frac{t_0|G|^2(C(k\beta)-C(\theta))}{|1-w|^2}
        &=\frac{t_0(1-v^{-k})(v^k-w)}
                   {i |1-v|^2(1-w)|1-w|^2}
                                             \in\mathcal O_{(2)} .   \tag{9}
 \end{aligned}
```
Indeed $`1-w`$ and its conjugate are units there since they divide $`t_0`$. The evenness of $`k`$ gives divisibility of $`1-v^{-k}`$ by $`1-v^2`$, and $`1+v`$ is divisible by $`1-v`$ since $`2/(1-v)`$ is a geometric sum for a root of order a power of two. This proves (9), first as an identity of ordinary cyclotomic numbers, hence also after extension of scalars.

Consequently a product of commutators (8) raised to powers with only odd denominators cancels (7) exactly. Such powers are allowed in the closure and have positive sign. Since every factor starts at $`2d_2`$ in displacement, their displacements add without further corrections. The result is a negative element with zero base rotation and zero constant part. Multiply its $`t_0`$ conjugates by the successive powers of $`U`$: displacement still adds, and all remaining modes cancel since every nonzero index in $`y`$ has magnitude at most $`\lfloor n/d_2\rfloor<t_0`$. This gives the identity with sign $`-1`$, a contradiction.

The contradiction rules out a character of the original discrete jet group, hence gives a finite odd word there. No real approximation by a sequence of two-adic powers has been asserted. This proves Theorem A. $`\square`$

### 5. From the common jet to independent fits

We now prove Theorem B. It suffices to use
```math
              s=1-a,\quad a=1/\Gamma,\qquad
                     1<\Gamma<(J+1)(2J-1)D
```
with $`\Gamma`$ sufficiently near the upper endpoint. Suppose (4) fails. We use the frequency reduction [C, §1], which is valid for $`0<a\le1/2`$ with cutoff $`\eta^{-(\Gamma+1)}`$. To avoid conflict with (1) denote the size of the error by $`\Delta`$. On normalizing the mean of $`h`$ to one and $`P_1h=0`$ there is a sequence with
```math
 \begin{gathered}
     0<\Delta^2=\sum_i\|r_i\|_{H^{1-a}}^2,\qquad
     \delta_1+\delta_2=o(\Delta^2),\qquad \eta=\max_i\eta_i\to0,\\
     \Delta=O(\eta^{1+a}),\qquad
                  |\eta_1e^{-2i\psi_1}-\eta_2e^{-2i\psi_2}|=o(\Delta).
 \end{gathered}                                                     \tag{10}
```
Use $`x_i'=\pi/(2K_i H_i Q_{\gamma_i})`$ with $`x_i(\psi_i-\pi/2)=\psi_i-\pi/2`$, and set
```math
     x=x_2,\quad \phi=x_1 x_2^{-1},\qquad
       S=\phi^{-1} R_{2\pi/q_1}\phi,\qquad R=R_{2\pi/q_2}.
```
As in [C, (4)], the function $`f=(H_1 r_1'/\Delta)\circ x_2^{-1}`$ has $`\|f\|_{H^{-a}}\asymp1`$ and $`\|f+f\circ S\|_2+\|f+f\circ R\|_2=o(1)`$. We will use an odd word to improve (10), not compare composition operators at large frequencies.

When both fits are the same ellipse, and its major direction is zero, the jets of the phases and thus of $`S,R`$ have form (2) to every order. Indeed $`\gamma`$ is analytic in $`\eta`$ at zero: the elliptic quantities are analytic at $`m=0`$ and the derivative of $`1-\operatorname{dn}^2((1-2\rho)K\mid m)`$ there is $`\cos^2(\pi\rho)>0`$, by $`\operatorname{dn}^2=1-m\operatorname{sn}^2`$. In the phase derivative each power of $`\sin^2\theta`$ or $`\cos^2\theta`$ costs at least one degree in $`\eta`$, and the mean is fixed at one. Integration and composition preserve the required bounds on the indices. The finite-order relations are exact. Theorem A therefore gives a **fixed odd word** $`Y`$ with $`Y=\mathrm{id}+O(\eta^J)`$, in any fixed derivative norm. The same word works for all common major directions by conjugation with a rotation.

For the actual fits, use a common reference having the larger anisotropy and its direction. The magnitudes differ by $`o(\Delta)`$ and directions modulo $`\pi`$ by $`o(\Delta/\eta)`$ using (10). Each phase displacement is smooth in the parameters and vanishes identically at zero anisotropy. Thus the phase errors and the error in any fixed word are $`o(\Delta)`$ in every fixed derivative norm. Consequently
```math
                       Y=\mathrm{id}+O(\eta^J+\Delta).             \tag{11}
```
Since $`Y`$ is fixed and odd we have $`\|f+f\circ Y\|_2=o(1)`$. Apply the smoothed convexity estimate of [D, (9)–(11)] as in [C, (9)], after conjugation into normal angle. With smoothing frequency $`N_0`$ it gives
```math
         \Delta\le C N_0^{-1-a}+
                   (o(1)+C\eta+C N_0(\eta^J+\Delta))\Delta .
```
Here only the displacement bound in the smoothed difference term changes; the positive curvature measure bound on the high tail is unchanged. Taking $`N_0`$ comparable to a small constant times $`(\eta^J+\Delta)^{-1}`$ gives $`\Delta\le C'(\eta^J+\Delta)^{1+a}`$. Absorb $`O(\Delta^{1+a})`$ by (10) to conclude
```math
                \Delta=O(\eta^{J(1+a)}),\qquad
                         Y=\mathrm{id}+O(\eta^J).                 \tag{12}
```
We may now use the common first two Taylor coefficients of the steps with error $`O(\eta^3)`$ as in [C, §3].

### 6. Two coefficient budgets in every degree

Let $`\zeta=e^{2\pi i/(Q/2)}`$, let $`1=e_1,\ldots,e_D`$ be a rational basis of $`\mathbb Q(\zeta)\cap\mathbb R`$, and set
```math
    t_i^*=\tan^2(\pi\rho_i),\qquad
    \lambda=\frac{t_1^*+t_2^*+2}{4(t_1^*-t_2^*)},\qquad
                 \tau=\eta(t_1^*-t_2^*)/8+O(\eta^2).
```
We take the signed $`\tau`$ of [C, (10)] after rotating the common reference direction to zero. In particular $`\lambda\notin\mathbb Q(\zeta)`$ by [C, (11)]. Sign a word by its spelling with both letters and their inverses negative.

For every fixed $`j\ge3`$, $`L\ge1`$ with $`L\eta=o(1)`$, and fixed $`C>0`$, if integers satisfy
```math
               |b_i|\le C L^j,\qquad |c_i|\le C L^{j-1},
```
there is a positive word of length $`O_C(L)`$ with displacement
```math
       C_j\tau^j\left(\sum_i b_i e_i+\lambda\sum_i c_i e_i\right)
                    V_j(x)+O_C((L\eta)^{j+1}),                    \tag{13}
```
where $`C_j`$ is fixed nonzero, $`V_j`$ a fixed unit second harmonic for odd $`j`$, and $`V_j=1`$ for even $`j`$. The errors hold in each fixed derivative norm. We use the convention $`V_z`$ of §4 only with a complex subscript there; the $`V_j`$ here are indexed by degrees.

The start $`j=3`$ is exactly [C, (14)]. For the induction, bracket the word with an integer power of size $`O(L)`$ of one of the words [C, (12)], having displacement
```math
                   \tau\,\Re(\xi\zeta^l e^{2ix})+O(\eta^2),
                             \qquad \xi\ne0 .
```
For odd $`j`$ use $`l`$ giving a harmonic not proportional to $`V_j`$; this exists since the translates include the quadrature shift. The bracket of two independent second harmonics is a nonzero constant. For even $`j`$ any of the leading harmonics brackets with $`1`$ to a nonzero second harmonic. The power has error $`O((L\eta)^2)`$ after multiplying the leading term by the exponent. The mixed commutator estimate in [O, (10)] thus gives error $`O_C((L\eta)^{j+2})`$; this includes the old error times the new displacement bound, and the new error times the old bound. To realize the new integer budgets, write each desired coefficient as a bounded sum of products of an old coefficient and an integer of size $`O(L)`$ by division with remainder, treating the coordinates separately. Composing boundedly many such brackets preserves the same error, proving (13).

We need the following consequence for any small fixed $`\epsilon'>0`$: every bounded target $`t`$ admits integers under these budgets with
```math
          \left|t-\sum b_i e_i-\lambda\sum c_i e_i\right|
                           =o(L^{j-(2j-1)D+\epsilon'}).             \tag{14}
```
The constant in the budgets depends on the fixed target bound. This follows from [C, §4] with weights $`j,j-1`$ in place of $`3,2`$. Explicitly, if the shortest dual vector stays bounded along a subsequence after scaling the sum coordinate by $`L^{(2j-1)D-j-\epsilon'}`$, the $`b_2,\ldots,b_D`$ coordinates by $`L^{-j}`$ and the $`c_i`$ by $`L^{-(j-1)}`$, there are nonzero integer tuples with
```math
 \begin{gathered}
  |q|=O(L^{(2j-1)D-j-\epsilon'}),\qquad
  |p_i'-q e_i|=O(L^{-j})\quad(i\ge2),\qquad
  |r_i'-q\lambda e_i|=O(L^{-(j-1)}) .
 \end{gathered}
```
The product of these $`2D`$ independent algebraic forms is $`O(L^{-\epsilon'})`$. The input heights are polynomially bounded and $`|q|\to\infty`$ by independence and the shrinking errors. The [Subspace Theorem, Evertse Theorem 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3) would force a subsequence into a proper rational subspace, impossible after division by $`q`$ since $`1,e_2,\ldots,e_D,\lambda e_1,\ldots,\lambda e_D`$ are rationally independent. Therefore the scaled primal covering radius tends to zero as in [C, §4], which proves (14).

### 7. All frequency scales

Use the word test of [C, §1], [O, (7)–(8)]. For every small fixed $`\epsilon>0`$ and dyadic $`N\to\infty`$ with $`N\le\eta^{-(\Gamma+1)}`$ put
```math
                     h_0=N^{-1},\qquad L=N^{1/\Gamma}.
```
It suffices to construct, at length $`O_\epsilon(L)`$ with length times $`\eta`$ tending to zero, either a negative word within $`\epsilon h_0`$ of the identity or a positive word with displacement
```math
                  A V_j+O_\infty(\epsilon A),\qquad
                   c_\epsilon h_0\le A\le\epsilon h_0 ,
```
where the error is at most $`\epsilon A`$. For a second harmonic use also the conjugate by $`R^{q_2/8}`$ for quadrature. The upper frequency tail in this test uses the logarithmic estimate [O, (6)] with general cutoff, as explained at [C, §1]. No part of that tail or the signed dyadic summation depends on $`J`$.

Here is a scale selection that avoids all large-degree boundary issues. Take a fixed integer $`K_*>\Gamma+1`$ with $`K_*>J`$. Initially $`\eta\le a_J h_0^{1/J}`$ is covered by (12) with $`a_J>0`$ small. We extend the covered interval from $`a_j h_0^{1/j}`$ up to $`a_{j+1}h_0^{1/(j+1)}`$, for each $`J\le j<K_*`$. The constants are fixed successively.

First cover the possible gap
```math
        a_j h_0^{1/j}\le\eta\le b_{j+1} h_0^{1/(j+1)}/L.             \tag{15}
```
Here $`b_{j+1}>0`$ is to be chosen small. Use (13)–(14) with target $`\epsilon h_0/(4 C_j\tau^j)`$, bounded in absolute value by a constant depending on $`a_j,\epsilon`$ and bounded below in absolute value by a positive constant times
```math
                   L^{j-\Gamma/(j+1)} .
```
Since $`\Gamma<(j+1)(2j-1)D`$, we can take $`\epsilon'>0`$ small enough in (14) so the relative approximation error is $`o(1)`$. The remainder in (13) is bounded by $`C_{\epsilon,a_j} b_{j+1}^{j+1} h_0`$, made as small as required by fixing $`b_{j+1}`$. The length condition holds by the upper bound in (15).

Then cover
```math
         b_{j+1} h_0^{1/(j+1)}/L\le \eta
                                  \le a_{j+1}h_0^{1/(j+1)}.          \tag{16}
```
Use (13) in degree $`j+1`$ with $`b_1`$ there of magnitude $`M^{j+1}`$, all other coefficients zero, and length parameter $`M`$ instead of $`L`$. Here $`M`$ is the nearest integer to
```math
            \left(\frac{\epsilon h_0}
                    {4 |C_{j+1}\tau^{j+1}|}\right)^{1/(j+1)} .
```
Choose the sign to give positive leading amplitude. Taking $`a_{j+1}`$ sufficiently small guarantees amplitude within a factor of two of $`\epsilon h_0/4`$. Then $`M=O_{\epsilon,b_{j+1}}(L)`$ and $`M\eta=O_\epsilon(h_0^{1/(j+1)})`$, making the remainder relatively $`o(1)`$. The letters $`a_j,b_{j+1}`$ in (15)–(16) denote transition constants only, unrelated to the integer coefficients of (13).

If (15) is empty, (16) already overlaps the interval previously covered. This proves the induction. Finally $`\eta\le h_0^{1/(\Gamma+1)}<a_{K_*}h_0^{1/K_*}`$ for all sufficiently large $`N`$, so the test covers every required frequency. It gives (4); the optimized assertion follows from the same compactness of minimizing fits under the inradius hypothesis used in [C]. This proves Theorem B. $`\square`$

The odd relation in Theorem A is an existence result for a fixed truncation. The argument is not a uniform bound on word length as the denominators vary. In particular the constants in (4) may depend on both marks, even in the prime family following (4).
