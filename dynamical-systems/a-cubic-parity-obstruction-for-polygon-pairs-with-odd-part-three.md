# A cubic parity obstruction for polygon pairs with odd part three
## The critical Sobolev order for an infinite family, without large coloring searches

*Research draft. Not formally verified or externally refereed. The lower estimate is from [When the lower-valuation polygon has an odd factor](when-the-lower-valuation-polygon-has-an-odd-factor.md) ([C]). The phase and packet method are from [The critical order 39/40 for a twelve-edge polygon paired with eight or twenty-four edges](the-critical-order-39-over-40-for-twelve-edges-paired-with-eight-or-twenty-four.md) ([P]), and the geometric comparison is in [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]). No priority claim is made.*

> **导读**　对每一个 $`2\le a<b`$，用 $`3\cdot 2^a`$ 条边的多边形配 $`2^b`$ 或 $`3\cdot2^b`$ 条边的多边形。两个最大周长各用方向宽度校准之后，能控制形状的 Sobolev 阶数上确界是 $`1-1/(5\cdot2^b)`$，只取决于较大的二进赋值。例如 $`12`$ 配 $`8`$ 是 $`39/40`$；$`12`$ 或 $`24`$ 配 $`16`$ 或 $`48`$ 都是 $`79/80`$。任取合法互素绕数都成立。这里不判定端点本身。
>
> 上篇的波包要经过一次有限图着色检验。边数变大时，穷举几乎立刻失去可行性。本篇改为检测一个闭路是否可能含奇数步：若是，三阶位移就带有一个低阶项，前两阶归零导致的其他项无法把它抵消。整个无穷族里，最精细的局部检验只剩四元域中六种有向边和一阶修正。

### 1. Statement

For a compact plane convex body with interior, let $`h`$ be the support in normal angle $`\theta`$, $`D_B`$ its diameter, and $`L_\rho`$ its maximal inscribed perimeter for a reduced mark $`\rho=p/q\in(0,1/2)`$, with $`q`$ edges and winding $`p`$ as in [C]. For one fit let $`\beta\in(0,1]`$ be the axis ratio and $`\psi`$ the major direction. With Jacobi parameter $`m`$ use
```math
 \begin{gathered}
     K=K(m),\qquad \beta=\operatorname{dn}((1-2\rho)K\mid m),\quad
     t=\operatorname{sn}(2\rho K\mid m),\quad \gamma=mt^2,\qquad
     \eta=1-\beta^2,\\
     H=\sqrt{1-\eta\sin^2(\theta-\psi)},\qquad
     Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
     \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}\frac{h}{Q_\gamma}\,d\theta,
       \qquad r=h-P_1h-\frac{\langle h\rangle}{\langle H\rangle}H .
 \end{gathered}
```
Brackets denote circular mean and $`P_1`$ projects onto first harmonics. Use two marks and fits with subscripts $`1,2`$. Assume
```math
 \begin{gathered}
      2\le a<b,\qquad q_1=3\cdot2^a,\qquad q_2\in\{2^b,3\cdot 2^b\},\\
      Q=\operatorname{lcm}(q_1,q_2)=3\cdot2^b,\qquad
      r_*=Q/2,\qquad D=\varphi(r_*)/2=2^{b-2}.                     \tag{1}
 \end{gathered}
```

**Theorem.** For any fixed reduced marks as in (1) and fixed $`0<\beta_*<1`$, the supremum of orders $`s`$ for which there exists $`c_s>0`$ such that
```math
      D_B(\delta_1+\delta_2)\ge c_s
            \big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)               \tag{2}
```
uniformly for all such bodies and independent fits $`\beta_i\ge\beta_*`$ is
```math
                      s_*=1-\frac1{20D}=1-\frac1{5\cdot 2^b}.
```
The same supremum holds at independently optimized fits for bodies containing a disk of radius $`\kappa D_B`$ with fixed $`0<\kappa<1/2`$. Every $`s>s_*`$ fails even with a common fit on the left and squared distance to the entire ellipse family on the right, on smooth positively curved examples tending to the unit circle in $`C^1`$.

The estimates for $`s<s_*`$ are [C, Theorem]. We prove failure for $`s>s_*`$; we do not decide $`s=s_*`$. Unlike the finite computation in [P], the proof will detect parity on all closed paths at once, using the special role of the third harmonic in the Taylor expansion.

### 2. The phase and its two-adic coefficients

Take a common unrotated fit. The phases and the two primitive steps in $`x=x_2`$ are
```math
 \begin{gathered}
       x_i'=\frac{\pi}{2K_i H Q_{\gamma_i}},\qquad x_i(-\pi/2)=-\pi/2,
       \qquad \phi=x_1\circ x_2^{-1},\\
       R_\alpha(x)=x+\alpha,\qquad
       \mathsf S=\phi^{-1} R_{2\pi/q_1}\phi,\qquad
       \mathsf R=R_{2\pi/q_2}.
 \end{gathered}
```
The measured steps are the odd powers $`p_1,p_2`$ of these. By [P, (3)] we have, smoothly in $`x`$ in each fixed derivative norm,
```math
 \begin{gathered}
       \phi(x)=x+\tau\sin 2x+\tau^2\lambda\sin4x+
                              \tau^3\mu\sin6x+O(\tau^4),\\
       \tau=(\tan^2(\pi\rho_1)-\tan^2(\pi\rho_2))\eta/8+O(\eta^2),\\
       u=e^{2\pi i\rho_1},\qquad v=e^{2\pi i\rho_2},\qquad
       U=2+u+u^{-1},\qquad V=2+v+v^{-1},\\
       \lambda=\frac14+\frac{V}{2(V-U)},\qquad
       \mu=\lambda^2+\frac{\lambda}{2}-\frac5{48}.                 \tag{3}
 \end{gathered}
```
Here $`\tau`$ is the exact coefficient of $`\sin2x`$ in the displacement; we may prescribe it small with the indicated sign. The derivation of [P, (3)] before specializing the centers is general: it expands the normalized elliptic integrals at each mark separately and only divides by the difference of their tangent squares. In particular (3) uses displacement rather than flow coefficients.

Put $`\zeta_m=e^{2\pi i/m}`$, $`\xi=\zeta_{2^b}`$, $`\vartheta=\xi^2`$, $`\omega=\zeta_3`$ and
```math
      \mathbf k=\mathbb Q(\zeta_{r_*})=\mathbb Q(\vartheta,\omega),
       \qquad
      \mathbf K=\mathbb Q(\zeta_Q)=\mathbb Q(\xi,\omega).
```
The real subfields have degrees $`D,2D`$. Write $`*`$ for the involution fixing $`\mathbf k`$ and sending $`\xi\mapsto-\xi`$. Then $`U\in\mathbf k`$, $`V^*=4-V\ne V`$, $`\lambda\in\mathbf K^+\setminus\mathbf k`$ (the fractional linear function in (3) is nonconstant since $`U\ne0`$). Resolve
```math
 \begin{gathered}
       \mu=M+T\lambda,\qquad M=-\lambda\lambda^*-5/48,\qquad
       T=\lambda+\lambda^*+1/2,\qquad M,T\in\mathbf k^+,\\
       D_0=T-2M=\frac43+
         \frac{2V(4-V)-3U}{(V-U)(4-V-U)} .                         \tag{4}
 \end{gathered}
```
The last formula follows by inserting (3). This combination will isolate the third harmonic from the two different cubic coefficients of the jet.

Use the valuation $`\nu`$ with uniformizer $`\varpi=1-\vartheta`$ on $`\mathbf k`$, so $`\nu(2)=D`$, residue field $`\mathbb F_4`$, and on $`\mathbf K`$ put $`\nu(1-\xi)=1/2`$. For clarity, the ring $`\mathcal O=\mathbb Z_{(2)}[\vartheta,\omega]`$ is free over $`\mathbb Z_{(2)}`$ with basis $`\vartheta^i\omega^j`$, $`0\le i<D`$, $`0\le j<2`$, by the cyclotomic degrees. Modulo $`2`$ it is $`\mathbb F_4[\varpi]/(\varpi^D)`$ by $`\vartheta^D+1=0`$ and $`\omega^2+\omega+1=0`$. Hence nonzero reduction modulo $`\varpi`$ implies invertibility, by the determinant of multiplication. Also $`2=\prod_{j\ {\rm odd}\bmod 2^{b-1}}(1-\vartheta^j)`$ is a unit times $`\varpi^D`$, and the intersection of the powers of $`\varpi`$ is zero by the indicated basis. This proves the valuation description by successive division. Replacing $`\vartheta`$ by $`\xi`$ and $`D`$ by $`2D`$ gives the extension, with the stated normalization since $`1-\xi^2`$ has order two in $`1-\xi`$. In particular
```math
     \nu(1-\vartheta^{2^l j})=2^l
            \qquad(j\ {\rm odd},\ 0\le l\le b-2)
```
by squaring successively, using $`\nu(2)=D`$ up to the final step.

We need
```math
      \nu(D_0)=
      \begin{cases}0 & q_2=2^b,\\ -1 & q_2=3\cdot 2^b.\end{cases}    \tag{5}
```
Indeed $`u`$ reduces to a nontrivial cube root, so $`U`$ reduces to $`1`$. In the first case $`V`$ reduces to $`0`$, and (5) follows from (4). In the second case $`V`$ reduces to $`1`$, and both $`V-U`$ and $`4-V-U`$ have valuation $`1/2`$. In
$`V-U=(v-u)(1-1/(uv))`$ one factor is a unit and in the other the ratio or product of roots is a primitive $`2^b`$-th root, as the cube parts agree or are inverse and $`b>a`$. The same argument applies to $`-v`$ in place of $`v`$. This proves (5).

### 3. A triangular jet on copies

Use $`Q`$ copies at
```math
 x_j=\frac{\pi}{2^b}+\frac{2\pi j}{Q},
       \qquad f_j=\zeta_{r_*}^j,\qquad e^{2ix_j}=\xi f_j .
```
For a local point write $`z=2i(x-x_j)`$, $`\epsilon=\xi\tau`$ and use labels
```math
 \begin{gathered}
    z=\epsilon A+\epsilon^2(B+\lambda J)+\epsilon^3(C+\lambda F)
                                      \pmod{\epsilon^4},\\
    A\in\mathbf k_1,\quad B,J\in\mathbf k_2,\quad C,F\in\mathbf k_3,\qquad
    \mathbf k_l=\{y\in\mathbf k:\bar y=-\vartheta^l y\}.            \tag{6}
 \end{gathered}
```
Each $`\mathbf k_l`$ has rational dimension $`D`$: multiplication by $`b_l=\xi^l/(2i)`$ takes it bijectively to the $`(-1)^l`$ eigenspace of $`*`$ in $`\mathbf K^+`$. The inverse division takes real elements of that eigenspace into $`\mathbf k`$ with the stated conjugation relation. Thus
```math
             b_l\mathbf k_l\ \oplus\ b_l\lambda\mathbf k_l
                        =\mathbf K^+
```
since the first space is a line over $`\mathbf k^+`$ and $`\lambda\notin\mathbf k`$. This explains the use of separate labels even though all physical locations are real.

Let $`d=Q/q_1=2^{b-a}`$ and $`d'=Q/q_2=1`$ or $`3`$. The letter $`\mathsf R^{\pm1}`$ adds $`\pm d'`$ to $`j`$ without changing labels. For a step $`\mathsf S^{\pm1}`$, put $`f=f_j`$, $`g=f_{j\pm d}`$, and write
```math
 \begin{array}{lll}
    r_f=\vartheta^{-1} f^{-1},& s=f-r_f,& p=f+r_f,\\
    R=\vartheta^{-1}g^{-1},& S=g-R,& P=g+R .
 \end{array}
```
These plain letters $`S,R`$ are scalars, not the maps $`\mathsf S,\mathsf R`$. Define
```math
 \begin{gathered}
    e=s-S,\qquad \pi_0=p-P,\qquad c=r_f-R,\qquad \pi_0=e+2c,\\
    D_f=p^2+s^2,\quad D_g=P^2+S^2,\qquad
    \Delta_2=sp-SP,\qquad
    \Delta_3=f^3-r_f^3-g^3+R^3 .
 \end{gathered}
```
Then $`j`$ advances to $`j\pm d`$ and the labels change by
```math
 \begin{aligned}
     A'&=A+e, & B'&=B+\pi_0 A-Pe, & J'&=J+\Delta_2,\\
     C'-C&=\pi_0 B-P(\pi_0 A-Pe)
              +\tfrac12(e A^2-2S A e-S e^2)+M\Delta_3,\\
     F'-F&=\pi_0 J-P\Delta_2+(D_f-D_g)A-D_g e+T\Delta_3 .
 \end{aligned}                                                     \tag{7}
```
Indeed $`2i(\phi(x)-x)`$ from (3) is
```math
   \epsilon(s+p z+s z^2/2)+\epsilon^2\lambda(sp+D_f z)
               +\epsilon^3\mu(f^3-r_f^3)\pmod{\epsilon^4}
```
on inserting (6). Compare the transformed local coordinates at $`f,g`$ and use (4). Since $`\bar s=-\vartheta s`$ and $`\bar p=\vartheta p`$ and likewise at $`g`$, the formulas preserve the indicated spaces. In particular the inverse edges undo the forward ones exactly on these labels by uniqueness in the truncated coordinates. The variables $`A,B,J`$ starting at zero always belong to $`\mathcal O`$; the last two may have denominators.

### 4. Detecting odd loops

**Lemma.** Start at $`j=0`$ with all five labels zero. If a path under the letters and their inverses returns to $`j=0\bmod Q`$ with all five final labels of valuation at least $`D+3`$, then the path has even length.

**Proof.** The number of $`\mathsf R^{\pm1}`$ letters is even by the copy index modulo two. Suppose there are an odd number of $`\mathsf S^{\pm1}`$ letters. All edge sums below are over these letters alone, since the other steps change no labels.

Write $`u_0=\zeta_{r_*}^d`$. On each step $`g=u_0^{\pm1} f`$, $`u_0^3=\vartheta^d`$, and
```math
 \Delta_3=(1-\vartheta^{\pm d})
              (\vartheta^j+\vartheta^{-3\mp d-j}).
```
The first factor has valuation $`d\le D`$, the second has valuation one since the exponents differ by an odd number and $`D\ge2`$. In both factors the residue after removing the indicated power of $`\varpi`$ is $`1`$: they are in the pure dyadic subfield with residue field $`\mathbb F_2`$. Thus the running sum $`Y=\sum\Delta_3`$ satisfies
```math
                         \nu(Y_{\rm end})=d+1 .                    \tag{8}
```

Also put $`Z=\sum c`$ on the path, and define the running quantities
```math
                   K_0=J-2B-A^2,\qquad E=F-2C-D_0Y .
```
We have
```math
            K_0\in 2\mathcal O,\qquad K_0/2\equiv Z^2\pmod{2\mathcal O}.
                                                                    \tag{9}
```
In fact
```math
   (K_0'-K_0)/2=(S+P)e+s r_f-SR-(e+\pi_0)A .
```
Here $`S+P`$ and $`e+\pi_0`$ are even, and $`s r_f-SR=R^2-r_f^2\equiv c^2\bmod 2`$. It follows in particular that $`Z_{\rm end}\equiv0\bmod\varpi`$ under the assumed final valuations.

The cubic remainder $`E`$ lies in $`2\mathcal O`$, and
```math
       \frac{E'-E}{2}\equiv
           e Z^2+c A^2+e^2 A+R e^2+S^2 e+S c^2\pmod{2\mathcal O}.  \tag{10}
```
To verify this, subtraction in (7) first gives
```math
 \begin{aligned}
   E'-E={}&\pi_0 K_0+2c A^2+(D_f-D_g+2P\pi_0+2S e)A\\
            &-P\Delta_2+S e^2-(D_g+2P^2)e .
 \end{aligned}
```
Use $`D_f-D_g\equiv 2e^2`$ and $`D_g+2P^2=S^2+3P^2\equiv0`$ modulo four, and
```math
         -P\Delta_2+S e^2=-2R e^2-2PS e-2P(s r_f-SR).
```
Dividing by two and applying (9) proves (10). If $`a\ge3`$, then $`b\ge4`$ and $`d+1\le D/2+1<D`$. Consequently $`D_0Y_{\rm end}`$ has valuation strictly less than $`D`$ by (5), (8), whereas $`E_{\rm end}`$ has valuation at least $`D`$. This contradicts the required smallness of $`F-2C`$.

Suppose now that $`a=2`$, so $`d=D`$. We first improve (10) after summation by one power of $`\varpi`$. In $`\mathbb F_4`$ use $`\rho,\kappa`$ for the residues of $`f,g`$, distinct nonzero elements since $`u_0`$ has a nontrivial cube part. Denote the residues of $`c,e,S`$ by
```math
     c_0=\rho^2+\kappa^2,\quad e_0=\rho+\kappa+c_0=c_0+c_0^2,
         \qquad S_0=\kappa+\kappa^2 .
```
Thus $`A=Z+Z^2`$ in the residue field, by summing the changes. Also
$`\kappa^2 e_0^2+S_0^2 e_0+S_0 c_0^2=c_0^3=1`$ for each of the six ordered pairs. Therefore the right side of (10) modulo $`\varpi`$ is
```math
             c_0 Z^2+c_0^2 Z+c_0^3=(Z+c_0)^3-Z^3 .
```
Here $`Z`$ in the residue calculation denotes its reduction. Summation and (9) give $`E_{\rm end}/2\equiv0\bmod\varpi`$. If $`q_2=3\cdot2^b`$, this is enough: $`\nu(D_0Y_{\rm end})=D`$ by (5), (8), a contradiction.

It remains to gain one more power of $`\varpi`$ when $`q_2=2^b`$. In this case $`\mathsf R^{\pm1}`$ leaves the cube residue unchanged, as $`d'=3`$. Work in
$`\mathcal O/(\varpi^2)=\mathbb F_4[\varpi]/(\varpi^2)`$ with $`\mathbb F_4`$ represented by $`0,1,\omega,\omega^2`$. Since $`u_0`$ is a primitive sixth root, $`\mathsf S^{\pm1}`$ leaves the dyadic factor unchanged in this quotient, where $`-1=1`$. Thus for each of its steps there is a common bit $`l\in\mathbb F_2`$ with
```math
                  f=\rho(1+l\varpi),\qquad g=\kappa(1+l\varpi).
```
Let $`B_*`$ be the sum of $`l e_0`$ over preceding steps. Before this step $`Z\bmod\varpi=Z_0=1+\rho^2`$, by telescoping from $`f_0=1`$. We get
```math
 \begin{aligned}
  c&=c_0(1+(l+1)\varpi),  & R&=\kappa^2(1+(l+1)\varpi),\\
  e&=e_0+(l e_0+c_0)\varpi, & S&=S_0+(l S_0+\kappa^2)\varpi,\\
  A&=\rho+\rho^2+(B_*+Z_0)\varpi .
 \end{aligned}
```
The coefficient of $`\varpi`$ on the right of (10) becomes
```math
                     \rho+\kappa+e_0 B_*+l e_0 S_0.               \tag{11}
```
For transparency, extract the coefficient using $`Z^2=Z_0^2`$ and $`A^2=\rho+\rho^2`$. Before simplification it is
```math
 \begin{aligned}
 &(l e_0+c_0)(Z_0^2+S_0^2)+(l+1)c_0(\rho+\rho^2)
       + e_0^2(B_*+Z_0)\\
 &\hspace{25mm} +(l+1)\kappa^2 e_0^2+(l S_0+\kappa^2)c_0^2 .
 \end{aligned}
```
The coefficient of $`B_*`$ is $`e_0`$. The remaining constant and $`l`$ coefficients, together with the residue check used above, are as follows, with $`w=\omega\bmod\varpi`$, $`w^2+w+1=0`$:
```math
 \begin{array}{c|c|c|c|c}
 \rho&\kappa&\kappa^2 e_0^2+S_0^2 e_0+S_0 c_0^2&\text{constant}&l\text{ coefficient}\\ \hline
 1&w&1&w^2&1\\
 1&w^2&1&w&1\\
 w&1&1&w^2&0\\
 w&w^2&1&1&0\\
 w^2&1&1&w&0\\
 w^2&w&1&1&0
 \end{array}
```
Summing (11), the first two terms telescope to zero. The sum of $`e_0B_*`$ is the sum over steps of $`l e_0`$ times the sum of **later** $`e_0`$'s. That latter sum equals $`S_0`$ at the current step by telescoping to residue $`1`$ at the end. Thus the last two terms cancel. Together with the residue calculation this gives $`E_{\rm end}/2\equiv0\bmod\varpi^2`$. But $`\nu(D_0Y_{\rm end})=D+1`$, again incompatible with $`F-2C`$ at the end. This proves the lemma. $`\square`$

### 5. From loops to a cubic character

Choose full lattices in each of the five rational label spaces (6), so that in lattice coordinates (7) has integral polynomial increments for both directions at every copy. This is possible successively. At level one take a lattice containing all $`e`$. At level two include the constants and all coefficients of the level-one lattice coordinates. At level three do the same with the preceding levels, including the quadratic terms in $`A`$. Each list is finite; enlarging a rational basis lattice by a fixed denominator suffices. We use boldface for integer lattice coordinates. Let $`c_1,\ldots,c_{2D}`$ be the real algebraic basis of $`\mathbf K^+`$ consisting of the chosen $`C`$ basis multiplied by $`b_3`$ and then the $`F`$ basis multiplied by $`b_3\lambda`$. Thus the angular cubic increment for an $`\mathsf S`$ edge is
```math
    b_3(C'-C+\lambda(F'-F))=
              \sum_{i=1}^{2D} c_i m_{j,i}(\mathbf A,\mathbf B,\mathbf J).
                                                                    \tag{12}
```
The first $`D`$ coordinates $`m_{j,i}`$ have at most quadratic growth in $`\mathbf A`$ and linear growth in $`\mathbf B`$, with no $`\mathbf J`$ dependence. The remaining $`D`$ are affine in $`\mathbf J,\mathbf A`$ and independent of $`\mathbf B`$. The $`\mathsf R`$ edges have zero increment. Use the analogous notation for inverse edges.

Fix $`M_0=2^m`$ sufficiently large that a label vector zero modulo $`M_0`$ in all five lattices has all valuations at least $`D+3`$. Consider states
```math
       (j\bmod Q,\mathbf A,\mathbf B,\mathbf J\bmod M_0)
```
with all three vectors taken modulo $`M_0`$. Keep the orbit of zero under the two steps and their inverses. All steps are permutations, and every copy occurs by $`\gcd(d,d')=1`$. Labels on a copy are **allowed** if their state occurs. The forward and inverse maps preserve the allowed labels bijectively, also before reduction. The top increments $`\mathbf m_j`$ are independent of both top inputs and are well defined modulo $`M_0`$ on states.

For paths returning to the zero state the top increments sum to a subgroup of $`(\mathbb Z/M_0)^{2D}`$, by concatenation and inversion. On that subgroup the word sign $`(-1)^{\rm length}`$ depends only on the sum: compare two paths by following one and then the other's inverse and apply the lemma. The sign is consequently a character. Extend it to a circle-valued character of the full finite group. Indeed for an additional generator $`v_0`$ take the least $`k>0`$ with $`k v_0`$ in the current subgroup, and choose any $`k`$-th root of the value there as the value at $`v_0`$; repeat. Write the extended character as
$`\mathbf m\mapsto\exp(2\pi i\ell\cdot\mathbf m/M_0)`$ for an integer vector $`\ell`$.

Assign to each allowed state a unit complex number $`\sigma`$ by taking the sign along any path from zero divided by this character of its total increment. This is independent of path by the loop property. In particular
```math
     \sigma_{j+d}(\mathbf A',\mathbf B',\mathbf J')
         \exp(2\pi i\ell\cdot\mathbf m_j/M_0)
          =-\sigma_j(\mathbf A,\mathbf B,\mathbf J),\qquad
     \sigma_{j+d'}=-\sigma_j                                           \tag{13}
```
where the second identity uses unchanged labels. Notice that $`3d/d'`$ is even. Hence copies $`j,j+3d`$ have identical allowed labels and weights at the same labels. We will use this fact **in addition** to the change of sign for a single letter.

### 6. Cubic returns and packets

Fix $`\varepsilon_0>0`$ arbitrarily small. For integral $`n\to\infty`$ set
```math
      L=n^{1/(20D+\varepsilon_0)},\qquad \delta=L^{-1},\qquad
      w_i=\begin{cases}3&i\le D,\\2&i>D.\end{cases}
```
Choose the ellipse in (3) with
```math
 \begin{gathered}
    \Lambda=n\tau^3,\qquad |\Lambda|\asymp L^{5D-3+\varepsilon_0/4},
         \qquad|\tau|\asymp L^{-5D-1-\varepsilon_0/4},\\
        \Lambda c_i=2\pi(\ell_i/M_0+k_i)+O(L^{-w_i}),
                           \qquad k_i\in\mathbb Z .               \tag{14}
 \end{gathered}
```
Here is the return argument in this dimension. Write $`\alpha_i=c_i/c_1`$ and take $`\Lambda=2\pi(q+\ell_1/M_0)/c_1`$ with $`q\in\mathbb Z`$. Set $`X=L^{5D-3+\varepsilon_0/4}`$. The lattice of
```math
      q/X,\qquad L^{w_i}(q\alpha_i-p_i')\quad(2\le i\le 2D)
```
with $`q,p_i'`$ integral has covering radius tending to zero. Indeed its dual has no bounded sequence of nonzero vectors: such a sequence would give integer vectors $`\mathbf z\ne0`$ with
```math
    |z_i|\le C L^{w_i}\quad (i>1),\qquad
          |z_1+\textstyle\sum_{i>1}\alpha_i z_i|\le C/X.
```
The linear form and the coordinate forms $`z_i`$, $`i>1`$, have product $`O(L^{-\varepsilon_0/4})`$ since $`\sum_{i>1}w_i=5D-3`$. The height of the input is $`O(L^3)`$, and a bounded subsequence is impossible by rational independence. Apply [Schmidt's Subspace Theorem, Evertse Theorem 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3) to these independent algebraic forms. Inside a fixed proper rational subspace containing a subsequence, keep the same linear form and complete by a subset of the coordinate forms, in an integral basis of the subspace lattice. The product bound still holds since the omitted weights are positive, and the retained form never vanishes on a nonzero rational vector. Iterating reaches dimension one, where the small linear form is impossible. This proves dual divergence. For a direct covering argument, periodize a smooth nonnegative bump of any small fixed radius and positive integral on this lattice. In its Fourier series relative to its mean, the nonconstant terms have absolute sum $`o(1)`$ by rapid decay and packing with the diverging shortest dual length. Thus all translates of the bump meet the lattice. Target the first coordinate at $`1`$ or $`-1`$ to obtain the required sign of $`\tau`$, and the others at $`L^{w_i}(\ell_i-\ell_1\alpha_i)/M_0`$. This proves (14).

Use packet width $`w=|\tau|^3 L^3`$, so $`w\asymp n^{-3/4}`$, $`nw\to\infty`$, $`n|\tau|^4 L^4\asymp1`$. The packet variables are
```math
 \begin{gathered}
     \mathbf a=(\mathbf A/L,\mathbf B/L^2,\mathbf J/L),
       \qquad x=x_j+\tau b_1 A+\tau^2 b_2(B+\lambda J)+y,\qquad y=wz_0 .
                                                                    \tag{15}
 \end{gathered}
```
In any fixed bounded boxes of scaled coordinates, these patches are disjoint for large $`L`$. Indeed the first-order values for different $`\mathbf A`$ are separated by $`\gtrsim L^{-(D-1)}`$: divide by one fixed nonzero basis element to take the norm in $`\mathbf k^+`$, clearing a fixed denominator. This dominates the second-order ambiguity after multiplication by $`|\tau|`$, since $`|\tau|L^{D+1}=o(1)`$. For fixed $`\mathbf A`$ the second-order values $`b_2(B+\lambda J)`$ are separated by $`\gtrsim L^{-2(2D-1)}`$ by their injectivity and the norm in $`\mathbf K^+`$, all conjugates being $`O(L^2)`$. Now $`w/(|\tau|^2 L^{-2(2D-1)})=|\tau|L^{4D+1}=o(1)`$. The different copies are macroscopically separated. In fixed boxes about zero the number of allowed packets is comparable to $`L^{4D}`$ by the fixed nonempty residue restrictions.

With fixed smooth real compactly supported cutoffs $`a_0,b_0`$, positive near zero, set
```math
       G(x)=\sigma_j e^{iny} a_0(\mathbf a)b_0(z_0)
```
on allowed patches in fixed bounded boxes containing the cutoff supports, zero elsewhere. Put $`\mathcal V=L^{4D}w`$. By construction
```math
   \|G\|_2^2\asymp\mathcal V,\qquad
   \|\partial_x^k G\|_\infty=O_k(n^k),\qquad G\circ\mathsf R=-G .
```
Write $`P_{\mathsf S},P_{\mathsf R}`$ for averaging over the respective full cycles. We claim
```math
 \begin{gathered}
       \|\partial_x^k(G+G\circ\mathsf S)\|_\infty+
          \|\partial_x^k P_{\mathsf S}G\|_\infty=O_k(n^k\delta),\\
                           \|P_{\mathsf R}P_{\mathsf S}G\|_\infty
                                               =O(\delta^2).       \tag{16}
 \end{gathered}
```

To see this, the new patch at $`j+d`$ and the lower labels from (7) give
```math
       y'=y+\tau^3\sum_i c_i m_{j,i}+E_j,\qquad
                    E_j=O(|\tau|^4 L^3) .                        \tag{17}
```
The bound holds smoothly in scaled coordinates in each fixed derivative norm after extending the polynomial labels to real inputs. Indeed substitute (15) into the expansion of $`\mathsf S`$ as a rotation plus terms starting at order $`\tau`$; terms omitted from (7) cost at most $`O(|\tau|^4 L^3+|\tau|w)`$ since the first and second displacements have coefficients $`O(L),O(L^2)`$. On these boxes $`\mathbf a'-\mathbf a=O(\delta)`$ by (7). By (12), $`m_{j,i}=O(L^{w_i-1})`$. The shifts
```math
      Z_j=(y'-y)/w,\qquad
      \Psi_j=n E_j+\sum_i(\Lambda c_i-2\pi(\ell_i/M_0+k_i))m_{j,i}
```
are both $`O(\delta)`$ with all fixed scaled derivatives by (14), (17). Subtraction of the multiples of $`2\pi`$ on the integer coordinates before extending them to real inputs is essential here.

Thus, on actual labels with the carrier $`\sigma_j e^{iny}`$ factored out, composition by $`\mathsf S`$ sends a smooth patch amplitude to
```math
                 -e^{i\Psi_j}B_{j+d}(\mathbf a',z_0+Z_j)
```
by (13). For any fixed number of iterations the shifted supports and their inverse images remain inside a fixed enlargement: use the inverse triangular formulas and (17) at $`y=0`$ with the uniform positive derivative bound for $`\mathsf S`$. We may use zero amplitudes beyond the original supports. The initial amplitude is independent of $`j`$, so $`G+G\circ\mathsf S`$ has amplitude $`O(\delta)`$ in all fixed scaled norms. Summing the even cycle with alternating signs gives
$`P_{\mathsf S}G=\sigma_j e^{iny}B_j(\mathbf a,z_0)`$ with $`B_j=O(\delta)`$ in the same norms. This proves the first line of (16) since $`w^{-1}=o(n)`$.

Finally $`P_{\mathsf S}G`$ is exactly invariant under $`\mathsf S^3`$. Three applications of the amplitude rule give
```math
                     B_j(\mathbf a,z_0)+B_{j+3d}(\mathbf a,z_0)
                                            =O(\delta^2)
```
on allowed labels: removing the $`O(\delta)`$ phase and argument changes now costs a second factor $`\delta`$ by the bounds on $`B_j`$ and its derivatives. The two copies have the same weights at unchanged labels by (13), and $`\mathsf R^{3d/d'}`$ identifies them. Averaging this comparison over $`\mathsf R`$ proves the last assertion of (16).

### 7. Genuine maximal perimeters

Return to normal angle with
```math
      f_0(\theta)=H(\theta)^{-1}\Re((I-P_{\mathsf S})G)(x_2(\theta)).
```
Let $`M_i`$ be the measured step in normal angle, so in $`x`$ the two steps are $`\mathsf S^{p_1},\mathsf R^{p_2}`$. Write $`U_i`$ for composition by $`M_i`$. As in [D, (28), (30)] define
```math
 \begin{aligned}
     \mathcal L_i z&=2t_i\sum_{j=0}^{q_i-1}(Hz)\circ M_i^j,\\
     \mathcal A_i z&=t_i(I+U_i)(H z')+
          \sqrt{1-\beta^2 t_i^2}\,(I-U_i)(Q_{\gamma_i}z).
 \end{aligned}
```
For smooth $`H+z`$ of positive curvature radius with $`\|z\|_{C^2}`$ and $`\eta`$ sufficiently small, the full maximization, not just the first variation, satisfies
```math
   L_{\rho_i}(H+z)-L_{\rho_i}(H)\le
     \max_\theta\left(\mathcal L_i z(\theta)+
              C\sum_{j=0}^{q_i-1}|(\mathcal A_i z)(M_i^j\theta)|^2\right).
                                                                    \tag{18}
```
This is the uniform transverse Hessian bound proved there for fixed marks near a circle. We have
```math
      \mathcal L_1 f_0=0,\quad \|\mathcal L_2 f_0\|_\infty=O(\delta^2),
       \quad\|\mathcal A_i f_0\|_\infty=O(n\delta),\qquad
              \|f_0\|_{C^k}=O_k(n^k).                             \tag{19}
```
The first two claims follow by the two projections in (16), since the numerators are coprime to their denominators. Both are odd, so the approximate alternating relations and their derivative estimates hold for the measured powers. In differentiating them the changes to $`\theta`$ and the difference between $`Hf_0'`$ and $`(Hf_0)'`$ cost at most $`O(n\eta+1)`$ since $`M_i'=1+O(\eta)`$; this gives (19).

Take a smooth $`0\le P\le1`$ equal to one on the support of $`f_0`$ with support of length $`O(\mathcal V)`$ and derivatives $`O_k(w^{-k})`$ by enlarged patch cutoffs. Set
```math
      h=H+z,\qquad z=\varepsilon(f_0-C_0\delta^2 P),
                     \qquad \varepsilon=c_0 n^{-2}.
```
For $`C_0`$ fixed sufficiently large, then $`c_0>0`$ sufficiently small, $`h''+h>0`$ and (18) applies. If the orbit meets the support of $`f_0`$, the linear term is at most $`-\varepsilon\delta^2`$ by (19) and uniform positivity of $`2t_i H`$. The quadratic cost is $`O_{C_0}(\varepsilon^2 n^2\delta^2)`$ and is absorbed. Otherwise only the negative cutoff contributes. By $`|P'|^2\le 2\|P''\|_\infty P`$ its quadratic cost is at most $`C C_0^2\varepsilon^2\delta^4 w^{-2}\sum_j P(M_i^j\theta)`$, absorbed again by its negative linear term. Neither maximum increases. Averaging $`\mathcal L_i z`$ in the $`x_i`$ phase gives $`q_i`$ times the subtracted width term for $`z`$ in §1. This average is $`O(\varepsilon\delta^2\mathcal V)`$ by (19) and the support measure. By nonnegativity of the deficits and their vanishing on the reference ellipse,
```math
                    0\le\delta_i(h)\le C\varepsilon\delta^2\mathcal V.
                                                                    \tag{20}
```

In contrast, for every $`0\le s\le1`$,
```math
        \inf_{E\ {\rm ellipse}}\|h-h_E\|_{H^s}
                    \ge c_s\varepsilon n^s\sqrt{\mathcal V}.
                                                                    \tag{21}
```
Indeed multiply by $`H`$ and pass to $`x=x_2`$, a uniformly bounded operation on these Sobolev spaces by interpolation. The envelope $`e^{-inx}G`$ has derivative of norm $`O(w^{-1}\sqrt{\mathcal V})=o(n\sqrt{\mathcal V})`$ in $`L^2`$. Truncating this envelope to frequencies $`|k|<n/3`$ leaves the original and conjugate carriers in disjoint bands, so $`\Re G`$ has $`L^2`$ norm $`\gtrsim\sqrt{\mathcal V}`$ on $`n/2\le |k|\le2n`$. The projection correction and negative cutoff, before the factor $`\varepsilon`$, cost only $`O(\delta\sqrt{\mathcal V})`$ there. In a sufficiently small fixed $`L^2`$ neighborhood of the circle, all ellipse supports after the transformation have uniformly superpolynomial decay on that band: first harmonics bound the center, the width mean bounds the major axis and compactness keeps the minor axis away from zero. This includes $`H`$ itself, and $`\varepsilon\sqrt{\mathcal V}`$ is only polynomially small. More distant ellipses cannot help since $`h\to1`$ in $`C^1`$. This proves (21).

The ratio of the left side of (2) to squared distance from all ellipses is therefore
```math
                      O\big((n^{1-s}/L)^2\big).
```
It tends to zero for $`1-1/(20D+\varepsilon_0)<s\le1`$. Higher orders follow by monotonicity, and $`\varepsilon_0`$ was arbitrarily small. Optimizing either fit can only lower its deficit, and the inradius to diameter ratio tends to $`1/2`$. This proves the theorem. $`\square`$
