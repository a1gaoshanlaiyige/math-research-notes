# An odd prime changes the sharp polygon stability exponent
## From signed clock words to magnetic wave packets near a circle

*Research draft. Not externally refereed or formally verified. The prerequisite is [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]), including its geometric input and notation. We also use [Every distinct pair of elliptic billiard clocks expands and acts minimally](every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) ([M]) and [Two polygon deficits characterize ellipses](two-polygon-deficits-characterize-ellipses.md) ([T]) as in [D]. No priority claim is made.*

> **导读**　固定一个四边形，再配一个分母为 $`Q`$ 的星形多边形。若 $`8\mid Q`$，观察两种最大周长各自超过方向宽度预测值多少，能统一控制形状误差到哪一阶？
>
> 当 $`Q`$ 是二的幂时，前文给出 $`1-4/Q`$。本篇处理有奇因子的情形：答案不是沿用该式，而是 $`1-1/(3\varphi(Q/2))`$，其中 $`\varphi`$ 是欧拉函数。例如 $`Q=24`$ 得 $`11/12`$ 阶，反而高于 $`Q=32`$ 的 $`7/8`$ 阶。原因是奇数次转动能让位移的一阶项相消，却留下一个由有向面积控制的二阶相位。
>
> 反例在越来越圆的椭圆上放置越来越密的波包。绕格子走回原处时，传播相位恰好抵掉了本来不相容的正负号。这种构造只用来检验几何估计的锐度，最后计算的仍是真实凸体的最大周长，并不声称两个周长数字能单独刻画椭圆。

### 1. The sharp order for a square paired with any reduced mark

For a compact plane convex body with interior let $`h`$ be its support function in normal angle $`\theta`$, $`D_B`$ its diameter. For a reduced mark $`\rho=p/q\in(0,1/2)`$ let $`L_\rho(h)`$ be the maximal perimeter of an inscribed $`q`$-gon with winding $`p`$, as in [D, §1]. In each fit choose an axis ratio $`0<b\le1`$ and direction $`\psi`$; take the Jacobi parameter $`m`$, and the remaining data, as follows:
```math
 \begin{gathered}
 K=K(m),\quad b=\operatorname{dn}((1-2\rho)K\mid m),\quad
 t=\operatorname{sn}(2\rho K\mid m),\quad \gamma=mt^2,\quad \eta=1-b^2,\\
 H=\sqrt{1-\eta\sin^2(\theta-\psi)},\qquad
 Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
 B_\rho(h)=\frac t{2K}\int_0^{2\pi} h(\theta)/Q_\gamma(\theta)\,d\theta,\qquad
 \delta_\rho=L_\rho(h)/q-B_\rho(h),\qquad
 \delta_\rho^*=\inf_{b,\psi}\delta_\rho,\\
 r=h-P_1 h-\langle h\rangle H/\langle H\rangle .                   \tag{1}
 \end{gathered}
```
Here $`\langle\cdot\rangle`$ is circular mean and $`P_1`$ projects onto first harmonics. The comparison sees only widths, and the deficit is nonnegative. Use subscripts $`i=1,2`$ for the two marks and associated data. Assume
```math
 \begin{gathered}
   4\mid q_i,\quad v_2(q_1)<v_2(q_2),\qquad
   Q=\operatorname{lcm}(q_1,q_2),\quad r_*=Q/2,\quad
   r_*\ \text{has an odd prime factor},\\
   2D=\varphi(r_*),\qquad a=1/(6D),\qquad s=1-a .                  \tag{2}
 \end{gathered}
```
In particular $`4\mid r_*`$ and $`D\ge2`$. Unlike [D], in this paper $`Q`$ uses **both** denominators.

**Theorem A.** For fixed marks satisfying (2) and $`b_*>0`$, uniformly in independent fits $`b_i\ge b_*`$,
```math
       D_B(\delta_1+\delta_2)\ \ge\
                  c\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big),       \tag{3}
```
for some $`c>0`$, using Fourier Sobolev spaces on the circle. For bodies containing a disk of radius $`\kappa D_B`$ with fixed $`\kappa>0`$ the optimal fits exist and (3) holds for all such minimizing choices, with a constant depending only on the two marks and $`\kappa`$.

**Theorem B.** If $`q_1=4`$, the order in (3) is sharp. No larger order is possible, even using a common fit on the left and the distance to the entire ellipse family on the right, on smooth positively curved examples converging to the circle in $`C^1`$. In particular no larger order is possible for the optimized estimate (for any $`0<\kappa<1/2`$).

Theorems A and B with [D] and [T] settle the order question for a square paired with every **distinct** reduced mark. For an odd second denominator or one congruent to two modulo four the answer is one, and for one congruent to four modulo eight it is zero, by [T]. For a second denominator divisible by eight the answer is $`1-4/Q`$ if dyadic, by [D], and $`1-1/(3\varphi(Q/2))`$ otherwise, by this paper. We do not assert sharpness here for other first denominators. All statements concern estimates uniform **through the circle**.

The proof of Theorem A uses signed words in two near-rotation clocks. In [D] one approximates a complex displacement. Here a relation of odd length kills that first-order obstruction; we approximate a **real** second-order translation instead. In the examples of Theorem B this translation survives in the phase of a wave packet. It provides precisely the sign correction needed for a consistent family of many packets, rather than one packet at each angular position.

### 2. Clock reduction and a frequency test

We give the changes to [D, §§2–3] explicitly. Write $`\eta=\max\eta_i`$, and take the phases and steps
```math
 x_i'=\frac{\pi}{2K_i H_i Q_{\gamma_i}},\qquad
 x_i(\psi_i-\pi/2)=\psi_i-\pi/2,\qquad
 T_i=x_i^{-1}R_{2\pi\rho_i}x_i,\quad R_\alpha(x)=x+\alpha .
```
Bounds on smooth families of lifts mean bounds in each fixed finite derivative norm. Suppose (3) fails along a sequence. Normalize the mean to one and first harmonics to zero. Put $`d^2=\sum_i\|r_i\|_{H^s}^2>0`$. By [D, (4)–(11)] we may assume
```math
 \begin{gathered}
   \eta\longrightarrow0,\qquad d=O(\eta^{1+a}),\quad
       |\eta_1e^{-2i\psi_1}-\eta_2e^{-2i\psi_2}|=o(d),\\
   v=H_1 r_1'/d,\qquad \|v\|_{H^{-a}}\asymp1,\qquad
                \|(I+U_{T_i})v\|_2=o(1),\qquad U_Y v=v\circ Y .     \tag{4}
 \end{gathered}
```
Indeed those arguments work for every fixed $`0<a\le1/2`$: away from the circle [M, Theorem A] dominates $`H^{1-a}`$, and the heat-kernel tail in [D, (11)] sums $`\sum_{M\ge N}(M/N)M^{-2-2a}`$ over dyadic scales with no arithmetic restriction on $`a`$. In particular $`v`$ is in $`L^2`$, possibly unbounded there along the sequence.

Use the coordinate $`x=x_2`$, put $`u=v\circ x_2^{-1}`$, $`R=R_{2\pi/q_2}`$ and $`S=x_2 x_1^{-1}R_{2\pi/q_1}x_1 x_2^{-1}`$. We compose maps from right to left. Both primitive shifts correspond to odd powers of the steps. With $`g=\gcd(q_1,q_2)`$ put
```math
 W=R^{-q_2/g} S^{q_1/g},\qquad
 E_Y=(I+U_Y)u\quad(Y=R,S,W).
```
Then
```math
 \begin{gathered}
  \|u\|_{H^{-a}}\asymp1,\qquad \sum_{Y=R,S,W}\|E_Y\|_2=o(1),\\
  W=\mathrm{id}+\eta V+O(\eta^2),\qquad
             V(x)=\Re(c e^{2ix}),\qquad 0<c_*\le |c|\le C_* .       \tag{5}
 \end{gathered}
```
This is [D, (12)]: $`q_2/g`$ is even, $`q_1/g`$ odd. The phase difference starts with the difference of the terms $`\eta_i(\tan^2(\pi\rho_i)-1)\sin 2(\theta-\psi_i)/8`$. The anisotropies agree to $`o(\eta)`$ by (4), the tangent squares differ and the difference field is then subtracted at a shift of $`2\pi/g`$ with $`g\ge4`$. Thus $`c`$ may vary but does not vanish asymptotically. The proof of [D, (13)] uses only the quadrature shift $`R^{q_2/8}`$ and (5), giving
```math
 \left\|u/\log(\mathrm e+\langle D_x\rangle)\right\|_2
        \le C\eta^{-1}(\|E_R\|_2+\|E_W\|_2),\qquad
 \|{\bf1}_{|D_x|\ge\eta^{-(6D+1)}}u\|_{H^{-a}}=o(1).               \tag{6}
```
In this notation $`\langle D_x\rangle`$ has multiplier $`\sqrt{1+n^2}`$ and $`|D_x|`$ multiplier $`|n|`$.

Sign each letter $`R,S,W`$ and its inverse negatively. A spelling has sign the product. At a dyadic frequency $`N`$ write
```math
         h_N=1/N,\qquad L=N^a,\qquad N\le\eta^{-(6D+1)} .
```
We need the following test, with maps considered in lifts near the identity.

**Word test.** For every sufficiently small fixed $`\epsilon>0`$, as $`N\to\infty`$ and $`\eta\to0`$ in this range, construct either

1. a negative word $`F`$ with $`\|F-\mathrm{id}\|_\infty\le\epsilon h_N`$, or
2. a positive word $`F`$ with
```math
       F(x)=x+A V_*(x)+O_\infty(\epsilon A),\qquad
                   c_\epsilon h_N\le A\le \epsilon h_N,            \tag{7}
```
   where $`V_*`$ is $`1`$ or $`\cos(2x+\nu)`$ for some angle $`\nu`$. Here the error is at most $`\epsilon A`$ in sup norm. In the harmonic case use also the conjugate by $`R^{q_2/8}`$, which gives quadrature.

In each case require word length $`O_\epsilon(L)`$, with length times $`\eta`$ tending to zero. It follows that the derivatives of positive order of all contiguous subwords and their inverses are uniformly bounded and the first derivatives tend to one, by the chain rule since $`R`$ is a rotation and $`S,W`$ are smoothly $`O(\eta)`$ from rotations.

**Sufficiency.** Let $`P_N`$ restrict absolute frequencies to $`[N,2N)`$, $`P_N^+`$ to $`[N/2,3N]`$, $`P_N^{++}`$ to $`[N/8,8N]`$. For $`z=P_N^{++}u`$, telescoping and [D, (15)–(16)] give for each such word of sign $`\sigma`$
```math
 \|P_N^+(U_F z-\sigma z)\|_2
 \le C_\epsilon L\sum_Y(\|P_N^{++}E_Y\|_2+O_{k,\epsilon}(N^{-k})\|E_Y\|_2)
                   +O_{k,\epsilon}(N^{-k})\|u\|_{H^{-a}}.           \tag{8}
```
Here $`k`$ is arbitrary. For clarity, for input outside the larger band and output in the smaller, the Fourier phase $`mY(x)-nx`$ for any subword $`Y`$ has derivative bounded away from zero by a fixed multiple of $`|m|+|n|`$, by the derivative bounds. This gives the off-band estimates by integration by parts, including replacement of $`u`$ by $`z`$ at the whole word.

In the negative case compare the left side with $`2\|P_N^+z\|_2`$ at cost $`C\epsilon\|z\|_2`$ by the fundamental theorem of calculus. In the positive case Taylor expansion gives
```math
 \|U_F z-z-A V_*z'\|_2\le C(\epsilon AN+(AN)^2)\|z\|_2.
```
Indeed the linear interpolation of $`F`$ with the identity has uniformly bounded inverse derivative, and $`\|z^{(j)}\|_2\le(8N)^j\|z\|_2`$. For a constant $`V_*`$ the projected linear term controls $`AN\|P_Nu\|_2`$. For quadrature the squared output norms of $`P_N^+(\cos(2x+\nu)z')`$ and $`P_N^+(\sin(2x+\nu)z')`$ sum to half the sum with the two exponential factors instead, hence dominate $`N^2\|P_Nu\|_2^2`$ for $`N\ge4`$. No localization in position is needed.

Divide (8) by $`L`$ and, for a positive word, also by $`AN`$. The comparison errors after division are bounded by $`C\epsilon L^{-1}\|P_N^{++}u\|_2`$ with $`C`$ independent of $`\epsilon`$. Square and sum over dyadic frequencies above a fixed large $`N_0`$ up to the cutoff. The right side of (8) after division gives $`o(1)+O_\epsilon(N_0^{-2})`$ in the squared sum by (5), bounded overlap and $`AN\ge c_\epsilon`$ in (7). The comparison errors cost $`C\epsilon^2\|u\|_{H^{-a}}^2`$. Each fixed Fourier mode vanishes in the limit by (5) and $`W\to\mathrm{id}`$ on smooth adjoint tests. Together with (6), sending $`N_0\to\infty`$ and then $`\epsilon\to0`$ contradicts (5). This proves sufficiency. The optimized assertion will follow as in [D] from [T, §6].

### 3. The area lattice and the word construction

Set $`\zeta=e^{2\pi i/r_*}`$ and $`\theta_l=2\pi l/r_*`$. We will use the full cyclotomic lattice $`\mathcal O=\mathbb Z[\zeta]`$ and the real lattice
```math
  \mathcal S=\sum_{l=0}^{r_*-1}\mathbb Z\sin\theta_l
              =\Im\mathcal O\ \subset\ K^+=\mathbb Q(\zeta+\zeta^{-1}).
```
Indeed $`i\in\mathcal O`$ since $`4\mid r_*`$, and $`\mathcal S`$ also consists of the real parts of $`\mathcal O`$. It spans $`K^+`$ over $`\mathbb Q`$ (use the powers of $`\zeta`$ and take real parts), and $`2\mathcal S`$ consists of algebraic integers. With one complex embedding per conjugate pair, $`\mathcal O`$ has rank $`2D`$ in $`\mathbb C^D`$ as in [D, §4]; the real subfield has degree $`D`$ by the quadratic equation of $`\zeta`$ over it. In the $`D`$ real embeddings $`\mathcal S`$ and its trace-dual
```math
   \mathcal S^\vee=\{y\in K^+:\operatorname{Tr}_{K^+/\mathbb Q}(y\mathcal S)
                                      \subset\mathbb Z\}
```
are full lattices. To see this, choose a rational basis in the finite generating list for $`\mathcal S`$. The remaining generators have bounded denominators in this basis, and the matrix of embeddings is invertible because its Gram form is the trace of the square, positive definite on the rational space. The dual basis is again in the field, by inversion of the rational trace matrix. Thus $`\mathcal S^\vee`$ too has a fixed denominator clearing it into algebraic integers.

For either real lattice the product of the absolute coordinates of any nonzero point is bounded below by a positive constant, by the norm. After any positive coordinate scaling of product one the shortest vector is bounded below and covolume fixed, hence covering radius uniformly bounded. For example, disjoint balls of fixed small radius spaced along a minimizing geodesic in the flat quotient torus bound its length by the volume. This also applies to any translate of twice the lattice. We record two consequences:
* For $`B\ge1`$, every target of magnitude at most $`C B^{1-D}`$ can be approximated within $`\tau B^{1-D}`$ by $`\sum_l m_l\sin\theta_l`$, where $`m_l\in\mathbb Z`$ have size $`O_{C,\tau}(B)`$, for any fixed $`\tau>0`$. Use scales $`(B'^{D-1},B'^{-1},\ldots,B'^{-1})`$ with $`B'`$ a sufficiently large constant multiple of $`B`$, targeting the stated value in the first unscaled coordinate and zero elsewhere. The inverse embedding matrix gives the coefficient bound in a fixed lattice basis, hence the same bound in the given generators.
* Given any homomorphism $`\ell_0:\mathcal S\to\mathbb Z/2`$ and $`L\ge1`$, there are an integer-valued additive lift $`\ell`$ of $`\ell_0`$ and a number $`\Lambda>0`$ with
```math
         \Lambda\asymp L^{2D-2},\qquad
         |\Lambda\sin\theta_l-\pi\ell(\sin\theta_l)|\le C L^{-2}
                                                  \quad\text{for all }l. \tag{9}
```
  The lifts are represented by traces against a coset of $`2\mathcal S^\vee`$. Scale by $`(L^{-2D+2},L^2,\ldots,L^2)`$ and approximate a sufficiently large fixed positive number in the first scaled coordinate and zero elsewhere. Take $`\Lambda`$ to be $`\pi`$ times the first unscaled coordinate. The other embeddings contribute only $`O(L^{-2})`$ to each trace.

We now supply the test of §2. Choose a fixed word $`J`$ in $`S,R`$ that is $`O(\eta)`$ from $`R_{2\pi/Q}`$, possible by Bézout on $`Q/q_1,Q/q_2`$. Put
```math
     W_l=J^{-l}W J^l
       =\mathrm{id}+\eta V_l+O(\eta^2),\qquad
      V_l(x)=\Re(c\zeta^l e^{2ix}),\qquad 0\le l<r_* .
```
The conjugation translates the leading field, since $`J`$ is smoothly close to its limiting rotation. Each $`W_l`$ is negative. In particular $`W_0=W`$.

For $`j\ge2`$ fixed use the nested commutator of powers of $`W_0`$ with a single power of $`W_l`$ in the innermost slot. Take the powers $`k_1,\ldots,k_j`$ respectively, counted from outside in. If the powers have size at most $`K_0\ge1`$ with $`K_0\eta\to0`$, the displacement is
```math
   C_j\eta^j k_1\cdots k_j\sin\theta_l\, V_*(x)
                        +O((K_0\eta)^{j+1}),\qquad C_j\asymp1,     \tag{10}
```
where $`V_*`$ is one for even $`j`$ and a unit second harmonic for odd $`j`$, independent of $`l`$; use inverses to fix the overall convention. Indeed powers have first displacement $`k\eta V_l`$ with smooth error $`O((K_0\eta)^2)`$ by iteration. The first bracket is constant, up to sign $`2|c|^2\sin\theta_l`$, and further brackets with $`V_0`$ alternate between the derivative harmonic and a constant, with nonzero factors bounded above and below. The expansion follows inductively from the mixed Taylor expansion for the commutator of two near-identity maps: its displacement is the bracket up to an error bounded by the product of the displacement sizes times their sum, in each fixed derivative norm using sufficiently many extra derivatives. This is also the calculation after [D, (20)]. Importantly the $`O(\eta^2)`$ errors in $`W_l`$ do not have to be projective vector fields.

We can replace $`k_1\cdots k_j\sin\theta_l`$ in (10) by any $`\sum m_l\sin\theta_l`$ with $`|m_l|\le C B`$, $`B\ge1`$, at length $`O_C(B^{1/j})`$ and total error
```math
                         O_C((B^{1/j}\eta)^{j+1}).                 \tag{11}
```
Indeed the integer weights are sums of at most $`j`$ products of $`j`$ integers of size $`O_C(B^{1/j})`$, by expansion in an integer base just larger than $`(CB)^{1/j}`$, padding with ones. Only boundedly many commutators are multiplied, so the additional error in adding their displacements is of degree at least $`2j\ge j+1`$. Every commutator has positive sign.

Hereafter put $`h_0=h_N=L^{-6D}`$. We give the ranges in order, fixing the small constants successively. In (7) we can target an amplitude, for example, $`\epsilon h_0/4`$ within a factor of two. Errors relative to the leading amplitude can be made smaller than $`\epsilon`$; the amplitude itself need not match a prescribed value exactly.

* **$`\eta\le c_0 h_0^{1/2}`$.** Take any odd prime $`p\mid r_*`$ and multiply $`W_{j r_*/p}`$ for $`0\le j<p`$. The displacement is $`O(\eta^2)`$ because the first-order vectors sum to zero. This is a negative word and suffices for $`c_0`$ small.
* **$`c_0 h_0^{1/2}\le\eta\le c_1 h_0^{1/3}/L`$.** Use $`j=2`$ and
```math
           B=\max\{1,(\eta^2/h_0)^{1/(D-1)}\}\le L^2 .
```
  The bound follows from $`h_0^{-1/3}=L^{2D}`$ and $`c_1\le1`$. Since $`h_0/\eta^2\asymp_{c_0} B^{1-D}`$, approximate $`\epsilon h_0/(4C_2\eta^2)`$ to a small fixed relative tolerance by §3's first lattice assertion. The leading term is a translation at the desired scale, and (11) costs at most $`C_{\epsilon,c_0}(L\eta)^3\le C_{\epsilon,c_0} c_1^3 h_0`$. Choose $`c_1`$ small. The length is $`O_\epsilon(L)`$ with length times $`\eta`$ tending to zero.
* **$`c_1 h_0^{1/3}/L\le\eta\le c_2 h_0^{1/3}`$.** Use $`j=3`$, $`l=r_*/4`$ and three equal positive powers rounding $`(\epsilon h_0/(4C_3))^{1/3}/\eta`$ to the nearest integer. Choose $`c_2`$ small enough to keep the amplitude within the required factor. These powers are $`O_\epsilon(L)`$, with error $`O_\epsilon(h_0^{4/3})`$.
* **$`\eta\ge c_2 h_0^{1/3}`$.** If $`\eta^3<h_0`$, use $`j=3`$ and boundedly many letters as in (10)–(11), with $`B=1`$ and the first lattice assertion; the required coefficient lies between two fixed positive constants. Otherwise take the largest $`j\ge3`$ with $`\eta^j\ge h_0`$. By the cutoff $`j\le6D+1`$. Write $`b_0=\eta^j/h_0\ge1`$.

  If $`b_0\le\eta^{-(D-1)/(D+1/2)}`$, take $`B=b_0^{1/(D-1)}\le\eta^{-1/(D+1/2)}`$, and approximate $`\epsilon h_0/(4 C_j\eta^j)`$ as before since $`h_0/\eta^j=B^{1-D}`$. The cost and relative error satisfy
```math
      B^{1/j}\le\eta^{-1/(Dj)}\le L,\qquad
      \frac{(B^{1/j}\eta)^{j+1}}{h_0}
                 =\eta B^{D+1/j}
                 \le\eta^{(1/2-1/j)/(D+1/2)}\longrightarrow0.              \tag{12}
```
  The length inequality uses $`L=h_0^{-1/(6D)}\ge\eta^{-j/(6D)}`$ and $`j^2\ge6`$. In particular length times $`\eta`$ tends to zero.

  If $`b_0>\eta^{-(D-1)/(D+1/2)}`$, use degree $`j+1`$. Then $`1<h_0/\eta^{j+1}<\eta^{-3/(2D+1)}`$. For a sufficiently large ratio use equal rounded powers as for degree three, at most $`O_\epsilon(\eta^{-3/((2D+1)(j+1))})=O_\epsilon(L)`$ by $`j(j+1)\ge9`$, giving relative error $`O_\epsilon(h_0^{1/(j+1)})`$. For a bounded ratio take boundedly many letters using $`B=1`$ and the first lattice assertion. Again length times $`\eta`$ tends to zero.

These constructions meet (7) or the negative test in every case. By §2 this proves Theorem A. $`\square`$

### 4. A parity law for closed walks

From now on take $`q_1=4`$, so $`Q=q_2`$ and $`\rho_1=1/4`$. We prepare a family of signs on the additive group $`\mathcal O`$. They are indexed by **lattice** positions, not by points of the circle. The correction to an alternating sign on a step $`v=\zeta^l`$ will be a function of the signed area $`\Im(\alpha\bar v)`$ swept out from the current point $`\alpha`$.

For $`A\in\mathcal O`$ let $`\operatorname{ct} A`$ be its constant coefficient in the power basis $`1,\zeta,\ldots,\zeta^{2D-1}`$. Define
```math
       \ell_0(\Im A)=\operatorname{ct}(A-\bar A)\pmod2 .            \tag{13}
```
This is well-defined and additive because $`A-\bar A`$ depends only on $`\Im A`$. Choose any integer lift $`\ell`$ as in (9). There exist signs $`\sigma_\alpha\in\{\pm1\}`$ for all $`\alpha\in\mathcal O`$ with
```math
      \sigma_0=1,\qquad
      \sigma_{\alpha+v}=-(-1)^{\ell(\Im(\alpha\bar v))}\sigma_\alpha
                                       \quad(v=\zeta^l).            \tag{14}
```
To prove path independence, use any closed walk starting at zero with successive steps $`v_j`$, $`1\le j\le k`$, from these generators. The exponent of its total sign modulo two is
```math
        k+\ell(\Im A),\qquad
        A=\sum_{i<j}v_i\overline{v_j}.
```
But $`A+\bar A=|\sum v_i|^2-k=-k`$, hence $`A-\bar A\equiv-k`$ modulo $`2\mathcal O`$. By (13) the exponent is even. Negative steps are in the same set and the sign on the reverse edge is the same. The generators span the lattice, proving (14).

For example if $`Q=24`$, then $`r_*=12`$ and $`1+\zeta^4+\zeta^8=0`$. Three ordinary sign flips would be inconsistent. In the order $`1,\zeta^4,\zeta^8`$ the area in (14) totals $`-\sqrt3/2`$. Formula (13) assigns it odd parity, converting the accumulated sign back to $`+1`$.

### 5. The square clock and separated packets

Use a common ellipse $`H`$ for both fits, with major direction zero. Work in the second phase $`x`$, and keep $`R,S,W`$ as in §2. Write $`J_0=R^{Q/4}`$, translation by $`\pi/2`$, so $`S=J_0 W`$. The phases commute with the half-turn. Since $`S^2=J_0^2`$ exactly,
```math
    J_0^{-1}W J_0=W^{-1},\qquad
    W=\exp(\omega V_1)+O(\omega^3),\qquad
    V_\alpha(x)=\Re(c\,\alpha e^{2ix}),\quad |c|=1,\quad
                                   \omega\asymp\eta .              \tag{15}
```
Here and henceforth $`\exp`$ means the time-one flow, and $`V_\alpha`$ now uses a lattice point or complex number as subscript, not an angle index. To prove the approximation, write $`W=\mathrm{id}+\eta X+\eta^2 Z+O(\eta^3)`$. By [D, (4), (12)] the leading field $`X`$ is a nonzero second harmonic and $`Z`$ has modes $`0,\pm2,\pm4`$. The map equals the flow of $`\eta X+\eta^2(Z-X'X/2)`$ up to $`O(\eta^3)`$. Under the quarter-turn this field changes sign through second order by the first identity in (15): the coefficients of a field in this expansion are uniquely read off from the two displacement coefficients, and inversion negates the field. Thus the field has only modes $`\pm2`$ and can be written $`\omega V_1`$ with $`\omega>0`$. Its amplitude is smooth for small positive $`\eta`$, extends smoothly from the right at zero and has positive derivative there. In particular every sufficiently small positive $`\omega`$ can be prescribed.

Let $`n`$ tend to infinity through integers and write
```math
        L=n^{1/(6D)},\qquad w=L^{-4D},\qquad
        \Lambda=n\omega^2,\qquad
        \omega\asymp L^{-2D-1}.                                  \tag{16}
```
Choose $`\Lambda`$ and $`\ell`$ by (9), and then $`\omega`$ and the ellipse as in (15). The last comparison in (16) follows from (9). We will use the actual maps
```math
         W_l=R^{-l}W R^l=\exp(\omega V_{\zeta^l})+O(\omega^3)
                                      \qquad(0\le l<Q).             \tag{17}
```
In particular the conjugations in (17) are by exact rotations.

Use power basis coordinates $`[\alpha]\in\mathbb Z^{2D}`$ for a lattice point $`\alpha\in\mathcal O`$. Fix a small constant $`\lambda>0`$ independent of $`n`$, put $`M=\lambda L`$, and use points with $`|[\alpha]|_\infty\le 2M`$. All step vectors have bounded coordinates, so this region includes the neighbors of the cube of radius $`M`$ for large $`n`$. Let
```math
                     U_\alpha=\exp(\omega V_\alpha)
```
in §§5–6; this notation with **complex** subscript denotes a map, not a composition operator.

We may choose $`x_0`$ in a fixed closed subinterval of positive length in $`(0,2\pi/Q)`$, depending on $`n`$, so that all centers $`U_\alpha(x_0)`$ are separated by more than $`100w`$ and stay in the same open interval. Indeed for nonzero differences $`\beta`$ with $`|[\beta]|_\infty\le4M`$,
```math
              |\beta|\ge c_0 M^{1-D},\qquad
                  \sum_\beta|\beta|^{-1}\le C M^{2D-1}.             \tag{18}
```
For the first bound use the product lower bound on complex embeddings, since all other absolute values are $`O(M)`$. The differences themselves have mutual spacing $`\gtrsim M^{1-D}`$ by the same argument with $`8M`$. Packing their projections in dyadic planar annuli up to radius $`O(M)`$ proves the second bound (at radius $`R_0\gtrsim M^{1-D}`$ the count is $`O(R_0^2 M^{2D-2})`$). Therefore the points $`x`$ with
```math
           |\Re(c\,\beta e^{2ix})|<\kappa_0 M^{1-2D}
                         \quad\text{for at least one such }\beta
```
have total measure $`O(\kappa_0)`$ by summing the lengths near the zeros of each cosine. Fix $`\kappa_0`$ sufficiently small and choose $`x_0`$ outside this set. The first-order center separations are at least $`\omega\kappa_0 M^{1-2D}\gtrsim\kappa_0\lambda^{1-2D}w`$. The uniform center errors in this approximation are $`O(\omega^2 M^2)=O(\lambda^2 w)`$. Choose $`\lambda`$ sufficiently small after $`\kappa_0`$ to get the claimed spacing. The displacements are $`O(\omega M)=o(1)`$.

Take fixed real smooth nonzero cutoffs $`\chi`$ supported inside $`(-1,1)`$ and $`A`$ supported inside $`(-1,1)^{2D}`$. Define
```math
 \begin{aligned}
 p_\alpha(x)&=\exp(i n U_\alpha^{-1}(x))\,
                     \chi\big((U_\alpha^{-1}(x)-x_0)/w\big),\\
 G(x)&=\sum_\alpha \sigma_\alpha A([\alpha]/M)\,p_\alpha(x),\\
 F(x)&=\sum_{l=0}^{Q-1}(-1)^l G(x-2\pi l/Q).
 \end{aligned}                                                     \tag{19}
```
The first formula uses the local lift near the chosen interval and periodic extension of the packet by zero off this patch. Since each $`U_\alpha`$ is smoothly $`O(\omega M)`$ from the identity, the packets are disjoint, and remain disjoint after fixed enlargements up to ten times their widths. In particular
```math
 \begin{gathered}
  F\circ R=-F,\qquad F\circ J_0=F,\qquad
       \|F^{(k)}\|_\infty=O_k(n^k),\qquad
       \|F\|_2^2\asymp \mathcal V,\quad
       \mathcal V=M^{2D}w\asymp L^{-2D}.                           \tag{20}
 \end{gathered}
```
The second identity uses $`Q/4`$ even. For the mass estimate, each packet has squared norm comparable to $`w`$, and a positive fraction of the $`O(M^{2D})`$ indices have $`|A|`$ bounded below. All derivative bounds use $`w^{-1}\le n`$.

### 6. The magnetic cancellation, including its second difference

Uniformly in $`l`$, we prove
```math
 \begin{aligned}
     \|G+G\circ W_l\|_\infty
          +n^{-1}\|(G+G\circ W_l)'\|_\infty&\le C L^{-1},\\
     \|2G+G\circ W_l+G\circ W_l^{-1}\|_\infty&\le C L^{-2}.          \tag{21}
 \end{aligned}
```
The second estimate, not just the first, will be needed to control the maximum over starting positions.

Write $`v=\zeta^l`$. At $`x=U_\alpha(y)`$ introduce a real interpolation parameter $`-1\le h_1\le1`$ and put
```math
     g_{h_1}=U_{\alpha+h_1v}^{-1}
                       \exp(h_1\omega V_v) U_\alpha.
```
In the definition of $`U_{\alpha+h_1v}`$ the field is meaningful even off the lattice. Smoothly in $`y`$ we have
```math
 \begin{gathered}
   g_{h_1}(y)=y+h_1\omega^2\Im(\alpha\bar v)+E(h_1,y),\\
   E(0,y)=0,\quad \partial_{h_1} E=O(\omega^3 L^2),\qquad
                \partial_{h_1}^2 E=O(\omega^3 L).                   \tag{22}
 \end{gathered}
```
Indeed the quadratic term in the three-flow product is
$`h_1\omega^2(V_v' V_\alpha-V_\alpha' V_v)/2=h_1\omega^2\Im(\alpha\bar v)`$, a constant. The flow product is smooth in the two bounded parameters $`\omega L,h_1/L`$, with fields indexed by $`\alpha/L,v`$ bounded. Its Taylor expansion through degree two in $`\omega L`$ has remainder $`O((\omega L)^3)`$ also with two derivatives in $`h_1/L`$, giving (22).

Here is the scale accounting. Since $`\Im(\alpha\bar v)`$ is a sum of $`O(L)`$ signed generators of $`\mathcal S`$, (9) gives
```math
     |\Lambda\Im(\alpha\bar v)-\pi\ell(\Im(\alpha\bar v))|
                                      \le C L^{-1}.                 \tag{23}
```
From (16) we have $`n\omega^3 L^2=O(L^{-1})`$, $`n\omega^3 L=O(L^{-2})`$ and $`\omega^2 L/w=O(L^{-1})`$. Thus for
```math
  \Phi(h_1,y)= n(g_{h_1}(y)-y)-h_1\pi\ell(\Im(\alpha\bar v)),
       \qquad Z(h_1,y)=(g_{h_1}(y)-x_0)/w
```
the first derivatives in $`h_1`$ are $`O(L^{-1})`$ and the second $`O(L^{-2})`$. For $`Z`$ the second derivative uses $`\omega^3 L/w=O(L^{-2D-2})`$. The same bounds on those derivatives hold after differentiation in $`y`$ by (22). Also $`\partial_y\Phi=O(L^{-1})`$ and $`\partial_y Z=O(w^{-1})`$.

Define the moving amplitude
```math
      A_\alpha(h_1,y)=
          A\big(([\alpha]+h_1[v])/M\big)
                        e^{i\Phi(h_1,y)}\chi\big(Z(h_1,y)\big).
```
Its first and second $`h_1`$ derivatives cost respectively $`O(L^{-1})`$ and $`O(L^{-2})`$. The mixed $`\partial_y\partial_{h_1}`$ derivative is $`O(w^{-1}L^{-1})`$. At zero this gives the unsigned amplitude of the central packet after factoring out $`e^{iny}`$. At $`h_1=\pm1`$, by (14) the signed neighboring packet evaluated after the corresponding ideal step equals
```math
                       -\sigma_\alpha e^{iny}A_\alpha(\pm1,y).
```
This is the phase compensation: the parity factor in the sign equals the exponential of the subtracted integer multiple of $`\pi`$, for both choices of direction. The actual step $`W_l^{\pm1}`$ instead of the ideal flow changes a neighboring packet by $`O(n\omega^3)=O(L^{-3})`$ and its derivative by $`O(n^2\omega^3)`$, by (17) and the first two derivative bounds.

These comparisons apply to the entire sum. In fact (22) shows that an ideal or actual step from the patch $`|y-x_0|\le 3w`$ lands in the enlarged patch of $`\alpha\pm v`$, with rescaled coordinate change $`O(L^{-1})`$. Conversely the inverse step on any active neighboring packet lands within $`2w`$ in the preceding coordinate. We include all neighboring indices even if their cutoff vanishes. By the separation of §5 there is no interference from a different patch at the same point, and outside these patches all terms vanish. The first difference of $`A_\alpha`$ proves the first estimate of (21), including the derivative by $`w^{-1}\le n`$. Its symmetric second difference proves the second estimate.

Translating to the $`Q`$ copies in (19) and using (17) shows that (21) holds also with $`F,W`$ in place of $`G,W_l`$. The support of each expression lies in enlarged copies of the same packets, of measure $`O(\mathcal V)`$. Set
```math
       P_R F=\frac1Q\sum_{l=0}^{Q-1}F\circ R^l,\qquad
       P_S F=\frac14\sum_{l=0}^3 F\circ S^l .
```
Since $`F`$ is half-turn invariant and $`F\circ J_0=F`$,
```math
   P_S F=(F+F\circ W)/2,\qquad
     P_R P_S F=\tfrac14P_R(2F+F\circ W+F\circ W^{-1}).              \tag{24}
```
For the second identity use $`W J_0=J_0 W^{-1}`$ and average over the rotation group. Equations (21), (24) imply
```math
   \|P_S F\|_\infty+n^{-1}\|(P_S F)'\|_\infty=O(L^{-1}),
         \qquad \|P_RP_S F\|_\infty=O(L^{-2}).                      \tag{25}
```
The last estimate is what lets us impose one zero orbit sum while losing only second order on the other.

### 7. Genuine convex bodies and their maximal perimeters

In the original coordinate put
```math
       f(\theta)=H(\theta)^{-1}\Re\big((I-P_S)F\big)(x_2(\theta)),
                                  \qquad \delta=L^{-1}.
```
Write $`\mathcal L_i,\mathcal A_i`$ for [D, (28)], explicitly
```math
  \mathcal L_i z=2t_i\sum_{j=0}^{q_i-1}(Hz)\circ T_i^j,\qquad
  \mathcal A_i z=t_i(I+U_{T_i})(Hz')
                 +\sqrt{1-b^2t_i^2}\,(I-U_{T_i})(Q_{\gamma_i}z).
```
Then
```math
     \mathcal L_1 f=0,\qquad \|\mathcal L_2 f\|_\infty=O(\delta^2),
      \quad \|\mathcal A_i f\|_\infty=O(n\delta),\qquad
                         \|f\|_{C^k}=O_k(n^k).                     \tag{26}
```
Indeed $`S`$ is the actual square step, and $`R^{p_2}`$ the other step in the second phase. The orbit sums use $`P_S(I-P_S)=0`$, $`P_R F=0`$ and (25). The derivative estimates follow from (20)–(21), (24)–(25): the uncorrected $`F`$ changes sign exactly under the odd power $`R^{p_2}`$ and to the required precision under $`S`$. The correction and derivative cost $`O(\delta)`$ and $`O(n\delta)`$, and in returning to $`\theta`$ and differentiating the products the discrepancy in the principal part costs $`O(n\eta+1)=O(n\delta)`$ since $`T_i'=1+O(\eta)`$.

Let $`0\le P\le1`$ be smooth, equal to one on the supports of $`f`$ and its derivatives, supported in enlarged patches of total length $`O(\mathcal V)`$, with $`\|P^{(k)}\|_\infty\le C_k w^{-k}`$. Such a cutoff exists by the spacing and the support comparisons after (23), using smooth bumps of fixed rescaled size. Define
```math
       h=H+z,\qquad z=\varepsilon(f-C_0\delta^2 P),\qquad
                            \varepsilon=c_1 n^{-2}.                \tag{27}
```
Here $`C_0`$ is large fixed, then $`c_1>0`$ small fixed. These are supports of smooth strictly positively curved convex bodies, by the uniform $`C^2`$ bound on $`z`$ with a small constant and $`H''+H\to1`$.

For clarity, the finite maximum estimate [D, (30)] is
```math
 L_{\rho_i}(H+z)-L_{\rho_i}(H)
     \le\max_\theta\left\{\mathcal L_i z(\theta)+
                  C\sum_{j=0}^{q_i-1}|(\mathcal A_i z)(T_i^j\theta)|^2\right\}.
```
It holds uniformly for the nearby ellipses and sufficiently small $`C^2`$ perturbations used here. On reference orbits meeting the support of $`f`$ the first term is at most $`-\varepsilon\delta^2`$ for $`C_0`$ large by (26) and $`2t_iH`$ bounded below. The quadratic term is $`O_{C_0}(\varepsilon^2 n^2\delta^2)`$, absorbed by taking $`c_1`$ small. On every other orbit, only the negative platform contributes. Then $`|P'|^2\le2\|P''\|_\infty P`$ makes the quadratic term at most $`C C_0^2\varepsilon^2\delta^4 w^{-2}\sum_j P(T_i^j\theta)`$, absorbed as well. Neither maximum increases. The orbit averages of $`\mathcal L_i f`$ are $`O(\delta^2\mathcal V)`$ since only a set of that support scale is visited in boundedly many steps of bounded distortion. Averaging $`\mathcal L_i z`$ in $`x_i`$ gives $`q_i B_{\rho_i}(z)`$, so
```math
             0\le\delta_i(h)\le C\varepsilon\delta^2\mathcal V
                          \le C'\varepsilon^2 n^{2s}\mathcal V.     \tag{28}
```

Finally, the mass of the packets lies at frequencies comparable to $`n`$. In fact
```math
      \|\partial_x(e^{-inx}F)\|_2
              \le C(n\omega M+w^{-1})\mathcal V^{1/2}
                                =o(n\mathcal V^{1/2}).              \tag{29}
```
This follows packet by packet from $`(U_\alpha^{-1})'=1+O(\omega M)`$, the disjoint patches, and $`nw\to\infty`$. With (20), projecting the envelope to frequencies of magnitude below $`n/3`$ loses negligible relative mass. The two carrier bands for the real part are disjoint, so $`\Re F`$ has $`L^2`$ mass in norm comparable to $`\mathcal V^{1/2}`$ on $`n/2\le |k|\le2n`$. The correction $`P_S F`$ and the platform contribute $`O(\delta\mathcal V^{1/2})`$ in norm after multiplication by $`H`$ and change to the $`x`$ coordinate. These operations are uniformly bounded on $`H^\sigma`$ for $`0\le\sigma\le1`$ by interpolation. As in [D, (33)], every ellipse support near one in $`L^2`$ has bounded center and semiaxes, and its smaller semiaxis is bounded below, so the transformed supports have uniform superpolynomial decay on this band. Since $`\varepsilon\mathcal V^{1/2}`$ is only polynomially small, this proves
```math
       \inf_{E\ {\rm ellipse}}\|h-h_E\|_{H^\sigma}
                    \ge c_\sigma \varepsilon n^\sigma\mathcal V^{1/2}
                                                 \quad(0\le\sigma\le1).
```
Ellipses outside that neighborhood cannot improve the estimate as $`h\to1`$ in $`C^1`$. Together with (28) this excludes every larger order through one, hence every larger order by monotonicity. The bodies contain disks of radius $`\kappa D_B`$ for each fixed $`\kappa<1/2`$ eventually, while optimizing can only decrease the deficits. This proves Theorem B. $`\square`$
