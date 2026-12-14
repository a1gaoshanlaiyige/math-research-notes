# When the lower-valuation polygon has an odd factor
## Canceling the area term and combining two different cubic costs

*Research draft. Not externally refereed or formally verified. Prerequisites: [An odd prime changes the sharp polygon stability exponent](an-odd-prime-changes-the-sharp-polygon-stability-exponent.md) ([O]), [Sharp two-polygon stability at the circle for dyadic denominators](sharp-two-polygon-stability-at-the-circle-for-dyadic-denominators.md) ([D]); [Sharp polygon stability with a dyadic first denominator](sharp-polygon-stability-with-a-dyadic-first-denominator.md) ([F]) gives the contrasting sharp result and a dual lattice argument. The one additional external input is Schmidt's Subspace Theorem. No priority claim is made.*

> **导读**　四边形配二十四边形的最佳稳定阶是 $`11/12`$。把四边形换成十二边形，两个分母的最小公倍数没有变，较低的二进赋值也没有变，答案却一定不同：本篇能控制到任意小于 $`39/40`$ 的阶。这里不宣称 $`39/40`$ 本身可达或最优。
>
> 原因有两层。较低二赋值的分母现在自己带有奇因子，先前波包赖以配平符号的有向面积可以消掉。接着，椭圆相位中看似次要的四次谐波能参与新的交换，提供来自更大圆分域的一条独立逼近途径。两条途径的整数系数预算不同，合用比只算其中一条更强。所有结论仍是用方向宽度校准后的最大周长估计。

### 1. Result and reduction

For a compact plane convex body with interior use the notation of [O, (1)]: $`D_B`$ is diameter, $`h`$ the support in normal angle $`\theta`$, $`L_\rho`$ maximal perimeter for the reduced mark $`\rho=p/q\in(0,1/2)`$, with $`q`$ edges and winding $`p`$. In each fit choose axis ratio $`0<b\le1`$ and direction $`\psi`$ and use
```math
 \begin{gathered}
  K=K(m),\quad b=\operatorname{dn}((1-2\rho)K\mid m),\quad
  t=\operatorname{sn}(2\rho K\mid m),\quad \gamma=mt^2,\quad
  \eta=1-b^2,\\
  H=\sqrt{1-\eta\sin^2(\theta-\psi)},\quad Q_\gamma=\sqrt{1-\gamma\cos^2(\theta-\psi)},\\
  \delta_\rho=L_\rho/q-\frac{t}{2K}\int_0^{2\pi}h/Q_\gamma\,d\theta,
       \qquad r=h-P_1 h-\langle h\rangle H/\langle H\rangle ,
 \end{gathered}
```
where brackets denote circular mean and $`P_1`$ is projection to first harmonics. Use subscripts $`i=1,2`$ for the two marks and fits. Assume throughout
```math
 \begin{gathered}
    4\mid q_i,\qquad v_2(q_1)<v_2(q_2),\qquad
          q_1\ \text{has an odd prime divisor},\\
        Q=\operatorname{lcm}(q_1,q_2),\quad r_*=Q/2,\quad
                          2D=\varphi(r_*).                         \tag{1}
 \end{gathered}
```
In particular $`4\mid r_*`$ and $`D\ge2`$.

**Theorem.** For fixed marks satisfying (1), $`b_*>0`$, and every
```math
                        s<1-\frac1{20D},
```
one has
```math
     D_B(\delta_1+\delta_2)\ \ge\
                 c_s\big(\|r_1\|_{H^s}^2+\|r_2\|_{H^s}^2\big)         \tag{2}
```
uniformly for independent fits $`b_i\ge b_*`$, with $`c_s>0`$. For bodies containing a disk of radius $`\kappa_0 D_B`$, $`\kappa_0>0`$ fixed, the same holds at independently optimized fits without the lower bound on $`b_i`$.

In [O] the guaranteed order for $`Q`$ with an odd prime factor was $`1-1/(6D)`$. That order is sharp when $`q_1`$ is dyadic, by [O] and [F]. Here it is strictly improved for **every** remaining $`q_1`$ under the valuation restrictions, including when $`q_2`$ is dyadic. We do not know the sharp order under (1). In particular no limiting estimate is inferred by letting $`s`$ increase.

By monotonicity of the Fourier norms take $`s=1-a`$ with $`a=1/\Gamma`$ and $`16D<\Gamma<20D`$. We give the precise use of [O, §2]. Suppose (2) fails. Normalize $`\langle h\rangle=1`$, $`P_1 h=0`$, let $`d^2=\sum_i\|r_i\|_{H^s}^2>0`$, set $`\eta=\max_i\eta_i`$ and use a sequence with $`\delta_1+\delta_2=o(d^2)`$. The reduction through [O, (5)] applies for this $`a`$, as there it uses [D, (4)–(11)] for any $`0<a\le1/2`$. In particular $`\eta\to0`$ and
```math
       d=O(\eta^{1+a}),\qquad
               |\eta_1e^{-2i\psi_1}-\eta_2e^{-2i\psi_2}|=o(d).       \tag{3}
```
Use phases $`x_i'=\pi/(2K_i H_i Q_{\gamma_i})`$ with
$`x_i(\psi_i-\pi/2)=\psi_i-\pi/2`$. In phase $`x=x_2`$ put
```math
 \begin{gathered}
    \phi=x_1 x_2^{-1},\quad R_\alpha(x)=x+\alpha,\quad
    \alpha=2\pi/q_1,\quad \beta=2\pi/q_2,\quad
    S=\phi^{-1}R_\alpha\phi,\quad R=R_\beta .
 \end{gathered}
```
There is a function $`f=(H_1r_1'/d)\circ x_2^{-1}`$ with
```math
     \|f\|_{H^{-a}}\asymp1,\qquad
                   \|f+f\circ R\|_2+\|f+f\circ S\|_2=o(1).          \tag{4}
```
As in [O], the actual steps are odd powers, and conversely. Sign both letters and both inverses negatively. In all map calculations use right-to-left composition; estimates are smooth in the circle variable in every fixed derivative norm.

By [O, §2] it suffices to give the following words, with lengths counted in $`S^{\pm1},R^{\pm1}`$. For a small prescribed $`\epsilon>0`$, dyadic $`N\to\infty`$ with $`N\le\eta^{-(\Gamma+1)}`$, put
```math
                  h_0=1/N,\qquad L=N^{1/\Gamma}.
```
The requirements are length $`O_\epsilon(L)`$, length times $`\eta`$ tending to zero, and either

* a negative word at most $`\epsilon h_0`$ from the identity in sup norm, or
* a positive word of displacement $`A V_*(x)+O_\infty(\epsilon A)`$, where $`c_\epsilon h_0\le A\le\epsilon h_0`$ and $`V_*`$ is one or a unit second harmonic. The error is at most $`\epsilon A`$; use also the conjugate by $`R^{q_2/8}`$ for quadrature in the harmonic case.

Indeed the two expanding flow approximants and the logarithmic estimate in [O, (6)] are unchanged; at this cutoff the omitted $`H^{-a}`$ tail has the extra factor $`O(\eta^a\log(1/\eta))`$ after paying $`\eta^{-1}`$. The signed telescoping and dyadic summation [O, (7)–(8)] use exactly $`L=N^a`$, so apply unchanged. This also leaves the optimized assertion as in [O].

### 2. A negative word with no first or second jet

Set
```math
       \zeta=e^{2\pi i/r_*},\quad a_1=Q/q_1,\quad a_2=Q/q_2,\quad
                  u=\zeta^{a_1},\quad v=\zeta^{a_2}.
```
Here $`a_1`$ is even, $`a_2`$ odd, and they are coprime. Use the additive shear notation $`V_z(x)=\Re(z e^{2ix})`$, $`D_z(x)=\Re(z e^{4ix})`$ for scalar fields. In a flow exponential interpret them as vector fields. Choose a fixed word $`J`$ in $`R,S`$ that is smoothly $`O(\eta)`$ from $`R_{2\pi/Q}`$ by Bézout. For any map $`P`$ we use the translates $`P_l=J^{-l}P J^l`$. In the first nonzero order of a near-identity map this translates the field by $`2\pi l/Q`$.

The near-identity map $`W=R_{-\alpha} S`$ is for calculation; we need not realize $`R_\alpha`$ alone as a letter. Its leading field is $`\omega V_c`$ with $`\omega\asymp\eta`$, $`|c|=1`$. Through order two,
```math
            W=\exp\big(\omega V_c+\eta^2(V_e+D_z)
                         +\omega^2 C(\alpha)\big)+O(\eta^3),
              \qquad C(\alpha)=\tfrac12\cot\alpha ,                \tag{5}
```
with $`e,z`$ bounded and the last term a constant field. Here we **allow distinct fits** and do not assume their orientation difference to vanish at any specified rate beyond (3). To verify (5), the Taylor expansion of each phase in [D, (4)] has first term a second harmonic and quadratic term with frequencies at most four, even. For $`\phi`$ this gives a first field $`V_\xi`$ with $`|\xi|\asymp\eta`$ by (3) and distinct tangent squares. The second field in the flow expansion has only degrees $`0,\pm2,\pm4`$; to pass from displacement to field subtract half the derivative of the first term times the first term. For $`W=R_{-\alpha}\phi^{-1}R_\alpha\phi`$, the constant part of the second field subtracts itself. The first field becomes $`V_{(1-u)\xi}=\omega V_c`$. As in [F, (3)], the order-two constant from the two leading fields is $`|\xi|^2\sin 2\alpha=\omega^2 C(\alpha)`$. This is independent of the phase of $`\xi`$.

Choose an **even** integer $`k`$ such that $`w=\zeta^{a_1+k a_2}`$ has odd order $`m_0>1`$. Indeed impose $`a_1+k a_2\equiv0`$ modulo the largest power of two in $`r_*`$. This forces $`k`$ even. If $`a_2>1`$ the exponent is prime to $`a_2\mid r_*`$ and cannot be zero modulo $`r_*`$. If $`a_2=1`$ take the exponent equal to that largest power of two. Write $`\alpha'=\alpha+k\beta`$. Then $`R^k S=R_{\alpha'} W`$ is negative, and after taking its $`m_0`$-th power the remaining rotation by $`m_0\alpha'`$ is a multiple of $`\pi`$ and can be removed by an even power of $`R`$.

The resulting negative word has displacement
```math
               m_0\omega^2 \big(C(\alpha)-C(\alpha')\big)
                                                    +O(\eta^3).     \tag{6}
```
In fact the product of the shifted fields in (5) uses leading coefficients $`cw^j`$, $`0\le j<m_0`$, chronologically. Both harmonic sums vanish since $`w`$ and $`w^2`$ are nontrivial. For two successive fields $`V_A,V_B`$ their extra quadratic flow term is $`(V_B'V_A-V_A'V_B)/2=\Im(A\bar B)`$. Thus the area addition is $`\omega^2\sum_{i<j}\Im(w^{i-j})=-m_0\omega^2 C(\alpha')`$ by the differentiated geometric sum. This proves (6).

We can remove this entire displacement through degree two using **positive** words. The commutator
```math
     P=S^{-1}R^{-1} S R=W^{-1}R^{-1} W R
          =\mathrm{id}+\omega V_{c(v-1)}+O(\eta^2)
```
and its translates have mutual commutators giving both signs of
$`2\omega^2|1-v|^2\sin(2\pi l/r_*)`$ up to $`O(\eta^3)`$. By [O, §3] write $`\mathcal O=\mathbb Z[\zeta]`$, $`\mathcal S=\Im\mathcal O`$. As proved directly at [F, (7)], $`2\mathcal S`$ consists of all real elements of $`\mathcal O`$: $`i\in\mathcal O`$ and there is $`B\in\mathcal O`$ with $`B+\bar B=1`$ using an odd prime divisor. Hence it suffices that
```math
       \frac{m_0(C(\alpha)-C(\alpha'))}{|1-v|^2}
           =\frac{m_0(u-w)}{i(1-u)(1-w)|1-v|^2}\ \in\ \mathcal O.  \tag{7}
```
Here $`m_0/(1-w)`$ is integral in this ring by the geometric sum. Also $`1-u`$ is a unit: the order $`q_1/2`$ has more than one prime factor by (1). Indeed for a root $`z`$ of such order, $`1-z`$ divides each of two distinct primes by applying the geometric sum to powers of $`z`$ of those prime orders. If the order of $`v`$ has an odd factor this argument handles $`1-v`$ too. If $`v`$ has power-of-two order, $`u-w=u(1-v^k)`$ is divisible by $`1-v^2`$ since $`k`$ is even. And $`1+v`$ is divisible by $`1-v`$ because $`2/(1-v)`$ is a finite geometric sum. This proves (7) also in that case.

We have therefore constructed a **fixed** negative word $`Y`$ with
```math
                         Y=\mathrm{id}+O(\eta^3).                  \tag{8}
```
Only $`q_1`$ had to have an odd factor for this argument; no summability or numerical test on a specific ellipse was used.

**Consequence of convexity.** In fact in (3) we may now use
```math
                            d=O(\eta^{3(1+a)}).                   \tag{9}
```
To see this, $`f+f\circ Y=o(1)`$ in $`L^2`$ by (4) and fixed-word telescoping. Conjugate $`Y`$ back to normal angle; (8) is preserved in every smooth norm. Use it in [D, (9)–(11)] in place of the initial map of size $`O(\eta)`$. The smoothed difference bound there now costs $`O(\eta^3 N_0)`$ at smoothing frequency $`N_0`$, and replacing $`H_1 r_1'/d`$ by $`r_1'/d`$ still costs $`O(\eta)`$ in $`H^{-a}`$. The positive-curvature-measure tail bound there gives
```math
       d\le C N_0^{-1-a}+\big(o(1)+C\eta+C\eta^3N_0\big)d
```
by the comparability of $`\|r_1\|_{H^{1-a}}`$ with $`d`$. Taking $`N_0`$ a sufficiently small fixed multiple of $`\eta^{-3}`$ proves (9).

### 3. Why the fourth harmonic matters

We can now compute the first two orders **as if the fits coincided**, with error $`O(\eta^3)`$. Indeed (3), (9) give anisotropy difference $`o(\eta^3)`$, and the magnitudes then differ by $`o(\eta^3)`$ and the directions modulo $`\pi`$ by $`o(\eta^2)`$. The phases are the identity plus a smooth displacement vanishing at zero anisotropy, so their changes are $`o(\eta^3)`$ in smooth norms. Use a common unrotated ellipse of parameter $`\eta`$ by rotating the coordinate; orientations differing by $`\pi`$ give the same normalized phases. This comparison is only for Taylor coefficients of bounded-length words, **not** an operator-norm comparison of composition operators at unbounded frequencies.

Let $`t_i^*=\tan^2(\pi\rho_i)`$, unrelated to $`t_i`$ in the length formula, and set
```math
       A=\frac{t_1^*-t_2^*}{8}\ne0,\qquad
       \lambda=\frac{t_1^*+t_2^*+2}{4(t_1^*-t_2^*)},\qquad
                    \tau=\eta A+O(\eta^2).
```
For a suitable signed $`\tau`$ we have
```math
            \phi=\exp\big(\tau\sin 2x+\tau^2\lambda\sin 4x\big)
                                                       +O(\eta^3).  \tag{10}
```
In detail, for $`t^*=\tan^2(\pi\rho)`$ the phase displacement has linear coefficient $`(t^*-1)\sin2x/8`$ by [D, (4)]. The coefficient of $`\eta^2\cos4x`$ in $`x_i'=\pi/(2K_i H Q_{\gamma_i})`$ is $`(3(t^*)^2-2t^*+3)/64`$ by expanding the two square roots using $`\gamma_i=\eta t^*+O(\eta^2)`$. Integrate, then subtract half the derivative of the first-order displacement times that displacement to obtain $`(t^*+1)^2/256`$ as the coefficient of $`\eta^2\sin4x`$ in the field. There is no constant by oddness. For $`\phi`$ the coefficients subtract since the two leading fields commute. The resulting second harmonic correction is absorbed into $`\tau`$, giving (10).

Let $`K_0=\mathbb Q(\zeta)`$ and $`K_0^+=K_0\cap\mathbb R`$. The crucial distinction is
```math
                  \lambda\ \text{is real algebraic},\qquad
                              \lambda\notin K_0.                   \tag{11}
```
Indeed $`\exp(2\pi i p_1/q_1)\in K_0`$ since $`a_1`$ is even, so $`t_1^*\in K_0`$. For $`\zeta_Q=\exp(2\pi i/Q)`$ the automorphism $`\zeta_Q\mapsto-\zeta_Q`$ fixes $`K_0`$ and sends $`t_2^*`$ to its reciprocal since $`a_2p_2`$ is odd. This is not the same number since $`q_2\ne4`$. The fractional linear expression for $`\lambda`$ is injective in $`t_2^*`$, proving (11).

We need two types of positive words. In the first, the commutator $`P`$ from §2 and its translates give
```math
             P_l=\mathrm{id}+\tau V_{\xi\zeta^l}+O(\eta^2),
                   \qquad \xi=-i(1-u)(v-1)\in K_0^\times .          \tag{12}
```
In the second, we claim a fixed positive word $`B`$ and its translates with
```math
            B_l=\mathrm{id}+\tau^2 D_{\lambda \nu\zeta^{2l}}+O(\eta^3),
                                      \qquad \nu\in K_0^\times .   \tag{13}
```
For a proof, work in flow fields through degree two as in (5). By (10) the fourth harmonic in $`P`$ has complex coefficient $`\tau^2\lambda\,[-i(1-u^2)(v^2-1)]`$. Indeed this is the difference for $`W`$ and then the difference under $`R`$; brackets of second harmonics contribute only constants. Both factors are nonzero by (1). The approximation $`J`$ to $`R_{2\pi/Q}`$ is a rotation perturbed at first order by a second harmonic, by the same description of $`S,R`$. Thus for $`P_l`$ the fourth harmonic just acquires $`\zeta^{2l}`$: conjugation adds only a constant bracket at order two. The same applies to the leading second harmonic shifted by $`\zeta^l`$, with no new second harmonic correction in the $`\tau`$ expansion, by (10).

Take the product of fixed powers of $`P_l`$ with exponents the coefficients of $`\Phi_{r_*}(X)`$. Its order-one displacement vanishes, and the order-two field is a constant plus the fourth harmonic just described multiplied by $`\Phi_{r_*}(\zeta^2)\ne0`$. Take a difference by composing the inverse with the conjugate by $`R`$: the constant vanishes and the fourth harmonic is multiplied by $`v^2-1`$. This gives (13).

**Two cost scales.** For a real basis $`1=e_1,e_2,\ldots,e_D`$ of $`K_0^+`$ over $`\mathbb Q`$, there exists an integer $`C_{\rm lat}\ge1`$ such that for any integers $`m_i,n_i`$ with $`|m_i|\le C L^3`$, $`|n_i|\le C L^2`$ we can construct a positive word with length $`O_C(L)`$ and displacement
```math
       C_{\rm lat}\tau^3\left(\sum_i m_i e_i+\lambda\sum_i n_i e_i\right)
                 \cos 2x + O_C((L\eta)^4),\qquad L\eta=o(1).       \tag{14}
```
Here and below $`L`$ may be any real length parameter at least one in the construction.

For the first cost, use triple commutators of the $`P_l`$: the inner bracket with indices $`0,r_*/4`$ gives a constant $`\pm 2|\xi|^2`$, and the outer bracket with index $`l`$ yields second-harmonic coefficients spanning $`K_0`$ over $`\mathbb Q`$, since $`i,\xi,|\xi|^2\in K_0^\times`$. We have suppressed the common factor $`\tau^3`$. For the second cost, bracket (12) with (13). With a choice of bracket sign, the field from $`V_z,D_b`$ has second-harmonic coefficient $`3i\bar z b`$ and sixth-harmonic coefficient $`i z b`$, by direct differentiation. Use the difference of the two brackets with $`(z,b)`$ replaced respectively by $`(\zeta^2 z,b)`$ and $`(z,\zeta^2 b)`$. These shifts are available by increasing the first index by two or the second by one. The sixth harmonic cancels, leaving second-harmonic coefficient
```math
                         3i(\bar\zeta^2-\zeta^2)\bar z b .
```
Since $`r_*>4`$ is divisible by four, the factor is nonzero. Taking the first index through all translates and the second fixed gives a span of $`\lambda K_0`$. This argument does not require the two harmonic indices to be in distinct Galois orbits. Clear a common integer denominator for the selected basis in these two spans to obtain $`C_{\rm lat}`$.

To check the lengths and errors, a power of $`P_l`$ with exponent $`k=O(L)`$ has first displacement $`k\tau V_{\xi\zeta^l}`$ with error $`O((L\eta)^2)`$. A power of $`B_l`$ has leading displacement $`k\tau^2 D_{\lambda\nu\zeta^{2l}}`$ with error $`O(L\eta^3+L^2\eta^4)`$. Insert these in the mixed commutator expansion [O, (10)] (the error is bounded by the product of the two displacement sizes times their sum). The triple brackets and the mixed brackets thus cost errors at most $`O((L\eta)^4)`$; in the latter, for example, the first input error times the second size is $`O(L^3\eta^4)`$. Any coefficient of size $`O(L^j)`$ is a bounded sum of products of $`j`$ integers of size $`O(L)`$ by base expansion, for $`j=3,2`$ respectively. Repeat the same powers in both brackets for a difference. Only boundedly many products are needed, so composing the resulting words preserves the error bound. This proves (14).

### 4. A mixed approximation lemma

Let $`e_i,\lambda`$ be as above. For every fixed sufficiently small $`\epsilon_0>0`$ and every bounded real target $`t_0`$, there are integers $`|m_i|\le C L^3`$, $`|n_i|\le C L^2`$ with
```math
         \left|t_0-\sum_i m_i e_i-\lambda\sum_i n_i e_i\right|
                                  =o(L^{3-5D+\epsilon_0})           \tag{15}
```
uniformly over the bounded targets as $`L\to\infty`$.

Here is the argument including the inhomogeneous step. The $`2D`$ real algebraic numbers
```math
      1,\quad e_2,\ldots,e_D,\qquad \lambda e_1,\ldots,\lambda e_D
```
are rationally independent by (11). Form the lattice with coordinates
```math
      \left(\sum m_i e_i+\lambda\sum n_i e_i,\quad
                           m_2,\ldots,m_D,\ n_1,\ldots,n_D\right)
```
for all integers, and scale them by $`L^{5D-3-\epsilon_0}`$, then $`L^{-3}`$ on the second group and $`L^{-2}`$ on the third. The shortest nonzero vector of the **dual** scaled lattice tends to infinity. Otherwise there are integers $`q,p_i,r_i`$, not all zero, with
```math
 \begin{aligned}
    |q|&\le C L^{5D-3-\epsilon_0},\\
    |p_i-q e_i|&\le C L^{-3} &&(2\le i\le D),\\
    |r_i-q\lambda e_i|&\le C L^{-2} &&(1\le i\le D).
 \end{aligned}                                                     \tag{16}
```
This follows by the inverse transpose of the scaled basis. Bounded $`|q|`$ is impossible along any unbounded sequence of $`L`$ by rational independence and the shrinking errors. The product of the $`2D`$ displayed, linearly independent algebraic forms is $`O(L^{-\epsilon_0})`$, hence at most a fixed negative power of the height of the integer vector for large $`L`$.

Apply [Schmidt's Subspace Theorem, as stated by Evertse, Theorem 10.1.2, p. 96](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3). Its hypotheses are exactly independent linear forms in as many variables, algebraic coefficients and a product bounded by a negative power of the maximum norm. All such vectors would lie in finitely many proper rational subspaces. Dividing by $`q`$ and passing to a subsequence puts the vector of the $`2D`$ displayed algebraic numbers in one of these subspaces extended to the reals, a contradiction.

Thus the covering radius of the scaled primal lattice tends to zero, by the elementary periodized-bump argument in [F, (15)] with primal and dual interchanged. Approximate the scaled target $`(L^{5D-3-\epsilon_0}t_0,0,\ldots,0)`$ and undo the scaling. The remaining coefficient $`m_1`$ is bounded by the other coefficients and the target, proving (15). We use no effective form of the theorem.

### 5. Matching the scales

We supply the word test in §1. Recall $`h_0=N^{-1}=L^{-\Gamma}`$. We target positive amplitudes comparable to $`\epsilon h_0/4`$, absorbing sup errors at most $`\epsilon`$ times the actual leading amplitude.

* If $`\eta\le c_0 h_0^{1/3}`$, the fixed negative word (8) suffices for $`c_0`$ small.
* For $`c_0 h_0^{1/3}\le\eta\le c_1 h_0^{1/4}/L`$, take (14) with target $`t_0=\epsilon h_0/(4 C_{\rm lat}\tau^3)`$ in (15). This is bounded by a constant depending on $`\epsilon,c_0`$ and has absolute value bounded below by a positive multiple of
```math
                          L^{3-\Gamma/4}.
```
  Choose $`0<\epsilon_0<5D-\Gamma/4`$; the approximation error in (15) is then relatively $`o(1)`$. The displacement error in (14) is at most $`C_{\epsilon,c_0} c_1^4 h_0`$, made small enough by fixing $`c_1`$ small after $`\epsilon,c_0`$. This is the only range requiring the mixed approximation.
* For $`c_1 h_0^{1/4}/L\le\eta\le c_2 h_0^{1/4}`$, take a degree-four nested commutator of powers of (12), using index $`r_*/4`$ in the innermost slot and zero otherwise, with all powers equal to a rounded integer of size $`\asymp_\epsilon h_0^{1/4}/\eta`$. Its leading translation is a nonzero constant times the fourth power of the product of that integer and $`\tau`$. Choose the integer by rounding to target the desired amplitude, with $`c_2`$ small enough to stay within a factor of two. The length is $`O_\epsilon(L)`$ and the error $`O_\epsilon(h_0^{5/4})`$.

For clarity, at all degrees $`j\ge4`$ needed below (12) gives the rule of [O, (10)–(11)]. For $`B\ge1`$ and boundedly many integer weights $`|b_l|\le C B`$, one obtains a positive word of length $`O_C(B^{1/j})`$ with displacement
```math
         C_j\tau^j\bigg(\sum_l b_l\sin(2\pi l/r_*)\bigg)V_*(x)
                                  +O_C((B^{1/j}\eta)^{j+1}),        \tag{17}
```
where $`C_j\ne0`$ is fixed, and $`V_*`$ is one at even degree or a unit second harmonic at odd degree. Indeed repeat brackets of $`P_0`$ with $`P_l`$ in the innermost slot; the first bracket is the constant $`2|\xi|^2\sin(2\pi l/r_*)`$ up to sign, and each later bracket alternates between a fixed harmonic and a constant with nonzero coefficients. Encode weights by $`j`$-fold products as before. The lattice estimate in [O, §3] permits approximation of any target of size $`\asymp B^{1-D}`$ to any small fixed relative error with such weights. We can also take $`j`$ equal powers and $`l=r_*/4`$ at any scale where the needed power is large enough for rounding.

* For $`c_2 h_0^{1/4}\le\eta\le c_3 h_0^{1/5}/L`$ use (17) with $`j=4`$ and $`B=\max(1,(\eta^4/h_0)^{1/(D-1)})`$. Then $`B\le L^4`$ since $`\Gamma<20D`$ and $`c_3\le1`$. The target $`\epsilon h_0/(4 C_4\tau^4)`$, where $`C_4`$ denotes the degree-four constant in (17), is of size $`\asymp_{\epsilon,c_2}B^{1-D}`$. Thus (17) supplies the desired leading term and its error is at most $`C_{\epsilon,c_2}c_3^5 h_0`$. Choose $`c_3`$ small.
* For $`c_3 h_0^{1/5}/L\le\eta\le c_5 h_0^{1/5}`$ use equal rounded powers of degree five just as for degree four, choosing $`c_5`$ small. The length is $`O_\epsilon(L)`$ with error $`O_\epsilon(h_0^{6/5})`$.
* Finally assume $`\eta\ge c_5 h_0^{1/5}`$. If $`\eta^5<h_0`$ use (17) at $`j=5`$ with $`B=1`$, since the target stays in a fixed compact interval away from zero in absolute value. Otherwise take the largest $`j\ge5`$ with $`\eta^j\ge h_0`$. There are only finitely many indices, $`j\le\Gamma+1`$ by the cutoff. Write $`b_0=\eta^j/h_0\ge1`$.

  If $`b_0\le\eta^{-(D-1)/(D+1/2)}`$, use (17) at that $`j`$ with $`B=b_0^{1/(D-1)}`$. Then
```math
       B^{1/j}\le\eta^{-1/(Dj)}\le L,\qquad
        (B^{1/j}\eta)^{j+1}/h_0
                 =\eta B^{D+1/j}
                 \le\eta^{(1/2-1/j)/(D+1/2)}\to0,
```
  since $`L\ge\eta^{-j/\Gamma}`$ and $`j^2 D\ge\Gamma`$. The lattice rule applies at the required scale $`B^{1-D}`$.

  Otherwise use degree $`j+1`$ and
```math
       1<h_0/\eta^{j+1}<\eta^{-3/(2D+1)},\qquad
          \eta^{-3/((2D+1)(j+1))}\le L ,
```
  since $`j(j+1)(2D+1)\ge3\Gamma`$ for $`j\ge5`$. If this ratio $`h_0/\eta^{j+1}`$ is bounded by a sufficiently large fixed constant use $`B=1`$; if larger use equal rounded powers. The leading amplitude is in the required range and the error is relatively $`o(1)`$ in either case.

All lengths times $`\eta`$ tend to zero by the displayed bounds or the chosen rounding scales. The word test now proves (2). $`\square`$

The source of the number $`20D`$ is the competition between the mixed coefficient budgets $`L^3,L^2`$ and the first untreated degree four. If one used only the triple brackets, the analogous transition would give $`12D`$. The gain here uses the actual elliptic coefficient in (10); it does not follow merely from smooth convergence of two finite-order clocks to rotations.
