# A sharp small-divisor law for the actual billiard maximum
## A uniform elliptic stability criterion, the logarithmic threshold and two exceptional-set dimensions

*Research draft. Not externally refereed or formally verified. The spectral input is [A Lamé spectrum for elliptic billiard comparisons](a-lame-spectrum-for-elliptic-billiard-comparisons.md), denoted [L]. The Hausdorff lower bounds use the Beresnevich–Velani mass transference principle. No priority claim is made.*

> **导读**　沿每个方向宽度都相同，再测一个转数的最大平均弦长，几乎处处能认出参照椭圆。但“能认出”和“测得稳”相差一个临界对数。把边界的第 $`n`$ 个傅里叶系数除以 $`(\log n)^\alpha`$ 后再算均方误差，几乎处处恰好要 $`\alpha>1`$ 才能用弦长差控制这个误差。
>
> 还有一个不对称现象。把边界系数除以 $`n^s`$，$`s>0`$，仍然不稳定的参数有多少？固定任意非圆椭圆，在转数轴上它们的 Hausdorff 维数是 $`2/(2+s)`$；固定一个典型转数，在椭圆轴比上则是零维，尽管其中仍有稠密的剩余集。
>
> 难点在于真正取了最大值。弦方向误差小，只能直接给出一个很小的**下界**。要得到匹配的上界，我们给近共振波补一个小修正，先把最难解的频率精确消掉。这个办法也适用于李乌维尔数和有理数。

### 1. Statements

As in [L], $`B`$ is a planar compact convex body with interior, $`h`$ its support in normal angle $`\theta`$, and $`D_B`$ its diameter. For $`0<\rho<1/2`$, $`\mathscr L_\rho(h)`$ denotes the limit of the maximum inscribed perimeter divided by the edge count, for closed polygons whose ratio of winding to edge count tends to $`\rho`$ and whose edge count tends to infinity. Lifted steps around the boundary are between zero and one turn. At rational $`\rho`$ this is the usual reduced polygon maximum per edge.

Let $`0<b<1`$, $`H(\theta)=\sqrt{\cos^2\theta+b^2\sin^2\theta}`$, and $`\mathcal T_1=\operatorname{span}_{\mathbb R}\{\cos\theta,\sin\theta\}`$. First fix the directional widths:
```math
 h(\theta)+h(\theta+\pi)=2H(\theta),\quad
 \delta=\mathscr L_\rho(h)-\mathscr L_\rho(H),\quad
 d_X=\operatorname{dist}_X(h-H,\mathcal T_1).                      \tag{1}
```
For $`r\le1`$ and $`\alpha\ge0`$ use the Hilbert norm
```math
    \|f\|_X^2=\sum_{k\in\mathbb Z} w_k^2|\widehat f(k)|^2,\qquad
    w_k=\langle k\rangle^r[\log(e+|k|)]^{-\alpha},\qquad
    \langle k\rangle=(1+k^2)^{1/2}.                               \tag{2}
```
Equivalently the weight uses the power $`-\alpha`$ of the **logarithm**. We write $`X=X_{r,\alpha}`$, in particular $`X_{r,0}=H^r`$. Define
```math
              C_X(b,\rho)=\inf_{d_X>0} D_B\delta/d_X^2 .            \tag{3}
```
Stability means $`C_X>0`$; no stability means $`C_X=0`$. The latter can happen with or without a second exact equality case.

**Theorem A (sharp uniform criterion).** On every compact rectangle in $`(0,1)\times(0,1/2)`$, uniformly for **all** marks, rational or irrational,
```math
       C_X(b,\rho)\ \asymp\
        \inf_{\substack{n\ge3\\ n\ {\rm odd}}}
                  \frac{n^2}{w_n^2}\,|1-\chi_n(b,\rho)|^2 .         \tag{4}
```
The unit complex numbers $`\chi_n`$ are explicit in (6) below. The constants depend only on the rectangle and $`r,\alpha`$. The result also holds in the two scalar-width variants of §2 with **all** $`n\ge2`$ in place of the odd labels. In each case the same comparison holds if the infimum on the geometric side uses only real analytic tables of positive curvature arbitrarily close to the reference ellipse in $`C^\infty`$.

**Theorem B (sharp typical scale).** For every fixed $`b`$, at almost every $`\rho`$ the exact same-width equality in (1) characterizes the ellipse up to translation, and
```math
 \begin{array}{c|c}
 \text{norm}& \text{stability}\\ \hline
 X_{r,\alpha},\quad 0<r\le1 & \text{never}\\
 X_{0,\alpha} & \text{exactly when }\alpha>1\\
 X_{r,\alpha},\quad r<0 & \text{always}.
 \end{array}                                                       \tag{5}
```
Here and below “almost every” means Lebesgue measure. The first row holds at **every irrational** $`\rho`$. For almost every fixed $`\rho`$, (5) holds at almost every $`b`$, and the failure for $`L^2`$ in fact holds at **every** $`b`$. For each such typical $`\rho`$, the axis ratios admitting a nontrivial exact same-width partner are countable and dense.

**Theorem C (size of the exceptional sets).** In each nonempty open subinterval of the variable parameter the following are the Hausdorff dimensions of the sets where stability fails:
```math
 \begin{array}{c|cc}
        &\text{variable }\rho,\ \text{every fixed } b
        &\text{variable } b,\ \text{almost every fixed }\rho\\ \hline
       H^{-s},\quad s>0 & 2/(2+s) & 0\\
       X_{0,\alpha},\quad\alpha>1 & 1 & 1/\alpha .
 \end{array}
```
All these failure sets are null. The two entries strictly between zero and one have infinite Hausdorff measure at their critical dimension on each such interval. Each column admits a **dense residual set** of parameters where every $`H^{-s}`$ estimate with finite $`s>0`$ fails simultaneously, even after removing all exact resonances. The countable/dense and dimension conclusions also apply to the corresponding exceptional sets of the scalar variants, with the obvious elementary family in place of translations.

The geometric proof of (4) is in §§2–4. Section 5 computes a second variation at Diophantine marks; it is not needed as a regularity assumption in (4). Sections 6–8 prove the metric statements. For context on the distinct question of regularity of average actions on KAM sets see [Carminati, Marmi, Sauzin and Sorrentino](https://arxiv.org/abs/2003.01402) on standard-like twist maps and [Helfter](https://arxiv.org/abs/2609.15617) on analytic standard maps. We need no persistence theorem for a perturbed caustic.

### 2. Notation and the lower bound

Use [L, (5)–(7)]. For clarity, the mark determines $`0<m<1`$ by $`b=\operatorname{dn}((1-2\rho)K\mid m)`$, using the complete elliptic integral $`K=K(m)`$ in the parameter convention. Put $`T=\pi K(1-m)/K`$, $`\omega=\pi/(2K)`$, $`J=2\rho K`$, $`A=K-J`$, $`j=\pi\rho`$. For $`n\ge2`$ use Jacobi theta functions with nome $`e^{-T}`$ and set
```math
 \begin{gathered}
       -\tfrac12\partial_z\log\vartheta_4(i z)|_{z=z_n}=(n-1)/2,
       \qquad 0<z_n<T/2,\qquad a_n=T-2z_n,\\
       \Gamma_n=\arg\vartheta_1(j+i a_n/2),\qquad
       \mathcal F_n=n\rho-\tfrac12+\Gamma_n/\pi,\qquad
       \chi_n=e^{2\pi i\mathcal F_n}.                              \tag{6}
 \end{gathered}
```
The argument starts at zero along the vertical segment from $`j`$. The subscript of $`z_n`$ here refers to frequency $`n`$, not the half-integer in [L]. We have $`|1-\chi_n|\asymp\|\mathcal F_n\|_{\mathbb R/\mathbb Z}`$, where the last norm is distance to the nearest integer.

Work in normalized phase $`x=\omega u`$ of period $`2\pi`$ with probability measure $`dx/(2\pi)`$ and shift $`P:x\mapsto x+\Delta`$, $`\Delta=2\pi\rho`$. Write
```math
 \begin{gathered}
   R=\operatorname{sn} A,\quad \lambda=\operatorname{cn} A,\quad
   D=1-mR^2\operatorname{sn}^2u,\quad
   (\cos\theta,\sin\theta)=(b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt D,\\
   s_0=\lambda/\sqrt D,\qquad M=R\operatorname{dn}u/\sqrt D,\quad
   k_*=\omega\lambda R/b=s_0 M/\theta'_x,\quad
   w=(-\operatorname{sn}(u-A),\operatorname{cn}(u-A)).
 \end{gathered}                                                     \tag{7}
```
All Jacobi functions use parameter $`m`$. Here $`w`$ is a unit vector, not one of the weights $`w_n`$. For functions pulled back by $`x\mapsto\theta(x)`$, use an angular subscript for angular derivatives. Angle pullbacks are suppressed in products. Define
```math
   \mathcal W(f)=2\langle s_0 f\rangle,\quad
   \mathcal A f=(I+P)(s_0 f_\theta)+(I-P)(M f),\qquad
   T_+f=M f+(k_*/M)\partial_x(f\circ\theta),                        \tag{8}
```
where $`\langle\cdot\rangle`$ is the phase mean. In (8) we incorporate the angular pullback into $`T_+`$.

For the **oriented scalar comparison**, use every convex body and set
```math
       \delta=\mathscr L_\rho(h)-\mathcal W(h),\qquad
       d_X=\operatorname{dist}_X(h,\mathcal E),\qquad
       \mathcal E=\mathcal T_1+\mathbb R H .
```
For the **rotated scalar comparison** let $`h_\psi=h(\cdot+\psi)`$, $`W(h)=\max_\psi\mathcal W(h_\psi)`$, and use
```math
      \delta=\mathscr L_\rho(h)-W(h),\qquad
      d_X=\inf_{\psi,\ell\in\mathcal T_1}
           \|h_\psi-\ell-H\, W(h)/W(H)\|_X .
```
We can equally use $`\inf_\psi\operatorname{dist}_X(h_\psi,\mathcal E)`$ for the latter distance. By [L, (8)] the oriented comparison satisfies
```math
          2D_B\delta\ \ge\ \|\mathcal A h\|_2^2.                    \tag{9}
```
In (1) use the same formula on $`h-H`$, since $`\mathcal A H=0`$ and the linear comparison depends only on widths. For the rotated version use (9) in a maximizing orientation. We have $`W(H)=\mathcal W(H)`$ by (9) and equality for $`H`$. The bounded projection $`f\mapsto f-H\mathcal W(f)/\mathcal W(H)`$ fixes translations and kills $`H`$. It is uniformly bounded on $`X`$ on compact parameter rectangles by smoothness of the integral density. Thus either rotated distance is bounded above by a constant times the oriented distance in this orientation.

Write $`G_n`$ for the normalized eigenfunctions of [L, (13)] pulled to the $`x`$-circle, with the shift by $`\omega A`$ included, and $`G_{-n}=\overline{G_n}`$. Let $`c_n(f)=\langle (T_+f)\overline{G_n}\rangle`$. For all real $`H^1`$ functions,
```math
 \begin{split}
    \|\mathcal A f\|_2^2&=2\sum_{n\ge2}|1-\chi_n|^2|c_n(f)|^2,\\
    \operatorname{dist}_X(f,\mathcal E)^2
               &\asymp \sum_{n\ge2}\frac{w_n^2}{n^2}|c_n(f)|^2 .   \tag{10}
 \end{split}
```
For centrally odd $`f`$ only odd labels occur and the distance is to $`\mathcal T_1`$. The first identity is [L, Theorem C]. Here are details for the second to cover negative and logarithmic norms.

* Pullback by our smooth diffeomorphism is bounded and invertible on each of these weighted spaces. Split Fourier indices into dyadic blocks of comparable $`\langle k\rangle`$. On blocks within a fixed number of each other, use the $`L^2`$ change of variables and comparable weights. On more distant blocks the matrix entries are $`O_N((1+|k|+|l|)^{-N})`$ for every $`N`$, by integration by parts in the phase $`k\theta(x)-l x`$ whose derivative there is bounded below in absolute value by a constant times $`|k|+|l|`$. The same proof applies to the inverse. Smooth multipliers are bounded by the Fourier convolution estimate, since weight ratios grow at most polynomially in index differences.
* After the pullback, $`T_+`$ is an isomorphism from $`X_{r,\alpha}`$ to $`X_{r-1,\alpha}`$. Apart from a smooth positive factor it is $`\partial_x+M^2/k_*`$. Multiplication by a smooth periodic integrating factor conjugates this to $`\partial_x+\langle M^2/k_*\rangle`$ with strictly positive constant term.
* Complete the high modes by the three normalized elementary functions in [L, (12)]. The change from Fourier coordinates to this orthonormal basis and its inverse are bounded on the same weighted sequence spaces. Indeed $`G_n=e^{inx}g_n(x)`$ with $`g_n`$ uniformly bounded on some fixed complex strip, directly from [L, (13), (19)] and the absence of real denominator zeros. The matrix and its conjugate transpose therefore have uniformly exponentially decaying entries in the index difference, assigning indices $`0,\pm1`$ to the elementary functions. The weighted bounds follow by summing the rows and columns.

All estimates are uniform on compact rectangles in the open parameter range. Removing elementary coordinates proves (10) and hence the lower side of (4).

### 3. From a corrected mode to an upper bound for the maximum

We first record an upper bound for smooth real directions $`f`$. Set
```math
 \begin{gathered}
         X_f=f n_\theta+f_\theta\tau_\theta,\qquad
         \tau_\theta=(-\sin\theta,\cos\theta),\\
         G_f'(x)=M(x)\theta'_x(x)\,(f+f_{\theta\theta})(\theta(x)),\\
         V_f(x)=w(x)\cdot(PX_f-X_f)(x)-(P-I)G_f(x).
 \end{gathered}
```
Here $`G_f`$ with a functional subscript denotes a primitive on the real phase line, not a basis function. Its increment over a period is constant, so $`V_f`$ is periodic. Differentiation and the endpoint tangent identities [L, (7)] give
```math
 \begin{split}
       V_f'&=\Omega\,\mathcal A f,\qquad
                     \Omega=(\arg w)'_x=\operatorname{dn}(u-A)/\omega,\\
       V_f'&=(I+P)(s_0 f)'_x
                    +(P-I)\{M'_x f_\theta-M\theta'_x f\}.          \tag{11}
 \end{split}
```
In the first identity the derivatives of $`X_f`$ cancel the derivatives of $`G_f`$, leaving $`w'\cdot(PX_f-X_f)`$. For the second, the chord projection is $`(I+P)(s_0 f)+(P-I)(M f_\theta)`$; the second derivatives of $`f`$ cancel upon subtracting $`(P-I)G_f'`$.

**Lemma 1 (calibration upper bound).** Suppose a smooth periodic $`v`$ satisfies
```math
                      (P-I)v=V_f-\langle V_f\rangle .              \tag{12}
```
Then, with $`h_\epsilon=H+\epsilon f`$,
```math
  0\le \mathscr L_\rho(h_\epsilon)-\mathcal W(h_\epsilon)
      \le C\epsilon^2(\|\mathcal A f\|_\infty^2+\|v'\|_\infty^2)     \tag{13}
```
for sufficiently small $`|\epsilon|`$. The constant is uniform on compact rectangles; the permitted size of the perturbation may depend on $`f,v`$.

*Proof.* For two phases $`x\le y\le x+2\pi`$ write
```math
    l_h(x,y)=|X_h(y)-X_h(x)|,\qquad
    \Psi_\epsilon(x,y)=l_{h_\epsilon}(x,y)
           -[G_{h_\epsilon}+\epsilon v](y)
           +[G_{h_\epsilon}+\epsilon v](x).
```
At zero perturbation the unique maximum in $`y`$ occurs at $`y=x+\Delta`$, with constant value $`c_H`$, by [L, (9)]. It is uniformly nondegenerate there:
```math
        -\partial_{yy}\Psi_0(x,x+\Delta)
                       =\partial_{xy} l_H(x,x+\Delta)>0 .          \tag{14}
```
Differentiate $`\partial_y\Psi_0(x,x+\Delta)=0`$ in $`x`$. Positivity follows from the opposite projections of the two endpoint tangents on the perpendicular to the chord. For all small perturbations the maximum remains in a fixed neighborhood of this graph with the same uniform strict concavity bound up to a factor two, by compactness and smoothness away from the diagonal.

On the graph the edge vector has components $`l_H+\epsilon w\cdot(PX_f-X_f)`$ and $`\epsilon\mathcal A f`$ in the chord frame. The first component is bounded below by a positive constant when $`|\epsilon|`$ is small. Thus the graph value of $`\Psi_\epsilon`$ is
```math
        c_H+\epsilon\langle V_f\rangle+O(\epsilon^2\|\mathcal A f\|_\infty^2)
```
by (12); the unit direction differs from $`w`$ by $`O(|\epsilon|\,|\mathcal A f|)`$. The derivative of $`\Psi_\epsilon`$ in its second argument on the graph has absolute value at most $`C|\epsilon|(\|\mathcal A f\|_\infty+\|v'\|_\infty)`$: the prescribed tangent component cancels $`G_{h_\epsilon}'`$, and the perturbed speed stays uniformly bounded. Completing the square using (14) bounds the maximum by the same affine term plus the right side of (13).

Sum the resulting inequality over a lifted circuit and pass to the limit in the mark. The primitive contributes $`\rho`$ times its period increment; $`v`$ is periodic. The affine terms together are exactly $`\mathcal W(h_\epsilon)`$ because the mean of $`w\cdot(PX_f-X_f)`$ is $`\mathcal W(f)`$ and the mean of $`(P-I)G_f`$ is $`\rho`$ times the period increment. This proves (13). $`\square`$

An arbitrary mode need not admit (12). Simply dividing by every nonzero Fourier divisor would not give a uniform estimate and may not even be possible for irrational marks. We next change the direction $`f`$ slightly, not the mark.

**Lemma 2 (remove the small denominators).** Uniformly on a compact rectangle, take any $`n\ge2`$ and $`|\zeta|=1`$, and set
```math
      f^0=T_+^{-1}\operatorname{Re}(\zeta G_n),\qquad
      e_n=|1-\chi_n|.
```
There is a real analytic $`f`$ of the same central parity, and a real analytic periodic $`v`$ as in (12), such that
```math
    \|f-f^0\|_{H^1}+\|\mathcal A f\|_\infty+\|v'\|_\infty
                                      \le C e_n.                   \tag{15}
```

*Proof.* Use the absolute Fourier norm $`\|g\|_{\mathcal B_\sigma}=\sum_l e^{\sigma|l|}|\widehat g(l)|`$, writing $`\mathcal B=\mathcal B_0`$. The norm is an algebra norm. By (11), [L, Theorem C], and the uniformly bounded analytic envelopes of the normalized modes,
```math
          \|\mathcal A f^0\|_{\mathcal B}+\|V_{f^0}'\|_{\mathcal B}
                                     \le C e_n .                  \tag{16}
```
The same functions belong to a fixed $`\mathcal B_\sigma`$, $`\sigma>0`$ small, without a uniform bound in $`n`$ there. The analyticity follows also from the first-order integrating factor for $`T_+`$.

For a zero-mean input $`z`$ let the angular function $`Lz`$ be defined by its pullback
```math
       (Lz)\circ\theta=(2s_0)^{-1}\partial_x^{-1}z ,
```
using the zero-mean inverse derivative. By the second identity of (11),
```math
    V_{Lz}'=z+(P-I)Bz,\qquad
         Bz=\tfrac12 z+M'_x (Lz)_\theta-M\theta'_x Lz .             \tag{17}
```
Here $`B`$ in (17) denotes an operator, not the convex body. The important cancellation is that $`B`$ has order zero: $`(Lz)_\theta=(\theta'_x)^{-1}\partial_x((Lz)\circ\theta)`$ involves only $`z`$ and $`\partial_x^{-1}z`$ with analytic coefficients. Thus $`B`$ has bounded norm on zero-mean inputs in $`\mathcal B`$ and in $`\mathcal B_\sigma`$, uniformly on the rectangle for sufficiently small fixed $`\sigma`$.

Let $`Q`$ project onto all indices $`l\ne0`$ for which $`|e^{il\Delta}-1|<\eta`$. This includes exact nonzero resonances. Choose $`\eta>0`$ so small that $`Q(P-I)B`$ has norm at most $`1/2`$ in both spaces on $`\operatorname{ran}Q`$, using the Fourier multiplier bound $`\eta`$. Solve
```math
           z+Q(P-I)Bz=-Q V_{f^0}',\qquad z=Qz
```
by the Neumann series. It belongs to $`\mathcal B_\sigma`$ and satisfies $`\|z\|_{\mathcal B}\le C e_n`$. Both the projection and the coefficients in (17) preserve reality and central parity. With $`f=f^0+Lz`$ we now have $`Q V_f'=0`$ and the zero Fourier coefficient vanishes by periodicity. Also $`\|Lz\|_{H^1}\le C e_n`$, and its first angular derivative has absolute Fourier norm in phase bounded by $`C e_n`$. This proves the first two bounds in (15), as well as $`\|V_f'\|_{\mathcal B}\le C e_n`$. Solve $`(P-I)v'=V_f'`$ on the remaining indices by division by multipliers of modulus at least $`\eta`$, setting the other coefficients to zero. This gives the third bound and an analytic zero-mean $`v'`$. Its periodic primitive solves (12) by taking means. $`\square`$

### 4. Completing the sharp comparison

Fix $`n`$ in the label set of (4) or its scalar variant. Choose the phase $`\zeta`$ in Lemma 2 so the real functional
```math
        \Lambda_n(g)=\operatorname{Re}(\bar\zeta\,c_n(g))
```
annihilates $`H_\theta`$. This is possible for a single complex number, including zero. The functional already annihilates $`\mathcal E`$, and $`\Lambda_n(f^0)=1/2`$. By (15) and the uniform $`H^1\to L^2`$ bound of $`T_+`$, $`\Lambda_n(f)\ge1/4`$ if $`e_n`$ is below a fixed positive threshold. From (10) we deduce
```math
          \operatorname{dist}_X(f,\mathcal E+\mathbb R H_\theta)
                                       \ge c\,w_n/n .               \tag{18}
```
In the same-width case $`f`$ is odd under a half turn, so $`h_\epsilon=H+\epsilon f`$ has the required widths. The sole unconstrained translations cannot absorb (18). In the oriented scalar problem the same argument subtracts $`\mathcal E`$.

For the rotated scalar problem,
```math
 \liminf_{\epsilon\to0}
   \frac{\inf_\psi\operatorname{dist}_X((h_\epsilon)_\psi,\mathcal E)}
             {|\epsilon|}
       \ge\operatorname{dist}_X(f,\mathcal E+\mathbb R H_\theta).
```
Indeed, rotating the comparison instead of the table is an isometry. A sequence realizing a bounded ratio gives, after projecting out translations, approximants $`a H(\cdot-\psi)`$ converging to $`H`$. The mean forces $`a\to1`$ and even $`a-1=O(|\epsilon|)`$. Compactness and the unique axes imply $`\psi\to0`$ modulo $`\pi`$. Then $`\psi=O(|\epsilon|)`$ modulo $`\pi`$ by the nonzero derivative of this orbit (the ellipse is not a circle). The first-order expansion gives the claimed lower bound. This argument is at fixed parameters, sufficient for taking the infimum in (3); the lower constant in (18) was already uniform.

The rotated deficit is at most the oriented one. Therefore Lemmas 1 and 2 and (18) imply in each case
```math
                     C_X(b,\rho)\le C\, n^2 e_n^2/w_n^2
```
whenever $`e_n`$ is small enough. The remaining labels cause no problem: $`n/w_n`$ has a positive lower bound by $`r\le1`$, and $`C_X`$ is uniformly bounded above. Here is a test that stays uniformly bounded in quotient even when restricted to arbitrarily small neighborhoods of the ellipse.

Make $`\eta`$ in Lemma 2 smaller if needed. On the compact rectangle $`|e^{i\Delta}-1|`$ and $`\max\{|e^{3i\Delta}-1|,|e^{5i\Delta}-1|\}`$ have strictly positive minima, since $`3,5`$ are coprime. Thus outside $`Q`$ we have the four real harmonics of orders $`1,l`$, for some $`l=3`$ or $`5`$. Let $`P_0`$ denote their projection. Choose a real $`L^2`$ unit vector $`z_0`$ in this four-dimensional span perpendicular to all
$`P_0(2s_0\ell)'_x`$, $`\ell\in\mathcal T_1`$. Take $`f=L(z_0+z)`$, solving
```math
          z+Q(P-I)Bz=-Q(P-I)Bz_0,\qquad z=Qz.
```
Exactly as in Lemma 2 this gives a centrally odd analytic direction satisfying (12), with $`\|v'\|_\infty+\|\mathcal A f\|_\infty\le C`$. Its distance to translations in $`X`$ is uniformly bounded below: $`P_0(2s_0 f)'_x=z_0`$, and this finite projection after differentiation is bounded from $`X`$ to $`L^2`$ by smoothness of its test functions. The odd distance is unchanged by rotations and cannot be canceled by any even component. Lemma 1 applied as $`\epsilon\to0`$ gives the asserted uniform test. This proves Theorem A. $`\square`$

**Two checks on the criterion.** For $`\rho=p/q`$ in lowest terms, as $`n\to\infty`$ we have $`|1-\chi_n|\asymp1`$ except on the class $`n\equiv q/2\bmod q`$ for even $`q`$. On that class it is comparable to $`1/n`$ by [L, (25)]. Thus away from exact resonances the directional estimates hold up to $`H^1`$ if $`q`$ is odd or divisible by four, and up to $`L^2`$ if $`q\equiv2\bmod4`$; for the scalar versions every even denominator has the latter loss.

For irrational $`\rho`$, there are arbitrarily large **odd** $`n`$ with $`\|n\rho-1/2\|_{\mathbb R/\mathbb Z}\le C/n`$. Indeed take adjacent continued fraction convergents of $`2\rho`$. Their numerator-denominator vectors form a basis modulo two. One of the two vectors or their sum has both entries odd, and each of the three choices has error $`|2n\rho-p|\le4/n`$ by the convergent inequalities, with $`p`$ its numerator. As both denominators tend to infinity this gives the claim. By (6) and [L, (25)], $`e_n=O(1/n)`$ there. The first row of (5) follows from (4).

### 5. Second variation at a Diophantine mark

Here is a more precise local statement, independent of the upper-bound construction. Suppose that $`|e^{il\Delta}-1|\ge c |l|^{-a}`$ for some $`a,c>0`$ and all nonzero integers $`l`$. For a fixed smooth real direction $`f`$ solve (12) by Fourier series. The polynomial bound gives smooth solutions for every smooth zero-mean right side.

Write $`l(x)=l_H(x,x+\Delta)`$ and $`\kappa(x)=\partial_{xy}l_H(x,x+\Delta)>0`$. With $`\mathcal J`$ the positive quarter turn set
```math
 \begin{split}
    b_f(x)&=\frac{\mathcal A f(x)}{l(x)}
                    \mathcal J w(x)\cdot X_H'(x+\Delta)-v'(x+\Delta),\\
    a_f&=\frac{\langle b_f/\kappa\rangle}{\langle1/\kappa\rangle},
    \qquad d_f(x)=(b_f(x)-a_f)/\kappa(x),\\
    R_f(x)&=\frac{|\mathcal A f(x)|^2}{2l(x)}
                    +\frac{(b_f(x)-a_f)^2}{2\kappa(x)} .
 \end{split}                                                       \tag{19}
```
Then
```math
   \mathscr L_\rho(H+\epsilon f)
         =\mathcal W(H+\epsilon f)+\epsilon^2\langle R_f\rangle
                              +O_f(|\epsilon|^3).                  \tag{20}
```
This is a directional expansion of the actual maximal average, not a claim about Fréchet differentiability in (2).

*Proof.* In Lemma 1 modify the primitive to
```math
             G_{h_\epsilon}+\epsilon(v+a_f x)+\epsilon^2 v_2,\qquad
               (P-I)v_2=R_f-\langle R_f\rangle .
```
For the resulting calibrated edge function the graph value is
```math
     c_H+\epsilon(\langle V_f\rangle-a_f\Delta)
       +\epsilon^2\left(\frac{|\mathcal A f|^2}{2l}-(P-I)v_2\right)
       +O_f(|\epsilon|^3),
```
by expansion of the chord norm in its fixed orthonormal frame. The $`y`$ derivative at the graph is $`\epsilon(b_f-a_f)+O_f(\epsilon^2)`$, since the derivative of the unit chord direction at zero perturbation is $`(\mathcal A f/l)\mathcal J w`$ and the tangential speed variation cancels $`G_f'`$. Its second $`y`$ derivative there is $`-\kappa+O_f(|\epsilon|)`$ by (14). Thus the unique maximizing endpoint is $`x+\Delta+\epsilon d_f(x)+O_f(\epsilon^2)`$ and the maximum value is
```math
         c_H+\epsilon(\langle V_f\rangle-a_f\Delta)
                      +\epsilon^2\langle R_f\rangle+O_f(|\epsilon|^3).
```
The expansions are uniform in $`x`$ for fixed data by strict concavity and smoothness on a fixed graph neighborhood. Summing gives the desired upper bound since the affine primitive term adds back $`\epsilon a_f\Delta`$.

For the reverse bound, $`\langle d_f\rangle=0`$ by the choice of $`a_f`$. Solve $`(P-I)\zeta=d_f`$ smoothly. The increasing reparametrization $`\psi(x)=x+\epsilon\zeta(x)`$ has
```math
     \psi(x+\Delta)=\psi(x)+\Delta+\epsilon d_f(\psi(x))+O_f(\epsilon^2).
```
Thus each calibrated edge between these reparametrized phases attains the displayed maximal value to $`O_f(|\epsilon|^3)`$, by the expansion at the maximizer. Use rational approximations to the phase step as in [L, §2], now applied after $`\psi`$; the limiting mean chord length gives a lower bound for $`\mathscr L_\rho`$. The increment of the primitive averaged in the original phase is still exactly $`\rho`$ times its period increment, since $`\psi(x)-x`$ is periodic. This yields the matching lower bound. $`\square`$

In (19) the second nonnegative term is the price of optimizing the vertices. Dropping it without controlling the cohomological equation (12) would not give the upper bound in Theorem A.

### 6. Shrinking targets in the rotation parameter

We prove the needed measure law to account for the shifted centers and the odd-label restriction. Uniformly on each compact rectangle, [L, (23), (25)] give
```math
     \mathcal F_n=n\rho-\tfrac12+O(1/n),\qquad
     \partial_\rho\mathcal F_n=n+O(1/n),\qquad
             c/n\le-\partial_b\mathcal F_n\le C/n                 \tag{21}
```
for sufficiently large $`n`$. Indeed the leading term of $`\Gamma_n`$ is $`n^{-1}\partial_j\log\vartheta_1(j)`$, whose coefficient has strictly negative $`T`$ derivative by the series in [L, (25)], while $`T_b>0`$.

Let $`N=2^i`$ and consider the block $`N\le n<2N`$. Fix $`b`$. In any compact interval interior to $`(0,1/2)`$, consider the roots $`\rho_{n,k}(b)`$ of $`\mathcal F_n=k`$ from [L], for odd $`n`$ in the block. For any sequence $`0<u_i\le1/10`$, the limsup of the intervals of radius $`u_i/N^2`$ around these roots has full measure in the interval when $`\sum_i u_i=\infty`$. If the sum converges, the limsup has measure zero even using all labels. The latter claim follows at once since the block has $`O(N^2)`$ centers.

**Proof in the divergent case.** In each fixed subinterval $`J`$ of the interior there are at least $`c|J|N^2`$ distinct reduced fractions
```math
          \frac{2k+1}{2n}\in J,\qquad n\ \text{odd},\quad N\le n<2N
                                                                    \tag{22}
```
for all large $`N`$, with $`c`$ independent of $`J`$. Before reduction the count is $`(3/4)|J|N^2+O(N)`$. If an odd $`d\ge3`$ divides both numerator and denominator, the count is at most $`(3/4)|J|N^2/d^2+O(N/d+1)`$ by summing over odd multiples of $`d`$ and a single congruence class of $`k`$ modulo $`d`$. Sum over $`3\le d\le2N`$, $`d`$ odd. The sum of inverse squares is less than one, and the total error is $`O(N\log N)`$. This proves the bound. The reduced fractions are separated by at least $`1/(16N^2)`$.

For (22) the corresponding roots exist for large $`N`$ and differ from the fractions by $`O(N^{-2})`$ by (21), using a slightly larger compact interval. For each block choose a maximal $`N^{-2}`$-separated subset of the root centers in the original compact interval. Each fixed open subinterval $`J`$ of its interior contains between $`c_1|J|N^2`$ and $`c_2|J|N^2`$ selected centers eventually, with constants independent of $`J`$. Indeed use (22) in the middle half of $`J`$. Each such fraction lies within $`C/N^2`$ of a selected center, and only boundedly many fractions can correspond to one center by separation.

Write $`E_i`$ for the union of intervals of radius $`u_i4^{-i}`$ on this selected set. For each $`J`$, eventually
```math
   |J\cap E_i|\asymp |J|u_i,\qquad
   |J\cap E_i\cap E_l|\le C|J|u_l\,(u_i+4^{i-l})\quad(l>i).
```
For the second bound, there are $`O(|J|4^i)`$ relevant earlier intervals and each meets at most $`O(1+u_i4^{l-i})`$ later ones, again by separation. Apply Cauchy–Schwarz to the sum of the indicators on $`J`$ over any sufficiently late finite range. Its integral is at least $`c|J|\sum u_i`$, and its squared $`L^2`$ norm is at most $`C|J|((\sum u_i)^2+\sum u_i)`$. Taking arbitrarily long ranges and then arbitrarily late tails gives $`|J\cap\limsup E_i|\ge c'|J|`$. By the Lebesgue density theorem the limsup has full measure. This proves the measure law.

By (21), on compact subintervals a center radius $`u_i4^{-i}`$ is equivalent up to constants to
```math
               n\|\mathcal F_n\|_{\mathbb R/\mathbb Z}<u_i.        \tag{23}
```
One may enlarge the original compact intervals slightly to avoid endpoints. In particular, with $`u_i=1/(i\log(i+1))`$ for large $`i`$, (23) holds up to a fixed factor infinitely often almost everywhere, with **odd** labels. With $`u_i=i^{-\alpha}`$ for any $`\alpha>1`$ it holds only finitely often almost everywhere, even using all labels and any fixed multiplicative constant. The exact zero sets are countable for fixed $`b`$. This proves (5) by (4) and the preceding check on irrational marks. To take simultaneous exponents, use countably many rational $`\alpha>1`$ decreasing to one for the convergent side, the one divergent sequence for $`\alpha=1`$, and the monotone comparison of weights. Any $`H^{-s}`$ with $`s>0`$ is weaker than $`X_{0,2}`$.

### 7. Why a typical rotation gives dense exact axis ratios

Fubini gives (5) for almost every $`\rho`$ at almost every $`b`$. For the simultaneous assertion, fix a full-measure set of rotations for which the divergent conclusion at the end of §6 holds at every $`b`$ in a countable dense subset of $`(0,1)`$. Fix such a rotation. For each compact subinterval of the axis-ratio line, (21) gives uniform Lipschitz bounds in $`b`$ for the functions
```math
                       n\|\mathcal F_n\|_{\mathbb R/\mathbb Z}.
```
Their lower limit over odd labels is zero on the dense set, hence zero everywhere by the bound. For instance, compare with one nearby point of the dense set before taking the lower limit. Thus (4) fails to give any positive $`L^2`$ constant at **every** axis ratio, and its upper bound shows that no such geometric estimate exists.

The lower derivative bound in (21) is equally important. Along any sequence realizing this zero lower limit at an interior $`b`$, vary $`b`$ in a slightly larger compact interval. The corresponding equation $`\mathcal F_n(\rho,b_n)\in\mathbb Z`$ has a root with
```math
                  |b_n-b|\le C n\|\mathcal F_n(\rho,b)\|_{\mathbb R/\mathbb Z}.
                                                                    \tag{24}
```
This follows by monotonicity and the intermediate value theorem; the quantity on the right tends to zero. Conversely, proximity to a root bounds the last scaled distance by $`C|b_n-b|`$. For each odd label such a root gives an actual non-elliptic analytic same-width partner by [L, Theorem A]. Each level for each label has at most one root by [L, (23)], so the set is countable and dense and the roots with arbitrarily high labels remain dense. This proves Theorem B. It also explains why this conclusion does not follow by reversing the quantifiers in mere density of exceptional rotations at a fixed ellipse.

### 8. Dimension and category

We use the following one-dimensional form of [Beresnevich and Velani, Theorem 2, p. 977](https://annals.math.princeton.edu/wp-content/uploads/annals-v164-n3-p06.pdf#page=7). For a sequence of intervals of radii $`r_i\to0`$, if replacing those radii by $`r_i^d`$, $`0<d<1`$, gives full Lebesgue limsup measure locally, then the original limsup has infinite Hausdorff $`d`$-measure in every interior subinterval. The statement on a compact interval follows either from their Theorem 3 or by translating copies of the interval to tile the line: use copies numbered $`-i,\ldots,i`$ at the $`i`$th step, so that radii still tend to zero and in each tile interior only that tile matters in the limit.

**Horizontal sections: fixed $`b`$.** Work on compact subintervals of the rotation axis. By (4) and (21), excluding countably many exact roots, failure of $`H^{-s}`$ implies infinitely many intervals of radii $`C2^{-i(2+s)}`$ around the roots in block $`i`$. Indeed the necessary small quantity along a subsequence is $`n^{1+s}\|\mathcal F_n\|_{\mathbb R/\mathbb Z}`$. There are $`O(4^i)`$ roots per block, which gives the dimension upper bound by summing powers of the radii. For the reverse let $`d=2/(2+s)`$ and take the **odd** root intervals of radii
```math
               r_i=2^{-i(2+s)}[i\log(i+1)]^{-1/d}.
```
Membership in infinitely many forces failure by (4). The $`d`$-powers of the radii are precisely the divergent sizes from §6. Mass transference proves the stronger infinite-measure conclusion at dimension $`d`$. For $`X_{0,\alpha}`$ with $`\alpha>1`$ use instead $`r_i=4^{-i} i^{-\alpha-1}`$. Any power $`d<1`$ with $`d>0`$ eventually exceeds the divergent sizes, giving dimension one. Nullity was proved in §6.

**Vertical sections: fixed typical $`\rho`$.** Restrict temporarily to compact intervals $`I`$ of rotations and $`J`$ of axis ratios interior to the parameter rectangle. For a fixed $`\rho`$ count the roots in $`J`$ with multiplicity of their labels, allowing all labels of block $`i`$, and denote this count by $`M_i(\rho)`$. Then
```math
                        \int_I M_i(\rho)\,d\rho\le C_{I,J}.         \tag{25}
```
Indeed each curve for frequency $`n`$ meeting this rectangle has slope $`O(n^{-2})`$ over the part in it by (21), in the coordinates $`\rho_{n,k}(b)`$. By monotonicity this part is an interval. There are $`O(n)`$ levels per frequency, so the sum of their projected lengths in the rotation direction is $`O(1/n)`$. Summing over the block proves (25). Finitely many low blocks may be absorbed in the constant.

By integration of nonnegative series, for almost every fixed $`\rho`$ we have $`\sum_i M_i(\rho)i^{-a}<\infty`$ for every $`a>1`$, using countably many exponents decreasing to one. Use all pairs of compact intervals with rational endpoints. By (24), outside countably many exact roots, failure for $`X_{0,\alpha}`$ requires infinitely many root neighborhoods of radii $`C i^{-\alpha}`$, and failure for $`H^{-s}`$ requires infinitely many of radii $`C2^{-is}`$. We may enlarge $`J`$ slightly when counting. Summing powers gives upper bounds $`1/\alpha`$ and zero respectively.

For the vertical logarithmic lower bound use the divergent conclusion at the end of §6 and Fubini on the parameter rectangle. For almost every fixed $`\rho`$, almost every $`b`$ lies infinitely often in neighborhoods of odd-label roots of size $`C/[i\log(i+1)]`$ by (24). Constants can be chosen uniformly on compact rectangles. For $`d=1/\alpha`$ apply mass transference there to the radii
```math
                   r_i=(C/[i\log(i+1)])^{1/d}.
```
Membership infinitely often gives $`i^\alpha n\|\mathcal F_n\|_{\mathbb R/\mathbb Z}\to0`$ along a subsequence by (21), so it forces failure for the actual geometric estimate. This proves the claimed infinite $`d`$-measure. The full-measure prerequisites used here are independent of $`\alpha,s`$, so the dimension statements hold simultaneously.

**Category.** In each of the two sections under discussion the exact roots of arbitrarily high odd labels are dense by [L, Theorem A] or §7. For every positive integer $`a`$ and every cutoff $`n_0`$ the union, over odd $`n>n_0`$, of the open sets
```math
                  n^{1+a}\|\mathcal F_n\|_{\mathbb R/\mathbb Z}<1/n
```
is dense. Intersect these unions over $`a,n_0`$ and delete all the countably many exact roots, including the even labels. The remaining set is dense residual by the Baire theorem. Criterion (4) precludes any $`H^{-s}`$ estimate there for finite $`s>0`$. In particular the zero-dimensional set in the vertical result is nonempty in every interval. This completes Theorem C. $`\square`$

**Interpretation.** The directional data in (1) fix the entire width function. The estimate controls a weighted norm of the odd part left after subtracting translations. The typical logarithmic threshold concerns that geometric estimate for the maximum, not pointwise recovery from a noisy derivative or a claim about reconstructing a table from one length alone.
