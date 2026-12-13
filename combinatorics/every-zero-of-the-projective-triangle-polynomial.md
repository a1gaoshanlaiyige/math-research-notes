# Every zero of the projective triangle polynomial

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 给射影平面的每个单侧三角形乘一个复权。把所有含 $`2m`$ 个面的简单三角剖分加起来，得到一个 $`m+3`$ 次多项式。它的大多数零点贴在同一条闭曲线内侧，但恰有三个逃到指数远处。更微妙的是，离正实临界点最近的一对并不是模最小的一对。前者由两相共存决定，后者偏到第 $`m^{1/3}`$ 量级的角格上。甚至在整数尺寸 $`m`$ 间抽样，最小两对的模间距与穿过临界圆的计数误差会给出两个独立的均匀变量。

## 1. Results

Let $`A`$ count the simple one-sided triangular circuits of a simplicial triangulation of the projective plane. Count each circuit once. The polynomial is

```math
 Z_m(u)=\sum_{T:\,2m\ {\rm faces}}\frac{u^{A(T)}}{|\operatorname{Aut}T|},
```

over isomorphism types. Weighting rooted flags equally gives the same zeros, since that multiplies the polynomial by $`12m`$. Use the following notation from [The projective triangle polynomial](the-projective-triangle-polynomial.md), denoted [P], and [Two windows before the triangle jump](two-windows-before-the-triangle-jump.md), denoted [W]:

```math
 \begin{gathered}
 \rho=27/256,\quad v=z(1+v)^4,\quad v(0)=0,\quad
 P(z)=1-\frac{1-v}{(1+v)^2(1-v-v^2)},\\
 u_*=\frac{40}{13}=\frac1{P(\rho)},\qquad
 G(s)=u_*P(\rho s),\quad U(s)=\frac{u_*}{G(s)},\qquad
 \mathcal C=U(\{|s|=1\}),\\
 \mu=\frac{459}{130},\qquad \tau=\frac{486}{65}\sqrt{\frac32},\qquad
 a=\frac{3\tau}{4\sqrt\pi},\qquad c=\frac{(3/2)^{1/4}}{32\Gamma(3/4)} .
 \end{gathered}                                                       \tag{1}
```

In the positive real model $`u_*`$ is the jump point for the limiting fraction $`A/m`$. We use natural logarithms and the principal complex logarithm, denoted by $`\operatorname{Log}`$, on its usual cut plane unless another branch is specified.

**Theorem 1 (individual zeros).** For all sufficiently large $`m`$ the $`m+3`$ zeros are simple. Put $`R_m=(2^m/(2m))^{1/3}`$. Exactly three zeros escape:

```math
       R_m\omega+5-m+O(m^2/R_m),\qquad \omega^3=-1 .                \tag{2}
```

The other $`m`$ lie inside the $`C^1`$ Jordan curve $`\mathcal C`$. There is one for each

```math
 \phi\in\Phi_m=\{\,(2j+1)\pi:-m\pi<(2j+1)\pi\le m\pi,\ j\in\mathbb Z\,\}.
```

That zero is $`u_\phi=U(\exp(B_\phi/m))`$, with the continuation from inside the unit circle cut along $`[1,\infty)`$. Uniformly, putting $`M=\frac12\log m,\ J_\phi=M+|\phi|`$,

```math
 \begin{split}
  \Re B_\phi&=\min\{M+\log J_\phi,\tfrac54\log m\}+O(1),\\
  |\Im B_\phi-\phi|&\le\pi/2+o(1).
 \end{split}                                                        \tag{3}
```

An explicit approximation (9) below has error $`o(1)`$ in $`B_\phi`$, hence $`o(1/m)`$ in $`u_\phi`$. In particular the normalized zero measure converges weakly to the image under $`U`$ of normalized arc length on the unit circle. There is one negative real zero for even $`m`$ and two for odd $`m`$.

For fixed odd multiples $`\phi`$ of $`\pi`$, write $`L_0=\log M+\log(\mu/a)`$. Then

```math
   B_\phi=M+L_0+i\phi+
     \frac{L_0-\tfrac52+i\phi}{M}
       +O_\phi((\log M)^2/M^2),\qquad
   u_\phi/u_*=1-\mu B_\phi/m+O((M/m)^{3/2}).                        \tag{4}
```

The pair $`\phi=\pm\pi`$ is closest to $`u_*`$ in Euclidean distance.

A conformal image of a uniform phase also occurs for the random allocation model of [Burda, Johnston and Kieburg, (3), (5), (17) and following](https://arxiv.org/pdf/2411.02967#page=3). Here the chamber series appears with a cyclic factor $`1/(4j)`$ at count $`j`$, a separate unrefined contribution at zero count, and a correction of degree $`m+3`$ rather than $`m`$. We will count and locate all zeros directly, not infer individual locations from a limit measure.

To describe the innermost zeros put

```math
 r=m^{1/3},\qquad L=\tfrac56\log m+\log(\mu/a),\quad
 t=\tau/\sqrt2,\quad \nu=-481437/16900,
```

```math
 \begin{split}
 J(q)&=-\mu\log q+tq^{3/2},\qquad
 q_0=\left(\frac{2\mu}{3t}\right)^{2/3}=(289/2187)^{1/3},\\
 H_m(q)&=-\frac{\mu\pi}{2q}
    +t\sqrt q\left(1+\tfrac32(L+\log q+\pi/2)\right)+\nu q^2 .
 \end{split}                                                        \tag{5}
```

Thus $`J`$ is strictly convex with minimum at $`q_0`$. Let $`Q_m>q_0`$ solve $`J(Q_m)=\mu L`$, and put

```math
    d_m=r q_0-\frac{H_m'(q_0)}{J''(q_0)},\qquad
    e_m=r Q_m-\frac{H_m(Q_m)}{J'(Q_m)}.                              \tag{6}
```

**Theorem 2 (radial effects).** For the least modulus $`h_1`$,

```math
 m\log(h_1/u_*)=-\mu L+J(q_0)+H_m(q_0)/r+o(1/r).
```

The minimizing conjugate pairs occur at positive phases nearest to $`d_m`$ up to $`o(1)`$ in distance from $`d_m`$, and their negatives. In particular the absolute arguments of these zeros are asymptotic to $`\mu q_0 m^{-2/3}`$. For the number $`N_m`$ strictly inside the critical circle $`|u|=u_*`$,

```math
   N_m=2\#\{\phi\in\Phi_m:0<\phi<e_m+o(1)\}
      \sim \frac1{\pi}\left(\frac{5\mu}{6t}\right)^{2/3}
                     m^{1/3}(\log m)^{2/3}.                         \tag{7}
```

The $`o(1)`$ in the cutoff denotes a single real sequence. A statement without this qualification would require resolving possible near-ties with the phase grid.

Let $`h_2`$ be the second modulus, counting each nonreal conjugate pair as one entry, with equal moduli retained. For $`m`$ uniform over the integers from any sufficiently large fixed integer to $`n`$, as $`n\to\infty`$,

```math
 \left(m^{5/3}\log(h_2/h_1),\quad N_m-e_m/\pi\right)
 \ \Longrightarrow\
 \mathrm{Unif}[0,2\pi^2J''(q_0)]\ \otimes\ \mathrm{Unif}[-1,1].      \tag{8}
```

In particular, outside a set of sizes of natural density zero there is a unique minimizing conjugate pair. There is no randomness imposed on the zeros except through the integer size.

## 2. The phase formula and its geometry

Let $`V(u)`$ be the explicit rational function [P, (12)], not the power-series parameter $`v`$. Set

```math
 \begin{split}
 \mathcal B(u)&=-\frac{2057\sqrt{3/2}}{4374\sqrt\pi}
                   +\frac{\sqrt{3/2}}{48\sqrt\pi}V(u),\\
 \mathcal A_m(\lambda)&=4c m^{-5/4}
     +m^{-3/2}\mathcal B\!\left(\frac{u_*}{1+\lambda}\right),\\
 \lambda(B)&=G(\exp(B/m))-1,\qquad u(B)=\frac{u_*}{1+\lambda(B)} .
 \end{split}
```

Use two explicit logarithms:

```math
 \begin{split}
  B^0_\phi &=i\phi-\operatorname{Log}\mathcal A_m(\lambda(M+i\phi)),\\
  B^1_\phi &=i\phi-\operatorname{Log}
       \left(\mathcal A_m(\lambda(B^0_\phi))+
           \frac{5a\mu}{2m^{5/2}\lambda(B^0_\phi)^2}\right).
 \end{split}
```

We prove

```math
              B_\phi=B^1_\phi+
            O\left(\frac{\log J_\phi}{J_\phi^2}+m^{-1/2}\right) .    \tag{9}
```

The following two specializations illustrate the change of scale. If $`\phi/m^{3/4}\to y_0\in\mathbb R\setminus\{0\}`$, then

```math
 B_\phi-i\phi-\tfrac54\log m\ \longrightarrow\
                  -\operatorname{Log}(4c+a/(i\mu y_0)).
```

If $`|\phi|\asymp m`$, then

```math
 B_\phi-i\phi=\tfrac54\log m-\log(4c)
     -\frac{\mathcal B(U(e^{i\phi/m}))}{4c\,m^{1/4}}+O(m^{-1/2}).
```

Both follow by substitution using the facts below. In contrast, the first phases have leading real displacement only $`\frac12\log m`$.

### Geometry of the chamber map

The function $`G`$ extends to a slit disc $`|s|<1+\epsilon,\ s\notin[1,1+\epsilon)`$, including boundary limits on the two sides. Indeed [W, §2] gives continuation away from one and a convergent expansion in $`\sqrt{1-s}`$ there. In particular

```math
  G(s)=1-\mu(1-s)+\tau(1-s)^{3/2}
                   -\frac{62451}{2600}(1-s)^2+O(|1-s|^{5/2}).
                                                                    \tag{10}
```

To check the quadratic coefficient, use $`w=(1-3v)/(1+v)`$. Then $`1-s=w^2(18+8w+w^2)/27`$, and $`G(s)-1+\mu(1-s)=81(40-59w)w^3/650+O(w^5)`$.

In fact $`G`$ is univalent on the closed unit disc, with nonvanishing derivative even at one in the limiting sense. Differentiation and cancellation give

```math
 P'(z)=\frac{(1+v)^2(2-v^2)}{(1-v-v^2)^2},\qquad
 \frac{P(z)}z=(1+v)^2\left(2-\frac{v^2(1+v)}{1-v-v^2}\right).
```

Write $`b=|v|\le1/3`$, using nonnegativity of the inverse coefficients. For $`b\le0.3`$, an upper bound for $`|\arg P'|`$ is
$`2\arcsin(0.3)+\arcsin(0.045)+2\arcsin(0.39)<1.46`$.
For $`b\ge0.3`$, the inequality $`|1+v|^2\ge\sqrt{0.3/\rho}`$ implies $`\Re v\ge0.28,\ |\Im v|\le0.181`$. Now the bound
$`2\arctan(0.181/1.28)+\arcsin(1/18)+2\arcsin(4/9)<1.3`$
suffices. Thus the derivative has positive real part; integrate along a segment.

Also $`|P(z)/z|>1.6`$. For $`b\le0.1`$ use the lower bound $`0.81(2-0.011/0.89)`$; above it use $`\sqrt{0.1/\rho}(2-4/15)`$. Hence

```math
           \max_{\mathcal C}|u| < 32/5,\qquad
           \min_{\mathcal C}|u|=u_* .
```

The strict upper inequality keeps the correction of [W] regular. The minimum is attained only at $`s=1`$ by positivity and span one. These facts also give the claimed $`C^1`$ Jordan curve with nowhere vanishing velocity. Complex conjugation preserves it and by injectivity its only real points are $`U(\pm1)`$.

### Separation of the two background terms

The one singularity of $`\mathcal B(u)`$ near the curve is described by

```math
       \mathcal B(u_*/(1+\lambda))=\frac a\lambda+O(1),              \tag{11}
```

with analytic remainder. Indeed in $`12(E(z,u)-E(z,1))`$ from [P, (2)] the singular term in the coefficient of $`(1-z/\rho)^{3/2}`$ is $`3\tau/\lambda`$, from $`-3\log(1-G(z/\rho)/(1+\lambda))`$; compare [P, (14)]. The rest is regular for $`|u|<32/5`$.

For the next estimates allow $`B`$ to have $`\Re B`$ between $`M-2`$ and $`2\log m`$ and $`|\Im B-\phi|\le5/2`$. The slit is avoided even for the first phases. By (10), univalence and compactness,

```math
 \begin{gathered}
 |\lambda(B)|\asymp J_\phi/m,\qquad
 |\lambda'(B)|=O(1/m),\\
 |\mathcal A_m(\lambda(B))|\asymp m^{-5/4}+m^{-1/2}/J_\phi,\qquad
 \left|\frac{d}{dB}\operatorname{Log}\mathcal A_m(\lambda(B))\right|
                         =O(1/J_\phi).                              \tag{12}
 \end{gathered}
```

For the lower bound, if $`\lambda\to0`$, then $`\lambda=\mu B/m+O(|B/m|^{3/2})`$, so $`\Re\lambda/|\lambda|\ge-o(1)`$. The pole term and $`4c m^{-5/4}`$ cannot cancel. For $`\lambda`$ away from zero the latter dominates. This proves also the argument bound $`\pi/2+o(1)`$ in absolute value for $`\mathcal A_m`$. Differentiation of (11) gives the derivative bound.

Consequently $`B^0_\phi`$ satisfies (3), its closed disc of radius $`1/3`$ lies in the allowed range, and

```math
                    B^0_\phi-(M+i\phi)=O(\log J_\phi).
```

For this last estimate note that when the first entry in the minimum in (3) ceases to be the smaller one, $`\log J_\phi`$ is already of order $`\log m`$. By (12) the background changes by a relative $`O((\log J_\phi)/J_\phi)`$ between the starting point and that disc.

## 3. A coefficient estimate through the crossing

Write $`F_m=4m\rho^m Z_m`$. We need the estimate

```math
 F_m(u(B))=e^{-B}+\mathcal A_m(\lambda)
  +\frac{5a\mu}{2m^{5/2}\lambda^2}
  +O\left((J_\phi^{-2}+m^{-1/2})\,|\mathcal A_m(\lambda)|\right),
                     \qquad\lambda=\lambda(B),                      \tag{13}
```

uniformly on the discs $`|B-B^0_\phi|\le1/3`$. The first contribution comes from a simple logarithm whose branch point moves toward the fixed singularity. The crossing of the positive axis must be treated with care: as a parameter approaches this axis, extracting the moving term by analytic continuation alone can lead to a nonuniform estimate.

By [W, (10)] write

```math
 E(\rho s,u)=E(\rho s,1)
       +\tfrac14\log(1-P(\rho s))+J_{\rm reg}(\rho s,u)
       -\tfrac14\log(1-G(s)/(1+\lambda)).
```

For $`|u|\le U_0<32/5`$ with $`U_0`$ chosen above $`\max_{\mathcal C}|u|`$, the first three terms after applying $`4m[s^m]`$ give

```math
     4c m^{-5/4}+m^{-3/2}\left(\mathcal B(u)-a/\lambda\right)
                            +O(m^{-7/4}).                           \tag{14}
```

Here and in (14) the difference is continued through $`\lambda=0`$. Indeed the unrefined series obeys $`12z^2E_z(z,1)=R(z)`$, with [Hidden involutions, §6](hidden-involutions-and-integer-corrections.md) giving, for $`h=1-z/\rho`$,

```math
 R(z)=211/6912-\tfrac{81}{512}(3/2)^{1/4}h^{1/4}
                   +\tfrac{2057}{6912}\sqrt{3/2}\,h^{1/2}+O(h^{3/4}).
```

Take $`[s^{m+1}]R(\rho s)/(3\rho)`$. The other two regular terms have no $`h^{1/2}`$ term by [W, §2]. The $`h^{3/2}`$ coefficient is read from [P, (14)] by removing the moving logarithm; multiplication by $`4/\Gamma(-3/2)`$ gives its coefficient in (14). These are convergent local expansions in fixed slit neighbourhoods, so the error follows by ordinary [singularity transfer](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf), uniformly also for complex $`u`$ in this compact set.

### 3.1. Away from the positive axis

Put $`T=\exp(B/m)`$. First suppose $`|\phi|\ge\delta m`$, with any fixed $`\delta>0`$. The function

```math
       H_T(s)=\frac{1-G(s)/G(T)}{1-s/T}
```

with its removable value at $`s=T`$ is analytic and bounded away from zero on a common sufficiently small enlargement of the closed unit disc slit at one. Otherwise a limiting pair $`T,s`$ on the original disc would violate injectivity or nonvanishing of $`G'`$. The logarithm is chosen zero at $`s=0`$; its bound on slightly smaller slit discs follows by compactness and continuous local choice, also at the two lips of the slit. Thus

```math
    -m[s^m]\log(1-G(s)/G(T))=T^{-m}-m[s^m]\log H_T(s).
```

The singular coefficient of $`-\log H_T`$ at power $`h^{3/2}`$ is $`\tau/\lambda`$. Hence the right side is $`e^{-B}+a m^{-3/2}/\lambda+O_\delta(m^{-5/2})`$, proving (13) here.

### 3.2. Approaching along either side

Now take $`200\log m<|\phi|<\delta m`$ with $`\delta`$ small. Both $`T-1`$ and $`\lambda`$ have arguments within $`1/4`$ radian of $`\operatorname{sgn}(\phi)\pi/2`$. The same factorization is valid uniformly. To see this near one, in the same half-plane use $`G'(s)\to\mu`$ and the segment between $`s,T`$. In opposite half-planes,

```math
                 |s-T|\gg |s-1|+|T-1|,
```

and (10) gives the required estimate on the divided difference. Hence $`H_T`$ stays near $`\mu`$ as both variables tend to one, also up to the slit. Outside that small neighbourhood use compactness as before. The logarithm is uniformly bounded: locally near one its branch is obtained by approaching along the real segment below one, and elsewhere use the nonzero continuous limit at $`T=1`$.

On the two lips, with $`s=1+x\pm i0,\ 0<x<\epsilon`$,

```math
      G(T)-G(1+x\pm i0)
        =\lambda-\mu x+O(x^2)\mp i\tau x^{3/2}(1+O(x)).
```

The real-series remainder $`O(x^2)`$ is common to both sides. Since $`|\lambda-\mu x|\gg|\lambda|+x`$, the upper minus lower jump of $`-\log H_T`$ equals

```math
   2i\tau x^{3/2}\left(\lambda^{-1}+\mu x\lambda^{-2}\right)
          +O\left(\frac{x^{5/2}}{|\lambda|}
                     +\frac{x^{7/2}}{|\lambda|^3}\right).           \tag{15}
```

Indeed expand the log ratio in the odd part and expand $`1/(\lambda-\mu x)`$ by a two-term identity with remainder, not by assuming $`x<|\lambda|/\mu`$. The cubic log error is $`O(x^{9/2}/(|\lambda|+x)^3)`$; the two branches have no winding discrepancy since their difference tends to zero at the endpoint and stays small.

Deform the coefficient contour to the slit. Multiply (15) by $`m(1+x)^{-m-1}/(2\pi i)`$ and integrate; the outside arc is exponentially small. The two main terms use

```math
 m\int_0^\epsilon x^b(1+x)^{-m-1}\,dx
                =\Gamma(b+1)m^{-b}(1+O_b(m^{-1})).
```

Thus the moving part gives

```math
 e^{-B}+\frac{a}{m^{3/2}\lambda}+
       \frac{5a\mu}{2m^{5/2}\lambda^2}
        +O\left(\frac{m^{-5/2}}{|\lambda|}
                 +\frac{m^{-7/2}}{|\lambda|^3}\right).
```

This and (14) prove (13). We record a useful extension of this argument. For $`200\log m\ll|\phi|=o(m)`$ in the sense $`|\phi|/\log m\to\infty`$, the calculation of $`F_m(u(B))-e^{-B}`$ applies throughout

```math
                           |B-i\phi|\le |\phi|/10 .                  \tag{16}
```

The two tilted arguments still stay within $`1/4`$ of the imaginary direction; (12) there holds with $`J_\phi\asymp|\phi|`$, as the pole term still makes an angle bounded away from $`\pi`$ with the constant. No absolute estimate of $`e^{-B}`$ was used.

### 3.3. Within logarithmically many phases

For $`|\phi|\le200\log m`$ use $`\beta=\operatorname{Log}(1+\lambda)`$, $`b=m\beta/\mu`$. On the chosen discs (10), (12) give

```math
    b=B+O(m^{-1/2}(\log m)^{3/2}),\qquad
    \Re b=M+\log M+O(1),\qquad |b|=O(M).
```

We can sum the logarithm directly with complex phases. Let $`S_j`$ be the sum of $`j`$ independent positive integers with probability generating function $`G`$, as in [W, (13)]. The moving contribution to $`F_m`$ is

```math
                   \sum_{j\ge1}e^{-\beta j}\frac mj\Pr(S_j=m).
```

For $`j\le m/(2\mu)`$ apply [W, (20)]. The two sums in $`1,j-1`$, extended to infinity, are $`1/\lambda,1/\lambda^2`$ with the geometric weight. Absolute errors, estimated with $`\Re\beta`$, yield

```math
           a m^{-3/2}\left(\lambda^{-1}
                          +\frac{5\mu}{2m\lambda^2}\right)
                      +O(m^{-1/2}/M^3).
```

Indeed the $`(j/m)^2`$ relative remainder costs $`O(m^{-1/2}/M^3)`$, the $`m^{-1/2}`$ one less, and the extended tails have the additional exponential decay $`e^{-\Re b/2}`$ up to polynomial factors in $`M`$.

Between $`m/(2\mu)`$ and $`0.95m/\mu`$ use [W, (19)] to get $`O(m^{-1/2}e^{-\Re b/2})`$. From there to $`m/\mu-m^{9/10}`$ the sum is $`O(m^{-7/20}e^{-0.95\Re b})`$, by summing $`(m-\mu j)^{-5/2}`$ with prefactor $`m`$. These are smaller than the previous error.

In the band $`|j-m/\mu|\le m^{9/10}`$ the multiplier is $`e^{-B}(1+O(m^{-1/10}\log m))`$. The unweighted sum here is $`1+O(m^{-7/20})`$: [W, (15)] at $`\rho`$ gives $`1+O(m^{-1/2})`$ in total, and the same upper-deviation estimate bounds the loss on the left. For the right loss use $`G(e^{-x})=\exp(-\mu x+O(x^{3/2}))`$ and exponential Markov with $`x=m^{-1/3}`$, giving exponential decay in a positive power of $`m`$. Thus the dense band supplies $`e^{-B}`$ up to $`O(m^{-1/2}/M^3)`$, since $`|e^{-B}|\asymp m^{-1/2}/M`$. This proves (13) at all remaining phases.

## 4. Counting and separating the roots

On each circle $`|B-B^0_\phi|=1/3`$, (12)–(13) give a perturbation of

```math
               e^{-B}+\mathcal A_m(\lambda(M+i\phi))
```

by $`O((\log J_\phi/J_\phi+m^{-1/2})|\mathcal A_m(\lambda(M+i\phi))|)`$. The displayed function divided by its constant term is $`1-\exp(-(B-B^0_\phi))`$. Rouché's theorem gives a single simple zero with $`B_\phi=B^0_\phi+O(\log J_\phi/J_\phi+m^{-1/2})`$. At the zero, take the logarithm of (13) with the phase fixed by the disc. Replacing $`B_\phi`$ in its two background terms by $`B^0_\phi`$ now costs a relative $`O(\log J_\phi/J_\phi^2+m^{-1/2})`$ by (12) and differentiation of the explicit correction. This proves (9).

The lifted phases are distinct modulo $`2\pi m`$ by the argument bound of (3). Their images are distinct as well. Indeed any collision along a subsequence would converge to equal arguments of the boundary parametrization by univalence. Away from one there is a local inverse. Near one the derivative tends to $`\mu`$ for $`G`$, so the segment argument works on either side of the cut separately. Between sides the imaginary parts of $`G`$ have opposite signs: by (10) the linear term has size $`\gg|\phi|/m`$ in that component, with error $`O((J_\phi/m)^{3/2})=o(|\phi|/m)`$ as $`|\phi|/m\to0`$. These arguments also give nonzero derivative in the $`B`$ coordinate.

All these images lie strictly inside $`\mathcal C`$. The unit disc maps by $`U`$ to the exterior, with a pole at zero. Outward radial displacements of size $`h>0`$ from the circle, avoiding the cut, give displacements
$`h e^{i\theta}U'(e^{i\theta})+o(h)`$, uniformly in the starting angle $`\theta\ne0`$, by (10) and continuity of the derivative up to the crossing. This first term points along the inward normal of length bounded below times $`h`$. A compact regular $`C^1`$ Jordan curve separates uniformly in such cones, by covering it by finitely many local graph charts with slope smaller than any prescribed positive constant after rotation. Use (3) with $`h=e^{\Re B_\phi/m}-1`$. The weak convergence in Theorem 1 follows from uniform proximity to $`U(e^{i\phi/m})`$, once the three remaining zeros are located.

### The closest pair

For any phase with $`|\phi|=O(M)`$, (13) at the zero gives

```math
 B_\phi=i\phi+M+\log(\mu/a)+\operatorname{Log}B_\phi
                       -\frac5{2B_\phi}+O(M^{-2}).                   \tag{17}
```

Indeed $`\lambda=\mu B_\phi/m+O((M/m)^{3/2})`$, and $`4cm^{-5/4}`$ and the analytic part of (11) have negligible size relative to $`m^{-1/2}/M`$. The branch is the one fixed in (9). For fixed $`\phi`$, a substitution into (17) gives (4).

If a bounded root competes with $`\phi=\pi`$ in distance to $`u_*`$, it approaches $`u_*`$ and must have $`|\phi|=O(M)`$ by the unique preimage and the nonzero linear term at one. In this range $`m|u_\phi/u_*-1|/\mu=|B_\phi|+o(M^{-2})`$. Thus

```math
   |B_\phi|\le M+L_0+O(\log M/M).
```

By (3) we first have $`\Re B_\phi=M+O(\log M)`$, and taking real parts in (17) gives $`M+L_0+O(\log M/M)`$ also as a lower bound. Use both bounds in (17) again:

```math
   \Re B_\phi=M+L_0+(L_0-\tfrac52)/M
                      +O((\log M)^2/M^2).
```

Hence the squared real parts differ from that for $`\pi`$ by $`o(1)`$. Comparison of squared moduli and (4) force $`|\Im B_\phi|\le\pi+o(1)`$, so only $`\phi=\pm\pi`$ qualify.

## 5. Three outliers

The coefficient of $`u^{m+3}`$ is $`1/2`$ by [P, Theorem 1]. The next coefficient, for $`m\ge9`$, is

```math
                         [u^{m+2}] Z_m=2m-\tfrac{15}2 .
```

To check it, the $`i=2`$ numerator $`Z_2(v)`$ of [P, (11)] starts $`6v^{11}-156v^{12}+O(v^{13})`$; this is obtained in the appendix algorithm there by also reading the coefficient at $`(12,0)`$ when the loop index is 2. With $`j=m+2`$ use $`v=z+4z^2+\cdots,\ x=z+2z^2+\cdots,\ d=z+3z^2+\cdots,\ y=1+z+\cdots`$. In $`12j[u^j]E`$ the contribution at degree $`m`$ is $`6j(2j-25)`$ from $`i=2`$ plus $`12j(j+1)`$ from $`i=1`$. Division gives the claim.

For $`u=R_m w,\ 1/2\le|w|\le2`$, [W, (22)] bounds the remaining correction terms by $`O(m^2 |u|^{m+1})`$. Indeed the coefficient at $`10<j\le m+1`$ is $`O(m^{m+3-j})`$; the finitely many smaller indices have at most exponential growth in $`m`$. The other contribution, from $`-\frac14\log(1-uP)`$, has leading coefficient $`2^m/(4m)`$ and next coefficient $`m`$ times this, since $`P=2z(1+2z+\cdots)`$. Its coefficient $`k`$ positions below the top divided by the leading one is at most $`(Cm)^k`$: apply Cauchy's bound at $`|z|=1/m`$ to $`(P/(2z))^{m-k}`$, absorbing $`m/(m-k)\le k+1`$ for $`k<m`$. Consequently

```math
  \frac{Z_m(u)}{u^m\,2^m/(4m)}
        =1+\frac m u+w^3\left(1+\frac{4m-15}u\right)
                                    +O(m^2/R_m^2).
```

Rouché about each cube root of $`-1`$ gives three simple zeros. Substitution of the leading displacement gives (2); the derivative of $`1+w^3`$ at each root is nonzero. Together with the $`m`$ zeros of §4 this exhausts the degree. Conjugation pairs phases of opposite sign modulo $`2\pi m`$, so only for odd $`m`$ does the phase $`m\pi`$ give a real root. One of the outliers is always real, and the positive coefficients exclude nonnegative roots for large $`m`$ (the constant term is positive by [W, Theorem 1]). This finishes Theorem 1.

## 6. A finer angular scale

We need a smooth interpolation of the real moduli, not just an error small compared with the separation of two complex zeros. Fix small $`\epsilon_0>0`$ and large $`C_0<\infty`$, independent of $`m`$. Throughout the interval

```math
              \epsilon_0\le q\le C_0(\log m)^{2/3}
```

there is a real analytic function $`D_m(q)`$ agreeing with $`m\log|u_\phi/u_*|`$ when $`\phi=r q\in\Phi_m`$, with

```math
          D_m(q)=-\mu L+J(q)+H_m(q)/r+o(1/r).                      \tag{18}
```

The error and its first two derivatives are $`o(1/r)`$ uniformly on the indicated interval.

To construct it put

```math
        W_m(B)=F_m(u(B))-e^{-B}.
```

This definition is an exact subtraction, not a truncation of the exponential. In the discs (16), for $`\phi=rq`$ in the stated interval, the proof of (13) applies without requiring an odd multiple of $`\pi`$. Uniformly on smaller concentric discs,

```math
 W_m(B)=\frac{a}{m^{3/2}\lambda(B)}
       \left(1+\frac{5\mu}{2m\lambda(B)}+o(1/r)\right).
                                                                    \tag{19}
```

In fact the relative constant term is $`O(m^{1/4}|\lambda|)=O(m^{-5/12}(\log m)^{2/3})`$; the other errors in (13) are smaller than $`1/r`$ as well. The leading term has argument close to $`-\pi/2`$ up to a fixed small tolerance. Thus $`\operatorname{Log} W_m`$ is analytic with derivative $`O((rq)^{-1})`$ by (19) and Cauchy's estimate on smaller discs. In particular the equation

```math
                        B=i r q-\operatorname{Log}W_m(B)             \tag{20}
```

has a unique solution in $`|B-i r q|\le 10\log m`$ by contraction, since the logarithm is $`O(\log m)`$ there with magnitude less than $`2\log m`$ for large $`m`$. This construction works also for complex $`q`$ in a fixed sufficiently thin neighbourhood of the entire real interval: use (16) centred at $`i r\Re q`$, shrinking the neighbourhood compared with $`\epsilon_0`$. Iteration gives a holomorphic solution there. When $`r q`$ belongs to the phase grid it is precisely $`B_\phi`$ by §4. Define $`D_m=-m\Re\operatorname{Log}G(e^{B/m})`$ for real $`q`$.

For the expansion write $`B=i r q+D`$. By (10),

```math
 \begin{split}
  m\lambda(B)&=\mu B+\tau(-iq)^{3/2}+O((1+\log m)^3/r),\\
  m\operatorname{Log}G(e^{B/m})&=\mu B+
                \tau(-B/r)^{3/2}+\nu B^2/m+o(1/r).
 \end{split}
```

Here $`\nu=-62451/2600+\mu/2-\mu^2/2`$. Inserting (19) into (20), with $`D_0=L+\operatorname{Log}(iq)`$, gives

```math
           D=D_0+\frac{D_0+\tau(-iq)^{3/2}/\mu-5/2}{i r q}
                                      +o(1/r).                      \tag{21}
```

The remainders are uniform on the fixed complex neighbourhood by the displayed expansions: the omitted log Taylor terms are $`O((1+\log m)^C/r^2)`$ for a fixed exponent $`C`$, besides the error from (19).

Now for positive $`q`$, $`\tau(-iq)^{3/2}=-t(1+i)q^{3/2}`$. The real part of the correction in (21), multiplied by $`r`$, is $`\pi/(2q)-t\sqrt q/\mu`$. On expanding $`\tau(-B/r)^{3/2}`$, the next term is $`-3\tau(-iq)^{1/2}D_0/(2r)`$. Taking negative real parts gives (18) with exactly (5). The uniform complex neighbourhood and Cauchy's estimate, before taking those real parts, give the asserted derivative control.

## 7. The minimum, the crossing and the arithmetic of size

We first locate all candidates using both (3) and (18). For phases with $`|\phi|/m`$ bounded away from zero, the moduli are above $`u_*`$ by compactness and (1). For $`\phi>0,\ \phi=o(m)`$ with $`\phi\gg\log m`$ and $`\phi/\log m\to\infty`$, (10) gives

```math
       m\log|u_\phi/u_*|=
            -\mu\Re B_\phi+(t+o(1))(\phi/r)^{3/2}.
```

Consequently all phases above $`C_0 r(\log m)^{2/3}`$ are outside the circle for sufficiently large $`C_0`$. Below $`\epsilon_0 r`$, the same expression with the second term replaced by $`O((J_\phi/r)^{3/2})`$ suffices. These phases are all inside the circle. They cannot contribute either of the two least moduli when $`\epsilon_0`$ is sufficiently small: by (3) their log modulus on this scale is at least

```math
                  -\mu L+\mu\log(1/\epsilon_0)-O(1)
```

for all sufficiently large $`m`$, whereas several phases near $`r q_0`$ give $`-\mu L+J(q_0)+o(1)`$. The negative phases follow by symmetry.

On the interval of (18), $`D_m`$ is strictly convex for large $`m`$: the positive second derivative of $`J`$ is bounded below by a constant times $`(1+\log m)^{-1/3}`$, and $`H_m''/r`$ is negligible against it. There is one minimum, with abscissa

```math
              q_0-\frac{H_m'(q_0)}{rJ''(q_0)}+o(1/r).
```

Indeed first bound the shift by $`O((\log m)/r)`$ near $`q_0`$, then use the derivative form of (18) once more. There is one crossing of zero on the interval, at

```math
                Q_m-\frac{H_m(Q_m)}{rJ'(Q_m)}+o(1/r).
```

Here $`Q_m\sim(\mu L/t)^{2/3}`$, $`J'(Q_m)\asymp\sqrt{Q_m}`$; substitution of the indicated approximation in (18) leaves $`o(1/r)`$ by Taylor expansion, since the corrections grow at most as powers of $`\log m`$ before division by $`r`$. The end signs were just checked. This proves (7).

The two smallest grid values occur within bounded phase distance of the continuous minimum by convexity and by inspecting the two grid neighbours on each side. For bounded such distances, Taylor expansion about the true minimum $`q_m^\circ`$ gives

```math
 r^2\big(D_m(\phi/r)-D_m(q_m^\circ)\big)
                 =\tfrac12 J''(q_0)(\phi-d_m)^2+o(1).
```

This proves the minimum formula, including the nearest-phase statement; (10) gives the argument. Put $`\Delta_m=\operatorname{dist}(d_m,\pi+2\pi\mathbb Z)`$. The two least distances on this grid are $`\Delta_m,2\pi-\Delta_m`$, with multiplicity. Taking the two least values in the Taylor estimate (which does not require resolving a tie) gives

```math
              m^{5/3}\log(h_2/h_1)
               =2\pi J''(q_0)(\pi-\Delta_m)+o(1).                    \tag{22}
```

Finally $`(d_m,e_m)`$ is jointly equidistributed modulo $`2\pi`$. Here are details to keep track of the slowly varying corrections. Extend both formulas (6) to real $`m`$. Their first derivatives are asymptotic respectively to $`q_0 m^{-2/3}/3`$ and $`Q_m m^{-2/3}/3`$, and their second derivatives to $`-2 q_0 m^{-5/3}/9`$ and $`-2 Q_m m^{-5/3}/9`$. Indeed $`J'(Q_m)Q'_m=5\mu/(6m)`$, so $`m Q'_m=O(Q_m^{-1/2})`$ and differentiating once more gives $`m^2 Q''_m=O(Q_m^{-1/2})`$. The differentiated corrections in (6) are $`O(m^{-j}(1+\log m)^C)`$ at orders $`j=1,2`$ by these bounds.

For a fixed nonzero integer pair $`b,d`$, put $`f=b d_m+d e_m`$ as a real function of size. Its first derivative has eventually constant sign, monotone absolute value decreasing to zero, and $`m|f'(m)|\to\infty`$, since $`Q_m\to\infty`$. Thus the average of $`\exp(i f(m))`$ tends to zero. To see this directly, replacing the sum by its integral costs $`o(n)`$ by $`f'\to0`$, and integration by parts on the eventual monotone range bounds the integral by $`O(1/|f'(n)|)=o(n)`$. Trigonometric approximation proves equidistribution. Therefore $`\Delta_m`$ and the centered rounding error for the second phase become independent. By (7), except on a set of sizes of density zero that error is

```math
      N_m-e_m/\pi
        =2\left(\left\lfloor\frac{e_m}{2\pi}+\tfrac12\right\rfloor-
                                         \frac{e_m}{2\pi}\right).
```

The exceptional set has density zero since the cutoffs could disagree only within a vanishing distance of the odd phase grid. The two limiting distributions now follow from (22). This proves (8) and Theorem 2. $`\square`$
