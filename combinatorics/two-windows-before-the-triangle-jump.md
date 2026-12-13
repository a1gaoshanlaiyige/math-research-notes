# Two windows before the triangle jump
## A weighted projective plane from zero fugacity to the last three triangles

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 射影平面上有 $`2m`$ 个面的简单三角剖分中，给每个单侧三角圈乘上一个权重 $`u`$。当 $`u`$ 固定，圈数占 $`m`$ 的比例在 $`u_*=40/13`$ 从零跳到 $`130/459`$。但对一张有限的大地图，从左逼近时会先走过两个不同的窗口。先在 $`m^{-1/4}`$ 量级从几乎没有圈过渡到指数分布的一团圈；再在 $`(\log m)/m`$ 量级突然出现线性多个圈，两种典型大小在同一批地图中各占正比例。这个窗口的位置还要再算一项 $`\log\log m`$。从右逼近时，波动从高斯变成不对称的稳定律。最后，即使平均每两张脸已经约有一个圈，要再选出上界中的最后三个圈，权重还需大到指数级。本稿用同一条正系数更新公式证明这一整段变化。

## 1. The law and its scales

Use the conventions of [The projective triangle polynomial](the-projective-triangle-polynomial.md), abbreviated [P]. Maps are simplicial triangulations of the projective plane. For $`2m`$ faces, $`A`$ is the number of one-sided triangular circuits, each counted once. Set

```math
 Z_m(u)=\sum_{M:\,m(M)=m}\frac{u^{A(M)}}{|\operatorname{Aut} M|},
 \qquad Z_{m,j}=[u^j]Z_m(u).
```

For real $`u\ge0`$, weight maps proportionally to the summand, with $`0^0=1`$. Equivalently, weight is $`u^A`$ on flag-rooted maps; their partition function is $`12m Z_m(u)`$. The unweighted count from [Hidden involutions, §6](hidden-involutions-and-integer-corrections.md), or [Two poles on a projective plane, §6](two-poles-on-a-projective-plane.md), is

```math
 \rho^m Z_m(1)=c\,m^{-9/4}(1+O(m^{-1/4})),\qquad
 \rho=\frac{27}{256},\qquad c=\frac{(3/2)^{1/4}}{32\Gamma(3/4)} .
                                                                    \tag{1}
```

Indeed the first nonconstant term of $`12z^2\partial_z\sum Z_m(1)z^m`$ is
$`-\frac{81}{512}(3/2)^{1/4}(1-z/\rho)^{1/4}`$.
We use the constants

```math
 u_*=\frac{40}{13},\qquad
 \mu=\frac{459}{130},\qquad \tau=\frac{486}{65}\sqrt{\frac32},
 \qquad a=\frac{3\tau}{4\sqrt\pi}.
```

Write $`\beta=\log(u_*/u)`$ and $`b=\beta m/\mu`$ for $`u>0`$. Let $`S`$ be the stable variable with characteristic function
$`\exp(\tau(-it)^{3/2})`$, using the principal power. Write

```math
    X=-\mu^{-5/3}S,\qquad
    \Pr(X_h\in ds)=
     \exp\left(hs-\frac{\tau h^{3/2}}{\mu^{5/2}}\right)\Pr(X\in ds),
                         \qquad h\ge0 .
                                                                    \tag{2}
```

In particular $`X_0`$ has the law of $`X`$. Write $`Y`$ for a mean-one exponential, $`N`$ for a standard normal. Continuous variables on the count axis are rounded to the nearest integer. All comparisons of laws below are in **total variation** after this rounding; in particular negligible mass off the true support may be left in the comparison law. Write $`\mathcal L`$ for law and $`\delta_j`$ for unit mass at $`j`$.

**Theorem 1 (approach from below).** Uniformly on each fixed closed interval in $`[0,u_*)`$, $`A=0`$ with probability $`1-O(m^{-1/4})`$, and $`\rho^m Z_m(u)\sim c m^{-9/4}`$. If $`\beta\ge0`$ and $`b`$ is bounded, then

```math
       \rho^m Z_m(u)\sim \frac{e^{-b}}{4m},\qquad
       A\ \text{is approximated by }\ m/\mu+m^{2/3}X.
                                                                    \tag{3}
```

If $`\beta\downarrow0`$ and $`b\to\infty`$, put

```math
 W_0=c m^{-9/4},\qquad
 W_1=\frac{a\,m^{-5/2}}{4\beta},\qquad
 W_2=\frac{e^{-b}}{4m}.
```

Then $`\rho^m Z_m(u)\sim W_0+W_1+W_2`$, and

```math
   \mathcal L(A)\ \text{is approximated by }\
 \frac{W_0\delta_0+W_1\mathcal L(Y/\beta)+
       W_2\mathcal L(m/\mu+m^{2/3}X)}
      {W_0+W_1+W_2}.                                                 \tag{4}
```

None of the one-sided limits here or later requires monotonicity.

There are two changes of dominant size in (4).

* If $`\beta m^{1/4}\to\lambda\in(0,\infty)`$, then $`W_1/W_0\to a/(4c\lambda)`$ and $`W_2`$ is negligible.
* If $`b-\frac12\log m-\log\log m\to\lambda\in\mathbb R`$, then $`W_2/W_1\to\mu e^{-\lambda}/(2a)`$ and $`W_0`$ is negligible.

Between the windows the exponential alone remains; past the second towards $`u_*`$, the stable law alone remains. For instance in the second window the two components have respective sizes of order $`m/\log m`$ and $`m`$. These conclusions concern the count, not yet the geometry of the maps carrying it.

For the right side define

```math
 v=z(1+v)^4,\qquad y=(1-v)(1+v)^2,\qquad
 P(z)=1-\frac{zy}{y-1}.
                                                                    \tag{5}
```

The solution $`v(0)=0`$ is understood, with removable singularities cancelled. For $`u\ge u_*`$ take $`\zeta\in(0,\rho]`$ given by $`uP(\zeta)=1`$. Write

```math
 \mu_\zeta=\frac{\zeta P'(\zeta)}{P(\zeta)},\qquad
 \sigma_\zeta^2=\zeta\frac{d}{d\zeta}\mu_\zeta\quad(\zeta<\rho).
```

**Theorem 2 (approach from above).** Suppose $`u_*\le u=O(1)`$. Then $`Z_m(u)\sim\zeta^{-m}/(4m)`$. If $`-\beta m^{2/3}\to h\in[0,\infty)`$, the approximating variable is

```math
                            m/\mu+m^{2/3}X_h .                      \tag{6}
```

If $`-\beta m^{2/3}\to\infty`$, it is

```math
                    m/\mu_\zeta+
                    \sqrt{m\sigma_\zeta^2/\mu_\zeta^3}\,N.          \tag{7}
```

In particular the limit of $`m^{-1}\log Z_m(u)`$ for fixed $`u`$ is $`-\log\rho`$ up to $`u_*`$ and $`-\log\zeta`$ thereafter. Its derivative in $`\log u`$ jumps by $`130/459`$. The limiting count fraction at the jump itself equals the value from the right, not a mixture.

**Theorem 3 (the last three).** Now let $`u\to\infty`$, with no upper bound. Then

```math
       Z_m(u)\sim \frac{\zeta^{-m}}{4m}+\frac{u^{m+3}}2 .            \tag{8}
```

If $`m/u\to\infty`$ use (7). If $`m/u`$ stays bounded put

```math
             r_m=\frac{2m\,u^3}{2^m}.
```

The approximating law is

```math
           \frac{\mathcal L(m-\operatorname{Poisson}(m/u))
                       +r_m\delta_{m+3}}{1+r_m}.                   \tag{9}
```

In particular at $`u=\lambda(2^m/(2m))^{1/3}`$, fixed $`\lambda>0`$, the only asymptotically occupied counts are $`m`$ and $`m+3`$, in ratio $`1:\lambda^3`$.

For comparison, stable count fluctuations in the dense regime of Gibbs partitions are studied by [Stufler, §1 and Theorem 3.1](https://arxiv.org/pdf/2204.06982#page=1). See also [Banderier, Kuba, Wagner and Wallner](https://doi.org/10.4230/LIPIcs.AofA.2024.7) for phase changes in weighted composition schemes. Our input is not just one composition: the zero count has its own singular exponent and a separate correction supplies the three additional triangles. We give the varying-weight argument directly.

## 2. A positive part and its error

Define $`d=y-1,\ x=d/y,\ w=u-1`$. By [P, (2)],

```math
 \sum_{m} Z_m(u)z^m =
       E(z,1)+\frac14\log(1-P)
            -\frac14\log(1-uP)+J(z,u),
 \qquad
 J=\frac{L(v,w)}{120(1-wd)^3},\quad 1-wd=y(1-ux).                 \tag{10}
```

Here $`E(z,1)=\sum_m Z_m(1)z^m`$, and $`L`$ is the fixed polynomial of [P]. We use only its degree 13 in $`w`$, its regularity statement in [P, §6], and for (8) its high-coefficient formula in [P, (11)]. The two series $`P=2z+4z^2+O(z^3)`$ and $`x=z+2z^2+O(z^3)`$ are nonnegative by [P, §2]. At $`\rho`$ their values are $`P_*=13/40`$ and $`5/32`$. On $`0<z\le\rho`$ we have

```math
        P-x=\frac{v(1-2v)}{(1-v)(1+v)^2(1-v-v^2)}>0.             \tag{11}
```

This also proves existence and uniqueness of $`\zeta`$ together with strict increase of $`P`$.

We record carefully the uniform error available from this input. The branch $`v`$ is analytic in a dented neighbourhood of the closed disc of radius $`\rho`$, excluding an exterior cone at $`\rho`$. Indeed on the positive interval it tends to $`1/3`$; its power series has strictly positive coefficients in every positive degree by inversion. Monotone iteration from zero gives convergence up to $`\rho`$. Thus $`|v|<1/3`$ on the rest of the boundary. The implicit derivative fails only at $`1/3`$, where the inverse has a square-root expansion. In particular the denominators in $`P,x`$ after cancellation, involving $`1\pm v,1-v-v^2`$, are harmless. With $`H=1-z/\rho`$, [P, §6] gives

```math
                 P/P_*=1-\mu H+\tau H^{3/2}+O(H^2).               \tag{12}
```

For any fixed $`u_*<U<32/5`$, $`J`$ is regular as a function of $`v,u`$ near $`v=1/3,\ |u|\le U`$ and everywhere needed for transfer: on the closed $`z`$-disc this uses $`|x|\le5/32`$, and we may shrink the dented neighbourhood uniformly. By [P, §6], the $`v`$-derivative at $`1/3`$ vanishes for $`0\le u\le1`$, since both the difference there and the logarithmic term have this property. The derivative is a rational function of $`u`$, so vanishes throughout. Thus $`J`$ has no $`H^{1/2}`$ term. The same is true for $`\log(1-P)`$ by (12).

Consequently

```math
 \rho^m[z^m]J(z,u)=O_U(m^{-5/2}),\qquad
 \rho^m[z^m]\log(1-P)=O(m^{-5/2}) .
```

Here and below we use ordinary [singularity transfer](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf): subtract the integral powers and use the binomial estimate on the half powers. Uniformity also follows from the same contour, since all expansions are convergent on common neighbourhoods for the compact parameter set. Applied to (12) this gives the positive integer law

```math
    q_\ell=\Pr(\xi=\ell)=\rho^\ell[z^\ell]P(z)/P_*,
    \quad q_\ell=a\ell^{-5/2}(1+O(\ell^{-1})),\qquad
    \mathbb E\xi=\mu .                                               \tag{13}
```

Its span is one. For independent copies write $`S_j=\xi_1+\cdots+\xi_j`$ (the unindexed $`S`$ in (2) is not a sum).

By Cauchy's bound on $`|u|=U`$ for the error, uniformly for $`0<u\le U'<U`$ we get an estimate in the sum of absolute masses over $`j`$:

```math
 \rho^m Z_{m,j}u^j =
 \rho^m Z_m(1)\mathbf1_{j=0}
 +\mathbf1_{j\ge1}\frac{e^{-\beta j}}{4j}\Pr(S_j=m)
 +\epsilon_{m,j},\qquad
               \sum_j|\epsilon_{m,j}|=O_{U,U'}(m^{-5/2}).           \tag{14}
```

No positivity of the rational correction is needed. In particular the error can be summed before any limiting law is used.

## 3. A renewal normalization and the local laws

For $`0<\zeta\le\rho`$ let $`\xi_\zeta`$ have generating function

```math
        G_\zeta(s)=\frac{P(\zeta s)}{P(\zeta)} .
```

Its mean and variance are $`\mu_\zeta,\sigma_\zeta^2`$, allowing infinite variance at $`\rho`$; at zero extend by $`G_0(s)=s`$. Denote independent sums by $`S_{j,\zeta}`$. We need a uniform normalization for the measures

```math
          D_{m,\zeta}(j)=\frac{m}{j}\Pr(S_{j,\zeta}=m),\quad j\ge1 .
```

They vanish for $`j>m`$. We claim

```math
    \sum_j D_{m,\zeta}(j)
       =[s^{m-1}]\frac{G_\zeta'(s)}{1-G_\zeta(s)}=1+o(1)           \tag{15}
```

uniformly on $`0\le\zeta\le\rho`$. The identity follows by differentiating the logarithm. The probabilities are bounded by $`C\ell^{-5/2}`$ uniformly, using $`P(\zeta)\ge2\zeta`$. Thus on $`|s|\le1`$

```math
        G_\zeta'(s)=\mu_\zeta+O(|1-s|^{1/2})
```

by splitting the derivative series at $`|1-s|^{-1}`$. Integration on a segment gives the corresponding remainder $`O(|1-s|^{3/2})`$ in $`G_\zeta`$. After subtracting $`1/(1-s)`$, the quotient in (15) is $`O(|1-s|^{-1/2})`$, since $`\mu_\zeta\ge1`$. Away from one the denominators are uniformly separated from zero by continuity and positive mass at 1. The boundary differences form a compact set in $`L^1`$ by dominated convergence; radial passage gives their coefficient integrals. The Fourier coefficients tend to zero uniformly by a finite net and the Riemann–Lebesgue lemma. This proves (15). At $`\rho`$ the error is $`O(m^{-1/2})`$ directly from (12) by transfer.

### 3.1. Critical and tilted stable laws

The characteristic function of $`(S_j-\mu j)/j^{2/3}`$ tends to $`\exp(\tau(-it)^{3/2})`$ by (12). This continuous limit is a characteristic function, integrable with exponential decay in the Fourier variable, giving a bounded continuous density $`f`$ for $`S`$. In fact

```math
 \sup_{k\in\mathbb Z}\left|
    j^{2/3}\Pr(S_j=k)- f\left(\frac{k-\mu j}{j^{2/3}}\right)\right|
       \longrightarrow0 .                                         \tag{16}
```

Indeed $`|G_\rho(e^{it})|\le e^{-c_1|t|^{3/2}}`$ for small $`t`$, with $`c_1>0`$, and it is strictly less than one uniformly on the remaining compact arcs by span one. Fourier inversion after rescaling gives (16). For $`r\ge0`$, substitution of $`e^{-r/j^{2/3}}`$ in (12) gives the limit $`e^{\tau r^{3/2}}`$ for the negative exponential moment; the same estimate at $`2r`$ gives uniform integrability. Hence $`\mathbb E e^{-rS}= e^{\tau r^{3/2}}`$, verifying (2).

For $`j=m/\mu+s m^{2/3}`$ with $`s`$ in a compact interval, (16) gives

```math
         m^{2/3}D_{m,\rho}(j)
           =\mu^{5/3} f(-\mu^{5/3}s)+o(1) .
```

This is the density of $`X`$, of full mass. By (15) the approximation holds in the sum of absolute masses upon rounding: first restrict $`s`$ to a compact interval, then exhaust the line. This compact-interval argument applies to the next local laws as well.

For $`u\ge u_*`$ use $`t=-\log(\zeta/\rho)`$, so $`\log(P(\zeta)/P_*)=\beta`$. Exactly

```math
 D_{m,\zeta}(j)=e^{-tm-\beta j}D_{m,\rho}(j),
 \quad
 \beta=-\mu t+\tau t^{3/2}+O(t^2),\quad
 t=\frac{-\beta}{\mu}+\frac{\tau(-\beta)^{3/2}}{\mu^{5/2}}+O(\beta^2)
                                                                    \tag{17}
```

near zero for the expansions. If $`-\beta m^{2/3}\to h\ge0`$ finite, the multiplier on compact $`s`$-intervals tends to the one in (2). Thus by (15) again we obtain (6) for $`D_{m,\zeta}`$.

### 3.2. Normal and Poisson limits

We next approximate $`D_{m,\zeta}`$ by (7) if $`\zeta<\rho`$ and

```math
                     m^{2/3} t\to\infty,\qquad m\zeta\to\infty .
                                                                    \tag{18}
```

By subsequences it suffices to treat each limiting $`\zeta`$. On compact intervals in $`(0,\rho)`$, the ordinary uniform local central limit theorem follows by Fourier inversion as in (16), with a bounded third moment, nonvanishing variance and uniform span estimate. We detail both ends.

* Near $`\rho`$, differentiation of the convergent expansion (17) gives $`\sigma_\zeta^2\sim (3\tau/4)t^{-1/2}`$; the third absolute centred moment is $`O(t^{-3/2})`$ also by (13). For $`j\asymp m`$, its ratio to $`\sqrt j\,\sigma_\zeta^3`$ tends to zero by (18). Thus the characteristic functions of the centred sums on scale $`\sqrt j\,\sigma_\zeta`$ converge to the standard normal one by Taylor expansion. To justify inversion, on sufficiently small $`|\theta|`$ use

```math
         1-|G_\zeta(e^{i\theta})|^2
                \ \ge\ c_2\theta^2\max(t,|\theta|)^{-1/2}.
```

In the independent-pair expression retain one summand at 1 and the other between a large constant and $`1/\max(t,|\theta|)`$; on this range its mass is at least a constant times $`\ell^{-5/2}`$. This proves the bound using $`1-\cos((\ell-1)\theta)`$. At $`w=\theta\sqrt j\,\sigma_\zeta`$, the $`j`$-th power of the modulus is therefore at most $`\exp(-c_3\min(w^2,|w|^{3/2}))`$: on $`|\theta|>t`$ use $`j^{1/4}t^{3/8}\to\infty`$. The remaining arcs have exponential decay in $`j`$.
* Near zero, $`\mu_\zeta=1+2\zeta+O(\zeta^2)`$, $`\sigma_\zeta^2=2\zeta+O(\zeta^2)`$, by (5). The third absolute centred moment is $`O(\zeta)`$, and retaining the masses at 1 and 2 gives $`1-|G_\zeta(e^{i\theta})|^2\ge c_4\zeta\theta^2`$ for $`|\theta|\le\pi`$. Thus (18) again gives the normal local estimate by inversion.

In all three cases put $`j=m/\mu_\zeta+s\sqrt{m\sigma_\zeta^2/\mu_\zeta^3}`$. The scale tends to infinity and is $`o(m)`$. The standardized argument $`(m-j\mu_\zeta)/(\sqrt j\,\sigma_\zeta)`$ tends uniformly to $`-s`$ for bounded $`s`$; the extra factor $`m/j`$ gives exactly the density normalization on this scale. Now (15) proves the asserted rounded approximation.

If $`m\zeta=O(1)`$ then $`u\to\infty`$, $`2\zeta=1/u+O(u^{-2})`$. For each fixed $`\ell\ge0`$, $`D_{m,\zeta}(m-\ell)`$ differs by $`o(1)`$ from $`\Pr(\operatorname{Poisson}(m/u)=\ell)`$: sum $`m-\ell`$ increments $`\xi_\zeta-1`$, ignoring values at least two with total error $`O(m\zeta^2)`$, and use the binomial formula. Bounded Poisson means and (15) give the approximation in total mass.

## 4. To the left of the jump

For $`b`$ bounded and nonnegative, multiplication by $`e^{-\beta j}\le1`$ gives factor $`e^{-b}(1+o(1))`$ on compact intervals of $`(j-m/\mu)/m^{2/3}`$. Hence (14)–(16) prove (3). When $`b\to\infty`$, however, a local central estimate is not enough. We give the large-deviation estimate also to one further order.

**Lemma 4.** Uniformly when $`1\le j\le m`$ and $`T=m-\mu j\ge m^{9/10}`$,

```math
              \Pr(S_j=m)\le C j T^{-5/2}.                          \tag{19}
```

For $`1\le j\le m/(2\mu)`$,

```math
 \Pr(S_j=m)=a j m^{-5/2}
       \left(1+\frac{5\mu(j-1)}{2m}
                     +O\big((j/m)^2+m^{-1/2}\big)\right).            \tag{20}
```

**Proof.** If a summand reaches $`T/100`$, condition on all the others and use (13) on that one summand, then sum over the $`j`$ choices. Otherwise use exponential Markov with $`\lambda=8\log T/T`$ after restricting each variable to $`\xi<T/100`$. Since truncation cuts off only a positive part of the centred expectation,

```math
 \mathbb E\big[e^{\lambda(\xi-\mu)};\xi<T/100\big]
          \le1+C\lambda^2 T^{1/2}e^{\lambda T/100}.
```

This uses the elementary exponential remainder and (13). The added term times $`j`$ is $`o(1)`$ since $`m\le T^{10/9}`$. The bound is thus $`O(T^{-8})`$ on the all-small event, proving (19).

For (20), $`T\ge m/2`$. Sum the singled-out large-summand contributions. Counting a second such summand in the remaining $`j-1`$ costs at most $`C j m^{-3/2}`$ in conditional summation before the factor $`C m^{-5/2}`$ for the selected summand; this bounds the relative overcount by $`O(m^{-1/2})`$. For the rest $`R=S_{j-1}`$ (empty sum allowed), evaluate the selected mass $`q_{m-R}`$ on $`R\le m-T/100`$ by

```math
 a m^{-5/2}\left(1+\frac{5R}{2m}
                      +O\big((R/m)^2+m^{-1}\big)\right).
```

The implied constant is uniform there. The truncated second moment of $`R`$ at $`m`$ is $`O(j m^{1/2}+j^2)`$ by individual truncation and independence. Discarding $`R>m-T/100`$ from the constant and linear terms costs $`O(jm^{-3/2}+(j/m)^2)`$ in the parentheses: use the second moment if $`R\le m`$, and otherwise the same estimate for sums of individually truncated variables if no summand exceeds $`m`$. On the remaining event, sum over choices of a summand exceeding $`m`$, using (13) for its probability and first tail moment and independence for the others. Thus one may put $`\mathbb E R=(j-1)\mu`$ into the linear term. This proves (20). $`\square`$

We complete Theorem 1. With $`u`$ bounded away from $`u_*`$ on the left, (19) for $`j\le m/(2\mu)`$ and geometric decay for the rest bound the positive-count contribution of (14) by $`O(m^{-5/2})`$. This also covers $`u=0`$ by continuity. Next suppose $`\beta\to0^+`$ and $`b\to\infty`$.

1. For $`1\le j\le 0.95m/\mu`$ use (19). The bound in (14) on the positive term is $`C m^{-5/2}e^{-\beta j}`$. For each fixed $`K`$, (20) shows that uniformly for $`1\le j\le K/\beta`$ that term is $`(1+o(1))a m^{-5/2}e^{-\beta j}/4`$. Here $`1/\beta=o(m)`$. The remaining tail up to $`0.95m/\mu`$ is at most $`C e^{-K}W_1`$. Thus this whole part gives $`W_1`$ times the rounded exponential law up to $`o(W_1)`$ in absolute mass: geometric masses proportional to $`e^{-\beta j}`$, $`j\ge1`$, differ from those of the rounded exponential by $`O(\beta)`$ in sum.
2. If $`b>2\log m`$, the rest is bounded by $`O(m^{-1}e^{-0.95b})=o(W_0)`$ by (15). Here $`W_2=o(W_0)`$ too.
3. Suppose $`b\le2\log m`$. Between $`0.95m/\mu`$ and $`m/\mu-m^{9/10}`$, sum (19) over $`T`$ to bound the mass by $`O(e^{-0.95b}m^{-27/20})=o(W_2)`$. For $`j\ge m/\mu-m^{9/10}`$, the multiplier divided by $`e^{-b}`$ is at most $`\exp(O(bm^{-1/10}))=1+o(1)`$, and converges to one on all bounded standardized intervals. Thus §3.1 gives $`W_2`$ times the rounded stable law up to $`o(W_2)`$.

Together with (1) and the summable error in (14) this proves (4). In fact the first band has the stated relative estimate for the true weights by $`\beta\to0`$. Comparing the sizes gives both windows in §1.

## 5. To the right and out to infinity

First fix $`U_0>u_*`$ finite. In (10), $`0<\zeta\le\rho`$ is bounded away from zero if $`u_*\le u\le U_0`$. On any compact positive interval ending at $`\rho`$, (11) gives a uniform margin $`u x(\zeta)<1`$. For $`u\le U'<32/5`$, with $`U'>u_*`$, (14) after multiplication by $`(\zeta/\rho)^m`$ controls the error. More generally for $`U'\le u\le U_0`$ we have $`\zeta`$ bounded away from $`\rho`$. We may choose $`\eta>0`$ uniformly there with

```math
             (1+\eta)\zeta<\rho,\qquad
             (1+\eta)u\, x((1+\eta)\zeta)<1.
```

Consequently $`J(z,U)`$ is uniformly bounded on $`|z|\le(1+\eta)\zeta,\ |U|\le(1+\eta)u`$. Cauchy's estimate in both variables gives an exponentially small absolute error after scaling by $`\zeta^m`$ and summing in $`j`$ with weights $`u^j`$; the $`u`$-independent terms are harmless. Hence the normalized positive part of (10) always gives

```math
             \zeta^m Z_{m,j}u^j=\frac{D_{m,\zeta}(j)}{4m}
                                    +o_{\ell^1}(m^{-1}),           \tag{21}
```

where $`D_{m,\zeta}(0)=0`$. This proves Theorem 2 via (15)–(18); differentiating $`uP(\zeta)=1`$ gives the derivative $`1/\mu_\zeta`$.

Now allow $`u\to\infty`$. If $`u\le m^2`$, use $`|z|\le3/(4u)`$ and $`|U|\le(11/10)u`$. On this polydisc (10) gives $`J=O(u^{13})`$ because $`x=z+O(z^2)`$ and $`d=z+O(z^2)`$. Also $`2u\zeta=1+O(1/u)`$. Therefore the sum of absolute errors in (21) is exponentially small. In this range the exceptional second term in (8) is negligible. Theorem 3 follows here from §3.

For $`u\ge m^2`$, use the additional input [P, (11)] in precisely the following form. For $`j>10`$ let

```math
 R_{m,j}= Z_{m,j}-\frac{[z^m]P(z)^j}{4j},\qquad
 R_{m,j}=[z^m]\frac{x^{j-1}}{12j}\sum_{i=0}^2
     \binom{j+2-i}{3-i}H_i(z).
                                                                    \tag{22}
```

Each $`H_i`$ is analytic at zero after multiplication by $`z^i`$, with respective leading terms $`36,24z^{-1},6z^{-2}`$. In [P] the corresponding expression is $`Z_i(v)/(d^{13}y^{4-i})`$, where $`Z_i(v)`$ is its numerator polynomial, not our partition function. Thus $`R_{m,j}=0`$ for $`j>m+3`$, $`R_{m,m+3}=1/2`$ for $`m\ge8`$. On $`|z|=1/m`$ we have $`|x/z|^{j-1}=O(1)`$ for $`j\le m+3`$. By (22),

```math
                   |R_{m,j}|\le C m^{m+3-j}\qquad(10<j\le m+3).
```

Indeed each term costs at most $`C j^{2-i}m^{m-j+1+i}`$, vanishing for $`m-j+1+i<0`$. The finitely many $`j\le10`$ terms of the difference, including the entire $`j=0`$ term, are $`O(\rho^{-m})`$ by (1) and (13). It follows that the difference from the positive part equals $`\frac12u^{m+3}\delta_{m+3}`$ with summed absolute error $`O(u^{m+3}m/u)`$ for $`u\ge m^2`$.

By (15) the positive part has mass $`(1+o(1))\zeta^{-m}/(4m)`$; on this last range it is asymptotically at $`m`$. Moreover

```math
       2m\,\zeta^m u^{m+3}
           =\frac{2m u^3}{2^m}(1+O(m/u)).
```

This proves (8)–(9) even if one of the two masses is much smaller than the other. The count fraction alone would not detect this last change.

## 6. What the bulk law misses at the transition

At $`u=u_*`$, convergence to a stable law on scale $`m^{2/3}`$ does not by itself give a variance. It also does not say where the very atypical part of a high moment is located. Put $`D_m=1-\mu A/m`$. For every fixed real $`q>0`$ we have

```math
 \mathbb E|D_m|^q\sim
 \begin{cases}
    \mu^{-2q/3}\mathbb E|S|^q\,m^{-q/3},&0<q<3/2,\\
    \dfrac{a}{3\mu}\,m^{-1/2}\log m,&q=3/2,\\
    \dfrac{a}{\mu(q-3/2)}\,m^{-1/2},&q>3/2 .
 \end{cases}                                                       \tag{23}
```

In particular

```math
               \operatorname{Var} A\sim\frac{2a}{\mu^3}m^{3/2}.
```

Thus the standard deviation is of strictly larger order than the typical fluctuations. For $`q>3/2`$, under reweighting at $`u_*`$ by $`|D_m|^q`$ the **signed** variable $`D_m`$ converges to the law of density $`(q-3/2)s^{q-5/2}`$ on $`0<s<1`$. At $`q=3/2`$ the corresponding law has $`D_m>0`$ with probability tending to one, and $`-\log D_m/\log m`$ on this event converges to the uniform distribution on $`[0,1/3]`$.

Here are the bounds needed for the tails. By (16) the maximum point probability for $`j`$ summands is $`O(j^{-2/3})`$. For $`T=m-\mu j\ge j^{2/3}`$,

```math
 \Pr(S_j=m)\le C j T^{-5/2},
 \qquad
 \Pr(S_j=m)\sim a j T^{-5/2}
              \quad\text{if } T/j^{2/3}\to\infty.                 \tag{24}
```

To prove this, take $`R=T/j^{2/3}`$ and repeat the split at $`T/100`$ from Lemma 4 with $`\lambda=8\log(2+R)/T`$. On the all-small event split the summands in two nearly equal halves. One half must exceed its mean by at least $`T/2`$; estimating that half as in the lemma costs at most

```math
       C(2+R)^{-4}
```

since $`j\lambda^2T^{1/2}e^{\lambda T/100}`$ is bounded for $`R\ge1`$. Bound the required point probability on the other half by $`C j^{-2/3}`$. This is $`O(j T^{-5/2})`$ in combination, and $`o(j T^{-5/2})`$ for $`R\to\infty`$. The case $`j=1`$ is immediate; bounded $`T`$ only requires enlarging constants. On the remaining event two or more designated large summands incur relative cost $`O(jT^{-3/2})=O(R^{-3/2})`$ as in Lemma 4. As $`R\to\infty`$ the sum of the other $`j-1`$ variables differs from its mean by $`o_{\Pr}(T)`$, by tightness on scale $`j^{2/3}`$ from §3.1. Thus the selected large point mass is asymptotically $`a T^{-5/2}`$ in expectation, using (13) and its uniform bound on the selected range. This proves (24).

For $`T\le0`$, necessarily $`j\asymp m`$ when the point probability is nonzero and $`1\le j\le m`$. The same half-sum argument using $`e^{-j^{-2/3}(\xi-\mu)}`$ and (12) gives

```math
          \Pr(S_j=m)\le C j^{-2/3}e^{-|T|/(2j^{2/3})}.             \tag{25}
```

In normalized masses (14), the separate atom and absolute error are $`O(m^{-5/4})`$ and $`O(m^{-3/2})`$ respectively; also $`|D_m|`$ stays bounded by [P, Theorem 1]. The positive part after the multiplier $`4m`$ has mass $`1+o(1)`$. In it the $`T\le0`$ side and the central region $`|T|\le C m^{2/3}`$ contribute $`O_C(m^{-q/3})`$ to the absolute moment by (25) and (15). For $`T\ge K m^{2/3}`$ one sums

```math
                   a\,m^{1-q} T^{q-5/2}                            \tag{26}
```

over $`T=m-\mu j`$ in steps of $`\mu`$, up to bounded factors for $`K\ge1`$, and with relative error tending uniformly to zero as $`K\to\infty`$ by (24). For $`q<3/2`$ the resulting bound yields uniform integrability on the stable scale; for $`q=3/2`$ the sum is logarithmic, and above $`3/2`$ it is a Riemann sum on the macroscopic scale. This gives (23) and both tilted conclusions by restriction of (26) to subintervals. For the variance, the square of the mean deviation is negligible by (23) at $`q=1`$.
