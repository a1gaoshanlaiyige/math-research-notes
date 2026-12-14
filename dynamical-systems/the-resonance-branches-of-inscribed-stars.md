# The resonance branches of inscribed stars
## Strict phase monotonicity, counting, and an exponentially small splitting

*Research draft. Not externally refereed or formally verified. The geometric input is the scalar resonance test in [Which inscribed stars single out an ellipse?](which-inscribed-stars-single-out-an-ellipse.md) and [Odd and even Poncelet spectra](odd-and-even-poncelet-spectra.md), denoted [S] and [P]. No priority claim is made.*

> **导读**　在“加权宽度给出最长多边形周长下界”的椭圆问题里，有些绕数存在无穷多个例外。前文给出的是每个编号是否出现。这次证明：每个合格编号恰好出现一次，并能算出这些例外沿细长椭圆排列的密度。
>
> 不同绕数的例外可能非常接近。比如 $`1/5`$ 和 $`4/11`$ 的主项格点甚至完全相同。把轴比换成对数尺度后，两排点之间只差指数小量。第二项不仅把它们分开，还说明任取有限多种绕数，椭圆够细以后，所有这些编号都不会在同一个轴比上重合。
>
> 单调性的关键是把椭圆函数的相位导数改写成两个离散均值之差，再用区间上热方程的正性区分它们。

### 1. Statements

Fix relatively prime $`0<p<q/2`$. Put $`d=q-2p`$. The comparison in [S] and [P] bounds a maximum inscribed perimeter at winding $`p`$ with $`q`$ edges from below by a weighted average width, with equality on a reference ellipse. A parameter is **exceptional** when the comparison admits equality bodies besides the reference ellipse and its similarities. Write $`b\in(0,1]`$ for the minor-to-major axis ratio of the reference. The circle is nonexceptional. For $`0<m<1`$ put
```math
 \begin{gathered}
 K=K(m),\qquad T=\frac{\pi K(1-m)}{K(m)},\qquad
 \beta=\frac{\pi d}{2q},\qquad
 b=\operatorname{dn}((d/q)K\mid m),\\
 X=\operatorname{arcosh}(1/b),\qquad
 \lambda=\frac{4p}d,\qquad \frac{\pi}{\beta}=2+\lambda .
 \end{gathered}                                                       \tag{1}
```
The Jacobi convention uses parameter $`m`$, not modulus. As $`m`$ increases from zero to one, $`T`$ decreases strictly from infinity to zero and $`X`$ increases strictly from zero to infinity. For $`b`$, use $`b^2=1-m\operatorname{sn}^2((d/q)K\mid m)`$ and the increasing normalized quantile argument of [S, §1]. In that argument, a strictly increasing ratio of densities gives a strictly increasing internal quantile; all the functions are smooth in the open parameter range, and the factor $`m`$ makes $`(b^2)'`$ strictly negative.

For $`N\in\{\tfrac12,1,\tfrac32,\ldots\}`$ let $`j`$ be the least nonnegative residue of $`2Np`$ modulo $`q`$. Set $`\delta=\pi j/q`$. The label is **admissible** if
```math
      0<\delta<\beta-\arctan\left(\frac{\tan\beta}{2N+1}\right).      \tag{2}
```
The scalar input from [S, §§5–6] and [P, §4] is as follows. Use theta functions with argument in radians and nome $`\exp(-T)`$. Determine $`0<y<T/2`$ uniquely by
```math
 N=\Phi_T(y)=-\tfrac12\partial_y\log\vartheta_4(iy),\qquad
 P_N(T)=-\arg\vartheta_3(\beta+iy) .                                 \tag{3}
```
The argument is continued from zero at $`y=0`$. A resonance with label $`N`$ means $`P_N(T)=\delta`$. It occurs at some $`T>0`$ exactly for (2). The exceptional set is the union over labels. At a given parameter, each distinct resonant $`N`$ gives two independent real directions beyond translations and scaling in the parallel-chord kernel. To describe the failures preserving all directional widths, restrict to integer $`N`$.

**Theorem A.** The derivative $`P_N'(T)`$ is strictly positive for all $`T>0`$. This holds even for arbitrary real $`N>0`$, $`0<\beta<\pi/2`$ in the scalar problem (3). Hence each admissible label gives **one** parameter, and its scalar equation has a simple zero there.

**Theorem B.** For a fixed mark and an admissible label put
```math
 h=\frac{2Nd+2j}{q}\in\mathbb Z_{>0},\qquad s_j=\frac jd,\qquad
 X^0=\frac{\pi h}{2\tan(\pi s_j)} .
```
As the label grows, its resonance satisfies, for some $`\sigma>0`$ depending on the mark,
```math
 X^0=X+\left((2+\lambda)X-\cos(2\pi s_j)\right)e^{-\lambda X}
                 +O_{p,q}\left(X e^{-(\lambda+\sigma)X}\right).      \tag{4}
```
For **any fixed finite collection** of distinct reduced marks there exists an $`X_*`$ such that no two different mark-label pairs in that collection have the same $`X>X_*`$. Here different labels of the same mark are included. Consequently all sufficiently thin exceptions of a fixed mark have a parallel-chord kernel of dimension exactly five, including the elementary three.

The number of distinct exceptional axis ratios with $`0<X\le Y`$ is
```math
       \frac{2Y}{\pi d}
           \sum_{1\le j<d/2}\tan\left(\frac{\pi j}{d}\right)
                +O_{p,q}(1) ,\qquad Y\to\infty .                   \tag{5}
```
For failures preserving every directional width, halve the main term when $`d`$ is odd. When $`d`$ is even, keep just the even $`j`$ in the sum with the prefactor unchanged. These statements do not say that two marks have disjoint exceptional sets for all axis ratios. Nor does coincidence of the exceptional parameters alone mean coincidence of the kernel directions.

### 2. A shifted discrete Gaussian

We prove the positivity comparison used in Theorem A. Fix $`T>0`$ and $`0<a<T`$, and write $`t_\ell=2\ell T+a`$ for $`\ell\in\mathbb Z`$.

**Lemma 1.** The shifted Gaussian mean
```math
      M(u)=\frac{\sum_\ell t_\ell e^{-u t_\ell^2}}
                   {\sum_\ell e^{-u t_\ell^2}}
```
is strictly increasing for $`u>0`$.

*Proof.* Put $`x=a/T\in(0,1)`$ and $`\tau=4uT^2`$. For $`Z=\sum_\ell e^{-\tau(\ell+x/2)^2}`$ we have $`M/T=-(2/\tau)\partial_x\log Z`$. We use both theta products, before and after Poisson summation; see [DLMF §20.5](https://dlmf.nist.gov/20.5) and [§20.7(viii)](https://dlmf.nist.gov/20.7#viii). All differentiated series converge locally normally for positive $`\tau`$.

For $`\tau\le4`$, Poisson summation gives $`Z=\sqrt{\pi/\tau}\,\vartheta_3(\pi x/2,\exp(-\pi^2/\tau))`$. Logarithmic differentiation of the product yields
```math
 \frac{M}T=\frac{2\pi\sin(\pi x)}\tau
       \sum_{n\ge1}
       \frac{1}{\cosh((2n-1)\pi^2/\tau)+\cos(\pi x)} .              \tag{6}
```
Each term including the factor $`1/\tau`$ increases strictly with $`\tau`$: at $`w=(2n-1)\pi^2/\tau>2`$, one has $`w\sinh w>\cosh w+1`$ since $`w\tanh(w/2)>1`$.

For $`\tau\ge4`$ the direct product for $`e^{\tau x^2/4} Z`$ gives
```math
 \frac MT=x-2\sum_{n\ge1}
   \left(\frac{1}{e^{\tau(2n-1-x)}+1}
              -\frac{1}{e^{\tau(2n-1+x)}+1}\right).
```
Let $`g(v)=e^v/(e^v+1)^2`$ and $`f(t)=t g(\tau t)`$. Half the derivative of $`M/T`$ with respect to $`\tau`$ is
```math
               \sum_{n\ge1}\{f(2n-1-x)-f(2n-1+x)\}.
```
For $`\tau t\ge2`$, $`f`$ is strictly decreasing since $`f'(t)=g(\tau t)(1-\tau t\tanh(\tau t/2))`$. Thus the derivative is positive if $`\tau(1-x)\ge2`$. Otherwise put $`s=1-x`$. Regroup the displayed sum as
```math
              f(s)-\sum_{n\ge1}\{f(2n-s)-f(2n+s)\}.
```
The first term is at least $`s g(2)>s/10`$. The subtracted sum is bounded above by
```math
       2s\sum_{n\ge1}(8n-2)e^{-(8n-2)}<s/20 .
```
Indeed on each interval $`\tau t\ge8n-2`$ and $`|f'(t)|\le(\tau t)e^{-\tau t}`$ there. The numerical inequality follows by summing the geometric series and its first moment, or using $`e^6>400,\ e^8>2000`$. This proves Lemma 1. $`\square`$

### 3. The interval heat kernel orders the means

For $`0\le\alpha<\pi`$ put
```math
 w_\alpha(t)=\frac1{\cosh t-\cos\alpha},\qquad
       M_\alpha=\frac{\sum_\ell t_\ell w_\alpha(t_\ell)}
                           {\sum_\ell w_\alpha(t_\ell)} .
```
None of the $`t_\ell`$ is zero.

**Lemma 2.** If $`0\le\alpha_1<\alpha_2<\pi`$, then $`M_{\alpha_1}>M_{\alpha_2}`$.

*Proof.* We supply the order argument to specify the direction of the inequality. Let $`H_s(x,y)`$ be the Dirichlet heat kernel on $`(0,\pi)`$ for the operator $`\partial_x^2`$, and define its entrance derivative
```math
 H_s(x,y)=\frac2\pi\sum_{n\ge1}\sin(nx)\sin(ny)e^{-n^2s},
 \qquad h_s(x)=\partial_y H_s(x,0)
               =\frac2\pi\sum_{n\ge1}n\sin(nx)e^{-n^2s}.
```
The kernel is positive in the interior and $`h_s(x)>0`$ there. For example the former follows by positivity and the strong maximum principle, and the latter by the boundary point lemma at $`y=0`$. Equivalently $`h_s`$ is proportional to the negative angular derivative of $`\vartheta_3(x/2,e^{-s})`$, with the sign immediate from its product. At zero, $`h_s'(0)>0`$ by the series.

For $`s_2>s_1>0`$ the ratio
```math
                         h_{s_2}(x)/h_{s_1}(x)                       \tag{7}
```
increases strictly in $`0<x<\pi`$ and is strictly greater there than its limit at zero. Here is a proof via the order-two determinant of the heat kernel, in the spirit of [Karlin and McGregor](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-p.pdf). For $`0<x_1<x_2<\pi`$ and $`0<y_1<y_2<\pi`$,
```math
                   \det(H_s(x_i,y_j))_{i,j=1,2}\ge0 .
```
Indeed, apply the product heat flow to the antisymmetric extension of a nonnegative continuous test function compactly supported in the ordered triangle. The restriction of the solution to that triangle has zero boundary values by antisymmetry and the interval boundary conditions. The maximum principle makes it nonnegative. Its kernel on the triangle is exactly this determinant; testing and continuity prove the assertion. Divide the first column by $`y_1`$ and let $`y_1\downarrow0`$. We find that $`H_{s_1}(x,y)/h_{s_1}(x)`$ is nondecreasing in $`x`$ at each $`y`$. Integrate against $`h_{s_2-s_1}(y)\,dy`$ and use the differentiated semigroup law. This proves nondecrease in (7). Its analyticity and nonconstancy (compare sine coefficients at $`n=1,2`$) give strict increase, and the limit at zero exists by $`h_{s_1}'(0)>0`$.

For $`t\ne0`$ one has the positive mixture
```math
 w_\alpha(t)=\int_0^\infty e^{-u t^2}\,r_\alpha(u)\,du,\qquad
 r_\alpha(u)=\frac{\sqrt\pi}{2}u^{-3/2}
                \frac{h_{1/(4u)}(\alpha)}{\sin\alpha}.              \tag{8}
```
At $`\alpha=0`$ take the derivative limit in the quotient. Indeed
```math
  \frac{\sin\alpha}{\cosh t-\cos\alpha}
          =2\sum_{n\ge1}\sin(n\alpha)e^{-n|t|},\qquad
  e^{-n|t|}
          =\frac n{2\sqrt\pi}\int_0^\infty
                  u^{-3/2} e^{-n^2/(4u)-ut^2}\,du .
```
The latter is the elementary Gaussian integral, for instance by differentiating in $`n`$ the transform with power $`u^{-1/2}`$. Absolute termwise integration, including at the endpoint, follows from $`\sum n e^{-n|t|}<\infty`$ and $`|\sin(n\alpha)/\sin\alpha|\le n`$.

By (7), $`r_{\alpha_2}(u)/r_{\alpha_1}(u)`$ is strictly **decreasing** in $`u`$, since the heat time in (8) is $`1/(4u)`$. Under (8), $`M_\alpha`$ is the average of the **increasing** function $`M(u)`$ from Lemma 1 with density proportional to
```math
                   r_\alpha(u)\sum_\ell e^{-u t_\ell^2}.
```
The sums and integrals can be exchanged by positivity and $`\sum |t_\ell|w_\alpha(t_\ell)<\infty`$. Changing from $`\alpha_1`$ to $`\alpha_2`$ reweights by a strictly decreasing function, giving a strictly smaller average. Explicitly, the covariance of the two opposite monotone functions is strictly negative by integrating their difference product at two independent arguments. This proves the lemma. $`\square`$

### 4. Strict derivative of the resonance phase

Set $`a=T-2y`$ at the solution of (3), so $`0<a<T`$. Define
```math
 x(t)=\frac1{e^t-1},\qquad
 L(t)=\arg(1+e^{-t+2i\beta}),\qquad t>0,
```
using the argument continuous from $`t=+\infty`$. The theta products in [S, (22), (25)] give
```math
 \begin{split}
 N &= x(a)+\sum_{\ell\ge1}\{x(2\ell T+a)-x(2\ell T-a)\},\\
 P_N(T)&=L(a)+\sum_{\ell\ge1}\{L(2\ell T+a)-L(2\ell T-a)\}.
 \end{split}                                                         \tag{9}
```
In fact the two original positive argument lists are $`(2j-1)T-2y`$ and $`(2j-1)T+2y`$ for $`j\ge1`$. With $`\alpha=\pi-2\beta\in(0,\pi)`$ the derivatives are
```math
              x'(t)=-\tfrac12 w_0(t),\qquad
              L'(t)=-\tfrac12\sin(2\beta)\,w_\alpha(t).
```
The implicit solution $`a(T)`$ is analytic by the strict derivative of the first line in $`a`$ and local normal convergence. With $`t_\ell=2\ell T+a`$, differentiating the first line at **fixed** $`N`$ gives
```math
       0=\sum_{\ell\in\mathbb Z}(2\ell+a')w_0(t_\ell),
                    \qquad a-Ta'=M_0.
```
The evenness of the weights accounts for the negative indices. Differentiating the second line now yields the identity
```math
   P_N'(T)=\frac{\sin(2\beta)}{2T}
                   \left(\sum_\ell w_\alpha(t_\ell)\right)
                    (M_0-M_\alpha)>0 .                             \tag{10}
```
Lemma 2 proves the sign. For completeness, the first line of (9) is strictly decreasing in $`a`$ from infinity to zero at each fixed $`T`$, giving the solution for all real $`N>0`$. The endpoint limits in $`T`$ of the second line are zero and $`\beta-\arctan(\tan\beta/(2N+1))`$, respectively, as in [S, §6]. Thus Theorem A follows.

### 5. A second term on the logarithmic scale

For a moment $`p,q`$ remain fixed. Along any sequence of admissible labels $`N\to\infty`$ the resonant $`T`$ tends to zero by the local finiteness argument in [S, §6], also used in [P, §4]. To recall the uniform point, the first line of (9) implies $`x(a)>N`$, so $`a\to0`$ uniformly. For $`T\ge T_0>0`$ the sum on the second line is $`O_{T_0,\beta}(a)`$ by the exponential decay of $`L'`$ away from zero, whereas $`L(a)\to\beta`$. This is incompatible with the fixed finite grid $`0<\delta<\beta`$.

Put
```math
 r=\frac{\pi}{2T},\quad U=2\beta r,\quad
 E=\exp(-2(\pi-2\beta)r)=\exp(-\lambda U),\quad s=y/T .
```
In what follows $`c>0`$ in an error term may decrease at each occurrence, depending only on the fixed mark. Write $`t_j=\tan(\pi s_j)>0`$ for $`s_j=j/d`$; this notation no longer denotes the lattice point of §§2–4. Poisson summation gives
```math
 \begin{split}
 \vartheta_3(\beta+iTs)
   &=\sqrt{\pi/T}\exp(-\beta^2/T+Ts^2-2i\beta s)
        \{1+ E e^{2\pi i s}+O(E e^{-cr})\},\\
 \vartheta_4(iTs)
   &=2\sqrt{\pi/T}\exp(-\pi^2/(4T)+Ts^2)
        \{\cos(\pi s)+O(e^{-4\pi r})\}.
 \end{split}                                                        \tag{11}
```
Indeed the transformed Gaussian centers are $`\pi\mathbb Z`$ and $`\pi(\mathbb Z+\tfrac12)`$ respectively. In the first line the two leading terms come from $`0,\pi`$ and in the second from $`\pm\pi/2`$. These additive errors within braces are uniform for $`0\le s\le1/2`$, also after a fixed number of $`s`$ derivatives.

Use the first line and the continuous argument in (3). The leading phase is $`2\beta s`$ and the correction is $`-E\sin(2\pi s)`$ with error $`O(E e^{-cr})`$. There is no turn of the argument of the quantity in braces when $`r`$ is large. At a resonance $`\delta=2\beta s_j`$, whence
```math
          s=s_j+\frac{\sin(2\pi s_j)}{2\beta} E+O(E e^{-cr}).         \tag{12}
```
In particular $`s`$ stays in a compact subinterval of $`(0,1/2)`$ since the admissible $`j`$ range over a finite set. The logarithmic derivative of the second line of (11) gives
```math
                     N=-s+r\tan(\pi s)+O(r e^{-4\pi r}).
```
Inserting (12), using $`\sin(2\pi s_j)=2t_j/(1+t_j^2)`$ and $`2\beta(N+s_j)=\pi h/2`$, gives
```math
 X^0=\frac{2\beta(N+s_j)}{t_j}
        =U+\left(2\pi r-\frac{2}{1+t_j^2}\right) E
                                     +O(r E e^{-cr}).               \tag{13}
```

It is important to use the exact scale $`X`$ in (4). By the theta representation [DLMF §22.2](https://dlmf.nist.gov/22.2),
```math
               b=\frac{\vartheta_4(0)\vartheta_3(\beta)}
                         {\vartheta_3(0)\vartheta_4(\beta)}.
```
In the four transformed Gaussian sums the extra terms in
```math
 \begin{split}
 \vartheta_4(0)&=2\sqrt{\pi/T}\,e^{-\pi^2/(4T)}
                   \{1+O(e^{-4\pi r})\},\\
 \vartheta_3(0)&=\sqrt{\pi/T}\{1+O(e^{-2\pi r})\},\\
 \vartheta_4(\beta)&=\sqrt{\pi/T}\,e^{-(\pi/2-\beta)^2/T}
                 \{1+e^{-4\beta r}+O(e^{-4(\pi-\beta)r})\}
 \end{split}
```
show why one should retain $`1+e^{-4\beta r}`$, which can have a larger correction than $`E`$. Using the first line of (11) at $`s=0`$, we obtain
```math
      b=\operatorname{sech}(U)\{1+E+O(E e^{-cr})\},
      \qquad X=U-E+O(E e^{-cr}).                                  \tag{14}
```
For the last step use $`d\log\cosh U/dU=\tanh U=1+O(e^{-2U})`$ and the mean value theorem near $`U`$. Substituting (14) into (13) and using $`1-2/(1+t_j^2)=-\cos(2\pi s_j)`$ proves (4), with a possibly smaller positive rate after changing from $`r`$ to $`X`$.

### 6. Separation and counting

The arithmetic of the leading progressions is simple but the exponentially small term matters. Put $`k=2N`$. Write $`kp=j+q\ell`$ so that
```math
            h=k-2\ell=\frac{kd+2j}q,\qquad hp=j+d\ell.             \tag{15}
```
For any $`1\le j<d/2`$, the positive integers $`h`$ with $`hp\equiv j\bmod d`$ give exactly the candidate labels having that residue via $`k=(qh-2j)/d`$; discard those failing (2). Indeed $`\ell=(hp-j)/d`$ is a nonnegative integer and $`k=h+2\ell`$. Since $`\gcd(p,d)=1`$ there is one progression modulo $`d`$ for each $`j`$, and (2) discards only finitely many of its terms.

Suppose two different pairs of marks and labels have arbitrarily large common values of $`X`$. Within a fixed finite list of marks we may pass to a sequence with fixed marks and residues on both sides. By (4), both $`h`$ and $`\widetilde h`$ are $`O(X)`$, and the two leading values $`X^0,\widetilde X^0`$ differ by at most an exponentially small amount times $`X`$. Since $`\tan(\pi s_j)`$ and the corresponding number for the other mark are algebraic, this forces **exact** equality of the leading values for all sufficiently large coincidences. In detail,
```math
      \frac{2}{\pi}(X^0-\widetilde X^0)
          =\frac{h}{\tan(\pi s_j)}
            -\frac{\widetilde h}{\tan(\pi\widetilde s_{\tilde j})}.
```
Multiplication by a fixed integer makes this an algebraic integer in a fixed number field of degree $`D`$. All conjugates are $`O(X)`$, so a nonzero difference has size at least $`c' X^{1-D}`$ by the absolute norm.

If the marks differ, their $`\lambda=4p/(q-2p)`$ differ since this is strictly increasing in $`p/q`$. With $`X^0=\widetilde X^0`$ and the same $`X`$, the two corrections in (4) cannot agree: the one with smaller $`\lambda`$ dominates the other. If the marks agree, the leading terms in $`X e^{-\lambda X}`$ agree but the coefficients $`-\cos(2\pi s_j)`$ distinguish different residues since $`0<s_j<1/2`$. The remaining errors are $`o(e^{-\lambda X})`$. Finally identical mark, residue and leading value imply identical $`h`$ and hence identical label by (15). This proves the separation assertion of Theorem B.

For counting at a fixed mark each progression in (15) contributes
```math
              \frac{2\tan(\pi s_j)}{\pi d} Y+O_{p,q}(1)
```
below $`Y`$, by (4), since $`X-X^0`$ is bounded. Only finitely many small coincidences need correction, by separation and local finiteness. This proves (5). Integer $`N`$ means even $`h`$. When $`d`$ is odd this occurs on every other term. When $`d`$ is even, $`p`$ is odd and $`h`$ has the parity of $`j`$. This proves the directional-width version.

**An example of the splitting.** For $`1/5`$ and $`4/11`$ both marks have $`d=3`$, $`j=1`$, $`h\equiv1\bmod3`$. For all large such $`h`$ the leading terms are identical:
```math
        X^0=\frac{\pi h}{2\sqrt3}.
```
But $`\lambda`$ is $`4/3`$ for the first mark and $`16/3`$ for the second. Thus their difference in the $`X`$ coordinate satisfies
```math
 X_{4/11}(h)-X_{1/5}(h)
         \sim \frac{10}{3} X^0 e^{-4X^0/3}.
```
At $`h=10`$ the two $`X`$ values are about $`9.0688245680`$ and $`9.0689968212`$. The calculation illustrates (4); no step of the proof uses numerics.
