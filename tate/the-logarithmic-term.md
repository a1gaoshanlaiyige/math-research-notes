# The logarithmic term in the fourfold census
## Automatic principal polarizations, the moving quadratic field, and a second asymptotic scale

> **导读**　四维普通几何单同源类中，两次幂档的次主项不是六次幂档的常数倍，而多出一个对数。它来自虚二次域的谐和。本文算到对数后的常数，并证明任意维数角秩亏一时，二、四、六次幂档必有基域主极化。本文为研究稿，未经同行评议。

In the [one-relation census](one-relation-isogeny-census.md), a fourfold needing two copies was counted to leading order. The next term is **not** a constant times the number needing six copies. It is larger by a logarithm. Here we compute that term and the constant immediately below it. We also show that a class needing two, four or six copies, in the defect-one setting, **always** contains a principally polarized variety, with no size assumption on its base field.

### 1. Results

As before, classes mean ordinary geometrically simple isogeny classes over $\mathbf F_Q$, $Q=p^a$, counted once each. Let $N_n$ count those in dimension four of angle rank three and angle torsion order n. Equivalently, within the rank-three population, n is the least power up to which arithmetic Tate classes are needed as inputs for all powers, allowing linear combinations, cup products, and pullbacks and pushforwards by homomorphisms over the base, without a bound on intermediate powers. The coefficient field is $\mathbf Q_\ell,\ \ell\ne p$. The absence of a rank-three condition would change $N_1$ radically. A superscript pp restricts any count to classes admitting a principal polarization over the base.

Set

```math
\eta_p=1-1/p,\quad A_+=1024/45,\quad A_-=(768\sqrt2-1024)/15,\quad
 V=16\pi/3,\qquad
 c_p=\begin{cases}
       4p/(\pi^2(p+1))&p\ne2,\\
       3/\pi^2&p=2.
     \end{cases}
```

All error constants below are absolute, including for varying characteristic. The constant $B_p$ defined in §5 is uniformly bounded. The logarithm is natural.

**Theorem A.** We have

```math
\begin{aligned}
 N_1/\eta_p &= A_+Q^{5/2}-(32/3)Q^2+O(Q^{3/2}),\\
 N_2/\eta_p &= A_-Q^{5/2}+(Vc_p\log Q+B_p)Q^2
                     +O(Q^{3/2}\log(2Q)),\\
 N_n/\eta_p &= C_n Q^2+O(Q^{3/2}) \qquad(n=3,4,6),
\end{aligned}                                                         \tag{1}
```

where

```math
C_3=2V/\sqrt3,\qquad C_4={\bf1}_{p\ne2}V/\sqrt2,\qquad
 C_6={\bf1}_{p\ne3}\,2V/3 .
```

Moreover

```math
N_n^{\rm pp}=N_n\qquad (n=2,4,6).                      \tag{2}
```

The field sums for the two-copy main term of order $Q^2\log Q$ must therefore **not** be discarded when imposing a principal polarization.

Write P for the fraction requiring more than one copy among **all** ordinary geometrically simple fourfold classes, and $P^{\rm pp}$ for the analogous fraction with the pp restriction in both numerator and denominator. Put $V_4^{\rm real}=65536/1575$. Then

```math
\begin{aligned}
 V_4^{\rm real}P
 &= A_-Q^{-5/2}+(Vc_p\log Q+B_p+C_3+C_4+C_6)Q^{-3}
                         +O(Q^{-7/2}\log(2Q)),\\
 V_4^{\rm real}P^{\rm pp}
 &= A_-Q^{-5/2}+(Vc_p\log Q+O(1))Q^{-3}.
\end{aligned}                                                         \tag{3}
```

For fixed p the second line has the same constant at order $Q^{-3}$ as the first, with error $o(Q^{-3})$, by the fixed-characteristic principal-polarization sieve of the earlier census applied to $N_3$. The uniform second line does not assume that sieve is uniform.

**Theorem B.** In every dimension, an ordinary geometrically simple class of angle defect one and even angle torsion order admits a principal polarization. The same holds for any angle torsion order if the quadratic field of the relation is $\mathbf Q(i)$.

### 2. A ramification criterion from the relative phase

We prove Theorem B first. Let E be the CM Frobenius field, $E^+$ its maximal real subfield, F the imaginary quadratic sign field of the primitive relation, and $g=2m$ the dimension. With Frobenius $\alpha$ and the choice of orientation of the earlier census,

```math
\alpha\bar\alpha=Q,\qquad N_{E/F}(\alpha)=Q^m\theta.
```

Suppose r is a rational prime different from p, ramified in F. Set $K=F_{\mathfrak r}$. We claim that if $E/E^+$ is unramified at all places over r, then

```math
\theta=u/\bar u\quad\text{for some }u\in O_K^\times . \tag{4}
```

This includes the case $r=2$.

For each completion T of $E^+$ above r put $L=T\otimes_{\mathbf Q_r} K$; its involution is the one on the K factor. We have $E=E^+F$. In either the split or the unramified quadratic case there exists a unit w of L with

```math
w\bar w=Q,\qquad N_{L/K}w=Q^{[T:\mathbf Q_r]/2}.
```

In the split case K embeds in T and we take $(Q,1)$. In the field case write f for the residue degree of T. In the maximal unramified subfield $U_{2f}$ of L over $\mathbf Q_r$, take a unit w of norm Q to $U_f$, using surjectivity of norms on units for unramified extensions. The involution acts there as the nontrivial automorphism over $U_f$. Since K is totally ramified, $U_{2f}$ and K are linearly disjoint. Thus the norm down to K is

```math
(Q^f)^{[L:K U_{2f}]}=Q^{[T:\mathbf Q_r]/2}.
```

In particular the exponent is integral.

The local image of $\alpha/w$ is a norm-one unit for $L/T$, hence equals $z/\bar z$ with z a unit. For a field use Hilbert 90 and adjust the valuation by a uniformizer of T, allowed since the extension is unramified; for the split algebra this is immediate. Norming to K and multiplying over T proves (4).

When $\theta=i$, take $r=2$; when $\theta=\zeta_6$, take $r=3$. They differ from p by the exclusions in the earlier census. Every solution of $u/\bar u=\theta$ differs from $1+i$ or $1+\zeta_6$, respectively, by a factor in $\mathbf Q_r^\times$. These displayed elements have valuation one in K, and rational factors change that valuation by even integers. For $\theta=-1,\ F=\mathbf Q(\sqrt{-D})$ with $D>1$ squarefree, take any $r\mid D$, including 2 if necessary. It is different from p because the ordinary middle coefficient of the oriented factor is a nonzero multiple of $\sqrt{-D}$ prime to p. Now every solution differs from $\sqrt{-D}$ by a rational local factor and the same obstruction applies. Thus there is ramification, and [Howe's Theorem 1.1](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized member. For D=1 the obstruction vanishes: $i/\bar i=-1$ with i a unit.

Here is the missing argument when $F=\mathbf Q(i)$. Use [Howe's full criterion, Theorem 3.1(b,c)](https://arxiv.org/pdf/2110.04221#page=10). It remains only to treat the case in which $E/E^+$ is unramified at every finite place and no inert prime divides $\alpha-\bar\alpha$. Then

```math
\delta=(\alpha-\bar\alpha)/i\in E^+
```

is a local norm from E at every finite place of $E^+$: it is a unit at the inert places and there is no restriction at the split places. Thus $N_{E^+/\mathbf Q}\delta$ is a local norm from $\mathbf Q(i)$ at every finite place of $\mathbf Q$, by the two ways to compose norms. It is positive. Indeed every prime congruent to 3 modulo 4 occurs to even exponent, and the odd part of a 2-adic norm from $\mathbf Q_2(i)$ is 1 modulo 4. The latter follows by dividing out powers of $1+i$, then writing the norm of a unit as a sum of two squares with opposite parity.

Let $f=\sum_{j=0}^{2m} a_j X^{2m-j}$ be the polynomial over F, with $a_0=1,\ b=a_m$ and $a_{m+j}=\theta Q^j\bar a_{m-j}$. Let $c_g$ be the middle coefficient of $f\bar f$. By positivity the **positive** square root required by Howe is

```math
s=N_{E^+/\mathbf Q}\delta
    =(-1)^m N_{E/F}(\alpha-\bar\alpha)
    =\frac{(-1)^m f(\sqrt Q)f(-\sqrt Q)}{\theta Q^m}.
```

Write $d_j=a_{m-j}+\theta\bar a_{m-j}$. Evaluation of $X^{-m}f(X)$ at $X=\pm\sqrt Q$ gives $b+\sum_{j\ge1} d_j X^j$, so, modulo $Q^2$,

```math
\begin{aligned}
 s&\equiv b\bar b+Q\theta^{-1}(2bd_2-d_1^2),\\
 c_g&\equiv b\bar b+Q\operatorname{Tr}_{F/\mathbf Q}(\theta^{-1}a_{m-1}^2).
 \end{aligned}
```

Both expressions are rational integers, and the coefficients of Q agree modulo 2 since $\theta^{-1}bd_2$ is integral and real, and
$\theta^{-1}d_1^2=\operatorname{Tr}_{F/\mathbf Q}(\theta^{-1}a_{m-1}^2)+2a_{m-1}\bar a_{m-1}$.
Thus $s\equiv c_g$ modulo Q and even modulo four when $Q=2$. Howe's criterion gives the desired polarization. This proves Theorem B and (2).

### 3. Counting quartics without a Galois-group sieve

In the notation of [the census, §§2 and 4](one-relation-isogeny-census.md), we count factors

```math
f=X^4+aX^3+bX^2+\theta Q\bar a X+\theta Q^2,\qquad b=\theta\bar b,      \tag{5}
```

with coefficients integral in F, roots of absolute value $\sqrt Q$, $p\nmid b\bar b$, and $f\ne\bar f$. The characteristic polynomial is $f\bar f$. For $n=3,4,6$ use the orientation $\theta=\zeta_n$; for $n=1,2$ take one of the conjugate factors. We use precisely these parameter families:
* $n=1$: $a=(t+i\sqrt N)/2,\ t,N$ integers, $N>0,\ N\equiv-t^2\bmod4$, b an integer.
* $n=2$, real a: a an integer, $b=i\sqrt N,\ N>0$ an integer.
* $n=2$, nonreal a: $\operatorname{Im}a>0,\ a\in O_F,\ b=B\sqrt{-D}$, taking **both** signs of the nonzero integer B. Each field occurs once.
* For $n=3,4,6$ take $a\in O_F,\ b=B\beta$ as in table (5) of the census.

The first family must exclude $t=0$, for then $f(-X)=\bar f(X)$. The second must exclude $a=0$, for then f is even. We keep track of the costs of these deletions. **All other defects in the count cost $O(Q^{3/2})$ in total.** Here are details.

If f has a linear factor, the corresponding root is a nonreal quadratic integer of norm Q, so its trace gives $O(\sqrt Q)$ possibilities and determines the field. Real roots are impossible by ordinarity. For each such choice there are $O(Q)$ possible a in that field, and the root determines b.

If f has two monic quadratic factors, write their constants d,e, with $|d|=|e|=Q,\ de=\theta Q^2$. Their linear coefficients u,v satisfy $u=(d/Q)\bar u,\ v=(e/Q)\bar v$ by the circle condition, so each has $O(\sqrt Q)$ choices on its line. For a fixed F there are $O(\log(2Q))$ choices of d: its principal ideal has norm $Q^2$, there are at most two primes above p and at most six units. This handles the three nonreal phases.

For real phases and nonreal d its trace j fixes F and d up to conjugation. In the line lattice for u,

```math
N(u)=Q\,(\operatorname{Tr}u)^2/(2Q+j).
```

So the squared length of every nonzero element is divisible by $Q/\gcd(Q,j)$, and the number of choices is $O(\sqrt{\gcd(Q,j)})$. The same applies to v as $e=\pm\bar d$. The total over $|j|<2Q$ is $O(Q\log(2Q))$, by summing common divisors of j and the prime power Q. If d is real it equals $Q$ or $-Q$. For the plus phase u,v are then both real or both purely imaginary, already excluded. For the minus phase one is real and one purely imaginary. As $b=uv\ne0$, there are $O(\sqrt Q)$ choices for the real one and $O(Q)$ choices over all fields for the purely imaginary one, by its norm.

Finally, collisions after powering require a ratio $\xi\ne1$ of distinct roots to be torsion. Only finitely many $\xi$ are possible, independently of Q: two roots of an octic generate a field of degree at most 64. We may start with a root of f. Set $L(X)=X^2+\theta Q^2/X^2+aX+\theta Q\bar a/X$. Then it satisfies one of

```math
L(X)=L(\xi X),\qquad L(X)=\theta\bar L(\xi X).
```

Unless the equality is identical, this gives at most four possibilities for X for each a, and b is recovered by $b=-L(X)$. There are $O(Q^{3/2})$ possible a over **all** imaginary quadratic fields by trace and norm, including the real a. The first identity requires $a=0$. The second requires $\theta\xi^2=1,\ a=\theta\xi\bar a$. For fixed F these exceptional lines give $O(\sqrt Q)$ possible a and $O(Q)$ possible b. For the varying-field plus phase the only such line was $t=0$. For the minus phase either $a=0$, already accounted for, or $a/\bar a=\pm i$ so F is fixed as $\mathbf Q(i)$.

After these deletions, $f\bar f$ is irreducible with no powered collisions. Its slope rank is at least three by the column bound of the census and at most three by the product of the four selected roots. Thus the conditions are sufficient, and the oriented factors count the required classes once each.

### 4. The two moving families

We use two elementary estimates for the real regions. First, a bounded region given by a fixed finite list of polynomial equalities and inequalities of bounded degree has boundedly many intervals or isolated points on each line. Thus a product-grid Riemann sum, multiplied by the volume of a grid cell, differs from the region's volume by $O(\sum h_i)$ for axis steps $h_i\ll1$, uniformly under translations of the grid. Indeed replace one coordinate at a time by integration, using the one-dimensional interval count and the bounded box for the other coordinates. If a prime-to-p condition occurs in one coordinate, subtract the subgrid of p times its step; the same error bound holds after the volume main term is multiplied by $\eta_p$. Even if the enlarged step exceeds one, that one coordinate has error $O(ph_i)$ before multiplication by $1/p$; replace it first. The all-roots-on-the-circle regions here are semialgebraic of fixed complexity: for instance express the coefficients by the real and imaginary parts of the bounded roots, impose their circle equations, and project by real quantifier elimination.

Second, for a compactly supported continuous function with piecewise absolutely continuous restriction and first derivative of bounded variation, including possible jumps of that derivative, the trapezoidal rule on a grid of spacing h has integral error $O(h^2)$. On one interval subtract an affine function with slope a one-sided derivative there; the remaining error is bounded by a constant times $h^2$ times the variation of the derivative on the interval. Summing proves the assertion.

Use the level length from the census:

```math
\Delta(T,v)=\int_0^1(8x-T-vx/\sqrt{1-x^2})_+\,dx
                 \quad(T,v\ge0).
```

For $n=1$, fix $t\ne0$ and N. The number of admissible b, ignoring the exceptional tuples already bounded, is

```math
\eta_p Q\,\Delta(|t|/\sqrt Q,\sqrt{N/Q})+O(1).
```

This uses the level interval described in the census; isolated endpoint values cost $O(1)$ as well. Sum only over the coefficient box $|t|\ll\sqrt Q,\ N\ll Q$, large enough to contain the entire region. Since the integrand is monotone in v, replacing the N progression by its integral costs $O(1)$ per t before multiplication by Q. Thus

```math
N_1=\eta_p Q^2\sum_{t\ne0} H(t/\sqrt Q)+O(Q^{3/2}),\quad
  H(T)=\frac12\int_0^\infty v\Delta(|T|,v)\,dv
      =\frac1{12}\int_0^1 (8x-|T|)_+^3\frac{1-x^2}{x^2}\,dx .
```

The derivative on the positive half-line is monotone and bounded. The integral of H is $A_+$ and $H(0)=32/3$. The trapezoidal rule gives the first line of (1).

For $n=2$ with real a, the analogous sum is over $a\ne0$, with H replaced by the squared smaller lobe height in §8 of the census. It vanishes outside $[-2,2]$, and for $0\le |T|\le2$ it equals $16(1-y^2)^3/y^2$, where $4y-2/y=|T|,\ 1/\sqrt2\le y\le1$. This has the same derivative regularity, has integral $A_-$, and takes value 4 at zero. Counting $p\nmid N$ therefore gives

```math
\eta_p(A_-Q^{5/2}-4Q^2)+O(Q^{3/2}).                             \tag{6}
```

For the three fixed-field nonreal phases, the first grid estimate in the normalized coefficient coordinates, with step sizes $O(Q^{-1/2}),O(Q^{-1/2}),O(Q^{-1})$ in a lattice basis, gives the last line of (1) by the known volume V and the covolumes in the census.

### 5. The logarithm and its constant

It remains to count $n=2$ with nonreal a. In the normalized coordinates write $a/\sqrt Q=u+iv$, $b/Q=iw$, and let $S(v)$ be the area in u,w for which (5) has all roots on the required circle. Here $v>0$, and $\int_0^\infty S(v)\,dv=V/2$. Put

```math
\kappa_D=\begin{cases}
                1/2&D\equiv3\bmod4,\\
                1&\text{otherwise}.
          \end{cases}
```

The positive imaginary parts are indexed by $v=j\kappa_D\sqrt{D/Q}$ for $j\ge1$. At each such height the real parts are a translate of the grid of spacing $1/\sqrt Q$; w has spacing $\sqrt D/Q$ before removing multiples of p. Thus this part of the count is

```math
\eta_p Q^2\sum_{\kappa=1/2,1}\sum_{D\ge1}
       \frac{r_\kappa(D;p)}{D}\,L_\kappa(D/Q)
                       +O(Q^{3/2}\log(2Q)),                              \tag{7}
```

where

```math
r_\kappa(D;p)={\bf1}_{D\ {\rm squarefree},\ p\nmid D,\ \kappa_D=\kappa},
 \qquad L_\kappa(x)=\sqrt x\sum_{j\ge1} S(j\kappa\sqrt x).
```

Indeed $D\ll Q$ and $j\ll\sqrt{Q/D}$. The planar grid error for each slice is $O(Q/\sqrt D)$; sum over j and D. The restriction to **positive** v matters: the two signs of w are retained, not doubled a second time.

Write

```math
\rho_{1/2}=\frac2{\pi^2}\begin{cases}p/(p+1)&p\ne2,\\1&p=2,\end{cases}
 \qquad
 \rho_1=\frac2{\pi^2}\begin{cases}2p/(p+1)&p\ne2,\\1&p=2.\end{cases}
```

Uniformly in p we have $\sum_{D\le X}r_\kappa(D;p)=\rho_\kappa X+O(\sqrt X)$. To see this, insert $\sum_{d^2\mid D}\mu(d)$ for squarefreeness. For $D\equiv3\bmod4$ only odd d occur and the inner count is one residue class modulo four, with multiples of p removed if p is odd and d prime to p. Terms with $p\mid d$ do not occur. The total count without the congruence is handled identically. Each inner count has bounded error and the tails of the square-denominator series cost $O(\sqrt X)$. The resulting Euler products give the displayed densities. Set

```math
h_\kappa(p)=\lim_{X\to\infty}
    \left(\sum_{D\le X}\frac{r_\kappa(D;p)}{D}-\rho_\kappa\log X\right).
```

Partial summation gives uniform boundedness and a uniform $O(X^{-1/2})$ remainder.

The slice analysis in §6 gives

```math
\begin{aligned}
 L_\kappa(0)&=V/(2\kappa),\qquad
 L_\kappa(x)-L_\kappa(0)=O(\sqrt x),\qquad L_\kappa'(x)=O(x^{-1/2}),\\
 I_\kappa&=\int_0^\infty
      (L_\kappa(x)-L_\kappa(0){\bf1}_{x\le1})\,\frac{dx}x\\
     &=\frac V\kappa
      \left(\gamma-\log\kappa+\frac12\log2+\frac\pi2-\frac{31}{12}\right),
 \end{aligned}                                                         \tag{8}
```

where $\gamma$ is Euler's constant. All $L_\kappa$ have compact support. Subtract the step at 1 in (7). For the step use the definition of $h_\kappa(p)$, and for the remainder replace $r_\kappa(D;p)$ by its density in the integral, at error $O(Q^{-1/2}\log(2Q))$ before multiplication by $Q^2$. In detail, on $1\le y\ll Q$ the derivative of

```math
(L_\kappa(y/Q)-L_\kappa(0){\bf1}_{y\le Q})/y
```

is $O(Q^{-1/2}y^{-3/2})$ off the jump. Multiply by the $O(\sqrt y)$ counting error and integrate. The jump contributes $O(Q^{-1/2})$, as does the omitted integral below 1.

This proves (1), with

```math
B_p=-4+\sum_{\kappa=1/2,1}
        \left(\frac V{2\kappa}h_\kappa(p)+\rho_\kappa I_\kappa\right),
   \qquad \rho_{1/2}+\rho_1/2=c_p .                                     \tag{9}
```

In particular the logarithm is a harmonic sum over imaginary quadratic fields. It is not a correction for the density of ordinary polynomials.

### 6. A slice integral and its logarithmic moment

Set $X=e^{it}$ after scaling out $\sqrt Q$ and divide the minus polynomial by $iX^2$. Its equation on the circle becomes

```math
4\sin t\cos t+2u\sin t+2v\cos t+w=0 .
```

Replacing t by $t+\pi/4$, we obtain the plus level function of the census. Its length in w is
$\Delta(\sqrt2|u+v|,\sqrt2|u-v|)$; the values with $u=\pm v$ are immaterial in the integral. Thus, with $s=\sqrt{1-x^2},\ M=8x,\ c=\sqrt2,\ d=\sqrt2 x/s$,

```math
S(v)=\int_0^1\int_{\mathbf R}
                      (M-c|u+v|-d|u-v|)_+\,du\,dx .
```

Write $a=\max(c,d),\ b=\min(c,d),\ r=2|v|$. Splitting the u integral at $\pm v$ and adding the areas of linear pieces gives

```math
H_x(r)=\begin{cases}
      (M^2-ab r^2)/(a+b)&0\le r\le M/a,\\
      a(M-br)^2/(a^2-b^2)&M/a<r<M/b,\\
      0&r\ge M/b.
   \end{cases}
```

The single x where $a=b$ can be omitted. The first derivative in r is continuous, bounded by M in absolute value, and has total variation at most $2M$; the support lies in $0\le r\le4\sqrt2$. Hence S is even and continuously differentiable with derivative of bounded variation. Ordinary Riemann approximation for a function of bounded variation gives the stated error at 0 for $L_\kappa$. For its derivative use

```math
xL_\kappa'(x)=\tfrac12\sqrt x
             \sum_{j\ge1}(S(v)+vS'(v))\big|_{v=j\kappa\sqrt x} .
```

The integrand of this sum has bounded variation and integral zero on the positive half-line. This proves the derivative estimate as well.

Write $H_j^{\rm harm}=\sum_{k=1}^j1/k$, including $H_0^{\rm harm}=0$. Substitution term by term yields

```math
\begin{aligned}
 \int_\epsilon^\infty L_\kappa(x)\,\frac{dx}x
  &=\frac2\kappa \int_0^\infty S(v) H_{\lfloor v/(\kappa\sqrt\epsilon)\rfloor}^{\rm harm}\,dv,\\
 I_\kappa
  &=\frac2\kappa\left(\int_0^\infty S(v)\log v\,dv
                     +(\gamma-\log\kappa)V/2\right).
 \end{aligned}
```

For the second line subtract $L_\kappa(0)\log(1/\epsilon)$ and use
$H_j^{\rm harm}=\log j+\gamma+O(1/j)$ for $j\ge1$. The small region $v<\kappa\sqrt\epsilon$ and the remaining approximation contribute $O(\sqrt\epsilon\log(2/\epsilon))$.

For the logarithmic moment, integrate over both signs of v and halve. The variables
$P=c(u+v)/M,\ T=d(u-v)/M$ give

```math
\int_0^\infty S(v)\log v\,dv
   =\int_0^1 \frac{M^3}{4cd}
       \int_{|P|+|T|\le1}(1-|P|-|T|)\log|2\sqrt2(xP-sT)|\,dP\,dT\,dx .
```

The weight $M^3/(4cd)$ is $64x^2s$, and the total inner mass without the logarithm is $2/3$. Under the normalized inner measure the two signs are independent and uniform. Write
$|P|=rt,\ |T|=r(1-t)$. Then t is uniform on $[0,1]$, independent of r, which has density $6r(1-r)$ on this interval. In particular the mean of $\log r$ is $-5/6$. The average over signs and t of $\log|xt\pm s(1-t)|$ is

```math
A(x)-1,\qquad A(x)=\frac{x^2\log x-s^2\log s}{x^2-s^2},
```

by integrating the logarithms of the two affine functions and taking the continuous value at $x=s$.

For the normalized outer weight $x^2s\,dx$, the variable $z=2x^2-1$ has density $2\sqrt{1-z^2}/\pi$ on $[-1,1]$. In these coordinates

```math
A=\tfrac14(2\operatorname{arctanh}(z)/z+\log(1-z^2)-2\log2).
```

The expectations are elementary:

```math
\begin{aligned}
 {\bf E}\log(1-z^2)&=1-2\log2,\\
 {\bf E}\big(\operatorname{arctanh}(z)/z\big)
   &=\int_0^1{\bf E}\frac{1}{1-t^2z^2}\,dt
     =\int_0^1\frac{2}{1+\sqrt{1-t^2}}\,dt=\pi-2 .
 \end{aligned}
```

For the first identity substitute $z=\sin y$; use $\int_0^{\pi/2}\log\cos y\,dy=-(\pi/2)\log2$ by angle doubling, and integrate the term with $\cos 2y$ by parts. For the second identity use $z=\sin y$ followed by $\tan y$ in the inner integral and $t=\sin y$ in the last. Therefore

```math
\frac{\int_0^\infty S(v)\log v\,dv}{V/2}
   =\log(2\sqrt2)-11/6+{\bf E} A
   =\tfrac12\log2+\tfrac\pi2-\tfrac{31}{12}.
```

This completes the proof of (8).

### 7. A denominator with a sufficiently small error

We need the total population of ordinary geometrically simple classes of dimension four, with or without the pp condition, to error $O(Q^4)$. Use the real Weil polynomial

```math
h(T)=T^4+A T^3+B T^2+C T+D,\qquad X^4 h(X+Q/X)
```

as in §9 of the census; the second expression is the characteristic polynomial, and $p\nmid D$ imposes ordinarity. Scale by the coefficient sizes $\sqrt Q,Q,Q^{3/2},Q^2$, respectively. At each fixed A the remaining grid incurs a relative-to-box error $O(1/Q)$ by §4 above.

The volume at fixed normalized first coordinate is a continuous compactly supported piecewise polynomial. Here are details ensuring the trapezoidal rule applies even at exceptional levels. On the ordered four-root simplex in $[-2,2]^4$, the negative sum is the first coefficient. Replacing the last root by that sum up to sign has absolute Jacobian one. Thus at every fixed sum the restricted three-coordinate Jacobian from the other roots to the other three coefficients is the full absolute Vandermonde, a polynomial on the ordered simplex. Its integral is continuous by dominated convergence, eliminating the last root: the boundaries at each fixed level have measure zero in the three remaining variables. The five vertices have distinct sums. Between consecutive vertex levels the slicing polytopes have fixed face structure and vertices affine in the level, obtained on edges of the simplex. Triangulate, for example by barycentric subdivision; integration of a polynomial over each such simplex is polynomial in the level. This proves the claim. Applying the second estimate of §4 in the A direction and using the volume from the census gives

```math
\eta_p V_4^{\rm real} Q^5+O(Q^4).
```

Reducible h cost $O(Q^{7/2})$: count the bounded integral coefficients of two factors of degrees 1 and 3, or 2 and 2, separately. If h is irreducible, each trace root generates a totally real field and the corresponding nonreal Frobenius root generates a quadratic extension of it. The characteristic polynomial is then irreducible. For each fixed A, a prescribed nontrivial root-of-unity ratio imposes a nonzero polynomial of bounded degree in B,C,D, by taking the resultant of the characteristic polynomial and its rescaling in X. Indeed one may vary four trace roots subject only to their sum: each single trace and each pair of traces vary freely, and a prescribed ratio forces a proper algebraic constraint on one or two of them. There are only boundedly many possible ratios as in §3. The elementary polynomial grid zero bound, using shortest remaining side of length comparable to Q, costs $O(Q^4)$ over all A. This proves the required count without the pp condition.

Finally, if a remaining class does not admit a principal polarization, [Howe's criterion, Theorem 3.1](https://arxiv.org/pdf/2110.04221#page=10) implies that $N_{E/\mathbf Q}(\alpha-\bar\alpha)$ is a square. It equals $h(2\sqrt Q)h(-2\sqrt Q)$ in this even dimension. Write $L=16Q^2+4QB,\ M=8QA+2C$. We must therefore have

```math
(D+L-y)(D+L+y)=QM^2
```

for an integer y. For $M=0$ there are $O(Q^{7/2})$ tuples. Otherwise the elementary divisor bound gives $O_\epsilon(Q^\epsilon)$ choices of D for each A,B,C, hence $O_\epsilon(Q^{3+\epsilon})$ in all. The same denominator estimate holds with the pp condition. Division, using that no higher defect occurs for fourfolds and that defect zero always has $J_1=1$, proves (3).
