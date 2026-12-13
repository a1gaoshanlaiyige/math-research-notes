# Primes in local windows of reciprocal length
## Two bilinear estimates and a fourth moment over slopes

> **导读**　在任意大实数 $X$ 附近，只取 $X^\theta$ 这样长的一小段，再在其中滑动长度为 $X^{1-\theta}$ 的小窗。固定 $2/3<\theta<7/10$ 时，素数定理的相对误差在均方意义下省去任意对数幂，允许模数和窗长再按对数幂变化。证明把两类乘法相关化为按有理斜率编号的相位族，统一估计它们的四次矩；若只用较早的 MSTT 结果，区间上端可取 $11/16$。本文为研究稿，未经同行评议。

### 1. The range

Fix $0<\epsilon<1/100$, put $P=\log X$, and suppose

```math
X^{2/3+\epsilon}\le U\le X^{7/10-\epsilon},
          \qquad H=X/U,\qquad L=U/H .
```

The large parameter X is real. On any interval of length $O(U)$ about X, look at the distribution of primes on the **smaller** scale H.

**Theorem.** For any fixed $C,D>0$, uniformly in $1\le g\le P^C,\ (a,g)=1$ and $HP^{-C}\le h\le HP^C$,

```math
\frac1U \int_{X-U}^{X+U}
   \left|\frac{\varphi(g)}h
        \sum_{\substack{x<p\le x+h\\p\equiv a\bmod g}}\log p-1\right|^2 dx
                        \ll_{\epsilon,C,D} P^{-D}.                 \tag{1}
```

Here p denotes primes and $\varphi$ Euler's totient. Fixed factors in the size of U or H pose no restriction after decreasing the exponent margin. This is a local estimate: the interval of integration is not of length X.

We build on [the rectangle argument for prime pairs][E]. There the outer interval was shorter than $X^{2/3}$, and a contribution proportional to the distance of its exponent from $2/3$ was allowed in the variance. Here no such error is allowed. Nor can one just use the rounding step of that argument on the full interval: $L/H$ now grows as a power of X.

For the smaller bilinear factors, Poisson summation gives correlations with multiplicative shifts. In logarithmic coordinates their nonzero frequencies become a family of phase changes indexed by rational slopes. For the larger factors we first localize the interval, then estimate the sampling error in mean square over frequencies and retain a different family of slopes from the continuous rectangle. We need to handle polynomially many slopes with only logarithmic cancellation against any one phase. Section 3 does this in both situations.

This is a research draft. We use, in particular, the [nilsequence theorem of Matomäki, Pandey, Pliego, Teräväinen and Wang][MPPTW] on intervals of length at least $X^{3/5+\epsilon'}$. We make no priority claim.

### 2. The test function

Take an even nonnegative smooth $\phi$ supported on $[-1,1]$, with integral one and
$\|\phi^{(j)}\|_\infty\le C_0^{j+1}(j!)^2$. For example normalize
$\exp(-1/(1-t^2))$ on $|t|<1$, extended by zero. On the complex disk of radius $(1-|t|)/10$ the real part of the reciprocal in the exponent before negation is $\gg(1-|t|)^{-1}$; Cauchy's formula and maximization of $v^j e^{-cv}$ give the bound.

Write

```math
s=HP^{-F},\qquad \phi_s(t)=s^{-1}\phi(t/s),\qquad
  \nu=\sum_{|n-X|\le 3U}
      \left(\varphi(g)1_{n\equiv a\bmod g}\Lambda(n)-1\right)\delta_{n-X},
  \qquad f=P^{-C-3}\nu*\phi_s*\phi_s .
```

Here $\Lambda$ is the von Mangoldt function and F can be any fixed positive number, large enough in §7. Thus f is supported on $[-4U,4U]$, and

```math
|f|\le1,\qquad \|f^{(j)}\|_\infty
              \le C_1^{j+1}(j!)^2 (P^F/H)^j.                      \tag{2}
```

These inequalities follow by counting integers in the support of one translate of the kernel.

Put $Y=X^{3/5+\epsilon}$, and write $e(t)=\exp(2\pi i t)$. For $V=U$ or Y, for every interval of length $O(V)$ and every real polynomial Q of any fixed bounded degree, one has

```math
\int_I f(t)e(Q(t))\,dt \ll_D V P^{-D}           \tag{3}
```

for every fixed D. Constants may depend on $\epsilon,C,F$, the degree and fixed constants in the ranges.

To verify this, only intervals meeting the support matter. Replace $\Lambda$ by the model

```math
\Lambda^\sharp_{X_1}(n)=
       \frac{\mathcal P}{\varphi(\mathcal P)} 1_{(n,\mathcal P)=1},
       \qquad \mathcal P=\prod_{p<\exp((\log X_1)^{1/10})}p ,
```

using an interval based at $X_1\asymp X$ of length $O(V)$ comparable to V covering the translate of I enlarged by $2s$. After fixing the smoothing variable, apply [MPPTW, Theorem 1.2, (1.4)][MPPTW] to the difference, with exponent margin $\epsilon/2$, using the circle and a polynomial orbit for the phase. The star maximum there allows restrictions to subintervals and arithmetic progressions; equivalently the residue condition costs at most a fixed log power by additive characters. Thus this difference gives the stated bound after integrating the smoothing variable. The interval and its model can be kept fixed through this step.

For the model, on any interval of length at most $10s$ the mass of $\varphi(g)1_{n\equiv a\bmod g}\Lambda^\sharp_{X_1}(n)$ equals the length up to $O_D(sP^{-D})$, uniformly in its location. Indeed all prime divisors of g occur in $\mathcal P$. Sieve the progression by the other primes, using consecutive inclusion-exclusion truncations at $j=\lceil C_D\log P\rceil$ and $j+1$. Individual rounding errors total at most $X^{o(1)}$ even with the normalizations. The main density is

```math
\frac{\varphi(g)}g\frac{\mathcal P}{\varphi(\mathcal P)}
          \prod_{\substack{p\mid\mathcal P\\p\nmid g}}(1-1/p)=1.
```

The truncation error in density is at most a fixed log power times
$(2\log P)^{j+1}/(j+1)!$ by [Mertens' estimate][Mer], sufficient on increasing $C_D$. Partial summation against the smoothing kernel (variation $O(1/s)$) gives the required pointwise error for its convolution with the model minus the unit lattice, including the truncation at $3U$. No rapidly varying phase was inserted into this last partial summation. This proves (3). The same bound holds with an extra weight of bounded supremum and total variation.

### 3. A slope estimate

Use a real interval of length $T\asymp V$ with normalized Lebesgue measure as a period for Fourier coefficients. Let $v$ have normalized $L^2$-norm at most a constant. For $1\le i\le K$ let $(\psi_{i,n})_{n\in\mathbb Z}$ be an orthonormal family, with

```math
|\langle\psi_{i,n},\psi_{j,m}\rangle|
              \le \mu |i-j|^{-1/2}\qquad (i\ne j).
```

For $c_{i,n}=\langle v,\psi_{i,n}\rangle$,

```math
S:=\sum_{i,n}|c_{i,n}|^4
                 \ll \max_{i,n}|c_{i,n}|^2+\mu\sqrt K .           \tag{4}
```

In fact pair v with $\sum c_{i,n}|c_{i,n}|^2\psi_{i,n}$, taking the inner product linear in its first argument. In the squared norm the equal-i part is at most $S\max|c|^2$. Writing $S_i=\sum_n|c_{i,n}|^4$, the sum of $|c_{i,n}|^3$ at fixed i is $O(\sqrt{S_i})$ by Bessel. The cross terms are at most

```math
O\left(\mu\sum_{i\ne j}
                    \frac{\sqrt{S_i S_j}}{\sqrt{|i-j|}}\right)
                  \ll \mu\sqrt K S .
```

Cauchy–Schwarz and division by S finish the proof, with the zero case immediate.

Our families are Fourier bases multiplied by $e(\alpha_i D_0(t))$ for increasing slopes. If $|D_0''|\asymp 1/X$ and consecutive slopes are separated by at least $\delta$, take

```math
\mu\ll\frac{\sqrt X}{V\sqrt\delta}.     \tag{5}
```

Indeed for a phase with second derivative of absolute value at least $H'$ of fixed sign, discard the region with first derivative of absolute value at most $\sqrt{H'}$, then integrate by parts on each side. The integral is $O(1/\sqrt{H'})$, uniformly in an added linear term.

### 4. The smaller bilinear factor: a logarithmic change of variable

For any fixed D we claim, with $C_D$ sufficiently large, that

```math
\sum_{M<m\le2M,\ n\ge1} a_m b_n f(mn-X)\ll_D U P^{-D},
       \qquad HP^{C_D}\le M\le 2\sqrt X,                          \tag{6}
```

for any coefficients of modulus at most one. In this section take $M\le X^{2/5}$. Put

```math
N=X/M,\qquad A=M/H,\qquad B=U/M,\qquad A B=L .
```

By Cauchy in n, the square is bounded by

```math
O(N)\sum_{|j|\le 40 A}\ \sum_{\substack{m\sim M\\m+j\sim M}}
             |C_j(m)|,\qquad
       C_j(m)=\sum_n f(mn-X)\overline{f((m+j)n-X)} .
```

Here and below $m\sim M$ means $M<m\le2M$. This follows by expansion since $n\asymp N$. The trivial bound on $C_j$ is $O(B)$, and $NMAB=U^2$. By symmetry and by increasing the lower bound on A, it suffices to show for each prescribed E that

```math
\frac{1}{MA}\sum_{AP^{-E}\le j\le 40A}
          \sum_{m,m+j\sim M} |C_j(m)|/B \ll_E P^{-E}.             \tag{7}
```

Use $E>2D$ and $C_D>E+2$.

Poisson summation in n gives the integrals

```math
\frac1m\int f(x)\overline{f(x')}\,e(l(X+x)/m)\,dx,\qquad
               X+x'=(1+j/m)(X+x),\quad l\in\mathbb Z.
```

The sign of l is immaterial as we sum all l. Retain only $|l|\le A P^{F+6}$. Indeed (2), Leibniz and i integrations by parts bound the terms by

```math
O(B)(C_2 i^2 A P^F/|l|)^i;
```

with $i=\lceil P\rceil$ the discarded sum is $O(B X^{-10})$.

For $\alpha=l/j$ introduce

```math
\begin{split}
        y&=X\log(1+x/X),\qquad b=X\log(1+j/m),\\
        D_0(y)&=X(e^{y/X}-1)-y,\qquad
        v(y)=e^{y/(2X)} f(X(e^{y/X}-1)),\\
        v_\alpha(y)&=v(y)e(-\alpha D_0(y)).
 \end{split}
```

The plain exponential here has base $\exp(1)$, while $e(\cdot)$ always denotes the circular exponential. Since $y'=y+b$ and $l(X+x)/m=\alpha(x'-x)$, the integral is exactly

```math
\frac{e(\alpha b)e^{-b/(2X)}}m
                 \int v_\alpha(y)\overline{v_\alpha(y+b)}\,dy .
```

Take period $T=256U$ centered at 0. There is no wrap in this integral: v is supported on $[-5U,5U]$ and $0\le b\le40U$. Write $c_{\alpha,n}$ for the normalized Fourier coefficients of $v_\alpha$. After division by B the absolute value is bounded by a constant times

```math
|\Psi_\alpha(b)|,\qquad
       \Psi_\alpha(b)=\sum_{n\in\mathbb Z}|c_{\alpha,n}|^2 e(-nb/T).
```

For every E' we have $|c_{\alpha,n}|\ll_{E'} P^{-E'}$, uniformly over this range of slopes and all n. To see this for $|n|\le L X^{\epsilon/4}$, change back to x; the phase is

```math
-\alpha(x-X\log(1+x/X))-(n/T) X\log(1+x/X).
```

Here $|\alpha|\le P^{F+6+E}$ and $|n/T|\le X^{\epsilon/4}/H$. Taylor expansion through degree four gives a power-saving error on the support, and the remaining amplitude apart from f has bounded variation and supremum. Apply (3). For the other n, the sum of the squares of the coefficients is $O(X^{-10})$: differentiate $v_\alpha$ a sufficiently large fixed number of times and use Parseval. An i-th derivative is bounded by $O_i(P^{O_{i,F,E}(1)}H^{-i})$, using (2) and $D_0'=O(U/X)$ on the support.

We next justify discrete averaging over m. Uniformly for fixed j in (7) and each slope as above,

```math
\frac1M\sum_{m,m+j\sim M} |\Psi_\alpha(b)|^2
      \ll P^{E+2}\sum_n |c_{\alpha,n}|^4+O(X^{-\epsilon}/A^2).       \tag{8}
```

Expand the square after the preceding Fourier truncation. For the positive frequency difference t the first and second derivatives in m of $tb/T$ have absolute sizes

```math
\asymp\frac{tj}{A M},\qquad
                  \asymp\frac{tj}{A M^2}
```

respectively, with fixed signs. For $1\le t\le c M$, c an absolute sufficiently small constant, the derivative has modulus at most $1/2$; geometric telescoping with monotone increments (as in [E, §5][E]) bounds the normalized exponential sum by $O(P^E/t)$. Sum over t using
$\sum_n |c_{\alpha,n}c_{\alpha,n+t}|^2\le\sum_n|c_{\alpha,n}|^4$, and include the diagonal. Above this cutoff the second derivative bound gives

```math
\ll P^{E+1}\left(\sqrt L X^{\epsilon/8}/M
                                             +M^{-1/2}\right).
```

Here the standard bound for the unnormalized sum on an interval of length $O(M)$ when $|f''|\asymp\lambda$ is $O(M\sqrt\lambda+\lambda^{-1/2})$; for a short proof see [the two-prime count, §3][Count]. The total weights in the expanded square are $O(1)$. Finally

```math
A^2\sqrt L/M=M U^3/X^{5/2}\le X^{-3\epsilon},\qquad
       A^2/\sqrt M=M^{3/2}U^2/X^2\le X^{-2\epsilon}.
```

This proves (8).

Group the rational slopes by dyadic reduced denominator $R\le r<2R$, including zero with denominator 1. There are $K\ll R^2 P^{F+6+E}$ distinct slopes in the group, separated by at least $1/(4R^2)$. By (4)–(5) with $V=U$, their total fourth moment is smaller than every fixed inverse log power. Indeed $D_0''(y)=e^{y/X}/X$ and

```math
\mu\sqrt K\ll P^{O_{F,E}(1)}\frac{R^2\sqrt X}{U}
               \ll P^{O_{F,E}(1)}\frac{M^2 U}{X^{3/2}}
               \ll P^{O_{F,E}(1)} X^{-\epsilon}.
```

Each slope occurs for at most $O(A/R)$ pairs $(j,l)$. Apply Cauchy in m, then in **distinct slopes**. Even though b depends on j, (8) holds separately for each multiple of a reduced pair. The contribution to (7) is at most a constant times

```math
\frac{\sqrt K}{R}
             \left(P^{E+2}\sum_{\alpha,n}|c_{\alpha,n}|^4
                     +K X^{-\epsilon}/A^2\right)^{1/2}.
```

Since $R\le 40A$, this saves every log power. Summing the groups proves (7) and hence (6) in this range.

### 5. The larger bilinear factor: orthogonality in the rounding step

Now take $X^{2/5}\le M\le 2\sqrt X$. Use a smooth partition into $O(U/Y)$ windows of radius Y from §2. Thus each test is a translate of f multiplied by a smooth weight on scale Y; denote it by w, and write the argument as $mn-Z$, with $Z=X+O(U)$ the window center. In particular

```math
\operatorname{supp}w\subset[-Y,Y],\quad
 |w|\ll1,\quad |w^{(i)}|\ll_i(P^F/H)^i,\quad
 \left|\int w(x)e(Q(x))\,dx\right|\ll_D YP^{-D}
```

for any real quadratic Q. The last bound follows from (3). In this section set

```math
A_0=MY/Z,\qquad B_0=Y/M,\qquad L_0=Y^2/Z=A_0 B_0 .
```

Both factors are at least a constant times $X^\epsilon$. We have

```math
L_0\ll H X^{-.05},\qquad Y/H^2\le X^{-\epsilon}.
                                                                    \tag{9}
```

We include the reduction to rectangles. Write $I=(M,2M]$ and $F_0(m,n)=1_I(m)w(mn-Z)$. Apply Cauchy first in the m-index, expand, and apply Cauchy in the $O((Z/M)B_0)$ pairs $n,n+j$. The fourth power of the bilinear sum on this window is bounded by a constant times $ZY$ times the nonnegative rectangle sum

```math
\sum_{m,n,h,j} F_0(m,n)\overline{F_0(m,n+j)}
                         \overline{F_0(m+h,n)} F_0(m+h,n+j).
```

It suffices to bound the latter by $O_D(YL_0P^{-D})$ for every D since $ZY^2 L_0=Y^4$. Keep $|h|\le20 A_0,\ |j|\le10 B_0$, which covers the support, and drop $m+h\in I$ at cost $O(YL_0 A_0/M)$ by counting boundary m and $O(B_0)$ choices of n. Set

```math
G(x;a,b)=w(x)\overline{w(x+a)}\,
                        \overline{w(x+b)}w(x+a+b).
```

The remaining product equals $G(mn-Z;mj,Zh/m)$ up to $O(P^F L_0/H)$ on the support of its first factor, by (9) and
$|h(n-Z/m)|+|hj|\ll L_0$.

We claim uniformly in h and j that

```math
\sum_{m\in I\cap\mathbb Z,n} G(mn-Z;mj,Zh/m)
      =\int_I\frac{dm}{m}\int G(x;mj,Zh/m)\,dx+O_D(YP^{-D}).      \tag{10}
```

Divide I into intervals W of comparable lengths

```math
V_0=M H/(Y P^{F+D+4}).
```

This is larger than a fixed power of X; moreover $V_0/(M/H)\gg X^{\epsilon/2}$. On W, let $m_0$ be the midpoint and write $n=\lfloor Z/m\rfloor+u$. Freeze every occurrence of m except $\{Z/m\}$, at cost $O(B_0 P^{-D-4})$ per m since all arguments in w change by $O(Y V_0/M)$ when $|u|\ll B_0$. What remains is

```math
\Phi_W(\{Z/m\}),\qquad
 \Phi_W(t)=\sum_{u\in\mathbb Z}
                G(m_0(u-t);m_0j,Zh/m_0).
```

This is bounded by $O(B_0)$, with i-th derivative
$O_i(B_0(MP^F/H)^i)$. Truncate its Fourier series at
$K_0=(M/H)X^{\epsilon/4}$ with error $O(B_0 X^{-5})$ by a sufficiently large fixed number of integrations by parts.

For $1\le l\le K_0$ put $S_W(l)=\sum_{m\in W\cap\mathbb Z} e(lZ/m)$. We shall use

```math
\sum_W |S_W(l)|^2\ll M .                    \tag{11}
```

Indeed, with $\lambda=lZ/M^3$, the second derivative has size comparable to $\lambda$, the first varies over length $O(\lambda M)$, and

```math
\lambda M\gg1,\qquad
             \lambda V_0\ll X^{\epsilon/4}Z/(MY)=o(1).
```

In particular $\lambda=o(1)$. Split at integer and half-integer first derivatives. Each W meets at most two pieces for large X; endpoints may be assigned either way. On each piece, order the windows by increasing distance of the derivative from the nearest integer. For the first two intersections use the bound
$O(\min(V_0,\lambda^{-1/2}))$: isolate derivative distance at most $\sqrt\lambda$, then telescope the rest. For each subsequent intersection use
$O(\min(V_0,(i\lambda V_0)^{-1}))$ with i the number of intervening full windows. This is the monotone first derivative estimate used above. The squared bounds sum to $O(1/\lambda)$ on the piece, by splitting at $i=1/(\lambda V_0^2)$. There are $O(\lambda M)$ pieces. This proves (11).

Instead of paying the individual Fourier bounds for every frequency, apply Cauchy over W and l together. Parseval and (11) give the following total for the nonconstant terms:

```math
\ll\left(\frac M{V_0}B_0^2\right)^{1/2}(M K_0)^{1/2}
            =Y\sqrt{K_0/V_0}\ll_D Y P^{-D}.
```

The zero coefficient is $m_0^{-1}\int G(x;m_0j,Zh/m_0)\,dx$; unfreezing it costs $O(YP^{-D-4})$ as before and converting lengths costs $O(Y/V_0)$. This proves (10).

### 6. The continuous rectangle with many resonances

After (10), the terms with $j=0$ cost $O(YA_0)$. In the others set $a=mj,\ g_a(x)=w(x)\overline{w(x+a)}$. Plancherel converts their sum of integrals to

```math
\int_{0<|a|\le20Y}\frac{da}{|a|}
       \int|\widehat g_a(\xi)|^2 K_a(\xi Z/a)\,d\xi,\qquad
 K_a(\beta)=\sum_{|h|\le20 A_0}\sum_{j\in J_a} e(-\beta h j),        \tag{12}
```

where $J_a$ is the integer interval given by $0<|j|\le10 B_0,\ a/j\in I$. Fourier transforms use $e(-\xi x)$.

Fix a desired saving $P^{-D}$ and put $D_1=F+D+6,\ D_2=2D_1+6$. As in [E, §6][E], discard $|a|<Y/P^{D_1}$ using $|J_a|\ll |a|/M$ and $\|g_a\|_2^2\ll Y$. Discard $|\xi|>P^{D_1}/H$ by $\|g'_a\|_2^2\ll YP^{2F}/H^2$. The total cost is $O_D(Y L_0 P^{-D})$. Approximate $\beta=\xi Z/a$ by a reduced $c/d$ with $1\le d\le L_0/P^{D_2}$ and $|\beta-c/d|\le2P^{D_2}/(dL_0)$. If $d>P^{D_2}$, geometric summation gives

```math
|K_a(\beta)|\ll(1+A_0/d)(B_0+d\log(2d))
                         \ll_D L_0P^{-D-3}.
```

Indeed in each block of h of length $d/4$ the frequencies modulo one are separated by $\gg1/d$. Summing the bound for this part uses $\int da/|a|\ll_D\log P$ over the retained range.

The remaining reduced fractions $\alpha=c/d$, with $d\le P^{D_2}$, satisfy

```math
|\alpha|\ll P^{2D_1} Z/(HY)+1,\qquad
    \xi=\alpha a/Z+\tau,\qquad |\tau|\ll P^{D_2}/Y .
```

Now there can be a power of X many slopes. Write $w_\alpha(x)=w(x)e(\alpha x^2/(2Z))$. Then

```math
|\widehat g_a(\alpha a/Z+\tau)|
       =\left|\int w_\alpha(x)e(-\tau x)
                           \overline{w_\alpha(x+a)}\,dx\right|.
```

Hold $\tau$ fixed, periodize on a centered interval of length $T=256Y$ and use normalized Fourier coefficients. There is no wrap in the integral on $|a|\le20Y$. If $c_{\alpha,n}$ and $c'_{\alpha,n}$ denote the coefficients of $w_\alpha$ and $w_\alpha e(-\tau x)$, respectively, Parseval in a gives

```math
\int_{|a|\le20Y} |\widehat g_a(\alpha a/Z+\tau)|^2\,da
           \le T^3\sum_n |c_{\alpha,n}|^2|c'_{\alpha,n}|^2 .
```

Apply (4)–(5) separately to the two families, with $D_0(x)=-x^2/(2Z)$ and separation at least $P^{-2D_2}$. By (3) all individual coefficients save every log power. The second term in (4) does too, since

```math
\mu\sqrt K\ll P^{O_{D,F}(1)}
         \frac{\sqrt X}{Y}\left(1+\frac X{HY}\right)^{1/2}
                \ll P^{O_{D,F}(1)} X^{-.04}.
```

The latter inequality uses $Y=X^{3/5+\epsilon}$ and $H\ge X^{3/10+\epsilon}$. Hence the sum of these integrals over **all** slopes is $O_J(Y^3 P^{-J})$ for each J, uniformly in $\tau$. In (12) it remains to pay $O(L_0)$, $P^{D_1}/Y$, and the band length $O(P^{D_2}/Y)$. This proves the required bound $O_D(YL_0P^{-D})$. The rectangle reduction proves (6) after summing the localized estimates.

### 7. From the bilinear estimates to primes

For completeness, the Type I estimate here is

```math
\sum_{m\le X^{.48}} a_m\sum_{n\ge1}
           1_{mn\equiv a\bmod g} f(mn-X)\ll_D U P^{-D}.             \tag{13}
```

Here $|a_m|\le1$. This also applies with the congruence omitted, and in particular when only $m=1$ is used. After dropping m not coprime to g, use Poisson on the single n-progression, at frequencies $l/(gm)$ with a prefactor $1/(gm)$. The zero term follows from (3). In a dyadic block $m\sim M$ discard $|l|>J=gM X^{.005}/H$ by repeated integration by parts using (2). For fixed nonzero l, the frequencies are separated by $|l|/(4gM^2)$ so

```math
\sum_{m\sim M} |\widehat f(l/(gm))|^2
                      \ll (gM^2/|l|+U)U .
```

Indeed bound each value of $|\widehat f|^2$ by its mean on a disjoint interval and the integral of its absolute derivative there, and use Plancherel on f and $xf(x)$. By Cauchy the block cost divided by U is

```math
\ll J/(g\sqrt M)+\sqrt{JM/(gU)}
             =X^{.005}\sqrt M/H+X^{.0025}M/\sqrt X .
```

This gives (13).

We claim

```math
\sum_{p\equiv a\bmod g} f(p-X)\ll_D U P^{-D}   \tag{14}
```

for primes p and any D. We spell out why there is no leftover three-prime term. Choose $C_*$ large, depending on the desired saving, and set

```math
z=X^{1/(\log P)^2},\qquad Y_1=H P^{C_*},\qquad Z_1=X/Y_1 .
```

In particular $Y_1^2<Z_1$ for large X, since $U\ge X^{2/3+\epsilon}$. Put

```math
S(m,w)=\sum_{P^-(n)\ge w}1_{mn\equiv a\bmod g} f(mn-X)
```

where $P^-(n)$ denotes the least prime factor, infinite at 1. Start with $S(1,2\sqrt X)$, equal to the left side of (14), and expand

```math
S(m,w)=S(m,z)-\sum_{z\le p<w}S(mp,p)
```

until the first time m reaches $Y_1$. This is least-prime-factor decomposition. In each branch the selected primes strictly decrease, though a further copy of the last one can remain in n. Thus m determines its history.

For $S(m,z)$, $m<Y_1$, truncate inclusion-exclusion at $j=\lceil C'_D\log P\rceil$, choosing $C'_D$ sufficiently large. Each resulting product $md$ occurs at most once since the primes in d are below z and those in m at least z. As $Y_1 z^{j+1}<X^{.48}$, (13) applies. The truncation error in absolute value is

```math
\ll UP\frac{(2\log P)^{j+1}}{(j+1)!}+Y_1 z^{j+1}
                     \ll_D UP^{-D}
```

by the next elementary symmetric sum, [Mertens][Mer] and (2).

All stopped products are between $Y_1$ and $Z_1$. Indeed the first step is at most $2\sqrt X$, and at any later step the new prime is smaller than the previous product, giving the bound $Y_1^2$. The coefficients of stopped products have modulus at most one. Separate $P^-(n)\ge P^-(m)$ by finite Fourier expansion of the indicator of the first half of a cyclic group of order $\lceil 10X\rceil$, applied to the nonnegative-side test on the difference. The least factors in question are at most $2X$, and the normalized coefficients have absolute sum $O(P)$ by geometric summation. Separate the congruence by residues at cost at most g. Split at $m=\sqrt X$; use dyadic blocks of m below the split, and of n above it. These scales lie in $[Y_1/4,2\sqrt X]$. Use (6) with enough log saving to cover all losses, taking $C_*$ sufficiently large. This proves (14).

Finally

```math
\|\nu*\phi_s\|_2^2=P^{C+3}\int f\,d\nu\ll_D UP^{-D}.
```

Indeed the unit lattice term uses (13) at $m=1$ without congruence. In the prime term use (14), replacing $\log p$ by P at cost $O(P^C U^2/X)$ before multiplication by $P^{C+3}$. The prime powers of exponent at least two contribute $O(P^{C+2}\sqrt X)$, and changing the cutoffs at the two ends costs $O(P^{C+1}s)$.

For $x\in[X-U,X+U]$ compare $h^{-1}\int_x^{x+h}(\nu*\phi_s)(t-X)\,dt$ with the expression inside the absolute value in (1). Rounding and smoothing at the two boundaries cost $O(P^{C+1}(s+1)/h)$ by counting integers. Discarding higher prime powers costs $O(P^{C+2}/h)$, since at most one power with each exponent at least two occurs in an interval of length $h+2s=o(\sqrt X)$ there. Choose F large depending on C and D, then apply Cauchy to the average of the convolution and integrate in x. This proves (1). $\square$

### Range of external input

If one uses only [Matomäki, Shao, Tao and Teräväinen, Theorem 1.1(ii)][MSTT] for (3), one may instead take the upper endpoint $U\le X^{11/16-\epsilon}$, localize at $Y=X^{5/8+\epsilon}$, and split at $M=X^{3/8}$. The same inequalities hold: $Y/H^2\le X^{-\epsilon}$, both localized shift counts grow by a power, and the inequalities in §4 gain room. This variant does not use an assertion that the higher-uniformity theorem by itself gives (1).

[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
[Count]: counting-two-prime-primitive-weird-numbers.md
[MPPTW]: https://arxiv.org/pdf/2610.09567#page=2
[MSTT]: https://arxiv.org/pdf/2204.03754#page=3
[Mer]: https://arxiv.org/pdf/math/0504289#page=4
