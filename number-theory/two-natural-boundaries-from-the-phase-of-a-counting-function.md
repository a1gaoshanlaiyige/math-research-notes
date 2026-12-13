# Two natural boundaries from the phase of a counting function
## A rationality test using the coefficients for primitive weird pairs

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　同一套计数公式，固定有理相位时，系数的指数生成函数只遇到离散的极点和对数分支；换成任意无理相位，就有两条无法穿过的竖线。两边的粗糙程度还不同：左边函数本身的绝对值在每段上都积不住，右边的函数却局部平方可积，要到一阶导数才出现这样的发散。证据来自每层末尾留下的一个取整误差。它通常不是八进制数字，但和下一层做一次差就落到有限字母表中。

### 1. The dichotomy

Use the counting function of [A sharp remainder at every phase][R]. For fixed $2<x<16$ put
$$
 N_J=\lfloor 8^Jx/2\rfloor,\quad D=\log 2,\quad L=JD,\quad
                s=\tfrac13\log(x/2).
$$
With $2/3-\eta<\alpha<\beta<32/45$ as there, $W(N)$ counts primitive weird numbers $2^kpq\le N$, k positive, with two odd primes $p<q$, $M=2^{k+1}-1$ and $M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta$. We study the coefficients in
$$
 \frac{(\log N_J)W(N_J)}{(\beta-\alpha)N_J^{1/3}}
          \ \sim\ (1+s/L)\sum_{n\ge0} a_n(x)L^{-n}.
$$
By [R, Theorem 1][R], this holds at every fixed order along all J for almost every x and for all rational x. At **every** x it holds on a common subsequence for all orders, determining the coefficients uniquely. The restriction to a subsequence for exceptional phases is essential. This paper concerns
$$
                       \mathcal A_x(z)=\sum_{n\ge0}a_n(x)\frac{z^n}{n!}
$$
as a germ, not a Dirichlet series of the counted integers. Its radius of convergence is one.

**Theorem 1.** Write
$$
                      z_L=-7/2,\qquad z_R=10.
$$

* If x is irrational, the two lines $\Re z=z_L,z_R$ are natural boundaries. Within the strip the germ can be continued along every path starting at 0 and avoiding the discrete set
$$
 \left(1+\frac{2\pi\mathrm i}{D}\mathbb Z\right)
 \ \cup\ \left(-2+\frac{\pi\mathrm i}{D}\mathbb Z\right)
 \ \cup\ \left(7+\frac{2\pi\mathrm i}{D}\mathbb Z\right).              \tag{1}
$$
* If x is rational, write r for the multiplicative order of 8 modulo the odd part of its reduced denominator, taking $r=1$ for odd part 1. The germ can be continued along all finite paths from 0 in the plane avoiding
$$
 \begin{split}
 &1+\frac{2\pi\mathrm i}{D}\mathbb Z,\qquad
 -2-\frac{3j}{2}+\frac{\pi\mathrm i}{rD}\mathbb Z\quad(j\ge0),\\
 &4+3j+\frac{2\pi\mathrm i}{rD}\mathbb Z\quad(j\ge1).
 \end{split}                                                       \tag{2}
$$
Only simple poles and logarithms with holomorphic amplitudes, possibly superposed, are needed locally. The list gives possible singularities. The period r is exactly detectable at the line $\Re z=z_L$; see §5.

For an open interval of heights on either boundary we can always choose a smaller nondegenerate compact interval I there avoiding the following exceptional heights:
$$
                  \tfrac{\pi}{D}\mathbb Z\quad\text{on the left},
            \qquad\tfrac{2\pi}{D}\mathbb Z\quad\text{on the right}.
$$
In fact for irrational x, on **every** such I and for every local determination from the strip,
$$
\begin{split}
 \limsup_{\epsilon\downarrow0}
       \int_I|\mathcal A_x(z_L+\epsilon+\mathrm i y)|\,dy&=\infty,\\
 \limsup_{\epsilon\downarrow0}
       \int_I|\mathcal A_x'(z_R-\epsilon+\mathrm i y)|\,dy&=\infty .
\end{split}                                                        \tag{3}
$$
On the right, $\mathcal A_x$ itself converges in $L^2(I)$ to a boundary function. For almost every x we give exact mean-square growth in §6.

### 2. The finite alphabet

Set $\lambda_i=i+2+1/i$, $w_i=2/(i(i+1))$ for $i\ge2$, $w_1=1/2$, and define
$$
 Y_h=x8^h,\qquad J_h=\max(\{0\}\cup\{i\ge1:\lambda_i\le Y_h\}),\qquad
 \Delta_h=Y_h-J_h,\quad d_h=\tfrac12-\Delta_h,\quad J_{-1}=0 .
$$
We take inclusive endpoints here. The actual correction in [R, (5)–(6)][R] affects only a single summand for at most one pair $(i,h)$, and changes the exponential generating function by an entire function: its ordinary input is a fixed rational function regular at zero.

With $H_1(z)=e^{-Dz}(1-Dz)$ and
$$
 H_i(z)=(i+1)^{-z}+
   \frac{\log(1+1/i)}{\log i}\big((i+1)^{-z}-(1+1/i)^{-z}\big)
             \quad(i\ge2),
$$
the summation of [Factorial expansions, §4][F] gives, modulo an entire function,
$$
 \mathcal A_x(z)=\frac{3e^{-s}}{2(1-2^{z-1})}\mathcal H_x(z),\qquad
 \mathcal H_x(z)=\sum_{h\ge0}2^{h(z-1)}
                   \sum_{J_{h-1}<i\le J_h}w_iH_i(z).                \tag{4}
$$
Indeed each fixed branch gives the factor $2^{hz}H_i(z)$ before summing with weight $2^{-h}$. Sum the geometric series from its first included level. Everything is absolutely convergent near zero. As in [F], the numerator series is normally convergent on $-2<\Re z<7$. At 1 its sum is positive since $H_i(1)>0$ for all i (use $(i-1)\log(1+1/i)<1-1/i<\log i$ for $i\ge2$), proving the radius assertion.

For $|q|<1$ define
$$
  \mathcal D_x(q)=\sum_{h\ge0}d_h q^h,\qquad
  b_h=J_{h+1}-8J_h=8\Delta_h-\Delta_{h+1},\qquad
  \mathcal B_x(q)=\sum_{h\ge0} b_h q^h .
$$
The $b_h$ are bounded integers since $\Delta_h=O(1)$. We have
$$
 x=J_0+\sum_{h\ge0}8^{-h-1}b_h,\qquad
 \mathcal D_x(q)=\frac{1}{2(1-q)}
                   -\frac{q\mathcal B_x(q)-\Delta_0}{8q-1}.         \tag{5}
$$
In particular if x is irrational the alphabet sequence is not eventually periodic. By the [strong form of Szegő's theorem, Breuer–Simon, Theorem 5.1][BS], $\mathcal B_x$ has a strong natural boundary: on every nonempty open arc the integrals of its absolute value over radii approaching 1 are unbounded (their condition (1.8) fails). By (5) this also holds for $\mathcal D_x$ on every arc avoiding 1.

For rational x, if $Y_h$ is eventually integral then $\Delta_h=3$ eventually. Otherwise for all large h we have $\Delta_h=2+\{Y_h\}$ since the fractional parts stay bounded away from 0. In either case the least eventual period is precisely r in Theorem 1. Thus $\mathcal D_x$ is rational.

### 3. Isolating the two boundary series

The following extraction treats both sides at once. Use
$$
\begin{gathered}
 q_L=2^{-2z-7},\quad q_R=2^{z-10},\qquad
 \mathcal I_x(q)=\sum_{h\ge0}\frac{d_h q^h}{\log x+3Dh},\\
 C(p)=x^{1-p}\frac{8^{p-1}-1}{p-1},\qquad
 \mathcal J(p,q)=\int_0^4\frac{C(p+t)}{1-q8^{-t}}\,dt .
\end{gathered}                                                       \tag{6}
$$
Here C is entire, and the integral is initially taken for $|q|<1$. Modulo a function holomorphic on $-5<\Re z<13$, we have
$$
\begin{split}
 \mathcal H_x(z)={}&\frac{2C(2+z)}{1-2^{-2z-4}}
           -\frac{2(1+z)C(3+z)}{1-q_L}\\
 &+2\mathcal J(3+z,q_L)-2\mathcal J(3,2^{z-7})
              +2(z+3/2)\mathcal J(4,q_R)\\
 &+2(1-2^{z-1})\left(
           x^{-2-z}\mathcal D_x(q_L)-x^{-3}\mathcal I_x(q_R)\right).
\end{split}                                                         \tag{7}
$$
This is first an identity of germs with an analytic remainder.

To check it, for large h write
$$
 S_h(p)=\sum_{J_{h-1}<i\le J_h}i^{-p}
  = C(p)8^{-h(p-1)}
       +x^{-p}8^{-hp}(d_h-8^p d_{h-1})
       +O(8^{-h(1+\Re p)}).                                         \tag{8}
$$
This follows from the trapezoidal rule shifted to the two true endpoints, as in [F, §5][F]. All errors are uniform on compact parameter sets. Put $M_z(v)=(1+v)^{-1-z}$ and $B_z(v)=M_z(v)\log(1+v)$. For $i\ge2$,
$$
 w_iH_i(z)=2i^{-2-z}M_z(1/i)
        +\frac{2}{\log i}(i^{-2-z}-i^{-2})B_z(1/i).                 \tag{9}
$$
Use $M_z(v)=1-(1+z)v+O(v^2)$ and $B_z(v)=v-(z+3/2)v^2+O(v^3)$. In the term with $i^{-2-z}B_z$ just the linear term is needed. Use
$$
                   \frac1{\log i}=\int_0^4 i^{-t}dt+
                                             \frac{i^{-4}}{\log i}.
$$
The neglected terms after summation in a layer are $O(8^{-h(3+\Re z)}+8^{-4h})$. Apply (8) retaining its endpoint part only for $p=2+z$ and $p=3+t$; all other omitted terms have this same bound. Multiplication by $2^{h(z-1)}$ gives the asserted open strip for the holomorphic remainder.

The leading integrals in (8) produce the first two lines of (7). For the endpoint part put $q=2^{z-1}8^{-p}$. Shifting h by one gives the common multiplier $1-8^p q=1-2^{z-1}$ of $\mathcal D_x(q)$, up to entire terms from the lower limit. For $p=3+t$ the integral in t then gives $\mathcal I_x(q_R)$ with factor $x^{-3}$: extending the integral from 4 to infinity costs a series normally convergent for $\Re z<22$. This proves (7).


### 4. Continuation and obstruction

We record the integral argument explicitly. Let $E(z,t)$ be entire in two variables and consider
$$
             \int_0^T \frac{E(z,t)}{1-\omega e^{\kappa z+c}8^{-t}}\,dt
               \qquad(\kappa\ne0,\quad |\omega|=1).
$$
Start where $|\omega e^{\kappa z+c}|<1$. Over any bounded region of z containing the path in question, subtract the principal parts in t at all poles which could approach the integration segment. There are just finitely many:
$$
 \frac{E(z,t_j(z))}{3D(t-t_j(z))},\qquad
 t_j(z)=\frac{\kappa z+c+\mathrm i\arg\omega+2\pi\mathrm i j}{3D}.
$$
The remainder is jointly holomorphic near the segment. Integrating back the principal parts leaves logarithms of $T-t_j(z)$ and $-t_j(z)$ with entire amplitudes. Thus only the endpoint locations need be avoided. This also accounts for changed determinations after continuation around either endpoint.

Apply this to (7). In the indicated open strip between $z_L,z_R$, both power series converge, and the poles and integral endpoints belong to (1). On any interval I as in §1, in a neighbourhood on the strip side of the left line, up to a function holomorphic across the line the germ is
$$
          3e^{-s}x^{-2-z}\mathcal D_x(q_L).
$$
On the right it is, in the same sense,
$$
                       -3e^{-s}x^{-3}\mathcal I_x(q_R).
$$
Indeed the factor $1-2^{z-1}$ cancels in just these terms. The other terms, locally continued if necessary, have neither poles nor integral endpoints there. Since the coefficients in $\mathcal I_x$ are square summable, Parseval gives the asserted $L^2$ convergence on the right, including when I covers more than a period. Also
$$
       \frac{d}{dz}\mathcal I_x(q_R)=
              \tfrac13\mathcal D_x(q_R)-\tfrac13(\log x)\mathcal I_x(q_R).
$$
The last term is uniformly bounded in $L^1(I)$. The strong natural boundary of §2, and the linear relation between angle and height on each side, prove (3). No analytic continuation across even one point is possible: it would give boundedness on some smaller such interval, also for the derivative.

### 5. Rational phases and period recovery

We give details for continuation arbitrarily far to either side. In (9) expand both analytic functions at zero to any fixed degree m, and replace 4 in the integral for $1/\log i$ by any sufficiently large positive integer T. In (8) use the expansion
$$
\begin{split}
 S_h(p)={}&C(p)8^{-h(p-1)}\\
 &+\sum_{\ell=1}^m
       \left(Y_h^{1-p-\ell} P_\ell(p,\Delta_h)
               -Y_{h-1}^{1-p-\ell}P_\ell(p,\Delta_{h-1})\right)
           +O(8^{-h(\Re p+m)}),                                     \tag{10}
\end{split}
$$
with polynomials $P_\ell$ and $P_1(p,v)=1/2-v$. In fact apply Euler–Maclaurin at the two integer endpoints through derivative $2m-1$, with the integral of the absolute $2m$-th derivative bounded by $O(8^{h(1-\Re p-2m)})$. Shift each endpoint by its bounded displacement, expanding the short integral and the derivative terms at the respective $Y$. This gives (10), also at $p=1$. Again compact parameter sets suffice. The powers omitted in (9), the truncation at T and the remainders of (10) all give normally convergent series on any prescribed bounded z-region once m and T are sufficiently large. Indeed each extra inverse power gives $8^{-h}$ after summation relative to the leading integral scale.

The periodic endpoint coefficients for large h are linear combinations of $\omega^h$ with $\omega^r=1$, the amplitudes polynomial in p. Up to initial terms we are therefore summing geometric series with ratios
$$
     \omega\,2^{-2z-4-3j}\quad(j\ge0),
          \qquad \omega\,2^{z-4-3j}\quad(j\ge1),
$$
possibly multiplied by $8^{-t}$ for an integration over $0\le t\le T$. The second family starts at 1 because $B_z(0)=0$. In the first family at $j=0$ only $\omega=1$ occurs. Summing first near zero and using §4 gives exactly the claimed restriction (2) on singularities; the far endpoints just increase j by T. The prefactor in (4) can add simple poles but these are disjoint from the locations for either family.

On the line through $z_L$ and away from the exceptional heights of §1, (7) shows that poles occur exactly at the poles of $\mathcal D_x(q_L)$, and each is simple. Let G be the subgroup of $\mathbb R/\mathbb Z$ generated by
$$
       (D/\pi)\Im z\pmod 1
       \quad\text{at these nonexceptional poles}.
$$
Then $|G|=r$. In fact the nonconstant Fourier modes of the periodic tail of $d_h$ produce just these poles, with nonzero amplitudes. The least common multiple of their orders is its least period, including the value 1 when no such modes occur.

One may also include the factor $1+s/L$ in the coefficients. The new germ is
$$
       \mathcal A_x(z)+s\int_0^z\mathcal A_x(w)\,dw .
$$
In the rational case the same type and location restrictions persist, and the poles used for period recovery remain. In the irrational case analytic continuation through a boundary arc would also continue $\mathcal A_x$, by solving the first order linear differential equation obtained by differentiation. Thus the distinction is intrinsic to the expansion, not the choice of this prefactor.

### 6. Exact boundary energy for almost every phase

For Lebesgue almost every x, simultaneously for all I as in §1 and all determinations as there, the following limits hold:
$$
\begin{split}
 &\lim_{\epsilon\downarrow0}(1-2^{-4\epsilon})
   \int_I |\mathcal A_x(z_L+\epsilon+\mathrm i y)|^2\,dy
   =\frac{21}4\int_I
       \left|\frac{3e^{-s}x^{-2-z_L-\mathrm i y}}
                        {8e^{-2\mathrm i Dy}-1}\right|^2dy,\\
 &\lim_{\epsilon\downarrow0}(1-2^{-2\epsilon})
   \int_I |\mathcal A_x'(z_R-\epsilon+\mathrm i y)|^2\,dy
   =\frac{21}4\int_I
       \left|\frac{e^{-s}x^{-3}}{8e^{\mathrm i Dy}-1}\right|^2dy .
\end{split}                                                         \tag{11}
$$

Indeed for large h the only possible failure of $\Delta_h=2+\{8^h x\}$ is when $\{8^h x\}=O(8^{-h})$, a summable exceptional measure. Consequently $b_h=14+\epsilon_{h+1}$ eventually almost surely, where $\epsilon_j$ are the base-eight digits after the point. For normalized Lebesgue measure on $(2,16)$ they are independent and uniform. Put $c_h=\epsilon_{h+1}-7/2$ and $F(q)=\sum_{h\ge0}c_h q^h$. By (5), near the unit circle except at 1,
$$
             \mathcal D_x(q)= -\frac{qF(q)}{8q-1}
                        +\text{a holomorphic term}.
$$
For every lag $j\ge0$, the averages of $c_hc_{h+j}$ converge almost surely to $21/4$ for zero lag and 0 otherwise: split h into classes modulo $j+1$ and use the strong law. These countably many convergences hold simultaneously. Abel summation now gives weak convergence on the circle,
$$
             (1-R^2)|F(Re^{\mathrm i\theta})|^2\,d\theta
                       \ \longrightarrow\ (21/4)\,d\theta
                       \qquad(R\uparrow1),
$$
by testing all Fourier coefficients, including the total mass. The limit has no atoms. Transfer this to the two linear angle maps of §4, with $R=2^{-2\epsilon}$ and $2^{-\epsilon}$ respectively. The remaining factors converge uniformly on I, and bounded $L^2$ errors disappear by Cauchy–Schwarz after normalization. This proves (11).

[R]: a-sharp-remainder-at-every-phase.md
[F]: factorial-expansions-at-the-two-extremes.md
[BS]: https://web.ma.utexas.edu/mp_arc/c/10/10-29.pdf#page=12
