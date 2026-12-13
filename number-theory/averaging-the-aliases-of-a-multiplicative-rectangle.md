# Averaging the aliases of a multiplicative rectangle
## Local prime variance up to the exponent 32/45

> **导读。** 在 $X$ 附近长约 $U$ 的区间内看长度约 $X/U$ 的滑窗。随 $U$ 增长，乘法格点带来的舍入误差变得棘手。先把矩形的一条边求完，剩下一个平移采样和的模平方。对其傅里叶展开中的同一段分母，我们有两种估法：固定真实位移，用不同斜率的分离性；或固定整步，用二次扭转的四次矩。第二种方法要先提走大系数，给它们另备一个不随采样位置变化的绝对上界。两种估法在临界处相遇，把均方素数定理的上端从 $7/10$ 推到 $32/45$ 以下。均方结论不是对每一个短窗的断言。研究稿，未经外部同行评议。

### 1. Statement

Let $P=\log X$, $H=X/U$, with X a large real number. For fixed $0<\epsilon<1/100$ and $C,D>0$, uniformly for
$$
 X^{7/10}\le U\le X^{32/45-\epsilon},\qquad g\le P^C,\quad
 (b,g)=1,\quad HP^{-C}\le h\le HP^C ,
$$
where g is a positive integer, we have
$$
 \frac{1}{U}\int_{X-U}^{X+U}
 \left|\frac{\varphi(g)}{h}
       \sum_{\substack{x<p\le x+h\\p\equiv b\bmod g}}\log p-1\right|^2\,dx
                     \ll_{\epsilon,C,D} P^{-D}.                    \tag{1}
$$
The inner sum is over primes. Together with [the preceding three-factor paper][B] this gives the whole range from $X^{2/3-\eta}$ to $X^{32/45-\epsilon}$ for some absolute $\eta>0$: take the upper part below $7/10$ by the proof here too, as specified in §6. In particular there is no transition interval missing at $7/10$.

We use the test, smaller-factor calculation, continuous rectangle and prime transfer of [Primes in local windows of reciprocal length][L], with parameter checks below. Our new estimate replaces its rounding step. With the old step, a localizing length Y had to satisfy $Y\ll H^2$ with room to spare. Here $Y/H^2$ may grow as a power of X. The proof does **not** improve the discrepancy separately for each fixed pair of shifts.

### 2. Parameters and the rectangle

Put $e(t)=\exp(2\pi i t)$, $r=\log_X H$, so $13/45+\epsilon\le r\le3/10$. Take $\sigma=\epsilon/1000$. As in [L, §2][L], let
$$
 s=HP^{-F},\qquad
 \nu=\sum_{|n-X|\le3U}(\varphi(g)1_{n\equiv b\bmod g}\Lambda(n)-1)
                            \delta_{n-X},\qquad
 f=P^{-C-3}\nu*\phi_s*\phi_s,
$$
where $\Lambda$ is von Mangoldt's function, F is fixed sufficiently large and $\phi_s(x)=s^{-1}\phi(x/s)$ with the normalized even bump of that section. We need
$$
 \sum_{M<m\le2M,\ n\ge1} a_m b_n f(mn-X)\ll_J UP^{-J},\qquad
              HP^{C_J}\le M\le 2\sqrt X,                           \tag{2}
$$
for every fixed J, with $C_J$ sufficiently large, and coefficients of modulus at most one.

For $M\le X^{3r-1/2-\sigma}$ use [L, §4][L]. In place of the exponent margin there, use $\sigma/4$. The three bounds at its discrete averaging and slope steps hold since
$$
 \frac{MU^3}{X^{5/2}}\le X^{-\sigma},\qquad
 \frac{M^{3/2}U^2}{X^2}\le X^{(5r-3/2)/2-3\sigma/2},\qquad
 \frac{M^2U}{X^{3/2}}\le X^{5r-3/2-2\sigma}.
$$
In its phase approximation through degree four the discarded error is at most $P^{O(1)}X^{\sigma/4}U^5/X^4$, a power saving. The test cancellation on intervals of length $O(U)$ is unchanged.

For larger M write
$$
 \rho=\log_X M,\quad y=\max(3/5,1-\rho)+3\sigma,\quad Y=X^y.
$$
On a smooth partition into $O(U/Y)$ windows with centers $Z=X+O(U)$, the summand uses $w(mn-Z)$ with w a translate of f times a smooth cutoff on scale Y. We have
$$
 \operatorname{supp}w\subset[-Y,Y],\quad |w|\ll1,\quad
 |w^{(j)}|\ll_j(P^F/H)^j,\quad
 \left|\int w(x)e(Q(x))\,dx\right|\ll_J YP^{-J}                     \tag{3}
$$
for each real quadratic (or lower degree) polynomial Q. Indeed the argument of [L, §2][L] applies at every such Y, and at U for any fixed degree, by [Matomäki–Pandey–Pliego–Teräväinen–Wang, Theorem 1.2 (1.4)][M] with exponent margin $\sigma$. The progression and the smoothing normalization cost at most fixed log powers, and $s$ still grows as a power for removal of the model.

Set
$$
 A=MY/Z,\quad B=Y/M,\quad L=Y^2/Z=AB,\quad
 K=M/H,\quad V=MH/Y,\quad E=K/V=Y/H^2.
$$
Here $A\gg X^{3\sigma}$, $B\gg X^{.09}$ and $B/A\gg1$. Also $y<.634$, $L/H\ll X^{-.019}$ and $V\ge X^{.02}$. For the last two bounds the worst case is at $\rho=3r-1/2-\sigma$ and the smallest r.

Write $I=(M,2M]$ and $F_0(m,n)=1_I(m)w(mn-Z)$. As in [L, §5][L], the fourth power of the localized bilinear sum is at most a constant times ZY times
$$
 \sum_{m,n,u,j} F_0(m,n)\overline{F_0(m,n+j)}
                \overline{F_0(m+u,n)}F_0(m+u,n+j).
$$
This uses Cauchy in m and then in the $O((Z/M)B)$ pairs $(n,n+j)$. We seek a bound $O_J(YL P^{-J})$ for this sum for every J. The terms $u=0$ cost $O(YB)$; keep $0<|u|\le20A$ and drop $m+u\in I$ at cost $O(YL A/M)$. With $x=mn-Z$, $a=mj$, $b'=Zu/m$, the product becomes
$$
 G(x;a,b')=w(x)\overline{w(x+a)}\,\overline{w(x+b')}w(x+a+b')
$$
up to $O(P^F L/H)$ per term on the support of the first two factors. Indeed $|u(n-Z/m)|+|uj|\ll L$, and there are $O(YL)$ terms there.

For each nonzero u in range and **real** $m\in I$, put
$$
 g_{b'}(x)=w(x)\overline{w(x+b')},\qquad
 D_u(m,t)=\frac{m}{Y}\sum_{n\in\mathbb Z} g_{b'}(m(n+t)).
$$
The exact sum of G over n and j is $(Y/m)^2|D_u(m,-Z/m)|^2$. Consequently it suffices to replace the following average by its constant Fourier term with arbitrary log saving:
$$
 \frac1M\sum_{m\in I\cap\mathbb Z} C(m,-Z/m)
       =\frac1M\int_I\int_0^1 C(m,t)\,dt\,dm+O_J(P^{-J}),
 \quad C(m,t)=\frac{(M/m)^2}{A}\sum_{0<|u|\le20A}|D_u(m,t)|^2.       \tag{4}
$$
The normalization is $MAB^2=YL$. In particular all the j's have been summed **before** estimating the aliases.

### 3. A separation estimate after averaging in the scale

Use the Fourier transform with phase $e(-\xi x)$. The coefficient of $e(kt)$ in $D_u$ is
$$
 d_{u,k}(m)=Y^{-1}\widehat g_{b'}(k/m)
            =Y^{-1}\widehat g_{b'}\big((k/u)b'/Z\big).             \tag{5}
$$
By (3), $|D_u|\ll1$ and its j-th derivative in t is $O_j((KP^F)^j)$. We may truncate to $|k|\le K_0=K X^\sigma$ with error $O(X^{-5})$, by a sufficiently large fixed number of integrations by parts. The derivative in m of the **untruncated** series at fixed t is $O(P^F/V)$, by the defining sum: $|n+t|+|db'/dm|\ll Y/M$ on the support.

Use dyadic groups
$$
 J_0\le |u|<2J_0,\qquad D_0\le d<2D_0,\qquad
 d=|u|/\gcd(k,|u|).
$$
The cuts on k and u are always understood. Write $\mathbb E_m$ for $M^{-1}\int_I dm$. In a group,
$$
 \frac1A \sum_u \mathbb E_m\sum_{k\ \text{in group}}|d_{u,k}(m)|^2
                  \ll \frac{J_0}{A D_0}.                         \tag{6}
$$
Indeed substitute $b'=Zu/m$ separately in each integral. Then $|b'|\asymp YJ_0/A$ and $|dm|/M\ll A\,|db'|/(YJ_0)$. At fixed $b'$ the distinct rationals $k/u$ are separated by $\gg J_0^{-2}$, so their frequencies in (5), **in units of $1/Y$**, are separated by
$$
                 \gg Y^2/(Z A J_0)=B/J_0\gg 1.
$$
The sum of squares over these distinct points is $O(1)$ after normalization: use disjoint intervals of length a small constant times $1/Y$, bounding each value of $|\widehat g_{b'}|^2$ by its local average plus the integral of its absolute derivative. Apply Plancherel to $g_{b'}$ and $xg_{b'}$. Each slope occurs for $O(J_0/D_0)$ values of u. Integrating proves (6).

### 4. A second estimate, and a uniform absolute envelope

For fixed u take an **exact** denominator $d\mid |u|$. The slopes $\alpha=k/u$ in this group are spaced by at least $1/d$ and number $O(K_0d/|u|)$ since $K_0\gg A$. Use the centered period $T=256Y$ and let $c_{\alpha,n}$ be the normalized Fourier coefficients of
$$
                    w(x)e(\alpha x^2/(2Z)).
$$
There is no wrap for $|b'|\le20Y$. The autocorrelation formula in (5) reads
$$
 d_{u,k}(m)=\frac{T}{Y}e(\alpha b'^2/(2Z))
                  \sum_n |c_{\alpha,n}|^2 e(-nb'/T).               \tag{7}
$$

Put $e_0=y-2r$ so $E=X^{e_0}$, and let $\omega=e_0+.005$. In (7) call a term large if $|c_{\alpha,n}|^2>X^{-\omega}$. In a fixed group $(u,d)$,
$$
 \sum_{\alpha,n\ \text{large}}|c_{\alpha,n}|^2\ll1.                \tag{8}
$$
In fact the vectors for one slope are orthonormal on the period, and between distinct slopes numbered in order the inner products are
$O(\mu|i-j|^{-1/2})$ with $\mu=\sqrt{Xd}/Y$, by [L, (5)][L]. We have $\mu\ll\sqrt{M/Y}$ and
$$
          X^\omega\sqrt{M/Y}=X^{(\rho+y)/2-2r+.005}\ll X^{-.02}.
$$
For any set of at most $C_0 X^\omega$ vectors the Gram matrix therefore has norm $\le 1+o(1)$ by the absolute row sum bound. Choosing a large enough fixed $C_0$ first rules out that many large terms by Bessel, and proves (8). In particular the sum of the suprema in m of the absolute values of the large parts of (7) is bounded, even though their phases depend on m.

For the remaining terms, [L, (4)][L] gives
$$
 \sum_{\alpha,n\ \text{not large}} |c_{\alpha,n}|^4
   \ll X^{-\omega}+\frac{\sqrt{Xd}}Y
                                  \sqrt{\frac{K_0d}{|u|}}.         \tag{9}
$$
This fourth-moment bound applies to a subset: in the dual sum use only those vectors, and use Bessel for each slope as before. Explicitly, if $S_i$ is the sum of fourth powers for that slope restricted to the subset, the sum of cubes is $O(\sqrt{S_i})$. The cross terms in the squared norm of the dual sum with weights $c|c|^2$ are bounded by $O(\mu\sqrt{\#\{\alpha\}}\sum_i S_i)$, using the absolute row sums of $|i-j|^{-1/2}$ off the diagonal. This proves (9) by Cauchy; the equal-slope terms cost $X^{-\omega}\sum_i S_i$.

For each fixed u, averaging the squared absolute value of the remaining part of (7) over m costs at most $O(A/J_0)$ times its average in $b'$ over the period. Parseval and (9), summed over u and its relevant divisors with the normalization of (6), bound its squared mass by
$$
 X^{o(1)}\left( X^{-\omega}
         + X^{\sigma/2} D_0 \sqrt{A/J_0}\,\mathcal T\right),
               \qquad \mathcal T=\frac X{Y^{3/2}\sqrt H}.           \tag{10}
$$
Here and below the subpower factors come only from logarithms, fixed constants and divisor counts. In (10), $J_0/A$ from the number of shifts has canceled the change-of-variable loss; we used $\sqrt{XK_0/J_0}/Y\asymp X^{\sigma/2}\sqrt{A/J_0}\,\mathcal T$.

In each dyadic group $(J_0,D_0)$ choose the smaller of the bounds in (6) and (10), ignoring the common $X^{o(1)}$ allowance. In the first case retain nothing; in the second retain the large terms of (7). Call the resulting trigonometric polynomial in t, for each u, $D_u^+(m,t)$. We have
$$
 \sup_u\sum_k\sup_{m\in I}|[e(kt)]D_u^+(m,t)|\ll X^{o(1)}           \tag{11}
$$
by (8) and the divisor bound. The brackets denote Fourier coefficient extraction. By Parseval,
$$
 \frac1A\sum_u\mathbb E_m\int_0^1|D_u-D_u^+|^2dt
 \ll X^{o(1)}
 \left(X^{-\omega}+X^{\sigma/2}
          \min\{A\mathcal T,\sqrt{\mathcal T}\}\right)+O(X^{-5}). \tag{12}
$$
Indeed $D_0\ll J_0$ gives the first option directly from (10). The geometric mean of $J_0/(AD_0)$ and $D_0\sqrt{A/J_0}\,\mathcal T$ is $(J_0/A)^{1/4}\sqrt{\mathcal T}$. This is why the short shift groups cause no loss in the second option.

The right hand side of (12), multiplied by $E X^\sigma$, is $O(X^{-2\sigma})$. To see this, for $\rho\ge2/5$ use
$$
 E\sqrt{\mathcal T}=X^{(2+y-9r)/4}
            \le X^{(3\sigma-9\epsilon)/4}.
$$
For $\rho<2/5$ use
$$
 E A\mathcal T\asymp X^{(2\rho+y-5r)/2}
           \le X^{(1.4+3\sigma-5r)/2}.
$$
In particular it is the intersection of the two estimates for the aliases, not a statement about an individual rational slope, that gives $r>13/45$.

### 5. Sampling only the nonconstant modes

Define $C^+$ as in (4) using the polynomials $D_u^+$, and write $C^-=C-C^+$. Let $c_l^\pm(m)$ denote their Fourier coefficients in t. We have
$$
 \sum_l\sup_{m\in I}|c_l^+(m)|\ll X^{o(1)},\qquad
 \mathbb E_m\sum_l |c_l^-(m)|^2
                    \ll X^{-2\sigma}/(E X^\sigma).                 \tag{13}
$$
The first follows by convolution from (11), including the factor $(M/m)^2$. For the second use Cauchy in u, (12) and the sup bounds on both series. There is room to absorb the additional $X^{o(1)}$ in this estimate by the displayed exponents after (12).

Divide I into intervals W of comparable length
$$
                  V_0=V P^{-F-J-6}.
$$
On each choose a real $m_W$ for which $\sum_l |c_l^-(m_W)|^2$ is at most twice its mean there (take any point if identically zero). Freeze the first argument of the **full** C there, not that of each part separately. This costs $O(P^{-J-5})$ in (4), on either side, by the derivative estimate following (5). For the frozen terms keep $|l|\le 2K_0$, with $O(X^{-5})$ error by the same Fourier truncation applied to C. The zero coefficients agree up to $O(1/V_0)$ from integer counts. No derivative bounds for either piece of (13) are needed.

For $0<|l|\le 2K_0$ one has, as in [L, (11)][L],
$$
 S_W(l)=\sum_{m\in W\cap\mathbb Z} e(-lZ/m),\qquad
                       \sum_W |S_W(l)|^2\ll M.                     \tag{14}
$$
Indeed $\lambda=|l|Z/M^3$ satisfies $\lambda M\gg1$ and $\lambda V_0\ll X^\sigma/A=o(1)$. Split at integer and half-integer first derivatives. Each W meets at most two pieces. On each piece use $O(\min(V_0,\lambda^{-1/2}))$ on the first two intersections counting from derivative distance zero, and $O(\min(V_0,(i\lambda V_0)^{-1}))$ thereafter with i intervening full windows. These are the second and monotone first derivative estimates, respectively. Squaring and summing costs $O(1/\lambda)$ per piece, and there are $O(\lambda M)$ pieces. These bounds do not require $V_0>K$.

For the plus part the contribution of nonzero l, divided by M, is bounded by
$$
 \frac1M\sum_{0<|l|\le2K_0}\sup_m|c_l^+(m)|
                     \sum_W |S_W(l)|
                         \ll X^{o(1)}/\sqrt{V_0}
$$
by (13)–(14). For the minus part use Cauchy over W and l jointly. The cost is
$$
 \ll \frac1M
 \left(\frac M{V_0}\,\frac{X^{-2\sigma}}{E X^\sigma}\right)^{1/2}
                      (M K_0)^{1/2}
        \ll X^{-\sigma}P^{O(1)}
$$
by the choice of $m_W$ and $K_0/V=E X^\sigma$. This proves (4).

### 6. Continuous term and transfer

To identify the right side of (4), expand the full square and integrate in t. After restoring $YL$ this gives
$$
 \sum_{0<|u|\le20A}\sum_{|j|\le10B}
        \int_I\frac{dm}{m}\int G(x;mj,Zu/m)\,dx .
$$
The support supplies the cut on j. Adding $u=0$ costs $O(YB)$, and $j=0$ costs $O(YA)$. This is the continuous rectangle of [L, §6][L]. For clarity, after the substitution $a=mj$ the kernel against $|\widehat g_a(\xi)|^2\,d\xi\,da/|a|$ for nonzero j is
$$
           \sum_{|u|\le20A}\sum_{j:\ a/j\in I,\ 0<|j|\le10B}
                                  e(-\xi Zuj/a).
$$
Both A and B are at least fixed powers. The small-a and high-frequency deletions, Diophantine approximation and geometric-sum bound there apply unchanged. They reduce to
$\xi=\alpha a/Z+O(P^{O(1)}/Y)$, with reduced slopes $\alpha$ of denominator $P^{O(1)}$ or less, $|\alpha|\ll P^{O(1)}(1+X/(HY))$. The two fourth moments in that section use (3) and
$$
 \frac{\sqrt X}{Y}\big(1+X/(HY)\big)^{1/2}
                     \ll X^{-.04},
$$
since $y\ge.6$ and $r\ge13/45$. Thus they still save every log power, and the continuous sum is $O_J(YL P^{-J})$ for every J. We have proved (2) on adding the $O(U/Y)$ localized estimates.

Finally [L, §7][L] transfers (2) to (1). The Type I error for $M\le X^{.48}$ there is bounded, up to log factors after normalization, by
$$
      X^{.005}\sqrt M/H+X^{.0025}M/\sqrt X ,
$$
still a power saving. With $Y_1=HP^{C_*}$ the least-prime-factor decomposition stops at a product in $[Y_1,X/Y_1]$ since $Y_1^3<X$. The inclusion-exclusion truncation before stopping uses only Type I lengths since $Y_1 X^{O(1/\log P)}<X^{.48}$. All stopped terms use (2) with the smaller factor, with log losses from the progression and the least-factor comparison. The smoothed variance identity and unsmoothing apply as there: $s$ grows as a power, $h+2s=o(\sqrt X)$ and F can be fixed arbitrarily large before requesting the log savings. This proves (1).

For the join claimed in §1, the very same argument covers $3/10<r\le3/10+\sigma/10$: the last two smaller-factor exponents of §2 are then at most $-5\sigma/4$ and $-3\sigma/2$, and all the larger-factor margins still hold. Apply [the three-factor result][B] with upper margin $\sigma/20$ for the rest. $\square$

[L]: primes-in-local-windows-of-reciprocal-length.md
[B]: crossing-the-balanced-three-factor-range.md
[M]: https://arxiv.org/pdf/2610.09567#page=2
