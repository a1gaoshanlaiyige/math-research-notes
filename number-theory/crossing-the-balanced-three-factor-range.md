# Crossing the balanced three-factor range
## Primes in local windows of reciprocal length, including the lower side of two thirds

> **导读。** 在 $X$ 附近长约 $U$ 的区间里滑动长约 $X/U$ 的小窗。把 $U$ 从 $X^{2/3}$ 再往下降一段固定的幂，筛分时会剩下三枚差不多大的因子。这里保留它们的整数卷积结构，在傅里叶积分上先作有理分箱，扭转两次求和。不同分母给出同一个约数变量，要在取平方以前合起来。这样对角项有了余量；非对角项出现两个弯曲坐标，交给前一篇的格点相位估计。结果是均方而不是每个短区间的素数定理。没有给出可观的数值端点。研究稿，未经外部同行评议。

### 1. Result

Let X be real tending to infinity. Write $P=\log X$, $H=X/U$ and $e(t)=\exp(2\pi i t)$. There is an **absolute** $\eta>0$ with the following property. For every fixed $0<\epsilon<1/100$, $C,D>0$, uniformly for
$$
 X^{2/3-\eta}\le U\le X^{7/10-\epsilon},\qquad
   1\le g\le P^C,\quad (b,g)=1,\quad HP^{-C}\le h\le HP^C,
$$
one has
$$
 \frac1U\int_{X-U}^{X+U}
 \left|\frac{\varphi(g)}h
       \sum_{\substack{x<p\le x+h\\ p\equiv b\bmod g}}\log p-1\right|^2 dx
                  \ll_{\epsilon,C,D} P^{-D}.                       \tag{1}
$$
Here p ranges over primes. The ratio of the two lengths is allowed to vary through the three-factor transition, without a logarithmic gap at $U=X^{2/3}$.

The upper side away from equality is from [Primes in local windows of reciprocal length][L]. We use its Type I and Type II estimates, **not** its final decomposition into products, near the join. We also use the discrete theorem in [Two curved coordinates and a lattice phase][K]. The earlier [prime partner graph, §3][G] allowed a variance error proportional to the square of the distance of the exponent below $2/3$, plus a logarithmic transition allowance. The purpose here is to remove both errors for some fixed distance. No priority claim is made.

First we give a separate estimate, independent of the prime inputs. The logarithmic saving on the linear Fourier transform in (2) below will be needed only for a zero dual mode. It does not assert a small sum at a frequency chosen separately for every small interval.

### 2. The three-factor estimate

In this section and through §6 suppose $U,H^2=X^{2/3+o(1)}$. Use three scales
$$
 A,B,C'=X^{1/3+o(1)},\qquad T=X/A\asymp BC',
 \qquad A/H\le P^{E},\quad T/H^2\le P^E
$$
with a fixed $E>0$. The letter $C'$ is a scale, not a derivative. Use $a\asymp A$ for an integer index, with $A/2\le a\le2A$. Assume
$$
 \begin{split}
 &\operatorname{supp} f\subset[-c_0 U,c_0 U],\qquad |f|\le1,\qquad
 \|f^{(j)}\|_\infty\le c_0^{j+1}(j!)^2 (P^E/H)^j,\\
 &F(\lambda)=\int f(Ut)e(-\lambda t)\,dt,\qquad
                 \sup_\lambda |F(\lambda)|\ll_J P^{-J}
                         \quad\text{for every fixed }J.           \tag{2}
 \end{split}
$$
Take $\alpha$ rational of denominator at most $P^E$, and a smooth function W supported in $[1/2,2]^2$, with derivatives of every fixed order bounded by fixed powers of P. Let $\sum |c_a|^2\le A P^E$ and $\max |c_a|\le X^{o(1)}$. Then for every fixed D,
$$
 \mathcal S=\frac1U\sum_a c_a\sum_{m,n} W(m/B,n/C')\,
                       f(amn-X)e(\alpha mn)\ll_D P^{-D}.           \tag{3}
$$
All constants can depend on the fixed data, including the logarithmic bounds just prescribed. As explained in §6, the neighborhood of the exponents can subsequently be taken of absolute positive size. We work with smooth dyadic weights to allow unrestricted Poisson summation in both short factors.

A convention about estimates will be useful. In §§2–5 write $\Pi$ for a possibly different bound $O(P^{O(1)})$ at each occurrence, with constants depending on the fixed data **but not** on a large auxiliary exponent K chosen below. We distinguish $\Pi_K$, which allows dependence on K, and $O_*(1)$ for bounds $X^{o(1)}$ as in [K]. A power saving disregards all these factors for fixed K. The distinction between $\Pi$ and $\Pi_K$ matters only on the diagonal.

Fourier inversion and $\theta=\alpha+\lambda a/U$ give
$$
 \mathcal S=\sum_a\frac{c_a}a\int
      F\left(\frac U a(\theta-\alpha)\right)e(-T_a(\theta-\alpha))
      \sum_{m,n}W(m/B,n/C')e(\theta mn)\,d\theta,\quad T_a=X/a.    \tag{4}
$$
Insert a smooth cutoff to $|\theta-\alpha|\le 2P^{E+6} A/H$, equal to one up to half this radius. Its derivatives of order j are $O_j((H/(A P^{E+6}))^j)$. The error is $O(X^{-100})$, since by (2) and integration by parts
$|F(\lambda)|\ll \exp(-c\sqrt{|\lambda|H/(U P^E)})$ (take the order a sufficiently small multiple of the square root). In particular the angular range has length at most $\Pi$.

Let $R_0=\lfloor P^K\rfloor$, with K sufficiently large compared to E and later chosen for D. Take a smooth nonnegative partition indexed by reduced $b/q$ with
$$
       1\le q\le R_0,\qquad |\beta|=|\theta-b/q|\le2/(qR_0).
$$
For instance use a fixed bump at argument $qR_0\beta$ equal to one on $[-1,1]$, and divide by the sum. Dirichlet approximation bounds the denominator below by one. Only $\Pi_K$ centers are used, the partition terms are bounded by one, and fixed derivatives are $\ll\Pi_K$. This is on the line; the numerators need not be in one residue interval.

### 3. The first transformation

At this center two-dimensional Poisson summation gives a sum over $l,k\in\mathbb Z$ of
$$
 \frac{e(-\bar b lk/q)}q
     \iint W(m/B,n/C')\,e(\beta mn+(lm+kn)/q)\,dm\,dn,
$$
where $\bar b$ is the inverse modulo q (use zero for $q=1$). Indeed separating the two residue classes gives complete sum $q e(-\bar b lk/q)$. For $l=k=0$ the absolute integral is $\ll\Pi T(1+T|\beta|)^{-2}$ by integration in m. Thus the zero modes are acceptable by (2), with arbitrary saving chosen after K. We do not estimate the other modes in this way.

Split the remaining integral by $\sigma=\operatorname{sgn}\beta$ and smooth dyadic pieces $|\beta|\asymp1/(qR)$, for common dyadic R ranging from $R_0/4$ upwards. Equivalently use bumps on $qR|\beta|$ supported on $[1/2,2]$. We may truncate with a final smooth central piece $|\beta|\ll1/(q X^{.40})$: there every nonzero mode is negligible by integration in a variable with nonzero frequency, since $B,C'=X^{1/3+o(1)}$. More explicitly the scaled gradient component for the larger of $|l|B,|k|C'$ is $\gg\max(|l|B,|k|C')/q$ there. The resulting bounds are summable by taking enough integrations.

For $R\le 2X^{.40}$, set $V=T/R^2$. Only
$$
 |l|\asymp C'/R,\quad |k|\asymp B/R,\qquad
          \operatorname{sgn} l=\operatorname{sgn} k=-\sigma
$$
need be kept. Otherwise a scaled gradient in m or n is $\gg T/(qR)$, with additional decay beyond the enlarged ranges by the same integrations. This covers one frequency zero. Constants in the enlarged ranges are fixed. Put $v=lk\asymp V$. All dyadic pieces and ranges can be taken with smooth cutoffs equal to one where a stationary point can occur.

Now write F as the integral in (2), using t for that bounded variable. The new parameter is $T_a(t)=T_a(1+t/H)$. In $m,n,\beta$ the phase is
$$
       \beta mn+(lm+kn)/q-T_a(t)\beta.
$$
Its sole possible stationary point in the indicated sign has
$$
 \beta_*=\frac{\sigma}{q}\sqrt{v/T_a(t)},\qquad
       m_*=-k/(q\beta_*),\qquad n_*=-l/(q\beta_*).
$$
Thus the main term for the integral, including the complete sum and the phase from $b/q-\alpha$, has exponential
$$
        e\left(-\frac{\bar b}q v
          -(b/q-\alpha)T_a(t)-\frac{2\sigma}q\sqrt{T_a(t)v}\right) \tag{5}
$$
and multiplier
$$
           \frac{e(-\sigma/8)}{q\sqrt{2|\beta_*|T_a(t)}}
$$
times the cutoffs and W at the stationary point. This is on scale $\sqrt{R/(qT)}$.

We detail the uniform error used here. On scaling by $B,C',1/(qR)$ the phase parameter is $T/(qR)$, and the amplitude derivatives are $O_*(1)$. Complete the product by replacing the two spatial factors by $m+k/(q\beta), n+l/(q\beta)$; the remaining phase is $-T_a(t)\beta-v/(q^2\beta)$. Subtracting its value at $\beta_*$ gives exactly $-T_a(t)(\beta-\beta_*)^2/\beta$. Thus on the scaled support we have a smooth reduction to a nonsingular quadratic form: absorb the scaled $\beta$ in one of the product coordinates and use $(\beta-\beta_*)/\sqrt{|\beta|}$ in scaled units in the last. The changes and their inverses have bounded derivatives on the relevant compact ranges. The original Hessian determinant is $2\beta_* T_a(t)$ and the signature is $-\sigma$. For a quadratic phase with parameter $\lambda$, Fourier inversion of the amplitude and the Gaussian integral (or first inserting Gaussian damping) give the leading stationary value with error bounded by the natural determinant prefactor times
$$
             O\left(\lambda^{-1}\int |\widehat W_0(s)|\,|s|^2 ds\right),
$$
where $W_0$ is the transformed amplitude. This follows by subtracting one from the Fourier-side quadratic exponential. The integral is $O_*(1)$ by fixed differentiations. This also handles a stationary point outside the support, by zero extension. Consequently the absolute error per mode is at most $O_*(\sqrt{R/(qT)}\,qR/T)$. Over $\ll V$ modes this is power saving, uniformly over all these R. If $R\ge X^{.28}$ the main terms themselves cost at most
$O_*(\sqrt T/R^{3/2})$, also a power saving.

### 4. A common divisor variable

From now on $R<X^{.28}$. Group the centers with $Q\le q<2Q$ for dyadic Q, and fix $\sigma$. Also separate the two signs of $b/q-\alpha$ and the case of equality. All dyadic and sign groupings used here have at most $\Pi$ choices for sufficiently large X, since $R_0<X$. There is **no** factor counting the individual centers in this assertion.

We give the reduction including the bounds on the smooth weights. Divide out $\sqrt{R/(QT)}$. Write $k=v/l$ and expand in a Fourier series in $lR/C'$ on one fixed enlarged interval, including a smooth cutoff to the original enlarged range away from zero. This gives summable factors $O((1+|r|)^{-2})$, an integer index r and a common coefficient
$$
   d_r(v)=\sum_{\substack{lk=v,\ \operatorname{sgn} l=\operatorname{sgn}k=-\sigma\\
                   lR/C'\text{ in the enlarged interval}}}
           e(r lR/(C'D_0)),\qquad |d_r(v)|\le \tau(v),
$$
where $D_0$ is the period and $\tau$ the ordinary divisor function. Use a fixed nonzero lower cutoff on $|l|R/C'$ in this sum. Neither a nor the individual center enters $d_r$. Fourier coefficients are taken with the summable factor removed. We have to estimate sums of the shape
$$
  \sqrt{\frac R{QT}}\sum_{v\asymp V}d_r(v)\sum_a\frac{c_a}a
           \sum_{b,q} e(-\bar b v/q)J_{a,b,q}(v),                  \tag{6}
$$
where, abbreviating $D_{bq}=b/q-\alpha$,
$$
 J_{a,b,q}(v)=\int f(Ut)\,w_{bq}(a/A,v/V,t)
       e\left(-D_{bq} T_a(t)-\frac{2\sigma}q\sqrt{T_a(t)v}\right)dt.
$$
The weights have fixed compact support in the scaled variables, including smooth localizations in $a/A$ and $v/V$ on enlarged positive ranges. They have every fixed derivative $O_*(1)$, uniformly in r. In t alone, derivatives through order two are $\ll\Pi$, independently of K. In fact the scaled l derivatives used to extract summability do not hit the angular partition or the angular cutoff as $v$ is fixed. Those factors themselves are bounded by one, and a positive number of t derivatives on them introduces a factor $H^{-1}$ or smaller against a possible $O_*(1)$, since $\partial_t^j\beta_*\ll_j 1/(qRH^j)$ for $j\ge1$. All other normalized factors and their required derivatives are $\ll\Pi$. We insert smooth cutoffs in t equal to one on the support of $f(Ut)$.

By Cauchy in v the square of (6) is at most
$$
       \frac{\Pi}{QR}\sum_{v\in\mathbb Z}
          \left|\sum_a\frac{c_a}a
                   \sum_{b,q}e(-\bar b v/q)J_{a,b,q}(v)\right|^2 , \tag{7}
$$
using $\sum_{v\asymp V}\tau(v)^2\ll V(1+\log V)^3$ by majorization with the fourfold divisor function. All J's are extended by zero. This is where it matters that we have grouped the centers before using Cauchy.

For every a we have a continuous energy bound
$$
          \sum_{b,q}\int |J_{a,b,q}(v)|^2 dv
                    \ll \Pi V QR H/T .                            \tag{8}
$$
Indeed Taylor expansion to first order in t leaves a residual phase with its first two derivatives $O(T/(qRH^2))\ll\Pi$. A Fourier series on a fixed enlarged interval in t, applied to the weight times this residual exponential, now majorizes $|J|$ by
$$
        \Pi\sum_{s\in\mathbb Z}(1+|s|)^{-2}
          \left|F\left(\frac{T_a}H
                \left(D_{bq}+\frac{\sigma}q\sqrt{v/T_a}\right)-s/D_3\right)\right|,
$$
with fixed period $D_3$. For any fixed s the frequency variable has absolute derivative $\asymp T/(HQRV)$, and its ranges have bounded overlap: the centers before the dilation and translation are spaced at least $1/(4Q^2)$ apart, the radii are $O(1/(QR))$ and $Q\le4R$. Use Plancherel in (2) and sum the series. This proves (8).

There are two related consequences of the angular cutoff. If $D_{bq}\ne0$ then $|D_{bq}|\ge1/(qP^E)$, which is much larger than $|\beta_*|$ for $K>E+10$. Thus $H/A\ll\Pi q$ in that case. The following uniform substitute for a polylogarithmic bound on $H/A$ suffices:
$$
               H/A\ll\Pi R.                                      \tag{9}
$$
For nonzero $D_{bq}$ use $q\le4R$, and for $D_{bq}=0$ use $1/(qR)\ll P^{E+6}A/H$ and $q\le P^E$. Also, in both cases on our support,
$$
            |D_{bq}+\beta_*|\gg 1/(qR).                           \tag{10}
$$

### 5. Modes after squaring

Expand (7) and apply ordinary Poisson summation in v. Each pair of centers and integer j gives a continuous integral with factor $e(-cv)$, where
$$
             c=j+\bar b/q-\bar b'/q'.
$$
The t and $t'$ integrations can be kept outside. For $|j|$ larger than a sufficiently large constant times $1+R/Q$, repeated integration in $v/V$ gives negligible total: the derivatives of the square-root part of the phase are $O(VR/Q)$ there, and $V\ge X^{2/3-.56+o(1)}$. We call $c=0$ the diagonal mode; we do not require $a=a'$.

For this mode $q=q'$ and $b\equiv b'\bmod q$. Given a center, there are at most $\Pi$ possibilities for the paired one, by the original angular range. Also
$$
                         |a-a'|\le C_4 A/H
$$
may be assumed, with a sufficiently large fixed $C_4$: otherwise the absolute derivative of the phase in $v/V$ is $\gg T/(QRH)$, by comparing $\sqrt{T_a(t)}$ and $\sqrt{T_{a'}(t')}$. Higher derivatives of the variable part are bounded by constants times this derivative in absolute value. The latter lower bound saves a fixed power since $R<X^{.28}$. The number of remaining partners for each a is $\ll\Pi$. Bounding paired integrals by the two squares, applying (8) and using the coefficient second moment, we obtain for this part of (7)
$$
              \ll\Pi H/(A R^2)\ll\Pi/R .                          \tag{11}
$$
This gains as many logs as desired by choosing K. In particular no $\Pi_K$ from individual rational centers is permissible here.

If $R\ge X^\delta$ for some fixed $\delta>0$, instead estimate (6) separately for each center at a cost $\Pi_K$. Divide the rows a into $O(R)$ intervals of length $\le c_5 A/R$, increasing the implied constant as necessary. In the square for each such interval the derivative in v of the difference of square-root phases is bounded by
$$
                    O\big((R/q)(c_5/R+1/H)\big)<1/2
$$
for a sufficiently small fixed $c_5$. Thus there is only the diagonal mode, up to negligible error. Cauchy over the intervals costs $O(R)$ times the sum of their squared estimates. The argument before the second inequality of (11) bounds the result by $\Pi_K H/(AR)$, which saves a power. It remains to handle $R=X^{o(1)}$ and $c\ne0$.

Now $|c|,1/|c|=O_*(1)$, since $|c|\ge1/(qq')$, and all the individual centers and retained j together number only $O_*(1)$. Write
$$
 x=\frac{\sigma}q\sqrt{A/a},\quad
 y=\frac{\sigma}{q'}\sqrt{A/a'},\quad
 D_1=q^2D_{bq},\quad D_2=(q')^2D_{b'q'},\qquad \tau_0=-(x-y)/c.
$$
The $D_i$ have common weak sign, by the initial grouping. In the variable $\tau=\sqrt{v/T}>0$, with $dv=2T\tau\,d\tau$, the phase is exactly T times
$$
 -D_1x^2(1+t/H)+D_2y^2(1+t'/H)
     -c\tau^2-2(x\sqrt{1+t/H}-y\sqrt{1+t'/H})\tau.
$$
Evaluate at
$$
             \tau_*=-\frac{x\sqrt{1+t/H}-y\sqrt{1+t'/H}}c .
$$
The one-dimensional quadratic estimate of §3 applies after smooth zero extension off $\tau\asymp1/R$. It gives $\sqrt T$ times a smooth weight with all fixed derivatives $O_*(1)$ in $a/A,a'/A,t,t'$, times the exponential of the stationary value, with error $O_*(T^{-1/2})$. That error still saves a power after the two row averages in (7).

Expand the stationary value through its linear terms in $t,t'$. The remainder and all its fixed derivatives in the four variables are $O_*(T/H^2)=O_*(1)$ and its exponential goes into the smooth weight. The retained phase is
$$
 \begin{split}
 &T\left(-D_1x^2+D_2y^2+(x-y)^2/c\right)
                  -\frac T{cH}u t+\frac T{cH}v' t',\\
 &u=(cD_1-1)x^2+xy,\qquad v'=(cD_2+1)y^2-xy.                     \tag{12}
 \end{split}
$$
Both $|u|$ and $|v'|$ are bounded below by $X^{-o(1)}$ on the weight support: there $\tau_*=\tau_0+O_*(1/H)$, and
$$
                u/c=D_1 x^2+x\tau_0
                    =\frac A a(D_{bq}+\beta_*)+O_*(1/H)
$$
at $v=T\tau_*^2$, with the analogous formula for the other coordinate. Use (10). This bound persists on the projection of the support when the time variables are integrated out.

Expand the smooth weight in a double Fourier series in $t,t'$ on a fixed enlarged square. After removing summable factors $(1+|s|)^{-2}(1+|s'|)^{-2}$ the row weights and their fixed derivatives are still $O_*(1)$. The other factors become translates of $F(Tu/(cH))$ and $\overline{F(Tv'/(cH))}$, with translations of their frequency arguments. Multiply each of these functions by $\sqrt{T/H}$. They satisfy [K, (2)][K] with $N=X^{1/3}$, by Plancherel applied to $t^j f(Ut)$ and $T/H=N^{1+o(1)}$; a translation costs nothing. The remaining prefactor is $\sqrt T/(T/H)=X^{o(1)}$.

Apply [K, §6][K] with $M=A,Z=T$ and row coefficients $A c_a/a$ and their conjugates. The hypotheses hold by (12), including the true mixed phase coefficient $-2/c$ and at least one of $|cD_1-1|,|cD_2+1|$ being at least one. Thus there is a power saving. Uniformity for the Fourier indices follows also by selecting an offending pair if it failed. This disposes of the nondiagonal modes.

### 6. Quantifiers in the saving

For prescribed data in §2 choose K so large that (11), even after square roots and all external dyadic sums, is smaller than $P^{-D-2}$. The exponent in (11) outside $1/R$ is independent of K. Then choose the saving J in (2) for the zero modes of §3. The remaining estimates give (3): if (3) failed, select a worst dyadic group and Fourier index after removing summable weights. Passing to a subsequence, $\log R/\log X$ either has positive limit or tends to zero. The first case uses the division into intervals of rows; in the second, (11) and (12) apply. In the latter case all the permitted choices after Poisson summation and Fourier separation on the nondiagonal are harmless by the sequence formulation of [K].

More explicitly there exists an absolute $\eta_1>0$ for which one may replace the asymptotic exponent assumptions in §2 by
$$
       X^{1/3-\eta_1}\le A,B,C',H\le X^{1/3+\eta_1},
$$
keeping $T=X/A\asymp BC'$, both polylogarithmic inequalities and the other hypotheses. This means uniformity for each fixed family of data (including any subpower envelope for the coefficients), not an estimate independent of its constants. Otherwise for each integer $i\to\infty$ take a family violating the assertion for $\eta_1=1/i$. Choose its K and J as above. Choose a counterexample with X so large that all diagonal and zero-mode bounds, including the external summations, are below a tenth of its required $P^{-D}$, and all fixed losses depending on $i$, including $P^K$, $P^D$, all polylogarithmic and other subpower bounds through the first i derivative orders used, are $\le X^{1/i}$. For products of losses impose this on the products as well. Here a violating family has arbitrarily large counterexamples; the zero and diagonal estimates use only fixed inequalities with slack in the exponents, or (9). In the resulting sequence all exponent assumptions hold with $o(1)$, even if the fixed data of the individual families vary. In particular the scaled derivative bounds and the summability losses in applying [K] are still subpower. The same two cases for R now contradict failure. This explains why the power-width assertion need not shrink with the requested logarithmic saving.

### 7. Transfer to primes

It suffices in addition to [L, Theorem][L] to treat a fixed small neighborhood $|\log U/\log X-2/3|\le\eta$, with $0<\eta\le 1/4000$ sufficiently small absolutely. On the rest of the upper side decrease the margin in [L] if necessary. We specify the decomposition to avoid using a three-prime remainder estimate.

Take the smooth even probability kernel $\phi$, $\phi_s(t)=s^{-1}\phi(t/s)$, of [L, §2][L] and put
$$
     s=HP^{-F_0},\qquad
     \nu=\sum_{|n-X|\le 3U}
          \left(\varphi(g)1_{n\equiv b\bmod g}\Lambda(n)-1\right)
                             \delta_{n-X},\qquad
     f=P^{-C-3}\nu*\phi_s*\phi_s ,
$$
where $F_0$ is sufficiently large in terms of C and D. We use the following estimates from [L, (2),(3),(6),(13)][L], with the explicit checks through this neighborhood in [G, §3][G].

* The function f satisfies (2) of the present paper. In particular the bound for F is the linear-phase case of [L, (3)][L], from [Matomäki, Pandey, Pliego, Teräväinen and Wang, Theorem 1.2 (1.4)][M] and the model subtraction there.
* Type I: with any coefficients of modulus at most one,
$$
       \sum_{m\le X^{.48}} a_m\sum_{n\ge1}1_{mn\equiv b\bmod g}
                      f(mn-X)\ll_J U P^{-J}.
$$
The congruence may also be omitted.
* Type II: for arbitrary coefficients of modulus at most one,
$$
      \sum_{M_0<m\le2M_0,\ n\ge1} a_m b_n f(mn-X)
                      \ll_J U P^{-J},\qquad
             HP^{C_*}/4\le M_0\le2\sqrt X ,
$$
for $C_*$ sufficiently large for J. Fixed multiplicative losses at the lower endpoint may be absorbed by increasing $C_*$. A product congruence is separated at cost at most g by fixing residues.

For clarity, no lower bound $U>X^{2/3}$ is used in these estimates. One can take a fixed margin $.005$ in the bilinear proof in [L]. The localized interval $Y=X^{3/5+.005}$ is shorter than U, $Y/H^2$ saves a power and $X^{2/5}Y/X$ grows by a power. Below $M_0=X^{2/5}$ the three error ratios $M_0 U^3/X^{5/2}, M_0^{3/2}U^2/X^2,M_0^2 U/X^{3/2}$ save powers, and the Type I errors $X^{.005}\sqrt{M_0}/H,X^{.0025}M_0/\sqrt X$ save powers in their own range. These are precisely the checks for this use of [G, §3][G].

Here is the required reduction. For each fixed integer $k\ge1$,
$$
            \sum_{|n-X|\le 4U}\tau(n)^k\ll_k U P^{O_k(1)} .         \tag{13}
$$
Indeed take prime factors $\le X^{1/4}$ with multiplicity and accumulate successive products, closing a block as soon as it reaches $X^{1/4}$. Each closed block is $\le X^{1/2}$; there are at most four, plus a possible remainder block. The larger prime factors are at most four in number. By submultiplicativity $\tau(n)^k$ is at most a constant times the largest $\tau(d)^{5k}$ over the small blocks (allow $d=1$). Sum over all $d\mid n,d\le\sqrt X$. The harmonic sum for $\tau(d)^{5k}$ is bounded by a fixed power of P by majorizing by the $2^{5k}$-fold divisor function. For the latter majorization one may assign each of the successive units in an exponent to the subset of the $5k$ divisors using it, in nested order; the counts determine the original exponents. This proves (13), since $U\gg\sqrt X$.

In the convolution algebra of arithmetic functions write $\mathbf1(n)=1$, $\delta$ for the unit and $\mu_0=\mu 1_{n\le X^{.05}}$. On integers $\le4X$ use
$$
          \Lambda=(\log)*\mu_0*
                 \sum_{j=0}^{20}(\delta-\mathbf1*\mu_0)^{*j}.
$$
This follows by multiplying out the finite geometric series: the omitted convolution power is supported above $X^{1.05}$. Expand, and split all factors by a smooth dyadic partition with support in $[1/2,2]$ after scaling. There are at most 42 factors, hence a fixed power of P choices, and the product of the scales is comparable to X. The only sharp truncations are on the small Möbius factors. Coefficients formed by grouping factors are bounded by $P^{O(1)}\tau(n)^{O(1)}$ at their product index n. This follows by counting ordered factorizations prime by prime. Such coefficients have subpower maximum (use the elementary divisor bound) and polylogarithmic mean square on their own dyadic intervals. For Type I and II they may be truncated at $P^{C_1}$ with as large a log saving as desired, by (13): on a discarded term $\tau$ of the full product exceeds a large log power, and total absolute multiplicity at that product is bounded by another fixed divisor power. Fix $C_1$ and the required savings before choosing $C_*$.

If a factor has scale $B_1\ge X^{.53}$ it is unrestricted apart from its smooth weight and possible logarithm. Its complementary product m is $\le X^{.48}$. Replace the smooth weight (including the possible logarithm) at n by its value at $X/m$, with error $O(P/H)$ where either value is relevant, by the support of f. This error is acceptable by (13); use Type I on what remains.

Next put $Y_1=HP^{C_*}$. If a subset of the scales has product in $[Y_1,X/Y_1]$, apply Type II to the smaller of this group and its complement, splitting its index into dyadic intervals. Fixed endpoint factors are harmless by the choice of $C_*$; one can split at $\sqrt X$ as in [L, §7][L] (on the larger side use the complementary index). The condition on the first index in such a split is part of its own coefficient.

It remains to describe the groups when no such subset exists. Every individual scale is then below $Y_1$, since all are below $X^{.53}$. Set $y=\log Y_1/P$ and arrange the exponents of the scales in decreasing order. At the first crossing of y the sum must exceed $1-y$, so the new exponent exceeds $1-2y$. There are at least two such large factors and at most three. In fact at least three are required: any exponent not above $1-2y$ can be added to the first one without exceeding $1-y$, and consequently is less than $3y-1$. The total of at most 42 such small exponents is $O(\eta)+o(1)$ (scales are at least a positive constant). With only two large exponents this is inconsistent with total $1+O(1/P)$ for sufficiently small absolute $\eta$. Thus precisely three large factors occur, all unrestricted. Each has exponent $1/3+O(\eta)+o(1)$. Group the largest together with all the small factors to form a, leaving the other two scales $B,C'$. The grouped scale A is $\gg X^{1/3}$ by comparison with the geometric mean of the three groups, and is below $Y_1$ since it is still less than $X/Y_1$. Splitting the actual a into a bounded number of dyadic pieces changes A by fixed factors. In particular
$$
                 A/H\ll P^{C_*},\qquad
                 T/H^2=X/(AH^2)\ll P^{2C_*},
$$
the second by $A\gg X^{1/3}$ and $A\ll HP^{C_*}$. All the exponent conditions in §6 hold on taking $\eta$ sufficiently small in terms of $\eta_1$, independently of the log powers. Fix a modulo g and open the remaining product congruence by additive characters modulo g. This gives exactly (3) with allowed weights and coefficients after increasing E, so again gives arbitrary log saving.

We have proved $\sum_n 1_{n\equiv b\bmod g}\Lambda(n)f(n-X)\ll_J UP^{-J}$ for every J. The restriction to $|n-X|\le3U$ costs only $O((s+1)P)$ at the ends. For the unit lattice term take $m=1$ in Type I. It follows that
$$
              \|\nu*\phi_s\|_2^2=P^{C+3}\int f\,d\nu
                               \ll_J U P^{-J}.
$$
Averaging $\nu*\phi_s$ over the sliding h-window and using Cauchy now proves (1): smoothing and rounding at both ends cost $O(P^{C+1}(s+1)/h)$, and higher powers of primes cost $O(P^{C+2}/h)$ since there is at most one per exponent in that window. This finishes the transfer. $\square$

[L]: primes-in-local-windows-of-reciprocal-length.md
[G]: the-prime-partner-graph.md
[K]: two-curved-coordinates-and-a-lattice-phase.md
[M]: https://arxiv.org/pdf/2610.09567#page=2
