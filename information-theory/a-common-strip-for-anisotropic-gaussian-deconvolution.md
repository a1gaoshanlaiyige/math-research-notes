# A common strip for anisotropic Gaussian deconvolution
## Sharp hidden-mass exponents in fixed dimension

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim. The scalar input is [T, How much of a Gaussian mixture can hide in its tail?](how-much-of-a-gaussian-mixture-can-hide-in-its-tail.md). No coding result is needed.*

> **导读**　有多个坐标，而且每条轴上的噪声大小不同。只看感兴趣的方向会损失信息，逐轴单独解题又会把同一份误差预算重复使用。正确答案只需要一个公共参数：它同时控制每条轴上椭圆的膨胀程度。
>
> 证明里出现了两种相反的运算。把各个一维检验相乘，要先把预算分开；要证明谁也无法构造出更强的检验，却要把所有椭圆同时放进同一条复数带里。这个公共参数让两边的数值正好相等。结果允许有些轴没有噪声，另一些轴的噪声已经与被观察的正常波动一样大；在这些端点处要分清“藏一个点”和“藏在一个小邻域里”。

### 1. Statement

Take fixed dimension $`m`$ and a real symmetric operator $`0\le S\le I`$ on $`\mathbb R^m`$. Given any mixing law for $`X`$, observe
$$
                    Y=X+(I-S)^{1/2}Z,\qquad Z\sim\gamma=\mathcal N(0,I)
$$
with independent noise. The null corresponds to $`X\sim\mathcal N(0,S)`$, giving $`Y\sim\gamma`$. Denote the observed law by $`P`$. For $`j=\chi,\mathrm H`$, use distance budgets
$$
    \chi^2(P,\gamma)\le c_*e^{-h}
              \quad\text{or}\quad \mathsf H^2(P,\gamma)\le c_*e^{-h},
                      \qquad c_*>0\text{ fixed},\quad h\to\infty .
$$
Chi-square is the integral of $`(dP/d\gamma-1)^2`$ against $`\gamma`$, infinite if $`P`$ is not absolutely continuous. Squared Hellinger distance integrates $`(\sqrt{dP}-\sqrt{d\gamma})^2`$ using any common dominating measure. Logs are natural. Write
$$
           T_j(B,h)=\sup\{\Pr(X/\sqrt h\in B):
                                 \text{the stated budget holds}\}.
$$
Here $`B`$ is a Borel set; we allow arbitrary mixing laws depending on $`h`$.

For $`0<\rho<1`$ put $`T=\operatorname{arcosh}(1/\rho)`$. Define
$$
 F_\lambda(\rho)=
 \begin{cases}
 \displaystyle
    \frac{\rho\sinh T\cosh(\lambda T)}{\sinh((1-\lambda)T)},
                                          &0\le\lambda<1/2,\\[2mm]
 \displaystyle \rho+\frac{\lambda}{1-\lambda},
                                          &1/2\le\lambda<1 .
 \end{cases}                                                         \tag{1}
$$
At $`\rho=1`$ set $`F_\lambda(1)=1/(1-\lambda)`$. At $`\rho=0`$ take zero for $`\lambda<1/2`$, and the displayed second formula for $`\lambda\ge1/2`$. Write $`q_\rho(\lambda)=1/(2F_\lambda(\rho))`$, using $`1/0=+\infty`$; set $`q_\rho(1)=0`$. In all expressions a zero coordinate incurs zero cost even if $`q=+\infty`$. With
$$
                 L_\chi=1/2,\qquad L_{\mathrm H}=1
$$
define in an orthonormal eigenbasis of $`S`$, with eigenvalues $`\rho_i`$,
$$
 \boxed{\displaystyle
          R_j(z)=\min_{0\le\lambda\le L_j}
                    \left(\lambda+\sum_{i=1}^m z_i^2 q_{\rho_i}(\lambda)\right).}
                                                                         \tag{2}
$$
This is invariant under the choice of eigenbasis.

**Theorem 1.** For every closed $`B`$ and open $`O`$,
$$
 \begin{split}
      \limsup_{h\to\infty}\frac1h\log T_j(B,h)&\le-\inf_{z\in B}R_j(z),\\
      \liminf_{h\to\infty}\frac1h\log T_j(O,h)&\ge-\inf_{z\in O}R_j(z).
 \end{split}                                                          \tag{3}
$$
If $`S<I`$ strictly, then also
$$
                   \lim_{h\to\infty}-h^{-1}\log T_j(\{z\},h)=R_j(z)
                       \qquad(z\in\mathbb R^m).                      \tag{4}
$$
For each $`z`$ the lower mass bound on an atom in (4), or on a neighborhood in (3), can use support $`\|X\|\le K\sqrt h`$ for any fixed $`K>\max(4,\|z\|)`$. Upper mass bounds are unrestricted. Formula (4) need not hold if $`S`$ has eigenvalue one: in a noiseless coordinate a hidden atom remains observable as an atom, with very different cost.

**Theorem 2.** For a unit vector $`D`$ and $`x>0`$,
$$
 \boxed{\displaystyle
   \lim_{h\to\infty}-h^{-1}\log T_j(\{z:\langle D,z\rangle\ge x\},h)
      =\min_{0\le\lambda\le L_j}\left(
                    \lambda+\frac{x^2}{2\langle D,F_\lambda(S)D\rangle}
                                \right).}                             \tag{5}
$$
The value at $`\lambda=1`$ inside this minimum is one. For Hellinger distance the limit is unchanged by restricting support to $`\|X\|\le K\sqrt h`$ for any fixed $`K>\max(4,x)`$, for chi-square it suffices that $`K>\max(4,\sqrt{2+2x^2})`$. At $`x=0`$ the exponent is zero.

In particular the answer for a half-space uses the spectral distribution of $`S`$ in direction $`D`$, not simply its directional variance. The distinction from scalar projection enters through the first line of (1).

The problem is about the modulus of an extreme latent mass at one specified observed null. It differs from estimating the observed mixture density uniformly over a class, as in [Minimax bounds for estimating multivariate Gaussian location mixtures](https://arxiv.org/abs/2012.00444). For related questions on tail mass in the distribution of latent effects see [Brennan, Korlakai Vinayak and Jamieson (2020)](https://proceedings.mlr.press/v119/brennan20a.html). We use only the scalar argument in [T] and develop the multivariate steps below.

### 2. Rewriting the scalar rate

For now assume $`0<S<I`$. For an individual eigenvalue $`0<\rho<1`$ use $`L=1-\rho^2`$, $`T=\operatorname{arcosh}(1/\rho)`$, so $`\sqrt L=\tanh T`$. The first line of (1) is equivalent to
$$
          q_\rho(\lambda)=
          \frac1{2\rho}\left(1-\frac{\tanh(\lambda T)}{\sqrt L}\right)
                                  \qquad(0\le\lambda\le1/2).
$$
At $`1/2`$ this agrees with the other expression
$$
           q_\rho(\lambda)=\frac{1-\lambda}
                                    {2(\rho+(1-\rho)\lambda)}
                                       \qquad(1/2\le\lambda\le 1).
$$
The function is convex and decreasing. On the two open pieces,
$$
 (-q_\rho'(\lambda))^{-1/2}=
 \begin{cases}
     x_1\cosh(\lambda T),\qquad
                         x_1=\sqrt{2\rho\sqrt L/T},&0<\lambda<1/2,\\
     \sqrt2(\rho+(1-\rho)\lambda),&1/2<\lambda<1 .
 \end{cases}                                                         \tag{6}
$$
The left and right endpoint values at $`1/2`$ are precisely $`x_2`$ and $`x_3`$ of [T, (2)] with $`x_2<x_3`$, giving the upward derivative jump. The first value at zero is the focal coordinate of [T].

For the scalar exponents $`I_{j,\rho}`$ of [T, (3)–(4)] we have
$$
           I_{j,\rho}(t)
                =\min_{0\le\lambda\le L_j}
                         \{\lambda+t^2 q_\rho(\lambda)\}
                                   \qquad(t\ge0).                    \tag{7}
$$
Indeed one minimizes using (6): the minimizer starts at zero, traverses $`(0,1/2)`$ when $`x_1<t<x_2`$ and reaches $`1/2`$ at $`x_2`$. For Hellinger distance it leaves $`1/2`$ at $`x_3`$ and reaches one at $`\sqrt2`$. In the first open piece $`t=x_1\cosh(\lambda T)`$, so $`\tanh(\lambda T)=\sqrt{t^2-x_1^2}/t`$ and $`1/T=x_1^2/(2\rho\sqrt L)`$. Substituting yields the ellipse formula; the second piece follows by substituting $`t=\sqrt2(\rho+(1-\rho)\lambda)`$.

An allocation identity follows. Fix $`z\ne0`$ and retain only its nonzero coordinates. There are strictly positive $`\omega_i`$ on these coordinates, summing to one, such that
$$
        R_j(z)=\sum_i \omega_i I_{j,\rho_i}(|z_i|/\sqrt{\omega_i}).   \tag{8}
$$
For any admissible allocation the sum is at most the left side, by evaluating every scalar minimization at the same $`\lambda`$. To attain equality take a minimizer $`\lambda_*`$ in (2). At an interior point choose
$$
      -z_i^2 q'_{\rho_i,+}(\lambda_*)\le \omega_i
                               \le -z_i^2 q'_{\rho_i,-}(\lambda_*)
$$
with sum one. Such a choice exists by the two one-sided derivative inequalities at the minimum. At zero keep only the lower bounds, at $`L_j`$ only the upper bounds; the same inequalities allow strictly positive weights summing to one since all retained slopes are strictly negative. Then each $`\omega_i\lambda+z_i^2 q_{\rho_i}(\lambda)`$ is minimized at $`\lambda_*`$, giving (8). In particular if $`0<\lambda_*<1/2`$ the weights satisfy
$$
                 |z_i|=\sqrt{\omega_i}\,x_{1i}
                                      \cosh(\lambda_* T_i).           \tag{9}
$$

### 3. Multiplying tests: the upper mass bound

Keep $`0<S<I`$ and work in the eigenbasis. We detail the sign issue since cancellations along one coordinate cannot simply be discarded along the others.

For any fixed radius $`R'>0`$, scalar noise variance $`1-\rho_i`$ and scale $`h_i\to\infty`$, [T, (18)–(24)] supplies a real test $`f_i`$ with
$$
 \begin{gathered}
 0\le E_{\gamma_1}f_i\le e^{o(h_i)},\qquad
       \|f_i\|_{2,\gamma_1}\le e^{h_i/2+o(h_i)},\\
          \|f_i\|_\infty\le e^{h_i+o(h_i)}
                               \quad\text{for the Hellinger test},\\
 F_i(t):=E f_i(t+\sqrt{1-\rho_i}\,Z_i)\ge0\quad(t\in\mathbb R),\\
 F_i(t\sqrt{h_i})\ge
                    \exp\{h_i I_{j,\rho_i}(|t|)-o(h_i)\}
                                             \quad(|t|\le R').
 \end{gathered}                                                       \tag{10}
$$
Here $`\gamma_1`$ is standard scalar normal. For chi-square take the cutoff disk in [T, §4] large enough for $`R'`$; for Hellinger use the capped test. The errors are uniform on the indicated compact sets. Nonnegativity of the mean follows by integrating the third line against the scalar null prior. The test itself need not be nonnegative.

For a fixed $`z\ne0`$ take the product of the tests with $`h_i=\omega_i h`$ from (8), using the constant one on omitted coordinates. Choose $`R'`$ larger than every $`|z_i|/\sqrt{\omega_i}+1`$. By independence under the null and conditional independence given the **whole** hidden vector, the product test $`f`$ has
$$
 \begin{gathered}
           0\le E_\gamma f\le e^{o(h)},\qquad
                         \|f\|_{2,\gamma}\le e^{h/2+o(h)},\\
           \|f\|_\infty\le e^{h+o(h)}
                                       \quad(j=\mathrm H),\\
               E[f(Y)\mid X]=\prod_i F_i(X_i)\ge0 .
 \end{gathered}
$$
Consequently $`E_P f\le e^{o(h)}`$. For chi-square use Cauchy–Schwarz; for Hellinger bound the signed mean difference above by $`2\mathsf H\|f\|_{2,\gamma}+\mathsf H^2\|f\|_\infty`$. The tests are integrable under the respective budgets. For any $`\epsilon>0`$ there is a fixed open neighborhood of $`z`$ on which $`X/\sqrt h`$ forces the conditional expectation to be at least $`e^{h(R_j(z)-\epsilon)}`$ eventually, by (8), continuity and (10). Thus the event has probability at most $`e^{-h(R_j(z)-\epsilon)+o(h)}`$. At $`z=0`$ use probability at most one.

A finite cover gives (3) for compact sets on the upper side. For any $`0\le S\le I`$ and any $`K_0>0`$ one also has
$$
        \Pr\{\|X\|\ge K_0\sqrt h\}
                          \le 2P\{\|Y\|\ge K_0\sqrt h\}.             \tag{11}
$$
Indeed the noise has nonnegative projection in the hidden direction with probability at least half. Under $`\gamma`$ the event on the right has probability at most $`2^{m/2}e^{-K_0^2 h/4}`$ by the exponential moment. For an event of null probability $`p_0`$, bound its probability under $`P`$ by $`p_0+\sqrt{c_*}e^{-h/2}\sqrt{p_0}`$ for chi-square or $`(\sqrt{p_0}+\sqrt{c_*}e^{-h/2})^2`$ for Hellinger. This removes the compactness restriction: for chi-square the possible tail exponent grows without bound, and for Hellinger the rate in (2) is at most one.

### 4. The common strip: existence of a hidden atom

Continue to assume $`0<S<I`$. Fix $`z`$, $`K>\max(4,\|z\|)`$ and $`\epsilon>0`$. We prove that an atom of mass at least
$$
                       p_*=\exp\{-h(R_\chi(z)+\epsilon)\}             \tag{12}
$$
at $`z\sqrt h`$ is feasible for the chi-square budget on the prescribed support. As in [T, §3], look at relative densities of the observed laws coming from this compact mixing ball with that mandatory atom. The relative Gaussian kernel is continuous in $`L^2(\gamma)`$ as the center varies on the ball, by products of the scalar integrals in [T, (6)]. Hence this family is convex and norm compact: weak convergence of the remaining mixing law implies convergence of the integrals in norm by uniform approximation of the continuous kernel map by finite-rank interpolants.

Suppose it misses the closed ball of radius $`\sqrt{c_*}e^{-h/2}`$ around the constant one. Projecting one onto the convex set gives a unit real separator $`f`$ in $`L^2(\gamma)`$ with the larger values on the set. Write $`\mathcal T f`$ for the conditional mean at a specified center, continued analytically by integrating the product Gaussian kernels. Subtract from $`f`$ the constant $`\min_{\|t\|\le K\sqrt h}\mathcal T f(t)`$ to get $`g`$. With $`b=\int g\,d\gamma`$,
$$
 \mathcal T g\ge0\ \text{on the real ball},\qquad
 p_* \mathcal T g(z\sqrt h)> b+\sqrt{c_*}e^{-h/2},\qquad
 \|g\|_2\le2+|b|.
$$
The possible negative contribution to $`b`$ from null centers outside the ball is at most
$`2^{m/4}(2+|b|)e^{-K^2h/8}`$
by the exponential moment for $`\mathcal N(0,S)`$, conditional Jensen and Cauchy–Schwarz. In particular $`b\ge-e^{-h}`$ eventually. Taking $`D_*=\max(b,e^{-h/2})`$ and $`F(w)=\mathcal T g(\sqrt h\,w)/D_*`$, we obtain the following three estimates with constants independent of the separator:
$$
 \begin{split}
   p_* F(z)&\ge c_0>0,\\
   h^{-1}\log|F(w)|&\le\frac12+
      \sum_i\left(\frac{(\Re w_i)^2}{2(1+\rho_i)}
                      +\frac{(\Im w_i)^2}{2(1-\rho_i)}\right)+O(h^{-1})
                                                    \quad(w\in\mathbb C^m),\\
   h^{-1}\log|F(t)|&\le\sum_i\frac{t_i^2}{2\rho_i}+o(1)
                                               \quad(t\in\mathbb R^m,\ \|t\|\le2).
 \end{split}                                                          \tag{13}
$$
The second is the product Gaussian norm bound, using $`\|g\|_2/D_*\le3e^{h/2}`$. For the third, $`F`$ is nonnegative on the real ball of radius $`K`$ and its integral there under $`\mathcal N(0,S/h)`$ is at most two. The complex bound allows uniform approximation on the polydisk $`|w_i|\le3`$ by a polynomial of degree at most $`C h`$ in each coordinate, to error at most $`e^{-h}`$, by truncating the power series from the polydisk of radii six. On the cube of side $`2/h`$ centered at $`t`$, the density of $`\mathcal N(0,S/h)`$ is at least $`c_1 h^{m/2}\exp(-h\sum t_i^2/(2\rho_i)-O(1))`$. The polynomial's absolute integral on the cube is therefore at most $`\exp(h\sum t_i^2/(2\rho_i)+O(\log h))`$. Apply the one-dimensional polynomial supremum versus integral estimate in [T, (13)] successively to all coordinates; the cost is only polynomial in $`h`$. This proves (13).

Let $`\lambda_*`$ minimize (2) for chi-square. If $`\lambda_*=1/2`$, the second line of (13) evaluated at $`z`$ gives $`F(z)\le e^{h R_\chi(z)+o(h)}`$. If $`\lambda_*=0`$, the derivative condition and (6) give $`\sum_i z_i^2/x_{1i}^2\le1`$, so $`\|z\|\le\sqrt2`$; the third line gives the same conclusion. These arguments include $`z=0`$.

Suppose $`0<\lambda_*<1/2`$. Use (9). On the strip $`0\le\Re\zeta\le1/2`$ take the holomorphic curve
$$
        w_i(\zeta)=\operatorname{sgn}(z_i)\sqrt{\omega_i}\,x_{1i}
                                         \cosh(T_i\zeta),              \tag{14}
$$
with identically zero components at the omitted coordinates. Then $`w(\lambda_*)=z`$. On the left boundary all the entries are real and
$`\|w\|^2\le\sum_i\omega_i x_{1i}^2\le 2`$.
On the right boundary, for every retained $`i`$, $`w_i/\sqrt{\omega_i}`$ runs along its scalar ellipse. More precisely these are the ellipses in the original center coordinates of [T, (10)]: focal length $`x_{1i}`$, major semiaxis $`x_{1i}\cosh(T_i/2)`$ and minor semiaxis $`x_{1i}\sinh(T_i/2)`$.

Let $`\Psi_i`$ be the scalar function [T, (10)] with parameter $`\rho_i`$. On that ellipse it equals the complex obstacle of [T, (7)], and on the focal segment the real obstacle. It is harmonic in the open ellipse off that segment. Thus the bounded function
$$
                 U_*(\zeta)=\sum_{i:z_i\ne0}
                        \omega_i\Psi_i(w_i(\zeta)/\sqrt{\omega_i})
$$
is harmonic in the open strip and continuous up to its boundary. Indeed each coordinate in (14), after scaling, traverses strictly nested confocal ellipses away from the segment when $`0<\Re\zeta<1/2`$. By (13),
$$
                h^{-1}\log|F(w(\zeta))|-U_*(\zeta)
$$
is subharmonic, bounded above, and at most $`o(1)`$ uniformly on both vertical boundaries. The constant term on the right boundary is exactly $`1/2`$ because the weights sum to one. The same bound holds inside: one may add
$`\delta(\Re((\zeta-1/4)^2)-1/16)`$
before applying the maximum principle on expanding rectangles and let $`\delta\downarrow0`$ afterward. At $`\lambda_*`$ the function $`U_*`$ equals $`R_\chi(z)`$ by (8) and the real values of [T, (10)]. In every case we have contradicted the first line of (13) using (12). This proves the compactly supported atom claim for chi-square.

### 5. The outer Hellinger regime

If a minimizer for $`R_{\rm H}`$ occurs at $`\lambda\le1/2`$, the chi-square construction suffices since $`\mathsf H^2\le\chi^2`$. For the remaining range the following construction works whenever $`0\le S<I`$, including zero eigenvalues.

Fix $`1/2\le\lambda\le1`$ and let
$$
    p=\exp\left\{-h\left(\lambda+
                      \sum_i z_i^2 q_{\rho_i}(\lambda)+\epsilon\right)\right\}.
$$
Add this atom at $`z\sqrt h`$ to the null mixing law, with weight $`1-p`$ left on that law. Let $`k`$ be the relative density of $`\mathcal N(z\sqrt h,I-S)`$ against $`\gamma`$. For $`r'=1/\lambda\in[1,2]`$, direct integration yields
$$
       E_\gamma k^{r'}
          =C(S,r')\exp\left\{
              h\sum_i \frac{r'(r'-1)z_i^2}{2(1+(r'-1)\rho_i)}\right\}
          =C(S,r')\exp\left\{r'h\sum_i z_i^2 q_{\rho_i}(\lambda)\right\}.
                                                                         \tag{15}
$$
The constant is finite since all $`\rho_i<1`$. The squared difference between $`\sqrt{1+p(k-1)}`$ and one is bounded by both $`|p(k-1)|^2`$ and $`|p(k-1)|`$, hence also by the power $`r'`$. From (15) the squared Hellinger cost is $`O(e^{-h-r'\epsilon h})`$. At $`\lambda=1/2`$ the same bound with $`r'=2`$ holds for chi-square itself.

In this construction truncate the null centers to radius $`K\sqrt h`$ and renormalize that part, keeping the atom. The removed probability is $`O(e^{-K^2h/4})`$ with $`K>4`$. In general if a mixing law is modified by conditioning on an event of probability $`1-\eta`$, the new observed measure is dominated by $`(1-\eta)^{-1}`$ times the old and the integral absolute difference is at most $`2\eta`$. These bounds also hold here with $`\eta`$ the discarded null fraction. Thus squared Hellinger distance between the two laws is at most $`2\eta`$, and one plus chi-square against $`\gamma`$ increases by a factor at most $`(1-\eta)^{-2}`$. These facts preserve the required budgets for all large $`h`$.

Together with §§3–4 this proves (3)–(4) when $`0<S<I`$. In particular the common strip is needed only for the inner Hellinger regime and for chi-square.

### 6. Zero and unit eigenvalues

First record a semicontinuity fact. In a fixed eigenbasis each extended cost $`z_i^2 q_{\rho_i}(\lambda)`$ is nonnegative and jointly lower semicontinuous in $`(z_i,\rho_i,\lambda)`$ on the closed parameter ranges. At $`\rho_i=1`$ this follows by taking $`T\to0`$ in (1), with the second formula near $`\lambda=1`$. At $`\rho_i\to0`$ the first formula of (1) tends to zero for $`\lambda`$ bounded away below $`1/2`$, since $`\rho_i\sinh T`$ stays bounded and the quotient of hyperbolic functions decays. At $`(0,1/2)`$ use $`q_{\rho_i}(\lambda)\ge q_{\rho_i}(1/2)=1/(2(1+\rho_i))`$ for approach from the left, and continuity from the right. At $`z_i=0`$ nonnegativity suffices. Compactness in $`\lambda`$ gives attainment of (2) and the same lower semicontinuity for its minimum.

**Upper bound.** For $`0<\delta<1/2`$ replace $`Y`$ by $`\sqrt{1-2\delta}\,Y+\sqrt{2\delta}\,Z'`$ with independent standard normal $`Z'`$. This preserves the null and contracts both distances by conditional Jensen. In distribution the new experiment can be represented with
$$
     S_\delta=(1-2\delta)S+\delta I,\qquad
          X_\delta=\sqrt{1-2\delta}\,X+\sqrt\delta\,Z''
$$
and independent noise of covariance $`I-S_\delta`$, with $`Z''`$ a fresh independent standard normal. This follows by adding the noise covariances. Now $`0<S_\delta<I`$. Given $`X/\sqrt h\in B`$ for a nonempty compact set $`B`$, the conditional probability that $`X_\delta/\sqrt h`$ lies within distance $`\delta`$ of $`\sqrt{1-2\delta}\,B`$ is at least half eventually for each fixed $`\delta`$, by independence. Apply the strict-matrix upper bound to this closed enlargement. Let $`\delta\downarrow0`$ using compactness and the semicontinuity just proved. This gives the desired compact upper bound. Equation (11) extends it to all closed sets.

**Lower bound at zero eigenvalues.** Suppose $`S<I`$ but $`S`$ has a kernel. If $`z`$ lies in the range of $`S`$, set its hidden kernel coordinates identically zero and solve the problem in the range, where the eigenvalues are strictly positive. The kernel output then supplies independent standard normal coordinates. If $`S=0`$ and $`z=0`$ use the deterministic zero prior. If $`z`$ has nonzero kernel projection, (2) forces $`\lambda\ge1/2`$. For chi-square take $`\lambda=1/2`$, and for Hellinger take the minimizing value; §5 applies directly in either case. Thus (4) holds for every $`S<I`$.

**Lower bound at unit eigenvalues.** Fix an open neighborhood $`O`$ of $`z`$ and take $`K>K'>\max(4,\|z\|)`$. Use $`S'=(1-\delta)S`$ with $`\delta>0`$ small. The rate for $`S'`$ tends to that for $`S`$ at fixed $`z`$: use lower semicontinuity and evaluate at a minimizing $`\lambda`$ for $`S`$, noting the zero coordinates of the spectrum stay zero. For fixed $`\delta`$, construct the atom for $`S'`$ supported in the ball of radius $`K'\sqrt h`$ with distance budget $`c_* e^{-h}/4`$. Add to the hidden vector independent noise of covariance $`\delta S`$, and use physical noise of covariance $`I-S`$. The output law is unchanged from the $`S'`$ experiment. To enforce support, condition the added noise alone to have norm at most $`(K-K')\sqrt h`$. Its discarded fraction is at most
$$
             2^{m/2}\exp(-(K-K')^2 h/(4\delta)).
$$
Choose $`\delta`$ small enough to make this $`o(e^{-h})`$ and use the conditioning estimates of §5. Given the original atom, with conditional probability tending to one the shifted vector divided by $`\sqrt h`$ lies in $`O`$. Sending $`\delta`$ to zero proves the neighborhood lower bound, hence Theorem 1.

### 7. Directional tails

Minimize (2) first at fixed $`\lambda<1`$ over $`\langle D,z\rangle\ge x`$ with $`x>0`$. If $`\langle D,F_\lambda(S)D\rangle=0`$ the cost is infinite there. Otherwise Cauchy–Schwarz gives the minimizer
$$
                      z=\frac{x F_\lambda(S)D}
                                   {\langle D,F_\lambda(S)D\rangle} ,
                                                                         \tag{16}
$$
with the cost in (5). At $`\lambda=1`$ every point has cost one and we may choose $`z=xD`$. These minima are unchanged as infima over the open half-space: slightly increase $`x`$ in the same formula with $`\lambda`$ fixed. The minimum over $`\lambda`$ is attained; this follows for instance by the same semicontinuity at the only possible jump, or by using (2) on the bounded optimizer sets below. This proves (5) from (3).

For the support assertion, convexity of $`q_\rho`$ and the tangent at one give $`q_\rho(\lambda)\ge(1-\lambda)/2`$, also at the spectral endpoints. When $`j=\mathrm H`$, a minimizing pair with $`\lambda<1`$ therefore satisfies
$$
                    \lambda+(1-\lambda)\|z\|^2/2\le1,
$$
so $`\|z\|\le\sqrt2`$. If $`\lambda=1`$ use $`xD`$. When $`j=\chi`$, all costs are at least $`\|z\|^2/4`$, and evaluating at $`\lambda=1/2`$, $`z=xD`$ gives a bound of $`1/2+x^2/2`$. This proves the asserted radius bounds, allowing an arbitrarily small increase of $`x`$ and using a neighborhood inside the required half-space. For $`x=0`$ the null prior, truncated at any allowed radius and renormalized if necessary, puts probability at least one half in the closed half-space by symmetry. The truncation cost is negligible for both distances by §5.

The common parameter in (5) is essential. In the open interval $`0<\lambda<1/2`$, applying (1) before taking the directional average is in general different from applying it to $`\langle D,SD\rangle`$. In contrast, the outer branch is affine in the eigenvalues. The statement is for a fixed covariance matrix of the noise and arbitrary dependence between the hidden coordinates. It does not assume that an unobserved, variable covariance matrix can be replaced by its average.
