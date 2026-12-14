# A deterministic tree test for the price of feedback
## A fixed compensation interval and a small observation coefficient

*Research draft. We use the projection estimates in [D], the channel correspondence in [F] and, only for the last expansion, [C]. No external review, formal verification or priority claim.*

> **导读**　给定一个固定的调节区间，公开信号逐渐变弱。最优控制的损失小到每个幂次都看不见。指数常数是多少？
>
> 本文把这个问题转成一批不含噪声的线性可行性问题。沿树枝给出不同的扰动，在分岔之前只能交出一份共同的答卷。能抵挡的最大能量就是所求的常数，至多要除去可数多个区间宽度。这里没有证明这批例外一定为空。
>
> 从随机控制到树，只用改变观察路径的权重。反向比较费事：确定性问题允许看见当前扰动再选动作，实际控制却不能预看下一次噪声。为此先选一个对所有分支都合用的标量，再反过来选要跟随的分支。即使时间无限长，也只需要反复使用一棵有限树。

### 1. Two experiments

Let $`\gamma`$ be standard normal law, with density $`\varphi`$ and distribution function $`\Phi`$. Put $`g={\bf1}_{|x|<1}`$. For fixed $`b_-<b_+`$ and $`0<a<2`$ write

```math
 l_a=1-a/2,\qquad h_a=1+a/2,\qquad
 {\cal B}_a=\operatorname{conv}\{(b_-,l_a),(b_-,h_a),(b_+,0)\}.
```

Use predictable controls $`(b_t,u_t)\in{\cal B}_a`$ in a common filtration with Brownian motions B and W. For small positive $`\lambda`$ the experiment is

```math
 \begin{split}
 dX_t&=-X_t\,dt/2+dB_t,\quad X_0\sim\gamma,\\
 dY_t&=dW_t-\lambda u_tX_t\,dt,\quad Y_0=0,\quad
 d[B,W]_t=\lambda u_t\,dt .
 \end{split}                                                       \tag{1}
```

Only Y is public. Let $`\pi_t`$ denote conditional expectation given Y through t; for a function f put $`\pi_t f=\pi_t[f(X_t)]`$. With $`m_t=\pi_t[u_t X_t]`$ and $`b^0(x)=g(x)b_-+(1-g(x))b_+`$, write

```math
 \begin{split}
 D_T&=\frac1T E\int_0^T
  \left[|b_t-b^0(X_t)|\,|1-X_t^2|+\tfrac12\lambda^2 m_t^2\right]dt,\\
 \Delta(\lambda,a)&=\lim_{T\to\infty}\inf D_T
                      =\sup_{T>0}\inf D_T .                        \tag{2}
 \end{split}
```

All strategies and spaces satisfying (1) are allowed. The last equality follows from superadditivity of unnormalized optimal costs, by dropping the earlier public history on a later piece, which only lowers the squared projection. See [D, *Which output directions determine the fourth-order feedback cost?*](which-output-directions-determine-the-fourth-order-feedback-cost.md), §1. Put

```math
       {\cal L}f=(f''-xf')/2,\qquad D f=f'-xf,
       \qquad T_t=\exp(t{\cal L}).
```

Pair functions by integration against $`\gamma`$, denoted by $`(\ ,\ )`$, and use $`|\cdot|_2`$ for the corresponding second norm.

Here is the deterministic problem. Take any **finite** rooted tree. Each edge has a positive duration and a constant real input v. Along every root-to-leaf path require

```math
                      \tfrac12\int v^2\,dt\le E .                  \tag{3}
```

There is no common time bound. A witness on the tree consists of probability densities $`\rho_t`$ relative to $`\gamma`$ with bounded second norms, and measurable fluxes $`j_t`$ satisfying

```math
 \begin{split}
  l_a g\rho_t&\le j_t\le h_a g\rho_t,\qquad (x,j_t)=0,\\
  \frac d{dt}(f,\rho_t)&=({\cal L}f,\rho_t)+v_t(D f,j_t).
 \end{split}                                                       \tag{4}
```

The first line is required almost everywhere. The second is in integrated form for all polynomials, including endpoints. Start at $`\rho_0=1`$. The state at each node starts **all** its children. There is only one witness on each edge; a continuation is not known on its incoming edge. The length and input of the current edge may be used on that edge. These are linear constraints in functions, not a finite-dimensional linear program.

Let $`J(a)`$ be the supremum of the E for which **every** tree satisfying (3) admits such a witness. In particular the existential quantifier comes after the tree, not after an individual branch.

**Theorem 1.** The function J is positive, finite, nondecreasing and right continuous on $`(0,2)`$. For every $`0<a<2`$,

```math
 \boxed{\displaystyle
 J(a-)\ \le\ \liminf_{\lambda\downarrow0} -\lambda^2\log\Delta(\lambda,a)
 \ \le\ \limsup_{\lambda\downarrow0} -\lambda^2\log\Delta(\lambda,a)
 \ \le\ J(a).}                                                     \tag{5}
```

Thus except at most countably many widths the exact logarithmic rate is $`J(a)`$. At every width the two outer bounds are the exact one-sided limits of the rates from smaller and larger widths respectively. The test for J contains neither $`\lambda`$ nor $`b_+-b_-`$.

**Coding interpretation.** [F, *A positive feedback cost smaller than every power*](a-positive-feedback-cost-smaller-than-every-power.md), §§1–2, gives strictly positive analytic $`12\times8`$ channels realizing the interval $`[1,1+d]`$ with $`0<d\le1`$. Normalize it to our interval by taking $`a=d/(1+d/2)`$ and multiplying the coefficient of u by $`1+d/2`$; the observed product and the cost are unchanged. Thus (5) applies for $`0<a\le 2/3`$ in that construction. At fixed channel, with noiseless feedback, n uses, list bound M and error $`\varepsilon`$, the optimal number of equiprobable messages satisfies

```math
 \log(M^*/M)=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)
       +\left[\tfrac12+2\varphi(1)(b_+-b_-)-\Delta\right]\log n
       +o(\log n) .                                                \tag{6}
```

Here C is capacity, V the common positive row variance. The input from [F] covers average or maximal error, arbitrary positive integer list bounds and compact interior ranges of error. The small-signal limit concerns the coefficient in (6), not a uniform finite-code rate.

The proof of the upper bound on the exponent uses finitely many changes of public law on each fixed tree. In the opposite direction, one witness tree suffices, possibly very large and depending on $`\lambda`$. A scalar projection at a node is used to pick the next edge. This choice is made **before** the public increment on that step. A negative Sobolev norm, smoothed on just the stochastic side, permits this tracking even for measurable selectors.

### 2. Bounds on deterministic witnesses

Write $`H_i`$ for the normalized probabilists' Hermite polynomials, $`H_0=1`$, and use subscripts on functions for coefficients in this orthonormal basis when there is no time ambiguity. Then

```math
 {\cal L}H_i=-iH_i/2,\qquad D H_i=-\sqrt{i+1}\,H_{i+1}.
```

On the mass-zero subspace use the norm and inner product

```math
 |z|_-^2=\sum_{i\ge1}z_i^2/i,\qquad (z,p)_-=\sum_{i\ge1}z_i p_i/i,
 \qquad {\cal J} z=-\sum_{i\ge1}\frac{\sqrt{i+1}}i z_i H_{i+1}.       \tag{7}
```

The second argument may have nonzero mass. In particular

```math
 |{\cal J}z|_2^2\le2|z|_-^2,\qquad
 |({\cal J}-{\cal J}_K)z|_2^2\le 2|z|_2^2/K,
```

where $`{\cal J}_K`$ retains $`1\le i\le K`$.

On every branch of energy at most E one has

```math
 \sup_t|\rho_t|_2^2+\int\sum_{i\ge1}i(\rho_t)_i^2\,dt\le C_E,\qquad
 |\rho_t-\rho_s|_-\le C_E\sqrt{|t-s|}.                              \tag{8}
```

Indeed the derivative of the squared norm through index k is bounded above by

```math
 -\tfrac12\sum_{i=1}^k i\rho_i^2+C v^2 |j|_2^2 .
```

The constant mode does not move, and $`|j|_2\le 2|\rho|_2`$. Integrate, pass to the limit and apply Gronwall. The norm of the time derivative in (7), squared and integrated, is bounded by the same estimates. This proves (8), without a factor depending on the length. It also gives
$`\int|\rho_t-1|_2^2dt\le C_E`$.

For any fixed tree with bounded inputs, even if the inputs and width vary convergently on that tree, witnesses with a common second norm bound are compact in the following sense. Pass to a subsequence with each state coefficient converging uniformly on each edge, by its differential equation, and with weak convergence in space-time second norm for the fluxes. The state limit is weakly continuous in second norm, with weak convergence at every time and also in space-time. Positivity, mass one, all the linear equalities and the inequalities in (4) pass to the limit. In particular J is nondecreasing and right continuous: if $`a_i\downarrow a`$ and $`E<\lim_i J(a_i)`$, take limits on each fixed tree separately. Likewise a finite supremum budget is attained in the definition, by first reducing all tree inputs by factors increasing to one.

A useful positive lower bound, **uniform over time and branches**, is

```math
                         (|x|g,\rho_t)\ge c_E>0 .                   \tag{9}
```

Take $`0\le f\le1`$ smooth, supported in $`(1/3,2/3)`$, positive on an interval. Over the last unit up to t (or from 0 if shorter), set $`\psi_s=T_{t-s} f`$. Test (4) on $`\psi_s^2`$. Time dependent testing here is justified by Hermite truncation: these functions, their time derivatives and the results of applying $`{\cal L}`$ are continuous in second norm and truncation converges also after D by (7) and the Hermite identities. Since
$`(\partial_s+{\cal L})\psi_s^2=(\partial_x\psi_s)^2`$, the derivative of $`(\psi_s^2,\rho_s)`$ is at least

```math
             -C(v_s^2+|v_s|)(\psi_s^2,\rho_s).
```

Use $`j\le2g\rho`$, absorb the mixed derivative by the square, and note $`|x|g\le1`$. For a full last unit $`T_1 f`$ has a positive minimum on a compact interval carrying at least half of any starting density by (8). On a shorter initial piece the starting law is $`\gamma`$, and $`\gamma[(T_t f)^2]\ge(\gamma f)^2`$. This proves (9).

For small enough E, $`\rho_t`$ stays uniformly near 1 in second norm, since the proof of (8) with initial mass subtracted gives $`\sup_t|\rho_t-1|_2^2\le C E e^{CE}`$. The same estimate by itself does not supply a witness. Positivity of J will follow instead from §3. To see finiteness, adapt the two tests in [F, §5]. On $`[-1,1]`$ let $`f_0=\exp((x^2-1)/2)`$, and extend smoothly and boundedly, constant far away, at least 1 outside, with $`\gamma f_0<1`$. For example taper the outward growth to a constant within a sufficiently short distance. Since $`Df_0=0`$ inside, for a fixed short interval from 0 all witnesses satisfy

```math
                (f_0,\rho_t)\le1-c,\qquad ((1-x^2)g,\rho_t)\ge c
```

after decreasing c, independently of v. Indeed $`{\cal L} f_0`$ is bounded and $`1-f_0\le(1-x^2)g`$. Now use a smooth compactly supported test equal to x on $`[-1,1]`$. Its derivative in (4), for constant positive v, is at least $`-C+v l_a c`$. A sufficiently large finite v is impossible on this whole interval.

### 3. Every affordable tree is necessary

The innovation $`I_t=Y_t+\lambda\int_0^t m_s\,ds`$ is public Brownian motion. We use the following inputs from [D, §3], including the current-test form of its projection formula:

```math
 \begin{split}
 d\pi_t f&=\pi_t{\cal L}f\,dt+
  \lambda\big(\pi_t[(D f)(X_t)u_t]+m_t\pi_t f\big)dI_t,\\
 R_t&=\pi_t \exp(\kappa x^2),\qquad
                 \|R_t\|_p\le C\quad(2\le p\le c/\lambda^2).
 \end{split}                                                       \tag{10}
```

Here $`\|\cdot\|_p`$ is the probability norm, $`\kappa,c>0`$ are fixed small, and the first line suffices for polynomials. Also, for every fixed bounded test f, $`\pi_t f`$ is continuous in second probability norm with uniform modulus over controls, times and sufficiently small $`\lambda`$. The last assertion follows as well by second norm polynomial approximation, stationarity of X, and (10) on each polynomial. The initial public projection is $`\gamma`$.

Take $`0<E<\limsup -\lambda^2\log\Delta`$. Fix any tree of budget E, and a time T covering all branches. Along a sequence we have strategies on $`[0,T]`$ with cost
$`D_T\le\exp(-(E+\delta)/\lambda^2)`$
for fixed $`\delta>0`$, by (2). For each path, at each time on it use the public density

```math
       Z_t=\exp\left(\lambda^{-1}\int_0^t v_s\,dI_s
                       -\frac1{2\lambda^2}\int_0^t v_s^2ds\right).
                                                                    \tag{11}
```

These are consistent on the public history, and identical on shared prefixes. Use $`E^v`$ for expectation with that weight on public variables through t; in particular, for a full variable at t we use $`E^v\pi_t`$, not a reconditioned future tilt.

We record uniform integrability details. With constants allowed to depend on the fixed tree,

```math
                  E^v R_t\le C,\qquad
             |E^v\pi_t f|\le C|f|_2 .                              \tag{12}
```

For the first claim take Hölder in (11) against $`p=c/\lambda^2`$ in (10); the conjugate norm of Z is at most $`\exp(E/((p-1)\lambda^2))`$. For the second, also form $`\widetilde Z_t`$ by using W instead of I. Under this full tilt, B has drift $`v u`$, of bounded integrated square. Removing that drift by another Brownian exponential leaves X with the original OU law, and the density of the full tilt relative to this last law on the full space has bounded moments of every fixed order, by the energy bound. The initial law is unchanged under both full changes. Also

```math
        Z_t/\widetilde Z_t
           =\exp\int_0^t v_s(m_s-X_su_s)\,ds
```

has bounded moments of every fixed positive order under the full tilt. For X use the bounded drift perturbation of a stationary OU; for m use the first argument for $`R_s`$ with the W tilt in place of the public tilt, $`\exp(c' m_s^2)\le R_s`$ for small $`c'`$, and Jensen in time. Thus $`E[Z_t f(X_t)]=E^v\pi_t f`$ is bounded by the second norm as claimed, by successive Hölder inequalities (use exponents $`4,4,2`$ under the drift-removed law, to which all the stated ratio moments transfer by Hölder and the reciprocal density bound). Neither a public exponential treated as a full martingale nor advance knowledge of v by the strategy is being assumed.

Under (11) the probability that $`\log Z_t>(E+\delta/2)/\lambda^2`$ tends uniformly to zero, by the shifted Gaussian law of the integral. Below this cutoff the original cost bound applies after multiplication by the cutoff density. Above it (12) bounds the required higher moments of the projected costs. Consequently

```math
       \int E^v\left[m_t^2+
           \pi_t[|b_t-b^0(X_t)|\,|1-X_t^2|]\right]dt\to0
                                                                    \tag{13}
```

on each branch. In particular, u can be replaced in the limiting flux by a value in $`[l_a g(X),h_a g(X)]`$. Indeed projecting the action to this interval costs at most $`C|b-b^0(X)|`$. Off a small strip at $`\pm1`$ use (13); in the strip use (12) with its indicator, and for unbounded tests first truncate using the same second norm bound.

Define $`(f,\rho_t)=E^v\pi_t f`$ and $`(f,j_t)=E^v\pi_t[f(X_t)u_t]`$. By (12) both have bounded second norm representations. Taking tilted expectations in (10) gives the second line of (4) with the additional term $`v_t E^v[m_t\pi_t f]`$, whose time integral tends to zero by (12)–(13). All moment passages for polynomials follow from (12); the stochastic integrals under the shifted public Brownian motion have zero mean. The coefficients are uniformly equicontinuous. Take limits on all edges as in §2, using (13) for the inequalities and $`(x,j_t)=0`$ in the limit. This supplies a witness. This proves the last inequality of (5), including the exclusion of infinite limsup. The exponential upper bound on $`\Delta`$ in [D, Theorem 1, case 3] applies since the lower-face differences span the scalar space. Hence $`J(a)>0`$.

### 4. Smoothing on one side and the available slack

We prove the other direction. Fix

```math
        0<a_0<a,\qquad 0<R<E<J(a_0).
```

All references $`(\rho,j)`$ now come from witnesses at **width $`a_0`$** and budget E. We always use $`b=b^0(X)`$, and actual u of the form $`w_t(X_t)`$ where w is a publicly selected function between $`l_a g`$ and $`h_a g`$. Thus $`|Xu|\le2`$. The public states that we track are

```math
        p=T_\eta\pi,\qquad j^\pi=e^{\eta/2}T_\eta(w\pi),
             \qquad 0<\eta\le1 .
```

These are densities relative to $`\gamma`$: for instance $`(f,p_t)=\pi_t(T_\eta f)`$. We have $`0\le j^\pi\le 4p`$ and the smoothed equation from (10) is

```math
            d(f,p)=({\cal L}f,p)\,dt+
             \lambda\big[(D f,j^\pi)+m(f,p)\big]\,dI.                \tag{14}
```

The positive half-factor in the flux follows from $`D H_i=-\sqrt{i+1}H_{i+1}`$.

For fixed $`\eta`$, p has a continuous second norm version and

```math
 \sup_t E|p_t|_2^2\le\sum_{i\ge0}e^{-i\eta},\qquad
 \sup_{t,\,0\le d\le h}E|p_{t+d}-p_t|_2^2\longrightarrow0
                                                   \quad(h\to0).   \tag{15}
```

These are uniform over strategies of this kind. For the first bound use Jensen on Hermite coefficients. With extra powers of i the trace sum is still finite and likewise for $`j^\pi`$ by boundedness of w. Thus on finite intervals (14) sums in second norm, including its drift and Brownian integral; the mean square tails of these integrands vanish uniformly. This also proves continuity and the modulus. No uniform **positive** norm bound as $`\eta\to0`$ will be needed.

While tracking an edge, put

```math
 \begin{split}
    z&=p-\rho,\quad A=|z|_-^2,\quad N=|z|_2^2,\\
    c_R&=({\cal J}z,j),\qquad
    c_\pi=({\cal J}z,j^\pi)+m(z,p)_- .
 \end{split}
```

The subscript R here indicates reference. Applying Itô in (7), on such a time interval,

```math
         dA=(-N-2v c_R+\lambda^2 Q)\,dt+2\lambda c_\pi\,dI,
         \qquad 0\le Q\le C_E(1+N).                                \tag{16}
```

For the bound sum $`i^{-1}[-\sqrt{i+1}\,j^\pi_{i+1}+m p_i]^2`$ over $`i\ge1`$, and use (8) and $`j^\pi\le4p`$. Equation (16) also follows by partial sums: (8) gives square-integrable time derivative of the reference in the negative norm, and (15) at fixed smoothing allows localization on finite intervals. In particular A is continuous.

There exist $`A_*\in(0,1),\,d_*>0,\,\eta_*>0`$ such that for $`\eta\le\eta_*`$ and $`A\le A_*`$ the two **actual** choices

```math
      w^\pm(x)=g(x)(1\pm a\operatorname{sign}(x)/2)
```

give

```math
                     \pm\pi[xw^\pm]\ge d_* .                        \tag{17}
```

Indeed for $`\rho`$ this follows from (4), (9), with lower bound $`(a-a_0)c_E/2`$, first almost everywhere and then everywhere by weak continuity. Sandwich the two tests between smooth compactly supported majorants and minorants with arbitrarily small second norm gaps. The integrals at $`\rho`$ differ little by (8). For any such fixed smooth test f,

```math
       |\pi f-(f,\rho)|\le
          \|T_\eta f-f\|_\infty+\sqrt A\left(\sum_{i\ge1}i f_i^2\right)^{1/2}.
```

The first term tends to zero by uniform convergence for smooth compactly supported tests, and the second factor of the last term is finite. This proves (17), including for arbitrary starting projections at the mesh checks below. This is the sole use of a larger width in the construction.

### 5. Choosing the branch before seeing the noise

Here and through §7, constants may depend on the two fixed widths and E. Fix $`0<s<1`$, $`0<L<E`$, and $`0<v_0<L`$ with

```math
                           s(L-v_0)>R .
```

Take a penalty

```math
       F(A)=\alpha\log(1+A/e),\qquad f(A)=F'(A)=\frac{\alpha}{A+e} .  \tag{18}
```

The small constant $`\alpha>0`$ is chosen first, then $`e>0`$ so small that $`F(A)\le L`$ implies $`A\le A_*`$. In particular $`Af(A)\le\alpha`$. Until a tracking period ends, keep the running price

```math
                  V=F(A)+\int(v^2/2+\omega A)\,dt ,                 \tag{19}
```

where the integral starts at the beginning of that period and $`\omega>0`$ is at most one quarter of $`\min_{[0,A_*]} f`$. Stop the period on hitting $`V=L`$. The other ending rules and the fixed integer maximum duration H will be specified in §7. Each period starts at a mesh point with reference 1; the mesh h is the reciprocal of an integer.

Here is the choice at a mesh point $`t_0`$ with $`V<L`$, using only present information. Use subscript 0 for the current values, and set $`P_0={\cal J}_K z_0`$ with K large but fixed. The choice will use an accuracy $`\delta\in(0,1)`$. Partition $`[-1,1]`$ into finitely many intervals, also splitting at zero. In a dictionary take **all** functions w equal to a constant in $`[l_{a_0},h_{a_0}]`$ on each interval, zero outside and at the two outer endpoints. Assign any internal boundary consistently to one cell. Form the closed interval

```math
        {\cal I}_0=\{(P_0,w\rho_0):
                    w\text{ in the dictionary},\ |(x,w\rho_0)|\le\delta\}.
                                                                    \tag{20}
```

It is nonempty for a fine partition. In fact the following comparison holds throughout the next cell, for **any** outgoing edge and its witness:

```math
           \operatorname{dist}((P_0,j_t),{\cal I}_0)\le C\delta
                         \qquad(t_0\le t\le t_0+h,\ \text{a.e.}).   \tag{21}
```

To see this, average $`j_t/\rho_t`$ on each cell using $`\rho_t\,d\gamma`$ as weights. The two tests x and $`P_0`$ vary by less than $`\delta/10`$ in each cell if the partition is fine, because K is fixed and $`|z_0|_-^2\le A_*`$. Empty cells may be filled arbitrarily. Moving the resulting integrals to $`\rho_0`$ has error at most $`\delta/4`$ for small enough h, uniformly. Indeed, against any fixed test in second norm, (8) gives uniform continuity by finite Hermite approximation. For the finite set of interval indicators times the first $`K+1`$ degrees and x, take the modulus small enough to pay for the sum over the partition and the bounded coefficients. This proof uses no time regularity of j. At a node without referring to a particular outgoing edge, nonemptiness also follows by (4) and weak continuity, since the extreme moment inequalities at width $`a_0`$ persist there.

Let $`c_*`$ be the point of $`{\cal I}_0`$ closest to zero, realized by $`w_*`$. This is a measurable finite-dimensional choice: for example enumerate vertices of the box cut by the two moment inequalities, select both extrema with fixed tie breaking and interpolate. We have $`|c_*|\le C_E\sqrt{A_0}`$ by (7)–(8). Choose v from a finite grid, with the same weak sign as $`c_*`$ and

```math
                         |v-2 f(A_0)c_*|\le\delta .                 \tag{22}
```

The grid, bounded independently of K and $`\delta`$ after (18), includes zero. **Before** the period, take a witness on the whole finite tree of these choices through H, keeping every sequence of energy at most E. This is possible by assumption. Every outgoing choice is available while $`V<L`$ if h times half the squared grid bound is less than $`E-L`$. In particular the reference state used in (20) is shared by all the choices at the node. By projection onto an interval, (21)–(22) imply

```math
                v(P_0,j_t)\ge v c_* - C |v|\delta.                 \tag{23}
```

For the actual control use $`w_*`$ mixed with one of $`w^\pm`$ from (17) so that the resulting w gives

```math
                         \pi_{t_0}[xw]=0 .
```

This is possible, with mixing proportion at most $`|\pi_{t_0}[xw_*]|/d_*`$. Keep this **function** of the current X for one cell or until the stop. No realized future value is used to solve (20), choose v or mix the actual action.

We give the error estimates for this procedure. On a cell a nonnegative error $`e_t'`$ may be used, with

```math
  \frac1{T}\,E\int_{\text{tracking up to }T} (e_t'+(e_t')^2)dt
                       \quad\text{arbitrarily small},               \tag{24}
```

uniformly for $`T>0`$. First fix the partition, then let $`\eta`$ be sufficiently small and h sufficiently small after it. For specificity take a constant multiple of the sum of
* $`\sqrt h+|p_t-p_{t_0}|_2`$;
* the absolute differences between the two projections at t and $`t_0`$ on the fixed tests x and each $`H_i,\ 0\le i\le K+1`$, times each cell indicator (also split at zero);
* the differences at t between $`\pi_t`$ and $`p_t\,d\gamma`$ on these tests, and between $`\pi_t H_i`$ and $`e^{\eta/2}\pi_t(T_\eta H_i)`$ for $`0\le i\le K+1`$, **with the cell indicator multiplying the test polynomial before any smoothing**.

Constants on these sums of test errors may depend on the partition, unlike the constants on the displayed accuracy $`\delta`$ below. Including singleton endpoints or a zero singleton does not affect any deterministic time estimate. For a fixed test q, $`\pi_t(q-T_\eta q)`$ costs at most $`|q-T_\eta q|_2`$ in probability second norm, so the last item uses just strong continuity. The first two items use (15) and the modulus after (10). These estimates hold on the whole deterministic mesh with $`t_0=h\lfloor t/h\rfloor`$; restricting to the random tracking times only decreases the integrated errors. This explains why no control of a modulus conditional on a rare start is required.

With $`e_t'`$ so chosen, or enlarged by fixed factors as in (24), the following bounds hold before stopping:

```math
 \begin{split}
 |m_t|&\le C e_t',\qquad |v-2 f(A)c_*|\le C_{K,e}(\delta+e_t'),\\
 v c_R&\ge v c_*-C_E |v|\sqrt{N/K}-C_{K,e}(\delta+e_t'),\\
 |c_\pi-c_*|&\le C_E(\sqrt A+K^{-1/2})\sqrt N+C_{K,e}(\delta+e_t').
 \end{split}                                                       \tag{25}
```

The indicated leading constants are independent of K, the partition, $`\alpha,e`$ and h. To verify the first two lines use cancellation at $`t_0`$, (22)–(23),
$`|z-z_0|_-\le C_E\sqrt h+|p_t-p_{t_0}|_2`$
and the truncation estimate in (7). For the last line, the high part of $`{\cal J} z`$ paired with $`j^\pi`$ costs at most

```math
 C\min(\sqrt A,\sqrt{N/K})(C_E+\sqrt N)
                 \le C_E(\sqrt{N/K}+\sqrt{A N}).
```

In the low part put $`P_t={\cal J}_K z`$. Replace $`(P_t,j^\pi)`$ by $`(P_t,w p_t)`$, using (24) for the finite tests and bounded coefficients of $`P_t`$. Replacing $`p_t`$ by $`\rho_t`$ there costs at most $`C\sqrt{AN}`$ by (7). By (20), (24) and the reference modulus used for (21),

```math
       |\pi_{t_0}[xw_*]|\le C\delta+C e_t'+C\sqrt N :
```

compare successively with $`p_t,\rho_t,\rho_0`$. Thus removal of the mixing against $`\rho_t`$ costs at most $`C_E\sqrt{AN}+C_E(\delta+e_t')`$ since $`|P_t|_2\le\sqrt{2A}`$. Finally $`(P_t,w_*\rho_t)`$ differs from $`c_*`$ by at most $`C_{K,e}(\delta+e_t')`$ by the same modulus and (8); and $`|(z,p)_-|\le C_E`$. This proves (25).

### 6. Paying for the noise by tree energy

We claim the drift of $`\exp(sV/\lambda^2)`$ up to the stop is bounded above by

```math
   \frac{s}{\lambda^2}\exp(sV/\lambda^2)
           \left(C_{E,e}\lambda^2+
                       C_{K,e,s}[\delta+e_t'+(e_t')^2]\right).       \tag{26}
```

The choices of constants are in the following order: $`s,L,v_0`$; then $`\alpha,e,\omega`$; then K sufficiently large; then $`\lambda`$ sufficiently small. The remaining parameters $`\delta`$, the partition, $`\eta`$, h can be taken late, depending on $`\lambda`$.

In fact by (16) the expression in parentheses before estimation is bounded by

```math
      -f N-2 f v c_R+v^2/2+\omega A
             +2 s f^2 c_\pi^2+C_{E,e}\lambda^2(1+N),                 \tag{27}
```

dropping the term with $`F''\le0`$. Write $`\varepsilon_t=\delta+e_t'+(e_t')^2`$. Substituting the first two lines of (25) gives

```math
 -2 f v c_R+v^2/2
   \le-2 f^2 c_*^2+C_E f |v|\sqrt{N/K}+C_{K,e}\varepsilon_t.
```

For any fixed $`\tau>0`$ the middle term costs at most

```math
       \tau f^2 c_*^2+C_{E,\tau} f^2 N/K+C_{K,e,\tau}\varepsilon_t ,
```

by the first line of (25) and Young's inequality. From the last line,

```math
  2s f^2 c_\pi^2
   \le (2s+\tau) f^2 c_*^2
       +C_{E,\tau} f^2(A+1/K)N+C_{K,e,\tau}\varepsilon_t .
```

Take $`2\tau<2(1-s)`$. Now use $`f A\le\alpha`$, choosing $`\alpha`$ small enough, and after e is fixed take K sufficiently large that $`C_{E,\tau} f(A+1/K)\le1/4`$ with the combined constant. Since $`A\le N`$, the negative term in (27) also pays for $`\omega A`$ and the term $`C_{E,e}\lambda^2 N`$ for sufficiently small $`\lambda`$. This proves (26). In particular we did not use any continuity of a witness flux as a function of the chosen branch. The comparison with **every** eligible flux in (23) is important here.

The bounds also justify the stopped expectations: V is continuous inside each tracking period even across cell boundaries, and bounded by L at the stop. For fixed smoothing the square of its stochastic integrand before exponentiation has finite expectation integrated over finite horizons by (8), (15), (16) and $`A\le A_*`$. Equivalently one can first stop the martingale integrals and use the same estimates on removal of the localization.

### 7. Reusing a finite tree

Take $`r>0`$ so small that $`F(r^2)\le v_0`$. A tracking period starts at a mesh point with $`|p-1|_-^2\le r^2`$. Initially this holds with zero distance. Each period resets only the **reference** to 1; the public posterior is never erased. Declare an alarm on hitting $`V=L`$. Otherwise the period ends successfully on the first mesh check at age at least one with $`|p-1|_-^2\le r^2`$. If still unsuccessful at integer age H, declare a timeout, another kind of alarm. After success start again immediately. After an alarm use the blind face policy $`w=g`$, first to the next mesh point and then for at least one full unit. Check the starting condition there and at unit intervals thereafter, resuming tracking as soon as it holds. Choose H, independent of all mesh sizes and of $`\lambda`$, so that

```math
              \tfrac12(H-1)r^2> 1+2L/\omega+2C_E ,
                                                                    \tag{28}
```

using (8).

For clarity these are genuine strategies in (1). On a mesh cell with an already chosen function w, take an independent Brownian motion $`B'`$ and generate

```math
      dW=\lambda w(X)\,dB+\sqrt{1-\lambda^2 w(X)^2}\,dB'.
```

The stationary X has not changed. The public posterior can be formed under this specified experiment, with all its earlier decisions, and the hitting rule tested on the continuous version (14). Use the prescribed continuation only until the alarm, switching to the blind rule thereafter. This construction can be done cell by cell: temporarily run the planned function to the end of the cell, find its public stopping time and run the modified continuation after that time. The same stopping functional sees the same stopped output; the conditional projections agree before stopping and the continuous smoothed states agree at the stop. Indeed the stopped public records and corresponding full prefixes have identical joint law. The subsequent projections use the actual extended law. Predictable versions suffice throughout; decisions at single switching times do not change integrals. All checks except the continuous stop use deterministic mesh points, and two successive period starts are separated by at least one. Thus there is no implicit equation prescribing a current action as a function of a posterior still to be generated.

Here are the three bounds used to count costs. We work up to T, extending the procedure if needed to discuss durations.

1. There are at most $`1+T`$ starts. In each period apply (26) to
$`\exp(sV/\lambda^2-s C_{E,e}\,\text{age})`$,
up to its end or T. The starting value is at most $`\exp(sv_0/\lambda^2)`$, while a crossing contributes at least $`\exp(sL/\lambda^2-s C_{E,e}H)`$. The residual drift integral is bounded using $`V\le L`$ before the stop. Summing, the expected number of crossings up to T is at most

```math
 C_H(1+T)\exp[-s(L-v_0)/\lambda^2]+
       \frac{C_{K,e,s,H}}{\lambda^2}
                        E\int_{\rm tracking}\varepsilon_t\,dt .     \tag{29}
```

Here and below all such integrals are truncated at T. The first constant can depend on the previously fixed parameters but not $`\lambda`$.

2. In a timeout period the integral of $`|p_t-1|_-^2`$ is at most $`2L/\omega+2C_E`$ by (8) and (19). All mesh points from age one through the last proper cell start have $`|p_{t_0}-1|_-^2>r^2`$. Thus (28) implies

```math
                  \int |p_t-p_{t_0}|_2^2\,dt\ge 1
```

over the period. The expected number of timeouts divided by T can be made arbitrarily small by (15).

3. The expected duration of a blind spell given the public history at the alarm is at most a constant independent of all late parameters. At entry $`|p-1|_-^2\le C_E+2 A_*`$ after increasing the constant, by (8). Equation (16) with reference 1 and zero input gives the drift bound

```math
       d|p-1|_-^2\ \text{has drift at most}\
                -\tfrac12 |p-1|_-^2+C\lambda^2.
```

This uses no moment cancellation. By the integrating factor and localization, conditionally one unit later the expected squared distance is at most $`e^{-1/2}`$ times the present value plus $`C'\lambda^2`$. The initial wait of between one and two units has bounded expected end value by the same argument. While outside the starting ball at a check, the expected decrease over another unit is at least $`(1-e^{-1/2})r^2/2`$ for small enough $`\lambda`$. Sum up to return, initially capping the number of checks. This proves the claim. It uses actual filtering over blind spells, not a restart from an independent score.

The first cost in (2) is always zero, and $`m^2\le4`$. On tracking cells use also (25). Combining the three bounds gives

```math
          D_T\le C_H(1+1/T)\exp[-s(L-v_0)/\lambda^2]
                   +\text{an arbitrarily small error}.             \tag{30}
```

For each sufficiently small **fixed** $`\lambda`$ and required error, take $`\delta`$ small, then choose the dictionary and grid, then $`\eta`$ small and the mesh sufficiently fine. Equations (24) and (29) permit this in the stated order, with constants on the explicit $`\delta`$ term independent of the size of the dictionary. All time-error estimates were made without conditioning on reaching a given node. The tree need only be chosen once at those final parameters. Taking infima and sending T to infinity proves the lower bound R on the liminf exponent. Allow $`R\uparrow J(a_0)`$ and $`a_0\uparrow a`$. This finishes (5). The one-sided statement follows from monotonicity and right continuity. $`\square`$

### 8. The first two powers of the deterministic budget

Although (4) is linear for a fixed input tree, the extremal energy is not just quadratic near zero width. In the notation of [C, *A cubic correction from the past of a rare feedback event*](a-cubic-correction-from-the-past-of-a-rare-feedback-event.md), (4)–(5), let

```math
 \begin{split}
 H(x)&=xg(x),\quad q_t=2\varphi(1)(T_t H)(1),\quad
 \sigma^2=\int_0^\infty q_t^2\,dt,\quad A_0=\varphi(0)-\varphi(1),\\
 R(t)&=\sigma^{-2}\int_0^\infty q_v q_{v+t}\,dv,\\
 P(t)&=\max\{(D T_t H,r): |r|\le g/2,\ (x,r)=A_0 R(t)\},\\
 {\cal D}&=A_0^2\sigma^{-4}\int_0^\infty q_t P(t)\,dt .
 \end{split}
```

Only in this section H and $`A_0`$ have these kernel meanings. Then

```math
                  J(a)=\frac{A_0^2}{2\sigma^2}a^2+
                         {\cal D}a^3+o(a^3),\qquad {\cal D}>0.      \tag{31}
```

In fact at any sequence of continuity points tending to zero, choose $`\lambda`$ so small at each point that the logarithmic rate in (5) differs from J by at most $`a^4`$ and $`\lambda\le a^3`$. Apply [C, Theorem 1], where $`a/\lambda\to\infty`$ and $`a^3/\lambda^2\to\infty`$; the logarithm of the polynomial prefactor multiplied by $`\lambda^2`$ is $`o(a^3)`$. This proves (31) on these sequences. Squeeze any other sequence between continuity points within $`a^4`$ on each side. Positivity is also seen by the trial function
$`r=R(t)g\operatorname{sign}(x)/2+(1-R(t))g/2`$
since $`D T_t H`$ is even and $`(D T_t H,g)=q_t>0`$, with $`R(t)<1`$ for $`t>0`$.

The leading term in (31) uses only one Gaussian kernel norm. The next term already contains a family of optimizations indexed by lag. The test at a fixed positive width keeps whole shared prefixes. We have not proved that testing isolated paths would give the same budget, nor excluded jumps of J.
