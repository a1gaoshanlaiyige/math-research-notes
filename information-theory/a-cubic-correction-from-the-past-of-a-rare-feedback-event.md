# A cubic correction from the past of a rare feedback event
## The whole shrinking scalar window and the limit of sign-only correction

*Research draft. No external review or priority claim. We use the coding reduction and the projection estimates specified below.*

> **导读**　在一族 $`12\times8`$ 信道上，最优策略的损失已经小到要用指数来计量。只看当前得分的正负，就能把眼前的可见漂移尽量消掉。这样每一步都做得最好，整段却未必最好。
>
> 本文算出差距。可以在保持当前漂移最小的同时，利用得分大小重新分配动作，让下一次罕见事件更难发生。看上去需要预知该事件何时到来，其实从一段足够老的公开记录，就能估出所需的时间差。改进在指数中是一个严格正的三次量，穿过一个窗口后，两个方案的损失之比趋于零。
>
> 比较的是码长对数项系数中的损失，先在固定信道上取码长极限。对策略的限制只用来说明控制问题中的机制，不把它对应到某种受限的有限码。

### 1. The experiment and the cubic constant

The control problem is the scalar case of [A, *A prefactor for exponentially small feedback costs*](a-prefactor-for-exponentially-small-feedback-costs.md), §§1–3. We give the definitions again. Let $`\gamma,\varphi,\Phi`$ denote standard normal law, density and distribution function, and set $`g={\bf1}_{|x|<1},\ H=xg,\ J=|H|`$. Fix $`b_-<b_+`$. Use actions in the triangle

```math
  (b,u)\in \operatorname{conv}
     \{(b_-,1-a/2),(b_-,1+a/2),(b_+,0)\},\qquad 0<a<1 .
```

In a common filtration take Brownian motions B and W with predictable actions and

```math
       dX=-X\,dt/2+dB,\quad X_0\sim\gamma,\qquad
       dY=dW-\lambda X u\,dt,\quad Y_0=0,\quad d[W,B]=\lambda u\,dt .
                                                                    \tag{1}
```

Here $`\lambda>0`$ is small. The score X is stationary. Write $`\pi_t`$ for conditional expectation given Y through t, and $`\pi_t f=\pi_t[f(X_t)]`$ for tests. Only Y is public. Put

```math
 \begin{split}
   b^0(x)&=b_-g(x)+b_+(1-g(x)),\qquad m_t=\pi_t[X_t u_t],\\
   D_b&=\langle |b-b^0(X)|\,|1-X^2|\rangle,\qquad
   D_T=D_b+\lambda^2\|m\|^2/2,\qquad
   \Delta=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                        \tag{2}
```

Here brackets denote expectation averaged over $`[0,T]`$, and $`\|\cdot\|`$ its second norm. Ordinary probability norms at a given time are written $`\|\cdot\|_p`$. The infimum is over (1); the limit follows from superadditivity as in [A]. Also consider the restricted controls

```math
         b=b^0(X),\qquad u=g(X)(1+a\,\xi_t\operatorname{sign}X),
            \qquad |\xi_t|\le1/2,\quad \xi_t\text{ public predictable}.
                                                                    \tag{3}
```

Write $`\Delta_{\rm sign}`$ for either liminf or limsup of the restricted infima. We will not need equality of these limits at fixed parameters.

For $`N\sim\gamma`$ and $`w>0`$ put

```math
 \begin{split}
   T_w f(x)&=E f(e^{-w/2}x+\sqrt{1-e^{-w}}\,N),\quad
   h_w=T_w H,\quad K_w=h'_w-xh_w,\\
   q_w&=\gamma(K_w g)=2\varphi(1)h_w(1),\quad
   \sigma_t^2=\int_0^t q_w^2\,dw,\quad\sigma^2=\sigma_\infty^2,\\
   R(w)&=\sigma^{-2}\int_0^\infty q_v q_{v+w}\,dv,\qquad
   A=\varphi(0)-\varphi(1).
 \end{split}                                                        \tag{4}
```

The boundary identity is Gaussian integration by parts. By reflection, $`q_w>0`$; it is $`O(e^{-w/2})`$. Thus $`\sigma>0`$, and $`0<R(w)<1`$ for $`w>0`$ by Cauchy and strict loss on truncating the kernel. The function R is continuous.

Here is a deterministic scalar optimization, separately at each lag w:

```math
 \begin{split}
   P(w)&=\max\big\{\gamma(K_w r): |r|\le g/2,\
                                         \gamma(x r)= A R(w)\big\},\\
   \mathcal D&=\frac{A^2}{\sigma^4}\int_0^\infty q_w P(w)\,dw .
 \end{split}                                                        \tag{5}
```

Use measurable functions of x. The other sign for the constraint gives the same maximum, by reflection. The minimum for either sign is $`-P(w)`$. The maximum exists by weak compactness in second norm. It is strictly positive: take $`R(w)g\operatorname{sign}(x)/2`$ and add $`(1-R(w))g/2`$, using evenness of $`K_w`$. In particular $`\mathcal D>0`$. Finiteness follows from $`\gamma|K_w|\le C e^{-w/2}`$ (the two jump masses in differentiating H have bounded integrated contributions at small w). For later use,

```math
   -P(w)=\sup_{d\in\mathbb R}
      \{d\,b-\tfrac12\gamma[g|K_w-dx|]\},\qquad b=\pm A R(w).         \tag{6}
```

Indeed, take a supporting line to the convex minimum as a function of the imposed moment, at the interior point b of $`[-A,A]`$. Minimizing the adjusted linear objective is pointwise. On compact lag intervals in $`(0,\infty)`$ the supremum can be restricted to bounded d since $`|b|`$ stays away from A. This proves continuity there.

**Theorem 1.** As $`a\to0,\ k=a/\lambda\to\infty`$, set

```math
       \Lambda=\lambda k^3=a^3/\lambda^2,\qquad z=kA/\sigma,\qquad
       L_0=2\lambda^4\sigma^2\,\varphi(z)/z^3 .
```

Then

```math
   \boxed{\displaystyle
     \log\frac{\Delta}{L_0}=-\mathcal D\Lambda+o(1+\Lambda),\qquad
     \log\frac{\Delta_{\rm sign}}{L_0}=o(1+\Lambda).}                 \tag{7}
```

Thus the ratio of the costs tends to $`e^{-\mathcal D L}`$ when $`\Lambda\to L<\infty`$, and tends to zero when $`\Lambda\to\infty`$. In the latter range (7) is a correction on the log scale, not a relative equivalent.

For the original interval $`[1,1+a]`$ in [F, *A positive feedback cost smaller than every power*](a-positive-feedback-cost-smaller-than-every-power.md), the unrestricted cost instead satisfies

```math
                \log(\Delta/L_0)=(A^2/\sigma^2-\mathcal D)\Lambda
                                           +o(1+\Lambda) .          \tag{8}
```

Indeed take $`\lambda'=\lambda(1+a/2),\ a'=a/(1+a/2)`$ in the centered theorem. These preserve the observed product and the cost after scaling u. Now $`k'=k/(1+a/2)^2`$, and the change of the Gaussian exponent is $`(A^2/\sigma^2)\Lambda+O(a\Lambda)`$. Conversely the analytic $`12\times8`$ channel construction of [F, §§1–2] realizes the centered case for small widths by the inverse change. In the notation of that construction, with capacity C, common positive row variance V, and noiseless feedback, the logarithmic term of

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
       +\big[\tfrac12+2\varphi(1)(b_+-b_-)-\Delta\big]\log n+o(\log n)
```

therefore has the correction (7) or (8), respectively. We use [A, §1 (7)] as coding input, not a uniform expansion in the channel parameters. It counts equiprobable messages at fixed length n, arbitrary positive integer list bounds d, average or maximal error in compact interior ranges. All logarithms are natural.

### 2. Projection estimates and scales

Write $`I_t=Y_t+\lambda\int_0^t m_l\,dl`$, public Brownian motion. Define

```math
     Z_t=\int_0^t q_{t-l}\,dI_l,\quad
     U_t=\pi_t H,\quad J_t=\pi_t J,\quad
     M_t=(|U_t|-a J_t/2)_+ .                                        \tag{9}
```

On the two faces $`b=b^0(X)`$ the smallest possible magnitude of the projected drift given the current projections is $`M_t`$; (3) already spans the whole available interval at that instant. In particular $`M_t`$ alone does not account for the effect on future projections.

For general actions write

```math
        u_t=g(X_t)+a r_t+e_t,\qquad
        |r_t|\le g(X_t)/2,\quad |e_t|\le C|b_t-b^0(X_t)| .
```

This is obtained by moving off-face vertices onto the prescribed face. The process r need not be a function of X alone. Put

```math
              h=\lambda\sigma/z,\qquad p_0=\varphi(z)/z .
```

Thus $`L_0=2\lambda^2 h^2 p_0,\ a^2/h=A\Lambda/\sigma^2`$.

If $`\Lambda\to0`$, the first assertion is [A, Theorems 1–2] with compensation interval $`[-A,A]`$. The upper construction in [A, §4] may use just (3) here: it minimizes the same current norm on the mesh, and its bound on $`\pi_t H-\lambda Z_t`$ uses only the size of the perturbation within the face interval. This also gives that case of the second assertion. Henceforth pass to subsequences with $`\Lambda\ge c>0`$. We then have

```math
           a\ge c/k^2,\qquad \log(1/\lambda)=O(\log k),
                   \qquad 1+\Lambda=o(k^2).                         \tag{10}
```

We recall the precise inputs of [A, §§2–3]. For $`f_w=T_w(f-\gamma f)`$,

```math
  \pi_t f-\gamma f
    =\lambda\int_0^t
        \left(\pi_l[(f'_w(X_l)-X_l f_w(X_l))u_l]
                              +(\pi_l f_w)m_l\right)dI_l,\quad w=t-l .
                                                                    \tag{11}
```

For each fixed $`D>0`$, uniformly up to moment order $`p=Dk^2`$, we have

```math
 \begin{split}
     &\|\pi_t\exp(\kappa x^2)\|_p\le C_D\quad(\kappa>0\text{ small fixed}),\\
     &\|\pi_t f-\gamma f\|_p\le C_D(a\sqrt{\gamma f^2}+a^2)
                                                      \quad(|f|\le1).
 \end{split}                                                        \tag{12}
```

Indeed $`\lambda\sqrt p=O_D(a)`$. All estimates hold at each time, using predictable versions where needed. We use the martingale inequality with factor $`C\sqrt p`$ times the p-norm of the square root of the bracket, as in [A, §2].

Here are two consequences, with details to specify the budget for off-face policies. With $`w=t-l`$, let

```math
 \begin{split}
    d_0&=a^2 k^{-3/2},\qquad J_0=(\log k)/d_0,\qquad
    e_l^0=e_l{\bf1}_{||X_l|-1|\le d_0},\\
    e_{t,l}^*&=e_l^0\quad(w\ge a^{12}),\qquad
                   e_{t,l}^*=e_l\quad(0<w<a^{12}),\\
    G_{t,l}&=\pi_l[K_w g]-q_w+a\pi_l[K_w(X_l)r_l]
                   +\pi_l[K_w(X_l)e_{t,l}^*]+(\pi_l h_w)m_l .
 \end{split}
```

Then

```math
 \begin{split}
    U_t&=\lambda Z_t+\lambda\int_0^t G_{t,l}\,dI_l+B_t^*,\\
    &\sup_t\left\|(\textstyle\int_0^t |G_{t,l}|^2dl)^{1/2}\right\|_{Dk^2}
                                                           \le C_D a,\\
    &\|B^*\|^2\le C J_0 D_b+C e^{-c'/\lambda^2},\qquad
              \lambda^2 J_0=k^{-1/2}\log k=o(1).
 \end{split}                                                        \tag{13}
```

The remainder is just the stochastic integral for the removed e terms. To verify the bounds use [A, §3 (14)–(15)] with $`\alpha`$ comparable to a. On $`[a^{12},1]`$ the first difference in G has p-norm at most $`C_D(a w^{-1/4}+a^2 w^{-1/2})`$; for $`\pi_l|K_w|`$ add a constant. The strip term costs $`C_D(d_0+a^2)w^{-1/2}`$ by (12), and $`\|\pi_l h_w\|_{2p}\le C_D a e^{-w/2}`$. Large lags have exponential decay. The last interval $`w<a^{12}`$ before time t is kept whole exactly as in [A, §3]: smooth H at lag $`a^8`$; the projected integral of the squared derivative of the residual costs $`O_D(a^2)`$ in $`p/2`$-norm by [A, (11)], since its Gaussian second moment is $`O(a^4)`$. The smooth derivative is $`O(a^{-4})`$. For the removed terms, isometry gives

```math
   C\lambda^2\log k\,
      \left\langle(1+X^4)|e|{\bf1}_{||X|-1|>d_0}\right\rangle
```

as a squared cost bound. Use $`|X|\le1/\lambda`$ and then the Gaussian tail. This proves (13). In particular on faces $`B^*=0`$ and

```math
              \sup_t\|U_t-\lambda Z_t\|_{Dk^2}\le C_D a^2 .          \tag{14}
```

We also need cancellation for an even bounded Borel test f. For each fixed D and $`\delta>0`$ one can write

```math
     \pi_t f-\gamma f=L_t+R_t^*,\qquad
     \sup_t\|L_t\|_{Dk^2}\le C_D \delta a+C_{D,f,\delta}a^2,\quad
     \|R^*\|^2\le C_{D,f,\delta}(J_0 D_b+e^{-c'/\lambda^2}),           \tag{15}
```

where the remainder vanishes on faces. For a smooth even approximant with bounded derivative the kernel $`f'_w-x f_w`$ in (11) is odd, bounded by $`C e^{-w/2}(1+x^2)`$, with C depending on the approximant. Multiplying by g gives a bounded odd test with zero integral, so (12) gains a factor a. The r term has this factor already. The strip costs $`O_D(a^2)`$ times the decay, and the outside is handled by the same averaged isometry as in (13), now over all lags. Also $`\pi_l f_w=O_D(a e^{-w/2})`$ in the required norms by [A, Lemma 1] for the derivative class. This proves (15) for the approximant. Approximate f within $`\delta`$ in Gaussian second norm by smooth bounded even functions with the same uniform bound; use (12) on the difference. In particular on faces the projected deviation is $`o(a)`$ in these growing norms for each fixed even bounded test, including J.

### 3. Looking backwards from an atypical innovation

All arguments involving the horizon take $`T\to\infty`$ first at fixed parameters. Equivalently take horizons as large as needed along each parameter sequence approximating the relevant horizon limits. We use only times $`t\ge k^2`$ for the rare-event estimates. The omitted time fraction and its unconditional bounded costs can be made negligible at any fixed parameters.

Fix a sign $`\tau=\pm1`$ and write $`S_t=z(\tau Z_t/\sigma-z)`$. On the public record through t use the tilt

```math
  L_t^\chi=\exp(\chi Z_t-\chi^2\sigma_t^2/2),\qquad
  \chi=\frac{\tau\sigma}{\sigma_t^2}(z+s_0/z),
                                             \quad |s_0|\le C(1+\Lambda).
                                                                    \tag{16}
```

We write $`P^\chi,E^\chi`$ for the tilted law and expectation; their dependence on t is suppressed. Then

```math
       dI_l=dI_l^\chi+\chi q_{t-l}\,dl,\qquad
       \chi/k=\tau A/\sigma^2+o(1)
```

where $`I^\chi`$ is public Brownian on $`[0,t]`$. For $`4\le p\le D k^2/2`$, every variable F has

```math
                         \|F\|_{p,\chi}\le C_D\|F\|_{Dk^2}.           \tag{17}
```

This follows by Hölder and the moments of (16): the multiplier is $`\exp\{\chi^2\sigma_t^2/[2(Dk^2-p)]\}`$. The same bound holds if the innovation integral is replaced by the W-integral with the same kernel, in the full filtration.

Let

```math
             p_1=B_1(1+\Lambda+\log k),
```

where the fixed constant $`B_1`$ can be arbitrarily large. Thus $`\sqrt{p_1}/k\to0`$. The stochastic integral in (13) against $`I^\chi`$, including the factor $`\lambda`$, costs

```math
              O_{B_1}(\lambda a\sqrt{p_1})=o(a^2)
                        \quad\text{in }L^{p_1}(P^\chi).              \tag{18}
```

Under the changed law it is the **other**, drift part of the integral that matters. In particular it is not justified to replace the entire integral by a small martingale.

We first record the reduction for face policies. Define

```math
                   B_t(r)=\int_0^t q_w\,
                                   \pi_{t-w}[K_w(X_{t-w})r_{t-w}]dw .
```

Then uniformly in those policies,

```math
            U_t=\lambda Z_t+\tau a^2(A/\sigma^2) B_t(r)
                             +o_{L^{p_1}(P^\chi)}(a^2).              \tag{19}
```

Indeed use (13), (17) and (18). In the integral of $`q_w G_{t,t-w}/a`$ we can discard the lags outside any growing compact subinterval of $`(0,\infty)`$, with cost bounded by a constant times the second norm of q on those tails. This follows by Cauchy and (13), and the same bound holds for the term involving r alone in the drift integral, or just use
$`\sup_{|x|\le1}|K_w(x)|\le C e^{-w/2}(1+w^{-1/2})`$.
At each fixed w, $`K_w g`$ is even and bounded, so (15) and (17) remove its centered projection after division by a. The product term is negligible by $`\|\pi_l h_w\|_{2p_1,\chi}=O(a)`$ and
$`\|m_l\|_{2p_1,\chi}=O(a)`$, using (14), (17) and $`|r|\le g/2`$. Integrate by dominated convergence on compact lag intervals, then remove the lag cutoffs. This proves (19).

**Transfer to a shell.** Fix $`B_2>0`$ and form

```math
 \mathcal S_t=\{s_0\le S_t\le s_0+B_2\},\qquad
       p_*=\varphi(z+s_0/z)/z,\qquad
 |F|_{\mathcal S}^2=\frac1{Tp_*}\int_{k^2}^T E[{\bf1}_{\mathcal S_t}|F_t|^2]dt .
                                                                    \tag{20}
```

Only this paragraph and the next section require a shell of bounded width. On the shell $`(L_t^\chi)^{-1}\le C k p_*`$, since $`z+s_0/z\sim z`$, $`\sigma_t^2=\sigma^2+O(e^{-t})`$, and the likelihood is increasing in $`S_t`$. The total mass in the normalized shell is bounded, by the exact Gaussian law of $`Z_t`$. Thus variables bounded in $`L^{p_1}(P^\chi)`$ uniformly in t are bounded in the norm (20) with a fixed multiplier, by Hölder and $`k^{1/p_1}=O(1)`$. This holds also with any fixed power in place of the square. A variable controlled instead by averaged second norm can be used at lag w with multiplier $`p_*^{-1/2}`$ by simply dropping the indicator, extending by zero for negative times. We apply these rules only to **original** projections, never replacing them by conditional expectations in the tilted law.

We need a finer estimate for an extremely narrow terminal strip. Uniformly for $`0\le l\le t`$, and $`d\in(0,1)`$,

```math
          E^\chi\pi_l{\bf1}_{||x|-1|\le d}\le C d^{0.96}.             \tag{21}
```

For clarity, on the left use the tilt through l only, since the public density after l has conditional mean one. Thus it suffices to estimate the probability of the strip at l under that stopped density on the full space. Replace $`dI`$ by $`dW`$ in the density up to l, obtaining a full Brownian tilt. Under this last law the X equation gets an extra drift $`\lambda\chi q_{t-j}u_j`$ at time j, of pathwise squared integral $`O(a^2)`$. Removing just this drift by a further change on the shifted B has likelihood ratios with all fixed moments bounded, by the exponential martingale estimate. The start remains standard normal. Under the drift-removed law X at l is standard normal, so the full Brownian tilt gives a bound $`C d^{0.98}`$ by Hölder.

The ratio of the stopped public to the full Brownian density is

```math
             \exp\left(\lambda\chi\int_0^l
                         q_{t-j}(m_j-X_j u_j)\,dj\right).
```

It has uniformly bounded moments of every fixed order under the full tilt. For $`X_j`$ this follows from the shifted OU equation with bounded additional integrated drift; for $`m_j`$ use Jensen,
$`\exp(C|m_j|)\le C'\pi_j \exp(\kappa x^2)`$,
(12), and the full version of (17). Integrate using $`q\in L^1`$ and Jensen. Hölder once more gives (21). The restriction to a stopped public density at the beginning is important.

### 4. A necessary correction on a shell

For the lower bound we may use arbitrary actions. We need (19) on (20) when

```math
                        D_T\le C\lambda^2 h^2 p_* .                  \tag{22}
```

This hypothesis will only be used with fixed C. It gives $`|m_{t-w}|_{\mathcal S}=O(h)`$ for fixed w, with the zero extension as above. In particular

```math
 \begin{split}
  |\pi_{t-w}[X_{t-w}e_{t-w}]|_{\mathcal S}&=o(a^2),\\
  |B_{t-w}^*|_{\mathcal S}&=o(h)=o(a^2)
 \end{split}                                                        \tag{23}
```

uniformly for fixed nonnegative lags. For the second line use (13), (22) and $`\lambda^2 J_0=o(1)`$; recall that $`h=O(a^2)`$ and $`1/\lambda^2\gg k^2`$ with ratio tending to infinity. For the first line the part outside the strip of width $`d_0`$ costs $`O(\lambda h/\sqrt{d_0})=o(h)`$ by conditional Jensen and
$`(1+X^2)|e|\le C |b-b^0(X)|\,|1-X^2|/d_0`$
there. Inside the strip, (21) and the likelihood comparison give normalized first moment $`O(k d_0^{0.96})=o(a^2)`$ by (10). The fourth norm on the same normalized shell is $`O(a^2)`$ by (12), (17), (20). Interpolate to second norm.

Repeating the argument for (19) now gives

```math
       |U_t-\lambda Z_t-\tau a^2(A/\sigma^2)B_t(r)|_{\mathcal S}=o(a^2),
                  \qquad |J_t-2A|_{\mathcal S}=o(a).                 \tag{24}
```

In detail, (18) transfers as before. On compact lag intervals the centered term for $`K_wg`$, divided by a, tends to zero by (15): (22) handles its averaged error, then let $`\delta\downarrow0`$. Use (12) on the strip in $`e_{t,l}^*`$, whose outside part on this interval was already accounted for in $`B^*`$. For the product term one may simply use $`|h_w|\le1`$ and $`|m_{t-w}|_{\mathcal S}=O(h)=o(a)`$. The integrals on the two lag tails obey the same estimates as in (19), by (13) and the shell transfer. The statement for J follows from (15).

For each fixed $`w>0`$ and $`l=t-w`$, (13), (17), (20), (23) yield

```math
       |U_l-\lambda Z_l|_{\mathcal S}=O(a^2),\qquad
           |Z_l/k-\tau A R(w)|_{\mathcal S}=o(1).
```

Indeed the first uses the **original** stochastic integral estimate at moment $`D k^2`$ in (13) with multiplier $`O(k)`$ before the factor $`\lambda`$. For the second, under (16) the innovation convolution $`Z_l`$ has variance at most $`\sigma^2`$ and mean
$`\chi\int_0^l q_v q_{v+w}\,dv`$. Use $`\sqrt{p_1}/k\to0`$. Since $`m_l=U_l+a\pi_l[X_l r_l]+\pi_l[X_l e_l]`$, we conclude

```math
              |\pi_l[X_l r_l]+\tau A R(w)|_{\mathcal S}=o(1).
                                                                    \tag{25}
```

This imposes the constraint in (5) **at earlier times**, even though the conditioning shell is at t. The policy has not been given the event at t.

For a fixed dual variable d we have

```math
          \pi_l[K_w(X_l)r_l]\ge
                 d\,\pi_l[X_l r_l]-\tfrac12\pi_l[g|K_w-dx|].
```

The last test is bounded and its projection differs from its ordinary mean by $`o(1)`$ on the shell by (12). Taking d from (6) at $`b=-\tau A R(w)`$, (25) gives the lower bound $`-P(w)`$ up to an error tending to zero in shell norm. More precisely the negative part of the difference tends to zero. Integrate in w using positivity of q and domination by $`C q_w e^{-w/2}(1+w^{-1/2})`$. We have proved

```math
           \left|\left(B_t(r)+\int_0^\infty q_w P(w)\,dw\right)_-
                                                      \right|_{\mathcal S}=o(1).
                                                                    \tag{26}
```

In case (3) the stronger $`|B_t(r)|_{\mathcal S}=o(1)`$ follows directly: the public multiplier comes out of the projection and $`K_w g\,\operatorname{sign}`$ is a bounded odd test for fixed w. This identifies the obstruction to a sign-only rule.

### 5. One policy for every possible terminal time

In this section we construct face policies. We will use (16) only with $`s_0=0`$. For any fixed $`B_1`$ as in §3 they can be taken to satisfy

```math
     \left\|B_t(r)+\int_0^\infty q_w P(w)\,dw\right\|_{p_1,\chi}
                =o(1),\qquad t\ge k^2,\quad \tau=\pm1,               \tag{27}
```

uniformly (essentially in t), as well as

```math
                           \|\,|m|-M\,\|\le\epsilon_{\rm mesh}       \tag{28}
```

with $`\epsilon_{\rm mesh}`$ arbitrarily small at fixed parameters and T. For the restricted construction use just (28) and replace (27) by $`\|B_t(r)\|_{p_1,\chi}=o(1)`$, automatic by oddness as in (26), using (12) and (17).

Fix a compact interval $`[w_1,w_2]\subset(0,\infty)`$ of lags; the integral on its complement is uniformly small when it is chosen large enough, by the pointwise bound on $`K_w`$ in the unit interval. We describe how to act at $`l=t-w`$ for any such lag **without being told t, w or the sign**.

There is a fixed $`d>0`$ such that q is strictly decreasing on $`[d,\infty)`$. Indeed in the correlation $`\rho=e^{-w/2}`$ the expression $`h_w(1)`$ is smooth near zero, with derivative $`\int x^2 g\,d\gamma>0`$ at zero, by differentiating the normal density. Use a deterministic time mesh of size at most $`\eta\to0`$, and let j be the left endpoint preceding l. Compute, when $`j\ge d+1`$,

```math
                      C_j=(I_{j-d}-I_{j-d-1})/k .
```

Under (16) its mean is

```math
             (\chi/k)\int_d^{d+1}q_{t-j+v}\,dv,
```

and its variance is $`1/k^2`$. In particular on our compact lag interval,

```math
     \left\|C_j-\tau(A/\sigma^2)\int_d^{d+1}q_{w+v}\,dv\right\|_{p_1,\chi}
                                                         =o(1).     \tag{29}
```

The two signs give disjoint compact ranges and the absolute value is strictly decreasing in w. Use the nearest value among the two signs and a fixed fine finite grid of lags, with deterministic ties, to select $`\tau',w'`$. For any prescribed lag tolerance we can make the grid fine enough that

```math
      \|{\bf1}_{\{\tau'\ne\tau\text{ or }|w'-w|>\text{tolerance}\}}\|_{p_1,\chi}
                                                     =o(1).
```

Indeed the indicated event forces an error in (29) of at least some fixed positive size. At times too early for the statistic, use any fixed selection.

For each possible $`\tau',w'`$ store a measurable $`r^0(x)`$ attaining the **minimum** at $`b=-\tau' A R(w')`$, so that

```math
                 \gamma(xr^0)=-\tau' A R(w'),\qquad
                 \gamma(K_{w'}r^0)=-P(w').
```

Only a finite list is used. At time j, use the selected function but adjust its projected first moment. Put

```math
             b_j=\operatorname{clip}(-U_j/a,[-J_j/2,J_j/2]).
```

If $`\pi_j[x r^0]\ne b_j`$, mix $`r^0`$ with the appropriate one of $`\pm g(x)\operatorname{sign}(x)/2`$ so that the mixture $`r^1`$ has projected moment exactly $`b_j`$. This is possible by the definition of $`J_j`$. If the two endpoints coincide no correction is needed. Use $`r_l=r^1(X_l)`$ throughout the cell. In the restricted construction go directly to a multiple of $`g\operatorname{sign}`$ with projected moment $`b_j`$. The process in (1) exists by constructing it successively with $`dW=\lambda u\,dB+\sqrt{1-\lambda^2u^2}\,dW'`$ for an independent Brownian $`W'`$. Public projections and the innovation used at j are under the already constructed law. The stored functions are selected from the past only. By the second-norm continuity argument of [A, §4], now used on this finite list of tests and the endpoints, the left projection can be replaced by the current projection with arbitrarily small error as in (28). More explicitly, the only tests needed are H, J and the finitely many $`x r^0(x)`$; all random mixing weights are public and bounded. Taking absolute values and clipping cost at most the sums of the test errors.

We check the cost of adjusting the moment. Uniformly on the compact lag interval,

```math
 \begin{split}
  &\|U_j/a-\tau A R(w)\|_{p_1,\chi}=o(1),\qquad
                        \|J_j-2A\|_{p_1,\chi}=o(1),\\
  &\big\|\pi_j[x r^0]-\gamma(x r^0)\big\|_{p_1,\chi}=o(1).
 \end{split}
```

The last difference means evaluation at the same selected function on both sides; bound by a sum over the finite list using (12), (17). The first follows from (14), the tilted Gaussian mean used in (25), and continuity of R. Every target $`-\tau A R(w)`$ on this compact is separated from $`\pm A`$. Consequently the norm of the mixing weight is bounded by a constant times the modulus of continuity of R at the lag tolerance, plus $`o(1)`$. To see this, when the three displayed errors and the lag error are sufficiently small, the distance to either endpoint from the unadjusted projected value is bounded below. Otherwise charge the unit bound, using Markov in the same norm. Clipping is continuous and cannot magnify the sum of the errors.

For $`K_w r^0`$ we may now take projections at l, again uniformly for the finite list by (12), (17), since $`K_w`$ is bounded on the score interval at these lags. Both $`w\mapsto K_w|_{[-1,1]}`$ in uniform norm and P are uniformly continuous on the compact. The above mixing estimate therefore gives

```math
         \|\pi_l[K_w(X_l)r_l]+P(w)\|_{p_1,\chi}
                        \le o(1)+o_{\rm grid}(1),
```

where the second error tends to zero with tolerance, with the compact fixed. This proves (27) by integrating, then taking the tolerance small and the interval large. Formally one takes a sequence of fixed compacts and finite grids with errors tending to zero and passes to them sufficiently slowly as k grows. For each choice all sufficiently fine meshes work in the estimates, so (28) can be imposed afterwards at any needed precision. This construction uses the same policy for both signs and every tested terminal time.

### 6. Integrating the boundary estimate: upper bound

Write $`D=\mathcal D`$ for the unrestricted problem and $`D=0`$ for (3). In either case let the mesh error in (28) tend to zero, or take it smaller than any of the cost scales below. We estimate $`M_t^2`$ under these policies. To avoid confusion, D here is the cubic constant, not $`D_T`$ or a moment multiplier.

On the side $`\tau Z_t\ge0`$, with $`S_t=z(\tau Z_t/\sigma-z)`$, the density in s is

```math
  \frac{\sigma}{z\sigma_t}\,
               \varphi\left(\frac{\sigma}{\sigma_t}(z+s/z)\right),
                      \qquad s\ge-z^2 .                             \tag{30}
```

For $`t\ge k^2`$ this is at most $`2p_0 e^{-s}`$, and equals
$`(1+o(1))p_0 e^{-s-s^2/(2z^2)}`$ uniformly for $`|s|\le C(1+\Lambda)`$. Recall $`\sigma_t^2=\sigma^2+O(e^{-t})`$. Put $`U=1+\Lambda`$ as a scalar scale in the rest of this section (distinct from $`U_t`$).

First, outside an event of probability $`e^{-C_1 k^2}`$ as small on this scale as desired, uniformly in t, (12) and (14) imply

```math
         |M_t-(|\lambda Z_t|-a A)_+|\le C_2 a^2,
          \qquad M_t\le (|\lambda Z_t|-a A+C_2 a^2)_+.               \tag{31}
```

Take high moments and Markov at a fixed multiple of the norm. The constants here are independent of the grid and $`B_1`$. Since $`M_t\le1`$ and $`h\gg k^{-4}`$ by (10), this exceptional contribution is negligible compared with $`h^2p_0 e^{-C_3 U}`$ for any fixed $`C_3`$, after fixing $`C_1`$ large. Choose a fixed B large compared with $`C_2 A/\sigma^2`$ and D. On the good event $`S_t<-BU`$ on the indicated side makes no contribution. By (30)–(31), $`S_t>BU`$ contributes at most

```math
              C h^2p_0 (1+B^2)U^2 e^{-BU}.                          \tag{32}
```

In the middle region $`|S_t|\le BU`$ use (19) and (27) with $`s_0=0`$, and $`J_t=2A+o_{L^{p_1}(P^\chi)}(a)`$ by (15), (17). The deterministic $`\lambda Z_t`$ has magnitude $`a(A+o(1))`$ there and sign $`\tau`$. Consequently, except on an event of tilted probability at most $`e^{-p_1}`$ (enlarge the vanishing errors by a fixed factor), we have

```math
                  M_t\le h\, [S_t-D\Lambda+o(U)]_+.                  \tag{33}
```

Indeed $`\tau U_t=|\lambda Z_t|-a^2(A/\sigma^2)\int q_w P(w)dw+o(a^2)`$ in the unrestricted construction, and the integral is replaced by zero in the restricted one. The identity $`a^2/h=A\Lambda/\sigma^2`$ gives (33). Here and below the positive part is taken *after* the error. On this middle region the inverse tilt at $`s_0=0`$ is bounded by $`C k p_0 e^{2BU}`$. Thus by choosing $`B_1`$ sufficiently large after B this last exceptional set is also negligible, by the unit bound, on the scale $`h^2p_0 e^{-(D+1)U}`$.

For bounded $`\Lambda`$ take a subsequential limit $`\Lambda\to L>0`$. On either side, dividing by $`h^2 p_0`$, (30) and (33) give in the limit an upper bound by

```math
                     \int_{\mathbb R} e^{-s}(s-DL)_+^2 ds=2e^{-DL},
```

plus the tail in (32) after normalization. Send B to infinity. The prescribed policy can depend on B, since these are upper bounds for infima. For unbounded $`\Lambda\to\infty`$, the upper bound from (33) and $`2p_0 e^{-s}`$ is $`O(h^2 p_0)e^{-D\Lambda+o(\Lambda)}`$, and (32) is negligible. Summing both signs and multiplying by $`\lambda^2/2`$ gives the required upper bounds in (7), by (28).

### 7. Lower bound and the order of the decisions

On a shell (20) satisfying (22), use $`\tau m_t\ge\tau U_t-aJ_t/2-|\pi_t[X_t e_t]|`$. By (23), (24) and (26) this yields, with the same two choices of D,

```math
          |m_t|\ \ge\ h\,[S_t-D\Lambda-E_t]_+,\qquad
                |E|_{\mathcal S}=o(\Lambda),\quad E_t\ge0 .          \tag{34}
```

This inequality holds on the shell. We used only the one-sided estimate on $`B_t(r)`$, with coefficient positive after multiplying by $`\tau`$. In the restricted case its entire contribution is negligible. In both cases (34) allows a different action everywhere on the bad part of the shell.

If $`\Lambda\to L\in(0,\infty)`$, by the upper bound we need only consider policies satisfying $`D_T=O(\lambda^2 h^2p_0)`$. Any fixed interval of s is a shell with $`p_*\asymp p_0`$. Apply (34) on $`[-B,B]`$ for each sign and then (30). The signs are disjoint there. The positive part is 1-Lipschitz, so dropping $`E_t`$ costs $`o(1)`$ after normalization of the second norm. Thus

```math
         \liminf \frac{D_T}{L_0}
                      \ge \frac12\int_{-B}^B e^{-s}(s-DL)_+^2\,ds .
```

Let B tend to infinity to obtain the lower equivalent.

Finally suppose $`\Lambda\to\infty`$. If along a subsequence the lower log bound fails, there are a fixed $`\epsilon>0`$ and policies of arbitrarily large horizons with

```math
                 D_T\le L_0 \exp\{-(D+2\epsilon)\Lambda\}.
```

Use just one sign, $`s_0=(D+\epsilon)\Lambda,\ B_2=1`$. Then

```math
        p_*/p_0=\exp\{-s_0-s_0^2/(2z^2)\}
                      =\exp\{-(D+\epsilon)\Lambda+o(\Lambda)\}.
```

Hence (22) holds. By (30) the normalized shell mass stays bounded below (the additional exponent from moving by one is bounded). Equation (34) now forces

```math
                      D_T\ge c_\epsilon \lambda^2 h^2\Lambda^2 p_* ,
```

a contradiction. The chosen shell is farther out than the one suggested by the leading Gaussian approximation. This is necessary: (22) charges earlier failures from the same cost budget as the event used in (34). These arguments apply to the infimum and both restricted horizon limits, proving Theorem 1.

At a given time and public record, (3) can do as well as any on-face action for the magnitude of the current drift. Its loss in (7) comes from the bounded even tests of earlier actions. The optimizing action also uses the magnitude of the score to control those tests, keeping the same current projected moment. The future tilt was used to calculate the price of past choices and to check the policy; the policy itself uses only (29)'s statistic from the past.
