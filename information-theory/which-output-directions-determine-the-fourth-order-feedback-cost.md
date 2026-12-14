# Which output directions determine the fourth-order feedback cost?
## A projection, a convex minimization and a gap in possible orders

*Research draft. The optimization is proved for the experiment below. Its coding interpretation uses [E]. No external review or priority claim.*

> **导读**　两档偏度，各自都有一批达到这一档的输入可选。只看两批信号相隔多远，不足以算出损失。先把两档内部能够调节的所有方向合在一起，投影到剩余的空间。投影后每档只剩一个点。
>
> 如果两个点不相同，就有严格的四次损失。如果相同且非零，答案是一个距离的平方乘以显式因子。如果两者都是零，即使原来两批信号互不相交，损失也至多指数小。这是一个阶数缺口，不只是四次系数为零。最后把上界和一个反向估计在有分离方向时合起来。
>
> 四次系数可用凸优化算。一般不能每档只选一个代表点：最优选择还可以随得分变化。文中的投影用于决定哪部分漂移必须付费，算漂移本身时仍要用原始向量。

### 1. The classification

Use a fixed compact polytope $`\mathcal B`$ of pairs $`(b,u)\in\mathbb R\times\mathbb R^r`$, with distinct extremes $`b_-<b_+`$ of the first coordinate. Put $`G=b_+-b_-`$. Write

```math
 \begin{split}
 U_\pm &=\{u:(b_\pm,u)\in\mathcal B\},\\
 L &=\operatorname{span}\big[(U_--U_-)\cup(U_+-U_+)\big],\\
 P &=\operatorname{proj}_{L^\perp},\qquad z_\pm=P U_\pm .
 \end{split}                                                        \tag{1}
```

Identify a one-point set with its element. We use M for a fixed upper bound, at least one, on $`|u|`$. Take $`\lambda>0`$ small enough that $`\lambda M<1`$. All constants in the estimates may depend on the fixed polytope.

For clarity we give both the experiment and its channel interpretation. In a common filtration allow any predictable actions $`(b_t,u_t)\in\mathcal B`$ and

```math
 \begin{split}
 dX_t&=-X_t\,dt/2+dB_t,\quad X_0\sim\gamma,\\
 dY_t&=dW_t-\lambda u_t X_t\,dt,\quad Y_0=0,\quad
                        d[W,B]_t=\lambda u_t\,dt .
 \end{split}                                                        \tag{2}
```

Here B is scalar Brownian motion, W standard r-dimensional Brownian motion, and $`\gamma,\varphi,\Phi`$ the standard normal law, density and CDF. No joint Gaussian assumption is made. X is stationary. Only Y is public; a hat at t denotes conditional expectation given the history of Y through t. Put

```math
 \begin{split}
 g(x)&={\bf1}_{|x|<1},\qquad s(x)=
     \begin{cases}- & (|x|<1),\\+ & (|x|\ge1),\end{cases}
 \qquad m_t=\widehat{X_tu_t}_t,\\
 \langle f\rangle&=\frac1T\int_0^T E f_t\,dt,\qquad
                \|f\|^2=\langle |f|^2\rangle,\\
 D_b&=\langle |b_t-b_{s(X_t)}|\,|1-X_t^2|\rangle,\quad
 D_T=D_b+\tfrac12\lambda^2\|m\|^2,\qquad
 \Delta=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                        \tag{3}
```

The limit equals the supremum over T: the unnormalized infimum is superadditive by cutting and forgetting the earlier public record, which only reduces the squared projections on the later piece.

Use the stationary Ornstein–Uhlenbeck semigroup

```math
 T_w f(x)=E f(e^{-w/2}x+\sqrt{1-e^{-w}}N),\qquad N\sim\gamma .
```

Define

```math
 \begin{split}
 H(x)&=x z_{s(x)},\qquad h_w=T_w H,\qquad K_w=h'_w-x h_w,\\
 Q_w(v)&=\int K_w(x)v(x)^\top\,d\gamma(x),\\
 \mathcal U&=\{v\text{ measurable even}:\ v(x)\in U_{s(x)}
                                          \ \gamma\text{-a.e.}\},\\
 C_4&=\min_{v\in\mathcal U}\ \tfrac12\int_0^\infty |Q_w(v)|^2\,dw .
 \end{split}                                                        \tag{4}
```

Use Euclidean and Frobenius norms. The right factor in $`Q_w(v)`$ is **not** projected.

**Theorem 1.** With $`\mathcal B`$ fixed,

```math
         C_4\lambda^4-O(\lambda^{11/2})
                  \ \le\ \Delta\ \le\ C_4\lambda^4+O(\lambda^5).
                                                                    \tag{5}
```

In (4) the minimizing kernel is unique; the selectors need not be. There are three cases:
1. If $`z_-\ne z_+`$, then $`C_4>0`$.
2. If $`z_-=z_+=z\ne0`$, then

```math
                C_4=2\varphi(1)^2 |z|^2
                               \operatorname{dist}(U_-,U_+)^2 .
                                                                    \tag{6}
```

When this vanishes, $`\Delta=0`$.
3. If $`z_-=z_+=0`$, then $`C_4=0`$ and

```math
                           0\le\Delta\le C e^{-c/\lambda^2}.         \tag{7}
```

In all cases intersection of $`U_-`$ and $`U_+`$ implies $`\Delta=0`$. The theorem does not assert the converse. For an additional sufficient condition for a **positive** deficit in (7), see §7. A finite-dimensional approximation to (4) is given in §6.

**The coding input.** Consider a finite unconstrained discrete memoryless channel with a full-support capacity-achieving input law, output law q and capacity C. Delete impossible outputs. Suppose all rows have common information variance $`V>0`$, and two different positive entries occur in some column. Use natural logs. With channel matrix W, on positive transitions put

```math
 U=\frac{\log(W_x(y)/q(y))-C}{\sqrt V}.
```

Let F be an orthonormal basis in $`L^2(q)`$ of the functions of mean zero under every row. On input laws R with $`RW=q`$ use the pairs

```math
           (b,c)=(\sqrt V E_R U^3/6,\ E_R[U F]) ,
```

with expectation for the input-output pair. Assume their set is the scaled polytope $`(b,\lambda u)`$, $`(b,u)\in\mathcal B`$. This can also hold after projection of c when each projected choice lifts with discarded coordinates zero. With fixed blocklength n, noiseless feedback, equiprobable messages, list size at most d and error at most $`\varepsilon`$, the input is

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
       +\big(\tfrac12+2\varphi(1)G-\Delta\big)\log n+o(\log n).
                                                                    \tag{8}
```

Here $`M^*`$ is the optimal number of messages under average or maximal error. See [E, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1, and [*A quadratic price for a weak output direction*](a-quadratic-price-for-a-weak-output-direction.md), §§2, 5, for the change of clock and the projection rule. The full reward ignoring observation cost is $`2\varphi(1)G`$, and the public entropy equals $`\lambda^2 T\|m\|^2/2`$. This is a limit at **fixed channel** for arbitrary positive integer list bounds and compact interior ranges of error, not a uniform remainder as the channel changes.

### 2. The kernel and its supporting prices

The functions $`h_w,K_w`$ are smooth for $`w>0`$; the following bounds hold:

```math
 \begin{split}
  |h_w(x)|&\le C e^{-w/2}(1+|x|),\\
  |K_w(x)|&\le C e^{-w/2}(1+x^2+w^{-1/2}),\\
  \|K_w\|_{L^p(\gamma)}
       &\le C_p e^{-w/2}(1+w^{-(p-1)/(2p)})\qquad (1\le p<\infty).
 \end{split}                                                        \tag{9}
```

Indeed H is a linear function plus a multiple of $`xg(x)`$. Differentiate the latter using its bounded ordinary derivative and two jump masses. For small w the normal density at either jump has p-norm $`O_p(w^{-(p-1)/(2p)})`$ as a function of x; for large w use the chain factor $`e^{-w/2}`$, bounded density, and oddness for $`h_w`$. This proves (9). In particular $`|Q_w(v)|\le C e^{-w/2}`$.

The set of selectors is convex, closed and bounded in $`L^2(\gamma)`$ and hence weakly compact. By (9) the operator in (4) is bounded into the matrix Hilbert space with norm from $`L^2(dw)`$. Thus the minimum is attained and the kernel unique by strict convexity in the image. Fix a minimizing v. Write

```math
          Q_w=Q_w(v),\qquad d(x)=\int_0^\infty Q_w^\top K_w(x)\,dw .
                                                                    \tag{10}
```

Here d denotes a price vector, not a list size. It is even and bounded by $`C(1+x^2)`$. The first variation gives

```math
                    d(x)\cdot(r-v(x))\ge0\qquad(r\in U_{s(x)})
                                                                    \tag{11}
```

outside a single null set: otherwise use a violating vertex on a symmetric set of positive measure. Conversely (11) is sufficient by convexity.

For the classification, if the two projections agree then $`K_w=e^{-w/2}z(1-x^2)`$. On each score region the weighted average of v with weight $`|1-x^2|`$ lies in the corresponding face, the mass in either region being $`2\varphi(1)`$. Every pair of averages is possible with constants on the regions. This proves (6) and the claim $`C_4=0`$ when both projections vanish. A common action vector allows constant u and the optimal b at each score, giving no cost in (2)–(3): the score at t is then independent of the public history, by joint Gaussianity for the constant bracket and cancellation of covariance with each increment of Y. This also settles the zero case in (6) by compactness.

If $`z_-\ne z_+`$, the restriction $`Q_w P`$ is independent of the selector. Integration by parts on the two regions gives

```math
             Q_w P=2\varphi(1)h_w(1)(z_--z_+)^\top .
```

This is not identically zero. Indeed

```math
      e^{w/2}h_w(1)
       = z_+ +(z_--z_+)e^{w/2}T_w(xg)(1),
```

where $`xg`$ denotes the function $`x\mapsto xg(x)`$. The scalar factor of the difference tends to $`1/2`$ at zero lag and to $`\int x^2g(x)d\gamma=2\Phi(1)-1-2\varphi(1)<1/2`$ at infinite lag by differentiation in the normal mean. The strict inequality also follows by integrating $`x^2`$ on the unit interval against the density bound $`\varphi(0)`$. This proves the positivity assertion.

### 3. Estimates for arbitrary controls

Write $`\|\,\|_p`$ for ordinary probability norms (or explicitly mark the measure). In particular these are not the averaged norm in (3). The public innovation
$`dV=dY+\lambda m\,dt`$
is Brownian in the public filtration, now using V for a process. For $`f_w=T_w(f-\gamma f)`$ the projection formula is

```math
 \widehat{f(X_t)}_t-\gamma f
   =\lambda\int_0^t
      \big(\widehat{(f'_w(X_l)-X_l f_w(X_l))u_l^\top}_l
                       +\widehat{f_w(X_l)}_l m_l^\top\big)dV_l,
          \qquad w=t-l .                                            \tag{12}
```

Use column values, or read componentwise. To verify the formula, on finite intervals the public law is equivalent to Wiener law by removing the drift of Y. The exponential martingale criterion holds on successive unit intervals by Jensen and the normal marginal of X for small $`\lambda`$. Thus the public martingales have representation by V: represent the density and the density times a terminal test by Brownian integrals in the reference filtration of Y, then apply the ratio rule, localizing away from zero. Pair with simple public integrals against V. At l the conditional value of a centered terminal test in the full filtration is $`f_w(X_l)`$, with diffusion coefficient $`f'_w(X_l)`$ on B. Taking the bracket with W and using the drift $`\lambda(m_l-u_l X_l)`$ gives (12). Use predictable versions in integrands.

We need three estimates:

```math
 \begin{split}
  &\|\widehat{f(X_t)}_t-\gamma f\|_p
          \le C_p\lambda\|f\|_{L^{2p}(\gamma)}
                     &&(2\le p<\infty\ \text{fixed}),\\
  &\|\widehat{f(X_t)}_t-\gamma f\|_p
          \le C\lambda\sqrt p\,\operatorname{Lip}(f)
                     &&(2\le p\le c/\lambda^2,\ f\text{ Lipschitz}),\\
  &\|\widehat{K_w(X_t)r(X_t)^\top}_t-Q_w(r)\|_2
       \le C\lambda e^{-w/2}(1+w^{-3/8})
                     &&(|r|\le M).
 \end{split}                                                        \tag{13}
```

In the last line r denotes a bounded measurable vector function and $`Q_w(r)`$ has the same integral definition without any face restriction. Estimates are uniform in t, horizon and policy.

**Fixed moments.** We give the argument to cover very irregular selectors. For centered f,
$`\|T_w f\|_{L^p(\gamma)}\le C_p e^{-w/2}\|f\|_{L^p(\gamma)}`$
for $`p\ge2`$ fixed, by contraction at small times and the second norm decay followed by a fixed smoothing step. The decay is the Hermite expansion; for the smoothing step square the normal transition density relative to $`\gamma`$ and integrate in the second variable. The result is a constant times
$`\exp(e^{-w}x^2/(1+e^{-w}))`$,
so for large fixed w the square root is p-integrable. Thus all terms in the integrand of (12) other than the derivative have p-norm bounded by $`C_p e^{-w/2}\|f\|_{L^{2p}(\gamma)}`$, by conditional Jensen and Hölder.

For the derivative the integrated projected square satisfies

```math
 \left\|\int_0^t\widehat{|f'_{t-l}(X_l)|^2}_l\,dl\right\|_{p/2}
     \le C_p\left\|\int_0^t|f'_{t-l}(X_l)|^2dl\right\|_{p/2}
     \le C_p\|f\|_{L^p(\gamma)}^2.
```

The first inequality is equality for $`p=2`$; otherwise pair against a nonnegative terminal variable in the dual space, move its projection onto it and use Doob's maximal inequality. The second uses the quadratic variation inequality for the full backward martingale of f. Now apply the martingale moment inequality in the other direction to (12), using Jensen on the derivative term. This proves the first estimate, first for smooth bounded tests and then by approximation, justifying (12) as well. The third estimate follows immediately using (9). For every fixed such test f the projections are uniformly continuous in second norm in time, uniformly over controls. For a short interval of length h, compare with the left projection of $`T_h f`$. Its difference from the left projection of f is bounded by $`\|T_h f-f\|_{L^2(\gamma)}`$; the remaining integral in (12) has squared norm bounded by
$`C_f\lambda^2 h+C\lambda^2\int_0^h\|(T_w f)'\|_{L^2(\gamma)}^2dw`$,
which tends to zero.

**Growing moments.** An arbitrary action need not vanish at large scores. Use the conditional exponential moment

```math
     R_t=\widehat{\exp(\kappa X_t^2)}_t,\qquad
     S_t=\widehat{X_t^2\exp(\kappa X_t^2)}_t
```

with fixed $`0<\kappa<1/16`$. Its public drift and diffusion on V are

```math
     \kappa R-\kappa(1-2\kappa)S,\qquad
     \lambda\big[(2\kappa-1)\widehat{X\exp(\kappa X^2)u^\top}
                                             +R m^\top\big].
```

For example, subtract the integrated projected drift to obtain a martingale by Itô and conditioning. Pairing with public stochastic integrals as above gives the diffusion by the product formula, with the current test in place of its backward evolution. The small choice of $`\kappa`$ allows all pairings by square integrability. The squared norm of the diffusion is at most $`C\lambda^2 RS`$: use Cauchy and $`R\widehat{X^2}\le S`$ by monotonicity. Also $`S\ge R\log(R)/\kappa`$ by conditional Jensen. For $`2\le p\le c/\lambda^2`$ with small c the drift of $`R^p`$ is consequently at most

```math
            p R^p(\kappa-c_1\log R)\le p(C_1^p-R^p)
```

with constants independent of p. Localize, use integrating factor $`e^{pt}`$ up to the stopping times, and apply Fatou. This proves $`\|R_t\|_p+\|\widehat{X_t^2}_t\|_p\le C`$ on that range. For Lipschitz f use

```math
 |f'_w(x)|\le e^{-w/2}\operatorname{Lip}(f),\qquad
 |f_w(x)|\le C e^{-w/2}(1+|x|)\operatorname{Lip}(f).
```

The bracketed integrand of (12) is bounded by
$`C e^{-w/2}(1+\widehat{X_l^2}_l)\operatorname{Lip}(f)`$.
The inequality
$`\|\int a\,dV\|_p^2\le(p-1)\int \|a\|_p^2`$
follows from Itô on the p-th absolute moment and Hölder. This proves the second line in (13).

In particular for any fixed scalar piecewise linear function f with finitely many jumps and any fixed $`\delta>0`$,

```math
 \Pr\{|\widehat{f(X_t)}_t-\gamma f|>\delta\}\le C_\delta e^{-c_\delta/\lambda^2}.
                                                                    \tag{14}
```

Use Lipschitz majorants and minorants with mean gaps less than $`\delta/2`$, then take p a sufficiently small multiple of $`\lambda^{-2}`$. Constants may depend on f.

### 4. A retained first variation

Write $`u^\#_t\in U_{s(X_t)}`$ for a point with

```math
           |u_t-u^\#_t|\le C |b_t-b_{s(X_t)}| .
```

Such a choice is possible by decomposing into vertices and moving all off-face vertices to one point on the face: their gaps are bounded below. One can use nearest points, for measurability. Denote $`e_t=u_t-u^\#_t`$. For $`D_b\le1`$, splitting off $`\big||X_t|-1\big|\le\sqrt{D_b}`$ gives

```math
           \langle(1+X_t^2)|e_t|\rangle\le C\sqrt{D_b}.              \tag{15}
```

It also holds at zero and for larger costs by increasing C.

Fix a minimizing v as in (10). Set

```math
        N_t=\int_0^t Q_{t-l}\,dV_l,\qquad
        \mathcal R^2=\|Pm-\lambda N\|^2+\|(1-P)m\|^2 .
```

Here $`1-P`$ denotes the complementary projection. We will use the following stronger lower bound, useful when the faces have one-sided freedom:

```math
 \boxed{\displaystyle
 D_T\ge \lambda^4 C_4+\lambda^4
            \langle d(X_t)\cdot(u^\#_t-v(X_t))\rangle
       +\tfrac12 D_b+\tfrac14\lambda^2\mathcal R^2
                      -C(\lambda^{11/2}+\lambda^4/T).}              \tag{16}
```

The kernel N is a public test. The identity before estimation is

```math
  D_T=D_b+\tfrac12\lambda^2\mathcal R^2+
                \lambda^3\langle Pm\cdot N\rangle
                               -\tfrac12\lambda^4\|N\|^2 .          \tag{17}
```

In the pairing, $`Pm`$ can be replaced by the public projection of $`H(X)`$ up to error $`C D_b^{11/24}`$ **before** its coefficient: use (15), Hölder with exponents $`12/11,12`$ on $`|e|`$ and $`|XN|`$, bounded e, and bounded fixed Gaussian marginal moments of X and N. No independence is used.

Pair (12) for H with N. The contribution inside (17) is

```math
 \frac{\lambda^4}T\int_0^T\int_0^{T-l}
        E[u_l^\top Q_w^\top K_w(X_l)]\,dw\,dl
                  +O(\lambda^5\|m\|) .                              \tag{18}
```

In fact the term involving the projected $`h_w`$ is bounded by the first line of (13) and (9), giving $`\|\widehat{h_w(X_l)}_l\|_2\le C\lambda e^{-w/2}`$. For the first term extend the inner integral to infinity, at cost $`C\lambda^4/T`$ by the first moment bound in (9). We obtain $`\lambda^4\langle d(X_t)\cdot u_t\rangle`$; replacing u by $`u^\#`$ here costs $`C\lambda^4\sqrt{D_b}`$. Finally $`\int d(x)\cdot v(x)d\gamma=2C_4`$ and $`\|N\|^2=2C_4+O(1/T)`$. Use $`\|m\|\le\mathcal R+C\lambda`$ and Young's inequality. In particular

```math
 C\lambda^3 D_b^{11/24}\le D_b/4+C'\lambda^{72/13},
                       \qquad 72/13>11/2 .
```

This proves (16). By (11) it proves the lower bound of (5).

For use also in the upper bound, when $`b=b^0(X)`$, meaning $`b=b_{s(X)}`$, the same computation before applying Young gives

```math
 \begin{split}
 D_T={}&\lambda^4 C_4+\lambda^4
       \langle d(X_t)\cdot(u_t-v(X_t))\rangle
                +\tfrac12\lambda^2\mathcal R^2\\
       &\hspace{15mm}+O(\lambda^5\|m\|+\lambda^4/T).                  \tag{19}
 \end{split}
```

In that case there is the further estimate

```math
 \|Pm-\lambda N\|
       \le C\lambda^2+
            C\lambda\left(\sup_t\|u_t-v(X_t)\|_4\right).             \tag{20}
```

Indeed $`Pm=\widehat{H(X_t)}_t`$. In (12) use
$`\|\widehat{h_w(X_l)}_l\|_4\le C\lambda e^{-w/2}`$
from (13), and the bounded fourth moments of m. Replacing u by $`v(X_l)`$ inside the first term costs at most the displayed supremum times $`\|K_w\|_{L^4(\gamma)}`$ in second norm there. The last line of (13) handles the remaining conditional projection. The squared bound is integrable in w by (9). This proves (20), using essential suprema.

### 5. Correcting the other coordinates

We show how to keep the second part of $`\mathcal R`$ small without substantially changing the chosen v. Take $`\bar u_s`$ in the relative interior of $`U_s`$, $`s=\pm`$. Choose a basis $`e_i`$ of L, each member belonging to $`\operatorname{span}(U_{s_i}-U_{s_i})`$ for a designated sign $`s_i`$. There is a fixed $`\rho>0`$ such that

```math
        \bar u_s+\sum_{i:s_i=s}t_i e_i\ \in U_s
                        \qquad(|t_i|\le\rho).
```

The basis need not be orthogonal. When L is trivial simply use v.

The following recipe uses only a deterministic time mesh. At the left endpoint l of each cell form the public projections

```math
 z_l^0=(1-P)\widehat{X_l v(X_l)}_l,\qquad
 z_l^1=(1-P)\widehat{X_l\bar u_{s(X_l)}}_l,\qquad
 d_{s,l}=\widehat{|X_l|{\bf1}_{s(X_l)=s}}_l.
```

The first two tests have zero means by evenness of v and the face rule; the last two have strictly positive means. Declare a cell good when the $`d_{s,l}`$ are at least half their respective means and $`|z_l^0|,|z_l^1|\le c_0`$, for a sufficiently small fixed constant. On good cells take

```math
 \begin{split}
  \delta&=C_0 |z_l^0|\le1,\\
  u_t&=(1-\delta)v(X_t)+\delta\bar u_{s(X_t)}
          +\operatorname{sign}(X_t)\sum_{i:s_i=s(X_t)}t_i e_i,\\
  \sum_i d_{s_i,l}t_i e_i&=-(1-\delta)z_l^0-\delta z_l^1 .
 \end{split}                                                        \tag{21}
```

The solution satisfies $`\max_i |t_i|\le C(|z_l^0|+\delta |z_l^1|)\le\rho\delta`$ by choosing $`C_0`$ large and then $`c_0`$ small. This keeps u on the prescribed face. On other cells just use v. The first coordinate is everywhere $`b_{s(X)}`$. This is an actual experiment: start with X and independent Brownian noise, form W using $`\lambda u\,dB`$ and the complementary matrix square root on the independent noise, proceeding cell by cell. The projections for the next choice are then taken under the law already constructed. Borel functions of the continuous adapted score are predictable, and a choice made at the left endpoint can be used on the interval open on the left.

By (13) the bad-cell probability at any given time is $`O_p(\lambda^p)`$ for every fixed p. Also $`\sup_t\|u_t-v(X_t)\|_4=O(\lambda)`$. On good cells the public projection in L is zero using the left endpoint tests; replacing all these tests by their current versions costs $`o(1)`$ in second norm as the mesh tends to zero, uniformly by §3. The coefficients used at the left endpoint are bounded and public thereafter. On bad cells use Hölder and the fourth moment bound on m. Consequently

```math
       \|(1-P)m\|\le C_j\lambda^j+o_{\rm mesh}(1)
                           \qquad\text{for every fixed }j.           \tag{22}
```

The mesh can tend to zero for each $`\lambda,T`$, before any other limits. Now (19)–(20) prove the upper bound of (5): the linear price term is $`O(\lambda^5)`$, and the square and $`\lambda^5\|m\|`$ cost $`O(\lambda^6)`$ after taking the mesh limit.

If $`z_+=z_-=0`$, take simply $`v(x)=\bar u_{s(x)}`$. Then $`Pm=0`$ identically, and all scalar components of all left endpoint tests satisfy (14). Thus the bad-cell contribution in (22) is bounded by $`Ce^{-c/\lambda^2}`$. There is no first-coordinate loss, proving (7).

### 6. Finite approximation and a test against constant representatives

Let $`H_j(x)`$ here denote normalized probabilists' Hermite polynomials, so $`H'_j=\sqrt j H_{j-1}`$. Project H of (4) onto degrees 1 through J. In $`K_w`$ the truncated expansion is

```math
        -\sum_{j=1}^J e^{-jw/2}\sqrt{j+1}
                 \left(\int H H_j\,d\gamma\right)H_{j+1}(x).
```

The squared norm of the omitted part in $`L^2(dw\,d\gamma)`$ is at most twice the squared $`L^2(\gamma)`$ tail of H, since $`(j+1)/j\le2`$. This tail in squared norm is $`O(J^{-1/2})`$. Indeed compare H and $`T_{1/J}H`$; each multiplier of degree above J differs from one by a fixed positive amount. For stationary OU the expected squared difference of the scores themselves is $`O(1/J)`$, while crossing either boundary over time $`1/J`$ costs $`O(J^{-1/2})`$. For the latter bound condition on the Gaussian difference of the two scores: their independent midpoint has bounded density, and a crossing puts it within half the absolute difference of a boundary. The compact part $`xg(x)`$ is bounded. Jensen gives the estimate.

Write $`\mathcal Q_J`$ for the truncated operator $`v\mapsto Q(v)`$. The corresponding minimum differs from $`C_4`$ by $`O(J^{-1/4})`$, uniformly in selectors in the comparison, by Cauchy. It equals

```math
        \sup_D\left[
          \int \min_{r\in U_{s(x)}} (\mathcal Q_J^*D)(x)\cdot r\,d\gamma
                          -\tfrac12\|D\|_{L^2(dw)}^2\right],           \tag{23}
```

where D runs over matrix combinations of $`e^{-jw/2}`$ for the **odd** degrees $`j\le J`$. Indeed the displayed value for any D is a lower bound by completing the square, and the minimizing kernel itself gives equality by the first variation. Only even functions of x occur in the adjoint because the original H is odd. The minimization in the integral is over a fixed finite list of vertices on each region, with polynomial coefficients in x. Thus (23) is finite dimensional. We make no complexity claim.

Here is a case where optimizing over functions in (4) matters. Take

```math
 U_-=\{(r,1):1\le r\le2\},\qquad U_+=\{(0,0)\},
```

and the convex hull of these two extremes at their b-values. Only the second coordinate remains after P. Write $`k_w=(\partial_x-x)T_w(xg)`$, $`q_w=2\varphi(1)T_w(xg)(1)>0`$. Among constant representatives on the two regions the best choice is $`r=1`$, since the squared kernel is $`q_w^2(1+r^2)`$. The first price coordinate in (10) at this choice is

```math
                        d_1(x)=\int_0^\infty q_w k_w(x)\,dw .
```

It is continuous at 1 by (9) and strictly negative there. To see the sign put $`a=e^{-w/2}`$, $`v=1-a^2`$ temporarily. In the normal integral for $`k_w(1)`$, pair y and $`-y`$, $`0<y<1`$. The sign of the paired contribution is that of

```math
                 ay\cosh(ay/v)-\sinh(ay/v)<0
```

because $`\operatorname{arctanh}(ay)<ay/v`$ by integrating $`1/(1-x^2)`$. The same holds at $`-1`$ by evenness. Increasing r by a small fixed amount just inside both boundaries therefore strictly improves the objective. This example refers to the minimization (4), not to a finite-code restriction.

### 7. A positive lower bound for separation through the origin

It can happen in case 3 that the deficit is nonzero. For example suppose a unit vector e satisfies

```math
        e\cdot U_-\subset[0,M],\qquad e\cdot U_+\subset[-M,-c_0]
                       \quad(c_0>0).                                \tag{24}
```

Changing the sign of e is allowed. Then

```math
                             \Delta\ge e^{-C/\lambda^2}.             \tag{25}
```

In one dimension take $`U_-=[1,2]`$, $`U_+=\{-1\}`$ for (7) and (25) simultaneously. The alternative geometry $`U_+=\{0\}`$, $`U_-=[1,2]`$ is treated with finer estimates in [*A positive feedback cost smaller than every power*](a-positive-feedback-cost-smaller-than-every-power.md); (24) is not needed there.

Here is the proof. On a short fixed interval $`[0,T]`$, take a large constant K and

```math
     Z_t=\exp((K/\lambda)e\cdot Y_t-K^2 t/(2\lambda^2)),
     \qquad \Pi_t f=E[Z_t f(X_t)] .
```

Allow dependence on the action inside $`\Pi_t`$. For fixed T and K the second moment of Z times any fixed polynomial in $`|X_t|`$ in absolute value is at most $`e^{C_{K,T}/\lambda^2}`$, increasing the constant for the polynomial, by the normal marginals, Jensen and Hölder. The same argument with the Brownian maximum suffices for localization. Put $`\mathcal L=(\partial_x^2-x\partial_x)/2`$. For smooth bounded f with bounded derivatives, Itô gives

```math
       \Pi_t f-\gamma f
            =\int_0^t \Pi_s[\mathcal L f+K(e\cdot u)(f'-xf)]\,ds .
                                                                    \tag{26}
```

In particular $`\sup_{t\le T}|\Pi_t1-1|\le e^{C_{K,T}/\lambda^2}\sqrt{D_T}`$, by replacing $`uX`$ by its public projection. In (26) replacing u by $`u^\#`$ from §4 costs at most $`e^{C_{K,T,f}/\lambda^2} D_b^{1/4}`$ by Cauchy and (15).

Choose a smooth function $`\psi`$ of compact support in $`(0,R)`$, with values in $`[0,1]`$, nondecreasing through 1 and nonincreasing thereafter, identically one near 1. Choose R and the plateau long enough that $`\varphi(1)\int\psi>1`$. Put
$`f_0=e^{(x^2-1)/2}\psi`$.
Then $`\gamma f_0>1`$, while $`f_0\le1`$ on $`[-1,1]`$ and
$`(e\cdot u^\#)(f_0'-xf_0)\ge0`$ everywhere. If $`D_T<e^{-C'/\lambda^2}`$ with sufficiently large $`C'`$ after all fixed choices, the preceding error terms are $`o(1)`$. Hence on a sufficiently short interval, fixed independently of K by the bound on $`\mathcal L f_0`$, one has $`\Pi_t f_0\ge1+c_1`$ for some $`c_1>0`$. Since $`\Pi_t1=1+o(1)`$, a fixed amount of weighted mass must be strictly to the right of 1: there is a compact interval $`I\subset(1,\infty)`$ with $`\Pi_t{\bf1}_I\ge c_2>0`$ throughout. Indeed take I containing the set where $`f_0\ge 1+c_1/2`$.

Now choose a smooth nonnegative function $`f_1`$ of compact support in the positive half-line, equal to x from $`1/2`$ through the end of I, obtained by multiplying x on the positive half-line by a cutoff increasing to one by $`1/2`$ and decreasing from one only after I. Thus
$`(e\cdot u^\#)(f_1'-xf_1)\ge0`$
everywhere and is bounded below by a positive constant on I. Both generators are bounded. Applying (26) to $`f_1`$ contradicts $`\Pi_T f_1\le\|f_1\|_\infty(1+o(1))`$ for K sufficiently large. This proves (25) on a fixed horizon, hence for (3).
