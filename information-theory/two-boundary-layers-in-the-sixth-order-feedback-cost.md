# Two boundary layers in the sixth-order feedback cost
## Equal nonzero projections, arbitrary polytopes, and a sign change

*Research draft. The channel application uses the coding theorem cited below; no external review or priority claim.*

> **导读**　两档输入各自能够调节的输出方向，合在一起构成一个空间。把它们投掉以后，假如两档都投到同一个非零点，但原来并不相交，四次损失只看这两个集合的距离。下一项还要看什么？
>
> 这里给出一般有限多面体的六次公式。它由两个符号相反的量组成。要抵消可调方向上的一阶泄漏，最便宜的办法是利用得分阈值旁宽约 $`\lambda`$ 的一层，费用为正。原来并未达到两端的其他输入，却能在宽约 $`\lambda^3`$ 的更薄一层里创造收益。保持两端完全不变，只改中间一个输入，就可以使六次系数从正变到负。
>
> 这里的阶数是把信道固定、先取完码长极限后，考察对数项系数随信道参数的变化。不是把码长展开到六项。

### 1. The experiment and the two prices

Use the notation of [D, *Which output directions determine the fourth-order feedback cost?*](which-output-directions-determine-the-fourth-order-feedback-cost.md). Here are the definitions needed for the result. Take a fixed compact polytope $`\mathcal B`$ of pairs $`(b,u)\in\mathbb R\times\mathbb R^r`$, with distinct b-extremes $`b_-<b_+`$, and put

```math
 \begin{split}
 U_s&=\{u:(b_s,u)\in\mathcal B\},\qquad s\in\{-,+\},\\
 L&=\operatorname{span}\big[(U_--U_-)\cup(U_+-U_+)\big],
                   \qquad P=\operatorname{proj}_{L^\perp}.
 \end{split}
```

Assume throughout

```math
                 P U_-=P U_+=\{z\},\qquad z\ne0,\qquad U_-\cap U_+=\varnothing .
                                                                        \tag{1}
```

For small real $`\lambda`$, allow any predictable $`(b_t,u_t)\in\mathcal B`$ in a common filtration with

```math
 \begin{split}
   dX&=-X\,dt/2+dB,\qquad X_0\sim\gamma,\\
   dY&=dW-\lambda Xu\,dt,\qquad Y_0=0,\qquad d[W,B]=\lambda u\,dt .
 \end{split}
```

Here B is scalar Brownian motion, W standard r-dimensional Brownian motion, and $`\gamma,\varphi`$ are standard normal law and density. Only Y is public. A hat at t means conditional expectation given its history through t. Write

```math
 \begin{split}
  s(x)&=-\text{ if }|x|<1,\quad s(x)=+\text{ otherwise},\qquad
      \epsilon_-=1,\quad\epsilon_+=-1,\quad c=\varphi(1),\\
  \langle a\rangle&=\frac1T\int_0^T E a_t\,dt,\qquad
        \|a\|^2=\langle |a|^2\rangle,\qquad m=\widehat{Xu},\\
  D_b&=\langle |1-X^2|\,|b-b_{s(X)}|\rangle,\qquad
  D_T=D_b+\tfrac12\lambda^2\|m\|^2,\qquad
  \Delta(\lambda)=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                          \tag{2}
```

The limit is the supremum, by cutting and forgetting the earlier public record as in [D, §1]. Reflection of Y gives evenness, so we take $`\lambda>0`$ below.

Choose closest representatives $`v_s\in U_s`$; put

```math
 \begin{split}
    v_--v_+&=d e,\qquad d=\operatorname{dist}(U_-,U_+)>0,
          \qquad |e|=1,\qquad \kappa=2cd,\\
   V_s&=\{u\in U_s:\ e\cdot(u-v_s)=0\},\\
   A&=\operatorname{span}\big[(V_--V_-)\cup(V_+-V_+)\big],\\
   E&=L\ominus A,\qquad \Pi=\operatorname{proj}_E,\qquad p_s=\Pi v_s .
 \end{split}                                                         \tag{3}
```

The difference of closest points is unique by strict convexity. It lies in L. By optimality $`\epsilon_s e\cdot(u-v_s)\ge0`$ for $`u\in U_s`$. Thus $`V_s`$ is the exposed part of that face, $`e\in E`$, and $`\Pi V_s=\{p_s\}`$. All these objects, including $`p_s`$, are independent of the chosen closest pair.

List the vertices as $`(b_j,u_j)`$. For vertices on the designated face put

```math
   a_{sj}=\Pi(u_j-v_s),\qquad l_{sj}=\epsilon_s e\cdot(u_j-v_s),
                    \qquad j\in I_s=\{j:b_j=b_s\}.
```

The two quantities vanish together; write $`I_s^*=\{j\in I_s:l_{sj}>0\}`$.
Define the convex function on E and its conjugate by

```math
 \begin{split}
    H(y)&=c\sum_{s,\tau}\int_0^\infty
           \max\big(\{0\}\cup\{\tau y\cdot a_{sj}-2t l_{sj}:j\in I_s^*\}\big)\,dt,\\
    \Psi(q)&=\sup_{y\in E}\{y\cdot q-H(y)\}.
 \end{split}                                                         \tag{4}
```

Here and below $`\tau\in\{-1,1\}`$ denotes the sign of the score, distinct from the region s. In (4), H is even, homogeneous of degree two and comparable to squared norm: the vectors in the integrals span E by (3) and the definition of L. Thus $`\Psi`$ has the same properties.

For vertices **off** the designated face put

```math
   k_{sj}=|b_j-b_s|>0,\qquad g_j=z\cdot(u_j-z),\qquad
   H_0=c\sum_{s,\tau}\int_0^\infty
       \max\big(\{0\}\cup\{-\tau g_j-2t k_{sj}: j\notin I_s\}\big)\,dt .
                                                                        \tag{5}
```

Opposite extreme vertices have $`g_j=0`$; only intermediate b's can give a positive term.

Finally, with N standard normal write

```math
 \begin{split}
 T_w f(x)&=E f(e^{-w/2}x+\sqrt{1-e^{-w}}N),\qquad F(x)=xp_{s(x)},\\
 Z&\sim\mathcal N\left(0,\ \kappa^2\int_0^\infty
                       (T_w F)(1)(T_w F)(1)^\top\,dw\right).
 \end{split}                                                         \tag{6}
```

Z lives on at most two dimensions regardless of the number of actions and outputs.

**Theorem 1.** Under (1) the deficit in (2) satisfies

```math
 \boxed{\displaystyle
   \Delta(\lambda)=\tfrac12|z|^2\kappa^2\lambda^4+
          \left(|z|^2\kappa\, E\Psi(Z)-\kappa^2 H_0\right)\lambda^6
                                      +o(\lambda^6).}                 \tag{7}
```

The first contribution to the sixth coefficient is strictly positive. The second is strictly negative exactly when some vertex has $`z\cdot u_j\ne |z|^2`$.

Indeed, $`(T_w F)(1)`$ is not identically zero: divided by $`e^{-w/2}`$ it is

```math
            p_++de\,e^{w/2}T_w(x{\bf1}_{|x|<1})(1).
```

The scalar tends to $`1/2`$ at zero and to $`\int_{-1}^1 x^2\,d\gamma(x)<1/2`$ at infinity, by the shifted Gaussian integral. The claim for $`H_0`$ follows from the two signs. The formula covers degenerate closest pairs, including when **no** pair lies in the relative interiors of the two exposed parts. A construction and a channel example with either sign are in §§5–7.

### 2. The geometry of the first strip

The conjugate in (4) has the following elementary interpretation. For each $`s,\tau`$ choose measurable $`w_{s\tau j}(t)\ge0`$, $`j\in I_s^*`$, with sum at most one for each $`t\ge0`$. Their displacement and cost are

```math
 \mathcal Q(w)=c\sum_{s,\tau,j}\int_0^\infty\tau a_{sj} w_{s\tau j}(t)\,dt,
       \qquad
 \mathcal P(w)=2c\sum_{s,\tau,j}\int_0^\infty t l_{sj} w_{s\tau j}(t)\,dt .
```

Then

```math
             \Psi(q)=\min_{\mathcal Q(w)=q}\mathcal P(w),             \tag{8}
```

and one may take w supported on $`t\le C|q|`$ with a fixed C. To see this, choose a basis from the $`a_{sj}`$; allocating the required lengths with the corresponding signs on disjoint intervals gives finite cost $`O(|q|^2)`$. A minimizing sequence has uniformly small tail mass beyond any sufficiently large t, by the bounded cost and positive minimum of the $`l_{sj}`$ used. Weak star compactness on bounded intervals and a diagonal limit give attainment. The value is a finite convex function. Its conjugate is (4), by taking a maximizing vertex or zero at each t, which uses only $`t\le C|y|`$. Biconjugation gives (8). A maximizing y for the dual in (4) has $`|y|\le C|q|`$, by coercivity. Equality in the integral constraint on value forces any optimal w to use only maximizers, proving the support assertion. In particular $`\Psi`$ is Lipschitz on any radius K ball with constant $`O(K)`$.

For use in the proof write, for $`s=s(X)`$,

```math
   (b,u)=\sum_j\alpha_j(b_j,u_j),\qquad
   B_*=\left\langle |1-X^2|\sum_{j\in I_s}\alpha_j l_{sj}\right\rangle,
               \qquad a=z\cdot(u-z).
```

Take nonnegative weights summing to one, predictably, for example by the first containing simplex in a fixed finite list. We omit time subscripts in integrands. The symbol $`B_*`$ denotes a scalar cost, not the driving Brownian motion. Since b is compared with an extreme, $`D_b`$ charges
$`|1-X^2|\sum_{j\notin I_s}\alpha_j k_{sj}`$ exactly. In particular

```math
 \left\langle(1+X^2)\sum_{j\notin I_s}\alpha_j\right\rangle
       \le C\sqrt{D_b},\quad
 \left\langle(1+X^2)\sum_{j\in I_s^*}\alpha_j\right\rangle
       \le C\sqrt{B_*}.                                               \tag{9}
```

Split at distance $`\sqrt{D_b}`$ or $`\sqrt{B_*}`$ from the two boundaries and use the normal marginal. A zero cost forces the corresponding weights to vanish almost everywhere.

### 3. Projecting the score

Let $`dV=dY+\lambda m\,dt`$ be the public innovation, standard Brownian motion in the public filtration. Use $`\|\cdot\|_p`$ for ordinary probability norms at one time, as opposed to the averaged norm (2). We use [D, (9), (12), (13)]. In detail, put $`f_w=T_w(f-\gamma f)`$, $`K_w^f=f'_w-x f_w`$. For any fixed test of polynomial growth, componentwise,

```math
 \begin{split}
  \widehat{f(X_t)}_t-\gamma f
    &=\lambda\int_0^t
       \left(\widehat{K_w^f(X_l)u_l^\top}_l
                          +\widehat{f_w(X_l)}_l m_l^\top\right)dV_l,
                          \qquad w=t-l,\\
  \|\widehat{f(X_t)}_t-\gamma f\|_p
     &\le C_p\lambda\|f\|_{L^{2p}(\gamma)}\qquad(2\le p<\infty).
 \end{split}                                                          \tag{10}
```

All estimates will be uniform over admissible experiments unless further restricted. The constants here do not depend on f, and the projections of any fixed such f are continuous in second norm in time, uniformly over experiments and horizons. For F, x and their scalar combinations,

```math
  \|K_w^f\|_{L^4(\gamma)}\le C e^{-w/2}(1+w^{-3/8}),\qquad
  |f_w(x)|\le C e^{-w/2}(1+|x|).
```

In particular the first bound is square integrable in w. Use [D, (9)] or differentiate the two truncated Gaussian integrals.

We need a sharper second norm for rare strips. If $`|f|\le1`$, then

```math
   \|\widehat{f(X_t)}_t-\gamma f\|_2
             \le C\lambda\|f\|_{L^2(\gamma)}+C_j\lambda^j
                                         \quad(j\text{ fixed}).       \tag{11}
```

Indeed $`\int_0^\infty(\|f_w\|_2^2+\|f'_w\|_2^2)\,dw\le 2\|f\|_2^2`$ in Gaussian norms by the Hermite expansion, and $`\|x f_w\|_2^2\le C(\|f'_w\|_2^2+\|f_w\|_2^2)`$ by integration by parts. These handle the first integrand of (10). For the second, on $`\widehat{X_l^2}\le2`$ use bounded m and the same estimates. The complement has probability $`O_j(\lambda^j)`$ for every j by (10). There use Hölder with the uniformly bounded fixed moments of m and
$`\|f_w\|_{L^4(\gamma)}\le C e^{-w/2}\|f\|_{L^4(\gamma)}`$
as in [D, §3]. Squaring and integrating proves (11). For an indicator of a strip of normal mass $`\delta`$, we thus have the bound
$`C(\delta+\lambda\sqrt\delta)+C_j\lambda^j`$
on the second norm of its uncentered projection.

**An identity with all square terms.** Define

```math
     J=\hat X/\lambda,\qquad
     A_t'=\widehat{(1-X_t^2)u_t}_t,\qquad
     m_L=(1-P)m,\qquad q_*=\kappa e,\qquad C_4=|z|^2\kappa^2/2 .
```

The prime in $`A_t'`$ is a label. From (10), with $`V^e=e\cdot V`$,

```math
 \begin{split}
    J_t&=\int_0^t e^{-(t-l)/2}(A_l'+\hat X_l m_l)\cdot dV_l,\\
    R_t&=\kappa\int_0^t e^{-(t-l)/2}\,dV_l^e,\qquad
    Z_t=\kappa\int_0^t (T_{t-l}F)(1)\,dV_l^e .
 \end{split}                                                         \tag{12}
```

In particular $`\sup_t\|J_t\|_p\le C_p`$ by (10), and
$`\|J-R\|\le\|A'+\hat X m-q_*\|`$ by isometry. Integrating that isometry also gives
$`\|J\|^2=\|A'+\hat X m\|^2-E J_T^2/T`$.
Expand $`Pm=z\hat X+\widehat{X(Pu-z)}`$, then expand the square in the last identity about $`q_*`$. Since
$`\gamma[(1-X^2)v_{s(X)}]=\kappa e`$,
this gives

```math
 \begin{split}
 D_T-C_4\lambda^4
   ={}&D_b+\lambda^3\langle J X a\rangle
               +\lambda^4|z|^2\kappa B_*\\
      &+\tfrac12\lambda^2\big(\|m_L\|^2+\|\widehat{X(Pu-z)}\|^2\big)
             +\tfrac12\lambda^4|z|^2\|A'+\hat X m-q_*\|^2\\
      &+O(\lambda^4 D_b+\lambda^5\|m_L\|+\lambda^4/T).
 \end{split}                                                         \tag{13}
```

Here the linear term from the off-face part of $`A'`$ costs $`O(D_b)`$ before multiplication, since the gaps $`k_{sj}`$ are positive. The cross term of $`q_*`$ with $`\hat X m`$ involves only $`m_L`$. The ability to keep the last square, not just the first variation of the fourth coefficient, will matter below.

For the lower bound take $`T\ge\lambda^{-4}`$ and restrict to policies with
$`D_T\le C_4\lambda^4+C'\lambda^6`$
for some sufficiently large fixed $`C'`$. Policies above this level need not be considered for that bound. Then, with $`\xi=1/16`$, we first have

```math
 \begin{split}
    D_b&=O(\lambda^{6-\xi}),\qquad B_*=O(\lambda^{2-\xi}),\\
    \|m_L\|&=O(\lambda^{2-\xi/2}),\qquad
           \|J-R\|\le\|A'+\hat X m-q_*\|=O(\lambda^{1-\xi/2}).
 \end{split}                                                         \tag{14}
```

Indeed $`D_b/2+\lambda^3\langle J X a\rangle\ge-C\lambda^{6-\xi}`$. To see this, discard $`|J|>\lambda^{-\xi/2}`$ at arbitrarily small power cost by the fixed moment bounds. The negative part pointwise can only occur within $`C\lambda^{3-\xi/2}`$ of either boundary and is then $`O(\lambda^{3-\xi/2})`$; use the normal marginal. Apply (13), absorbing $`C\lambda^5\|m_L\|`$ at cost $`O(\lambda^8)`$.

### 4. Two different lower bounds

**The thinner strip.** For $`\alpha>0`$ fixed put

```math
   L_\alpha(x,h)=
     \max\big(\{0\}\cup
         \{-\lambda^3 h x g_j-\alpha |1-x^2| k_{sj}:j\notin I_s\}\big),
                   \qquad s=s(x).
```

Then under the last bound of (14),

```math
   \alpha D_b+\lambda^3\langle J X a\rangle
       \ \ge\ -\langle L_\alpha(X,J)\rangle
       \ =\ -\lambda^6\kappa^2 H_0/\alpha+o(\lambda^6).              \tag{15}
```

The inequality is pointwise before averaging. We detail the replacement in the equality because a generic weak convergence assertion would give insufficient accuracy on this strip.

In the full filtration write

```math
 dW^\circ=\frac{d(e\cdot W)-\lambda(e\cdot u)\,dB}
                         {\sqrt{1-\lambda^2(e\cdot u)^2}},\qquad
 R^\circ_t=\kappa\int_0^t e^{-(t-l)/2}\,dW^\circ_l .
```

The pair $`(B,W^\circ)`$ is standard Brownian by its bracket, hence $`R^\circ_t`$ is independent of $`X_t`$. For every fixed $`p\ge2`$, $`\|R_t-R^\circ_t\|_p\le C_p\lambda`$ uniformly. Use (12), the Brownian difference with bracket rate $`O(\lambda^2)`$, and the drift $`\lambda(m-uX)`$ with bounded normalized fixed moments.

Clip all arguments J, R and $`R^\circ`$ at height $`\lambda^{-1/8}`$, at arbitrarily small power cost. Then $`L_\alpha`$ is supported on a fixed pair of strips

```math
                    \big||x|-1\big|\le C\lambda^{23/8}.             \tag{16}
```

In h it has Lipschitz bound $`C\lambda^3`$ on them. To replace J by R, multiply this bound by $`\|J-R\|`$ and the second norm of the **public projection** of (16), since both tests are public. By (11) the latter norm is
$`O(\lambda^{23/8}+\lambda^{39/16})`$.
The total error is $`o(\lambda^6)`$. To replace R by $`R^\circ`$, use the ordinary eighth norm of the difference and the strip probability to power $`7/8`$, again sufficient. Clipping is nonexpanding throughout.

With $`R^\circ_t=h`$ fixed, use $`x=\tau(1-\epsilon_s\lambda^3 |h| t'/\alpha)`$ in the two strips. Normal density tends to c, and after scaling the integral of $`L_\alpha`$ against it is
$`\lambda^6 h^2 (H_0+o(1))/\alpha`$,
uniformly for $`|h|\le\lambda^{-1/8}`$. Indeed the new positive integration variables $`t'`$ stay bounded, and the sign of h just interchanges the signs in (5). Include zero by continuity. The mean square of $`R^\circ`$ averaged over the horizon is $`\kappa^2+O(1/T)`$. This proves (15). It also shows that using the maximizing rule with clipped R rather than J, and then evaluating the true charge with J, attains the same asymptotic for $`\alpha=1`$ whenever the last bound of (14) holds. The error for a selected vertex is bounded by the very same strip estimate.

**The wider strip.** We show

```math
                    B_*/\lambda^2\ \ge\ E\Psi(Z)-o(1).              \tag{17}
```

On the leading scale one is not allowed to assume the control approaches one given closest pair. Instead take the scalar public Brownian motion $`V^e`$. Let $`y_t`$ take values in a fixed finite set in E and be measurable given this scalar process up to t. We have

```math
                \lambda^{-1}\langle y\cdot\widehat{F(X)}\rangle
                              =\langle y\cdot Z_t\rangle+o(1).      \tag{18}
```

Indeed stochastic integrals on the orthogonal innovation coordinates in (10) have conditional mean zero given the scalar process. This follows for simple predictable integrands by independence of Brownian increments from the public past and independence of the innovation coordinates, then by isometry. In the remaining integrand replace $`e\cdot u`$ by $`e\cdot v_s`$. Its difference tends to zero in averaged fourth norm by (9), (14) and boundedness, because all exposed points have the same e-coordinate on that face. The resulting error in the integral after division by $`\lambda`$ tends to zero in averaged second norm: square, integrate in the lag w using $`\int_0^\infty\|K_w^F\|_{L^4(\gamma)}^2dw<\infty`$, and average over the earlier time. Replacing the remaining projected product by its Gaussian mean costs $`O(\lambda)`$ in the same norm, by (10) with $`p=2`$; the term containing m costs $`O(\lambda)`$ by fourth moments and (10) on $`F_w`$. Integration by parts gives

```math
       \int K_w^F(x)\, e\cdot v_{s(x)}\,d\gamma(x)
                                 =\kappa (T_w F)(1),
```

which proves (18).

Write $`d_t'=\sum_{j\in I_s}\alpha_j a_{sj}`$. Pairing $`\Pi m`$ with y and using (9), (14) on the off-face terms shows

```math
                 \lambda^{-1}\langle X y\cdot d'\rangle
                               =-\langle y\cdot Z_t\rangle+o(1).
```

Subtract this displacement from the cost before averaging. Pointwise the possible savings are bounded by

```math
   L_*(x,y)=\max\big(\{0\}\cup
     \{\lambda x y\cdot a_{sj}-|1-x^2| l_{sj}: j\in I_s^*\}\big).
```

For our finite set of y's this is $`O(\lambda)`$ supported on fixed strips of width $`O(\lambda)`$. Its integral at fixed y is $`\lambda^2(H(y)+o(1))`$, by $`x=\tau(1-\epsilon_s\lambda t')`$. Its public conditional mean differs from this integral by $`o(\lambda^2)`$ in first norm by (11). This works simultaneously for the finite set, hence

```math
          B_*/\lambda^2\ge\langle -y\cdot Z_t-H(y)\rangle-o(1).
```

Maximize within that set at each t, a test using only $`V^e`$. The resulting maximum of affine functions has expectation converging as $`t\to\infty`$ to the one for Z by (6), (12). Take the horizon average, then exhaust a countable dense set containing zero. Monotone convergence and evenness in (4) prove (17).

In (13) the remainder is $`o(\lambda^6)`$ by (14). Dropping the two nonnegative squares and applying (15), (17) gives the lower bound of (7).

### 5. Realizing the prescribed displacement

We give a construction for the matching upper bound. The parameters in order are a large $`K>1`$, a small $`0<\varepsilon<1`$, then small $`\lambda>0`$. For each $`\lambda,T`$ we may take the time mesh arbitrarily fine. We require $`T\ge\lambda^{-4}`$. All estimates denoted by small o as $`\lambda\downarrow0`$ in this construction may depend on K and $`\varepsilon`$.

Begin with $`b=b_s,\ u=v_s,\ s=s(X_t)`$. All changes will be within

```math
                           \big||X_t|-1\big|\le C\lambda^{7/8}.        \tag{19}
```

Here and below disjoint strips may touch at endpoints; choose either convention. We give two useful facts holding for **any** such controls. With $`v(x)=v_{s(x)}`$ and $`f(x)=x\Pi v(x)=F(x)`$,

```math
 \begin{split}
   \sup_t\|\lambda^{-1}\widehat{f(X_t)}_t-Z_t\|_2&=o(1),\\
   \sup_t\|A_t'-q_*\|_2&=o(\lambda).
 \end{split}                                                         \tag{20}
```

The first is now an approximation in the entire public filtration. Apply (10) as in (18), replacing **all** of u by $`v(X)`$, at cost $`o(1)`$ after division by $`\lambda`$ since
$`\sup_t\|u_t-v(X_t)\|_4=o(1)`$ by (19). The mean integral is the rank-one matrix $`\kappa (T_w F)(1)e^\top`$. For the second assertion, replacing u by $`v(X)`$ directly in the definition of $`A'`$ costs $`O(\lambda^{21/16})`$ in second norm, by the factor $`1-X^2`$ on (19). For the fixed even test $`f^*(x)=(1-x^2)v(x)`$ in (10), $`K_w^{f^*}`$ is odd, hence its mean product with v vanishes. The same integral estimate gives $`o(\lambda)`$ for the projection deviation. Indeed $`f^*`$ is continuous with piecewise linear derivative of at most linear growth; $`K_w^{f^*}`$ has fourth norm $`O(e^{-w/2})`$ by differentiating the Gaussian integral and comparing with a stationary normal at large w. Also $`\|(f^*)_w\|_{L^8(\gamma)}=O(e^{-w/2})`$, which suffices for the term containing m.

Use a deterministic time mesh and make all **public** choices at the left endpoint l of each cell, keeping the current X for scoring the action. The innovation, R, $`Z_t`$ and conditional means at l are computed under the already constructed law up to l. This gives an actual experiment: proceed one cell at a time using X and independent additional Brownian noise, forming W from $`\lambda u\,dB`$ and the complementary matrix square root acting on the additional noise. Borel functions of the score are predictable; decisions at l can be used on the interval open at l. For fixed parameters a finite list of deterministic tests of the score with bounded coefficients chosen at l can have its public projections evaluated at l instead of the running time, at cost $`o_{\rm mesh}(1)`$ in second norm uniformly by (10) and its continuity statement. This use of a mesh does not require solving for the law of a continuously updated policy.

**Main correction on the wider strip.** Choose a finite $`\varepsilon`$-net of the radius K ball of E with centers in the ball. When $`|Z_l|\le K`$, take a net point q within $`\varepsilon`$ of $`-Z_l`$. Otherwise take $`q=0`$. For each such point take the controls of (8), supported on $`0\le t'\le H_1=C_1 K`$ with $`C_1`$ fixed. At
$`x=\tau(1-\epsilon_s\lambda t')`$
use the convex combination with weights $`w_{s\tau j}(t')`$ on $`u_j`$ and remaining weight on $`v_s`$, always on the face. Use $`v_s`$ elsewhere. Call the resulting action vector as function of x $`v^q(x)`$, and take $`v^0=v`$. If using mixtures of exposed points the decomposition into vertex weights can be chosen on the exposed face.

By change of variables,

```math
 \begin{split}
      \int x\Pi(v^q(x)-v(x))\,d\gamma(x)&=\lambda q+O_K(\lambda^2),\\
  \int (1-x^2)e\cdot(v^q(x)-v(x))\,d\gamma(x)
                             &=\lambda^2\Psi(q)+O_K(\lambda^3).
 \end{split}                                                         \tag{21}
```

For the first line the conditional deviation is $`o(\lambda)`$ in second norm by (11), and for the second $`o(\lambda^2)`$, since the integrand gains another factor $`\lambda`$. This remains true when picking from the finite list. Thus the contribution to $`B_*`$, divided by $`\lambda^2`$, is bounded above in the mesh limit by

```math
                        E\Psi(Z)+C K\varepsilon+o(1),               \tag{22}
```

using the Lipschitz bound in §2, nonnegativity beyond the ball, and (12). Here and in what follows the horizon averages of expectations of continuous functions of $`Z_l`$ with at most polynomial growth tend to those for Z in the stated limits. This follows from normality and convergence of the covariance.

We must still enforce the movable mean to much better accuracy than $`\varepsilon\lambda`$. Put

```math
        h_l=(1-P)\widehat{X_l v^q(X_l)}_l .
```

Projection of the chosen function is interpreted by choosing among the finite list after evaluating the projections. Uniformly in l,

```math
 \begin{split}
     \|h_l\|_p&\le C_{p,K}\lambda\qquad(p\text{ fixed},\ p\ge2),\\
     \lambda^{-1}\|\Pi h_l\|_2
               &\le \varepsilon+C_2 e^{-c_2 K^2}+o(1) .             \tag{23}
 \end{split}
```

The first line follows from (10) on the centered odd test $`xv(x)`$ and on a single indicator of the whole main strip, whose mass is $`O_K(\lambda)`$. The second follows from (20)–(21), the net error and the Gaussian tail of $`Z_l`$. Constants $`C_2,c_2`$ are independent of K.

### 6. The reserve and the thinner strip

Choose a basis of E from $`a_{sj}`$, and a basis of A from $`u_j-v_s`$ on the exposed parts $`j\in I_s\setminus I_s^*`$. Their **full** displacements $`d_i=u_{j_i}-v_{s_i}`$ together form a basis of L. In

```math
                        -h_l=\sum_i b_{i,l}'d_i
```

all coefficients have modulus at most $`C|h_l|`$; those from the E basis have modulus at most $`C|\Pi h_l|`$ by projection. The former bound, not the latter, suffices for A.

For each sign region s and score sign $`\tau`$, prepare reserve strips with

```math
 x=\tau(1-\epsilon_s t'),\qquad
        H_1\lambda<t'\le H_1\lambda+w,\qquad
     w\in\{\lambda,2\lambda,4\lambda,\ldots\}
```

ending at the first width at least $`\lambda^{7/8}`$. At l call a width good if on all four strips at that width the projected $`|X_l|`$-mass is at least $`c_3 w`$, for fixed $`0<c_3<c/2`$. Each such mass has normal mean at least $`cw/2`$ for small $`\lambda`$. At widths $`w\ge\lambda`$, the second-norm bound (11) shows that the probability that **any** width fails is $`O(\lambda)`$ by summing the geometric series $`C\lambda^2/w`$. At the last width the failure probability is $`O_j(\lambda^j)`$ for every fixed j, using (10) with arbitrarily large fixed p on the bounded tests. This distinction allows the use of narrow strips without needing high relative precision on every one.

For a nonzero coefficient use region $`s_i`$, sign $`\tau=\operatorname{sign}(b_{i,l}')`$ and the first width at least $`C_4'|b_{i,l}'|`$, with $`C_4'`$ a sufficiently large fixed constant. If any width is bad, instead use the last width for all. If even the last width fails or is insufficient for some coefficient, skip all reserve corrections for this cell. The probability of skipping is smaller than every fixed power by (23) and the last-width estimate. Otherwise allocate the fraction

```math
              |b_{i,l}'|\,/\,\widehat{|X_l|{\bf1}_{\text{strip }i}}_l
```

to its vertex throughout the indicated strip. Each fraction is at most $`1/\dim L`$, so overlaps cause no difficulty. These displacements correct the entire L-projection exactly at the left endpoint, not just the E part.

The contribution to $`B_*`$ from the A basis is zero. For the other coefficients the conditional cost evaluated at l is bounded for each i by

```math
  C\big(H_1\lambda+\lambda+|b_{i,l}'|\big)|b_{i,l}'|
             +C\lambda^{7/8}|b_{i,l}'|{\bf1}_{\text{some width bad}} .
```

Indeed the absolute boundary price is at most a constant times the distance to the closer boundary, and $`|X|`$ is bounded below there. The second term has expectation $`O_K(\lambda^{7/8+1+1/2})=o(\lambda^2)`$ by (23). With $`a_K=\varepsilon+C_2 e^{-c_2 K^2}`$, the first terms sum in expectation to at most $`C\lambda^2[(1+K)a_K+a_K^2+o(1)]`$ by the second line of (23). This estimate uses the full basis only to achieve the correction; the charge uses just the E coordinates. All public choices so far involve finite lists of deterministic score functions, so evaluating at the running time adds only a mesh error. The L-projection after the reserve has averaged norm smaller than every fixed power up to a mesh error, by the skip probability and fixed moments.

**Last override.** On each cell, use the vertex earning the strictly positive maximum of $`L_1(X_t,R_l)`$ in §4 whenever it is positive, with $`R_l`$ clipped at $`\lambda^{-1/8}`$ and fixed tie breaking. Otherwise retain the action. This override is inside (16). It may remove primary allocations, but only decreases their charge to $`B_*`$, since the new vertex is off face. It changes the projected vector mean by at most a constant times the projection of the indicator of (16), in norm $`o(\lambda^2)`$ by (11). We therefore have, up to vanishing mesh errors,

```math
 \begin{split}
    \|m_L\|+\|\widehat{X(Pu-z)}\| &=o(\lambda^2),\\
    B_*/\lambda^2&\le E\Psi(Z)+C\big[(1+K)a_K+a_K^2\big]+o(1).
 \end{split}                                                         \tag{24}
```

The second line includes (22). All actions stay within (19) in the sense of equality to the baseline outside the strip. By (20) and the first line of (24), $`\|A'+\hat X m-q_*\|=o(\lambda)`$: indeed $`\|m\|=O(\lambda)`$, and interpolation with uniformly bounded higher moments gives $`\langle |m|^4\rangle=o(1)`$, while $`\langle |\hat X|^4\rangle=O(\lambda^4)`$.

Now (15) attains equality to the stated accuracy by its last assertion. Using $`R_l`$ there rather than the current R costs a vanishing mesh error: the value is Lipschitz before choosing the maximizer with constant $`C\lambda^3|X|`$, and evaluating an optimal vertex at the other argument incurs at most twice this bound times the argument change. Use (12) for mean-square continuity. This argument does not require continuity of a maximizing index. The override itself has $`D_b=O(\lambda^{23/4})`$ by (16). Thus in (13) both extra square terms and the error are $`o(\lambda^6)`$ after making the mesh sufficiently fine. Take the horizon limit, then $`\lambda\downarrow0`$, then $`\varepsilon\downarrow0`$ and $`K\to\infty`$. Equations (15) and (24) give the upper bound and complete the proof.

### 7. An intermediate input changes the sign

Take the convex hull of

```math
   (b_-,(0,1)),\quad (b_+,(1,1)),\quad (b_+,(2,1)),\quad
            ((b_-+b_+)/2,(0,1+a)),\qquad G=b_+-b_->0 .                \tag{25}
```

L and E are the horizontal axis, $`z=(0,1),\ e=(-1,0)`$, $`d=1,\ \kappa=2c`$. Only the outer region has a vertex with positive $`l_{sj}`$. Formula (8) fills one initial interval with the required sign and gives $`\Psi(q)=q^2/c`$ in the horizontal coordinate. In (5) only the last vertex can pay, and $`H_0=ca^2/G`$ from the two regions. Set

```math
          I=\int_0^\infty [(T_w f_o)(1)]^2\,dw,\qquad
                          f_o(x)=x{\bf1}_{|x|\ge1}.
```

It is positive and finite by the Gaussian formula. The first two terms are

```math
           \Delta(\lambda)=2c^2\lambda^4+
                  4c^2(2I-ca^2/G)\lambda^6+o(\lambda^6).            \tag{26}
```

Thus the sign may be positive, zero or negative, with the same extreme faces. It is the ability to leave the common projected hyperplane at a nonextreme b, not merely the presence of a third b-value, that produces a saving. Compare [*A middle input can change the sixth-order price of feedback*](a-middle-input-can-change-the-sixth-order-price-of-feedback.md) for singletons at both extremes, not covered by (1).

**Coding interpretation.** Use the coding input [D, §1], namely [*The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1, in the common-positive-variance setting. We explain why (25) can be used without additional restrictions from channel geometry. The construction in [*A fifth-order cusp in the logarithmic feedback gain*](a-fifth-order-cusp-in-the-logarithmic-feedback-gain.md), §7, works with four types here. For clarity start with $`p_*=(4,3,2,1)/10`$ and take C and V the mean and variance of $`\log(4p_i)`$ at $`p_*`$ under that probability law. On four-point laws p near this one put $`U_i=(\log(4p_i)-C)/\sqrt V`$; set $`b_-=\sqrt V E_{p_*}U^3/6`$ and take G positive and sufficiently small.

For each pair $`(b,u)`$ listed in (25) and each of three equiprobable output tags j, solve locally for p with

```math
       E_p U=\lambda u\cdot F_0(j),\qquad
       E_p U^2=1,\qquad E_p U^3=6b/\sqrt V ,
```

where the two entries of $`F_0`$ are centered orthonormal functions of the tag. These are analytic coordinates by the Vandermonde calculation of the cited §7. Each type has four input shifts, and the output consists of the tag and one position modulo four with this law translated by the input shift, adding one further shift at (type, tag) equal to $`(2,2)`$ or $`(3,3)`$. All entries are strictly positive and analytic for small $`\lambda`$ with a fixed, or bounded, a.

Uniform shifts per type give the uniform law Q on the twelve outputs. Every row has information mean C and variance V relative to Q. An input gives mutual information C minus the divergence of its output law from Q, so all types are usable and a full-support capacity-achieving input exists. Some column has at least two distinct positive entries. Rank ten follows already from the first three types at zero G and $`\lambda`$: on nonconstant fourth-root modes $`\zeta`$ their rank determinants are nonzero multiples of $`(\zeta-1)^2`$, and the constant mode gives one dimension. The rank persists since the two centered functions of the tag remain null. The pairs of third-moment and correlation coordinates in [D, §1] therefore range exactly over (25) with u multiplied by $`\lambda`$; the extra type introduces no new public direction. In particular one may fix a small G and move a through $`\sqrt{2IG/c}`$ while leaving the first three types unchanged.

For these memoryless channels, fixed blocklength n, no cost, noiseless feedback, arbitrary positive integer list bounds l and errors $`\delta`$ in compact subintervals of $`(0,1)`$, that coding theorem gives

```math
 \log(M^*/l)=nC+\sqrt{nV}\Phi^{-1}(\delta)+
        \left(\tfrac12+2cG-\Delta(\lambda)\right)\log n+o(\log n).
```

Here $`M^*`$ is the optimal number of equiprobable messages for either average or maximal error, and logs are natural. The limit is for each fixed table. Formula (26) concerns the resulting coefficient as the table varies; it does not give a joint remainder for moving channels.
