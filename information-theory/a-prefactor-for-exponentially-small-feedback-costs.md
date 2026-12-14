# A prefactor for exponentially small feedback costs
## Moving compensation sets, merged Gaussian contacts and a rotation through a vertex

*Research draft. No external review or priority claim. We prove a control estimate; the channel interpretation uses the coding result specified below.*

> **导读**　某条输出线索的强度是 $`\lambda`$。两档最优动作各有一点调节余地，宽度是 $`a`$。当 $`a`$ 大于 $`\lambda`$ 很多时，几乎总能消掉这条线索。先前一维的结果给出了余下损失的对数。这一篇在一段增长窗口里算出损失本身，允许向量信号、多面体随参数改变、控制者在整段历史上作选择。
>
> 最后给出一个严格正的 $`20\times12`$ 信道族。表项随 $`h`$ 解析，损失却是 $`h^{19}\exp(-c/h^2)`$ 乘以显式常数再乘 $`1+o(1)`$。旋转角只动 $`h^2`$ 这么多，就能改变这个常数。不能把最容易越过的各个面分别收费再相加：它们可能对应**同一次**观测偏差。
>
> 损失是码长对数项系数的损失。始终先固定信道，取完码长极限，再改变参数。

### 1. Compensation and the statement

Use the experiment in [D, *Which output directions determine the fourth-order feedback cost?*](which-output-directions-determine-the-fourth-order-feedback-cost.md), §§1–3. We recall the definition. Take distinct vectors $`v_-,v_+\in\mathbb R^r`$, $`b_-<b_+`$, all fixed. For $`a\ge0`$ let the two extreme faces of a compact action polytope $`\mathcal B`$ be

```math
             U_s=\{u:(b_s,u)\in\mathcal B\}=v_s+a V_s,\qquad s=\pm .
```

The $`V_s`$ are convex polytopes containing the origin. All $`V_s`$ and all u are uniformly bounded. Extra vertices with intermediate b are allowed, with their b-coordinates a fixed positive distance from both ends. Faces, and even their numbers of vertices, can vary within these bounds.

We write $`\gamma,\varphi,\Phi`$ for standard normal law, density and distribution function. In a common filtration allow arbitrary predictable $`(b_t,u_t)\in\mathcal B`$ and Brownian motions B (scalar) and W (r-dimensional), with

```math
  dX=-X\,dt/2+dB,\quad X_0\sim\gamma,\qquad
  dY=dW-\lambda X u\,dt,\quad Y_0=0,\quad d[W,B]=\lambda u\,dt .
                                                                    \tag{1}
```

Take $`\lambda>0`$ sufficiently small. The process X is stationary and only Y is public. Write $`\pi_t`$ for conditional expectation given Y through t and $`\pi_t f=\pi_t[f(X_t)]`$ for tests. Denote by $`\langle\cdot\rangle`$ expectation averaged over a horizon $`[0,T]`$, by $`\|\cdot\|`$ its second norm, and by $`\|\cdot\|_p`$ ordinary probability norms without time averaging. Set

```math
 \begin{split}
  s(x)&=-\text{ for }|x|<1,\qquad s(x)=+\text{ otherwise},
             \qquad m_t=\pi_t[X_tu_t],\\
  D_b&=\langle |b-b_{s(X)}|\,|1-X^2|\rangle,\qquad
  D_T=D_b+\lambda^2\|m\|^2/2,\qquad
  \Delta=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                        \tag{2}
```

The infimum is over (1). The limit equals the supremum by superadditivity of the unnormalized infimum: on the second part one can forget the earlier public history, which only decreases the projection cost.

Put $`A_-=\varphi(0)-\varphi(1)`$, $`A_+=\varphi(1)`$. These are the first absolute moments on the positive halves of the two regions. Form the body

```math
 \mathcal C=A_-(V_--V_-)+A_+(V_+-V_+),\qquad
                    \mathcal C\supset c_0\,\mathbb B_r              \tag{3}
```

where the inclusion is a hypothesis with fixed $`c_0>0`$ and $`\mathbb B_r`$ is the unit ball. In particular $`\mathcal C`$ is centrally symmetric. No such hypothesis is made on either individual face.

Let $`v(x)=v_{s(x)}`$, $`H(x)=xv(x)`$, and

```math
 \begin{split}
   T_w f(x)&=E f(e^{-w/2}x+\sqrt{1-e^{-w}}\,N),\qquad N\sim\gamma,\\
   h_w&=T_w H,\quad K_w=h'_w-xh_w,\quad
   Q_w=\int K_w v^\top d\gamma
                =2\varphi(1) h_w(1)(v_--v_+)^\top,\\
   \Sigma&=\int_0^\infty Q_w Q_w^\top\,dw,\qquad Z\sim N(0,\Sigma),\\
   G_{\mathcal C}(k)&=\tfrac12 E\,\operatorname{dist}(Z,k\mathcal C)^2,
                       \qquad k=a/\lambda .
 \end{split}                                                        \tag{4}
```

The boundary formula follows by integration by parts. As in [D, §2], $`Q_w=O(e^{-w/2})`$ and is not identically zero. Indeed for $`g={\bf1}_{|x|<1}`$, $`e^{w/2}T_w(xg)(1)`$ tends to $`1/2`$ and $`\gamma(x^2g)<1/2`$ at the two ends. Thus $`\Sigma`$ is nonzero, with rank at most two whatever r may be.

**Theorem 1.** Uniformly over the above geometry, as $`\lambda\downarrow0`$,

```math
 \boxed{\displaystyle
       \Delta=(1+o(1))\lambda^4 G_{\mathcal C}(k)
                        \qquad\text{if }\lambda(1+k)^3\longrightarrow0 .}
                                                                    \tag{5}
```

Over the wider range $`k\to\infty,\ a\to0`$, one still has

```math
 \frac1{k^2}\log\frac{\Delta}{\lambda^4}
                =-\tfrac12 t_*^2+o(1),\qquad
 t_*=\sup\{t:t\Sigma^{1/2}\mathbb B_r\subset\mathcal C\}.
                                                                    \tag{6}
```

The right side can vary along the sequence. In (5), even when $`k\to\infty`$, the error is **relative**. The zero-width convention is $`0\mathcal C=\{0\}`$. The estimates do not give relative precision out to arbitrary $`a=o(1)`$, or an exact exponent at fixed positive a.

Theorem 2 in §6 gives the exact prefactor when the body is fixed and k grows in (5). In §7 two contacts split on a $`k^{-2}`$ angular scale.

**Coding interpretation.** For finite memoryless channels without input cost, use the assumptions and the coding input in [D, §1 (8)]. Namely take a full-support capacity-achieving law, output law q, capacity C, common row information variance $`V>0`$, and two distinct positive entries in some column. Write $`U=(\log(W_x(y)/q(y))-C)/\sqrt V`$ on positive transitions of the channel matrix W, and let F be an orthonormal basis in $`L^2(q)`$ of functions with zero mean under each row. Suppose the pairs $`(\sqrt V E U^3/6,E[UF])`$ under capacity-achieving laws are precisely $`(b,\lambda u)`$ for $`(b,u)\in\mathcal B`$. For fixed length n, noiseless feedback, equiprobable messages, error at most $`\varepsilon`$ and lists of size at most d, the optimum satisfies

```math
 \log(M^*/d)=n C+\sqrt{nV}\Phi^{-1}(\varepsilon)
  +\big[\tfrac12+2\varphi(1)(b_+-b_-)-\Delta\big]\log n+o(\log n).
                                                                    \tag{7}
```

This is for average or maximal error, compact interior error ranges and arbitrary positive integer d. Logs are natural. The coding input is not reproved here; (5)–(6) concern the coefficient after this fixed-channel limit.

### 2. A growing-moment estimate for arbitrary bounded tests

Set $`dI=dY+\lambda m\,dt`$, the public Brownian innovation. We use two facts of [D, §3], uniform in the policy and horizon. For $`f_w=T_w(f-\gamma f)`$,

```math
 \pi_t f-\gamma f
  =\lambda\int_0^t
       \left(\pi_l[(f'_w(X_l)-X_l f_w(X_l))u_l^\top]
                        +(\pi_l f_w)m_l^\top\right)dI_l,\quad w=t-l,
                                                                    \tag{8}
```

and for small fixed $`\kappa>0`$,

```math
               \|\pi_t \exp(\kappa x^2)\|_p\le C
                       \qquad(2\le p\le c/\lambda^2).
                                                                    \tag{9}
```

The latter uses a uniform bound on u, not the shape of the polytope. The same holds for all fixed powers of X under the projection, with constants depending on the power. Use column-valued tests, or read the projection equations componentwise. Put $`\alpha=\lambda\sqrt p`$, with $`p\ge4`$. In the rest of the proof assume $`\alpha`$ smaller than a fixed constant, so that (9) holds also at all needed fixed multiples of p.

**Lemma 1.** For every real Borel test $`|f|\le1`$, writing $`\delta=\gamma(f^2)`$,

```math
                  \|\pi_t f-\gamma f\|_p
                    \le C(\alpha\sqrt\delta+\alpha^2).             \tag{10}
```

On any terminal interval $`[s,t]`$ of at most a fixed length, writing $`g_l=T_{t-l}f`$, one has

```math
  \left\|\int_s^t\pi_l |g_l'|^2\,dl\right\|_{p/2}
                                        \le C(\delta+\alpha^2).    \tag{11}
```

The first bound is $`O(\alpha)`$ also for locally absolutely continuous tests with $`|f'(x)|\le1+|x|`$, without restricting f itself.

*Proof.* We use the moment inequality

```math
   \left\|\int a\,dI\right\|_p
            \le C\sqrt p\,\left\|(\textstyle\int |a|^2)^{1/2}\right\|_p .
```

For a scalar continuous martingale starting at zero, stop on first reaching absolute value r. By the exponential martingale inequality the probability that the absolute maximum exceeds $`2r`$ while the bracket is at most $`r^2/(A p)`$ is at most $`2e^{-Ap/2}`$ times the probability of reaching r. Integrating against $`p r^{p-1}`$ and absorbing after multiplication by $`2^p`$, with A a large constant, proves the bound, first for stopped bounded martingales. For vector outputs use fixed dimension.

Take a sufficiently large fixed terminal length and truncate at time zero if necessary. Let $`M=\|\pi_t f^2\|_p`$. By the Markov transition in the full filtration and nested conditioning,

```math
                   \|\pi_l g_l^2\|_p\le M.
```

For the moment use smooth bounded tests. The public equation for $`\pi_l g_l^2`$ has drift $`\pi_l |g_l'|^2`$ and diffusion on I equal to

```math
 \lambda\big(\pi_l[(2g_lg'_l-X_l g_l^2)u_l^\top]
                      +(\pi_l g_l^2)m_l^\top\big).
```

Indeed the backward equation cancels the first-order drift in the square rule; as for (8), subtract the integrated projected drift and pair against public stochastic integrals. Since $`|g_l|\le1`$, this diffusion is bounded in norm by
$`C\lambda[(\pi_l |g_l'|^2)^{1/2}+(\pi_l x^2\cdot\pi_l g_l^2)^{1/2}]`$.
Denote the left side of (11) by A. Integrating this equation, discarding the nonnegative initial term and using the moment bound with exponent $`p/2`$ and (9) gives

```math
                   A\le M+C\alpha(\sqrt A+\sqrt M),
                      \qquad A\le C(M+\alpha^2).
```

For the equation of $`\pi_l g_l`$ itself the diffusion obeys the same bound. To apply it at exponent p, use

```math
       \|\pi_l x^2\cdot\pi_l g_l^2\|_{p/2}
                \le \|\pi_l x^2\|_p\|\pi_l g_l^2\|_p\le C M .
```

Thus the terminal interval costs at most $`C\alpha(\sqrt M+\alpha)`$ in the p-norm of the projection difference. Centering the test in (8) does not affect its diffusion.

At larger lags w, the centered function $`T_w(f-\gamma f)`$ and its derivative are bounded by
$`C e^{-w/2}\sqrt\delta \exp(\kappa x^2/4)`$.
To see this, differentiate the Gaussian transition density with respect to its correlation $`e^{-w/2}`$ between zero and the actual correlation. The density relative to $`\gamma`$ is

```math
 (1-\rho^2)^{-1/2}
       \exp\left\{\frac{2\rho xy-\rho^2(x^2+y^2)}{2(1-\rho^2)}\right\}.
```

For sufficiently small $`|\rho|`$ its correlation derivative, also after one x-derivative, has $`L^2(d\gamma(y))`$ norm bounded by $`C e^{\kappa x^2/4}`$, by completing the square. Apply Cauchy. By (9) the earlier interval therefore costs $`C\alpha\sqrt\delta`$. Apply the resulting bound also to $`f^2`$, whose square has integral at most $`\delta`$. It gives
$`M\le\delta+C\alpha(\sqrt M+\alpha+\sqrt\delta)`$,
hence $`M\le C(\delta+\alpha^2)`$. This proves (10) and (11), the latter on any fixed shorter or longer terminal interval by allowing the fixed length in the constants. Smooth approximation preserving the bound by one gives the Borel case by convergence in all fixed probability norms and Fatou for the integrated energy (at each positive lag the differentiated kernel smooths in second norm).

For the derivative class in the last assertion, subtract a constant. Coupling with the transition from a stationary start gives

```math
 |T_w(f-\gamma f)(x)|+|(T_w f)'(x)|
                              \le C e^{-w/2}(1+x^2).
```

Now (8) and (9) suffice. This proves the lemma.

### 3. A Gaussian approximation with two different error budgets

We need an estimate which applies to controllers that pay a b-penalty on rare events. They must not be excluded, and their entire tilt cannot simply be compared to a power of $`\lambda`$. Assume $`a\le C_1\alpha`$ with fixed $`C_1`$. Set

```math
         Z_t=\int_0^t Q_{t-l}\,dI_l,\qquad
         d_0=\lambda^{3/2},\quad
         J_0=\frac{\log(1/\lambda)}{d_0}.
```

The law of $`Z_t`$ is deterministic Gaussian under every control, approaching the law of Z in (4). The *process* used to build the innovation depends on the control.

Decompose

```math
        u=v(X)+a r+e,\qquad r\in V_{s(X)},\quad
        |e|\le C|b-b_{s(X)}|.                                       \tag{12}
```

Indeed move vertices off the desired face to $`v_s`$ by a convex decomposition. The b-gap of each such vertex is bounded below, and all are on one side. Equivalently use nearest points for the projection onto the face. When $`a=0`$ take $`r=0`$.

**Lemma 2.** Uniformly in all controls,

```math
 \begin{split}
     m_t&=\lambda Z_t+a\,\pi_t[X_t r_t]+L_t+R_t,\\
     \sup_t\|L_t\|_p&\le C(\alpha^2+d_0),\\
     \|R\|^2&\le C J_0 D_b+C e^{-c/\lambda^2}.
 \end{split}                                                        \tag{13}
```

The supremum can be read as essential. All errors can be taken public. If $`e=0`$ then $`R=0`$ and the bound for L is $`C\alpha^2`$.

*Proof.* First restrict e in the terminal projection to the strip $`\big||X|-1\big|\le d_0`$. By (10) the conditional probability of the strip costs $`O(d_0+\alpha^2)`$ in p-norm. Outside it,
$`(1+X^2)|e|\le C |b-b_{s(X)}||1-X^2|/d_0`$;
conditional Jensen gives a squared cost $`C D_b/d_0`$ in the averaged second norm. This handles $`\pi_t[X_te_t]`$.

For the remaining test H, apply (8). The integrand before the outside factor $`\lambda`$, after subtracting $`Q_w`$, consists of

```math
 \begin{split}
 &\pi_l[K_w v^\top]-Q_w,\qquad
 a\,\pi_l[K_w(X_l)r_l^\top],\qquad
 \pi_l[K_w(X_l)e_l^\top],\qquad
 (\pi_l h_w)m_l^\top .
 \end{split}                                                        \tag{14}
```

Use p-norm in probability followed by second norm in lag; an $`O(\alpha)`$ estimate in these norms costs $`O(\alpha^2)`$ after stochastic integration, by the moment inequality and Minkowski. The last term has this estimate since $`\|\pi_l h_w\|_{2p}\le C\alpha e^{-w/2}`$. For small w use the decomposition of H into a linear function and a bounded function, both odd. For $`w\ge1`$ use the derivative bound from the Gaussian kernel. Combine with (9) for m.

Write $`w_0=\alpha^{12}`$. On $`[w_0,1]`$, $`K_w`$ consists of a fixed quadratic polynomial times a bounded scalar factor, uniformly bounded functions, and peaks bounded by

```math
        Cw^{-1/2}\exp\{-c(\,|x|-1\,)^2/w\}.
```

Indeed apply $`T_w`$ to the linear term and to $`xg`$, using the two jump masses in its derivative. The centers move by $`O(w)`$; the function $`xT_w(xg)`$ is bounded uniformly here. Multiplication by v does not change the form of these estimates, since v is constant outside the unit interval. Lemma 1, applied to each peak after multiplication by $`\sqrt w`$, gives

```math
 \begin{split}
   \|\pi_l[K_w v^\top]-Q_w\|_p
      &\le C(\alpha w^{-1/4}+\alpha^2 w^{-1/2}),\\
   \|\pi_l |K_w|\|_p
      &\le C(1+\alpha w^{-1/4}+\alpha^2 w^{-1/2}).
 \end{split}                                                        \tag{15}
```

In the second line use the absolute peak bounds with bounded first moments. On $`w\ge1`$ the respective bounds are $`C\alpha e^{-w/2}`$, $`C e^{-w/2}`$: the derivative of $`K_w`$ is bounded by $`C e^{-w/2}(1+|x|)`$ there, and multiplying by v adds only a bounded test supported on the unit interval after the constant multiple. This handles the first two terms of (14) above $`w_0`$, since $`\alpha^2\sqrt{|\log w_0|}=O(\alpha)`$.

For the third, e on the strip costs

```math
            C(d_0+\alpha^2)(1+w^{-1/2})e^{-w/2}
```

in p-norm above $`w_0`$, which has second norm $`O(\alpha)`$ in lag. Outside the strip use the averaged second norm **after** integration. By isometry, conditional Jensen, [D, (9)] and changing the order in the time triangle, the squared cost is at most

```math
      C\lambda^2 \log(1/\lambda)
             \big\langle (1+X^4)|e|{\bf1}_{\rm outside}\big\rangle .
```

Cutting at $`|X|=1/\lambda`$, we bound this by $`C J_0 D_b+C e^{-c/\lambda^2}`$. No moment of order p on the penalized actions is charged here.

**The last, very short interval.** At $`0<w<w_0`$, estimate (14) before separating u. Except for the derivative of $`T_w(xg)`$, all terms have bounded p-norm by (9) and the function bounds above. For $`f=xg`$ split

```math
                   f=T_{\alpha^8}f+(f-T_{\alpha^8}f).
```

The smooth part has derivative bounded by $`C\alpha^{-4}`$, so its squared derivative integrated over this interval costs $`O(\alpha^4)`$. The bounded remainder has Gaussian second moment at most $`C\alpha^4`$: for stationary normal points at lag h the Lipschitz pieces have squared cost $`O(h)`$, and the probability of a threshold crossing is $`O(\sqrt h)`$. For the latter bound, condition on the difference and use the independent midpoint, whose density is bounded near zero lag. Jensen now gives the claimed second moment. By (11) the integrated projected squared derivative for the remainder costs $`O(\alpha^2)`$ in norm of order $`p/2`$. Thus

```math
 \left\|\int_{(t-w_0)_+}^t
   \big|\pi_l[(T_{t-l} f)'(X_l)u_l^\top]\big|^2\,dl\right\|_{p/2}
                                                        \le C\alpha^2.
```

This gives the required $`O(\alpha^2)`$ after stochastic integration. It avoids integrating the square of a pointwise $`w^{-1/2}`$ estimate down to zero. Combining the pieces proves (13).

### 4. The reachable public average

For $`\tau=\pm1`$, write

```math
    a_{s,\tau}(t)=\pi_t[|X_t|{\bf1}_{s(X_t)=s,\ \tau X_t>0}],\qquad
    \mathcal C_t=\sum_{s,\tau}\tau a_{s,\tau}(t)V_s .
```

The vector $`\pi_t[X_tr_t]`$ in (13) belongs to $`\mathcal C_t`$, by convexity. The mean of each half-test is $`A_s`$; by (10) on the inner region, and the derivative class minus a bounded test on the outer,

```math
         \sup_t\|d_H(\mathcal C_t,\mathcal C)\|_p\le C\alpha .         \tag{16}
```

Here $`d_H`$ is Hausdorff distance. In particular both bodies contain zero; only the deterministic one is necessarily symmetric.

On faces alone the instantaneous benchmark is

```math
                  D_t^*=\operatorname{dist}(-\pi_t H,a\mathcal C_t).
```

We explain its use to avoid any claim of a feedback fixed point. Choose a deterministic time mesh. At each left endpoint l, with the projections under the law already constructed, choose $`r_{s,\tau,l}\in V_s`$ minimizing

```math
          \left|\pi_l H+a\sum_{s,\tau}\tau a_{s,\tau}(l)r_{s,\tau,l}\right|.
```

For measurability one can add an arbitrarily small strictly convex squared-norm penalty to the squared objective; this gives continuous selection and uniformly small objective gap. Throughout that cell, open on the left, choose the extreme b prescribed by the **current** score and use the current sign and region to select the corresponding stored r, setting $`e=0`$. This constructs (1) cell by cell: take independent Brownian noises B and $`W'`$ and form

```math
               dW=\lambda u\,dB+(1-\lambda^2 uu^\top)^{1/2}dW'
```

with the identity matrix understood. Values at zero may be arbitrary on the correct face. All coefficients are predictable. The four stored vectors remain public in that cell.

By uniform second-norm continuity of the projections of each fixed test in [D, §3 after (13)], replacing the tests at l by their current values costs $`o(1)`$ in second norm as the mesh decreases. The same applies to the distance, by the Lipschitz bound from the bounded sets $`V_s`$. Thus the policy gives

```math
                       \|m\|\le\|D^*\|+o(1),\qquad D_b=0.            \tag{17}
```

Here the benchmark is calculated under this very policy. Take mesh and objective errors to zero at **fixed** parameters and horizon, using uniform estimates on the right; no single policy realizing the benchmark in continuous time is needed.

### 5. Two-sided comparison on the scale of the tail

For bounded k choose a fixed $`p\ge4`$. By (13) and (16) the upper construction (17) gives

```math
             \|m\|\le\lambda\|\operatorname{dist}(Z_t,k\mathcal C)\|
                                    +O(\lambda^2)+o_{\rm mesh}(1).
```

For arbitrary actions the reverse inequality holds with subtracted errors $`C(\lambda^2+d_0)`$ and $`\|R\|`$ instead of the errors on the right. Use

```math
         \|m\|+C\sqrt{J_0D_b}\le
          (1+C'\lambda^2 J_0)^{1/2}\frac{\sqrt{2D_T}}{\lambda}.        \tag{18}
```

After $`T\to\infty`$, the squared distance mean converges to $`2G_{\mathcal C}(k)`$, by the Gaussian law of $`Z_t`$ and bounded fourth moments. Since $`\lambda^2 J_0=o(1)`$ and $`G_{\mathcal C}(k)`$ is bounded away from zero on bounded k uniformly over these bodies, (5) follows there.

Suppose now $`k\to\infty,\ a\to0`$. For every fixed sufficiently large A, take $`p=A k^2`$. Thus $`\alpha=\sqrt A\, a\to0`$. With

```math
             \xi=C_A(\sqrt\lambda+\lambda k^2)=o(k)
```

we have for all small parameters

```math
 \begin{split}
  (1+C\lambda^2J_0)^{-1}G_{\mathcal C}(k+\xi)-O_A(e^{-A k^2/4})
       &\le \Delta/\lambda^4\\
       &\le G_{\mathcal C}(k-\xi)+O_A(e^{-A k^2/4}).
 \end{split}                                                        \tag{19}
```

To prove this, by Markov at e times the p-norm, for each time outside an event of probability at most $`2e^{-A k^2}`$,

```math
            |L_t|+a\,d_H(\mathcal C_t,\mathcal C)
                        \le C_A(d_0+\lambda^2 k^2)\le c_0\lambda \xi .
```

Increasing $`C_A`$ in $`\xi`$ as needed, this gives the inclusions

```math
          (k-\xi)\mathcal C
           \ \subset\  L_t/\lambda +k\mathcal C_t
           \ \subset\ (k+\xi)\mathcal C .
```

Indeed, support functions differ from that of $`k\mathcal C`$ by at most $`c_0\xi`$ on the sphere and (3) applies. In the upper construction, $`L_t=\pi_t H-\lambda Z_t`$, so $`D_t^*\le\lambda\operatorname{dist}(Z_t,(k-\xi)\mathcal C)`$ there. On the exceptional event use $`D_t^*\le|\pi_t H|`$, whose fourth norm is $`O(\lambda)`$ by Lemma 1. On the lower side (13) gives $`|m_t|+|R_t|\ge\lambda\operatorname{dist}(Z_t,(k+\xi)\mathcal C)`$ on the good event. The missing part of the latter distance has second norm $`O(e^{-A k^2/4})`$, by the fourth moment of $`Z_t`$. The exponential error of (13) divided by $`\lambda`$ is smaller still, since $`k=o(1/\lambda)`$. Now use (17)–(18), then square and take $`T\to\infty`$; the normalized distance norms are bounded above. This proves (19).

All $`t_*`$ are bounded above and away from zero. Uniformly for $`k\ge1`$,

```math
     c(1+k)^{-3}e^{-t_*^2 k^2/2}
              \le G_{\mathcal C}(k)\le C(1+k)^{r+2}e^{-t_*^2 k^2/2}.
                                                                    \tag{20}
```

For the lower bound project on a unit supporting direction attaining the minimum ratio of support to Gaussian standard deviation. Its standard deviation is bounded below by (3) and the uniform upper bound on $`t_*`$. Use the squared overshoot of that one normal, integrating for example at distances between $`1/(1+k)`$ and $`2/(1+k)`$ above threshold in standard units. For the upper bound write $`Z=\Sigma^{1/2}N_r`$ with $`N_r`$ a standard normal vector, and restrict to $`|N_r|\ge k t_*`$. Choosing A sufficiently large, (19) and (20) prove (6).

For relative precision, changes $`k\mapsto k+\zeta`$ with $`k|\zeta|\to0`$ leave $`G_{\mathcal C}`$ unchanged to relative $`o(1)`$, uniformly. Indeed change variables $`N_r=(1+\zeta/k)u`$ in its integral. On $`|u|\le C_2 k`$ the ratio of densities is $`1+o(1)`$, and the distance and volume scale exactly. Beyond this ball both tails are negligible by the lower bound of (20) with $`C_2`$ large. In (5)'s growing window $`k\xi\to0`$, so (19) proves the remaining assertion. This proves Theorem 1.

### 6. The prefactor for a fixed polytope

Represent $`\mathcal C=\{x:n_i\cdot x\le h_i,\ i=1,\ldots,J\}`$, with $`n_i\ne0,\ h_i>0`$. Put $`\sigma_i^2=n_i^\top\Sigma n_i`$. Among the indices with $`\sigma_i>0`$, retain those minimizing $`h_i/\sigma_i`$, the minimum being $`t_*`$. Group these indices into classes j by equality almost surely of

```math
             W_i=n_i\cdot Z/\sigma_i.
```

In particular an opposite normal defines a different class. For each class put

```math
          \rho_j=\min\{|w|: n_i\cdot w\ge\sigma_i
                                     \text{ for all i in class j}\}. \tag{21}
```

This is finite since $`E[ZW_i]`$ is feasible for the corresponding class.

**Theorem 2.** For fixed $`\mathcal C`$, as $`k\to\infty`$, writing $`t=k t_*`$,

```math
               G_{\mathcal C}(k)\sim
                        \frac{\varphi(t)}{t^3}\sum_j\rho_j^2.         \tag{22}
```

Consequently multiplying the right side by $`\lambda^4`$ gives an equivalent for $`\Delta`$ whenever also $`\lambda k^3\to0`$. The minimization in (21) takes place in the **ambient** space, not just the Gaussian support.

*Proof.* Use $`Z=\Sigma^{1/2}N_r`$. Each class gives one unit vector $`e_j=\Sigma^{1/2}n_i/\sigma_i`$; the vectors are distinct. The preimages of the exterior closed halfspaces for $`k=1`$ have minimum radius $`t_*`$ in their union, attained only at $`t_*e_j`$. In disjoint sufficiently small neighborhoods of these points all constraints outside the corresponding class have positive slack bounded below. On scaling the neighborhoods by k, this slack is of order k. There the distance in output space is exactly

```math
                  \rho_j (e_j\cdot N_r-t)_+ .
```

Indeed (21) is the minimum correction for the violated class, by scaling; the correction has size at most a constant times the neighborhood radius times k, so it preserves the other constraints for sufficiently small neighborhoods. Outside these neighborhoods the squared distance and each of these squared positive parts contribute $`O(e^{-(t_*^2+\delta)k^2/2})`$ for some $`\delta>0`$, by the strict increase of the minimum radius and the normal tail. Finally

```math
      E(N-t)_+^2
       =\frac{\varphi(t)}{t^3}\int_0^\infty s^2e^{-s-s^2/(2t^2)}\,ds
       \sim 2\varphi(t)/t^3.
```

This proves (22).

In the setting of [*A positive feedback cost smaller than every power*](a-positive-feedback-cost-smaller-than-every-power.md), $`v_-=1,\ v_+=0,\ V_-=[0,1],\ V_+=\{0\}`$. Write

```math
             \sigma^2=4\varphi(1)^2
                      \int_0^\infty [T_w(xg)(1)]^2\,dw>0 .
```

There $`\mathcal C=[-A_-,A_-]`$, and in the growing window of (5) the loss is equivalent to

```math
                      2\lambda^4\sigma^2
                       \frac{\varphi(kA_-/\sigma)}{(kA_-/\sigma)^3}.
```

This sharpens the logarithmic assertion in that window. For a fixed positive width this paper does not replace the positivity argument of the earlier paper.

### 7. A moving contact and a finite channel

In two dimensions take $`v_-=(1,0), v_+=0,\ V_+=\{0\}`$ and

```math
    V_-=\operatorname{Rot}_\omega\{(x,y):|x|+2|y|\le1\}.
```

Here rotation is counterclockwise, $`\mathcal C=2A_-V_-`$, and $`Z=(\sigma N,0)`$ with the scalar $`\sigma`$ of §6. Put

```math
                t=2A_- k/\sigma,\qquad \omega t^2\longrightarrow\tau
                                                \in\mathbb R .
```

As $`k\to\infty,\ \lambda k^3\to0`$, we claim

```math
      \boxed{\displaystyle
          \Delta\sim\lambda^4\sigma^2\frac{\varphi(t)}{t^3}
                \left[\frac25 e^{2|\tau|}+\frac85 e^{-|\tau|/2}\right].}
                                                                    \tag{23}
```

At zero angle the four minimizing normals have two different public directions, with $`\rho_j^2=\sigma^2`$ for each of the two classes. Counting the four normals separately would give only $`4\sigma^2/5`$ in place of $`2\sigma^2`$. The fixed-body asymptotic is not to be applied separately to members of this moving family.

For (23), by central symmetry it suffices to take positive N and omit the half in (4). Rotate coordinates back. Substitute $`N=t+s/t`$. Center at the positive vertex $`(\sigma t,0)`$ and scale by $`t/\sigma`$. For fixed s the observation in these coordinates converges to $`(s,-\tau)`$, and the rescaled sets agree on bounded balls with the cone $`D=\{(x,y):x+2|y|\le0\}`$ for all large t. The origin belongs to each rescaled set. For $`s<-C`$ and $`N\ge0`$ the observation is inside for large fixed C, since $`|\cos\omega|+2|\sin\omega|\le1+C_3/t^2`$. On $`s\ge-C`$, the squared rescaled distance is at most $`C_4(1+s^2)`$ using the vertex. The density ratio to $`\varphi(t)`$ is at most $`e^{-s}`$. Theorem 1 and dominated convergence therefore give the factor

```math
 \begin{split}
    \int_{\mathbb R} e^{-s}\operatorname{dist}((s,\tau),D)^2\,ds
       &=\int_{\mathbb R}e^{-s}
          \left[\frac{(s+2|\tau|)_+^2}{5}
                     +\frac{(2s-|\tau|)_+^2}{5}\right]ds\\
       &=\frac25e^{2|\tau|}+\frac85e^{-|\tau|/2}.
 \end{split}
```

In the middle region the projection hits the sloping ray. Beyond $`s=|\tau|/2`$ it hits the vertex, giving $`s^2+\tau^2`$. This proves (23).

**Analytic channel family.** Take now $`h\downarrow0`$ and fix real $`\tau`$. Put

```math
      d_*=2A_-/\sigma,\qquad
      \lambda=h^4,\qquad a=h^3,\qquad \omega=\tau h^2/d_*^2 .
```

The coefficient loss has the equivalent

```math
       h^{19}\exp\{-d_*^2/(2h^2)\}\,
       \frac{\sigma^2}{\sqrt{2\pi}\,d_*^3}
                   \left[\tfrac25 e^{2|\tau|}+\tfrac85e^{-|\tau|/2}\right].
                                                                    \tag{24}
```

All these paths can be taken in one real analytic family of strictly positive $`20\times12`$ tables, of rank ten, with C, V and both b-extremes fixed. Smoothness of the tables does not force smoothness in $`\tau`$ of this rescaled limit. The bracket is twice continuously differentiable but has different one-sided third derivatives at zero.

Here is the construction, spelling out the extension of the four-position argument in [*A fifth-order cusp in the logarithmic feedback gain*](a-fifth-order-cusp-in-the-logarithmic-feedback-gain.md), §7. Let $`p_*=(4,3,2,1)/10`$, let C and V be the mean and variance under that law of $`\log(4p_{*,i})`$, and use $`U_i=(\log(4p_i)-C)/\sqrt V`$ at a nearby vector p. Let $`b_-=\sqrt V E_{p_*} U^3/6`$ and take $`b_+>b_-`$ sufficiently close. The three moments of U under p are local analytic coordinates on the simplex: before centering and scaling, the derivatives of the total and the first three moments are evaluations of $`s^j+j s^{j-1}`$, for $`s=\log(4p_i)`$, $`0\le j\le3`$, omitting the derivative term at zero degree. The determinant is Vandermonde at four distinct numbers.

Take five types with $`(b,u)`$ the four prescribed inner vertices and the outer point. For each type take all four cyclic shifts as inputs. The output is a uniform tag j among three and a position modulo four. Let $`F(j)`$ be the vector of two orthonormal centered functions on the three tags. Given the tag, take the four-letter law near $`p_*`$ with

```math
           E U=\lambda u\cdot F(j),\quad E U^2=1,\quad
                                               E U^3=6b/\sqrt V ,
```

shifted by the input shift and by one extra position at (type, tag) pairs $`(2,2),(3,3)`$. This is analytic near $`h=0`$ and any fixed $`\tau`$. Uniform shifts of each type give uniform q on twelve symbols. Every row has the required mean C and variance V of information against q. For any input law S the mutual information is $`C-D(SW\Vert q)`$, so capacity is C with full-support attainment. The shifts ensure distinct positive entries in a column.

There are two centered tag directions annihilated by every row. These suffice: at $`h=0,\ b_+=b_-`$, the first three types on each of the three nontrivial Fourier modes of the four positions have, up to a common nonzero coefficient, rows of

```math
                    \begin{pmatrix}1&1&1\\1&\zeta&1\\1&1&\zeta\end{pmatrix}
```

for a fourth root $`\zeta\ne1`$, up to conjugation. The determinant $`(\zeta-1)^2`$ is nonzero; the constant mode contributes one. Thus the rank is ten and stays ten by continuity and the tag bound. The displayed moments give the specified pair $`(b,\lambda u)`$ on each row and all their mixtures are available using uniform shifts. This proves the claim about (7) and (24) without any extra signal directions or any assumption on feedback policies beyond the coding input.
