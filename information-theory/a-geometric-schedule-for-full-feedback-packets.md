# A geometric schedule for full feedback packets
## The sharp loss curve from rare to frequent returns on singular channels

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. We use [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md), [How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), and [How many times must the receiver speak?](how-many-times-must-the-receiver-speak.md), abbreviated [P], [L], [R].*

> **导读**　规定接收方只能在事先约好的 $`B`$ 个时刻把观测历史传回去，应该等多久才回传一次？以剩余时长计，按等比而不是等差切分，在下述精度上最优。无延迟时，如果有大约 $`\log n`$ 次机会，每次回传时剩余时长约为上次的 $`1/e`$，能保住全反馈对数收益的 $`1-1/e`$。回传再密一些，损失的首项是 $`\Delta(\log n)^2/(2B)`$。这里一次可传整包；每次只能传一位的常数还没有由此确定。
>
> 在一个没有新反馈的区间里，发送方知道消息，接收方却只知道不断变化的后验。证明不能把预测分布当作常数。下面用两种不同的鞅分解证明：在计算首项时，区间内的预测变化无法从新产生的随机得分中获益。

### 1. Statement

Take the packet model of [R, §1]. For clarity, $`W`$ is a fixed finite discrete memoryless channel without input constraint. Delete impossible outputs. In each column $`y`$ the positive entries all equal $`w_y`$. The channel capacity is $`C`$, its unique maximizing output law $`Q>0`$, and
$$
 A(y)=\log(w_y/Q_y)-C,\qquad Q A=0,\qquad V=QA^2=\sigma^2>0 .
$$
All rows satisfy $`W_iA\le0`$. In real $`L^2(Q)`$, let
$$
 K=\operatorname{cone}\{W_i/Q-1: W_i A=0\},\qquad
 \Delta=\frac{\|\Pi_K(A^2)\|^2+\|\Pi_K(-A^2)\|^2}{16V}>0.
$$
Projection is metric, and logs are natural. One-sided cones are allowed.

Transmit a uniform message in exactly $`n`$ forward uses, with list size at most $`d\ge1`$, under either maximal or average error at most $`\varepsilon`$. A noiseless packet sent just after use $`i`$ can contain all outputs through $`i`$ and is usable starting at use $`i+m+1`$, $`0\le m\le n`$. Let $`M_B`$ be the largest message count with at most $`B`$ **predetermined** packet times chosen optimally. Write $`M_{\rm full}`$ for the corresponding size if every output can be returned with that same lag. Put
$$
 H=\log\frac{n+1}{m+1},\qquad
 \mathcal D(H,B)=
 \begin{cases}
 H-B(1-e^{-H/B}),&B>0,\\
 H,&B=0.
 \end{cases}
$$
By [L], $`\log(M_{\rm full}/d)=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H+O(1)`$, with $`\Phi,\varphi`$ the standard normal distribution function and density.

**Theorem.** Whenever $`H\to\infty`$ and $`B=o(H^2)`$,
$$
 \boxed{\displaystyle
 \log\frac{M_{\rm full}}{M_B}
       =(\Delta+o(1))\,\mathcal D(H,B).}                               \tag{1}
$$
The result holds along arbitrary such sequences, uniformly in $`d`$ and in $`\varepsilon`$ on a compact subinterval of $`(0,1)`$. Construction is deterministic; the converse also allows independent random tapes by conditioning. Constants may depend on the channel and error interval. The hypothesis $`B=o(H^2)`$ ensures $`\mathcal D(H,B)\to\infty`$, avoiding the bounded terms in the normal approximation. No nonlattice condition is imposed.

If $`B/H\to b\in(0,\infty)`$, the fraction of the logarithmic feedback gain retained is $`b(1-e^{-1/b})`$. If $`B/H\to\infty`$ in the theorem's range, the loss is asymptotic to $`\Delta H^2/(2B)`$. If $`B=o(H)`$ the logarithmic gain is negligible compared with $`H`$; (1) alone gives no equivalent for the smaller gain in this last regime. For one bit per return [R] gives the order of the loss up to additive constants, not (1).

The basic interval calculation is this. Start with $`s`$ remaining steps. If there is no new feedback during the next $`h`$ uses, their average contribution to the loss, on the logarithmic scale, is
$$
 \Delta\,p(\ell),\qquad
 \ell=\log\frac{s}{s-h},\qquad p(\ell)=\ell-1+e^{-\ell}.
$$
We make this calculation precise before optimizing over intervals. The main issue is the converse: even in a silent interval the actual output predictions can react to the observations through the decoder's posterior.

### 2. Notation and a local law over almost the entire horizon

Use the converse barrier $`U_s`$ of [R, §2], down to $`m\vee m_0`$ for a fixed large $`m_0`$. Given a reached prefix, let $`q`$ be the predictive output law and write
$$
 \delta=q/Q-1,\qquad b=-q A,\qquad
 \xi_q(y)=(A(y)-\log(q_y/Q_y))/\sigma\quad(q_y>0).
$$
Here $`b\ge0`$. Use the score $`x_n=(nC-\log(M/d))/\sigma+\theta`$ with the fixed translation of [R] ($`\theta=0`$ for $`m\ge m_0`$), and $`x_{s-1}=x_s+\xi_q(Y)`$. Put
$$
 a(y)=-y A^2/(2\sigma),\qquad k(y)=\Pi_K a(y),\qquad
 f(y)=\|k(y)\|^2/2 .
$$
Here $`y`$ is a **real argument** of $`a,k,f`$, not an output letter. The scalar function $`f`$ is quadratic on each half-line, convex with Lipschitz derivative, and $`\int\varphi f=\Delta`$. The target direction is $`k(x_s/s)`$. The one-step deficit
$$
 d_s(x,q)=U_s(x)-E_q U_{s-1}(x+\xi_q)
$$
is nonnegative. With $`z=x/\sqrt s`$, [R, (4)] gives, for some $`\lambda>1`$ which may be decreased to be below $`5/4`$,
$$
 d_s(x,q)\ge c\,K_s(x)(\|\delta-k(x/s)\|^2+b),\qquad
 K_s(x)=s^{-1/2}\varphi(z),\qquad |z|\le\sqrt{\lambda\log s}.          \tag{2}
$$
For a code at the optimal packet size set $`D=\log(M_{\rm full}/M_B)`$, $`\varphi_\varepsilon=\varphi(\Phi^{-1}(\varepsilon))`$. By [P], [L] we have $`0\le D\le C_1(1+H)`$. Summing the deficits and using [R, (3)] yields
$$
 \sum_{s>m\vee m_0}E d_s(x_s,q_s)
   \le \frac{\varphi_\varepsilon}{\sigma\sqrt n}(D+O(1)).              \tag{3}
$$
Indeed the quadratic error after normal expansion is $`O((1+H)^2/n)=O(n^{-1/2})`$. Throughout, constants in estimates may change; $`p_0`$ as an exponent denotes a fixed finite power, allowed to increase.

The following local estimate improves the range in [R, §3]. Put $`P_0(z)=(1+z^2)^{-2}`$. Fix a sufficiently large constant $`K_0`$. For
$$
 \max(m,m_0,H^{K_0})\le t\le n/H                                    \tag{4}
$$
and any fixed smooth compactly supported nonnegative test $`\psi`$,
$$
 E\psi(x_t/\sqrt t)
 \ \ge\ \sqrt{t/n}\left(\varphi_\varepsilon\int\psi-o(1)\right)       \tag{5}
$$
uniformly. For the prescribed predictive processes of [L, (12)] with controls bounded by $`C_1\sqrt{\log(2+s)}`$ in the normalized signal, started with $`x_n/\sqrt n=-\Phi^{-1}(\varepsilon)+O((1+H)/\sqrt n)`$, (5) holds with equality up to $`o(\sqrt{t/n})`$ of either sign. This second assertion includes all the lower policies used below.

*Proof.* For the converse, stop at the first exit from the window in (2) in decreasing time, or at $`t`$ if there is no earlier exit. The initial state lies inside for large $`n`$. We first bound, at each stopped time down to $`t`$, the expectation of
$$
 J_s(x)=K_s(x)+s^{-1/2-\kappa}P_0(x/\sqrt s),\qquad \kappa=1/4.
$$
Inside the window,
$$
 E_q J_{s-1}(x+\xi_q)
 \le (1+C_1(1+\log s)^{p_0}s^{-1-\kappa})J_s(x)
       +C_1(1+\log s)^{p_0}s^{-\alpha}d_s(x,q)                      \tag{6}
$$
for some $`\alpha>0`$. Here are details. For the heat operator $`\mathcal H=\partial_s-\partial_{xx}/2`$, the positive part of $`-\mathcal H J_s`$ is at most $`C_1 s^{-1-\kappa}K_s`$ exactly as in [L, (15)]: the extra profile gives $`(1/2+\kappa)P_0+zP_0'/2+P_0''/2`$, negative far out. Taylor to second order gives additional errors bounded by
$$
 C_1(1+\log s)^{p_0}J_s(x)
       [s^{-3/2}+s^{-1/2}(\|\delta\|^2+b)] .
$$
Indeed $`|E_q\xi_q|\le C_1(\|\delta\|^2+b)`$, $`|E_q\xi_q^2-1|\le C_1\|\delta\|`$ by [P, (8)], and $`s^{-1}\|\delta\|\le s^{-3/2}+s^{-1/2}\|\delta\|^2`$. Relative derivative bounds for a space derivative of order $`j`$ have the factor $`s^{-j/2}`$ times a polynomial in $`1+\log s`$, with time derivatives counted twice. For the Taylor remainder along the increment the Gaussian ratio costs at most $`C_1\exp(C_2\sqrt{\log s/s}|\xi_q|)`$ and a polynomial in $`1+|\xi_q|`$; the polynomial profile needs only a polynomial. These are integrable uniformly even with the third moment factor because $`\sup_q E_q e^{c|\xi_q|}<\infty`$ for a small fixed $`c>0`$, directly by the finite formula for $`\xi_q`$. Now use $`\|k(x/s)\|^2=O(\log s/s)`$ and $`J_s/K_s\le C_1(1+s^{\lambda/2-\kappa})`$. This proves (6) by (2), with $`\alpha`$ positive since $`\lambda<5/4`$.

The multiplicative factors have bounded product. Iteration up to the stop, with (3), gives a bound $`C_1/\sqrt n`$ for the expected stopped $`J`$ at each stage if $`K_0`$ is large: the additive term uses at most $`C_1 t^{-\alpha}(1+\log t)^{p_0}(1+H)/\sqrt n`$. In particular the same bound applies to $`J`$ on the still-running paths.

For the test use the backward heat extension
$$
 P(s,x)=t^{-1/2}E\psi((x+\sqrt{s-t}Z)/\sqrt t),\qquad Z\sim N(0,1).
$$
As in [R, (11)], the first four space derivatives, including order zero, are bounded by $`C_j s^{-(j+1)/2}e^{-(1-\zeta)z^2/2}`$ for arbitrarily small fixed $`\zeta>0`$. The same relative Taylor estimates as above (using this exponential as envelope) now give in the window
$$
 |E_q P(s-1,x+\xi_q)-P(s,x)|
 \le C_1(1+\log s)^{p_0}
 \left[s^{-3/2+\zeta\lambda/2}K_s(x)
              +s^{-1/2+\zeta\lambda/2}d_s(x,q)\right].              \tag{7}
$$
Take $`\zeta`$ small. The sum over the running paths is $`o(1/\sqrt n)`$ by (3), (6) and (4). At an exit, including one at $`t`$, the ratio $`|P(s,x)|/J_s(x)`$ is at most
$`C_1 s^{\kappa-(1-\zeta)\lambda/2}(1+\log s)^2=o(1)`$
by the polynomial term and the Gaussian envelope. Thus the stopped contribution at exits is negligible, while the actual terminal test there is nonnegative. We obtain $`E P(t,x_t)\ge P(n,x_n)-o(1/\sqrt n)`$. Since $`t/n\to0`$ and $`x_n/\sqrt n=-\Phi^{-1}(\varepsilon)+O((1+H)/\sqrt n)`$, the initial convolution equals $`(\varphi_\varepsilon\int\psi+o(1))/\sqrt n`$. This proves (5).

For the prescribed processes no stopping is needed. Their bounded increments have conditional mean $`O(\log(2+s)/s)`$ and second moment $`1+O(\sqrt{\log(2+s)/s})`$. The one-step error for $`P`$ is at most $`C_1(1+\log s)^{p_0}s^{-2}P_0(z)`$ by the derivative envelope. Use $`E P_0(x_s/\sqrt s)\le C_1\sqrt{s/n}`$ from [L, (14)] to sum to $`o(1/\sqrt n)`$, proving the equality assertion.

### 3. The prediction problem on a single silent interval

Start with $`s`$ remaining uses at score $`x=\sqrt s\,z`$ and consider the next $`h`$ steps, with $`s-h\ge m\vee m_0`$. Write $`\rho=h/s`$ and suppose $`\rho\le1-\eta`$ for fixed $`0<\eta<1`$. A silent interval means that **given the starting output prefix and the true message**, all $`h`$ inputs are fixed. This holds between prescribed packet receptions. Assume $`|z|\le A_0`$ for fixed $`A_0`$. Constants and positive powers in this section may depend on $`\eta,A_0`$.

For $`0\le u\le\rho`$ and real $`y`$ put
$$
 w(u,y)=\frac{\varphi((z+y)/\sqrt{1-u})}{\sqrt{1-u}},\qquad
 r(u,y)=\frac{z+y}{1-u},\qquad p_*=k(z).
$$
Let $`Z`$ always denote a standard normal variable when appearing in one-dimensional integrals. Define the nonnegative profile
$$
 \mathcal G(z,\rho)=
 \varphi(z)\int_0^\rho\left[E f\!\left(z+\sqrt{\frac{u}{1-u}}Z\right)
                                           -f(z)\right]du.            \tag{8}
$$
Nonnegativity follows from convexity. Completing the square shows that weighting $`\sqrt u Z`$ by $`w(u,\sqrt u Z)`$ gives mass $`\varphi(z)`$, and under the normalized weight $`r(u,\sqrt u Z)`$ has law $`N(z,u/(1-u))`$. In particular,
$$
 E[w(u,\sqrt u Z)(p_*-a(r(u,\sqrt u Z)))]=\varphi(z)(p_*-a(z)).
                                                                         \tag{9}
$$

**Interval lemma.** Conditional on the reached starting prefix, for all such silent intervals
$$
 \sigma\sqrt s\, E\sum_{j=0}^{h-1} d_{s-j}(x_{s-j},q_{s-j})
     \ \ge\ \mathcal G(z,\rho)-O(s^{-c})                              \tag{10}
$$
for some $`c>0`$. The power saving is important when there are many short intervals. It is uniform as $`\rho`$ tends to zero.

*Proof.* We condition on the starting prefix. If the left side exceeds a fixed constant larger than the supremum of (8) in the stated range there is nothing to prove. Assume henceforth it is bounded by this constant.

Use forward indices within the interval. Let $`I_i`$ be the input row at step $`i`$, a function of the message. Given the message the outputs $`Y_i`$ are independent with laws $`W_{I_i}`$. Let $`q_i`$ denote the conditional law of $`Y_i`$ given only the earlier outputs, $`\delta_i=q_i/Q-1`$, $`b_i=-q_i A`$. Set
$$
 S_j=\sum_{i=1}^j A(Y_i)/\sigma,\qquad
 L_j=\sum_{i=1}^j\log(q_i(Y_i)/Q(Y_i)),\qquad
 y_j=S_j/\sqrt s,\qquad u_j=j/s .
$$
The score at that time is $`\sqrt s(z+y_j)-L_j/\sigma`$.

**Good paths, and good messages.** For any small fixed $`\mu>0`$ choose $`r_0>0`$ sufficiently small and stop at the first index with
$$
 |S_j|\ge r_0\sqrt{s\log s}\quad\text{or}\quad |L_j|\ge s^{1/4},
$$
capped at $`h`$. Write $`\tau`$ for the stop and $`\Omega`$ for no threshold crossing through $`h`$. Before stopping, (2) holds with standardized density at least $`c_1 s^{-\mu/2}`$ for sufficiently large $`s`$, by the bound on $`z`$ and $`s-j\ge\eta s`$. Consequently
$$
 E\sum_{i\le\tau}(\|\delta_i\|^2+b_i)\le C_1 s^\mu,\qquad
 \Pr(\Omega^c)\le C_1 s^{-c_\mu}                                     \tag{11}
$$
for some $`c_\mu>0`$. Indeed the target contributes $`O(1+\log s)`$ to the sum. The stopped likelihood estimate of [R, (15)] gives a crossing probability $`O(s^{-1/4+\mu})`$ for the likelihood threshold, by $`E L_\tau\le C_1 s^\mu`$ and $`E e^{-L_\tau}\le1`$. The raw path is a bounded-increment martingale minus accumulated drift with expected stopped magnitude $`O(s^\mu)`$; apply the maximal Azuma bound and Markov's inequality. Here $`\mu`$ can always be taken below $`1/8`$.

Use first $`\mu=1/40`$, fixing this event $`\Omega`$, and choose a constant
$$
 0<\alpha_0<\min(1/40,c_\mu/4).
$$
There is a set $`\mathcal A`$ of messages of probability $`1-O(s^{-c})`$ for some $`c>0`$ on which
$$
 \max_{j\le h}\left\|\sum_{i\le j} R_i\right\|\le s^{1/2+\alpha_0},
 \qquad \sum_{i\le h}(-W_{I_i}A)\le s^{\alpha_0},\qquad
 R_i=W_{I_i}/Q-1.                                                     \tag{12}
$$
To prove this, repeat (11) with a **smaller** raw cutoff for $`\mu'=\alpha_0/2`$. On the new no-crossing event the partial sums of $`\delta_i`$ are bounded by $`\sqrt{s\sum_{i\le\tau'}\|\delta_i\|^2}`$, where $`\tau'`$ is the new stop. The partial sums of $`R_i-\delta_i`$ are differences of two bounded-increment vector martingales, one in the output filtration, the other with the message included. Namely subtract the two innovations of the vector $`e_{Y_i}/Q-1`$, where $`e_y`$ is the point mass at $`y`$. The expected squared maxima are $`O(s)`$ in fixed dimension. Also the expected stopped sum of true row deficits equals the one for $`b_i`$ by predictability. Markov's inequality with (11) for $`\mu'`$ proves (12) except with a power-small probability. The properties in (12) depend only on the message. We return to the original $`\Omega`$ from now on.

**Dual lower bound.** Put
$$
 J(u,y)=w(u,y)[f(r(u,y))-f(z)],\qquad
 F(u,y)=w(u,y)[p_*-a(r(u,y))].
$$
Here $`F`$ is a vector test, not the barrier base function of [L]. On the given range of $`u,z`$, $`J`$ is bounded and Lipschitz, and $`F`$ is smooth with bounded derivatives of each fixed order. We claim that the left side of (10) is at least
$$
 E\,1_\Omega\sum_{j=0}^{h-1}
 \left[\frac{J(u_j,y_j)}{s}
           +\frac{\langle F(u_j,y_j),\delta_{j+1}\rangle}{\sqrt s}\right]
           -O(s^{-c}).                                               \tag{13}
$$
For this, keep only paths in $`\Omega`$ using nonnegativity. First use the actual adjusted coordinate $`y'_j=y_j-L_j/(\sigma\sqrt s)`$ in place of $`y_j`$. Write $`t=s-j`$, $`q=q_{j+1}`$, $`\delta=\delta_{j+1}`$, $`v=\sqrt s\,\delta`$, $`r=r(u_j,y'_j)`$ and $`w=w(u_j,y'_j)`$. In this window [R, (7)–(8)] gives
$$
 \sigma\sqrt s\,d_t(x_t,q)\ \ge\
 \frac{w}{s}\left[f(r)-\langle a(r),v\rangle+
                     \langle p_*,v\rangle-\frac{\|p_*\|^2}{2}\right]
                      -O(s^{-1-c}).                                  \tag{14}
$$
Here are details of the error in this first-order dual estimate. The term under $`Q`$ in [R, (7)] gives $`w f(r)/s`$ and nonnegative heat slack, with remainder $`O(s^{-3/2}(1+\log s)^{p_0})`$ after multiplying by $`\sigma\sqrt s`$. At $`G<1`$ in the central window, the remaining terms [R, (8)] with sign reversed, on $`\|\delta\|\le s^{-1/4}`$, are bounded below by
$$
 w\left[(1-O(s^{-1/4}))\|\delta\|^2/2
   -\langle a(r),\delta\rangle/\sqrt s
   -O((1+\log s)^{p_0}\|\delta\|/s)\right]
     -O(s^{-3/2}(1+\log s)^{p_0}) .
$$
Indeed the drift uses $`D(q\Vert Q)=\|\delta\|^2/2+O(\|\delta\|^3)`$, its $`b`$ term absorbs the moment error involving $`b`$, and the first two derivative errors relative to their natural scales $`\varphi/\sqrt t,\varphi/t`$ are $`O(s^{-1/2+\mu}(1+\log s)^{p_0})`$ on $`\Omega`$, by the density lower bound in (11). Completing the square against $`p_*/\sqrt s`$, with $`p_*`$ bounded, proves (14); for example absorb the last linear error at cost $`O(s^{-7/4}(1+\log s)^{2p_0})`$ and an additional $`O(s^{-1/4})\|\delta\|^2`$. For $`\|\delta\|>s^{-1/4}`$ use (2) directly, whose quadratic bound dominates all the terms on the right of (14) since $`r=O(\sqrt{\log s})`$. This proves (14). Now $`\|p_*\|^2/2=f(z)`$, and replacing $`y'_j`$ by $`y_j`$ costs in expectation
$$
 O(s^{-1/4})\left(1+
           \left(E1_\Omega\sum_i\|\delta_i\|^2\right)^{1/2}\right)
   =O(s^{-c})
$$
by (11) and Lipschitz bounds. This proves (13).

We will remove the bad messages from (13) before using the true rows. To do so without paying the factor $`s^\mu`$ for a possibly rare event, note that
$$
 E1_\Omega\sum_{j=0}^{h-1} w(u_j,y_j)\|\delta_{j+1}\|^2\le C_1.        \tag{15}
$$
Indeed the ratio of the adjusted to raw weights is $`1+o(1)`$ there, since $`|y_j-y'_j|\le C_1 s^{-1/4}`$ and $`|y_j|=O(\sqrt{\log s})`$. Use (2), the bounded scaled deficit, and $`w(u,y)\|k(r(u,y))\|^2\le C_1`$. As $`\|F\|^2/w`$ is uniformly bounded, Cauchy–Schwarz gives cost $`O(\Pr(\mathcal A^c)^{1/2})`$ for removing those messages. The bounded part $`J`$ poses no issue.

**Raw score given a good message.** Write $`E_I`$ for conditional expectation given a message satisfying (12). The variables $`A(Y_i)/\sigma`$ are then independent, uniformly bounded, and by (12) the mean of $`y_j`$ is $`O(s^{-1/2+\alpha_0})`$ and its variance differs from $`u_j`$ by $`O(s^{-1/2+\alpha_0})`$, uniformly in $`j`$. Indeed for second moments use the partial row sum against $`A^2`$, and squared row deficits sum to at most a constant times their sum. For a smooth test with bounded first three derivatives the replacement of $`y_j`$ by $`\sqrt{u_j}Z`$ in expectation costs $`O(s^{-1/2+\alpha_0})`$. Replace each independent summand by a matching normal, using Taylor through second order with summed third absolute moments $`O(s^{-1/2})`$. For the final normal comparison the first derivative controls a mean change and half the second derivative controls a variance change, including at variance zero by continuity. For bounded Lipschitz tests there is still an $`O(s^{-c})`$ bound: smooth at width $`s^{-1/8}`$, costing $`O(s^{-1/8})`$ with third derivative bounded by $`O(s^{3/8})`$. These estimates are uniform for the test families $`F`$ and $`J`$ respectively.

We can now integrate the $`J`$ term. Removing $`\Omega^c`$ and $`\mathcal A^c`$ costs $`O(s^{-c})`$ by boundedness. Conditional replacement, followed by averaging, gives
$$
 \frac1s E1_\Omega\sum_j J(u_j,y_j)=\mathcal G(z,\rho)+O(s^{-c}).      \tag{16}
$$
Here the Gaussian identity before (9) was used, and the Riemann sum error is $`O(s^{-1/2})`$ by uniform Lipschitz bounds and the square-root modulus of $`u\mapsto\sqrt u`$.

**Why posterior motion does not buy an extra term.** It remains to show that the expected linear part of (13) is at least $`-O(s^{-c})`$. This is not obtained by declaring the predictive law independent of the score. We use short deterministic bins and two martingale innovations instead.

Partition $`0,\ldots,h-1`$ into consecutive bins of length at most $`\lceil s^{3/4}\rceil`$, with at most $`2s^{1/4}`$ bins. Write $`l(j)`$ for the first index of the bin containing $`j`$, $`\bar F_j=F(u_{l(j)},y_{l(j)})`$. In (13) we may replace $`F(u_j,y_j)`$ by $`\bar F_j`$ at cost $`O(s^{-c})`$. To check this, for a bin of length at most $`b_0=\lceil s^{3/4}\rceil`$ use (11) and the stopped raw martingale plus drift decomposition:
$$
 E1_\Omega |y_j-y_{l(j)}|^2 \le C_1(b_0/s)(1+s^\mu).
$$
The martingale contributes $`O(b_0/s)`$; the squared stopped sum of nonnegative deficits on this bin is bounded by $`C_1 b_0`$ times that sum. Lipschitz continuity and Cauchy–Schwarz against (11) give a total error $`O(s^{-1/8+\mu})`$. The same estimate holds restricted to $`\mathcal A`$.

We next replace $`\delta_{j+1}`$ by $`R_{j+1}`$ under $`1_{\Omega\cap\mathcal A}`$. In the **unrestricted** sum the difference
$$
 \frac1{\sqrt s}\sum_{j<h}\langle\bar F_j,\delta_{j+1}-R_{j+1}\rangle
$$
has mean zero and bounded second moment. Indeed it is a difference of two martingale sums using the innovations of $`e_{Y_{j+1}}/Q-1`$ in the two filtrations above, and $`\bar F_j`$ is bounded and predictable in both. The cost of restriction for this difference is at most $`C_1\Pr((\Omega\cap\mathcal A)^c)^{1/2}`$.

Now remove $`\Omega`$ while retaining $`\mathcal A`$ on the true-row sum. For every good message,
$$
 E_I\left|\frac1{\sqrt s}\sum_{j<h}\langle\bar F_j,R_{j+1}\rangle
            \right|^2\le C_1 s^{2\alpha_0}.                           \tag{17}
$$
To see this, sum by parts over bins. The boundary term is bounded by $`C_1 s^{\alpha_0}`$ from (12). Each difference of successive bin tests comes with a deterministic partial row sum divided by $`\sqrt s`$, of norm at most $`s^{\alpha_0}`$. Telescope that test difference over individual steps inside the bin. For $`F(u_{j+1},y_{j+1})-F(u_j,y_j)`$ the centered innovation in the message-conditioned filtration has conditional variance $`O(1/s)`$, and the conditional mean has norm at most
$`C_1(s^{-1}+(-W_{I_{j+1}}A)/\sqrt s)`$
by smoothness and bounded increments. These means sum in norm to $`O(1)`$ by (12). Martingale orthogonality and the deterministic coefficient bound prove (17). By Cauchy–Schwarz the cost of dropping $`\Omega`$ is thus $`O(s^{\alpha_0-c_\mu/2})=O(s^{-c})`$. This explains why the second cutoff used to establish (12) was smaller than the one defining $`\Omega`$.

Finally, conditional on a good message, replace the expectation of each bin test by the **same vector** $`\varphi(z)(p_*-a(z))`$ using (9) and the smooth replacement estimate. Each bin's row sum divided by $`\sqrt s`$ has norm at most $`2s^{\alpha_0}`$. The total replacement error is at most
$$
 C_1 s^{1/4+\alpha_0}s^{-1/2+\alpha_0}=O(s^{-c}).
$$
The remaining inner product with $`\sum_{i\le h}R_i/\sqrt s`$ is bounded below by $`-C_1s^{-1/2+\alpha_0}`$. In fact $`p_*-a(z)`$ pairs nonnegatively with each active generator by the projection inequality, and the number of strictly inactive rows is $`O(s^{\alpha_0})`$ by (12) and their fixed positive minimum deficit if present. This proves the claimed lower bound for the linear part. Together with (13) and (16) it proves (10).

### 4. Averaging the interval cost

Put $`\ell=-\log(1-\rho)`$. For $`\rho\le1-\eta`$,
$$
 0\le\mathcal G(z,\rho)\le C_\eta\rho^2\varphi(z),\qquad
 \int_{\mathbb R}\mathcal G(z,\rho)\,dz=\Delta p(\ell).              \tag{18}
$$
The upper bound follows from the Lipschitz derivative of $`f`$. For the integral take independent standard normals for $`z,Z`$ in (8). Their indicated combination has variance $`1/(1-u)`$, and $`f`$ is homogeneous of degree two under positive scaling. Thus the integrated difference is $`\Delta u/(1-u)`$ before integrating in $`u`$.

We approximate $`\mathcal G(z,\rho)/p(\ell)`$ by smooth tests, uniformly over $`0<\rho\le1-\eta`$. On compact intervals disjoint from zero this family extends continuously to $`\rho=0`$: on each side write $`f(z)=c_\pm z^2`$ and the limit there is $`c_\pm\varphi(z)`$ by (8), since crossing zero has exponentially small effect uniformly away from it. At all $`z`$ the quotient is bounded by $`C_\eta\varphi(z)`$ since $`p(\ell)\ge\rho^2/2`$. Consequently, for any $`\epsilon>0`$ there is a compact range $`a_0\le |z|\le A_0`$ and a **finite** collection of nonnegative smooth compactly supported tests such that each quotient dominates one of the tests supported there with integral at least $`\Delta-\epsilon`$. For example truncate off small neighborhoods of zero and infinity, approximate uniformly on the remainder by a finite net, and take a smooth positive part from below after subtracting a small tolerance, with a smooth cutoff inside the range. For upper comparisons the same argument gives smooth majorants on the compact range with integrals at most $`\Delta+\epsilon`$, with small neighborhoods and tails treated separately. This uniform approximation avoids dividing a Taylor error by a vanishing $`\rho^2`$.

Thus by (5), (10) and nonnegativity, for $`s`$ in (4) the unconditional sum of deficits over a silent interval satisfies
$$
 \sigma\sqrt n\, E\sum_{j<h}d_{s-j}
 \ \ge\ \big(\varphi_\varepsilon(\Delta-\epsilon)-o(1)\big)p(\ell)
             -C_{\eta,\epsilon} s^{-c}.                              \tag{19}
$$
To justify averaging the interval remainder, restrict (10) to the compact support of a chosen minorant. We need a probability upper bound there to avoid a factor $`\sqrt{n/s}`$ on $`O(s^{-c})`$. In (5) the proof actually gives both the upper and lower local laws on paths not yet stopped at $`s`$: the convolution identity (7) and the negligible contribution at exits give equality on these paths for any fixed smooth test, including a majorant of the compact set. Restrict the starting prefixes in (19) to precisely these paths, determined by the prefix at $`s`$. On them the probability of the compact set is at most $`C_1\sqrt{s/n}`$ and the required test lower bound still holds. This proves (19) without any upper bound on mass returning from the tails.

### 5. Optimizing the converse

It suffices to argue on subsequences with $`B/H\to b\in[0,\infty]`$. Fix a large constant $`L`$. Consider the interval of remaining times from $`s_0=\lfloor n/H\rfloor`$ down to $`s_*=\max(m,m_0,\lceil H^{K_0}\rceil)`$. Its logarithmic length is
$$
 T=\log(s_0/s_*)=H-O(1+\log H)
$$
in the sense $`|T-H|\le C_1(1+\log H)`$ for fixed $`K_0`$. Split at each packet reception and overlay a deterministic geometric grid of log step $`L`$, rounded to integers. There are at most $`N=B+T/L+O(1)`$ pieces and each has log length at most $`2L`$ for large $`H`$. One may take as grid points the integer parts of $`s_0e^{-iL}`$ until $`s_*`$ is reached, truncating the last step. Extra cuts preserve the silent interval property.

Take $`\eta=e^{-2L}`$ in (19). Choose $`K_0`$ large after fixing $`L,\epsilon`$, so that the sum of all the additive errors $`O(s^{-c})`$ is $`o(1)`$; there are $`O(H^2)`$ terms and their exponent is independent of $`K_0`$. Since $`p`$ is convex and $`p(0)=0`$, Jensen's inequality and padding by zero lengths give
$$
 \sum_i p(\ell_i)\ge N p(T/N)=\mathcal D(T,N).
$$
Here $`N`$ may be rounded up. By (3), (19),
$$
 D+O(1)\ge(\Delta-\epsilon-o(1))\,\mathcal D(T,N).                    \tag{20}
$$
If $`b<\infty`$, divide by $`H`$: the right-hand scale $`\mathcal D(T,N)/H`$ tends to $`1-(b+1/L)(1-e^{-1/(b+1/L)})`$. Let $`L\to\infty`$, interpreting the value at zero by continuity, and then $`\epsilon\downarrow0`$. If $`b=\infty`$, for any fixed $`L`$, $`N/B\to1`$ and $`T/H\to1`$, so $`\mathcal D(T,N)\sim H^2/(2B)\to\infty`$. This proves the required lower bound for the loss in all cases.

### 6. A matching geometric packet code

When $`b=0`$, no feedback already gives $`D\le\Delta H+O(1)`$, sufficient. Suppose henceforth that $`B/H`$ is bounded below by a positive constant, so all log steps below are bounded above. For $`m<m_0`$ voluntarily increase lag to $`m_0`$ in the construction: the difference in the benchmarks (2) of [R] is $`O(1)`$, and $`\mathcal D`$ changes by at most the change in $`H`$, also $`O(1)`$. Write $`m`$ for the resulting lag. Assume $`m_0`$ sufficiently large throughout.

Take $`a=\lfloor n/4\rfloor`$, use the maximizing law $`P^*`$ for the first $`a`$ and final $`m`$ uses, and write
$$
 \ell=\log(n/m)/B,\qquad
 s_i=\max(m,\lfloor(n-a)e^{-i\ell}\rfloor),\qquad 0\le i\le B .
$$
Delete repeats, retaining $`s_0=n-a`$ and the final $`m`$. Return a full packet after each prefix of length $`n-s_i`$ for the distinct $`s_i>m`$, at most $`B`$ packets. The unlagged intervals have length $`h_i=s_i-s_{i+1}`$, ratio $`\rho_i=h_i/s_i`$ and log length $`\ell_i=\log(s_i/s_{i+1})`$, now indexing distinct points. For $`m<t\le n-a`$ let $`S(t)`$ be the smallest grid point at least $`t`$. It represents the most recent packet if there were no lag. With lag use $`\widetilde S(t)=S(t+m)`$ when $`t+m\le n-a`$. Before the first receipt use $`q=Q`$. All other prefix uses after receipt use the active row mixture
$$
 \delta=q/Q-1=k(\widehat y_t),\qquad
 \widehat y_t=\operatorname{clip}\!\left(\frac{x_{\widetilde S(t)}}{\widetilde S(t)},
            \left[-\frac{R_t}{\sqrt t},\frac{R_t}{\sqrt t}\right]\right),
 \qquad R_t=L_1\sqrt{\log(2+\min(H,t))}.                              \tag{21}
$$
Use $`\widehat y_t=0`$ in the initial wait. Here $`x_t`$ is the prescribed-law score of [L, §6], starting at $`x_n=(nC-R)/\sigma`$ for a target $`R=\log(M/d)`$, not the posterior score of a realized code. It can be reconstructed up to the packet's timestamp by the encoder. Equation (21) is of the form [L, (12)] with normalized signal $`\sqrt t\,\widehat y_t`$; it is feasible after choosing the fixed $`m_0`$ large. There is no extra reverse label cost: on receipt of the first packet a label of the early prefix as in [L, §6] can be computed from it.

**Quadratic cost under a prescribed policy.** Use the base function of [L, §3], denoted here by $`F_{\rm base}`$. For scalars $`u,v`$ put
$$
 \mathcal B(u,v)= f(u)-\langle a(u),k(v)\rangle+f(v)
                = f(u)-f(v)-f'(v)(u-v).
$$
Indeed $`f'(v)=\langle a(1),k(v)\rangle`$ by the two half-line formulas. Hence $`0\le\mathcal B(u,v)\le C_1(u-v)^2`$. Keeping the quadratic rather than bounding it by the squared error in [L, (13)] yields
$$
 F_{\rm base}(t,x_t)-E_q F_{\rm base}(t-1,x_t+\xi_q)
   \le \frac{K_t(x_t)}{\sigma}\mathcal B(x_t/t,\widehat y_t)
           +C_1 t^{-2}(1+\log t)^{p_0}P_0(x_t/\sqrt t).                \tag{22}
$$
In fact the leading term is exact up to this error: use the expansion [L, (11)] with row deficit zero and subtract it from the change under $`Q`$. It applies at all scores under (21), as explained in [L] after (13). The expected sum of the last terms in (22) is $`O(1/\sqrt n)`$ by [L, (14)]. The first $`a`$ uses and the wait of $`m`$ further uses also cost $`O(1/\sqrt n)`$ in the leading terms, since $`u^2\varphi(u)`$ is bounded and $`m/n\to0`$.

We evaluate first the **fresh** comparison using $`v_t=x_{S(t)}/S(t)`$ instead of $`\widehat y_t`$ in the cost function only, under the actual process (21). The initial score is taken in the range of the equality after (5). For an interval starting at $`s`$, of length $`h`$ with $`s-h\ge\eta s`$ for fixed $`\eta>0`$, define
$$
 \mathcal C_{s,h}=
 \sqrt s\, E\left[\sum_{t=s-h+1}^s
       K_t(x_t)\mathcal B(x_t/t,x_s/s)\ \bigg|\ \text{prefix at }s\right].
$$
For $`z=x_s/\sqrt s`$ and $`\rho=h/s`$ we have
$$
 \begin{aligned}
 \mathcal C_{s,h}&=\mathcal G(z,\rho)+O(s^{-c}) &&(|z|\le A_0),\\
 0\le\mathcal C_{s,h}&\le C_\eta \rho^2 e^{-c_\eta z^2} &&(\text{all }z).
 \end{aligned}                                                       \tag{23}
$$
The second bound holds as well with $`\mathcal B`$ replaced by the squared difference.

To prove the first bound, write $`t=s-j`$, $`u=j/s`$, $`Y=(x_t-x_s)/\sqrt s`$. The scaled cost summand is exactly
$$
 s^{-1}\,[J(u,Y)+\langle F(u,Y),p_*\rangle]
$$
with the tests of §3. For the actual process its expectation differs from the same expression with $`Y=\sqrt u Z`$ by $`O(s^{-1-c})`$ uniformly in the starting prefix. Indeed the increments before division by $`\sqrt s`$ are bounded with conditional means $`O(\log s/s)`$ and conditional second moments $`1+O(\sqrt{\log s/s})`$ throughout this interval. Replace the last increments first, one at a time, by independent standard normals, comparing conditional expectations of a smooth test convolved with the already replaced normals. Taylor through second order costs a total $`O((1+\log s)/\sqrt s)`$ times a bound on the first three derivatives, and smoothing bounded Lipschitz tests at width $`s^{-1/8}`$ still gives a power saving. Thus (9) kills the linear term because $`\langle p_*-a(z),p_*\rangle=0`$, and the same integration as in (16) gives the first line.

For the second line, conditional on the initial prefix,
$$
 E|x_t-x_s|^4\le C_\eta j^2,\qquad
 E[\varphi(x_t/\sqrt t)^2]\le C_\eta e^{-c_\eta z^2}.
$$
These follow from Azuma for bounded martingale differences and accumulated drift $`O_\eta(j\log s/s)\le C_\eta\sqrt j`$; for the second bound split at $`|x_t-x_s|=|x_s|/2`$. Since
$`x_t/t-x_s/s=(x_t-x_s)/t+x_s j/(st)`$,
Cauchy–Schwarz bounds the scaled summand for the square by
$`C_\eta e^{-c'_\eta z^2}j/s^2`$, absorbing polynomial factors of $`z`$. Summing proves (23).

**Averaging and rounding.** The grid ratios are bounded away from one in the sense $`\rho_i\le1-\eta`$ for some fixed $`\eta>0`$, since $`\ell`$ is bounded. Also
$$
 \sum_i p(\ell_i)\le B p(\ell)+O(1)=\mathcal D(H,B)+O(1).             \tag{24}
$$
Indeed $`\ell_i\le\ell+C_1/s_i`$ with constants depending only on an upper bound on $`\ell`$. For a repeated floor, use the last occurrence before the next distinct value. Since $`p'(x)=1-e^{-x}\le x`$ for $`x\ge0`$, the rounding excess is bounded by $`C_1\sum_i(\ell/s_i+1/s_i^2)=O(1)`$. For the first term sum the geometric reciprocals before deleting repeats (for untruncated points the floor costs a fixed factor); for the second use distinct positive integers. The change from $`\log(n/m)`$ to $`H`$ costs $`O(1)`$ by the derivative bound $`p'\le1`$.

For grid starts in (4) use (23), the equality case of (5) and the upper approximation after (18). Uniformly up to an arbitrarily small fixed $`\epsilon>0`$ this gives
$$
 \sqrt{n/s_i}\, E\mathcal C_{s_i,h_i}
 \le (\varphi_\varepsilon\Delta+\epsilon+o(1))p(\ell_i)
       +C_{\eta,\epsilon}s_i^{-c}.                                  \tag{25}
$$
To detail the truncation, for large $`|z|`$ the second line of (23) is bounded by $`\epsilon\rho_i^2 P_0(z)`$ after choosing a large cutoff; apply [L, (14)]. Near zero it is bounded by $`C_\eta\rho_i^2`$, and a smooth majorant of a sufficiently small interval has arbitrarily small integral in (5). On the remaining compact set use the finite family of test majorants for the normalized profiles. The probability of the compact set is $`O(\sqrt{s_i/n})`$ by [L, (14)], giving the indicated error for the first line of (23). Take $`K_0`$ sufficiently large after fixing these parameters to sum the power errors to $`o(1)`$.

For starts outside (4) the second bound of (23) and [L, (14)] give a cost at most $`C_1\rho_i^2`$ after averaging and scaling by $`\sqrt{n/s_i}`$. Their total is $`O(1+\ell\log H)=o(\mathcal D(H,B))`$. Indeed the log lengths of the upper and lower discarded ranges total $`O(1+\log H)`$, and the number of unrounded grid starts there, allowing a constant log margin, is $`O(1+(1+\log H)/\ell)`$. Use $`\rho_i^2\le\ell_i^2\le2\ell^2+C_1/s_i^2`$ and sum over distinct points. Here $`\mathcal D(H,B)`$ is comparable to $`H\ell`$ for bounded $`\ell`$ and tends to infinity. Hence, letting $`\epsilon\downarrow0`$,
$$
 \sqrt n\sum_{m<t\le n-a} E[K_t(x_t)\mathcal B(x_t/t,v_t)]
       \le(\varphi_\varepsilon\Delta+o(1))\mathcal D(H,B).             \tag{26}
$$
Replacing $`\mathcal B`$ by the squared difference in the left side gives $`O(\mathcal D(H,B))`$ by the second line of (23), (24), and $`\rho_i^2\le2p(\ell_i)`$.

**Delays and clipping.** For $`m<t\le n-a-m`$,
$$
 \sqrt n\sum_t E[K_t(x_t)(\widehat y_t-v_t)^2]=O(1),                  \tag{27}
$$
where the sum is over this range. To prove it set $`s=S(t)`$ and $`v=\widetilde S(t)`$. Then $`t\le s\le v\le C_1 t`$. First,
$$
 \sqrt n\, E\left[K_t(x_t)\left(\frac{x_s}s-\frac{x_v}v\right)^2\right]
      \le C_1(v-s)/t^2.
$$
Condition at $`v`$. As for (23), the change $`x_s-x_v`$ has fourth moment $`O((v-s)^2)`$ and the conditional second moment of the density is $`O(e^{-c x_v^2/v})`$. Expand the difference of the fractions, apply Cauchy–Schwarz, and average using [L, (14)] at $`v`$. To sum this estimate observe that $`v-s=S(t+m)-S(t)`$ is the sum of the jumps of the nondecreasing step function $`S`$ between $`t`$ and $`t+m`$. A jump of size $`s_i-s_{i+1}`$ just above $`s_{i+1}`$ is counted at most $`m`$ times with $`t\ge s_{i+1}/2`$, since $`t>m`$. Thus the sum is at most
$$
 C_1 m\sum_i (s_i-s_{i+1})/s_{i+1}^2\le C_2
$$
by bounded adjacent ratios and telescoping reciprocals. This summation is why one need not waste $`m`$ forward uses after every return.

Clipping $`x_v/v`$ in (21) changes it only if $`|x_v|/\sqrt v\ge R_t`$. The same conditional density estimate and [L, (14)] bound the extra squared cost after multiplying by $`\sqrt n`$ by
$$
 C_1 t^{-1}\left((2+H)^{-3}+(2+t)^{-3}\right)
$$
on choosing $`L_1`$ large. Indeed $`z^2e^{-c z^2}1_{\{|z|\ge R_t\}}`$ is bounded by $`C_2 P_0(z)`$ times the expression in parentheses. The tail rate $`c`$ can be fixed independently of $`L_1`$ by taking $`m_0`$ sufficiently large afterwards, as in [R, (27)], now on intervals of any fixed bounded time ratio. Summation proves (27).

Since $`f'`$ is Lipschitz,
$$
 |\mathcal B(u,w)-\mathcal B(u,v)|
 \le C_1\big(|u-v|\,|v-w|+|v-w|^2\big).
$$
Use this with (26), its squared version and (27), and Cauchy–Schwarz. Including the initial wait at cost $`O(1)`$ on the scaled level, the actual total satisfies
$$
 \sqrt n\sum_{t>m} E[K_t(x_t)\mathcal B(x_t/t,\widehat y_t)]
 \le(\varphi_\varepsilon\Delta+o(1))\mathcal D(H,B).                  \tag{28}
$$
The change $`O(\sqrt{\mathcal D(H,B)}+1)`$ is negligible. Set $`\widehat y_t=0`$ also before the first packet was sent in this display.

**Deterministic code without spoiling the constant.** Use the independent message trees of [L, §6] with initial iid word through first packet **receipt**, i.e. through $`a+m`$ uses. The first packet contains the early prefix, so it provides the same random-table label among at least $`(n/m)^2`$ labels once the table is chosen. Subsequent assignments are by slot, message, label and received transcript, using (21). For each label and message take an independent maximizing iid word for the final $`m`$ uses. Thus the true path averaged over the trees follows the prescribed process and the competitor compatibility bound of [L] is unchanged. The charge on the hard-test event for having at least $`d`$ competitors is $`O(n^{-1/2})`$ in expectation by [L, (4), (14)] at $`m`$.

Apply [L, (25)–(27)] with (22) in place of the rougher one-step bound there. The centered replacement error still has expected absolute size $`O(n^{-1/2})`$: the initial segment has length $`a+m`$ with remaining times comparable to $`n`$, the later bound in [L, (26)] uses $`1+\sqrt{\log(2+H)}`$ in its numerator by (21), and the early label collision estimate and suffix comparison are unchanged. Thus the expected message-average of the nonnegative losses in (22) plus the terminal comparison error, absolute centered error and interference charge is at most
$$
 \frac{\varphi_\varepsilon\Delta+o(1)}{\sigma\sqrt n}\,
                       \mathcal D(H,B)
$$
by (28), since the other contributions are $`O(n^{-1/2})`$. Take a realization with no larger average. For each fixed $`\epsilon>0`$ retain at least a fraction $`\epsilon/(1+\epsilon)`$ of the messages with losses at most $`1+\epsilon`$ times this bound. This is the same deletion as in [L], with the fraction changed to avoid a factor two. Keep the original controls and list all retained compatible messages whenever there are at most $`d`$. Each retained success is at least $`F_{\rm base}(n,x_n)`$ minus its loss.

Take $`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H-(1+2\epsilon)\Delta\mathcal D(H,B)`$ up to integer rounding of the size. The normal expansion of [L, §6] gives
$$
 F_{\rm base}(n,x_n)
 =1-\varepsilon+
 \frac{\varphi_\varepsilon}{\sigma\sqrt n}
       (1+2\epsilon)\Delta\mathcal D(H,B)+O(n^{-1/2}).
$$
This meets the target for large $`n`$. The fixed log cost of deletion is negligible. Let $`\epsilon\downarrow0`$ to obtain the matching upper bound on loss, proving (1). $`\square`$

**What the formula does not say.** The packets carry full prefix information; the leading constant for a fixed number of bits per opportunity is not derived here. The geometric schedule attains the optimum at the scale of (1), not necessarily at each finite blocklength. For order $`H^2`$ opportunities or more the bounded terms of the coding comparison still matter.
