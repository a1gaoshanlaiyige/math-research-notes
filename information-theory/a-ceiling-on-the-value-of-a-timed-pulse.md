# A ceiling on the value of a timed pulse
## The order of the sparse event-feedback gain, including one event

*Research draft. Candidate proof; no external review, formalization or priority claim. The companions used are [P, The price of row variance](the-price-of-row-variance-in-a-singular-channel.md), [L, How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), [R, How many times must the receiver speak?](how-many-times-must-the-receiver-speak.md), [G, A geometric schedule](a-geometric-schedule-for-full-feedback-packets.md), and [O, One ring can be worth a power of the logarithm](one-ring-can-be-worth-a-power-of-the-logarithm.md).*

> **导读**　一次回传，什么时候响由接收方临时决定。即使铃响时能带上全部观测历史、即使每一次没响都立刻被发送方知道，无时延时，消息数相对无反馈至多乘上 $`\log n`$ 的某个固定幂。只响一下、什么内容都不带，已经能做到同一个量级的**对数收益**。这里没有确定最佳幂次。
>
> 难点是沉默也在传递信息，而且接收方对下一步的预测一直在变。把每条消息在“以后都不响”的分支上准备的整段计划列出来，就可以跨许多时间尺度一次算账。计划有时非常大，不能先验地当作有界控制。下面截掉过大的部分，再用接收方逐步识别这些异常计划所需的代价把它们补回来。

### 1. Statement and models

Fix a finite discrete memoryless channel $`W`$ without input constraint and discard impossible outputs. All positive entries in each column $`y`$ equal a common $`w_y`$. Write $`C`$ for capacity and $`Q>0`$ for the unique maximizing output law. Use natural logarithms and put
$$
 A(y)=\log(w_y/Q_y)-C,\quad QA=0,\quad V=QA^2=\sigma^2>0.
$$
Every row has $`W_i A\le0`$. In real $`L^2(Q)`$ let
$$
 K=\operatorname{cone}\{W_i/Q-1:W_i A=0\},\quad
 a=-A^2/(2\sigma),\quad f(z)=\tfrac12\|\Pi_K(za)\|^2,\quad
 c_*=\max(f(1),f(-1))>0,\quad \Delta=(f(1)+f(-1))/2 .
$$
Projection is metric. Thus $`f`$ is quadratic on each half-line and its standard Gaussian average is $`\Delta`$. No nonlattice or symmetry hypothesis is needed.

A uniform message is transmitted in exactly $`n`$ forward uses, with list size at most $`d\ge1`$ and error at most $`\varepsilon`$, maximal or average. Write $`M_0`$ for optimal message count without feedback. Allow the receiver, **after** observing each output, to send a return event or stay silent, as a function of its output prefix. At most $`B`$ events on every path. With lag $`0\le m\le n`$, the decision after use $`i`$ becomes visible before use $`i+m+1`$, including a decision not to send. In the pulse model no payload is sent. In the packet model each event can carry the whole output prefix. Denote the resulting optima by $`M_{\rm pulse}`$ and $`M_{\rm event}`$, respectively. Put
$$
 H=\log\frac{n+1}{m+1}.
$$

**Theorem.** There is a constant $`C_1`$ such that for all $`B\ge1`$,
$$
 \boxed{\displaystyle
 \log(M_{\rm event}/M_0)\le C_1\big[1+B\log(1+H/B)\big].}             \tag{1}
$$
In particular whenever $`H\to\infty`$ and $`1\le B=o(H)`$,
$$
 (2c_*-o(1))B\log(H/B)
 \le\log(M_{\rm pulse}/M_0)\le\log(M_{\rm event}/M_0)
 \le O(B\log(H/B)).                                                   \tag{2}
$$
The left inequality is [O, (2)] for deterministic maximal error. The upper bound allows independent random tapes and average error. Constants may depend on $`W`$ and a compact subinterval of $`(0,1)`$ containing $`\varepsilon`$, but not on $`d,n,m,B`$. Timing entropy is **not** charged. Forward blocklength is neither random nor allowed to decrease after a pulse.

With one event and no lag, the gain in message count is between two positive powers of $`\log n`$ for large $`n`$. By [O, (1)], booking the time in advance only permits a constant factor, even with full payload. For $`B=o(H)`$ the ratio of the gains in (2) to the full feedback gain on the log-message scale goes to zero. The bounds do not identify the optimal constant in (2).

For the converse, grant immediate returns with full payload up to use $`n-m`$, and no decisions thereafter. This can simulate the lagged protocol. Fix the random tapes for an average-success converse. We can work at the optimal deterministic average size of this enlarged model, denoted $`M`$, since [P] puts the maximal and average no-feedback baselines within a bounded log ratio. Define
$$
 G=\log(M/M_0),\qquad \phi_\varepsilon=\varphi(\Phi^{-1}(\varepsilon)),
 \qquad [Z]=\sqrt n\,E Z/\phi_\varepsilon ,
$$
where $`\Phi,\varphi`$ denote the standard normal distribution function and density. By [P] and [L, cutoff model],
$$
 \log(M_0/d)=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+O(1),\qquad
 0\le G\le\Delta H+O(1).                                               \tag{3}
$$
It suffices to prove $`G=O(B\log(H/B))`$ along all sequences in (2). Indeed otherwise a sequence violating (1) by unbounded factors must have $`H\to\infty`$ and $`B/H\to0`$ by (3). All estimates below are in this sparse regime.

### 2. Charging a signed prediction against energy

Time $`t`$ is the number of forward uses **remaining**. It decreases. Let $`\mathcal F_t`$ be the output prefix through use $`n-t`$, with events determined by that prefix. Write $`E_t`$ for conditioning on $`\mathcal F_t`$. The actual next input $`I_t`$ is known if the message is included. For the predictive output law $`q_t=E_t W_{I_t}`$ set
$$
 \delta_t=q_t/Q-1,\qquad b_t=-q_t A,\qquad
 r_t=\langle a,W_{I_t}/Q-1\rangle,\qquad \bar r_t=E_t r_t=\langle a,\delta_t\rangle .
$$
In particular $`r_t`$ is bounded and $`\bar r_t`$ need not be constant even during silence. By singularity all compatible messages have equal posterior weight. Use the score $`x_n=(nC-\log(M/d))/\sigma+\theta_0`$ with the bounded translation from [R, §2], and update it by
$$
 x_{t-1}=x_t+\xi_t,\qquad
 \xi_t=\frac{A(Y_t)-\log(q_t(Y_t)/Q(Y_t))}{\sigma},
 \qquad z_t=x_t/\sqrt t ,
$$
where $`Y_t`$ is the output at this step. Only positive $`q_t`$ entries are sampled.

Take the nonnegative deficits $`d_t=U_t(x_t)-E_t U_{t-1}(x_{t-1})`$ of [R, (3)–(4)]. The upper barrier applies because the last $`m`$ uses are open-loop given the message and the preceding prefix. By the same telescoping as [G, (3)],
$$
 \sigma\sum_{t>m\vee m_0}[d_t]\le\Delta H-G+O(1).                    \tag{4}
$$
Here $`m_0`$ is fixed. Stop at the first exit from $`|z_t|\le\sqrt{\lambda\log t}`$ with the fixed $`1<\lambda<5/4`$ of [R], using only times down to
$$
 S=\max(m,m_0,\lceil H^{K_0}\rceil).
$$
Take the fixed $`K_0`$ sufficiently large. We have $`S<n`$ eventually and $`\log(n/S)=H-O(1+\log H)`$, with the discrepancy understood in absolute value. Write $`L_t`$ for the indicator of **no exit through the state at $`t`$**, including that state, and use the weights
$$
 K_t=t^{-1/2}\varphi(z_t),\qquad
 \omega_t=L_t K_t,\qquad T_t=K_t z_t/\sqrt t .
$$
All sums over steps without other limits run from $`n`$ down through $`S+1`$.

We will prove
$$
 \begin{split}
 X&=\sum_t[\omega_t(\|\delta_t\|^2+b_t)]\le C_1 H,\\
 G&\le C_1(1+\log H)+\sum_t[L_t T_t r_t]-c_0 X
 \end{split}                                                          \tag{5}
$$
for a fixed $`c_0>0`$. This is a bound on the gain itself, not on its ratio to $`H`$.

First, on the running window,
$$
 \sigma d_t\ge K_t\left\{\frac{f(z_t)}t
     -\frac{z_t}{\sqrt t}\bar r_t+c_0(\|\delta_t\|^2+b_t)
     -C_1 t^{-1-\beta}\right\}                                       \tag{6}
$$
for some $`\beta>0`$. Indeed in [R, (7) minus (8)] the term under $`Q`$ gives $`K_t f(z_t)/t`$ after multiplying by $`\sigma`$; positive heat slack absorbs the polynomial-profile Taylor remainder, by [R, (6)] or [P, (6)] for the small-lag branch. For a suitable $`\beta>0`$ the three space derivatives of the unclipped barrier there, evaluated at $`(t-1,x_t)`$, are respectively
$$
 K_t(1+O(t^{-\beta})),\qquad
 K_t(-z_t+O(t^{-\beta}))/\sqrt t,\qquad
 O(K_t(1+\log t)^p/t).
$$
This follows from the strict window inequalities in [R, §2]. The barrier is below one there and clipping at the next step can only help. Use $`D(q_t\Vert Q)\ge c\|\delta_t\|^2`$ for the drift, absorb the moment errors involving $`\|\delta_t\|^2+b_t`$, and use Young's inequality on the remaining errors linear in $`\|\delta_t\|`$. This proves (6), decreasing $`\beta`$ if necessary. Constants $`C_1,c,p`$ in estimates may change from line to line.

### 3. Heat estimates including random endpoints

Here we record the precision of the heat approximation needed in the proof. In particular this avoids treating the decoder's score process as an actual Gaussian bridge. Put
$$
 J_t=K_t+t^{-3/4}(1+z_t^2)^{-2}.
$$
At any output stopping time $`\tau`$ between $`n`$ and $`S`$, stopped also at exit, we have $`[J_\tau]\le C_1`$. This is [G, (6)] iterated with (4): the multiplicative factors have bounded product, and the sum of the additive terms in brackets is bounded by $`C_1 S^{-\alpha}(1+\log S)^p(1+H)`$ for some $`\alpha>0`$. Killing at exit therefore costs at most
$$
 [1_{\{\text{exit by }S\}} K_{\rm exit}(1+|z_{\rm exit}|)^p]
   \le C_1 S^{1/4-\lambda/2}(1+\log S)^{p+3}                          \tag{7}
$$
for any fixed power $`p`$, by the ratio to $`J`$ outside the window. By increasing $`K_0`$, all power-small errors below can be made smaller than $`H^{-10}`$, including after summing over $`O(H)`$ blocks when needed.

For a deterministic end $`v\ge S`$ and a smooth function $`h`$ with polynomial growth through derivative four, consider on $`t\ge v`$
$$
 F_t=K_t E_Z h\!\left(\sqrt{v/t}\,z_t+\sqrt{1-v/t}\,Z\right),
 \qquad Z\sim N(0,1).
$$
The underlying function of $`(t,x)`$ is the heat extension of $`K_v(x)h(x/\sqrt v)`$, by completing the Gaussian square. Bounds for its space derivatives of order $`j\le4`$ are $`C_1 t^{-j/2}K_t(1+|z_t|)^p`$; time derivatives count twice. We may also multiply the growth bounds for $`h`$ by any fixed power of $`H`$ used below, multiplying derivative and error bounds accordingly. Without that multiplier,
$$
 L_t\,|E_t F_{t-1}-F_t|
 \le C_1 L_t(1+\log t)^p(t^{-3/2}K_t+t^{-1/2} d_t) \quad(t>v).       \tag{8}
$$
To verify (8), Taylor expand as in [G, (7)]. The mean increment is $`O(b_t+\|\delta_t\|^2)`$, the second moment differs from one by $`O(\|\delta_t\|)`$, and $`t^{-1}\|\delta_t\|\le t^{-3/2}+t^{-1/2}\|\delta_t\|^2`$. The strict bound [R, (4)] gives $`K_t(\|\delta_t\|^2+b_t)\le C_1(d_t+K_t z_t^2/t)`$ on this window. For the remainder, the Gaussian ratio at an intermediate shifted point costs at most $`C_1\exp(C_1\sqrt{\log t/t}\,|\xi_t|)`$, with polynomial factors in $`1+|\xi_t|`$. Uniform conditional exponential moments at a sufficiently small parameter follow from the finite formula for $`\xi_t`$, even as positive entries of $`q_t`$ tend to zero.

Summing (8) in brackets costs $`O(S^{-1/2}(1+\log S)^p(1+H))`$ by (4) and the bound on $`J`$. By (7) the estimate also applies, with the stated power-small total error, to the sum of **absolute conditional drifts** of $`L_t F_t`$. Consequently all bounded predictable multipliers of norm at most one, including restriction to stochastic intervals, are permitted in this drift sum. In particular
$$
 \sum_t[|E_t\omega_{t-1}-\omega_t|]
  +\sum_t[L_t\sqrt t\,|E_t T_{t-1}-T_t|]\le H^{-10}.                 \tag{9}
$$
For the second assertion note that $`T_t`$ is the negative space derivative of the heat kernel. Its derivative bounds in (8) carry an extra factor $`t^{-1/2}`$. There is **no** killing in the next value of $`T`$ in (9).

For each deterministic $`v\ge S`$ this gives
$$
 [\omega_v h(z_v)]
  =[K_n] E_Z h\!\left(\sqrt{v/n}\,z_n+\sqrt{1-v/n}\,Z\right)
    +O(H^{-10}).                                                       \tag{10}
$$
In particular $`[\omega_v]\le C_1`$ and
$$
 [\omega_v(1+z_v^2)1_{\{|z_v|>u\}}]\le C_1 e^{-c u^2}+O(H^{-10}),
 \qquad
 \sum_t[\omega_t f(z_t)]/t=\Delta\log(n/S)+O(1).                      \tag{11}
$$
For the first claim majorize the tail by a smooth cutoff of transition width one times $`1+z^2`$, with uniform polynomial bounds. For the second, smooth $`f`$ at width $`H^{-3}`$, at cost $`O(H^{-3})(1+|z|)`$ pointwise and with only polynomial factors in $`H`$ in (8)–(10). The Gaussian expectation of $`f`$ differs from $`\Delta`$ by $`O(\sqrt{v/n})`$, by coupling to $`Z`$ and the at-most-linear growth of $`f'`$. Also $`[K_n]=1+O((1+H)/\sqrt n)`$ by (3). This proves (11). Summing (6) on running paths, using (4) and (11), gives the second inequality of (5). For the first, use [R, (4)] and $`\sum_t [\omega_t z_t^2]/t=O(H)`$ from (10).

We will repeatedly use a stopped form of (11). Partition the steps into deterministic blocks starting at $`s`$ and ending at the state $`v=\max(\lceil s/2\rceil,S)`$, proceeding from $`n`$ to $`S`$. There are $`O(H)`$ blocks. For any stopping time $`\tau`$ in that block, including either endpoint,
$$
 [\omega_\tau(1+z_\tau^2)1_{\{|z_\tau|>u\}}]
       \le C_1 e^{-c u^2}+O(H^{-10}).                                \tag{12}
$$
On $`|z_s|\le u/2`$ this follows pointwise from comparison to $`\omega_s`$, since $`t`$ stays comparable to $`s`$. On $`|z_s|>u/2`$, apply optional summation of (8) with killing, restricted to this starting event, to the test $`h(z)=1+z^2`$ at the deterministic end $`v`$. The extension divided by $`K_t`$ lies between $`(1+z_t^2)/2`$ and $`2(1+z_t^2)`$ throughout the block. Now use (11). If raw $`K`$ on a just-exiting path is included, (7) pays for it.

### 4. Runs of silence

Fix parameters
$$
 0<\eta<1,\qquad R=L\sqrt{\log(H/B)},\qquad L\ge1 .
$$
We choose $`\eta`$ small and then $`L`$ large. In particular $`R\to\infty`$ and $`R=O_L(\sqrt{\log H})`$. A bound $`C_1 H e^{-c\eta^2 R^2}`$ with fixed $`c>0`$ is at most $`C_1 B`$ for large enough $`L`$. Only finitely many such choices will be needed.

In each deterministic block use steps up to and **including** the first event-producing step, if any, stopping also at exit. Call these the prefix steps. The set of prefix steps is predictable in the output filtration: we ask whether there has already been an event in the block and whether exit has occurred. All other running steps are suffix steps.

The sum in (5) over suffix steps is at most
$$
 c_0 X/4+C_1 R^2 B .                                                  \tag{13}
$$
Indeed replace $`r_t`$ by $`\bar r_t`$ and use Young's inequality, leaving the sum of $`[\omega_t z_t^2 1_{\rm suffix}]/t`$ to bound. The part $`|z_t|>R`$ costs $`O(B)`$ by (11). For the remaining part it suffices to show that the sum of $`[\omega_t 1_{\rm suffix}]/t`$ is $`O(B)`$. In each block propagate the weight from just after its first event to any later deterministic step within the block using (9). More precisely if $`\tau`$ is the first event's endpoint or the block end, stop there or at the step in question, whichever comes first. The condition that the event has occurred by that step is known at this stop. Thus the expected weight for that condition is bounded by the weight at the first event on paths with an event, plus the block's absolute drift error. The sum of $`1/t`$ per block is bounded. Summed across blocks the event weights are at most $`C_1 B`$: each is nonnegative and all are among the weights at the first through $`B`$-th events, each a stopping time padded at $`S`$ if absent, with bounded bracket by (9).

Join consecutive prefix stretches **across** block boundaries whenever the preceding block had no event and there is no exit. End a run at the first event, exit or $`S`$. After an event begin another run only at the next block start, if still running. Even if the event is at the last step of a block we split there. There are at most $`B+1`$ runs. For their start and end states, counted with multiplicity,
$$
 \left[\sum_{\rm endpoints} K_t(1+|z_t|)\right]\le C_1 R B .          \tag{14}
$$
Here the ends include the state just **after** the last step. The total weight is $`O(B)`$ as above by enumerating the successive starts and ends as stopping times and using (7), (9). For the part above $`R`$, there is at most one start and one end per block assigned to that block; use (12) for the first event, exit or end and for the start, then (7) at exit. These estimates use the **pathwise** event budget.

### 5. A bounded plan that spans many scales

Fix a run. Conditional on its starting prefix and the hidden message, the sender has a definite input plan all the way to $`S`$ on the branch where **no further events occur**. The plan can be completed arbitrarily on impossible histories. Up to and including the next event-producing step, all its entries agree with the actual inputs. This is true even though the absence of an event can convey information.

In each deterministic block of the plan keep the $`r_t`$'s through the first time their signed partial sum, measured from the block start, exceeds $`R\sqrt s`$ **in absolute value**. Replace the later entries of that block by zero. Restart the truncation, not the plan, at the next deterministic block. Write $`D_t\in\{0,1\}`$ for the flag that the threshold has already been crossed in the current block, and $`r_t^\circ=(1-D_t)r_t`$ for the retained entry on a prefix step. The flag is known before the letter if the message is given. The terminal flag includes any crossing on the last prefix step, before any reset.

On the branch of continued silence let $`P_t`$ denote the sum of all retained entries still scheduled from $`t`$ down through $`S+1`$, and $`P^-_{t-1}=P_t-r_t^\circ`$. Every retained partial sum in a block is bounded by $`R\sqrt s+C_1`$ in absolute value. A remainder of such a sum is bounded by twice this, and the square roots of the starting times of later blocks form a geometrically summable sequence. Hence
$$
 |P_t|+|P^-_{t-1}|\le C_1 R\sqrt t .                                   \tag{15}
$$
The second variable is determined **before** the letter given the message and prefix. It equals the next $`P_{t-1}`$ on continuation, even across a block boundary; at an end it refers to the old hypothetical branch. By summation by parts over a run from $`s_0`$ to the state $`v_0`$,
$$
 \sum_{\rm run} T_t r_t^\circ
 =T_{s_0}P_{s_0}-T_{v_0}P^-_{v_0}
       +\sum_{\rm run} P^-_{t-1}(T_{t-1}-T_t).                       \tag{16}
$$
The endpoints cost $`O(R^2B)`$ in brackets by (14)–(15). Charging endpoints on every deterministic block instead would lose the result for very sparse feedback.

We show the last sum across all runs costs $`o(1)`$ **in signed expectation**. For brevity put $`\sum_{\rm pre}[Z_t]=\sum_t[1_{\{\text{prefix step}\}} Z_t]`$. In the conditional expectation of a summand, the product of the means costs $`o(1)`$ by (9) and (15). For the covariance define
$$
 P'(Y_t)=E_{t-1}P^-_{t-1},\qquad v_t=\operatorname{Var}_t(P'(Y_t)).
$$
For each deterministic block, with the sum restricted to its prefix steps,
$$
 \sum_{\rm pre}[K_t v_t]\le C_1 R^2 s^{3/2}(1+\log s)^p .            \tag{17}
$$
In fact, writing $`\bar P_t=E_t P_t`$ gives
$$
 v_t=E_t(P')^2-(\bar P_t-E_t r_t^\circ)^2
      \le E_t(P')^2-\bar P_t^2+C_1 R\sqrt s .
$$
Multiply by $`K_t`$ and replace $`K_t`$ inside the first expectation by $`K_{t-1}`$, at cost at most $`C_1 R^2s K_t(1+\log t)^p/\sqrt t`$, since $`E_t|K_{t-1}-K_t|`$ is bounded by $`C_1 K_t(1+\log t)^p/\sqrt t`$ by Taylor as in (8). Telescope up to the first event, exit or block end. The interior means agree because continuation is determined by the new prefix. The terminal squared mean costs $`O(R^2s)`$ in brackets by (7), (9), (15); use $`[\omega_t]\le C_1`$ on the other errors. This proves (17).

The covariance uses
$$
 T_{t-1}=T_t+\partial_x T(t,x_t)\xi_t
     +O_{L^2(q_t)}\big(K_t(1+\log t)^p/t^{3/2}\big),\qquad
 |\partial_x T(t,x_t)|\le C_1 K_t(1+\log t)^p/t .                    \tag{18}
$$
The notation for the remainder bounds its conditional root-mean-square. This follows from the same derivative and exponential moment estimates as (8). The part pairing $`P'`$ with $`A(Y_t)`$ has conditional covariance in absolute value at most $`C_1 R\sqrt t\, b_t`$: restore $`P^-_{t-1}`$ and condition also on the message, using $`W_{I_t} A\le0`$ and (15). The log-likelihood part has covariance at most $`C_1\sqrt{v_t}\|\delta_t\|`$, since $`E_t\log^2(q_t(Y_t)/Q(Y_t))\le C_1\|\delta_t\|^2`$ by Taylor near $`Q`$ and compactness elsewhere.

Thus the total covariance cost is at most
$$
 C_1 R \sup_{t\ge S}\frac{(1+\log t)^p}{\sqrt t}\,X
 + C_1\left(\sum_{\rm pre}
    [K_t v_t]\frac{(1+\log t)^{2p}}{t^2}\right)^{1/2}(X+C_1 H)^{1/2}
 =o(1).                                                              \tag{19}
$$
Indeed (17) bounds the sum inside the square root by $`C_1 R^2(1+\log S)^{3p}/\sqrt S`$ after geometric summation. Here $`X=O(H)`$ and $`K_0`$ was chosen large. We conclude that
$$
 \sum_{\rm pre}[T_t r_t^\circ]\le C_1 R^2 B+o(1).                     \tag{20}
$$

### 6. How often the truncation matters

In each block let $`p_t=E_t D_t`$ on prefix steps. At the terminal state $`\tau`$ of its prefix stretch let $`p_\tau`$ denote the conditional probability of the terminal flag before reset. On blocks not entered take the terminal contribution as zero. Define
$$
 Y=\sum_{\rm blocks}[1_{\{\text{entered}\}} K_\tau p_\tau].
$$
We claim
$$
 Y+\sum_{\rm pre}[K_t p_t]/t
       \le C_1 X/R^2+C_1 H e^{-cR^2}+o(1).                            \tag{21}
$$
The constants here are independent of $`\eta,L`$. We prove the estimate uniformly for an endpoint at the end of the prefix stretch or stopped earlier at any given deterministic step of its block. Projecting the flag back onto the message changes no weighted expectation there.

If the threshold has been crossed by this endpoint, one of the following has occurred before or at that endpoint, in this block:

1. The sum of $`\|\delta_t\|^2`$ on its prefix steps reached $`c_2 R^2`$ for a small fixed $`c_2>0`$.
2. A partial sum of $`r_t-\bar r_t`$ on its prefix steps exceeded $`R\sqrt s/2`$ in absolute value.

This follows by Cauchy–Schwarz and $`|\bar r_t|\le\|a\|\|\delta_t\|`$. For the first alternative start a counter at zero, add $`\|\delta_t\|^2/(c_2 R^2)`$ on each prefix step and cap the total at one. Its increment is known before that letter. The indicator of reaching the level is bounded by the final counter. In expectation with weight $`\omega`$ at the stopped endpoint, telescope the product of weight and counter. The cost is at most the sum of $`[\omega_t\|\delta_t\|^2]/(c_2 R^2)`$ in the block plus the sum of absolute drift errors in (9), since the new counter is predictable and bounded by one. This avoids multiplying a per-stop error by the number of forward uses.

For the second alternative, $`r_t-\bar r_t`$ is the difference of two innovations of $`a(Y_t)`$, in the output filtration and in that filtration augmented by the message. In both filtrations the prefix-step restriction is predictable. Conditional on the starting prefix, the probability of the second alternative is at most $`C_1 e^{-c R^2}`$ by the maximal bounded-increment martingale inequality in each filtration. This probability bound alone would not suffice in brackets. But for $`|z_s|\le c_3 R`$ and an endpoint in the block, the ratio $`K_\tau/K_s`$ is bounded by $`C_1 e^{c_3^2 R^2/2}`$. Choose $`c_3`$ small. On $`|z_s|>c_3 R`$, propagate $`\omega`$ from the block start to the stopped endpoint using (9) restricted to this starting event, and apply (11). The discrepancy between raw and killed weights at exit costs (7).

This proves a bound per block by its energy divided by $`c_2 R^2`$, plus $`C_1 e^{-cR^2}`$ and power-small errors. It applies to the terminal term and dominates the running term at each deterministic step by stopping there or at the earlier end, with nonnegative extra terms. The sum of $`1/t`$ in the block is bounded, proving (21). In particular
$$
 Z_0=\sum_{\rm pre}[K_t z_t^2 p_t]/t
 \le C_1\eta^2 X+C_1 R^2 B+o(1).                                    \tag{22}
$$
To see this split at $`|z_t|=\eta R`$, use (21) on the inner part and (11) on the outer. For the inner error $`R^2 H e^{-cR^2}`$ it suffices that $`H e^{-cR^2}\le B`$. The $`o(1)`$ in (21) here and below can be taken $`O(H^{-8})`$ by (7), (9)–(11). The coefficient of $`\eta^2 X`$ is independent of $`\eta,L`$.

### 7. Paying for posterior recognition of the exceptional plans

Even when $`p_t`$ is small, simply bounding $`D_t r_t`$ by the flag times a constant would give a factor $`\sqrt t`$ too much. We need the cost of changes in the receiver's conditional probability of the flag. Put
$$
 \theta=R^{-2},\quad g(u)=u^{1+\theta},\qquad
 p'=E_{t-1}D_t,\qquad e_t=E_t g(p')-g(p_t)\ge0
$$
on a prefix step. Eventually $`0<\theta<1`$. The probability at the next state, including at a terminal endpoint before reset, is at least $`p'`$ by monotonicity of the flag. Note $`p'`$ concerns the **old** flag after learning one more letter.

For $`0\le u,v\le1`$ the convexity remainder of $`g`$ at $`v`$ is at least $`\theta(u-v)^2/(2(u+v)^{1-\theta})`$, with zero understood at $`u=v=0`$, by integrating $`g''`$ on the segment. Consequently
$$
 \operatorname{Var}_t(p')\le C_1 e_t/\theta,\qquad
 |E_t(D_t r_t)-p_t\bar r_t|^2\le C_1 p_t^{1-\theta}e_t/\theta .       \tag{23}
$$
For the latter, the difference is $`E_t[(p'-p_t)a(Y_t)]`$. Apply Cauchy–Schwarz with the indicated denominator and $`E_t(p'+p_t)^{1-\theta}\le(2p_t)^{1-\theta}`$. This also covers $`p_t=0`$.

We next prove
$$
 \sum_{\rm pre}[K_t e_t]\le 2Y+o(1).                                 \tag{24}
$$
Expand $`g(p')`$ at $`p_t`$ as the sum of $`g(p_t)`$, $`g'(p_t)(p'-p_t)`$ and a nonnegative remainder of conditional mean $`e_t`$. Multiply by $`K_{t-1}`$ and condition on $`\mathcal F_t`$. For the constant term use the raw heat drift estimate (8) with $`h=1`$. The remainder contributes at least
$$
 0.9 K_t e_t-C_1 K_t e^{-c t^{1/4}} .
$$
Indeed the ratio $`K_{t-1}/K_t`$ is uniformly $`1+o(1)`$ on $`|\xi_t|\le t^{1/4}`$ in the running window, the remainder is uniformly bounded, and the complementary event has the stated exponential tail.

For the linear term use $`|g'|\le2`$ and the analogue of (18) for $`K`$ itself: the derivative is bounded by $`C_1 K_t(1+\log t)^p/\sqrt t`$ and the conditional root-mean-square Taylor remainder by $`C_1 K_t(1+\log t)^p/t`$. The covariance of $`p'`$ with $`A(Y_t)`$ is bounded by $`2b_t`$, by restoring the old flag and conditioning on the message as in §5. For the likelihood term and remainder use (23). The linear contribution is therefore bounded in absolute value by
$$
 \begin{split}
 &C_1 K_t(1+\log t)^p\left\{\frac{b_t}{\sqrt t}
    +\sqrt{\frac{e_t}{\theta}}\left(\frac{\|\delta_t\|}{\sqrt t}+\frac1t\right)\right\}\\
 &\quad\le 0.3K_t e_t+
 C_1 K_t(1+\log t)^{2p}
       \left\{\frac{b_t}{\sqrt t}+\theta^{-1}
          \left(\frac{\|\delta_t\|^2}t+\frac1{t^2}\right)\right\}.
 \end{split}                                                          \tag{25}
$$
The last term costs $`o(1)`$ in summed brackets by (5), (10) and the cutoff $`S`$. The same is true of the raw drift errors and exponential tails. Since the next flag probability is at least $`p'`$, telescope the resulting inequality for $`K_t g(p_t)`$ along the prefix of each block. Terminal terms are paid once, with $`g(p_\tau)\le p_\tau`$ and raw weight as in (21). This proves (24).

It follows from (21), (24) and the choice of $`R`$ that
$$
 \theta^{-1}\sum_{\rm pre}[K_t e_t]\le C_1 X+C_1 R^2 B+o(1).
$$
Also, for $`0\le p\le1`$,
$$
 p^{1-\theta}\le(H/B)^\theta(p+B/H)\le e(p+B/H)
$$
by splitting at $`B/H`$ and using $`L\ge1`$. Thus
$$
 \sum_{\rm pre}[K_t z_t^2 p_t^{1-\theta}]/t\le C_1 Z_0+C_1 B .
$$
By (23) and Cauchy–Schwarz, the flag contribution satisfies
$$
 \begin{split}
 \left|\sum_{\rm pre}[T_t D_t r_t]\right|
 &\le C_1\sqrt{X Z_0}
      + C_1\sqrt{(Z_0+B)(X+R^2 B+o(1))}\\
 &\le c_0 X/2+C_2 R^2 B+o(1).                                       \tag{26}
 \end{split}
$$
The first square root uses the predictable product $`p_t\bar r_t`$. For the last line use (22), choosing $`\eta`$ small enough that the constant times $`\eta X`$ is absorbed, and then $`L`$ large enough for the tail bounds. Mixed terms $`R\sqrt{B X}`$ use Young's inequality. No coefficient of the leading $`\eta X`$ depends on $`L`$.

Combining (5), (13), (20) and (26) gives
$$
 G\le C_1(1+\log H)+C_2 R^2 B .
$$
Since $`B\log(H/B)\ge\log H`$ for $`1\le B\le H/e`$ and $`R^2=L^2\log(H/B)`$, this proves (1), hence (2).

The run argument would fail if the plan could change at uncharged times because of new observations not represented by the event/absence history. Conversely it did not require the receiver to choose its return time in advance, did not bound the alphabet of the payload, and did not treat the posterior predictions as open-loop controls. It is this last distinction that makes the upper bound applicable even to a single event at an arbitrary stopping time.
