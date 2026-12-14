# A disk bound for one event
## A sharp-coefficient converse coupling the observed score to a hidden continuation

*Research draft. Candidate proof; no external review, formalization or priority claim. We use [P, The price of row variance](the-price-of-row-variance-in-a-singular-channel.md), [R, How many times must the receiver speak?](how-many-times-must-the-receiver-speak.md), and especially [U, A ceiling on the value of a timed pulse](a-ceiling-on-the-value-of-a-timed-pulse.md). The proof gives a numerical upper bound, not equality for arbitrary channels.*

> **导读**　一次回传能值多少？仅看响铃时的得分还不够。还有一个接收方未必看得见的量：如果铃声没响，这条消息原本准备在余下的时间里怎样发。把两者都按极值尺度归一化，能同时出现的部分受一个圆盘约束。得分越极端，隐藏计划就越难同样极端。
>
> 困难是检验一条未执行的计划。办法是从响铃前的若干尺度里，找一个得分不大的时刻，从那里沿着每条可能的消息假设继续沉默。若计划很大，要么能在接下来的观测中辨认出异常，要么中途必须响铃，或损失预测质量。三种情况分别计价。论证不要求每行都有正方差。

### 1. The bound

Fix a finite discrete memoryless channel $`W`$ without input constraints, and delete impossible outputs. All positive entries in each column $`y`$ equal a common $`w_y`$. Use natural logarithms. Let $`C`$ be capacity, $`Q>0`$ the unique maximizing output law, and put
$$
 A(y)=\log(w_y/Q_y)-C,\qquad QA=0,\qquad V=QA^2=\sigma^2>0 .
$$
Every row has $`W_i A\le0`$ and is active in the equality case. In real $`L^2(Q)`$ set
$$
 \begin{split}
 K&=\operatorname{cone}\{W_i/Q-1:W_i A=0\},\quad a=-A^2/(2\sigma),\\
 f(z)&=\tfrac12\|\Pi_K(za)\|^2,\quad
 c_e=f(e),\quad b_e=\sqrt{2c_e}\quad(e=\pm1),\quad
 \Delta=(c_++c_-)/2 .
 \end{split}
$$
Projection is metric. Assume $`\Delta>0`$, allowing one price to vanish. For $`\Delta=0`$ the full-feedback gain is already bounded on the log scale by [P]. There are no conditions on lattice structure, inactive rows or support of maximizing input laws.

Use exactly $`n`$ forward transmissions of a uniform message with list size at most $`d\ge1`$ and error tolerance $`\varepsilon`$. Let $`M_0`$ be the no-feedback optimum. Let $`M_1`$ allow one event, at any time determined by the receiver from its output prefix. The event carries the **entire** prefix. The sender learns immediately after each use whether there is an event and knows the payload if so. On every path at most one event is allowed. There is no charge in bits for time, silence or content.

**Theorem.** For either average or maximal error,
$$
 \boxed{\displaystyle
 \limsup_{n\to\infty}\frac{\log(M_1/M_0)}{\log\log n}
       \le \max_{e=\pm1}\left\{c_e+\sqrt{c_e^2+2c_{-e}}\right\}.}      \tag{1}
$$
The bound allows independent random tapes and is uniform in $`d`$ and in $`\varepsilon`$ on a compact subinterval of $`(0,1)`$. All constants may depend on the fixed channel and that interval. The same upper bound holds if only the time is observed.

The two prices in each term of (1) have different origins. A positive standardized score of size $`u\sqrt{\log\log n}`$ permits a new continuation with reward coefficient $`c_+ u^2`$. Cancelling an old continuation can contribute an additional $`b_-uv`$. What matters is that the available $`u,v`$ satisfy $`u^2+v^2\le2`$ to leading order, not separate extreme-value bounds on the two coordinates. For a negative score interchange the signs. Maximizing the resulting quadratic over this disk gives (1).

### 2. Normalization and the second cutoff

It suffices to use a deterministic code at the optimal average size, fixing the random tapes for a converse. The average and maximal no-feedback sizes differ by a bounded factor by [P]. Put
$$
 H=\log n,\qquad h=\log H,\qquad G=\log(M_1/M_0),\qquad
 [Y]=\frac{\sqrt n\,E Y}{\varphi(\Phi^{-1}(\varepsilon))},
$$
where $`\Phi,\varphi`$ are the standard normal distribution function and density. We use $`H=\log n`$ rather than $`\log(n+1)`$, an immaterial difference here. Time $`t`$ decreases from $`n`$ and denotes uses remaining. The output prefix at this point forms the filtration $`\mathcal F_t`$, with conditional expectation $`E_t`$. An event at state $`t`$ concerns the prefix just observed and affects the remaining $`t`$ inputs.

Use the actual predictive score of [U, §2], not a prescribed law. The next input is $`I_t`$ and its output is $`Y_t`$. With the bounded initial translation of [R, §2],
$$
 \begin{split}
 q_t&=E_t W_{I_t},\quad \delta_t=q_t/Q-1,\quad d_t^{\rm row}=-q_t A,\\
 r_t&=\langle a,W_{I_t}/Q-1\rangle,\qquad \bar r_t=E_t r_t=\langle a,\delta_t\rangle,\\
 x_n&=(nC-\log(M_1/d))/\sigma+\theta_0,\qquad
 x_{t-1}=x_t+(A(Y_t)-\log(q_t(Y_t)/Q(Y_t)))/\sigma,\\
 z_t&=x_t/\sqrt t,\qquad K_t=t^{-1/2}\varphi(z_t),\qquad
 T_t=K_t z_t/\sqrt t .
 \end{split}                                                         \tag{2}
$$
Conditional on the message and prefix the next row is fixed. By singularity the posterior is uniform over the compatible messages. Let $`d_t`$ denote the nonnegative barrier deficit in [U, (4)], distinct from the row deficit. Stop on first exit from $`|z_t|\le\sqrt{\lambda\log t}`$ with the fixed $`\lambda>1`$ of [R], let $`L_t`$ indicate no exit through the state $`t`$, and write $`\omega_t=L_t K_t`$. We use the two cutoffs
$$
                    S_0=\lceil H^{k_0}\rceil,\qquad
                    S=\lceil h^{k_1}\rceil ,
$$
with large fixed exponents. A step at $`t`$ goes from $`t`$ to $`t-1`$; sums run over $`t>S`$ unless otherwise specified. In estimates $`C_1,c,p`$ may change from line to line.

We first establish three facts on this longer range:
$$
 \begin{split}
 X&=\sum_{t>S}[\omega_t(\|\delta_t\|^2+d_t^{\rm row})]=O(h),\\
 \sum_{t>S}[\omega_t f(z_t)]/t&=\Delta\log(n/S)+O(1),\\
 G&\le o(h)+\sum_{t>S}\left\{[L_t T_t r_t]
   -[\omega_t(1-o(1))(D(q_t\Vert Q)+d_t^{\rm row})]\right\}.
 \end{split}                                                         \tag{3}
$$
All little-oh factors multiplying the nonnegative price in (3) are uniform. We also use the following heat rules on each of the ranges $`[S_0,n]`$ and $`[S,S_0]`$, with errors $`O(H^{-10})`$ and $`O(h^{-10})`$, respectively. Exponents can be raised by increasing the cutoff powers.

* The sum in brackets of the absolute conditional drifts of $`\omega_t`$ is bounded by the stated error. The same holds for the raw conditional drift of $`T_t`$ multiplied by $`L_t\sqrt t`$, and for that of $`K_t`$ multiplied by $`L_t`$. Killing at exit costs the stated error even with any fixed polynomial in $`|z_t|`$ at exit.
* The backward heat test at $`t\ge v`$ with deterministic endpoint $`v`$,
$$
       \omega_t E_Z\psi\!\left(\sqrt{v/t}\,z_t+\sqrt{1-v/t}\,Z\right),
                  \qquad Z\sim N(0,1),                               \tag{4}
$$
has the same absolute conditional drift bound for smooth $`\psi`$ with fixed polynomial growth through derivative four. Hence the Gaussian transition in (4) may be used successively for a fixed number of deterministic tests with bounded derivatives, including uniformly smooth moving cutoffs.
* On a deterministic block with ratio of starting to ending time at most two, at **any** output stopping time $`\nu`$ in that block,
$$
 [\omega_\nu(1+z_\nu^2)1_{\{|z_\nu|>v\}}]\le C_1 e^{-c v^2}
                                  +\text{the stated error}.           \tag{5}
$$
In particular $`[\omega_\nu]=1+o(1)`$ for a stopping time padded through both ranges, by the drift estimate and $`[K_n]=1+o(1)`$.

Here is why the extension to $`S`$ is legitimate. By [U, (4)] and [P],
$$
           \sigma\sum_{t>m_0}[d_t]\le \Delta H-G+O(1),\qquad G\ge0 .
$$
Use [U] first with event budget one and cutoff $`S_0`$. The proof of that bound actually gives, writing $`X_0`$ for the energy above $`S_0`$,
$$
      \sum_{t>S_0}[L_t T_t r_t]\le (3c_0/4)X_0+O(h),
$$
by [U, (13), (20), (26)] with fixed choices of parameters and $`c_0`$ from [U, (6)]. Integrating [U, (6)] and using [U, (11)] yields
$$
 \sigma\sum_{t>S_0}[d_t]\ge \Delta\log(n/S_0)+(c_0/4)X_0-O(h).
$$
Thus $`X_0=O(h)`$ and **the entire deficit budget below $`S_0`$ is $`O(h)`$**. The estimate of the stopped $`J`$ profile in [U, §3] now continues down to $`S`$ by iteration: at $`S_0`$ its normalized expectation on running paths is bounded, and the additive term on the second range is $`O((1+\log S)^p S^{-\alpha}(1+h))`$ for some fixed $`\alpha>0`$. The proofs of [U, (7)–(12)] apply on the second range with this smaller budget. Initializing a test from $`S_0`$ uses the first range with the test already propagated to $`S_0`$ by (4); its derivative bounds are uniform. The second range spans $`O(h)`$ logarithmic units. Thus smoothing $`f`$ at a negative power of $`h`$ on this range and using [U, (11)] above it gives the second identity of (3). The strict price [R, (4)] bounds the additional energy by the remaining deficit plus $`O(h)`$, proving the first identity. This argument also proves the heat rules.

Finally in [U, (6)] we can keep $`(1-o(1))(D(q_t\Vert Q)+d_t^{\rm row})`$ in place of $`c_0(\|\delta_t\|^2+d_t^{\rm row})`$. In that proof the first derivative is $`K_t(1+O(t^{-\beta}))`$, and the second derivative has error $`O(K_t t^{-1/2-\beta})`$ relative to its leading expression $`-K_t z_t/\sqrt t`$, for some $`\beta>0`$. Absorb the linear errors in $`\|\delta_t\|`$ by using only a vanishing fraction of the quadratic price, e.g. $`t^{-\beta/2}`$ after decreasing $`\beta`$. Remaining errors are $`O(K_t t^{-1-\beta'})`$ for some $`\beta'>0`$ after the heat slack absorbs the Taylor remainder. Integrate using the second identity in (3) and $`\log S=O(\log h)=o(h)`$. This proves (3).


### 3. Isolating the old continuation

Fix $`0<\alpha<1/2`$ and use deterministic blocks from $`s_j=\lfloor n(1+\alpha)^{-j}\rfloor`$ to $`s_{j+1}`$, ending at $`S`$ in the last block. The ratio of the endpoints is at most $`1+\alpha+o(1)`$; all subsequent constants marked by $`\alpha`$ may depend on this choice. Split the steps at the first event state $`\tau`$ if there is one before exit or the cutoff. The producing step is in the first run; the second run starts immediately, even inside a block. Both stop at exit or $`S`$. Allow an event at $`S`$ with empty second run. An initial event at $`n`$ is treated as an empty first run. Otherwise an absent event is padded at $`S`$ with its event indicator set to zero. Write $`\mathcal E`$ for an actual event at a running state in this range.

In either run the entire future input plan on continued silence is fixed given its starting prefix and the message. Complete impossible branches arbitrarily. In the first run this plan depends on the message alone. Use [U, §5] with
$$
                       R=M\sqrt h ,
$$
where $`M`$ is a large fixed constant. In each block of a plan retain the signed entries $`r_t`$ up to and including the first crossing of $`R\sqrt{s_j}`$ in absolute partial sum. Set subsequent entries of this block to zero, restarting at the next block and also on the new plan at the event. Within a block starting at the event, use the same deterministic threshold and count from that start. On a plan write $`D_t`$ for the hidden flag that a crossing has already occurred in the current stretch, $`r_t^\circ=(1-D_t)r_t`$, $`P_t`$ for the remaining sum of retained entries through the step at $`S+1`$, and $`P_{t-1}^-=P_t-r_t^\circ`$. Thus
$$
             |P_t|+|P^-_{t-1}|\le C_\alpha M\sqrt{t h}.               \tag{6}
$$
In a geometric sequence the square roots sum to a constant times the first one. The old continuation $`B_\tau`$ is $`P^-_\tau`$ for the first plan, with no restart at the event. Equivalently for **each** $`t`$ form $`B_t`$ from the first plan of the message, without any event. It is a deterministic function of $`t`$ and the message. In particular $`B_S=0`$.

Choose $`L`$ fixed and large, independently of $`M`$. On the second run use the coefficient
$$
                  \kappa=\frac{\operatorname{clip}(z_\tau,[-L\sqrt h,L\sqrt h])}{\sqrt\tau}.
$$
Outside it set the coefficient in the corresponding sums to zero. By (5) and a union bound over the $`O_\alpha(H)`$ upper and $`O_\alpha(h)`$ lower blocks, splitting a block at $`S_0`$ for this estimate if necessary,
$$
           [1_{\mathcal E}\omega_\tau(1+z_\tau^2)
              1_{\{|z_\tau|>L\sqrt h\}}]=o(h^{-4}).                   \tag{7}
$$
Here and below take the event time if in a given block or the corresponding clipped stopping time otherwise. The bound holds since $`H=e^h`$.

For the retained entries we claim
$$
 \sum_{t>S}[L_t T_t r_t^\circ]
   =-[1_{\mathcal E}\omega_\tau z_\tau B_\tau/\sqrt\tau]
      +\sum_{\rm post}[\omega_t\kappa r_t^\circ]+o(h).                \tag{8}
$$
The notation $`\sum_{\rm post}`$ includes the predictable second-run indicator inside the brackets. To see (8), sum by parts on the entire first run with test $`T_t`$, and on the entire second run with $`T_t-\kappa K_t`$. For a test $`U`$ on a run from $`s`$ to $`v`$ the identity is
$$
   \sum_{\rm run} U_t r_t^\circ
   =U_s P_s-U_v P_v^-+\sum_{\rm run} P_{t-1}^-(U_{t-1}-U_t).
$$
The initial endpoint costs $`O_\alpha(M\sqrt h)`$, and the $`S`$ endpoint vanishes. At exit use (6) and the heat rules; at the start of the second run use (6) and (7). Only the old endpoint in (8) remains.

For precision, the last sum has signed bracket $`o(1)`$ even with the extra test. The product of conditional means is controlled by (6) and the raw heat drifts in §2; throughout the second run $`|\kappa|\sqrt t\le L\sqrt h`$. For the covariance, [U, (17)] bounds the sum of $`[K_t\operatorname{Var}_t(E_{t-1}P^-_{t-1})]`$ on running steps in each block by
$$
            C_\alpha R^2 s_j^{3/2}(1+\log s_j)^p .
$$
This is unchanged by a random second-run start: the indicators of steps in each stretch are predictable, its initial squared mean enters with a nonpositive sign in the telescoping proof, and its stopped terminal weight is still bounded in brackets. There are at most two such stretches per block. The derivative and root-mean-square remainder bounds [U, (18)] gain at most a factor $`C_1(1+L\sqrt h)`$, since $`\kappa`$ is known at the start of the second run. Apply [U, (19)] **separately** above and below $`S_0`$: in its second square root one may use $`X+C_1\log(t_{\rm high}/t_{\rm low})+C_1`$, which is $`O(H)`$ and $`O(h)`$ respectively. The first square root is bounded by $`C_\alpha R(1+\log t_{\rm low})^p t_{\rm low}^{-1/4}`$ before the extra test factor. The covariance with $`A`$ still uses $`W_iA\le0`$, including inactive rows. Increasing both cutoff powers proves the assertion. A block crossing a cutoff for this estimate may simply use the bound for its entire block on each side.

### 4. Removing the flags and optimizing the new plan

We give details to make sure the error from the hidden truncation is arbitrarily small on the scale $`h`$, not just bounded on that scale. Write $`p_t=E_tD_t`$ on the running steps, and let $`Y`$ be the sum of the bracketed terminal flag probabilities times their raw $`K`$ weights over all entered block stretches, including any new crossing at the end and **before** resetting. As in [U, (21)],
$$
 Y+\sum_{t>S}[\omega_t p_t]/t
      \le C_\alpha X/R^2+C_\alpha H e^{-cR^2}+O(h^{-8}).             \tag{9}
$$
To verify the minor change of stretches, in each one count the energy starting at its actual entry. If the crossing is not paid by the energy, one of the two bounded-increment martingales for $`a(Y_t)`$ in [U, §6] has a large fluctuation during that stretch. Its conditional tail at entry is $`O(e^{-cR^2})`$ by the same maximal bound. Compare the endpoint weight to the entry weight when the entry score has absolute value at most $`c_1 R`$ in standardized units, with $`c_1`$ sufficiently small. For the remaining entries use (5) at the entry stopping time and propagate weight to the endpoint. This works also for the second stretch in the event block, assigning zero contribution if not entered. The proof with the capped predictable energy counter is unchanged. Stop also at any deterministic intermediate state to get the running term. There are $`O_\alpha(H)`$ blocks above the second cutoff and $`O_\alpha(h)`$ below; the heat errors in (9) follow by choosing the powers as in §2.

Choose a small $`\eta>0`$, then $`M`$ sufficiently large depending on $`\eta`$, with $`M\ge 10(1+\max_e b_e)`$. Splitting at $`|z_t|=\eta R`$, (5), (9) and $`X=O(h)`$ give
$$
 \begin{split}
   Z_T&=\sum[\omega_t z_t^2 p_t]/t\le C_\alpha\eta^2 X+o(1),\\
   Z_\kappa&=\sum_{\rm post}[\omega_t\kappa^2 p_t]
              \le C_\alpha L^2 X/M^2+o(1).
 \end{split}                                                         \tag{10}
$$
For the second line use $`\kappa^2\le L^2h/t`$. All exponential errors here can be made $`o(h^{-8})`$ by fixing $`M`$ large enough. Crucially, the constant in $`X=O(h)`$ was obtained **before** choosing the truncation parameters.

Put $`\theta=R^{-2}`$, $`p'=E_{t-1}D_t`$, $`e_t=E_t[(p')^{1+\theta}]-p_t^{1+\theta}`$. By [U, (23)–(25)],
$$
 \begin{split}
   |E_t(D_t r_t)-p_t\bar r_t|^2&\le C_1 p_t^{1-\theta} e_t/\theta,\\
                \sum[\omega_t e_t]&\le 2Y+O(h^{-8}).
 \end{split}                                                         \tag{11}
$$
The old flag is used in $`p'`$; the updated probability before any reset dominates it. The weight-covariance proof applies to every stretch, since all resets are made after paying the preceding terminal term, and (3) and the heat errors control the remainders with $`\theta^{-1}=M^2h`$. In particular $`\theta^{-1}\sum[\omega_t e_t]\le C_\alpha X+o(1)`$.

For $`k_t=z_t/\sqrt t`$ on running steps or $`k_t=\kappa`$ on post-event steps only, write $`Z_k`$ for the corresponding line of (10). We have $`\sum[\omega_t k_t^2]=O(H)`$ in the first case, $`O(L^2 h)`$ in the second. For the latter telescope from the event with the predictable multiplier $`\kappa^2`$ accumulated over remaining steps: its pathwise sum is at most $`L^2h`$, so the total error is bounded by $`L^2h`$ times the absolute drift budget. Since $`p^{1-\theta}\le e(p+H^{-1})`$ for $`0\le p\le1`$, (11) and Cauchy–Schwarz bound the absolute price of each flag sum by
$$
 \left|\sum[\omega_t k_t D_t r_t]\right|
  \le C_1\sqrt{X Z_k}+C_\alpha\sqrt{(Z_k+O(1))(X+o(1))}.
$$
Consequently the two replacements in (8) cost at most
$`C_\alpha(\eta+L/M)h+o(h)`$, with constants independent of $`\eta,M`$.

Retain the post-event price in (3). For every predictive law in the convex hull of the rows, uniformly as $`\kappa\to0`$ and $`\epsilon_n\downarrow0`$,
$$
 \kappa\langle a,\delta\rangle-(1-\epsilon_n)(D(q\Vert Q)-qA)
                 \le (1+o(1)) f(\kappa),\qquad \delta=q/Q-1.          \tag{12}
$$
Indeed positivity of the left side requires $`\|\delta\|\le C_1|\kappa|`$. Replace inactive mass in a row representation of $`q`$ by a maximizing mixture. The change in $`\delta`$ is $`O(-qA)`$ by finiteness and the new vector lies in $`K`$. The effect on the linear and quadratic terms is $`O(|\kappa|(-qA))`$, absorbed by the row deficit. Taylor expansion of the divergence and projection on the cone prove (12), also when the right side is zero. Here $`|\kappa|\le L\sqrt{h/S}=o(1)`$.

Finally $`\sum_{\rm post}[\omega_t f(\kappa)]\le[1_{\mathcal E}\omega_\tau f(z_\tau)]+o(h)`$ by the same drift argument as for $`\kappa^2`$, since $`\tau f(\kappa)\le f(z_\tau)`$. The bracket on the right is $`O(h)`$ by (7). In (8) take conditional means after restoring the post-event entries. Discard the first-run price. For each arbitrarily small $`\gamma>0`$ we have thus chosen finite $`M`$ such that
$$
  G\le \gamma h+o(h)+
    [1_{\mathcal E}\omega_\tau\{ f(z_\tau)-z_\tau B_\tau/\sqrt\tau\}].
                                                                        \tag{13}
$$
The same $`\tau`$ and $`z_\tau`$ appear in both terms. $`B_\tau`$ need not be measurable in the output filtration.

### 5. The joint restriction

For each sign $`e`$ and each fixed $`u>0`$ we prove the following statements, all concerning upper blocks after omitting specified ends of the range.

* If $`u^2>2`$, the weight $`[1_{\mathcal E}\omega_\tau]`$ restricted to $`e z_\tau\ge u\sqrt h`$ tends to zero.
* Suppose $`b_{-e}>0`$ and $`0<v\le 2`$. If
$$
                  u^2+\frac{v^2}{1+\alpha}>2 ,                        \tag{14}
$$
then the weight restricted to
$$
       e z_\tau\ge u\sqrt h,\qquad
       -e B_\tau\ge b_{-e}v\sqrt{\tau h}                              \tag{15}
$$
tends to zero.
* For $`b_{-e}=0`$ the same is true with threshold $`v\sqrt{\tau h}`$ for every $`v>0`$, without (14).

One may omit any fixed number of blocks at the top, and all blocks reaching below $`S_0`$ times any fixed constant at the bottom. On these $`O_\alpha(1+h)`$ blocks (5) implies that the weighted second moment of the event score is $`O_\alpha(1+\log h)`$: split at a large multiple of $`\sqrt{\log h}`$ and use $`[1_{\mathcal E}\omega_\tau]\le1+o(1)`$. The constant may depend on the omissions. By (6) and Cauchy–Schwarz their entire contribution to (13) is $`o(h)`$.

We first extract a property of the deterministic old plan. Fix a small $`\zeta>0`$. In block $`j`$ containing the event, take $`k`$ a sufficiently large **fixed** integer, and put $`a_j=s_{j+k}`$. Only use blocks with $`a_j\ge S_0`$. By (6), the old tail at $`a_j`$ costs at most $`C_\alpha M\sqrt{h a_j}`$; by choosing $`k`$ it can be made smaller than any prescribed positive multiple of $`\sqrt{s_j h}`$. Assign an event at a block boundary to the block starting there. If (15) holds, the first plan must have at least one of these properties:

1. In some block $`l\in\{j,\ldots,j+k-1\}`$ a partial sum of its **raw** $`r_t`$ from that block's start has absolute value at least $`M\sqrt{s_l h}`$.
2. Some subinterval of steps from $`s_j`$ to $`a_j`$ has a raw sum of $`-e r_t`$ at least
$$
          b_{-e}\left(v/\sqrt{1+\alpha}-\zeta\right)\sqrt{s_j h}.
$$

Indeed if there was no crossing in the listed blocks, the retained sum from $`\tau`$ to $`a_j`$ is the raw one. The $`o(1)`$ in the endpoint ratio is absorbed by the slack. This includes the possibility of a crossing **before** the event in its block. When $`b_{-e}=0`$ use the same alternatives with the second threshold $`(v/\sqrt{1+\alpha}-\zeta)\sqrt{s_jh}`$. Denote the union of these properties by $`E_j`$, a set of messages, with no conditioning on an actual event. Throughout take $`\zeta`$ small enough to keep required thresholds positive.

For each sign $`d'`$ with $`b_{d'}>0`$ the function
$$
                 F_{d'}=\Pi_K(d'a)/b_{d'}
$$
has $`Q`$-mean zero and $`Q`$-variance one. For every row, with $`r(i)=\langle a,W_i/Q-1\rangle`$,
$$
       d' r(i)\le b_{d'} W_i F_{d'}+C_1(-W_i A) .                    \tag{16}
$$
If $`b_{d'}=0`$ omit the first term. For active rows this follows by pairing the polar residual of the projection with a cone generator. For inactive rows enlarge $`C_1`$ using finiteness.

Consider a message in $`E_j`$. If the sum of its row deficits from $`s_j`$ to $`a_j`$ is at most $`\delta\sqrt{a_j h}`$ with $`\delta>0`$ sufficiently small, (16) guarantees an interval on which the sum of the conditional means of some $`F_{d'}`$ is at least
$$
           (\beta+\zeta)\sqrt{T h},\qquad
 \beta=
 \begin{cases}
    v/\sqrt{1+\alpha}-3\zeta,&b_{-e}>0,\\
    3,&b_{-e}=0 .
 \end{cases}                                                         \tag{17}
$$
Here $`T=s_j`$ for the second alternative and $`T=s_l`$ for the first; in either case the interval is within the corresponding window of length at most $`T`$. The first alternative uses $`M\ge10(1+\max b_e)`$. When the projection length in the required direction is zero, the corresponding alternative forces the deficit sum to exceed the stated threshold. All test windows are deterministic, in number bounded independently of $`n`$ for each $`j`$.

### 6. Taking a moderate starting point

Keep $`k,\zeta`$ fixed as above and take $`\delta`$ sufficiently small. For a fixed integer $`N`$ to be chosen, use earlier states
$$
                           r=4^l s_j,\qquad 1\le l\le N .              \tag{18}
$$
Omit the first bounded number of blocks to ensure they all exist. Except for $`o(1)`$ event weight in total, at least one of these anchors has $`|z_r|\le\delta\sqrt h`$. To verify this, restrict to paths still running and measure the simultaneous failure at the last anchor in transmission order, $`4s_j`$. Majorize the individual failure indicators by smooth cutoffs of transition width one. By (4) iterated at the $`N`$ anchors, the bracket with weight $`\omega_{4s_j}`$ is at most the corresponding joint Gaussian probability with threshold $`\delta\sqrt h-1`$, times $`[K_n]`$, plus $`O_N(H^{-10})`$. In this iteration products by the smooth cutoffs followed by the Gaussian operators have uniformly bounded derivatives through order four since $`N`$ is fixed. The Gaussian vector has bounded means and covariance entries bounded by $`2^{-|l-l'|}`$ in absolute value by the transitions. Its covariance operator norm is at most three. Applying the exponential moment of the squared norm at, say, $`1/12`$ bounds the probability by $`C_N\exp(-cN\delta^2h)`$. Take $`N`$ large enough to make this $`O_N(H^{-4})`$. Propagate the weight to the event or the block end by the first heat rule, restricted to paths with no prior event at $`4s_j`$ and simultaneous failure. The event weight is bounded by that of this stopped process plus the power-small error. Summing over $`O_\alpha(H)`$ blocks proves the assertion.

Write $`J_r`$ for the event that at anchor $`r`$ the process is running, no event has occurred, and $`|z_r|\le\delta\sqrt h`$. For paths under consideration, if $`J_r`$ holds then **pointwise**
$$
       \omega_\tau\le C_{\alpha,N} H^{(\delta^2-u^2)/2}\omega_r .     \tag{19}
$$
This is the explicit ratio of the two Gaussian weights at comparable times. In particular if $`u^2>2`$ we are done by choosing $`\delta`$ small and summing $`[1_{J_r}\omega_r]=O(1)`$ per anchor. For the remaining statements the old plan in $`E_j`$ must be charged as well.

We prove
$$
 \sum_{j,l}[1_{J_r}\omega_r 1_{E_j}]
 \le C_{\alpha,k,N,\delta,\zeta} H^{C_2\delta^2}
       \left\{O(h)+H^{1-(\beta-\zeta)^2/2+o(1)}\right\},             \tag{20}
$$
where $`(j,l)`$ ranges over the tested blocks and (18), and $`C_2`$ is independent of the anchor ratios, $`k,N`$ and $`\delta`$. The following two sections establish (20). This is the step that controls a continuation even though it may never be used.

### 7. Following a silent plan without paying for a large score

Fix a qualifying anchor prefix and **one** message in $`E_j`$ with positive posterior probability. Let $`P_I`$ be the product law on the remaining test steps from $`r`$ to $`a_j`$ using the old plan for this message, ignoring any calls. Define the raw trajectory and a hidden trigger by
$$
 \widehat x_t=x_r+\sum_{i=r,\ldots,t+1} A(Y_i)/\sigma,\qquad
 \sum_{i=r,\ldots,t+1}(-W_{I_i}A)>\delta\sqrt{a_j h},                 \tag{21}
$$
using the planned inputs here. The trigger time is the first state satisfying the inequality, deterministic given this plan. Consider these observable marks:

* At halfway, $`\sum_{i=r,\ldots,r/2+1}(A(Y_i)/\sigma)^2\le3r/8`$.
* At $`a_j`$, on any subinterval in any test window of §5, the sum of a tested $`F_{d'}(Y_i)`$ is at least $`\beta\sqrt{T h}`$.

In the second mark we look over all subintervals, not a hidden choice. The first half ends strictly before the windows. For a fixed channel constant $`C_3`$ we claim that with $`P_I`$-probability at least
$$
                         c H^{-C_4\delta^2},                          \tag{22}
$$
one reaches a hidden trigger or an observable mark while
$`|\widehat x_t|\le C_3\delta\sqrt{t h}`$ throughout, including the reached state. The constants in the exponents and in the trajectory bound do not depend on the ratios in (18) or the number of lookahead blocks.

Here is a proof. Write $`U=A/\sigma`$. If the sum of the variances of $`U`$ under the first-half rows is less than $`r/4`$, do not change the measure. Up to the earlier of halfway or trigger, the raw mean is bounded in absolute value by $`\delta\sqrt{r h}+\delta\sqrt{a_j h}/\sigma+O(1)`$, with the last term for the triggering step. This is at most $`C_1\delta\sqrt{th}`$ because $`t\ge r/2`$. If there is no trigger through halfway, the sum of the squared row means there is at most $`C_1\delta\sqrt{a_jh}`$ by boundedness and the sign of the means. Thus the first mark occurs with probability $`1-o(1)`$ by concentration.

If the variance sum is at least $`r/4`$, tilt the independent first-half rows by the same exponential parameter in $`U`$ to change their aggregate mean by $`-x_r`$. For large $`n`$ a parameter of magnitude at most $`C_1|x_r|/r`$ suffices: the derivative of the sum of means is the sum of variances, at least $`r/8`$ on a fixed neighborhood of zero by boundedness. The relative entropy with respect to $`P_I`$ is at most $`C_1 x_r^2/r\le C_1\delta^2 h`$ by Taylor. Each partial change in mean has the same sign as the total change and magnitude at most $`|x_r|`$. Thus up to halfway or trigger the same type of mean bound holds. From halfway onward the initial value is cancelled, and the remaining raw mean through trigger or $`a_j`$ is bounded by $`\delta\sqrt{a_jh}/\sigma+O(1)`$. If there is no trigger, (17) supplies a deterministic interval in the unaltered part with excess expectation at least $`\zeta\sqrt{Th}`$ over the second mark threshold. That mark occurs with probability $`1-o(1)`$.

In either case the maximal centered raw fluctuation exceeds $`\delta\sqrt{a_jh}`$ with probability $`o(1)`$ by the maximal second-moment bound, since $`r/a_j`$ is bounded independently of $`n`$ for the fixed parameters. This latter bound on the ratio may be very large; it affects how far out the estimates hold, **not** $`C_3`$ or the entropy exponent. The desired event has probability at least $`1/2`$ eventually under the chosen law. Applying the binary relative entropy inequality to that event proves (22).

### 8. Charging observable failures

Return to the actual experiment conditional on the anchor prefix, no longer conditioning on a message. Watch through $`a_j`$ and stop at the first of the following observable occurrences (ties in the indicated order):

1. The raw trajectory fails $`|\widehat x_t|\le C_3\delta\sqrt{th}`$.
2. The likelihood process
$$
                   \Lambda_t=\sum_{i=r,\ldots,t+1}\log(q_i(Y_i)/Q(Y_i))
$$
has $`|\Lambda_t|>h^2`$.
3. An event occurs.
4. Either observable mark occurs at its test state.

In the absence of any occurrence end at $`a_j`$. The hidden trigger is **not** used to stop these observations. Up to and including any producing step, the actual inputs agree with the silent plan. Conditional on a message, one may couple with the product law until that stop. Thus by (22), conditional on the qualifying prefix,
$$
 c H^{-C_4\delta^2}\Pr(E_j\mid\mathcal F_r)
 \le P(\text{likelihood stop, event stop or mark stop}\mid\mathcal F_r)
      +\frac{E[\sum_{\rm watched}(-W_{I_i}A)\mid\mathcal F_r]}
                     {\delta\sqrt{a_j h}} .                           \tag{23}
$$
In fact, on a path in (22) either it is interrupted by one of the indicated observable stops, or the trigger or mark has been reached by the time the watch ends. A later raw failure cannot undo an earlier trigger. The last term uses nonnegativity of all row deficits. This charge is for actual row deficits, not their positive fluctuations about a prediction.

On every pre-step of the watch and at an event stop,
$$
                |z_t|\le C_5\delta\sqrt h,\qquad
                \omega_r\le H^{C_6\delta^2}\omega_t .                \tag{24}
$$
Indeed $`x_t=\widehat x_t-\Lambda_t/\sigma`$ and $`h^2/\sqrt{a_j}=o(1)`$; the weights then give the second inequality since $`t\le r`$. Choose $`\delta`$ small enough for these states to remain within the running window, using $`\log a_j\ge k_0 h`$. This only requires the bound at a pre-step when a likelihood breach occurs, not a bound on its overshoot. The constants in (24) are independent of all fixed time ratios.

For the stopped watch compare its output law $`P`$ with that from independent $`Q`$ observations with the same stopping rule. Define all tests arbitrarily after loss of support, taking a zero likelihood as a negative breach. By the chain rule, conditionally on the prefix,
$$
 D(P\Vert Q^{\rm stop})=E\sum_{\rm watched}D(q_i\Vert Q)
                          \le C_1 E\sum_{\rm watched}\|\delta_i\|^2.   \tag{25}
$$
A positive likelihood stop has $`Q^{\rm stop}`$-probability at most $`e^{-h^2}`$ by the likelihood identity and a negative one has $`P`$-probability at most $`e^{-h^2}`$. The first mark has $`Q^{\rm stop}`$-probability at most $`C_1e^{-cr}`$ by $`QU^2=1`$ and boundedness. For the second, its $`Q^{\rm stop}`$-probability is at most
$$
                  C_k H^{-(\beta-\zeta)^2/2+o(1)} .                  \tag{26}
$$
Indeed, ignore stopping and cover each window of length at most $`T`$ by a fixed fine grid of starting points at spacing at most $`\rho T`$ (integer rounding understood). By the bounded-increment maximal inequality, with probability $`1-O_\rho(H^{-10})`$ all within-cell oscillations from the left endpoints are at most $`\zeta\sqrt{T h}`$, choosing $`\rho`$ small enough. If the mark occurs, a partial sum from a grid point reaches $`(\beta-\zeta)\sqrt{T h}`$. For each grid point the exponential maximal bound with parameter $`(\beta-\zeta)\sqrt{h/T}`$ and $`\log Q\exp(\lambda F_{d'})=\lambda^2/2+O(|\lambda|^3)`$ proves (26). Here $`T\ge S_0`$, $`0<\beta\le3`$, and the number of directions, windows and grid points is fixed. A union bound over every integer start would not be valid at this precision.

For a mark or positive breach event $`E`$, the variational inequality with test $`1_E`$ gives
$$
                  P(E)\le D(P\Vert Q^{\rm stop})+(\exp(1)-1)Q^{\rm stop}(E).
$$
In particular no constant per block is added. Multiply (23) by the anchor weight and qualifying indicator and integrate in brackets. In the last term of (23) the inclusion of each step is predictable, so $`-W_{I_i}A`$ averages to $`d_i^{\rm row}`$. The event stop is charged to $`[1_{\mathcal E}\omega_\tau]`$ by (24); for both sums in (23), (25) apply (24) on their pre-steps. Each state belongs to only a bounded number of the deterministic ranges $`[a_j,4^l s_j]`$ for these fixed parameters. The total costs of the event and energy terms, before the powers of $`H`$ in (22), (24), are therefore $`O(1)+O(X)=O(h)`$, with constants allowed to depend on these parameters. The reference exceptions in (26) cost at most their displayed bound times $`O(H)`$, since each qualifying anchor weight has bounded bracket. This proves (20) with a channel constant $`C_2`$ independent of the ratios.

Multiplying (20) by the factor in (19), the two powers of $`H`$, apart from $`o(1)`$ in the exponents, are
$$
  -u^2/2+(C_2+1/2)\delta^2,\qquad
  1-\{u^2+(\beta-\zeta)^2\}/2+(C_2+1/2)\delta^2.
$$
Choose $`\zeta`$ small using the strict inequality (14), then $`\delta`$ small, so both are negative. In the zero-length case $`\beta=3`$ already suffices. The failure weight at the anchors was $`o(1)`$. This finishes the joint restriction.

### 9. Optimization

Discard the negligible ends from §5 and the large tail in (7), using (6). On sign $`e`$ write $`u=|z_\tau|/\sqrt h`$. The positive part of $`-e B_\tau/\sqrt{\tau h}`$ is bounded by $`C_\alpha M`$. Hence $`u`$ close to zero contributes arbitrarily little to the coefficient for the fixed parameters. If $`b_{-e}>0`$, write this positive part as $`b_{-e}v`$. Away from $`u=0`$, $`v>2`$ has negligible weight by (14) at $`v=2`$. On the remaining compact rectangle the restrictions in §5, applied at a finite mesh of lower thresholds and followed by refinement of the mesh, give the upper bound
$$
  \max_{u,v\ge0,\ u^2+v^2/(1+\alpha)\le2}
          (c_e u^2+b_{-e}u v)
           =c_e+\sqrt{c_e^2+(1+\alpha)b_{-e}^2}
$$
on the integrand coefficient in (13), outside arbitrarily small weighted exceptions and up to an arbitrarily small tolerance. When $`b_{-e}=0`$ use the third restriction to discard any fixed positive cancellation threshold and the first to bound $`u`$; the same formula gives $`2c_e`$. The total event weight is at most $`1+o(1)`$, so take the maximum, not the sum, over signs. In (13) let $`\gamma`$ tend to zero and then $`\alpha`$ to zero. This proves (1).

The disk is obtained under the weighted law relevant to the threshold of the code. It is not a pathwise bound on the largest unobserved input plan. Nor does it say that each point of the disk can be used on an arbitrary channel: (16) can be strict, and it can cost much more to hide a plan than to pass a single directional test.
