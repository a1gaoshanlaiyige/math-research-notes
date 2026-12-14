# Why a timed pulse can beat an appointed packet
## A separation between event-triggered and predictable feedback at fixed blocklength

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. We use [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md), [How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), [A geometric schedule for full feedback packets](a-geometric-schedule-for-full-feedback-packets.md) and [When should the receiver choose its next call?](when-should-the-receiver-choose-its-next-call.md), abbreviated [P], [L], [G] and [A].*

> **导读**　每次都能传回全部历史，但要事先约好下一次；或者随时能敲一下铃，铃声本身不带内容。把每条路径能用的次数限制为同一个数，哪种好？在这里，后一种严格胜出。回传较密时，它相对全反馈的损失至多是前者的三分之一。
>
> 这不是在说「一位比无限位传得多」。接收方可以根据刚看到的内容决定何时敲铃，发送方看得见空槽和铃声的位置。时间本身在传信息。下文证明两种机制之间的严格分离，**不**声称已找到任意触发规则的最优常数。

### 1. Statement

Fix a finite discrete memoryless channel $`W`$ without input constraint. Delete impossible outputs. In each column $`y`$ all positive entries equal a common $`w_y`$. Write $`C`$ for capacity, $`Q>0`$ for the unique capacity-achieving output law, and
$$
 A(y)=\log(w_y/Q_y)-C,\qquad QA=0,\qquad V=QA^2=\sigma^2>0 .
$$
In $`L^2(Q)`$ use the closed polyhedral cone and metric projections
$$
 K=\operatorname{cone}\{W_i/Q-1: W_i A=0\},\qquad
 c_\pm=\frac{\|\Pi_K(\mp A^2)\|^2}{8V},\qquad
 \Delta=\frac{c_++c_-}2>0,\qquad
 \bar a=\frac{\sqrt{c_+}+\sqrt{c_-}}2 .
$$
One price may be zero. Constants may depend on the fixed table. Logs are natural; no nonlattice hypothesis is imposed.

Use exactly $`n`$ forward transmissions, a uniform message, a list of at most $`d\ge1`$ messages and error probability at most $`\varepsilon`$, maximal or average. Feedback leaving after use $`i`$ is usable starting at use $`i+m+1`$, $`0\le m\le n`$. Compare:

* **Appointments:** at the first predetermined call and each later call, return the full output prefix and fix the next call or decide to stop. No intervening change is allowed.
* **Pulses:** after each use, having seen all outputs so far, the receiver can either send one pulse or stay silent. The sender learns this binary outcome with the stated delay. A pulse has no further payload.

In either case at most $`B`$ calls or pulses are allowed **on any path**. In particular pulse times are observed, with no constraint on the number of silent slots. Let $`M_{\rm ad},M_{\rm pulse}`$ be the respective optimal message counts, $`M_{\rm full}`$ the optimum returning every output with the same lag, and set
$$
 D_{\rm ad}=\log(M_{\rm full}/M_{\rm ad}),\qquad
 D_{\rm pulse}=\log(M_{\rm full}/M_{\rm pulse}),\qquad
 H=\log\frac{n+1}{m+1}.
$$
Thus we price **events**, not reverse channel uses or information bits. In particular, one pulse placed in a known window of $`L`$ slots can select among $`L`$ alternatives. Full feedback can emulate either system.

**Theorem.** Let $`H\to\infty`$.

* If $`B/H\to b\in(0,\infty)`$, define $`a>0`$ by
$$
 T(a)=2\int_0^a e^{u^2/2}\int_0^u e^{-v^2/2}\,dv\,du=\frac1b .
$$
Then
$$
 \boxed{\displaystyle
 \limsup\frac{D_{\rm pulse}}H
 \le\Delta(1-ba^2)
 <\Delta\left[1-2b(1-e^{-1/(2b)})\right]
 \le\lim\frac{D_{\rm ad}}H .}                                        \tag{1}
$$
* If $`B/H\to\infty`$ and $`B=o(H^2)`$, then
$$
 \boxed{\displaystyle
 \limsup\frac{D_{\rm pulse}}{H^2/B}\le\frac{\bar a^2}6,
 \qquad \lim\frac{D_{\rm ad}}{H^2/B}=\frac{\bar a^2}2 .}                \tag{2}
$$

These comparisons are uniform in $`d`$ and in $`\varepsilon`$ on compact subintervals of $`(0,1)`$. The pulse constructions are deterministic maximal-error codes. The assumptions in (2) keep $`H^2/B`$ divergent, so the comparison is meaningful despite bounded terms in the full-feedback approximation [L]
$$
 \log(M_{\rm full}/d)=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H+O(1).
$$
Here $`\Phi,\varphi`$ denote standard normal distribution function and density.

**Relation to sampling.** The use of a first-exit rule and the factor $`1/6`$ in small-time quadratic tracking are not new phenomena. See [Guo and Kostina](https://arxiv.org/abs/1909.01317) for event-triggered Wiener sampling with timing information and [Ornee and Sun](https://arxiv.org/abs/1902.03552) for threshold sampling of an Ornstein–Uhlenbeck process. We need a different comparison: log message counts of finite-channel codes, asymmetric prices, a pathwise count cap, a feedback delay measured in forward uses, and deterministic maximal-error conversion. We prove the sampling estimates needed here directly. The pulse inequalities are achievability bounds, not pulse converses.

### 2. A lower bound for every appointment policy

Write $`c(z)=c_\pm`$ for $`\pm z>0`$, with an arbitrary choice at zero, $`c_*=\max(c_+,c_-)`$ and $`f(z)=c(z)z^2`$. Let $`\pi`$ be standard normal measure and use the Ornstein–Uhlenbeck transitions
$$
 P_u h(z)=E h(e^{-u/2}z+\sqrt{1-e^{-u}}\,Z),\qquad Z\sim\pi .
$$
In the finite Gaussian problem of [A, §2] a call at state $`z`$ setting log gap $`\ell`$ costs
$$
 g(z,\ell)=\int_0^\ell(1-e^{u-\ell})P_u c(z)\,du .
$$
Put $`m_\pm=\int_0^\ell P_u h_\pm(z)\,du`$ for $`h_\pm(x)=1_{\{\pm x>0\}}`$. Since the weight is decreasing in $`u`$ and each transition probability lies in $`[0,1]`$, shifting a mass $`m`$ to the rightmost interval of length $`m`$ minimizes its integral against the weight. Therefore, with $`p(x)=x-1+e^{-x}`$,
$$
 g(z,\ell)\ge c_+p(m_+)+c_-p(m_-).                                    \tag{3}
$$
Over a Gaussian horizon of length $`U`$ starting in stationarity, the expected sum of each $`m_\pm`$ equals $`U/2`$. Indeed each is the conditional expected occupation of that side during an announced gap. The finite trees of [A] only use finitely many possible observation times and the underlying stationary process is unaffected by the decisions. If the expected count is at most $`\beta U`$, Jensen's inequality over all reached intervals with their probability weights gives cost per unit time at least
$`2\Delta\beta p(1/(2\beta))`$, since $`r p(1/(2r))`$ decreases with $`r`$. Use [A, (5)] with $`\beta=b+1/U`$ and let $`U\to\infty`$. This proves the last bound of (1); the equality in (2) is [A, (2)].

The function $`T`$ is strictly increasing from zero to infinity on the positive half-line. Extend it evenly to the whole line. It is smooth, $`T''-x T'=2`$, and $`T(a)>a^2`$ for $`a>0`$. Moreover
$$
 a^2>2(1-e^{-T(a)/2}).
$$
For $`a^2\ge2`$ this is immediate. Otherwise $`T'(a)\le2a e^{a^2/2}<2a/(1-a^2/2)`$, the derivative of $`-2\log(1-a^2/2)`$. This proves the strict separation in (1) once the pulse upper bound is established. The small-gap expansion $`T(a)=a^2+a^4/6+O(a^6)`$ suggests a factor $`1/6`$ in (2). The expansion alone would give the wrong channel coefficient when $`c_+\ne c_-`$ and would not justify a joint limit.

### 3. Coding conventions and weighted normal estimates

As in [A, §5], voluntarily increase $`m`$ to at least a sufficiently large fixed $`m_0`$, still writing $`H`$ for the original logarithm. This changes the benchmark by $`O(1)`$. Use remaining times $`t`$, decreasing from $`n`$. Only **prescribed laws** are used in the pulse construction. For a target $`R=\log(M/d)`$ write
$$
 \begin{aligned}
 x_n&=(nC-R)/\sigma,\qquad
 x_{t-1}=x_t+(A(Y)-\log(q_t(Y)/Q(Y)))/\sigma,\\
 z_t&=x_t/\sqrt t,\qquad K_t=t^{-1/2}\varphi(z_t),\qquad
 [X]=\sqrt n\,E X/\varphi(\Phi^{-1}(\varepsilon)).
 \end{aligned}
$$
The notation $`K_t`$ for weights is distinct from the cone $`K`$. Let $`\mathcal F_t`$ be the output prefix through use $`n-t`$. The receiver knows the current $`x_t`$ from the prescription, even if the sender does not. Take $`x_n/\sqrt n=-\Phi^{-1}(\varepsilon)+O((1+H)/\sqrt n)`$. Given the reverse transcript already received by the sender, use a signal $`\widehat p_t`$ satisfying
$$
 |\widehat p_t|\le R_t=L_1\sqrt{\log(2+\min(t,H))},\qquad
 q_t/Q-1=\Pi_K(-\widehat p_t A^2/(2\sigma\sqrt t)).                     \tag{4}
$$
These are feasible active-row mixtures by [G, (21)] for sufficiently large $`m_0`$ after $`L_1`$. In particular $`\widehat p_t=0`$ means $`q_t=Q`$. Use $`Q`$ through the initial $`a_0=\lfloor n/4\rfloor`$ forward uses and on the last $`m`$ uses.

Put
$$
 \mathcal B(z,p)=f(z)-f(p)-f'(p)(z-p),\qquad
 \mathcal E=\sum_{t>m}t^{-1}[K_t\mathcal B(z_t,\widehat p_t)] .         \tag{5}
$$
By the Lipschitz derivative, $`0\le\mathcal B(z,p)\le c_*(z-p)^2`$. Positive homogeneity of degree two under simultaneous scaling makes (5) the proxy of [A, (16)]. In particular if $`\mathcal E\le(\Lambda+o(1))D_0`$ uniformly for these starting scores, with $`\Lambda>0`$ fixed, $`D_0\to\infty`$ and $`D_0=O(H)`$, we obtain
$$
 \limsup D_{\rm pulse}/D_0\le\Lambda                                 \tag{6}
$$
provided we reserve three pulses for an initial label.

Here are the details of this use of [A, (19)]. Hash the first $`\lfloor n/8\rfloor`$ outputs by a random table to one of $`\lceil(n/m)^2\rceil`$ labels. During the remainder of the first $`a_0`$ uses transmit three digits of this label as pulse positions in three disjoint predetermined windows of $`\lfloor n/64\rfloor`$ slots. Their cube exceeds the required number of labels, and since $`m/n\to0`$ all digits are known before the initial segment ends. Ignore them in computing every signal. Condition on the table, draw the initial iid maximizing word separately per message, then use independent active-row assignments by message, label, slot and received transcript, and independent maximizing iid suffix words by message and label. This produces the prescribed predictive laws when averaged over the trees. Along a fixed output path all competitors see exactly the same timed pulses, so their compatibility probability is still $`\exp(-R-\sigma x_0)`$. The conditional assignment-replacement and suffix estimates [L, (25)–(27)] apply: labels are known by the time of the first post-initial assignment, and current pulse histories and reaching weights depend only on earlier assignments. Before that time all assignments use $`Q`$ as mixed output. No announced length between pulses was needed in that proof. The terminal comparison and interference terms are $`O(1/\sqrt n)`$ in expectation by [L, §§2, 6]. Thus [G, (22)] gives total expected message-average charge at most
$$
 \frac{\varphi(\Phi^{-1}(\varepsilon))}{\sigma\sqrt n}
       \big((\Lambda+o(1))D_0+O(1)\big).
$$
Choose a realization and retain a fraction at least $`\eta/(1+\eta)`$ at cost at most $`1+\eta`$ times this bound, fixing all original rules. Taking $`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H-(1+2\eta)\Lambda D_0`$ up to rounding and using [A, §5] proves (6) as $`\eta\downarrow0`$. Every count cap below is enforced before taking this realization.

**Weighted approximations.** The main range starts at $`s_0=n-a_0`$ and ends at $`S=\lceil mH^{K_0}\rceil`$, with a possible upward rounding specified later. Here $`K_0`$ is a sufficiently large fixed exponent, so $`\log(s_0/S)=H+O(1+\log H)`$. We collect the prescribed-process estimates from [A, §3 and (18)]. For $`P(z)=(1+z^2)^{-2}`$ and any stopping index $`\tau`$ in $`[S,n]`$,
$$
 [t^{-1/2}P(z_t)]\le C_1\quad(m\le t\le n),\qquad
 [K_\tau]=1+o(1),\qquad [\tau^{-1/2}P(z_\tau)]\le C_1(1+H).          \tag{7}
$$
For deterministic $`S\le t\le n/H`$,
$$
 [K_t h(z_t)]=\pi h+o(1)                                             \tag{8}
$$
uniformly for each bounded continuous test on the compactified line. Over disjoint intervals from $`s`$ to $`v`$ with endpoint and smooth test $`h`$ known at the start,
$$
 E[K_v h(z_v)\mid\mathcal F_s]
    =K_s P_{\log(s/v)}h(z_s)+\operatorname{err}_{s,v},\qquad
 \sum[|\operatorname{err}_{s,v}|]\le
             C_1(1+\log S)^p/\sqrt S .                              \tag{9}
$$
Here and in the proof, $`C_1`$ and fixed polynomial exponents in bounds may change. Uniform bounds on derivatives through order four, including order zero, by a fixed polynomial suffice in (9); random parameters known at the start are allowed with the same bounds. This follows by propagating $`t^{-1/2}\varphi(z)P_{\log(t/v)}h(z)`$ as in [A, (10)]. If the derivative bounds also carry a prefactor polynomial in $`H`$, the error does too. We choose $`K_0`$ large enough to absorb the finitely many such factors.

For finitely many fixed observation offsets on a bounded log interval with deterministic start at or below $`n/H`$ and end at or above $`S`$, the joint law weighted by the final $`K_t`$ and normalized by brackets converges to the stationary Gaussian law with semigroup $`P_u`$. This is [A, §6]: iterate (9) on smooth product tests and use (8) at the first time. The conclusion is uniform even for varying offsets in the bounded interval, in the sense of convergence along subsequences where offsets converge, permitting coincident limits. Threshold boundaries of zero Gaussian probability cause no issue. A cost with quadratic growth in the **last** state only is handled by truncation, since (7) makes the weighted tails of $`1+z_t^2`$ uniformly small.

### 4. Finite density by a finite observation grid

Fix $`B/H\to b>0`$ finite. Choose $`0<b'<b''<b`$ and let $`a>0`$ now solve $`T(a)=1/b'`$. Consider a stationary Gaussian process $`Z_u`$ with the transitions $`P_u`$. At a block start reset an estimate $`p`$ to the observed state. Between resets let $`p`$ decay by $`e^{-u/2}`$ over time $`u`$. The error $`e=Z-p`$ then has the same transitions $`P_u`$ until reset. Check at deterministic multiples of a small $`\delta`$ through a length $`U`$ that is an integer multiple of $`\delta`$. At each check before the end, reset to the exact current state if the pre-check error $`e^-`$ has $`|e^-|\ge a`$. One reset costs one pulse, including the initial reset.

We record a finite-grid count and cost calculation. For convenience include a virtual check and reset by the same rule at $`U`$ and let $`N`$ count all threshold resets, excluding the initial one but including this virtual one. The Gaussian identities
$$
 P_\delta T(x)=T(x)+\delta,\qquad
 P_\delta(x^2)=e^{-\delta}x^2+1-e^{-\delta}                          \tag{10}
$$
follow from $`\mathcal L T=1`$ with $`\mathcal L=(\partial_{xx}-x\partial_x)/2`$ and the transition formula. The first identity is valid despite unbounded $`T`$: it and its first two derivatives grow at most polynomially times $`e^{x^2/2}`$, while Gaussian transition variance is strictly below one at each finite positive time. Differentiate under the integral on compact positive time intervals, integrate by parts and use continuity at zero. Telescoping gives
$$
 U=E T(e_U)+E\sum_{\rm resets}T(e^-),\qquad
 E\int_0^U e_u^2du=U-E e_U^2-E\sum_{\rm resets}(e^-)^2 .              \tag{11}
$$
The sums are over the $`N`$ threshold resets. The second formula uses the integral of the second moment in (10) on every gap.

Thus $`E N\le U/T(a)`$. Also $`E N\ge U/T(a)-1-o(1)`$ for fixed $`U`$ as $`\delta\downarrow0`$ through equal subdivisions. In fact $`|e_U|\le a`$, and for overshoots at most $`\delta^{1/4}`$ the difference $`T(e^-)-T(a)`$ is $`O_a(\delta^{1/4})`$ per reset. Larger overshoots have total expected contribution $`o(1)`$: from a post-check error in $`[-a,a]`$ they require $`|Z|\ge\delta^{-1/4}`$ in the next standard Gaussian innovation. The conditional second moment of $`T`$ at that next state is uniformly bounded for small $`\delta`$ by the same growth bound. Use Cauchy–Schwarz and sum over $`U/\delta`$ checks.

Under simultaneous reflection of state and estimate the policy is unchanged up to sign. Because
$$
 \mathcal B(z,p)+\mathcal B(-z,-p)=2\Delta(z-p)^2,
$$
the expected integral of $`\mathcal B`$ per unit time is at most
$$
 \Delta(1-a^2/T(a))+O_a(1/U)+o(1)                                   \tag{12}
$$
by (11). Choose $`U`$ large enough that $`b'+1/U<b''`$ and the boundary cost is small, and then $`\delta`$ sufficiently small. Concatenate $`J`$ such blocks, each starting with a reset. The counts are independent: starting with error zero, later errors in a block are functions only of its own Gaussian innovations. Counts are bounded at fixed $`U,\delta`$. Cap all resets over this longer block at $`\lfloor b''JU\rfloor`$ by ignoring further resets once exhausted. The probability of any truncation tends to zero as $`J\to\infty`$.

To implement this last step with bounded costs, keep the **decisions** of the uncapped rule until the cap, but replace each transmitted state by a finite quantization of its value, saturated at a large fixed radius. Before applying the cap, the expected integrated cost per unit time can be made arbitrarily close to (12) or smaller: at fixed $`U,\delta`$ only finitely many Gaussian values in a block can be transmitted, and the mean square quantization error of each tends to zero, so use the Lipschitz derivative of $`f`$ and Cauchy–Schwarz. The check decisions still use exact shadow states at the receiver. With this fixed quantizer, the actual estimate always stays bounded, including after ignoring further resets. The expected extra cost per unit time due to truncation tends to zero by Cauchy–Schwarz, since the integral average of $`1+Z_u^2`$ has uniformly bounded second moment. Thus we have a fixed finite design of length $`U'=JU`$ with a hard count cap and arbitrarily small extra cost.

**Implementing the design.** Repeat this design on successive main blocks starting at integer parts of $`s_0e^{-jU'}`$, down to the last complete block above $`S`$. Round each internal timestamp at its nominal log offset the same way. The finite set of quantized values is sent by one pulse whose offset in a fixed window after the check encodes the value. These windows do not overlap for large $`H`$, since the minimum log spacing is fixed. Absence of a pulse means no reset. Until learning a reset value use the old estimate decayed as above, starting with zero if needed. The largest delay is $`m`$ plus a fixed number of slots. Each actual signal is eventually within (4) on this range. Timing decisions use the exact prescribed score and shadow estimate only at check times, not the quantized estimate used for control. Each block obeys the deterministic cap, so including the initial hash the total count is less than $`B`$ for large $`H`$.

For precision, in a block whose start is below $`n/H`$, consider a stage $`t`$ between consecutive checks. Ignoring the delivery wait, the estimate there is the most recent transmitted quantization times $`\sqrt{t/s}`$ for its timestamp $`s`$. Hence $`[K_t\mathcal B(z_t,\widehat p_t)]`$ tends to the corresponding Gaussian expectation by the joint convergence after (9). The decision tree has only finitely many checks; boundaries of a threshold test have probability zero because the innovation since the preceding check has positive variance. Quantization thresholds can likewise be taken to have zero mass. The cost is bounded by a fixed multiple of $`1+z_t^2`$. Convergence is uniform within each intervening gap by compactness of the offset range, taking one-sided values at endpoints. Thus summing with weights $`1/t`$ gives the Gaussian integral up to $`o(1)`$ per block. Waiting for delivery costs at most $`O((m+1)/S)`$ per check in (5) by (7) and the bounded quantizer; rounding costs vanish as well. Blocks starting above $`n/H`$ cost $`O(1+\log H)`$ in total by (7). In the unfilled main remainder and from $`S`$ down to $`m`$ take $`Q`$, costing $`O(1+\log H)`$, and the initial range costs $`O(1)`$.

Apply (6) at scale $`H`$, take all fixed approximation errors to zero, then $`b'\uparrow b`$. This proves the first inequality of (1).

### 5. Increasing density: the event rule and its budget

Now $`r=H/B\to0`$, $`Hr\to\infty`$. In particular $`1/r=o(H)`$. Choose $`0<\mu<\mu'<\nu<1`$ and a smooth function $`\lambda`$ bounded above and away from zero, equal to $`\mu`$ on either tail, with
$$
 \pi\lambda=\mu,\qquad \pi(c/\lambda)\le \bar a^2+\eta.               \tag{13}
$$
As in [A, (20)], approximate the two values $`\sqrt{c_\pm}/\bar a`$ by $`\mu(1+\theta h(z))`$ using a smooth compactly supported odd approximation $`h`$ to the sign function, $`|h|\le1`$. First approximate at fixed $`|\theta|<1`$, then send $`\theta`$ toward $`(\sqrt{c_+}-\sqrt{c_-})/(\sqrt{c_+}+\sqrt{c_-})`$ and $`\mu`$ toward one; a zero-price side contributes zero to $`\pi(c/\lambda)`$ throughout. Fix all these parameters before taking $`H`$ large.

**Grid and timing.** Let $`G=\lceil H^8\rceil`$ and round $`S`$ upward by less than $`G`$ so the main range is partitioned into groups of $`G`$ uses. At group starts $`t=s_0,s_0-G,\ldots,S+G`$ the receiver checks its prescribed score. A message at that check, if any, is one pulse in a known $`G`$-slot window beginning immediately after the prefix through use $`n-t`$. Its offset specifies either a reset with a quantized score in $`[-R_H',R_H']`$, or a halt. Take
$$
 R_H'=L_2\sqrt{\log H},
$$
and quantization error at most $`H^{-3}`$ there. This fits the window. A silent window means no update. Each check is implemented at the sender after a fixed wait of at most $`m+G`$ uses from its timestamp, even if the pulse could already be read earlier. The windows do not overlap, and messages are processed in order. A deterministic switch at $`S`$ discards any outstanding main reports.

Maintain an exact shadow estimate at the receiver. At the first check reset it to $`z_{s_0}`$. Between checks the estimate decays by $`\sqrt{v/t}`$ from $`t`$ to $`v`$. At a later check $`t`$ let $`p^-`$ be its incoming value and $`e^-=z_t-p^-`$. Reset the estimate to $`z_t`$ when
$$
 |e^-|\ge\sqrt{r/\lambda(p^-)}.                                      \tag{14}
$$
Otherwise keep it. Write $`p`$ for its post-check value and $`e=z_t-p`$. A reset sends the quantized score, not the shadow trajectory. The sender's signal is the most recently delivered quantized reset multiplied by the decay from its timestamp, initially zero. Choose $`L_1`$ sufficiently large relative to $`L_2`$ in (4).

Halt at the first check where $`|z_t|>R_H'`$ or at the $`N`$th threshold reset, $`N=\lfloor\nu B\rfloor`$, not counting the initial reset. A far check takes precedence, including at the first check. For accounting make the $`N`$th threshold reset in the shadow state but send a halt instead. Use $`Q`$ once a halt is delivered through the rest of the main range. The last endpoint $`S`$ has no check. The total main count is at most $`N+2`$.

Call a group active if its starting check is not a halt and no earlier halt occurred. At active starts $`|p|\le R_H'`$ and $`|e|\le C_1\sqrt r`$. The actual prescribed score increments are bounded under (4), so within a group $`t`$ to $`v=t-G`$,
$$
 |z_v-z_t|\le C_1(G/\sqrt S+R_H'G/S).
$$
The same holds at all intermediate indices and the shadow decay changes $`p`$ by at most $`C_1 R_H'G/S`$. In particular at every threshold reset, including the one counted at the cap,
$$
 0\le |e^-|-\sqrt{r/\lambda(p^-)}
       \le C_1(G/\sqrt S+R_H'G/S)=o(\sqrt r) .                        \tag{15}
$$
Indeed compare to the preceding post-check bound (14), using the Lipschitz threshold. All assertions below allow $`K_0`$ in $`S`$ to be taken sufficiently large after fixed parameters. The exponent can for example be increased to make $`G/\sqrt S=o(H^{-10})`$.

**Gaussian accounting on active groups.** With $`v=t-G`$ and $`\ell_t=\log(t/v)`$, the conditional transition in (9) for values before the next check acts as
$$
 p^-_{\rm next}=e^{-\ell_t/2}p,\qquad
 e^-_{\rm next}=e^{-\ell_t/2}e+\sqrt{1-e^{-\ell_t}}\,Z,\quad Z\sim\pi ,
                                                                         \tag{16}
$$
where this Gaussian transition is used **only under the heat weights**, not as an assertion about the actual conditional law. For smooth tests $`L(p,e)`$ with polynomially bounded derivatives, it gives
$$
 E[K_v L(p^-_{\rm next},e^-_{\rm next})\mid\mathcal F_t]
 =K_t\big(L(p,e)+\ell_t\mathcal M L(p,e)\big)+\operatorname{err}_t ,
 \qquad
 \mathcal M=\tfrac12(\partial_{ee}-e\partial_e-p\partial_p).            \tag{17}
$$
For all tests below $`\sum_{\rm active}[|\operatorname{err}_t|]=o(1)`$, still so after multiplying by $`O(1+H^2)`$. Indeed apply (9) with the known decayed $`p`$ as parameter, then expand (16) to first order in time. The Gaussian remainder is bounded by $`C_1(1+R_H')^p\ell_t^2`$ by applying the generator twice, with a fixed polynomial exponent. Use $`[K_t]\le C_1`$, $`\sum_t\ell_t=H+O(1+\log H)`$ and $`\max_t\ell_t\le C_1G/S`$. The notation for sums over active groups includes the indicator, known at the group's start. The same argument applies to a smooth function of $`z=p+e`$ with $`\mathcal M`$ replaced by $`\mathcal L`$.

**Exhaustion is rare under the weights.** Define a bounded smooth function $`u`$ by
$$
 \mathcal L u=\mu-\lambda,\qquad
 u'(z)=2e^{z^2/2}\int_{-\infty}^z(\mu-\lambda(y))e^{-y^2/2}\,dy .
$$
Its derivative has compact support by (13). With $`j`$ threshold resets already counted and elapsed log time $`w=\log(s_0/t)`$ use the potential
$$
 V=jr-\mu' w+\lambda(p)e^2+u(z_t).
$$
At a threshold reset this potential cannot increase: the increment $`r`$ is paid by $`\lambda(p^-)(e^-)^2`$. Between checks its Gaussian drift per log unit at an active state is
$$
 -\mu'+\lambda(p)(1-e^2)-\tfrac12 p\lambda'(p)e^2
       +\mu-\lambda(z_t)\le-\mu'+\mu+O(\sqrt r)<0 .                  \tag{18}
$$
The Gaussian second moment of its increment is $`O(\ell_t)`$, up to the summable second-order errors in (17). Indeed the local squared diffusion coefficient is $`(2\lambda(p)e+u'(z_t))^2=O(1)`$, or expand the square directly in (16).

Let $`\tau`$ be the first halt or $`S`$. At a far halt or $`S`$ keep the incoming state for accounting. If the initial check is already far, no threshold cap occurred; omit this path from the potential argument. Apply
$$
 (V')_+^2\le V_+^2+2V_+(V'-V)+(V'-V)^2
$$
from one post-check state to the next incoming state, multiply by $`K_v`$, and use (17) and (18). The coefficients in (17) here are $`O(1+H^2)`$ since $`jr,w=O(H)`$; the positive part at the **starting** state is known, so no derivative of it is used. The subsequent jump does not increase the positive square. Telescoping from the initial reset gives
$$
 [1_{\{\text{initial check not far}\}}K_\tau (V_{\rm stop})_+^2]
      \le C_1(1+H).
$$
At the cap, $`V_{\rm stop}\ge(\nu-\mu')H-O(1+\log H)`$. A far halt has weight $`o(1/H)`$ by (7), since at that time
$`\varphi(z_\tau)/P(z_\tau)\le H^{-4}`$
on choosing $`L_2`$ sufficiently large. Thus, writing $`E`$ for any halt before $`S`$,
$$
 [1_E K_\tau]\le C_1/H,\qquad [1_E K_\tau z_\tau^2]\le C_1 .           \tag{19}
$$
For the second estimate telescope the test $`z^4`$ up to $`\tau`$ by (9), using $`\mathcal L(z^4)=6z^2-2z^4`$ bounded above. This gives $`[K_\tau z_\tau^4]\le C_1(1+H)`$ including the initial moment, so Cauchy–Schwarz applies.

From a halt to $`S`$ the cost of using $`Q`$ in (5) is $`O(1)`$. Explicitly, for $`Y_t=1_{\{E,\ \tau\ge t\}}`$, apply (9) one step at a time on paths after entry. The test $`1`$ gives $`[Y_t K_t]\le C_1/H+o(1/H)`$ from (19); the terminal mass is at most the total entering mass plus the summed absolute errors. For the quadratic use $`P_{\log(t/(t-1))}(z^2)=z^2+(1-z^2)/t`$. Summing from each entry, dropping the nonnegative final moment, gives
$$
 \sum_{t=S+1}^{s_0}[Y_t K_t z_t^2/t]
 \le[1_E K_\tau z_\tau^2]+\sum_{t=S+1}^{s_0}[Y_t K_t/t]+o(1)=O(1).
                                                                         \tag{20}
$$
The sender's short implementation waits are treated next.

### 6. Pricing the dense schedule

The actual main cost is at most
$$
 \sum_{\rm active}\ell_t[K_t\mathcal B(z_t,p)]+O(1)+o(1),             \tag{21}
$$
using the exact post-check shadow $`p`$. To see this, allow a wait of $`m+G`$ uses after every pulse timestamp, including a halt. The sender's actual and comparison signals have magnitude at most $`C_1(1+R_H')`$, and both costs at any wait stage are bounded by
$`C_1 K_t(1+z_t^2+(R_H')^2)/t`$.
A pulse decision is made at the group start. Each pulse timestamp plus any fixed forward offset, truncated at $`S`$, is a stopping index. Use (7), padding missing timestamps at $`S`$. The total normalized charge over waits is at most
$$
 C_1(B+2)(m+G)(1+H)(1+(R_H')^2)/S=o(1).
$$
This upper bound allows overlapping waits. Outside waits the sender has the decayed quantization within $`H^{-3}`$ of the decayed shadow, or has switched to zero after a halt. On active groups the state and estimate change by at most the bound in (15) between checks. Lipschitz bounds on $`\mathcal B`$ over this range cost $`O((1+R_H')H^{-3})`$ per log unit for quantization and less for within-group variation. Finally replace $`K`$ within a group by its starting weight in expectation using (9) on $`1`$ with the known starting cost as coefficient. Each one-step error is counted with total multiplier at most $`C_1(1+(R_H')^2)\ell_t`$ inside that group. Replacing the sum of $`1/t`$ there by log length has total error $`o(1)`$ by elementary integral comparison. Equation (20) pays for the halted part. This gives (21).

Choose a smooth nonnegative function $`a_1`$ equal to $`c_*`$ on a neighborhood of zero, majorizing $`c`$ and agreeing with it outside a slightly larger neighborhood, so that for $`h=a_1/\lambda`$,
$$
 \pi h\le\bar a^2+2\eta.
$$
This is possible by (13) and the fixed positive minimum of $`\lambda`$. At active checks $`|e|\le C_1\sqrt r`$, hence
$`\mathcal B(z_t,p)\le a_1(p)e^2`$
for large $`H`$: on the same side of zero the quadratic formula is exact, and if the segment crosses zero use the larger price near zero.

Apply (17) to $`a_1(p)e^4`$. Its drift is $`6a_1(p)e^2+O(r^2)`$, uniformly because $`p a_1'(p)`$ is bounded. Each threshold reset drops its full incoming value and the initial value after the first reset is zero. The terminal value on nonreset paths is at most $`C_1 r^2`$ by the within-group bound, including at a far exit reached from an active start. The initially far paths contribute no active groups. Thus
$$
 6\sum_{\rm active}\ell_t[K_t a_1(p)e^2]
 \le \sum_{\rm resets}[K_t a_1(p^-)(e^-)^4]
               + O((1+H)r^2)+o(1),                                  \tag{22}
$$
where the sums over resets include the cap reset but exclude the initial one. By (15) the right-hand sum is at most
$$
 (1+o(1))r\sum_{\rm resets}[K_t h(p^-)(e^-)^2].
$$
Now telescope $`h(p)e^2`$. Its drift is $`h(p)+O(r)`$ and the final term is nonnegative. Therefore
$$
 \begin{aligned}
 \sum_{\rm resets}[K_t h(p^-)(e^-)^2]
 &\le\sum_{\rm active}\ell_t[K_t h(p)]+O(Hr)+o(1)\\
 &\le\sum_{\rm all\ groups}\ell_t[K_t h(z_t)]+O(H\sqrt r)+o(1)\\
 &\le H(\bar a^2+2\eta+o(1)).
 \end{aligned}                                                       \tag{23}
$$
We used $`|p-z_t|=O(\sqrt r)`$ on active states, then nonnegativity to include all groups. For the last line use (8) on the deterministic grid and (7) to pay $`O(1+\log H)`$ above $`n/H`$. Combining (21)–(23) shows that the main cost is at most
$$
 \left(\frac{\bar a^2+2\eta}{6}+o(1)\right)Hr,                         \tag{24}
$$
since $`Hr\to\infty`$.

### 7. Supplying the last log range with pulses

Merely abandoning the remaining $`O(\log H)`$ log units could spoil (2) when $`Hr`$ diverges slowly. We need only $`o(B)`$ additional pulses and cost $`O(1+r\log H)`$.

Form a deterministic grid from $`S`$ down to $`m`$. From $`s`$ decrease by
$`\max(\lfloor rs\rfloor,\lceil\sqrt s\rceil)`$
or by $`s-m`$ if smaller. Denote the points by $`s_i`$, with last point $`m`$, and log gaps by $`\ell_i`$. Adjacent ratios are bounded by two for large $`m_0,H`$. Except possibly for the last gap the fractional decrement is at least $`r/2`$, so the number of gaps is $`O(1+(1+\log H)/r)=o(B)`$. Moreover
$$
 \sum_i\ell_i^2=O(1+r\log H).                                        \tag{25}
$$
Indeed $`\ell_i\le C_1(r+s_i^{-1/2})`$ and the sum of $`1/s_i`$ over starts is bounded by comparison with the integral of $`x^{-3/2}`$ using the $`\sqrt{s_i}`$ decrement, treating the final shortened gap separately.

At every start $`s_i>m`$ send one pulse in the next $`U_i=\lfloor s_i^{1/3}\rfloor`$ slots, including offset zero, quantizing $`z_{s_i}`$ on $`[-C_2\sqrt{\log(2+s_i)},C_2\sqrt{\log(2+s_i)}]`$ to accuracy $`s_i^{-1/8}`$, saturating outside. These windows fit and are disjoint: the number of levels is $`O(s_i^{1/8}\sqrt{\log(2+s_i)})`$ and $`m_0`$ can be increased. Even at the last short gap the window fits before the end of the whole block, and any late receipt is ignored. Use a tag starting at remaining time $`s_i-m-U_i`$ or later, retaining the latest available tag. Before any tag is available take $`Q`$; this initial wait costs $`O(1)`$ by (7). On the final $`m`$ uses take $`Q`$.

For a stage $`m<t\le S`$ after the initial wait, let $`s`$ be the most recent grid start ($`s\ge t`$), and $`v`$ the most recent available start ($`v\ge s`$). Use $`\widehat p_t`$ equal to the quantization at $`v`$ times $`\sqrt{t/v}`$, clipped to $`[-R_t,R_t]`$. We have $`v\le C_3t`$ since the next start $`s_{i+1}`$ after $`v=s_i`$, if not $`m`$, satisfies $`s_{i+1}<t+m+U_{i+1}`$; use $`m<t`$ and adjacent ratios. The availability times are ordered by the spacing of the grid. Choose $`C_2`$ so large that saturation cannot alter the clipped exact value for these ratios, apart from the stated quantization precision.

To bound the cost in (5), use $`\mathcal B(z,p)\le c_*(z-p)^2`$. First compare with the fresh unquantized signal $`\sqrt t\,x_s/s`$. By [G, (23)] for the squared difference and (7), the cost is bounded by $`C_1\sum_i\ell_i^2`$. For the delay contribution the same conditional fourth-moment and density argument as [G, (27)] gives
$$
 [K_t(x_s/s-x_v/v)^2]\le C_1(v-s)/t^2 .
$$
The difference $`v-s`$ is the sum of intervening grid jumps. A jump of size $`s_i-s_{i+1}`$ can be counted at most $`m+U_{i+1}+1`$ times, each with $`t\ge c_1s_{i+1}`$, because a newer tag is already available after that wait. The jump to the endpoint $`m`$ need not be counted. Hence the sum is bounded by
$$
 C_1\sum_{i:\,s_{i+1}>m}
 (m+s_{i+1}^{1/3}+1)(s_i-s_{i+1})/s_{i+1}^2=O(1)
$$
by comparison to the integral of $`(m+x^{1/3}+1)/x^2`$ from $`m`$. Clipping the delayed exact value costs $`O(1)`$ by [G, (27)] for bounded ratios: the extra normalized squared cost at stage $`t`$ is at most
$`C_1 t^{-1}((2+H)^{-3}+(2+t)^{-3})`$
on choosing $`L_1`$ large, then $`m_0`$ large. The proof there uses only the conditional density estimate from $`v`$ and (7) at $`v`$, both valid for this deterministic choice of $`v`$. Quantization adds at most $`C_1\sum_{t>m} t^{-1-1/4}=O(1)`$ by (7). The squared triangle inequality proves the claimed tail cost by (25).

The main cap $`\lfloor\nu B\rfloor+2`$, early hash and tail fit within $`B`$ for large $`H`$. The tail cost and initial cost are $`o(Hr)`$. Apply (6) to (24) and let $`\eta\downarrow0`$. This proves (2). $`\square`$

**Scope.** The factor three compares the achieved upper bound on pulse loss with the optimal appointment loss; the true improvement could be larger. Nothing here charges the entropy of the event times. An appointment converse that treats every silence as a preannounced gap would miss the distinction in (1).
