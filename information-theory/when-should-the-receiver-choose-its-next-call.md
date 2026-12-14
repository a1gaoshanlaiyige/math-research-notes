# When should the receiver choose its next call?
## Predictable feedback appointments on singular channels

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. We use [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md), [How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), [How many times must the receiver speak?](how-many-times-must-the-receiver-speak.md) and [A geometric schedule for full feedback packets](a-geometric-schedule-for-full-feedback-packets.md), denoted [P], [L], [R] and [G].*

> **导读**　如果每次回传时能根据已经看见的内容预约下一次回传，而不是开局就排好所有时刻，能赚多少？答案取决于信道在两个方向上调整行方差的能力是否对称。对称时首项不变；不对称时，每个固定的正回传密度都严格受益。在高密度区间，一侧能调、另一侧完全不能调的信道，可把相对于全反馈的损失减半。
>
> 这里每条路径都不能超过预算。允许预约，不允许接收方在两次预约之间临时发起呼叫。后者即使保持沉默也会传递信息，下面的逆定理不适用。

### 1. Model and results

Fix a finite discrete memoryless channel $`W`$ without input constraint. Delete impossible outputs. In each column $`y`$, all positive entries must equal a common $`w_y`$. Write $`C`$ for capacity, $`Q>0`$ for the unique capacity-achieving output, and set
$$
 A(y)=\log(w_y/Q_y)-C,\qquad QA=0,\qquad V=QA^2=\sigma^2>0 .
$$
All rows have $`W_iA\le0`$. Take metric projections in $`L^2(Q)`$ onto the cone
$$
 K=\operatorname{cone}\{W_i/Q-1: W_iA=0\}.
$$
The two prices, their mean and the mean of their square roots are
$$
 c_\pm=\frac{\|\Pi_K(\mp A^2)\|^2}{8V},\qquad
 \Delta=\frac{c_++c_-}{2}>0,\qquad
 \bar a=\frac{\sqrt{c_+}+\sqrt{c_-}}2 .
$$
One price may vanish. All results are for each fixed channel, with constants allowed to depend on it. Logs are natural. No nonlattice hypothesis is needed.

Transmit a uniform message in exactly $`n`$ forward uses, with a list of size at most $`d\ge1`$ and maximal or average error at most $`\varepsilon`$. A noiseless packet leaving after use $`i`$ contains the output prefix through $`i`$ and is usable starting at use $`i+m+1`$, $`0\le m\le n`$. The first departure is predetermined. At each departure the receiver chooses the **next** departure, strictly later, or decides to make no more calls. This choice is a function of what it has seen through the present departure and is known to the sender on receipt of this packet. The appointment cannot be changed in between. At most $`B`$ packets may leave **on any path**.

Let $`M_{\rm ad}`$ denote the largest message count under these rules, $`M_B`$ that for at most $`B`$ predetermined times, and $`M_{\rm full}`$ that for all outputs returned with the same lag. Put
$$
 H=\log\frac{n+1}{m+1},\qquad D_{\rm ad}=\log(M_{\rm full}/M_{\rm ad}),
 \qquad \mathcal D(H,B)=H-B(1-e^{-H/B}),
$$
where $`\mathcal D(H,0)=H`$. By [L] and [G], in the regime $`H\to\infty`$, $`B=o(H^2)`$,
$$
 \begin{aligned}
 \log(M_{\rm full}/d)&=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H+O(1),\\
 \log(M_{\rm full}/M_B)&\sim\Delta\mathcal D(H,B).
 \end{aligned}
$$
Here $`\Phi,\varphi`$ denote the standard normal distribution function and density.

**Theorem.** In this regime:

1. If $`B/H\to0`$, then $`D_{\rm ad}\sim\Delta H`$.
2. If $`B/H\to b\in(0,\infty)`$, then $`D_{\rm ad}/H\to J(b)>0`$. The one-dimensional Gaussian problem in §2 specifies $`J`$ with a finite-horizon error bound. Moreover
$$
 J(b)\le\Delta[1-b(1-e^{-1/b})],\qquad
 \text{with equality if and only if }c_+=c_- .                     \tag{1}
$$
3. If $`B/H\to\infty`$, then
$$
 \boxed{\displaystyle D_{\rm ad}\sim\bar a^2\frac{H^2}{2B}.}         \tag{2}
$$

The assertions are uniform in $`d`$ and in $`\varepsilon`$ on compact subintervals of $`(0,1)`$. The constructions give deterministic maximal-error codes. The converse also permits independent random tapes by conditioning, imposing the packet cap pathwise.

In particular when the cone is a linear space the prices coincide, so $`\Delta\mathcal D(H,B)`$ still gives the loss to first order throughout. At the other extreme the one-sided unused-row example of [P, §2] has one zero price. Its high-density loss in (2) is **half** the predetermined loss. In general the ratio tends to
$$
 \frac{\bar a^2}{\Delta}
 =\frac12+\frac{\sqrt{c_+c_-}}{c_++c_-}.
$$
These are ratios of losses in log message count, not ratios of error probabilities. Nothing in the theorem asserts the same laws under a fixed bit budget per call or a constraint on expected forward length. In particular the system is different from [variable-length stop feedback with a few decoding times](https://arxiv.org/abs/2205.15399).

### 2. The Gaussian scheduling problem

Let $`\pi`$ be standard normal measure. In **logarithmic time** use the Ornstein–Uhlenbeck semigroup
$$
 P_u h(z)=E h(e^{-u/2}z+\sqrt{1-e^{-u}}\,Z),\qquad Z\sim\pi .
$$
Write $`\pi h=\int h\,d\pi`$, $`c(z)=c_\pm`$ for $`\pm z>0`$, $`f(z)=c(z)z^2`$ and $`c_*=\max(c_+,c_-)`$. Assign $`c(0)`$ either price. For a call with score $`z`$ and log gap $`\ell`$ define its cost
$$
 \begin{aligned}
 g(z,\ell)
  &=\int_0^\ell P_u f(z)\,du-(1-e^{-\ell})f(z)\\
  &=\int_0^\ell(1-e^{-(\ell-u)})P_uc(z)\,du .                        \tag{3}
 \end{aligned}
$$
Indeed $`\mathcal L=(\partial_{zz}-z\partial_z)/2`$ gives $`\mathcal L f=c-f`$ off zero. There is no delta mass because $`f'`$ is continuous. Differentiating the Gaussian convolution for $`u>0`$ and integrating by parts on the two half-lines gives
$`P_u f=e^{-u}f+\int_0^u e^{-(u-v)}P_v c\,dv`$,
which proves (3). Also
$$
 P_uc(z)=c_-+(c_+-c_-)\Phi(z/\sqrt{e^u-1})\quad(u>0).
$$
On compact time intervals $`g`$ is jointly continuous even on the two-point compactification $`[-\infty,\infty]`$, by the second formula in (3). We have
$$
 0\le g(z,\ell)\le c_*p(\ell),\quad
 \pi g(\cdot,\ell)=\Delta p(\ell),\qquad p(\ell)=\ell-1+e^{-\ell}.
                                                                         \tag{4}
$$
Uniformly off any fixed neighborhood of zero, $`2g(z,\ell)/\ell^2\to c(z)`$ as $`\ell\downarrow0`$. Formula (3) identifies
$`\mathcal G(z,1-e^{-\ell})=\varphi(z)g(z,\ell)`$
in [G, (8)] by the change of variable $`u=-\log(1-r)`$ there and homogeneity of $`f`$ under positive dilations.

**Finite problem.** Fix $`T>0`$. Start at time zero with law $`\pi`$. Make a call then; at that and each subsequent call observe the current Gaussian state and choose a positive interval length $`\ell`$ up to the remaining time. Pay $`g(z,\ell)`$ and pass to the next state by $`P_\ell`$. The last interval ends at $`T`$, with no call at $`T`$. A finite policy uses a finite tree of choices between finitely many lengths at each vertex, splitting the state line by finitely many thresholds. Allow finite mixtures of such policies, selected independently before starting. Let $`F_T(\beta)`$ be the infimum of expected total cost divided by $`T`$ when the **expected** number of calls, including the initial one, is at most $`\beta T`$.

For every $`T>1/b`$ the value in (1) satisfies
$$
 F_T(b+1/T)\ \le\ J(b)\ \le\ F_T(b),\qquad
 F_T(b)-F_T(b+1/T)\le\frac{c_*}{bT-1}.                               \tag{5}
$$
In particular $`J(b)=\lim_{T\to\infty}F_T(b)`$. The gap estimate follows directly from convexity and monotonicity by mixing policies at fixed $`T`$, and $`0\le F_T\le c_*`$ on $`[1/T,\infty)`$. The lower and upper bounds, with the coding liminf and limsup in place of $`J`$, will be proved separately. The expectation constraint belongs to the auxiliary problem only; the code will respect the cap on every path.

**Dual form.** For a charge $`\gamma>0`$ per call let $`v_\gamma(t,z)`$ be the infimum of expected cost plus charges starting at state $`z`$ with time $`t`$ left. For continuity set $`v_\gamma(0,z)=\gamma`$; when the horizon is exhausted we use **zero** continuation value instead. On $`[0,T]`$ times the compactified line this function is continuous and bounded by $`\gamma+c_*T`$. It satisfies
$$
 \begin{aligned}
 v_\gamma(t,z)&\le\gamma+g(z,t),\\
 v_\gamma(t,z)&\le\gamma+g(z,\ell)+P_\ell v_\gamma(t-\ell,\cdot)(z)
                                    &&(0<\ell<t),\\
 F_T(\beta)&=\sup_{\gamma>0}\{T^{-1}\pi v_\gamma(T,\cdot)-\gamma\beta\}
                                    &&(\beta>1/T).                    \tag{6}
 \end{aligned}
$$
To see this, first allow at most $`N`$ calls. Start with $`v_1=\gamma+g(z,t)`$, abbreviating the charge in the subscript notation. For $`N\ge2`$ take the minimum of $`v_1`$ and
$$
 \min_{0\le\ell\le t}
 \{\gamma+g(z,\ell)+P_\ell v_{N-1}(t-\ell,\cdot)(z)\}.
$$
Extending to the endpoints does not improve the optimum: $`\ell=t`$ adds a redundant charge, and $`\ell=0`$ adds a charge to the preceding value, which is attainable to arbitrary precision with the larger budget. Formally the recursive functions decrease in $`N`$ by induction. The Gaussian kernels preserve joint continuity on the compactified line, including at time zero, as seen directly from their formula. Write $`\ell=rt`$ and minimize over $`0\le r\le1`$ to get continuity at every stage. For fixed initial time the values can be approached uniformly in the starting state by finite policies: at a vertex use continuity and compactness to partition the line into finitely many intervals and choose one near-optimal admissible gap on each. Recurse at the finitely many ensuing times. Conversely induction gives the lower bound on every finite policy.

The convergence is uniform: a policy within $`\eta`$ of optimal has expected count at most $`(\gamma+c_*T+\eta)/\gamma`$. If it reaches its $`N`$th call, ending there with the entire remaining gap costs at most $`c_*T`$ extra, on an event of probability at most $`(\gamma+c_*T+\eta)/(N\gamma)`$. This proves the first two statements in (6) and identifies the infimum averaged over $`\pi`$ with $`\pi v_\gamma`$. Finally a supporting line of the convex function $`F_T`$ at an interior point has slope $`-\gamma\le0`$ and gives the last equality by minimizing the charged criterion. Slope zero is covered by taking $`\gamma\downarrow0`$, since equally spaced, increasingly frequent calls have cost tending to zero by (4).

### 3. Moving the Gaussian law to random appointments

Time indices $`s`$ count **remaining** uses, so information increases as $`s`$ decreases. Write $`\mathcal F_s`$ for the output prefix through use $`n-s`$, including any conditioned random tapes. Use the decoder's predictive laws $`q_s`$ for the converse and the prescribed predictive laws of [G, §6] for coding. In the two cases respectively take the translated score of [G, §2] and the untranslated score of [G, §6]. The recursion and relevant weights are
$$
 \begin{aligned}
 x_{s-1}&=x_s+\xi_{q_s}(Y),\quad
 \xi_q(y)=(A(y)-\log(q_y/Q_y))/\sigma\quad(q_y>0),\\
 z_s&=x_s/\sqrt s,\qquad K_s=s^{-1/2}\varphi(z_s),\qquad
 P_0^{\rm tail}(z)=(1+z^2)^{-2}.
 \end{aligned}
$$
The tail profile is unrelated to the semigroup. We always have
$`x_n/\sqrt n=-\Phi^{-1}(\varepsilon)+O((1+H)/\sqrt n)`$.
Normalize expectations by writing
$$
 [X]=\frac{\sqrt n}{\varphi_\varepsilon}E X,\qquad
 \varphi_\varepsilon=\varphi(\Phi^{-1}(\varepsilon)).
$$

In the converse take a code at optimal size. Every adaptive code can be run with full feedback of the same lag. By comparison also with no feedback, $`0\le D_{\rm ad}\le C_1(1+H)`$. The cutoff converse of [R, §2] is unaffected: no transmission in the last $`m`$ uses can depend on an output from within those uses. In particular [G, (2)–(3)] give nonnegative deficits $`d_s`$ with
$$
 \sigma\sum_{s>m\vee m_0}[d_s]\le D_{\rm ad}+O(1),                    \tag{7}
$$
where $`m_0`$ is a sufficiently large fixed constant. Use the first-exit convention of [G, §2], keeping only paths alive at $`s`$, those not yet outside $`|z_t|\le\sqrt{\lambda\log t}`$ for any $`n\ge t\ge s`$, with $`1<\lambda<5/4`$ as there. Set $`W_s=K_s1_{\rm alive}`$ for this proof only; this weight is not a channel row. In the prescribed process assume (as in [G]) the normalized signal is bounded by $`C_1\sqrt{\log(2+s)}`$ and take $`W_s=K_s`$, without stopping.

Work down to a cutoff $`S\ge m\vee m_0\vee H^{K_0}`$, with $`K_0`$ fixed sufficiently large. The following rules hold in both cases. The constants in $`O(\cdot)`$ may depend on fixed tests.

* For any bounded stopping index $`\tau\in[S,n]`$,
$$
 [W_\tau]=1+o(1).
                                                                         \tag{8}
$$
For deterministic $`S\le s\le n/H`$ and a continuous test $`h`$ on the compactified line,
$$
 [W_s h(z_s)]=\pi h+o(1)                                               \tag{9}
$$
uniformly.
* Consider any family of intervals $`[v,s]`$ with disjoint use sets $`v<t\le s`$ along each path. The start $`s`$ is a stopping index, membership in the family is decided by that time, and $`v`$ is known at $`s`$. Write $`\ell=\log(s/v)`$. For a fixed smooth test $`h`$ constant outside a compact set on either side (possibly different constants), one can replace
$$
 E[W_v h(z_v)\mid\mathcal F_s]\quad\text{by}\quad W_s P_\ell h(z_s)
                                                                         \tag{10}
$$
with sum of **absolute** errors, in normalized expectation, $`o(1)`$. The sum includes each reached interval once, even when the number is random. A finite choice of tests known at $`s`$ is allowed. For the prescribed process the error is $`O((1+\log S)^p/\sqrt S)`$, and smooth tests with polynomially growing derivatives and values, of fixed degree, are allowed. Here and below a fixed exponent $`p`$ may increase.

To prove these rules propagate the terminal test backward, before stopping, by
$$
 t^{-1/2}\varphi(z)P_{\log(t/v)}h(z),\qquad z=x/\sqrt t .
$$
This is the heat extension from $`v`$, as is seen by multiplying the two Gaussian densities. Its space derivatives of orders $`j=0,\ldots,4`$ are bounded by $`C_1 t^{-(j+1)/2}`$ times a polynomial in $`|z|`$ times $`\varphi(z)`$, uniformly even for $`v=t`$. Time derivatives are covered by the heat equation. The conditional Taylor errors before an exit therefore satisfy [G, (7)] with constants independent of the announced $`v`$. Summed only over running paths they are $`o(1)`$ after normalization, by (7) and [G, (6)]. At the first exit the weight $`K_t`$ is $`o(1)`$ times the positive function $`K_t+t^{-3/4}P_0^{\rm tail}(z_t)`$, whose normalized expectation at the exit stopped at $`S`$ is bounded by [G, (6)]. There can be at most one first exit. This proves (10) by conditioning and summing the one-step errors **inside** each interval. For prescribed laws the error per step before normalization is bounded by
$`C_1(1+\log t)^p t^{-2}P_0^{\rm tail}(z_t)`$,
using the derivative envelope and bounded increments with conditional mean $`O(\log(2+t)/t)`$ and second moment $`1+O(\sqrt{\log(2+t)/t})`$. Sum with [L, (14)],
$$
 E P_0^{\rm tail}(z_t)\le C_1\sqrt{t/n}.                              \tag{11}
$$
For $`h=1`$ the extension does not depend on the terminal time, so the error estimates telescope also to an unannounced stopping index. Since $`[W_n]=1+o(1)`$ this proves (8). Formula (10) with deterministic endpoints $`n,s`$ gives (9), first for the smooth test class and then by uniform approximation and (8). In this argument $`s/n\to0`$, so the Gaussian transition tends to $`\pi`$.

For later use define the sum over a partition by
$$
 \langle X\rangle=\sum_{\rm intervals}[W_s X].
$$
A pathwise cap $`N`$ on the number of pieces gives $`\langle1\rangle\le(1+o(1))N`$ by padding unused start indices with the endpoint and using the uniform (8). Suppose the deterministic range partitioned has log length $`H+O(1+\log H)`$, all log gaps are bounded by a fixed $`L`$, and $`N=O(H^2)`$. For each fixed smooth $`h`$ constant on either tail,
$$
 \left\langle\int_0^\ell P_u h(z_s)\,du\right\rangle
        =H\pi h+o(H),\qquad \langle\ell\rangle=H+o(H).                \tag{12}
$$
Indeed, for each fixed $`0\le u\le L`$ use (10) just on the intervals with $`u\le\ell`$, up to $`\lceil se^{-u}\rceil`$. The log rounding error is $`O(1/S)`$ per interval, harmless by bounded $`\mathcal Lh`$ and (8). Integrating over $`u`$ yields the sum over all deterministic stages $`t`$ in range, weighted by $`\log(t/(t-1))`$, of $`[W_t h(z_t)]`$: endpoints of the subintervals in the integral have measure zero. Apply (9), charging $`O(1+\log H)`$ for the initial portion above $`n/H`$ by (8).

### 4. Converse with a pathwise packet cap

Use the range from $`s_0=\lfloor n/H\rfloor`$ down to $`S=\max(m,m_0,\lceil H^{K_0}\rceil)`$, of log length $`H+O(1+\log H)`$. Split at packet **receipts** and insert deterministic cuts as needed. At any start the next receipt or cut is known from the starting prefix. Conditional on this prefix and the true message all the inputs until that boundary are fixed, even when previous calls are still in transit. Indeed departures through the prefix, their pending receipts, and the first future departure if any are already determined. Nothing can be learned from a change of plan during the intervening silence. Thus the silent-interval condition of [G, §3] holds.

For bounded log gaps and $`O(H^2)`$ pieces, [G, (10)] and (7) give, for any fixed compact set $`I`$,
$$
 D_{\rm ad}+O(1)\ \ge\
       \langle 1_{\{z_s\in I\}}g(z_s,\ell)\rangle-o(1).               \tag{13}
$$
One may restrict to any selected pieces recognizable at their start. Indeed condition on a reached starting prefix, alive and in $`I`$, but do not stop the interval at future exits. The additive error $`O(s^{-c}/\sqrt s)`$ in the unscaled interval bound is at most $`C_I s^{-c}K_s`$ there. Use (8) and choose $`K_0`$ large after fixing the compact set and gap cap. Nonnegativity covers omitted pieces. This argument does not assume that the decoder's predictions are constant between calls.

**Finite density.** Suppose $`B/H\to b\in(0,\infty)`$. Fix $`T>1/b`$ and overlay the deterministic cuts $`\lfloor s_0 e^{-jT}\rfloor`$ through the last complete block above $`S`$. Discard the final incomplete block. The number of complete blocks is $`H/T+o(H)`$. Each actual log length is $`T+O(1/S)`$, and there are at most $`B+H/T+o(H)`$ pieces in total.

The compact restriction in (13) can be removed at cost $`\eta H+o(H)`$ for any $`\eta>0`$. In fact for gaps bounded by $`2T`$ take a compactly supported smooth function $`0\le\chi\le1`$ with $`\pi(1-\chi)`$ arbitrarily small. For $`|z|`$ sufficiently large $`P_u\chi(z)\le1/2`$ uniformly over $`0\le u\le 2T`$. Apply (12) with $`1-\chi`$ and use $`g\le c_*\ell`$.

On each block of actual log length $`T'`$ apply (6) with the actual remaining horizon to every piece. The term $`W_s P_\ell v_\gamma(t-\ell,\cdot)(z_s)`$ for a nonterminal piece can be replaced in expectation by $`W_v v_\gamma(t-\ell,z_v)`$ using (10). For a rigorous uniform error, approximate the continuous family $`v_\gamma(t,\cdot)`$ for $`0\le t\le 2T`$ by a fixed finite family of smooth tests as in (10) to accuracy $`\eta`$, using compactness. Choose the approximant by the known $`t-\ell`$. The extra error is $`O(\eta H)`$ by (8), since here the piece count is $`O(H)`$. At terminal pieces take no continuation. Hence the potential terms telescope within each block. Its starting value has normalized expectation $`\pi v_\gamma(T,\cdot)+o(1)`$ uniformly by (9) and continuity. Taking the compact error and approximation error to zero gives
$$
 \liminf\frac{D_{\rm ad}}H
 \ \ge\ T^{-1}\pi v_\gamma(T,\cdot)-\gamma(b+1/T).
$$
The cutoff exponent can depend on these fixed approximation parameters without changing the limit. Taking the supremum in (6) proves the lower bound of (5).

**Sparse returns.** When $`B/H\to0`$, overlay a geometric mesh of fixed log step $`L`$ as above, retaining also the final piece. Then $`N\le B+H/L+o(H)`$ and gaps are at most $`2L`$. Remove the compact restriction as just done. By (3), $`g(z,\ell)\ge\int_0^\ell P_u c(z)\,du-c_*`$. Apply (12) to smooth compact minorants of $`c`$ with integrals arbitrarily close to $`\Delta`$. The lower limit of $`D_{\rm ad}/H`$ is at least $`\Delta-c_*/L`$. Send $`L`$ to infinity. No feedback gives the matching upper bound.

**Dense returns.** Choose a smooth nonnegative compactly supported function $`\psi\le\sqrt c`$ vanishing on a neighborhood of zero, with $`\pi\psi\ge\bar a-\eta`$. Overlay a sufficiently fine fixed geometric mesh of step $`\delta>0`$, so that all gaps are at most $`2\delta`$ and
$$
 g(z,\ell)\ge (1-\eta)\ell^2\psi(z)^2/2
$$
by (4) and the ensuing limit. By (12) and $`|P_u\psi-\psi|\le u\|\mathcal L\psi\|_\infty`$, decreasing $`\delta`$ if necessary, $`\langle\ell\psi(z_s)\rangle\ge H(\bar a-2\eta-o(1))`$. With $`I`$ containing the support of $`\psi`$, Cauchy–Schwarz in (13) gives
$$
 D_{\rm ad}+O(1)\ge
 \frac{(1-\eta)H^2(\bar a-2\eta-o(1))^2}
      {2(1+o(1))(B+H/\delta+o(H))}-o(1).                             \tag{14}
$$
Take $`\eta<\bar a/3`$. This also gives a strictly positive lower bound at any fixed finite density after dividing by $`H`$. When $`B/H\to\infty`$ the mesh cost is negligible, and $`H^2/B\to\infty`$. Send $`\eta`$ to zero for the lower bound in (2).

### 5. Transferring a schedule into a code

For the constructions assume $`B/H`$ is bounded below by a positive constant. Voluntarily increase $`m`$ to $`m\vee m_0`$ if needed, changing the benchmark by $`O(1)`$. Continue to use $`H`$ for the original log length. Set
$$
 a=\lfloor n/4\rfloor,\quad s_0=n-a,\qquad S=\lceil m H^{K_0}\rceil .
$$
Then $`S<s_0`$ for large $`H`$ and $`\log(s_0/S)=H+O(1+\log H)`$. We describe log schedules on this main range, now using packet **departures**. The first departure at $`s_0`$ corresponds to the prefix through $`a`$ uses. Except for a possible last truncated gap to $`S`$, the gaps in forward uses will be longer than $`m`$. Hence the sender knows each scheduled departure by the time it occurs. At departure $`s`$ the receiver chooses the next departure from the available prefix and the prescription. The score at $`s`$ is the **prescribed-law** score, reconstructible by the sender on receipt.

Put $`k(y)=\Pi_K(-yA^2/(2\sigma))`$ for a real argument $`y`$. Over each gap from $`s`$ to $`v`$, use $`q_t=Q`$ for the first $`m`$ uses or to the end if sooner. For the rest of this gap prescribe
$$
 q_t/Q-1=k(\widehat y_t),\qquad
 \widehat y_t=\operatorname{clip}
     \left(\frac{x_s}{s},
      \left[-\frac{R_t}{\sqrt t},\frac{R_t}{\sqrt t}\right]\right),
 \qquad R_t=L_1\sqrt{\log(2+\min(t,H))}.                              \tag{15}
$$
The sender can realize these prescriptions by active-row mixtures as in [G, (21)]. Before the first receipt, during waits, and whenever explicitly taking $`Q`$, use $`\widehat y_t=0`$. Take $`m_0`$ sufficiently large after fixing $`L_1`$. The first $`a`$ uses and final $`m`$ uses have law $`Q`$.

Write
$$
 \mathcal B(u,v)=f(u)-f(v)-f'(v)(u-v),\qquad
 \mathcal E=\sum_{t>m}[K_t\mathcal B(x_t/t,\widehat y_t)] .            \tag{16}
$$
This is the proxy loss, with $`0\le\mathcal B(u,v)\le C_1(u-v)^2`$. The brackets now refer to prescribed laws. The following two transfer facts explain why optimizing (3) is sufficient.

**Gap transfer.** For any selected family of at most $`O(H^2)`$ disjoint main gaps with bounded log lengths and known endpoint at each start, using (15) with the wait, the corresponding part of $`\mathcal E`$ is
$$
 \sum_{\rm selected}[K_s g(z_s,\ell)] + o(1).                         \tag{17}
$$
We include details because starts chosen by the receiver need not have the same distribution as predetermined starts. For any stopping index $`\tau`$ between $`S`$ and $`n`$,
$$
 [\tau^{-1/2}P_0^{\rm tail}(z_\tau)]\le C_1(1+H).                    \tag{18}
$$
Indeed one-step conditional changes in expectation of this profile have absolute value at most $`C_1 t^{-3/2}P_0^{\rm tail}(z_t)`$ by Taylor expansion, since the increments are bounded, the mean is $`O(\log(2+t)/t)`$ and the normalized polynomial tail has bounded logarithmic derivatives in space and under dilations. Sum to the stop with (11).

For a fresh uncut comparison with $`x_s/s`$ throughout, [G, (23)] gives the conditional sum multiplied by $`\sqrt s`$ equal to $`\varphi(z_s)g(z_s,\ell)+O((1+|z_s|)^p s^{-c_0})`$ for some $`c_0>0`$. The polynomial dependence follows directly there: in the scaled summand the factor $`\varphi((z_s+Y)/\sqrt{1-u})`$ and its derivatives absorb all powers of $`z_s+Y`$, while $`k(z_s)`$ and $`f(z_s)`$ contribute at most quadratic factors. The smoothing and integration errors therefore grow at most polynomially in $`z_s`$. This comparison is under the **actual prescribed law**, whose increments satisfy the bounds in [G] for every adaptive policy here.

First restrict to $`|z_s|\le A_0\sqrt{\log H}`$. Taking $`L_1`$ large after fixing $`A_0`$ makes clipping inactive there. By the conditional fourth-moment estimate in [G, (23)] each of the at most $`m`$ waiting terms, multiplied by $`\sqrt s`$, costs at most $`C_1(1+z_s^2)/s`$, both with and without waiting. Sum both errors via (18) over $`O(H^2)`$ starts, using $`s\ge S\ge mH^{K_0}`$ and the polynomial lower bound on $`P_0^{\rm tail}`$ on this range. They give $`o(1)`$ for large fixed $`K_0`$.

On the complementary tail the conditional sum multiplied by $`\sqrt s`$ is bounded by $`C_1e^{-c_1 z_s^2}`$ even with clipping and waiting. This follows by Cauchy–Schwarz from the conditional fourth moment of $`x_t-x_s`$ and the conditional Gaussian density bound in [G, (23)], using $`|\widehat y_t|\le |x_s|/s`$ throughout a gap. Its comparison $`\varphi(z_s)g(z_s,\ell)`$ has the same type of bound. The decay exponent can be fixed independently of $`L_1`$ by choosing $`m_0`$ large afterwards: increments stay uniformly bounded and the drift over $`j`$ steps is at most $`C_1 L_1^2 j\log(2+s)/s\le C_2\sqrt j`$ on bounded time ratios, with $`C_2`$ fixed. Thus a sufficiently large $`A_0`$ makes both bounds at most $`C_1 H^{-5}P_0^{\rm tail}(z_s)`$ on the tail. Use (18) again. This proves (17).

**Message transfer.** Suppose the schedule gives $`\mathcal E\le (\Lambda+o(1))D_0`$ for some fixed $`\Lambda>0`$ and $`D_0\to\infty`$ with $`D_0=O(H)`$, uniformly for the prescribed initial scores above. Then
$$
 \limsup D_{\rm ad}/D_0\le\Lambda .                                    \tag{19}
$$
For clarity take target
$`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H-(1+2\eta)\Lambda D_0`$
for $`\log(M/d)`$ up to integer rounding, and $`x_n=(nC-R)/\sigma`$. Use the construction at the end of [G, §6]. The independent assignment for each message at a prefix slot is indexed by the received transcript (including appointments) and an early hash label computable from the first full packet. Use an initial iid maximizing word through use $`a+m`$ and an independent maximizing suffix word per label and message for the last $`m`$ slots. The label is purely auxiliary, not used in the schedule. Conditional on a fixed output path, competitors follow the same appointments, so their compatibility probability is still $`\exp(-R-\sigma x_0)`$. The expected interference charge remains $`O(n^{-1/2})`$ by [L, (24)] in its terminal comparison form, namely the second inequality using (11) at $`m`$ and a maximizing iid suffix.

The same replacement argument [L, (25)–(27)] applies. Conditional on earlier assignments, reaching weights and current transcripts are fixed before the fresh choices at each time. Within a label, arbitrary reuse across histories is allowed by that argument; across labels choices stay independent. Before the initial receipt all assignments use the maximizing law, and later the bound $`R_t`$ in (15) is unchanged. Thus the absolute centered error and terminal comparison error cost $`O(n^{-1/2})`$ in expectation. By [G, (22)] the total expected message-average nonnegative charge including (16) is at most
$$
 \frac{\varphi_\varepsilon}{\sigma\sqrt n}
       ((\Lambda+o(1))D_0+O(1)).
$$
Choose a realization and retain at least a fraction $`\eta/(1+\eta)`$ of messages at cost at most $`1+\eta`$ times the bound. Leave the controls and appointments unchanged. The initial expansion at the end of [G] gives success at least $`1-\varepsilon`$ for each retained message for large $`n`$. Deletion has bounded log cost. Let $`\eta\downarrow0`$ to get (19).

### 6. Finite density: implementing an expected budget under a hard cap

Fix $`B/H\to b\in(0,\infty)`$ and $`T>1/b`$. Choose $`1/T<b'<b''<b`$. Start with a finite mixture in §2 of expected count at most $`b'T`$ and expected cost at most $`T(F_T(b')+\eta)`$. We first produce one **finite deterministic** Gaussian policy on a longer block of length $`U=JT`$, with at most $`\lfloor b''U\rfloor`$ calls on every path and expected cost per unit time at most $`F_T(b')+3\eta`$.

To do this, concatenate $`J`$ independent choices of the length-$`T`$ design, restarting each prescription at the deterministic block boundary, but observing one stationary Gaussian process throughout. Its covariance is $`e^{-|t-t'|/2}`$; all finite-dimensional laws used here follow by the transitions $`P_u`$. Let $`N_j`$ be the uncapped count in block $`j`$. These are bounded, stationary, and $`\operatorname{Cov}(N_j,N_{j+k})\to0`$. In fact only finitely many observation times in each block are possible, and the joint Gaussian vectors of two distant blocks converge to independent copies because cross covariances vanish. The finite threshold rules have discontinuities only on null sets. The variance of the average count therefore tends to zero by Cesàro summation. The probability of exceeding $`\lfloor b''U\rfloor`$ tends to zero. At the last allowed call, if the proposed next boundary precedes $`U`$, replace it by $`U`$. Costs change only on the excess event and increase by at most $`c_*U`$ there by (4). Choose $`J`$ sufficiently large and fix the mixture choices to one realization with no higher expected cost. This proves the assertion. No schedule randomness remains.

Place copies of this fixed longer block by taking integer parts of $`s_0e^{-jU}`$, down to the last complete block above $`S`$. Within each block use the same rule, rounding timestamps at nominal log offsets by the same formula. The tree has a positive minimum gap, so for large $`H`$ the rounded spacings exceed $`m`$ and log-rounding errors are $`O(1/S)`$. At block boundaries use one call, the start of the next block. The total count is at most $`b''(H+O(1+\log H))<B`$ eventually. Use $`Q`$ for the unused final segment through $`m`$. This costs $`O(1+\log H)`$ in (16), since $`[K_t z_t^2]\le C_1`$ by (11) and $`\log(S/m)=O(1+\log H)`$. The initial segment through use $`a`$ costs $`O(1)`$.

For a complete block below $`n/H`$, its normalized sum in (17) tends to its Gaussian expected cost, uniformly over such blocks. Here is the joint-law justification. For any finite list of its possible observation times $`s_1>\cdots>s_k`$ and smooth tests $`h_i`$ constant on the tails, the expectation
$$
 \left[K_{s_k}\prod_{i=1}^k h_i(z_{s_i})\right]
$$
converges to the stationary Gaussian expectation of the product at the nominal log offsets. Starting at the last test, use (10), then (9) at the first. Products and Gaussian transitions of the tests can be uniformly approximated by smooth tests constant on the tails by compactified continuity; changing a gap by $`o(1)`$ gives a uniform $`o(1)`$ change for these fixed functions. This proves convergence for continuous tests on the compactified product by finite sums of products. Threshold events are continuity sets and $`g`$ is bounded continuous on this fixed time range. Applying the joint law on the finitely many branches gives the claimed cost. There are only $`O(1+\log H)`$ earlier blocks, costing $`O(1)`$ each by (8), (17) and the finite tree bound, up to the total $`o(1)`$ transfer error.

Apply (19) with $`D_0=H`$, then let $`\eta\downarrow0`$ and $`b'\uparrow b`$, using continuity of $`F_T`$ at $`b`$. This proves the upper bound of (5). Together with §4 and the gap in (5) it proves existence of $`J(b)`$.

**When is adaptivity strictly useful?** If $`c_+=c_-=\Delta`$, then $`g(z,\ell)=\Delta p(\ell)`$. In the Gaussian problem Jensen's inequality over all reached gaps with their probability weights gives
$`F_T(b)\ge\Delta b\,p(1/b)`$,
because the lengths sum to $`T`$ and the expected count is at most $`bT`$. Indeed $`r p(1/r)`$ decreases with $`r>0`$. Equally spaced predetermined packets give the matching limit by [G].

If $`c_+\ne c_-`$, take $`\ell=1/b`$ and the horizon $`T=2\ell`$. Use exactly two calls, with first gap $`v`$ chosen at the first call. Given its score $`z`$, the expected total cost equals
$$
 \int_0^{2\ell}P_u f(z)\,du-R(v,z),\qquad
 R(v,z)=(1-e^{-v})f(z)+(1-e^{-(2\ell-v)})P_v f(z).
$$
By (3),
$$
 \partial_v R(\ell,z)=
 (1-e^{-\ell})P_\ell c(z)-\int_0^\ell e^{-(\ell-u)}P_u c(z)\,du .
$$
For $`1\le z\le2`$, the explicit expression for $`P_uc`$ in §2 shows this is strictly of sign $`-\operatorname{sgn}(c_+-c_-)`$, uniformly on this interval. Thus change $`v`$ slightly from $`\ell`$ in that direction on this interval alone. This finite policy strictly lowers the stationary cost from $`2\Delta p(\ell)`$ with the same count. Use the upper bound in (5) to prove (1).

### 7. Dense returns: an adaptive clock with a hard cap

Suppose $`r=H/B\to0`$, $`Hr=H^2/B\to\infty`$. The desired local call rate per log unit is about $`\sqrt{c(z)}/(r\bar a)`$. We first smooth this rule and reserve a fraction of the calls.

Choose $`0<\mu<\mu'<\nu<1`$ and a smooth function $`\lambda`$ bounded above and bounded away from zero, equal to $`\mu`$ on both tails and with $`\pi\lambda=\mu`$. The symbol $`\lambda`$ here is not the exit parameter of §3. One can arrange
$$
 \pi(c/\lambda)\le\bar a^2+\eta.                                      \tag{20}
$$
Indeed use $`\lambda=\mu(1+\theta h)`$, where $`h`$ is smooth, odd, compactly supported, bounded by one and approximating the sign function except near zero and far out. First approximate at fixed $`|\theta|<1`$; then take $`\theta`$ toward
$`(\sqrt{c_+}-\sqrt{c_-})/(\sqrt{c_+}+\sqrt{c_-})`$
and $`\mu`$ toward one, choosing $`\mu',\nu`$ afterwards. Even if a price is zero the corresponding side's integral is zero throughout this limit. All parameters are then fixed independently of $`H`$.

At a main departure $`s>S`$, propose the next boundary
$$
 v=\max(S,\lfloor s\exp(-r/\lambda(z_s))\rfloor).
$$
Use (15). Stop making main calls on reaching $`S`$ or on using $`N=\lfloor\nu B\rfloor`$ calls. If the $`N`$th proposed gap ends above $`S`$, finish that gap as prescribed and take $`Q`$ from there to $`S`$ without more main calls. This is a known control switch, not an extra packet. Nonterminal full gaps satisfy
$$
 r/\lambda(z_s)\le\ell\le r/\lambda(z_s)+C_1/s\le C_2r .              \tag{21}
$$
The upper bounds apply also to the terminal truncated gap. Since $`1/r=o(H)`$, all nontruncated gaps exceed $`m`$ in forward uses. A truncated last gap may be shorter; the switch at $`S`$ is deterministic.

**Scheduled cost.** For a smooth nonnegative majorant $`\psi`$ of $`c/\lambda`$ with $`\pi\psi\le\pi(c/\lambda)+\eta`$, constant on each far tail, one may arrange
$$
 g(z_s,\ell)\le (r/2)\ell\psi(z_s)+o(r)\ell                           \tag{22}
$$
uniformly. In a small fixed neighborhood of zero take $`\psi\ge c_*/\lambda`$ and use (4); outside it use the uniform small-gap limit in §2 and (21), since $`1/S=o(r)`$. Smooth the numerator by extending the larger price across zero and interpolating down on the lower-price side, choosing the strip sufficiently small. Extend the partition after the cap artificially with gaps of log length at most $`2r`$ down to $`S`$ to apply (12); this takes $`O(B)`$ pieces using rounded geometric steps. As $`\psi\ge0`$, (12) and $`|P_u\psi-\psi|\le C_1u`$ give
$$
 \sum_{\rm scheduled}[K_s g(z_s,\ell)]
     \le \tfrac12 rH(\bar a^2+2\eta+o(1)).                            \tag{23}
$$

**The cap event.** The mere fact that the average rate is below budget would not suffice. We need a bound on the mass of paths exhausting their budget **under the changing Gaussian weights**. Solve
$$
 \mathcal L u=\mu-\lambda,\qquad
 u'(z)=2e^{z^2/2}\int_{-\infty}^z(\mu-\lambda(y))e^{-y^2/2}\,dy .
$$
The derivative is smooth with compact support; choose a bounded primitive. Uniformly in $`z`$,
$$
 P_\ell u-u=(\mu-\lambda)\ell+O(\ell^2),\qquad
 P_\ell((u-u(z))^2)(z)\le C_1\ell .
$$
These follow by the generator formula applied to $`u,u^2`$, twice for the first expansion; all positive-order generator powers in use are bounded.

Number the main starts from $`j=0`$, with remaining times $`s_j`$. Count only steps whose proposed endpoint is **above** $`S`$, stopping at the boundary before the final step to $`S`$ or after $`N`$ counted steps, whichever occurs first. This stopping index in remaining time is denoted by $`\tau`$. Write
$$
 R_j=jr-\mu'\log(s_0/s_j),\qquad V_j=R_j+u(z_{s_j}).
$$
On a counted step the Gaussian conditional mean increment of $`V`$ is
$$
 r-\mu'\ell+(\mu-\lambda(z_{s_j}))\ell+O(\ell^2)
 \le-(\mu'-\mu)\ell+O(\ell^2)\le0
$$
by (21), and its Gaussian second moment of the increment is at most $`C_1\ell`$. Use the pointwise inequality
$$
 (V_{j+1})_+^2\le (V_j)_+^2+
        2(V_j)_+(V_{j+1}-V_j)+(V_{j+1}-V_j)^2 .
$$
Multiply by $`K_{s_{j+1}}`$, condition at $`s_j`$, and apply (10) to $`1,u,u^2`$. Coefficients in these replacements are $`O(1+H^2)`$ since $`jr\le H`$ and the elapsed log length is $`O(H)`$. The total normalized error is still $`o(1)`$ with $`K_0`$ large. The decision to count a step is known at its start. Telescoping and (12) yield
$$
 [K_\tau(V_{\rm stop})_+^2]\le C_1(1+H).
$$
On the cap event $`E`$ of $`N`$ counted steps, $`R_N\ge(\nu-\mu')H-O(1+\log H)`$. Consequently
$$
 [1_E K_\tau]\le C_1/H,\qquad [1_E K_\tau z_\tau^2]\le C_1.           \tag{24}
$$
For the latter use Cauchy–Schwarz and $`[K_\tau z_\tau^4]\le C_1(1+H)`$, which follows by the identical telescope using $`P_\ell(z^4)-z^4\le C_1\ell`$ (the polynomial $`\mathcal L(z^4)=6z^2-2z^4`$ is bounded above).

After the cap, $`Q`$ costs at most $`C_1 z_t^2/t`$ times $`K_t`$ per use in (16). For $`Y_t=1_{\{E,\ \tau\ge t\}}`$ the indicator is known at $`t`$. On these paths the one-step transfer for $`1`$ gives
$`[Y_t K_t]\le C_1/H+O((1+\log S)^p/\sqrt S)`$
by (24) and telescoping from each entry time; equivalently stop at $`\tau`$ and propagate only the subset entering by $`t`$. For the quadratic test the exact Gaussian relation is
$$
 P_{\log(t/(t-1))}(z^2)=z^2+\frac{1-z^2}{t}.
$$
Use (10) one step at a time after entry, dropping the nonnegative terminal quadratic. Thus
$$
 \sum_{t>S}[Y_t K_t z_t^2/t]
 \le [1_E K_\tau z_\tau^2]+\sum_{t>S}[Y_t K_t/t]+o(1)=O(1),           \tag{25}
$$
where the sums run up to $`s_0`$. The unscheduled main cost is therefore negligible even if $`Hr`$ diverges arbitrarily slowly.

**Last range and conclusion.** From $`S`$ to $`m`$ use a predetermined geometric schedule of log step $`r`$, rounding down, truncating at $`m`$ and deleting duplicates as in [G, §6]. Return the first such packet at $`S`$; take $`Q`$ in its initial wait, then use the most recent received snapshot with the clipping of (15), now **without** a fresh wait at every departure. At most $`O(1+(1+\log H)/r)=o(B)`$ packets are needed, within the reserved budget. The initial wait costs $`O(1)`$ by (11). The fresh squared-difference bound of [G, (23)] and (11) give a normalized cost at most
$$
 C_1\sum_i(1-e^{-\ell_i})^2=O(1+r\log H)
$$
for the tail gaps: each $`\ell_i\le r+C_1/s_i`$ for distinct starts $`s_i`$, and the number before deduplication is $`O(1+(1+\log H)/r)`$. The delay and clipping squared cost is $`O(1)`$ by [G, (27)] on this deterministic grid; its proof uses only (11) and uniform conditional moment bounds, regardless of earlier policy. Since $`\mathcal B`$ is bounded by a constant times the squared difference, the same order $`O(1+r\log H)=o(Hr)`$ holds with actual delays. The initial portion before $`s_0`$ costs $`O(1)`$.

Combining (17), (23) and (25) with the last range gives $`\mathcal E\le(\bar a^2/2+\eta+o(1))Hr`$. Apply (19) with $`D_0=Hr`$, then let $`\eta\downarrow0`$. This proves (2) and completes the theorem. $`\square`$

**Boundary of the result.** Appointments spend a scarce reverse resource but are fixed before the next observations. A receiver that can wait for an unexpected score excursion and immediately call has a different information pattern. Neither the single-interval converse nor the loss constants above are asserted for that setting. At $`B`$ comparable to $`H^2`$ the bounded coding terms would also need finer control.
