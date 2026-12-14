# One ring can be worth a power of the logarithm
## Sparse event-triggered feedback versus full packets by appointment

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. We use [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md) and [How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), denoted [P] and [L]. For the background on heat weights see [When should the receiver choose its next call?](when-should-the-receiver-choose-its-next-call.md).*

> **导读**　只准回传一次。如果必须事先约好时间，即使届时把全部历史传回来，消息数也只比完全没有反馈多一个常数因子。如果时刻可以临时挑，一次不带内容的铃声就能让消息数至少乘上 $`\log n`$ 的一个正幂（无时延）。仍然固定传满 $`n`$ 次，铃声不用于提前结束。
>
> 这里按有声事件计费，空槽可见，不能说只传了一比特。单次构造只须从 $`O(\log n/\log\log n)`$ 个预定检查点中挑一个，也允许全程不响。证明最大错误概率时不能另用几次回传来打标签；下文用同一随机发送树上的两条独立信道轨迹解决这个问题。

### 1. Result

Fix a finite discrete memoryless channel $`W`$ without input constraint. Delete impossible outputs. In each column $`y`$ all positive entries equal one number $`w_y`$. Let $`C`$ be capacity, $`Q>0`$ the unique capacity-achieving output, and
$$
 A(y)=\log(w_y/Q_y)-C,\quad QA=0,\quad V=QA^2=\sigma^2>0 .
$$
Every row satisfies $`W_i A\le0`$ and is called active in the equality case. In $`L^2(Q)`$ put
$$
 K=\operatorname{cone}\{W_i/Q-1: W_i A=0\},\qquad
 c_\pm=\frac{\|\Pi_K(\mp A^2)\|^2}{8V},\qquad c_*=\max(c_+,c_-)>0 .
$$
Projection is metric. One price may vanish. Logs are natural. No nonlattice condition is needed.

Use exactly $`n`$ forward transmissions for a uniform message, list size at most $`d\ge1`$, maximal or average error at most $`\varepsilon`$. A reverse event after forward use $`i`$ becomes usable starting at use $`i+m+1`$, $`0\le m\le n`$. Let $`M_0`$ be the optimum with no feedback and let $`M_{\rm ad},M_{\rm pulse}`$ be the optima with at most $`B`$ reverse events on **every** path as follows.

* By **appointment**, the first time is predetermined. At each call the receiver returns its whole output prefix and decides the next time, strictly later, or stops calling. It cannot revise the appointment between calls.
* In the **pulse** system, after each use the receiver can send an empty pulse or stay silent according to the output prefix. With the specified lag the sender observes both occurrence and absence. Only pulses count.

This is a constraint on events, not on the entropy of their times. Neither model permits early termination of the forward block. By [P],
$$
 \log(M_0/d)=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+O(1)
$$
with standard normal distribution function and density $`\Phi,\varphi`$. Put $`H=\log((n+1)/(m+1))`$.

**Theorem.** Uniformly for all $`n,m,B`$,
$$
 \log(M_{\rm ad}/M_0)\le C_1(B+1).                                   \tag{1}
$$
Whenever $`H\to\infty`$ and $`1\le B=o(H)`$,
$$
 \boxed{\displaystyle
 \liminf \frac{\log(M_{\rm pulse}/M_0)}
                   {B\log(H/B)}\ge 2c_* .}                           \tag{2}
$$
Both assertions are uniform in $`d`$ and in $`\varepsilon`$ on a fixed compact subinterval of $`(0,1)`$. Constants may depend on the fixed channel and error interval. The upper bound allows independent random tapes by fixing the tapes for an average-error bound. The pulse construction gives deterministic maximal-error codes. It needs **no additional pulses**, even at $`B=1`$.

For example, at $`m=0,B=1`$ an appointment changes message count by a bounded factor, whereas a single ring gives at least $`(\log n)^{2c_*-o(1)}`$ times as many messages as no feedback. In the fixed three-group example of [P, §2], the extra active row is never used at capacity and $`2c_*=(\log 2)^2/8`$. This is an asymptotic result for a fixed channel, not a practical rate estimate.

The point of (2) is that the **gain itself** is determined from below, on a scale smaller than $`H`$. A loss equivalent relative to full feedback on the scale $`H`$ would not suffice. For positive or increasing event density see [Why a timed pulse can beat an appointed packet](why-a-timed-pulse-can-beat-an-appointed-packet.md); its multi-pulse startup cannot be used with a budget of one. Here we prove neither pulse optimality nor a matching numerical constant in (1).

### 2. What a fixed silent block can do

At a reached prefix of an actual code the compatible messages have equal posterior weights, since every compatible word has the same likelihood. With $`s`$ uses remaining and $`N`$ survivors let
$$
 x=(sC-\log(N/d))/\sigma .
$$
For the current predictive law $`q`$ (a mixture of rows), the score after one more use is $`x+\xi_q(Y)`$, where
$$
 \xi_q(y)=(A(y)-\log(q_y/Q_y))/\sigma \quad(q_y>0).
$$
Indeed the fraction of survivors after this letter is $`q_y/w_y`$.

Fix a silent block of $`h`$ uses: conditional on a starting prefix and message its entire input word is specified. Let $`P`$ be the conditional output law of the block given the prefix alone, $`L=\log(P/Q^h)`$ on its support and $`S=\sum_{j=1}^h A(Y_j)`$. The score increment is $`D_h=(S-L)/\sigma`$. For every real $`u`$,
$$
 \Pr\{D_h\ge u\}\le
 \Phi(-u/\sqrt h)+C_1 h^{-1/2}(1+u^2/h)^{-2}.                         \tag{3}
$$
This is a threshold version of [L, §2], not an assumption of independence under $`P`$. For detail write $`S'=S+hC`$, $`R=hC+\sigma u`$, $`N_y`$ for the output counts, and $`T=\sum_y(N_y-hQ_y)^2/h`$. The event is $`S'-L\ge R`$. On $`S'<R+\eta T`$ it has probability at most
$$
 E_{Q^h}\!\left[e^{S'-R}1_{\{S'<R+\eta T\}}\right]
$$
by $`P/Q^h\le e^{S'-R}`$ there on the event. For small fixed $`\eta`$ this is bounded by the error in (3) by the unit-interval summation in [L, (6) and the proof of (3)] with $`z=-u/\sqrt h`$. On $`S'\ge R+\eta T`$ use the high-part estimate [L, (7)] word by word, which gives the right side of (3) for $`|u|\le C_2\sqrt{h\log h}`$ with fixed large $`C_2`$. Outside this range use probability at most one for negative $`u`$; for positive $`u`$ use $`S\ge\sigma u/2`$ or $`L\le-\sigma u/2`$, of probability at most $`e^{-c u^2/h}+e^{-\sigma u/2}`$ by Hoeffding given the word and $`E_Pe^{-L}\le1`$. Finitely many small $`h`$ are covered by the same outer bounds and an enlarged constant. This proves (3).

### 3. A bounded price per appointment

For $`P_1(z)=(1+z^2)^{-1}`$ define
$$
 F_s(x)=\Phi(z)+\alpha s^{-1/2}P_1(z),\qquad
 G_s(x)=\min(1,F_s(x)),\qquad z=x/\sqrt s.
$$
We claim that for suitable fixed $`\alpha,L_0,s_*`$, whenever $`v=s-h\ge s_*`$,
$$
 E\, G_v(x+D_h)\le G_s(x+L_0)                                       \tag{4}
$$
for every silent block and **every** real starting argument $`x`$. The argument may thus include a translation of the actual score. Constants denoted $`C_j`$ below may change from line to line but are independent of $`\alpha`$ unless indicated; $`s_*`$ can always be enlarged after the other constants.

For large $`s`$, $`G_s`$ is a nondecreasing absolutely continuous distribution function. The only issue is the derivative for positive $`z`$. If $`F_s<1`$, then $`\alpha P_1(z)/\sqrt s<1-\Phi(z)\le\varphi(z)/z`$. Hence the adverse derivative is at most $`2/(1+z^2)`$ times the normal derivative for $`z>0`$; on $`0\le z\le2`$ increase $`s_*`$ instead. On the negative side both derivatives are favorable. We have
$$
 G_s'(x)\le C_1s^{-1/2}P_1(z)\ \text{a.e.},\qquad
 F_s'(x)\ge \tfrac12s^{-1/2}\varphi(z)\quad(F_s<1).                   \tag{5}
$$

**Long blocks, $`h\ge s/2`$.** Integrate (3) against $`dG_v(y)`$ at threshold $`u=y-x`$:
$$
 E G_v(x+D_h)\le E G_v(x+\sqrt h Z)+C_1 s^{-1/2}P_1(z),              \tag{6}
$$
where $`Z`$ is standard normal. For the error, if $`|z|\le1`$ integrate against total mass one. Otherwise on $`|y-x|\ge |x|/2`$ use the decay in (3). On $`|y|\ge|x|/2`$ bound the density in (5) by $`C_1\sqrt v/x^2`$ and integrate the error kernel of (3), which has bounded integral. This proves (6).

Bound $`G_v`$ by $`F_v`$ in the normal term. Its leading part is $`\Phi(z)`$. With $`k=v/s\le1/2`$ the added profile after removing $`\alpha/\sqrt s`$ is
$$
 L_k(z)=\int_{\mathbb R}
 \frac{e^{-(z-y)^2/(2(1-k))}}{\sqrt{2\pi(1-k)}}\,
          \frac{\sqrt k}{k+y^2}\,dy .
$$
This is uniformly bounded, since the last factor has integral $`\pi`$. Moreover for a fixed sufficiently large $`A_0`$,
$$
 L_k(z)\le0.9P_1(z)\qquad (|z|\ge A_0).
$$
In fact on $`|y|\ge0.95|z|`$ bound that factor by $`1/(\sqrt2\cdot0.95^2 z^2)`$, and on the rest the Gaussian contributes $`C_1e^{-c z^2}`$. Choose $`\alpha`$ large enough to absorb the error of (6) on these tails. On the fixed compact set a large constant translation $`L_0`$ absorbs the entire $`O_\alpha(s^{-1/2})`$ excess by (5), or the translated value is one. Thus (4) holds for long blocks.

**Short blocks, $`h\le s/2`$.** Here we prove the stronger one-step inequality, even with immediate feedback,
$$
 E_q G_{t-1}(x+\xi_q)\le G_t(x+L_2/t)                                \tag{7}
$$
for every mixture $`q`$, $`t-1\ge s_*`$. Iteration costs at most $`L_2\sum_{v<t\le s}1/t\le L_2\log2`$, establishing (4) after enlarging $`L_0`$.

Here are details to ensure that neither a tail nor a zero predictive probability costs a logarithm. Write $`\delta=q/Q-1`$, $`u=x/\sqrt t`$. By [P, (8)] and the finite alphabet,
$$
 E_q\xi_q\le-c\|\delta\|^2,\qquad |E_q\xi_q^2-1|\le C_1\|\delta\|,
 \qquad \sup_q E_q e^{c|\xi_q|}<\infty .
$$
Use the first estimate with $`F_t<1`$; otherwise (7) is automatic. With $`\mathcal H=\partial_t-\partial_{xx}/2`$, Taylor through second order gives
$$
 \begin{aligned}
 E_q F_{t-1}(x+\xi_q)-F_t(x)
 &\le -\mathcal H F_t(x)-c\|\delta\|^2\varphi(u)/\sqrt t\\
 &\quad+C_1\|\delta\|
   \left(\frac{|u|\varphi(u)}t+\frac{\alpha|P_1''(u)|}{t^{3/2}}\right)
   + C_2 t^{-3/2}P_1(u).                                             \tag{8}
 \end{aligned}
$$
Indeed derivative orders three and higher, counting time twice, are bounded as needed by $`C_j t^{-j/2}P_1(u)`$ for total order $`j\ge3`$, since $`\alpha/\sqrt t\le1`$. Along the space increment the profile changes by at most a constant times $`1+|\xi_q|^2`$, and the mixed time-space and second time remainders have the same bounds. Use (5) for the drift.

The first term with $`\|\delta\|`$ is absorbed by the negative quadratic at cost at most $`C_1 u^2\varphi(u)t^{-3/2}`$. Also
$$
 \mathcal H F_t(x)=\alpha t^{-3/2}
       (-P_1(u)-uP_1'(u)-P_1''(u))/2 .
$$
The bracket divided by $`2P_1`$ tends to $`1/2`$ at either end, whereas $`P_1''/P_1\to0`$ and $`\|\delta\|`$ is bounded. Choose a fixed sufficiently large tail cutoff, then $`\alpha`$ sufficiently large for both block arguments. Outside the cutoff (8) is nonpositive. Inside it, the bound $`C_\alpha t^{-3/2}`$ is absorbed by the translation in (7) using (5) with $`L_2`$ large enough, unless clipping already suffices. Choose $`s_*`$ last. This finishes (4).

**Induction.** Stop with $`s_*`$ uses remaining. Conditional success there is at most
$`\min(1,|\mathcal Y|^{s_*}\exp(\sigma x-s_*C))`$
by the list-size bound over all remaining outputs, regardless of feedback. A fixed translation $`L_3`$ makes $`G_{s_*}(x+L_3)`$ dominate this function everywhere: use its polynomial left tail, eventual value one on the right and monotonicity. Between now and this terminal boundary split at appointment receipts, truncating the final interval. At every reached starting prefix the next boundary is known, since any departures through this prefix and the next scheduled departure are determined. Given that prefix and the message, all inputs until the boundary are fixed. Use (4) by backward induction on the remaining number of pieces, padding unused pieces by zero length. There are at most $`B+1`$. Thus initial success for $`M`$ messages is at most
$$
 G_n\left((nC-\log(M/d))/\sigma+L_3+(B+1)L_0\right).
$$
Inversion on a compact central error range and [P] prove (1), increasing the constant for bounded $`n`$. This argument is insensitive to $`m`$.

### 4. A detectable change in the continuation word

For the construction write $`R=\log(M/d)`$ and start at $`x_n=(nC-R)/\sigma`$. Now the laws $`q`$ are **prescribed** rather than actual posterior proportions in a realized code. At each step the score still adds $`\xi_q`$, and in the random ensemble the next output has conditional law $`q`$. Put
$$
 z_t=x_t/\sqrt t,\quad K_t=t^{-1/2}\varphi(z_t),\quad
 k(u)=\Pi_K(-uA^2/(2\sigma)).
$$
The same weight with a specified real argument is written $`K_t(x)=t^{-1/2}\varphi(x/\sqrt t)`$. For a sign $`e\in\{-1,1\}`$ maximizing $`c_e=c_*`$ put $`u=ew`$, $`w\ge1`$. Then
$$
 \|k(u)\|^2=2c_*u^2,\qquad
 \langle k(u),A^2\rangle=-4\sigma c_* u .
$$
Indeed the projection residual is orthogonal to the projection in a cone. Fix $`0<\beta<1`$.

Consider $`v`$ future slots, $`w\le C_2\sqrt{\log v}`$ for a fixed constant, and two possible independent random words:

* The old word uses iid rows from a maximizing law, with mixed output $`Q`$.
* The new word uses for the first $`\lfloor\beta v\rfloor`$ slots an active-row mixture with output $`q/Q-1=k(u)/\sqrt v`$, then the maximizing law for the remaining slots.

This mixture exists for large $`v`$: express each of the two fixed projected directions by a finite nonnegative combination of active generators, scale their coefficients by $`w/\sqrt v`$ and fill the remaining mass with a maximizing law. All slots use independently chosen rows. For a realized word, let $`P_{\rm old}(z)`$ or $`P_{\rm new}(z)`$ be its conditional channel probability that the score, starting at $`\sqrt v\,z`$ and using the respective prescribed laws, ends nonnegative. No more pulses are used for these two tests.

**Word comparison.** Uniformly on $`|z-u|\le2`$,
$$
 E_{\rm words}\left|
    P_{\rm new}(z)-P_{\rm old}(z)
   -\frac{\beta c_*}{\sigma}(2uz-u^2)\frac{\varphi(z)}{\sqrt v}
                \right|
 \le C_1(1+w)\frac{\varphi(z)}{\sqrt v}.                              \tag{9}
$$
On the whole line,
$$
 E_{\rm words}|P_{\rm new}(z)-P_{\rm old}(z)|
       \le C_1(1+w)^2/\sqrt v .                                       \tag{10}
$$
The error in (9) has to be smaller than the quadratic gain at moderately large scores. An unweighted Berry–Esseen bound would not do this.

*Proof of the word comparison.* First, for independent uniformly bounded summands with total variance at least $`c v`$, write $`T`$ for their centered, variance-one sum and $`\rho`$ for its third cumulant. For $`|y|\le C_3\sqrt{\log v}`$ we have
$$
 \Pr\{T\ge y\}=\Phi(-y)+\frac{\rho}{6}(y^2-1)\varphi(y)
                      +O(\varphi(y)/\sqrt v) .                       \tag{11}
$$
This keeps the third-cumulant term but allows lattice error of the displayed size. To verify it take $`y\ge0`$. For the log mgf $`\Lambda`$ of $`T`$,
$$
 \Lambda(y)=y^2/2+\rho y^3/6+O(y^4/v)
$$
with differentiated remainders $`O(y^3/v),O(y^2/v)`$ through order two, by the bounded fourth derivative of each tilted log mgf at scale $`v^{-1/2}`$. Also $`|\rho|\le C_1/\sqrt v`$. Tilt by $`\exp(yT-\Lambda(y))`$. The tilted distribution is within $`C_1/\sqrt v`$ in distribution function of the normal with mean $`\Lambda'(y)`$ and variance $`\Lambda''(y)`$ by Berry–Esseen, since the independent summands are still bounded at the same scale and the variance stays near one.

For comparison take the signed density
$`\varphi(x)(1+\rho(x^3-3x)/6)`$
and multiply by $`e^{yx-\Lambda(y)}`$. With $`a=x-y`$ the result is within $`O(1/\sqrt v)`$ in integral absolute difference of that same tilted normal. Indeed the density in $`a`$ is
$$
 \varphi(a)\left[1+\frac{\rho}6
      (a^3-3a+3y(a^2-1)+3y^2a)\right]
                 +O_{L^1}((1+y)^p/v).
$$
The terms with $`y,y^2`$ are the linear variance and mean corrections of the tilted normal, by the differentiated mgf expansion and Taylor in its parameters; the other cubic costs $`O(1/\sqrt v)`$, and $`(1+y)^p/v=O(1/\sqrt v)`$ for each fixed exponent. Apply the bounded-variation test $`e^{-y(x-y)}1_{\{x\ge y\}}`$ to the two tilted measures and multiply by $`e^{\Lambda(y)-y^2}\le C_1 e^{-y^2/2}`$. Integrating the original signed density proves (11). The same proof works with strict inequality; reflection and complementation give negative $`y`$.

For a realized new word, conditional on its rows let $`M',V',T'`$ denote the mean, variance and third cumulant of the sum of the prescribed increments. With $`\mu_3=Q(A/\sigma)^3`$, their means over the row assignments satisfy
$$
 \begin{aligned}
 E M'&=-\beta c_* u^2/\sigma+O((1+w)^3/\sqrt v),\\
 E V'&=v-4\beta c_*u\sqrt v/\sigma+O((1+w)^2),\\
 E T'&=v\mu_3+O((1+w)\sqrt v).
 \end{aligned}                                                       \tag{12}
$$
For the first use $`E_q\xi_q=-D(q\Vert Q)/\sigma`$ on active mixtures and Taylor expansion of the divergence. For the second the mixed second moment is
$`1+\langle k(u),A^2\rangle/(\sigma^2\sqrt v)+O(w^2/v)`$:
the linear term against $`A`$ vanishes by activity. Each conditional row mean is $`O(w/\sqrt v)`$, so subtracting its square costs only $`O(w^2/v)`$ per slot. The third formula follows by boundedness and the centered row means at $`Q`$. The old word has corresponding means $`0,v,v\mu_3`$.

Let $`\delta_M,\delta_V,\delta_T`$ denote deviations from the respective means. For either word,
$$
 E|\delta_M|\le C_1 w,\qquad E|\delta_V|+E|\delta_T|\le C_1\sqrt v.
$$
These follow by independence and the row mean bound. The event
$`|\delta_M|\le w v^{1/8}`$, $`|\delta_V|+|\delta_T|\le v^{5/8}`$
fails with probability at most $`C_1e^{-c v^{1/4}}`$ by Hoeffding. On it $`V'\ge v/2`$ for large $`v`$. In the indicated score range the new standardized starting score is
$$
 \frac{\sqrt v\,z+M'}{\sqrt{V'}}
 =z+\frac{\beta c_*}{\sigma\sqrt v}(2uz-u^2)
        +\frac{\delta_M}{\sqrt v}-\frac{z\delta_V}{2v}
        +O((1+w)^p v^{-3/4}).                                       \tag{13}
$$
The standardized third cumulant is $`\mu_3/\sqrt v+O((1+w)^p v^{-7/8})`$. In the old formula omit the deterministic correction in (13). The shifts are $`O((1+w)^p v^{-3/8})`$, so the normal density is comparable to $`\varphi(z)`$ along them. Apply (11) at the negative standardized starting score, Taylor expand $`\Phi`$ using (13), and take expected absolute errors. Quadratic shift errors are $`O(\varphi(z)(1+w)^p v^{-3/4})`$. The third-cumulant terms in both cases equal
$`\mu_3(z^2-1)\varphi(z)/(6\sqrt v)`$
up to $`O(\varphi(z)/\sqrt v)`$ and cancel. The deviations cost at most $`C_1(1+w)\varphi(z)/\sqrt v`$ in expectation, and the exceptional event is negligible against this bound since $`w=O(\sqrt{\log v})`$. This proves (9). For (10) use ordinary Berry–Esseen on the same event and the uniform sensitivity of a normal distribution function to a mean shift and a variance change bounded away from zero in standardized units. Equations (12) and the deviation bounds then suffice. $`\square`$

### 5. A sparse set of possible ring times

Set $`T=H/B\to\infty`$ (unrelated to the standardized sum in (11)), and fix $`0<\gamma<1/2`$. Use
$$
 w=\sqrt{2(1-\gamma)\log T},\qquad
 \mathscr S=\lceil(m+1)H^{K_0}\rceil,\qquad
 S_*=\lfloor(1-\beta)\mathscr S/4\rfloor ,
$$
where $`K_0`$ is a sufficiently large fixed exponent. Choose the possible ring times, in remaining-use notation, to be
$$
 s_j=\left\lfloor\frac{n}{H^{12}}e^{-6j\log T}\right\rfloor,
       \qquad j=0,1,\ldots,\qquad s_j\ge\mathscr S .                    \tag{14}
$$
Their number $`J`$ satisfies $`J\sim H/(6\log T)`$ because $`\log(n/(m+1))=H+O(1)`$ and only $`O(1+\log H)`$ log units are removed. Consecutive remaining times have ratio at most $`2T^{-6}`$. At a check with $`s=s_j`$ ring if
$$
 w\le e z_s\le w+1                                                     \tag{15}
$$
and fewer than $`B`$ rings have been used. There are no other reverse symbols. The sender learns the decision at remaining time $`v=s-m`$. If there is a ring, switch to the new prescription in §4 at $`v`$; after its $`\lfloor\beta v\rfloor`$ changed uses revert to $`Q`$. At all other times use $`Q`$. For large $`H`$ each changed segment ends before the next possible check, and the last $`S_*`$ uses are always at $`Q`$. The sender needs only the ring time, the fixed side $`e`$ and the public parameters, not the realized score.

Start at $`x_n/\sqrt n=-\Phi^{-1}(\varepsilon)+O((1+H)/\sqrt n)`$ throughout. For prescribed laws, on any path at stages $`t\ge S_*`$, the increments are bounded with
$$
 |E[\xi\mid\mathcal F_t]|\le C_1\log(2+t)/t,\qquad
 |E[\xi^2\mid\mathcal F_t]-1|\le C_1\sqrt{\log(2+t)/t}.               \tag{16}
$$
Here $`\mathcal F_t`$ is the output prefix through use $`n-t`$. This follows from activity, (12) at the single-slot level and $`\|q/Q-1\|\le C_1\sqrt{\log(2+t)/t}`$. The variable $`x_t`$ is known at that prefix. Define
$$
 [X]=\sqrt n\,E X/\varphi_\varepsilon,\qquad
 \varphi_\varepsilon=\varphi(\Phi^{-1}(\varepsilon)).
$$
A central fact about (15) is that its total mass, in the weights relevant for coding, fills the budget:
$$
 \left[\sum_{\rm rings} K_v\right]=(1+o(1))B .                        \tag{17}
$$
The summands are taken at **receipt**, $`v=s-m`$. Requiring also $`|z_v-u|\le2`$ does not change (17). We prove it before converting to deterministic codes.

**Heat estimates.** For completeness we give the one- and two-path bounds used below. Put $`P_2(z)=(1+z^2)^{-2}`$ and
$$
 J_t(x)=t^{-1/2}\varphi(x/\sqrt t)+t^{-1/2-\alpha_0}P_2(x/\sqrt t),
 \qquad \alpha_0=1/8.
$$
For all $`S_*\le t\le n`$, allowing stopping in this interval,
$$
 E J_t(x_t)\le(1+o(1))\varphi_\varepsilon/\sqrt n .                   \tag{18}
$$
The one-step conditional inequality is
$$
 E[J_{t-1}(x_t+\xi)\mid\mathcal F_t]
       \le(1+C_1 t^{-1-\alpha_0})J_t(x_t).                           \tag{19}
$$
Indeed the normal term solves the heat equation. For the added term the negative heat operator has profile
$`(1/2+\alpha_0)P_2+zP_2'/2+P_2''/2`$,
negative on the tails, so its positive part is at most $`C_1 t^{-1-\alpha_0}K_t`$. Relative to $`J_t`$ the derivatives of total order $`j`$ (time counted twice) through the needed orders are bounded by $`C_j t^{-j/2+\alpha_0}`$, also along bounded increments by comparing to the polynomial profile. Using (16), all remaining Taylor terms have relative size $`O(t^{-3/2+\alpha_0}\log(2+t))`$. This proves (19), hence (18) by the product of the factors and the initial state. The same Taylor argument for $`K_t`$ alone gives, summing absolute conditional errors in brackets from $`n`$ to $`S_*`$, a bound $`C_1(1+\log S_*) S_*^{-1/2+\alpha_0}`$. In particular one may propagate $`K`$ between these times, including along stopping intervals, with that additive error in normalized expectation.

More generally, for $`n\ge s\ge t\ge S_*`$ and a smooth function $`h`$ with absolute derivatives through order four (including order zero) bounded by $`D\ge1`$,
$$
 \left[\left|E[K_t h(z_t)\mid\mathcal F_s]
        -K_s \mathsf T_{\log(s/t)}h(z_s)\right|\right]
 \le C_1 D(1+\log S_*) S_*^{-1/2+\alpha_0},                            \tag{20}
$$
where $`\mathsf T_\ell h(z)=E h(e^{-\ell/2}z+\sqrt{1-e^{-\ell}}\,Z)`$ for standard normal $`Z`$. These transitions are unrelated to the profiles $`P_1,P_2`$ above. The backward heat extension of $`K_t h`$ at remaining time $`a`$ is $`K_a \mathsf T_{\log(a/t)}h(z_a)`$ by multiplying Gaussian densities. Its derivatives have the same bounds as for the Gaussian term, with factor $`D`$, by differentiation of this formula. This proves (20). Choose $`K_0`$ so large that the right side of (20) is $`o(H^{-6})`$ even for $`D=O(H^{60})`$; this is possible uniformly for $`S_*\ge c H^{K_0}`$. The normalized starting weight $`[K_n]=1+O((1+H)/\sqrt n)`$ differs from one by less than any fixed negative power of $`H`$ since $`n+1\ge e^H`$.

**Filling the budget.** Weight paths by $`K_{S_*}`$ and normalize to probability; their normalizing bracket equals $`1+o(1)`$ by (20). Count all hits of (15), even after exhaustion, under the actual prescribed policy. At every check the hit probability is $`(1+o(1))p_w`$ under this probability, and at every pair of distinct checks their joint probability is $`(1+o(1))p_w^2`$, uniformly, where
$$
 p_w=\int_w^{w+1}\varphi(z)\,dz
       \asymp\frac{T^{-1+\gamma}}{1+w}.
$$
To verify these relative estimates, smooth each indicator from above and below in strips of width $`H^{-6}`$, with derivatives through order four bounded by $`C_1H^{24}`$. First propagate the terminal weight back to the last test, then apply (20) to the last test, then to the product of its Gaussian extension with the first test. This gives the corresponding one- and two-time Gaussian probabilities with absolute comparison error $`o(H^{-4})`$ by a fixed large $`K_0`$; smoothing costs $`O(H^{-6})`$ under the Gaussian laws. The starting Gaussian mean at a check is $`O(H^{-6})`$ and the variance is $`1-O(H^{-12})`$. The correlation between two checks is $`O(T^{-3})`$. On the chosen windows the Gaussian density ratio to independent standard normals is $`1+o(1)`$ uniformly, since $`w^2=O(\log T)`$. This proves the relative estimates even for $`B=1`$.

The mean hit count $`Jp_w(1+o(1))`$ divided by $`B`$ tends to infinity, since $`T^\gamma/((1+w)\log T)\to\infty`$. Its variance divided by the squared mean tends to zero by the pair estimate. Thus with weighted probability tending to one at least $`B`$ hits occur. The ring count is the minimum of that count and $`B`$. Replace the terminal weight on each ringing event by its receipt weight using (20) on the constant test $`1`$, since ringing is known by receipt. Summing the errors over at most $`J`$ possible indices proves (17).

The $`m`$ intervening slots after a check have law $`Q`$. Given a hit, $`z_v`$ differs from $`z_s\sqrt{s/v}`$ only by a bounded centered sum divided by $`\sqrt v`$. Its conditional probability of failing $`|z_v-u|\le2`$ is at most $`C_1e^{-c H^{K_0}}`$ by Hoeffding, since $`s/(m+1)\ge H^{K_0}`$; for $`m=0`$ there is no failure. Even after multiplying by $`J\sqrt{n/v}`$ and any fixed power of $`H`$ this tends to zero, using $`n/v\le C_1e^H`$. This proves the last assertion about (17).

### 6. Two channel trajectories, one random tree

For each message independently draw an initial iid maximizing word of length $`n`$. At each possible transcript ending with a ring receipt at remaining time $`v`$, draw an independent new word of length $`v`$ as in §4 for use from that receipt on. Replace the current suffix by this new word, repeating at later receipts. Words assigned to different transcripts are independent. Between receipts keep using the current word; silence does not cause a redraw. Conditional on the reached output prefix the ensemble-mixed next output follows exactly the prescribed law, since each entry used is fresh for that path.

Fix one message and let $`\mathcal T`$ denote its random tree. Define its own weighted opportunity
$$
 Z(\mathcal T)=E_{\rm path\mid\mathcal T}
       \sum_{\rm rings} K_v\,1_{\{|z_v-u|\le2\}} .
$$
We show
$$
 E_{\mathcal T}\left|
 Z(\mathcal T)-B\varphi_\varepsilon/\sqrt n
 \right|=o(B/\sqrt n).                                                \tag{21}
$$
The first moment is (17). For the second, run two independent channel trajectories **given the same tree**, then average the tree. In their joint output filtration each marginal still satisfies (16): entries used at a new forward time have not been exposed on either path. Their increments need not be independent, but
$$
 |E[\xi^{(1)}\xi^{(2)}\mid\text{joint past}]|
                    \le C_1\log(2+t)/t .                             \tag{22}
$$
Indeed conditional on the selected rows the letters are independent even when the rows come from a single shared entry. On every selected row the $`A`$ part has mean zero. The log correction on each path is bounded by $`C_1\sqrt{\log(2+t)/t}`$.

For any two stopping indices $`\tau_1,\tau_2`$ in $`[S_*,n]`$ in this joint filtration,
$$
 E\big[K_{\tau_1}^{(1)}K_{\tau_2}^{(2)}\big]
                  \le(1+o(1))\varphi_\varepsilon^2/n .               \tag{23}
$$
Apply (19) to the product of the two $`J`$ profiles, freezing each factor upon its own stop. For clarity the additional term with both factors moving is the conditional expectation of the product of their one-step changes. Divide by the product at the start. Each relative change is the relative first space derivative times its increment plus $`O(t^{-1+\alpha_0})`$ by bounded increments and the derivative bounds in (19). The main product in conditional expectation is $`O(t^{-2+2\alpha_0}\log(2+t))`$ by (22); the rest is $`O(t^{-3/2+2\alpha_0})`$. Both are summable tails. This gives the product estimate uniformly at the stops, with initial product $`(1+o(1))\varphi_\varepsilon^2/n`$, proving (23) by domination of $`K`$.

Use the $`i`$th receipt on the first path and the $`j`$th on the second, substituting the deterministic $`S_*`$ whenever absent. These are stopping indices; dropping existence and window indicators in the upper estimate is harmless. Sum (23) over the $`B^2`$ pairs. We obtain $`E Z^2\le (1+o(1))B^2\varphi_\varepsilon^2/n`$. Together with its mean this proves (21). No extra transmission to separate the two paths was needed.

### 7. From the changes of continuation to maximal error

The own test of a message is the channel probability that its final prescribed score $`x_0`$ is nonnegative, with that message's assignment tree fixed. Compare this test first without any rings, then allowing the first ring, then the first two, up to $`B`$. In each comparison use the same tree, suppressing all further rings. Up to receipt of the newly allowed ring the prescriptions and actual inputs agree. At every prefix reaching this receipt the **old** continuation is a maximizing word: any previous changed segment has ended by (14). The new continuation is exactly the other word of §4. The realized difference of tests is therefore the own-path average of the difference of conditional success probabilities in (9), with no later changes for this comparison. A prefix need not know the actual message to decide on a ring. All weights of reaching these prefixes equal their probabilities under the eventual full rule, since later rings do not affect earlier steps.

For each such prefix the future entries of the old and new words are independent of its reaching event under the ensemble. Their use on other histories does not affect this assertion for a fixed prefix. We may therefore sum the expected absolute errors in (9) over the reached prefixes, using (17). On $`|z_v-u|\le2`$ we have $`2uz_v-u^2\ge w^2-4w`$. On the exceptional receipt event use (10) and the last paragraph of §5, giving total $`o(n^{-1/2})`$. In the absence of any rings the expected absolute difference of the own test from $`\Phi(z_n)`$ is $`O(n^{-1/2})`$ by [P, §7], or by the old-word calculation at a bounded initial score. Telescoping gives the following lower bound for each tree, with a nonnegative random charge $`D`$:
$$
 \text{own test}\ \ge\ \Phi(z_n)+
        \frac{\beta c_*}{\sigma}(w^2-4w)Z(\mathcal T)-D,\qquad
 E D\le C_1(1+B(1+w))/\sqrt n .                                      \tag{24}
$$
In particular the expected error is little-oh of $`B w^2/\sqrt n`$ even with only one possible ring.

For decoding use the compatible messages. Given a true path, another independently drawn tree is compatible with probability
$$
 \prod_{\rm slots} q_y/w_y=\exp(-R-\sigma x_0),
$$
since it follows the same pulses and uses independent entries along this one transcript. The expected charge for $`x_0\ge0`$ and at least $`d`$ compatible competitors is bounded by
$$
 E\, e^{-\sigma x_0}1_{\{x_0\ge0\}}=O(n^{-1/2}).                      \tag{25}
$$
Indeed the last $`S_*`$ slots are maximizing iid in the mixture. The second bound in [L, (4)] applied conditionally at $`S_*`$ gives $`C_1 S_*^{-1/2}P_2(z_{S_*})`$. Its expectation is $`O(n^{-1/2})`$ by [L, (14)] for the prescribed controls: the normalized signal on a changed segment is $`u\sqrt{t/v}`$, bounded by $`C_1\sqrt{\log(2+t)}`$, and all other signals vanish. This last local estimate uses the full polynomial profile, not just (18).

Combine the absolute opportunity error from (21) multiplied by $`\beta c_*(w^2+4w)/\sigma`$, the charge from (24) and the interference charge in (25). The expected average over messages is $`o(Bw^2/\sqrt n)`$. Choose a realization with no larger average and keep at least half the messages at at most twice that bound. Keep the original score prescription and the ring rule. Listing all retained compatible messages whenever there are at most $`d`$ gives each retained message success at least
$$
 \Phi(z_n)+ \frac{\varphi_\varepsilon}{\sigma\sqrt n}
                     (\beta c_*-o(1))B w^2 .
$$
The statement includes deterministic maximal error, not just an ensemble success criterion.

For fixed $`0<\eta<\beta c_*`$ take, up to integer rounding of message count,
$$
 R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
                      +(\beta c_*-\eta) B w^2.
$$
Since $`Bw^2=O(H)`$ the initial-score condition holds, and the normal expansion makes the last success bound at least $`1-\varepsilon`$ for large $`H`$. Rounding, halving and the bounded no-feedback remainder are negligible since $`Bw^2\to\infty`$. Let $`\eta\downarrow0`$, $`\beta\uparrow1`$ and $`\gamma\downarrow0`$ to prove (2). $`\square`$

**What one ring tells the sender.** The code does not try to reconstruct a real number from the pulse offset inside a reporting window. It only asks whether a rare score window has been reached at one of the checks in (14). The sender then knows which time scale remains and changes its word for a fixed fraction of that scale. A prearranged full report lacks precisely this choice of a favorable scale. The result does not give an upper bound of the same order for all possible event-triggered strategies.
